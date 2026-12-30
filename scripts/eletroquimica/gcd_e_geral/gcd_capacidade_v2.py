# -*- coding: utf-8 -*-
"""
Análise de curvas de carga e descarga (GCD) de baterias.

Para cada grupo / bateria:
  1. entra na subpasta "CP";
  2. lê os arquivos "...carga(N).xlsx" e "...descarga(N).xlsx";
  3. lê a massa em "massa.txt" (se não existir, a bateria é ignorada);
  4. calcula capacidade específica (mAh/g) de carga e de descarga por ciclo;
  5. calcula a eficiência coulômbica (EC = Q_descarga / Q_carga * 100);
  6. calcula a queda de capacidade de descarga entre os ciclos 2 e 50;
  7. gera gráficos (PNG) e uma planilha Excel identificada com todos os dados.

Dependências:  pip install pandas numpy matplotlib openpyxl
"""

import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")  # só salva as figuras; troque por "TkAgg" se quiser janelas
import matplotlib.pyplot as plt

# =============================================================================
# CONFIGURAÇÕES
# =============================================================================
RAIZ = (
    Path.home()
    / "OneDrive - ILUM ESCOLA DE CI\u00caNCIA"
    / "\u00c1rea de Trabalho"
    / "TCC"
    / "Resultados Experimentais"
    / "Potenciostato_15_10"
)
GRUPOS = ["0 min - estabilizado", "1 h", "30 min", "GO"]
PASTA_SAIDA = RAIZ / "resultados_GCD"

CICLO_MIN, CICLO_MAX = 2, 101      # intervalo de ciclos a ler (carga(2) ... descarga(101))
CICLO_INICIAL, CICLO_FINAL = 2, 50  # ciclos usados no cálculo da queda de capacidade

# --- Conversões de unidade (CONFIRA com seus dados!) -------------------------
# "We(1).Charge" assumida em coulombs (C). 1 mAh = 3,6 C  ->  mAh = C / 3,6
CARGA_PARA_MAH = 1.0 / 3.6
# Valor de massa.txt assumido em gramas. Se estiver em mg, use 1e-3.
MASSA_PARA_G = 1.0
# -----------------------------------------------------------------------------

# "(des)?carga(N).xlsx": o grupo 1 só existe em arquivos de DESCARGA.
# Isso evita confundir "descarga(2).xlsx" com "carga(2).xlsx" (o nome de descarga
# também termina em "carga(2).xlsx").
PADRAO_ARQUIVO = re.compile(r"(?P<des>des)?carga\s*\((?P<n1>\d+)\)\.xlsx$", re.IGNORECASE)

# Padrões específicos de nome de arquivo, por (grupo, bateria) em minúsculas.
# Para estas baterias o padrão especial é testado primeiro; se o arquivo não
# casar, o padrão geral acima ainda é tentado.
#
# "0 min - estabilizado" / "bateria 01":
#   o nome COMEÇA com  carga-descarga-bateria01_0min_0(X).5mA
# onde X = número do ciclo: (1) no primeiro ciclo, (2) no segundo, etc.
# O que vem depois de ".5mA" (o "resto") é livre; o tipo do arquivo é
# decidido por ele: se contiver "descarga" -> descarga; senão, se contiver
# "carga" -> carga. Os parênteses em torno de X são opcionais, e o número
# também é aceito dentro do resto, ex.: ..._0min_0.5mA_carga(X).xlsx
PADROES_ESPECIAIS = {
    ("0 min - estabilizado", "bateria 01"): [
        re.compile(
            r"^carga-descarga-bateria01_0min_0"
            r"(?:\s*\(?(?P<n1>\d+)\)?)?"
            r"\.5mA(?P<resto>.*)\.xlsx$",
            re.IGNORECASE,
        ),
    ],
}
PADRAO_NUMERO = re.compile(r"[-+]?\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?")


# =============================================================================
# FUNÇÕES AUXILIARES
# =============================================================================
def achar_pasta(pai: Path, nome: str):
    """Encontra subpasta ignorando maiúsculas/minúsculas e espaços nas pontas."""
    if not pai.is_dir():
        return None
    alvo = nome.strip().lower()
    for p in pai.iterdir():
        if p.is_dir() and p.name.strip().lower() == alvo:
            return p
    return None


def chave_natural(texto: str):
    """Ordenação natural: 'bateria 2' < 'bateria 10'."""
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", texto)]


def ler_massa(pasta_bateria: Path):
    """Lê 'massa.txt' (na pasta da bateria ou em subpastas). Retorna massa em g."""
    candidatos = [
        p for p in pasta_bateria.rglob("*")
        if p.is_file() and p.name.lower() == "massa.txt"
    ]
    if not candidatos:
        return None
    arquivo = sorted(candidatos, key=lambda p: len(p.parts))[0]

    texto = None
    for enc in ("utf-8-sig", "latin-1"):
        try:
            texto = arquivo.read_text(encoding=enc)
            break
        except UnicodeDecodeError:
            continue
    if texto is None:
        return None

    achado = PADRAO_NUMERO.search(texto)
    if not achado:
        return None
    massa = float(achado.group(0).replace(",", ".")) * MASSA_PARA_G
    return massa if massa > 0 else None


def classificar_arquivo(grupo: str, bateria: str, nome: str):
    """
    Identifica se o arquivo é de carga ou de descarga e qual o número do ciclo.
    Retorna (tipo, ciclo) ou None se o nome não casar com nenhum padrão.
    """
    chave = (grupo.strip().lower(), bateria.strip().lower())
    for padrao in PADROES_ESPECIAIS.get(chave, []) + [PADRAO_ARQUIVO]:
        m = padrao.search(nome)
        if not m:
            continue
        d = m.groupdict()
        resto = d.get("resto")
        if resto is not None:
            # Padrão especial: tipo e (se preciso) ciclo vêm do trecho após ".5mA"
            r = resto.lower()
            if "descarga" in r:
                tipo = "descarga"
            elif "carga" in r:
                tipo = "carga"
            else:
                continue
            n = d.get("n1")
            if n is None:
                achado = re.search(r"\((\d+)\)", resto)
                n = achado.group(1) if achado else None
            if n is None:
                continue
            return tipo, int(n)
        n = d.get("n1")
        if n is None:
            continue
        return ("descarga" if d.get("des") else "carga"), int(n)
    return None


def capacidade_mah(arquivo):
    """
    Capacidade (mAh) de um arquivo de carga ou descarga.
    Usa |Charge_final - Charge_inicial| da coluna 3 ("We(1).Charge"), o que
    funciona tanto se a carga for acumulada por arquivo quanto se tiver sinal
    negativo na descarga.
    """
    if arquivo is None:
        return np.nan
    try:
        col = pd.read_excel(arquivo, header=None, usecols=[2], engine="openpyxl").iloc[:, 0]
        col = pd.to_numeric(col, errors="coerce").dropna()  # descarta linhas de cabeçalho
        if col.empty:
            return np.nan
        return abs(col.iloc[-1] - col.iloc[0]) * CARGA_PARA_MAH
    except Exception as exc:  # noqa: BLE001
        print(f"   [AVISO] Falha ao ler {arquivo.name}: {exc}")
        return np.nan


def calcular_queda(df: pd.DataFrame):
    """Queda da capacidade de descarga entre CICLO_INICIAL e CICLO_FINAL."""
    res = {"q_ini": np.nan, "q_fim": np.nan, "queda_abs": np.nan,
           "queda_pct": np.nan, "retencao_pct": np.nan}
    if CICLO_INICIAL in df.index and CICLO_FINAL in df.index:
        q0 = df.loc[CICLO_INICIAL, "Cap_descarga_mAh_g"]
        q1 = df.loc[CICLO_FINAL, "Cap_descarga_mAh_g"]
        if pd.notna(q0) and pd.notna(q1) and q0 != 0:
            res.update(q_ini=q0, q_fim=q1, queda_abs=q0 - q1,
                       queda_pct=(q0 - q1) / q0 * 100, retencao_pct=q1 / q0 * 100)
    return res


def nome_seguro(texto: str):
    return re.sub(r'[\\/:*?"<>|]', "_", texto)


# =============================================================================
# PROCESSAMENTO DE UMA BATERIA
# =============================================================================
def processar_bateria(grupo: str, pasta_bat: Path):
    rotulo = f"{grupo} / {pasta_bat.name}"

    cp = achar_pasta(pasta_bat, "CP")
    if cp is None:
        print(f"[AVISO] {rotulo}: subpasta 'CP' não encontrada. Ignorando.")
        return None

    massa_g = ler_massa(pasta_bat)
    if massa_g is None:
        print(f"[AVISO] {rotulo}: 'massa.txt' ausente ou ilegível. Ignorando.")
        return None

    arquivos = {"carga": {}, "descarga": {}}
    for f in sorted(cp.iterdir(), key=lambda p: chave_natural(p.name)):
        if not f.is_file() or f.name.startswith("~$"):
            continue
        classe = classificar_arquivo(grupo, pasta_bat.name, f.name)
        if classe is None:
            continue
        tipo, ciclo = classe
        if CICLO_MIN <= ciclo <= CICLO_MAX:
            if ciclo in arquivos[tipo]:
                print(f"   [AVISO] {rotulo}: mais de um arquivo de {tipo} para o ciclo {ciclo}; "
                      f"usando {f.name}.")
            arquivos[tipo][ciclo] = f

    ciclos = sorted(set(arquivos["carga"]) | set(arquivos["descarga"]))
    if not ciclos:
        print(f"[AVISO] {rotulo}: nenhum arquivo de carga/descarga encontrado em 'CP'. Ignorando.")
        exemplos = [p.name for p in sorted(cp.iterdir(), key=lambda p: chave_natural(p.name))
                    if p.is_file()][:5]
        if exemplos:
            print("        Exemplos de nomes na pasta CP:")
            for nome in exemplos:
                print(f"          - {nome}")
        return None

    print(f"[OK] {rotulo}: massa = {massa_g:.6g} g | {len(arquivos['carga'])} cargas, "
          f"{len(arquivos['descarga'])} descargas")

    # Arquivos usados no cálculo da queda de capacidade (ciclos inicial e final)
    print(f"     Pasta CP: {cp}")
    for c in (CICLO_INICIAL, CICLO_FINAL):
        for tipo in ("carga", "descarga"):
            f = arquivos[tipo].get(c)
            print(f"     Ciclo {c:>3} | {tipo:<8}: {f.name if f else 'NÃO ENCONTRADO'}")

    linhas = []
    for c in ciclos:
        linhas.append({
            "Ciclo": c,
            "Q_carga_mAh": capacidade_mah(arquivos["carga"].get(c)),
            "Q_descarga_mAh": capacidade_mah(arquivos["descarga"].get(c)),
        })
    df = pd.DataFrame(linhas).set_index("Ciclo")

    df["Cap_carga_mAh_g"] = df["Q_carga_mAh"] / massa_g
    df["Cap_descarga_mAh_g"] = df["Q_descarga_mAh"] / massa_g
    df["Eficiencia_coulombica_pct"] = (
        df["Q_descarga_mAh"] / df["Q_carga_mAh"].where(df["Q_carga_mAh"] > 0) * 100
    )

    q = calcular_queda(df)
    if pd.notna(q["queda_abs"]):
        print(f"     Queda da capacidade de descarga (ciclo {CICLO_INICIAL} -> {CICLO_FINAL}): "
              f"{q['queda_abs']:.4g} mAh/g ({q['queda_pct']:.2f} %) "
              f"[{q['q_ini']:.4g} -> {q['q_fim']:.4g} mAh/g]")
    else:
        print(f"     [AVISO] Não foi possível calcular a queda {CICLO_INICIAL} -> {CICLO_FINAL} "
              f"(descarga({CICLO_INICIAL}) ou descarga({CICLO_FINAL}) ausente/ilegível).")

    return {"grupo": grupo, "bateria": pasta_bat.name, "massa_g": massa_g, "df": df, "queda": q}


# =============================================================================
# GRÁFICOS
# =============================================================================
def grafico_bateria(res: dict, pasta_fig: Path):
    df, q = res["df"], res["queda"]
    fig, ax = plt.subplots(figsize=(9, 5.5))

    l1, = ax.plot(df.index, df["Cap_descarga_mAh_g"], "o-", ms=3, label="Descarga")
    l2, = ax.plot(df.index, df["Cap_carga_mAh_g"], "s--", ms=3, alpha=0.8, label="Carga")
    ax.set_xlabel("Número de ciclos")
    ax.set_ylabel("Capacidade específica (mAh/g)")
    ax.grid(alpha=0.3)

    ax2 = ax.twinx()
    l3, = ax2.plot(df.index, df["Eficiencia_coulombica_pct"], "^:", ms=3, color="gray",
                   label="Eficiência coulômbica")
    ax2.set_ylabel("Eficiência coulômbica (%)")
    ec_max = np.nanmax(df["Eficiencia_coulombica_pct"].to_numpy()) \
        if df["Eficiencia_coulombica_pct"].notna().any() else 100
    ax2.set_ylim(0, max(105, ec_max * 1.05))

    if pd.notna(q["queda_abs"]):
        for c in (CICLO_INICIAL, CICLO_FINAL):
            ax.axvline(c, color="k", lw=0.8, ls=":")
        ax.set_title(f"{res['grupo']} – {res['bateria']}\n"
                     f"Queda de capacidade de descarga ({CICLO_INICIAL}→{CICLO_FINAL}): "
                     f"{q['queda_abs']:.2f} mAh/g ({q['queda_pct']:.1f} %)")
    else:
        ax.set_title(f"{res['grupo']} – {res['bateria']}")

    ax.legend(handles=[l1, l2, l3], loc="best")
    fig.tight_layout()
    fig.savefig(pasta_fig / f"{nome_seguro(res['grupo'])}__{nome_seguro(res['bateria'])}.png", dpi=200)
    plt.close(fig)


def grafico_comparativo(resultados: list, pasta_fig: Path):
    cores = plt.get_cmap("tab10")
    estilos = ["-", "--", ":", "-."]
    grupos_presentes = [g for g in GRUPOS if any(r["grupo"] == g for r in resultados)]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 9), sharex=True)
    for r in resultados:
        ig = grupos_presentes.index(r["grupo"])
        ib = [x for x in resultados if x["grupo"] == r["grupo"]].index(r)
        rot = f"{r['grupo']} – {r['bateria']}"
        kw = dict(color=cores(ig), ls=estilos[ib % len(estilos)], lw=1.4, label=rot)
        ax1.plot(r["df"].index, r["df"]["Cap_descarga_mAh_g"], **kw)
        ax2.plot(r["df"].index, r["df"]["Eficiencia_coulombica_pct"], **kw)

    ax1.set_ylabel("Capacidade específica de descarga (mAh/g)")
    ax2.set_ylabel("Eficiência coulômbica (%)")
    ax2.set_xlabel("Número de ciclos")
    for ax in (ax1, ax2):
        ax.grid(alpha=0.3)
    ax1.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    fig.savefig(pasta_fig / "comparativo_todas_as_baterias.png", dpi=200)
    plt.close(fig)


# =============================================================================
# SAÍDAS TABULARES
# =============================================================================
def tabela_larga(resultados: list, coluna: str) -> pd.DataFrame:
    """Ciclos nas linhas; uma coluna por 'grupo | bateria'."""
    series = {f"{r['grupo']} | {r['bateria']}": r["df"][coluna] for r in resultados}
    out = pd.concat(series, axis=1)
    out.index.name = "Ciclo"
    return out


def ajustar_larguras(writer):
    for ws in writer.book.worksheets:
        for col in ws.columns:
            largura = max(len(str(c.value)) if c.value is not None else 0 for c in col)
            ws.column_dimensions[col[0].column_letter].width = min(max(10, largura + 2), 50)


def salvar_tabelas(resultados: list):
    # Resumo (uma linha por bateria)
    linhas = []
    for r in resultados:
        df, q = r["df"], r["queda"]
        ec = df["Eficiencia_coulombica_pct"]
        ec_janela = ec.loc[(ec.index >= CICLO_INICIAL) & (ec.index <= CICLO_FINAL)]
        linhas.append({
            "Grupo": r["grupo"],
            "Bateria": r["bateria"],
            "Massa (g)": r["massa_g"],
            f"Cap. descarga ciclo {CICLO_INICIAL} (mAh/g)": q["q_ini"],
            f"Cap. descarga ciclo {CICLO_FINAL} (mAh/g)": q["q_fim"],
            f"Queda {CICLO_INICIAL}→{CICLO_FINAL} (mAh/g)": q["queda_abs"],
            f"Queda {CICLO_INICIAL}→{CICLO_FINAL} (%)": q["queda_pct"],
            f"Retenção {CICLO_INICIAL}→{CICLO_FINAL} (%)": q["retencao_pct"],
            f"EC média ciclos {CICLO_INICIAL}–{CICLO_FINAL} (%)": ec_janela.mean(),
            "EC média todos os ciclos (%)": ec.mean(),
            "Nº de ciclos": len(df),
        })
    resumo = pd.DataFrame(linhas)

    # Formato longo (completo e identificado)
    longo = pd.concat(
        [r["df"].reset_index().assign(Grupo=r["grupo"], Bateria=r["bateria"], Massa_g=r["massa_g"])
         for r in resultados],
        ignore_index=True,
    )[["Grupo", "Bateria", "Massa_g", "Ciclo", "Q_carga_mAh", "Q_descarga_mAh",
       "Cap_carga_mAh_g", "Cap_descarga_mAh_g", "Eficiencia_coulombica_pct"]]

    arquivo_xlsx = PASTA_SAIDA / "GCD_resultados.xlsx"
    with pd.ExcelWriter(arquivo_xlsx, engine="openpyxl") as w:
        resumo.to_excel(w, sheet_name="Resumo", index=False)
        tabela_larga(resultados, "Cap_descarga_mAh_g").to_excel(w, sheet_name="Cap_Descarga_mAh_g")
        tabela_larga(resultados, "Cap_carga_mAh_g").to_excel(w, sheet_name="Cap_Carga_mAh_g")
        tabela_larga(resultados, "Eficiencia_coulombica_pct").to_excel(w, sheet_name="Eficiencia_Coulombica_pct")
        longo.to_excel(w, sheet_name="Dados_Completos", index=False)
        ajustar_larguras(w)

    longo.to_csv(PASTA_SAIDA / "GCD_dados_completos.csv", index=False, sep=";", decimal=",",
                 encoding="utf-8-sig")
    resumo.to_csv(PASTA_SAIDA / "GCD_resumo.csv", index=False, sep=";", decimal=",",
                  encoding="utf-8-sig")
    return resumo, arquivo_xlsx


# =============================================================================
# PRINCIPAL
# =============================================================================
def main():
    if not RAIZ.is_dir():
        raise SystemExit(f"Diretório raiz não encontrado: {RAIZ}")

    PASTA_SAIDA.mkdir(exist_ok=True)
    pasta_fig = PASTA_SAIDA / "graficos"
    pasta_fig.mkdir(exist_ok=True)

    resultados = []
    for grupo in GRUPOS:
        pasta_grupo = achar_pasta(RAIZ, grupo)
        if pasta_grupo is None:
            print(f"[AVISO] Pasta do grupo '{grupo}' não encontrada. Ignorando.")
            continue
        baterias = sorted(
            [p for p in pasta_grupo.iterdir() if p.is_dir() and p.name.lower().startswith("bateria")],
            key=lambda p: chave_natural(p.name),
        )
        if not baterias:
            print(f"[AVISO] Nenhuma pasta 'bateria ..' em '{grupo}'.")
        for pasta_bat in baterias:
            res = processar_bateria(grupo, pasta_bat)
            if res is not None:
                grafico_bateria(res, pasta_fig)
                resultados.append(res)

    if not resultados:
        raise SystemExit("Nenhuma bateria processada.")

    grafico_comparativo(resultados, pasta_fig)
    resumo, arquivo_xlsx = salvar_tabelas(resultados)

    print("\n" + "=" * 80)
    print(f"RESUMO (queda de capacidade de descarga: descarga({CICLO_INICIAL}) -> descarga({CICLO_FINAL}))")
    print("=" * 80)
    with pd.option_context("display.max_columns", None, "display.width", 250,
                           "display.float_format", "{:.3f}".format):
        print(resumo.to_string(index=False))
    print(f"\nPlanilha:  {arquivo_xlsx}")
    print(f"Gráficos:  {pasta_fig}")


if __name__ == "__main__":
    main()
