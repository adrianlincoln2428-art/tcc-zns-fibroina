# -*- coding: utf-8 -*-
"""
gcd_capacidade.py
=================
Script único para tratar curvas de carga e descarga (GCD / "CP") de baterias
medidas no potenciostato, navegando pelos três diretórios:

    Potenciostato_15_10, Potenciostato_29_10 e Potenciostato_12_11

Estrutura esperada (os nomes dos grupos são descobertos automaticamente):

    <RAIZ>/<Potenciostato_XX_XX>/<grupo>/bateria 0N/CP/
        ...carga(2).xlsx ... descarga(101).xlsx   (Column 1 = Corrected Time (s),
                                                   Column 2 = We(1).Potential,
                                                   Column 3 = We(1).Charge)
        massa.txt                                  (se não existir, a bateria é ignorada)

Saídas (em <Potenciostato_XX_XX>/Resultados_GCD/):
    - Figuras PNG (300 DPI): capacidade de descarga e eficiência coulômbica
      vs. número de ciclos, por grupo e visão geral ("todos_os_grupos"),
      com cores consistentes entre todas as pastas.
    - GCD_resultados_<Potenciostato_XX_XX>.xlsx com as abas:
        Resumo, Capacidade_descarga, Eficiencia_coulombica, Dados_completos.

Saída combinada (em <RAIZ>/Resultados_Combinados_29_10_e_12_11/):
    - Figuras PNG (300 DPI) e arquivos .txt de legenda unindo apenas os
      resultados das pastas Potenciostato_29_10 e Potenciostato_12_11,
      usando exatamente as mesmas cores e marcadores dos grupos correspondentes
      em Potenciostato_15_10.

Uso:
    python gcd_capacidade.py
    python gcd_capacidade.py "C:\\caminho\\para\\Resultados Experimentais"

Dependências: pandas, numpy, matplotlib, openpyxl
"""

import os
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import logging
from matplotlib.colors import to_hex

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)  # silencia aviso se Arial não existir

warnings.filterwarnings("ignore", category=UserWarning, module="openpyxl")

# =============================================================================
# CONFIGURAÇÃO
# =============================================================================
RAIZ_PADRAO = (
    r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
    r"\Área de Trabalho\TCC\Resultados Experimentais"
)

DATASETS = ["Potenciostato_15_10", "Potenciostato_29_10", "Potenciostato_12_11"]
DATASETS_COMBINADOS = {"Potenciostato_29_10", "Potenciostato_12_11"}

# Ciclos usados na queda de capacidade de descarga: descarga(2) -> descarga(50)
CICLO_INICIAL = 2
CICLO_FINAL = 50
CICLO_MIN = 2
CICLO_MAX_GRAFICO = 100
MOSTRAR_LEGENDA = True

# Mantém todos os gráficos na mesma escala global (mude para False para escala automática individual)
MESMA_ESCALA_GLOBAL = True
YLIM_CAPACIDADE = None      # Ex.: (0, 250) ou None para automático global
YLIM_EFICIENCIA = None      # Ex.: (0, 110) ou None para automático global

# ---- Unidades (CONFIRA ANTES DE USAR) ---------------------------------------
# We(1).Charge: assumido em coulombs (C). Capacidade [mAh] = Q[C] / 3.6
# Use "C" ou "mAh".
UNIDADE_CARGA = "C"

# Unidade da massa em massa.txt quando o arquivo NÃO traz unidade escrita
# (seus massa.txt têm apenas o número, em gramas).
# Use "g" ou "mg". Se o txt trouxer "mg"/"g"/"ug", a unidade do txt prevalece.
UNIDADE_MASSA_PADRAO = "g"
# -----------------------------------------------------------------------------

DPI = 300
FONTE = "Arial"
TAMANHO_FONTE = 12
LARGURA_EIXOS = 1.5

CORES_BATERIA = {1: "#1f77b4", 2: "#d62728", 3: "#2ca02c"}   # bateria 01/02/03 (gráfico individual do grupo)
MARCADORES_BATERIA = {1: "o", 2: "s", 3: "^"}
CORES_GRUPO = plt.get_cmap("tab10").colors                    # visão geral (até 10 grupos; >10 usa tab20)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [FONTE, "Liberation Sans", "DejaVu Sans"],
    "font.size": TAMANHO_FONTE,
    "axes.labelsize": TAMANHO_FONTE,
    "axes.labelweight": "bold",
    "axes.linewidth": LARGURA_EIXOS,
    "xtick.labelsize": TAMANHO_FONTE,
    "ytick.labelsize": TAMANHO_FONTE,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.width": LARGURA_EIXOS,
    "ytick.major.width": LARGURA_EIXOS,
    "savefig.dpi": DPI,
})

RE_ARQUIVO = re.compile(
    r"(?P<tipo>descarga|carga)\s*(?:\((?P<n>\d+)\))?\s*\.xlsx$", re.IGNORECASE
)
RE_BATERIA = re.compile(r"^bateria\s*0*(\d+)$", re.IGNORECASE)


# =============================================================================
# UTILIDADES DE NAVEGAÇÃO
# =============================================================================
def resolver_raiz(arg):
    """Aceita caminho Windows; se rodando em Linux/WSL, tenta /mnt/<drive>/..."""
    caminho = arg or RAIZ_PADRAO
    candidatos = [Path(caminho)]
    if os.name != "nt" and re.match(r"^[A-Za-z]:[\\/]", caminho):
        drive = caminho[0].lower()
        resto = caminho[3:].replace("\\", "/")
        candidatos.append(Path("/mnt") / drive / resto)
    for c in candidatos:
        if c.is_dir():
            return c
    return None


def subpasta_ci(pasta, nome):
    """Subpasta cujo nome coincide com `nome` ignorando maiúsculas/minúsculas."""
    if not pasta.is_dir():
        return None
    for p in pasta.iterdir():
        if p.is_dir() and p.name.lower() == nome.lower():
            return p
    return None


def arquivo_ci(pasta, nome):
    if pasta is None or not pasta.is_dir():
        return None
    for p in pasta.iterdir():
        if p.is_file() and p.name.lower() == nome.lower():
            return p
    return None


def listar_baterias(pasta_grupo):
    """Retorna [(numero, Path)] das pastas 'bateria 0N' ordenadas por número."""
    out = []
    for p in pasta_grupo.iterdir():
        if p.is_dir():
            m = RE_BATERIA.match(p.name.strip())
            if m:
                out.append((int(m.group(1)), p))
    return sorted(out)


def listar_grupos(pasta_dataset):
    """Grupos = subpastas que contêm ao menos uma pasta 'bateria 0N'."""
    grupos = []
    for p in sorted(pasta_dataset.iterdir()):
        if p.is_dir() and listar_baterias(p):
            grupos.append(p)
    return grupos


def slug(texto):
    return re.sub(r"[^0-9A-Za-z]+", "_", texto).strip("_")


def chave_grupo(nome):
    """Normaliza o nome do grupo para garantir correspondência exata de cor entre pastas."""
    return re.sub(r"[\s_\-]+", "", nome.strip().lower())


# =============================================================================
# LEITURA DE DADOS
# =============================================================================
def ler_massa_em_g(arq_massa):
    """Lê massa.txt e devolve (massa_em_g, descricao_para_log)."""
    texto = arq_massa.read_text(encoding="utf-8", errors="ignore")
    m = re.search(r"([-+]?\d+(?:[.,]\d+)?)\s*(mg|µg|μg|ug|g)?\b", texto, re.IGNORECASE)
    if not m:
        raise ValueError(f"nenhum número encontrado em {arq_massa.name}")
    valor = float(m.group(1).replace(",", "."))
    unidade = (m.group(2) or UNIDADE_MASSA_PADRAO).lower()
    fator = {"g": 1.0, "mg": 1e-3, "ug": 1e-6, "µg": 1e-6, "μg": 1e-6}[unidade]
    origem = "do txt" if m.group(2) else "padrão do script"
    return valor * fator, f"{valor:g} {unidade} ({origem})"


def capacidade_mAh(arq_xlsx):
    """Capacidade (mAh) = amplitude da coluna 3 (We(1).Charge) do arquivo."""
    df = pd.read_excel(arq_xlsx, header=None, usecols=[0, 1, 2], engine="openpyxl")
    df = df.apply(pd.to_numeric, errors="coerce").dropna()   # descarta linhas de cabeçalho
    if df.empty:
        raise ValueError("sem dados numéricos")
    q = df.iloc[:, 2].to_numpy(dtype=float)
    delta = float(np.nanmax(q) - np.nanmin(q))
    return delta / 3.6 if UNIDADE_CARGA.upper() == "C" else delta


def mapear_arquivos(pasta_cp):
    """{('carga'|'descarga', ciclo): Path} + lista de .xlsx não reconhecidos."""
    mapa, nao_reconhecidos = {}, []
    for f in sorted(pasta_cp.iterdir()):
        if not f.is_file() or f.suffix.lower() != ".xlsx" or f.name.startswith("~$"):
            continue
        m = RE_ARQUIVO.search(f.name)
        if not m:
            nao_reconhecidos.append(f.name)
            continue
        tipo = m.group("tipo").lower()
        ciclo = int(m.group("n")) if m.group("n") else 1
        if ciclo < CICLO_MIN:
            continue
        mapa[(tipo, ciclo)] = f
    return mapa, nao_reconhecidos


def processar_bateria(dataset, grupo, num_bat, pasta_bat):
    """Devolve (DataFrame por ciclo, dict-resumo) ou (None, None) se ignorada."""
    rotulo = f"{dataset} | {grupo} | bateria {num_bat:02d}"
    pasta_cp = subpasta_ci(pasta_bat, "CP")
    if pasta_cp is None:
        print(f"  [ignorada] {rotulo}: subpasta 'CP' não encontrada.")
        return None, None

    arq_massa = arquivo_ci(pasta_cp, "massa.txt") or arquivo_ci(pasta_bat, "massa.txt")
    if arq_massa is None:
        print(f"  [ignorada] {rotulo}: 'massa.txt' não encontrado.")
        return None, None
    try:
        massa_g, massa_desc = ler_massa_em_g(arq_massa)
    except Exception as e:
        print(f"  [ignorada] {rotulo}: erro ao ler massa.txt ({e}).")
        return None, None
    if massa_g <= 0:
        print(f"  [ignorada] {rotulo}: massa inválida ({massa_desc}).")
        return None, None

    mapa, nao_rec = mapear_arquivos(pasta_cp)
    ciclos = sorted({c for (_, c) in mapa})
    if not ciclos:
        print(f"  [ignorada] {rotulo}: nenhum arquivo carga/descarga(N).xlsx em CP.")
        if nao_rec:
            print(f"      .xlsx não reconhecidos (ex.: {nao_rec[:3]})")
        return None, None

    linhas = []
    for c in ciclos:
        q_c = q_d = np.nan
        for tipo in ("carga", "descarga"):
            f = mapa.get((tipo, c))
            if f is None:
                continue
            try:
                q = capacidade_mAh(f) / massa_g          # mAh/g
            except Exception as e:
                print(f"    [aviso] {f.name}: {e}")
                continue
            if tipo == "carga":
                q_c = q
            else:
                q_d = q
        ce = 100.0 * q_d / q_c if (np.isfinite(q_c) and q_c > 0 and np.isfinite(q_d)) else np.nan
        linhas.append({
            "Dataset": dataset, "Grupo": grupo, "Bateria": f"bateria {num_bat:02d}",
            "Ciclo": c, "Cap_carga (mAh/g)": q_c, "Cap_descarga (mAh/g)": q_d,
            "Eficiencia_coulombica (%)": ce,
        })
    df = pd.DataFrame(linhas)

    def cap_desc(ciclo):
        v = df.loc[df["Ciclo"] == ciclo, "Cap_descarga (mAh/g)"]
        return float(v.iloc[0]) if len(v) and np.isfinite(v.iloc[0]) else np.nan

    q0, q1 = cap_desc(CICLO_INICIAL), cap_desc(CICLO_FINAL)
    queda = q0 - q1
    queda_pct = 100.0 * queda / q0 if np.isfinite(queda) and q0 > 0 else np.nan
    ce_med = df["Eficiencia_coulombica (%)"].mean()

    resumo = {
        "Dataset": dataset, "Grupo": grupo, "Bateria": f"bateria {num_bat:02d}",
        "Massa usada": massa_desc,
        f"Cap. descarga({CICLO_INICIAL}) (mAh/g)": q0,
        f"Cap. descarga({CICLO_FINAL}) (mAh/g)": q1,
        f"Queda {CICLO_INICIAL}->{CICLO_FINAL} (mAh/g)": queda,
        f"Queda {CICLO_INICIAL}->{CICLO_FINAL} (%)": queda_pct,
        "Eficiência coulômbica média (%)": ce_med,
        "N ciclos com descarga": int(df["Cap_descarga (mAh/g)"].notna().sum()),
    }
    print(f"  [ok] {rotulo}: massa {massa_desc}; {len(df)} ciclos; "
          f"queda {CICLO_INICIAL}->{CICLO_FINAL} = "
          f"{queda:.3f} mAh/g ({queda_pct:.2f} %); CE média = {ce_med:.2f} %"
          if np.isfinite(queda) else
          f"  [ok] {rotulo}: massa {massa_desc}; {len(df)} ciclos; "
          f"queda {CICLO_INICIAL}->{CICLO_FINAL} indisponível "
          f"(falta descarga({CICLO_INICIAL}) ou descarga({CICLO_FINAL}))")
    if nao_rec:
        print(f"      [aviso] {len(nao_rec)} .xlsx não reconhecidos em CP "
              f"(ex.: {nao_rec[:3]}) — não entraram no cálculo.")
    return df, resumo


# =============================================================================
# MAPA GLOBAL DE CORES, ESCALA GLOBAL E FIGURAS
# =============================================================================
def construir_mapa_cores_grupos(todos_dfs):
    """
    Mapeia cada nome de grupo normalizado para uma cor fixa global, garantindo
    que o mesmo grupo (ex.: '0 min') tenha exatamente a mesma cor em
    Potenciostato_15_10 e no gráfico combinado (29_10 + 12_11).
    """
    chaves_ordenadas = []
    vistas = set()
    for ds in DATASETS:
        dfs_grupo = todos_dfs.get(ds, {})
        for grupo in sorted(dfs_grupo.keys(), key=lambda s: s.lower()):
            chave = chave_grupo(grupo)
            if chave not in vistas:
                vistas.add(chave)
                chaves_ordenadas.append((chave, grupo))

    paleta = CORES_GRUPO if len(chaves_ordenadas) <= len(CORES_GRUPO) else plt.get_cmap("tab20").colors
    mapa_cores = {}
    nomes_ref = {}
    for i, (chave, nome_original) in enumerate(chaves_ordenadas):
        mapa_cores[chave] = paleta[i % len(paleta)]
        nomes_ref[chave] = nome_original
    return mapa_cores, nomes_ref


def calcular_limites_globais(todos_dfs_por_dataset):
    """Calcula xlim e ylim globais considerando todos os dados até CICLO_MAX_GRAFICO."""
    dfs_filtrados = []
    for dfs_grupo in todos_dfs_por_dataset.values():
        for dfs_bat in dfs_grupo.values():
            for df in dfs_bat.values():
                d = df[df["Ciclo"] <= CICLO_MAX_GRAFICO]
                if not d.empty:
                    dfs_filtrados.append(d)

    if not dfs_filtrados:
        return (0, CICLO_MAX_GRAFICO), None, None

    df_total = pd.concat(dfs_filtrados, ignore_index=True)

    c_min = df_total["Ciclo"].min()
    c_max = min(df_total["Ciclo"].max(), CICLO_MAX_GRAFICO)
    margem_x = max((c_max - c_min) * 0.03, 1.0)
    xlim = (max(0, c_min - margem_x), c_max + margem_x)

    def _limites_y(serie, manual):
        if manual is not None:
            return manual
        vals = serie.dropna()
        if vals.empty:
            return None
        vmin, vmax = float(vals.min()), float(vals.max())
        margem = (vmax - vmin) * 0.05 if vmin != vmax else (abs(vmax) * 0.1 if vmax != 0 else 1.0)
        y_inf = max(0.0, vmin - margem) if vmin >= 0 else (vmin - margem)
        return (y_inf, vmax + margem)

    ylim_cap = _limites_y(df_total["Cap_descarga (mAh/g)"], YLIM_CAPACIDADE)
    ylim_ce = _limites_y(df_total["Eficiencia_coulombica (%)"], YLIM_EFICIENCIA)
    return xlim, ylim_cap, ylim_ce


def _formatar_eixo(ax, ylabel, xlim=None, ylim=None):
    ax.set_xlabel("Número de ciclos", fontweight="bold")
    ax.set_ylabel(ylabel, fontweight="bold")
    if xlim is not None:
        ax.set_xlim(xlim)
    if ylim is not None:
        ax.set_ylim(ylim)
    ax.tick_params(direction="in", width=LARGURA_EIXOS, labelsize=TAMANHO_FONTE)
    for lab in ax.get_xticklabels() + ax.get_yticklabels():
        lab.set_fontname(FONTE)


def plotar(curvas, coluna, ylabel, arquivo_png, arquivo_legenda, titulo_legenda, xlim=None, ylim=None):
    """curvas: lista de (rotulo, df, cor, marcador) ou (rotulo, df, cor, marcador, linestyle)."""
    fig, ax = plt.subplots(figsize=(6, 4.5))
    mapa = []
    for item in curvas:
        if len(item) == 5:
            rotulo, df, cor, marc, estilo = item
        else:
            rotulo, df, cor, marc = item
            estilo = "-"
        d = df.dropna(subset=[coluna]).sort_values("Ciclo")
        d = d[d["Ciclo"] <= CICLO_MAX_GRAFICO]
        if d.empty:
            continue
        ax.plot(d["Ciclo"], d[coluna], marker=marc, markersize=3.5, linewidth=1.2,
                linestyle=estilo, color=cor, markerfacecolor=cor, clip_on=False, label=rotulo)
        mapa.append((rotulo, to_hex(cor), marc, estilo))

    if xlim is None:
        ax.set_xlim(right=min(ax.get_xlim()[1], CICLO_MAX_GRAFICO))
    if MOSTRAR_LEGENDA and mapa:
        n = len(mapa)
        ax.legend(loc="best", frameon=False, handlelength=1.5,
                  fontsize=TAMANHO_FONTE if n <= 4 else 9,
                  ncol=1 if n <= 6 else 2)
    _formatar_eixo(ax, ylabel, xlim=xlim, ylim=ylim)
    fig.tight_layout()
    fig.savefig(arquivo_png, dpi=DPI)
    plt.close(fig)

    with open(arquivo_legenda, "w", encoding="utf-8") as fh:
        fh.write(f"{titulo_legenda}\n")
        for rotulo, cor, marc, estilo in mapa:
            fh.write(f"  {rotulo}: cor {cor}, marcador '{marc}', linha '{estilo}'\n")
    print(f"    Figura: {arquivo_png.name}")
    for rotulo, cor, marc, estilo in mapa:
        print(f"      - {rotulo}: cor {cor}, marcador '{marc}', linha '{estilo}'")


def gerar_figuras(dataset, dfs_por_grupo, pasta_saida, mapa_cores_grupo, xlim=None, ylim_cap=None, ylim_ce=None):
    col_cap = "Cap_descarga (mAh/g)"
    col_ce = "Eficiencia_coulombica (%)"
    lab_cap = "Capacidade específica de descarga (mAh g$^{-1}$)"
    lab_ce = "Eficiência coulômbica (%)"

    # Uma figura por grupo (cores = bateria)
    for grupo in sorted(dfs_por_grupo.keys(), key=lambda s: s.lower()):
        dfs = dfs_por_grupo[grupo]
        curvas = []
        for num_bat, df in sorted(dfs.items()):
            curvas.append((f"bateria {num_bat:02d}", df,
                           CORES_BATERIA.get(num_bat, "k"),
                           MARCADORES_BATERIA.get(num_bat, "o")))
        base = f"{dataset}__{slug(grupo)}"
        print(f"  Grupo '{grupo}':")
        plotar(curvas, col_cap, lab_cap, pasta_saida / f"{base}__capacidade_descarga.png",
               pasta_saida / f"{base}__capacidade_descarga_curvas.txt",
               f"{dataset} | {grupo} | capacidade de descarga", xlim=xlim, ylim=ylim_cap)
        plotar(curvas, col_ce, lab_ce, pasta_saida / f"{base}__eficiencia_coulombica.png",
               pasta_saida / f"{base}__eficiencia_coulombica_curvas.txt",
               f"{dataset} | {grupo} | eficiência coulômbica", xlim=xlim, ylim=ylim_ce)

    # Visão geral do conjunto (sempre gerada para Potenciostato_15_10 ou quando houver >1 grupo)
    if len(dfs_por_grupo) > 1 or dataset == "Potenciostato_15_10":
        curvas = []
        for grupo in sorted(dfs_por_grupo.keys(), key=lambda s: s.lower()):
            dfs = dfs_por_grupo[grupo]
            cor = mapa_cores_grupo[chave_grupo(grupo)]
            for num_bat, df in sorted(dfs.items()):
                curvas.append((f"{grupo} / bateria {num_bat:02d}", df, cor,
                               MARCADORES_BATERIA.get(num_bat, "o"), "-"))
        base = f"{dataset}__todos_os_grupos"
        print("  Visão geral (cor global = grupo; marcador = bateria):")
        plotar(curvas, col_cap, lab_cap, pasta_saida / f"{base}__capacidade_descarga.png",
               pasta_saida / f"{base}__capacidade_descarga_curvas.txt",
               f"{dataset} | todos os grupos | capacidade de descarga", xlim=xlim, ylim=ylim_cap)
        plotar(curvas, col_ce, lab_ce, pasta_saida / f"{base}__eficiencia_coulombica.png",
               pasta_saida / f"{base}__eficiencia_coulombica_curvas.txt",
               f"{dataset} | todos os grupos | eficiência coulômbica", xlim=xlim, ylim=ylim_ce)


def gerar_figuras_combinadas(dfs_combinados, pasta_saida, mapa_cores_grupo, xlim=None, ylim_cap=None, ylim_ce=None):
    """
    Gera figuras 'todos_os_grupos' unindo Potenciostato_29_10 e Potenciostato_12_11,
    usando exatamente o mesmo mapa global de cores e marcadores de Potenciostato_15_10.
    """
    col_cap = "Cap_descarga (mAh/g)"
    col_ce = "Eficiencia_coulombica (%)"
    lab_cap = "Capacidade específica de descarga (mAh g$^{-1}$)"
    lab_ce = "Eficiência coulômbica (%)"

    curvas = []
    ocorrencias_grupo = {}

    for ds in DATASETS:
        if ds not in dfs_combinados:
            continue
        grupos = dfs_combinados[ds]
        tag_data = ds.replace("Potenciostato_", "")
        for grupo in sorted(grupos.keys(), key=lambda s: s.lower()):
            dfs = grupos[grupo]
            chave = chave_grupo(grupo)
            cor = mapa_cores_grupo[chave]

            # Se o mesmo grupo existir nas duas datas (29_10 e 12_11), mantém a mesma cor
            # e diferencia a segunda ocorrência por linha tracejada para facilitar a leitura.
            n_vez = ocorrencias_grupo.get(chave, 0)
            ocorrencias_grupo[chave] = n_vez + 1
            estilo = "-" if n_vez == 0 else "--"

            for num_bat, df in sorted(dfs.items()):
                rotulo = f"[{tag_data}] {grupo} / bateria {num_bat:02d}"
                curvas.append((rotulo, df, cor, MARCADORES_BATERIA.get(num_bat, "o"), estilo))

    if curvas:
        base = "Combinado_29_10_e_12_11__todos_os_grupos"
        print("\n" + "=" * 78)
        print("Gerando visão geral combinada (29_10 + 12_11) com cores sincronizadas...")
        plotar(curvas, col_cap, lab_cap,
               pasta_saida / f"{base}__capacidade_descarga.png",
               pasta_saida / f"{base}__capacidade_descarga_curvas.txt",
               "29_10 + 12_11 | todos os grupos | capacidade de descarga",
               xlim=xlim, ylim=ylim_cap)
        plotar(curvas, col_ce, lab_ce,
               pasta_saida / f"{base}__eficiencia_coulombica.png",
               pasta_saida / f"{base}__eficiencia_coulombica_curvas.txt",
               "29_10 + 12_11 | todos os grupos | eficiência coulômbica",
               xlim=xlim, ylim=ylim_ce)


# =============================================================================
# TABELAS
# =============================================================================
def salvar_excel(dataset, resumos, dados, pasta_saida):
    df_res = pd.DataFrame(resumos)
    df_all = pd.concat(dados, ignore_index=True)
    df_all["Coluna"] = df_all["Grupo"] + " | " + df_all["Bateria"]
    cap = df_all.pivot_table(index="Ciclo", columns="Coluna",
                             values="Cap_descarga (mAh/g)", aggfunc="first")
    ce = df_all.pivot_table(index="Ciclo", columns="Coluna",
                            values="Eficiencia_coulombica (%)", aggfunc="first")
    destino = pasta_saida / f"GCD_resultados_{dataset}.xlsx"
    with pd.ExcelWriter(destino, engine="openpyxl") as xw:
        df_res.to_excel(xw, sheet_name="Resumo", index=False)
        cap.to_excel(xw, sheet_name="Capacidade_descarga")
        ce.to_excel(xw, sheet_name="Eficiencia_coulombica")
        df_all.drop(columns="Coluna").to_excel(xw, sheet_name="Dados_completos", index=False)
        for ws in xw.book.worksheets:
            for col in ws.columns:
                largura = max(len(str(c.value)) if c.value is not None else 0 for c in col)
                ws.column_dimensions[col[0].column_letter].width = min(largura + 2, 45)
            ws.freeze_panes = "A2"
    print(f"  Tabelas: {destino.name}")
    return df_res


# =============================================================================
# PRINCIPAL
# =============================================================================
def ler_dataset(raiz, dataset):
    """Lê todos os dados de um dataset e salva o Excel correspondente."""
    pasta = raiz / dataset
    print("\n" + "=" * 78)
    print(f"{dataset}")
    print("=" * 78)
    if not pasta.is_dir():
        print(f"  [pulado] diretório não encontrado: {pasta}")
        return None, None

    grupos = listar_grupos(pasta)
    if not grupos:
        print("  [pulado] nenhuma pasta com subpastas 'bateria 0N' encontrada.")
        return None, None
    print("  Grupos encontrados: " + ", ".join(g.name for g in grupos))

    dfs_por_grupo, resumos, dados = {}, [], []
    for pasta_grupo in grupos:
        print(f"\n Grupo: {pasta_grupo.name}")
        for num_bat, pasta_bat in listar_baterias(pasta_grupo):
            df, resumo = processar_bateria(dataset, pasta_grupo.name, num_bat, pasta_bat)
            if df is None:
                continue
            dfs_por_grupo.setdefault(pasta_grupo.name, {})[num_bat] = df
            resumos.append(resumo)
            dados.append(df)

    if not dados:
        print("  Nenhuma bateria processada neste diretório.")
        return None, None

    pasta_saida = pasta / "Resultados_GCD"
    pasta_saida.mkdir(exist_ok=True)
    df_res = salvar_excel(dataset, resumos, dados, pasta_saida)
    return df_res, dfs_por_grupo


def main():
    raiz = resolver_raiz(sys.argv[1] if len(sys.argv) > 1 else None)
    if raiz is None:
        print("Diretório raiz não encontrado. Passe o caminho como argumento ou "
              "ajuste RAIZ_PADRAO no início do script.")
        sys.exit(1)
    print(f"Raiz: {raiz}")
    print(f"Unidade da carga: {UNIDADE_CARGA} | massa sem unidade no txt: {UNIDADE_MASSA_PADRAO}")

    # 1ª Etapa: leitura de todos os datasets e exportação dos Excels
    resumos = []
    todos_dfs = {}

    for ds in DATASETS:
        r, dfs_grupo = ler_dataset(raiz, ds)
        if r is not None:
            resumos.append(r)
        if dfs_grupo:
            todos_dfs[ds] = dfs_grupo

    if not todos_dfs:
        print("\nNenhum dado válido encontrado para gerar figuras.")
        return

    # 2ª Etapa: mapa global de cores por grupo + limites globais de escala
    mapa_cores_grupo, nomes_ref = construir_mapa_cores_grupos(todos_dfs)
    print("\n" + "=" * 78)
    print("Mapa global de cores por grupo (idêntico entre todas as pastas):")
    for chave, cor in mapa_cores_grupo.items():
        print(f"  - {nomes_ref[chave]}: {to_hex(cor)}")

    if MESMA_ESCALA_GLOBAL:
        xlim, ylim_cap, ylim_ce = calcular_limites_globais(todos_dfs)
        print("\nEscala global definida para todos os gráficos:")
        print(f"  Eixo X (Ciclos): ({xlim[0]:.2f}, {xlim[1]:.2f})")
        if ylim_cap:
            print(f"  Eixo Y (Capacidade): ({ylim_cap[0]:.2f}, {ylim_cap[1]:.2f}) mAh/g")
        if ylim_ce:
            print(f"  Eixo Y (Eficiência): ({ylim_ce[0]:.2f}, {ylim_ce[1]:.2f}) %")
    else:
        xlim, ylim_cap, ylim_ce = None, YLIM_CAPACIDADE, YLIM_EFICIENCIA
    print("=" * 78)

    # 3ª Etapa: geração de todas as figuras com as mesmas cores e escala
    for ds in DATASETS:
        if ds not in todos_dfs:
            continue
        print(f"\nGerando figuras de {ds}...")
        pasta_saida = raiz / ds / "Resultados_GCD"
        gerar_figuras(ds, todos_dfs[ds], pasta_saida, mapa_cores_grupo,
                      xlim=xlim, ylim_cap=ylim_cap, ylim_ce=ylim_ce)

    dfs_combinados = {ds: todos_dfs[ds] for ds in DATASETS if ds in DATASETS_COMBINADOS and ds in todos_dfs}
    if dfs_combinados:
        pasta_saida_comb = raiz / "Resultados_Combinados_29_10_e_12_11"
        pasta_saida_comb.mkdir(exist_ok=True)
        gerar_figuras_combinadas(dfs_combinados, pasta_saida_comb, mapa_cores_grupo,
                                 xlim=xlim, ylim_cap=ylim_cap, ylim_ce=ylim_ce)

    if resumos:
        pd.set_option("display.width", 200, "display.max_columns", None)
        print("\n" + "=" * 78)
        print(f"RESUMO GERAL — queda da capacidade de descarga "
              f"(descarga({CICLO_INICIAL}) -> descarga({CICLO_FINAL}))")
        print("=" * 78)
        cols = ["Dataset", "Grupo", "Bateria",
                f"Queda {CICLO_INICIAL}->{CICLO_FINAL} (mAh/g)",
                f"Queda {CICLO_INICIAL}->{CICLO_FINAL} (%)",
                "Eficiência coulômbica média (%)"]
        print(pd.concat(resumos, ignore_index=True)[cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
