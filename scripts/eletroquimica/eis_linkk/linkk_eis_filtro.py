#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Parte 1 - Filtro por reprodutibilidade (Lin-KK) dos espectros de EIS.

Fluxo, para cada bateria de cada pasta de interesse:
  1. Entra na subpasta "EIS" e localiza o arquivo .xlsx;
  2. Le Z' (Column 1), -Z'' (Column 2) e a frequencia;
  3. Roda o teste Lin-KK (Schonleber et al., 2014) com parametros FIXOS
     (os mesmos para todos os arquivos);
  4. Descarta os pontos com |residuo| > LIMITE_RESIDUO (2 %; parte real OU imaginaria);
  5. Conta quantas baterias "passaram" por pasta e salva tudo.

Uso:
    pip install impedance pandas openpyxl matplotlib numpy
    python linkk_eis_filtro.py                 # usa ROOT definido abaixo
    python linkk_eis_filtro.py "C:\\caminho\\Potenciostato_15_10"

Saidas (em <ROOT>/resultados_linkk/):
    resultados_linkk.xlsx         -> planilha com todas as abas (abrir primeiro)
    resumo_por_pasta.csv          -> contagem de aprovadas por pasta
    resumo_por_bateria.csv        -> detalhe por bateria
    xlsx_com_frequencia/*.xlsx    -> copias dos dados com a 3a coluna (frequencia)
    espectros_filtrados/*.csv     -> pontos de cada espectro com residuos e flag
    figuras/*.png                 -> Nyquist + residuos por bateria + resumo
    parametros_linkk.json         -> parametros usados (reprodutibilidade)
    log.txt                       -> avisos e erros
"""

import contextlib
import io
import json
import re
import sys
import unicodedata
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from impedance.validation import linKK
from impedance.models.circuits.elements import circuit_elements
from openpyxl.styles import Font

# Compatibilidade NumPy >= 2: o repr de np.float64 vira "np.float64(...)" e o
# impedance.py (v1.7.x) avalia esse texto com eval() sem conhecer "np".
circuit_elements.setdefault("np", np)

# =============================================================================
# CONFIGURACAO
# =============================================================================
ROOT = Path(
    r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
    r"\Área de Trabalho\TCC\Resultados Experimentais\Potenciostato_15_10"
)

# Pastas de interesse e baterias a usar em cada uma
GRUPOS = {
    "0 min - estabilizado": ["bateria 01", "bateria 03", "bateria 04"],
    "30 min": ["bateria 01", "bateria 02", "bateria 03"],
    "1 h": ["bateria 01", "bateria 02", "bateria 03"],
    "GO": ["bateria 01", "bateria 02", "bateria 03"],
}

# --- Colunas do .xlsx (indices base 0) --------------------------------------
COL_ZRE = 0          # Column 1 = Z'
COL_NEG_ZIM = 1      # Column 2 = -Z''
# ATENCAO: o Lin-KK precisa da frequencia. Voce nao informou em que coluna ela
# esta; assumi "Column 3". Se o cabecalho tiver "freq"/"Hz", ele e detectado
# automaticamente. Ajuste aqui se necessario.
COL_FREQ = 2

# Os arquivos NAO tem coluna de frequencia. A coluna e reconstruida a partir do
# protocolo: varredura logaritmica por "pontos por decada" (p), de f_max a f_min:
#       f_k = f_max * 10**(-k/p),  k = 0, 1, ..., N-1
# com N = floor(p * log10(f_max/f_min)) + 1 (ou round, se o equipamento arredondar).
# Se "pts_por_decada" for None, p e inferido do numero de linhas de cada arquivo
# (e o script para com erro se nenhum p inteiro for compativel com N).
# Se um dia houver coluna real de frequencia, use FREQ_GRID = None.
FREQ_GRID = dict(
    f_max=1e6,              # 1 MHz
    f_min=0.05,             # 50 mHz
    pts_por_decada=None,    # ex.: 10  (None = inferir)
    ordem="decrescente",    # ordem das linhas no arquivo: do maior f ao menor f
)

# --- Parametros do Lin-KK (IGUAIS para todos os arquivos) -------------------
# c = mu_crit do criterio de Schonleber et al. (2014). O valor original
# sugerido (0,85) pode parar cedo demais por flutuacao de mu e SUBAJUSTAR,
# reprovando espectros validos (Yrjana & Bobacka, 2024, Sec. 3.1.1). Por isso
# o valor principal aqui e 0,7; a analise de sensibilidade (SENS_C) mostra
# quanto a contagem de aprovadas depende dessa escolha.
LINKK = dict(
    c=0.7,
    max_M=50,           # numero maximo de elementos RC
    fit_type="complex", # ajuste simultaneo de Re e Im (Eq. 14 de Schonleber)
    add_cap=True,       # capacitor em serie (impedance.py ja inclui L em serie)
)
SENS_C = [0.85, 0.7, 0.5]   # valores de c para o teste de sensibilidade

# --- Criterios de filtragem / aprovacao -------------------------------------
LIMITE_RESIDUO = 0.02   # 0.02 = 2 % (0.01 = 1 %). Ponto descartado se |res_Re| ou |res_Im| > limite
FRACAO_MIN_MANTIDA = 0.80   # aprovada "apos filtro" se >= 80 % dos pontos ficam
MIN_PONTOS = 10             # e se restam pelo menos N pontos (ajuste de Randles)

REFERENCIAS = [
    ("Schonleber, M.; Klotz, D.; Ivers-Tiffee, E. A Method for Improving the "
     "Robustness of linear Kramers-Kronig Validity Tests. Electrochimica Acta "
     "131, 20-27 (2014). doi:10.1016/j.electacta.2014.01.034",
     "Metodo Lin-KK: modelo Rs + M elementos RC, criterio mu < c (c = 0,85), "
     "ajuste complexo, residuos relativos a |Z|."),
    ("Boukamp, B. A. A Linear Kronig-Kramers Transform Test for Immittance Data "
     "Validation. J. Electrochem. Soc. 142, 1885-1894 (1995). "
     "doi:10.1149/1.2044210",
     "Teste linear original (circuito de Voigt) no qual o Lin-KK se baseia."),
    ("Murbach, M. D.; Gerwe, B.; Dawson-Elli, N.; Tsui, L.-k. impedance.py: A "
     "Python package for electrochemical impedance analysis. J. Open Source "
     "Softw. 5(52), 2349 (2020). doi:10.21105/joss.02349",
     "Implementacao usada neste script (impedance.validation.linKK)."),
    ("Yrjana, V.; Bobacka, J. Methods for automating and improving the "
     "robustness of linear Kramers-Kronig tests for the purposes of validating "
     "immittance spectra. Electrochimica Acta 504, 144951 (2024). "
     "doi:10.1016/j.electacta.2024.144951",
     "Revisao recente sobre escolha automatica de parametros do Lin-KK."),
]

# =============================================================================
# FUNCOES AUXILIARES
# =============================================================================
LOG = []


def log(msg):
    print(msg)
    LOG.append(msg)


def _norm(txt):
    """Normaliza nome de pasta: minusculas, sem acento, travessoes -> '-'."""
    txt = unicodedata.normalize("NFKD", str(txt))
    txt = "".join(ch for ch in txt if not unicodedata.combining(ch))
    txt = txt.replace("\u2013", "-").replace("\u2014", "-").casefold()
    return re.sub(r"\s+", " ", txt).strip()


def achar_pasta(pai, nome):
    """Acha subpasta de `pai` cujo nome bate com `nome` (tolerante)."""
    if not pai or not pai.is_dir():
        return None
    alvo = _norm(nome)
    for p in pai.iterdir():
        if p.is_dir() and _norm(p.name) == alvo:
            return p
    return None


def achar_xlsx(pasta_eis):
    arqs = sorted(
        p for p in pasta_eis.iterdir()
        if p.is_file() and p.suffix.lower() == ".xlsx" and not p.name.startswith("~$")
    )
    if not arqs:
        return None, "nenhum .xlsx encontrado na pasta EIS"
    aviso = None
    if len(arqs) > 1:
        aviso = (f"{len(arqs)} arquivos .xlsx em {pasta_eis}; usando "
                 f"'{arqs[0].name}' (ordem alfabetica)")
    return arqs[0], aviso


def grade_freq(n):
    """Frequencias (Hz) para n linhas, varredura log por pontos/decada."""
    fmax, fmin = FREQ_GRID["f_max"], FREQ_GRID["f_min"]
    dec = np.log10(fmax / fmin)

    def n_esperado(q, regra):
        return (int(np.floor(q * dec + 1e-9)) if regra == "floor"
                else int(np.round(q * dec))) + 1

    p = FREQ_GRID.get("pts_por_decada")
    if p is None:
        cands = [(q, r) for r in ("floor", "round") for q in range(1, 301)
                 if n_esperado(q, r) == n]
        if not cands:
            raise ValueError(
                f"{n} linhas nao correspondem a nenhum numero inteiro de pontos "
                f"por decada para {dec:.3f} decadas ({fmax:g} a {fmin:g} Hz). "
                f"Arquivo com pontos removidos/extras ou faixa diferente?")
        p = cands[0][0]
    elif n not in (n_esperado(p, "floor"), n_esperado(p, "round")):
        raise ValueError(
            f"p = {p} pontos/decada esperaria {n_esperado(p, 'floor')} linhas, "
            f"mas o arquivo tem {n}.")
    f = fmax * 10.0 ** (-np.arange(n) / p)
    if FREQ_GRID.get("ordem", "decrescente") == "crescente":
        f = f[::-1]
    return f, p


def ler_eis(caminho):
    """Retorna DataFrame com f, zre, neg_zim (ordenado por f decrescente)."""
    raw = pd.read_excel(caminho, sheet_name=0, header=None)
    num = raw.apply(pd.to_numeric, errors="coerce")

    # Cabecalho (se a 1a linha nao for numerica)
    cab = None
    if num.iloc[0].isna().any():
        cab = raw.iloc[0].astype(str).str.lower().tolist()

    col_f = COL_FREQ
    if cab is not None:
        for i, h in enumerate(cab):
            if "freq" in h or h.strip() in ("hz", "f", "f (hz)"):
                col_f = i
                break

    usar_grade = FREQ_GRID is not None
    if not usar_grade and (col_f >= raw.shape[1] or num.iloc[:, col_f].isna().all()):
        raise ValueError(
            "sem coluna de frequencia. Ajuste COL_FREQ ou defina FREQ_GRID "
            "(f_max, f_min) no topo do script."
        )
    if max(COL_ZRE, COL_NEG_ZIM) >= raw.shape[1]:
        raise ValueError("arquivo precisa ter ao menos 2 colunas (Z' e -Z'').")

    df = pd.DataFrame({
        "zre": num.iloc[:, COL_ZRE],
        "neg_zim": num.iloc[:, COL_NEG_ZIM],
    })
    if usar_grade:
        df = df.dropna().reset_index(drop=True)
        f, p_grade = grade_freq(len(df))
        df.insert(0, "f", f)
    else:
        df.insert(0, "f", num.iloc[:, col_f])
        df = df.dropna()
    df = df[(df["f"] > 0)].sort_values("f", ascending=False).reset_index(drop=True)
    if usar_grade:
        df.attrs["pts_por_decada"] = p_grade
    return df


def rodar_linkk(df, c=None):
    f = df["f"].to_numpy(float)
    Z = df["zre"].to_numpy(float) - 1j * df["neg_zim"].to_numpy(float)
    with contextlib.redirect_stdout(io.StringIO()):  # silencia prints internos
        kw = dict(LINKK)
        if c is not None:
            kw["c"] = c
        M, mu, Z_fit, _, _ = linKK(f, Z, **kw)
    # residuos relativos a |Z| (definicao de Schonleber et al., 2014)
    res_re = (Z.real - Z_fit.real) / np.abs(Z)
    res_im = (Z.imag - Z_fit.imag) / np.abs(Z)
    return M, mu, Z, Z_fit, res_re, res_im


def figura_bateria(caminho_png, titulo, f, Z, Z_fit, res_re, res_im, manter):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 5),
                                 gridspec_kw={"width_ratios": [1, 1.25]})
    x, y = Z.real, -Z.imag
    a1.plot(x[manter], y[manter], "o", ms=4, label="mantidos")
    if (~manter).any():
        a1.plot(x[~manter], y[~manter], "rx", ms=7, label="descartados")
    a1.plot(Z_fit.real, -Z_fit.imag, "-", lw=1, color="gray", label="modelo Lin-KK")
    a1.set_xlabel("Z' (Ω)")
    a1.set_ylabel("-Z'' (Ω)")

    # Nyquist com os MESMOS LIMITES nos dois eixos: o intervalo e calculado com
    # Z' e -Z'' juntos (so dados medidos). Ex.: se Z' vai de 100 a 800 Ohm,
    # -Z'' tambem e mostrado de 100 a 800 Ohm. Aspecto 1:1 (painel quadrado).
    lo = min(x.min(), y.min())
    hi = max(x.max(), y.max())
    margem = 0.05 * (hi - lo if hi > lo else 1.0)
    lim_comum = (lo - margem, hi + margem)
    a1.set_xlim(lim_comum)
    a1.set_ylim(lim_comum)
    a1.set_aspect("equal", adjustable="box")
    a1.legend(fontsize=8)
    a1.set_title("Diagrama de Nyquist")

    lim = LIMITE_RESIDUO * 100
    a2.semilogx(f, res_re * 100, "o-", ms=3, label="Δ Re")
    a2.semilogx(f, res_im * 100, "s-", ms=3, label="Δ Im")
    for yy in (lim, -lim):
        a2.axhline(yy, color="r", ls="--", lw=0.8)
    a2.axhline(0, color="k", lw=0.5)
    lo, hi = a2.get_ylim()
    a2.set_ylim(min(lo, -1.5 * lim), max(hi, 1.5 * lim))  # limite sempre bem visivel
    a2.set_xlabel("Frequência (Hz)")
    a2.set_ylabel("Resíduo (% de |Z|)")
    a2.legend(fontsize=8)
    a2.set_title(f"Resíduos Lin-KK (limite ±{lim:g} %)")
    fig.suptitle(titulo, fontsize=10)
    fig.tight_layout()
    fig.savefig(caminho_png, dpi=150)
    plt.close(fig)


def slug(txt):
    return re.sub(r"[^\w\-]+", "_", _norm(txt)).strip("_")


# =============================================================================
# PROCESSAMENTO
# =============================================================================
def main(root):
    root = Path(root)
    if not root.is_dir():
        sys.exit(f"Diretorio nao encontrado: {root}")

    out = root / "resultados_linkk"
    (out / "espectros_filtrados").mkdir(parents=True, exist_ok=True)
    (out / "figuras").mkdir(exist_ok=True)
    (out / "xlsx_com_frequencia").mkdir(exist_ok=True)

    linhas = []
    dfs = {}
    for grupo, baterias in GRUPOS.items():
        pasta_g = achar_pasta(root, grupo)
        if pasta_g is None:
            log(f"[AVISO] pasta de grupo nao encontrada: '{grupo}'")
        for bat in baterias:
            reg = dict(grupo=grupo, bateria=bat, arquivo="", status="",
                       n_pontos=np.nan, f_max_Hz=np.nan, f_min_Hz=np.nan,
                       M_RC=np.nan, mu=np.nan, n_descartados=np.nan,
                       n_mantidos=np.nan, pct_mantidos=np.nan,
                       f_descartada_min_Hz=np.nan, f_descartada_max_Hz=np.nan,
                       max_abs_res_Re_pct=np.nan, max_abs_res_Im_pct=np.nan,
                       media_abs_res_pct=np.nan,
                       passou_estrito=False, passou_apos_filtro=False)
            try:
                pasta_b = achar_pasta(pasta_g, bat)
                pasta_e = achar_pasta(pasta_b, "EIS")
                if pasta_e is None:
                    reg["status"] = "pasta bateria/EIS nao encontrada"
                    log(f"[AVISO] {grupo} / {bat}: {reg['status']}")
                    linhas.append(reg)
                    continue
                arq, aviso = achar_xlsx(pasta_e)
                if arq is None:
                    reg["status"] = aviso
                    log(f"[AVISO] {grupo} / {bat}: {aviso}")
                    linhas.append(reg)
                    continue
                if aviso:
                    log(f"[AVISO] {grupo} / {bat}: {aviso}")
                reg["arquivo"] = arq.name

                df = ler_eis(arq)
                if len(df) < MIN_PONTOS:
                    reg["status"] = f"poucos pontos validos ({len(df)})"
                    log(f"[AVISO] {grupo} / {bat}: {reg['status']}")
                    linhas.append(reg)
                    continue

                dfs[(grupo, bat)] = df
                if "pts_por_decada" in df.attrs:
                    zabs = np.hypot(df["zre"], df["neg_zim"]).to_numpy()
                    log(f"[INFO] {grupo} / {bat}: frequencia reconstruida "
                        f"(p = {df.attrs['pts_por_decada']} pts/decada, "
                        f"{len(df)} pontos, {df['f'].iloc[0]:.4g} a {df['f'].iloc[-1]:.4g} Hz)")
                    if zabs[0] > zabs[-1]:
                        log(f"[AVISO] {grupo} / {bat}: |Z| em alta frequencia e maior que "
                            f"em baixa; confira se a ordem das linhas (FREQ_GRID['ordem']) esta correta")
                    (df.rename(columns={"zre": "Column 1", "neg_zim": "Column 2",
                                        "f": "Column 3 (freq Hz, reconstruida)"})
                       [["Column 1", "Column 2", "Column 3 (freq Hz, reconstruida)"]]
                       .to_excel(out / "xlsx_com_frequencia" /
                                 f"{slug(grupo)}__{slug(bat)}.xlsx", index=False))
                M, mu, Z, Z_fit, res_re, res_im = rodar_linkk(df)
                manter = (np.abs(res_re) <= LIMITE_RESIDUO) & (np.abs(res_im) <= LIMITE_RESIDUO)
                n, nk = len(df), int(manter.sum())
                nd = n - nk
                f = df["f"].to_numpy()

                reg.update(
                    status="ok", n_pontos=n, f_max_Hz=f.max(), f_min_Hz=f.min(),
                    M_RC=M, mu=round(float(mu), 4), n_descartados=nd,
                    n_mantidos=nk, pct_mantidos=round(100 * nk / n, 1),
                    max_abs_res_Re_pct=round(100 * np.abs(res_re).max(), 3),
                    max_abs_res_Im_pct=round(100 * np.abs(res_im).max(), 3),
                    media_abs_res_pct=round(100 * np.mean(np.abs(np.r_[res_re, res_im])), 3),
                    passou_estrito=(nd == 0),
                    passou_apos_filtro=(nk / n >= FRACAO_MIN_MANTIDA and nk >= MIN_PONTOS),
                )
                if nd:
                    reg["f_descartada_min_Hz"] = f[~manter].min()
                    reg["f_descartada_max_Hz"] = f[~manter].max()

                tag = f"{slug(grupo)}__{slug(bat)}"
                espectro = df.assign(
                    Z_re=Z.real, Z_im=Z.imag,
                    Z_re_modelo=Z_fit.real, Z_im_modelo=Z_fit.imag,
                    res_Re_pct=res_re * 100, res_Im_pct=res_im * 100,
                    mantido=manter,
                ).rename(columns={"f": "freq_Hz", "zre": "Zprime_Ohm",
                                  "neg_zim": "negZdoubleprime_Ohm"})
                espectro.to_csv(out / "espectros_filtrados" / f"{tag}.csv",
                                index=False, sep=";", decimal=",", encoding="utf-8-sig")
                figura_bateria(out / "figuras" / f"{tag}.png", f"{grupo} - {bat}",
                               f, Z, Z_fit, res_re, res_im, manter)
                log(f"[OK] {grupo} / {bat}: {nk}/{n} pontos mantidos "
                    f"(M={M}, mu={mu:.2f})")
            except Exception as exc:  # noqa: BLE001
                reg["status"] = f"erro: {exc}"
                log(f"[ERRO] {grupo} / {bat}: {exc}")
            linhas.append(reg)

    por_bat = pd.DataFrame(linhas)

    # ---- sensibilidade ao mu_crit (c) ---------------------------------------
    sens = []
    for (grupo, bat), df in dfs.items():
        for c in SENS_C:
            try:
                M, mu, _, _, rr, ri = rodar_linkk(df, c=c)
                man = (np.abs(rr) <= LIMITE_RESIDUO) & (np.abs(ri) <= LIMITE_RESIDUO)
                n, nk = len(df), int(man.sum())
                sens.append(dict(
                    pasta=grupo, bateria=bat, c=c, M_RC=M, mu=round(float(mu), 3),
                    n_descartados=n - nk, passou_estrito=(n == nk),
                    passou_apos_filtro=(nk / n >= FRACAO_MIN_MANTIDA and nk >= MIN_PONTOS)))
            except Exception as exc:  # noqa: BLE001
                log(f"[ERRO] sensibilidade {grupo} / {bat} (c={c}): {exc}")
    sens = pd.DataFrame(sens)
    if len(sens):
        sens_res = (sens.groupby(["pasta", "c"], sort=False)
                    .agg(baterias_analisadas=("bateria", "count"),
                         passou_estrito=("passou_estrito", "sum"),
                         passou_apos_filtro=("passou_apos_filtro", "sum"))
                    .reset_index())
    else:
        sens_res = pd.DataFrame()

    # ---- resumo por pasta ---------------------------------------------------
    resumo = []
    for grupo in GRUPOS:
        g = por_bat[por_bat["grupo"] == grupo]
        ok = g[g["status"] == "ok"]
        resumo.append({
            "pasta": grupo,
            "baterias_esperadas": len(g),
            "baterias_analisadas": len(ok),
            "baterias_nao_analisadas": len(g) - len(ok),
            f"passou_estrito (0 pontos > {LIMITE_RESIDUO*100:g} %)": int(ok["passou_estrito"].sum()),
            f"passou_apos_filtro (>= {int(FRACAO_MIN_MANTIDA*100)} % dos pontos)":
                int(ok["passou_apos_filtro"].sum()),
            "reprovadas": int((~ok["passou_apos_filtro"]).sum()),
        })
    resumo = pd.DataFrame(resumo)

    parametros = {
        "linkk (impedance.py)": LINKK,
        "limite_residuo_relativo_a_|Z|": LIMITE_RESIDUO,
        "criterio_passou_estrito": "nenhum ponto com |res| > limite",
        "criterio_passou_apos_filtro": {
            "fracao_minima_mantida": FRACAO_MIN_MANTIDA,
            "min_pontos": MIN_PONTOS},
        "colunas_xlsx_indice_base0": {"Z'": COL_ZRE, "-Z''": COL_NEG_ZIM,
                                      "frequencia (assumida)": COL_FREQ,
                                      "FREQ_GRID": FREQ_GRID},
    }
    (out / "parametros_linkk.json").write_text(
        json.dumps(parametros, indent=2, ensure_ascii=False), encoding="utf-8")

    por_bat.to_csv(out / "resumo_por_bateria.csv", index=False, sep=";",
                   decimal=",", encoding="utf-8-sig")
    resumo.to_csv(out / "resumo_por_pasta.csv", index=False, sep=";",
                  decimal=",", encoding="utf-8-sig")

    with pd.ExcelWriter(out / "resultados_linkk.xlsx", engine="openpyxl") as xw:
        resumo.to_excel(xw, sheet_name="Resumo_por_pasta", index=False)
        por_bat.to_excel(xw, sheet_name="Por_bateria", index=False)
        pd.DataFrame([(k, json.dumps(v, ensure_ascii=False)) for k, v in parametros.items()],
                     columns=["parametro", "valor"]).to_excel(xw, sheet_name="Parametros", index=False)
        if len(sens):
            sens_res.to_excel(xw, sheet_name="Sensibilidade_c_resumo", index=False)
            sens.to_excel(xw, sheet_name="Sensibilidade_c_detalhe", index=False)
        pd.DataFrame(REFERENCIAS, columns=["referencia", "uso"]).to_excel(
            xw, sheet_name="Referencias", index=False)
        for ws in xw.book.worksheets:
            for cell in ws[1]:
                cell.font = Font(bold=True)
            for col in ws.columns:
                tam = max(len(str(c.value)) if c.value is not None else 0 for c in col)
                ws.column_dimensions[col[0].column_letter].width = min(tam + 2, 70)
            ws.freeze_panes = "A2"

    # ---- figura-resumo ------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    nomes = resumo["pasta"].tolist()
    estrito = resumo.iloc[:, 4].to_numpy()
    filtro = resumo.iloc[:, 5].to_numpy() - estrito
    reprov = resumo["reprovadas"].to_numpy()
    nao = resumo["baterias_nao_analisadas"].to_numpy()
    ax.bar(nomes, estrito, label=f"passou (0 pontos > {LIMITE_RESIDUO*100:g} %)")
    ax.bar(nomes, filtro, bottom=estrito, label="passou após filtro")
    ax.bar(nomes, reprov, bottom=estrito + filtro, label="reprovada")
    ax.bar(nomes, nao, bottom=estrito + filtro + reprov, color="lightgray",
           label="não analisada")
    ax.set_ylabel("Nº de baterias")
    ax.set_title("Resultado do filtro Lin-KK por pasta")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "figuras" / "00_resumo_por_pasta.png", dpi=150)
    plt.close(fig)

    (out / "log.txt").write_text("\n".join(LOG), encoding="utf-8")
    print("\n" + resumo.to_string(index=False))
    print(f"\nResultados salvos em: {out}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ROOT)
