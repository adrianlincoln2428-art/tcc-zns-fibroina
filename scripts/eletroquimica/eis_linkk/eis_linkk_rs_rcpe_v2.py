#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
EIS - Lin-KK + corte da faixa de frequencia + ajuste Rs + (R || CPE)
=====================================================================

Fluxo, para cada bateria de cada pasta de interesse (base: linkk_eis_filtro.py):
  1. Entra na subpasta "EIS" e localiza o arquivo .xlsx
     (Column 1 = Z', Column 2 = -Z''; frequencia reconstruida pelo protocolo);
  2. Roda o teste Lin-KK (Schonleber et al., 2014) com parametros FIXOS e marca
     os pontos com |residuo| > LIMITE_RESIDUO (parte real OU imaginaria);
  3. Corta a(s) faixa(s) de frequencia em que a MAIORIA dos pontos foi eliminada
     pelo Lin-KK (ver MODO_CORTE);
  4. Ajusta a faixa restante ao circuito  Rs + (R || CPE):

            Z(w) = Rs + 1 / [ 1/R + Q (jw)^alpha ]

  5. Plota o Nyquist (eixos na mesma escala) e exporta metricas escalares.

Grandezas extraidas
    Rs, R (R_ct), Q e alpha (CPE), com incerteza (1 sigma, aprox. linear);
    C_dl (Brug)          = Q^(1/a) * (1/Rs + 1/R)^((a-1)/a)
    C_ef (Hsu-Mansfeld)  = Q^(1/a) * R^((1-a)/a)       (= Q * w_max^(a-1))
    f_apice = (1/2pi) * (1/(R Q))^(1/a),  tau = 1/(2 pi f_apice)
Obs.: este circuito NAO tem elemento de Warburg; Z_W nao e estimado.

Uso:
    pip install impedance pandas openpyxl matplotlib numpy scipy
    python eis_linkk_rs_rcpe.py
    python eis_linkk_rs_rcpe.py "C:\\caminho\\Potenciostato_15_10"

Saidas em <ROOT>/resultados_eis_RsRCPE/:
    resultados_eis.xlsx      -> abrir primeiro (resumo, corte, dados por bateria)
    resumo_parametros.csv    -> metricas escalares (uma linha por bateria)
    figuras/                 -> Nyquist + residuos por bateria, comparativo e mapa do corte
    dados_ajuste/*.csv       -> pontos de cada espectro com flags e curva do modelo
    parametros_script.json   -> configuracao usada (reprodutibilidade)
    log.txt                  -> avisos e erros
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
from scipy.optimize import least_squares

# Compatibilidade NumPy >= 2 (impedance.py 1.7.x avalia repr(np.float64) com eval()).
circuit_elements.setdefault("np", np)

# =============================================================================
# CONFIGURACAO
# =============================================================================
ROOT = Path(
    r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
    r"\Área de Trabalho\TCC\Resultados Experimentais\Potenciostato_29_10"
)

# Pastas de interesse e baterias de cada uma
GRUPOS = {
    "0 min": ["bateria 01"],
    "GO": ["bateria 02", "bateria 03"],
}

COL_ZRE = 0          # Column 1 = Z'
COL_NEG_ZIM = 1      # Column 2 = -Z''
COL_FREQ = 2         # so usado se FREQ_GRID = None e o arquivo tiver frequencia

# Os arquivos nao tem coluna de frequencia: reconstruida a partir do protocolo
# (varredura log por pontos/decada, f_k = f_max * 10**(-k/p)). p=None -> inferido de N.
FREQ_GRID = dict(f_max=1e6, f_min=0.05, pts_por_decada=None, ordem="decrescente")

# Parametros do Lin-KK (IGUAIS para todos os arquivos; mesmos do script base)
LINKK = dict(c=0.7, max_M=50, fit_type="complex", add_cap=True)
LIMITE_RESIDUO = 0.02       # 2 %: ponto reprovado se |res_Re| ou |res_Im| > limite

# --- Corte da faixa de frequencia -------------------------------------------
# "global"       : um unico corte para todas as baterias. Em cada frequencia, olha-se
#                  a fracao de espectros que reprovaram nela; "maioria" = fracao > FRACAO_MAIORIA.
#                  (exige a mesma grade de frequencias em todos os arquivos; senao
#                  cai automaticamente para "por_espectro")
# "por_espectro" : cada bateria tem o seu proprio corte (maioria = pontos reprovados
#                  da propria bateria).
MODO_CORTE = "global"
FRACAO_MAIORIA = 0.5
MIN_PONTOS_FAIXA = 3        # so e "faixa" se houver >= N pontos consecutivos reprovados
DESCARTAR_PONTOS_ISOLADOS = False   # True: tambem remove do ajuste os reprovados fora das faixas
MIN_PONTOS = 10             # minimo de pontos para o ajuste

REFERENCIAS = [
    ("Schonleber, M.; Klotz, D.; Ivers-Tiffee, E. Electrochimica Acta 131, 20-27 "
     "(2014). doi:10.1016/j.electacta.2014.01.034",
     "Metodo Lin-KK (modelo Rs + M elementos RC; residuos relativos a |Z|)."),
    ("Boukamp, B. A. J. Electrochem. Soc. 142, 1885-1894 (1995). "
     "doi:10.1149/1.2044210",
     "Teste linear original (circuito de Voigt) no qual o Lin-KK se baseia."),
    ("Murbach, M. D. et al. J. Open Source Softw. 5(52), 2349 (2020). "
     "doi:10.21105/joss.02349",
     "Implementacao usada (impedance.validation.linKK)."),
    ("Brug, G. J.; van den Eeden, A. L. G.; Sluyters-Rehbach, M.; Sluyters, J. H. "
     "J. Electroanal. Chem. 176, 275-295 (1984).",
     "Capacitancia efetiva a partir do CPE, com Rs e R: C_dl (Brug)."),
    ("Hsu, C. H.; Mansfeld, F. Corrosion 57, 747-748 (2001).",
     "Capacitancia efetiva C = Q^(1/a) R^((1-a)/a) (valor do CPE em w_max)."),
]

# =============================================================================
# FUNCOES AUXILIARES (leitura e Lin-KK: do script base)
# =============================================================================
LOG = []


def log(msg):
    print(msg)
    LOG.append(msg)


def _norm(txt):
    txt = unicodedata.normalize("NFKD", str(txt))
    txt = "".join(ch for ch in txt if not unicodedata.combining(ch))
    txt = txt.replace("\u2013", "-").replace("\u2014", "-").casefold()
    return re.sub(r"\s+", " ", txt).strip()


def achar_pasta(pai, nome):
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
                f"por decada para {dec:.3f} decadas ({fmax:g} a {fmin:g} Hz).")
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
    """DataFrame com f, zre, neg_zim (ordenado por f decrescente)."""
    raw = pd.read_excel(caminho, sheet_name=0, header=None)
    num = raw.apply(pd.to_numeric, errors="coerce")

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
        raise ValueError("sem coluna de frequencia. Ajuste COL_FREQ ou defina FREQ_GRID.")
    if max(COL_ZRE, COL_NEG_ZIM) >= raw.shape[1]:
        raise ValueError("arquivo precisa ter ao menos 2 colunas (Z' e -Z'').")

    df = pd.DataFrame({"zre": num.iloc[:, COL_ZRE], "neg_zim": num.iloc[:, COL_NEG_ZIM]})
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


def rodar_linkk(df):
    f = df["f"].to_numpy(float)
    Z = df["zre"].to_numpy(float) - 1j * df["neg_zim"].to_numpy(float)
    with contextlib.redirect_stdout(io.StringIO()):
        M, mu, Z_fit, _, _ = linKK(f, Z, **LINKK)
    res_re = (Z.real - Z_fit.real) / np.abs(Z)      # relativo a |Z| (Schonleber, 2014)
    res_im = (Z.imag - Z_fit.imag) / np.abs(Z)
    return M, mu, Z, Z_fit, res_re, res_im


def slug(txt):
    return re.sub(r"[^\w\-]+", "_", _norm(txt)).strip("_")


# =============================================================================
# CORTE DA FAIXA DE FREQUENCIA
# =============================================================================
def corridas(mask):
    """Lista de (i, j) com mask[i:j] verdadeiro e contiguo."""
    out, i, n = [], 0, len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j < n and mask[j]:
                j += 1
            out.append((i, j))
            i = j
        else:
            i += 1
    return out


def mascara_corte(maioria):
    """Corridas contiguas de 'maioria reprovou' com >= MIN_PONTOS_FAIXA pontos."""
    cortar = np.zeros(len(maioria), bool)
    for i, j in corridas(maioria):
        if j - i >= MIN_PONTOS_FAIXA:
            cortar[i:j] = True
    return cortar


def texto_faixas(f, mask):
    runs = corridas(mask)
    if not runs:
        return "nenhuma"
    return "; ".join(f"{f[i]:.4g} a {f[j - 1]:.4g} Hz" for i, j in runs)


# =============================================================================
# MODELO Rs + (R || CPE) E AJUSTE
# =============================================================================
# theta = [log10 Rs, log10 R, log10 Q, alpha]
LB = np.array([-3.0, -3.0, -10.0, 0.30])
UB = np.array([4.0, 7.0, 0.0, 1.00])


def z_modelo(theta, f):
    Rs, R, Q, a = 10 ** theta[0], 10 ** theta[1], 10 ** theta[2], theta[3]
    w = 2 * np.pi * f
    return Rs + 1.0 / (1.0 / R + Q * (1j * w) ** a)


def _residuos(theta, f, Z):
    r = (z_modelo(theta, f) - Z) / np.abs(Z)       # erro relativo complexo (peso 1/|Z|)
    return np.concatenate([r.real, r.imag])


def ajustar(f, Z):
    Rs0 = max(float(np.min(Z.real[:3])), 1e-3)
    span = max(float(Z.real.max() - Rs0), 1e-3)
    f_ap = float(f[np.argmax(-Z.imag)])            # apice do arco (max de -Z'')

    melhor = None
    for frac in (0.3, 0.6, 1.0, 1.5):
        for fator in (0.3, 1.0, 3.0):
            for a0 in (0.80, 0.95):
                R0 = max(span * frac, 1e-3)
                Q0 = 1.0 / (R0 * (2 * np.pi * f_ap * fator) ** a0)
                th0 = np.clip([np.log10(Rs0), np.log10(R0), np.log10(Q0), a0],
                              LB + 1e-6, UB - 1e-6)
                try:
                    res = least_squares(_residuos, th0, bounds=(LB, UB),
                                        args=(f, Z), max_nfev=3000)
                except Exception:  # noqa: BLE001
                    continue
                if melhor is None or res.cost < melhor.cost:
                    melhor = res
    if melhor is None:
        raise RuntimeError("ajuste nao convergiu em nenhum chute inicial")

    th = melhor.x
    Rs, R, Q, a = 10 ** th[0], 10 ** th[1], 10 ** th[2], th[3]

    dof = max(2 * len(f) - len(th), 1)
    s2 = 2 * melhor.cost / dof
    try:
        se = np.sqrt(np.diag(np.linalg.inv(melhor.jac.T @ melhor.jac) * s2))
    except np.linalg.LinAlgError:
        se = np.full(len(th), np.nan)
    ln10 = np.log(10)

    c_brug = Q ** (1 / a) * (1 / Rs + 1 / R) ** ((a - 1) / a)
    c_hm = Q ** (1 / a) * R ** ((1 - a) / a)
    f_apice = (1 / (2 * np.pi)) * (1.0 / (R * Q)) ** (1 / a)

    Zfit = z_modelo(th, f)
    rms = float(np.sqrt(np.mean(np.abs(Zfit - Z) ** 2 / np.abs(Z) ** 2)) * 100)
    no_lim = bool(np.any((th - LB < 1e-3) | (UB - th < 1e-3)))

    return th, {
        "R_s (Ω)": Rs, "± R_s": Rs * ln10 * se[0],
        "R_ct (Ω)": R, "± R_ct": R * ln10 * se[1],
        "Q_CPE (S·s^α)": Q, "± Q_CPE": Q * ln10 * se[2],
        "α_CPE": a, "± α_CPE": se[3],
        "C_dl Brug (F)": c_brug,
        "C_ef Hsu-Mansfeld (F)": c_hm,
        "f_ápice (Hz)": f_apice,
        "τ = 1/(2π f_ápice) (s)": 1 / (2 * np.pi * f_apice),
        "Erro relativo RMS (%)": rms,
        "Parâmetro no limite?": "SIM" if no_lim else "não",
    }


# =============================================================================
# FIGURAS
# =============================================================================
def lim_igual(ax, x, y):
    """Mesmos limites em x e y (intervalo calculado com Z' e -Z'' juntos), aspecto 1:1."""
    lo, hi = min(np.min(x), np.min(y)), max(np.max(x), np.max(y))
    m = 0.05 * (hi - lo if hi > lo else 1.0)
    ax.set_xlim(lo - m, hi + m)
    ax.set_ylim(lo - m, hi + m)
    ax.set_aspect("equal", adjustable="box")


def figura_bateria(caminho, titulo, d, f_den, z_den, p):
    f, Z = d["f"], d["Z"]
    x, y = Z.real, -Z.imag
    usar, cortar, falha = d["usar"], d["cortar"], d["falha"]

    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(18, 5.4),
                                     gridspec_kw={"width_ratios": [1, 1, 1.2]})
    # (1) Nyquist completo
    a1.plot(x[usar], y[usar], "o", ms=4, color="tab:blue", label="usados no ajuste")
    if cortar.any():
        a1.plot(x[cortar], y[cortar], "s", ms=6, mfc="none", color="gray",
                label="faixa cortada")
    if (falha & ~cortar).any():
        a1.plot(x[falha & ~cortar], y[falha & ~cortar], "rx", ms=7,
                label=f"|res| > {LIMITE_RESIDUO*100:g} % fora da faixa")
    a1.plot(d["Z_linkk"].real, -d["Z_linkk"].imag, "-", lw=0.8, color="lightgray",
            label="modelo Lin-KK")
    lim_igual(a1, x, y)
    a1.set_xlabel("Z' (Ω)"); a1.set_ylabel("-Z'' (Ω)")
    a1.set_title("Nyquist - espectro completo"); a1.legend(fontsize=7)

    # (2) Nyquist da faixa ajustada
    a2.plot(x[usar], y[usar], "o", ms=4, color="tab:blue", label="experimental")
    a2.plot(z_den.real, -z_den.imag, "-", lw=1.6, color="tab:red",
            label="Rs + (R‖CPE)")
    lim_igual(a2, np.r_[x[usar], z_den.real], np.r_[y[usar], -z_den.imag])
    a2.set_xlabel("Z' (Ω)"); a2.set_ylabel("-Z'' (Ω)")
    a2.set_title("Nyquist - faixa ajustada")
    txt = (f"R$_s$ = {p['R_s (Ω)']:.3g} Ω\nR$_{{ct}}$ = {p['R_ct (Ω)']:.3g} Ω\n"
           f"C$_{{dl}}$ (Brug) = {p['C_dl Brug (F)']:.3g} F\n"
           f"Q = {p['Q_CPE (S·s^α)']:.3g},  α = {p['α_CPE']:.2f}\n"
           f"erro RMS = {p['Erro relativo RMS (%)']:.2f} %")
    a2.text(0.03, 0.97, txt, transform=a2.transAxes, ha="left", va="top", fontsize=8,
            bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))
    a2.legend(loc="lower right", fontsize=8)

    # (3) residuos Lin-KK com faixa cortada sombreada
    lim = LIMITE_RESIDUO * 100
    a3.semilogx(f, d["res_re"] * 100, "o-", ms=3, label="Δ Re")
    a3.semilogx(f, d["res_im"] * 100, "s-", ms=3, label="Δ Im")
    for yy in (lim, -lim):
        a3.axhline(yy, color="r", ls="--", lw=0.8)
    a3.axhline(0, color="k", lw=0.5)
    for i, j in corridas(cortar):
        a3.axvspan(f[j - 1], f[i], color="gray", alpha=0.25)
    lo, hi = a3.get_ylim()
    a3.set_ylim(min(lo, -1.5 * lim), max(hi, 1.5 * lim))
    a3.set_xlabel("Frequência (Hz)"); a3.set_ylabel("Resíduo Lin-KK (% de |Z|)")
    a3.set_title(f"Resíduos Lin-KK (limite ±{lim:g} %; sombra = faixa cortada)")
    a3.legend(fontsize=8)

    fig.suptitle(titulo, fontsize=11)
    fig.tight_layout()
    fig.savefig(caminho, dpi=150)
    plt.close(fig)


def figura_comparativo(caminho, itens):
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    cores = plt.cm.tab10(np.arange(len(itens)))
    X, Y = [], []
    for c, (rot, d, z_den) in zip(cores, itens):
        u = d["usar"]
        ax.plot(d["Z"].real[u], -d["Z"].imag[u], "o", ms=4, mfc="none", color=c, label=rot)
        ax.plot(z_den.real, -z_den.imag, "-", lw=1.4, color=c)
        X += [d["Z"].real[u], z_den.real]; Y += [-d["Z"].imag[u], -z_den.imag]
    lim_igual(ax, np.concatenate(X), np.concatenate(Y))
    ax.set_xlabel("Z' (Ω)"); ax.set_ylabel("-Z'' (Ω)")
    ax.set_title("Nyquist comparativo (faixa ajustada; linha = Rs + (R‖CPE))")
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(caminho, dpi=150); plt.close(fig)


def figura_corte(caminho, itens):
    fig, ax = plt.subplots(figsize=(9, 1.2 + 0.9 * len(itens)))
    for k, (rot, d) in enumerate(itens):
        f = d["f"]
        ax.semilogx(f, np.full(len(f), k), ".", color="tab:blue", ms=4)
        if d["falha"].any():
            ax.semilogx(f[d["falha"]], np.full(d["falha"].sum(), k), "rx", ms=7)
        if d["cortar"].any():
            ax.semilogx(f[d["cortar"]], np.full(d["cortar"].sum(), k), "s", ms=11,
                        mfc="none", color="gray")
    ax.set_yticks(range(len(itens)))
    ax.set_yticklabels([r for r, _ in itens], fontsize=8)
    ax.set_xlabel("Frequência (Hz)")
    ax.set_title(f"Lin-KK: pontos reprovados (x) e faixa cortada (quadrados) - modo '{MODO_CORTE}'")
    ax.invert_yaxis(); ax.grid(alpha=0.3, axis="x")
    fig.tight_layout(); fig.savefig(caminho, dpi=150); plt.close(fig)


# =============================================================================
# PROCESSAMENTO
# =============================================================================
def main(root):
    root = Path(root)
    if not root.is_dir():
        sys.exit(f"Diretorio nao encontrado: {root}")
    out = root / "resultados_eis_RsRCPE"
    (out / "figuras").mkdir(parents=True, exist_ok=True)
    (out / "dados_ajuste").mkdir(exist_ok=True)

    # ---- 1) leitura + Lin-KK de todos os espectros ---------------------------
    esp = {}       # (grupo, bat) -> dict
    falhas = []
    for grupo, baterias in GRUPOS.items():
        pasta_g = achar_pasta(root, grupo)
        if pasta_g is None:
            log(f"[AVISO] pasta de grupo nao encontrada: '{grupo}'")
        for bat in baterias:
            try:
                pasta_e = achar_pasta(achar_pasta(pasta_g, bat), "EIS")
                if pasta_e is None:
                    raise FileNotFoundError("pasta bateria/EIS nao encontrada")
                arq, aviso = achar_xlsx(pasta_e)
                if arq is None:
                    raise FileNotFoundError(aviso)
                if aviso:
                    log(f"[AVISO] {grupo} / {bat}: {aviso}")
                df = ler_eis(arq)
                if len(df) < MIN_PONTOS:
                    raise ValueError(f"poucos pontos validos ({len(df)})")
                if "pts_por_decada" in df.attrs:
                    zabs = np.hypot(df["zre"], df["neg_zim"]).to_numpy()
                    log(f"[INFO] {grupo} / {bat}: frequencia reconstruida "
                        f"(p = {df.attrs['pts_por_decada']} pts/decada, {len(df)} pontos, "
                        f"{df['f'].iloc[0]:.4g} a {df['f'].iloc[-1]:.4g} Hz)")
                    if zabs[0] > zabs[-1]:
                        log(f"[AVISO] {grupo} / {bat}: |Z| em alta frequencia e maior que em "
                            f"baixa; confira FREQ_GRID['ordem']")
                M, mu, Z, Z_fit, rr, ri = rodar_linkk(df)
                falha = (np.abs(rr) > LIMITE_RESIDUO) | (np.abs(ri) > LIMITE_RESIDUO)
                esp[(grupo, bat)] = dict(
                    arquivo=arq.name, f=df["f"].to_numpy(), Z=Z, Z_linkk=Z_fit,
                    res_re=rr, res_im=ri, falha=falha, M=M, mu=float(mu))
                log(f"[OK] Lin-KK {grupo} / {bat}: {int(falha.sum())}/{len(df)} pontos "
                    f"reprovados (M={M}, mu={mu:.2f})")
            except Exception as exc:  # noqa: BLE001
                falhas.append((f"{grupo} / {bat}", str(exc)))
                log(f"[ERRO] {grupo} / {bat}: {exc}")

    if not esp:
        sys.exit("Nenhum espectro processado; veja os erros acima.")

    # ---- 2) corte da faixa de frequencia ------------------------------------
    modo = MODO_CORTE
    chaves = list(esp)
    if modo == "global":
        f0 = esp[chaves[0]]["f"]
        if not all(len(esp[k]["f"]) == len(f0) and np.allclose(esp[k]["f"], f0) for k in chaves):
            log("[AVISO] grades de frequencia diferentes entre arquivos: usando 'por_espectro'.")
            modo = "por_espectro"
    if modo == "global":
        frac = np.mean([esp[k]["falha"] for k in chaves], axis=0)
        cortar = mascara_corte(frac > FRACAO_MAIORIA)
        for k in chaves:
            esp[k]["cortar"] = cortar.copy()
            esp[k]["frac_reprovada"] = frac
        log(f"[INFO] corte global ({len(chaves)} espectros): {texto_faixas(f0, cortar)}")
    else:
        for k in chaves:
            d = esp[k]
            d["cortar"] = mascara_corte(d["falha"])   # no modo por espectro, maioria = reprovou
            d["frac_reprovada"] = d["falha"].astype(float)
            log(f"[INFO] corte {k[0]} / {k[1]}: {texto_faixas(d['f'], d['cortar'])}")

    # ---- 3) ajuste Rs + (R || CPE) na faixa restante -------------------------
    linhas, tabelas, itens_comp, itens_corte = [], {}, [], []
    for (grupo, bat), d in esp.items():
        d["usar"] = ~d["cortar"] & (~d["falha"] if DESCARTAR_PONTOS_ISOLADOS else True)
        rotulo = f"{grupo} | {bat}"
        tag = f"{slug(grupo)}__{slug(bat)}"
        n = len(d["f"])
        reg = {"Pasta": grupo, "Bateria": bat, "Arquivo": d["arquivo"], "N pontos": n,
               "Reprovados Lin-KK": int(d["falha"].sum()),
               "Pontos cortados (faixa)": int(d["cortar"].sum()),
               "Pontos no ajuste": int(d["usar"].sum()),
               "Faixa cortada": texto_faixas(d["f"], d["cortar"])}
        try:
            if d["usar"].sum() < MIN_PONTOS:
                raise ValueError(f"restaram {int(d['usar'].sum())} pontos (< {MIN_PONTOS})")
            fu, Zu = d["f"][d["usar"]], d["Z"][d["usar"]]
            th, p = ajustar(fu, Zu)
            f_den = np.logspace(np.log10(fu.max()), np.log10(fu.min()), 400)
            z_den = z_modelo(th, f_den)
            reg["Faixa ajustada (Hz)"] = f"{fu.max():.4g} a {fu.min():.4g}"
            reg["Pontos indutivos na faixa (-Z'' < 0)"] = int(np.sum(-Zu.imag < 0))
            reg.update(p)
            figura_bateria(out / "figuras" / f"{tag}.png", rotulo, d, f_den, z_den, p)
            itens_comp.append((rotulo, d, z_den))
            zf_all = z_modelo(th, d["f"])
            log(f"[OK] ajuste {rotulo}: Rs={p['R_s (Ω)']:.3g} Ω | R_ct={p['R_ct (Ω)']:.3g} Ω | "
                f"C_dl={p['C_dl Brug (F)']:.3g} F | α={p['α_CPE']:.2f} | "
                f"erro RMS={p['Erro relativo RMS (%)']:.2f} %")
            if reg["Pontos indutivos na faixa (-Z'' < 0)"]:
                log(f"[AVISO] {rotulo}: ha pontos indutivos na faixa ajustada; o circuito "
                    f"Rs+(R‖CPE) nao tem indutancia e o ajuste pode ficar enviesado.")
        except Exception as exc:  # noqa: BLE001
            reg["Erro"] = str(exc)
            log(f"[ERRO] ajuste {rotulo}: {exc}")
            zf_all = np.full(len(d["f"]), np.nan + 1j * np.nan)
        linhas.append(reg)
        itens_corte.append((rotulo, d))

        tab = pd.DataFrame({
            "freq_Hz": d["f"], "Zprime_Ohm": d["Z"].real, "negZdoubleprime_Ohm": -d["Z"].imag,
            "res_Re_LinKK_pct": d["res_re"] * 100, "res_Im_LinKK_pct": d["res_im"] * 100,
            "reprovado_LinKK": d["falha"], "frac_espectros_reprovados": d["frac_reprovada"],
            "cortado_faixa": d["cortar"], "usado_no_ajuste": d["usar"],
            "Zprime_modelo_Ohm": zf_all.real, "negZdoubleprime_modelo_Ohm": -zf_all.imag,
        })
        tab.to_csv(out / "dados_ajuste" / f"{tag}.csv", index=False, sep=";",
                   decimal=",", encoding="utf-8-sig")
        sigla = f"{re.sub(r'[^0-9A-Za-z]+', '', grupo)[:8]}_{bat.split()[-1]}"
        tabelas[sigla[:31]] = tab

    resumo = pd.DataFrame(linhas)
    resumo.to_csv(out / "resumo_parametros.csv", index=False, sep=";", decimal=",",
                  encoding="utf-8-sig")
    if itens_comp:
        figura_comparativo(out / "figuras" / "01_nyquist_comparativo.png", itens_comp)
    figura_corte(out / "figuras" / "00_mapa_do_corte.png", itens_corte)

    parametros = {
        "linkk (impedance.py)": LINKK, "limite_residuo_relativo_a_|Z|": LIMITE_RESIDUO,
        "modo_corte_usado": modo, "fracao_maioria": FRACAO_MAIORIA,
        "min_pontos_faixa": MIN_PONTOS_FAIXA,
        "descartar_pontos_isolados": DESCARTAR_PONTOS_ISOLADOS, "min_pontos": MIN_PONTOS,
        "circuito": "Rs + (R || CPE);  Z = Rs + 1/(1/R + Q (jw)^alpha)",
        "ponderacao_ajuste": "residuo relativo complexo (1/|Z|), scipy least_squares (TRF), 24 chutes",
        "FREQ_GRID": FREQ_GRID, "grupos": GRUPOS,
    }
    (out / "parametros_script.json").write_text(
        json.dumps(parametros, indent=2, ensure_ascii=False), encoding="utf-8")

    with pd.ExcelWriter(out / "resultados_eis.xlsx", engine="openpyxl") as xw:
        resumo.to_excel(xw, sheet_name="Resumo_parametros", index=False)
        pd.DataFrame([(k, json.dumps(v, ensure_ascii=False)) for k, v in parametros.items()],
                     columns=["parametro", "valor"]).to_excel(xw, sheet_name="Parametros_script", index=False)
        for nome, tab in tabelas.items():
            tab.to_excel(xw, sheet_name=f"Dados_{nome}"[:31], index=False)
        if falhas:
            pd.DataFrame(falhas, columns=["amostra", "erro"]).to_excel(xw, sheet_name="Falhas", index=False)
        pd.DataFrame(REFERENCIAS, columns=["referencia", "uso"]).to_excel(
            xw, sheet_name="Referencias", index=False)
        for ws in xw.book.worksheets:
            for cell in ws[1]:
                cell.font = Font(bold=True)
            for col in ws.columns:
                tam = max(len(str(c.value)) if c.value is not None else 0 for c in col)
                ws.column_dimensions[col[0].column_letter].width = min(tam + 2, 60)
            ws.freeze_panes = "A2"

    (out / "log.txt").write_text("\n".join(LOG), encoding="utf-8")
    print(f"\nResultados salvos em: {out}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ROOT)
