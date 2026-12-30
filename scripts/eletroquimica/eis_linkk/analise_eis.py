#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
Análise de EIS – Nyquist + ajuste ao circuito de Randles estendido
===================================================================

Circuito ajustado (Randles estendido, com CPE e Warburg semi-infinito):

        L        Rs        ┌────── CPE (Q, α) ──────┐
   ──── ))))──/\/\/\────────┤                        ├────
                            └── Rct ── Zw (σ) ───────┘

    Z(ω) = jωL + Rs + 1 / [ Q (jω)^α + 1 / (Rct + Zw) ]
    Zw(ω) = σ (1 − j) / √ω            (Warburg semi-infinito)

Parâmetros extraídos
    R_s   : resistência em série (eletrólito + contatos)          [Ω]
    R_ct  : resistência de transferência de carga                 [Ω]
    Z_W   : coeficiente de Warburg σ [Ω·s^-1/2] e |Z_W| em f_min  [Ω]
    C_dl  : capacitância efetiva da dupla camada, via Brug        [F]
            C = Q^(1/α) · (1/Rs + 1/Rct)^((α−1)/α)
    (Q, α do CPE e L também são reportados.)

Dependências:  pip install numpy pandas scipy matplotlib openpyxl
"""

from pathlib import Path
import re
import warnings

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

# ----------------------------------------------------------------------------
# CONFIGURAÇÃO
# ----------------------------------------------------------------------------
BASE_DIR = Path(
    r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
    r"\Área de Trabalho\TCC\Resultados Experimentais\Potenciostato_15_10"
)

# pasta -> subpastas de interesse
ALVOS = {
    "0 min - estabilizado": ["bateria 01"],
    "GO": ["bateria 02", "bateria 03"],
}

SUBPASTA_EIS = "EIS"
PASTA_SAIDA = BASE_DIR / "Resultados_EIS"

# Varredura de frequência (os .xlsx não trazem coluna de frequência)
F_MAX = 1e6      # Hz
F_MIN = 0.05     # Hz
DADOS_EM_ORDEM_DECRESCENTE_DE_F = True   # False se o arquivo estiver de baixa p/ alta f

# Modelo
INCLUIR_INDUTANCIA = True   # termo jωL (artefato de cabos em altas frequências)


# ----------------------------------------------------------------------------
# UTILIDADES DE ARQUIVO
# ----------------------------------------------------------------------------
def _norm(nome: str) -> str:
    """Normaliza nome de pasta (travessões, caixa, espaços)."""
    return re.sub(r"\s+", " ", nome.replace("–", "-").replace("—", "-")).strip().lower()


def achar_subpasta(pai: Path, nome: str) -> Path:
    alvo = _norm(nome)
    for p in pai.iterdir():
        if p.is_dir() and _norm(p.name) == alvo:
            return p
    raise FileNotFoundError(f"Pasta '{nome}' não encontrada em {pai}")


def achar_xlsx(pasta_eis: Path) -> Path:
    arquivos = sorted(
        p for p in pasta_eis.glob("*.xlsx") if not p.name.startswith("~$")
    )
    if not arquivos:
        raise FileNotFoundError(f"Nenhum .xlsx em {pasta_eis}")
    if len(arquivos) > 1:
        warnings.warn(
            f"{len(arquivos)} arquivos .xlsx em {pasta_eis}; usando '{arquivos[0].name}'."
        )
    return arquivos[0]


def carregar_eis(xlsx: Path):
    """Column 1 = Z', Column 2 = -Z''. Gera a frequência se não houver 3ª coluna."""
    df = pd.read_excel(xlsx, header=None)
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.dropna(subset=[0, 1]).reset_index(drop=True)   # descarta cabeçalho/linhas vazias

    zre = df[0].to_numpy(float)
    mzim = df[1].to_numpy(float)
    n = len(zre)

    if 2 in df.columns and df[2].notna().all() and (df[2] > 0).all():
        f = df[2].to_numpy(float)
        origem_f = "coluna 3 do arquivo"
    else:
        f = np.logspace(np.log10(F_MAX), np.log10(F_MIN), n)
        if not DADOS_EM_ORDEM_DECRESCENTE_DE_F:
            f = f[::-1]
        ppd = (n - 1) / np.log10(F_MAX / F_MIN)
        origem_f = f"gerada: {F_MAX:g} Hz → {F_MIN:g} Hz, {n} pontos (~{ppd:.1f} pts/década)"

    Z = zre - 1j * mzim          # Z = Z' + jZ''  e  Z'' = -(-Z'')
    return f, Z, origem_f


# ----------------------------------------------------------------------------
# MODELO E AJUSTE
# ----------------------------------------------------------------------------
# theta = [log10 Rs, log10 Rct, log10 Q, alpha, log10 sigma, (log10 L)]
LB = [-3.0, -3.0, -9.0, 0.30, -3.0, -10.0]
UB = [4.0, 6.0, 0.0, 1.00, 5.0, -4.0]


def _desempacota(theta):
    Rs, Rct, Q = 10 ** theta[0], 10 ** theta[1], 10 ** theta[2]
    alpha, sigma = theta[3], 10 ** theta[4]
    L = 10 ** theta[5] if len(theta) > 5 else 0.0
    return Rs, Rct, Q, alpha, sigma, L


def z_randles(theta, f):
    Rs, Rct, Q, alpha, sigma, L = _desempacota(theta)
    w = 2 * np.pi * f
    zw = sigma * (1 - 1j) / np.sqrt(w)
    y = Q * (1j * w) ** alpha + 1.0 / (Rct + zw)
    return 1j * w * L + Rs + 1.0 / y


def _residuos(theta, f, Z):
    r = (z_randles(theta, f) - Z) / np.abs(Z)       # erro relativo (peso 1/|Z|)
    return np.concatenate([r.real, r.imag])


def ajustar(f, Z):
    n_par = 6 if INCLUIR_INDUTANCIA else 5
    lb, ub = np.array(LB[:n_par]), np.array(UB[:n_par])

    w_min = 2 * np.pi * f.min()
    Rs0 = max(float(np.min(Z.real[:5])), 1e-3)
    span = max(float(Z.real.max() - Rs0), 1e-3)
    sigma0 = max(0.5 * span * np.sqrt(w_min) / np.sqrt(2), 1e-3)

    melhor = None
    for frac in (0.05, 0.2, 0.5, 1.0):               # chutes iniciais múltiplos
        for f0 in (1e1, 1e2, 1e3, 1e4):
            Rct0 = max(span * frac, 1e-3)
            Q0 = 1.0 / (Rct0 * 2 * np.pi * f0)
            th0 = [np.log10(Rs0), np.log10(Rct0), np.log10(Q0), 0.85, np.log10(sigma0)]
            if INCLUIR_INDUTANCIA:
                th0.append(-7.0)
            th0 = np.clip(th0, lb + 1e-6, ub - 1e-6)
            try:
                res = least_squares(
                    _residuos, th0, bounds=(lb, ub), args=(f, Z), max_nfev=3000
                )
            except Exception:
                continue
            if melhor is None or res.cost < melhor.cost:
                melhor = res

    if melhor is None:
        raise RuntimeError("Ajuste não convergiu em nenhum chute inicial.")

    theta = melhor.x
    Rs, Rct, Q, alpha, sigma, L = _desempacota(theta)

    # incertezas (aprox. linear, 1σ) – parâmetros em log10 → escala natural
    dof = max(2 * len(f) - len(theta), 1)
    s2 = 2 * melhor.cost / dof
    try:
        cov = np.linalg.inv(melhor.jac.T @ melhor.jac) * s2
        se = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        se = np.full(len(theta), np.nan)
    ln10 = np.log(10)
    err = {
        "Rs": Rs * ln10 * se[0],
        "Rct": Rct * ln10 * se[1],
        "Q": Q * ln10 * se[2],
        "alpha": se[3],
        "sigma": sigma * ln10 * se[4],
    }

    # C_dl efetiva (Brug)
    Cdl = Q ** (1 / alpha) * (1 / Rs + 1 / Rct) ** ((alpha - 1) / alpha)

    # |Z_W| na menor frequência
    zw_fmin = abs(sigma * (1 - 1j) / np.sqrt(2 * np.pi * f.min()))

    Zfit = z_randles(theta, f)
    rms_rel = float(np.sqrt(np.mean(np.abs(Zfit - Z) ** 2 / np.abs(Z) ** 2)) * 100)
    no_limite = bool(np.any((theta - lb < 1e-3) | (ub - theta < 1e-3)))

    params = {
        "R_s (Ω)": Rs, "± R_s": err["Rs"],
        "R_ct (Ω)": Rct, "± R_ct": err["Rct"],
        "σ_W (Ω·s^-½)": sigma, "± σ_W": err["sigma"],
        "|Z_W| em f_min (Ω)": zw_fmin,
        "C_dl Brug (F)": Cdl,
        "Q_CPE (S·s^α)": Q, "± Q_CPE": err["Q"],
        "α_CPE": alpha, "± α_CPE": err["alpha"],
        "L (H)": L,
        "Erro relativo RMS (%)": rms_rel,
        "Algum parâmetro no limite?": "SIM" if no_limite else "não",
    }
    return params, Zfit


# ----------------------------------------------------------------------------
# GRÁFICOS
# ----------------------------------------------------------------------------
def plot_nyquist(f, Z, Zfit, params, titulo, caminho):
    fig, ax = plt.subplots(figsize=(6.2, 5.2), dpi=200)
    ax.plot(Z.real, -Z.imag, "o", ms=4.5, mfc="none", color="tab:blue", label="Experimental")
    ax.plot(Zfit.real, -Zfit.imag, "-", lw=1.6, color="tab:red", label="Ajuste (Randles estendido)")
    ax.set_xlabel("Z′ (Ω)")
    ax.set_ylabel("−Z″ (Ω)")
    ax.set_title(titulo)
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(alpha=0.3)
    txt = (
        f"R$_s$ = {params['R_s (Ω)']:.3g} Ω\n"
        f"R$_{{ct}}$ = {params['R_ct (Ω)']:.3g} Ω\n"
        f"σ$_W$ = {params['σ_W (Ω·s^-½)']:.3g} Ω·s$^{{-1/2}}$\n"
        f"C$_{{dl}}$ = {params['C_dl Brug (F)']:.3g} F\n"
        f"α = {params['α_CPE']:.2f}   |   erro RMS = {params['Erro relativo RMS (%)']:.2f}%"
    )
    ax.text(0.97, 0.97, txt, transform=ax.transAxes, ha="right", va="top", fontsize=8,
            bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))
    ax.legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    fig.savefig(caminho)
    plt.close(fig)


def plot_diagnostico(f, Z, Zfit, titulo, caminho):
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2), dpi=170)
    ax = axs[0]
    ax.semilogx(f, np.abs(Z), "o", ms=3.5, mfc="none", color="tab:blue", label="|Z| exp.")
    ax.semilogx(f, np.abs(Zfit), "-", color="tab:red", label="|Z| ajuste")
    ax.set_xlabel("Frequência (Hz)"); ax.set_ylabel("|Z| (Ω)"); ax.set_yscale("log")
    ax2 = ax.twinx()
    ax2.semilogx(f, -np.degrees(np.angle(Z)), "s", ms=3, mfc="none", color="tab:green", label="−fase exp.")
    ax2.semilogx(f, -np.degrees(np.angle(Zfit)), "--", color="tab:orange", label="−fase ajuste")
    ax2.set_ylabel("−Fase (°)")
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7, loc="best")
    ax.set_title("Bode"); ax.grid(alpha=0.3)

    rr = (Zfit.real - Z.real) / np.abs(Z) * 100
    ri = (Zfit.imag - Z.imag) / np.abs(Z) * 100
    axs[1].semilogx(f, rr, "o-", ms=3, label="Real")
    axs[1].semilogx(f, ri, "s-", ms=3, label="Imag.")
    axs[1].axhline(0, color="k", lw=0.8)
    axs[1].set_xlabel("Frequência (Hz)"); axs[1].set_ylabel("Resíduo relativo (%)")
    axs[1].set_title("Resíduos do ajuste"); axs[1].legend(fontsize=8); axs[1].grid(alpha=0.3)

    axs[2].plot(Z.real, -Z.imag, "o", ms=3.5, mfc="none", color="tab:blue")
    axs[2].plot(Zfit.real, -Zfit.imag, "-", color="tab:red")
    axs[2].set_aspect("equal", adjustable="datalim")
    axs[2].set_xlabel("Z′ (Ω)"); axs[2].set_ylabel("−Z″ (Ω)")
    axs[2].set_title("Nyquist"); axs[2].grid(alpha=0.3)

    fig.suptitle(titulo, fontsize=11)
    fig.tight_layout()
    fig.savefig(caminho)
    plt.close(fig)


def plot_comparativo(curvas, caminho):
    fig, ax = plt.subplots(figsize=(7, 5.8), dpi=200)
    cores = plt.cm.tab10(np.arange(len(curvas)))
    for c, (rotulo, Z, Zfit) in zip(cores, curvas):
        ax.plot(Z.real, -Z.imag, "o", ms=4, mfc="none", color=c, label=rotulo)
        ax.plot(Zfit.real, -Zfit.imag, "-", lw=1.4, color=c)
    ax.set_xlabel("Z′ (Ω)"); ax.set_ylabel("−Z″ (Ω)")
    ax.set_title("Nyquist comparativo (símbolos: experimental; linhas: ajuste)")
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(alpha=0.3); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(caminho); plt.close(fig)


# ----------------------------------------------------------------------------
# EXPORTAÇÃO
# ----------------------------------------------------------------------------
NOTAS = [
    ("Modelo", "Z = jωL + Rs + 1/[Q(jω)^α + 1/(Rct + Zw)];  Zw = σ(1−j)/√ω"),
    ("Peso do ajuste", "Resíduo relativo complexo (1/|Z|), mínimos quadrados não lineares (scipy, TRF) com 16 chutes iniciais."),
    ("Frequência", "Os .xlsx não têm coluna de frequência: gerada em escala log, F_MAX → F_MIN, com o nº de pontos de cada arquivo."),
    ("C_dl", "Capacitância efetiva via Brug: C = Q^(1/α)·(1/Rs + 1/Rct)^((α−1)/α). Aproximação; vale melhor para α próximo de 1."),
    ("Z_W", "Reportado como σ (Ω·s^-½) e como |Z_W| na menor frequência. Warburg semi-infinito (45°)."),
    ("Incertezas (±)", "Aproximação linear (1σ) a partir da matriz Jacobiana; indicam sensibilidade do ajuste, não erro experimental."),
    ("'No limite'", "SIM = algum parâmetro encostou em um limite do espaço de busca: desconfie desse ajuste."),
]


def _formatar_planilha(writer, nome_aba):
    ws = writer.sheets[nome_aba]
    ws.freeze_panes = "A2"
    for col in ws.columns:
        larg = max(len(str(c.value)) if c.value is not None else 0 for c in col)
        ws.column_dimensions[col[0].column_letter].width = min(larg + 3, 45)


def main():
    PASTA_SAIDA.mkdir(parents=True, exist_ok=True)
    linhas, curvas, dados_ajuste, falhas = [], [], {}, []

    for grupo, baterias in ALVOS.items():
        for bat in baterias:
            rotulo = f"{grupo} | {bat}"
            try:
                pasta_bat = achar_subpasta(achar_subpasta(BASE_DIR, grupo), bat)
                xlsx = achar_xlsx(achar_subpasta(pasta_bat, SUBPASTA_EIS))
                f, Z, origem_f = carregar_eis(xlsx)
                params, Zfit = ajustar(f, Z)
            except Exception as e:          # uma bateria com problema não derruba as demais
                falhas.append((rotulo, str(e)))
                print(f"[ERRO] {rotulo}: {e}")
                continue

            out = PASTA_SAIDA / grupo / bat
            out.mkdir(parents=True, exist_ok=True)
            plot_nyquist(f, Z, Zfit, params, rotulo, out / "nyquist.png")
            plot_diagnostico(f, Z, Zfit, rotulo, out / "diagnostico_bode_residuos.png")

            tabela = pd.DataFrame({
                "f (Hz)": f, "Z' exp (Ω)": Z.real, "-Z'' exp (Ω)": -Z.imag,
                "Z' ajuste (Ω)": Zfit.real, "-Z'' ajuste (Ω)": -Zfit.imag,
                "Resíduo rel. Z' (%)": (Zfit.real - Z.real) / np.abs(Z) * 100,
                "Resíduo rel. Z'' (%)": (Zfit.imag - Z.imag) / np.abs(Z) * 100,
            })
            tabela.to_csv(out / "dados_ajuste.csv", index=False, encoding="utf-8-sig")

            sigla = f"{re.sub(r'[^0-9A-Za-z]+', '', grupo)[:6]}_{bat.split()[-1]}"
            dados_ajuste[sigla[:31]] = tabela
            curvas.append((rotulo, Z, Zfit))
            linhas.append({"Grupo": grupo, "Bateria": bat, "Arquivo": xlsx.name,
                           "N pontos": len(f), **params})
            print(f"[OK]   {rotulo}: Rs={params['R_s (Ω)']:.3g} Ω | "
                  f"Rct={params['R_ct (Ω)']:.3g} Ω | Cdl={params['C_dl Brug (F)']:.3g} F "
                  f"| erro RMS={params['Erro relativo RMS (%)']:.2f}%  ({origem_f})")

    if not linhas:
        print("Nenhum ajuste concluído."); return

    resumo = pd.DataFrame(linhas)
    resumo.to_csv(PASTA_SAIDA / "resumo_parametros.csv", index=False, encoding="utf-8-sig")
    plot_comparativo(curvas, PASTA_SAIDA / "nyquist_comparativo.png")

    with pd.ExcelWriter(PASTA_SAIDA / "resumo_parametros.xlsx", engine="openpyxl") as w:
        resumo.to_excel(w, sheet_name="Parametros", index=False); _formatar_planilha(w, "Parametros")
        pd.DataFrame(NOTAS, columns=["Item", "Descrição"]).to_excel(w, sheet_name="Notas", index=False)
        _formatar_planilha(w, "Notas")
        for nome, tab in dados_ajuste.items():
            tab.to_excel(w, sheet_name=nome, index=False); _formatar_planilha(w, nome)
        if falhas:
            pd.DataFrame(falhas, columns=["Amostra", "Erro"]).to_excel(w, sheet_name="Falhas", index=False)

    print(f"\nSaídas em: {PASTA_SAIDA}")


if __name__ == "__main__":
    main()
