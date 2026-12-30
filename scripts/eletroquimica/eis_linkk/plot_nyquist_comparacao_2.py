#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
EIS - teste Lin-KK e espectro validado (sem ajuste de circuito)
================================================================

Para cada espectro das pastas Potenciostato_15_10, Potenciostato_29_10 e Potenciostato_12_11:
  1. le o .xlsx (Column 1 = Z', Column 2 = -Z''; frequencia do arquivo ou reconstruida);
  2. filtra os pontos com frequencia >= FREQ_MIN_CORTE_HZ e salva um novo .xlsx filtrado;
  3. reabre esse novo .xlsx e roda o teste Lin-KK (Schonleber et al., 2014) com parametros FIXOS;
  4. marca como reprovado todo ponto com |residuo| > LIMITE_RESIDUO (parte real OU imaginaria);
  5. mostra o espectro SOMENTE com os pontos aprovados (Nyquist, eixos com o mesmo intervalo automatico),
     juntando os pares correspondentes:
       - Potenciostato_15_10 (bolinhas 'o') vs Potenciostato_29_10 (triangulos '^')
       - Potenciostato_15_10 (bolinhas 'o') vs Potenciostato_12_11 (triangulos '^')
     mantendo o gradiente de log10(f / Hz), legenda no canto superior esquerdo e todos os textos em Arial 18.

Nenhum circuito equivalente e ajustado.

Uso:
    pip install impedance pandas openpyxl matplotlib numpy
    python eis_linkk_validado.py
    python eis_linkk_validado.py "C:\\caminho\\Resultados Experimentais"
    python eis_linkk_validado.py "C:\\caminho\\Potenciostato_15_10" "C:\\caminho\\Potenciostato_29_10" "C:\\caminho\\Potenciostato_12_11"
    python eis_linkk_validado.py a.xlsx b.xlsx c.csv --saida "C:\\saida"
"""

import argparse
import contextlib
import io
import json
import os
import re
import shutil
import sys
import tempfile
import time
import unicodedata
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from impedance.validation import linKK
from impedance.models.circuits.elements import circuit_elements
from openpyxl.styles import Font

# Compatibilidade NumPy >= 2 (impedance.py 1.7.x avalia repr(np.float64) com eval()).
circuit_elements.setdefault("np", np)

# =============================================================================
# ESTILO GLOBAL DE FONTE (Arial 18 em todos os textos)
# =============================================================================
FONT_FAMILY = "Arial"
FONT_SIZE = 18

plt.rcParams.update({
    "font.family": FONT_FAMILY,
    "font.sans-serif": [FONT_FAMILY],
    "font.size": FONT_SIZE,
    "axes.titlesize": FONT_SIZE,
    "axes.labelsize": FONT_SIZE,
    "xtick.labelsize": FONT_SIZE,
    "ytick.labelsize": FONT_SIZE,
    "legend.fontsize": FONT_SIZE,
    "figure.titlesize": FONT_SIZE,
})

# =============================================================================
# CONFIGURACAO
# =============================================================================
BASE_DIR = Path(
    r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
    r"\Área de Trabalho\TCC\Resultados Experimentais"
)

# Edite aqui o texto que aparecera na legenda de cada pasta nos graficos
LABELS_PADRAO = {
    "Potenciostato_15_10": "Sem fibroína",
    "Potenciostato_29_10": "Com fibroína",
    "Potenciostato_12_11": "Com fibroína",
}

# Pastas dos potenciostatos, simbolos e labels correspondentes nos graficos de Nyquist
FONTES_POTENCIOSTATO = [
    {
        "nome": "Potenciostato_15_10",
        "label": LABELS_PADRAO["Potenciostato_15_10"],
        "caminho": BASE_DIR / "Potenciostato_15_10",
        "marker": "o",          # bolinhas
    },
    {
        "nome": "Potenciostato_29_10",
        "label": LABELS_PADRAO["Potenciostato_29_10"],
        "caminho": BASE_DIR / "Potenciostato_29_10",
        "marker": "^",          # triangulos
    },
    {
        "nome": "Potenciostato_12_11",
        "label": LABELS_PADRAO["Potenciostato_12_11"],
        "caminho": BASE_DIR / "Potenciostato_12_11",
        "marker": "^",          # triangulos
    },
]

# Pares de pastas a plotar juntas (referencia = bolinhas 'o'; comparado = triangulos '^')
PARES_COMPARATIVOS = [
    {
        "pasta_saida": "15_10_vs_29_10",
        "referencia": "Potenciostato_15_10",
        "comparado": "Potenciostato_29_10",
    },
    {
        "pasta_saida": "15_10_vs_12_11",
        "referencia": "Potenciostato_15_10",
        "comparado": "Potenciostato_12_11",
    },
]

# Pastas de interesse e baterias de cada uma (modo pastas: <grupo>/<bateria>/EIS/*.xlsx)
GRUPOS = {
    "0 min - estabilizado": ["bateria 01", "bateria 02", "bateria 03", "bateria 04"],
    "GO": ["bateria 01", "bateria 02", "bateria 03", "bateria 04"],
    "1 h": ["bateria 01", "bateria 02", "bateria 03", "bateria 04"],
    "30 min": ["bateria 01", "bateria 02", "bateria 03", "bateria 04"],
}

COL_ZRE = 0          # Column 1 = Z'
COL_NEG_ZIM = 1      # Column 2 = -Z''
COL_FREQ = 2         # so usado se FREQ_GRID = None e o arquivo tiver frequencia

# Frequencia reconstruida pelo protocolo quando o arquivo nao traz coluna de frequencia
# (varredura log por pontos/decada, f_k = f_max * 10**(-k/p); p=None -> inferido de N).
FREQ_GRID = dict(f_max=1e6, f_min=0.05, pts_por_decada=None, ordem="decrescente")
# Arquivos AVULSOS: 100 kHz, 10 pts/decada; f_min deduzida do numero de linhas.
FREQ_GRID_AVULSOS = dict(f_max=1e5, f_min=None, pts_por_decada=10, ordem="decrescente")
USAR_FREQ_DO_ARQUIVO = True   # se o arquivo tiver coluna de frequencia, ela tem prioridade
GRUPO_AVULSO = "arquivo avulso"

# Corte de frequencia minima: remove linhas associadas a frequencias < 0.15 kHz
FREQ_MIN_CORTE_HZ = 150.0

# Parametros do Lin-KK (IGUAIS para todos os arquivos)
LINKK = dict(c=0.7, max_M=50, fit_type="complex", add_cap=True)
LIMITE_RESIDUO = 0.02       # 2 %: ponto reprovado se |res_Re| ou |res_Im| > limite
MIN_PONTOS = 5              # minimo de linhas validas por arquivo apos o corte
# Um ponto que passou no Lin-KK mas esta cercado de reprovados (corrida de aprovados menor
# que este numero) passou por acaso numa regiao ruim: e removido do espectro validado e
# listado no resumo. Use 1 para manter TODOS os pontos aprovados, sem excecao.
MIN_APROVADOS_CONSECUTIVOS = 3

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
]

# =============================================================================
# FUNCOES DE CAMINHO E GRAVACAO SEGURA (WINDOWS / ONEDRIVE / MAX_PATH)
# =============================================================================
LOG = []


def log(msg):
    print(msg)
    LOG.append(msg)


def _caminho_win(caminho):
    """Adiciona prefixo \\\\?\\ no Windows para contornar limite de 260 caracteres (MAX_PATH)."""
    p = os.path.abspath(str(caminho))
    if os.name == "nt" and not p.startswith("\\\\?\\"):
        if p.startswith("\\\\"):
            return "\\\\?\\UNC\\" + p[2:]
        return "\\\\?\\" + p
    return p


def gravar_bytes_seguro(caminho, dados_bytes, tentativas=5):
    """Grava bytes em disco contornando bloqueios temporarios do OneDrive e limite MAX_PATH."""
    caminho = Path(caminho)
    os.makedirs(_caminho_win(caminho.parent), exist_ok=True)
    alvo = _caminho_win(caminho)

    ultimo_erro = None
    for t in range(tentativas):
        try:
            with open(alvo, "wb") as fh:
                fh.write(dados_bytes)
            return
        except OSError as exc:
            ultimo_erro = exc
            time.sleep(0.3 * (t + 1))

    # Fallback: grava em pasta temporaria curta e copia para o destino
    fd, tmp_path = tempfile.mkstemp(suffix=caminho.suffix)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(dados_bytes)
        shutil.copyfile(tmp_path, alvo)
    except Exception:
        raise ultimo_erro
    finally:
        if os.path.exists(tmp_path):
            try:
                os.remove(tmp_path)
            except OSError:
                pass


def gravar_texto_seguro(caminho, texto, encoding="utf-8"):
    gravar_bytes_seguro(caminho, texto.encode(encoding))


# =============================================================================
# FUNCOES AUXILIARES (leitura e Lin-KK)
# =============================================================================
def _norm(txt):
    txt = unicodedata.normalize("NFKD", str(txt))
    txt = "".join(ch for ch in txt if not unicodedata.combining(ch))
    txt = txt.replace("\u2013", "-").replace("\u2014", "-").casefold()
    return re.sub(r"\s+", " ", txt).strip()


def achar_pasta(pai, nome):
    """Localiza subpasta por nome normalizado (com fallback para prefixo antes de '-')."""
    if not pai or not pai.is_dir():
        return None
    alvo = _norm(nome)
    dirs = [p for p in pai.iterdir() if p.is_dir()]
    for p in dirs:
        if _norm(p.name) == alvo:
            return p
    # Fallback: permite casar "0 min" com "0 min - estabilizado" entre pastas distintas
    alvo_base = alvo.split("-")[0].strip()
    for p in dirs:
        if _norm(p.name).split("-")[0].strip() == alvo_base:
            return p
    return None


def achar_xlsx(pasta_eis):
    arqs = sorted(
        p for p in pasta_eis.iterdir()
        if p.is_file()
        and p.suffix.lower() == ".xlsx"
        and not p.name.startswith("~$")
        and "__acima_" not in p.stem
    )
    if not arqs:
        return None, "nenhum .xlsx encontrado na pasta EIS"
    aviso = None
    if len(arqs) > 1:
        aviso = (f"{len(arqs)} arquivos .xlsx em {pasta_eis}; usando "
                 f"'{arqs[0].name}' (ordem alfabetica)")
    return arqs[0], aviso


def grade_freq(n, grid):
    """Frequencias (Hz) para n linhas, varredura log por pontos/decada."""
    fmax, fmin = grid["f_max"], grid.get("f_min")
    if fmin is None:                      # f_min deduzida de N e dos pontos/decada
        p = grid.get("pts_por_decada")
        if p is None:
            raise ValueError("grade de frequencia: defina f_min ou pts_por_decada")
        f = fmax * 10.0 ** (-np.arange(n) / p)
        return (f[::-1] if grid.get("ordem", "decrescente") == "crescente" else f), p
    dec = np.log10(fmax / fmin)

    def n_esperado(q, regra):
        return (int(np.floor(q * dec + 1e-9)) if regra == "floor"
                else int(np.round(q * dec))) + 1

    p = grid.get("pts_por_decada")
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
    if grid.get("ordem", "decrescente") == "crescente":
        f = f[::-1]
    return f, p


def _ler_tabela(caminho):
    """Le .xlsx; um '.csv' que na verdade e Excel (assinatura 'PK') e lido como Excel."""
    alvo = _caminho_win(caminho)
    with open(alvo, "rb") as fh:
        raw_bytes = fh.read()
    magic = raw_bytes[:2]
    bio = io.BytesIO(raw_bytes)
    if magic == b"PK":
        if Path(caminho).suffix.lower() == ".csv":
            log(f"[AVISO] {Path(caminho).name}: extensao .csv, mas o conteudo e Excel (.xlsx); lido como Excel.")
        return pd.read_excel(bio, sheet_name=0, header=None)
    return pd.read_csv(bio, header=None, sep=None, engine="python", encoding="utf-8-sig")


def ler_eis(caminho, grid):
    """DataFrame com f, zre, neg_zim (ordenado por f decrescente).

    Colunas: por cabecalho quando ele existe (Z' / -Z'' / Frequency); senao
    COL_ZRE / COL_NEG_ZIM ("Column 1" = Z', "Column 2" = -Z'').
    Frequencia: coluna do arquivo (se existir) ou reconstruida pela grade."""
    raw = _ler_tabela(caminho)
    num = raw.apply(pd.to_numeric, errors="coerce")

    c_re, c_im, c_f, sinal_im = COL_ZRE, COL_NEG_ZIM, None, 1.0
    if num.iloc[0].isna().any():                       # 1a linha = cabecalho
        for i, h in enumerate(str(v).strip().lower() for v in raw.iloc[0]):
            if "freq" in h or h in ("hz", "f", "f (hz)"):
                c_f = i
            elif "z''" in h or "z\u2033" in h:
                c_im = i
                sinal_im = 1.0 if h.startswith("-") else -1.0   # "Z''" (sem -) -> inverte
            elif "z'" in h or "z\u2032" in h:
                c_re = i
    if max(c_re, c_im) >= raw.shape[1]:
        raise ValueError("arquivo precisa ter ao menos 2 colunas (Z' e -Z'').")

    df = pd.DataFrame({"zre": num.iloc[:, c_re], "neg_zim": sinal_im * num.iloc[:, c_im]})
    usar_col_f = (USAR_FREQ_DO_ARQUIVO and c_f is not None
                  and num.iloc[:, c_f].notna().sum() >= MIN_PONTOS)
    if usar_col_f:
        df.insert(0, "f", num.iloc[:, c_f])
        df = df.dropna()
        df = df[df["f"] > 0].sort_values("f", ascending=False).reset_index(drop=True)
        df.attrs["freq_origem"] = "coluna de frequencia do arquivo"
    else:
        df = df.dropna().reset_index(drop=True)
        f, p_grade = grade_freq(len(df), grid)
        df.insert(0, "f", f)
        df = df[df["f"] > 0].sort_values("f", ascending=False).reset_index(drop=True)
        df.attrs["freq_origem"] = (f"reconstruida (p = {p_grade} pts/decada, "
                                   f"{df['f'].iloc[0]:.4g} a {df['f'].iloc[-1]:.4g} Hz)")
    return df


def gerar_excel_acima_corte(caminho_orig, grid, caminho_novo_xlsx, f_corte=FREQ_MIN_CORTE_HZ):
    """Le o arquivo bruto, reconstroi/le a frequencia, remove linhas com f < f_corte,
    salva o novo Excel via buffer seguro e retorna (n_original, freq_origem_original)."""
    df_bruto = ler_eis(caminho_orig, grid)
    n_orig = len(df_bruto)
    origem_orig = df_bruto.attrs.get("freq_origem", "")

    df_filtrado = df_bruto[df_bruto["f"] >= f_corte * (1.0 - 1e-9)].copy().reset_index(drop=True)

    df_para_salvar = pd.DataFrame({
        "Z' (Ohm)": df_filtrado["zre"],
        "-Z'' (Ohm)": df_filtrado["neg_zim"],
        "Frequency (Hz)": df_filtrado["f"],
    })
    buf = io.BytesIO()
    df_para_salvar.to_excel(buf, index=False, engine="openpyxl")
    gravar_bytes_seguro(caminho_novo_xlsx, buf.getvalue())
    return n_orig, origem_orig


def rodar_linkk(df):
    f = df["f"].to_numpy(float)
    Z = df["zre"].to_numpy(float) - 1j * df["neg_zim"].to_numpy(float)
    with contextlib.redirect_stdout(io.StringIO()):
        M, mu, Z_fit, _, _ = linKK(f, Z, **LINKK)
    res_re = (Z.real - Z_fit.real) / np.abs(Z)      # relativo a |Z| (Schonleber, 2014)
    res_im = (Z.imag - Z_fit.imag) / np.abs(Z)
    return M, mu, Z, Z_fit, res_re, res_im


def slug(txt):
    """Gera identificador curto e limpo (sem 'hifen' colado em underscore, ex: '_-_')."""
    s = re.sub(r"[^0-9a-zA-Z]+", "_", _norm(txt)).strip("_")
    return re.sub(r"_+", "_", s)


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


def texto_faixas(f, mask):
    runs = corridas(mask)
    if not runs:
        return "nenhuma"
    return "; ".join(f"{f[i]:.4g} a {f[j - 1]:.4g} Hz" if j - i > 1 else f"{f[i]:.4g} Hz"
                     for i, j in runs)


# =============================================================================
# FIGURAS
# =============================================================================
def salvar_figura(fig, caminho, dpi=150):
    """Salva PNG via buffer com suporte a caminhos longos e OneDrive no Windows."""
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    gravar_bytes_seguro(caminho, buffer.getvalue())


def lim_igual(ax, x, y, margem=0.05):
    """Define automaticamente o mesmo intervalo [lo, hi] em X e Y a partir dos dados (aspecto 1:1)."""
    if len(x) == 0 or len(y) == 0:
        return
    lo = min(np.min(x), np.min(y))
    hi = max(np.max(x), np.max(y))
    m = margem * (hi - lo if hi > lo else 1.0)
    #ax.set_xlim(lo - m, hi + m)
    #ax.set_ylim(lo - m, hi + m)
    ax.set_aspect("auto", adjustable="box")


def fig_validado(caminho, titulo, f, Z, manter, n_total, marker="o"):
    x, y = Z.real, -Z.imag
    fig, ax = plt.subplots(figsize=(7.0, 5.6))
    for i, j in corridas(manter):                      # linha so entre pontos vizinhos mantidos
        ax.plot(x[i:j], y[i:j], "-", lw=0.7, color="0.75", zorder=1)
    sc = ax.scatter(x[manter], y[manter], c=np.log10(f[manter]), cmap="viridis",
                    marker=marker, s=30, zorder=2)
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("log10 (f / Hz)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    cb.ax.tick_params(labelsize=FONT_SIZE)

    lim_igual(ax, x[manter], y[manter])

    ax.set_xlabel("Z' (Ω)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    ax.set_ylabel("-Z'' (Ω)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    ax.set_title(f"{titulo}",
                 fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    ax.tick_params(labelsize=FONT_SIZE)
    """    
    ax.text(0.03, 0.97,
            f"{int(manter.sum())}/{n_total} pontos no espectro validado "
            f"({100 * manter.sum() / n_total:.0f} %)\n"
            f"{f[manter].max():.4g} a {f[manter].min():.4g} Hz\nlimite |res| ≤ {LIMITE_RESIDUO * 100:g} %",
            transform=ax.transAxes, ha="left", va="top",
            fontsize=FONT_SIZE, fontname=FONT_FAMILY,
            bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))
    """    
    ax.grid(alpha=0.3)
    fig.tight_layout(); salvar_figura(fig, caminho, dpi=170)


def fig_validado_par(caminho, grupo, bat, registros_par):
    """Junta no mesmo grafico os pares correspondentes mantendo exatamente a estetica de fig_validado
    (gradiente viridis para log10(f/Hz), linhas cinzas '0.75' e proporcao 1:1), sem nomes de pastas,
    com legenda dos simbolos ('o' e '^') no canto superior esquerdo e todos os textos em Arial 18."""
    validos = [(cfg, d) for cfg, d in registros_par if d["manter"].sum() >= 2]
    if not validos:
        return False

    fig, ax = plt.subplots(figsize=(7.0, 5.6))

    # Escala unica de log10(f) para que a barra viridis represente a mesma frequencia nas duas curvas
    all_logf = np.concatenate([np.log10(d["f"][d["manter"]]) for _, d in validos])
    norm = plt.Normalize(vmin=np.min(all_logf), vmax=np.max(all_logf))

    X, Y = [], []
    sc = None
    legend_handles = []

    for cfg_pot, d in validos:
        f, Z, manter = d["f"], d["Z"], d["manter"]
        x, y = Z.real, -Z.imag

        for i, j in corridas(manter):
            ax.plot(x[i:j], y[i:j], "-", lw=0.7, color="0.75", zorder=1)

        sc = ax.scatter(
            x[manter], y[manter],
            c=np.log10(f[manter]),
            cmap="viridis",
            norm=norm,
            marker=cfg_pot["marker"],
            s=30,
            zorder=2,
        )

        X.append(x[manter])
        Y.append(y[manter])

        legend_handles.append(
            Line2D(
                [0], [0],
                marker=cfg_pot["marker"],
                color="none",
                markerfacecolor="0.35",
                markeredgecolor="0.35",
                markersize=7,
                label=cfg_pot["label"],
            )
        )

    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("log10 (f / Hz)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    cb.ax.tick_params(labelsize=FONT_SIZE)

    lim_igual(ax, np.concatenate(X), np.concatenate(Y))

    ax.set_xlabel("Z' (Ω)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    ax.set_ylabel("-Z'' (Ω)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    ax.set_title(f"{grupo} | {bat}\nespectro validado pelo Lin-KK (f ≥ {FREQ_MIN_CORTE_HZ/1e3:g} kHz)",
                 fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    ax.tick_params(labelsize=FONT_SIZE)
    ax.legend(handles=legend_handles, fontsize=FONT_SIZE, loc="upper left",
              frameon=True, facecolor="white", edgecolor="0.7", framealpha=0.9)
    ax.grid(alpha=0.3)
    fig.tight_layout(); salvar_figura(fig, caminho, dpi=170)
    return True


def fig_diagnostico(caminho, titulo, d, marker="o"):
    f, Z, falha, manter = d["f"], d["Z"], d["falha"], d["manter"]
    isolados = ~falha & ~manter
    x, y = Z.real, -Z.imag
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.2))
    a1.plot(x[manter], y[manter], linestyle="none", marker=marker, ms=4, color="tab:blue",
            label="aprovados (mantidos)")
    if isolados.any():
        a1.plot(x[isolados], y[isolados], "D", ms=6, mfc="none", color="tab:orange",
                label="aprovados isolados (removidos)")
    if falha.any():
        a1.plot(x[falha], y[falha], "rx", ms=7, label="reprovados")
    a1.plot(d["Z_linkk"].real, -d["Z_linkk"].imag, "-", lw=0.9, color="0.5", label="modelo Lin-KK")

    lim_igual(a1, x, y)

    a1.set_xlabel("Z' (Ω)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    a1.set_ylabel("-Z'' (Ω)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    a1.set_title(f"Nyquist - todos os pontos (f ≥ {FREQ_MIN_CORTE_HZ/1e3:g} kHz)",
                 fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    a1.tick_params(labelsize=FONT_SIZE)
    a1.legend(fontsize=FONT_SIZE)

    lim = LIMITE_RESIDUO * 100
    a2.semilogx(f, d["res_re"] * 100, "o-", ms=3, label="Δ Re")
    a2.semilogx(f, d["res_im"] * 100, "s-", ms=3, label="Δ Im")
    for yy in (lim, -lim):
        a2.axhline(yy, color="r", ls="--", lw=0.8)
    a2.axhline(0, color="k", lw=0.5)
    lo_res, hi_res = a2.get_ylim()
    a2.set_ylim(min(lo_res, -1.5 * lim), max(hi_res, 1.5 * lim))
    a2.set_xlabel("Frequência (Hz)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    a2.set_ylabel("Resíduo Lin-KK (% de |Z|)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    a2.set_title(f"Resíduos Lin-KK (limite ±{lim:g} %)",
                 fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    a2.tick_params(labelsize=FONT_SIZE)
    a2.legend(fontsize=FONT_SIZE)
    fig.suptitle(f"{titulo}  -  {int(manter.sum())}/{len(f)} pontos no espectro validado",
                 fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    fig.tight_layout(); salvar_figura(fig, caminho, dpi=150)


def fig_comparativo(caminho, itens):
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    cores = plt.cm.tab10(np.arange(len(itens)) % 10)
    X, Y = [], []
    for c, (rot, d, mk) in zip(cores, itens):
        ok = d["manter"]
        ax.plot(d["Z"].real[ok], -d["Z"].imag[ok], linestyle="none", marker=mk, ms=4, color=c, label=rot)
        for i, j in corridas(ok):
            ax.plot(d["Z"].real[i:j], -d["Z"].imag[i:j], "-", lw=0.8, color=c)
        X.append(d["Z"].real[ok])
        Y.append(-d["Z"].imag[ok])

    lim_igual(ax, np.concatenate(X), np.concatenate(Y))

    ax.set_xlabel("Z' (Ω)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    ax.set_ylabel("-Z'' (Ω)", fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    ax.set_title(f"Nyquist - pontos aprovados pelo Lin-KK (f ≥ {FREQ_MIN_CORTE_HZ/1e3:g} kHz)",
                 fontsize=FONT_SIZE, fontname=FONT_FAMILY)
    ax.tick_params(labelsize=FONT_SIZE)
    ax.grid(alpha=0.3); ax.legend(fontsize=FONT_SIZE)
    fig.tight_layout(); salvar_figura(fig, caminho, dpi=150)


# =============================================================================
# PROCESSAMENTO
# =============================================================================
def montar_fontes(entradas):
    """Retorna (fontes_cfg, fontes, out).
    fontes = [(pot_nome, grupo, bateria, caminho|None, grade_de_freq)]"""
    if not entradas:
        fontes_cfg = FONTES_POTENCIOSTATO
        out = BASE_DIR / "resultados_linkk"
    elif all(Path(e).is_dir() for e in entradas):
        if len(entradas) == 1:
            p0 = Path(entradas[0])
            subpastas_conhecidas = [
                (nome, "o" if idx == 0 else "^")
                for idx, nome in enumerate(("Potenciostato_15_10", "Potenciostato_29_10", "Potenciostato_12_11"))
                if (p0 / nome).is_dir()
            ]
            if len(subpastas_conhecidas) >= 2:
                fontes_cfg = [
                    {
                        "nome": nome,
                        "label": LABELS_PADRAO.get(nome, nome),
                        "caminho": p0 / nome,
                        "marker": mk,
                    }
                    for nome, mk in subpastas_conhecidas
                ]
                out = p0 / "resultados_linkk"
            else:
                fontes_cfg = [{
                    "nome": p0.name,
                    "label": LABELS_PADRAO.get(p0.name, p0.name),
                    "caminho": p0,
                    "marker": "o",
                }]
                out = p0 / "resultados_linkk"
        else:
            fontes_cfg = []
            for idx, e in enumerate(entradas):
                pe = Path(e)
                fontes_cfg.append({
                    "nome": pe.name,
                    "label": LABELS_PADRAO.get(pe.name, pe.name),
                    "caminho": pe,
                    "marker": "o" if idx == 0 else "^",
                })
            out = Path(entradas[0]).parent / "resultados_linkk"
    else:
        caminhos = [Path(e) for e in entradas]
        for c in caminhos:
            if not c.is_file():
                sys.exit(f"Arquivo nao encontrado: {c}")
        fontes_cfg = [{
            "nome": GRUPO_AVULSO,
            "label": GRUPO_AVULSO,
            "caminho": None,
            "marker": "o",
        }]
        fontes = [
            (GRUPO_AVULSO, GRUPO_AVULSO, re.sub(r"^(\d+_)?EIS_\w+?_bateria_", "", c.stem), c, FREQ_GRID_AVULSOS)
            for c in caminhos
        ]
        return fontes_cfg, fontes, caminhos[0].parent / "resultados_linkk"

    for cfg in fontes_cfg:
        if not cfg["caminho"].is_dir():
            sys.exit(f"Diretorio nao encontrado: {cfg['caminho']}")

    fontes = [
        (cfg["nome"], g, b, None, FREQ_GRID)
        for cfg in fontes_cfg
        for g, bs in GRUPOS.items()
        for b in bs
    ]
    return fontes_cfg, fontes, out


def resolver_pares(fontes_cfg):
    """Retorna os pares (pasta_saida, nome_bolinhas, nome_triangulos) ativos para esta execucao."""
    nomes_ativos = {c["nome"] for c in fontes_cfg}
    pares = [
        p for p in PARES_COMPARATIVOS
        if p["referencia"] in nomes_ativos and p["comparado"] in nomes_ativos
    ]
    if pares:
        return pares
    # Fallback se pastas personalizadas forem passadas via linha de comando
    if len(fontes_cfg) >= 2 and fontes_cfg[0]["nome"] != GRUPO_AVULSO:
        ref = fontes_cfg[0]["nome"]
        return [
            {
                "pasta_saida": f"{slug(ref)}_vs_{slug(c['nome'])}",
                "referencia": ref,
                "comparado": c["nome"],
            }
            for c in fontes_cfg[1:]
        ]
    return []


def main(fontes_cfg, fontes, out):
    out = Path(out)
    os.makedirs(_caminho_win(out / "figuras"), exist_ok=True)
    os.makedirs(_caminho_win(out / "figuras" / "pares_comparativos"), exist_ok=True)
    os.makedirs(_caminho_win(out / "dados_validados"), exist_ok=True)
    pasta_excels_filtrados = out / "excels_acima_3kHz"
    os.makedirs(_caminho_win(pasta_excels_filtrados), exist_ok=True)

    mapa_cfg = {cfg["nome"]: cfg for cfg in fontes_cfg}
    esp, falhas = {}, []

    for pot_nome, grupo, bat, caminho, grid in fontes:
        try:
            if caminho is None:
                root_pot = mapa_cfg[pot_nome]["caminho"]
                pasta_g = achar_pasta(root_pot, grupo)
                if pasta_g is None:
                    raise FileNotFoundError(f"pasta de grupo nao encontrada em {pot_nome}: '{grupo}'")
                pasta_e = achar_pasta(achar_pasta(pasta_g, bat), "EIS")
                if pasta_e is None:
                    raise FileNotFoundError(f"pasta {bat}/EIS nao encontrada em {pot_nome}/{grupo}")
                arq_orig, aviso = achar_xlsx(pasta_e)
                if arq_orig is None:
                    raise FileNotFoundError(aviso)
                if aviso:
                    log(f"[AVISO] {pot_nome} | {grupo} | {bat}: {aviso}")
            else:
                arq_orig = caminho

            tag = f"{slug(pot_nome)}__{slug(grupo)}__{slug(bat)}"
            arq_filtrado = pasta_excels_filtrados / f"{tag}__acima_3kHz.xlsx"
            n_orig, origem_orig = gerar_excel_acima_corte(
                arq_orig, grid, arq_filtrado, f_corte=FREQ_MIN_CORTE_HZ
            )

            df = ler_eis(arq_filtrado, grid)
            if len(df) < MIN_PONTOS:
                raise ValueError(f"poucos pontos validos apos corte de 3 kHz ({len(df)})")
            log(f"[INFO] {pot_nome} | {grupo} | {bat}: Excel filtrado gerado ('{arq_filtrado.name}') com "
                f"{len(df)}/{n_orig} pontos (f >= {FREQ_MIN_CORTE_HZ/1e3:g} kHz; "
                f"freq original: {origem_orig})")

            zabs = np.hypot(df["zre"], df["neg_zim"]).to_numpy()
            if zabs[0] > zabs[-1]:
                log(f"[AVISO] {pot_nome} | {grupo} | {bat}: |Z| em alta frequencia e maior que em baixa; "
                    f"confira a ordem das linhas (grade['ordem'])")
            M, mu, Z, Z_fit, rr, ri = rodar_linkk(df)
            falha = (np.abs(rr) > LIMITE_RESIDUO) | (np.abs(ri) > LIMITE_RESIDUO)
            esp[(pot_nome, grupo, bat)] = dict(
                arquivo_original=arq_orig.name,
                arquivo=arq_filtrado.name,
                n_original=n_orig,
                f=df["f"].to_numpy(), Z=Z, Z_linkk=Z_fit,
                res_re=rr, res_im=ri, falha=falha, M=int(M), mu=float(mu)
            )
            log(f"[OK] Lin-KK {pot_nome} | {grupo} | {bat}: {int((~falha).sum())}/{len(df)} pontos aprovados no Lin-KK "
                f"(M={M}, mu={mu:.2f})")
        except Exception as exc:  # noqa: BLE001
            falhas.append((f"{pot_nome} | {grupo} | {bat}", str(exc)))
            log(f"[ERRO] {pot_nome} | {grupo} | {bat}: {exc}")

    if not esp:
        sys.exit("Nenhum espectro processado; veja os erros acima.")

    linhas, tabelas, itens_comp = [], {}, []
    for (pot_nome, grupo, bat), d in esp.items():
        cfg_pot = mapa_cfg[pot_nome]
        rotulo = bat if pot_nome == GRUPO_AVULSO else f"{cfg_pot['label']} | {grupo} | {bat}"
        tag = f"{slug(pot_nome)}__{slug(grupo)}__{slug(bat)}"
        f, Z, falha = d["f"], d["Z"], d["falha"]
        ok = ~falha
        manter = np.zeros(len(f), bool)                  # aprovados em corridas >= minimo
        for i, j in corridas(ok):
            if j - i >= MIN_APROVADOS_CONSECUTIVOS:
                manter[i:j] = True
        d["manter"] = manter
        n, n_ok, n_man = len(f), int(ok.sum()), int(manter.sum())
        if n_ok > n_man:
            log(f"[INFO] {rotulo}: {n_ok - n_man} ponto(s) aprovado(s) isolado(s) removido(s) "
                f"({texto_faixas(f, ok & ~manter)}).")

        linhas.append({
            "Condição": cfg_pot["label"],
            "Potenciostato": pot_nome,
            "Pasta": grupo, "Bateria": bat,
            "Arquivo original": d["arquivo_original"],
            "Arquivo filtrado (>= 3 kHz)": d["arquivo"],
            "N pontos originais": d["n_original"],
            "N pontos (>= 3 kHz)": n,
            "Aprovados no Lin-KK": n_ok, "Reprovados": int(falha.sum()),
            "Aprovados isolados removidos": n_ok - n_man,
            "Pontos no espectro validado": n_man,
            "% no espectro validado": round(100 * n_man / n, 1),
            "Faixa do espectro validado (Hz)": f"{f[manter].max():.4g} a {f[manter].min():.4g}" if n_man else "-",
            "Faixa(s) com reprovados (Hz)": texto_faixas(f, falha),
            "Lin-KK: nº de RC (M)": d["M"], "Lin-KK: mu": round(d["mu"], 3),
            "Limite do resíduo (%)": LIMITE_RESIDUO * 100,
        })

        if n_man >= 2:
            fig_validado(out / "figuras" / f"{tag}__nyquist_validado.png", rotulo,
                         f, Z, manter, n, marker=cfg_pot["marker"])
            itens_comp.append((rotulo, d, cfg_pot["marker"]))
        else:
            log(f"[AVISO] {rotulo}: menos de 2 pontos aprovados; sem figura de espectro validado.")
        fig_diagnostico(out / "figuras" / f"{tag}__linkk_diagnostico.png", rotulo, d,
                        marker=cfg_pot["marker"])

        tab = pd.DataFrame({
            "freq_Hz": f, "Zprime_Ohm": Z.real, "negZdoubleprime_Ohm": -Z.imag,
            "res_Re_LinKK_pct": d["res_re"] * 100, "res_Im_LinKK_pct": d["res_im"] * 100,
            "aprovado_LinKK": ok, "no_espectro_validado": manter,
        })
        csv_str = tab[manter].drop(columns=["aprovado_LinKK", "no_espectro_validado"]).to_csv(
            index=False, sep=";", decimal=",", lineterminator="\n"
        )
        gravar_texto_seguro(out / "dados_validados" / f"{tag}.csv", csv_str, encoding="utf-8-sig")

        if pot_nome == GRUPO_AVULSO:
            sigla = f"{len(tabelas) + 1}_{re.sub(r'[^0-9A-Za-z]+', '_', bat)}"
        else:
            pot_curto = re.sub(r"[^0-9A-Za-z]+", "", pot_nome)[-5:]
            grp_curto = re.sub(r"[^0-9A-Za-z]+", "", grupo)[:7]
            bat_curto = bat.split()[-1]
            sigla = f"{pot_curto}_{grp_curto}_{bat_curto}"
        tabelas[sigla[:25]] = tab

    # =========================================================================
    # PARES COMPARATIVOS:
    #   1) Potenciostato_15_10 (bolinhas 'o') vs Potenciostato_29_10 (triangulos '^')
    #   2) Potenciostato_15_10 (bolinhas 'o') vs Potenciostato_12_11 (triangulos '^')
    # =========================================================================
    pares_ativos = resolver_pares(fontes_cfg)
    for par in pares_ativos:
        pasta_par = out / "figuras" / "pares_comparativos" / par["pasta_saida"]
        os.makedirs(_caminho_win(pasta_par), exist_ok=True)

        cfg_ref = {**mapa_cfg[par["referencia"]], "marker": "o"}   # bolinhas
        cfg_cmp = {**mapa_cfg[par["comparado"]], "marker": "^"}    # triangulos

        for grupo, baterias in GRUPOS.items():
            for bat in baterias:
                registros_par = []
                for cfg_item in (cfg_ref, cfg_cmp):
                    chave = (cfg_item["nome"], grupo, bat)
                    if chave in esp:
                        registros_par.append((cfg_item, esp[chave]))
                if registros_par:
                    arq_par = pasta_par / f"{slug(grupo)}__{slug(bat)}__nyquist_validado.png"
                    if fig_validado_par(arq_par, grupo, bat, registros_par):
                        log(f"[OK] Par ({par['pasta_saida']}) gerado: {arq_par.name}")

    if itens_comp:
        fig_comparativo(out / "figuras" / "00_nyquist_validado_comparativo.png", itens_comp)

    resumo = pd.DataFrame(linhas)
    parametros = {"FREQ_MIN_CORTE_HZ": FREQ_MIN_CORTE_HZ,
                  "linkk (impedance.py)": LINKK, "limite_residuo_relativo_a_|Z|": LIMITE_RESIDUO,
                  "criterio": "ponto reprovado se |res_Re| ou |res_Im| > limite; so os aprovados sao mostrados",
                  "MIN_APROVADOS_CONSECUTIVOS": MIN_APROVADOS_CONSECUTIVOS,
                  "FREQ_GRID (modo pastas)": FREQ_GRID,
                  "FREQ_GRID_AVULSOS (modo arquivos)": FREQ_GRID_AVULSOS,
                  "potenciostatos": [{"nome": c["nome"], "label": c["label"],
                                      "caminho": str(c["caminho"]), "marker": c["marker"]}
                                    for c in fontes_cfg],
                  "pares_comparativos": pares_ativos,
                  "grupos (modo pastas)": GRUPOS}
    gravar_texto_seguro(
        out / "parametros_script.json",
        json.dumps(parametros, indent=2, ensure_ascii=False),
        encoding="utf-8"
    )

    buf_xlsx = io.BytesIO()
    with pd.ExcelWriter(buf_xlsx, engine="openpyxl") as xw:
        resumo.to_excel(xw, sheet_name="Resumo_LinKK", index=False)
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
    gravar_bytes_seguro(out / "resultados_linkk.xlsx", buf_xlsx.getvalue())

    gravar_texto_seguro(out / "log.txt", "\n".join(LOG), encoding="utf-8")
    print(f"\nResultados salvos em: {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="EIS: teste Lin-KK e espectro validado (sem ajuste)")
    ap.add_argument("entradas", nargs="*",
                    help="(nada) = pastas em BASE_DIR; uma pasta = ROOT alternativo; "
                         "ou uma lista de arquivos .xlsx/.csv avulsos")
    ap.add_argument("--saida", help="pasta de saida (padrao: ver docstring)")
    args = ap.parse_args()
    fontes_cfg, fontes, out = montar_fontes(args.entradas)
    main(fontes_cfg, fontes, args.saida or out)
