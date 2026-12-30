#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
EIS - teste Lin-KK e espectro validado (sem ajuste de circuito)
================================================================

Para cada espectro:
  1. le o .xlsx (Column 1 = Z', Column 2 = -Z''; frequencia do arquivo ou reconstruida);
  2. filtra os pontos com frequencia >= FREQ_MIN_CORTE_HZ e salva um novo .xlsx filtrado;
  3. reabre esse novo .xlsx e roda o teste Lin-KK (Schonleber et al., 2014) com parametros FIXOS;
  4. marca como reprovado todo ponto com |residuo| > LIMITE_RESIDUO (parte real OU imaginaria);
  5. mostra o espectro SOMENTE com os pontos aprovados (Nyquist, eixos com o mesmo intervalo automatico).
     Pontos aprovados "isolados" (corrida < MIN_APROVADOS_CONSECUTIVOS, no meio de reprovados)
     tambem sao removidos e contados no resumo; MIN_APROVADOS_CONSECUTIVOS = 1 desliga isso.

Nenhum circuito equivalente e ajustado.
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
import numpy as np
import pandas as pd
from impedance.validation import linKK
from impedance.models.circuits.elements import circuit_elements
from openpyxl.styles import Font

# Compatibilidade NumPy >= 2 (impedance.py 1.7.x avalia repr(np.float64) com eval()).
circuit_elements.setdefault("np", np)

# =============================================================================
# ESTETICA PADRAO DOS GRAFICOS (Arial 12, eixos 1.5, ticks in, 300 DPI)
# =============================================================================
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 12,
    "axes.labelsize": 12,
    "axes.labelweight": "bold",
    "axes.linewidth": 1.5,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.width": 1.5,
    "ytick.major.width": 1.5,
    "xtick.minor.width": 1.0,
    "ytick.minor.width": 1.0,
    "legend.fontsize": 12,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})


def aplicar_estetica_eixos(ax):
    """Garante espessura 1.5 nas 4 bordas e ticks apontando para dentro."""
    for spine in ax.spines.values():
        spine.set_linewidth(1.5)
    ax.tick_params(axis="both", which="both", direction="in", width=1.5, labelsize=12)


# =============================================================================
# CONFIGURACAO
# =============================================================================
ROOTS = [
    Path(
        r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
        r"\Área de Trabalho\TCC\Resultados Experimentais\Potenciostato_15_10"
    ),
    Path(
        r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
        r"\Área de Trabalho\TCC\Resultados Experimentais\Potenciostato_29_10"
    ),
    Path(
        r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
        r"\Área de Trabalho\TCC\Resultados Experimentais\Potenciostato_12_11"
    ),
]

# Mantido por compatibilidade caso algum trecho externo referencie ROOT
ROOT = ROOTS[0]

# Pastas de interesse e baterias de cada uma (modo pastas: <grupo>/<bateria>/EIS/*.xlsx)
GRUPOS = {
    "0 min": ["bateria 01", "bateria 02", "bateria 03", "bateria 04"],
    "GO": ["bateria 01", "bateria 02", "bateria 03", "bateria 04"],
    "1 h": ["bateria 01", "bateria 02", "bateria 03", "bateria 04"],
    "30 min": ["bateria 01", "bateria 02", "bateria 03", "bateria 04"]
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

    # Filtra apenas frequencias >= f_corte, com pequena tolerancia numerica
    df_filtrado = df_bruto[df_bruto["f"] >= f_corte * (1.0 - 1e-9)].copy().reset_index(drop=True)

    # Salva o novo Excel em memoria e grava com seguranca no disco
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
# FIGURAS (300 DPI, Arial 12, sem conectar os pontos)
# =============================================================================
def salvar_figura(fig, caminho, dpi=300):
    """Salva PNG em 300 DPI via buffer com suporte a caminhos longos e OneDrive no Windows."""
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi)
    plt.close(fig)
    gravar_bytes_seguro(caminho, buffer.getvalue())


def lim_igual(ax, x, y, margem=0.05):
    """Define automaticamente o mesmo intervalo [lo, hi] em X e Y a partir dos dados (aspecto 1:1)."""
    lo = min(np.min(x), np.min(y))
    hi = max(np.max(x), np.max(y))
    m = margem * (hi - lo if hi > lo else 1.0)
    ax.set_xlim(lo - m, hi + m)
    ax.set_ylim(lo - m, hi + m)
    ax.set_aspect("equal", adjustable="box")


def fig_validado(caminho, titulo, f, Z, manter, n_total):
    x, y = Z.real, -Z.imag
    fig, ax = plt.subplots(figsize=(7.0, 5.6))

    # Apenas pontos, sem linhas conectando
    sc = ax.scatter(
        x[manter], y[manter],
        c=np.log10(f[manter]), cmap="viridis", s=30, zorder=2,
        label=titulo
    )
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("log10 (f / Hz)", fontsize=12, fontweight="bold")
    cb.ax.tick_params(direction="in", width=1.5, labelsize=12)
    for spine in cb.ax.spines.values():
        spine.set_linewidth(1.5)

    lim_igual(ax, x[manter], y[manter])
    aplicar_estetica_eixos(ax)

    ax.set_xlabel("Z' (Ω)", fontsize=12, fontweight="bold")
    ax.set_ylabel("-Z'' (Ω)", fontsize=12, fontweight="bold")
    ax.set_title(
        f"{titulo}",
        fontsize=12, fontweight="bold"
    )
    ax.legend(loc="best", fontsize=12)
    fig.tight_layout()
    salvar_figura(fig, caminho, dpi=300)


def fig_diagnostico(caminho, titulo, d):
    f, Z, falha, manter = d["f"], d["Z"], d["falha"], d["manter"]
    isolados = ~falha & ~manter
    x, y = Z.real, -Z.imag
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.5))

    # Sem linhas conectando os pontos
    a1.plot(x[manter], y[manter], "o", linestyle="none", ms=5, color="tab:blue", label="aprovados (mantidos)")
    if isolados.any():
        a1.plot(x[isolados], y[isolados], "D", linestyle="none", ms=6, mfc="none", color="tab:orange",
                label="aprovados isolados (removidos)")
    if falha.any():
        a1.plot(x[falha], y[falha], "rx", linestyle="none", ms=7, label="reprovados")
    a1.plot(d["Z_linkk"].real, -d["Z_linkk"].imag, "^", linestyle="none", ms=4, color="0.5", label="modelo Lin-KK")

    lim_igual(a1, x, y)
    aplicar_estetica_eixos(a1)

    a1.set_xlabel("Z' (Ω)", fontsize=12, fontweight="bold")
    a1.set_ylabel("-Z'' (Ω)", fontsize=12, fontweight="bold")
    a1.set_title(f"Nyquist - todos os pontos (f ≥ {FREQ_MIN_CORTE_HZ/1e3:g} kHz)", fontsize=12, fontweight="bold")
    a1.legend(fontsize=12)

    lim = LIMITE_RESIDUO * 100
    # Sem linhas conectando os residuos
    a2.semilogx(f, d["res_re"] * 100, "o", linestyle="none", ms=4, label="Δ Re")
    a2.semilogx(f, d["res_im"] * 100, "s", linestyle="none", ms=4, label="Δ Im")
    for yy in (lim, -lim):
        a2.axhline(yy, color="r", ls="--", lw=1.0)
    a2.axhline(0, color="k", lw=0.8)
    lo_res, hi_res = a2.get_ylim()
    a2.set_ylim(min(lo_res, -1.5 * lim), max(hi_res, 1.5 * lim))
    aplicar_estetica_eixos(a2)

    a2.set_xlabel("Frequência (Hz)", fontsize=12, fontweight="bold")
    a2.set_ylabel("Resíduo Lin-KK (% de |Z|)", fontsize=12, fontweight="bold")
    a2.set_title(f"Resíduos Lin-KK (limite ±{lim:g} %)", fontsize=12, fontweight="bold")
    a2.legend(fontsize=12)

    fig.suptitle(f"{titulo}  -  {int(manter.sum())}/{len(f)} pontos no espectro validado",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    salvar_figura(fig, caminho, dpi=300)


def fig_comparativo(caminho, itens):
    fig, ax = plt.subplots(figsize=(8.0, 6.8))
    cores = plt.cm.tab10(np.linspace(0, 1, max(len(itens), 10)))
    X, Y = [], []
    for c, (rot, d) in zip(cores, itens):
        ok = d["manter"]
        # Apenas marcadores ("o"), sem linhas conectando os pontos
        ax.plot(d["Z"].real[ok], -d["Z"].imag[ok], "o", linestyle="none", ms=5, color=c, label=rot)
        X.append(d["Z"].real[ok])
        Y.append(-d["Z"].imag[ok])

    lim_igual(ax, np.concatenate(X), np.concatenate(Y))
    aplicar_estetica_eixos(ax)

    ax.set_xlabel("Z' (Ω)", fontsize=12, fontweight="bold")
    ax.set_ylabel("-Z'' (Ω)", fontsize=12, fontweight="bold")
    ax.set_title(f"Nyquist - pontos aprovados pelo Lin-KK (f ≥ {FREQ_MIN_CORTE_HZ/1e3:g} kHz)",
                 fontsize=12, fontweight="bold")
    ax.legend(fontsize=12, loc="best")
    fig.tight_layout()
    salvar_figura(fig, caminho, dpi=300)


# =============================================================================
# PROCESSAMENTO
# =============================================================================
def montar_fontes(entradas, root_padrao=None):
    """Retorna (fontes, root, out). fontes = [(grupo, bateria, caminho|None, grade_de_freq)]."""
    if not entradas or (len(entradas) == 1 and Path(entradas[0]).is_dir()):
        root = Path(entradas[0]) if entradas else Path(root_padrao or ROOT)
        if not root.is_dir():
            sys.exit(f"Diretorio nao encontrado: {root}")
        fontes = [(g, b, None, FREQ_GRID) for g, bs in GRUPOS.items() for b in bs]
        return fontes, root, root / "resultados_linkk"
    caminhos = [Path(e) for e in entradas]
    for c in caminhos:
        if not c.is_file():
            sys.exit(f"Arquivo nao encontrado: {c}")
    fontes = [(GRUPO_AVULSO, re.sub(r"^(\d+_)?EIS_\w+?_bateria_", "", c.stem), c, FREQ_GRID_AVULSOS)
              for c in caminhos]
    return fontes, None, caminhos[0].parent / "resultados_linkk"


def main(fontes, root, out):
    out = Path(out)
    os.makedirs(_caminho_win(out / "figuras"), exist_ok=True)
    os.makedirs(_caminho_win(out / "dados_validados"), exist_ok=True)
    pasta_excels_filtrados = out / "excels_acima_3kHz"
    os.makedirs(_caminho_win(pasta_excels_filtrados), exist_ok=True)

    esp, falhas = {}, []
    for grupo, bat, caminho, grid in fontes:
        try:
            if caminho is None:                      # modo pastas: <grupo>/<bat>/EIS/*.xlsx
                pasta_g = achar_pasta(root, grupo)
                if pasta_g is None:
                    raise FileNotFoundError(f"pasta de grupo nao encontrada: '{grupo}'")
                pasta_e = achar_pasta(achar_pasta(pasta_g, bat), "EIS")
                if pasta_e is None:
                    raise FileNotFoundError("pasta bateria/EIS nao encontrada")
                arq_orig, aviso = achar_xlsx(pasta_e)
                if arq_orig is None:
                    raise FileNotFoundError(aviso)
                if aviso:
                    log(f"[AVISO] {grupo} / {bat}: {aviso}")
            else:
                arq_orig = caminho

            # 1) Gera o novo Excel sem as linhas associadas a frequencias < FREQ_MIN_CORTE_HZ
            tag = f"{slug(grupo)}__{slug(bat)}"
            arq_filtrado = pasta_excels_filtrados / f"{tag}__acima_3kHz.xlsx"
            n_orig, origem_orig = gerar_excel_acima_corte(
                arq_orig, grid, arq_filtrado, f_corte=FREQ_MIN_CORTE_HZ
            )

            # 2) Todas as etapas posteriores sao feitas lendo o NOVO Excel gerado
            df = ler_eis(arq_filtrado, grid)
            if len(df) < MIN_PONTOS:
                raise ValueError(f"poucos pontos validos apos corte ({len(df)})")
            log(f"[INFO] {grupo} / {bat}: Excel filtrado gerado ('{arq_filtrado.name}') com "
                f"{len(df)}/{n_orig} pontos (f >= {FREQ_MIN_CORTE_HZ/1e3:g} kHz; "
                f"freq original: {origem_orig})")

            zabs = np.hypot(df["zre"], df["neg_zim"]).to_numpy()
            if zabs[0] > zabs[-1]:
                log(f"[AVISO] {grupo} / {bat}: |Z| em alta frequencia e maior que em baixa; "
                    f"confira a ordem das linhas (grade['ordem'])")
            M, mu, Z, Z_fit, rr, ri = rodar_linkk(df)
            falha = (np.abs(rr) > LIMITE_RESIDUO) | (np.abs(ri) > LIMITE_RESIDUO)
            esp[(grupo, bat)] = dict(
                arquivo_original=arq_orig.name,
                arquivo=arq_filtrado.name,
                n_original=n_orig,
                f=df["f"].to_numpy(), Z=Z, Z_linkk=Z_fit,
                res_re=rr, res_im=ri, falha=falha, M=int(M), mu=float(mu)
            )
            log(f"[OK] Lin-KK {grupo} / {bat}: {int((~falha).sum())}/{len(df)} pontos aprovados no Lin-KK "
                f"(M={M}, mu={mu:.2f})")
        except Exception as exc:  # noqa: BLE001
            falhas.append((f"{grupo} / {bat}", str(exc)))
            log(f"[ERRO] {grupo} / {bat}: {exc}")

    if not esp:
        log(f"[AVISO] Nenhum espectro processado em {root}; veja os erros acima.")
        return

    linhas, tabelas, itens_comp = [], {}, []
    for (grupo, bat), d in esp.items():
        rotulo = bat if grupo == GRUPO_AVULSO else f"{grupo} | {bat}"
        tag = f"{slug(grupo)}__{slug(bat)}"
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
                         f, Z, manter, n)
            itens_comp.append((rotulo, d))
        else:
            log(f"[AVISO] {rotulo}: menos de 2 pontos aprovados; sem figura de espectro validado.")
        fig_diagnostico(out / "figuras" / f"{tag}__linkk_diagnostico.png", rotulo, d)

        tab = pd.DataFrame({
            "freq_Hz": f, "Zprime_Ohm": Z.real, "negZdoubleprime_Ohm": -Z.imag,
            "res_Re_LinKK_pct": d["res_re"] * 100, "res_Im_LinKK_pct": d["res_im"] * 100,
            "aprovado_LinKK": ok, "no_espectro_validado": manter,
        })
        csv_str = tab[manter].drop(columns=["aprovado_LinKK", "no_espectro_validado"]).to_csv(
            index=False, sep=";", decimal=",", lineterminator="\n"
        )
        gravar_texto_seguro(out / "dados_validados" / f"{tag}.csv", csv_str, encoding="utf-8-sig")

        if grupo == GRUPO_AVULSO:
            sigla = f"{len(tabelas) + 1}_{re.sub(r'[^0-9A-Za-z]+', '_', bat)}"
        else:
            sigla = f"{re.sub(r'[^0-9A-Za-z]+', '', grupo)[:8]}_{bat.split()[-1]}"
        tabelas[sigla[:25]] = tab

    if itens_comp:
        fig_comparativo(out / "figuras" / "00_nyquist_validado_comparativo.png", itens_comp)

    resumo = pd.DataFrame(linhas)
    parametros = {"FREQ_MIN_CORTE_HZ": FREQ_MIN_CORTE_HZ,
                  "linkk (impedance.py)": LINKK, "limite_residuo_relativo_a_|Z|": LIMITE_RESIDUO,
                  "criterio": "ponto reprovado se |res_Re| ou |res_Im| > limite; so os aprovados sao mostrados",
                  "MIN_APROVADOS_CONSECUTIVOS": MIN_APROVADOS_CONSECUTIVOS,
                  "FREQ_GRID (modo pastas)": FREQ_GRID,
                  "FREQ_GRID_AVULSOS (modo arquivos)": FREQ_GRID_AVULSOS,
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
                    help="(nada) = pastas em ROOTS; uma pasta = ROOT alternativo; "
                         "ou uma lista de arquivos .xlsx/.csv avulsos")
    ap.add_argument("--saida", help="pasta de saida (padrao: <ROOT>/resultados_linkk)")
    args = ap.parse_args()

    if not args.entradas:
        for pasta_root in ROOTS:
            LOG.clear()
            if not Path(_caminho_win(pasta_root)).is_dir():
                print(f"[AVISO] Diretorio nao encontrado, pulando: {pasta_root}")
                continue
            print(f"\n{'=' * 70}\nProcessando: {pasta_root}\n{'=' * 70}")
            fontes = [(g, b, None, FREQ_GRID) for g, bs in GRUPOS.items() for b in bs]
            pasta_saida = (Path(args.saida) / pasta_root.name) if args.saida else (pasta_root / "resultados_linkk")
            main(fontes, pasta_root, pasta_saida)
    else:
        fontes, root, out = montar_fontes(args.entradas)
        main(fontes, root, args.saida or out)
