#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
EIS - teste Lin-KK e espectro validado para pares selecionados (sem ajuste de circuito)
=======================================================================================

Processa os 4 pares selecionados das pastas Potenciostato_15_10, Potenciostato_29_10
e Potenciostato_12_11:
  1. 0 min | bateria 01: Potenciostato_15_10 (bolinhas 'o') vs Potenciostato_29_10 (triangulos '^')
  2. GO    | bateria 02: Potenciostato_15_10 (bolinhas 'o') vs Potenciostato_29_10 (triangulos '^')
  3. 0 min | bateria 03: Potenciostato_15_10 (bolinhas 'o') vs Potenciostato_12_11 (triangulos '^')
  4. GO    | bateria 03: Potenciostato_15_10 (bolinhas 'o') vs Potenciostato_12_11 (triangulos '^')

Para cada espectro:
  1. le o .xlsx (Column 1 = Z', Column 2 = -Z''; frequencia do arquivo ou reconstruida);
  2. filtra os pontos com frequencia >= FREQ_MIN_CORTE_HZ e salva um novo .xlsx filtrado;
  3. reabre esse novo .xlsx e roda o teste Lin-KK (Schonleber et al., 2014) com parametros FIXOS;
  4. marca como reprovado todo ponto com |residuo| > LIMITE_RESIDUO (parte real OU imaginaria);
  5. plota SOMENTE os pontos aprovados (Nyquist, eixos com o mesmo intervalo automatico,
     gradiente viridis para log10(f / Hz), legenda no canto superior esquerdo e fonte Arial 18):
       - 1 grafico individual por par em figuras/pares_selecionados/
       - 1 painel 2x2 reunindo os 4 pares em figuras/00_painel_4_pares_nyquist.png

Nenhum circuito equivalente e ajustado.

Uso:
    pip install impedance pandas openpyxl matplotlib numpy
    python eis_linkk_validado.py
    python eis_linkk_validado.py "C:\\caminho\\Resultados Experimentais"
    python eis_linkk_validado.py --saida "C:\\saida"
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
    "Potenciostato_29_10": "Com fibroína referência",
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

# Pares exatos a plotar (referencia = bolinhas 'o'; comparado = triangulos '^')
PARES_SELECIONADOS = [
    {
        "id": "01",
        "letra": "a",
        "grupo": "0 min",
        "bateria": "bateria 01",
        "referencia": "Potenciostato_15_10",
        "comparado": "Potenciostato_29_10",
    },
    {
        "id": "02",
        "letra": "b",
        "grupo": "GO",
        "bateria": "bateria 02",
        "referencia": "Potenciostato_15_10",
        "comparado": "Potenciostato_29_10",
    },
    {
        "id": "03",
        "letra": "c",
        "grupo": "0 min",
        "bateria": "bateria 03",
        "referencia": "Potenciostato_15_10",
        "comparado": "Potenciostato_12_11",
    },
    {
        "id": "04",
        "letra": "d",
        "grupo": "GO",
        "bateria": "bateria 03",
        "referencia": "Potenciostato_15_10",
        "comparado": "Potenciostato_12_11",
    },
]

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
    """Localiza subpasta por nome normalizado (casa '0 min' com '0 min - estabilizado')."""
    if not pai or not pai.is_dir():
        return None
    alvo = _norm(nome)
    dirs = [p for p in pai.iterdir() if p.is_dir()]
    for p in dirs:
        if _norm(p.name) == alvo:
            return p
    alvo_base = alvo.split("-")[0].strip()
    for p in dirs:
        if _norm(p.name).split("-")[0].strip() == alvo_base:
            return p
    for p in dirs:
        if _norm(p.name).startswith(alvo_base + " "):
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
