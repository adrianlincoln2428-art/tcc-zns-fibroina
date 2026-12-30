#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Nyquist (EIS) das baterias – campanhas do potenciostato 15/10, 29/10 e 12/11.

Para cada campanha/grupo/bateria de interesse:
  1. entra em  <campanha>/<grupo>/<bateria>/EIS
  2. lê o .xlsx (coluna 1 = Z', coluna 2 = -Z'')
  3. plota o Nyquist (Arial 12, eixos 1,5, ticks para dentro, sem legenda, 300 DPI)
  4. calcula métricas escalares model-free
  5. organiza gráficos + métricas em uma pasta de saída

Uso:
    python nyquist_eis.py              # processa as 3 campanhas
    python nyquist_eis.py 15_10 29_10  # processa só as campanhas indicadas

Dependências: numpy, pandas, matplotlib, openpyxl
"""
import os
import re
import sys
import unicodedata
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

# ----------------------------------------------------------------------------
# CONFIGURAÇÃO
# ----------------------------------------------------------------------------
BASE_DIR = Path(os.environ.get(
    "EIS_BASE_DIR",
    r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
    r"\Área de Trabalho\TCC\Resultados Experimentais",
))
OUT_DIR = BASE_DIR / "Analise_EIS_Nyquist"

CAMPANHAS = {
    "15_10": {
        "pasta": "Potenciostato_15_10",
        "grupos": {
            "0 min - estabilizado": ["bateria 01", "bateria 03"],
            "GO": ["bateria 02", "bateria 03"],
        },
    },
    "29_10": {
        "pasta": "Potenciostato_29_10",
        "grupos": {
            "0 min": ["bateria 01", "bateria 03"],
            "GO": ["bateria 02", "bateria 03"],
        },
    },
    "12_11": {
        # ATENÇÃO: no pedido original o caminho desta campanha apareceu como
        # "Potenciostato_29_10" (provável cópia). Ajuste aqui se necessário.
        "pasta": "Potenciostato_12_11",
        "grupos": {
            "0 min": ["bateria 01", "bateria 03"],
            "GO": ["bateria 02", "bateria 03"],
        },
    },
}

# (nome da cor em português, código hex) – uma cor fixa por curva no gráfico sobreposto
CORES = [
    ("preto", "#000000"),
    ("vermelho", "#d62728"),
    ("azul", "#1f77b4"),
    ("verde", "#2ca02c"),
    ("laranja", "#ff7f0e"),
    ("roxo", "#9467bd"),
]
MARCADORES = ["o", "s", "^", "D", "v", "P"]

AVISOS = []


def aviso(msg):
    AVISOS.append(msg)
    print(f"[AVISO] {msg}")


# ----------------------------------------------------------------------------
# ESTILO DO GRÁFICO
# ----------------------------------------------------------------------------
def configurar_estilo():
    disponiveis = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in disponiveis:
        aviso("Fonte Arial não encontrada neste sistema; usando alternativa "
              "(Liberation Sans/DejaVu Sans). No Windows a Arial é usada normalmente.")
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 12,
        "axes.labelsize": 12,
        "axes.labelweight": "bold",     # títulos dos eixos em negrito
        "xtick.labelsize": 12,          # números dos eixos
        "ytick.labelsize": 12,
        "axes.linewidth": 1.5,          # espessura dos eixos
        "xtick.major.width": 1.5,
        "ytick.major.width": 1.5,
        "xtick.direction": "in",        # ticks para dentro
        "ytick.direction": "in",
        "savefig.dpi": 300,
        "figure.dpi": 100,
    })


# ----------------------------------------------------------------------------
# LOCALIZAÇÃO DE PASTAS/ARQUIVOS (tolerante a hífen/en-dash, acentos e caixa)
# ----------------------------------------------------------------------------
def _chave(nome):
    s = unicodedata.normalize("NFKD", str(nome))
    s = "".join(c for c in s if not unicodedata.combining(c)).lower()
    return re.sub(r"[^a-z0-9]", "", s)


def achar_subpasta(pai, nome):
    if pai is None or not pai.is_dir():
        return None
    alvo = _chave(nome)
    for p in sorted(pai.iterdir()):
        if p.is_dir() and _chave(p.name) == alvo:
            return p
    return None


def achar_xlsx(pasta):
    arqs = sorted(p for p in pasta.iterdir()
                  if p.is_file() and p.suffix.lower() == ".xlsx"
                  and not p.name.startswith("~$"))
    if not arqs:
        return None
    if len(arqs) > 1:
        aviso(f"{pasta}: {len(arqs)} arquivos .xlsx encontrados "
              f"({', '.join(a.name for a in arqs)}); usando '{arqs[0].name}'.")
    return arqs[0]


def ler_eis(caminho):
    """Column 1 = Z', Column 2 = -Z''. Ignora cabeçalho/linhas não numéricas."""
    bruto = pd.read_excel(caminho, header=None, usecols=[0, 1], engine="openpyxl")
    for c in bruto.columns:
        if bruto[c].dtype == object:  # aceita vírgula decimal gravada como texto
            bruto[c] = bruto[c].astype(str).str.replace(",", ".", regex=False)
    df = bruto.apply(pd.to_numeric, errors="coerce").dropna()
    if df.empty:
        raise ValueError("nenhum dado numérico nas duas primeiras colunas")
    return df.iloc[:, 0].to_numpy(float), df.iloc[:, 1].to_numpy(float)


# ----------------------------------------------------------------------------
# MÉTRICAS ESCALARES (model-free; assumem ordem de aquisição alta → baixa frequência)
# ----------------------------------------------------------------------------
def estimar_rs(zre, zim_neg):
    n = len(zre)
    limite = max(3, n // 2)
    for i in range(1, min(limite, n)):
        y0, y1 = zim_neg[i - 1], zim_neg[i]
        if y0 < 0 <= y1 and y1 != y0:
            x = zre[i - 1] + (0.0 - y0) * (zre[i] - zre[i - 1]) / (y1 - y0)
            return float(x), "interpolação no cruzamento -Z''=0"
    k = min(4, n)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _, intercepto = np.polyfit(zim_neg[:k], zre[:k], 1)
        return float(intercepto), "extrapolação linear (4 primeiros pontos) a -Z''=0"
    except Exception:
        return float("nan"), "não estimável"


def calcular_metricas(zre, zim_neg):
    rs, metodo = estimar_rs(zre, zim_neg)
    i_ap = int(np.argmax(zim_neg))
    zre_bf, zim_bf = zre[-1], zim_neg[-1]
    return {
        "n_pontos": len(zre),
        "Z'_min (Ω)": zre.min(),
        "Z'_max (Ω)": zre.max(),
        "Rs_est (Ω)": rs,
        "método_Rs": metodo,
        "-Z''_max (Ω)": zim_neg[i_ap],
        "Z' no máx. de -Z'' (Ω)": zre[i_ap],
        "Z'_baixa_freq (Ω)": zre_bf,
        "-Z''_baixa_freq (Ω)": zim_bf,
        "|Z|_baixa_freq (Ω)": float(np.hypot(zre_bf, zim_bf)),
        "R_baixa_freq = Z'_BF − Rs (Ω)": zre_bf - rs,
    }


# ----------------------------------------------------------------------------
# GRÁFICOS
# ----------------------------------------------------------------------------
def plotar_nyquist(curvas, caminho_png):
    fig, ax = plt.subplots(figsize=(5, 5))
    for c in curvas:
        ax.plot(c["zre"], c["zim_neg"], marker=c["marcador"], ms=4, lw=1.2,
                color=c["cor_hex"])
    ax.set_xlabel("Z′ (Ω)")
    ax.set_ylabel("−Z″ (Ω)")
    ax.margins(0.05)
    ax.set_aspect("equal", adjustable="datalim")  # mesma escala nos dois eixos
    # sem legenda, conforme solicitado
    fig.tight_layout()
    caminho_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(caminho_png, dpi=300)
    plt.close(fig)


def nome_seguro(txt):
    return re.sub(r"[^A-Za-z0-9]+", "_", unicodedata.normalize("NFKD", txt)
                  .encode("ascii", "ignore").decode()).strip("_")


# ----------------------------------------------------------------------------
# PROCESSAMENTO
# ----------------------------------------------------------------------------
def processar_campanha(chave, cfg):
    pasta_camp = BASE_DIR / cfg["pasta"]
    if not pasta_camp.is_dir():
        aviso(f"[{chave}] pasta não encontrada: {pasta_camp}")
        return [], []

    out_camp = OUT_DIR / chave
    curvas, metricas, mapa = [], [], []

    for grupo, baterias in cfg["grupos"].items():
        pasta_grupo = achar_subpasta(pasta_camp, grupo)
        if pasta_grupo is None:
            aviso(f"[{chave}] pasta do grupo '{grupo}' não encontrada em {pasta_camp}")
            continue
        for bat in baterias:
            pasta_bat = achar_subpasta(pasta_grupo, bat)
            pasta_eis = achar_subpasta(pasta_bat, "EIS")
            if pasta_eis is None:
                aviso(f"[{chave}] sem pasta EIS em '{grupo}/{bat}'")
                continue
            arq = achar_xlsx(pasta_eis)
            if arq is None:
                aviso(f"[{chave}] nenhum .xlsx em {pasta_eis}")
                continue
            try:
                zre, zim_neg = ler_eis(arq)
            except Exception as e:
                aviso(f"[{chave}] erro lendo {arq}: {e}")
                continue

            i = len(curvas)
            cor_nome, cor_hex = CORES[i % len(CORES)]
            curva = {"zre": zre, "zim_neg": zim_neg, "cor_hex": cor_hex,
                     "marcador": MARCADORES[i % len(MARCADORES)]}
            curvas.append(curva)

            png = out_camp / "graficos" / "individuais" / (
                f"{chave}_{nome_seguro(grupo)}_{nome_seguro(bat)}_Nyquist.png")
            plotar_nyquist([curva], png)

            ident = {"campanha": chave, "grupo": grupo, "bateria": bat,
                     "arquivo": arq.name}
            metricas.append({**ident, **calcular_metricas(zre, zim_neg)})
            mapa.append({**ident, "cor_no_grafico_sobreposto": cor_nome,
                         "marcador": curva["marcador"],
                         "gráfico_individual": str(png.relative_to(OUT_DIR)),
                         "caminho_origem": str(arq)})
            print(f"[OK] {chave} | {grupo} | {bat} | {arq.name} | {len(zre)} pontos")

    if curvas:
        plotar_nyquist(curvas, out_camp / "graficos" / f"{chave}_Nyquist_sobreposto.png")
    return metricas, mapa


def autoajustar_colunas(ws):
    for col in ws.columns:
        larg = max(len(str(c.value)) if c.value is not None else 0 for c in col)
        ws.column_dimensions[col[0].column_letter].width = min(larg + 2, 60)


def main():
    escolhidas = sys.argv[1:] or list(CAMPANHAS)
    desconhecidas = [c for c in escolhidas if c not in CAMPANHAS]
    if desconhecidas:
        sys.exit(f"Campanha(s) desconhecida(s): {desconhecidas}. Opções: {list(CAMPANHAS)}")

    configurar_estilo()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    todas_metricas, todo_mapa = {}, []
    for chave in escolhidas:
        met, mapa = processar_campanha(chave, CAMPANHAS[chave])
        if met:
            df = pd.DataFrame(met)
            todas_metricas[chave] = df
            (OUT_DIR / chave).mkdir(parents=True, exist_ok=True)
            df.to_csv(OUT_DIR / chave / f"metricas_{chave}.csv", index=False,
                      sep=";", decimal=",", encoding="utf-8-sig")
        todo_mapa += mapa

    if not todo_mapa:
        sys.exit("Nenhuma curva processada. Verifique BASE_DIR e os avisos acima.")

    df_mapa = pd.DataFrame(todo_mapa)
    df_mapa.insert(0, "curva_n", df_mapa.groupby("campanha").cumcount() + 1)
    df_mapa.to_csv(OUT_DIR / "mapeamento_curvas.csv", index=False,
                   sep=";", encoding="utf-8-sig")

    xlsx_saida = OUT_DIR / "metricas_EIS_todas.xlsx"
    with pd.ExcelWriter(xlsx_saida, engine="openpyxl") as w:
        df_mapa.to_excel(w, sheet_name="Mapeamento_curvas", index=False)
        for chave, df in todas_metricas.items():
            df.to_excel(w, sheet_name=f"Metricas_{chave}", index=False)
        for ws in w.book.worksheets:
            autoajustar_colunas(ws)

    if AVISOS:
        (OUT_DIR / "avisos.txt").write_text("\n".join(AVISOS), encoding="utf-8")

    print("\n=== Mapeamento das curvas (gráficos sobrepostos, sem legenda) ===")
    print(df_mapa[["campanha", "curva_n", "grupo", "bateria",
                   "cor_no_grafico_sobreposto", "marcador"]].to_string(index=False))
    print(f"\nSaída organizada em: {OUT_DIR}")


if __name__ == "__main__":
    main()
