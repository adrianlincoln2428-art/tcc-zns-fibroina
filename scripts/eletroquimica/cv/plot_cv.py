# -*- coding: utf-8 -*-
"""
Graficos de voltametria ciclica (CV) - Potenciostato_15_10
Referencia: eletrodo de zinco (Zn/Zn2+)

Estrutura esperada:
    BASE_DIR / <condicao> / <bateria NN> / CV / *.xlsx

Para cada condicao ("0 min - estabilizado", "1h", "30 min", "GO") e para cada
bateria (01, 02 e 03) gera uma figura propria (12 figuras no total). Cada
bateria mantem a mesma identidade visual em todas as figuras: cor (paleta
Okabe-Ito, segura para daltonismo) + simbolo + estilo de linha distintos, de
modo que nao dependa so da cor.

Dependencias: pandas, openpyxl, matplotlib, numpy
"""

import re
import unicodedata
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ----------------------------------------------------------------------------
# CONFIGURACAO
# ----------------------------------------------------------------------------
BASE_DIR = Path(
    "C:/Users/adrian24009/OneDrive - ILUM ESCOLA DE CI\u00caNCIA/"
    "\u00c1rea de Trabalho/TCC/Resultados Experimentais/Potenciostato_12_11"
)

CONDICOES = ["0 min", "30 min", "1 h", "GO"]
BATERIAS = ["bateria 01", "bateria 02", "bateria 03"]
SUBPASTA_CV = "CV"

OUT_DIR = BASE_DIR / "Graficos_CV"   # onde as figuras serao salvas
SHEET = 0                            # indice ou nome da aba do .xlsx
COL_CORRENTE = "Column 1"            # corrente, em A
COL_POTENCIAL = "Column 2"           # potencial, em V (vs. Zn/Zn2+)
CICLO = "last"                       # "last", "first", um inteiro (ex.: 2) ou None (todos os pontos)
EXCLUIR_PRIMEIRO_CICLO = True       # descarta o 1o ciclo de cada CV
CORRENTE_UNIDADE = "mA"              # unidade de exibicao: "A", "mA" ou "uA" (dados assumidos em A)
DPI = 300

# ----------------------------------------------------------------------------
# ESTILO (parametros solicitados)
# ----------------------------------------------------------------------------
plt.rcParams.update({
    'font.size': 12,
    'axes.linewidth': 1.5,
    'xtick.direction': 'in',
    'ytick.direction': 'in'
})

# Paleta Okabe-Ito + marcadores + estilos de linha (um conjunto por bateria)
ESTILOS = [
    dict(color="#0072B2", marker="o", linestyle="-"),    # azul
    dict(color="#D55E00", marker="s", linestyle="--"),   # vermelho-alaranjado
    dict(color="#009E73", marker="^", linestyle="-."),   # verde
    dict(color="#CC79A7", marker="D", linestyle=":"),    # rosa (reserva)
]

FATOR_CORRENTE = {"A": 1.0, "mA": 1e3, "uA": 1e6}
ROTULO_CORRENTE = {"A": "A", "mA": "mA", "uA": r"$\mu$A"}


# ----------------------------------------------------------------------------
# FUNCOES AUXILIARES
# ----------------------------------------------------------------------------
def normaliza(txt: str) -> str:
    """minusculas, sem acentos e sem espacos extras (para comparar nomes)."""
    txt = unicodedata.normalize("NFKD", str(txt))
    txt = "".join(c for c in txt if not unicodedata.combining(c))
    return re.sub(r"\s+", " ", txt).strip().lower()


def acha_subpasta(pai: Path, nome: str) -> Path | None:
    """Encontra subpasta ignorando maiusculas/minusculas e acentos."""
    alvo = normaliza(nome)
    if not pai.is_dir():
        return None
    for p in pai.iterdir():
        if p.is_dir() and normaliza(p.name) == alvo:
            return p
    return None


def acha_xlsx(pasta: Path) -> Path | None:
    """Primeiro .xlsx da pasta (ignora temporarios '~$' do Excel)."""
    arquivos = sorted(
        f for f in pasta.glob("*.xlsx") if not f.name.startswith("~$")
    )
    if not arquivos:
        return None
    if len(arquivos) > 1:
        print(f"  [aviso] {len(arquivos)} arquivos .xlsx em '{pasta}'. "
              f"Usando: {arquivos[0].name}")
    return arquivos[0]


def acha_coluna(df: pd.DataFrame, chaves: list[str]) -> str | None:
    """Procura a coluna cujo nome contem alguma chave (por ordem de prioridade)."""
    nomes = {c: normaliza(c) for c in df.columns}
    for chave in chaves:
        for col, nome in nomes.items():
            if chave in nome:
                return col
    return None


def le_cv(xlsx: Path) -> tuple[np.ndarray, np.ndarray]:
    """Le o .xlsx e devolve (potencial [V], corrente [A])."""
    df = pd.read_excel(xlsx, sheet_name=SHEET)

    # Colunas explicitas (Column 1 = corrente [A]; Column 2 = potencial [V])
    if COL_POTENCIAL in df.columns and COL_CORRENTE in df.columns:
        col_e, col_i = COL_POTENCIAL, COL_CORRENTE
    else:
        # Fallback: deteccao por nome
        col_e = acha_coluna(df, ["potential applied", "we(1).potential", "potential",
                                 "potencial", "voltage", "tensao"])
        col_i = acha_coluna(df, ["we(1).current", "current", "corrente"])
        if col_e is None or col_i is None:
            raise ValueError(
                f"Colunas '{COL_CORRENTE}' e '{COL_POTENCIAL}' nao encontradas em "
                f"{xlsx.name}. Colunas disponiveis: {list(df.columns)}"
            )
        print(f"  [aviso] usando '{col_e}' (E) e '{col_i}' (I) em {xlsx.name}.")

    # Selecao de ciclo (se existir coluna "Scan")
    col_scan = next((c for c in df.columns if normaliza(c) == "scan"), None)
    if CICLO is not None and col_scan is not None:
        scans = sorted(df[col_scan].dropna().unique())
        if CICLO == "last":
            alvo = scans[-1]
        elif CICLO == "first":
            alvo = scans[0]
        else:
            alvo = CICLO
        df = df[df[col_scan] == alvo]

    dados = df[[col_e, col_i]].apply(pd.to_numeric, errors="coerce").dropna()
    return dados[col_e].to_numpy(), dados[col_i].to_numpy()


def remove_primeiro_ciclo(E, I, tol_frac=0.05):
    """Descarta o 1o ciclo: do inicio ate o retorno ao potencial inicial.

    Detecta as inversoes de varredura (vertices) com histerese de tol_frac
    da faixa de potencial, para ignorar ruido. Se houver menos de 2
    inversoes (CV de um unico ciclo), devolve os dados sem alteracao.
    """
    E = np.asarray(E)
    I = np.asarray(I)
    tol = tol_frac * (E.max() - E.min())
    rev = []                      # indices das inversoes de varredura
    direcao, ext, ext_i = 0, E[0], 0
    for k in range(1, len(E)):
        e = E[k]
        if direcao == 0:
            if abs(e - E[0]) > tol:
                direcao, ext, ext_i = (1 if e > E[0] else -1), e, k
        elif direcao == 1:
            if e > ext:
                ext, ext_i = e, k
            elif ext - e > tol:
                rev.append(ext_i)
                direcao, ext, ext_i = -1, e, k
        else:
            if e < ext:
                ext, ext_i = e, k
            elif e - ext > tol:
                rev.append(ext_i)
                direcao, ext, ext_i = 1, e, k
    if len(rev) < 2:
        print("  [aviso] menos de 2 inversoes de varredura: 1o ciclo nao removido.")
        return E, I

    r2 = rev[1]                   # fim da 2a varredura (vertice oposto)
    if abs(E[r2] - E[0]) <= tol:  # CV iniciado em um vertice: ciclo fecha aqui
        corte = r2
    else:                         # senao, fecha ao cruzar de novo o potencial inicial
        lado = np.sign(E[rev[0]] - E[0])      # lado do 1o vertice
        pos = np.flatnonzero(lado * (E[r2:] - E[0]) >= 0)
        corte = r2 + pos[0] if len(pos) else r2
    if len(E) - corte < 0.3 * len(E):   # sobrou muito pouco: provavel CV de 1 ciclo
        print("  [aviso] 1o ciclo ocupa quase todo o arquivo: nada removido.")
        return E, I
    return E[corte:], I[corte:]


# ----------------------------------------------------------------------------
# EXECUCAO
# ----------------------------------------------------------------------------
def main():
    OUT_DIR.mkdir(exist_ok=True)
    fator = FATOR_CORRENTE[CORRENTE_UNIDADE]

    for cond in CONDICOES:
        pasta_cond = acha_subpasta(BASE_DIR, cond)
        if pasta_cond is None:
            print(f"[erro] pasta '{cond}' nao encontrada em {BASE_DIR}")
            continue

        print(f"\n== {cond} ==")

        for i, bat in enumerate(BATERIAS):
            pasta_bat = acha_subpasta(pasta_cond, bat)
            pasta_cv = acha_subpasta(pasta_bat, SUBPASTA_CV) if pasta_bat else None
            if pasta_cv is None:
                print(f"  [aviso] '{bat}/{SUBPASTA_CV}' nao encontrada.")
                continue

            xlsx = acha_xlsx(pasta_cv)
            if xlsx is None:
                print(f"  [aviso] nenhum .xlsx em '{pasta_cv}'.")
                continue

            try:
                E, I = le_cv(xlsx)
                if EXCLUIR_PRIMEIRO_CICLO:
                    E, I = remove_primeiro_ciclo(E, I)
            except Exception as exc:  # noqa: BLE001
                print(f"  [erro] {xlsx.name}: {exc}")
                continue

            est = ESTILOS[i % len(ESTILOS)]
            # Marcadores equidistantes ao longo da curva (fracao do comprimento do eixo)
            passo = 0.12

            fig, ax = plt.subplots(figsize=(6.5, 5))
            ax.plot(
                E, I * fator,
                color=est["color"], linestyle=est["linestyle"], linewidth=1.5,
            )
            ax.set_xlabel(r"Potencial (V vs. Zn/Zn$^{2+}$)")
            ax.set_ylabel(f"Corrente ({ROTULO_CORRENTE[CORRENTE_UNIDADE]})")
            ax.set_title(f"{cond} - {bat.capitalize()}")
            fig.tight_layout()

            nome = re.sub(r"[^\w\-]+", "_", normaliza(f"{cond} {bat}"))
            for ext in ("png", "pdf"):
                fig.savefig(OUT_DIR / f"CV_{nome}.{ext}", dpi=DPI)
            plt.show()
            plt.close(fig)
            print(f"  {bat}: {xlsx.name} ({len(E)} pontos) -> CV_{nome}")

    print(f"\nFiguras salvas em: {OUT_DIR}")


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=UserWarning, module="openpyxl")
    main()
