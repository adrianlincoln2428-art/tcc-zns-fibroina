#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
EIS - teste Lin-KK e espectro validado (sem ajuste de circuito)
================================================================

Para cada espectro:
  1. le o .xlsx (Column 1 = Z', Column 2 = -Z''; frequencia do arquivo ou reconstruida);
  2. roda o teste Lin-KK (Schonleber et al., 2014) com parametros FIXOS;
  3. marca como reprovado todo ponto com |residuo| > LIMITE_RESIDUO (parte real OU imaginaria);
  4. mostra o espectro SOMENTE com os pontos aprovados (Nyquist, eixos na mesma escala).
     Pontos aprovados "isolados" (corrida < MIN_APROVADOS_CONSECUTIVOS, no meio de reprovados)
     tambem sao removidos e contados no resumo; MIN_APROVADOS_CONSECUTIVOS = 1 desliga isso.

Nenhum circuito equivalente e ajustado.

Uso:
    pip install impedance pandas openpyxl matplotlib numpy
    python eis_linkk_validado.py                                  # pastas (ROOT / GRUPOS)
    python eis_linkk_validado.py "C:\\caminho\\Potenciostato_15_10"  # pastas, outro ROOT
    python eis_linkk_validado.py a.xlsx b.xlsx c.csv --saida "C:\\saida"   # arquivos avulsos

Saidas em <ROOT>/resultados_linkk/ (ou em --saida, ou na pasta do 1o arquivo avulso):
    resultados_linkk.xlsx          -> resumo (aprovados/reprovados) + todos os pontos com a flag
    figuras/<espectro>__nyquist_validado.png   -> so os pontos aprovados
    figuras/<espectro>__linkk_diagnostico.png  -> todos os pontos (reprovados em vermelho) + residuos
    figuras/00_nyquist_validado_comparativo.png
    dados_validados/*.csv          -> f, Z', -Z'' dos pontos aprovados
    parametros_script.json, log.txt
"""

import argparse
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

# Compatibilidade NumPy >= 2 (impedance.py 1.7.x avalia repr(np.float64) com eval()).
circuit_elements.setdefault("np", np)

# =============================================================================
# CONFIGURACAO
# =============================================================================
ROOT = Path(
    r"C:\Users\adrian24009\OneDrive - ILUM ESCOLA DE CIÊNCIA"
    r"\Área de Trabalho\TCC\Resultados Experimentais\Potenciostato_15_10"
)

# Pastas de interesse e baterias de cada uma (modo pastas: <grupo>/<bateria>/EIS/*.xlsx)
GRUPOS = {
    "0 min - estabilizado": ["bateria 01", "bateria 02", "bateria 03", "bateria 04"],
    "GO": ["bateria 01","bateria 02","bateria 03","bateria 04"],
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

# Parametros do Lin-KK (IGUAIS para todos os arquivos)
LINKK = dict(c=0.7, max_M=50, fit_type="complex", add_cap=True)
LIMITE_RESIDUO = 0.02       # 2 %: ponto reprovado se |res_Re| ou |res_Im| > limite
MIN_PONTOS = 10             # minimo de linhas validas por arquivo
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
# FUNCOES AUXILIARES (leitura e Lin-KK)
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
    with open(caminho, "rb") as fh:
        magic = fh.read(2)
    if magic == b"PK":
        if caminho.suffix.lower() == ".csv":
            log(f"[AVISO] {caminho.name}: extensao .csv, mas o conteudo e Excel (.xlsx); lido como Excel.")
        return pd.read_excel(caminho, sheet_name=0, header=None)
    return pd.read_csv(caminho, header=None, sep=None, engine="python", encoding="utf-8-sig")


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
    """Salva PNG via buffer para maior compatibilidade com caminhos do Windows."""
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi)
    Path(caminho).parent.mkdir(parents=True, exist_ok=True)
    Path(caminho).write_bytes(buffer.getvalue())
    plt.close(fig)

def lim_escala_igual(ax, x, y, m=0.08):
    """Mesma escala em x e y (aspecto 1:1), janela centrada nos dados."""
    span = max(np.ptp(x), np.ptp(y), 1e-9) * (1 + 2 * m)
    cx, cy = (np.max(x) + np.min(x)) / 2, (np.max(y) + np.min(y)) / 2
    ax.set_xlim(cx - span / 2, cx + span / 2)
    ax.set_ylim(cy - span / 2, cy + span / 2)
    ax.set_aspect("equal", adjustable="box")


def lim_igual(ax, x, y):
    """Mesmos limites em x e y (intervalo calculado com Z' e -Z'' juntos), aspecto 1:1."""
    lo, hi = min(np.min(x), np.min(y)), max(np.max(x), np.max(y))
    m = 0.05 * (hi - lo if hi > lo else 1.0)
    ax.set_xlim(lo - m, hi + m)
    ax.set_ylim(lo - m, hi + m)
    ax.set_aspect("equal", adjustable="box")


def limites_nyquist(grupo, bateria):
    """Limites específicos do eixo Z' para cada bateria/grupo."""
    casos_50_500 = {
        ("0 min - estabilizado", "bateria 01"),
        ("GO", "bateria 02"),
        ("GO", "bateria 03"),
    }
    return (50, 500) if (grupo, bateria) in casos_50_500 else (-50, 150)


def fig_validado(caminho, titulo, f, Z, manter, n_total, grupo, bateria):
    x, y = Z.real, -Z.imag
    fig, ax = plt.subplots(figsize=(7.0, 5.6))
    for i, j in corridas(manter):                      # linha so entre pontos vizinhos mantidos
        ax.plot(x[i:j], y[i:j], "-", lw=0.7, color="0.75", zorder=1)
    sc = ax.scatter(x[manter], y[manter], c=np.log10(f[manter]), cmap="viridis", s=30, zorder=2)
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("log10 (f / Hz)")
    lim_escala_igual(ax, x[manter], y[manter])
    x_min, x_max = limites_nyquist(grupo, bateria)
    ax.set_xlim(left=x_min, right=x_max)
    ax.set_xlabel("Z' (Ω)"); ax.set_ylabel("-Z'' (Ω)")
    ax.set_title(f"{titulo}\nespectro validado pelo Lin-KK")
    ax.text(0.03, 0.97,
            f"{int(manter.sum())}/{n_total} pontos no espectro validado "
            f"({100 * manter.sum() / n_total:.0f} %)\n"
            f"{f[manter].max():.4g} a {f[manter].min():.4g} Hz\nlimite |res| ≤ {LIMITE_RESIDUO * 100:g} %",
            transform=ax.transAxes, ha="left", va="top", fontsize=8,
            bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))
    ax.grid(alpha=0.3)
    fig.tight_layout(); salvar_figura(fig, caminho, dpi=170)


def fig_diagnostico(caminho, titulo, d, grupo, bateria):
    f, Z, falha, manter = d["f"], d["Z"], d["falha"], d["manter"]
    isolados = ~falha & ~manter
    x, y = Z.real, -Z.imag
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.2))
    a1.plot(x[manter], y[manter], "o", ms=4, color="tab:blue", label="aprovados (mantidos)")
    if isolados.any():
        a1.plot(x[isolados], y[isolados], "D", ms=6, mfc="none", color="tab:orange",
                label="aprovados isolados (removidos)")
    if falha.any():
        a1.plot(x[falha], y[falha], "rx", ms=7, label="reprovados")
    a1.plot(d["Z_linkk"].real, -d["Z_linkk"].imag, "-", lw=0.9, color="0.5", label="modelo Lin-KK")
    lim_igual(a1, x, y)
    x_min, x_max = limites_nyquist(grupo, bateria)
    a1.set_xlim(left=x_min, right=x_max)
    a1.set_xlabel("Z' (Ω)"); a1.set_ylabel("-Z'' (Ω)")
    a1.set_title("Nyquist - todos os pontos"); a1.legend(fontsize=8)

    lim = LIMITE_RESIDUO * 100
    a2.semilogx(f, d["res_re"] * 100, "o-", ms=3, label="Δ Re")
    a2.semilogx(f, d["res_im"] * 100, "s-", ms=3, label="Δ Im")
    for yy in (lim, -lim):
        a2.axhline(yy, color="r", ls="--", lw=0.8)
    a2.axhline(0, color="k", lw=0.5)
    lo, hi = a2.get_ylim()
    a2.set_ylim(min(lo, -1.5 * lim), max(hi, 1.5 * lim))
    a2.set_xlabel("Frequência (Hz)"); a2.set_ylabel("Resíduo Lin-KK (% de |Z|)")
    a2.set_title(f"Resíduos Lin-KK (limite ±{lim:g} %)"); a2.legend(fontsize=8)
    fig.suptitle(f"{titulo}  -  {int(manter.sum())}/{len(f)} pontos no espectro validado", fontsize=11)
    fig.tight_layout(); salvar_figura(fig, caminho, dpi=150)


def fig_comparativo(caminho, itens):
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    cores = plt.cm.tab10(np.arange(len(itens)))
    X, Y = [], []
    for c, (rot, d) in zip(cores, itens):
        ok = d["manter"]
        ax.plot(d["Z"].real[ok], -d["Z"].imag[ok], "o", ms=4, color=c, label=rot)
        for i, j in corridas(ok):
            ax.plot(d["Z"].real[i:j], -d["Z"].imag[i:j], "-", lw=0.8, color=c)
        X.append(d["Z"].real[ok]); Y.append(-d["Z"].imag[ok])
    lim_escala_igual(ax, np.concatenate(X), np.concatenate(Y))
    ax.set_xlim(left=-50, right=150)
    ax.set_xlabel("Z' (Ω)"); ax.set_ylabel("-Z'' (Ω)")
    ax.set_title("Nyquist - pontos aprovados pelo Lin-KK")
    ax.grid(alpha=0.3); ax.legend(fontsize=8)
    fig.tight_layout(); salvar_figura(fig, caminho, dpi=150)


# =============================================================================
# PROCESSAMENTO
# =============================================================================
def montar_fontes(entradas):
    """Retorna (fontes, root, out). fontes = [(grupo, bateria, caminho|None, grade_de_freq)]."""
    if not entradas or (len(entradas) == 1 and Path(entradas[0]).is_dir()):
        root = Path(entradas[0]) if entradas else Path(ROOT)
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
    (out / "figuras").mkdir(parents=True, exist_ok=True)
    (out / "dados_validados").mkdir(exist_ok=True)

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
                arq, aviso = achar_xlsx(pasta_e)
                if arq is None:
                    raise FileNotFoundError(aviso)
                if aviso:
                    log(f"[AVISO] {grupo} / {bat}: {aviso}")
            else:
                arq = caminho
            df = ler_eis(arq, grid)
            if len(df) < MIN_PONTOS:
                raise ValueError(f"poucos pontos validos ({len(df)})")
            log(f"[INFO] {grupo} / {bat}: {len(df)} pontos; frequencia: {df.attrs['freq_origem']}")
            zabs = np.hypot(df["zre"], df["neg_zim"]).to_numpy()
            if zabs[0] > zabs[-1]:
                log(f"[AVISO] {grupo} / {bat}: |Z| em alta frequencia e maior que em baixa; "
                    f"confira a ordem das linhas (grade['ordem'])")
            M, mu, Z, Z_fit, rr, ri = rodar_linkk(df)
            falha = (np.abs(rr) > LIMITE_RESIDUO) | (np.abs(ri) > LIMITE_RESIDUO)
            esp[(grupo, bat)] = dict(arquivo=arq.name, f=df["f"].to_numpy(), Z=Z, Z_linkk=Z_fit,
                                     res_re=rr, res_im=ri, falha=falha, M=int(M), mu=float(mu))
            log(f"[OK] Lin-KK {grupo} / {bat}: {int((~falha).sum())}/{len(df)} pontos aprovados no Lin-KK "
                f"(M={M}, mu={mu:.2f})")
        except Exception as exc:  # noqa: BLE001
            falhas.append((f"{grupo} / {bat}", str(exc)))
            log(f"[ERRO] {grupo} / {bat}: {exc}")

    if not esp:
        sys.exit("Nenhum espectro processado; veja os erros acima.")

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
            "Pasta": grupo, "Bateria": bat, "Arquivo": d["arquivo"], "N pontos": n,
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
                         f, Z, manter, n, grupo, bat)
            itens_comp.append((rotulo, d))
        else:
            log(f"[AVISO] {rotulo}: menos de 2 pontos aprovados; sem figura de espectro validado.")
        fig_diagnostico(out / "figuras" / f"{tag}__linkk_diagnostico.png", rotulo, d, grupo, bat)

        tab = pd.DataFrame({
            "freq_Hz": f, "Zprime_Ohm": Z.real, "negZdoubleprime_Ohm": -Z.imag,
            "res_Re_LinKK_pct": d["res_re"] * 100, "res_Im_LinKK_pct": d["res_im"] * 100,
            "aprovado_LinKK": ok, "no_espectro_validado": manter,
        })
        tab[manter].drop(columns=["aprovado_LinKK", "no_espectro_validado"]).to_csv(
            out / "dados_validados" / f"{tag}.csv", index=False, sep=";", decimal=",",
            encoding="utf-8-sig")
        if grupo == GRUPO_AVULSO:
            sigla = f"{len(tabelas) + 1}_{re.sub(r'[^0-9A-Za-z]+', '_', bat)}"
        else:
            sigla = f"{re.sub(r'[^0-9A-Za-z]+', '', grupo)[:8]}_{bat.split()[-1]}"
        tabelas[sigla[:25]] = tab

    if itens_comp:
        fig_comparativo(out / "figuras" / "00_nyquist_validado_comparativo.png", itens_comp)

    resumo = pd.DataFrame(linhas)
    parametros = {"linkk (impedance.py)": LINKK, "limite_residuo_relativo_a_|Z|": LIMITE_RESIDUO,
                  "criterio": "ponto reprovado se |res_Re| ou |res_Im| > limite; so os aprovados sao mostrados",
                  "MIN_APROVADOS_CONSECUTIVOS": MIN_APROVADOS_CONSECUTIVOS,
                  "FREQ_GRID (modo pastas)": FREQ_GRID,
                  "FREQ_GRID_AVULSOS (modo arquivos)": FREQ_GRID_AVULSOS,
                  "grupos (modo pastas)": GRUPOS}
    (out / "parametros_script.json").write_text(
        json.dumps(parametros, indent=2, ensure_ascii=False), encoding="utf-8")

    with pd.ExcelWriter(out / "resultados_linkk.xlsx", engine="openpyxl") as xw:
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

    (out / "log.txt").write_text("\n".join(LOG), encoding="utf-8")
    print(f"\nResultados salvos em: {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="EIS: teste Lin-KK e espectro validado (sem ajuste)")
    ap.add_argument("entradas", nargs="*",
                    help="(nada) = pastas em ROOT; uma pasta = ROOT alternativo; "
                         "ou uma lista de arquivos .xlsx/.csv avulsos")
    ap.add_argument("--saida", help="pasta de saida (padrao: ver docstring)")
    args = ap.parse_args()
    fontes, root, out = montar_fontes(args.entradas)
    main(fontes, root, args.saida or out)
