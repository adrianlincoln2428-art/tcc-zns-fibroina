#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Parte 1 – Extração dos valores escalares (TCC)
================================================

Para cada condição (0 min - estabilizado, 1 h, 30 min, GO) e cada bateria
(bateria 01, 02, 03) o script:

  1. CP  : lê o arquivo "*descarga (11).xlsx" (col. 1 = Corrected Time (s),
           col. 2 = We(1).Potential, col. 3 = We(1).Charge) e calcula a
           capacidade de descarga (mAh) e a capacidade específica (mAh/g),
           usando a massa ativa de enxofre lida do .txt.
  2. EIS : lê o .xlsx (col. 1 = Z', col. 2 = -Z'') e extrai a resistência de
           transferência de carga (Rct) e a resistência da solução (Rs).
  3. Exporta tudo (identificado por condição/bateria) em .xlsx e .csv, além de
           figuras de controle de qualidade (Nyquist + ajuste e curva de descarga).

Uso:
    python parte1_extracao_escalares.py
    python parte1_extracao_escalares.py --base-dir "C:\\Users\\adrian24009\\Documents\\Potenciostato_15_10"

Dependências: numpy, pandas, scipy, matplotlib, openpyxl

----------------------------------------------------------------------------
PREMISSAS (confira antes de usar os números no TCC)
----------------------------------------------------------------------------
* We(1).Charge está em Coulomb (padrão do NOVA).      -> --charge-unit
* A massa no .txt está em mg quando não há unidade escrita. -> --mass-unit
  (se o .txt trouxer "mg", "g" ou "µg" junto do número, a unidade escrita vale)
* Capacidade (mAh) = |Q_max - Q_inicial| / 3,6 ; específica = capacidade / m_S.
  O arquivo inteiro é usado (nenhum corte de potencial é aplicado).
* EIS: como só Z' e -Z'' foram especificados (sem frequência), o ajuste usa:
    - Randles completo no domínio da frequência [Rs + (CPE || (Rct + W))],
      SE o .xlsx tiver uma coluna cujo cabeçalho contenha "freq";
    - caso contrário, ajuste geométrico no plano de Nyquist: círculo (semicírculo
      deprimido) ajustado ao arco de alta/média frequência; Rs e Rct são as
      interseções do círculo com o eixo real (Rct = corda). Nesse caso, assume-se
      que os pontos estão na ordem de aquisição (alta -> baixa frequência).
* Impedâncias em Ohm (sem normalização por área).
"""

from __future__ import annotations

import argparse
import re
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.signal import find_peaks

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# =============================================================================
# CONFIGURAÇÃO
# =============================================================================
BASE_DIR_PADRAO = Path(r"C:\Users\adrian24009\Documents\Potenciostato_15_10")

CONDICOES = ["0 min - estabilizado", "1 h", "30 min", "GO"]
BATERIAS = ["bateria 01", "bateria 02", "bateria 03"]

CP_SUFIXO = "descarga (11).xlsx"

CHARGE_PARA_COULOMB = {"C": 1.0, "mAh": 3.6, "Ah": 3600.0}
MASSA_PARA_GRAMA = {"g": 1.0, "mg": 1e-3, "ug": 1e-6, "µg": 1e-6, "μg": 1e-6}

# Janela manual (opcional) do arco de EIS em Z' (Ohm) quando a detecção
# automática falhar. Exemplo:
#   ARCO_MANUAL = {("1 h", "bateria 02"): (138.0, 1500.0)}
# (os nomes devem ser idênticos a CONDICOES e BATERIAS)
ARCO_MANUAL: dict[tuple[str, str], tuple[float, float]] = {}

# =============================================================================
# UTILIDADES GERAIS
# =============================================================================


def _norm(s: str) -> str:
    """Normaliza nomes (caixa, espaços e travessões) para comparação."""
    s = s.replace("–", "-").replace("—", "-")
    return re.sub(r"\s+", " ", s).strip().casefold()


def achar_subpasta(pai: Path, nome: str) -> Path | None:
    if not pai.is_dir():
        return None
    alvo = _norm(nome)
    for p in sorted(pai.iterdir()):
        if p.is_dir() and _norm(p.name) == alvo:
            return p
    return None


def _para_numero(serie: pd.Series) -> pd.Series:
    if serie.dtype == object:
        serie = serie.astype(str).str.strip().str.replace(",", ".", regex=False)
    return pd.to_numeric(serie, errors="coerce")


def carregar_tabela(caminho: Path) -> tuple[pd.DataFrame, list[str] | None]:
    """Lê a 1ª planilha; devolve (tabela numérica, cabeçalho se houver)."""
    bruto = pd.read_excel(caminho, header=None, sheet_name=0)
    if bruto.empty:
        raise ValueError(f"planilha vazia: {caminho.name}")
    num = bruto.apply(_para_numero)
    cabecalho = None
    if pd.isna(num.iloc[0, 0]):  # 1ª linha é texto -> cabeçalho
        cabecalho = [str(v) for v in bruto.iloc[0].tolist()]
    return num, cabecalho


def listar_xlsx(pasta: Path) -> list[Path]:
    return sorted(
        p for p in pasta.iterdir()
        if p.is_file() and p.suffix.lower() == ".xlsx" and not p.name.startswith("~$")
    )


# =============================================================================
# MASSA DE ENXOFRE
# =============================================================================
_NUM = r"[-+]?\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?"


def achar_arquivo_massa(*pastas: Path) -> Path | None:
    for pasta in pastas:
        if pasta is None or not pasta.is_dir():
            continue
        txts = sorted(p for p in pasta.iterdir() if p.is_file() and p.suffix.lower() == ".txt")
        if not txts:
            continue
        pref = [p for p in txts if re.search(r"mass|enxofre|sulf|\bs\b", p.stem, re.I)]
        return (pref or txts)[0]
    return None


def ler_massa_em_gramas(txt: Path, unidade_padrao: str, avisos: list[str]) -> float:
    texto = None
    for enc in ("utf-8-sig", "utf-16", "latin-1"):
        try:
            texto = txt.read_text(encoding=enc)
            break
        except (UnicodeError, OSError):
            continue
    if texto is None:
        raise ValueError(f"não consegui ler {txt.name}")

    m = re.search(rf"({_NUM})\s*(µg|μg|ug|mg|g)\b", texto, re.I)
    if m:
        valor = float(m.group(1).replace(",", "."))
        unidade = m.group(2).lower()
    else:
        achados = re.findall(_NUM, texto)
        if not achados:
            raise ValueError(f"nenhum número encontrado em {txt.name}")
        valor = float(achados[0].replace(",", "."))
        unidade = unidade_padrao
        avisos.append(f"massa sem unidade no .txt; assumido '{unidade_padrao}'")
    if len(re.findall(_NUM, texto)) > 1:
        avisos.append("mais de um número no .txt de massa; usado o primeiro com unidade/valor")
    massa_g = valor * MASSA_PARA_GRAMA[unidade]
    if massa_g <= 0:
        raise ValueError(f"massa inválida ({valor} {unidade})")
    return massa_g


# =============================================================================
# CP – CAPACIDADE DE DESCARGA
# =============================================================================


def processar_cp(arquivo: Path, massa_g: float, charge_para_C: float, avisos: list[str]) -> dict:
    tab, _ = carregar_tabela(arquivo)
    tab = tab.iloc[:, :3].dropna()
    if len(tab) < 2:
        raise ValueError("CP com menos de 2 pontos numéricos válidos")
    t, e, q = (tab.iloc[:, i].to_numpy(float) for i in range(3))

    dq = np.abs(q - q[0]) * charge_para_C  # Coulomb
    q_C = float(dq.max())
    cap_mAh = q_C / 3.6
    cap_esp = cap_mAh / massa_g  # mAh/g

    # controle de qualidade: a carga deve ser ~monotônica numa descarga
    passos = np.diff(q)
    if len(passos) and np.sign(q[-1] - q[0]) != 0:
        revertidos = np.mean(np.sign(passos) == -np.sign(q[-1] - q[0]))
        if revertidos > 0.05:
            avisos.append(f"We(1).Charge não monotônica ({revertidos:.0%} dos passos invertidos)")

    return dict(
        t=t, e=e, q_C=dq, cap_mAh=cap_mAh, cap_esp=cap_esp,
        tempo_s=float(t[-1] - t[0]), e_ini=float(e[0]), e_fim=float(e[-1]),
    )


# =============================================================================
# EIS – AJUSTE
# =============================================================================


def _circulo(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """Ajuste geométrico de círculo (Kåsa como chute inicial + mínimos quadrados)."""
    A = np.c_[2 * x, 2 * y, np.ones_like(x)]
    c, *_ = np.linalg.lstsq(A, x**2 + y**2, rcond=None)
    a0, b0 = c[0], c[1]
    r0 = np.sqrt(max(c[2] + a0**2 + b0**2, 1e-12))
    sol = least_squares(lambda p: np.hypot(x - p[0], y - p[1]) - p[2], [a0, b0, r0])
    return tuple(sol.x)


def _indices_do_arco(x: np.ndarray, y: np.ndarray) -> np.ndarray | None:
    """Detecta os pontos do 1º arco: do início (y>0) até o vale que o separa da cauda."""
    ys = pd.Series(y).rolling(3, center=True, min_periods=1).mean().to_numpy()
    ymax = ys.max()
    if not np.isfinite(ymax) or ymax <= 0:
        return None
    picos, _ = find_peaks(ys, prominence=0.05 * ymax)
    if len(picos) == 0:
        return None
    apice = int(picos[0])
    vales, _ = find_peaks(-ys, prominence=0.03 * ymax)
    vales = vales[vales > apice]
    fim = int(vales[0]) if len(vales) else len(x) - 1
    positivos = np.where(y[: apice + 1] > 0)[0]
    ini = int(positivos[0]) if len(positivos) else 0
    idx = np.arange(ini, fim + 1)
    return idx[y[idx] > 0]


def ajuste_geometrico(x: np.ndarray, y: np.ndarray, janela: tuple[float, float] | None) -> dict:
    if janela is not None:
        idx = np.where((x >= janela[0]) & (x <= janela[1]) & (y > 0))[0]
    else:
        idx = _indices_do_arco(x, y)
    if idx is None or len(idx) < 4:
        raise ValueError(
            "arco de Nyquist não identificado automaticamente "
            "(defina ARCO_MANUAL para esta bateria)"
        )
    a, b, r = _circulo(x[idx], y[idx])
    if r**2 <= b**2:
        raise ValueError("círculo ajustado não cruza o eixo real (arco mal definido)")
    meia_corda = np.sqrt(r**2 - b**2)
    rs, rct = a - meia_corda, 2 * meia_corda
    erro = np.sqrt(np.mean((np.hypot(x[idx] - a, y[idx] - b) - r) ** 2)) / r * 100
    th = np.linspace(0, 2 * np.pi, 600)
    cx, cy = a + r * np.cos(th), b + r * np.sin(th)
    ok = cy >= 0
    return dict(
        metodo="Nyquist geométrico (círculo, sem frequência)",
        Rs=float(rs), Rct=float(rct), erro_pct=float(erro),
        idx_arco=idx, curva=(cx[ok], cy[ok]), params={"centro_x": a, "centro_y": b, "raio": r},
    )


def _randles_z(p, w):
    """Rs + 1/[ 1/(Rct + Zw) + Q (jω)^n ]  — Warburg semi-infinito Zw = σ(1-j)/√ω."""
    rs, rct, q, n, sig = p
    zw = sig / np.sqrt(w) * (1 - 1j)
    return rs + 1.0 / (1.0 / (rct + zw) + q * (1j * w) ** n)


def ajuste_randles_freq(f: np.ndarray, x: np.ndarray, y: np.ndarray) -> dict:
    m = np.isfinite(f) & (f > 0) & (y > 0)  # exclui região indutiva (-Z'' < 0)
    f, x, y = f[m], x[m], y[m]
    if len(f) < 8:
        raise ValueError("poucos pontos de EIS com -Z'' > 0 para o ajuste de Randles")
    w = 2 * np.pi * f
    z = x - 1j * y
    escala = np.abs(z)

    def residuo(q):
        p = (np.exp(q[0]), np.exp(q[1]), np.exp(q[2]), q[3], np.exp(q[4]))
        d = (_randles_z(p, w) - z) / escala
        return np.concatenate([d.real, d.imag])

    rs0 = max(float(x.min()), 1e-3)
    try:
        rct_geo = ajuste_geometrico(x, y, None)["Rct"]
    except ValueError:
        rct_geo = max(float(x.max()) - rs0, 1e-3) / 2
    w_ap = w[int(np.argmax(y))]
    i_low = int(np.argmin(w))
    sig_base = max(float(y[i_low]) * np.sqrt(w[i_low]), 1e-3)

    melhor = None
    for fr in (0.5, 1.0, 2.0):
        for n0 in (0.85, 1.0):
            for fs in (0.3, 1.0, 3.0):
                rct0 = rct_geo * fr
                q0 = 1.0 / (rct0 * w_ap**n0)
                x0 = [np.log(rs0), np.log(rct0), np.log(q0), n0, np.log(sig_base * fs)]
                lb = [-12, -12, -30, 0.5, -12]
                ub = [12, 12, 5, 1.0, 12]
                try:
                    sol = least_squares(residuo, x0, bounds=(lb, ub), x_scale="jac", max_nfev=2000)
                except Exception:
                    continue
                if melhor is None or sol.cost < melhor.cost:
                    melhor = sol
    if melhor is None:
        raise ValueError("ajuste de Randles não convergiu")

    q = melhor.x
    p = (np.exp(q[0]), np.exp(q[1]), np.exp(q[2]), q[3], np.exp(q[4]))
    erro = float(np.sqrt(np.mean(np.abs((_randles_z(p, w) - z) / escala) ** 2)) * 100)
    if not (np.isfinite(erro) and np.isfinite(p[1]) and 0 < p[1] < 10 * float(x.max())):
        raise ValueError("ajuste de Randles divergiu (Rct fora de faixa física)")
    wd = 2 * np.pi * np.logspace(np.log10(f.min()), np.log10(f.max()), 500)
    zd = _randles_z(p, wd)
    return dict(
        metodo="Randles [Rs+(CPE||(Rct+W))] (com frequência)",
        Rs=float(p[0]), Rct=float(p[1]), erro_pct=erro,
        idx_arco=None, curva=(zd.real, -zd.imag),
        params={"Q_CPE": p[2], "n_CPE": p[3], "sigma_W": p[4]},
    )


def processar_eis(arquivo: Path, janela: tuple[float, float] | None, avisos: list[str]) -> dict:
    tab, cab = carregar_tabela(arquivo)
    col_f = None
    if cab:
        col_f = next((i for i, h in enumerate(cab) if re.search(r"freq", h, re.I)), None)
    if col_f in (0, 1):
        raise ValueError(
            f"a coluna de frequência está na posição {col_f + 1}, que deveria ser "
            "Z' (col. 1) ou -Z'' (col. 2); reordene as colunas ou ajuste o script"
        )
    cols = [0, 1] + ([col_f] if col_f is not None else [])
    tab = tab.iloc[:, cols].dropna()
    x = tab.iloc[:, 0].to_numpy(float)  # Z'
    y = tab.iloc[:, 1].to_numpy(float)  # -Z''
    if len(x) < 5:
        raise ValueError("EIS com poucos pontos numéricos válidos")
    if np.mean(x > 0) < 0.9 or np.mean(y > 0) < 0.5:
        avisos.append("Z' ou -Z'' com muitos valores <= 0: confirmar ordem/sinal das colunas")

    if col_f is not None and janela is None:
        f = tab.iloc[:, 2].to_numpy(float)
        res = ajuste_randles_freq(f, x, y)
    else:
        if col_f is None:
            avisos.append("sem coluna de frequência: ajuste geométrico no plano de Nyquist")
        res = ajuste_geometrico(x, y, janela)
    if res["erro_pct"] > 10:
        avisos.append(f"ajuste de EIS com erro relativo alto ({res['erro_pct']:.1f}%) — conferir figura")
    res.update(x=x, y=y)
    return res


# =============================================================================
# FIGURAS DE CONTROLE
# =============================================================================


def _slug(s: str) -> str:
    return re.sub(r"[^0-9A-Za-z]+", "_", s).strip("_")


def salvar_figura(pasta_fig: Path, cond: str, bat: str, cp: dict | None, eis: dict | None,
                  massa_g: float | None, rotulos: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4))
    if eis is not None:
        ax1.plot(eis["x"], eis["y"], "o", ms=3.5, color="0.35", label="dados")
        if eis.get("idx_arco") is not None:
            i = eis["idx_arco"]
            ax1.plot(eis["x"][i], eis["y"][i], "o", ms=4.5, color="tab:orange", label="pontos do arco")
        ax1.plot(*eis["curva"], "-", color="tab:red", lw=1.8, label="ajuste")
        ax1.axvline(eis["Rs"], color="tab:blue", ls=":", lw=1)
        ax1.axvline(eis["Rs"] + eis["Rct"], color="tab:blue", ls=":", lw=1)
        ax1.set_title(f"EIS — Rct = {eis['Rct']:.2f} Ω (Rs = {eis['Rs']:.2f} Ω)", fontsize=10)
        ax1.set_aspect("equal", adjustable="datalim")
        ax1.legend(fontsize=8)
    ax1.set_xlabel("Z′ (Ω)")
    ax1.set_ylabel("−Z″ (Ω)")
    ax1.grid(alpha=0.3)

    if cp is not None and massa_g:
        ax2.plot(cp["q_C"] / 3.6 / massa_g, cp["e"], color="tab:green")
        ax2.set_title(f"CP — {cp['cap_esp']:.1f} mAh/g ({cp['cap_mAh']:.3f} mAh)", fontsize=10)
    ax2.set_xlabel("Capacidade específica (mAh g⁻¹)")
    ax2.set_ylabel("Potencial (V)")
    ax2.grid(alpha=0.3)
    fig.suptitle(f"{cond} — {bat}", fontsize=11)
    fig.tight_layout()
    fig.savefig(pasta_fig / f"{_slug(cond)}__{_slug(bat)}.png", dpi=150)
    plt.close(fig)


# =============================================================================
# PIPELINE
# =============================================================================
COL_COND, COL_BAT = "Condição", "Bateria"
COL_MASSA = "Massa de S (mg)"
COL_CAP = "Capacidade de descarga (mAh)"
COL_CAPESP = "Capacidade específica de descarga (mAh/g)"
COL_RCT = "Rct (Ω)"
COL_RS = "Rs (Ω)"
COL_METODO = "Método EIS"
COL_ERRO = "Erro do ajuste EIS (%)"
COL_ARQ_CP = "Arquivo CP"
COL_ARQ_EIS = "Arquivo EIS"
COL_AVISOS = "Avisos"


def processar_bateria(cond: str, bat: str, bat_dir: Path | None, args, pasta_fig: Path | None) -> dict:
    reg = {COL_COND: cond, COL_BAT: bat, COL_MASSA: np.nan, COL_CAP: np.nan, COL_CAPESP: np.nan,
           COL_RCT: np.nan, COL_RS: np.nan, COL_METODO: "", COL_ERRO: np.nan,
           COL_ARQ_CP: "", COL_ARQ_EIS: "", COL_AVISOS: ""}
    avisos: list[str] = []
    cp_res = eis_res = None
    massa_g = None

    if bat_dir is None:
        reg[COL_AVISOS] = "pasta da bateria não encontrada"
        return reg

    cp_dir = achar_subpasta(bat_dir, "CP")
    eis_dir = achar_subpasta(bat_dir, "EIS")

    # ---- CP ---------------------------------------------------------------
    if args.only in ("tudo", "cp"):
        try:
            if cp_dir is None:
                raise FileNotFoundError("subpasta CP não encontrada")
            cands = [p for p in listar_xlsx(cp_dir) if _norm(p.name).endswith(_norm(CP_SUFIXO))]
            if not cands:
                raise FileNotFoundError(f"nenhum arquivo terminando em '{CP_SUFIXO}' em CP")
            if len(cands) > 1:
                avisos.append(f"{len(cands)} arquivos de descarga em CP; usado {cands[0].name}")
            txt = achar_arquivo_massa(cp_dir, bat_dir)
            if txt is None:
                raise FileNotFoundError("arquivo .txt de massa não encontrado (CP nem pasta da bateria)")
            massa_g = ler_massa_em_gramas(txt, args.mass_unit, avisos)
            reg[COL_MASSA] = massa_g * 1e3
            reg[COL_ARQ_CP] = cands[0].name
            cp_res = processar_cp(cands[0], massa_g, CHARGE_PARA_COULOMB[args.charge_unit], avisos)
            reg[COL_CAP] = cp_res["cap_mAh"]
            reg[COL_CAPESP] = cp_res["cap_esp"]
        except Exception as exc:  # noqa: BLE001
            avisos.append(f"CP: {exc}")

    # ---- EIS --------------------------------------------------------------
    if args.only in ("tudo", "eis"):
        try:
            if eis_dir is None:
                raise FileNotFoundError("subpasta EIS não encontrada")
            arqs = listar_xlsx(eis_dir)
            if not arqs:
                raise FileNotFoundError("nenhum .xlsx em EIS")
            if len(arqs) > 1:
                avisos.append(f"{len(arqs)} .xlsx em EIS; usado {arqs[0].name}")
            reg[COL_ARQ_EIS] = arqs[0].name
            eis_res = processar_eis(arqs[0], ARCO_MANUAL.get((cond, bat)), avisos)
            reg[COL_RCT], reg[COL_RS] = eis_res["Rct"], eis_res["Rs"]
            reg[COL_METODO], reg[COL_ERRO] = eis_res["metodo"], eis_res["erro_pct"]
        except Exception as exc:  # noqa: BLE001
            avisos.append(f"EIS: {exc}")
            if args.verbose:
                traceback.print_exc()

    if pasta_fig is not None and (cp_res or eis_res):
        try:
            salvar_figura(pasta_fig, cond, bat, cp_res, eis_res, massa_g, {})
        except Exception as exc:  # noqa: BLE001
            avisos.append(f"figura: {exc}")

    reg[COL_AVISOS] = " | ".join(avisos)
    return reg


def tabela_resumo(df: pd.DataFrame, coluna: str) -> pd.DataFrame:
    piv = df.pivot_table(index=COL_COND, columns=COL_BAT, values=coluna, aggfunc="first")
    piv = piv.reindex(index=[c for c in CONDICOES if c in piv.index],
                      columns=[b for b in BATERIAS if b in piv.columns])
    piv["Média"] = piv.mean(axis=1, skipna=True)
    piv["Desvio padrão"] = piv[[b for b in BATERIAS if b in piv.columns]].std(axis=1, ddof=1, skipna=True)
    return piv


def exportar(df: pd.DataFrame, pasta_out: Path, only: str = "tudo") -> tuple[Path, Path]:
    csv = pasta_out / "resultados_parte1.csv"
    xlsx = pasta_out / "resultados_parte1.xlsx"
    df.to_csv(csv, index=False, sep=";", decimal=",", encoding="utf-8-sig")

    avisos = df.loc[df[COL_AVISOS] != "", [COL_COND, COL_BAT, COL_AVISOS]]
    with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
        df.to_excel(xw, sheet_name="Resultados", index=False)
        if only in ("tudo", "cp"):
            tabela_resumo(df, COL_CAPESP).to_excel(xw, sheet_name="Cap. específica (mAh-g)")
            tabela_resumo(df, COL_CAP).to_excel(xw, sheet_name="Capacidade (mAh)")
        if only in ("tudo", "eis"):
            tabela_resumo(df, COL_RCT).to_excel(xw, sheet_name="Rct (Ohm)")
        (avisos if len(avisos) else pd.DataFrame({"Avisos": ["nenhum"]})).to_excel(
            xw, sheet_name="Avisos", index=False)
        for ws in xw.book.worksheets:
            for col in ws.columns:
                larg = max(len(str(c.value)) if c.value is not None else 0 for c in col)
                ws.column_dimensions[col[0].column_letter].width = min(max(12, larg + 2), 70)
            ws.freeze_panes = "A2"
    return xlsx, csv


def _varredura_sensibilidade(res: dict, janela: tuple[float, float] | None) -> None:
    """Refaz o ajuste geométrico encurtando o fim do arco e mostra o efeito no Rct."""
    x, y = res["x"], res["y"]
    print("\nVarredura de sensibilidade (ajuste geométrico, limite superior do arco em Z'):")
    if janela:
        zmin, zmax = janela
    else:
        try:
            base = res if res.get("idx_arco") is not None else ajuste_geometrico(x, y, None)
        except ValueError as exc:
            print(f"  não foi possível definir o arco: {exc}")
            return
        xi = x[base["idx_arco"]]
        zmin, zmax = float(xi.min()), float(xi.max())
    rcts = []
    for frac in (0.6, 0.7, 0.8, 0.9, 1.0):
        lim = zmin + frac * (zmax - zmin)
        try:
            r = ajuste_geometrico(x, y, (zmin, lim))
        except ValueError as exc:
            print(f"  Z' até {lim:9.1f} Ohm -> falhou ({exc})")
            continue
        rcts.append(r["Rct"])
        print(f"  Z' até {lim:9.1f} Ohm -> Rct = {r['Rct']:9.2f} Ohm | Rs = {r['Rs']:8.2f} Ohm "
              f"| erro = {r['erro_pct']:.2f} %")
    if len(rcts) >= 2:
        var = (max(rcts) - min(rcts)) / np.mean(rcts) * 100
        print(f"  Variação do Rct entre janelas: {var:.1f} % (da média)")


def testar_eis_arquivo(arquivo: Path, args) -> int:
    """Roda só o ajuste de EIS em um .xlsx e salva a figura de conferência."""
    avisos: list[str] = []
    if arquivo.is_dir():  # aceita a pasta EIS ou a pasta da bateria
        pasta = arquivo
        if not listar_xlsx(pasta):
            pasta = achar_subpasta(arquivo, "EIS") or pasta
        arqs = listar_xlsx(pasta)
        if not arqs:
            print(f"ERRO: nenhum .xlsx encontrado em: {arquivo}")
            return 1
        if len(arqs) > 1:
            avisos.append(f"{len(arqs)} .xlsx na pasta; usado {arqs[0].name}")
        arquivo = arqs[0]
    elif not arquivo.is_file():
        print(f"ERRO: arquivo ou pasta não encontrado: {arquivo}")
        return 1
    janela = tuple(args.arco) if args.arco else None
    try:
        res = processar_eis(arquivo, janela, avisos)
    except Exception as exc:  # noqa: BLE001
        print(f"ERRO no EIS: {exc}")
        if args.verbose:
            traceback.print_exc()
        return 1
    print(f"Arquivo : {arquivo.name}")
    if janela:
        print(f"Janela  : Z' de {janela[0]:g} a {janela[1]:g} Ohm (manual)")
    print(f"Método  : {res['metodo']}")
    print(f"Rs      : {res['Rs']:.4f} Ohm")
    print(f"Rct     : {res['Rct']:.4f} Ohm")
    print(f"Erro    : {res['erro_pct']:.2f} %")
    for k, v in res["params"].items():
        print(f"{k:<8}: {v:.4g}")
    for a in avisos:
        print(f"[!] {a}")
    if args.varredura:
        _varredura_sensibilidade(res, janela)
    pasta = args.out_dir or arquivo.parent
    pasta.mkdir(parents=True, exist_ok=True)
    salvar_figura(pasta, "teste EIS", arquivo.stem, None, res, None, {})
    print(f"Figura  : {pasta / (_slug('teste EIS') + '__' + _slug(arquivo.stem) + '.png')}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base-dir", type=Path, default=BASE_DIR_PADRAO, help="diretório Potenciostato_15_10")
    ap.add_argument("--out-dir", type=Path, default=None, help="saída (padrão: <base>/resultados_parte1)")
    ap.add_argument("--mass-unit", choices=["g", "mg", "ug"], default="mg",
                    help="unidade assumida se o .txt não trouxer unidade (padrão: mg)")
    ap.add_argument("--charge-unit", choices=list(CHARGE_PARA_COULOMB), default="C",
                    help="unidade de We(1).Charge (padrão: C)")
    ap.add_argument("--only", choices=["tudo", "cp", "eis"], default="tudo",
                    help="processar só CP, só EIS ou tudo (padrão)")
    ap.add_argument("--eis-file", type=Path, default=None,
                    help="testa o ajuste de EIS em um .xlsx (ou pasta EIS/bateria) e encerra")
    ap.add_argument("--arco", type=float, nargs=2, metavar=("ZMIN", "ZMAX"), default=None,
                    help="com --eis-file: restringe o arco à janela Z' = [ZMIN, ZMAX] (Ohm)")
    ap.add_argument("--varredura", action="store_true",
                    help="com --eis-file: mostra como o Rct muda ao encurtar o fim do arco")
    ap.add_argument("--no-plots", action="store_true", help="não gerar figuras de controle")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:  # noqa: BLE001
        pass

    if args.eis_file:
        return testar_eis_arquivo(args.eis_file, args)

    base: Path = args.base_dir
    if not base.is_dir():
        print(f"ERRO: diretório não encontrado: {base}")
        return 1
    out = args.out_dir or (base / "resultados_parte1")
    out.mkdir(parents=True, exist_ok=True)
    pasta_fig = None if args.no_plots else out / "figuras"
    if pasta_fig:
        pasta_fig.mkdir(exist_ok=True)

    registros = []
    for cond in CONDICOES:
        cond_dir = achar_subpasta(base, cond)
        if cond_dir is None:
            print(f"[!] pasta da condição não encontrada: {cond}")
        for bat in BATERIAS:
            bat_dir = achar_subpasta(cond_dir, bat) if cond_dir else None
            print(f"-> {cond} / {bat}")
            registros.append(processar_bateria(cond, bat, bat_dir, args, pasta_fig))

    df = pd.DataFrame(registros)
    xlsx, csv = exportar(df, out, args.only)

    cols = [COL_COND, COL_BAT]
    if args.only in ("tudo", "cp"):
        cols.append(COL_CAPESP)
    if args.only in ("tudo", "eis"):
        cols += [COL_RS, COL_RCT, COL_ERRO]
    resumo = df[cols].copy()
    resumo.columns = [c.replace("(Ω)", "(Ohm)") for c in cols]
    print("\n" + resumo.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    n_av = int((df[COL_AVISOS] != "").sum())
    if n_av:
        print(f"\n[!] {n_av} bateria(s) com avisos — veja a aba 'Avisos' e as figuras.")
    print(f"\nResultados: {xlsx}\n            {csv}")
    if pasta_fig:
        print(f"Figuras:    {pasta_fig}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
