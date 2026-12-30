import numpy as np
import plot_nyquist_comparacao as m

CASOS = [
    ("Potenciostato_15_10", "0 min", "01"),
    ("Potenciostato_15_10", "GO",    "02"),
    ("Potenciostato_15_10", "0 min", "03"),
    ("Potenciostato_15_10", "GO",    "03"),
    ("Potenciostato_12_11", "0 min", "03"),
    ("Potenciostato_12_11", "GO",    "03"),
]

for camp, grupo, bat in CASOS:
    print("=" * 70)
    print(camp, "|", grupo, "| bateria", bat)
    base = m.BASE_DIR / camp
    print("  campanha existe:", base.is_dir())
    pg = m.achar_pasta(base, grupo)
    pb = m.achar_pasta(pg, f"bateria {bat}") if pg else None
    pe = m.achar_pasta(pb, "EIS") if pb else None
    print("  grupo:", pg, "\n  bateria:", pb, "\n  EIS:", pe)
    if not pe:
        print("  -> PASTA NAO ENCONTRADA"); continue
    arq, aviso = m.achar_xlsx(pe)
    print("  xlsx:", arq, "| aviso:", aviso)
    if not arq:
        continue
    try:
        df = m.ler_eis(arq, m.FREQ_GRID)
    except Exception as e:
        print("  -> ERRO NA LEITURA/GRADE DE FREQUENCIA:", repr(e)); continue
    print("  linhas:", len(df), "| freq:", df.attrs["freq_origem"])
    d = df[df["f"] >= m.FREQ_MIN_CORTE_HZ].reset_index(drop=True)
    print("  linhas com f >= corte:", len(d))
    if len(d) < m.MIN_PONTOS:
        print("  -> POUCOS PONTOS apos o corte"); continue
    M, mu, Z, Zfit, rre, rim = m.rodar_linkk(d)
    ok = (np.abs(rre) <= m.LIMITE_RESIDUO) & (np.abs(rim) <= m.LIMITE_RESIDUO)
    print(f"  Lin-KK: {ok.sum()}/{len(ok)} pontos aprovados (M = {M})")
