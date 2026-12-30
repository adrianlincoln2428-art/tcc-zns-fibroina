# -*- coding: cp1252 -*-
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# 1. Configura‡äes visuais
plt.rcParams.update({
    'font.size': 12,
    'axes.linewidth': 1.5,
    'xtick.direction': 'in',
    'ytick.direction': 'in'
})

# 2. Caminhos e nomes das colunas
pasta_dados = Path(__file__).parent
pasta_saida = pasta_dados / "graficos_cp"
pasta_saida.mkdir(exist_ok=True)

COL_TEMPO = 'Corrected time (s)'   # Ajuste se na sua planilha for 'Time (s)'
COL_POTENCIAL = 'WE(1).Potential (V)'

# 3. Buscar arquivos de CP em ordem alfab‚tica/num‚rica
arquivos = sorted(pasta_dados.glob("*CP*.xlsx"))

if not arquivos:
    print("Nenhum arquivo encontrado.")
else:
    plt.figure(figsize=(10, 6))
    tempo_acumulado = 0.0

    # 4. Plotar cada arquivo em sequˆncia no tempo
    for arquivo in arquivos:
        df = pd.read_excel(arquivo)

        # Garante que o arquivo comece do zero relativo e soma o tempo anterior
        tempo_relativo = df[COL_TEMPO] - df[COL_TEMPO].iloc[0]
        tempo_continuo = tempo_relativo + tempo_acumulado

        plt.plot(
            tempo_continuo,
            df[COL_POTENCIAL],
            linewidth=1.8,
            label=arquivo.stem
        )

        # Atualiza o deslocamento de tempo para o pr¢ximo arquivo
        tempo_acumulado = tempo_continuo.iloc[-1]

    # 5. Configura‡äes finais e salvamento
    plt.xlabel('Tempo (s)', fontweight='bold')
    plt.ylabel('Potencial vs. Ref (V)', fontweight='bold')
    plt.legend(frameon=False, fontsize=9)
    plt.tight_layout()

    caminho_img = pasta_saida / "cp_sequencial_completo.png"
    plt.savefig(caminho_img, dpi=300)
    plt.show()

    print(f"Gr fico salvo em: {caminho_img}")







