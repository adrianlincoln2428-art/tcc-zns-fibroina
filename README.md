# Avaliação da Fibroína da Seda de *Bombyx mori* como Aditivo em Células Eletroquímicas Aquosas de Zn–S

Repositório de scripts de análise e dados experimentais do Trabalho de Conclusão de Curso (Ilum Escola de Ciência / CNPEM).

## Sobre o projeto
O estudo investiga a extração da fibroína da seda de *Bombyx mori* livre de LiBr — via degomagem com ácido cítrico e dissolução em solvente eutético profundo (ChCl:LA) — e sua aplicação como aditivo em eletrólito aquoso de ZnSO₄ para células de zinco-enxofre (ânodo de Zn, cátodo compósito S/GO, separador de PDMS), comparando fibroína teste (FT), fibroína comercial de referência (FR) e grupo controle.

## Estrutura do repositório
```text
├── README.md
├── LICENSE
├── requirements.txt
├── .gitignore
├── scripts/
│   ├── eletroquimica/
│   │   ├── cv/              # Voltametria cíclica (CV)
│   │   ├── eis_linkk/       # Impedância eletroquímica (EIS), validação Lin-KK e ajuste Rs-R//CPE
│   │   └── gcd_e_geral/     # Ciclagem galvanostática (GCD/CP), capacidade específica e eficiência coulômbica
│   ├── xps/                 # Tratamento e gráficos de espectros XPS (S/GO e GO)
│   └── uv_vis/              # Espectrofotometria UV-Vis do óxido de grafeno (GO)
└── data/
    ├── processed/           # Tabelas consolidadas, espectros validados por Lin-KK e figuras
    └── raw/                 # Dados brutos disponíveis no depósito Zenodo (DOI: <INSERIR_DOI_ZENODO>)
        ├── eletroquimica_e_xps/      # Medidas brutas de potenciostato (CV, EIS, GCD) e XPS
        ├── caracterizacao_materiais/ # AFM, FTIR-ATR e UV-Vis
        └── mev/                      # Micrografias de MEV (Inspect F50, detector ETD, 5,00 kV)
```

## Dados brutos (Zenodo)
Os dados brutos (arquivos de potenciostato, XPS, AFM, FTIR-ATR, UV-Vis e micrografias de MEV dos eletrodos antes e após ciclagem) estão arquivados permanentemente no Zenodo:
* **DOI:** `https://doi.org/10.5281/zenodo.25776642`

## Como reproduzir o ambiente
```bash
pip install -r requirements.txt
```

## Como citar
> PAZ, Adrian Lincoln; PEDROZA, Weigson Oleriano. *Avaliação da fibroína da seda de Bombyx mori como aditivo em células eletroquímicas*. Trabalho de Conclusão de Curso — Ilum Escola de Ciência, CNPEM, 2026. Repositório de dados e código: `https://doi.org/10.5281/zenodo.25776642`.

## Licenças
* **Código (`scripts/`):** Licença MIT.
* **Dados e figuras (`data/`):** Creative Commons Attribution 4.0 International (CC-BY 4.0).
