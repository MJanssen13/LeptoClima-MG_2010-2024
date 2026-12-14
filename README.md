# LeptoClima-MG

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20617303.svg)](https://doi.org/10.5281/zenodo.20617303) [![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](LICENSE)

Associação entre a precipitação e a incidência de **leptospirose** em **Minas
Gerais**, de **2010 a 2025**, em duas escalas: **temporal** (12 mesorregiões, por
semana epidemiológica, com defasagem de 2 semanas) e **espacial** (853 municípios,
incidência acumulada), com ajuste pela temperatura e por covariáveis
socioambientais (IVS, densidade demográfica e saneamento), e avaliação do papel
da averiguação (confirmação) dos casos.

## Estrutura do repositório

```
Scripts/                          Código R, um script por objetivo (ver Pipeline)
Bancos_rds/                       Bancos processados (.rds), prontos para análise
Resultados/objetos/               Resultados de cada análise (.rds), lidos pelos scripts 07 e 08
Resultados/Figuras/CSC/           Figuras 1 a 3 do artigo (.pdf, .svg e .jpg)
Resultados/Figuras/               Figura de validação do alerta (material de apoio)
Resultados/Tabelas/               Tabelas 1 e 2 e caracterização dos casos (.csv)
Resultados/numeros_do_texto.txt   Cada número citado no artigo, com o objeto de origem
Dados_brutos/                     Dados brutos (parcialmente versionados — ver "Fontes de dados")
```

## Pipeline (executar a partir da raiz do projeto, nesta ordem)

| # | Script | Objetivo | Principais saídas |
|---|--------|----------|-------------------|
| 00 | `00_funcoes.R` | Funções e constantes comuns (período, semente, formatação, pesos espaciais, taxa bayesiana empírica padronizada, Moran bivariado e LISA). Lido pelos demais scripts. | — |
| 01 | `01_preparo_dados.R` | Reconstrói os bancos a partir dos dados brutos: malha (geobr), população (SIDRA), casos (Sinan/DATASUS), clima (BR-DWGD), saneamento e indicadores censitários (2010 e 2022), IVS (IPEA) e regionalização de saúde; monta o painel mesorregião-semana e a base municipal. | bancos em `Bancos_rds/` |
| 02 | `02_descricao_casos.R` | Totais, incidência acumulada (IC95% exato de Poisson), completude, perfil dos confirmados, tendência anual (Mann-Kendall), sazonalidade, incidência por mesorregião e município provável de infecção. | `descricao.rds`, `caracterizacao_casos_confirmados.csv` |
| 03 | `03_analise_temporal.R` | Kendall por mesorregião; binomial negativa com efeito fixo de mesorregião (notificados e confirmados); diagnósticos (sobredispersão, sazonalidade, autocorrelação, erro-padrão robusto, GEE AR(1)); curva de defasagens de 0 a 6 semanas; não linearidade (spline); macrorregiões de saúde. | `temporal.rds` |
| 04 | `04_analise_espacial.R` | Taxas bayesianas empíricas (local, para o mapa; padronizada, para a inferência); Moran global e bivariado; LISA uni e bivariado (999 permutações; Benjamini-Hochberg com 99.999); modelo principal binomial negativa com efeito espacial ICAR; sensibilidade (erro espacial; IVS × índice censitário). | `espacial.rds` |
| 05 | `05_averiguacao.R` | Taxa de confirmação, ELISA-IgM e positividade por mesorregião; decomposição da variância do gradiente; autocorrelação espacial e taxa de confirmação; chuva e probabilidade de confirmação. | `averiguacao.rds` |
| 06 | `06_alerta_preditivo.R` | Validação fora da amostra (treino 2010–2019, teste 2020–2025) de um gatilho de chuva para semanas de surto. | `alerta.rds`, `alerta_validacao.{png,svg}` |
| 07 | `07_figuras_tabelas.R` | Figuras 1 a 3 (tons de cinza) e Tabelas 1 e 2. | `Resultados/Figuras/CSC/`, `tabela1.csv`, `tabela2.csv` |
| 08 | `08_numeros_do_texto.R` | Lista cada número citado no artigo, com o objeto de origem. | `Resultados/numeros_do_texto.txt` |

O script **01** requer internet (SIDRA, geobr) e Rtools (leitura dos `.dbc`). Como
os bancos processados (`Bancos_rds/`) estão versionados, as análises (**02–08**)
rodam sem reprocessar os dados. Os scripts 02 a 06 são independentes entre si; o
07 e o 08 leem os resultados gravados por eles em `Resultados/objetos/`.

> **Tempo de execução:** o script **04** (LISA com 99.999 permutações e modelos
> ICAR por REML) leva cerca de 5 minutos; os demais, menos de 1 minuto cada.
> As análises por permutação usam semente fixa (`SEMENTE = 1`, em `00_funcoes.R`).

## Fontes de dados brutos (`Dados_brutos/`)

| Fonte | Conteúdo | Onde / como obter |
|-------|----------|-------------------|
| **SINAN / DATASUS** | Notificações de leptospirose (`LEPTBR*.dbc`, 2010–2025) | `Dados_brutos/Datasus/` — TabNet/FTP do DATASUS |
| **BR-DWGD** (Xavier et al.) | Grade diária NetCDF de `pr`, `Tmax`, `Tmin`, `RH`, `Rs`, `u2`, `ETo` | `Dados_brutos/dados_clima/raw/` — sites.google.com/site/alexandrecandidoxavierufes |
| **IBGE** | Estimativas e Censos 2010 e 2022 (população, saneamento, alfabetização) | online via API do SIDRA |
| **Malha territorial** | Municípios, mesorregiões e UF | online via pacote `geobr` |
| **Atlas IPEA (IVS)** | Base Completa do IVS (`atlasivs_dadosbrutos_pt_v2 - MG.xlsx`) | `Dados_brutos/dados_pop/` — ivs.ipea.gov.br |
| **SES-MG (PDR 2026)** | Regionalização de saúde (município → macrorregião) | `Dados_brutos/dados_pop/Planilha-de-Regionalizacao_SES-MG_2026.xlsx` — saude.mg.gov.br |

> **Não versionados (excedem 100 MB/arquivo do GitHub):** as grades NetCDF do
> BR-DWGD (`Dados_brutos/dados_clima/raw/*.nc`). O clima diário já extraído por
> município (`mg_clima_diario_2010_2025_FINAL.rds` e `mg_clima_extra_diario.rds`)
> **está incluído**, e o script 01 só refaz a extração se esses arquivos faltarem.
> A base bruta do IVS (Atlas IPEA) também não é versionada.

## Como rodar

```r
# a partir da raiz do projeto, nesta ordem:
Rscript Scripts/01_preparo_dados.R       # bancos (requer internet e Rtools)
Rscript Scripts/02_descricao_casos.R     # descrição dos casos
Rscript Scripts/03_analise_temporal.R    # análise temporal
Rscript Scripts/04_analise_espacial.R    # análise espacial
Rscript Scripts/05_averiguacao.R         # confirmação e averiguação
Rscript Scripts/06_alerta_preditivo.R    # validação do alerta
Rscript Scripts/07_figuras_tabelas.R     # figuras e tabelas do artigo
Rscript Scripts/08_numeros_do_texto.R    # números do texto e sua origem
```

## Software

R (≥ 4.6). Pacotes: `read.dbc`, `dplyr`, `tidyr`, `lubridate`, `readxl`,
`jsonlite`, `geobr`, `sf`, `lwgeom`, `terra`, `exactextractr`, `MASS`, `splines`,
`sandwich`, `geepack`, `spdep`, `spatialreg`, `mgcv`, `ggplot2`, `ggspatial`,
`cowplot`, `scales`, `svglite`, `ragg`.

As versões exatas de R e de cada pacote usadas para produzir os resultados estão
em [`AMBIENTE.md`](AMBIENTE.md). Os scripts instalam pacotes ausentes em tempo de
execução, o que traz a versão corrente do CRAN — para reprodução fiel, instale
antes as versões registradas ali.

## Licença

Os códigos e os bancos processados deste repositório são distribuídos sob a licença
**Creative Commons Atribuição 4.0 Internacional (CC BY 4.0)** — ver `LICENSE`. O uso,
a redistribuição e a adaptação são livres, inclusive para fins comerciais, desde que
citada a fonte. Os dados brutos originais permanecem sob os termos de suas fontes
públicas (DATASUS/SINAN, BR-DWGD, IBGE e IPEA).

## Como citar

Ao utilizar estes dados ou códigos, cite o repositório (metadados em `CITATION.cff`):

> Janssen MA, Resende ES, Fernandes AP. LeptoClima-MG: dados e códigos — Chuva e
> incidência de leptospirose em Minas Gerais, Brasil, 2010–2025. Zenodo; 2026.
> https://doi.org/10.5281/zenodo.20617303

O DOI acima é o de **conceito**: resolve sempre para a versão mais recente, hoje a
**v2.0.0**. Para fixar uma versão específica, use o DOI próprio dela, listado na
página do depósito.

Quando publicado, cite também o artigo correspondente.
