# =============================================================================
# 01_preparo_dados.R
# Objetivo: construir, a partir dos dados brutos, os bancos usados nas analises.
#
#   1. Malha territorial e correspondencia municipio -> mesorregiao (geobr)
#   2. Populacao municipal anual, 2010-2025 (IBGE/SIDRA)
#   3. Casos de leptospirose (Sinan/DATASUS) por semana epidemiologica
#   4. Clima diario por municipio (BR-DWGD v3.2.4): precipitacao, temperatura,
#      umidade relativa, radiacao solar, vento e evapotranspiracao
#   5. Saneamento (Censo 2022), IVS (Atlas IPEA, 2010) e indicadores
#      censitarios de 2010 e 2022 para o indice de vulnerabilidade alternativo
#   6. Correspondencia municipio -> macrorregiao de saude (SES-MG)
#   7. Bancos analiticos: painel semanal por mesorregiao (analise temporal) e
#      base municipal com geometria (analise espacial)
#
# Entradas: Dados_brutos/Datasus/LEPTBR*.dbc; Dados_brutos/dados_clima/raw/*.nc
#           (ou o clima ja extraido em Dados_brutos/dados_clima/*.rds);
#           Dados_brutos/dados_pop/ (IVS e regionalizacao da SES-MG); internet
#           para a API do SIDRA e para o geobr.
# Saidas  : Bancos_rds/*.rds
# Requer  : read.dbc (remotes::install_github("danicat/read.dbc"), com Rtools).
# =============================================================================
source("Scripts/00_funcoes.R")
carregar(c("dplyr", "tidyr", "lubridate", "readxl", "jsonlite", "sf", "geobr"))
if (!requireNamespace("read.dbc", quietly = TRUE)) remotes::install_github("danicat/read.dbc")
if (!requireNamespace("lwgeom", quietly = TRUE)) install.packages("lwgeom")   # st_area() sem s2
sf_use_s2(FALSE)

# Consulta a API HTTP do SIDRA; a primeira linha da resposta traz os rotulos.
sidra <- function(caminho) {
  d <- jsonlite::fromJSON(paste0("https://apisidra.ibge.gov.br/values", caminho), simplifyDataFrame = TRUE)
  list(cab = unlist(d[1, ]), dados = d[-1, , drop = FALSE])
}
MG <- "/n6/in%20n3%2031"   # municipios de Minas Gerais

# ---- 1. Malha e correspondencia municipio -> mesorregiao -------------------
# Cada municipio e atribuido a mesorregiao que contem seu centroide.
meso <- read_meso_region(code_meso = 31, year = 2020, simplified = TRUE, showProgress = FALSE)
malha <- read_municipality(code_muni = 31, year = 2020, simplified = TRUE, showProgress = FALSE)
cent <- suppressWarnings(st_centroid(malha)) |> st_transform(st_crs(meso))
lookup <- suppressWarnings(st_join(cent, meso[, "name_meso"], join = st_within)) |>
  st_drop_geometry() |> transmute(cod = as.integer(code_muni), name_muni, name_meso)
fora <- which(is.na(lookup$name_meso))
if (length(fora)) lookup$name_meso[fora] <- meso$name_meso[st_nearest_feature(cent[fora, ], meso)]
saveRDS(lookup, "Bancos_rds/lookup_muni_meso.rds")
if (!file.exists("Bancos_rds/uf_brasil.rds"))
  saveRDS(read_state(year = 2020, simplified = TRUE, showProgress = FALSE), "Bancos_rds/uf_brasil.rds")

# ---- 2. Populacao municipal ---------------------------------------------------
# Estimativas (tab. 6579) de 2011-2021, 2024 e 2025; Censos 2010 (tab. 1378) e
# 2022 (tab. 4709); 2023 por interpolacao geometrica entre 2022 e 2024.
pop_sidra <- function(caminho) {
  r <- sidra(caminho); d <- r$dados
  data.frame(cod = as.integer(d[[names(r$cab)[r$cab == "Município (Código)"]]]),
             ano = if (any(r$cab == "Ano (Código)")) as.integer(d[[names(r$cab)[r$cab == "Ano (Código)"]]]) else NA_integer_,
             pop = suppressWarnings(as.numeric(d$V))) |> filter(!is.na(cod), !is.na(pop))
}
est <- pop_sidra(paste0("/t/6579", MG, "/v/9324/p/2011-2021,2024,2025"))
c10 <- pop_sidra(paste0("/t/1378", MG, "/v/93/p/2010/c1/0/c2/0/c287/0/c455/0")) |> mutate(ano = 2010L)
c22 <- pop_sidra(paste0("/t/4709", MG, "/v/93/p/2022")) |> mutate(ano = 2022L)
stopifnot(n_distinct(est$ano) == 13, nrow(c10) == 853, nrow(c22) == 853)
pop <- bind_rows(est, c10, c22) |> distinct(cod, ano, .keep_all = TRUE) |>
  pivot_wider(names_from = ano, values_from = pop, names_prefix = "a") |>
  mutate(a2023 = round(sqrt(a2022 * a2024))) |>
  pivot_longer(starts_with("a"), names_to = "ano", values_to = "pop") |>
  mutate(ano = as.integer(sub("a", "", ano))) |>
  filter(ano %in% ANOS, !is.na(pop)) |> arrange(cod, ano)
saveRDS(pop, "Bancos_rds/pop_municipal_2010_2025.rds")
pop_meso <- pop |> left_join(lookup, by = "cod") |> filter(!is.na(name_meso)) |>
  group_by(name_meso, ano) |> summarise(pop = sum(pop), .groups = "drop")
saveRDS(pop_meso, "Bancos_rds/pop_mesorregiao_2010_2025.rds")
cat("Populacao:", n_distinct(pop$cod), "municipios x", n_distinct(pop$ano), "anos\n")

# ---- 3. Casos (Sinan) -----------------------------------------------------------
# Notificacoes de residentes em MG, alocadas ao municipio de residencia e a
# semana epidemiologica (inicio no domingo) dos primeiros sintomas. Caso
# confirmado: CLASSI_FIN = 1; notificado: toda notificacao.
arqs <- list.files("Dados_brutos/Datasus", pattern = "\\.dbc$", full.names = TRUE)
ano_arq <- function(a) { s <- as.integer(sub(".*BR(\\d{2})\\.dbc$", "\\1", basename(a), ignore.case = TRUE))
                         ifelse(s <= 30, 2000L + s, 1900L + s) }
banco <- bind_rows(lapply(arqs, function(a) {
  d <- read.dbc::read.dbc(a); d[] <- lapply(d, as.character); d$ANO_ARQUIVO <- as.character(ano_arq(a)); d }))
saveRDS(banco, "Bancos_rds/banco_leptospirose_unificado.rds")

lookup6 <- lookup |> transmute(cod6 = cod %/% 10L, name_meso)          # o Sinan usa 6 digitos
banco$DT_SIN_PRI <- as.Date(banco$DT_SIN_PRI)
casos <- banco |>
  filter(substr(ID_MN_RESI, 1, 2) == "31", !is.na(DT_SIN_PRI)) |>
  mutate(sem_ini = floor_date(DT_SIN_PRI, "week", week_start = 7), ano_epi = year(sem_ini),
         confirmado = CLASSI_FIN == "1", cod6 = as.integer(ID_MN_RESI)) |>
  filter(ano_epi %in% ANOS) |> left_join(lookup6, by = "cod6")
saveRDS(casos, "Bancos_rds/base_MG_2010_2025.rds")

mesos   <- sort(unique(na.omit(lookup6$name_meso)))
semanas <- seq(as.Date("2010-01-03"), as.Date("2025-12-28"), by = "7 days")
conta <- function(x) x |> filter(!is.na(name_meso)) |> count(name_meso, sem_ini, name = "n")
serie <- expand_grid(sem_ini = semanas, name_meso = mesos) |>
  left_join(conta(filter(casos, confirmado %in% TRUE)), by = c("name_meso", "sem_ini")) |> rename(conf = n) |>
  left_join(conta(casos), by = c("name_meso", "sem_ini")) |> rename(noti = n) |>
  mutate(across(c(conf, noti), ~ replace_na(., 0)), ano = year(sem_ini))
saveRDS(serie, "Bancos_rds/serie_semanal_2010_2025.rds")
cat("Casos: MG", nrow(casos), "notificacoes |", sum(casos$confirmado, na.rm = TRUE), "confirmadas\n")

# ---- 4. Clima (BR-DWGD) ---------------------------------------------------------
# Media das celulas de 0,1 grau de cada municipio, por dia. A extracao a partir
# das grades NetCDF so e refeita se o arquivo extraido nao existir.
extrai_grade <- function(arquivo) {
  r <- terra::rast(arquivo); if (is.na(terra::crs(r, describe = TRUE)$code)) terra::crs(r) <- "EPSG:4326"
  m <- st_transform(malha, terra::crs(r)); tt <- terra::time(r)
  i <- which(tt >= as.Date("2010-01-01") & tt <= as.Date("2025-12-31"))
  ex <- exactextractr::exact_extract(terra::crop(r[[i]], terra::vect(m)), m, "mean", progress = FALSE)
  list(mat = as.matrix(ex), cod = as.integer(m$code_muni), data = as.Date(tt[i]))
}
grade <- function(var) list.files("Dados_brutos/dados_clima/raw", pattern = paste0("^", var, "_.*\\.nc$"), full.names = TRUE)
empilha <- function(lst, nomes) {
  nd <- length(lst[[1]]$data); nc <- length(lst[[1]]$cod)
  out <- data.frame(cod = rep(lst[[1]]$cod, times = nd), date = rep(lst[[1]]$data, each = nc))
  for (k in seq_along(lst)) out[[nomes[k]]] <- as.vector(lst[[k]]$mat)
  out
}
f_clima <- "Dados_brutos/dados_clima/mg_clima_diario_2010_2025_FINAL.rds"
if (!file.exists(f_clima)) {
  cl <- empilha(lapply(c("pr", "Tmax", "Tmin"), function(v) extrai_grade(grade(v))), c("pr", "tmax", "tmin"))
  cl$tmean <- (cl$tmax + cl$tmin) / 2
  saveRDS(cl, f_clima)
}
f_extra <- "Dados_brutos/dados_clima/mg_clima_extra_diario.rds"
if (!file.exists(f_extra))
  saveRDS(empilha(lapply(c("RH", "Rs", "u2", "ETo"), function(v) extrai_grade(grade(v))), c("rh", "rs", "u2", "eto")), f_extra)
clima <- readRDS(f_clima); extra <- readRDS(f_extra)

# Semana epidemiologica: precipitacao somada, temperatura media.
clima$sem_ini <- floor_date(as.Date(clima$date), "week", week_start = 7)
clima_sem <- clima |> group_by(cod, sem_ini) |>
  summarise(pr = sum(pr), tmean = mean(tmean), tmax = mean(tmax), tmin = mean(tmin), ndias = n(), .groups = "drop") |>
  mutate(ano = year(sem_ini)) |> filter(ano %in% ANOS)
saveRDS(clima_sem, "Bancos_rds/clima_semanal_municipal.rds")
# Mesorregiao: media dos municipios ponderada pela populacao do ano.
clima_meso <- clima_sem |> left_join(lookup, by = "cod") |> left_join(pop, by = c("cod", "ano")) |>
  filter(!is.na(name_meso), !is.na(pop)) |> group_by(name_meso, sem_ini) |>
  summarise(pr = weighted.mean(pr, pop), tmean = weighted.mean(tmean, pop), ndias = max(ndias), .groups = "drop")
saveRDS(clima_meso, "Bancos_rds/clima_semanal_mesorregiao.rds")

# ---- 5. Covariaveis socioambientais ---------------------------------------------
# Percentual de domicilios na categoria 'cat' sobre o total 'tot' (Censo 2022,
# variavel 381: domicilios particulares permanentes ocupados).
pct_censo22 <- function(tab, cls, tot, cat) {
  r <- sidra(sprintf("/t/%d%s/v/381/p/2022/c%d/%d,%d", tab, MG, cls, tot, cat)); d <- r$dados
  col_cat <- names(r$cab)[grepl("\\(Código\\)$", r$cab) & !r$cab %in% c("Município (Código)", "Ano (Código)",
               "Variável (Código)", "Unidade de Medida (Código)", "Nível Territorial (Código)")]
  x <- data.frame(cod = as.integer(d[[names(r$cab)[r$cab == "Município (Código)"]]]),
                  k = as.integer(d[[col_cat]]), val = suppressWarnings(as.numeric(d$V)))
  inner_join(x |> filter(k == tot) |> select(cod, total = val), x |> filter(k == cat) |> select(cod, adq = val), by = "cod") |>
    transmute(cod, pct = round(100 * adq / total, 2))
}
san <- pct_censo22(6805, 11558, 46292, 46290) |> rename(esgoto = pct) |>      # rede geral, pluvial ou fossa ligada a rede
  inner_join(pct_censo22(6803, 1821, 72129, 72144) |> rename(agua = pct), by = "cod") |>   # rede geral como forma principal
  inner_join(pct_censo22(6892, 67, 10972, 2520) |> rename(lixo = pct), by = "cod")         # lixo coletado
stopifnot(nrow(san) == 853)
saveRDS(san, "Bancos_rds/saneamento_mg_2022.rds")

num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(x)))))
ivs <- read_excel("Dados_brutos/dados_pop/atlasivs_dadosbrutos_pt_v2 - MG.xlsx", sheet = 1, col_types = "text") |>
  filter(nivel == "regiao,uf,rm,municipio", ano == "2010", label_cor == "Total Cor", label_sexo == "Total Sexo",
         label_sit_dom == "Total Situação de Domicílio") |>
  transmute(cod = as.integer(municipio), ivs = num(ivs), ivs_iu = num(ivs_infraestrutura_urbana),
            ivs_ch = num(ivs_capital_humano), ivs_rt = num(ivs_renda_e_trabalho)) |> arrange(cod)
saveRDS(ivs, "Bancos_rds/ivs_mg_2010.rds")
vuln <- full_join(ivs, san, by = "cod")
saveRDS(vuln, "Bancos_rds/vulnerabilidade_mg.rds")

# Indicadores comparaveis dos Censos 2010 e 2022 (agua, esgotamento, lixo e
# alfabetizacao), para o indice de vulnerabilidade censitario usado na analise
# de sensibilidade. A alfabetizacao tem cortes etarios distintos (10+ anos em
# 2010, 15+ em 2022); por isso compara-se o ordenamento, nao o nivel.
pct_censo10 <- function(caminho, campo, cats) {
  d <- sidra(caminho)$dados |> transmute(cod = as.integer(D1C), cat = .data[[campo]], val = suppressWarnings(as.numeric(V))) |>
    filter(!is.na(val))
  inner_join(d |> filter(cat == "0") |> select(cod, total = val),
             d |> filter(cat %in% cats) |> group_by(cod) |> summarise(adq = sum(val), .groups = "drop"), by = "cod") |>
    transmute(cod, pct = round(100 * adq / total, 2))
}
taxa_sidra <- function(caminho) sidra(caminho)$dados |> transmute(cod = as.integer(D1C), v = suppressWarnings(as.numeric(V))) |>
  filter(!is.na(v))
T10 <- paste0("/t/3218", MG, "/p/2010/v/96")
censo <- pct_censo10(paste0(T10, "/c61/0,92853/c67/0/c299/0/c309/0"), "D4C", "92853") |> rename(agua10 = pct) |>
  inner_join(pct_censo10(paste0(T10, "/c61/0/c67/0/c299/0,9678,9679/c309/0"), "D6C", c("9678", "9679")) |> rename(esgoto10 = pct), by = "cod") |>
  inner_join(pct_censo10(paste0(T10, "/c61/0/c67/0,2520/c299/0/c309/0"), "D5C", "2520") |> rename(lixo10 = pct), by = "cod") |>
  inner_join(taxa_sidra(paste0("/t/1383", MG, "/p/2010/v/1646/c2/6794")) |> rename(alfab10 = v), by = "cod") |>
  inner_join(taxa_sidra(paste0("/t/9543", MG, "/p/2022/v/2513/c2/6794/c86/95251/c287/100362")) |> rename(alfab22 = v), by = "cod")
saveRDS(censo, "Bancos_rds/indicadores_censo_2010_2022.rds")

# ---- 6. Macrorregioes de saude (Plano Diretor de Regionalizacao, SES-MG 2026) --
x <- suppressMessages(read_excel("Dados_brutos/dados_pop/Planilha-de-Regionalizacao_SES-MG_2026.xlsx", skip = 3, col_names = FALSE))
macro <- data.frame(cod = suppressWarnings(as.integer(x[[1]])), cod6 = suppressWarnings(as.integer(x[[2]])),
                    macro = trimws(as.character(x[[9]]))) |> filter(!is.na(cod), !is.na(macro), macro != "")
saveRDS(macro, "Bancos_rds/lookup_macrorregiao_saude.rds")

# ---- 7a. Painel semanal por mesorregiao (analise temporal) ------------------------
# Defasagens da precipitacao e da temperatura de 0 a 6 semanas e somas moveis
# de 4 semanas; incidencia por 100 mil habitantes.
painel <- serie |> left_join(pop_meso, by = c("name_meso", "ano")) |>
  left_join(select(clima_meso, name_meso, sem_ini, pr, tmean), by = c("name_meso", "sem_ini")) |>
  arrange(name_meso, sem_ini) |> group_by(name_meso) |>
  mutate(inc_conf = conf / pop * 1e5, inc_noti = noti / pop * 1e5,
         pr_l2 = lag(pr, 2), t_l2 = lag(tmean, 2),
         r_inc_conf = soma_movel(conf) / pop * 1e5, r_inc_noti = soma_movel(noti) / pop * 1e5,
         r_pr_l2 = lag(soma_movel(pr), 2))
for (k in 0:6) painel <- mutate(painel, "pr_lag{k}" := lag(pr, k), "t_lag{k}" := lag(tmean, k))
painel <- ungroup(painel)
saveRDS(painel, "Bancos_rds/dados_temporais.rds")

# ---- 7b. Base municipal (analise espacial) -----------------------------------------
# Casos e populacao media do periodo; incidencia acumulada 2010-2025 por 100 mil
# habitantes; clima medio anual; covariaveis; densidade demografica (log);
# taxa de confirmacao da mesorregiao atribuida a cada municipio.
lk6 <- lookup |> transmute(cod6 = cod %/% 10L, cod)
cas_mun <- casos |> filter(!is.na(cod6)) |> group_by(cod6) |>
  summarise(conf = sum(confirmado %in% TRUE), noti = n(), .groups = "drop") |> left_join(lk6, by = "cod6")
clima_ano <- clima_sem |> group_by(cod, ano) |> summarise(pr_ano = sum(pr), tmean = mean(tmean), .groups = "drop") |>
  group_by(cod) |> summarise(precip = mean(pr_ano), temp = mean(tmean), .groups = "drop")
extra_med <- extra |> group_by(cod) |>    # na.rm: 5 valores ausentes de vento em 05/03/2011
  summarise(rh = mean(rh, na.rm = TRUE), rs = mean(rs, na.rm = TRUE), u2 = mean(u2, na.rm = TRUE),
            eto = mean(eto, na.rm = TRUE), .groups = "drop")
muni <- malha |> mutate(cod = as.integer(code_muni)) |>
  left_join(pop |> group_by(cod) |> summarise(pop = mean(pop), .groups = "drop"), by = "cod") |>
  left_join(select(cas_mun, cod, conf, noti), by = "cod") |>
  mutate(conf = coalesce(conf, 0L), noti = coalesce(noti, 0L),
         inc_conf = conf / pop * 1e5, inc_noti = noti / pop * 1e5) |>
  left_join(clima_ano, by = "cod") |> left_join(vuln, by = "cod") |>
  left_join(select(lookup, cod, name_meso), by = "cod") |>
  left_join(extra_med, by = "cod")
muni$area_km2  <- as.numeric(st_area(muni)) / 1e6
muni$densidade <- muni$pop / muni$area_km2
muni$logdens   <- log(muni$densidade)
muni <- muni |> group_by(name_meso) |> mutate(tx_conf_meso = sum(conf) / sum(noti)) |> ungroup()
saveRDS(muni, "Bancos_rds/dados_espaciais_municipal.rds")
cat("Base municipal:", nrow(muni), "municipios; sem caso confirmado:", sum(muni$conf == 0), "\n")
