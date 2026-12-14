# =============================================================================
# 02_descricao_casos.R
# Objetivo: descrever os casos notificados e confirmados de leptospirose em
# residentes de Minas Gerais, 2010-2025.
#
#   1. Totais, incidencia acumulada (IC95% exato de Poisson) e qualidade do
#      registro (duplicidades, classificacao final em 2025)
#   2. Perfil dos confirmados: sexo, idade, hospitalizacao, obito, criterio de
#      confirmacao, ocupacao e antecedentes de exposicao
#   3. Tendencia anual (Mann-Kendall) da incidencia confirmada, da notificada e
#      da taxa de confirmacao; sazonalidade
#   4. Incidencia acumulada por mesorregiao (Tabela 1)
#   5. Municipio provavel de infeccao (COMUNINF) e residencia
#
# Codigos do Sinan: CLASSI_FIN 1 confirmado; CRITERIO 1 clinico-laboratorial,
# 2 clinico-epidemiologico; EVOLUCAO 2 obito pelo agravo; ATE_HOSP 1 sim, 2 nao;
# NU_IDADE_N primeiro digito 4 = idade em anos; ANT_CB_* 1 sim, 2 nao.
# Entradas: Bancos_rds/base_MG_2010_2025.rds, pop_*_2010_2025.rds
# Saidas  : Resultados/objetos/descricao.rds;
#           Resultados/Tabelas/caracterizacao_casos_confirmados.csv
# =============================================================================
source("Scripts/00_funcoes.R")
carregar(c("dplyr", "lubridate"))

b    <- readRDS("Bancos_rds/base_MG_2010_2025.rds")
pop  <- readRDS("Bancos_rds/pop_municipal_2010_2025.rds")
popm <- readRDS("Bancos_rds/pop_mesorregiao_2010_2025.rds")
cf   <- b |> filter(confirmado %in% TRUE)
res  <- list()

# Incidencia acumulada: casos do periodo por 100 mil habitantes da populacao
# media do periodo, com IC95% exato de Poisson.
inc_poisson <- function(n, p) c(est = n / p * 1e5, poisson.test(n)$conf.int / p * 1e5)

# ---- 1. Totais e qualidade do registro --------------------------------------------
titulo("1. Totais")
pop_media <- pop |> group_by(ano) |> summarise(p = sum(pop), .groups = "drop") |> pull(p) |> mean()
res$totais <- c(notificados = nrow(b), confirmados = nrow(cf), prop_conf = nrow(cf) / nrow(b),
                pop_2025 = sum(pop$pop[pop$ano == 2025]))
res$inc_mg <- inc_poisson(nrow(cf), pop_media)
cat("Notificados", fmti(nrow(b)), "| confirmados", fmti(nrow(cf)), "(", fpct(nrow(cf) / nrow(b)), ")\n")
cat("Incidencia acumulada:", fic(res$inc_mg[1], res$inc_mg[2], res$inc_mg[3], 1), "por 100 mil\n")

col_dup <- grep("DUPLIC", names(b), value = TRUE)[1]
res$duplicidade <- c(n = sum(b[[col_dup]] %in% "1"), prop = mean(b[[col_dup]] %in% "1"))
cat("Notificacoes marcadas como duplicidade (", col_dup, "):", res$duplicidade["n"], "\n")

sem_class <- b |> group_by(ano_epi) |> summarise(n = n(), sem_classif = mean(!CLASSI_FIN %in% c("1", "2")), .groups = "drop")
res$sem_classificacao <- sem_class
cat("Notificacoes sem classificacao final, por ano:\n"); print(as.data.frame(sem_class |> mutate(sem_classif = fpct(sem_classif))))

# ---- 2. Perfil dos confirmados ------------------------------------------------------
titulo("2. Perfil dos casos confirmados")
idade <- ifelse(substr(cf$NU_IDADE_N, 1, 1) == "4", as.numeric(substr(cf$NU_IDADE_N, 2, 4)), 0)
idade[is.na(cf$NU_IDADE_N)] <- NA
ocup  <- ifelse(is.na(cf$ID_OCUPA_N), "", as.character(cf$ID_OCUPA_N))
# Ocupacao valida: codigo de seis digitos da CBO, excluidos "000000" e os
# codigos nao ocupacionais (estudante, aposentado, dona de casa etc.).
ocup_valida <- nchar(ocup) == 6 & ocup != "000000" &
  !ocup %in% c("999991", "999992", "999993", "999994", "999995", "998999")
res$perfil <- list(
  masculino      = mean(cf$CS_SEXO[cf$CS_SEXO %in% c("M", "F")] == "M"),
  idade_mediana  = median(idade, na.rm = TRUE),
  idade_iiq      = quantile(idade, c(.25, .75), na.rm = TRUE),
  hospitalizados = mean(cf$ATE_HOSP[cf$ATE_HOSP %in% c("1", "2")] == "1"),
  obitos         = sum(cf$EVOLUCAO %in% "2"),
  letalidade     = sum(cf$EVOLUCAO %in% "2") / nrow(cf),
  laboratorial   = mean(cf$CRITERIO %in% "1"))
with(res$perfil, cat(sprintf("Masculino %s | idade mediana %s (IIQ %s a %s) | hospitalizados %s | obitos %d (letalidade %s) | clinico-laboratorial %s\n",
  fpct(masculino), idade_mediana, idade_iiq[1], idade_iiq[2], fpct(hospitalizados), obitos, fpct(letalidade), fpct(laboratorial))))

# Tabela de caracterizacao (material do repositorio): percentuais entre os
# registros com a variavel preenchida.
categoria <- function(nome, x, rotulos) {
  x <- as.character(x); ok <- x %in% names(rotulos)
  t <- table(factor(x[ok], levels = names(rotulos)))
  data.frame(variavel = nome, categoria = unname(rotulos), n = as.integer(t),
             percentual = round(100 * as.numeric(t) / sum(ok), 1), preenchidos = sum(ok))
}
faixa <- cut(idade, c(-1, 19, 39, 59, Inf), labels = c("0-19", "20-39", "40-59", "60+"))
grupo_ocup <- ifelse(ocup_valida, ifelse(substr(ocup, 1, 1) == "6", "agro", "outra"), NA)
EXPOSICOES <- c(ANT_CB_ROE = "contato com roedores", ANT_CB_LAM = "lama ou enchente", ANT_CB_LIX = "lixo ou entulho",
                ANT_CB_CAI = "caixa d'agua", ANT_CB_CRI = "criacao de animais", ANT_CB_PLA = "plantio ou colheita")
carac <- rbind(
  categoria("Sexo", cf$CS_SEXO, c(M = "Masculino", F = "Feminino")),
  categoria("Faixa etaria (anos)", faixa, setNames(levels(faixa), levels(faixa))),
  categoria("Raca/cor", cf$CS_RACA, c("1" = "Branca", "2" = "Preta", "3" = "Amarela", "4" = "Parda", "5" = "Indigena")),
  categoria("Hospitalizacao", cf$ATE_HOSP, c("1" = "Sim", "2" = "Nao")),
  categoria("Evolucao", cf$EVOLUCAO, c("1" = "Cura", "2" = "Obito pelo agravo", "3" = "Obito por outra causa")),
  categoria("Criterio de confirmacao", cf$CRITERIO, c("1" = "Clinico-laboratorial", "2" = "Clinico-epidemiologico")),
  categoria("Ocupacao (grande grupo da CBO)", grupo_ocup,
            c(agro = "Trabalhador agropecuario, florestal ou da pesca", outra = "Outras ocupacoes")),
  do.call(rbind, lapply(names(EXPOSICOES), function(v)
    categoria(paste("Exposicao:", EXPOSICOES[v]), cf[[v]], c("1" = "Sim", "2" = "Nao")))))
dir.create("Resultados/Tabelas", showWarnings = FALSE)
write.csv(carac, "Resultados/Tabelas/caracterizacao_casos_confirmados.csv", row.names = FALSE, fileEncoding = "UTF-8")
res$caracterizacao <- carac
cat("Ocupacao valida informada em", fpct(mean(ocup_valida)), "dos confirmados\n")

# ---- 3. Tendencia anual e sazonalidade -------------------------------------------------
titulo("3. Tendencia anual (Mann-Kendall) e sazonalidade")
pop_ano <- pop |> group_by(ano) |> summarise(p = sum(pop), .groups = "drop")
serie_anual <- function(x) x |> mutate(ano = year(as.Date(DT_SIN_PRI))) |> filter(ano %in% ANOS) |> count(ano) |>
  right_join(data.frame(ano = ANOS), by = "ano") |> mutate(n = coalesce(n, 0L)) |>
  left_join(pop_ano, by = "ano") |> mutate(inc = n / p * 1e5) |> arrange(ano)
s_conf <- serie_anual(cf); s_noti <- serie_anual(b)
res$serie_anual <- data.frame(ano = ANOS, conf = s_conf$n, inc_conf = s_conf$inc, noti = s_noti$n,
                              inc_noti = s_noti$inc, tx_conf = s_conf$n / s_noti$n)
res$mann_kendall <- rbind(inc_conf = kendall(ANOS, s_conf$inc), inc_noti = kendall(ANOS, s_noti$inc),
                          tx_conf = kendall(ANOS, s_conf$n / s_noti$n))
print(round(res$mann_kendall, 3))
res$jan_mar <- mean(month(as.Date(cf$DT_SIN_PRI)) %in% 1:3)
cat("Casos com inicio dos sintomas de janeiro a marco:", fpct(res$jan_mar), "\n")
d_ini <- as.Date(cf$DT_SIN_PRI)
res$fora_serie_mensal <- d_ini[d_ini < as.Date("2010-01-01") | d_ini > as.Date("2025-12-31")]
cat("Confirmados fora da serie mensal (Figura 1):", length(res$fora_serie_mensal),
    paste(format(res$fora_serie_mensal), collapse = ", "), "\n")

# ---- 4. Incidencia acumulada por mesorregiao ------------------------------------------
titulo("4. Incidencia acumulada por mesorregiao")
pm <- popm |> group_by(name_meso) |> summarise(pop = mean(pop), .groups = "drop")
meso <- b |> filter(!is.na(name_meso)) |> group_by(name_meso) |>
  summarise(noti = n(), conf = sum(confirmado %in% TRUE), .groups = "drop") |> left_join(pm, by = "name_meso")
meso <- bind_rows(meso, data.frame(name_meso = "Minas Gerais", noti = sum(meso$noti), conf = sum(meso$conf), pop = sum(meso$pop)))
ic_tab <- function(n, p) t(sapply(seq_along(n), function(i) inc_poisson(n[i], p[i])))
meso[c("inc_noti", "inc_noti_li", "inc_noti_ls")] <- ic_tab(meso$noti, meso$pop)
meso[c("inc_conf", "inc_conf_li", "inc_conf_ls")] <- ic_tab(meso$conf, meso$pop)
meso <- meso |> arrange(name_meso == "Minas Gerais", desc(inc_conf))
res$mesorregiao <- meso
regioes <- meso |> filter(name_meso != "Minas Gerais")
res$gradiente <- c(conf = max(regioes$inc_conf) / min(regioes$inc_conf), noti = max(regioes$inc_noti) / min(regioes$inc_noti))
print(as.data.frame(meso |> transmute(name_meso, noti, inc_noti = fmt(inc_noti, 1), conf, inc_conf = fmt(inc_conf, 1))))
cat("Gradiente maior/menor: confirmados", fmt(res$gradiente["conf"], 1), "| notificados", fmt(res$gradiente["noti"], 1), "\n")

# ---- 5. Municipio provavel de infeccao --------------------------------------------------
titulo("5. Municipio provavel de infeccao")
inf <- as.character(cf$COMUNINF); preench <- !is.na(inf) & inf != ""
res$comuninf <- c(preenchido = mean(preench), coincide = mean(inf[preench] == as.character(cf$ID_MN_RESI)[preench]))
cat("COMUNINF preenchido em", fpct(res$comuninf["preenchido"]), "| coincide com a residencia em", fpct(res$comuninf["coincide"]), "\n")

salvar_resultados(res, "descricao")
