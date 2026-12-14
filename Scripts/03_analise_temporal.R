# =============================================================================
# 03_analise_temporal.R
# Objetivo: estimar a associacao temporal da precipitacao com a incidencia
# semanal de leptospirose nas 12 mesorregioes de Minas Gerais, 2010-2025.
#
#   1. Correlacao de Kendall (descritiva): semanal, com defasagem de 2 semanas,
#      e soma movel de 4 semanas, por mesorregiao e no estado (Tabela 1)
#   2. Modelo principal: binomial negativa da contagem semanal de casos
#      (confirmados e notificados) com precipitacao e temperatura defasadas em
#      2 semanas e padronizadas, efeitos fixos de mesorregiao, tendencia anual e
#      log da populacao como termo de ajuste (Tabela 2)
#   3. Diagnosticos: razao de verossimilhancas contra o Poisson, autocorrelacao
#      dos residuos, ajuste pela sazonalidade (mes), erros-padrao robustos por
#      mesorregiao e equacoes de estimacao generalizadas com estrutura AR(1)
#   4. Forma da associacao: curva de defasagens de 0 a 6 semanas e termo nao
#      linear (spline natural e indicador de chuva acima do percentil 90)
#   5. Sensibilidade: reagrupamento em macrorregioes de saude
#
# Entradas: Bancos_rds/dados_temporais.rds e, para o item 5, base_MG_2010_2025,
#           clima_semanal_municipal, pop_municipal_2010_2025 e
#           lookup_macrorregiao_saude
# Saida   : Resultados/objetos/temporal.rds
# =============================================================================
source("Scripts/00_funcoes.R")
carregar(c("dplyr", "lubridate", "MASS", "splines", "sandwich", "geepack"))

painel <- readRDS("Bancos_rds/dados_temporais.rds")
res <- list()

# Amostra do modelo: semanas com precipitacao e temperatura defasadas
# disponiveis (as duas primeiras semanas de cada mesorregiao ficam de fora).
d <- painel |> filter(is.finite(pr_l2), is.finite(t_l2), pop > 0) |>
  mutate(pr_z = as.numeric(scale(pr_l2)), t_z = as.numeric(scale(t_l2)),
         meso = factor(name_meso), yr = ano - 2017, mes = factor(month(sem_ini))) |>
  arrange(meso, sem_ini)
res$n_semanas_modelo <- nrow(d)
res$dp <- c(precip_mm = sd(d$pr_l2), temp_C = sd(d$t_l2))
cat("Mesorregiao-semanas no modelo:", nrow(d), "| 1 DP = ", fmt(res$dp[1], 1), "mm e", fmt(res$dp[2], 1), "graus C\n")

# ---- 1. Kendall ----------------------------------------------------------------------
titulo("1. Correlacao de Kendall (incidencia x precipitacao defasada)")
k_meso <- painel |> group_by(name_meso) |>
  summarise(tau_sem = kendall(inc_conf, pr_l2)["tau"], p_sem = kendall(inc_conf, pr_l2)["p"],
            tau_4s = kendall(r_inc_conf, r_pr_l2)["tau"], p_4s = kendall(r_inc_conf, r_pr_l2)["p"], .groups = "drop")
estado <- painel |> group_by(sem_ini) |>
  summarise(pr = weighted.mean(pr, pop), conf = sum(conf), pop = sum(pop), .groups = "drop") |> arrange(sem_ini) |>
  mutate(inc = conf / pop * 1e5, pr_l2 = lag(pr, 2), inc4 = soma_movel(inc), pr4_l2 = lag(soma_movel(pr), 2))
k_est <- data.frame(name_meso = "Minas Gerais",
                    tau_sem = kendall(estado$inc, estado$pr_l2)["tau"], p_sem = kendall(estado$inc, estado$pr_l2)["p"],
                    tau_4s = kendall(estado$inc4, estado$pr4_l2)["tau"], p_4s = kendall(estado$inc4, estado$pr4_l2)["p"])
res$kendall <- bind_rows(k_meso, k_est)
print(as.data.frame(res$kendall |> mutate(across(where(is.numeric), ~ round(.x, 3)))))

# ---- 2. Modelo principal ------------------------------------------------------------
titulo("2. Binomial negativa: RTI por desvio-padrao (defasagem de 2 semanas)")
ajusta_bn <- function(y, dados = d, extra = NULL, expo = c("pr_z", "t_z"))
  suppressWarnings(glm.nb(reformulate(c(expo, "meso", "yr", extra, "offset(log(pop))"), response = y), data = dados))
m_conf <- ajusta_bn("conf"); m_noti <- ajusta_bn("noti")
res$rti <- list(conf = rbind(precip = coef_efeito(m_conf, "pr_z"), temp = coef_efeito(m_conf, "t_z")),
                noti = rbind(precip = coef_efeito(m_noti, "pr_z"), temp = coef_efeito(m_noti, "t_z")))
for (y in names(res$rti)) for (v in rownames(res$rti[[y]])) cat(sprintf("  %-4s %-6s %s\n", y, v, txt_efeito(res$rti[[y]][v, ])))

# ---- 3. Diagnosticos e robustez ---------------------------------------------------------
titulo("3. Diagnosticos")
m_pois <- glm(conf ~ pr_z + t_z + meso + yr + offset(log(pop)), family = poisson, data = d)
rv <- 2 * (as.numeric(logLik(m_conf)) - as.numeric(logLik(m_pois)))
res$theta <- m_conf$theta
res$rv_poisson <- c(estatistica = rv, p = pchisq(rv, 1, lower.tail = FALSE))
cat("theta =", fmt(m_conf$theta), "| razao de verossimilhancas BN x Poisson =", fmt(rv, 1), "\n")

# Autocorrelacao de primeira ordem dos residuos de Pearson dentro de cada mesorregiao
autocor1 <- function(m) {
  x <- data.frame(meso = d$meso, r = residuals(m, type = "pearson")) |> group_by(meso) |>
    mutate(r1 = lag(r)) |> ungroup() |> filter(!is.na(r1))
  cor(x$r, x$r1)
}
m_saz <- ajusta_bn("conf", extra = "mes")
res$sazonal <- coef_efeito(m_saz, "pr_z")
res$autocor <- c(sem_sazonal = autocor1(m_conf), com_sazonal = autocor1(m_saz))
cat("RTI precipitacao com ajuste pelo mes:", txt_efeito(res$sazonal), "\n")
cat("Autocorrelacao lag 1 dos residuos:", fmt(res$autocor[1]), "->", fmt(res$autocor[2]), "\n")

res$robusto_meso <- coef_efeito(m_conf, "pr_z", vcov_mat = vcovCL(m_conf, cluster = d$meso, type = "HC0"))
d$onda <- ave(seq_len(nrow(d)), d$meso, FUN = seq_along)
gee <- geeglm(conf ~ pr_z + t_z + meso + yr, family = poisson("log"), offset = log(pop),
              id = meso, waves = onda, corstr = "ar1", data = d)
sg <- summary(gee)$coefficients
res$gee_ar1 <- efeito(sg["pr_z", "Estimate"], sg["pr_z", "Std.err"])
res$gee_alfa <- summary(gee)$corr["alpha", "Estimate"]
cat("EP robusto por mesorregiao:", txt_efeito(res$robusto_meso), "\nGEE AR(1):", txt_efeito(res$gee_ar1),
    "| alfa =", fmt(res$gee_alfa), "\n")

# ---- 4. Forma da associacao --------------------------------------------------------------
titulo("4. Curva de defasagens e nao linearidade")
# Um modelo por defasagem k (precipitacao e temperatura na semana w-k), cada
# um na sua amostra completa; k = 2 reproduz o modelo principal.
curva <- do.call(rbind, lapply(0:6, function(k) {
  dk <- painel |> filter(is.finite(.data[[paste0("pr_lag", k)]]), is.finite(.data[[paste0("t_lag", k)]]), pop > 0) |>
    mutate(pr_z = as.numeric(scale(.data[[paste0("pr_lag", k)]])), t_z = as.numeric(scale(.data[[paste0("t_lag", k)]])),
           meso = factor(name_meso), yr = ano - 2017)
  do.call(rbind, lapply(c("conf", "noti"), function(y)
    data.frame(defasagem = k, desfecho = y, t(coef_efeito(ajusta_bn(y, dk), "pr_z")))))
}))
res$curva_defasagem <- curva
print(curva |> mutate(across(c(est, lo, hi), ~ round(.x, 3)), p = signif(p, 2)))

# Nao linearidade: spline natural com 3 graus de liberdade para a precipitacao
# (teste da razao de verossimilhancas contra o termo linear) e indicador de
# semana com chuva acima do percentil 90 da propria mesorregiao.
m_ns <- suppressWarnings(glm.nb(conf ~ ns(pr_l2, df = 3) + t_z + meso + yr + offset(log(pop)), data = d))
rv_ns <- 2 * (as.numeric(logLik(m_ns)) - as.numeric(logLik(m_conf)))
res$nao_linear <- c(rv = rv_ns, gl = 2, p = pchisq(rv_ns, 2, lower.tail = FALSE))
q <- quantile(d$pr_l2, c(.5, .75, .9, .99))
nd <- data.frame(pr_l2 = q, t_z = 0, meso = d$meso[1], yr = 0, pop = 1e5)
eta <- predict(m_ns, newdata = nd, type = "link")
res$spline_rti <- data.frame(percentil = names(q), precip_mm = unname(q), rti_vs_mediana = exp(eta - eta[1]))
d <- d |> group_by(meso) |> mutate(chuva_p90 = as.integer(pr_l2 > quantile(pr_l2, .9))) |> ungroup()
res$chuva_p90 <- rbind(conf = coef_efeito(ajusta_bn("conf", expo = c("chuva_p90", "t_z")), "chuva_p90"),
                       noti = coef_efeito(ajusta_bn("noti", expo = c("chuva_p90", "t_z")), "chuva_p90"))
cat("Spline x linear: RV =", fmt(rv_ns, 1), "(2 gl), p =", fp(res$nao_linear["p"]), "\n")
print(res$spline_rti |> mutate(across(where(is.numeric), ~ round(.x, 2))))
cat("Semana com chuva acima do p90 da mesorregiao: confirmados", txt_efeito(res$chuva_p90["conf", ]),
    "| notificados", txt_efeito(res$chuva_p90["noti", ]), "\n")

# ---- 5. Sensibilidade: macrorregioes de saude ----------------------------------------------
titulo("5. Macrorregioes de saude")
macro <- readRDS("Bancos_rds/lookup_macrorregiao_saude.rds")
pop_m <- readRDS("Bancos_rds/pop_municipal_2010_2025.rds")
casos_mac <- readRDS("Bancos_rds/base_MG_2010_2025.rds") |> filter(confirmado %in% TRUE) |>
  count(cod6, sem_ini, name = "conf") |> inner_join(macro[c("cod6", "macro")], by = "cod6") |>
  group_by(macro, sem_ini) |> summarise(conf = sum(conf), .groups = "drop")
clima_mac <- readRDS("Bancos_rds/clima_semanal_municipal.rds") |> inner_join(macro[c("cod", "macro")], by = "cod") |>
  inner_join(pop_m, by = c("cod", "ano")) |> group_by(macro, sem_ini) |>
  summarise(pr = weighted.mean(pr, pop), tmean = weighted.mean(tmean, pop), .groups = "drop")
pop_mac <- pop_m |> inner_join(macro[c("cod", "macro")], by = "cod") |> group_by(macro, ano) |>
  summarise(pop = sum(pop), .groups = "drop")
pm <- clima_mac |> mutate(ano = year(sem_ini)) |> left_join(pop_mac, by = c("macro", "ano")) |>
  left_join(casos_mac, by = c("macro", "sem_ini")) |> mutate(conf = coalesce(conf, 0L)) |> filter(!is.na(pop)) |>
  arrange(macro, sem_ini) |> group_by(macro) |> mutate(pr_l2 = lag(pr, 2), t_l2 = lag(tmean, 2)) |> ungroup()
res$macro_incidencia <- pm |> group_by(macro) |> summarise(casos = sum(conf), pop = mean(pop), .groups = "drop") |>
  mutate(inc = casos / pop * 1e5) |> arrange(inc)
dm <- pm |> filter(is.finite(pr_l2), is.finite(t_l2)) |>
  mutate(pr_z = as.numeric(scale(pr_l2)), t_z = as.numeric(scale(t_l2)), meso = factor(macro), yr = ano - 2017)
res$macro_rti <- coef_efeito(ajusta_bn("conf", dm), "pr_z")
cat("Incidencia acumulada:", fmt(min(res$macro_incidencia$inc), 1), "a", fmt(max(res$macro_incidencia$inc), 1),
    "| RTI precipitacao:", txt_efeito(res$macro_rti), "\n")

salvar_resultados(res, "temporal")
