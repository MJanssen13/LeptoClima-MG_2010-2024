# =============================================================================
# 05_averiguacao.R
# Objetivo: avaliar quanto do padrao da incidencia confirmada pode refletir a
# averiguacao dos casos (confirmacao), e nao o risco.
#
#   1. Taxa de confirmacao por mesorregiao: total (confirmados/notificados) e
#      pelo criterio clinico-laboratorial
#   2. Capacidade diagnostica x positividade: proporcao de notificacoes com
#      ELISA-IgM realizado e proporcao de reagentes entre as testadas, comparadas
#      a taxa de confirmacao (Spearman, 12 mesorregioes)
#   3. Decomposicao da variancia do log da incidencia confirmada entre as
#      mesorregioes: log(C/P) = log(C/N) + log(N/P), com intervalo bootstrap
#   4. Atenuacao da autocorrelacao espacial pelo ajuste pela taxa de confirmacao
#   5. Chuva e probabilidade de confirmacao: regressao logistica da proporcao de
#      notificacoes confirmadas por mesorregiao-semana
#
# Codigos do Sinan: LAB_ELIS_1 1 reagente, 2 nao reagente, 3 inconclusivo,
# 4 nao realizado; CRITERIO 1 clinico-laboratorial.
# Entradas: Bancos_rds/base_MG_2010_2025.rds, pop_mesorregiao_2010_2025.rds,
#           dados_espaciais_municipal.rds, dados_temporais.rds
# Saida   : Resultados/objetos/averiguacao.rds
# =============================================================================
source("Scripts/00_funcoes.R")
carregar(c("dplyr", "sf", "spdep", "MASS"))

b    <- readRDS("Bancos_rds/base_MG_2010_2025.rds") |> filter(!is.na(name_meso))
popm <- readRDS("Bancos_rds/pop_mesorregiao_2010_2025.rds") |> group_by(name_meso) |> summarise(pop = mean(pop), .groups = "drop")
res  <- list()

# ---- 1 e 2. Confirmacao, ELISA e positividade por mesorregiao ---------------------------------
titulo("1-2. Confirmacao e ELISA-IgM por mesorregiao")
meso <- b |> group_by(name_meso) |>
  summarise(N = n(), C = sum(confirmado %in% TRUE),
            L = sum(confirmado %in% TRUE & CRITERIO %in% "1"),
            testadas = sum(LAB_ELIS_1 %in% c("1", "2", "3")), reagentes = sum(LAB_ELIS_1 %in% "1"), .groups = "drop") |>
  left_join(popm, by = "name_meso") |>
  mutate(tx_conf = C / N, tx_lab = L / N, elisa = testadas / N, positividade = reagentes / testadas,
         inc_conf = C / pop * 1e5, inc_noti = N / pop * 1e5) |>
  arrange(elisa)
res$mesorregiao <- meso
res$elisa_mg <- c(realizado = sum(meso$testadas) / sum(meso$N), positividade = sum(meso$reagentes) / sum(meso$testadas))
spearman <- function(x, y) { s <- suppressWarnings(cor.test(x, y, method = "spearman")); c(rho = unname(s$estimate), p = s$p.value) }
res$spearman <- rbind(elisa_x_confirmacao = spearman(meso$elisa, meso$tx_conf),
                      positividade_x_confirmacao = spearman(meso$positividade, meso$tx_conf),
                      confirmacao_x_inc_notificada = spearman(meso$tx_conf, meso$inc_noti))
print(as.data.frame(meso |> transmute(name_meso, tx_conf = fpct(tx_conf), tx_lab = fpct(tx_lab),
                                      elisa = fpct(elisa), positividade = fpct(positividade))))
print(round(res$spearman, 3))

# ---- 3. Decomposicao da variancia ---------------------------------------------------------------
# Var(X + Y) = [Var(X) + Cov(X, Y)] + [Var(Y) + Cov(X, Y)], com X = log(C/N)
# (taxa de confirmacao) e Y = log(N/P) (incidencia notificada).
titulo("3. Decomposicao da variancia do log da incidencia confirmada")
parcela <- function(x, y) (var(x) + cov(x, y)) / var(x + y)
X <- log(meso$tx_conf); Y <- log(meso$inc_noti)
set.seed(SEMENTE)
boot <- replicate(10000, { i <- sample(nrow(meso), replace = TRUE); parcela(X[i], Y[i]) })
res$decomposicao <- c(parcela_confirmacao = parcela(X, Y), parcela_notificada = parcela(Y, X),
                      boot_li = unname(quantile(boot, .025, na.rm = TRUE)), boot_ls = unname(quantile(boot, .975, na.rm = TRUE)))
print(round(res$decomposicao, 3))

# ---- 4. Autocorrelacao espacial antes e depois do ajuste pela taxa de confirmacao ------------------
# Moran dos residuos de Pearson de modelos binomiais negativos so com o
# intercepto e com a taxa de confirmacao da mesorregiao.
titulo("4. Autocorrelacao espacial e taxa de confirmacao")
muni <- readRDS("Bancos_rds/dados_espaciais_municipal.rds")
W <- pesos_rainha(muni)$W; dm <- st_drop_geometry(muni)
moran_res <- function(m) { set.seed(SEMENTE); unname(moran.mc(residuals(m, type = "pearson"), W, nsim = N_PERM, zero.policy = TRUE)$statistic) }
res$moran_ajuste_confirmacao <- t(sapply(c("conf", "noti"), function(y) {
  m0 <- suppressWarnings(glm.nb(reformulate("offset(log(pop))", y), data = dm))
  m1 <- suppressWarnings(glm.nb(reformulate(c("scale(tx_conf_meso)", "offset(log(pop))"), y), data = dm))
  c(sem_ajuste = moran_res(m0), com_taxa = moran_res(m1))
}))
print(round(res$moran_ajuste_confirmacao, 3))

# ---- 5. Chuva e probabilidade de confirmacao ---------------------------------------------------
titulo("5. Regressao logistica: confirmacao ~ precipitacao")
d <- readRDS("Bancos_rds/dados_temporais.rds") |> filter(is.finite(pr_l2), is.finite(t_l2), pop > 0) |>
  mutate(pr_z = as.numeric(scale(pr_l2)), t_z = as.numeric(scale(t_l2)), meso = factor(name_meso), yr = ano - 2017)
m_log <- glm(cbind(conf, noti - conf) ~ pr_z + t_z + meso + yr, family = binomial, data = d)
res$rc_confirmacao <- coef_efeito(m_log, "pr_z")
cat("Razao de chances de confirmacao por DP de precipitacao:", txt_efeito(res$rc_confirmacao), "\n")

salvar_resultados(res, "averiguacao")
