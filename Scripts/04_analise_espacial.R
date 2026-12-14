# =============================================================================
# 04_analise_espacial.R
# Objetivo: descrever o padrao espacial da incidencia acumulada municipal
# (2010-2025) e estimar sua associacao com a precipitacao, ajustada pela
# temperatura e por covariaveis socioambientais.
#
#   1. Taxas bayesianas empiricas: suavizacao local (Marshall) para o mapa e
#      padronizacao global (Assuncao e Reis) para os testes de autocorrelacao,
#      o que reduz a instabilidade das taxas dos municipios pouco populosos
#   2. I de Moran global (univariado) e bivariado com as covariaveis (Tabela 2)
#   3. LISA univariado e bivariado (taxa x precipitacao media dos vizinhos),
#      999 permutacoes, com correcao de Benjamini-Hochberg (99.999 permutacoes)
#   4. Modelo principal: binomial negativa da contagem municipal de casos, com
#      log da populacao como termo de ajuste, quatro covariaveis padronizadas
#      (precipitacao, temperatura, IVS e densidade) e efeito aleatorio espacial
#      autorregressivo condicional intrinseco (ICAR) na vizinhanca rainha;
#      confirmados e notificados, sem e com a taxa de confirmacao (Tabela 2)
#   5. Sensibilidade: modelo de erro espacial da incidencia em escala log e na
#      escala original; IVS x indice censitario de vulnerabilidade (2010, 2022)
#
# Entradas: Bancos_rds/dados_espaciais_municipal.rds, ivs e indicadores
#           censitarios (Bancos_rds/indicadores_censo_2010_2022.rds)
# Saida   : Resultados/objetos/espacial.rds
# Tempo   : cerca de 5 minutos (LISA com 99.999 permutacoes e modelos ICAR).
# =============================================================================
source("Scripts/00_funcoes.R")
carregar(c("dplyr", "sf", "spdep", "spatialreg", "MASS", "mgcv"))

muni <- readRDS("Bancos_rds/dados_espaciais_municipal.rds")
viz <- pesos_rainha(muni); nb <- viz$nb; W <- viz$W
z <- function(x) as.numeric(scale(x))
res <- list(n_municipios = nrow(muni), vizinhos_medios = mean(card(nb)))

# ---- 1. Taxas bayesianas empiricas ---------------------------------------------------------
titulo("1. Taxas bayesianas empiricas")
for (y in c("conf", "noti")) {
  muni[[paste0("eb_local_", y)]] <- EBlocal(muni[[y]], muni$pop, nb, zero.policy = TRUE)$est * 1e5
  muni[[paste0("eb_pad_", y)]]   <- taxa_eb_padronizada(muni[[y]], muni$pop)
}
res$eb_local <- st_drop_geometry(muni)[, c("cod", "eb_local_conf", "eb_local_noti")]
res$resumo_taxas <- sapply(c("inc_conf", "eb_local_conf", "inc_noti", "eb_local_noti"),
                           function(v) quantile(muni[[v]], c(0, .5, .9, 1)))
print(round(res$resumo_taxas, 1))

# ---- 2. Moran global --------------------------------------------------------------------------
titulo("2. I de Moran global e bivariado")
res$moran <- t(sapply(c("conf", "noti"), function(y) {
  set.seed(SEMENTE); m <- EBImoran.mc(muni[[y]], muni$pop, W, nsim = N_PERM, zero.policy = TRUE)
  c(I = unname(m$statistic), p = m$p.value)
}))
print(round(res$moran, 3))

COVARIAVEIS <- c(precip = "Precipitação", temp = "Temperatura", rh = "Umidade relativa", rs = "Radiação solar",
                 u2 = "Velocidade do vento", eto = "Evapotranspiração", logdens = "Densidade demográfica (log)",
                 ivs = "Índice de Vulnerabilidade Social", esgoto = "Esgotamento sanitário adequado",
                 agua = "Abastecimento de água pela rede geral", lixo = "Coleta de lixo")
res$moran_bivariado <- do.call(rbind, lapply(names(COVARIAVEIS), function(v) {
  mn <- moran_bivariado(muni$eb_pad_noti, muni[[v]], W); mc <- moran_bivariado(muni$eb_pad_conf, muni[[v]], W)
  data.frame(variavel = COVARIAVEIS[[v]], I_noti = mn[["I"]], p_noti = mn[["p"]], I_conf = mc[["I"]], p_conf = mc[["p"]])
}))
print(res$moran_bivariado |> mutate(across(where(is.numeric), ~ round(.x, 3))))

# ---- 3. LISA ----------------------------------------------------------------------------------
titulo("3. LISA (taxa padronizada)")
resume_lisa <- function(l999, lBH) {
  cl <- classifica_lisa(l999$quad, l999$p); bh <- classifica_lisa(lBH$quad, p.adjust(lBH$p, "BH"))
  list(classe = cl, classe_bh = bh, contagem = table(cl), contagem_bh = table(bh),
       por_meso = table(muni$name_meso, cl)[, c("Alto-Alto", "Baixo-Baixo")])
}
res$lisa <- list()
for (y in c("conf", "noti")) {
  x <- muni[[paste0("eb_pad_", y)]]
  res$lisa[[y]] <- resume_lisa(lisa_univariado(x, W, N_PERM), lisa_univariado(x, W, N_PERM_BH))
}
res$lisa$bivariado <- resume_lisa(lisa_bivariado(muni$eb_pad_conf, muni$precip, W, N_PERM),
                                  lisa_bivariado(muni$eb_pad_conf, muni$precip, W, N_PERM_BH))
for (k in names(res$lisa)) {
  cat("\n", k, ": ", paste(names(res$lisa[[k]]$contagem), res$lisa[[k]]$contagem, collapse = "; "),
      "\n   apos Benjamini-Hochberg: ", paste(names(res$lisa[[k]]$contagem_bh), res$lisa[[k]]$contagem_bh, collapse = "; "), "\n", sep = "")
  print(res$lisa[[k]]$por_meso[rowSums(res$lisa[[k]]$por_meso) > 0, ])
}
res$lisa_municipios <- data.frame(cod = muni$cod, lisa_conf = res$lisa$conf$classe, lisa_noti = res$lisa$noti$classe,
                                  lisa_biv = res$lisa$bivariado$classe, lisa_biv_bh = res$lisa$bivariado$classe_bh)

# ---- 4. Modelo principal: binomial negativa com efeito espacial ICAR --------------------------
titulo("4. Binomial negativa com efeito espacial ICAR")
dm <- st_drop_geometry(muni) |>
  mutate(precip_z = z(precip), temp_z = z(temp), ivs_z = z(ivs), dens_z = z(logdens), tx_z = z(tx_conf_meso),
         id = factor(seq_len(n())))
nb_mrf <- nb; names(nb_mrf) <- levels(dm$id); class(nb_mrf) <- "nb"
COVS <- c("precip_z", "temp_z", "ivs_z", "dens_z")
# Campo ICAR por suavizador de Markov ('mrf' do mgcv) de posto reduzido
# (k = 120), estimado por maxima verossimilhanca restrita.
ajusta_icar <- function(y, covs) suppressWarnings(
  gam(reformulate(c(covs, "offset(log(pop))", "s(id, bs = 'mrf', xt = list(nb = nb_mrf), k = 120)"), response = y),
      family = mgcv::nb(), method = "REML", data = dm))
moran_res <- function(m) { set.seed(SEMENTE); r <- moran.mc(residuals(m, type = "pearson"), W, nsim = N_PERM, zero.policy = TRUE)
                           c(I = unname(r$statistic), p = r$p.value) }
res$icar <- list()
for (y in c("conf", "noti")) for (com_tx in c(FALSE, TRUE)) {
  covs <- c(COVS, if (com_tx) "tx_z")
  g <- ajusta_icar(y, covs); pt <- summary(g)$p.table
  nome <- paste0(y, if (com_tx) "_tx" else "")
  res$icar[[nome]] <- list(rt = t(sapply(covs, function(v) efeito(pt[v, 1], pt[v, 2], p = pt[v, 4]))),
                           moran_residuos = moran_res(g), theta = g$family$getTheta(TRUE))
  cat(sprintf("\n%s (Moran dos residuos = %s; p = %s)\n", nome, fmt(res$icar[[nome]]$moran_residuos["I"]),
              fp(res$icar[[nome]]$moran_residuos["p"])))
  for (v in covs) cat(sprintf("   %-9s RT %s\n", v, txt_efeito(res$icar[[nome]]$rt[v, ])))
}
m_bn <- suppressWarnings(glm.nb(reformulate(c(COVS, "offset(log(pop))"), response = "conf"), data = dm))
res$bn_sem_espacial <- list(rt = t(sapply(COVS, function(v) coef_efeito(m_bn, v))), moran_residuos = moran_res(m_bn))
cat("\nBinomial negativa sem efeito espacial (confirmados): Moran dos residuos =",
    fmt(res$bn_sem_espacial$moran_residuos["I"]), "\n")

# ---- 5. Sensibilidade --------------------------------------------------------------------------
titulo("5. Sensibilidade")
# (a) Modelo de erro espacial da incidencia confirmada, em escala log e original
dm$linc <- log(dm$inc_conf + 1)
sem_log <- errorsarlm(reformulate(COVS, "linc"), data = dm, listw = W, zero.policy = TRUE)
sem_bru <- errorsarlm(reformulate(COVS, "inc_conf"), data = dm, listw = W, zero.policy = TRUE)
coef_sem <- function(m) { s <- summary(m)$Coef; t(sapply(COVS, function(v) efeito(s[v, 1], s[v, 2], p = s[v, 4], exp = FALSE))) }
res$sem <- list(log = coef_sem(sem_log), bruta = coef_sem(sem_bru), lambda = c(log = sem_log$lambda, bruta = sem_bru$lambda))
cat("Erro espacial, precipitacao: log", txt_efeito(res$sem$log["precip_z", ]), "| escala original",
    txt_efeito(res$sem$bruta["precip_z", ]), "\n")

# (b) IVS x indice censitario de vulnerabilidade (media de agua, esgotamento,
# lixo e alfabetizacao padronizados, com sinal invertido), em 2010 e 2022.
censo <- readRDS("Bancos_rds/indicadores_censo_2010_2022.rds")
iv <- dm |> inner_join(censo, by = "cod") |>
  mutate(vul10 = -(z(agua10) + z(esgoto10) + z(lixo10) + z(alfab10)) / 4,
         vul22 = -(z(agua) + z(esgoto) + z(lixo) + z(alfab22)) / 4)
aic <- function(f) AIC(suppressWarnings(glm.nb(f, data = iv)))
a0 <- aic(conf ~ z(precip) + z(temp) + z(logdens) + offset(log(pop)))
res$indice_censitario <- c(
  spearman_10_22 = cor(iv$vul10, iv$vul22, method = "spearman"),
  dAIC_ivs   = aic(conf ~ z(precip) + z(temp) + z(ivs) + z(logdens) + offset(log(pop))) - a0,
  dAIC_vul10 = aic(conf ~ z(precip) + z(temp) + z(vul10) + z(logdens) + offset(log(pop))) - a0,
  dAIC_vul22 = aic(conf ~ z(precip) + z(temp) + z(vul22) + z(logdens) + offset(log(pop))) - a0)
print(round(res$indice_censitario, 2))

salvar_resultados(res, "espacial")
