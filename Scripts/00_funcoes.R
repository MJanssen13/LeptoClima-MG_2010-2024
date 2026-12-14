# =============================================================================
# 00_funcoes.R
# Pacotes, constantes e funcoes comuns aos scripts 01 a 08.
# Cada script carrega este arquivo com source("Scripts/00_funcoes.R") e deve
# ser executado a partir da raiz do projeto.
# =============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"), width = 160)

PACOTES <- c("dplyr", "tidyr", "lubridate", "readxl", "jsonlite", "sf", "geobr",
             "spdep", "spatialreg", "MASS", "mgcv", "splines", "sandwich", "geepack",
             "ggplot2", "ggspatial", "cowplot", "svglite", "ragg", "terra", "exactextractr")
carregar <- function(pacotes) {
  for (p in pacotes) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  # MASS e carregado antes do dplyr para que dplyr::select prevaleca
  pacotes <- c(intersect("MASS", pacotes), setdiff(pacotes, "MASS"))
  suppressPackageStartupMessages(for (p in pacotes) library(p, character.only = TRUE))
  invisible(TRUE)
}

ANOS      <- 2010:2025
SEMENTE   <- 1
N_PERM    <- 999       # permutacoes dos testes de Moran e dos mapas LISA
N_PERM_BH <- 99999     # permutacoes para a correcao de Benjamini-Hochberg
PASTA_OBJ <- "Resultados/objetos"
dir.create(PASTA_OBJ, showWarnings = FALSE, recursive = TRUE)

# ---- Formatacao no padrao do texto (virgula decimal, ponto de milhar) -------
fmt  <- function(x, d = 2) formatC(unname(x), format = "f", digits = d, decimal.mark = ",", big.mark = ".")
fmti <- function(x) formatC(as.integer(round(unname(x))), format = "d", big.mark = ".", decimal.mark = ",")
fpct <- function(x, d = 1) paste0(fmt(100 * x, d), "%")
fp   <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "< 0,001", fmt(p, 3)))
menos <- function(s) gsub("-", "−", s, fixed = TRUE)
fic  <- function(est, lo, hi, d = 2) menos(sprintf("%s (IC95%%: %s a %s)", fmt(est, d), fmt(lo, d), fmt(hi, d)))

# Estimativa, IC95% de Wald e valor-p a partir de coeficiente e erro-padrao;
# exp = TRUE devolve a razao de taxas (ou de chances).
efeito <- function(b, se, p = 2 * pnorm(-abs(b / se)), exp = TRUE) {
  f <- if (exp) base::exp else identity
  c(est = f(b), lo = f(b - 1.96 * se), hi = f(b + 1.96 * se), p = p)
}
coef_efeito <- function(modelo, termo, exp = TRUE, vcov_mat = NULL) {
  b  <- coef(modelo)[termo]
  se <- if (is.null(vcov_mat)) sqrt(diag(vcov(modelo)))[termo] else sqrt(diag(vcov_mat))[termo]
  efeito(unname(b), unname(se), exp = exp)
}
txt_efeito <- function(e, d = 2) paste0(fic(e["est"], e["lo"], e["hi"], d), "; p = ", fp(e["p"]))

# ---- Registro dos resultados de cada script --------------------------------
# Cada script acumula seus resultados numa lista e a grava em
# Resultados/objetos/<nome>.rds; o script 08 reune os numeros citados no texto.
salvar_resultados <- function(res, nome) {
  saveRDS(res, file.path(PASTA_OBJ, paste0(nome, ".rds")))
  cat("\nResultados gravados em", file.path(PASTA_OBJ, paste0(nome, ".rds")), "\n")
}
titulo <- function(...) cat("\n", strrep("=", 70), "\n ", ..., "\n", strrep("=", 70), "\n", sep = "")

# ---- Correlacao de Kendall --------------------------------------------------
kendall <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) return(c(tau = NA, p = NA))
  r <- suppressWarnings(cor.test(x[ok], y[ok], method = "kendall"))
  c(tau = unname(r$estimate), p = r$p.value)
}
soma_movel <- function(x, k = 4) as.numeric(stats::filter(x, rep(1, k), sides = 1))

# ---- Vizinhanca espacial ----------------------------------------------------
# Contiguidade do tipo rainha, pesos padronizados por linha.
pesos_rainha <- function(geo) {
  sf::sf_use_s2(FALSE)
  nb <- spdep::poly2nb(geo, queen = TRUE)
  list(nb = nb, W = spdep::nb2listw(nb, style = "W", zero.policy = TRUE))
}

# Taxa padronizada pelo estimador bayesiano empirico global (Assuncao e Reis,
# 1999): (p_i - b) / sqrt(a + b / n_i), em que b e a taxa global e a, a
# variancia entre municipios. Base dos testes de Moran e do LISA.
taxa_eb_padronizada <- function(casos, pop) {
  p <- casos / pop; b <- sum(casos) / sum(pop)
  s2 <- sum(pop * (p - b)^2) / sum(pop)
  a <- s2 - b / mean(pop)
  v <- a + b / pop; v[v <= 0] <- (b / pop)[v <= 0]
  (p - b) / sqrt(v)
}

# I de Moran bivariado: x no municipio e media de y nos vizinhos, inferencia
# por permutacao de y.
moran_bivariado <- function(x, y, W, nsim = N_PERM) {
  zx <- as.numeric(scale(x)); zy <- as.numeric(scale(y))
  I_xy <- function(z) sum(zx * spdep::lag.listw(W, z, zero.policy = TRUE)) / sum(zx^2)
  I <- I_xy(zy)
  set.seed(SEMENTE); perm <- replicate(nsim, I_xy(sample(zy)))
  c(I = I, p = (sum(abs(perm) >= abs(I)) + 1) / (nsim + 1))
}

# LISA: quadrante pelo sinal do valor padronizado e da defasagem espacial;
# significancia por permutacao (bilateral).
NIVEIS_LISA <- c("Alto-Alto", "Baixo-Baixo", "Alto-Baixo", "Baixo-Alto", "Não significativo")
quadrante <- function(z, lag_z) ifelse(z > 0 & lag_z > 0, "Alto-Alto", ifelse(z < 0 & lag_z < 0, "Baixo-Baixo",
                                ifelse(z > 0 & lag_z < 0, "Alto-Baixo", "Baixo-Alto")))
classifica_lisa <- function(q, p, alfa = 0.05) factor(ifelse(p < alfa, q, "Não significativo"), levels = NIVEIS_LISA)

lisa_univariado <- function(x, W, nsim) {
  set.seed(SEMENTE)
  l <- spdep::localmoran_perm(x, W, nsim = nsim, zero.policy = TRUE, iseed = SEMENTE)
  z <- as.numeric(scale(x))
  list(quad = quadrante(z, spdep::lag.listw(W, z, zero.policy = TRUE)), p = unname(l[, "Pr(z != E(Ii)) Sim"]))
}
lisa_bivariado <- function(x, y, W, nsim) {
  zx <- as.numeric(scale(x)); zy <- as.numeric(scale(y))
  lag_y <- spdep::lag.listw(W, zy, zero.policy = TRUE); Ii <- zx * lag_y
  cont <- integer(length(zx)); set.seed(SEMENTE)
  for (s in seq_len(nsim)) cont <- cont + (abs(zx * spdep::lag.listw(W, sample(zy), zero.policy = TRUE)) >= abs(Ii))
  list(quad = quadrante(zx, lag_y), p = (cont + 1) / (nsim + 1))
}
