# =============================================================================
# 06_alerta_preditivo.R
# Objetivo (exploratorio): avaliar, fora da amostra, se um gatilho baseado na
# chuva antecipa as semanas de surto de leptospirose por mesorregiao.
#
#   Gatilho : chuva acumulada em 4 semanas acima do percentil 80 (ou 90) da
#             propria mesorregiao, estimado so no periodo de treino.
#   Surto   : semana com casos confirmados acima do percentil 80 da mesorregiao
#             no treino, com no minimo dois casos.
#   Regra   : o gatilho da semana w-2 preve surto na semana w; defasagens de 0 a
#             4 semanas sao examinadas como sensibilidade.
#   Particao: treino 2010-2019; teste 2020-2025.
#   Medidas : sensibilidade, especificidade, valor preditivo positivo (VPP),
#             proporcao de falsos alarmes e escore de habilidade de Heidke.
#
# Entrada: Bancos_rds/dados_temporais.rds
# Saidas : Resultados/objetos/alerta.rds; Resultados/Figuras/alerta_validacao.{png,svg}
# =============================================================================
source("Scripts/00_funcoes.R")
carregar(c("dplyr", "tidyr", "ggplot2"))

ULTIMO_TREINO <- 2019
d <- readRDS("Bancos_rds/dados_temporais.rds") |> arrange(name_meso, sem_ini) |>
  group_by(name_meso) |> mutate(pr4 = soma_movel(pr)) |> ungroup()

avalia <- function(q_chuva, defasagem, q_surto = 0.80) {
  teste <- d |> group_by(name_meso) |> group_modify(function(x, ...) {
    treino <- x |> filter(ano <= ULTIMO_TREINO)
    lim_chuva <- quantile(treino$pr4, q_chuva, na.rm = TRUE)
    lim_surto <- max(quantile(treino$conf, q_surto, na.rm = TRUE), 1)
    x |> mutate(alarme = lag(pr4 > lim_chuva, defasagem), surto = conf > lim_surto) |>
      filter(ano > ULTIMO_TREINO, !is.na(alarme))
  }) |> ungroup()
  VP <- sum(teste$alarme & teste$surto); FP <- sum(teste$alarme & !teste$surto)
  FN <- sum(!teste$alarme & teste$surto); VN <- sum(!teste$alarme & !teste$surto); N <- VP + FP + FN + VN
  esperado <- ((VP + FP) * (VP + FN) + (VN + FN) * (VN + FP)) / N^2
  c(semanas = N, surtos = VP + FN, alarmes = VP + FP, sens = VP / (VP + FN), espec = VN / (VN + FP),
    vpp = VP / (VP + FP), falso_alarme = FP / (VP + FP), heidke = ((VP + VN) / N - esperado) / (1 - esperado))
}

res <- list(p80 = avalia(0.80, 2), p90 = avalia(0.90, 2),
            defasagens = t(sapply(0:4, function(k) c(defasagem = k, avalia(0.80, k)))))
titulo("Validacao do alerta (teste 2020-2025)")
print(round(rbind(p80 = res$p80, p90 = res$p90), 3))
print(round(res$defasagens, 3))

# Figura do repositorio: desempenho por defasagem do gatilho (percentil 80).
fig <- as.data.frame(res$defasagens) |> select(defasagem, sens, falso_alarme, heidke) |>
  pivot_longer(-defasagem, names_to = "medida", values_to = "valor") |>
  mutate(medida = factor(medida, c("sens", "falso_alarme", "heidke"),
                         c("Sensibilidade", "Proporção de falsos alarmes", "Escore de Heidke")))
g <- ggplot(fig, aes(defasagem, valor, linetype = medida, shape = medida)) +
  geom_line(linewidth = 0.5) + geom_point(size = 2) +
  scale_y_continuous(limits = c(0, 1), labels = scales::label_number(decimal.mark = ",")) +
  labs(x = "Defasagem do gatilho (semanas epidemiológicas)", y = "Valor", linetype = NULL, shape = NULL) +
  theme_classic(base_size = 10) + theme(legend.position = "top")
ggsave("Resultados/Figuras/alerta_validacao.png", g, width = 15, height = 9, units = "cm", dpi = 300)
ggsave("Resultados/Figuras/alerta_validacao.svg", g, width = 15, height = 9, units = "cm", device = svglite::svglite)

salvar_resultados(res, "alerta")
