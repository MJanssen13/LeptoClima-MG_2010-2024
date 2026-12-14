# =============================================================================
# 07_figuras_tabelas.R
# Objetivo: produzir as Figuras 1 a 3 e as Tabelas 1 e 2 do manuscrito a partir
# dos resultados dos scripts 02 a 04.
#
#   Figura 1: incidencia mensal (casos confirmados) e precipitacao mensal, MG
#   Figura 2: taxa bayesiana empirica local por municipio (casos confirmados)
#   Figura 3: LISA bivariado entre a taxa padronizada (casos confirmados) e a
#             precipitacao media anual dos municipios vizinhos
#   Tabela 1: casos, incidencia acumulada (IC95%) e Kendall por mesorregiao
#   Tabela 2: RTI temporal, I de Moran bivariado e razao de taxas do modelo
#             espacial, para notificados e confirmados
#
# Formato das figuras: tons de cinza, Times New Roman corpo 9, largura de 15 cm;
# gravadas em PDF, SVG (editavel) e JPEG de 300 dpi.
# Entradas: Bancos_rds/ (clima diario, populacao, casos, base municipal, malha
#           das UF) e Resultados/objetos/{descricao,temporal,espacial}.rds
# Saidas  : Resultados/Figuras/CSC/figura{1,2,3}_*.{pdf,svg,jpg};
#           Resultados/Tabelas/tabela{1,2}.csv
# =============================================================================
source("Scripts/00_funcoes.R")
carregar(c("dplyr", "lubridate", "ggplot2", "sf", "ggspatial", "cowplot"))
desc <- readRDS(file.path(PASTA_OBJ, "descricao.rds"))
temp <- readRDS(file.path(PASTA_OBJ, "temporal.rds"))
esp  <- readRDS(file.path(PASTA_OBJ, "espacial.rds"))

FONTE <- "Times New Roman"; CORPO <- 9; CM <- 1 / 2.54
dir.create("Resultados/Figuras/CSC", showWarnings = FALSE, recursive = TRUE)
salva <- function(g, nome, alt_cm, larg_cm = 15) {
  base <- file.path("Resultados/Figuras/CSC", nome)
  ggsave(paste0(base, ".pdf"), g, width = larg_cm * CM, height = alt_cm * CM, device = cairo_pdf, bg = "white")
  ggsave(paste0(base, ".svg"), g, width = larg_cm * CM, height = alt_cm * CM, device = svglite::svglite, bg = "white")
  ggsave(paste0(base, ".jpg"), g, width = larg_cm * CM, height = alt_cm * CM, dpi = 300,
         device = ragg::agg_jpeg, quality = 95, bg = "white")
  cat("Figura gravada:", base, "\n")
}
tema_txt <- theme(text = element_text(family = FONTE, size = CORPO, colour = "black"),
                  axis.text = element_text(family = FONTE, size = CORPO, colour = "black"),
                  legend.text = element_text(family = FONTE, size = CORPO),
                  legend.title = element_text(family = FONTE, size = CORPO))

# ---- Figura 1 -------------------------------------------------------------------------------
clima <- readRDS("Dados_brutos/dados_clima/mg_clima_diario_2010_2025_FINAL.rds")
pop   <- readRDS("Bancos_rds/pop_municipal_2010_2025.rds")
casos <- readRDS("Bancos_rds/base_MG_2010_2025.rds")
clima$ano <- year(clima$date); clima$ym <- floor_date(clima$date, "month")
precip_mes <- clima |> group_by(cod, ym, ano) |> summarise(pr = sum(pr), .groups = "drop") |>
  left_join(pop, by = c("cod", "ano")) |> group_by(ym) |> summarise(precip = weighted.mean(pr, pop), .groups = "drop")
pop_ano <- pop |> group_by(ano) |> summarise(p = sum(pop), .groups = "drop")
inc_mes <- casos |> mutate(ym = floor_date(as.Date(DT_SIN_PRI), "month"), ano = year(ym)) |>
  filter(confirmado %in% TRUE, ano %in% ANOS) |> count(ym, ano) |>
  left_join(pop_ano, by = "ano") |> mutate(incidencia = n / p * 1e5)
cat("Figura 1: casos na serie mensal =", sum(inc_mes$n), "\n")
f1 <- full_join(precip_mes, select(inc_mes, ym, incidencia), by = "ym") |> arrange(ym) |>
  mutate(incidencia = coalesce(incidencia, 0))
esc <- max(f1$precip, na.rm = TRUE) / max(f1$incidencia, na.rm = TRUE)
g1 <- ggplot(f1, aes(ym)) +
  geom_col(aes(y = precip, fill = "Precipitação"), width = 25) +
  geom_line(aes(y = incidencia * esc, colour = "Incidência (casos confirmados)"), linewidth = 0.45) +
  scale_fill_manual(values = c("Precipitação" = "grey72"), name = NULL) +
  scale_colour_manual(values = c("Incidência (casos confirmados)" = "black"), name = NULL) +
  scale_y_continuous(name = "Precipitação (mm/mês)", labels = scales::label_number(decimal.mark = ","),
                     expand = expansion(mult = c(0, 0.04)),
                     sec.axis = sec_axis(~ . / esc, name = "Incidência (casos/100 mil hab.)",
                                         labels = scales::label_number(accuracy = 0.1, decimal.mark = ","))) +
  scale_x_date(breaks = seq(as.Date("2010-01-01"), as.Date("2024-01-01"), by = "2 years"),
               date_labels = "%Y", expand = expansion(mult = 0.01)) +
  labs(x = "Ano") + theme_classic(base_size = CORPO, base_family = FONTE) + tema_txt +
  theme(legend.position = "top", legend.justification = "left", legend.box.spacing = unit(1, "pt"),
        legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(0.3, "cm"),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3))
salva(g1, "figura1_serie_temporal", alt_cm = 8)

# ---- Elementos comuns dos mapas ----------------------------------------------------------------
muni  <- readRDS("Bancos_rds/dados_espaciais_municipal.rds") |>
  left_join(esp$eb_local, by = "cod") |> left_join(esp$lisa_municipios, by = "cod")
sf_use_s2(FALSE)
uf_br <- readRDS("Bancos_rds/uf_brasil.rds") |> st_transform(st_crs(muni))
mg_uf <- uf_br[uf_br$abbrev_state == "MG", ]
# Limites das mesorregioes: uniao dos municipios com dilatacao e contracao de
# 0,002 grau, que elimina residuos das divisas municipais da malha simplificada.
lim_meso <- suppressWarnings(muni |> group_by(name_meso) |>
              summarise(geometry = st_union(st_buffer(geometry, 0.002)), .groups = "drop") |>
              st_buffer(-0.002)) |> st_make_valid()
camada_meso <- geom_sf(data = lim_meso, fill = NA, colour = "black", linewidth = 0.35, inherit.aes = FALSE)
inset_brasil <- function() {
  ggplot(uf_br) + geom_sf(fill = "white", colour = "grey55", linewidth = 0.15) +
    geom_sf(data = mg_uf, fill = "black", colour = "black", linewidth = 0.2) +
    annotation_custom(grid::textGrob("BRASIL", x = unit(0.04, "npc"), y = unit(0.05, "npc"), hjust = 0, vjust = 0,
                      gp = grid::gpar(fontsize = CORPO, fontfamily = FONTE, fontface = "bold"))) +
    annotation_scale(location = "br", width_hint = 0.3, style = "bar", text_cex = 0.55, text_family = FONTE,
                     line_width = 0.4, height = unit(0.1, "cm"), pad_x = unit(0.1, "cm"), pad_y = unit(0.05, "cm"),
                     bar_cols = c("grey20", "white")) +
    coord_sf(expand = TRUE, clip = "off") + scale_y_continuous(expand = expansion(mult = c(0.12, 0.02))) +
    theme_void() + theme(plot.background = element_rect(fill = "white", colour = "grey75", linewidth = 0.25),
                         plot.margin = margin(2, 2, 3, 2))
}
rosa <- function() {
  ggplot() + geom_blank() + coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    annotation_north_arrow(location = "tl", which_north = "grid", pad_x = unit(0, "cm"), pad_y = unit(0, "cm"),
      height = unit(1.1, "cm"), width = unit(1.1, "cm"),
      style = north_arrow_fancy_orienteering(text_size = CORPO, text_family = FONTE, fill = c("white", "grey15"),
                                             line_col = "grey15", text_col = "grey15")) +
    theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA))
}
montar <- function(m) {
  mp <- m + theme(legend.position = "right", legend.direction = "vertical",
                  legend.title = element_text(family = FONTE, size = CORPO, face = "bold"),
                  legend.text = element_text(family = FONTE, size = CORPO),
                  legend.key.size = unit(0.38, "cm"), legend.key = element_rect(colour = "grey40", linewidth = 0.2))
  leg <- cowplot::get_legend(mp)
  ggdraw() + draw_grob(grid::rectGrob(gp = grid::gpar(fill = "white", col = NA))) +
    draw_plot(mp + theme(legend.position = "none"), x = 0.00, y = 0.00, width = 0.76, height = 1.00) +
    draw_plot(rosa(),         x = 0.80, y = 0.80, width = 0.16, height = 0.18) +
    draw_plot(inset_brasil(), x = 0.76, y = 0.44, width = 0.23, height = 0.33) +
    draw_plot(leg,            x = 0.76, y = 0.03, width = 0.23, height = 0.38)
}
escala <- annotation_scale(location = "bl", width_hint = 0.25, style = "bar", bar_cols = c("grey15", "white"),
                           text_cex = 0.65, text_family = FONTE, height = unit(0.12, "cm"))
mapa <- function(var, cores, titulo_leg) montar(
  ggplot(muni) + geom_sf(aes(fill = .data[[var]]), colour = "grey65", linewidth = 0.04) + camada_meso +
    scale_fill_manual(values = cores, drop = FALSE, name = titulo_leg, guide = guide_legend(ncol = 1)) +
    escala + theme_void(base_family = FONTE, base_size = CORPO))

# ---- Figura 2 -------------------------------------------------------------------------------------
CLASSES <- c("≤ 5", "> 5 a 10", "> 10 a 25", "> 25 a 50", "> 50")
muni$classe_eb <- cut(muni$eb_local_conf, c(-Inf, 5, 10, 25, 50, Inf), labels = CLASSES)
cat("Figura 2, municipios por classe:\n"); print(table(muni$classe_eb))
salva(mapa("classe_eb", setNames(c("white", "grey82", "grey60", "grey35", "black"), CLASSES),
           "Taxa bayesiana\nempírica local\n(casos/100 mil hab.)"), "figura2_mapa_incidencia", alt_cm = 10.5)

# ---- Figura 3 -------------------------------------------------------------------------------------
cat("Figura 3, municipios por categoria:\n"); print(table(muni$lisa_biv))
salva(mapa("lisa_biv", setNames(c("black", "grey45", "grey68", "grey86", "white"), NIVEIS_LISA),
           "Associação local\nbivariada"), "figura3_mapa_lisa_bivariado", alt_cm = 10.5)

# ---- Tabela 1 -------------------------------------------------------------------------------------
# Intervalos de confianca com hifen e Kendall com valor de p entre parenteses.
ic_tab <- function(e, l, s, d = 1) {
  n <- function(x) menos(fmt(x, d))
  ifelse(l < 0, sprintf("%s (%s a %s)", n(e), n(l), n(s)), sprintf("%s (%s-%s)", n(e), n(l), n(s)))
}
tau_tab <- function(t, p) sprintf("%s (%s)", fmt(t), gsub(" ", "", fp(p)))
t1 <- desc$mesorregiao |> left_join(temp$kendall, by = "name_meso") |>
  transmute(Mesorregiao = name_meso, Notificados = fmti(noti), Inc_notificados = ic_tab(inc_noti, inc_noti_li, inc_noti_ls),
            Confirmados = fmti(conf), Inc_confirmados = ic_tab(inc_conf, inc_conf_li, inc_conf_ls),
            Kendall_semanal = tau_tab(tau_sem, p_sem), Kendall_4_semanas = tau_tab(tau_4s, p_4s))
write.csv(t1, "Resultados/Tabelas/tabela1.csv", row.names = FALSE, fileEncoding = "UTF-8")
print(t1)

# ---- Tabela 2 -------------------------------------------------------------------------------------
mb <- esp$moran_bivariado
rti <- function(e) if (is.null(e)) "" else ic_tab(e["est"], e["lo"], e["hi"], 2)
espacial <- function(y, v) { m <- esp$icar[[y]]$rt; if (v %in% rownames(m)) rti(m[v, ]) else "—" }
VAR_MODELO <- c("Precipitação" = "precip_z", "Temperatura" = "temp_z", "Densidade demográfica (log)" = "dens_z",
                "Índice de Vulnerabilidade Social" = "ivs_z")
VAR_TEMPORAL <- c("Precipitação" = "precip", "Temperatura" = "temp")
t2 <- data.frame(Variavel = mb$variavel) |> rowwise() |>
  mutate(RTI_notificados = rti(if (Variavel %in% names(VAR_TEMPORAL)) temp$rti$noti[VAR_TEMPORAL[[Variavel]], ]),
         Moran_notificados = menos(fmt(mb$I_noti[mb$variavel == Variavel])),
         RT_espacial_notificados = if (Variavel %in% names(VAR_MODELO)) espacial("noti", VAR_MODELO[[Variavel]]) else "—",
         RTI_confirmados = rti(if (Variavel %in% names(VAR_TEMPORAL)) temp$rti$conf[VAR_TEMPORAL[[Variavel]], ]),
         Moran_confirmados = menos(fmt(mb$I_conf[mb$variavel == Variavel])),
         RT_espacial_confirmados = if (Variavel %in% names(VAR_MODELO)) espacial("conf", VAR_MODELO[[Variavel]]) else "—") |>
  ungroup()
write.csv(t2, "Resultados/Tabelas/tabela2.csv", row.names = FALSE, fileEncoding = "UTF-8")
print(as.data.frame(t2))
cat("Valores de p do Moran bivariado acima de 0,05:\n")
print(mb |> filter(p_noti >= 0.05 | p_conf >= 0.05))
