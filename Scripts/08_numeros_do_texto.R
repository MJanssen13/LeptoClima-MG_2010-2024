# =============================================================================
# 08_numeros_do_texto.R
# Objetivo: reunir, em um unico arquivo, cada numero citado no manuscrito, com
# o objeto de resultados que o originou, para conferencia do texto.
#
# Ao final, registra em AMBIENTE.md as versoes do R e dos pacotes usados pelos
# scripts 01 a 08.
#
# Entradas: Resultados/objetos/{descricao,temporal,espacial,averiguacao,alerta}.rds
# Saidas  : Resultados/numeros_do_texto.txt; AMBIENTE.md
# =============================================================================
source("Scripts/00_funcoes.R")
ler <- function(n) readRDS(file.path(PASTA_OBJ, paste0(n, ".rds")))
desc <- ler("descricao"); temp <- ler("temporal"); esp <- ler("espacial"); ave <- ler("averiguacao"); ale <- ler("alerta")

linhas <- character()
secao <- function(t) linhas <<- c(linhas, "", paste0("## ", t))
item  <- function(rotulo, valor, fonte) linhas <<- c(linhas, sprintf("%-62s %-40s [%s]", rotulo, valor, fonte))
num   <- function(x, d = 2) menos(fmt(x, d))
ic    <- function(e, d = 2) sprintf("%s (%s-%s)", num(e["est"], d), num(e["lo"], d), num(e["hi"], d))

secao("Descricao dos casos (02_descricao_casos.R)")
item("Notificacoes", fmti(desc$totais[1]), "descricao$totais")
item("Casos confirmados", fmti(desc$totais[2]), "descricao$totais")
item("Proporcao confirmada", fpct(desc$totais["prop_conf"]), "descricao$totais")
item("Populacao estimada de MG em 2025 (milhoes)", fmt(desc$totais["pop_2025"] / 1e6, 1), "descricao$totais")
item("Incidencia acumulada confirmada, MG (por 100 mil)",
     sprintf("%s (%s-%s)", fmt(desc$inc_mg[1], 1), fmt(desc$inc_mg[2], 1), fmt(desc$inc_mg[3], 1)), "descricao$inc_mg")
item("Notificacoes marcadas como duplicidade", sprintf("%d (%s)", desc$duplicidade[1], fpct(desc$duplicidade[2])), "descricao$duplicidade")
item("Sem classificacao final em 2025", fpct(desc$sem_classificacao$sem_classif[desc$sem_classificacao$ano_epi == 2025]), "descricao$sem_classificacao")
with(desc$perfil, {
  item("Sexo masculino", fpct(masculino), "descricao$perfil")
  item("Idade mediana (IIQ)", sprintf("%s (%s-%s)", idade_mediana, idade_iiq[1], idade_iiq[2]), "descricao$perfil")
  item("Hospitalizados", fpct(hospitalizados), "descricao$perfil")
  item("Obitos (letalidade)", sprintf("%d (%s)", obitos, fpct(letalidade)), "descricao$perfil")
  item("Criterio clinico-laboratorial", fpct(laboratorial), "descricao$perfil")
})
mk <- desc$mann_kendall
for (v in rownames(mk)) item(paste("Mann-Kendall anual,", v), sprintf("tau = %s; p = %s", num(mk[v, 1]), fp(mk[v, 2])), "descricao$mann_kendall")
sa <- desc$serie_anual
for (i in seq_len(nrow(sa))) item(paste("Serie anual", sa$ano[i], ": confirmados; incidencia; notificados"),
  sprintf("%d; %s; %s", sa$conf[i], fmt(sa$inc_conf[i], 1), fmti(sa$noti[i])), "descricao$serie_anual")
item("Casos com inicio dos sintomas de janeiro a marco", fpct(desc$jan_mar), "descricao$jan_mar")
item("Razao maior/menor incidencia entre mesorregioes, confirmados", fmt(desc$gradiente[1], 1), "descricao$gradiente")
item("Razao maior/menor incidencia entre mesorregioes, notificados", fmt(desc$gradiente[2], 1), "descricao$gradiente")
item("Municipio provavel de infeccao preenchido", fpct(desc$comuninf[1]), "descricao$comuninf")
item("Infeccao no municipio de residencia", fpct(desc$comuninf[2]), "descricao$comuninf")

secao("Analise temporal (03_analise_temporal.R)")
item("Mesorregiao-semanas no modelo", fmti(temp$n_semanas_modelo), "temporal$n_semanas_modelo")
item("1 DP de precipitacao (mm/semana) e de temperatura (graus C)", sprintf("%s e %s", fmt(temp$dp[1], 1), fmt(temp$dp[2], 1)), "temporal$dp")
k <- temp$kendall[temp$kendall$name_meso == "Minas Gerais", ]
item("Kendall MG, semanal e 4 semanas", sprintf("%s e %s", fmt(k$tau_sem), fmt(k$tau_4s)), "temporal$kendall")
for (y in c("conf", "noti")) for (v in c("precip", "temp"))
  item(sprintf("RTI por DP, %s, %s", y, v), ic(temp$rti[[y]][v, ]), "temporal$rti")
item("Theta da binomial negativa", fmt(temp$theta), "temporal$theta")
item("Razao de verossimilhancas BN x Poisson", fmt(temp$rv_poisson[1], 1), "temporal$rv_poisson")
item("RTI precipitacao com ajuste pelo mes", ic(temp$sazonal), "temporal$sazonal")
item("Autocorrelacao de ordem 1 dos residuos (antes -> depois)", sprintf("%s -> %s", fmt(temp$autocor[1]), fmt(temp$autocor[2])), "temporal$autocor")
item("RTI precipitacao, EP robusto por mesorregiao", ic(temp$robusto_meso), "temporal$robusto_meso")
item("RTI precipitacao, GEE AR(1)", sprintf("%s; alfa = %s", ic(temp$gee_ar1), fmt(temp$gee_alfa)), "temporal$gee_ar1")
cd <- temp$curva_defasagem
for (i in seq_len(nrow(cd))) item(sprintf("Curva de defasagens, %s, %d semana(s)", cd$desfecho[i], cd$defasagem[i]),
                                 ic(c(est = cd$est[i], lo = cd$lo[i], hi = cd$hi[i])), "temporal$curva_defasagem")
item("Spline x linear (RV; p)", sprintf("%s; p = %s", fmt(temp$nao_linear["rv"], 1), fp(temp$nao_linear["p"])), "temporal$nao_linear")
for (i in 2:nrow(temp$spline_rti)) item(paste("RTI do spline no percentil", temp$spline_rti$percentil[i], "vs mediana"),
                                       fmt(temp$spline_rti$rti_vs_mediana[i]), "temporal$spline_rti")
for (y in c("conf", "noti")) item(paste("Semana com chuva > p90 da mesorregiao,", y), ic(temp$chuva_p90[y, ]), "temporal$chuva_p90")
item("Incidencia acumulada por macrorregiao (min-max)",
     sprintf("%s-%s", fmt(min(temp$macro_incidencia$inc), 1), fmt(max(temp$macro_incidencia$inc), 1)), "temporal$macro_incidencia")
item("RTI precipitacao com macrorregioes", ic(temp$macro_rti), "temporal$macro_rti")

secao("Analise espacial (04_analise_espacial.R)")
conf_muni <- readRDS("Bancos_rds/dados_espaciais_municipal.rds")$conf
item("Municipios sem caso confirmado", sprintf("%d (%s)", sum(conf_muni == 0), fpct(mean(conf_muni == 0))), "dados_espaciais_municipal")
item("Municipios; media de vizinhos (rainha)", sprintf("%d; %s", esp$n_municipios, fmt(esp$vizinhos_medios, 1)), "espacial")
item("Taxa bayesiana empirica local, confirmados (mediana)", fmt(esp$resumo_taxas["50%", "eb_local_conf"], 1), "espacial$resumo_taxas")
for (y in c("conf", "noti")) item(paste("I de Moran global (taxa padronizada),", y),
                                 sprintf("%s; p = %s", fmt(esp$moran[y, "I"]), fp(esp$moran[y, "p"])), "espacial$moran")
mb <- esp$moran_bivariado
for (i in seq_len(nrow(mb))) item(paste("Moran bivariado,", mb$variavel[i]),
  sprintf("noti %s (p %s); conf %s (p %s)", menos(fmt(mb$I_noti[i])), fp(mb$p_noti[i]), menos(fmt(mb$I_conf[i])), fp(mb$p_conf[i])),
  "espacial$moran_bivariado")
for (k in names(esp$lisa)) {
  l <- esp$lisa[[k]]
  item(paste("LISA", k, ": Alto-Alto / Baixo-Baixo"), sprintf("%d / %d", l$contagem[["Alto-Alto"]], l$contagem[["Baixo-Baixo"]]), "espacial$lisa")
  item(paste("LISA", k, "apos BH: Alto-Alto / Baixo-Baixo"), sprintf("%d / %d", l$contagem_bh[["Alto-Alto"]], l$contagem_bh[["Baixo-Baixo"]]), "espacial$lisa")
}
for (m in names(esp$icar)) {
  r <- esp$icar[[m]]
  for (v in rownames(r$rt)) item(sprintf("BN-ICAR %s, RT %s", m, v), sprintf("%s; p = %s", ic(r$rt[v, ]), fp(r$rt[v, "p"])), "espacial$icar")
  item(sprintf("BN-ICAR %s, Moran dos residuos", m), sprintf("%s; p = %s", menos(fmt(r$moran_residuos["I"])), fp(r$moran_residuos["p"])), "espacial$icar")
}
item("BN sem efeito espacial, Moran dos residuos", fmt(esp$bn_sem_espacial$moran_residuos["I"]), "espacial$bn_sem_espacial")
item("Erro espacial (log), precipitacao", ic(esp$sem$log["precip_z", ]), "espacial$sem")
item("Erro espacial (escala original), precipitacao", sprintf("%s (%s a %s); p = %s", num(esp$sem$bruta["precip_z", "est"]),
     num(esp$sem$bruta["precip_z", "lo"]), num(esp$sem$bruta["precip_z", "hi"]), fp(esp$sem$bruta["precip_z", "p"])), "espacial$sem")
ix <- esp$indice_censitario
item("Spearman indice censitario 2010 x 2022", fmt(ix["spearman_10_22"]), "espacial$indice_censitario")
item("Delta AIC: IVS / indice 2010 / indice 2022", menos(sprintf("%s / %s / %s", fmt(ix["dAIC_ivs"], 1), fmt(ix["dAIC_vul10"], 1),
     fmt(ix["dAIC_vul22"], 1))), "espacial$indice_censitario")

secao("Averiguacao (05_averiguacao.R)")
mm <- ave$mesorregiao
item("Taxa de confirmacao entre mesorregioes (min-max)", sprintf("%s-%s", fpct(min(mm$tx_conf)), fpct(max(mm$tx_conf))), "averiguacao$mesorregiao")
item("ELISA-IgM realizado entre mesorregioes (min-max)", sprintf("%s-%s", fpct(min(mm$elisa)), fpct(max(mm$elisa))), "averiguacao$mesorregiao")
for (i in seq_len(nrow(mm))) item(paste("Mesorregiao:", mm$name_meso[i]),
  sprintf("conf %s; lab %s; ELISA %s; posit. %s", fpct(mm$tx_conf[i]), fpct(mm$tx_lab[i]), fpct(mm$elisa[i]), fpct(mm$positividade[i])),
  "averiguacao$mesorregiao")
item("ELISA-IgM realizado / positividade, MG", sprintf("%s / %s", fpct(ave$elisa_mg[1]), fpct(ave$elisa_mg[2])), "averiguacao$elisa_mg")
for (s in rownames(ave$spearman)) item(paste("Spearman", s), sprintf("rho = %s; p = %s", fmt(ave$spearman[s, 1]), fp(ave$spearman[s, 2])), "averiguacao$spearman")
d <- ave$decomposicao
item("Parcela da variancia atribuida a confirmacao (IC bootstrap)",
     sprintf("%s (%s-%s)", fpct(d["parcela_confirmacao"]), fpct(d["boot_li"]), fpct(d["boot_ls"])), "averiguacao$decomposicao")
for (y in c("conf", "noti")) item(paste("Moran dos residuos sem/com taxa de confirmacao,", y),
  sprintf("%s / %s", fmt(ave$moran_ajuste_confirmacao[y, 1]), fmt(ave$moran_ajuste_confirmacao[y, 2])), "averiguacao$moran_ajuste_confirmacao")
item("RC de confirmacao por DP de precipitacao", ic(ave$rc_confirmacao), "averiguacao$rc_confirmacao")

secao("Alerta (06_alerta_preditivo.R)")
for (q in c("p80", "p90")) { a <- ale[[q]]
  item(paste("Alerta", q, ": sensibilidade / especificidade / VPP / Heidke"),
       sprintf("%s / %s / %s / %s", fpct(a["sens"]), fpct(a["espec"]), fpct(a["vpp"]), fmt(a["heidke"])), "alerta") }
item("Semanas de teste; semanas de surto", sprintf("%s; %d", fmti(ale$p80["semanas"]), ale$p80["surtos"]), "alerta$p80")

writeLines(c("Numeros citados no manuscrito e sua origem", paste("Gerado em", Sys.Date()), linhas),
           "Resultados/numeros_do_texto.txt", useBytes = FALSE)
cat(linhas, sep = "\n")

# ---- Registro do ambiente ------------------------------------------------------------------
codigo <- unlist(lapply(list.files("Scripts", "\\.R$", full.names = TRUE), readLines, encoding = "UTF-8"))
pacotes <- c(unlist(regmatches(codigo, gregexpr("(?<=carregar\\(c\\()[^)]*", codigo, perl = TRUE))),
             unlist(regmatches(codigo, gregexpr("[A-Za-z][A-Za-z0-9.]*(?=::)", codigo, perl = TRUE))),
             "lwgeom")
pacotes <- sort(unique(trimws(gsub('"', "", unlist(strsplit(pacotes, ","))))))
pacotes <- setdiff(pacotes[nzchar(pacotes)], c("base", "stats", "grid", "utils", "remotes"))
versao <- vapply(pacotes, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) "nao instalado"), "")
writeLines(c("# Ambiente de execucao", "",
             "Versoes efetivamente utilizadas para produzir os resultados do estudo.",
             "Registrado automaticamente por Scripts/08_numeros_do_texto.R; nao editar a mao.", "",
             paste("- R:", R.version.string), paste("- Plataforma:", R.version$platform), paste("- Data:", Sys.Date()), "",
             "## Pacotes", "", "| Pacote | Versao |", "|---|---|", sprintf("| %s | %s |", pacotes, versao)), "AMBIENTE.md")
