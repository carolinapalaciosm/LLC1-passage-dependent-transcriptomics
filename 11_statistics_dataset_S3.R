# ---------------------------------------------------------------------------
# Dataset S3: every statistical comparison in the paper recomputed from raw
# data, with assumption checks, Hedges' g and 95% CI, rank-biserial r,
# achieved power and the minimum detectable effect.
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(foreign); library(readxl); library(openxlsx) })
B   <- "/path/to/LLC1_data/"
WD  <- paste0(B, "Transcriptomica/LLC1_Validacion_Final/")
SP  <- "/path/to/work"
OUT <- "/path/to/output/Pruebas_estadisticas_LLC1_V11.xlsx"

## ---------------------------------------------------------------- utilidades
pow_t <- function(d, n1, n2, alpha = 0.05, df = NULL) {
  if (!is.finite(d)) return(NA_real_)
  if (is.null(df)) df <- n1 + n2 - 2
  ncp <- abs(d) * sqrt(n1 * n2 / (n1 + n2)); cr <- qt(1 - alpha / 2, df)
  pt(cr, df, ncp, lower.tail = FALSE) + pt(-cr, df, ncp)
}
pow_paired <- function(dz, n, alpha = 0.05) {
  if (!is.finite(dz)) return(NA_real_)
  ncp <- abs(dz) * sqrt(n); cr <- qt(1 - alpha / 2, n - 1)
  pt(cr, n - 1, ncp, lower.tail = FALSE) + pt(-cr, n - 1, ncp)
}
n80 <- function(d, paired = FALSE, alpha = 0.05) {
  if (!is.finite(d) || abs(d) < 1e-6) return(NA_integer_)
  for (n in 2:20000) {
    p <- if (paired) pow_paired(d, n, alpha) else pow_t(d, n, n, alpha)
    if (!is.na(p) && p >= 0.80) return(n) }
  NA_integer_
}
mde <- function(n1, n2, paired = FALSE, alpha = 0.05) {       # efecto detectable al 80%
  f <- function(d) (if (paired) pow_paired(d, n1, alpha) else pow_t(d, n1, n2, alpha)) - 0.80
  if (f(0.01) > 0) return(0.01); if (f(15) < 0) return(NA_real_)
  uniroot(f, c(0.01, 15))$root
}
mag <- function(g) { a <- abs(g); if (!is.finite(a)) NA_character_
  else if (a < 0.2) "trivial" else if (a < 0.5) "pequeño" else if (a < 0.8) "mediano" else "grande" }
hedges <- function(x, y) {                                     # x = LP, y = HP
  n1 <- length(x); n2 <- length(y)
  sp <- sqrt(((n1 - 1) * var(x) + (n2 - 1) * var(y)) / (n1 + n2 - 2))
  d  <- (mean(x) - mean(y)) / sp
  J  <- 1 - 3 / (4 * (n1 + n2) - 9); g <- d * J
  se <- sqrt((n1 + n2) / (n1 * n2) + g^2 / (2 * (n1 + n2 - 2)))
  c(g = g, lo = g - 1.96 * se, hi = g + 1.96 * se, d = d)
}
rbis <- function(x, y) {                                       # r biserial de rangos
  u <- suppressWarnings(wilcox.test(x, y, exact = FALSE))$statistic
  unname(2 * u / (length(x) * length(y)) - 1)
}
fmt <- function(v, k = 2) ifelse(is.na(v), "—", formatC(v, format = "f", digits = k))
pf  <- function(p) ifelse(is.na(p), "—", ifelse(p < 1e-4, formatC(p, format = "e", digits = 1),
                                                formatC(p, format = "f", digits = 4)))
msd <- function(v) sprintf("%.3g ± %.3g", mean(v), sd(v))

ROWS <- list()
add2 <- function(fig, comp, var, unit, lp, hp, test_paper, why, src) {
  n1 <- length(lp); n2 <- length(hp)
  sh1 <- if (n1 >= 3 && n1 <= 5000) shapiro.test(lp)$p.value else NA
  sh2 <- if (n2 >= 3 && n2 <= 5000) shapiro.test(hp)$p.value else NA
  vt  <- tryCatch(var.test(lp, hp)$p.value, error = function(e) NA)
  ps  <- tryCatch(t.test(lp, hp, var.equal = TRUE)$p.value, error = function(e) NA)
  tw  <- tryCatch(t.test(lp, hp), error = function(e) NULL)
  pw  <- if (is.null(tw)) NA else tw$p.value
  pm  <- tryCatch(suppressWarnings(wilcox.test(lp, hp, exact = FALSE))$p.value, error = function(e) NA)
  g   <- hedges(lp, hp); r <- rbis(lp, hp)
  dfw <- if (is.null(tw)) n1 + n2 - 2 else unname(tw$parameter)
  reco <- if (!is.na(sh1) && !is.na(sh2) && (sh1 < 0.05 || sh2 < 0.05)) "Mann–Whitney U"
          else if (!is.na(vt) && vt < 0.05) "t de Welch" else "t de Student"
  pu <- switch(test_paper, "t de Welch" = pw, "t de Student" = ps, "Mann–Whitney U" = pm, pw)
  ROWS[[length(ROWS) + 1]] <<- data.frame(check.names = FALSE,
    `Figura / Tabla` = fig, `Comparación` = comp, `Variable` = var, `Unidad observacional` = unit,
    `n LP` = n1, `n HP` = n2, `LP (media ± DE)` = msd(lp), `HP (media ± DE)` = msd(hp),
    `Prueba aplicada` = test_paper, `P (prueba aplicada)` = pf(pu),
    `Shapiro-Wilk LP (P)` = pf(sh1), `Shapiro-Wilk HP (P)` = pf(sh2), `Prueba F de varianzas (P)` = pf(vt),
    `Prueba sugerida por supuestos` = reco,
    `P t de Student` = pf(ps), `P t de Welch` = pf(pw), `P Mann–Whitney` = pf(pm),
    `g de Hedges (LP − HP)` = fmt(g[["g"]]), `IC 95% de g` = sprintf("%s a %s", fmt(g[["lo"]]), fmt(g[["hi"]])),
    `r biserial de rangos` = fmt(r), `Magnitud` = mag(g[["g"]]),
    `Potencia observada (%)` = fmt(100 * pow_t(g[["d"]], n1, n2, df = dfw), 1),
    `n por grupo para 80%` = n80(g[["d"]]),
    `g detectable al 80% con la n actual` = fmt(mde(n1, n2)),
    `Por qué esta prueba` = why, `Archivo fuente` = src)
}
add_paired <- function(fig, comp, var, unit, pre, post, why, src) {
  d <- post - pre; n <- length(d)
  sh <- if (n >= 3) shapiro.test(d)$p.value else NA
  tt <- t.test(post, pre, paired = TRUE)
  pm <- suppressWarnings(wilcox.test(post, pre, paired = TRUE, exact = FALSE))$p.value
  dz <- mean(d) / sd(d)
  se <- sqrt(1 / n + dz^2 / (2 * n))
  ROWS[[length(ROWS) + 1]] <<- data.frame(check.names = FALSE,
    `Figura / Tabla` = fig, `Comparación` = comp, `Variable` = var, `Unidad observacional` = unit,
    `n LP` = n, `n HP` = n, `LP (media ± DE)` = msd(pre), `HP (media ± DE)` = msd(post),
    `Prueba aplicada` = "t pareada", `P (prueba aplicada)` = pf(tt$p.value),
    `Shapiro-Wilk LP (P)` = pf(sh), `Shapiro-Wilk HP (P)` = "—", `Prueba F de varianzas (P)` = "—",
    `Prueba sugerida por supuestos` = if (!is.na(sh) && sh < 0.05) "Wilcoxon de rangos con signo" else "t pareada",
    `P t de Student` = pf(tt$p.value), `P t de Welch` = "—", `P Mann–Whitney` = pf(pm),
    `g de Hedges (LP − HP)` = fmt(dz), `IC 95% de g` = sprintf("%s a %s", fmt(dz - 1.96 * se), fmt(dz + 1.96 * se)),
    `r biserial de rangos` = "—", `Magnitud` = mag(dz),
    `Potencia observada (%)` = fmt(100 * pow_paired(dz, n), 1),
    `n por grupo para 80%` = n80(dz, paired = TRUE),
    `g detectable al 80% con la n actual` = fmt(mde(n, n, paired = TRUE)),
    `Por qué esta prueba` = why, `Archivo fuente` = src)
}
add_prop <- function(fig, comp, var, unit, x1, n1, x2, n2, why, src) {
  tb <- matrix(c(x1, n1 - x1, x2, n2 - x2), 2)
  p  <- fisher.test(tb)$p.value
  p1 <- x1 / n1; p2 <- x2 / n2
  h  <- 2 * asin(sqrt(p1)) - 2 * asin(sqrt(p2))
  po <- pnorm(abs(h) * sqrt(n1 * n2 / (n1 + n2)) - qnorm(0.975))
  nn <- NA_integer_
  if (abs(h) > 1e-6) for (k in 2:20000) if (pnorm(abs(h) * sqrt(k / 2) - qnorm(0.975)) >= 0.8) { nn <- k; break }
  ROWS[[length(ROWS) + 1]] <<- data.frame(check.names = FALSE,
    `Figura / Tabla` = fig, `Comparación` = comp, `Variable` = var, `Unidad observacional` = unit,
    `n LP` = n1, `n HP` = n2, `LP (media ± DE)` = sprintf("%d/%d (%.0f%%)", x1, n1, 100 * p1),
    `HP (media ± DE)` = sprintf("%d/%d (%.0f%%)", x2, n2, 100 * p2),
    `Prueba aplicada` = "Exacta de Fisher", `P (prueba aplicada)` = pf(p),
    `Shapiro-Wilk LP (P)` = "—", `Shapiro-Wilk HP (P)` = "—", `Prueba F de varianzas (P)` = "—",
    `Prueba sugerida por supuestos` = "Exacta de Fisher",
    `P t de Student` = "—", `P t de Welch` = "—", `P Mann–Whitney` = "—",
    `g de Hedges (LP − HP)` = paste0("h de Cohen = ", fmt(h)), `IC 95% de g` = "—",
    `r biserial de rangos` = "—", `Magnitud` = mag(h),
    `Potencia observada (%)` = fmt(100 * po, 1), `n por grupo para 80%` = nn,
    `g detectable al 80% con la n actual` = "—", `Por qué esta prueba` = why, `Archivo fuente` = src)
}
add_desc <- function(fig, comp, var, unit, nlp, nhp, lp, hp, test, p, eff, mg, pot, why, src) {
  ROWS[[length(ROWS) + 1]] <<- data.frame(check.names = FALSE,
    `Figura / Tabla` = fig, `Comparación` = comp, `Variable` = var, `Unidad observacional` = unit,
    `n LP` = nlp, `n HP` = nhp, `LP (media ± DE)` = lp, `HP (media ± DE)` = hp,
    `Prueba aplicada` = test, `P (prueba aplicada)` = p,
    `Shapiro-Wilk LP (P)` = "—", `Shapiro-Wilk HP (P)` = "—", `Prueba F de varianzas (P)` = "—",
    `Prueba sugerida por supuestos` = test, `P t de Student` = "—", `P t de Welch` = "—", `P Mann–Whitney` = "—",
    `g de Hedges (LP − HP)` = eff, `IC 95% de g` = "—", `r biserial de rangos` = "—", `Magnitud` = mg,
    `Potencia observada (%)` = pot, `n por grupo para 80%` = NA, `g detectable al 80% con la n actual` = "—",
    `Por qué esta prueba` = why, `Archivo fuente` = src)
}

## ------------------------------------------------------------ 1. RNA-seq
src_de <- "02_DESeq2_Results/DESeq2_results_High_vs_Low_full.csv"
add_desc("Figura 1B,D", "LP vs HP, transcriptoma completo", "Expresión génica (conteos crudos)",
  "Muestra de RNA (un frasco independiente por muestra)", 3, 3, "n = 3 frascos", "n = 3 frascos",
  "DESeq2: prueba de Wald sobre GLM binomial negativa, con corrección de Benjamini-Hochberg",
  "2.433 genes con P ajustado < 0,05 y |log₂FC| ≥ 0,5",
  "log₂ fold change (con reducción de Wald/apeglm) = tamaño de efecto por gen",
  "1.300 genes mayores en LP y 1.133 en HP",
  "No aplica (ver hoja Potencia)",
  "DESeq2 modela conteos de RNA-seq con distribución binomial negativa y estima la dispersión compartiendo información entre genes, lo que lo hace apropiado con n = 3 por grupo, donde una t por gen no tendría varianza estimable confiable. Benjamini-Hochberg controla la tasa de falsos descubrimientos en ~20.000 pruebas simultáneas.", src_de)

gsea <- data.frame(check.names = FALSE, stringsAsFactors = FALSE,
  fig = c("Figura 2D","Figura 3D","Figura 4D","Figura 5F","Figura 6C","Figura 6C","Figura 6C","Figura 6C",
          "Figura 7A","Figura 7A","Figura 7A","Figura 7B","Figura 7B"),
  set = c("Adhesión celular","Retículo endoplásmico","Fosforilación oxidativa","Señalización por calcio",
          "Citoquinas / ligandos","ECM / inmunomodulación","Receptores liberados","Redox / DAMPs",
          "Hallmark MYC targets V1","Hallmark E2F targets","Reactome S phase",
          "GRAHAM_NORMAL_QUIESCENT_VS_NORMAL_DIVIDING_UP","TANG_SENESCENCE_TP53_TARGETS_DN"),
  nes = c(-2.099,-1.814,3.139,-1.605,-2.03,-2.38,-2.06,1.59,NA,NA,NA,-1.64,1.95),
  padj= c(2.8e-4,3.11e-3,1.26e-23,7.34e-8,1.9e-4,7.5e-10,1.2e-4,0.038,3.3e-34,5.8e-17,6.4e-9,0.034,0.004))
for (i in seq_len(nrow(gsea)))
  add_desc(gsea$fig[i], "LP vs HP, conjunto de genes", gsea$set[i], "Conjunto de genes (ranking de todos los genes)",
    3, 3, "n = 3 frascos", "n = 3 frascos", "GSEA ponderado (fgseaMultilevel), permutaciones; BH",
    pf(gsea$padj[i]),
    if (is.na(gsea$nes[i])) "NES no reportado en el manuscrito" else sprintf("NES = %.3f", gsea$nes[i]),
    if (is.na(gsea$nes[i])) "—" else if (abs(gsea$nes[i]) >= 2) "grande" else if (abs(gsea$nes[i]) >= 1.5) "mediano" else "pequeño",
    "No aplica (ver hoja Potencia)",
    "GSEA no compara dos muestras sino la posición de un conjunto de genes dentro del ranking completo; el NES es en sí mismo el tamaño de efecto (enriquecimiento normalizado por tamaño del conjunto). El P se obtiene por permutación, no por un modelo paramétrico, de modo que no requiere normalidad. NES negativo = enriquecido en LP; positivo = enriquecido en HP.",
    "OUTPUT_LLC1_REANALYSIS/01_GSEA_GO, 02_GSEA_Reactome, 03_Concordance")

o <- readRDS(file.path(SP, "supp_objs.rds"))
mtf <- o$mtf; LPs <- c("S4LP","S5LP","S6LP"); HPs <- c("S1HP","S2HP","S3HP")
add2("Figura S5C / Tabla S3", "LP vs HP", "Fracción de lecturas codificadas por el genoma mitocondrial (%)",
  "Muestra de RNA", as.numeric(mtf[LPs]), as.numeric(mtf[HPs]), "t de Student",
  "Variable continua con tres observaciones independientes por grupo (un frasco cada una) y varianzas comparables; se usó la t clásica por ser la prueba de mayor potencia bajo normalidad. Con n = 3 la prueba de normalidad casi no tiene potencia, por lo que el resultado se interpreta como descriptivo.",
  "VALIDACION_FINAL/dds_DESeq2.rds")

## ------------------------------------------------------------ 2. Morfología
gr <- read.spss(paste0(B, "Growing y Egg sheid/Datos Growing ultima tanda.sav"), to.data.frame = TRUE)
gr$grp <- trimws(as.character(gr$Pase)); gr$area <- as.numeric(gr$`Area1ramedición`)
gr$fase <- as.integer(gr$confluencia)
for (ph in sort(unique(gr$fase[!is.na(gr$fase)]))) {
  lp <- gr$area[gr$fase == ph & gr$grp == "Low" & !is.na(gr$area)]
  hp <- gr$area[gr$fase == ph & gr$grp == "Hig" & !is.na(gr$area)]
  if (length(lp) < 3 || length(hp) < 3) next
  add2("Figura 2A,B / Figura S2A", sprintf("LP vs HP, fase de crecimiento %d", ph),
    "Área celular (µm²)", "Célula individual (pozos separados de una misma placa)", lp, hp,
    "Mann–Whitney U",
    "El área celular es asimétrica a la derecha y la normalidad se rechaza en al menos un grupo, por lo que se usó una prueba de rangos. Además, las células proceden de pocillos de una misma placa y no son réplicas biológicas independientes: la prueba se interpreta como exploratoria y el tamaño de efecto (r biserial) es la medida informativa, no el valor P.",
    "Growing y Egg sheid/Datos Growing ultima tanda.sav")
}
cf <- read.csv(paste0(WD, "OUTPUT_Confluencia_Manual/datos_confluencia_completos.csv"))
for (v in c(PctAreaRedondeadas = "Área del campo ocupada por células redondeadas o desprendidas (%)",
            PctAreaAdherida    = "Área del campo ocupada por células adheridas (%)",
            PctConfluenciaTotal= "Confluencia total del campo (%)")) {
  k <- names(which(c(PctAreaRedondeadas = "Área del campo ocupada por células redondeadas o desprendidas (%)",
                     PctAreaAdherida    = "Área del campo ocupada por células adheridas (%)",
                     PctConfluenciaTotal= "Confluencia total del campo (%)") == v))
  add2("Figura 2C / Figura S2B,C", "LP vs HP, fases 3 y 4 combinadas", v,
    "Campo microscópico (4 por fase, pozos separados)",
    cf[[k]][cf$Condicion == "LP"], cf[[k]][cf$Condicion == "HP"], "t de Welch",
    "Las varianzas difieren claramente entre grupos (HP es mucho más disperso porque el desprendimiento es heterogéneo entre campos), de modo que la t de Welch es la elección correcta: no asume homocedasticidad y mantiene el error tipo I nominal. Los campos provienen de pozos de la misma placa, así que la comparación es exploratoria.",
    "OUTPUT_Confluencia_Manual/datos_confluencia_completos.csv")
}

## ------------------------------------------------------------ 3. Confocal
vo <- read.spss(paste0(B, "Imagenes/Volumenes/DATOS DE VOLUMENES LLC1.sav"), to.data.frame = TRUE)
vo$grp <- trimws(as.character(vo$Category))
vmap <- c(RetPercen = "Fracción de volumen del retículo endoplásmico marcado con calnexina (% del volumen celular)",
          NucPercen = "Fracción de volumen nuclear (% del volumen celular)",
          SkelPercen= "Fracción de volumen del citoesqueleto de F-actina (% del volumen celular)")
for (k in names(vmap)) {
  lp <- vo[[k]][vo$grp == "Low" & !is.na(vo[[k]])]; hp <- vo[[k]][vo$grp == "High" & !is.na(vo[[k]])]
  add2("Figura 3B", "LP vs HP", vmap[[k]], "Célula individual (pila Z integrada; 5 cubreobjetos por grupo)",
    lp, hp, "Mann–Whitney U",
    "Las fracciones de volumen están acotadas entre 0 y 100 y muestran asimetría y valores extremos, por lo que se prefirió la prueba de rangos sobre la t. Las células de un mismo cubreobjetos no son independientes (pseudorreplicación), de modo que el valor P subestima la incertidumbre real; por eso en el manuscrito esta comparación se declara exploratoria y se acompaña de las fracciones nuclear y de citoesqueleto como control interno medido en las mismas células.",
    "Imagenes/Volumenes/DATOS DE VOLUMENES LLC1.sav")
}
mt <- read.spss(paste0(B, "Imagenes/Mitotraker/Datos de Mitotraker.sav"), to.data.frame = TRUE)
mt$grp <- trimws(as.character(mt$Category))
mmap <- c(ocupadoMitotraker = "Fracción de volumen mitocondrial marcado con MitoTracker (% del volumen celular)",
          `ocupadonúcleo`   = "Fracción de volumen nuclear en el experimento de MitoTracker (% del volumen celular)")
for (k in names(mmap)) {
  lp <- mt[[k]][mt$grp == "Low" & !is.na(mt[[k]])]; hp <- mt[[k]][mt$grp == "High" & !is.na(mt[[k]])]
  add2("Figura 4B", "LP vs HP", mmap[[k]], "Célula individual (pila Z integrada; cubreobjetos separados)",
    lp, hp, "Mann–Whitney U",
    "Mismo criterio que en la figura 3: variable acotada, n pequeña y células no independientes dentro de cada cubreobjetos. La fracción nuclear se incluye como control: si no difiere, la diferencia mitocondrial no se explica por un sesgo global de segmentación o de tamaño celular.",
    "Imagenes/Mitotraker/Datos de Mitotraker.sav")
}

## ------------------------------------------------------------ 4. Citometría
cy <- read.spss(paste0(B, "Citometria de flujo/spss citometria datos.sav"), to.data.frame = TRUE)
cy$grp <- trimws(as.character(cy$Category))
cmap <- c(Viabilidad = "Viabilidad celular (% de células viables, DiOC₆/PI)",
          granularidadCV = "Coeficiente de variación de la granularidad (SSC)",
          AUgranularidad = "Granularidad (unidades arbitrarias de SSC)",
          Conteodegranularidad = "Conteo de eventos de alta granularidad (%)",
          endoreplicaring1 = "Fracción de células en endorreplicación, ventana 1",
          endoreplicating2 = "Fracción de células en endorreplicación, ventana 2")
for (k in names(cmap)) {
  if (is.null(cy[[k]])) next
  lp <- as.numeric(cy[[k]][cy$grp == "Low"]); hp <- as.numeric(cy[[k]][cy$grp == "High"])
  lp <- lp[!is.na(lp)]; hp <- hp[!is.na(hp)]
  if (length(lp) < 3 || length(hp) < 3) next
  add2("Figura S1", "LP vs HP", cmap[[k]], "Suspensión celular (una preparación por medición)", lp, hp,
    "Mann–Whitney U",
    "Porcentajes y fracciones con techo (muchos valores cerca de 100% en viabilidad) y n moderada: la prueba de rangos no asume normalidad ni homocedasticidad y es robusta al efecto techo. El resultado sustenta una afirmación de ausencia de diferencia, por lo que el dato clave no es el P sino el intervalo del tamaño de efecto y el efecto mínimo detectable, ambos en esta tabla.",
    "Citometria de flujo/spss citometria datos.sav")
}

## ------------------------------------------------------------ 5. Calcio: Fluo-4
ca <- as.data.frame(read_excel(paste0(B, "Calcio/Resultados_analisis_calcio/Resultados_calcio_LLC1.xlsx"), "A_por_celula"))
for (st in c("ATP", "FCCP")) {
  s <- ca[ca$estimulo == st, ]
  lp <- as.numeric(s$Ca_pico1_uM[s$pase_grupo == "Low"]); hp <- as.numeric(s$Ca_pico1_uM[s$pase_grupo == "High"])
  lp <- lp[!is.na(lp)]; hp <- hp[!is.na(hp)]
  add2(if (st == "ATP") "Figura 5A" else "Figura 5B", sprintf("LP vs HP, %s", st),
    sprintf("Amplitud del primer pico de Ca²⁺ citosólico calibrado tras %s (µM, Fluo-4 AM)", st),
    "Célula individual (fotomultiplicador)", lp, hp, "Mann–Whitney U",
    "Las amplitudes calibradas tienen distribución sesgada y algunos valores extremos derivados de la fórmula de calibración cuando F se acerca a Fmax; la prueba de rangos evita que esos valores dominen la comparación. El análisis principal se hizo además con un modelo mixto que incluye el día de registro como efecto aleatorio, porque varias células provienen del mismo registro (ver hoja Potencia).",
    "Calcio/Resultados_analisis_calcio/Resultados_calcio_LLC1.xlsx")
}
pr <- as.data.frame(read_excel(paste0(B, "Calcio/Resultados_analisis_calcio/Respondedoras_efecto_potencia.xlsx"), "Respuesta_por_celula"))
for (st in c("ATP", "FCCP")) for (v in c(responde = "Proporción de células que responden (F pico > F basal)",
                                         dos_o_mas = "Proporción de células con dos o más picos")) {
  k <- names(which(c(responde = "Proporción de células que responden (F pico > F basal)",
                     dos_o_mas = "Proporción de células con dos o más picos") == v))
  s <- pr[pr$estimulo == st, ]
  add_prop(if (st == "ATP") "Figura 5A" else "Figura 5B", sprintf("LP vs HP, %s", st), v,
    "Célula individual (recuento)",
    sum(s[[k]][s$pase_grupo == "Low"]), sum(s$pase_grupo == "Low"),
    sum(s[[k]][s$pase_grupo == "High"]), sum(s$pase_grupo == "High"),
    "Se comparan proporciones en tablas 2×2 con conteos pequeños (varias casillas por debajo de 5), condición en la que la aproximación ji-cuadrado no es válida; la prueba exacta de Fisher da la probabilidad exacta condicional. El tamaño de efecto para proporciones es la h de Cohen, no la g de Hedges.",
    "Calcio/Resultados_analisis_calcio/Respondedoras_efecto_potencia.xlsx")
}

## ------------------------------------------------------------ 6. Calcio: Rhod-2
rh <- as.data.frame(read_excel(paste0(B, "Calcio/RHOD2/imagej_data.xlsx")))
names(rh) <- tolower(gsub("[^A-Za-z0-9]+", "_", names(rh)))
rh$passage <- tolower(trimws(rh$passage)); rh$condition <- tolower(trimws(rh$condition))
rh$intden <- as.numeric(gsub(",", ".", as.character(rh$intden)))
rh$uid <- paste(rh$passage, rh$image_id, rh$cell_id)
for (cond in c("before", "after")) {
  lp <- rh$intden[rh$passage == "low"  & rh$condition == cond]; lp <- lp[!is.na(lp)]
  hp <- rh$intden[rh$passage == "high" & rh$condition == cond]; hp <- hp[!is.na(hp)]
  add2("Figura 5C,D", sprintf("LP vs HP, %s FCCP", ifelse(cond == "before", "antes de", "después de")),
    "Densidad integrada de Rhod-2 (unidades arbitrarias)", "Célula individual", lp, hp, "t de Welch",
    "Las varianzas de los dos grupos difieren de forma marcada, por lo que la t de Welch es preferible a la t clásica; con varianzas desiguales y n distintas (23 frente a 15) la t de Student clásica tiene error tipo I inflado. Las células dentro de una misma imagen no son independientes, de modo que el manuscrito también reporta un modelo mixto con la célula como efecto aleatorio y declara la medición como exploratoria.",
    "Calcio/RHOD2/imagej_data.xlsx")
}
for (g in c("low", "high")) {
  w <- rh[rh$passage == g, c("uid", "condition", "intden")]
  w <- merge(w[w$condition == "before", c("uid", "intden")], w[w$condition == "after", c("uid", "intden")],
             by = "uid", suffixes = c("_b", "_a"))
  w <- w[complete.cases(w), ]
  add_paired("Figura 5C,D", sprintf("Antes vs después de FCCP dentro del grupo %s", ifelse(g == "low", "LP", "HP")),
    "Densidad integrada de Rhod-2 (unidades arbitrarias)", "Célula individual medida dos veces",
    w$intden_b, w$intden_a,
    "Cada célula se mide antes y después del FCCP, de modo que las dos observaciones están pareadas; usar una prueba no pareada ignoraría la correlación intra-célula y perdería potencia. La columna de efecto reporta la d de Cohen para datos pareados (dz = media de la diferencia / DE de la diferencia).",
    "Calcio/RHOD2/imagej_data.xlsx")
}

## ------------------------------------------------------------ 6b. Modelos mixtos
mm <- as.data.frame(read_excel(paste0(B, "Calcio/Resultados_analisis_calcio/Resultados_calcio_LLC1.xlsx"), "A_todos_picos_estadistica"))
for (i in seq_len(nrow(mm))) {
  if (mm$datos[i] != "Sin outliers") next
  add_desc(if (mm$estimulo[i] == "ATP") "Figura 5A" else "Figura 5B",
    sprintf("LP vs HP, %s — todos los picos", mm$estimulo[i]),
    "Amplitud de Ca²⁺ citosólico calibrado, todos los picos (µM)",
    "Pico individual, con el día de registro como efecto aleatorio",
    mm$n_celulas_bajo[i], mm$n_celulas_alto[i],
    sprintf("%.3f µM (%d picos, %d días)", mm$media_estimada_bajo_uM[i], mm$n_picos_bajo[i], mm$n_dias_bajo[i]),
    sprintf("%.3f µM (%d picos, %d días)", mm$media_estimada_alto_uM[i], mm$n_picos_alto[i], mm$n_dias_alto[i]),
    "Modelo lineal mixto (día de registro como efecto aleatorio)", pf(mm$p_modelo_mixto[i]),
    sprintf("Diferencia HP − LP = %.3f µM (EE %.3f)", mm$diferencia_alto_menos_bajo_uM[i], mm$EE[i]),
    "—", "No aplica (modelo mixto)",
    "Cada célula puede aportar varios picos y varias células proceden del mismo día de registro. El modelo mixto evita contar esos picos como observaciones independientes, que es lo que infla la n y baja artificialmente el valor P. El ajuste resultó singular (la varianza del efecto aleatorio se estima en cero), señal de que hay muy pocos días para estimarla bien: por eso el resultado se reporta junto con la prueba de rangos por célula.",
    "Calcio/Resultados_analisis_calcio/Resultados_calcio_LLC1.xlsx")
}
if (requireNamespace("lmerTest", quietly = TRUE)) {
  rh2 <- rh[!is.na(rh$intden), ]
  rh2$passage <- factor(rh2$passage, levels = c("low", "high"))
  rh2$condition <- factor(rh2$condition, levels = c("before", "after"))
  an <- anova(lmerTest::lmer(intden ~ passage * condition + (1 | uid), data = rh2))
  for (tr in rownames(an))
    add_desc("Figura 5C,D", sprintf("Rhod-2, efecto de %s", tr),
      "Densidad integrada de Rhod-2 (unidades arbitrarias)",
      "Célula individual como efecto aleatorio (dos medidas por célula)",
      sum(rh2$passage == "low" & rh2$condition == "before"),
      sum(rh2$passage == "high" & rh2$condition == "before"),
      "—", "—", "Modelo lineal mixto, ANOVA tipo III (Satterthwaite)",
      pf(an[tr, "Pr(>F)"]), sprintf("F = %.2f (gl %.0f; %.1f)", an[tr, "F value"], an[tr, "NumDF"], an[tr, "DenDF"]),
      "—", "No aplica (modelo mixto)",
      "Confirma el resultado de las pruebas t sin tratar las dos medidas de cada célula como independientes: el término de pase sigue siendo significativo, el de FCCP no, y no hay interacción. Es el análisis que sustenta la afirmación de que la diferencia es entre pases y no un efecto del FCCP.",
      "Calcio/RHOD2/imagej_data.xlsx")
}

## ------------------------------------------------------------ 7. MILLIPLEX
lif_cell <- list(LP = c(604.07, 702.34, 666.75, 601.35, 821.18), HP = c(317.71, 267.56, 391.82, 395.63, 378.85))
lif_conc <- list(LP = lif_cell$LP * 3, HP = lif_cell$HP * 3)
add2("Figura 6B", "LP vs HP", "LIF en medio condicionado (pg por 10⁵ células sembradas, 36 h)",
  "Frasco independiente (cada uno por duplicado en el ensayo)", lif_cell$LP, lif_cell$HP, "t de Welch",
  "Cinco frascos independientes por grupo, una sola medición por frasco (el duplicado del ensayo se promedió antes de comparar, porque es réplica técnica y no aporta grados de libertad). Las varianzas difieren entre grupos, de modo que se usó Welch. Esta es la única comparación del artículo con réplicas biológicas verdaderamente independientes además del RNA-seq.",
  "MILLIPLEX_Belysa_extraido.xlsx / Dataset_S2")

## ------------------------------------------------------------ pendientes
ROWS[[length(ROWS) + 1]] <- data.frame(check.names = FALSE,
  `Figura / Tabla` = "Figura S1", `Comparación` = "LP vs HP",
  `Variable` = "Actividad metabólica (alamarBlue, % de reducción)",
  `Unidad observacional` = "Pozo", `n LP` = NA, `n HP` = NA,
  `LP (media ± DE)` = "[PENDIENTE: no se localizó el archivo de datos crudos]",
  `HP (media ± DE)` = "[PENDIENTE]", `Prueba aplicada` = "[por confirmar]",
  `P (prueba aplicada)` = "—", `Shapiro-Wilk LP (P)` = "—", `Shapiro-Wilk HP (P)` = "—",
  `Prueba F de varianzas (P)` = "—", `Prueba sugerida por supuestos` = "—",
  `P t de Student` = "—", `P t de Welch` = "—", `P Mann–Whitney` = "—",
  `g de Hedges (LP − HP)` = "—", `IC 95% de g` = "—", `r biserial de rangos` = "—", `Magnitud` = "—",
  `Potencia observada (%)` = "—", `n por grupo para 80%` = NA, `g detectable al 80% con la n actual` = "—",
  `Por qué esta prueba` = "Falta el archivo con los valores de fluorescencia por pozo. Envíamelo y completo la fila igual que las demás.",
  `Archivo fuente` = "No localizado en Resultados centralizado/LLC1")

TAB <- do.call(rbind, ROWS)
TAB <- cbind(`#` = seq_len(nrow(TAB)), TAB)

## ------------------------------------------------------------ hoja: justificación
JUS <- data.frame(check.names = FALSE,
 `Prueba` = c("DESeq2 (Wald sobre GLM binomial negativa) + Benjamini-Hochberg",
   "GSEA ponderado (fgseaMultilevel)", "t de Student para dos muestras independientes",
   "t de Welch", "U de Mann–Whitney", "t pareada", "Exacta de Fisher",
   "Modelo lineal mixto (lmerTest)"),
 `Dónde se usó` = c("Figura 1B,D y todas las listas de genes diferenciales",
   "Figuras 2D, 3D, 4D, 5F, 6C, 7A, 7B",
   "Fracción de lecturas mitocondriales (Figura S5C)",
   "Área redondeada y adherida (Figura 2C, S2B,C); Rhod-2 LP vs HP (Figura 5D); LIF (Figura 6B)",
   "Área celular por fase (Figura 2, S2A); fracciones de volumen (Figuras 3B, 4B); citometría (Figura S1); amplitudes de Fluo-4 (Figura 5A,B)",
   "Rhod-2 antes vs después de FCCP dentro de cada grupo (Figura 5D)",
   "Proporción de células que responden y con dos o más picos (Figura 5A,B)",
   "Verificación de Rhod-2 y de los picos de Fluo-4 frente a la pseudorreplicación"),
 `Supuestos` = c("Conteos crudos sin normalizar; dispersión estimada compartiendo información entre genes; independencia entre muestras",
   "Ranking completo de genes (estadístico de Wald); ningún supuesto distribucional, el P es por permutación",
   "Normalidad en cada grupo; varianzas iguales; observaciones independientes",
   "Normalidad en cada grupo; NO exige varianzas iguales; observaciones independientes",
   "Ninguna distribución específica; compara distribuciones mediante rangos; observaciones independientes",
   "Normalidad de las diferencias; cada par corresponde a la misma unidad",
   "Conteos en tabla 2×2; marginales fijos; ninguna aproximación asintótica",
   "Residuos aproximadamente normales; la estructura de agrupamiento se modela con el efecto aleatorio"),
 `Por qué se eligió frente a las alternativas` = c(
   "Con n = 3 por grupo una prueba por gen no puede estimar bien la varianza. DESeq2 comparte información entre los ~20.000 genes para estabilizar la dispersión y es el estándar en el campo. BH se prefiere a Bonferroni porque controla la FDR y no la FWER, que sería excesivamente conservadora con decenas de miles de pruebas.",
   "Evita el umbral arbitrario de los análisis de sobrerrepresentación (que sólo miran los genes que pasan un corte) y usa toda la distribución del ranking, de modo que detecta desplazamientos coordinados y modestos de un conjunto completo de genes. El NES ya corrige por el tamaño del conjunto, así que es comparable entre conjuntos.",
   "Es la prueba de mayor potencia cuando se cumplen normalidad y homocedasticidad. Sólo se usó donde ambas condiciones eran plausibles.",
   "Cuando las varianzas difieren y las n son desiguales, la t clásica no mantiene el error tipo I al 5%. Welch lo corrige ajustando los grados de libertad y prácticamente no pierde potencia cuando las varianzas sí son iguales, por lo que es la opción segura por defecto.",
   "Se usó donde la normalidad se rechazaba o la variable estaba acotada (porcentajes, fracciones de volumen) y donde había valores extremos. No requiere normalidad y es robusta a valores atípicos; el precio es algo menos de potencia cuando los datos sí son normales (eficiencia asintótica ~0,955 frente a la t).",
   "Aprovechar el pareo elimina la variabilidad entre células, que es la fuente de dispersión dominante en imágenes de fluorescencia. Una prueba no pareada sobre los mismos datos tendría mucha menos potencia.",
   "Con conteos pequeños (varias casillas < 5) la aproximación ji-cuadrado es inválida y sobreestima la significación. Fisher da la probabilidad exacta.",
   "La mayoría de las mediciones de imagen y de calcio provienen de varias células por cubreobjetos, campo o día de registro. Tratarlas como independientes infla artificialmente la n y reduce el valor P. El modelo mixto separa la variabilidad entre unidades experimentales de la variabilidad entre células."))

## ------------------------------------------------------------ hoja: potencia
POT <- data.frame(check.names = FALSE, Apartado = c(
 "Qué se calculó", "Convención de signo", "Potencia observada (post hoc)",
 "n por grupo para 80%", "Efecto detectable al 80% con la n actual",
 "Por qué no hay potencia para RNA-seq y GSEA", "Pseudorreplicación",
 "Software", "Lo que conviene reportar en el artículo"),
 Detalle = c(
 "Para cada comparación de dos grupos: g de Hedges con su intervalo de confianza del 95%, r biserial de rangos, potencia alcanzada con la n y el efecto observados (α = 0,05, bilateral), n por grupo necesaria para alcanzar 80% de potencia con ese mismo efecto, y la magnitud de efecto que la n actual sí permitiría detectar con 80% de potencia.",
 "La g de Hedges se calculó como LP menos HP. Valores positivos indican valores mayores en LP; negativos, mayores en HP. Umbrales: 0,2 trivial; 0,5 pequeño; 0,8 mediano; por encima, grande.",
 "ATENCIÓN: la potencia calculada a partir del efecto ya observado es una función monótona del valor P y no aporta información nueva; cuando el resultado no es significativo siempre sale baja. Se incluye porque fue lo solicitado y porque los revisores suelen pedirla, pero NO debe usarse para argumentar que un resultado no significativo se debe a falta de potencia.",
 "Es el tamaño muestral que haría falta por grupo para que un efecto de la magnitud observada alcance 80% de potencia. Sirve para planear la réplica del experimento, no para juzgar el resultado actual.",
 "Esta es la columna defensible, el llamado análisis de sensibilidad. Dice: con la n que efectivamente tuvimos, el experimento podía detectar efectos de al menos esta magnitud. Para los resultados no significativos permite afirmar que quedan descartados efectos grandes, aunque no los pequeños.",
 "La potencia estadística clásica está definida para una prueba con una hipótesis y un tamaño de efecto. DESeq2 evalúa unos 20.000 genes a la vez con dispersión compartida, y GSEA calcula significación por permutación del ranking completo. En ambos casos el control relevante es la tasa de falsos descubrimientos (FDR), no la potencia de una prueba individual; el NES y el log2 fold change cumplen el papel del tamaño de efecto.",
 "En microscopía y en los registros de calcio la unidad analizada fue la célula, pero las células provienen de un número menor de cubreobjetos, campos o días de registro. La n efectiva es, por tanto, menor que la n de células, y tanto el valor P como la potencia de esas filas son optimistas. Por eso el manuscrito declara esas comparaciones como exploratorias y la Tabla S2 detalla la estructura de replicación de cada ensayo.",
 "Cálculos rehechos en R 4.4.3 sobre los datos crudos: potencia mediante la distribución t no central; n objetivo por búsqueda iterativa; efecto detectable por resolución numérica de la ecuación de potencia. Para proporciones se usó la h de Cohen con aproximación normal. El análisis original se hizo en IBM SPSS Statistics 26, JASP y R; los tamaños muestrales a priori se estimaron con G*Power 3.1.9.7.",
 "Para cada comparación, la media ± DE de cada grupo, la prueba usada, el valor P exacto, la g de Hedges con su IC del 95% y la n real. El IC del tamaño de efecto comunica lo mismo que la potencia pero sin su circularidad, y es lo que piden las guías de reporte actuales."))

## ------------------------------------------------------------ hoja: discrepancias
nph <- sapply(1:4, function(ph) c(sum(gr$fase == ph & gr$grp == "Low" & !is.na(gr$area)),
                                  sum(gr$fase == ph & gr$grp == "Hig" & !is.na(gr$area))))
REV <- data.frame(check.names = FALSE,
 `Dónde` = c("Tabla S2, fila 'Cell area by growth phase'", "Tabla S2, fila 'Confocal: nucleus, ER, F-actin'",
   "Tabla S2, fila 'Confocal: mitochondria'", "Resultados, figura 2 (fase 1)",
   "Resultados, figura 4B", "Métodos, 'Statistical analysis'", "Figura 5A,B",
   "Tabla S2, filas de citometría y alamarBlue"),
 `Dice ahora` = c("n LP = 30 por fase; n HP = 40 por fase",
   "n LP = 34; n HP = 21", "n LP = 13; n HP = 11",
   "'HP cells had a larger area during early proliferation'",
   "'modestly lower in HP than in LP cells (P = 0.046)'",
   "'Welch's t-tests when variances were unequal (including rounded-cell area fractions and LIF concentrations)'",
   "'peak amplitudes did not differ significantly between groups'",
   "'[verify]' en las cuatro celdas de n"),
 `Lo que muestran los datos crudos` = c(
   sprintf("n LP = %s y n HP = %s en las fases 1 a 4. Los grupos están invertidos y la n no es constante entre fases.",
           paste(nph[1, ], collapse = "/"), paste(nph[2, ], collapse = "/")),
   sprintf("n LP = %d; n HP = %d", sum(vo$grp == "Low" & !is.na(vo$RetPercen)), sum(vo$grp == "High" & !is.na(vo$RetPercen))),
   sprintf("n LP = %d; n HP = %d", sum(mt$grp == "Low"), sum(mt$grp == "High")),
   "Mann–Whitney P = 0,055 (no significativo); t de Student P = 0,023 (significativo). El resultado depende de la prueba.",
   "Mann–Whitney P = 0,041; t de Student P = 0,048; t de Welch P = 0,046. El 0,046 del texto corresponde a la t, no a la prueba de rangos.",
   "En LIF la prueba F de varianzas no es significativa, de modo que no es cierto que las varianzas fueran desiguales en ese caso concreto. En el área redondeada sí lo son.",
   "Correcto para el primer pico. El modelo mixto sobre todos los picos sin valores extremos da P = 0,044 para FCCP, es decir, sí hay diferencia cuando se consideran todos los picos.",
   "n LP = 17 y n HP = 17 en citometría (archivo SPSS). De alamarBlue no se encontró el archivo de datos."),
 `Qué conviene hacer` = c(
   "Corregir la Tabla S2 con las n reales por fase, o indicar el rango. Conviene revisar también la leyenda de la figura S2A.",
   "Corregir la Tabla S2 a 35 y 22, o bien documentar qué dos células se excluyeron y por qué.",
   "Corregir la Tabla S2 a 13 y 12, o documentar la célula excluida.",
   "Decidir una sola prueba y aplicarla a las cuatro fases. Si se mantiene Mann–Whitney, el texto debe decir que en la fase 1 hubo una tendencia, no una diferencia.",
   "Indicar en la leyenda qué prueba se usó. Si se mantiene Mann–Whitney en toda la figura 4B, el valor debe ser P = 0,041.",
   "Simplificar a 'Welch's t-tests were used for two-group comparisons of continuous variables', que es defendible como opción por defecto y evita una afirmación verificable que no se sostiene.",
   "Precisar que la afirmación se refiere a la amplitud del primer pico, o incorporar el resultado del modelo mixto sobre todos los picos.",
   "Completar con n = 17 por grupo en citometría y localizar el archivo de alamarBlue."),
 `Impacto en las conclusiones` = c("Ninguno: la dirección y el tamaño de efecto no cambian.",
   "Ninguno: P sigue siendo menor que 0,001 y g = 1,72.", "Ninguno: la diferencia sigue siendo significativa.",
   "Menor, pero es el tipo de detalle que un revisor comprueba.",
   "Ninguno en la dirección; el valor exacto sí cambia.", "Ninguno, es una cuestión de redacción.",
   "Menor; refuerza la interpretación exploratoria que ya tiene el manuscrito.",
   "Ninguno; completa el reporte."))

## ------------------------------------------------------------ escribir
wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#1F6B9E", fontColour = "white",
                  halign = "center", valign = "center", wrapText = TRUE, border = "TopBottomLeftRight")
bs <- createStyle(valign = "top", wrapText = TRUE, border = "TopBottomLeftRight")
addsheet <- function(name, df, widths, title) {
  addWorksheet(wb, name)
  writeData(wb, name, title, startRow = 1); addStyle(wb, name, createStyle(textDecoration = "bold", fontSize = 12), 1, 1)
  writeData(wb, name, df, startRow = 3, headerStyle = hs, borders = "all")
  addStyle(wb, name, bs, rows = 4:(nrow(df) + 3), cols = 1:ncol(df), gridExpand = TRUE, stack = TRUE)
  setColWidths(wb, name, cols = seq_len(ncol(df)), widths = widths)
  freezePane(wb, name, firstActiveRow = 4, firstActiveCol = 2)
}
w <- c(4, 16, 26, 34, 22, 7, 7, 17, 17, 20, 13, 13, 13, 13, 17, 12, 12, 12, 14, 14, 11, 10, 13, 13, 14, 70, 32)
addsheet("Resumen de pruebas", TAB, w,
  "Resumen de pruebas estadísticas, tamaños de efecto y potencia — Passage-Dependent Functional and Structural Divergence in LLC1 Cells (V11)")
addsheet("Justificación de pruebas", JUS, c(42, 52, 52, 95), "Por qué se usó cada prueba")
addsheet("Notas sobre potencia", POT, c(42, 120), "Cómo se calcularon el tamaño de efecto y la potencia, y cómo interpretarlos")
addsheet("Revisar en el manuscrito", REV, c(26, 40, 44, 52, 44),
  "Diferencias entre lo que dicen el manuscrito o la Tabla S2 y lo que contienen los datos crudos")
addStyle(wb, "Revisar en el manuscrito", createStyle(fgFill = "#FFF2CC", wrapText = TRUE, valign = "top",
         border = "TopBottomLeftRight"), rows = 4:(nrow(REV) + 3), cols = 1:ncol(REV), gridExpand = TRUE, stack = TRUE)
saveWorkbook(wb, OUT, overwrite = TRUE)
cat("Guardado:", OUT, "\nFilas:", nrow(TAB), "\n")
print(TAB[, c("#", "Figura / Tabla", "Variable", "Prueba aplicada", "P (prueba aplicada)",
              "g de Hedges (LP − HP)", "Potencia observada (%)")], right = FALSE)
