# ---------------------------------------------------------------------------
# Reads the Belysa export of the multiplex immunoassay and writes a tidy
# workbook with per-well concentrations, duplicate CVs, standard curves and
# controls (Dataset S2).
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(readxl); library(openxlsx) })
f <- "/path/to/LLC1_data/Belysa_multiplex_export.xlsx"
sm <- suppressMessages(read_excel(f, sheet = "Summary", col_names = FALSE, .name_repair = "minimal"))
analytes <- as.character(unlist(sm[21, ]))[5:9]
map <- c("Analyte 19" = "IFNG", "Analyte 25" = "IL1B", "Analyte 26" = "IL2", "Analyte 51" = "LIF", "Analyte 77" = "TNFA")

get_sheet <- function(s) {
  x <- suppressMessages(read_excel(f, sheet = s, col_names = FALSE, .name_repair = "minimal"))
  cx <- apply(x, 1, function(r) paste(as.character(r), collapse = "|"))
  hr <- which(grepl("^Plate\\|Group\\|Location", gsub("NA", "", cx)))[1]
  h <- as.character(unlist(x[hr, ])); h[is.na(h)] <- paste0("V", seq_along(h))[is.na(h)]
  d <- as.data.frame(x[(hr + 1):nrow(x), ]); names(d) <- h
  d <- d[!is.na(d$Plate) & d$Plate != "Plate", ]
  d$Analito <- unname(map[s]); d
}
A <- do.call(rbind, lapply(names(map), get_sheet))
for (v in c("Result", "Avg. Result", "Expected")) A[[v]] <- suppressWarnings(as.numeric(A[[v]]))

unk <- A[grepl("Unknown", A$Group), ]
wells <- unk[!grepl(" ", unk$Location) & !is.na(unk$Result), ]            # pocillos individuales
avgs  <- unk[grepl(" ", unk$Location) & !is.na(unk$`Avg. Result`), ]      # promedio del duplicado

W <- reshape(wells[, c("Location", "Sample ID", "Analito", "Result")], idvar = c("Location", "Sample ID"),
             timevar = "Analito", direction = "wide"); names(W) <- sub("^Result\\.", "", names(W))
W <- W[order(W$Location), ]
M <- reshape(avgs[, c("Sample ID", "Location", "Analito", "Avg. Result")], idvar = c("Sample ID", "Location"),
             timevar = "Analito", direction = "wide"); names(M) <- sub("^Avg\\. Result\\.", "", names(M))
M <- M[order(as.integer(sub("Unknown", "", M$`Sample ID`))), ]
cat("== Promedio por muestra (pg/mL), con sus pocillos\n"); print(M, row.names = FALSE)

# CV entre duplicados
cv <- merge(wells[, c("Sample ID", "Analito", "Result")], NULL)
cvt <- aggregate(Result ~ `Sample ID` + Analito, data = wells, FUN = function(v) if (length(v) == 2) 100 * sd(v) / mean(v) else NA)
names(cvt)[3] <- "CV_pct"
cat("\n== CV% entre duplicados (resumen por analito)\n")
print(aggregate(CV_pct ~ Analito, data = cvt, FUN = function(v) round(c(mediana = median(v, na.rm = TRUE), max = max(v, na.rm = TRUE)), 1)))

# cuantificables: dentro del rango de la curva
std <- A[grepl("Standard", A$Group) & !is.na(A$Expected) & A$Expected > 0, ]
rng <- aggregate(Expected ~ Analito, data = std, FUN = function(v) c(min(v), max(v)))
cat("\n== Rango de la curva estandar (pg/mL)\n"); print(rng)
nd <- aggregate(Result ~ Analito, data = unk[!grepl(" ", unk$Location), ], FUN = function(v) sum(is.na(v)))
cat("\n== Valores no detectados por analito (de 20 pocillos)\n")
tot <- table(unk$Analito[!grepl(" ", unk$Location)])
for (a in unname(map)) { v <- unk$Result[unk$Analito == a & !grepl(" ", unk$Location)]
  cat(sprintf("  %-5s detectados %2d/%2d  mediana %8.2f\n", a, sum(!is.na(v)), length(v), median(v, na.rm = TRUE))) }

wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold", fgFill = "#E8E8E8", wrapText = TRUE)
ad <- function(n, d) { addWorksheet(wb, n); writeData(wb, n, d, headerStyle = hs); setColWidths(wb, n, 1:ncol(d), "auto") }
M2 <- M; M2$Muestra <- ""; M2$Grupo <- ""; M2 <- M2[, c("Sample ID", "Location", "Muestra", "Grupo", unname(map))]
ad("Promedio_por_muestra", M2); ad("Pocillos_individuales", W); ad("CV_duplicados", cvt)
ad("Curva_estandar", std[, c("Analito", "Sample ID", "Expected", "Avg. Result", "Fit")])
ad("Controles", A[grepl("Control", A$Group), c("Analito", "Sample ID", "Location", "Result")])
ad("Crudo", A)
saveWorkbook(wb, "/path/to/output/MILLIPLEX_Belysa_extraido.xlsx", overwrite = TRUE)
cat("\nGuardado.\n")
