# ---------------------------------------------------------------------------
# Builds Figure 6B (the five multiplex analytes on a logarithmic axis, with the
# lower limit of quantification of each analyte derived from the standard curve)
# and composes the final Figure 6 from the slide export.
# Paths below point to the original analysis machine. Edit them before running.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(ggplot2); library(openxlsx); library(png); library(grid) })
SP  <- "/path/to/work"
DIR <- "/path/to/output"
XL  <- file.path(DIR, "MILLIPLEX_Belysa_extraido.xlsx")
COL <- c(LP = "#EC817D", HP = "#1F6B9E")

## ---------------- panel B: cinco analitos, eje logaritmico ----------------
d <- read.xlsx(XL, "Promedio_por_muestra")
d$Grupo <- factor(rep(c("LP", "HP"), each = 5), levels = c("LP", "HP"))
an <- c(LIF = "LIF", IFNG = "IFN-\u03b3", IL1B = "IL-1\u03b2", IL2 = "IL-2", TNFA = "TNF-\u03b1")
std <- read.xlsx(XL, "Curva_estandar"); std <- std[!is.na(std$`Avg..Result`), ]
lloq <- sapply(split(std, std$Analito), function(s) { s <- s[order(s$Expected), ]
  rec <- 100 * s$`Avg..Result` / s$Expected
  dup <- duplicated(round(s$`Avg..Result`, 6)) | duplicated(round(s$`Avg..Result`, 6), fromLast = TRUE)
  good <- rec >= 80 & rec <= 120 & !dup
  i <- length(good); while (i >= 1 && good[i]) i <- i - 1; s$Expected[i + 1] })

long <- do.call(rbind, lapply(seq_along(an), function(j) { k <- names(an)[j]
  data.frame(xi = j, Grupo = d$Grupo, y = suppressWarnings(as.numeric(d[[k]]))) }))
long$Grupo <- factor(long$Grupo, levels = c("LP", "HP"))
long$xpos  <- long$xi + ifelse(long$Grupo == "LP", -0.17, 0.17)
seg <- data.frame(xi = seq_along(an), lloq = as.numeric(lloq[names(an)]))
# El sombreado marca a los analitos que quedaron por debajo de su limite.
# LIF esta muy por encima del suyo, asi que solo lleva la linea, no el bloque gris.
shade <- seg[seg$xi != 1, ]
YMIN <- 0.04; YMAX <- 6000

pB <- ggplot(long, aes(xpos, y, fill = Grupo)) +
  geom_rect(data = shade, inherit.aes = FALSE,
            aes(xmin = xi - 0.42, xmax = xi + 0.42, ymin = YMIN, ymax = lloq), fill = "grey91") +
  geom_segment(data = seg, inherit.aes = FALSE,
               aes(x = xi - 0.42, xend = xi + 0.42, y = lloq, yend = lloq),
               linetype = "22", linewidth = 0.5, colour = "grey30") +
  geom_boxplot(aes(group = interaction(xi, Grupo)), width = 0.3, outlier.shape = NA,
               linewidth = 0.4, na.rm = TRUE) +
  geom_point(shape = 21, size = 2, fill = "white", stroke = 0.55, na.rm = TRUE,
             position = position_jitter(width = 0.05, height = 0, seed = 7)) +
  annotate("segment", x = 0.83, xend = 1.17, y = 3100, yend = 3100, linewidth = 0.4) +
  annotate("text", x = 1, y = 4300, label = "P = 0.0003", size = 3.4) +
  annotate("text", x = 1, y = 215, label = "LLOQ", size = 2.6, colour = "grey30") +
  annotate("text", x = 3.17, y = 0.42, label = "not\ndetected", size = 2.6,
           colour = "grey30", lineheight = 0.9) +
  scale_fill_manual(values = COL, name = NULL) +
  scale_x_continuous(breaks = seq_along(an), labels = unname(an),
                     limits = c(0.45, 5.55), expand = c(0, 0)) +
  scale_y_log10(limits = c(YMIN, YMAX), breaks = c(0.1, 1, 10, 100, 1000),
                labels = c("0.1", "1", "10", "100", "1000"), expand = c(0, 0)) +
  labs(x = NULL, y = "Concentration in conditioned medium (pg/mL)") +
  theme_classic(base_size = 11) +
  theme(legend.position = c(0.94, 0.94), legend.direction = "horizontal",
        legend.key.size = unit(10, "pt"), legend.background = element_blank(),
        axis.title.y = element_text(size = 10),
        axis.text.x = element_text(colour = "black", size = 11, face = "bold"),
        axis.text.y = element_text(colour = "black"),
        plot.margin = margin(6, 10, 2, 6))
BPNG <- file.path(DIR, "Fig6B_MILLIPLEX_5analitos.png")
ggsave(BPNG, pB, width = 7.6, height = 3.4, dpi = 600, bg = "white")
cat("panel B:", BPNG, "\n")

## ---------------- composicion de la figura 6 ----------------
src <- file.path(SP, "slides_hi", "slide6.png")           # exportacion 4000 x 3000
im <- readPNG(src); if (dim(im)[3] == 4) im <- im[, , 1:3]
ink <- apply(im, c(1, 2), function(q) any(q < 0.97))
rs  <- apply(ink, 1, any)
# banda blanca mas ancha de la mitad superior: separa el heatmap de los lollipops
r <- rle(rs); e <- cumsum(r$lengths); s <- e - r$lengths + 1
gaps <- which(!r$values & r$lengths > 15 & s > 0.3 * nrow(ink) & e < 0.85 * nrow(ink))
split_row <- if (length(gaps)) round((s[gaps[1]] + e[gaps[1]]) / 2) else round(nrow(ink) * 0.583)
last_row  <- max(which(rs))
cat("corte en fila", split_row, "de", nrow(ink), "| ultima fila con tinta", last_row, "\n")

topI <- ink[1:split_row, , drop = FALSE]
cTop <- range(which(apply(topI, 2, any)))
# La diapositiva trae, arriba a la derecha, el panel antiguo de LIF solo. Se busca
# el corte vertical en blanco que lo separa del heatmap para dejarlo fuera.
cc <- apply(topI, 2, any)
rc <- rle(cc); ec <- cumsum(rc$lengths); sc <- ec - rc$lengths + 1
cand <- which(!rc$values & rc$lengths > 80 & sc > 0.3 * ncol(ink) & ec < 0.72 * ncol(ink))
cut_col <- if (length(cand)) round((sc[cand[1]] + ec[cand[1]]) / 2) else cTop[2]
M <- 40                                                    # margen de respiro
c1 <- max(1, cTop[1] - M); c2 <- min(ncol(ink), cut_col)
# Dentro de ese recorte queda la etiqueta "B" del lollipop, abajo a la izquierda.
# Se limita el alto a la ultima fila con tinta ignorando esa franja izquierda.
inner <- topI[, round(c1 + 0.28 * (c2 - c1)):c2, drop = FALSE]
r_end <- max(which(apply(inner, 1, any))) + 25
cat("corte vertical en", cut_col, "| alto del heatmap", r_end, "\n")
topBand <- im[1:min(r_end, split_row), c1:c2, , drop = FALSE]
# La "B" del lollipop queda abajo a la izquierda, por debajo del heatmap: se borra,
# porque en la figura nueva ese panel pasa a ser C.
hm_left <- min(which(apply(ink[round(split_row * 0.88):(split_row - 90), , drop = FALSE], 2, any)))
wrow <- round(nrow(topBand) * 0.945)
if (hm_left > c1 + 20 && wrow < nrow(topBand))
  topBand[wrow:nrow(topBand), 1:(hm_left - c1 - 10), ] <- 1
cat("borrado el bloque inferior izquierdo hasta la columna", hm_left - c1 - 10, "\n")
botBand <- im[(split_row + 1):last_row, , , drop = FALSE]
cat("A:", dim(topBand)[2], "x", dim(topBand)[1], " C:", dim(botBand)[2], "x", dim(botBand)[1], "\n")

W <- dim(topBand)[2]                                       # el heatmap manda el ancho: no se amplia
hTop <- dim(topBand)[1]
hBot <- round(dim(botBand)[1] * W / dim(botBand)[2])       # los lollipops se reducen, no se estiran
pb <- readPNG(BPNG); if (dim(pb)[3] == 4) pb <- pb[, , 1:3]
ib <- apply(pb, c(1, 2), function(q) any(q < 0.985))
rr <- range(which(apply(ib, 1, any))); cc <- range(which(apply(ib, 2, any)))
pb <- pb[rr[1]:rr[2], cc[1]:cc[2], , drop = FALSE]
wMid <- 0.90
hMidImg <- round(dim(pb)[1] * (W * wMid) / dim(pb)[2])
PAD  <- round(W * 0.022)
hMid <- hMidImg + PAD
hBo2 <- hBot + PAD
H <- hTop + hMid + hBo2
FS <- W / 1772 * 14.5      # mismo tamano que la "A" que ya trae la diapositiva

png(file.path(DIR, "Fig6_with_LIF.png"), width = W, height = H, res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(hTop, hMid, hBo2), "null"))))
pushViewport(viewport(layout.pos.row = 1))
grid.raster(topBand, width = 1, height = 1, interpolate = FALSE)   # la "A" ya viene en la diapositiva
popViewport()
pushViewport(viewport(layout.pos.row = 2))
grid.raster(pb, x = 0.5, y = hMidImg / 2 / hMid, width = wMid, height = hMidImg / hMid)
grid.text("B", x = 0.012, y = 1 - PAD / 2 / hMid, just = c("left", "centre"),
          gp = gpar(fontsize = FS, fontface = "bold"))
popViewport()
pushViewport(viewport(layout.pos.row = 3))
grid.raster(botBand, y = hBot / 2 / hBo2, width = 1, height = hBot / hBo2)
grid.text("C", x = 0.012, y = 1 - PAD / 2 / hBo2, just = c("left", "centre"),
          gp = gpar(fontsize = FS, fontface = "bold"))
popViewport(); popViewport()
dev.off()
cat("Figura 6:", W, "x", H, "px\n")
