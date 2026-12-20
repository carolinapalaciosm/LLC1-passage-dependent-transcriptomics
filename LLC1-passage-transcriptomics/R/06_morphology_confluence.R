# ---------------------------------------------------------------------------
# Step 6. Adherent and rounded-cell area fractions from the Fiji output
# (Figure 2C and Figure S2B,C).
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

# =====================================================================
# Figuras de confluencia: area adherida y area redondeadas/desprendidas
# LP (pase bajo) primero, HP (pase alto) despues.
# Datos: OUTPUT_Confluencia_Manual/datos_confluencia_completos.csv (F3+F4, n = 8/grupo)
# Prueba: t de Welch (la misma que ttest_pooled_F3_F4.csv)
# =====================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

DIR <- "/path/to/LLC1_Validacion_Final/OUTPUT_Confluencia_Manual"
d <- read.csv(file.path(DIR, "datos_confluencia_completos.csv")) %>%
  mutate(Condicion = factor(Condicion, levels = c("LP", "HP")))   # LP primero

colores <- c(LP = "#EC807B", HP = "#236E9E")

figura <- function(var, titulo, subtitulo, archivo) {
  tt <- t.test(d[[var]][d$Condicion == "LP"], d[[var]][d$Condicion == "HP"])   # Welch
  p_txt <- if (tt$p.value < 0.001) "p < 0.001" else sprintf("p = %.3f", tt$p.value)
  rango <- range(d[[var]]); alto <- diff(rango)
  y_barra <- rango[2] + 0.12 * alto
  g <- ggplot(d, aes(Condicion, .data[[var]], fill = Condicion)) +
    geom_boxplot(width = 0.5, color = "black", outlier.shape = NA) +
    geom_jitter(shape = 18, size = 4, width = 0.08, color = "black") +
    annotate("segment", x = 1, xend = 2, y = y_barra, yend = y_barra) +
    annotate("text", x = 1.5, y = y_barra + 0.06 * alto, label = p_txt, size = 6) +
    scale_fill_manual(values = colores, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
    labs(title = titulo, subtitle = subtitulo, x = NULL, y = "% of field area") +
    theme_classic(base_size = 16) +
    theme(plot.title = element_text(face = "bold"),
          axis.text = element_text(color = "black", size = 15))
  ggsave(file.path(DIR, paste0(archivo, ".png")), g, width = 5.5, height = 6, dpi = 300)
  ggsave(file.path(DIR, paste0(archivo, ".pdf")), g, width = 5.5, height = 6)
  cat(var, ":", p_txt, "\n")
}

figura("PctAreaAdherida", "Adherent area\nF3+F4 combined",
       "Total confluence - rounded-cell area\nn = 8/group (F3+F4, 4+4)", "Figura_Box_Area_Adherida_LP_primero")
figura("PctAreaRedondeadas", "Rounded/detached area\nF3+F4 combined",
       "Manual annotation\nn = 8/group (F3+F4, 4+4)", "Figura_Box_Area_Redondeadas_LP_primero")
