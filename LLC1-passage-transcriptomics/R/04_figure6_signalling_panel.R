# ---------------------------------------------------------------------------
# Step 4. Curated 58-gene extracellular-signalling panel: heatmap and
# per-category GSEA lollipop plots (Figure 6A and 6C).
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

# =====================================================================
# Figura 6 corregida - Firma CIFS (Cancer Immunomodulatory Factors Secreted)
# ---------------------------------------------------------------------
# DOS paneles:
#   6A = heatmap de los genes CIFS diferencialmente expresados, en dos bloques
#        (mas altos en LP | mas altos en HP), LP a la izquierda
#   6B = lollipop grande (ancho, va abajo): log2FC de TODOS los genes CIFS
#        expresados, por categoria, con el NES/padj de cada categoria
# El dot plot ligando-receptor anterior pasa a suplementaria (casi todos los
# pares tenian log2(CS_HP/CS_LP) cercano a 0).
#
# Por que por categoria y no la firma "unificada": la firma unificada
# (NES = -2.57) mezcla 3 categorias enriquecidas en LP con Redox/DAMPs,
# que esta enriquecida en HP (NES = +1.59, padj = 0.038). Un solo NES
# esconde esa direccion opuesta.
# GSEA: pipeline original (fgsea, lista ordenada por log2FC HP vs LP),
#   resultados en LLC Transcriptomica/07_GSEA/09_CIFS/GSEA_CIFS_All_results.csv
# Salidas: OUTPUT_Figura6_CIFS/
# =====================================================================
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(pheatmap); library(RColorBrewer); library(DESeq2)
})
BASE <- "/path/to/transcriptomics"
setwd(file.path(BASE, "LLC1_Validacion_Final"))
OUT <- "OUTPUT_Figura6_CIFS"; dir.create(OUT, showWarnings = FALSE)
COL_LP <- "#EC817D"; COL_HP <- "#1F6B9E"
PADJ <- 0.05; LFC <- 0.5

# Lista CIFS (identica a la del pipeline, seccion 18)
cifs_genes <- list(
  Cytokines_Ligands = c("LIF","VEGFD","PTN","EREG","WNT11","WNT7B","DKK2","BMP8B",
                        "IGFBP7","SEMA3B","NTN1","NTN4","CX3CL1","IL18BP","TGFBI"),
  ECM_Immunomodulatory = c("FN1","THBS1","THBS2","LUM","DCN","HSPG2","LCN2","CLU","ADAMTS1",
                           "ADAMTS9","MMP14","MASP1","C3","C1RL","C1S1"),
  Redox_DAMPs = c("PRDX1","PRDX2","PRDX3","PRDX6","S100A1","S100A3","S100A10","LGALS1",
                  "HSPA5","HSPA2","HSPA1L","HSPA12B","ENO3"),
  Shed_Receptors = c("IL6RA","IL6ST","IL1R1","IL10RB","IL17RD","OSMR","TGFBR2","TGFBR3",
                     "PDGFRA","TNFRSF18","TNFRSF21","EFNB2","SEMA6B","SEMA6C","SEMA4C"))
etq_cat <- c(Cytokines_Ligands = "Cytokines / ligands", ECM_Immunomodulatory = "ECM / immunomodulatory",
             Redox_DAMPs = "Redox / DAMPs", Shed_Receptors = "Shed receptors")
# Colores de categoria distintos del salmon/azul de LP/HP
col_cat <- c("Cytokines / ligands" = "#2A9D8F", "ECM / immunomodulatory" = "#E9A23B",
             "Redox / DAMPs" = "#8E5BA8", "Shed receptors" = "#7F7F7F")

cat_df <- bind_rows(lapply(names(cifs_genes), function(k) data.frame(SYM_UP = cifs_genes[[k]], cat_key = k)))
de <- read.csv("02_DESeq2_Results/DESeq2_results_High_vs_Low_full.csv") %>% mutate(SYM_UP = toupper(SYMBOL))
cifs <- de %>% inner_join(cat_df, by = "SYM_UP") %>% filter(!is.na(log2FoldChange), !is.na(padj)) %>%
  distinct(SYMBOL, .keep_all = TRUE) %>%
  mutate(Category = factor(etq_cat[cat_key], levels = etq_cat),
         DE = padj < PADJ & abs(log2FoldChange) >= LFC,
         Higher = factor(ifelse(log2FoldChange < 0, "Higher in LP", "Higher in HP"), levels = c("Higher in LP", "Higher in HP")))
cat("Genes CIFS en la lista:", nrow(cat_df), " con datos:", nrow(cifs), " DE:", sum(cifs$DE), "\n")

gsea <- read.csv(file.path(BASE, "LLC Transcriptomica/07_GSEA/09_CIFS/GSEA_CIFS_All_results.csv")) %>%
  mutate(Category = etq_cat[pathway]) %>% select(Category, NES, padj, size)
uni <- read.csv(file.path(BASE, "LLC Transcriptomica/07_GSEA/09_CIFS/Unified/GSEA_CIFS_unified_result.csv"))
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))
print(gsea)

# ---------------- Panel 6A: heatmap de CIFS DE ----------------
dds <- readRDS("VALIDACION_FINAL/dds_DESeq2.rds")
vst_mat <- assay(varianceStabilizingTransformation(dds, blind = FALSE))
rownames(vst_mat) <- sub("\\..*$", "", rownames(vst_mat))
meta  <- read.csv("Factors.csv")
orden <- c(meta$ID[meta$Condition == "Low"], meta$ID[meta$Condition == "High"])
pase  <- factor(ifelse(meta$Condition[match(orden, meta$ID)] == "Low", "LP", "HP"), levels = c("LP", "HP"))
ann   <- data.frame(Passage = pase, row.names = orden)

sig <- cifs %>% filter(DE, ensembl_clean %in% rownames(vst_mat))
z_bloque <- function(g) {
  m <- vst_mat[g$ensembl_clean, orden, drop = FALSE]; rownames(m) <- g$SYMBOL
  m <- t(scale(t(m))); m[m > 2] <- 2; m[m < -2] <- -2
  if (nrow(m) > 2) m[hclust(dist(m))$order, , drop = FALSE] else m
}
z_lp <- z_bloque(sig %>% filter(log2FoldChange < 0)); z_hp <- z_bloque(sig %>% filter(log2FoldChange > 0))
zA <- rbind(z_lp, z_hp)
ann_row <- data.frame(Category = sig$Category[match(rownames(zA), sig$SYMBOL)],
                      `Higher in` = factor(c(rep("LP", nrow(z_lp)), rep("HP", nrow(z_hp))), levels = c("LP", "HP")),
                      row.names = rownames(zA), check.names = FALSE)
for (ext in c("png", "pdf")) {
  pheatmap(zA, annotation_col = ann, annotation_row = ann_row,
           annotation_colors = list(Passage = c(LP = COL_LP, HP = COL_HP), `Higher in` = c(LP = COL_LP, HP = COL_HP),
                                    Category = col_cat[levels(droplevels(ann_row$Category))]),
           cluster_cols = FALSE, cluster_rows = FALSE, gaps_row = nrow(z_lp), gaps_col = sum(pase == "LP"),
           color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), breaks = seq(-2, 2, length.out = 101),
           border_color = "grey85", fontsize = 13, fontsize_row = 12, fontsize_col = 13,
           annotation_names_row = FALSE, cellheight = 14, cellwidth = 40,
           main = sprintf("Differentially expressed CIFS genes\n(%d of %d; padj < %.2f, |log2FC| \u2265 %.1f)",
                          nrow(zA), nrow(cifs), PADJ, LFC),
           filename = file.path(OUT, paste0("FINAL_Fig6A_CIFS_heatmap.", ext)), width = 8, height = 13)
}

# ---------------- Panel 6B: lollipop grande (todos los CIFS) ----------------
etq_facet <- gsea %>% mutate(lab = sprintf("%s\nNES = %+.2f, padj = %s", Category, NES, fmt_p(padj)))
dB <- cifs %>% mutate(facet = factor(etq_facet$lab[match(as.character(Category), etq_facet$Category)],
                                     levels = etq_facet$lab[match(etq_cat, etq_facet$Category)]),
                      Significance = factor(ifelse(DE, "DE (padj < 0.05, |log2FC| \u2265 0.5)", "Not DE"),
                                            levels = c("DE (padj < 0.05, |log2FC| \u2265 0.5)", "Not DE"))) %>%
  group_by(facet) %>% arrange(log2FoldChange, .by_group = TRUE) %>% ungroup() %>%
  mutate(gen = factor(SYMBOL, levels = unique(SYMBOL)))
gB <- ggplot(dB, aes(gen, log2FoldChange)) +
  geom_hline(yintercept = 0, color = "grey30") +
  geom_hline(yintercept = c(-LFC, LFC), linetype = "dashed", color = "grey65") +
  geom_segment(aes(xend = gen, y = 0, yend = log2FoldChange, color = Higher), linewidth = 1) +
  geom_point(aes(color = Higher, shape = Significance), size = 4.2, stroke = 1.3, fill = "white") +
  scale_color_manual(values = c("Higher in LP" = COL_LP, "Higher in HP" = COL_HP), name = NULL) +
  scale_shape_manual(values = c(16, 21), name = NULL, drop = TRUE,
                     guide = if (all(dB$DE)) "none" else "legend") +
  facet_grid(. ~ facet, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "log2FC (HP vs LP)",
       title = "CIFS genes by category (GSEA per category; NES < 0 = enriched in LP, NES > 0 = enriched in HP)") +
  theme_bw(base_size = 15) +
  theme(panel.grid = element_blank(), axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic", size = 13),
        strip.text = element_text(face = "bold", size = 12), strip.background = element_rect(fill = "grey95"),
        legend.position = "bottom", plot.title = element_text(face = "bold", size = 15))
ggsave(file.path(OUT, "FINAL_Fig6B_CIFS_lollipop.png"), gB, width = 17, height = 6.5, dpi = 300)
ggsave(file.path(OUT, "FINAL_Fig6B_CIFS_lollipop.pdf"), gB, width = 17, height = 6.5)

write.csv(cifs %>% select(Category, SYMBOL, baseMean, log2FoldChange, padj, DE, Higher) %>% arrange(Category, log2FoldChange),
          file.path(OUT, "FINAL_Fig6_CIFS_genes.csv"), row.names = FALSE)
write.csv(gsea, file.path(OUT, "FINAL_Fig6_CIFS_GSEA_by_category.csv"), row.names = FALSE)

options(width = 200)
cat("\nUnificada: NES", uni$NES, "padj", uni$padj, "\n")
cat("\nDE mas altos en LP:", rownames(z_lp), "\nDE mas altos en HP:", rownames(z_hp), "\n")
print(as.data.frame(sig %>% select(Category, SYMBOL, log2FoldChange, padj) %>% arrange(log2FoldChange)))
