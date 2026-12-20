# ---------------------------------------------------------------------------
# Step 3. Global differential expression panels (heatmap, PCA, volcano, GO lollipop).
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

# =====================================================================
# Figura 6 corregida - Expresion diferencial HP vs LP (DOS paneles)
# ---------------------------------------------------------------------
#   6A = heatmap de los DEGs principales (solo genes codificantes), LP a la izquierda
#   6B = lollipop grande de procesos GO (GSEA), agrupados por macroproceso, con NES y padj
#   Suplementaria: PCA con colores corregidos (LP salmon, HP azul), sin elipses
#
# Por que GSEA y no Enrichr: la Fig. 6D anterior (Enrichr) mostraba conteos de genes
# sin estadistica y 6 de 16 terminos tenian padj > 0.05. Aqui todos los terminos
# vienen de fgsea sobre la lista completa ordenada por log2FC (HP vs LP), GO BP de
# MSigDB, padj BH (OUTPUT_LLC1_REANALYSIS/01_GSEA_GO/GSEA_GO_full.csv), igual que la Fig. 7.
# NES > 0 = enriquecido en HP; NES < 0 = enriquecido en LP.
# Salidas: OUTPUT_Figura6_corregida/
# =====================================================================
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(pheatmap); library(RColorBrewer); library(DESeq2)
  library(ggrepel); library(org.Mm.eg.db)
})
select <- dplyr::select   # org.Mm.eg.db/AnnotationDbi enmascara select()
setwd("/path/to/LLC1_Validacion_Final")
OUT <- "OUTPUT_Figura6_corregida"; dir.create(OUT, showWarnings = FALSE)
COL_LP <- "#EC817D"; COL_HP <- "#1F6B9E"
PADJ <- 0.05; LFC <- 0.5          # mismos cortes de la figura original (2433 DEGs)

de  <- read.csv("02_DESeq2_Results/DESeq2_results_High_vs_Low_full.csv")
dds <- readRDS("VALIDACION_FINAL/dds_DESeq2.rds")
vst_mat <- assay(varianceStabilizingTransformation(dds, blind = FALSE))
rownames(vst_mat) <- sub("\\..*$", "", rownames(vst_mat))
meta  <- read.csv("Factors.csv")
orden <- c(meta$ID[meta$Condition == "Low"], meta$ID[meta$Condition == "High"])   # LP primero
pase  <- factor(ifelse(meta$Condition[match(orden, meta$ID)] == "Low", "LP", "HP"), levels = c("LP", "HP"))
ann   <- data.frame(Passage = pase, row.names = orden)
ann_col <- list(Passage = c(LP = COL_LP, HP = COL_HP))

# Tipo de gen (para dejar solo codificantes; quita miRNA, snoRNA, etc.)
tipo <- suppressMessages(AnnotationDbi::select(org.Mm.eg.db, keys = unique(na.omit(de$SYMBOL)),
                                               keytype = "SYMBOL", columns = "GENETYPE")) %>%
  distinct(SYMBOL, .keep_all = TRUE)
de <- de %>% left_join(tipo, by = "SYMBOL")

degs <- de %>% filter(!is.na(padj), padj < PADJ, abs(log2FoldChange) >= LFC)
cat("DEGs:", nrow(degs), " mas altos en HP:", sum(degs$log2FoldChange > 0),
    " mas altos en LP:", sum(degs$log2FoldChange < 0), "\n")
cat("DEGs no codificantes excluidos del heatmap:", sum(degs$GENETYPE != "protein-coding" | is.na(degs$GENETYPE)), "\n")

# ---------------- Panel 6A: heatmap top DEGs ----------------
N_LADO <- 25
top <- degs %>% filter(GENETYPE == "protein-coding", ensembl_clean %in% rownames(vst_mat)) %>%
  distinct(SYMBOL, .keep_all = TRUE)
top_lp <- top %>% filter(log2FoldChange < 0) %>% arrange(padj) %>% slice_head(n = N_LADO)
top_hp <- top %>% filter(log2FoldChange > 0) %>% arrange(padj) %>% slice_head(n = N_LADO)
z_bloque <- function(g) {
  m <- vst_mat[g$ensembl_clean, orden, drop = FALSE]; rownames(m) <- g$SYMBOL
  m <- t(scale(t(m))); m[m > 2] <- 2; m[m < -2] <- -2
  m[hclust(dist(m))$order, , drop = FALSE]
}
z_lp <- z_bloque(top_lp); z_hp <- z_bloque(top_hp)
zA <- rbind(z_lp, z_hp)
ann_row <- data.frame(`Higher in` = factor(c(rep("LP", nrow(z_lp)), rep("HP", nrow(z_hp))), levels = c("LP", "HP")),
                      row.names = rownames(zA), check.names = FALSE)
for (ext in c("png", "pdf")) {
  pheatmap(zA, annotation_col = ann, annotation_row = ann_row,
           annotation_colors = list(Passage = ann_col$Passage, `Higher in` = ann_col$Passage),
           cluster_cols = FALSE, cluster_rows = FALSE, gaps_row = nrow(z_lp), gaps_col = sum(pase == "LP"),
           color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), breaks = seq(-2, 2, length.out = 101),
           border_color = NA, fontsize = 12, fontsize_row = 10, fontsize_col = 12, annotation_names_row = FALSE,
           main = sprintf("Top %d protein-coding DEGs\nhigher in LP and in HP (by padj)\n%s DEGs in total (padj < %.2f, |log2FC| \u2265 %.1f)",
                          N_LADO, format(nrow(degs), big.mark = ","), PADJ, LFC),
           filename = file.path(OUT, paste0("FINAL_Fig6A_topDEG_heatmap.", ext)), width = 7.5, height = 12)
}
write.csv(bind_rows(top_lp, top_hp) %>% mutate(higher_in = ifelse(log2FoldChange < 0, "LP", "HP")) %>%
            select(higher_in, SYMBOL, ensembl_clean, baseMean, log2FoldChange, padj),
          file.path(OUT, "FINAL_Fig6A_genes.csv"), row.names = FALSE)

# Version alternativa: todos los DEGs (vista global, sin nombres de genes)
z_all <- vst_mat[intersect(degs$ensembl_clean, rownames(vst_mat)), orden]
z_all <- t(scale(t(z_all))); z_all[z_all > 2] <- 2; z_all[z_all < -2] <- -2
for (ext in c("png", "pdf")) {
  pheatmap(z_all, annotation_col = ann, annotation_colors = ann_col,
           cluster_cols = FALSE, cluster_rows = TRUE, show_rownames = FALSE, gaps_col = sum(pase == "LP"),
           color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), breaks = seq(-2, 2, length.out = 101),
           border_color = NA, fontsize = 12, treeheight_row = 30,
           main = sprintf("All DEGs (n = %s)", format(nrow(z_all), big.mark = ",")),
           filename = file.path(OUT, paste0("ALT_Fig6A_allDEG_heatmap.", ext)), width = 5.5, height = 8)
}

# ---------------- Panel 6B: lollipop GO (GSEA) ----------------
go <- read.csv("OUTPUT_LLC1_REANALYSIS/01_GSEA_GO/GSEA_GO_full.csv")
terminos <- tribble(
  ~pathway, ~etiqueta, ~grupo,
  # ---- Enriquecidos en LP ----
  "GOBP_EXTRACELLULAR_STRUCTURE_ORGANIZATION",            "Extracellular structure organization", "ECM organization",
  "GOBP_COLLAGEN_FIBRIL_ORGANIZATION",                    "Collagen fibril organization", "ECM organization",
  "GOBP_EXTRACELLULAR_MATRIX_ASSEMBLY",                   "Extracellular matrix assembly", "ECM organization",
  "GOBP_REGULATION_OF_EXTRACELLULAR_MATRIX_ORGANIZATION", "Regulation of ECM organization", "ECM organization",
  "GOBP_CELL_SUBSTRATE_ADHESION",                         "Cell-substrate adhesion", "Adhesion",
  "GOBP_CELL_MATRIX_ADHESION",                            "Cell-matrix adhesion", "Adhesion",
  "GOBP_CELL_SUBSTRATE_JUNCTION_ORGANIZATION",            "Cell-substrate junction organization", "Adhesion",
  "GOBP_FOCAL_ADHESION_ASSEMBLY",                         "Focal adhesion assembly", "Adhesion",
  "GOBP_INTEGRIN_MEDIATED_SIGNALING_PATHWAY",             "Integrin-mediated signaling", "Adhesion",
  "GOBP_AMEBOIDAL_TYPE_CELL_MIGRATION",                   "Ameboidal-type cell migration", "Migration and\nsignaling",
  "GOBP_EPITHELIAL_TO_MESENCHYMAL_TRANSITION",            "Epithelial-to-mesenchymal transition", "Migration and\nsignaling",
  "GOBP_RESPONSE_TO_TRANSFORMING_GROWTH_FACTOR_BETA",     "Response to TGF-\u03b2", "Migration and\nsignaling",
  "GOBP_WNT_SIGNALING_PATHWAY",                           "Wnt signaling", "Migration and\nsignaling",
  "GOBP_NOTCH_SIGNALING_PATHWAY",                         "Notch signaling", "Migration and\nsignaling",
  "GOBP_ERBB_SIGNALING_PATHWAY",                          "ERBB signaling", "Migration and\nsignaling",
  # ---- Enriquecidos en HP ----
  "GOBP_CYTOPLASMIC_TRANSLATION",                         "Cytoplasmic translation", "Translation and\nribosome",
  "GOBP_RIBOSOME_BIOGENESIS",                             "Ribosome biogenesis", "Translation and\nribosome",
  "GOBP_RRNA_PROCESSING",                                 "rRNA processing", "Translation and\nribosome",
  "GOBP_MITOCHONDRIAL_TRANSLATION",                       "Mitochondrial translation", "Translation and\nribosome",
  "GOBP_OXIDATIVE_PHOSPHORYLATION",                       "Oxidative phosphorylation", "Mitochondrial\nrespiration",
  "GOBP_CELLULAR_RESPIRATION",                            "Cellular respiration", "Mitochondrial\nrespiration",
  "GOBP_ELECTRON_TRANSPORT_CHAIN",                        "Electron transport chain", "Mitochondrial\nrespiration",
  "GOBP_MITOCHONDRIAL_RESPIRATORY_CHAIN_COMPLEX_ASSEMBLY", "Respiratory chain complex assembly", "Mitochondrial\nrespiration",
  "GOBP_ESTABLISHMENT_OF_PROTEIN_LOCALIZATION_TO_MITOCHONDRIAL_MEMBRANE", "Protein localization to mito. membrane", "Mitochondrial\nrespiration",
  "GOBP_PROTEASOME_ASSEMBLY",                             "Proteasome assembly", "Proteostasis and\nDNA replication",
  "GOBP_DNA_TEMPLATED_DNA_REPLICATION",                   "DNA-templated DNA replication", "Proteostasis and\nDNA replication",
  "GOBP_CHROMOSOME_SEGREGATION",                          "Chromosome segregation", "Proteostasis and\nDNA replication")
dB <- terminos %>% inner_join(go %>% select(pathway, NES, padj, size), by = "pathway")
stopifnot(nrow(dB) == nrow(terminos), all(dB$padj < 0.05))
dB <- dB %>%
  mutate(Enriched = factor(ifelse(NES > 0, "Enriched in HP", "Enriched in LP"), levels = c("Enriched in LP", "Enriched in HP")),
         grupo = factor(grupo, levels = unique(terminos$grupo)),
         etiqueta = factor(etiqueta, levels = rev(terminos$etiqueta)),
         padj_lab = ifelse(padj < 0.001, formatC(padj, format = "e", digits = 1), sprintf("%.3f", padj)))
gB <- ggplot(dB, aes(NES, etiqueta)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_segment(aes(x = 0, xend = NES, yend = etiqueta, color = Enriched), linewidth = 1.1) +
  geom_point(aes(color = Enriched, size = size)) +
  geom_text(aes(label = paste0("padj = ", padj_lab), x = ifelse(NES > 0, NES + 0.22, NES - 0.22),
                hjust = ifelse(NES > 0, 0, 1)), size = 4) +
  scale_color_manual(values = c("Enriched in LP" = COL_LP, "Enriched in HP" = COL_HP), name = NULL) +
  scale_size_continuous(range = c(3, 8), name = "Genes in set") +
  scale_x_continuous(limits = c(-4.4, 5.1), breaks = -3:4) +
  facet_grid(grupo ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Normalized enrichment score (NES)", y = NULL,
       title = "GO biological processes differing between passages (GSEA, HP vs LP; all padj < 0.05)") +
  theme_bw(base_size = 15) +
  theme(panel.grid = element_blank(), axis.text = element_text(color = "black"),
        strip.text = element_text(face = "bold", size = 12), strip.text.y = element_text(angle = 0),
        strip.background = element_rect(fill = "grey95"),
        legend.position = "bottom", plot.title = element_text(face = "bold", size = 15)) +
  guides(color = guide_legend(order = 1, override.aes = list(size = 5)))
ggsave(file.path(OUT, "FINAL_Fig6B_GO_GSEA_lollipop.png"), gB, width = 13, height = 11, dpi = 300)
ggsave(file.path(OUT, "FINAL_Fig6B_GO_GSEA_lollipop.pdf"), gB, width = 13, height = 11)
write.csv(dB %>% select(grupo, pathway, etiqueta, size, NES, padj), file.path(OUT, "FINAL_Fig6B_table.csv"), row.names = FALSE)

# Terminos de la Fig. 6D anterior (Enrichr) y su resultado en GSEA, para el texto/revisor
viejos <- c("GOBP_REGULATION_OF_EXTRACELLULAR_MATRIX_ASSEMBLY", "GOBP_REGULATION_OF_LENS_FIBER_CELL_DIFFERENTIATION",
            "GOBP_LUNG_EPITHELIUM_DEVELOPMENT", "GOBP_ERBB2_SIGNALING_PATHWAY", "GOBP_ERBB2_EGFR_SIGNALING_PATHWAY",
            "GOBP_REGULATION_OF_ENDOPLASMIC_RETICULUM_UNFOLDED_PROTEIN_RESPONSE", "GOBP_CELL_SUBSTRATE_JUNCTION_ASSEMBLY",
            "GOBP_POSITIVE_REGULATION_OF_CELL_CYCLE", "GOBP_PROTEASOME_ASSEMBLY", "GOBP_CELLULAR_RESPIRATION",
            "GOBP_OXIDATIVE_PHOSPHORYLATION", "GOBP_AEROBIC_RESPIRATION", "GOBP_MITOCHONDRIAL_OUTER_MEMBRANE_ORGANIZATION",
            "GOBP_CYTOPLASMIC_TRANSLATION", "GOBP_TRANSLATION")
write.csv(go %>% filter(pathway %in% viejos) %>% select(pathway, size, NES, padj) %>% arrange(padj),
          file.path(OUT, "Terminos_Fig6D_anterior_en_GSEA.csv"), row.names = FALSE)

# ---------------- Suplementaria: PCA corregido ----------------
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
pc  <- prcomp(t(assay(vsd)[order(rowVars(assay(vsd)), decreasing = TRUE)[1:500], ]))
ve  <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
dP  <- data.frame(pc$x[, 1:2], ID = rownames(pc$x)) %>%
  mutate(Passage = factor(ifelse(meta$Condition[match(ID, meta$ID)] == "Low", "LP", "HP"), levels = c("LP", "HP")))
gP <- ggplot(dP, aes(PC1, PC2, color = Passage)) +
  geom_hline(yintercept = 0, color = "grey85") + geom_vline(xintercept = 0, color = "grey85") +
  geom_point(size = 6) +
  geom_text_repel(aes(label = ID), size = 4.5, color = "black", box.padding = 0.6, seed = 1) +
  scale_color_manual(values = c(LP = COL_LP, HP = COL_HP), name = NULL) +
  labs(x = sprintf("PC1 (%d%% variance)", ve[1]), y = sprintf("PC2 (%d%% variance)", ve[2]),
       title = "PCA (VST, top 500 variable genes)") +
  theme_bw(base_size = 15) +
  theme(panel.grid = element_blank(), axis.text = element_text(color = "black"),
        plot.title = element_text(face = "bold"), legend.position = "top")
ggsave(file.path(OUT, "SUPP_PCA_LP_HP.png"), gP, width = 6.5, height = 6, dpi = 300)
ggsave(file.path(OUT, "SUPP_PCA_LP_HP.pdf"), gP, width = 6.5, height = 6)

options(width = 200)
cat("\nPCA varianza:", ve[1:2], "\n")
print(as.data.frame(dB %>% select(grupo, etiqueta, NES, padj, size)))
cat("\nTerminos de la 6D anterior en GSEA:\n")
print(read.csv(file.path(OUT, "Terminos_Fig6D_anterior_en_GSEA.csv")))
cat("\nTop genes:\nLP:", top_lp$SYMBOL, "\nHP:", top_hp$SYMBOL, "\n")
