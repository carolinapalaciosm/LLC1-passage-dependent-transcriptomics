# ---------------------------------------------------------------------------
# Step 5. Proliferation, quiescence and senescence signatures (Figure 7).
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

# =====================================================================
# Figura 7 corregida - Estado celular (quiescencia / proliferacion / senescencia)
# ---------------------------------------------------------------------
# Respuesta al revisor: los heatmaps anteriores ("Quiescence" y "Senescense")
# se armaron por coincidencia de palabras en el NOMBRE del gene set y mezclaban
# firmas de division, proteasoma y blancos de p53. Aqui cada panel se construye
# desde gene sets NOMBRADOS explicitamente, con su NES y padj.
#
# Fuente de los resultados GSEA: pipeline original (LLC1_Master_Transcriptomics_Pipeline),
#   fgsea sobre la lista ordenada por log2FC (High vs Low), gene sets MSigDB (msigdbr,
#   Mus musculus: H, C2, C5), padj BH dentro de cada categoria. Son los mismos
#   resultados de la Fig. 7C, asi que la figura queda consistente.
# Salidas: OUTPUT_Figura7_corregida/
# =====================================================================
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(pheatmap); library(RColorBrewer); library(DESeq2)
})
BASE <- "/path/to/transcriptomics"
setwd(file.path(BASE, "LLC1_Validacion_Final"))
CS  <- file.path(BASE, "LLC Transcriptomica/08_CellState")
OUT <- "OUTPUT_Figura7_corregida"; dir.create(OUT, showWarnings = FALSE)

COL_LP <- "#EC817D"; COL_HP <- "#1F6B9E"

gsea <- bind_rows(
  read.csv(file.path(CS, "03_Quiescence/GSEA_Quiescence_results.csv")),
  read.csv(file.path(CS, "01_Senescence/GSEA_Senescence_results.csv")),
  read.csv(file.path(CS, "04_Proliferation_state/GSEA_Proliferation_state_results.csv"))) %>%
  distinct(pathway, .keep_all = TRUE)

de <- read.csv("02_DESeq2_Results/DESeq2_results_High_vs_Low_full.csv")

# ---------------- Panel 7A: heatmap de genes de quiescencia ----------------
SET_Q <- "GRAHAM_NORMAL_QUIESCENT_VS_NORMAL_DIVIDING_UP"
gq <- gsea %>% filter(pathway == SET_Q)
le_entrez <- strsplit(gq$leadingEdge, ";")[[1]]
le <- de %>% filter(as.character(ENTREZID) %in% le_entrez, !is.na(SYMBOL)) %>%
  distinct(SYMBOL, .keep_all = TRUE) %>% arrange(log2FoldChange)

dds <- readRDS("VALIDACION_FINAL/dds_DESeq2.rds")
vst_mat <- assay(varianceStabilizingTransformation(dds, blind = FALSE))
rownames(vst_mat) <- sub("\\..*$", "", rownames(vst_mat))
meta <- read.csv("Factors.csv")
orden <- c(meta$ID[meta$Condition == "Low"], meta$ID[meta$Condition == "High"])   # LP primero
stopifnot(all(orden %in% colnames(vst_mat)))

z <- vst_mat[le$ensembl_clean, orden, drop = FALSE]
rownames(z) <- le$SYMBOL
z <- t(scale(t(z))); z[z > 2] <- 2; z[z < -2] <- -2
ann <- data.frame(Passage = factor(ifelse(meta$Condition[match(orden, meta$ID)] == "Low", "LP", "HP"), levels = c("LP", "HP")),
                  row.names = orden)
titulo_q <- sprintf("Quiescence-associated genes\n(GRAHAM_NORMAL_QUIESCENT_VS_\nNORMAL_DIVIDING_UP)\nNES = %.2f, padj = %.3f (enriched in LP)",
                    gq$NES, gq$padj)
for (ext in c("png", "pdf")) {
  pheatmap(z, annotation_col = ann, annotation_colors = list(Passage = c(LP = COL_LP, HP = COL_HP)),
           cluster_cols = FALSE, cluster_rows = TRUE, show_colnames = TRUE,
           color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), breaks = seq(-2, 2, length.out = 101),
           border_color = "grey85", fontsize = 13, fontsize_row = 15, fontsize_col = 13,
           main = titulo_q, filename = file.path(OUT, paste0("Fig7A_Quiescence_genes_heatmap.", ext)),
           width = 8, height = 7.5)
}
write.csv(le %>% select(SYMBOL, ENTREZID, ensembl_clean, log2FoldChange, padj) %>%
            mutate(gene_set = SET_Q, higher_in = ifelse(log2FoldChange < 0, "LP", "HP")),
          file.path(OUT, "Fig7A_Quiescence_leading_edge_genes.csv"), row.names = FALSE)

# ---------------- Heatmaps de senescencia ----------------
heatmap_genes <- function(simbolos, titulo, archivo, alto = 7.5) {
  g <- de %>% filter(SYMBOL %in% simbolos, ensembl_clean %in% rownames(vst_mat)) %>% distinct(SYMBOL, .keep_all = TRUE)
  m <- vst_mat[g$ensembl_clean, orden, drop = FALSE]
  # Etiqueta de fila con log2FC y padj para que se vea la magnitud del cambio
  rownames(m) <- sprintf("%s  (log2FC %+.2f; padj %s)", g$SYMBOL, g$log2FoldChange,
                         ifelse(g$padj < 0.001, formatC(g$padj, format = "e", digits = 1), sprintf("%.3f", g$padj)))
  m <- t(scale(t(m))); m[m > 2] <- 2; m[m < -2] <- -2
  m <- m[complete.cases(m), , drop = FALSE]
  for (ext in c("png", "pdf")) {
    pheatmap(m, annotation_col = ann, annotation_colors = list(Passage = c(LP = COL_LP, HP = COL_HP)),
             cluster_cols = FALSE, cluster_rows = TRUE,
             color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), breaks = seq(-2, 2, length.out = 101),
             border_color = "grey85", fontsize = 13, fontsize_row = 13, fontsize_col = 13,
             main = titulo, filename = file.path(OUT, paste0(archivo, ".", ext)), width = 9.5, height = alto)
  }
  write.csv(g %>% select(SYMBOL, log2FoldChange, padj), file.path(OUT, paste0(archivo, "_genes.csv")), row.names = FALSE)
}

# (a) Unico set de senescencia significativo: genes que se APAGAN en senescencia, altos en HP
SET_S <- "TANG_SENESCENCE_TP53_TARGETS_DN"
gs <- gsea %>% filter(pathway == SET_S)
le_s <- de %>% filter(as.character(ENTREZID) %in% strsplit(gs$leadingEdge, ";")[[1]], !is.na(SYMBOL), !is.na(padj)) %>%
  distinct(SYMBOL, .keep_all = TRUE) %>% arrange(padj) %>% slice_head(n = 15)
heatmap_genes(le_s$SYMBOL,
              sprintf("Genes repressed in senescence\n(TANG_SENESCENCE_TP53_TARGETS_DN;\ntop 15 leading-edge genes)\nNES = %.2f, padj = %.3f (enriched in HP)", gs$NES, gs$padj),
              "Fig7_Senescence_repressed_genes_heatmap", alto = 9)

# (b) Marcadores clasicos de senescencia (panel de la literatura, no depende de GSEA)
heatmap_genes(c("Cdkn1a", "Cdkn1b", "Trp53", "Glb1", "Lmnb1", "Serpine1", "Cxcl1", "Mki67", "Pcna"),
              "Classical senescence markers\n(curated panel; none differentially\nexpressed, all padj > 0.05)",
              "Fig7_Senescence_classical_markers_heatmap", alto = 7)

# ---------------- Panel 7B: lollipop de firmas de estado celular ----------------
firmas <- tribble(
  ~pathway, ~etiqueta, ~grupo,
  "GRAHAM_NORMAL_QUIESCENT_VS_NORMAL_DIVIDING_UP", "Up in quiescent vs dividing cells", "Quiescence / division",
  "GRAHAM_NORMAL_QUIESCENT_VS_NORMAL_DIVIDING_DN", "Down in quiescent vs dividing cells", "Quiescence / division",
  "GRAHAM_CML_DIVIDING_VS_NORMAL_QUIESCENT_UP",   "Up in dividing vs quiescent cells", "Quiescence / division",
  "FRIDMAN_SENESCENCE_UP",                         "Senescence up (Fridman)", "Senescence",
  "REACTOME_CELLULAR_SENESCENCE",                  "Cellular senescence (Reactome)", "Senescence",
  "GOBP_CELLULAR_SENESCENCE",                      "Cellular senescence (GO BP)", "Senescence",
  "REACTOME_ONCOGENE_INDUCED_SENESCENCE",          "Oncogene-induced senescence", "Senescence",
  "REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE",  "Oxidative stress-induced senescence", "Senescence",
  "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP", "SASP (Reactome)", "Senescence",
  "TANG_SENESCENCE_TP53_TARGETS_UP",               "Up in senescence (Tang, p53 targets)", "Senescence",
  "TANG_SENESCENCE_TP53_TARGETS_DN",               "Down in senescence (Tang, p53 targets)", "Senescence")
d7b <- firmas %>% inner_join(gsea %>% select(pathway, NES, padj, size), by = "pathway") %>%
  mutate(Enriched = factor(ifelse(NES > 0, "Enriched in HP", "Enriched in LP"), levels = c("Enriched in LP", "Enriched in HP")),
         Significance = factor(ifelse(padj < 0.05, "padj < 0.05", "n.s."), levels = c("padj < 0.05", "n.s.")),
         grupo = factor(grupo, levels = c("Quiescence / division", "Senescence"),
                        labels = c("Quiescence /\ndivision", "Senescence")),
         etiqueta = factor(etiqueta, levels = rev(firmas$etiqueta)),
         padj_lab = ifelse(padj < 0.001, formatC(padj, format = "e", digits = 1), sprintf("%.3f", padj)))
stopifnot(nrow(d7b) == nrow(firmas))
g7b <- ggplot(d7b, aes(NES, etiqueta)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_segment(aes(x = 0, xend = NES, yend = etiqueta, color = Enriched), linewidth = 1) +
  geom_point(aes(color = Enriched, shape = Significance), size = 5, stroke = 1.4, fill = "white") +
  geom_text(aes(label = paste0("padj = ", padj_lab), x = ifelse(NES > 0, NES + 0.15, NES - 0.15),
                hjust = ifelse(NES > 0, 0, 1)), size = 4) +
  scale_color_manual(values = c("Enriched in LP" = COL_LP, "Enriched in HP" = COL_HP), name = NULL) +
  scale_shape_manual(values = c("padj < 0.05" = 16, "n.s." = 21), name = NULL) +
  scale_x_continuous(limits = c(-3.6, 3.9), breaks = -3:3) +
  facet_grid(grupo ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Normalized enrichment score (NES)", y = NULL,
       title = "Quiescence, division and senescence signatures (GSEA, HP vs LP)") +
  theme_bw(base_size = 15) +
  theme(panel.grid = element_blank(), axis.text = element_text(color = "black"),
        strip.text = element_text(face = "bold", size = 13), strip.text.y = element_text(angle = 0), strip.background = element_rect(fill = "grey95"),
        legend.position = "bottom", plot.title = element_text(face = "bold", size = 15))
ggsave(file.path(OUT, "Fig7B_CellState_signatures_lollipop.png"), g7b, width = 11, height = 7, dpi = 300)
ggsave(file.path(OUT, "Fig7B_CellState_signatures_lollipop.pdf"), g7b, width = 11, height = 7)
write.csv(d7b %>% select(grupo, pathway, etiqueta, size, NES, padj), file.path(OUT, "Fig7B_signatures_table.csv"), row.names = FALSE)

# ---------------- Tabla de apoyo: marcadores clasicos de senescencia ----------------
marcadores <- c("Cdkn1a", "Cdkn2a", "Cdkn1b", "Trp53", "Glb1", "Lmnb1", "Serpine1", "Il6", "Cxcl1", "Mki67", "Pcna")
mk <- de %>% filter(SYMBOL %in% marcadores) %>% distinct(SYMBOL, .keep_all = TRUE) %>%
  select(SYMBOL, baseMean, log2FoldChange, padj) %>% arrange(match(SYMBOL, marcadores))
write.csv(mk, file.path(OUT, "Senescence_classical_markers_DE.csv"), row.names = FALSE)

# Valores de la Fig 7C (proliferacion) para el texto
prolif <- gsea %>% filter(pathway %in% c("HALLMARK_MYC_TARGETS_V1", "HALLMARK_E2F_TARGETS", "REACTOME_S_PHASE", "HALLMARK_G2M_CHECKPOINT")) %>%
  select(pathway, NES, padj)

options(width = 200)
cat("\n7A genes:\n"); print(le %>% select(SYMBOL, log2FoldChange, padj))
cat("\n7B:\n"); print(as.data.frame(d7b %>% select(pathway, NES, padj, size)))
cat("\nMarcadores:\n"); print(mk)
cat("\nProliferacion:\n"); print(prolif)

# =====================================================================
# VERSION FINAL: Figura 7 en DOS paneles
#   7A = lollipop unico (Proliferacion / Quiescencia-division / Senescencia)
#   7B = heatmap unico con dos bloques (quiescencia, alto en LP | reprimidos en senescencia, alto en HP)
# =====================================================================
fin <- tribble(
  ~pathway, ~etiqueta, ~grupo,
  "HALLMARK_MYC_TARGETS_V1",                       "MYC targets V1 (Hallmark)", "Proliferation",
  "HALLMARK_E2F_TARGETS",                          "E2F targets (Hallmark)", "Proliferation",
  "REACTOME_S_PHASE",                              "S phase (Reactome)", "Proliferation",
  "HALLMARK_G2M_CHECKPOINT",                       "G2/M checkpoint (Hallmark)", "Proliferation",
  "GRAHAM_NORMAL_QUIESCENT_VS_NORMAL_DIVIDING_UP", "Up in quiescent vs dividing cells", "Quiescence / division",
  "GRAHAM_NORMAL_QUIESCENT_VS_NORMAL_DIVIDING_DN", "Down in quiescent vs dividing cells", "Quiescence / division",
  "GRAHAM_CML_DIVIDING_VS_NORMAL_QUIESCENT_UP",    "Up in dividing vs quiescent cells", "Quiescence / division") %>%
  bind_rows(firmas %>% filter(grupo == "Senescence"))
dA <- fin %>% inner_join(gsea %>% select(pathway, NES, padj, size), by = "pathway") %>%
  mutate(Enriched = factor(ifelse(NES > 0, "Enriched in HP", "Enriched in LP"), levels = c("Enriched in LP", "Enriched in HP")),
         Significance = factor(ifelse(padj < 0.05, "padj < 0.05", "n.s."), levels = c("padj < 0.05", "n.s.")),
         grupo = factor(grupo, levels = c("Proliferation", "Quiescence / division", "Senescence"),
                        labels = c("Proliferation", "Quiescence /\ndivision", "Senescence")),
         etiqueta = factor(etiqueta, levels = rev(fin$etiqueta)),
         padj_lab = ifelse(padj < 0.001, formatC(padj, format = "e", digits = 1), sprintf("%.3f", padj)))
stopifnot(nrow(dA) == nrow(fin))
gA <- ggplot(dA, aes(NES, etiqueta)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_segment(aes(x = 0, xend = NES, yend = etiqueta, color = Enriched), linewidth = 1) +
  geom_point(aes(color = Enriched, shape = Significance), size = 5, stroke = 1.4, fill = "white") +
  geom_text(aes(label = paste0("padj = ", padj_lab), x = ifelse(NES > 0, NES + 0.15, NES - 0.15),
                hjust = ifelse(NES > 0, 0, 1)), size = 4) +
  scale_color_manual(values = c("Enriched in LP" = COL_LP, "Enriched in HP" = COL_HP), name = NULL) +
  scale_shape_manual(values = c("padj < 0.05" = 16, "n.s." = 21), name = NULL) +
  scale_x_continuous(limits = c(-3.6, 4.9), breaks = -3:4) +
  facet_grid(grupo ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Normalized enrichment score (NES)", y = NULL,
       title = "Proliferation, quiescence and senescence signatures (GSEA, HP vs LP)") +
  theme_bw(base_size = 15) +
  theme(panel.grid = element_blank(), axis.text = element_text(color = "black"),
        strip.text = element_text(face = "bold", size = 13), strip.text.y = element_text(angle = 0),
        strip.background = element_rect(fill = "grey95"),
        legend.position = "bottom", plot.title = element_text(face = "bold", size = 15))
ggsave(file.path(OUT, "FINAL_Fig7A_signatures_lollipop.png"), gA, width = 11.5, height = 8.5, dpi = 300)
ggsave(file.path(OUT, "FINAL_Fig7A_signatures_lollipop.pdf"), gA, width = 11.5, height = 8.5)
write.csv(dA %>% select(grupo, pathway, etiqueta, size, NES, padj), file.path(OUT, "FINAL_Fig7A_table.csv"), row.names = FALSE)

# ---- 7B: heatmap combinado ----
bloque_q <- le %>% filter(ensembl_clean %in% rownames(vst_mat))                      # 10 genes de quiescencia
bloque_s <- le_s %>% filter(ensembl_clean %in% rownames(vst_mat)) %>% slice_head(n = 10)   # top 10 reprimidos en senescencia
z_bloque <- function(g) {
  m <- vst_mat[g$ensembl_clean, orden, drop = FALSE]; rownames(m) <- g$SYMBOL
  m <- t(scale(t(m))); m[m > 2] <- 2; m[m < -2] <- -2
  m[hclust(dist(m))$order, , drop = FALSE]      # agrupamiento dentro de cada bloque
}
zq <- z_bloque(bloque_q); zs <- z_bloque(bloque_s)
zB <- rbind(zq, zs)
lab_q <- sprintf("Quiescence-associated (NES %.2f, padj %.3f)", gq$NES, gq$padj)
lab_s <- sprintf("Repressed in senescence (NES %.2f, padj %.3f)", gs$NES, gs$padj)
ann_row <- data.frame(`Gene set` = factor(c(rep(lab_q, nrow(zq)), rep(lab_s, nrow(zs))), levels = c(lab_q, lab_s)),
                      row.names = rownames(zB), check.names = FALSE)
col_row <- setNames(c("#7B9E6B", "#B07AA1"), c(lab_q, lab_s))
for (ext in c("png", "pdf")) {
  pheatmap(zB, annotation_col = ann, annotation_row = ann_row,
           annotation_colors = list(Passage = c(LP = COL_LP, HP = COL_HP), `Gene set` = col_row),
           cluster_cols = FALSE, cluster_rows = FALSE, gaps_row = nrow(zq), annotation_names_row = FALSE,
           color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), breaks = seq(-2, 2, length.out = 101),
           border_color = "grey85", fontsize = 12, fontsize_row = 13, fontsize_col = 13,
           main = "Quiescence-associated genes (higher in LP) and\ngenes repressed in senescence (higher in HP)",
           filename = file.path(OUT, paste0("FINAL_Fig7B_combined_heatmap.", ext)), width = 11.5, height = 9)
}
write.csv(bind_rows(bloque_q %>% mutate(gene_set = SET_Q), bloque_s %>% mutate(gene_set = SET_S)) %>%
            select(gene_set, SYMBOL, log2FoldChange, padj), file.path(OUT, "FINAL_Fig7B_genes.csv"), row.names = FALSE)
cat("\nFINAL listo\n")
