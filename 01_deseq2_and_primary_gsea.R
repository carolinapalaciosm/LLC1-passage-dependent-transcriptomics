# ---------------------------------------------------------------------------
# Step 1. DESeq2 from raw counts, QC, PCA, volcano, and the first round of GSEA.
# Produces 02_DESeq2_Results/ and VALIDACION_FINAL/dds_DESeq2.rds, which every
# later script reads.
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

# ============================================================
# LLC1 High vs Low passage — PIPELINE MAESTRO DE TRANSCRIPTÓMICA
#
# Consolida en un solo script (en orden de ejecución):
#   PARTE 1 — DESeq2 base (counts → dds → res_df, QC, PCA, volcano)
#   PARTE 2 — GSEA multi-categoría (Calcium/Mito/ER/Adhesion/
#             Proliferation/ECM/Vesículas), secretados, CIFS
#             propio (58 genes), volcano anotado, heatmaps
#   PARTE 3 — Cell State / Metabolic / Secretory (senescencia,
#             EMT, Warburg, OXPHOS, SASP, mioquinas, scoring)
#   PARTE 4 — CIFS_Combined: panel triple-fuente de 146 genes
#             (propio 58 + Freire 2020 [25] + Core-CCTF Cury
#             2025/2026 [71]), ortología a ratón vía biomaRt,
#             GSEA comparado por fuente
#   PARTE 5 — Ligando-Receptor Communication Score + Sankey
#
# FIXES APLICADOS EN ESTA CONSOLIDACIÓN (respecto a los
# scripts originales por separado):
#   ✓ cluster_cols = TRUE → FALSE en los 3 heatmaps de PARTE 2
#     que llevan annotation_col de Condition (evita que el
#     clustering jerárquico reordene las muestras Low/High)
#   ✓ safe_leading_edge_symbols() migrada de org.Mm.eg.db a
#     una tabla ENTREZID→SYMBOL precalculada vía biomaRt
#     (con fallback a org.Mm.eg.db si biomaRt no responde)
#   ✓ Esquema de color unificado en TODO el script:
#     Low = #EC817D (rosa) · High = #1F6B9E (azul)
#     (PARTE 1 originalmente usaba #FF4D4D/#0072B2 — corregido)
#   ✓ Bloques de instalación/librerías duplicados consolidados
#     en un solo bloque al inicio (idempotente, requireNamespace)
#
# VERSIÓN 2 (2026-11-07) — cambios respecto a v1:
#   ✓ PARTE 1: lectura con read.delim() de counts_LLC_limpio.csv y
#     Factors_limpio.csv (read.csv2 no separaba bien las columnas)
#   ✓ PARTE 5: raw_counts_path apunta a counts_LLC_limpio.csv (antes
#     All_LLC.csv, inexistente) y se lee con read.delim()
#   ✓ Reactome compareCluster(): fun = ReactomePA::enrichPathway como
#     función (el texto "ReactomePA::enrichPathway" daba error)
#   ✓ Compatibilidad con msigdbr ≥ 10 (instalado 26.1): columna
#     ncbi_gene (antes entrez_gene); argumento category → collection
#   ✓ Sección 17 (vesículas): genes listados en MAYÚSCULAS se buscan
#     en formato de ratón (Chmp1a) y se comparan con toupper(SYMBOL)
#     (antes: error "None of the keys entered are valid keys");
#     lo mismo en los sets del GSEA de vesículas
#   ✓ Dotplot de vesículas: geom_vline() separado en dos capas
#     (ggplot2 4.x no acepta vectores de linetype/color fijos)
#
# REQUIERE en el directorio de trabajo:
#   counts_LLC_limpio.csv  (matriz de conteos crudos, separada por tabuladores)
#   Factors_limpio.csv     (columnas ID, Condition con valores Low/High, tabuladores)
#
# NOTA: no se ha podido ejecutar este script en un entorno R
# real durante su ensamblaje — revisar la primera corrida con
# cuidado y reportar cualquier error de sintaxis o de objeto
# no encontrado en los puntos de unión entre partes.
# ============================================================


# ============================================================
# 0) INSTALACIÓN Y CARGA DE LIBRERÍAS (consolidado, idempotente)
# ============================================================
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Fuerza el uso de paquetes binarios precompilados en vez de compilar
# desde código fuente (evita errores de "lazy loading failed" en
# Windows cuando no hay Rtools instalado). Se pasa type="binary"
# explícitamente en cada llamada de instalación más abajo, ya que
# la opción global sola no siempre es respetada.
options(install.packages.compile.from.source = "never")
options(pkgType = "binary")

cran_pkgs <- c(
  "dplyr", "tibble", "ggplot2", "pheatmap", "RColorBrewer",
  "ggrepel", "ggforce", "readxl", "tidyr", "purrr", "stringr",
  "scales", "openxlsx", "ggalluvial", "htmlwidgets", "ggfittext"
)
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, type = "binary")
}

bioc_pkgs <- c(
  "DESeq2", "AnnotationDbi", "org.Mm.eg.db", "clusterProfiler",
  "enrichplot", "ReactomePA", "pathview", "fgsea", "msigdbr",
  "ComplexHeatmap", "circlize", "biomaRt", "GenomicRanges"
)
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Instalando (Bioconductor): ", pkg)
    BiocManager::install(pkg, type = "binary", ask = FALSE, update = FALSE)
  }
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(ggrepel)
  library(ggforce)
  library(readxl)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(scales)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(fgsea)
  library(msigdbr)
  library(openxlsx)
  library(ggalluvial)
  library(biomaRt)
  library(GenomicRanges)
  if (requireNamespace("networkD3", quietly = TRUE)) library(networkD3)
  if (requireNamespace("ggfittext", quietly = TRUE)) library(ggfittext)
})

# Operador utilitario (usado en varias secciones)
`%||%` <- function(a, b) if (!is.null(a)) a else b

# ── Convención de color GLOBAL (fija en todo el pipeline) ──
HIGH_COLOR <- "#1F6B9E"   # High passage — azul
LOW_COLOR  <- "#EC817D"   # Low passage  — rosa
cols_passage <- c("Low" = LOW_COLOR, "High" = HIGH_COLOR)

message("✓ Librerías cargadas y convención de color fijada (Low=", LOW_COLOR,
        ", High=", HIGH_COLOR, ")")


# ============================================================
# PARTE 1 — DESEQ2 BASE
# ============================================================
# ============================================================
# 0) CREAR ESTRUCTURA DE CARPETAS
# ============================================================
dirs <- c(
  "01_QC_Normalization",
  "02_DESeq2_Results",
  "03_Plots_Main",
  "04_GO_Analysis/BP",
  "04_GO_Analysis/CC",
  "04_GO_Analysis/MF",
  "05_Reactome",
  "06_KEGG",
  "07_GSEA_Grouped",
  "08_Vesicle_Secretion",
  "09_Dendrograms"
)
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1) CARGAR DATOS
# ============================================================
countTable <- read.delim("counts_LLC_limpio.csv", header = TRUE,
                         row.names = 1, check.names = FALSE)
colData <- read.delim("Factors_limpio.csv", header = TRUE, check.names = FALSE)
colnames(colData)[colnames(colData) == "ID"]        <- "sample"
colnames(colData)[colnames(colData) == "Condition"] <- "condition"

if (!all(c("sample", "condition") %in% colnames(colData))) {
  stop("Factors.csv debe tener columnas 'ID' y 'Condition'")
}

# ============================================================
# 2) SINCRONIZAR MUESTRAS
# ============================================================
common_samples <- intersect(colnames(countTable), colData$sample)
if (length(common_samples) < 2) stop("Muy pocas muestras en común.")

countTable <- countTable[, common_samples, drop = FALSE]
colData    <- colData %>% filter(sample %in% common_samples) %>%
  arrange(match(sample, colnames(countTable)))
stopifnot(all(colData$sample == colnames(countTable)))

# ============================================================
# 3) FILTRADO: ≥10 conteos en MÁS DE 2 MUESTRAS
# ============================================================
message("Genes antes del filtrado: ", nrow(countTable))

keep <- rowSums(countTable >= 10) > 2
counts_keep <- countTable[keep, , drop = FALSE]
counts_low  <- countTable[!keep, , drop = FALSE]

message("Genes removidos (no cumplen ≥10 en >2 muestras): ", nrow(counts_low))
message("Genes retenidos: ", nrow(counts_keep))

write.csv(counts_low,  "02_DESeq2_Results/genes_removed_low_expression.csv")
write.csv(counts_keep, "02_DESeq2_Results/counts_filtered.csv")

# ============================================================
# 4) INSTALAR/CARGAR PAQUETES NECESARIOS
# ============================================================
needed_bioc <- c("AnnotationDbi", "org.Mm.eg.db", "clusterProfiler",
                 "enrichplot", "ReactomePA", "pathview", "fgsea",
                 "msigdbr", "ComplexHeatmap", "circlize")
for (pkg in needed_bioc) {
  if (!requireNamespace(pkg, quietly = TRUE))
    BiocManager::install(pkg, type = "binary", ask = FALSE)
}

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(clusterProfiler)
  library(enrichplot)
  library(ReactomePA)
  library(fgsea)
  library(msigdbr)
})

# ============================================================
# 5) DESEQ2
# ============================================================
colData$condition <- relevel(factor(colData$condition), ref = "Low")

dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_keep)),
  colData   = column_to_rownames(colData, "sample"),
  design    = ~ condition
)
dds <- DESeq(dds)

# ============================================================
# 6) VISUALIZACIÓN DE LIBRERÍAS NORMALIZADAS
# ============================================================
message("Generando visualizaciones de librerías normalizadas...")

# 6a) Tamaño de librerías brutas
lib_sizes <- colSums(countTable[common_samples])
lib_df <- data.frame(
  sample    = names(lib_sizes),
  lib_size  = lib_sizes,
  condition = colData$condition[match(names(lib_sizes), colData$sample)]
)

cols_passage <- c("Low" = "#EC817D", "High" = "#1F6B9E")

p_lib_raw <- ggplot(lib_df, aes(x = reorder(sample, lib_size),
                                y = lib_size / 1e6,
                                fill = condition)) +
  geom_col(color = "black", width = 0.7) +
  scale_fill_manual(values = cols_passage) +
  labs(title = "Library Sizes (Raw counts)",
       x = "Sample", y = "Million reads", fill = "Condition") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("01_QC_Normalization/LibrarySizes_Raw.png",
       p_lib_raw, width = 8, height = 5, dpi = 300)

# 6b) Factores de normalización DESeq2
norm_factors <- sizeFactors(dds)
nf_df <- data.frame(
  sample       = names(norm_factors),
  size_factor  = norm_factors,
  condition    = colData$condition
)

p_sf <- ggplot(nf_df, aes(x = reorder(sample, size_factor),
                          y = size_factor, fill = condition)) +
  geom_col(color = "black", width = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
  scale_fill_manual(values = cols_passage) +
  labs(title = "DESeq2 Size Factors",
       x = "Sample", y = "Size Factor", fill = "Condition") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("01_QC_Normalization/SizeFactors_DESeq2.png",
       p_sf, width = 8, height = 5, dpi = 300)

# 6c) Boxplot de cuentas normalizadas (log2)
norm_counts <- counts(dds, normalized = TRUE)
norm_long <- as.data.frame(log2(norm_counts + 1)) %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "sample", values_to = "log2_norm") %>%
  left_join(colData, by = "sample")

p_box_norm <- ggplot(norm_long, aes(x = sample, y = log2_norm, fill = condition)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3) +
  scale_fill_manual(values = cols_passage) +
  labs(title = "Normalized Counts Distribution (log2)",
       x = "Sample", y = "log2(Norm. counts + 1)", fill = "Condition") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("01_QC_Normalization/Boxplot_NormalizedCounts.png",
       p_box_norm, width = 9, height = 5, dpi = 300)

# 6d) Densidades de cuentas normalizadas
p_dens <- ggplot(norm_long, aes(x = log2_norm, color = sample, linetype = condition)) +
  geom_density(size = 0.8) +
  scale_linetype_manual(values = c("Low" = "solid", "High" = "dashed")) +
  labs(title = "Density of Normalized Counts",
       x = "log2(Norm. counts + 1)", y = "Density") +
  theme_classic(base_size = 14)

ggsave("01_QC_Normalization/Density_NormalizedCounts.png",
       p_dens, width = 9, height = 5, dpi = 300)

write.csv(as.data.frame(norm_counts) %>% rownames_to_column("gene"),
          "01_QC_Normalization/NormalizedCounts_DESeq2.csv", row.names = FALSE)

message("✓ Librerías normalizadas guardadas en 01_QC_Normalization/")

# ============================================================
# 7) DENDROGRAMA DE TODAS LAS MUESTRAS
# ============================================================
message("Generando dendrograma de muestras...")

vsd <- vst(dds, blind = FALSE)
mat_vsd <- assay(vsd)

# Distancia euclidiana sobre VST
sampleDists <- dist(t(mat_vsd), method = "euclidean")
hc_samples  <- hclust(sampleDists, method = "ward.D2")

# --- Plot 1: Dendrograma simple ---
png("09_Dendrograms/Dendrogram_Samples_Ward.png",
    width = 1800, height = 1200, res = 200)
par(mar = c(6, 4, 3, 1))
dend <- as.dendrogram(hc_samples)
# Colorear etiquetas por grupo
label_colors <- ifelse(
  colData$condition[match(labels(dend), colData$sample)] == "Low",
  "#EC817D", "#1F6B9E"
)
plot(dend, main = "Sample Dendrogram (VST, Ward.D2)",
     ylab = "Euclidean Distance", cex.main = 1.2)
# leyenda manual
legend("topright", legend = c("Low", "High"),
       fill = c("#EC817D", "#1F6B9E"), bty = "n", cex = 0.9)
dev.off()

# --- Plot 2: Heatmap de distancias entre muestras ---
sampleDistMatrix <- as.matrix(sampleDists)
ann_col <- data.frame(Condition = colData$condition)
rownames(ann_col) <- colData$sample

png("09_Dendrograms/Heatmap_SampleDistances.png",
    width = 1600, height = 1400, res = 200)
pheatmap(
  sampleDistMatrix,
  clustering_distance_rows = sampleDists,
  clustering_distance_cols = sampleDists,
  clustering_method = "ward.D2",
  color = colorRampPalette(rev(brewer.pal(9, "Blues")))(100),
  annotation_col = ann_col,
  annotation_colors = list(Condition = cols_passage),
  main = "Sample Distance Matrix (VST)",
  fontsize = 11,
  border_color = NA
)
dev.off()

# --- Plot 3: Correlación de Pearson entre muestras ---
cor_mat <- cor(mat_vsd, method = "pearson")
png("09_Dendrograms/Heatmap_PearsonCorrelation.png",
    width = 1600, height = 1400, res = 200)
pheatmap(
  cor_mat,
  clustering_method = "ward.D2",
  color = colorRampPalette(brewer.pal(9, "YlOrRd"))(100),
  annotation_col = ann_col,
  annotation_colors = list(Condition = cols_passage),
  main = "Pearson Correlation (VST)",
  fontsize = 11,
  breaks = seq(0.8, 1, length.out = 101),
  border_color = NA
)
dev.off()

message("✓ Dendrogramas guardados en 09_Dendrograms/")

# ============================================================
# 8) RESULTADOS DESeq2
# ============================================================
res <- results(dds, contrast = c("condition", "High", "Low"), alpha = 0.05)

res_df <- as.data.frame(res) %>%
  rownames_to_column("gene") %>%
  mutate(ensembl_clean = sub("\\..*$", "", gene)) %>%
  mutate(
    SYMBOL = AnnotationDbi::mapIds(
      org.Mm.eg.db, keys = ensembl_clean,
      keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"
    ),
    ENTREZID = AnnotationDbi::mapIds(
      org.Mm.eg.db, keys = ensembl_clean,
      keytype = "ENSEMBL", column = "ENTREZID", multiVals = "first"
    )
  )

write.csv(res_df, "02_DESeq2_Results/DESeq2_results_High_vs_Low_full.csv",
          row.names = FALSE)

# --- Umbrales ---
res2 <- res_df %>% filter(!is.na(padj), !is.na(log2FoldChange))

deg_fc05 <- res2 %>% filter(padj < 0.05, abs(log2FoldChange) >= 0.5) %>% arrange(padj)
deg_fc1  <- res2 %>% filter(padj < 0.05, abs(log2FoldChange) >= 1)   %>% arrange(padj)

message("DEGs (padj<0.05 & |log2FC|>=0.5): ", nrow(deg_fc05))
message("DEGs (padj<0.05 & |log2FC|>=1):   ", nrow(deg_fc1))

write.csv(deg_fc05, "02_DESeq2_Results/DEGs_padj0.05_log2FC0.5.csv", row.names = FALSE)
write.csv(deg_fc1,  "02_DESeq2_Results/DEGs_padj0.05_log2FC1.csv",   row.names = FALSE)

# ============================================================
# 9) PLOTS PRINCIPALES
# ============================================================

# --- 9a) MA plot ---
pdf("03_Plots_Main/MAplot_High_vs_Low.pdf", width = 7, height = 5)
plotMA(res, ylim = c(-6, 6), main = "MA plot: High vs Low (LLC1)")
dev.off()

# --- 9b) Volcano plot ---
volcano_df <- res2 %>%
  mutate(
    sig_strict = padj < 0.001 & abs(log2FoldChange) >= 1.5,
    sig_normal = padj < 0.05  & abs(log2FoldChange) >= 0.5,
    color_group = case_when(
      sig_strict & log2FoldChange > 0  ~ "Up_strict",
      sig_strict & log2FoldChange < 0  ~ "Down_strict",
      sig_normal & log2FoldChange > 0  ~ "Up_normal",
      sig_normal & log2FoldChange < 0  ~ "Down_normal",
      TRUE ~ "NS"
    )
  )

top_labels <- bind_rows(
  volcano_df %>% filter(color_group %in% c("Up_strict","Up_normal")) %>%
    arrange(padj) %>% slice_head(n = 10),
  volcano_df %>% filter(color_group %in% c("Down_strict","Down_normal")) %>%
    arrange(padj) %>% slice_head(n = 10)
)

p_vol <- ggplot(volcano_df, aes(x = log2FoldChange, y = -log10(padj + 1e-300),
                                color = color_group)) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05),  linetype = "dashed", color = "grey50") +
  scale_color_manual(
    values = c("Up_strict" = "red3", "Down_strict" = "navy",
               "Up_normal" = "salmon", "Down_normal" = "steelblue3",
               "NS" = "grey70"),
    labels = c("Up (strict)", "Down (strict)", "Up (normal)", "Down (normal)", "NS")
  ) +
  geom_text_repel(data = top_labels, aes(label = SYMBOL),
                  size = 3, max.overlaps = 20, fontface = "italic") +
  labs(title = "Volcano: High vs Low (LLC1)",
       x = "log2 Fold Change", y = "-log10(padj)", color = "Regulation") +
  theme_classic(base_size = 14)

ggsave("03_Plots_Main/Volcano_High_vs_Low.png",
       p_vol, width = 10, height = 7, dpi = 300)

# --- 9c) PCA ---
pcaData    <- DESeq2::plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

p_pca <- ggplot(pcaData, aes(PC1, PC2, color = condition, fill = condition)) +
  geom_point(size = 4) +
  ggforce::geom_mark_ellipse(aes(group = condition), expand = unit(0,"mm"),
                             alpha = 0.08, show.legend = FALSE) +
  scale_color_manual(values = cols_passage) +
  scale_fill_manual(values = cols_passage) +
  labs(title = "PCA (VST): LLC1 High vs Low",
       x = paste0("PC1: ", percentVar[1], "%"),
       y = paste0("PC2: ", percentVar[2], "%"),
       color = NULL, fill = NULL) +
  theme_classic(base_size = 18) +
  theme(panel.grid = element_blank())

ggsave("03_Plots_Main/PCA_VST_High_vs_Low.png",
       p_pca, width = 8, height = 6, dpi = 300)

# --- 9d) Heatmap DEGs ---
mat <- assay(vsd)
genes_hm <- deg_fc05$gene[deg_fc05$gene %in% rownames(mat)]

sample_info <- as.data.frame(colData(dds))
ord <- order(sample_info$condition)
mat_hm <- mat[genes_hm, ord, drop = FALSE]
sample_info_ord <- sample_info[ord, , drop = FALSE]

mat_z <- t(scale(t(mat_hm)))
mat_z[is.na(mat_z)] <- 0

n_low <- sum(sample_info_ord$condition == "Low")
gap_pos <- if (n_low > 0 && n_low < ncol(mat_hm)) n_low else NULL

hc_rows <- hclust(dist(mat_z), method = "average")
row_cl  <- cutree(hc_rows, k = 4)

ann_row <- data.frame(Cluster = factor(row_cl))
rownames(ann_row) <- rownames(mat_z)
ann_col_hm <- data.frame(Group = sample_info_ord$condition)
rownames(ann_col_hm) <- rownames(sample_info_ord)

ann_colors_hm <- list(
  Cluster = c("1"="#66A61E","2"="#E6AB02","3"="#1F78B4","4"="#984EA3"),
  Group   = cols_passage
)

tiff("03_Plots_Main/Heatmap_All_DEGs_Zscore.tiff",
     width = 5200, height = 7000, res = 600, compression = "lzw")
pheatmap(mat_z,
         color = rev(colorRampPalette(brewer.pal(11,"RdBu"))(100)),
         breaks = seq(-2, 2, length.out = 101),
         cluster_rows = hc_rows, cluster_cols = FALSE,
         show_rownames = FALSE, show_colnames = FALSE,
         scale = "none", border_color = NA,
         gaps_col = gap_pos,
         annotation_row = ann_row, annotation_col = ann_col_hm,
         annotation_colors = ann_colors_hm,
         cutree_rows = 4, fontsize = 10,
         main = "All DEGs (High vs Low) - Z score (VST)")
dev.off()

# --- 9e) Waterfall plot ---
wf_deg <- res_df %>%
  filter(!is.na(log2FoldChange), !is.na(padj)) %>%
  filter(padj < 0.05, abs(log2FoldChange) >= 0.5) %>%
  mutate(Direction = ifelse(log2FoldChange > 0, "Up", "Down")) %>%
  arrange(desc(log2FoldChange)) %>%
  mutate(rank = row_number())

wf_top_up   <- wf_deg %>% filter(Direction=="Up",   !is.na(SYMBOL)) %>%
  arrange(desc(log2FoldChange)) %>% slice_head(n=5)
wf_top_down <- wf_deg %>% filter(Direction=="Down",  !is.na(SYMBOL)) %>%
  arrange(log2FoldChange) %>% slice_head(n=5)
wf_labels   <- bind_rows(wf_top_up, wf_top_down)

p_wf <- ggplot(wf_deg, aes(x = rank, y = log2FoldChange, color = Direction)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.2, alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_text_repel(data = wf_labels, aes(label = SYMBOL), size = 4,
                  fontface = "italic", box.padding = 0.8, max.overlaps = Inf) +
  scale_color_manual(values = c("Up"="red3","Down"="blue3")) +
  labs(x = "Gene Rank", y = "log2 Fold Change",
       title = "Waterfall: DEGs High vs Low") +
  theme_classic(base_size = 16) +
  theme(legend.position = "none",
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

ggsave("03_Plots_Main/Waterfall_DEGs.png", p_wf, width = 11, height = 5, dpi = 300)

message("✓ Plots principales guardados en 03_Plots_Main/")

# ============================================================
# 10) ENTREZ IDs PARA ENRIQUECIMIENTO
# ============================================================
# DEGs con ENTREZ para ORA
deg_entrez_up   <- deg_fc05 %>% filter(log2FoldChange > 0, !is.na(ENTREZID)) %>% pull(ENTREZID)
deg_entrez_down <- deg_fc05 %>% filter(log2FoldChange < 0, !is.na(ENTREZID)) %>% pull(ENTREZID)
deg_entrez_all  <- deg_fc05 %>% filter(!is.na(ENTREZID)) %>% pull(ENTREZID) %>% unique()

# Background
bg_entrez <- res_df %>% filter(!is.na(ENTREZID)) %>% pull(ENTREZID) %>% unique()

# Ranked gene list para GSEA (log2FC, ordenado, sin NA)
gsea_ranks <- res_df %>%
  filter(!is.na(log2FoldChange), !is.na(ENTREZID)) %>%
  arrange(desc(log2FoldChange)) %>%
  distinct(ENTREZID, .keep_all = TRUE)
gene_list <- setNames(gsea_ranks$log2FoldChange, gsea_ranks$ENTREZID)

# ============================================================
# 11) GO - BIOLOGICAL PROCESS (BP)
# ============================================================
# =========================
# 2) Instalar paquetes necesarios
# =========================
BiocManager::install(c(
  "clusterProfiler",
  "org.Mm.eg.db",
  "AnnotationDbi",
  "enrichplot"
))

# =========================
# 3) Cargar librerías
# =========================
library(clusterProfiler)
library(org.Mm.eg.db)
library(AnnotationDbi)
library(enrichplot)
message("Análisis GO BP...")

go_bp <- enrichGO(gene         = deg_entrez_all,
                  universe     = bg_entrez,
                  OrgDb        = org.Mm.eg.db,
                  ont          = "BP",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2,
                  readable     = TRUE)

write.csv(as.data.frame(go_bp), "04_GO_Analysis/BP/GO_BP_enrichment.csv", row.names = FALSE)

if (nrow(as.data.frame(go_bp)) > 0) {
  p_go_bp_dot <- dotplot(go_bp, showCategory = 25, title = "GO BP — High vs Low") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("04_GO_Analysis/BP/GO_BP_dotplot.png", p_go_bp_dot, width = 10, height = 10, dpi = 300)
  
  p_go_bp_bar <- barplot(go_bp, showCategory = 20, title = "GO BP") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("04_GO_Analysis/BP/GO_BP_barplot.png", p_go_bp_bar, width = 10, height = 9, dpi = 300)
  
  # GO BP Up
  go_bp_up <- enrichGO(gene = deg_entrez_up, universe = bg_entrez, OrgDb = org.Mm.eg.db,
                       ont = "BP", pAdjustMethod = "BH",
                       pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
  write.csv(as.data.frame(go_bp_up), "04_GO_Analysis/BP/GO_BP_UP_enrichment.csv", row.names = FALSE)
  
  # GO BP Down
  go_bp_down <- enrichGO(gene = deg_entrez_down, universe = bg_entrez, OrgDb = org.Mm.eg.db,
                         ont = "BP", pAdjustMethod = "BH",
                         pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
  write.csv(as.data.frame(go_bp_down), "04_GO_Analysis/BP/GO_BP_DOWN_enrichment.csv", row.names = FALSE)
  
  # Comparación Up vs Down
  gob_compare <- compareCluster(
    geneCluster = list(Up = deg_entrez_up, Down = deg_entrez_down),
    fun = "enrichGO", OrgDb = org.Mm.eg.db, ont = "BP",
    pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE
  )
  p_go_bp_compare <- dotplot(gob_compare, showCategory = 15,
                             title = "GO BP: Up vs Down") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("04_GO_Analysis/BP/GO_BP_UpDown_compare.png",
         p_go_bp_compare, width = 11, height = 10, dpi = 300)
  
  # emapplot
  tryCatch({
    go_bp_s <- pairwise_termsim(go_bp)
    p_emap <- emapplot(go_bp_s, showCategory = 30)
    ggsave("04_GO_Analysis/BP/GO_BP_emapplot.png", p_emap, width = 12, height = 10, dpi = 300)
  }, error = function(e) message("emapplot BP: ", e$message))
}

# ============================================================
# 12) GO - CELLULAR COMPONENT (CC)
# ============================================================
message("Análisis GO CC...")

go_cc <- enrichGO(gene = deg_entrez_all, universe = bg_entrez,
                  OrgDb = org.Mm.eg.db, ont = "CC",
                  pAdjustMethod = "BH", pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2, readable = TRUE)

write.csv(as.data.frame(go_cc), "04_GO_Analysis/CC/GO_CC_enrichment.csv", row.names = FALSE)

if (nrow(as.data.frame(go_cc)) > 0) {
  p_go_cc_dot <- dotplot(go_cc, showCategory = 25, title = "GO CC — High vs Low") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("04_GO_Analysis/CC/GO_CC_dotplot.png", p_go_cc_dot, width = 10, height = 10, dpi = 300)
  
  p_go_cc_bar <- barplot(go_cc, showCategory = 20, title = "GO CC") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("04_GO_Analysis/CC/GO_CC_barplot.png", p_go_cc_bar, width = 10, height = 9, dpi = 300)
  
  go_cc_up <- enrichGO(gene = deg_entrez_up, universe = bg_entrez, OrgDb = org.Mm.eg.db,
                       ont = "CC", pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(go_cc_up), "04_GO_Analysis/CC/GO_CC_UP_enrichment.csv", row.names = FALSE)
  
  go_cc_down <- enrichGO(gene = deg_entrez_down, universe = bg_entrez, OrgDb = org.Mm.eg.db,
                         ont = "CC", pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(go_cc_down), "04_GO_Analysis/CC/GO_CC_DOWN_enrichment.csv", row.names = FALSE)
  
  gcc_compare <- compareCluster(
    geneCluster = list(Up = deg_entrez_up, Down = deg_entrez_down),
    fun = "enrichGO", OrgDb = org.Mm.eg.db, ont = "CC",
    pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE
  )
  p_cc_compare <- dotplot(gcc_compare, showCategory = 15, title = "GO CC: Up vs Down") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("04_GO_Analysis/CC/GO_CC_UpDown_compare.png",
         p_cc_compare, width = 11, height = 10, dpi = 300)
}

# ============================================================
# 13) GO - MOLECULAR FUNCTION (MF)
# ============================================================
message("Análisis GO MF...")

go_mf <- enrichGO(gene = deg_entrez_all, universe = bg_entrez,
                  OrgDb = org.Mm.eg.db, ont = "MF",
                  pAdjustMethod = "BH", pvalueCutoff = 0.05,
                  qvalueCutoff = 0.2, readable = TRUE)

write.csv(as.data.frame(go_mf), "04_GO_Analysis/MF/GO_MF_enrichment.csv", row.names = FALSE)

if (nrow(as.data.frame(go_mf)) > 0) {
  p_go_mf_dot <- dotplot(go_mf, showCategory = 25, title = "GO MF — High vs Low") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("04_GO_Analysis/MF/GO_MF_dotplot.png", p_go_mf_dot, width = 10, height = 10, dpi = 300)
  
  p_go_mf_bar <- barplot(go_mf, showCategory = 20, title = "GO MF") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("04_GO_Analysis/MF/GO_MF_barplot.png", p_go_mf_bar, width = 10, height = 9, dpi = 300)
  
  go_mf_up <- enrichGO(gene = deg_entrez_up, universe = bg_entrez, OrgDb = org.Mm.eg.db,
                       ont = "MF", pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(go_mf_up), "04_GO_Analysis/MF/GO_MF_UP_enrichment.csv", row.names = FALSE)
  
  go_mf_down <- enrichGO(gene = deg_entrez_down, universe = bg_entrez, OrgDb = org.Mm.eg.db,
                         ont = "MF", pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(go_mf_down), "04_GO_Analysis/MF/GO_MF_DOWN_enrichment.csv", row.names = FALSE)
  
  gmf_compare <- compareCluster(
    geneCluster = list(Up = deg_entrez_up, Down = deg_entrez_down),
    fun = "enrichGO", OrgDb = org.Mm.eg.db, ont = "MF",
    pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE
  )
  p_mf_compare <- dotplot(gmf_compare, showCategory = 15, title = "GO MF: Up vs Down") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("04_GO_Analysis/MF/GO_MF_UpDown_compare.png",
         p_mf_compare, width = 11, height = 10, dpi = 300)
}

message("✓ GO (BP, CC, MF) completado")

# ============================================================
# 14) REACTOME
# ============================================================
message("Análisis Reactome...")

reactome_res <- ReactomePA::enrichPathway(
  gene         = deg_entrez_all,
  organism     = "mouse",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable     = TRUE
)

write.csv(as.data.frame(reactome_res), "05_Reactome/Reactome_enrichment.csv", row.names = FALSE)

if (nrow(as.data.frame(reactome_res)) > 0) {
  p_react_dot <- dotplot(reactome_res, showCategory = 25,
                         title = "Reactome Pathways — High vs Low") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("05_Reactome/Reactome_dotplot.png", p_react_dot, width = 11, height = 10, dpi = 300)
  
  p_react_bar <- barplot(reactome_res, showCategory = 20, title = "Reactome") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("05_Reactome/Reactome_barplot.png", p_react_bar, width = 11, height = 9, dpi = 300)
  
  react_up <- ReactomePA::enrichPathway(gene = deg_entrez_up, organism = "mouse",
                                        pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(react_up), "05_Reactome/Reactome_UP_enrichment.csv", row.names = FALSE)
  
  react_down <- ReactomePA::enrichPathway(gene = deg_entrez_down, organism = "mouse",
                                          pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(react_down), "05_Reactome/Reactome_DOWN_enrichment.csv", row.names = FALSE)
  
  react_compare <- compareCluster(
    geneCluster = list(Up = deg_entrez_up, Down = deg_entrez_down),
    fun = ReactomePA::enrichPathway,
    organism = "mouse", pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE
  )
  p_react_compare <- dotplot(react_compare, showCategory = 15,
                             title = "Reactome: Up vs Down") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("05_Reactome/Reactome_UpDown_compare.png",
         p_react_compare, width = 12, height = 10, dpi = 300)
  
  tryCatch({
    react_s <- pairwise_termsim(reactome_res)
    p_react_emap <- emapplot(react_s, showCategory = 25)
    ggsave("05_Reactome/Reactome_emapplot.png", p_react_emap, width = 12, height = 10, dpi = 300)
  }, error = function(e) message("emapplot Reactome: ", e$message))
}

message("✓ Reactome completado")

# ============================================================
# 15) KEGG
# ============================================================
message("Análisis KEGG...")

kegg_res <- enrichKEGG(
  gene         = deg_entrez_all,
  organism     = "mmu",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

kegg_df <- as.data.frame(kegg_res)
if (nrow(kegg_df) > 0) {
  # Convertir ENTREZ a SYMBOL para legibilidad
  kegg_readable <- setReadable(kegg_res, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
  write.csv(as.data.frame(kegg_readable), "06_KEGG/KEGG_enrichment.csv", row.names = FALSE)
  
  p_kegg_dot <- dotplot(kegg_readable, showCategory = 25,
                        title = "KEGG Pathways — High vs Low") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("06_KEGG/KEGG_dotplot.png", p_kegg_dot, width = 11, height = 10, dpi = 300)
  
  p_kegg_bar <- barplot(kegg_readable, showCategory = 20, title = "KEGG") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("06_KEGG/KEGG_barplot.png", p_kegg_bar, width = 11, height = 9, dpi = 300)
  
  kegg_up <- enrichKEGG(gene = deg_entrez_up, organism = "mmu",
                        pAdjustMethod = "BH", pvalueCutoff = 0.05)
  if (nrow(as.data.frame(kegg_up)) > 0) {
    write.csv(as.data.frame(setReadable(kegg_up, org.Mm.eg.db, "ENTREZID")),
              "06_KEGG/KEGG_UP_enrichment.csv", row.names = FALSE)
  }
  
  kegg_down <- enrichKEGG(gene = deg_entrez_down, organism = "mmu",
                          pAdjustMethod = "BH", pvalueCutoff = 0.05)
  if (nrow(as.data.frame(kegg_down)) > 0) {
    write.csv(as.data.frame(setReadable(kegg_down, org.Mm.eg.db, "ENTREZID")),
              "06_KEGG/KEGG_DOWN_enrichment.csv", row.names = FALSE)
  }
  
  kegg_compare <- compareCluster(
    geneCluster = list(Up = deg_entrez_up, Down = deg_entrez_down),
    fun = "enrichKEGG", organism = "mmu",
    pAdjustMethod = "BH", pvalueCutoff = 0.05
  )
  p_kegg_compare <- dotplot(kegg_compare, showCategory = 15,
                            title = "KEGG: Up vs Down") +
    theme(axis.text.y = element_text(size = 8))
  ggsave("06_KEGG/KEGG_UpDown_compare.png", p_kegg_compare, width = 12, height = 10, dpi = 300)
  
  tryCatch({
    kegg_s <- pairwise_termsim(kegg_res)
    p_kegg_emap <- emapplot(kegg_s, showCategory = 25)
    ggsave("06_KEGG/KEGG_emapplot.png", p_kegg_emap, width = 12, height = 10, dpi = 300)
  }, error = function(e) message("emapplot KEGG: ", e$message))
} else {
  message("Sin términos KEGG significativos")
}

message("✓ KEGG completado")

# ============================================================
# 16) GSEA AGRUPADO POR CATEGORÍAS BIOLÓGICAS
# ============================================================
message("GSEA agrupado por categorías...")

# Obtener gene sets de MSigDB para ratón
msig_mm <- msigdbr::msigdbr(species = "Mus musculus")

# Función auxiliar para GSEA con un conjunto de términos keywords
run_gsea_category <- function(gene_list_ranked, term_keywords, gene_sets_df,
                              category_name, outdir, min_size = 10, max_size = 500,
                              n_show = 20) {
  # Filtrar gene sets que contengan las keywords
  pattern <- paste(term_keywords, collapse = "|")
  gs_sub  <- gene_sets_df %>%
    filter(grepl(pattern, gs_name, ignore.case = TRUE)) %>%
    select(gs_name, ncbi_gene) %>%
    group_by(gs_name) %>%
    summarise(genes = list(as.character(ncbi_gene)), .groups = "drop")
  
  if (nrow(gs_sub) == 0) {
    message("  No gene sets para: ", category_name); return(NULL)
  }
  
  gs_list <- setNames(gs_sub$genes, gs_sub$gs_name)
  
  set.seed(42)
  res_gsea <- tryCatch(
    fgsea::fgsea(pathways = gs_list,
                 stats    = gene_list_ranked,
                 minSize  = min_size,
                 maxSize  = max_size,
                 nperm    = 10000),
    error = function(e) { message("fgsea error en ", category_name, ": ", e$message); NULL }
  )
  
  if (is.null(res_gsea) || nrow(res_gsea) == 0) return(NULL)
  
  res_gsea <- res_gsea %>%
    filter(!is.na(padj)) %>%
    arrange(padj) %>%
    mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ";"),
           category = category_name)
  
  write.csv(res_gsea, file.path(outdir, paste0("GSEA_", category_name, ".csv")),
            row.names = FALSE)
  
  # Plot: bubble
  plot_df <- res_gsea %>%
    filter(padj < 0.25) %>%
    mutate(
      Direction = ifelse(NES > 0, "Enriched in High", "Enriched in Low"),
      pathway_short = str_trunc(pathway, 55)
    ) %>%
    arrange(NES) %>%
    slice(c(1:min(n_show/2, n()), max(1, n()-n_show/2+1):n()))
  
  if (nrow(plot_df) == 0) return(res_gsea)
  
  p_gsea <- ggplot(plot_df,
                   aes(x = NES, y = reorder(pathway_short, NES),
                       color = Direction, size = -log10(padj + 0.001))) +
    geom_point(alpha = 0.85) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    scale_color_manual(values = c("Enriched in High" = "red3",
                                  "Enriched in Low"  = "blue3")) +
    scale_size_continuous(name = "-log10(padj)", range = c(3, 10)) +
    labs(title = paste("GSEA:", category_name),
         x = "Normalized Enrichment Score (NES)", y = NULL,
         color = "Direction") +
    theme_bw(base_size = 12) +
    theme(axis.text.y = element_text(size = 9),
          legend.position = "right")
  
  h <- max(5, nrow(plot_df) * 0.35 + 2)
  ggsave(file.path(outdir, paste0("GSEA_", category_name, "_bubble.png")),
         p_gsea, width = 12, height = h, dpi = 300, limitsize = FALSE)
  
  # GSEA enrichment plots para top 5
  top5 <- head(res_gsea$pathway[order(res_gsea$padj)], 5)
  for (pw in top5) {
    tryCatch({
      p_enrich <- fgsea::plotEnrichment(gs_list[[pw]], gene_list_ranked) +
        labs(title = str_trunc(pw, 70),
             subtitle = paste0("NES=", round(res_gsea$NES[res_gsea$pathway==pw], 2),
                               "  padj=", signif(res_gsea$padj[res_gsea$pathway==pw], 3)))
      fname <- paste0("GSEA_", category_name, "_top_", make.names(str_trunc(pw,30)), ".png")
      ggsave(file.path(outdir, fname), p_enrich, width = 8, height = 4, dpi = 200)
    }, error = function(e) NULL)
  }
  
  return(res_gsea)
}

# --- Definir categorías ---
gsea_categories <- list(
  Calcium_signaling = c("calcium", "calci", "CAMK", "NFAT", "ryanodine",
                        "IP3", "store.operated", "calcium.channel"),
  Mitochondrial    = c("mitochondri", "oxidative.phosphorylation",
                       "electron.transport", "TCA.cycle", "ATP.synthesis",
                       "respiratory.chain", "OXPHOS", "mitophagy"),
  ER_processes     = c("endoplasmic.reticulum", "ER.stress", "unfolded.protein",
                       "UPR", "protein.folding", "ERAD", "ER.to.Golgi"),
  Adhesion         = c("cell.adhesion", "adhesion.molecule", "integrin",
                       "focal.adhesion", "extracellular.matrix.receptor",
                       "cadherin", "selectin", "ICAM", "VCAM"),
  Proliferation    = c("cell.cycle", "proliferation", "DNA.replication",
                       "mitosis", "G1", "S.phase", "checkpoint",
                       "cyclin", "CDK", "telomere"),
  ECM              = c("extracellular.matrix", "collagen", "fibronectin",
                       "laminin", "proteoglycan", "MMP", "ECM.remodeling",
                       "basement.membrane", "glycosaminoglycan")
)

gsea_outdir <- "07_GSEA_Grouped"
gsea_results_list <- list()

for (cat_name in names(gsea_categories)) {
  message("  GSEA: ", cat_name)
  gsea_results_list[[cat_name]] <- run_gsea_category(
    gene_list_ranked = gene_list,
    term_keywords    = gsea_categories[[cat_name]],
    gene_sets_df     = msig_mm,
    category_name    = cat_name,
    outdir           = gsea_outdir
  )
}

# --- Resumen combinado ---
gsea_all <- bind_rows(gsea_results_list) %>% filter(!is.na(padj), padj < 0.25)
write.csv(gsea_all, "07_GSEA_Grouped/GSEA_AllCategories_summary.csv", row.names = FALSE)

# --- Heatmap NES de top términos por categoría ---
if (nrow(gsea_all) > 0) {
  gsea_top_plot <- gsea_all %>%
    group_by(category) %>%
    slice_min(order_by = padj, n = 5) %>%
    ungroup() %>%
    mutate(pathway_short = str_trunc(pathway, 50))
  
  p_gsea_heat <- ggplot(gsea_top_plot,
                        aes(x = category, y = reorder(pathway_short, NES),
                            fill = NES, size = -log10(padj + 0.001))) +
    geom_point(shape = 21, color = "black") +
    scale_fill_gradient2(low = "blue3", mid = "white", high = "red3",
                         midpoint = 0, name = "NES") +
    scale_size_continuous(name = "-log10(padj)", range = c(2, 10)) +
    labs(title = "GSEA Summary — Top terms per category",
         x = "Category", y = NULL) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          axis.text.y = element_text(size = 8))
  
  ggsave("07_GSEA_Grouped/GSEA_Summary_bubble.png",
         p_gsea_heat, width = 14, height = max(8, nrow(gsea_top_plot)*0.3+3), dpi = 300)
}

message("✓ GSEA completado")

# ============================================================
# 17) GENES DE SECRECIÓN DE VESÍCULAS EXTRACELULARES
# ============================================================
message("Análisis de genes de vesículas extracelulares...")

vesicle_genes <- list(
  ESCRT = c("HGS","STAM","STAM2","TSG101","VPS28","VPS37A","VPS37B","VPS37C",
            "MVB12A","MVB12B","UBAP1","SNF8","VPS25","VPS36",
            "CHMP1A","CHMP1B","CHMP2A","CHMP2B","CHMP3","CHMP4A","CHMP4B",
            "CHMP5","CHMP6","CHMP7","IST1","VPS4A","VPS4B",
            "SDCBP","PDCD6IP","BROX","VTA1"),
  Membrane_organizers = c("CD63","CD81","CD82","CD9","TSPAN6","TSPAN8",
                          "CD151","CD37","CAPN1","CAPN2","P2RX7","ANO6",
                          "XKR8","XKR9"),
  Exosomes = c("RAB27A","RAB27B","RAB35","RAB11A","RAB2B","RAB5A","RAB9A",
               "VAMP3","VAMP2","VAMP7","VAMP8","STX4","STX5","SYTL4","SYTL5",
               "GPRC5A","GPRC5C","SDC4","SDC1","COPS5","CD34","RAB11FIP5",
               "UNC13D","ATP13A2","EXPH5","PTPN23","STEAP3","ATP9A"),
  Microvesicles = c("RHOA","CDC42","RAB22A","DIAPH3","ANXA1","ANXA2","ANXA5",
                    "ARF1","ARF6","ARRDC1","PLD1","PLD2","ABCA3","GGA1","GGA2",
                    "TSPAN14","SMPD3","MYO1A","GLS")
)

all_vesicle <- unique(unlist(vesicle_genes))

# Convertir SYMBOL humano/ratón a ENSEMBL de ratón
# Intentar mapeo directo SYMBOL -> ENSEMBL en org.Mm.eg.db
# (v2: los símbolos de la lista están en MAYÚSCULAS (formato humano); en
#  ratón son "Chmp1a", así que se convierten a ese formato y se compara
#  sin distinguir mayúsculas)
all_vesicle_mm <- paste0(substr(all_vesicle, 1, 1), tolower(substring(all_vesicle, 2)))
valid_mm <- intersect(all_vesicle_mm, AnnotationDbi::keys(org.Mm.eg.db, "SYMBOL"))
ens_map <- AnnotationDbi::select(
  org.Mm.eg.db,
  keys      = valid_mm,
  keytype   = "SYMBOL",
  columns   = c("ENSEMBL", "ENTREZID")
) %>% filter(!is.na(ENSEMBL))

# Buscar esos genes en res_df
vesicle_hits <- res_df %>%
  filter(toupper(SYMBOL) %in% all_vesicle | gene %in% ens_map$ENSEMBL) %>%
  mutate(
    vesicle_category = case_when(
      toupper(SYMBOL) %in% vesicle_genes$ESCRT               ~ "ESCRT",
      toupper(SYMBOL) %in% vesicle_genes$Membrane_organizers ~ "Membrane_organizers",
      toupper(SYMBOL) %in% vesicle_genes$Exosomes            ~ "Exosomes",
      toupper(SYMBOL) %in% vesicle_genes$Microvesicles       ~ "Microvesicles",
      TRUE ~ "Other"
    ),
    DEG_status = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange >  0.5 ~ "UP",
      !is.na(padj) & padj < 0.05 & log2FoldChange < -0.5 ~ "DOWN",
      !is.na(padj) & padj < 0.05                          ~ "DE_low_FC",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(vesicle_category, padj)

write.csv(vesicle_hits, "08_Vesicle_Secretion/Vesicle_genes_DESeq2_stats.csv",
          row.names = FALSE)

# --- Heatmap de genes de vesículas ---
vesicle_ens_in_mat <- vesicle_hits$gene[vesicle_hits$gene %in% rownames(mat)]
if (length(vesicle_ens_in_mat) > 1) {
  mat_ves <- mat[vesicle_ens_in_mat, ord, drop = FALSE]
  mat_ves_z <- t(scale(t(mat_ves)))
  mat_ves_z[is.na(mat_ves_z)] <- 0
  
  # Anotaciones
  ann_row_ves <- vesicle_hits %>%
    filter(gene %in% vesicle_ens_in_mat) %>%
    select(gene, vesicle_category, DEG_status) %>%
    distinct(gene, .keep_all = TRUE) %>%
    column_to_rownames("gene")
  ann_row_ves <- ann_row_ves[rownames(mat_ves_z), , drop = FALSE]
  
  # Rownames con SYMBOL si disponible
  sym_labels <- vesicle_hits$SYMBOL[match(rownames(mat_ves_z), vesicle_hits$gene)]
  sym_labels[is.na(sym_labels)] <- rownames(mat_ves_z)[is.na(sym_labels)]
  rownames(mat_ves_z) <- make.unique(sym_labels)
  rownames(ann_row_ves) <- rownames(mat_ves_z)
  
  cat_colors <- c("ESCRT" = "#E41A1C", "Exosomes" = "#377EB8",
                  "Membrane_organizers" = "#4DAF4A", "Microvesicles" = "#984EA3")
  deg_colors <- c("UP" = "red", "DOWN" = "blue", "DE_low_FC" = "orange", "NS" = "grey80")
  
  h_ves <- max(6, length(vesicle_ens_in_mat) * 0.22 + 2)
  
  png("08_Vesicle_Secretion/Heatmap_VesicleGenes_Zscore.png",
      width = 2200, height = max(1800, h_ves*200), res = 200)
  pheatmap(
    mat_ves_z,
    color = rev(colorRampPalette(brewer.pal(11,"RdBu"))(100)),
    breaks = seq(-2, 2, length.out = 101),
    cluster_rows = TRUE, cluster_cols = FALSE,
    show_rownames = TRUE, show_colnames = FALSE,
    annotation_row = ann_row_ves,
    annotation_col = ann_col_hm,
    annotation_colors = list(
      vesicle_category = cat_colors,
      DEG_status = deg_colors,
      Group = cols_passage
    ),
    gaps_col = gap_pos,
    fontsize_row = 9, border_color = NA,
    main = "Vesicle Secretion Genes — Z-score (VST)"
  )
  dev.off()
}

# --- Dot plot de genes de vesículas por categoría ---
vesicle_plot_df <- vesicle_hits %>%
  filter(!is.na(log2FoldChange)) %>%
  mutate(SYMBOL_label = ifelse(is.na(SYMBOL), gene, SYMBOL))

if (nrow(vesicle_plot_df) > 0) {
  p_ves_dot <- ggplot(vesicle_plot_df,
                      aes(x = log2FoldChange, y = reorder(SYMBOL_label, log2FoldChange),
                          color = DEG_status, size = -log10(pmax(pvalue, 1e-50)))) +
    geom_point(alpha = 0.85) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey30") +
    facet_wrap(~ vesicle_category, scales = "free_y", ncol = 2) +
    scale_color_manual(values = c("UP"="red3","DOWN"="blue3",
                                  "DE_low_FC"="orange","NS"="grey60")) +
    scale_size_continuous(range = c(2, 8), name = "-log10(p)") +
    labs(title = "Vesicle Secretion Genes: High vs Low",
         x = "log2 Fold Change", y = NULL, color = "DEG Status") +
    theme_bw(base_size = 11) +
    theme(strip.text = element_text(face = "bold"),
          axis.text.y = element_text(size = 7, face = "italic"))
  
  ggsave("08_Vesicle_Secretion/Vesicle_genes_dotplot.png",
         p_ves_dot, width = 14, height = max(8, nrow(vesicle_plot_df)*0.25+3),
         dpi = 300, limitsize = FALSE)
}

# --- Volcano resaltando genes de vesículas ---
volcano_ves <- volcano_df %>%
  mutate(
    is_vesicle = toupper(SYMBOL) %in% all_vesicle,
    ves_cat    = case_when(
      toupper(SYMBOL) %in% vesicle_genes$ESCRT               ~ "ESCRT",
      toupper(SYMBOL) %in% vesicle_genes$Membrane_organizers ~ "Membrane",
      toupper(SYMBOL) %in% vesicle_genes$Exosomes            ~ "Exosomes",
      toupper(SYMBOL) %in% vesicle_genes$Microvesicles       ~ "Microvesicles",
      TRUE ~ "Other"
    )
  )

vesicle_label_df <- volcano_ves %>%
  filter(is_vesicle, !is.na(SYMBOL)) %>%
  arrange(padj) %>%
  slice_head(n = 25)

p_vol_ves <- ggplot() +
  geom_point(data = volcano_ves %>% filter(!is_vesicle),
             aes(x = log2FoldChange, y = -log10(padj + 1e-300)),
             color = "grey75", size = 0.8, alpha = 0.5) +
  geom_point(data = volcano_ves %>% filter(is_vesicle),
             aes(x = log2FoldChange, y = -log10(padj + 1e-300), color = ves_cat),
             size = 2.5, alpha = 0.9) +
  geom_text_repel(data = vesicle_label_df,
                  aes(x = log2FoldChange, y = -log10(padj + 1e-300), label = SYMBOL),
                  size = 3, fontface = "italic", max.overlaps = 30) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05),  linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("ESCRT"="#E41A1C","Exosomes"="#377EB8",
                                "Membrane"="#4DAF4A","Microvesicles"="#984EA3",
                                "Other"="grey50")) +
  labs(title = "Volcano — Vesicle Secretion Genes Highlighted",
       x = "log2 Fold Change", y = "-log10(padj)", color = "Category") +
  theme_classic(base_size = 13)

ggsave("08_Vesicle_Secretion/Volcano_VesicleGenes_highlighted.png",
       p_vol_ves, width = 10, height = 7, dpi = 300)

# --- ORA sobre genes de vesículas DEGs ---
vesicle_deg_entrez <- vesicle_hits %>%
  filter(DEG_status %in% c("UP","DOWN"), !is.na(ENTREZID)) %>%
  pull(ENTREZID) %>% unique()

if (length(vesicle_deg_entrez) >= 3) {
  go_ves <- enrichGO(gene = vesicle_deg_entrez, universe = bg_entrez,
                     OrgDb = org.Mm.eg.db, ont = "BP",
                     pAdjustMethod = "BH", pvalueCutoff = 0.1, readable = TRUE)
  write.csv(as.data.frame(go_ves),
            "08_Vesicle_Secretion/GO_BP_VesicleGenes_DEGs.csv", row.names = FALSE)
  
  if (nrow(as.data.frame(go_ves)) > 0) {
    p_go_ves <- dotplot(go_ves, showCategory = 20,
                        title = "GO BP — Vesicle DEGs") +
      theme(axis.text.y = element_text(size = 8))
    ggsave("08_Vesicle_Secretion/GO_BP_VesicleGenes_dotplot.png",
           p_go_ves, width = 10, height = 9, dpi = 300)
  }
}

# --- Resumen tabla de vesículas ---
vesicle_summary <- vesicle_hits %>%
  group_by(vesicle_category, DEG_status) %>%
  summarise(n_genes = n(),
            genes = paste(na.omit(SYMBOL), collapse = ", "),
            .groups = "drop")
write.csv(vesicle_summary, "08_Vesicle_Secretion/Vesicle_genes_summary_table.csv",
          row.names = FALSE)

message("✓ Análisis vesículas extracelulares completado")

# ============================================================
# 18) GSEA VESÍCULAS EXTRACELULARES
# ============================================================
message("GSEA vesículas extracelulares...")

# Convertir vesicle_genes (SYMBOL) a ENTREZ para fgsea
vesicle_gsea_sets <- lapply(vesicle_genes, function(syms) {
  # v2: MAYÚSCULAS (humano) → formato ratón (Chmp1a); solo claves válidas
  syms_mm <- paste0(substr(syms, 1, 1), tolower(substring(syms, 2)))
  syms_mm <- intersect(syms_mm, AnnotationDbi::keys(org.Mm.eg.db, "SYMBOL"))
  if (length(syms_mm) == 0) return(character(0))
  ids <- AnnotationDbi::select(org.Mm.eg.db, keys = syms_mm,
                               keytype = "SYMBOL", columns = "ENTREZID")
  as.character(na.omit(unique(ids$ENTREZID)))
})
vesicle_gsea_sets <- vesicle_gsea_sets[sapply(vesicle_gsea_sets, length) >= 5]

if (length(vesicle_gsea_sets) > 0) {
  set.seed(42)
  gsea_ves <- fgsea::fgsea(
    pathways = vesicle_gsea_sets,
    stats    = gene_list,
    minSize  = 5,
    maxSize  = 500,
    nperm    = 10000
  )
  gsea_ves$leadingEdge <- sapply(gsea_ves$leadingEdge, function(x) {
    syms <- AnnotationDbi::mapIds(org.Mm.eg.db, x, "SYMBOL", "ENTREZID", multiVals = "first")
    paste(na.omit(syms), collapse = ";")
  })
  write.csv(gsea_ves, "08_Vesicle_Secretion/GSEA_VesicleGene_sets.csv", row.names = FALSE)
  
  # Plot NES
  p_ves_gsea <- ggplot(gsea_ves %>% mutate(
    Direction = ifelse(NES > 0, "High", "Low"),
    sig_label = ifelse(padj < 0.25, "*", "")
  ), aes(x = NES, y = reorder(pathway, NES), fill = Direction)) +
    geom_col(color = "black", width = 0.6) +
    geom_text(aes(label = sig_label, x = NES + sign(NES)*0.05), size = 5) +
    scale_fill_manual(values = c("High"="red3","Low"="blue3")) +
    labs(title = "GSEA — Vesicle Secretion Gene Sets",
         x = "NES", y = NULL, fill = "Enriched in") +
    theme_bw(base_size = 13)
  
  ggsave("08_Vesicle_Secretion/GSEA_Vesicle_NES_barplot.png",
         p_ves_gsea, width = 10, height = 6, dpi = 300)
  
  # Enrichment plots individuales
  for (pw in gsea_ves$pathway) {
    tryCatch({
      p_enr <- fgsea::plotEnrichment(vesicle_gsea_sets[[pw]], gene_list) +
        labs(title = pw,
             subtitle = paste0("NES=", round(gsea_ves$NES[gsea_ves$pathway==pw], 2),
                               "  padj=", signif(gsea_ves$padj[gsea_ves$pathway==pw], 3)))
      ggsave(paste0("08_Vesicle_Secretion/GSEA_enrichment_", pw, ".png"),
             p_enr, width = 8, height = 4, dpi = 200)
    }, error = function(e) NULL)
  }
}

# ============================================================
# 19) GENES DE INTERÉS DEL EXCEL (si existe)
# ============================================================
excel_path <- "LLC1_Gene_Signatures_Annotated (1).xlsx"
if (file.exists(excel_path)) {
  tryCatch({
    diag <- readxl::read_excel(excel_path, sheet = "Diagnostic_Genes")
    genes_interest_ens <- unique(na.omit(as.character(diag$`ensembl-ID`)))
    interest_df <- res2 %>%
      filter(gene %in% genes_interest_ens) %>%
      arrange(padj)
    write.csv(interest_df, "02_DESeq2_Results/GenesInteres_Diagnostic.csv", row.names = FALSE)
    message("✓ Genes diagnóstico del Excel procesados")
  }, error = function(e) message("Excel no encontrado o error: ", e$message))
}

# ============================================================
# RESUMEN FINAL
# ============================================================
message("\n========================================")
message(" ANÁLISIS COMPLETO FINALIZADO")
message("========================================")
message("01_QC_Normalization/    → Librerías brutas, normalizadas, boxplot, densidades")
message("02_DESeq2_Results/      → Resultados completos y listas de DEGs")
message("03_Plots_Main/          → MA, Volcano, PCA, Heatmap, Waterfall")
message("04_GO_Analysis/         → BP, CC, MF (dotplot, barplot, Up/Down, emapplot)")
message("05_Reactome/            → Reactome pathways (todos, Up, Down, compare, emapplot)")
message("06_KEGG/                → KEGG pathways (todos, Up, Down, compare, emapplot)")
message("07_GSEA_Grouped/        → GSEA por: Calcium, Mitochondria, ER, Adhesion, Proliferation, ECM")
message("08_Vesicle_Secretion/   → Heatmap, dotplot, volcano, ORA, GSEA de genes vesiculares")
message("09_Dendrograms/         → Dendrograma, heatmap distancias, correlación Pearson")
message("========================================\n")

# ============================================================
# ============================================================
# PARTE 2 — GSEA MULTI-CATEGORÍA, SECRETADOS, CIFS PROPIO,
#           VOLCANO ANOTADO, HEATMAPS MECANÍSTICOS
# ============================================================
# ============================================================
# Operador utilitario
`%||%` <- function(a, b) if (!is.null(a)) a else b

# ── Función de simplificación de nombres de pathways ──────
# Elimina prefijos estándar de bases de datos (GOBP_, GOCC_, GOMF_,
# HALLMARK_, KEGG_, REACTOME_, WP_, HP_, PID_, BIOCARTA_)
# y convierte underscores a espacios con Title Case.
simplify_pathway <- function(x, max_chars = 45) {
  x %>%
    # Quitar prefijos de db
    str_remove("^(GOBP|GOCC|GOMF|HALLMARK|KEGG_MEDICUS_REFERENCE|KEGG_MEDICUS_VARIANT|KEGG_MEDICUS_PATHOGEN|KEGG_MEDICUS_ENV_FACTOR|KEGG_MEDICUS|KEGG|REACTOME|WP|HP|PID|BIOCARTA|GOMF|NABA|SIG|SA)_") %>%
    # Underscores → espacios
    str_replace_all("_", " ") %>%
    # Title case
    str_to_title() %>%
    # Acortar
    str_trunc(max_chars)
}

message("✓ Librerías cargadas")


# ============================================================
# 1) CREAR ESTRUCTURA DE CARPETAS
# ============================================================
gsea_dirs <- c(
  "07_GSEA/00_Summary",
  "07_GSEA/01_Calcium",
  "07_GSEA/02_Mitochondria",
  "07_GSEA/03_ER_processes",
  "07_GSEA/04_Adhesion",
  "07_GSEA/05_Proliferation",
  "07_GSEA/06_ECM",
  "07_GSEA/07_Vesicles_ESCRT",
  "07_GSEA/07_Vesicles_Membrane_organizers",
  "07_GSEA/07_Vesicles_Exosomes",
  "07_GSEA/07_Vesicles_Microvesicles",
  "07_GSEA/07_Vesicles_Summary"
)
for (d in gsea_dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
message("✓ Carpetas creadas en 07_GSEA/")


# ============================================================
# 2) CARGAR Y PREPARAR RESULTADOS DESeq2
# ============================================================
if (!exists("res_df")) {
  message("Leyendo DESeq2 results desde disco...")
  res_df <- read.csv(
    "02_DESeq2_Results/DESeq2_results_High_vs_Low_full.csv",
    check.names = FALSE
  )
} else {
  message("Usando res_df ya cargado en sesión.")
}

# Columna ensembl limpia (sin versión)
if (!"ensembl_clean" %in% colnames(res_df)) {
  id_col <- if ("gene" %in% colnames(res_df)) "gene" else colnames(res_df)[1]
  res_df$ensembl_clean <- sub("\\..*$", "", res_df[[id_col]])
}

# Mapeo ENSEMBL → SYMBOL + ENTREZID
if (!"ENTREZID" %in% colnames(res_df)) {
  message("Mapeando ENSEMBL → ENTREZID...")
  res_df$SYMBOL <- AnnotationDbi::mapIds(
    org.Mm.eg.db,
    keys    = res_df$ensembl_clean,
    keytype = "ENSEMBL",
    column  = "SYMBOL",
    multiVals = "first"
  )
  res_df$ENTREZID <- AnnotationDbi::mapIds(
    org.Mm.eg.db,
    keys    = res_df$ensembl_clean,
    keytype = "ENSEMBL",
    column  = "ENTREZID",
    multiVals = "first"
  )
}


# ============================================================
# 3) CONSTRUIR RANKED GENE LIST (log2FC × ENTREZID)
# ============================================================
gene_list <- res_df %>%
  filter(!is.na(log2FoldChange), !is.na(ENTREZID)) %>%
  arrange(desc(log2FoldChange)) %>%
  distinct(ENTREZID, .keep_all = TRUE)

ranked_vector <- setNames(gene_list$log2FoldChange, gene_list$ENTREZID)
message("Genes en ranked list: ", length(ranked_vector))

# ── Tabla de traducción ENTREZID -> SYMBOL vía biomaRt (una sola vez) ──
# Reemplaza el uso repetido de org.Mm.eg.db dentro de
# safe_leading_edge_symbols() (que falla/es lento en este entorno).
# Se construye UNA tabla local para todos los ENTREZID presentes en
# ranked_vector, y se consulta localmente (rápido) en cada llamada.
message("Construyendo tabla ENTREZID -> SYMBOL vía biomaRt...")
entrez_to_symbol_map <- tryCatch({
  mouse_mart_ez <- biomaRt::useEnsembl(biomart = "genes",
                                        dataset = "mmusculus_gene_ensembl")
  ez_tab <- biomaRt::getBM(
    attributes = c("entrezgene_id", "mgi_symbol"),
    filters    = "entrezgene_id",
    values     = names(ranked_vector),
    mart       = mouse_mart_ez
  )
  ez_tab <- ez_tab[ez_tab$mgi_symbol != "" & !is.na(ez_tab$entrezgene_id), ]
  setNames(ez_tab$mgi_symbol, as.character(ez_tab$entrezgene_id))
}, error = function(e) {
  message("  biomaRt no disponible (", e$message, ") — fallback a org.Mm.eg.db")
  NULL
})
message("  Tabla ENTREZID->SYMBOL: ", length(entrez_to_symbol_map), " genes")


# ============================================================
# 4) DESCARGAR GENE SETS MSigDB PARA RATÓN
# ============================================================
message("Descargando gene sets MSigDB para Mus musculus...")

msig_h  <- msigdbr(species = "Mus musculus", collection = "H")
msig_c2 <- msigdbr(species = "Mus musculus", collection = "C2")
msig_c5 <- msigdbr(species = "Mus musculus", collection = "C5")

msig_all <- bind_rows(msig_h, msig_c2, msig_c5)

make_gs_list <- function(df) {
  df %>%
    dplyr::select(gs_name, ncbi_gene) %>%
    group_by(gs_name) %>%
    summarise(genes = list(as.character(ncbi_gene)), .groups = "drop") %>%
    { setNames(.$genes, .$gs_name) }
}

gs_all <- make_gs_list(msig_all)
message("Total gene sets disponibles: ", length(gs_all))


# ============================================================
# 5) GENE SETS CUSTOM — VESÍCULAS EXTRACELULARES
# ============================================================
vesicle_genes <- list(
  ESCRT = c(
    "HGS","STAM","STAM2","TSG101","VPS28","VPS37A","VPS37B","VPS37C",
    "MVB12A","MVB12B","UBAP1","SNF8","VPS25","VPS36",
    "CHMP1A","CHMP1B","CHMP2A","CHMP2B","CHMP3","CHMP4A","CHMP4B",
    "CHMP5","CHMP6","CHMP7","IST1","VPS4A","VPS4B",
    "SDCBP","PDCD6IP","BROX","VTA1"
  ),
  Membrane_organizers = c(
    "CD63","CD81","CD82","CD9","TSPAN6","TSPAN8",
    "CD151","CD37","CAPN1","CAPN2","P2RX7","ANO6","XKR8","XKR9"
  ),
  Exosomes = c(
    "RAB27A","RAB27B","RAB35","RAB11A","RAB2B","RAB5A","RAB9A",
    "VAMP3","VAMP2","VAMP7","VAMP8","STX4","STX5","SYTL4","SYTL5",
    "GPRC5A","GPRC5C","SDC4","SDC1","COPS5","CD34","RAB11FIP5",
    "UNC13D","ATP13A2","EXPH5","PTPN23","STEAP3","ATP9A"
  ),
  Microvesicles = c(
    "RHOA","CDC42","RAB22A","DIAPH3","ANXA1","ANXA2","ANXA5",
    "ARF1","ARF6","ARRDC1","PLD1","PLD2","ABCA3","GGA1","GGA2",
    "TSPAN14","SMPD3","MYO1A","GLS"
  )
)


# ============================================================
# 6) KEYWORDS POR CATEGORÍA BIOLÓGICA
# ============================================================
category_keywords <- list(
  
  Calcium = c(
    "CALCIUM", "CALCI", "CAMK", "CALMODULIN", "NFAT",
    "RYANODINE", "IP3", "STORE_OPERATED", "CALCIUM_CHANNEL",
    "CALCIUM_ION", "VOLTAGE_GATED_CALCIUM", "CALCINEURIN",
    "CALCIUM_MEDIATED", "CALCIUM_SIGNALING"
  ),
  
  Mitochondria = c(
    "MITOCHONDRI", "OXIDATIVE_PHOSPHORYLATION", "ELECTRON_TRANSPORT",
    "TCA_CYCLE", "CITRIC_ACID", "ATP_SYNTHESIS", "RESPIRATORY_CHAIN",
    "OXPHOS", "MITOPHAGY", "COMPLEX_I", "COMPLEX_II",
    "COMPLEX_III", "COMPLEX_IV", "COMPLEX_V", "KREBS",
    "MITOCHONDRIAL_MEMBRANE", "MITOCHONDRIAL_MATRIX",
    "REACTIVE_OXYGEN", "ROS_PRODUCTION"
  ),
  
  ER_Processes = c(
    "ENDOPLASMIC_RETICULUM", "ER_STRESS", "UNFOLDED_PROTEIN",
    "UPR", "PROTEIN_FOLDING", "ERAD", "ER_TO_GOLGI",
    "PROTEIN_PROCESSING", "IRE1", "ATF6", "PERK",
    "CHAPERONE", "GLYCOPROTEIN_FOLDING", "N_GLYCOSYLATION",
    "SARCOPLASMIC_RETICULUM", "CALCIUM_ER"
  ),
  
  Adhesion = c(
    "CELL_ADHESION", "ADHESION_MOLECULE", "INTEGRIN",
    "FOCAL_ADHESION", "ECM_RECEPTOR", "CADHERIN",
    "SELECTIN", "ICAM", "VCAM", "CELL_MATRIX",
    "ADHERENS_JUNCTION", "TIGHT_JUNCTION", "GAP_JUNCTION",
    "CELL_SUBSTRATE_ADHESION", "EXTRACELLULAR_MATRIX_RECEPTOR"
  ),
  
  Proliferation = c(
    "CELL_CYCLE", "PROLIFERATION", "DNA_REPLICATION",
    "MITOSIS", "G1_S", "S_PHASE", "G2_M",
    "CHECKPOINT", "CYCLIN", "CDK", "TELOMERE",
    "KINETOCHORE", "SPINDLE", "CHROMOSOME_SEGREGATION",
    "CELL_DIVISION", "MISMATCH_REPAIR", "BASE_EXCISION"
  ),
  
  ECM = c(
    "EXTRACELLULAR_MATRIX", "COLLAGEN", "FIBRONECTIN",
    "LAMININ", "PROTEOGLYCAN", "MMP", "MATRIX_METALLOPROTEIN",
    "ECM_REMODELING", "BASEMENT_MEMBRANE",
    "GLYCOSAMINOGLYCAN", "HEPARAN_SULFATE",
    "TENASCIN", "FIBRILLAR_COLLAGEN", "ECM_ORGANIZATION",
    "TISSUE_REMODELING"
  )
)


# ============================================================
# 7) FUNCIÓN AUXILIAR: RESOLUCIÓN DE SÍMBOLOS → ENTREZID RATÓN
# ============================================================
# Estrategia: primero ALIAS (tolerante a mayúsculas/minúsculas),
# luego Title Case como fallback, luego SYMBOL directo.
resolve_to_mouse_entrez <- function(syms) {
  safe_map <- function(keys, keytype) {
    tryCatch(
      AnnotationDbi::mapIds(
        org.Mm.eg.db,
        keys      = keys,
        keytype   = keytype,
        column    = "ENTREZID",
        multiVals = "first"
      ),
      error = function(e) setNames(rep(NA_character_, length(keys)), keys)
    )
  }
  
  # Intento 1: ALIAS con mayúsculas
  ids <- safe_map(toupper(syms), "ALIAS")
  
  # Intento 2: Title Case con SYMBOL para los que fallaron
  miss <- is.na(ids)
  if (any(miss)) {
    syms_tc <- paste0(
      toupper(substr(syms[miss], 1, 1)),
      tolower(substr(syms[miss], 2, nchar(syms[miss])))
    )
    ids[miss] <- safe_map(syms_tc, "SYMBOL")
  }
  
  # Intento 3: SYMBOL directo en mayúsculas para los que aún fallan
  miss2 <- is.na(ids)
  if (any(miss2)) {
    ids[miss2] <- safe_map(toupper(syms[miss2]), "SYMBOL")
  }
  
  as.character(na.omit(unique(ids)))
}

# Variante para mapear símbolos → SYMBOL display (para tablas)
resolve_to_mouse_symbol <- function(syms) {
  safe_sym <- function(keys, keytype) {
    tryCatch(
      AnnotationDbi::mapIds(
        org.Mm.eg.db,
        keys      = keys,
        keytype   = keytype,
        column    = "SYMBOL",
        multiVals = "first"
      ),
      error = function(e) setNames(rep(NA_character_, length(keys)), keys)
    )
  }
  ids <- safe_sym(toupper(syms), "ALIAS")
  miss <- is.na(ids)
  if (any(miss)) {
    syms_tc <- paste0(
      toupper(substr(syms[miss], 1, 1)),
      tolower(substr(syms[miss], 2, nchar(syms[miss])))
    )
    ids[miss] <- safe_sym(syms_tc, "SYMBOL")
  }
  ids  # named vector, NA donde no mapea
}


# ============================================================
# 8) FUNCIÓN: IMPRIMIR GENE SETS POR CATEGORÍA (cobertura)
# ============================================================
print_category_gene_sets <- function(category_keywords, gs_all,
                                     ranked_vector, vesicle_genes) {
  
  cat("\n", strrep("=", 72), "\n", sep = "")
  cat(" GENE SETS BUSCADOS POR CATEGORÍA — COBERTURA EN EL DATASET\n")
  cat(strrep("=", 72), "\n\n", sep = "")
  
  for (cat_name in names(category_keywords)) {
    keywords <- category_keywords[[cat_name]]
    pattern  <- paste(keywords, collapse = "|")
    matched_sets <- names(gs_all)[grepl(pattern, names(gs_all), ignore.case = TRUE)]
    
    coverage_df <- data.frame(
      gene_set          = matched_sets,
      n_genes_in_set    = sapply(matched_sets, function(gs) length(gs_all[[gs]])),
      n_genes_in_ranked = sapply(matched_sets, function(gs) {
        sum(gs_all[[gs]] %in% names(ranked_vector))
      }),
      stringsAsFactors = FALSE
    ) %>%
      mutate(pct_covered = round(100 * n_genes_in_ranked / n_genes_in_set, 1)) %>%
      arrange(desc(n_genes_in_ranked))
    
    cat(sprintf("── %s %s\n", cat_name,
                strrep("─", max(0, 60 - nchar(cat_name)))))
    cat(sprintf("   Keywords : %s\n", paste(keywords, collapse = ", ")))
    cat(sprintf("   Gene sets encontrados: %d\n\n", nrow(coverage_df)))
    
    if (nrow(coverage_df) > 0) {
      cat(sprintf("   %-60s  %6s  %8s  %7s\n",
                  "Gene Set", "Genes", "En datos", "% Cov."))
      cat("   ", strrep("-", 86), "\n", sep = "")
      for (i in seq_len(nrow(coverage_df))) {
        cat(sprintf("   %-60s  %6d  %8d  %6.1f%%\n",
                    stringr::str_trunc(coverage_df$gene_set[i], 60),
                    coverage_df$n_genes_in_set[i],
                    coverage_df$n_genes_in_ranked[i],
                    coverage_df$pct_covered[i]))
      }
    }
    cat("\n")
  }
  
  # Vesículas custom
  cat(strrep("=", 72), "\n", sep = "")
  cat(" GENE SETS CUSTOM — VESÍCULAS EXTRACELULARES\n")
  cat(strrep("=", 72), "\n\n", sep = "")
  
  for (ves_name in names(vesicle_genes)) {
    syms_input  <- vesicle_genes[[ves_name]]
    entrez_ids  <- resolve_to_mouse_entrez(syms_input)
    n_in_ranked <- sum(entrez_ids %in% names(ranked_vector))
    
    # Display: mapear cada símbolo individualmente
    syms_mouse <- resolve_to_mouse_symbol(syms_input)
    
    cat(sprintf("── %s %s\n", ves_name,
                strrep("─", max(0, 60 - nchar(ves_name)))))
    cat(sprintf("   Genes definidos   : %d\n", length(syms_input)))
    cat(sprintf("   Mapeados a ENTREZ : %d\n", length(entrez_ids)))
    cat(sprintf("   En ranked list    : %d / %d  (%.1f%%)\n\n",
                n_in_ranked, length(entrez_ids),
                100 * n_in_ranked / max(length(entrez_ids), 1)))
    
    cat(sprintf("   %-12s  %-14s  %s\n", "Símbolo", "Ratón (db)", "En datos"))
    cat("   ", strrep("-", 44), "\n", sep = "")
    
    for (i in seq_along(syms_input)) {
      ms_sym <- if (!is.na(syms_mouse[i])) syms_mouse[i] else "NO_MAP"
      
      # Obtener ENTREZID individual para verificar presencia
      eid_i <- tryCatch(
        AnnotationDbi::mapIds(
          org.Mm.eg.db,
          keys      = toupper(syms_input[i]),
          keytype   = "ALIAS",
          column    = "ENTREZID",
          multiVals = "first"
        ),
        error = function(e) NA_character_
      )
      if (is.na(eid_i)) {
        syms_tc <- paste0(
          toupper(substr(syms_input[i], 1, 1)),
          tolower(substr(syms_input[i], 2, nchar(syms_input[i])))
        )
        eid_i <- tryCatch(
          AnnotationDbi::mapIds(
            org.Mm.eg.db,
            keys      = syms_tc,
            keytype   = "SYMBOL",
            column    = "ENTREZID",
            multiVals = "first"
          ),
          error = function(e) NA_character_
        )
      }
      en_datos <- if (!is.na(eid_i) && as.character(eid_i) %in% names(ranked_vector)) "✓" else "✗"
      cat(sprintf("   %-12s  %-14s  %s\n", syms_input[i], ms_sym, en_datos))
    }
    cat("\n")
  }
}

# Llamar para inspección previa
print_category_gene_sets(category_keywords, gs_all, ranked_vector, vesicle_genes)


# ============================================================
# 9) FUNCIÓN AUXILIAR: EXTRAER leadingEdge SEGURO
# ============================================================
# CORRECCIÓN PRINCIPAL: fgsea devuelve leadingEdge como Rle de listas.
# Se debe convertir a lista R normal con as.list() antes de map_chr().
safe_leading_edge_symbols <- function(le_col) {
  # le_col: la columna leadingEdge del data.frame de fgsea (puede ser Rle)
  # Usa la tabla `entrez_to_symbol_map` (biomaRt) construida una sola vez
  # tras crear ranked_vector. Si no existe o está vacía (biomaRt no
  # disponible), cae a org.Mm.eg.db como respaldo.
  le_list <- as.list(le_col)
  use_biomart <- exists("entrez_to_symbol_map") &&
    !is.null(entrez_to_symbol_map) && length(entrez_to_symbol_map) > 0

  map_chr(le_list, function(ids) {
    if (length(ids) == 0) return("")
    ids_chr <- as.character(ids)
    if (use_biomart) {
      syms <- entrez_to_symbol_map[ids_chr]
    } else {
      syms <- tryCatch(
        AnnotationDbi::mapIds(
          org.Mm.eg.db,
          keys      = ids_chr,
          keytype   = "ENTREZID",
          column    = "SYMBOL",
          multiVals = "first"
        ),
        error = function(e) rep(NA_character_, length(ids_chr))
      )
    }
    paste(na.omit(syms), collapse = ";")
  })
}

safe_leading_edge_ids <- function(le_col) {
  le_list <- as.list(le_col)
  map_chr(le_list, function(ids) paste(as.character(ids), collapse = ";"))
}


# ============================================================
# 10) GSEA POR KEYWORDS (MSigDB)
# ============================================================
run_gsea_by_keywords <- function(ranked, gs_list, keywords,
                                 category_name, outdir,
                                 min_size    = 10,
                                 max_size    = 500,
                                 nperm       = 10000,
                                 padj_cutoff = 0.25,
                                 n_show      = 25) {
  
  pattern  <- paste(keywords, collapse = "|")
  gs_names <- names(gs_list)[grepl(pattern, names(gs_list), ignore.case = TRUE)]
  
  if (length(gs_names) == 0) {
    message("  [", category_name, "] Sin gene sets que coincidan con keywords.")
    return(invisible(NULL))
  }
  message("  [", category_name, "] Gene sets encontrados: ", length(gs_names))
  
  gs_sub <- gs_list[gs_names]
  
  set.seed(42)
  res_raw <- tryCatch(
    fgsea::fgsea(
      pathways    = gs_sub,
      stats       = ranked,
      minSize     = min_size,
      maxSize     = max_size,
      nPermSimple = nperm
    ),
    error = function(e) {
      message("  [", category_name, "] Error en fgsea: ", e$message)
      return(NULL)
    }
  )
  
  if (is.null(res_raw) || nrow(res_raw) == 0) {
    message("  [", category_name, "] Sin resultados.")
    return(invisible(NULL))
  }
  
  # CORRECCIÓN CLAVE: convertir a data.frame antes de cualquier dplyr/purrr
  res_df_gsea <- as.data.frame(res_raw)
  
  # Extraer leadingEdge de forma segura
  res_df_gsea$leadingEdge_SYMBOL <- safe_leading_edge_symbols(res_raw$leadingEdge)
  res_df_gsea$leadingEdge        <- safe_leading_edge_ids(res_raw$leadingEdge)
  
  res_gsea <- res_df_gsea %>%
    filter(!is.na(padj)) %>%
    arrange(padj) %>%
    mutate(
      Direction = ifelse(NES > 0, "Enriched in High", "Enriched in Low"),
      category  = category_name
    )
  
  write.csv(
    res_gsea,
    file.path(outdir, paste0("GSEA_", category_name, "_all_results.csv")),
    row.names = FALSE
  )
  
  res_sig <- res_gsea %>% filter(padj < padj_cutoff)
  write.csv(
    res_sig,
    file.path(outdir, paste0("GSEA_", category_name,
                             "_significant_padj", padj_cutoff, ".csv")),
    row.names = FALSE
  )
  
  message("  [", category_name, "] Significativos (padj<", padj_cutoff, "): ",
          nrow(res_sig))
  
  # ── Gráficos ──────────────────────────────────────────────
  plot_df <- res_sig %>%
    mutate(pathway_short = simplify_pathway(pathway, max_chars = 50))
  
  if (nrow(plot_df) > 0) {
    
    # Bubble plot
    n_half  <- floor(n_show / 2)
    idx_top <- head(order(plot_df$NES), n_half)
    idx_bot <- tail(order(plot_df$NES), n_half)
    idx_sel <- unique(c(idx_top, idx_bot))
    plot_bubble <- plot_df[idx_sel, ]
    
    p_bubble <- ggplot(
      plot_bubble,
      aes(x     = NES,
          y     = reorder(pathway_short, NES),
          color = Direction,
          size  = -log10(padj + 1e-10))
    ) +
      geom_point(alpha = 0.85) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
      scale_color_manual(values = c("Enriched in High" = "#1F6B9E",
                                    "Enriched in Low"  = "#EC817D")) +
      scale_size_continuous(name = "-log10(padj)", range = c(4, 13)) +
      labs(
        title    = paste("GSEA —", category_name),
        subtitle = paste0(nrow(plot_df), " terms  |  padj < ", padj_cutoff),
        x = "Normalized Enrichment Score (NES)", y = NULL, color = "Direction"
      ) +
      theme_bw(base_size = 14) +
      theme(axis.text.y     = element_text(size = 11),
            axis.text.x     = element_text(size = 12),
            axis.title.x    = element_text(size = 13),
            legend.text     = element_text(size = 11),
            legend.title    = element_text(size = 12),
            legend.position = "right",
            plot.title      = element_text(face = "bold", size = 15),
            plot.subtitle   = element_text(size = 11))
    
    h_bub <- max(5, nrow(plot_bubble) * 0.38 + 2.5)
    ggsave(
      file.path(outdir, paste0("GSEA_", category_name, "_bubble.png")),
      p_bubble, width = 14, height = h_bub, dpi = 300, limitsize = FALSE
    )
    
    # Lollipop plot
    p_lolly <- ggplot(
      plot_df %>% arrange(NES),
      aes(x = NES, y = reorder(pathway_short, NES), color = Direction)
    ) +
      geom_segment(aes(x = 0, xend = NES,
                       y = reorder(pathway_short, NES),
                       yend = reorder(pathway_short, NES)),
                   linewidth = 0.9) +
      geom_point(aes(size = size), alpha = 0.9) +
      geom_vline(xintercept = 0, linetype = "solid",
                 color = "grey30", linewidth = 0.5) +
      scale_color_manual(values = c("Enriched in High" = "#1F6B9E",
                                    "Enriched in Low"  = "#EC817D")) +
      scale_size_continuous(name = "Gene set size", range = c(3, 9)) +
      labs(title = paste("GSEA —", category_name),
           x = "NES", y = NULL, color = "Direction") +
      theme_bw(base_size = 14) +
      theme(axis.text.y  = element_text(size = 11),
            axis.text.x  = element_text(size = 12),
            axis.title.x = element_text(size = 13),
            legend.text  = element_text(size = 11),
            legend.title = element_text(size = 12),
            plot.title   = element_text(face = "bold", size = 15))
    
    h_lol <- max(5, nrow(plot_df) * 0.33 + 2)
    ggsave(
      file.path(outdir, paste0("GSEA_", category_name, "_lollipop.png")),
      p_lolly, width = 14, height = h_lol, dpi = 300, limitsize = FALSE
    )
  }
  
  # Enrichment plots para los top 6 significativos
  top_paths <- res_sig %>%
    arrange(padj) %>%
    slice_head(n = 6) %>%
    pull(pathway)
  
  for (pw in top_paths) {
    tryCatch({
      nes_val  <- round(res_gsea$NES[res_gsea$pathway == pw], 3)
      padj_val <- signif(res_gsea$padj[res_gsea$pathway == pw], 3)
      p_enr <- fgsea::plotEnrichment(gs_sub[[pw]], ranked) +
        labs(
          title    = str_trunc(pw, 80),
          subtitle = paste0("NES = ", nes_val, "   padj = ", padj_val)
        ) +
        theme_classic(base_size = 13) +
        theme(plot.title    = element_text(size = 11, face = "bold"),
              plot.subtitle = element_text(size = 10),
              axis.text     = element_text(size = 11),
              axis.title    = element_text(size = 12))
      fname <- paste0("GSEA_enrichment_", make.names(str_trunc(pw, 40)), ".png")
      ggsave(file.path(outdir, fname), p_enr, width = 8, height = 4, dpi = 250)
    }, error = function(e) NULL)
  }
  
  return(res_gsea)
}


# ============================================================
# 11) GSEA CUSTOM (vesículas)
# ============================================================
run_gsea_custom <- function(ranked, custom_gs_list, set_name, outdir,
                            min_size    = 5,
                            nperm       = 10000,
                            padj_cutoff = 0.25) {
  
  # Símbolos humanos → ENTREZID ratón
  gs_entrez <- lapply(custom_gs_list, resolve_to_mouse_entrez)
  gs_entrez <- gs_entrez[sapply(gs_entrez, length) >= min_size]
  
  if (length(gs_entrez) == 0) {
    message("  [", set_name, "] Sin gene sets con ≥", min_size, " genes mapeados.")
    return(invisible(NULL))
  }
  
  set.seed(42)
  res_raw <- tryCatch(
    fgsea::fgsea(
      pathways    = gs_entrez,
      stats       = ranked,
      minSize     = min_size,
      maxSize     = 1000,
      nPermSimple = nperm
    ),
    error = function(e) {
      message("  [", set_name, "] Error fgsea: ", e$message)
      NULL
    }
  )
  
  if (is.null(res_raw) || nrow(res_raw) == 0) return(invisible(NULL))
  
  # CORRECCIÓN CLAVE: convertir a data.frame antes de operar
  res_df_gsea <- as.data.frame(res_raw)
  
  res_df_gsea$leadingEdge_SYMBOL <- safe_leading_edge_symbols(res_raw$leadingEdge)
  res_df_gsea$leadingEdge        <- safe_leading_edge_ids(res_raw$leadingEdge)
  
  res_gsea <- res_df_gsea %>%
    mutate(
      Direction      = ifelse(NES > 0, "Enriched in High", "Enriched in Low"),
      n_genes_mapped = sapply(pathway, function(p) length(gs_entrez[[p]]))
    ) %>%
    arrange(padj)
  
  write.csv(
    res_gsea,
    file.path(outdir, paste0("GSEA_", set_name, "_results.csv")),
    row.names = FALSE
  )
  
  # Enrichment plot por pathway
  for (pw in res_gsea$pathway) {
    tryCatch({
      nes_val  <- round(res_gsea$NES[res_gsea$pathway == pw], 3)
      padj_val <- signif(res_gsea$padj[res_gsea$pathway == pw], 3)
      n_genes  <- res_gsea$size[res_gsea$pathway == pw]
      p_enr <- fgsea::plotEnrichment(gs_entrez[[pw]], ranked) +
        labs(
          title    = pw,
          subtitle = paste0("NES = ", nes_val,
                            "   padj = ", padj_val,
                            "   n genes = ", n_genes)
        ) +
        theme_classic(base_size = 14) +
        theme(plot.title    = element_text(face = "bold", size = 13),
              plot.subtitle = element_text(size = 11),
              axis.text     = element_text(size = 12),
              axis.title    = element_text(size = 13))
      ggsave(
        file.path(outdir, paste0("GSEA_enrichment_", pw, ".png")),
        p_enr, width = 8, height = 4.5, dpi = 300
      )
    }, error = function(e) NULL)
  }
  
  return(res_gsea)
}


# ============================================================
# 12) GSEA POR CATEGORÍAS BIOLÓGICAS
# ============================================================
category_dirs <- list(
  Calcium       = "07_GSEA/01_Calcium",
  Mitochondria  = "07_GSEA/02_Mitochondria",
  ER_Processes  = "07_GSEA/03_ER_processes",
  Adhesion      = "07_GSEA/04_Adhesion",
  Proliferation = "07_GSEA/05_Proliferation",
  ECM           = "07_GSEA/06_ECM"
)

all_gsea_results <- list()

for (cat in names(category_keywords)) {
  message("\n── GSEA: ", cat, " ─────────────────────────────")
  res <- run_gsea_by_keywords(
    ranked        = ranked_vector,
    gs_list       = gs_all,
    keywords      = category_keywords[[cat]],
    category_name = cat,
    outdir        = category_dirs[[cat]],
    min_size      = 10,
    max_size      = 500,
    nperm         = 10000,
    padj_cutoff   = 0.25,
    n_show        = 25
  )
  if (!is.null(res)) all_gsea_results[[cat]] <- res
}

message("\n✓ GSEA por categorías biológicas completado")


# ============================================================
# 13) GSEA CUSTOM — VESÍCULAS EXTRACELULARES
# ============================================================
message("\n── GSEA: Vesículas Extracelulares (custom gene sets) ───")

vesicle_category_dirs <- list(
  ESCRT               = "07_GSEA/07_Vesicles_ESCRT",
  Membrane_organizers = "07_GSEA/07_Vesicles_Membrane_organizers",
  Exosomes            = "07_GSEA/07_Vesicles_Exosomes",
  Microvesicles       = "07_GSEA/07_Vesicles_Microvesicles"
)

vesicle_gsea_results <- list()

for (ves_cat in names(vesicle_genes)) {
  message("  Procesando: ", ves_cat)
  res_ves <- run_gsea_custom(
    ranked         = ranked_vector,
    custom_gs_list = setNames(list(vesicle_genes[[ves_cat]]), ves_cat),
    set_name       = ves_cat,
    outdir         = vesicle_category_dirs[[ves_cat]],
    min_size       = 5,
    nperm          = 10000,
    padj_cutoff    = 0.25
  )
  if (!is.null(res_ves)) vesicle_gsea_results[[ves_cat]] <- res_ves
}

message("  GSEA conjunto de todas las categorías vesiculares...")
res_ves_all <- run_gsea_custom(
  ranked         = ranked_vector,
  custom_gs_list = vesicle_genes,
  set_name       = "All_Vesicle_Categories",
  outdir         = "07_GSEA/07_Vesicles_Summary",
  min_size       = 5,
  nperm          = 10000,
  padj_cutoff    = 0.25
)

message("✓ GSEA vesículas completado")

# ============================================================
# 12b) GSEA UNIFICADO — CALCIO (firma única)
#   Combina todos los keywords de calcio en UN SOLO gene set
#   personalizado usando todos los genes encontrados en los
#   pathways de calcio del MSigDB → produce un solo NES,
#   un solo lollipop y una sola firma de leading-edge genes.
# ============================================================
message("\n── GSEA unificado: Calcio (firma única) ─────────────────")

dir.create("07_GSEA/01_Calcium/Unified", recursive = TRUE, showWarnings = FALSE)

# Recopilar todos los genes únicos de los pathways de calcio
ca_pattern   <- paste(category_keywords$Calcium, collapse = "|")
ca_sets      <- names(gs_all)[grepl(ca_pattern, names(gs_all), ignore.case = TRUE)]
ca_genes_all <- unique(unlist(gs_all[ca_sets]))  # ENTREZIDs únicos

message("  Pathways de calcio combinados: ", length(ca_sets))
message("  Genes únicos en firma calcio: ", length(ca_genes_all))

# Correr GSEA con el gene set unificado
set.seed(42)
res_ca_unified_raw <- tryCatch(
  fgsea::fgsea(
    pathways    = list(Calcium_Unified = ca_genes_all),
    stats       = ranked_vector,
    minSize     = 10,
    maxSize     = 5000,
    nPermSimple = 10000
  ),
  error = function(e) { message("  Error GSEA calcio unificado: ", e$message); NULL }
)

if (!is.null(res_ca_unified_raw) && nrow(res_ca_unified_raw) > 0) {
  res_ca_unified <- as.data.frame(res_ca_unified_raw)
  res_ca_unified$leadingEdge_SYMBOL <- safe_leading_edge_symbols(
    res_ca_unified_raw$leadingEdge)
  res_ca_unified$leadingEdge <- safe_leading_edge_ids(
    res_ca_unified_raw$leadingEdge)
  
  message("  Calcio unificado → NES = ", round(res_ca_unified$NES, 3),
          "  padj = ", signif(res_ca_unified$padj, 3))
  
  # Leading-edge genes (símbolos)
  ca_le_syms <- strsplit(res_ca_unified$leadingEdge_SYMBOL, ";")[[1]]
  ca_le_syms <- trimws(ca_le_syms[ca_le_syms != ""])
  message("  Leading-edge genes: ", length(ca_le_syms))
  
  write.csv(res_ca_unified,
            "07_GSEA/01_Calcium/Unified/GSEA_Calcium_unified_result.csv",
            row.names = FALSE)
  write.csv(data.frame(SYMBOL = ca_le_syms),
            "07_GSEA/01_Calcium/Unified/Calcium_leading_edge_genes.csv",
            row.names = FALSE)
  
  # ── Figura: NES único + lollipop leading-edge ─────────────
  # Enriquecimiento
  p_ca_enr <- fgsea::plotEnrichment(
    list(Calcium_Unified = ca_genes_all)$Calcium_Unified,
    ranked_vector
  ) +
    labs(
      title    = "Calcium Signaling — Unified gene signature",
      subtitle = paste0("NES = ", round(res_ca_unified$NES, 3),
                        "   padj = ", signif(res_ca_unified$padj, 3),
                        "   Leading-edge genes: ", length(ca_le_syms))
    ) +
    theme_bw(base_size = 14) +
    theme(plot.title    = element_text(face = "bold", size = 15),
          plot.subtitle = element_text(size = 12))
  
  ggsave("07_GSEA/01_Calcium/Unified/Calcium_unified_enrichment_plot.png",
         p_ca_enr, width = 10, height = 5, dpi = 300)
  
  # Lollipop de los top 20 leading-edge genes por |log2FC|
  ca_le_df <- as.data.frame(res_df) %>%
    filter(SYMBOL %in% ca_le_syms, !is.na(log2FoldChange)) %>%
    distinct(SYMBOL, .keep_all = TRUE) %>%
    arrange(padj) %>%
    slice_head(n = 20) %>%
    mutate(Direction = ifelse(log2FoldChange > 0, "UP (High)", "DOWN (Low)"))
  
  if (nrow(ca_le_df) > 0) {
    p_ca_lolly <- ggplot(
      ca_le_df,
      aes(x = log2FoldChange,
          y = reorder(SYMBOL, log2FoldChange),
          color = Direction)
    ) +
      geom_segment(aes(x = 0, xend = log2FoldChange,
                       y = reorder(SYMBOL, log2FoldChange),
                       yend = reorder(SYMBOL, log2FoldChange)),
                   linewidth = 1.2, alpha = 0.8) +
      geom_point(aes(size = -log10(pmax(padj, 1e-30, na.rm = TRUE))),
                 alpha = 0.92) +
      geom_vline(xintercept = 0, linetype = "solid",
                 color = "grey30", linewidth = 0.5) +
      geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed",
                 color = "grey60", linewidth = 0.4) +
      scale_color_manual(values = c("UP (High)" = "#1F6B9E",
                                    "DOWN (Low)" = "#EC817D")) +
      scale_size_continuous(range = c(3, 10), name = "-log10(padj)") +
      labs(
        title    = "Calcium unified signature — Top leading-edge DEGs",
        subtitle = paste0("NES = ", round(res_ca_unified$NES, 3),
                          "   padj = ", signif(res_ca_unified$padj, 3)),
        x = "log2FC (High / Low)", y = NULL, color = "Direction"
      ) +
      theme_bw(base_size = 17) +
      theme(axis.text.y        = element_text(size = 18, face = "italic"),
            axis.text.x        = element_text(size = 15),
            axis.title.x       = element_text(size = 16, face = "bold"),
            legend.text        = element_text(size = 15),
            legend.title       = element_text(size = 15, face = "bold"),
            plot.title         = element_text(face = "bold", size = 19),
            plot.subtitle      = element_text(size = 14),
            panel.grid.major.y = element_blank(),
            panel.grid.minor   = element_blank())
    
    h_ca <- max(7, nrow(ca_le_df) * 0.58 + 3)
    ggsave("07_GSEA/01_Calcium/Unified/Calcium_unified_lollipop.png",
           p_ca_lolly, width = 12, height = h_ca, dpi = 300)
    message("✓ Figuras calcio unificado guardadas")
  }
}

# ============================================================
# 13b) GSEA UNIFICADO — VESÍCULAS (firma única)
#   Combina ESCRT + Membrane_organizers + Exosomes + Microvesicles
#   en UN SOLO gene set → produce un solo NES y lollipop.
# ============================================================
message("\n── GSEA unificado: Vesículas (firma única) ──────────────")

dir.create("07_GSEA/07_Vesicles_Summary/Unified", recursive = TRUE,
           showWarnings = FALSE)

# Todos los genes vesiculares → ENTREZIDs únicos
ves_syms_all    <- unique(unlist(vesicle_genes))
ves_entrez_all  <- resolve_to_mouse_entrez(ves_syms_all)
ves_entrez_all  <- ves_entrez_all[ves_entrez_all %in% names(ranked_vector)]

message("  Genes vesiculares totales: ", length(ves_syms_all))
message("  ENTREZIDs en ranked list: ", length(ves_entrez_all))

set.seed(42)
res_ves_unified_raw <- tryCatch(
  fgsea::fgsea(
    pathways    = list(Vesicles_Unified = ves_entrez_all),
    stats       = ranked_vector,
    minSize     = 5,
    maxSize     = 5000,
    nPermSimple = 10000
  ),
  error = function(e) { message("  Error GSEA vesículas unificado: ", e$message); NULL }
)

if (!is.null(res_ves_unified_raw) && nrow(res_ves_unified_raw) > 0) {
  res_ves_unified <- as.data.frame(res_ves_unified_raw)
  res_ves_unified$leadingEdge_SYMBOL <- safe_leading_edge_symbols(
    res_ves_unified_raw$leadingEdge)
  res_ves_unified$leadingEdge <- safe_leading_edge_ids(
    res_ves_unified_raw$leadingEdge)
  
  message("  Vesículas unificado → NES = ", round(res_ves_unified$NES, 3),
          "  padj = ", signif(res_ves_unified$padj, 3))
  
  ves_le_syms <- strsplit(res_ves_unified$leadingEdge_SYMBOL, ";")[[1]]
  ves_le_syms <- trimws(ves_le_syms[ves_le_syms != ""])
  message("  Leading-edge genes: ", length(ves_le_syms))
  
  write.csv(res_ves_unified,
            "07_GSEA/07_Vesicles_Summary/Unified/GSEA_Vesicles_unified_result.csv",
            row.names = FALSE)
  write.csv(data.frame(SYMBOL = ves_le_syms),
            "07_GSEA/07_Vesicles_Summary/Unified/Vesicles_leading_edge_genes.csv",
            row.names = FALSE)
  
  # Enrichment plot
  p_ves_enr <- fgsea::plotEnrichment(
    list(Vesicles_Unified = ves_entrez_all)$Vesicles_Unified,
    ranked_vector
  ) +
    labs(
      title    = "Vesicle Secretion — Unified gene signature",
      subtitle = paste0("NES = ", round(res_ves_unified$NES, 3),
                        "   padj = ", signif(res_ves_unified$padj, 3),
                        "   Leading-edge genes: ", length(ves_le_syms))
    ) +
    theme_bw(base_size = 14) +
    theme(plot.title    = element_text(face = "bold", size = 15),
          plot.subtitle = element_text(size = 12))
  
  ggsave("07_GSEA/07_Vesicles_Summary/Unified/Vesicles_unified_enrichment_plot.png",
         p_ves_enr, width = 10, height = 5, dpi = 300)
  
  # Lollipop top leading-edge genes
  ves_le_df <- as.data.frame(res_df) %>%
    filter(SYMBOL %in% ves_le_syms, !is.na(log2FoldChange)) %>%
    distinct(SYMBOL, .keep_all = TRUE) %>%
    arrange(padj) %>%
    slice_head(n = 20) %>%
    mutate(Direction = ifelse(log2FoldChange > 0, "UP (High)", "DOWN (Low)"))
  
  if (nrow(ves_le_df) > 0) {
    p_ves_lolly <- ggplot(
      ves_le_df,
      aes(x = log2FoldChange,
          y = reorder(SYMBOL, log2FoldChange),
          color = Direction)
    ) +
      geom_segment(aes(x = 0, xend = log2FoldChange,
                       y = reorder(SYMBOL, log2FoldChange),
                       yend = reorder(SYMBOL, log2FoldChange)),
                   linewidth = 1.2, alpha = 0.8) +
      geom_point(aes(size = -log10(pmax(padj, 1e-30, na.rm = TRUE))),
                 alpha = 0.92) +
      geom_vline(xintercept = 0, linetype = "solid",
                 color = "grey30", linewidth = 0.5) +
      geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed",
                 color = "grey60", linewidth = 0.4) +
      scale_color_manual(values = c("UP (High)" = "#1F6B9E",
                                    "DOWN (Low)" = "#EC817D")) +
      scale_size_continuous(range = c(3, 10), name = "-log10(padj)") +
      labs(
        title    = "Vesicle secretion unified signature — Top leading-edge DEGs",
        subtitle = paste0("NES = ", round(res_ves_unified$NES, 3),
                          "   padj = ", signif(res_ves_unified$padj, 3)),
        x = "log2FC (High / Low)", y = NULL, color = "Direction"
      ) +
      theme_bw(base_size = 17) +
      theme(axis.text.y        = element_text(size = 18, face = "italic"),
            axis.text.x        = element_text(size = 15),
            axis.title.x       = element_text(size = 16, face = "bold"),
            legend.text        = element_text(size = 15),
            legend.title       = element_text(size = 15, face = "bold"),
            plot.title         = element_text(face = "bold", size = 19),
            plot.subtitle      = element_text(size = 14),
            panel.grid.major.y = element_blank(),
            panel.grid.minor   = element_blank())
    
    h_ves <- max(7, nrow(ves_le_df) * 0.58 + 3)
    ggsave("07_GSEA/07_Vesicles_Summary/Unified/Vesicles_unified_lollipop.png",
           p_ves_lolly, width = 12, height = h_ves, dpi = 300)
    message("✓ Figuras vesículas unificado guardadas")
  }
}




# ============================================================
# 14) TABLA DETALLADA DE GENES DE VESÍCULAS EN EL DATASET
# ============================================================
message("\n── Tabla de expresión — Genes de vesículas ─────────────")

all_vesicle_symbols <- unique(unlist(vesicle_genes))

# Mapeo ALIAS → ENSEMBL para encontrar estos genes en res_df
ens_ids_alias <- tryCatch(
  AnnotationDbi::mapIds(
    org.Mm.eg.db,
    keys      = toupper(all_vesicle_symbols),
    keytype   = "ALIAS",
    column    = "ENSEMBL",
    multiVals = "first"
  ),
  error = function(e) setNames(rep(NA_character_, length(all_vesicle_symbols)),
                               all_vesicle_symbols)
)
ens_map <- tibble::enframe(ens_ids_alias, name = "SYMBOL_input", value = "ENSEMBL") %>%
  filter(!is.na(ENSEMBL))

vesicle_hits <- res_df %>%
  filter(
    (toupper(SYMBOL) %in% toupper(all_vesicle_symbols)) |
      (ensembl_clean %in% ens_map$ENSEMBL)
  ) %>%
  mutate(
    vesicle_category = case_when(
      toupper(SYMBOL) %in% toupper(vesicle_genes$ESCRT)               ~ "ESCRT",
      toupper(SYMBOL) %in% toupper(vesicle_genes$Membrane_organizers) ~ "Membrane_organizers",
      toupper(SYMBOL) %in% toupper(vesicle_genes$Exosomes)            ~ "Exosomes",
      toupper(SYMBOL) %in% toupper(vesicle_genes$Microvesicles)       ~ "Microvesicles",
      TRUE ~ "Other"
    ),
    DEG_status = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange >  0.5 ~ "UP",
      !is.na(padj) & padj < 0.05 & log2FoldChange < -0.5 ~ "DOWN",
      !is.na(padj) & padj < 0.05                          ~ "DE_low_FC",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(vesicle_category, padj)

write.csv(
  vesicle_hits,
  "07_GSEA/07_Vesicles_Summary/Vesicle_genes_DESeq2_stats.csv",
  row.names = FALSE
)

vesicle_summary <- vesicle_hits %>%
  group_by(vesicle_category, DEG_status) %>%
  summarise(
    n_genes     = n(),
    genes       = paste(na.omit(SYMBOL), collapse = ", "),
    mean_log2FC = round(mean(log2FoldChange, na.rm = TRUE), 3),
    .groups     = "drop"
  )
write.csv(
  vesicle_summary,
  "07_GSEA/07_Vesicles_Summary/Vesicle_genes_summary.csv",
  row.names = FALSE
)

if (nrow(vesicle_hits) > 0) {
  p_ves_expr <- ggplot(
    vesicle_hits %>% filter(!is.na(log2FoldChange)),
    aes(
      x     = log2FoldChange,
      y     = reorder(ifelse(is.na(SYMBOL), ensembl_clean, SYMBOL), log2FoldChange),
      color = DEG_status,
      size  = -log10(pmax(pvalue, 1e-50, na.rm = TRUE))
    )
  ) +
    geom_point(alpha = 0.85) +
    geom_vline(xintercept = -0.5, linetype = "dashed", color = "grey60") +
    geom_vline(xintercept =  0,   linetype = "solid",  color = "grey30") +
    geom_vline(xintercept =  0.5, linetype = "dashed", color = "grey60") +
    facet_wrap(~ vesicle_category, scales = "free_y", ncol = 2) +
    scale_color_manual(values = c(
      "UP"        = "#1F6B9E",
      "DOWN"      = "#EC817D",
      "DE_low_FC" = "#E67E22",
      "NS"        = "grey70"
    )) +
    scale_size_continuous(range = c(3, 9), name = "-log10(p)") +
    labs(
      title = "Vesicle Secretion Genes: High vs Low",
      x     = "log2 Fold Change", y = NULL, color = "DEG Status"
    ) +
    theme_bw(base_size = 13) +
    theme(
      strip.text  = element_text(face = "bold", size = 13),
      axis.text.y = element_text(size = 10, face = "italic"),
      axis.text.x = element_text(size = 11),
      axis.title  = element_text(size = 12),
      legend.text = element_text(size = 11),
      plot.title  = element_text(face = "bold", size = 14)
    )
  
  h_ves <- max(8, nrow(vesicle_hits) * 0.30 + 3)
  ggsave(
    "07_GSEA/07_Vesicles_Summary/Vesicle_genes_dotplot.png",
    p_ves_expr, width = 14, height = h_ves, dpi = 300, limitsize = FALSE
  )
}

message("✓ Tabla y plot de genes de vesículas guardados")


# ============================================================
# 15) RESUMEN GLOBAL — TODAS LAS CATEGORÍAS
# ============================================================
message("\n── Generando resumen global de GSEA ─────────────────────")

if (length(all_gsea_results) > 0) {
  
  gsea_global <- bind_rows(all_gsea_results) %>%
    filter(!is.na(padj)) %>%
    dplyr::select(category, pathway, NES, pval, padj, size,
                  Direction, leadingEdge_SYMBOL) %>%
    arrange(category, padj)
  
  write.csv(
    gsea_global,
    "07_GSEA/00_Summary/GSEA_AllCategories_combined.csv",
    row.names = FALSE
  )
  
  top5_per_cat <- gsea_global %>%
    filter(padj < 0.25) %>%
    group_by(category) %>%
    slice_min(order_by = padj, n = 5, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(pathway_short = simplify_pathway(pathway, max_chars = 42))
  
  if (nrow(top5_per_cat) > 0) {
    
    p_summary_bubble <- ggplot(
      top5_per_cat,
      aes(x    = category,
          y    = reorder(pathway_short, NES),
          fill = NES,
          size = -log10(padj + 1e-10))
    ) +
      geom_point(shape = 21, color = "black", alpha = 0.9) +
      scale_fill_gradient2(
        low = "#EC817D", mid = "white", high = "#1F6B9E",
        midpoint = 0, name = "NES"
      ) +
      scale_size_continuous(name = "-log10(padj)", range = c(4, 14)) +
      labs(
        title    = "GSEA Summary — Top 5 terms per category",
        subtitle = "padj < 0.25",
        x = NULL, y = NULL
      ) +
      theme_bw(base_size = 14) +
      theme(
        axis.text.x        = element_text(angle = 30, hjust = 1,
                                          face = "bold", size = 13),
        axis.text.y        = element_text(size = 12),
        plot.title         = element_text(face = "bold", size = 15),
        plot.subtitle      = element_text(size = 12),
        legend.text        = element_text(size = 11),
        legend.title       = element_text(size = 12),
        panel.grid.major.x = element_blank()
      )
    
    h_sum <- max(8, nrow(top5_per_cat) * 0.40 + 3)
    ggsave(
      "07_GSEA/00_Summary/GSEA_AllCategories_summary_bubble.png",
      p_summary_bubble, width = 15, height = h_sum, dpi = 300
    )
    
    p_summary_bar <- ggplot(
      top5_per_cat,
      aes(x = NES, y = reorder(pathway_short, NES), fill = Direction)
    ) +
      geom_col(color = "black", linewidth = 0.3, width = 0.75) +
      geom_vline(xintercept = 0, linewidth = 0.5, color = "grey30") +
      facet_wrap(~ category, scales = "free_y", ncol = 2) +
      scale_fill_manual(values = c(
        "Enriched in High" = "#1F6B9E",
        "Enriched in Low"  = "#EC817D"
      )) +
      labs(
        title = "GSEA — Top 5 terms per category (NES)",
        x = "NES", y = NULL, fill = "Direction"
      ) +
      theme_bw(base_size = 13) +
      theme(
        strip.text      = element_text(face = "bold", size = 13),
        axis.text.y     = element_text(size = 11),
        axis.text.x     = element_text(size = 11),
        axis.title.x    = element_text(size = 12),
        plot.title      = element_text(face = "bold", size = 14),
        legend.text     = element_text(size = 11),
        legend.title    = element_text(size = 12),
        legend.position = "top"
      )
    
    ggsave(
      "07_GSEA/00_Summary/GSEA_AllCategories_faceted_barplot.png",
      p_summary_bar, width = 17, height = 13, dpi = 300
    )
  }
}

# Guardar tabla combinada de vesículas
if (length(vesicle_gsea_results) > 0 || !is.null(res_ves_all)) {
  ves_all_rows <- bind_rows(
    vesicle_gsea_results,
    if (!is.null(res_ves_all)) res_ves_all else NULL
  ) %>% distinct()
  write.csv(
    ves_all_rows,
    "07_GSEA/07_Vesicles_Summary/GSEA_Vesicles_combined.csv",
    row.names = FALSE
  )
}


# ============================================================
# 16) PREPARAR MATRICES PARA HEATMAPS
#   Construye vst_mat y factors desde los objetos DESeq2
#   disponibles en sesión. Ajusta los nombres de objetos si
#   los tuyos se llaman distinto.
# ============================================================
message("\n── Preparando matrices para heatmaps ─────────────────────")

# ── vst_mat: matriz VST (ENSEMBL × muestras) ──────────────
if (!exists("vst_mat")) {
  if (exists("vsd")) {
    # Caso más común: objeto DESeqTransform de vst(dds)
    suppressPackageStartupMessages(library(SummarizedExperiment))
    vst_mat <- assay(vsd)
    # rownames deben ser ENSEMBL sin versión
    rownames(vst_mat) <- sub("\\..*$", "", rownames(vst_mat))
    message("  vst_mat creado desde vsd (", nrow(vst_mat), " genes × ",
            ncol(vst_mat), " muestras)")
  } else if (exists("dds")) {
    # Fallback: calcular VST en el momento
    suppressPackageStartupMessages({
      library(DESeq2)
      library(SummarizedExperiment)
    })
    vsd_tmp <- vst(dds, blind = FALSE)
    vst_mat  <- assay(vsd_tmp)
    rownames(vst_mat) <- sub("\\..*$", "", rownames(vst_mat))
    message("  vst_mat calculado desde dds (", nrow(vst_mat), " genes × ",
            ncol(vst_mat), " muestras)")
  } else {
    message("  AVISO: no se encontró 'vsd' ni 'dds' en el entorno.")
    message("  Los heatmaps se saltarán. Para generarlos corre primero:")
    message("    vst_mat <- assay(vst(dds, blind=FALSE))")
    vst_mat <- NULL
  }
}

# ── factors: data.frame con columnas ID y Condition ────────
if (!exists("factors")) {
  if (exists("metadata")) {
    # Detectar columna de ID en metadata
    id_col_candidates   <- c("ID","id","sample","Sample","SampleID","sample_id",
                             "name","Name","sampleName","barcode")
    cond_col_candidates <- c("Condition","condition","group","Group",
                             "passage","Passage","treatment","Treatment",
                             "type","Type","status","Status")
    
    id_hits   <- intersect(id_col_candidates,   colnames(metadata))
    cond_hits <- intersect(cond_col_candidates, colnames(metadata))
    
    id_col   <- if (length(id_hits)   > 0) id_hits[1]   else NA_character_
    cond_col <- if (length(cond_hits) > 0) cond_hits[1] else NA_character_
    
    if (is.na(id_col) || is.na(cond_col)) {
      message("  Columnas disponibles en 'metadata': ",
              paste(colnames(metadata), collapse = ", "))
      message("  No se identificaron automáticamente ID y Condition.")
      message("  Crea manualmente:")
      message("    factors <- data.frame(ID        = metadata$<col_id>,")
      message("                          Condition = metadata$<col_condition>)")
      factors <- NULL
    } else {
      factors <- data.frame(
        ID        = as.character(metadata[[id_col]]),
        Condition = as.character(metadata[[cond_col]]),
        stringsAsFactors = FALSE
      )
      message("  factors creado desde 'metadata':")
      message("    ID        <- columna '", id_col, "'")
      message("    Condition <- columna '", cond_col, "'")
      message("    Muestras: ", paste(factors$ID, collapse = ", "))
      message("    Grupos:   ", paste(unique(factors$Condition), collapse = ", "))
    }
    
  } else if (exists("sample_meta")) {
    # Caso: viene del script DESeq2 donde el objeto se llama sample_meta
    id_hits   <- intersect(c("sample","ID","id","Sample"),   colnames(sample_meta))
    cond_hits <- intersect(c("condition","Condition","group"), colnames(sample_meta))
    id_col_sm   <- if (length(id_hits)   > 0) id_hits[1]   else NA_character_
    cond_col_sm <- if (length(cond_hits) > 0) cond_hits[1] else NA_character_
    
    if (!is.na(id_col_sm) && !is.na(cond_col_sm)) {
      factors <- data.frame(
        ID        = as.character(sample_meta[[id_col_sm]]),
        Condition = as.character(sample_meta[[cond_col_sm]]),
        stringsAsFactors = FALSE
      )
      message("  factors creado desde 'sample_meta' (script DESeq2).")
      message("    Muestras: ", paste(factors$ID, collapse = ", "))
    } else {
      message("  Columnas en sample_meta: ", paste(colnames(sample_meta), collapse=", "))
      factors <- NULL
    }
    
  } else if (exists("dds")) {
    suppressPackageStartupMessages(library(DESeq2))
    cd        <- as.data.frame(colData(dds))
    cond_hits <- intersect(c("Condition","condition","group","Group",
                             "passage","Passage","treatment","Treatment"),
                           colnames(cd))
    cond_col  <- if (length(cond_hits) > 0) cond_hits[1] else NA_character_
    
    if (!is.na(cond_col)) {
      factors <- data.frame(
        ID        = rownames(cd),
        Condition = as.character(cd[[cond_col]]),
        stringsAsFactors = FALSE
      )
      message("  factors creado desde colData(dds), columna: ", cond_col)
    } else {
      message("  Columnas disponibles en colData(dds): ",
              paste(colnames(cd), collapse = ", "))
      message("  Crea manualmente: factors <- data.frame(ID=rownames(colData(dds)),")
      message("                      Condition=colData(dds)$<tu_columna>)")
      factors <- NULL
    }
    
  } else {
    message("  AVISO: no se encontró 'factors', 'metadata' ni 'dds' en el entorno.")
    message("  Crea: factors <- data.frame(ID=colnames(vst_mat), Condition=...)")
    factors <- NULL
  }
}

# Verificar alineamiento ID ↔ colnames(vst_mat)
if (!is.null(vst_mat) && !is.null(factors)) {
  
  # Verificar que la columna ID existe en factors
  if (!"ID" %in% colnames(factors)) {
    message("  ERROR: 'factors' no tiene columna 'ID'. Columnas disponibles: ",
            paste(colnames(factors), collapse = ", "))
    message("  Reconstruye factors con: factors <- data.frame(ID=..., Condition=...)")
    factors <- NULL
  } else {
    common_ids <- intersect(as.character(factors$ID), colnames(vst_mat))
    
    if (length(common_ids) == 0) {
      message("  ERROR: ningún ID de 'factors' coincide con colnames(vst_mat).")
      message("  IDs en factors:   ", paste(factors$ID, collapse = ", "))
      message("  Cols en vst_mat:  ", paste(colnames(vst_mat), collapse = ", "))
      factors <- NULL
      
    } else if (length(common_ids) < ncol(vst_mat)) {
      message("  AVISO: ", length(common_ids), " de ", ncol(vst_mat),
              " muestras tienen anotación en factors. Filtrando...")
      vst_mat <- vst_mat[, common_ids, drop = FALSE]
      factors  <- factors[factors$ID %in% common_ids, ]
      factors  <- factors[match(colnames(vst_mat), factors$ID), ]
      message("  factors y vst_mat alineados: ", nrow(factors), " muestras")
      
    } else {
      factors <- factors[match(colnames(vst_mat), factors$ID), ]
      message("  factors y vst_mat alineados: ", nrow(factors), " muestras")
      message("  Condiciones: ", paste(paste0(factors$ID, "=", factors$Condition),
                                       collapse = ", "))
    }
  }
}

heatmaps_available <- !is.null(vst_mat) && !is.null(factors)


# ============================================================
# ============================================================
# 17) ANÁLISIS DE GENES SECRETADOS (CSV completo — 3 tiers)
#
#   LÓGICA:
#   El CSV tiene 3 tiers de evidencia de secreción:
#     Strong candidate  → evidencia directa de secreción
#     Possible          → secretado no confirmado
#     Mostly membrane   → principalmente en membrana
#
#   Pregunta: ¿cuáles de estos candidatos detectados en
#   sangre/plasma son DEGs en LLC1 High passage?
#   Si son UP en High → LLC1 los está liberando más.
#
#   CIFS (sección 18) = lista INDEPENDIENTE con enfoque
#   INMUNOLÓGICO, no los mismos genes vistos de otro ángulo.
# ============================================================
message("\n── Análisis genes secretados ─────────────────────────────")

dir.create("07_GSEA/08_Secreted_genes", recursive = TRUE, showWarnings = FALSE)

# ── Cargar CSV en múltiples rutas posibles ─────────────────
wdir <- tryCatch(getwd(), error = function(e) "")

secreted_paths <- c(
  "DEGs_mouse_secreted_candidates.csv",
  "DEGs_mouse_secreted_candidates (1).csv",
  "DEGs_mouse_secreted_candidates__1_.csv",
  file.path(wdir, "DEGs_mouse_secreted_candidates.csv"),
  file.path(wdir, "DEGs_mouse_secreted_candidates (1).csv"),
  file.path(wdir, "DEGs_mouse_secreted_candidates__1_.csv"),
  file.path(dirname(wdir), "DEGs_mouse_secreted_candidates.csv"),
  file.path(wdir, "data", "DEGs_mouse_secreted_candidates.csv"),
  file.path(wdir, "input", "DEGs_mouse_secreted_candidates.csv")
)

secreted_df <- NULL
for (sp in secreted_paths) {
  if (file.exists(sp)) {
    secreted_df <- tryCatch(
      read.csv(sp, sep = ";", check.names = FALSE, stringsAsFactors = FALSE),
      error = function(e) {
        tryCatch(
          read.csv(sp, sep = ",", check.names = FALSE, stringsAsFactors = FALSE),
          error = function(e2) NULL
        )
      }
    )
    if (!is.null(secreted_df) && nrow(secreted_df) > 0) {
      message("  Archivo cargado: ", sp)
      message("  Filas: ", nrow(secreted_df),
              "  |  Columnas: ", paste(colnames(secreted_df), collapse = ", "))
      break
    }
  }
}

if (is.null(secreted_df)) {
  message("  ATENCIÓN: no se encontró el CSV de secretados.")
  message("  Directorio actual: ", wdir)
  message("  Solución: copia el archivo en ese directorio con nombre:")
  message("    DEGs_mouse_secreted_candidates.csv")
  message("  O define la ruta ANTES de correr esta sección:")
  message("    secreted_df <- read.csv('ruta/completa/archivo.csv', sep=';')")
}

# ── Procesar secretados ────────────────────────────────────
sec_full <- NULL   # objeto global usado en sección 18

if (!is.null(secreted_df)) {
  
  colnames(secreted_df) <- trimws(colnames(secreted_df))
  
  # Detectar columnas con nombres flexibles
  sym_col  <- intersect(c("SYMBOL","symbol","gene_symbol","GeneName","Gene"),
                        colnames(secreted_df))[1]
  call_col <- intersect(c("secreted_call","secreted_tier","tier","call","Tier",
                          "secretion_evidence","evidence"),
                        colnames(secreted_df))[1]
  cat_col  <- intersect(c("secreted_category","category","Category",
                          "functional_category","function","Function"),
                        colnames(secreted_df))[1]
  
  if (is.na(sym_col)) {
    message("  ERROR: no se encontró columna de símbolo en el CSV.")
    message("  Columnas disponibles: ", paste(colnames(secreted_df), collapse = ", "))
  } else {
    
    # Renombrar a nombres internos estándar
    colnames(secreted_df)[colnames(secreted_df) == sym_col] <- "SYMBOL"
    if (!is.na(call_col) && call_col != "SYMBOL")
      colnames(secreted_df)[colnames(secreted_df) == call_col] <- "secreted_call"
    if (!is.na(cat_col) && cat_col != "SYMBOL" && cat_col != "secreted_call")
      colnames(secreted_df)[colnames(secreted_df) == cat_col] <- "secreted_category"
    
    # Inicializar columnas si no existen
    if (!"secreted_call"     %in% colnames(secreted_df))
      secreted_df$secreted_call <- "Unknown"
    if (!"secreted_category" %in% colnames(secreted_df))
      secreted_df$secreted_category <- "Unknown"
    
    # ── Cruzar con DESeq2 ─────────────────────────────────
    sec_full <- secreted_df %>%
      filter(!is.na(SYMBOL), trimws(SYMBOL) != "") %>%
      left_join(
        res_df %>% dplyr::select(SYMBOL, ensembl_clean,
                                 log2FoldChange, padj, pvalue, ENTREZID),
        by     = "SYMBOL",
        suffix = c("_sec", "_deseq")
      ) %>%
      mutate(
        log2FC_final = coalesce(log2FoldChange_deseq,
                                suppressWarnings(as.numeric(
                                  if ("log2FoldChange_sec" %in% names(.))
                                    log2FoldChange_sec else NA_real_))),
        padj_final   = coalesce(padj_deseq,
                                suppressWarnings(as.numeric(
                                  if ("padj_sec" %in% names(.))
                                    padj_sec else NA_real_))),
        DEG_status = case_when(
          !is.na(padj_final) & padj_final < 0.05 & log2FC_final >  0.5 ~ "UP (High)",
          !is.na(padj_final) & padj_final < 0.05 & log2FC_final < -0.5 ~ "DOWN (Low)",
          !is.na(padj_final) & padj_final < 0.05                        ~ "DE_low_FC",
          TRUE ~ "NS"
        ),
        secreted_tier_clean = case_when(
          grepl("strong",   secreted_call, ignore.case = TRUE) ~ "Strong candidate",
          grepl("possible", secreted_call, ignore.case = TRUE) ~ "Possible",
          grepl("membrane", secreted_call, ignore.case = TRUE) ~ "Mostly membrane",
          TRUE ~ "Other"
        ),
        secreted_cat_clean = case_when(
          grepl("ECM|collagen|laminin|fibronectin|proteoglycan|elastin",
                secreted_category, ignore.case = TRUE)         ~ "ECM / Matrix",
          grepl("cytokine|chemokine|growth factor|ligand|WNT|BMP|VEGF|EGF|TGF",
                secreted_category, ignore.case = TRUE)         ~ "Cytokine / GF",
          grepl("protease|MMP|ADAMTS|metalloprotein|TIMP",
                secreted_category, ignore.case = TRUE)         ~ "Secreted protease",
          grepl("complement|immune|IL|CXCL|CCL",
                secreted_category, ignore.case = TRUE)         ~ "Immune factor",
          grepl("guidance|semaphorin|netrin|slit|ephrin",
                secreted_category, ignore.case = TRUE)         ~ "Guidance cue",
          grepl("lipocalin|carrier|transport|binding protein",
                secreted_category, ignore.case = TRUE)         ~ "Carrier / Binding",
          TRUE ~ "Other secreted"
        )
      )
    
    write.csv(sec_full,
              "07_GSEA/08_Secreted_genes/Secreted_genes_DESeq2_integrated.csv",
              row.names = FALSE)
    
    sec_summary <- sec_full %>%
      group_by(secreted_tier_clean, DEG_status) %>%
      summarise(
        n      = n(),
        genes  = paste(SYMBOL, collapse = "; "),
        meanFC = round(mean(log2FC_final, na.rm = TRUE), 3),
        .groups = "drop"
      )
    write.csv(sec_summary,
              "07_GSEA/08_Secreted_genes/Secreted_genes_summary.csv",
              row.names = FALSE)
    
    message("  Total genes secretados      : ", nrow(sec_full))
    message("  Strong candidates           : ",
            sum(sec_full$secreted_tier_clean == "Strong candidate", na.rm = TRUE))
    message("  Strong + DEG significativos : ",
            sum(sec_full$secreted_tier_clean == "Strong candidate" &
                  sec_full$DEG_status != "NS", na.rm = TRUE))
    
    # ── Plot A: Lollipop por categoría funcional ─────────────
    # Solo Strong + Possible, ordenado por log2FC dentro de cada categoría
    plot_sec_cat <- sec_full %>%
      filter(secreted_tier_clean %in% c("Strong candidate","Possible"),
             !is.na(log2FC_final)) %>%
      arrange(secreted_cat_clean, log2FC_final) %>%
      mutate(
        # Etiqueta de significancia
        sig_label = case_when(
          DEG_status == "UP (High)"  ~ "▲",
          DEG_status == "DOWN (Low)" ~ "▼",
          DEG_status == "DE_low_FC"  ~ "~",
          TRUE ~ ""
        ),
        SYMBOL_label = paste0(SYMBOL, " ", sig_label)
      )
    
    if (nrow(plot_sec_cat) > 0) {
      p_lolly_sec <- ggplot(
        plot_sec_cat,
        aes(x     = log2FC_final,
            y     = reorder(SYMBOL, log2FC_final),
            color = DEG_status)
      ) +
        # Línea desde 0
        geom_segment(
          aes(x = 0, xend = log2FC_final,
              y = reorder(SYMBOL, log2FC_final),
              yend = reorder(SYMBOL, log2FC_final)),
          linewidth = 0.8, alpha = 0.7
        ) +
        # Punto coloreado por DEG status, forma por tier
        geom_point(
          aes(shape = secreted_tier_clean,
              size  = -log10(pmax(padj_final, 1e-30, na.rm = TRUE))),
          alpha = 0.92
        ) +
        # Líneas de referencia
        geom_vline(xintercept = -0.5, linetype = "dashed",
                   color = "grey60", linewidth = 0.5) +
        geom_vline(xintercept =  0,   linetype = "solid",
                   color = "grey20", linewidth = 0.5) +
        geom_vline(xintercept =  0.5, linetype = "dashed",
                   color = "grey60", linewidth = 0.5) +
        # Facet por categoría funcional — filas libres
        facet_grid(secreted_cat_clean ~ ., scales = "free_y", space = "free_y") +
        scale_color_manual(
          values = c(
            "UP (High)"  = "#1F6B9E",
            "DOWN (Low)" = "#EC817D",
            "DE_low_FC"  = "#E67E22",
            "NS"         = "grey60"
          ),
          name = "DEG status"
        ) +
        scale_shape_manual(
          values = c("Strong candidate" = 16, "Possible" = 17),
          name   = "Evidence tier"
        ) +
        scale_size_continuous(
          range = c(3, 10),
          name  = "-log10(padj)",
          breaks = c(2, 5, 10, 20),
          labels = c("2", "5", "10", "20")
        ) +
        # Etiqueta directa del log2FC en genes significativos
        geom_text(
          data = filter(plot_sec_cat, DEG_status != "NS"),
          aes(label = sprintf("%.2f", log2FC_final),
              x     = log2FC_final + ifelse(log2FC_final > 0, 0.08, -0.08)),
          size     = 3.5,
          hjust    = ifelse(filter(plot_sec_cat, DEG_status != "NS")$log2FC_final > 0, 0, 1),
          fontface = "italic",
          color    = "grey25"
        ) +
        labs(
          title    = "Secreted gene candidates — LLC1 High vs Low passage",
          subtitle = paste0(
            "Strong candidate (●): n=",
            sum(plot_sec_cat$secreted_tier_clean == "Strong candidate"),
            "  |  Possible (▲): n=",
            sum(plot_sec_cat$secreted_tier_clean == "Possible"),
            "  |  Point size = significance"
          ),
          x = "log2 Fold Change (High / Low)",
          y = NULL
        ) +
        theme_bw(base_size = 14) +
        theme(
          strip.text       = element_text(face = "bold", size = 13),
          strip.background = element_rect(fill = "#EEF2F7", color = "grey70"),
          axis.text.y      = element_text(size = 12, face = "italic"),
          axis.text.x      = element_text(size = 12),
          axis.title.x     = element_text(size = 13, face = "bold"),
          legend.text      = element_text(size = 12),
          legend.title     = element_text(size = 12, face = "bold"),
          legend.position  = "right",
          plot.title       = element_text(face = "bold", size = 15),
          plot.subtitle    = element_text(size = 11, color = "grey40"),
          panel.grid.major.y = element_blank(),
          panel.grid.minor   = element_blank()
        )
      
      h_lolly <- max(12, nrow(plot_sec_cat) * 0.38 + 5)
      ggsave(
        "07_GSEA/08_Secreted_genes/Secreted_genes_lollipop_by_category.png",
        p_lolly_sec, width = 14, height = h_lolly, dpi = 300, limitsize = FALSE
      )
      message("  Lollipop secretados por categoría guardado")
    }
    
    # ── Plot B: Lollipop todos los tiers separados ────────────
    plot_sec_all <- sec_full %>%
      filter(!is.na(log2FC_final)) %>%
      arrange(secreted_tier_clean, log2FC_final)
    
    if (nrow(plot_sec_all) > 0) {
      p_lolly_tier <- ggplot(
        plot_sec_all,
        aes(x     = log2FC_final,
            y     = reorder(SYMBOL, log2FC_final),
            color = DEG_status)
      ) +
        geom_segment(
          aes(x = 0, xend = log2FC_final,
              y = reorder(SYMBOL, log2FC_final),
              yend = reorder(SYMBOL, log2FC_final)),
          linewidth = 0.7, alpha = 0.65
        ) +
        geom_point(
          aes(size = -log10(pmax(padj_final, 1e-30, na.rm = TRUE))),
          alpha = 0.90, shape = 16
        ) +
        geom_vline(xintercept = -0.5, linetype = "dashed",
                   color = "grey60", linewidth = 0.5) +
        geom_vline(xintercept =  0,   linetype = "solid",
                   color = "grey20", linewidth = 0.5) +
        geom_vline(xintercept =  0.5, linetype = "dashed",
                   color = "grey60", linewidth = 0.5) +
        facet_grid(secreted_tier_clean ~ ., scales = "free_y", space = "free_y") +
        scale_color_manual(
          values = c(
            "UP (High)"  = "#1F6B9E",
            "DOWN (Low)" = "#EC817D",
            "DE_low_FC"  = "#E67E22",
            "NS"         = "grey60"
          ),
          name = "DEG status"
        ) +
        scale_size_continuous(range = c(3, 10), name = "-log10(padj)") +
        labs(
          title = "All secreted candidates — by evidence tier",
          subtitle = paste0("Total: ", nrow(plot_sec_all), " genes  |  ",
                            sum(plot_sec_all$DEG_status == "UP (High)"),
                            " UP in High  |  ",
                            sum(plot_sec_all$DEG_status == "DOWN (Low)"), " DOWN"),
          x = "log2FC (High / Low)", y = NULL
        ) +
        theme_bw(base_size = 14) +
        theme(
          strip.text       = element_text(face = "bold", size = 13),
          strip.background = element_rect(fill = "#EEF2F7", color = "grey70"),
          axis.text.y      = element_text(size = 12, face = "italic"),
          axis.text.x      = element_text(size = 12),
          axis.title.x     = element_text(size = 13, face = "bold"),
          legend.text      = element_text(size = 12),
          legend.title     = element_text(size = 12, face = "bold"),
          plot.title       = element_text(face = "bold", size = 15),
          plot.subtitle    = element_text(size = 11, color = "grey40"),
          panel.grid.major.y = element_blank(),
          panel.grid.minor   = element_blank()
        )
      
      h_tier <- max(14, nrow(plot_sec_all) * 0.33 + 5)
      ggsave(
        "07_GSEA/08_Secreted_genes/Secreted_genes_lollipop_all_tiers.png",
        p_lolly_tier, width = 14, height = h_tier, dpi = 300, limitsize = FALSE
      )
      message("  Lollipop todos los tiers guardado")
    }
    
    # ── Plot C: Volcano resaltando secretados ─────────────
    sec_syms_strong   <- sec_full %>%
      filter(secreted_tier_clean == "Strong candidate") %>% pull(SYMBOL)
    sec_syms_possible <- sec_full %>%
      filter(secreted_tier_clean == "Possible") %>% pull(SYMBOL)
    sec_syms_membrane <- sec_full %>%
      filter(secreted_tier_clean == "Mostly membrane") %>% pull(SYMBOL)
    
    vol_sec <- res_df %>%
      filter(!is.na(padj), !is.na(log2FoldChange)) %>%
      mutate(
        neglog10padj = pmin(-log10(padj), 50),
        sec_group = case_when(
          SYMBOL %in% sec_syms_strong   ~ "Strong secreted",
          SYMBOL %in% sec_syms_possible ~ "Possible secreted",
          SYMBOL %in% sec_syms_membrane ~ "Mostly membrane",
          TRUE ~ "Other"
        ),
        label = ifelse(SYMBOL %in% c(sec_syms_strong, sec_syms_possible),
                       SYMBOL, NA)
      ) %>%
      arrange(sec_group == "Other")
    
    p_vol_sec <- ggplot(
      vol_sec, aes(x = log2FoldChange, y = neglog10padj,
                   color = sec_group, size = sec_group)
    ) +
      geom_point(alpha = 0.65) +
      geom_vline(xintercept = -0.5, linetype = "dashed", color = "grey50",
                 linewidth = 0.4) +
      geom_vline(xintercept =  0.5, linetype = "dashed", color = "grey50",
                 linewidth = 0.4) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50",
                 linewidth = 0.4) +
      geom_text_repel(
        aes(label = label), size = 3.2, max.overlaps = 55,
        segment.size = 0.3, segment.color = "grey60",
        box.padding = 0.4, show.legend = FALSE
      ) +
      scale_color_manual(values = c(
        "Strong secreted"   = "#E74C3C",
        "Possible secreted" = "#F39C12",
        "Mostly membrane"   = "#8E44AD",
        "Other"             = "grey82"
      )) +
      scale_size_manual(values = c(
        "Strong secreted" = 3.0, "Possible secreted" = 2.5,
        "Mostly membrane" = 2.0, "Other" = 0.9
      )) +
      labs(
        title    = "Volcano — Secreted gene candidates",
        subtitle = paste0(
          "Strong (red): n=", length(sec_syms_strong),
          "  |  Possible (orange): n=", length(sec_syms_possible),
          "  |  Membrane (purple): n=", length(sec_syms_membrane)
        ),
        x = "log2FC (High / Low)", y = "-log10(padj)",
        color = NULL, size = NULL
      ) +
      theme_bw(base_size = 13) +
      theme(
        plot.title      = element_text(face = "bold", size = 14),
        plot.subtitle   = element_text(size = 10),
        axis.text       = element_text(size = 12),
        axis.title      = element_text(size = 13),
        legend.text     = element_text(size = 11),
        legend.position = "top"
      )
    
    ggsave(
      "07_GSEA/08_Secreted_genes/Volcano_secreted_all_tiers.png",
      p_vol_sec, width = 11, height = 8, dpi = 300
    )
    message("✓ Análisis genes secretados completado")
  }
}


# ============================================================
# 18) GENES CIFS — Cancer Immunomodulatory Factors Secreted
#
#   Los CIFS son una lista INDEPENDIENTE del CSV de secretados.
#   Su definición se basa en función INMUNOMODULADORA, no en
#   evidencia de secreción.
#
#   Algunos genes aparecen en ambas listas (Fn1, Thbs1, Lcn2)
#   → es esperado: LLC1 secreta factores que además modulan
#   la inmunidad. El dotplot marca cuáles están en ambas listas.
# ============================================================
message("\n── CIFS — Cancer Immunomodulatory Factors ─────────────────")

dir.create("07_GSEA/09_CIFS", recursive = TRUE, showWarnings = FALSE)

cifs_genes <- list(
  Cytokines_Ligands = c(
    "LIF","VEGFD","PTN","EREG","WNT11","WNT7B","DKK2","BMP8B",
    "IGFBP7","SEMA3B","NTN1","NTN4","CX3CL1","IL18BP","TGFBI"
  ),
  ECM_Immunomodulatory = c(
    "FN1","THBS1","THBS2","LUM","DCN","HSPG2",
    "LCN2","CLU","ADAMTS1","ADAMTS9","MMP14",
    "MASP1","C3","C1RL","C1S1"
  ),
  Redox_DAMPs = c(
    "PRDX1","PRDX2","PRDX3","PRDX6",
    "S100A1","S100A3","S100A10","LGALS1",
    "HSPA5","HSPA2","HSPA1L","HSPA12B","ENO3"
  ),
  Shed_Receptors = c(
    "IL6RA","IL6ST","IL1R1","IL10RB","IL17RD","OSMR",
    "TGFBR2","TGFBR3","PDGFRA","TNFRSF18","TNFRSF21",
    "EFNB2","SEMA6B","SEMA6C","SEMA4C"
  )
)

# ── GSEA por categoría CIFS ───────────────────────────────
cifs_gsea_results <- list()

for (cif_cat in names(cifs_genes)) {
  message("  GSEA CIFS: ", cif_cat)
  res_cif <- run_gsea_custom(
    ranked         = ranked_vector,
    custom_gs_list = setNames(list(cifs_genes[[cif_cat]]), cif_cat),
    set_name       = paste0("CIFS_", cif_cat),
    outdir         = "07_GSEA/09_CIFS",
    min_size       = 5,
    nperm          = 10000,
    padj_cutoff    = 0.25
  )
  if (!is.null(res_cif)) cifs_gsea_results[[cif_cat]] <- res_cif
}

res_cifs_all <- run_gsea_custom(
  ranked         = ranked_vector,
  custom_gs_list = cifs_genes,
  set_name       = "CIFS_All",
  outdir         = "07_GSEA/09_CIFS",
  min_size       = 5, nperm = 10000, padj_cutoff = 0.25
)

# ── Tabla de expresión ────────────────────────────────────
all_cifs_syms <- unique(unlist(cifs_genes))

cifs_hits <- res_df %>%
  filter(toupper(SYMBOL) %in% toupper(all_cifs_syms)) %>%
  mutate(
    cifs_category = case_when(
      toupper(SYMBOL) %in% toupper(cifs_genes$Cytokines_Ligands)    ~ "Cytokines/Ligands",
      toupper(SYMBOL) %in% toupper(cifs_genes$ECM_Immunomodulatory) ~ "ECM Immunomod.",
      toupper(SYMBOL) %in% toupper(cifs_genes$Redox_DAMPs)          ~ "Redox / DAMPs",
      toupper(SYMBOL) %in% toupper(cifs_genes$Shed_Receptors)       ~ "Shed Receptors",
      TRUE ~ "Other"
    ),
    in_secreted_csv = if (!is.null(sec_full)) SYMBOL %in% sec_full$SYMBOL else NA,
    DEG_status = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange >  0.5 ~ "UP (High)",
      !is.na(padj) & padj < 0.05 & log2FoldChange < -0.5 ~ "DOWN (Low)",
      !is.na(padj) & padj < 0.05                          ~ "DE_low_FC",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(cifs_category, padj)

write.csv(cifs_hits, "07_GSEA/09_CIFS/CIFS_genes_expression.csv", row.names = FALSE)

message("  CIFS en dataset: ", nrow(cifs_hits), " de ", length(all_cifs_syms))
if (!is.null(sec_full))
  message("  En ambas listas (CIFS + CSV secretados): ",
          sum(cifs_hits$in_secreted_csv, na.rm = TRUE))

if (nrow(cifs_hits) > 0) {
  p_cifs_dot <- ggplot(
    cifs_hits %>%
      filter(!is.na(log2FoldChange)) %>%
      mutate(overlap_shape = ifelse(
        isTRUE(in_secreted_csv), "También en CSV secretados", "Solo CIFS"
      )),
    aes(x     = log2FoldChange,
        y     = reorder(SYMBOL, log2FoldChange),
        color = DEG_status,
        shape = overlap_shape,
        size  = -log10(pmax(pvalue, 1e-50, na.rm = TRUE)))
  ) +
    geom_point(alpha = 0.87) +
    geom_vline(xintercept = -0.5, linetype = "dashed", color = "grey60") +
    geom_vline(xintercept =  0,   linetype = "solid",  color = "grey30",
               linewidth = 0.4) +
    geom_vline(xintercept =  0.5, linetype = "dashed", color = "grey60") +
    facet_grid(cifs_category ~ ., scales = "free_y", space = "free_y") +
    scale_color_manual(values = c(
      "UP (High)"  = "#1F6B9E","DOWN (Low)" = "#EC817D",
      "DE_low_FC"  = "#E67E22","NS"         = "grey70"
    )) +
    scale_shape_manual(
      values = c("También en CSV secretados" = 16, "Solo CIFS" = 17),
      name   = "Overlap con CSV"
    ) +
    scale_size_continuous(range = c(3, 9), name = "-log10(p)") +
    labs(
      title    = "CIFS — Cancer Immunomodulatory Factors Secreted",
      subtitle = "● = también en CSV secretados   ▲ = solo CIFS",
      x = "log2FC (High / Low)", y = NULL, color = "DEG status"
    ) +
    theme_bw(base_size = 13) +
    theme(
      strip.text       = element_text(face = "bold", size = 12),
      strip.background = element_rect(fill = "grey92"),
      axis.text.y      = element_text(size = 10, face = "italic"),
      axis.text.x      = element_text(size = 11),
      axis.title.x     = element_text(size = 12),
      legend.text      = element_text(size = 11),
      legend.title     = element_text(size = 11, face = "bold"),
      plot.title       = element_text(face = "bold", size = 14),
      plot.subtitle    = element_text(size = 10)
    )
  
  h_cifs <- max(10, nrow(cifs_hits) * 0.30 + 4)
  ggsave("07_GSEA/09_CIFS/CIFS_genes_dotplot.png",
         p_cifs_dot, width = 14, height = h_cifs, dpi = 300, limitsize = FALSE)
  message("✓ Análisis CIFS completado")
}
# ============================================================
# 18b) CIFS — FIRMA UNIFICADA: NES único + lollipop + heatmap
#
#   Combina las 4 categorías CIFS en un solo gene set y corre
#   GSEA → un NES, un lollipop, un heatmap.
#   Relevancia: tumor-muscle crosstalk en LLC1 High passage.
# ============================================================
message("\n── CIFS: firma unificada (NES + lollipop + heatmap) ────")

dir.create("07_GSEA/09_CIFS/Unified", recursive = TRUE, showWarnings = FALSE)

# ── GSEA unificado con todos los genes CIFS ───────────────
all_cifs_entrez <- resolve_to_mouse_entrez(unique(unlist(cifs_genes)))
all_cifs_entrez <- all_cifs_entrez[all_cifs_entrez %in% names(ranked_vector)]
message("  Genes CIFS en ranked list: ", length(all_cifs_entrez))

set.seed(42)
res_cifs_unified_raw <- tryCatch(
  fgsea::fgsea(
    pathways    = list(CIFS_Unified = all_cifs_entrez),
    stats       = ranked_vector,
    minSize     = 5,
    maxSize     = 5000,
    nPermSimple = 10000
  ),
  error = function(e) { message("  Error GSEA CIFS unificado: ", e$message); NULL }
)

if (!is.null(res_cifs_unified_raw) && nrow(res_cifs_unified_raw) > 0) {
  res_cifs_unified <- as.data.frame(res_cifs_unified_raw)
  res_cifs_unified$leadingEdge_SYMBOL <- safe_leading_edge_symbols(
    res_cifs_unified_raw$leadingEdge)
  res_cifs_unified$leadingEdge <- safe_leading_edge_ids(
    res_cifs_unified_raw$leadingEdge)
  
  nes_cifs  <- round(res_cifs_unified$NES, 3)
  padj_cifs <- signif(res_cifs_unified$padj, 3)
  message("  CIFS unificado → NES = ", nes_cifs, "  padj = ", padj_cifs)
  
  cifs_le_syms <- trimws(strsplit(res_cifs_unified$leadingEdge_SYMBOL, ";")[[1]])
  cifs_le_syms <- cifs_le_syms[cifs_le_syms != ""]
  message("  Leading-edge genes: ", length(cifs_le_syms))
  
  write.csv(res_cifs_unified,
            "07_GSEA/09_CIFS/Unified/GSEA_CIFS_unified_result.csv",
            row.names = FALSE)
  write.csv(data.frame(SYMBOL = cifs_le_syms),
            "07_GSEA/09_CIFS/Unified/CIFS_leading_edge_genes.csv",
            row.names = FALSE)
  
  # ── Enrichment plot ───────────────────────────────────────
  p_cifs_enr <- fgsea::plotEnrichment(
    list(CIFS_Unified = all_cifs_entrez)$CIFS_Unified,
    ranked_vector
  ) +
    labs(
      title    = "CIFS — Unified immunomodulatory signature",
      subtitle = paste0("NES = ", nes_cifs,
                        "   padj = ", padj_cifs,
                        "   Leading-edge: ", length(cifs_le_syms), " genes")
    ) +
    theme_bw(base_size = 14) +
    theme(plot.title    = element_text(face = "bold", size = 15),
          plot.subtitle = element_text(size = 12))
  
  ggsave("07_GSEA/09_CIFS/Unified/CIFS_unified_enrichment_plot.png",
         p_cifs_enr, width = 10, height = 5, dpi = 300)
  
  # ── Lollipop: top 20 leading-edge DEGs ordenados por padj ─
  cifs_le_df <- as.data.frame(res_df) %>%
    filter(SYMBOL %in% cifs_le_syms, !is.na(log2FoldChange)) %>%
    distinct(SYMBOL, .keep_all = TRUE) %>%
    arrange(padj) %>%
    slice_head(n = 20) %>%
    mutate(
      Direction     = ifelse(log2FoldChange > 0, "UP (High)", "DOWN (Low)"),
      cifs_category = case_when(
        toupper(SYMBOL) %in% toupper(cifs_genes$Cytokines_Ligands)    ~ "Cytokines / Ligands",
        toupper(SYMBOL) %in% toupper(cifs_genes$ECM_Immunomodulatory) ~ "ECM Immunomod.",
        toupper(SYMBOL) %in% toupper(cifs_genes$Redox_DAMPs)          ~ "Redox / DAMPs",
        toupper(SYMBOL) %in% toupper(cifs_genes$Shed_Receptors)       ~ "Shed Receptors",
        TRUE ~ "Other"
      )
    )
  
  if (nrow(cifs_le_df) > 0) {
    
    # Colores por categoría CIFS
    cat_colors_cifs <- c(
      "Cytokines / Ligands" = "#16A085",
      "ECM Immunomod."      = "#E67E22",
      "Redox / DAMPs"       = "#8E44AD",
      "Shed Receptors"      = "#2980B9",
      "Other"               = "grey60"
    )
    
    p_cifs_lolly <- ggplot(
      cifs_le_df %>% arrange(log2FoldChange),
      aes(x     = log2FoldChange,
          y     = reorder(SYMBOL, log2FoldChange),
          color = cifs_category)
    ) +
      geom_segment(
        aes(x = 0, xend = log2FoldChange,
            y = reorder(SYMBOL, log2FoldChange),
            yend = reorder(SYMBOL, log2FoldChange)),
        linewidth = 1.3, alpha = 0.75
      ) +
      geom_point(
        aes(size  = -log10(pmax(padj, 1e-30, na.rm = TRUE)),
            shape = Direction),
        alpha = 0.92
      ) +
      geom_vline(xintercept =  0,   linetype = "solid",
                 color = "grey25", linewidth = 0.6) +
      geom_vline(xintercept = -0.5, linetype = "dashed",
                 color = "grey60", linewidth = 0.4) +
      geom_vline(xintercept =  0.5, linetype = "dashed",
                 color = "grey60", linewidth = 0.4) +
      scale_color_manual(values = cat_colors_cifs,
                         name   = "CIFS category") +
      scale_shape_manual(values = c("UP (High)"  = 17,
                                    "DOWN (Low)" = 16),
                         name   = "Direction") +
      scale_size_continuous(range = c(3, 11), name = "-log10(padj)") +
      labs(
        title    = "CIFS unified signature — Tumor-muscle crosstalk",
        subtitle = paste0("NES = ", nes_cifs, "   padj = ", padj_cifs,
                          "   ▲ UP in High   ● DOWN in Low"),
        x = "log2FC (High / Low)", y = NULL
      ) +
      theme_bw(base_size = 18) +
      theme(
        axis.text.y        = element_text(size = 20, face = "italic"),
        axis.text.x        = element_text(size = 16),
        axis.title.x       = element_text(size = 17, face = "bold"),
        legend.text        = element_text(size = 15),
        legend.title       = element_text(size = 15, face = "bold"),
        legend.position    = "right",
        plot.title         = element_text(face = "bold", size = 21),
        plot.subtitle      = element_text(size = 15, color = "grey35"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank()
      )
    
    h_cifs_l <- max(8, nrow(cifs_le_df) * 0.65 + 3)
    ggsave("07_GSEA/09_CIFS/Unified/CIFS_unified_lollipop.png",
           p_cifs_lolly, width = 15, height = h_cifs_l, dpi = 300)
    message("✓ Lollipop CIFS unificado guardado")
  }
  
  # ── Heatmap: todos los CIFS significativos en dataset ─────
  if (heatmaps_available) {
    
    # Usar cifs_hits (ya tiene todos los CIFS con stats DESeq2)
    # Filtrar a los significativos
    cifs_sig <- cifs_hits %>%
      filter(!is.na(padj), padj < 0.05,
             abs(log2FoldChange) >= 0.5,
             ensembl_clean %in% rownames(vst_mat)) %>%
      arrange(cifs_category, padj) %>%
      distinct(SYMBOL, .keep_all = TRUE)
    
    message("  CIFS significativos para heatmap: ", nrow(cifs_sig))
    
    if (nrow(cifs_sig) >= 3) {
      samples_ok_c  <- intersect(as.character(factors$ID), colnames(vst_mat))
      fac_sub_c     <- factors[match(samples_ok_c, factors$ID), ]
      cond_colors_c <- c("High" = "#1F6B9E", "Low" = "#EC817D")
      ann_col_c     <- data.frame(Condition = fac_sub_c$Condition,
                                  row.names = samples_ok_c)
      
      mat_cifs <- vst_mat[cifs_sig$ensembl_clean, samples_ok_c, drop = FALSE]
      rownames(mat_cifs) <- cifs_sig$SYMBOL
      
      mat_z_cifs <- t(scale(t(mat_cifs)))
      mat_z_cifs[mat_z_cifs >  2] <-  2
      mat_z_cifs[mat_z_cifs < -2] <- -2
      mat_z_cifs <- mat_z_cifs[complete.cases(mat_z_cifs), , drop = FALSE]
      
      # Anotación de filas: categoría CIFS
      ann_row_cifs <- data.frame(
        Category = cifs_sig$cifs_category[
          match(rownames(mat_z_cifs), cifs_sig$SYMBOL)],
        row.names = rownames(mat_z_cifs)
      )
      
      cat_pal <- c(
        "Cytokines/Ligands" = "#16A085",
        "ECM Immunomod."    = "#E67E22",
        "Redox / DAMPs"     = "#8E44AD",
        "Shed Receptors"    = "#2980B9"
      )
      present_cats  <- unique(ann_row_cifs$Category)
      cat_pal_sub   <- cat_pal[names(cat_pal) %in% present_cats]
      
      fs_cifs <- max(11, min(18, 240 / nrow(mat_z_cifs)))
      h_cifs  <- max(6, nrow(mat_z_cifs) * 0.48 + 3.5)
      
      tryCatch(
        pheatmap(
          mat_z_cifs,
          annotation_row    = ann_row_cifs,
          annotation_col    = ann_col_c,
          annotation_colors = list(Category  = cat_pal_sub,
                                   Condition = cond_colors_c),
          cluster_rows      = nrow(mat_z_cifs) > 2,
          cluster_cols      = FALSE,
          show_rownames     = TRUE,
          show_colnames     = TRUE,
          fontsize_row      = fs_cifs,
          fontsize_col      = 14,
          fontsize          = 13,
          color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
          breaks            = seq(-2, 2, length.out = 101),
          border_color      = "grey85",
          main              = paste0(
            "CIFS — Tumor-muscle crosstalk signature\n(",
            nrow(mat_z_cifs), " significant genes, padj<0.05)"),
          filename          = "07_GSEA/09_CIFS/Unified/CIFS_unified_heatmap.png",
          width             = 10,
          height            = h_cifs
        ),
        error = function(e) message("  Error heatmap CIFS: ", e$message)
      )
      message("✓ Heatmap CIFS unificado guardado")
      
      # Tabla Excel
      if (!requireNamespace("openxlsx", quietly = TRUE))
        install.packages("openxlsx")
      suppressPackageStartupMessages(library(openxlsx))
      write.xlsx(
        cifs_sig %>%
          dplyr::select(SYMBOL, ensembl_clean, cifs_category,
                        log2FoldChange, padj, pvalue, DEG_status) %>%
          arrange(cifs_category, padj),
        "07_GSEA/09_CIFS/Unified/CIFS_unified_signature_table.xlsx",
        rowNames = FALSE
      )
      message("✓ Tabla Excel CIFS unificada guardada")
    }
  } else {
    message("  Heatmap CIFS pendiente (necesita vst_mat + factors).")
    message("  Cuando los tengas, define heatmaps_available=TRUE y re-corre.")
  }
}



# 18c) VOLCANO PLOT — DEGs CON LEADING-EDGE GSEA ETIQUETADOS
#   Volcano clásico de DEGs donde los leading-edge genes
#   de los top pathways de CADA categoría GSEA aparecen
#   coloreados por categoría y etiquetados con su símbolo.
# ============================================================
message("\n── Volcano plot GSEA leading-edge ────────────────────────")

dir.create("07_GSEA/10_Visualizations", recursive = TRUE, showWarnings = FALSE)

if ("SYMBOL" %in% colnames(res_df) && "padj" %in% colnames(res_df) &&
    length(all_gsea_results) > 0) {
  
  # ── 1. Extraer leading-edge genes de top 3 pathways por categoría ──
  n_top_paths <- 3   # cuántos top pathways usar por categoría
  padj_gsea   <- 0.25
  
  le_by_category <- lapply(names(all_gsea_results), function(cat_name) {
    res_cat <- all_gsea_results[[cat_name]]
    if (is.null(res_cat) || nrow(res_cat) == 0) return(NULL)
    
    # Convertir a data.frame plano para evitar columnas Rle tipo lista
    res_plain <- as.data.frame(res_cat)
    
    # Usar leadingEdge_SYMBOL (ya es character) en lugar de leadingEdge (Rle)
    top_pw <- res_plain %>%
      filter(padj < padj_gsea) %>%
      arrange(padj) %>%
      slice_head(n = n_top_paths)
    
    if (nrow(top_pw) == 0) return(NULL)
    
    syms <- top_pw %>%
      pull(leadingEdge_SYMBOL) %>%   # character, no Rle
      strsplit(";") %>%
      unlist() %>%
      trimws() %>%
      .[. != ""] %>%
      unique()
    
    if (length(syms) == 0) return(NULL)
    data.frame(SYMBOL = syms, gsea_category = cat_name,
               stringsAsFactors = FALSE)
  })
  
  le_df <- bind_rows(le_by_category)
  
  # Si un gen aparece en varias categorías, asignar a la primera
  le_df_unique <- le_df %>%
    group_by(SYMBOL) %>%
    slice_head(n = 1) %>%      # slice_head evita el problema de Rle
    ungroup()
  
  message("  Leading-edge genes únicos para etiquetar: ", nrow(le_df_unique))
  
  # ── 2. Construir data.frame del volcano ───────────────────
  volcano_df <- res_df %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    left_join(le_df_unique, by = "SYMBOL") %>%
    mutate(
      neglog10padj = pmin(-log10(padj), 50),
      # Estado DEG base (fondo)
      deg_status = case_when(
        padj < 0.05 & log2FoldChange >  0.5 ~ "Up in High",
        padj < 0.05 & log2FoldChange < -0.5 ~ "Up in Low",
        TRUE ~ "NS"
      ),
      # Color: categoría GSEA si es leading-edge, sino estado DEG
      color_group = case_when(
        !is.na(gsea_category) ~ gsea_category,
        deg_status == "NS"    ~ "NS",
        TRUE                  ~ "DEG (not LE)"
      ),
      # Etiqueta: solo leading-edge genes
      label = ifelse(!is.na(gsea_category), SYMBOL, NA),
      # Tamaño: mayor para leading-edge
      pt_size = ifelse(!is.na(gsea_category), 2.5, 1.0),
      # Alpha: mayor para leading-edge
      pt_alpha = ifelse(!is.na(gsea_category), 0.95, 0.45)
    )
  
  # ── 3. Paleta de colores por categoría GSEA ───────────────
  category_colors <- c(
    Calcium       = "#E67E22",   # naranja
    Mitochondria  = "#8E44AD",   # violeta
    ER_Processes  = "#16A085",   # verde azulado
    Adhesion      = "#EC817D",   # azul
    Proliferation = "#1F6B9E",   # rojo
    ECM           = "#27AE60",   # verde
    "DEG (not LE)"= "grey60",
    NS            = "grey88"
  )
  # Asegurarse de que todas las categorías presentes tienen color
  cats_present <- unique(volcano_df$color_group)
  missing_cols <- setdiff(cats_present,  names(category_colors))
  if (length(missing_cols) > 0) {
    extra_cols <- setNames(
      scales::hue_pal()(length(missing_cols)),
      missing_cols
    )
    category_colors <- c(category_colors, extra_cols)
  }
  
  # ── 4. Ordenar para que leading-edge genes se dibujen encima ─
  volcano_df <- volcano_df %>%
    arrange(is.na(gsea_category))  # FALSE (LE) al final → encima
  
  # ── 5. Plot ───────────────────────────────────────────────
  p_volcano_gsea <- ggplot(
    volcano_df,
    aes(x = log2FoldChange, y = neglog10padj)
  ) +
    # Capa 1: todos los genes (fondo gris / colored DEG)
    geom_point(
      data = filter(volcano_df, is.na(gsea_category)),
      aes(color = color_group),
      size = 1.0, alpha = 0.45
    ) +
    # Capa 2: leading-edge genes (encima, más grandes)
    geom_point(
      data = filter(volcano_df, !is.na(gsea_category)),
      aes(color = color_group),
      size = 2.8, alpha = 0.95, shape = 16
    ) +
    # Líneas de referencia
    geom_vline(xintercept = -0.5, linetype = "dashed", color = "grey50", linewidth = 0.4) +
    geom_vline(xintercept =  0.5, linetype = "dashed", color = "grey50", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50", linewidth = 0.4) +
    # Etiquetas solo para leading-edge
    geom_text_repel(
      data          = filter(volcano_df, !is.na(gsea_category)),
      aes(label = label, color = color_group),
      size          = 3.2,
      max.overlaps  = 60,
      segment.size  = 0.3,
      segment.color = "grey55",
      box.padding   = 0.4,
      force         = 3,
      show.legend   = FALSE
    ) +
    scale_color_manual(
      values = category_colors,
      breaks = names(all_gsea_results),
      name   = "GSEA category\n(leading-edge genes)"
    ) +
    guides(color = guide_legend(
      override.aes = list(size = 5, alpha = 1),
      ncol = 2
    )) +
    labs(
      title    = "Volcano — DEGs con leading-edge genes GSEA destacados",
      subtitle = paste0(
        "Coloreados: leading-edge de top ", n_top_paths,
        " pathways por categoría (padj<", padj_gsea, ")",
        "\nUP: ", sum(volcano_df$deg_status == "Up in High", na.rm = TRUE),
        "  |  DOWN: ", sum(volcano_df$deg_status == "Up in Low", na.rm = TRUE)
      ),
      x = "log2FoldChange (High / Low)",
      y = "-log10(adjusted p-value)"
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title      = element_text(face = "bold", size = 15),
      plot.subtitle   = element_text(size = 11, color = "grey35"),
      legend.position = "right",
      legend.text     = element_text(size = 11),
      legend.title    = element_text(size = 12, face = "bold"),
      axis.text       = element_text(size = 12),
      axis.title      = element_text(size = 13)
    )
  
  ggsave(
    "07_GSEA/10_Visualizations/Volcano_GSEA_leadingEdge_by_category.png",
    p_volcano_gsea, width = 13, height = 9, dpi = 300
  )
  message("✓ Volcano GSEA leading-edge guardado")
  
  # ── 6. También guardar tabla de leading-edge genes ────────
  le_volcano_table <- volcano_df %>%
    filter(!is.na(gsea_category)) %>%
    dplyr::select(SYMBOL, ensembl_clean, gsea_category,
                  log2FoldChange, padj, deg_status) %>%
    arrange(gsea_category, padj)
  write.csv(le_volcano_table,
            "07_GSEA/10_Visualizations/LeadingEdge_genes_volcano_table.csv",
            row.names = FALSE)
  message("  Tabla leading-edge guardada: ",
          nrow(le_volcano_table), " genes en ",
          length(unique(le_volcano_table$gsea_category)), " categorías")
  
} else {
  message("  GSEA results o res_df no disponibles para volcano GSEA.")
}


# ============================================================
# 19) HEATMAP DE TOP 10 LEADING-EDGE GENES POR PROCESO
#
#   Para cada categoría GSEA (Calcium, Mitochondria, ER, etc.)
#   extrae los top 10 leading-edge genes del pathway más
#   significativo y genera un heatmap con VST z-score.
#   ESTOS son la firma real del GSEA para cada proceso.
# ============================================================
message("\n── Heatmap top 10 leading-edge genes por proceso ────────")

make_top10_leadingedge_heatmaps <- function(gsea_results_list,
                                            vst_mat, factors, res_df,
                                            outdir,
                                            n_top_genes  = 10,
                                            n_top_paths  = 3,
                                            padj_cut     = 0.25) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  samples_ok  <- intersect(as.character(factors$ID), colnames(vst_mat))
  fac_sub     <- factors[match(samples_ok, factors$ID), ]
  cond_colors <- c("High" = "#1F6B9E", "Low" = "#EC817D")
  ann_col     <- data.frame(Condition = fac_sub$Condition, row.names = samples_ok)
  
  for (cat_name in names(gsea_results_list)) {
    res_cat <- gsea_results_list[[cat_name]]
    if (is.null(res_cat) || nrow(res_cat) == 0) next
    
    res_plain <- as.data.frame(res_cat)
    
    top_pw <- res_plain %>%
      filter(padj < padj_cut) %>%
      arrange(padj) %>%
      slice_head(n = n_top_paths)
    
    if (nrow(top_pw) == 0) {
      message("  [", cat_name, "] Sin pathways sig (padj<", padj_cut, "), skip.")
      next
    }
    
    # Extraer todos los leading-edge genes de los top pathways
    le_syms_all <- top_pw %>%
      pull(leadingEdge_SYMBOL) %>%
      strsplit(";") %>%
      unlist() %>%
      trimws() %>%
      .[. != ""] %>%
      unique()
    
    if (length(le_syms_all) == 0) next
    
    # Cruzar con res_df para obtener estadísticas DESeq2
    sym_map <- as.data.frame(res_df) %>%
      filter(SYMBOL %in% le_syms_all,
             !is.na(log2FoldChange), !is.na(padj),
             ensembl_clean %in% rownames(vst_mat)) %>%
      distinct(SYMBOL, .keep_all = TRUE) %>%
      arrange(padj)   # más significativos primero
    
    if (nrow(sym_map) < 2) {
      message("  [", cat_name, "] <2 genes en vst_mat, skip.")
      next
    }
    
    # Seleccionar top n_top_genes por significancia DESeq2
    top_genes <- sym_map %>%
      slice_head(n = n_top_genes)
    
    mat <- vst_mat[top_genes$ensembl_clean, samples_ok, drop = FALSE]
    rownames(mat) <- top_genes$SYMBOL
    
    mat_z <- t(scale(t(mat)))
    mat_z[mat_z >  2] <-  2
    mat_z[mat_z < -2] <- -2
    mat_z <- mat_z[complete.cases(mat_z), , drop = FALSE]
    
    if (nrow(mat_z) < 2) next
    
    # Fontsize dinámico
    fs_row <- max(13, min(22, 260 / nrow(mat_z)))
    h_plot <- max(4.0, nrow(mat_z) * 0.55 + 3.0)
    
    outfile <- file.path(outdir,
                         paste0("Heatmap_top10_LE_", cat_name, ".png"))
    
    tryCatch(
      pheatmap(
        mat_z,
        annotation_col    = ann_col,
        annotation_colors = list(Condition = cond_colors),
        cluster_rows      = nrow(mat_z) > 2,
        cluster_cols      = FALSE,
        show_rownames     = TRUE,
        show_colnames     = TRUE,
        fontsize_row      = fs_row,
        fontsize_col      = 14,
        fontsize          = 13,
        color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
        breaks            = seq(-2, 2, length.out = 101),
        border_color      = "grey85",
        main              = paste0(cat_name,
                                   " — Top ", nrow(mat_z),
                                   " leading-edge genes
(from top ",
                                   nrow(top_pw), " pathways, padj<",
                                   padj_cut, ")"),
        filename          = outfile,
        width             = 9,
        height            = h_plot
      ),
      error = function(e) message("  Error heatmap ", cat_name, ": ", e$message)
    )
    
    # Exportar tabla Excel
    if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
    suppressPackageStartupMessages(library(openxlsx))
    table_le <- top_genes %>%
      dplyr::select(SYMBOL, ensembl_clean, log2FoldChange, padj, pvalue) %>%
      mutate(Category  = cat_name,
             Direction = ifelse(log2FoldChange > 0, "UP (High)", "DOWN (Low)"),
             Source    = "GSEA leading-edge") %>%
      arrange(padj)
    write.xlsx(table_le,
               file.path(outdir, paste0("Table_top10_LE_", cat_name, ".xlsx")),
               rowNames = FALSE)
    
    message("  [", cat_name, "] Heatmap top ", nrow(mat_z),
            " leading-edge genes guardado")
  }
  message("✓ Heatmaps top 10 leading-edge completados en: ", outdir)
}

if (heatmaps_available && length(all_gsea_results) > 0) {
  make_top10_leadingedge_heatmaps(
    gsea_results_list = all_gsea_results,
    vst_mat   = vst_mat,
    factors   = factors,
    res_df    = res_df,
    outdir    = "07_GSEA/10_Visualizations/Heatmaps_top10_LeadingEdge",
    n_top_genes = 10,
    n_top_paths = 3,
    padj_cut    = 0.25
  )
} else if (!heatmaps_available) {
  message("  Heatmaps pendientes. Cuando tengas vst_mat y factors llama:")
  message("  make_top10_leadingedge_heatmaps(all_gsea_results, vst_mat, factors,")
  message("    res_df, outdir='07_GSEA/10_Visualizations/Heatmaps_top10_LeadingEdge')")
}

# ============================================================
# 20) HEATMAP DE LEADING-EDGE GENES (top pathways GSEA)
# ============================================================
message("\n── Heatmap leading-edge genes GSEA ──────────────────────")

make_leading_edge_heatmap <- function(gsea_results_list, vst_mat, factors,
                                      res_df, n_paths  = 3,
                                      padj_cut = 0.25, outdir) {
  
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  samples_ok <- intersect(factors$ID, colnames(vst_mat))
  fac_sub    <- factors[match(samples_ok, factors$ID), ]
  cond_vals  <- unique(fac_sub$Condition)
  cond_colors <- c("High" = "#1F6B9E", "Low" = "#EC817D")
  
  ann_col <- data.frame(
    Condition = fac_sub$Condition,
    row.names = samples_ok
  )
  
  for (cat_name in names(gsea_results_list)) {
    res_cat <- gsea_results_list[[cat_name]]
    if (is.null(res_cat) || nrow(res_cat) == 0) next
    
    # Convertir a data.frame plano — evita Rle de tipo lista
    res_plain <- as.data.frame(res_cat)
    
    top_pw <- res_plain %>%
      filter(padj < padj_cut) %>%
      arrange(padj) %>%
      slice_head(n = n_paths)
    
    if (nrow(top_pw) == 0) {
      message("  [", cat_name, "] Sin pathways significativos, skip.")
      next
    }
    
    # leadingEdge_SYMBOL es character; extraer genes únicos
    le_symbols <- top_pw %>%
      pull(leadingEdge_SYMBOL) %>%
      strsplit(";") %>%
      unlist() %>%
      trimws() %>%
      unique() %>%
      .[. != ""]
    
    if (length(le_symbols) == 0) next
    
    sym_map <- res_df %>%
      filter(SYMBOL %in% le_symbols,
             ensembl_clean %in% rownames(vst_mat)) %>%
      distinct(SYMBOL, .keep_all = TRUE)
    
    if (nrow(sym_map) < 3) {
      message("  [", cat_name, "] <3 leading-edge genes en vst_mat, skip.")
      next
    }
    
    mat_le <- vst_mat[sym_map$ensembl_clean, samples_ok, drop = FALSE]
    rownames(mat_le) <- sym_map$SYMBOL
    
    mat_z <- t(scale(t(mat_le)))
    mat_z[mat_z >  2] <-  2
    mat_z[mat_z < -2] <- -2
    mat_z <- mat_z[complete.cases(mat_z), , drop = FALSE]
    
    if (nrow(mat_z) < 3) next
    
    # Anotación de filas: pathway de origen del gen
    # Asignar cada gen al pathway con menor padj en que aparece
    gene_pw <- lapply(seq_len(nrow(top_pw)), function(i) {
      pw_syms <- strsplit(top_pw$leadingEdge_SYMBOL[i], ";")[[1]]
      pw_syms <- trimws(pw_syms)[trimws(pw_syms) != ""]
      data.frame(
        SYMBOL  = pw_syms,
        pathway = str_trunc(top_pw$pathway[i], 40),
        padj_pw = top_pw$padj[i],
        stringsAsFactors = FALSE
      )
    })
    gene_pw_df <- bind_rows(gene_pw) %>%
      filter(SYMBOL %in% rownames(mat_z)) %>%
      group_by(SYMBOL) %>%
      slice_min(padj_pw, n = 1, with_ties = FALSE) %>%
      ungroup()
    
    ann_row <- data.frame(
      Pathway   = gene_pw_df$pathway[match(rownames(mat_z), gene_pw_df$SYMBOL)],
      row.names = rownames(mat_z)
    )
    ann_row$Pathway[is.na(ann_row$Pathway)] <- "Other"
    
    n_pw    <- length(unique(ann_row$Pathway))
    pw_cols <- setNames(
      colorRampPalette(brewer.pal(min(n_pw, 8), "Set1"))(n_pw),
      unique(ann_row$Pathway)
    )
    
    outfile <- file.path(outdir,
                         paste0("Heatmap_leadingEdge_", cat_name, ".png"))
    
    tryCatch(
      pheatmap(
        mat_z,
        annotation_col    = ann_col,
        annotation_row    = ann_row,
        annotation_colors = list(Condition = cond_colors, Pathway = pw_cols),
        cluster_rows      = TRUE,
        cluster_cols      = FALSE,
        show_rownames     = TRUE,
        show_colnames     = TRUE,
        fontsize_row      = max(8, min(12, 280 / nrow(mat_z))),
        fontsize_col      = 11,
        fontsize          = 11,
        color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
        breaks            = seq(-2, 2, length.out = 101),
        main              = paste0(cat_name,
                                   " — Leading-edge genes\n(top ", nrow(top_pw),
                                   " pathways, padj<", padj_cut, ")"),
        filename          = outfile,
        width             = 10,
        height            = max(6, nrow(mat_z) * 0.29 + 4)
      ),
      error = function(e) message("  Error heatmap ", cat_name, ": ", e$message)
    )
    message("  [", cat_name, "] Heatmap leading-edge: ", nrow(mat_z),
            " genes, ", nrow(top_pw), " pathways")
  }
  message("✓ Heatmaps leading-edge completados")
}

if (heatmaps_available && length(all_gsea_results) > 0) {
  make_leading_edge_heatmap(
    gsea_results_list = all_gsea_results,
    vst_mat  = vst_mat,
    factors  = factors,
    res_df   = res_df,
    n_paths  = 3,
    padj_cut = 0.25,
    outdir   = "07_GSEA/10_Visualizations/LeadingEdge_Heatmaps"
  )
} else if (!heatmaps_available) {
  message("  Heatmaps leading-edge pendientes. Cuando tengas vst_mat y factors, llama:")
  message("  make_leading_edge_heatmap(all_gsea_results, vst_mat, factors, res_df,")
  message("    outdir='07_GSEA/10_Visualizations/LeadingEdge_Heatmaps')")
}




# ============================================================
# RESUMEN FINAL
# ============================================================
message("\n", strrep("=", 60))
message(" ANÁLISIS COMPLETO — LLC1 High vs Low")
message(strrep("=", 60))
message("07_GSEA/")
message("  00_Summary/           → Tabla global + bubble + barplot facetado")
message("  01_Calcium/           → GSEA calcio (", nrow(all_gsea_results$Calcium %||% data.frame()), " terms)")
message("  01_Calcium/Unified/   → NES único + lollipop firma calcio")
message("  02_Mitochondria/      → GSEA mitocondria")
message("  03_ER_processes/      → GSEA retículo endoplasmático")
message("  04_Adhesion/          → GSEA moléculas de adhesión")
message("  05_Proliferation/     → GSEA proliferación celular")
message("  06_ECM/               → GSEA matriz extracelular")
message("  07_Vesicles_*/        → GSEA custom: vesículas por categoría")
message("  07_Vesicles_Summary/Unified/ → NES único + lollipop firma vesículas")
message("  08_Secreted_genes/    → Overlap DEGs × candidatos secretados")
message("  09_CIFS/              → GSEA custom: CIFS inmunomoduladores")
message("  09_CIFS/Unified/      → NES único + lollipop + heatmap CIFS")
message("  10_Visualizations/")
message("    Volcano_GSEA_leadingEdge_by_category.png")
message("    LeadingEdge_genes_volcano_table.csv")
message("    Heatmaps_top10_LeadingEdge/  → top 10 LE genes por proceso")
message("    LeadingEdge_Heatmaps/        → heatmaps por categoría GSEA")
if (exists("heatmaps_available") && heatmaps_available) {
  message("    [✓ Heatmaps generados]")
} else {
  message("    [PENDIENTE: define factors desde colData(dds) y re-corre sec 19-20]")
}
message(strrep("=", 60), "\n")

# ============================================================
# ============================================================
# PARTE 3 — CELL STATE / METABOLIC / SECRETORY ANALYSIS
#           (senescencia, EMT, Warburg, OXPHOS, SASP,
#            mioquinas, scoring integrado por muestra)
# ============================================================
# ============================================================
# ── Verificar objetos necesarios ──────────────────────────
required_objs <- c("res_df","ranked_vector","gs_all")
missing_objs  <- required_objs[!sapply(required_objs, exists)]
if (length(missing_objs) > 0)
  stop("Faltan objetos en sesión: ", paste(missing_objs, collapse=", "),
       "\nCorre primero LLC1_GSEA_corregido.R")

message("✓ Objetos verificados. Iniciando análisis.")

# NOTA: simplify_pathway(), safe_leading_edge_symbols() y
# safe_leading_edge_ids() ya fueron definidas en la PARTE 2
# (con el fix biomaRt aplicado) — NO se redefinen aquí para
# no revertir silenciosamente ese fix.

# ============================================================
# 1) CREAR CARPETAS
# ============================================================
dirs_new <- c(
  "08_CellState/01_Senescence",
  "08_CellState/02_EMT",
  "08_CellState/03_Quiescence",
  "08_CellState/04_Proliferation_state",
  "08_CellState/00_Summary",
  "09_Metabolic/01_Glycolysis",
  "09_Metabolic/02_OXPHOS",
  "09_Metabolic/03_Lipid_metabolism",
  "09_Metabolic/04_mTOR",
  "09_Metabolic/05_Autophagy",
  "09_Metabolic/06_Glutamine",
  "09_Metabolic/00_Summary",
  "10_Secretory/01_SASP",
  "10_Secretory/02_Cytokines",
  "10_Secretory/03_Exocytosis",
  "10_Secretory/00_Summary",
  "10_Secretory/04_Myokines",
  "11_Integrated_Scoring"
)
for (d in dirs_new) dir.create(d, recursive = TRUE, showWarnings = FALSE)
message("✓ Carpetas creadas")


# ============================================================
# 2) KEYWORDS POR CATEGORÍA
# ============================================================
new_categories <- list(
  
  # ── CELL STATE ────────────────────────────────────────────
  Senescence = c(
    "SENESCEN", "SASP", "FRIDMAN_SENESCENCE",
    "REACTOME_CELLULAR_SENESCENCE",
    "CDKN1A", "CDKN2A", "P21", "P16", "P53",
    "HAYFLICK", "REPLICATIVE_SENESCENCE",
    "GOBP_CELLULAR_SENESCENCE",
    "STRESS_INDUCED_PREMATURE_SENESCENCE"
  ),
  
  EMT = c(
    "EPITHELIAL_MESENCHYMAL", "EMT",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    "MESENCHYMAL_TRANSITION", "CADHERIN_SWITCH",
    "GOBP_EPITHELIAL_TO_MESENCHYMAL",
    "REACTOME_SIGNALING_BY_TGF_BETA",
    "WNT_SIGNALING", "SNAI", "TWIST", "ZEB"
  ),
  
  Quiescence = c(
    "QUIESCEN", "CDKN1B", "P27", "G0_PHASE",
    "CELL_CYCLE_ARREST", "GOBP_G1_S_TRANSITION",
    "GOBP_REGULATION_OF_CELL_CYCLE_ARREST",
    "STEM_CELL_QUIESCENCE"
  ),
  
  Proliferation_state = c(
    "HALLMARK_E2F_TARGETS", "HALLMARK_MYC_TARGETS",
    "HALLMARK_G2M_CHECKPOINT",
    "DNA_REPLICATION", "S_PHASE", "MITOSIS",
    "GOBP_MITOTIC_CELL_CYCLE"
  ),
  
  # ── METABOLIC ─────────────────────────────────────────────
  Glycolysis_Warburg = c(
    "GLYCOLYSIS", "WARBURG", "HALLMARK_GLYCOLYSIS",
    "GLUCOSE_METABOLISM", "LACTATE",
    "HALLMARK_HYPOXIA", "HIF1", "PKM", "LDHA",
    "REACTOME_GLUCOSE_METABOLISM",
    "KEGG_GLYCOLYSIS_GLUCONEOGENESIS"
  ),
  
  Lipid_Metabolism = c(
    "HALLMARK_FATTY_ACID_METABOLISM",
    "FATTY_ACID", "LIPID_BIOSYNTHESIS",
    "CHOLESTEROL", "CERAMIDE", "SPHINGOLIPID",
    "REACTOME_METABOLISM_OF_LIPIDS",
    "KEGG_FATTY_ACID_METABOLISM",
    "FASN", "ACACA", "CPT1", "HMGCR",
    "BETA_OXIDATION", "LIPOGENESIS"
  ),
  
  mTOR_Signaling = c(
    "MTORC", "MTOR", "RAPAMYCIN",
    "HALLMARK_MTORC1_SIGNALING",
    "REACTOME_MTORC1_MEDIATED_SIGNALLING",
    "S6K", "4EBP", "EIF4", "RIBOSOME_BIOGENESIS",
    "AMINO_ACID_SENSING"
  ),
  
  Autophagy = c(
    "AUTOPHAGY", "MITOPHAGY",
    "GOBP_AUTOPHAGY", "GOBP_MITOPHAGY",
    "REACTOME_AUTOPHAGY",
    "LYSOSOME", "BECLIN", "ATG", "ULK1",
    "GOBP_MACROAUTOPHAGY"
  ),
  
  Glutamine_Metabolism = c(
    "GLUTAMINE", "GLUTAMATE", "GLUTAMINOLYSIS",
    "REACTOME_GLUTAMATE_NEUROTRANSMITTER",
    "KEGG_GLUTATHIONE_METABOLISM",
    "GLS", "GLUD", "TCA", "KREBS",
    "ANAPLEROSIS", "NITROGEN_METABOLISM"
  ),
  
  # ── SECRETORY ─────────────────────────────────────────────
  SASP = c(
    "SASP", "SENESCENCE_ASSOCIATED_SECRETORY",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "REACTOME_INTERLEUKIN",
    "GOBP_INFLAMMATORY_RESPONSE",
    "IL6", "IL8", "CXCL", "MMP3", "MMP9",
    "SERPINE", "IGFBP", "CCL2"
  ),
  
  Cytokine_Secretion = c(
    "CYTOKINE", "CHEMOKINE", "INTERLEUKIN",
    "GOBP_CYTOKINE_PRODUCTION",
    "GOBP_REGULATION_OF_CYTOKINE_PRODUCTION",
    "REACTOME_CYTOKINE_SIGNALING",
    "HALLMARK_IL2_STAT5_SIGNALING",
    "INTERFERON", "TNF", "TGFB"
  ),
  
  Exocytosis_Secretion = c(
    "EXOCYTOSIS", "GOBP_EXOCYTOSIS",
    "GOBP_REGULATED_EXOCYTOSIS",
    "SECRETION", "GOBP_SECRETION",
    "VESICLE_MEDIATED_TRANSPORT",
    "REACTOME_VESICLE_MEDIATED_TRANSPORT",
    "SNARE", "RAB", "SYNTAXIN"
  ),
  
  # ── MYOKINES ──────────────────────────────────────────────
  # Factores secretados por músculo — relevantes para
  # tumor-muscle crosstalk y caquexia
  Myokines = c(
    "MYOKINE", "MUSCLE_SECRETED",
    "GOBP_SKELETAL_MUSCLE_CONTRACTION",
    "REACTOME_MUSCLE_CONTRACTION",
    "IL6", "IL15", "FNDC5", "IRISIN",
    "MSTN", "MYOSTATIN", "IGF1",
    "BDNF", "FGF21", "METRNL",
    "GOBP_RESPONSE_TO_MUSCLE_ACTIVITY",
    "MUSCLE_ATROPHY", "CACHEXIA",
    "GOBP_STRIATED_MUSCLE_CELL_DIFFERENTIATION"
  )
)

# Mapping: category → output directory
category_dirs_new <- list(
  Senescence           = "08_CellState/01_Senescence",
  EMT                  = "08_CellState/02_EMT",
  Quiescence           = "08_CellState/03_Quiescence",
  Proliferation_state  = "08_CellState/04_Proliferation_state",
  Glycolysis_Warburg   = "09_Metabolic/01_Glycolysis",
  Lipid_Metabolism     = "09_Metabolic/03_Lipid_metabolism",
  mTOR_Signaling       = "09_Metabolic/04_mTOR",
  Autophagy            = "09_Metabolic/05_Autophagy",
  Glutamine_Metabolism = "09_Metabolic/06_Glutamine",
  SASP                 = "10_Secretory/01_SASP",
  Cytokine_Secretion   = "10_Secretory/02_Cytokines",
  Exocytosis_Secretion = "10_Secretory/03_Exocytosis",
  Myokines             = "10_Secretory/04_Myokines"
)


# ============================================================
# 3) FUNCIÓN GSEA + FIGURAS (reutilizable)
# ============================================================
run_gsea_category <- function(ranked, gs_list, keywords,
                              category_name, outdir,
                              min_size    = 10,
                              max_size    = 500,
                              nperm       = 10000,
                              padj_cutoff = 0.25,
                              n_show      = 20) {
  
  pattern   <- paste(keywords, collapse = "|")
  gs_names  <- names(gs_list)[grepl(pattern, names(gs_list),
                                    ignore.case = TRUE)]
  
  if (length(gs_names) == 0) {
    message("  [", category_name, "] Sin gene sets. Skip.")
    return(invisible(NULL))
  }
  message("  [", category_name, "] Gene sets: ", length(gs_names))
  
  set.seed(42)
  res_raw <- tryCatch(
    fgsea::fgsea(pathways    = gs_list[gs_names],
                 stats       = ranked,
                 minSize     = min_size,
                 maxSize     = max_size,
                 nPermSimple = nperm),
    error = function(e) { message("  Error: ", e$message); NULL }
  )
  if (is.null(res_raw) || nrow(res_raw) == 0) return(invisible(NULL))
  
  res_df_g <- as.data.frame(res_raw)
  res_df_g$leadingEdge_SYMBOL <- safe_leading_edge_symbols(res_raw$leadingEdge)
  res_df_g$leadingEdge        <- safe_leading_edge_ids(res_raw$leadingEdge)
  
  res_gsea <- res_df_g %>%
    filter(!is.na(padj)) %>%
    arrange(padj) %>%
    mutate(
      Direction     = ifelse(NES > 0, "Enriched in High", "Enriched in Low"),
      pathway_short = simplify_pathway(pathway, max_chars = 52),
      category      = category_name
    )
  
  write.csv(res_gsea,
            file.path(outdir, paste0("GSEA_", category_name, "_results.csv")),
            row.names = FALSE)
  
  res_sig <- res_gsea %>% filter(padj < padj_cutoff)
  message("  [", category_name, "] Significativos: ", nrow(res_sig))
  
  if (nrow(res_sig) == 0) return(res_gsea)
  
  # ── Lollipop ─────────────────────────────────────────────
  # as.data.frame() evita el error Rle de tipo lista de fgsea
  plot_df <- as.data.frame(res_sig) %>%
    arrange(NES) %>%
    slice_head(n = min(n_show %/% 2, nrow(.))) %>%
    bind_rows(
      as.data.frame(res_sig) %>%
        arrange(desc(NES)) %>%
        slice_head(n = min(n_show %/% 2, nrow(.)))
    ) %>%
    distinct(pathway, .keep_all = TRUE)
  
  p_lolly <- ggplot(
    plot_df,
    aes(x = NES, y = reorder(pathway_short, NES), color = Direction)
  ) +
    geom_segment(aes(x = 0, xend = NES,
                     y = reorder(pathway_short, NES),
                     yend = reorder(pathway_short, NES)),
                 linewidth = 1.3, alpha = 0.78) +
    geom_point(aes(size = -log10(padj + 1e-10)), alpha = 0.92) +
    geom_vline(xintercept = 0, linetype = "solid",
               color = "grey30", linewidth = 0.6) +
    scale_color_manual(values = c("Enriched in High" = HIGH_COLOR,
                                  "Enriched in Low"  = LOW_COLOR)) +
    scale_size_continuous(range = c(3, 11), name = "-log10(padj)") +
    labs(
      title    = paste(category_name, "— GSEA LLC1 High vs Low"),
      subtitle = paste0(nrow(res_sig), " pathways  |  padj < ", padj_cutoff),
      x = "Normalized Enrichment Score (NES)", y = NULL,
      color = "Direction"
    ) +
    theme_bw(base_size = 15) +
    theme(
      axis.text.y        = element_text(size = 14),
      axis.text.x        = element_text(size = 13),
      axis.title.x       = element_text(size = 14, face = "bold"),
      legend.text        = element_text(size = 13),
      legend.title       = element_text(size = 13, face = "bold"),
      plot.title         = element_text(face = "bold", size = 16),
      plot.subtitle      = element_text(size = 12),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank()
    )
  
  h_lolly <- max(5, nrow(plot_df) * 0.50 + 3)
  ggsave(file.path(outdir, paste0("GSEA_", category_name, "_lollipop.png")),
         p_lolly, width = 13, height = h_lolly, dpi = 300, limitsize = FALSE)
  
  # ── Enrichment plots top 5 ────────────────────────────────
  top5 <- res_sig %>% arrange(padj) %>% slice_head(n = 5) %>% pull(pathway)
  for (pw in top5) {
    tryCatch({
      nes_v  <- round(res_gsea$NES[res_gsea$pathway == pw], 3)
      padj_v <- signif(res_gsea$padj[res_gsea$pathway == pw], 3)
      p_enr  <- fgsea::plotEnrichment(gs_list[gs_names][[pw]], ranked) +
        labs(title    = str_trunc(pw, 70),
             subtitle = paste0("NES=", nes_v, "  padj=", padj_v)) +
        theme_bw(base_size = 13) +
        theme(plot.title    = element_text(face="bold", size=12),
              plot.subtitle = element_text(size=11))
      ggsave(file.path(outdir,
                       paste0("Enrichment_", make.names(str_trunc(pw,40)), ".png")),
             p_enr, width=8, height=4, dpi=250)
    }, error=function(e) NULL)
  }
  
  return(res_gsea)
}


# ============================================================
# 4) CORRER GSEA PARA TODAS LAS CATEGORÍAS NUEVAS
# ============================================================
message("\n", strrep("═", 60))
message(" GSEA — CELL STATE, METABOLIC & SECRETORY")
message(strrep("═", 60))

all_new_results <- list()

for (cat_name in names(new_categories)) {
  message("\n── ", cat_name, " ─────────────────────────────")
  res <- run_gsea_category(
    ranked        = ranked_vector,
    gs_list       = gs_all,
    keywords      = new_categories[[cat_name]],
    category_name = cat_name,
    outdir        = category_dirs_new[[cat_name]],
    min_size      = 10,
    max_size      = 500,
    nperm         = 10000,
    padj_cutoff   = 0.25,
    n_show        = 20
  )
  if (!is.null(res)) all_new_results[[cat_name]] <- res
}

message("\n✓ GSEA completado para ", length(all_new_results), " categorías")


# ============================================================
# 5) GENE SETS MANUALES — FIRMAS CLAVE POR ESTADO
#    Genes marcadores bien establecidos en la literatura
# ============================================================
message("\n── Firmas manuales de estado celular ────────────────────")

signature_genes <- list(
  
  # Senescencia: marcadores clásicos
  Senescence_markers = c(
    "Cdkn1a",  # p21 — inhibidor ciclo, senescencia
    "Cdkn2a",  # p16 — inhibidor CDK4/6
    "Trp53",   # p53
    "Rb1",     # retinoblastoma
    "Lmnb1",   # lamin B1 (↓ en senescencia)
    "H2ax",    # gamma-H2AX daño DNA
    "Hmga1",   # cromatina senescente
    "Mki67",   # proliferación (↓ si senescente)
    "Pcna",    # proliferación
    "Ccnd1",   # ciclina D1
    "Cdkn1b"   # p27
  ),
  
  # SASP: secretoma inflamatorio de senescencia
  SASP_markers = c(
    "Il6",     # IL-6
    "Cxcl1",   # GROα
    "Cxcl2",   # GROβ
    "Ccl2",    # MCP-1
    "Mmp3",    # estromelisina
    "Mmp9",    # gelatinasa B
    "Mmp13",   # colagenasa 3
    "Serpine1",# PAI-1
    "Igfbp3",  # IGFBP-3
    "Igfbp7",  # IGFBP-7
    "Vegfa",   # VEGF-A
    "Il1b",    # IL-1β
    "Tnf",     # TNF-α
    "Csf2"     # GM-CSF
  ),
  
  # Warburg / glucólisis
  Warburg_markers = c(
    "Hk2",    # hexokinasa 2
    "Pkm",    # piruvato kinasa M
    "Ldha",   # lactato DH
    "Slc2a1", # GLUT1
    "Slc2a3", # GLUT3
    "Pfkl",   # PFK-L
    "Pfkfb3", # PFKFB3 (regulador)
    "Eno1",   # enolasa
    "Pgk1",   # fosfoglicerato kinasa
    "Hif1a",  # HIF-1α
    "Pdhk1"   # PDK1 (bloquea Krebs)
  ),
  
  # OXPHOS (ya visto, para comparar)
  OXPHOS_markers = c(
    "Ndufs1", "Ndufs3", "Ndufa9",
    "Uqcrc1", "Uqcrc2", "Cox5a",
    "Atp5a1", "Atp5b",  "Sdha",
    "Cs",     "Acss1",  "Pdha1"
  ),
  
  # Lipogénesis / metabolismo lípidos
  Lipid_markers = c(
    "Fasn",   # síntesis ácidos grasos
    "Acaca",  # acetil-CoA carboxilasa
    "Scd1",   # estearoil-CoA desaturasa
    "Hmgcr",  # HMG-CoA reductasa (colesterol)
    "Cpt1a",  # carnitina transferasa (β-oxidación)
    "Acsl4",  # ACSL4
    "Hadha",  # β-oxidación
    "Ppara",  # PPARα
    "Srebf1", # SREBP-1
    "Acly"    # ATP citrato liasa
  ),
  
  # mTOR / traducción
  mTOR_markers = c(
    "Mtor",    # mTOR
    "Rptor",   # raptor (mTORC1)
    "Rictor",  # rictor (mTORC2)
    "Rps6kb1", # S6K1
    "Eif4ebp1",# 4EBP1
    "Ulk1",    # autofagia (↓ por mTOR)
    "Pik3ca",  # PI3K
    "Akt1",    # AKT
    "Pten"     # PTEN (supresor)
  ),
  
  # EMT
  EMT_markers = c(
    "Cdh1",   # E-cadherina (↓ en EMT)
    "Cdh2",   # N-cadherina (↑ en EMT)
    "Vim",    # vimentina
    "Fn1",    # fibronectina
    "Snai1",  # Snail
    "Snai2",  # Slug
    "Twist1", # Twist
    "Zeb1",   # ZEB1
    "Epcam",  # EpCAM (↓ en EMT)
    "Ocln",   # ocludina
    "Acta2"   # α-SMA
  )
)


# ============================================================
# 6) EXPRESIÓN DE FIRMAS MANUALES EN tus DATOS
# ============================================================
message("\n── Expresión de firmas manuales ─────────────────────────")

sig_expr <- lapply(names(signature_genes), function(sig_name) {
  genes <- signature_genes[[sig_name]]
  as.data.frame(res_df) %>%
    filter(SYMBOL %in% genes, !is.na(log2FoldChange)) %>%
    distinct(SYMBOL, .keep_all = TRUE) %>%
    mutate(
      Signature = sig_name,
      Direction = ifelse(log2FoldChange > 0, "UP (High)", "DOWN (Low)"),
      Sig_DE    = case_when(
        !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 0.5 ~ "DEG",
        !is.na(padj) & padj < 0.05                               ~ "DE_lowFC",
        TRUE ~ "NS"
      )
    )
})
names(sig_expr) <- names(signature_genes)

sig_summary <- bind_rows(sig_expr) %>%
  group_by(Signature, Direction, Sig_DE) %>%
  summarise(n = n(), genes = paste(SYMBOL, collapse=";"), .groups="drop")

write.csv(sig_summary, "08_CellState/00_Summary/Signature_genes_summary.csv",
          row.names = FALSE)


# ============================================================
# 7) LOLLIPOP POR FIRMA MANUAL
# ============================================================
message("\n── Lollipop plots por firma manual ──────────────────────")

sig_outdir_map <- list(
  Senescence_markers   = "08_CellState/01_Senescence",
  SASP_markers         = "10_Secretory/01_SASP",
  Warburg_markers      = "09_Metabolic/01_Glycolysis",
  OXPHOS_markers       = "09_Metabolic/02_OXPHOS",
  Lipid_markers        = "09_Metabolic/03_Lipid_metabolism",
  mTOR_markers         = "09_Metabolic/04_mTOR",
  EMT_markers          = "08_CellState/02_EMT"
)

for (sig_name in names(sig_expr)) {
  df_sig <- sig_expr[[sig_name]]
  if (nrow(df_sig) < 2) next
  
  outdir_sig <- sig_outdir_map[[sig_name]] %||% "08_CellState/00_Summary"
  
  p_sig <- ggplot(
    df_sig %>% arrange(log2FoldChange),
    aes(x     = log2FoldChange,
        y     = reorder(SYMBOL, log2FoldChange),
        color = Direction)
  ) +
    geom_segment(
      aes(x = 0, xend = log2FoldChange,
          y = reorder(SYMBOL, log2FoldChange),
          yend = reorder(SYMBOL, log2FoldChange)),
      linewidth = 1.4, alpha = 0.78
    ) +
    geom_point(
      aes(size  = -log10(pmax(padj, 1e-30, na.rm = TRUE)),
          alpha = Sig_DE),
      shape = 16
    ) +
    geom_vline(xintercept = 0,   linetype = "solid",
               color = "grey25", linewidth = 0.6) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed",
               color = "grey60", linewidth = 0.4) +
    scale_color_manual(
      values = c("UP (High)" = HIGH_COLOR, "DOWN (Low)" = LOW_COLOR),
      name   = "Direction"
    ) +
    scale_alpha_manual(
      values = c("DEG" = 0.95, "DE_lowFC" = 0.65, "NS" = 0.30),
      name   = "Significance"
    ) +
    scale_size_continuous(range = c(3, 11), name = "-log10(padj)") +
    labs(
      title    = paste(str_replace_all(sig_name, "_", " "),
                       "— LLC1 High vs Low"),
      subtitle = paste0(
        "DEGs sig: ",
        sum(df_sig$Sig_DE == "DEG"), " / ", nrow(df_sig),
        " genes  |  Opaque = padj<0.05 & |log2FC|≥0.5"
      ),
      x = "log2FC (High / Low)", y = NULL
    ) +
    theme_bw(base_size = 15) +
    theme(
      axis.text.y        = element_text(size = 16, face = "italic"),
      axis.text.x        = element_text(size = 13),
      axis.title.x       = element_text(size = 14, face = "bold"),
      legend.text        = element_text(size = 13),
      legend.title       = element_text(size = 13, face = "bold"),
      plot.title         = element_text(face = "bold", size = 17),
      plot.subtitle      = element_text(size = 12, color = "grey40"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank()
    )
  
  h_sig <- max(5, nrow(df_sig) * 0.55 + 3)
  ggsave(file.path(outdir_sig, paste0(sig_name, "_lollipop.png")),
         p_sig, width = 11, height = h_sig, dpi = 300, limitsize = FALSE)
  
  # Excel por firma
  write.xlsx(
    df_sig %>% dplyr::select(SYMBOL, ensembl_clean, Signature,
                             log2FoldChange, padj, pvalue,
                             Direction, Sig_DE) %>% arrange(padj),
    file.path(outdir_sig, paste0(sig_name, "_table.xlsx")),
    rowNames = FALSE
  )
  message("  ✓ ", sig_name, ": ", nrow(df_sig), " genes graficados")
}


# ============================================================
# 8) HEATMAPS — TOP 10 LEADING-EDGE POR CATEGORÍA NUEVA
# ============================================================
message("\n── Heatmaps top 10 leading-edge genes ───────────────────")

heatmaps_ok <- exists("vst_mat") && exists("factors") &&
  !is.null(vst_mat)  && !is.null(factors)

if (!heatmaps_ok) {
  message("  vst_mat/factors no disponibles.")
  message("  Define: factors <- data.frame(")
  message("    ID = rownames(as.data.frame(colData(dds))),")
  message("    Condition = as.character(colData(dds)$condition))")
} else {
  
  suppressPackageStartupMessages(library(SummarizedExperiment))
  samples_ok  <- intersect(as.character(factors$ID), colnames(vst_mat))
  fac_sub     <- factors[match(samples_ok, factors$ID), ]
  # Orden fijo Low -> High (no alfabético/aleatorio, no por clustering)
  ord_low_high <- order(factor(fac_sub$Condition, levels = c("Low", "High")))
  samples_ok   <- samples_ok[ord_low_high]
  fac_sub      <- fac_sub[ord_low_high, ]
  cond_colors <- c("High" = HIGH_COLOR, "Low" = LOW_COLOR)
  ann_col_h   <- data.frame(Condition = fac_sub$Condition,
                            row.names = samples_ok)
  
  make_le_heatmap <- function(res_gsea_cat, category_name, outdir,
                              n_top_genes = 10, n_top_paths = 3,
                              padj_cut = 0.25) {
    
    if (is.null(res_gsea_cat) || nrow(res_gsea_cat) == 0) return(invisible(NULL))
    
    top_pw <- as.data.frame(res_gsea_cat) %>%
      filter(padj < padj_cut) %>%
      arrange(padj) %>%
      slice_head(n = n_top_paths)
    
    if (nrow(top_pw) == 0) {
      message("  [", category_name, "] Sin pathways sig. Skip heatmap.")
      return(invisible(NULL))
    }
    
    le_syms <- top_pw %>%
      pull(leadingEdge_SYMBOL) %>%
      strsplit(";") %>% unlist() %>%
      trimws() %>% .[. != ""] %>% unique()
    
    sym_map <- as.data.frame(res_df) %>%
      filter(SYMBOL %in% le_syms,
             !is.na(log2FoldChange), !is.na(padj),
             ensembl_clean %in% rownames(vst_mat)) %>%
      distinct(SYMBOL, .keep_all = TRUE) %>%
      arrange(padj) %>%
      slice_head(n = n_top_genes)
    
    if (nrow(sym_map) < 2) return(invisible(NULL))
    
    mat   <- vst_mat[sym_map$ensembl_clean, samples_ok, drop = FALSE]
    rownames(mat) <- sym_map$SYMBOL
    mat_z <- t(scale(t(mat)))
    mat_z[mat_z >  2] <-  2
    mat_z[mat_z < -2] <- -2
    mat_z <- mat_z[complete.cases(mat_z), , drop = FALSE]
    if (nrow(mat_z) < 2) return(invisible(NULL))
    
    fs_r   <- max(13, min(22, 260 / nrow(mat_z)))
    h_plot <- max(4.0, nrow(mat_z) * 0.56 + 3.0)
    
    tryCatch(
      pheatmap(
        mat_z,
        annotation_col    = ann_col_h,
        annotation_colors = list(Condition = cond_colors),
        cluster_rows      = nrow(mat_z) > 2,
        cluster_cols      = FALSE,
        show_rownames     = TRUE,
        show_colnames     = TRUE,
        fontsize_row      = fs_r,
        fontsize_col      = 14,
        fontsize          = 13,
        color             = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
        breaks            = seq(-2, 2, length.out = 101),
        border_color      = "grey85",
        main              = paste0(category_name,
                                   " — Top ", nrow(mat_z),
                                   " leading-edge genes\n(padj<", padj_cut, ")"),
        filename          = file.path(outdir,
                                      paste0("Heatmap_top10_LE_", category_name, ".png")),
        width             = 9,
        height            = h_plot
      ),
      error = function(e) message("  Error heatmap ", category_name, ": ", e$message)
    )
    
    # Excel
    write.xlsx(
      sym_map %>% dplyr::select(SYMBOL, ensembl_clean,
                                log2FoldChange, padj, pvalue) %>%
        mutate(Category  = category_name,
               Direction = ifelse(log2FoldChange > 0, "UP (High)", "DOWN (Low)")),
      file.path(outdir, paste0("Table_top10_LE_", category_name, ".xlsx")),
      rowNames = FALSE
    )
    message("  [", category_name, "] Heatmap guardado: ", nrow(mat_z), " genes")
  }
  
  for (cat_name in names(all_new_results)) {
    make_le_heatmap(
      res_gsea_cat  = all_new_results[[cat_name]],
      category_name = cat_name,
      outdir        = category_dirs_new[[cat_name]],
      n_top_genes   = 10,
      n_top_paths   = 3,
      padj_cut      = 0.25
    )
  }
}


# ============================================================
# 9) FIGURA RESUMEN GLOBAL — BUBBLE PLOT MULTI-CATEGORÍA
# ============================================================
message("\n── Figura resumen global ────────────────────────────────")

if (length(all_new_results) > 0) {
  
  global_df <- bind_rows(all_new_results) %>%
    filter(padj < 0.25) %>%
    group_by(category) %>%
    slice_min(padj, n = 4, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(
      pathway_short = simplify_pathway(pathway, max_chars = 45),
      module = case_when(
        category %in% c("Senescence","EMT","Quiescence",
                        "Proliferation_state")  ~ "Cell State",
        category %in% c("Glycolysis_Warburg","Lipid_Metabolism",
                        "mTOR_Signaling","Autophagy",
                        "Glutamine_Metabolism") ~ "Metabolic",
        category %in% c("SASP","Cytokine_Secretion",
                        "Exocytosis_Secretion")  ~ "Secretory",
        TRUE ~ "Other"
      )
    )
  
  if (nrow(global_df) > 0) {
    
    module_colors <- c(
      "Cell State" = "#E67E22",
      "Metabolic"  = "#8E44AD",
      "Secretory"  = "#16A085"
    )
    
    p_global <- ggplot(
      global_df,
      aes(x    = NES,
          y    = reorder(pathway_short, NES),
          fill = NES,
          size = -log10(padj + 1e-10))
    ) +
      geom_point(shape = 21, color = "white", alpha = 0.90) +
      geom_vline(xintercept = 0, linetype = "solid",
                 color = "grey30", linewidth = 0.6) +
      facet_grid(module ~ ., scales = "free_y", space = "free_y",
                 switch = "y") +
      scale_fill_gradient2(
        low      = LOW_COLOR,
        mid      = "white",
        high     = HIGH_COLOR,
        midpoint = 0,
        name     = "NES"
      ) +
      scale_size_continuous(
        range = c(3, 12),
        name  = "-log10(padj)"
      ) +
      labs(
        title    = "GSEA Summary — Cell State, Metabolic & Secretory",
        subtitle = "LLC1 High vs Low passage  |  Top 4 terms per category  |  padj < 0.25",
        x        = "Normalized Enrichment Score (NES)",
        y        = NULL
      ) +
      theme_bw(base_size = 14) +
      theme(
        strip.placement    = "outside",
        strip.background   = element_rect(fill = "grey92", colour = "grey70",
                                          linewidth = 0.8),
        strip.text.y.left  = element_text(angle = 0, face = "bold", size = 13),
        axis.text.y        = element_text(size = 12),
        axis.text.x        = element_text(size = 12),
        axis.title.x       = element_text(size = 13, face = "bold"),
        plot.title         = element_text(face = "bold", size = 16),
        plot.subtitle      = element_text(size = 12, color = "grey40"),
        legend.text        = element_text(size = 11),
        legend.title       = element_text(size = 12, face = "bold"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank()
      )
    
    h_global <- max(12, nrow(global_df) * 0.45 + 4)
    ggsave("08_CellState/00_Summary/GSEA_CellState_Metabolic_Secretory_summary.png",
           p_global, width = 16, height = h_global, dpi = 300, limitsize = FALSE)
    message("✓ Figura resumen global guardada")
    
    # Excel global
    write.xlsx(
      global_df %>%
        dplyr::select(module, category, pathway, pathway_short,
                      NES, padj, size, Direction, leadingEdge_SYMBOL) %>%
        arrange(module, category, padj),
      "08_CellState/00_Summary/GSEA_all_new_categories_top4.xlsx",
      rowNames = FALSE
    )
  }
}


# ============================================================
# 10) SCORING POR MUESTRA — ¿qué estado tiene cada muestra?
# ============================================================
message("\n── Scoring por muestra ──────────────────────────────────")

if (heatmaps_ok) {
  
  # Para cada firma manual, calcular promedio de z-score VST
  score_list <- lapply(names(signature_genes), function(sig_name) {
    genes    <- signature_genes[[sig_name]]
    sym_hits <- as.data.frame(res_df) %>%
      filter(SYMBOL %in% genes,
             ensembl_clean %in% rownames(vst_mat)) %>%
      distinct(SYMBOL, .keep_all = TRUE)
    if (nrow(sym_hits) < 2) return(NULL)
    mat_s <- vst_mat[sym_hits$ensembl_clean, samples_ok, drop=FALSE]
    rownames(mat_s) <- sym_hits$SYMBOL
    mat_z_s <- t(scale(t(mat_s)))
    mat_z_s <- mat_z_s[complete.cases(mat_z_s), , drop=FALSE]
    if (nrow(mat_z_s) < 2) return(NULL)
    # Score = media del z-score de todos los genes de la firma
    colMeans(mat_z_s, na.rm = TRUE)
  })
  names(score_list) <- names(signature_genes)
  score_list <- Filter(Negate(is.null), score_list)
  
  if (length(score_list) > 0) {
    score_mat <- do.call(rbind, score_list)  # firmas × muestras
    
    ann_samples <- data.frame(
      Condition = fac_sub$Condition,
      row.names = samples_ok
    )
    
    tryCatch(
      pheatmap(
        score_mat[, samples_ok, drop=FALSE],
        annotation_col    = ann_samples,
        annotation_colors = list(Condition = cond_colors),
        cluster_rows      = TRUE,
        cluster_cols      = FALSE,
        show_rownames     = TRUE,
        show_colnames     = TRUE,
        fontsize_row      = 13,
        fontsize_col      = 13,
        fontsize          = 12,
        color             = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
        breaks            = seq(-1.5, 1.5, length.out=101),
        border_color      = "grey85",
        main              = "Signature scores per sample\n(mean z-score VST)",
        filename          = "11_Integrated_Scoring/Signature_scores_heatmap.png",
        width             = 10,
        height            = max(6, nrow(score_mat) * 0.55 + 3)
      ),
      error = function(e) message("  Error scoring heatmap: ", e$message)
    )
    
    # Guardar scores como Excel
    score_df <- as.data.frame(score_mat) %>%
      rownames_to_column("Signature")
    write.xlsx(score_df,
               "11_Integrated_Scoring/Signature_scores_per_sample.xlsx",
               rowNames = FALSE)
    message("✓ Scoring por muestra guardado")
  }
}



# ============================================================
# 11) ANÁLISIS DE MIOQUINAS
#
#   Las mioquinas son citoquinas/péptidos secretados por el
#   músculo esquelético. En el contexto LLC1 son relevantes
#   porque el tumor crece en un ambiente muscular y puede
#   responder a factores musculares, o el propio tumor puede
#   mimetizar señales musculares.
#
#   Este análisis:
#   A) Lista curada de genes que codifican mioquinas
#   B) Expresión en LLC1 High vs Low (DESeq2)
#   C) Overlap con la lista de secretados del CSV
#   D) Lollipop integrado
#   E) Heatmap de expresión VST
# ============================================================
message("\n── Análisis de Mioquinas ────────────────────────────────")

dir.create("10_Secretory/04_Myokines", recursive = TRUE, showWarnings = FALSE)

# ── Lista curada de mioquinas (basada en literatura) ──────
# Fuentes: Pedersen & Febbraio 2012, Whitham & Febbraio 2016,
#          Vechetti 2021, myokine databases
myokine_list <- data.frame(
  SYMBOL = c(
    # Clásicas / bien establecidas (13 genes)
    "Il6",      # IL-6 — la mioquina prototípica
    "Il15",     # IL-15 — masa muscular, NK cells
    "Il7",      # IL-7 — linfopoyesis
    "Il13",     # IL-13
    "Lif",      # LIF — diferenciación muscular
    "Igf1",     # IGF-1 — hipertrofia muscular
    "Fgf21",    # FGF-21 — metabolismo
    "Fndc5",    # FNDC5/Irisina — browning adiposo
    "Bdnf",     # BDNF — neuroprotección
    "Metrnl",   # Meteorin-like — inflamación/metabolismo
    "Cxcl1",    # GROα
    "Cxcl2",    # GROβ
    "Ccl2",     # MCP-1 — reclutamiento macrófagos
    # Angiogénicas / tróficas (6 genes)
    "Sdf1",     # CXCL12/SDF-1 — quimiotaxis
    "Vegfa",    # VEGF-A — angiogénesis
    "Hgf",      # HGF — regeneración muscular
    "Fstl1",    # Follistatin-like 1
    "Sparc",    # Osteonectina — anti-tumoral
    "Ostn",     # Osteocrina
    # Metabólicas (4 genes)
    "Apln",     # Apelina — función cardíaca/muscular
    "Fgf2",     # FGF-2 — proliferación
    "Angptl4",  # ANGPTL4 — metabolismo lípidos
    "Thbs1",    # Trombospondina-1
    # Caquexia / atrofia (8 genes)
    "Mstn",     # Miostatina — inhibidor masa muscular
    "Inhba",    # Activina A (via Mstn pathway)
    "Gdf15",    # GDF-15 — caquexia
    "Gdf11",    # GDF-11
    "Tgfb1",    # TGF-β1
    "Tnf",      # TNF-α
    "Il1b",     # IL-1β
    "Lcn2",     # Lipocalina-2 — inflamación
    # Anti-inflamatorias / protectoras (5 genes)
    "Il10",     # IL-10
    "Il1ra",    # IL-1Ra
    "Tgfb2",    # TGF-β2
    "Dkk3",     # DKK3 — Wnt
    "Clu"       # Clusterina
  ),
  Category = c(
    rep("Classic myokines",    13),
    rep("Angiogenic/trophic",   6),
    rep("Metabolic",            4),
    rep("Cachexia/atrophy",     8),
    rep("Anti-inflammatory",    5)
  ),
  stringsAsFactors = FALSE
) %>% distinct(SYMBOL, .keep_all = TRUE)

message("  Mioquinas en lista: ", nrow(myokine_list))

# ── B) Expresión en LLC1 ───────────────────────────────────
myokine_expr <- as.data.frame(res_df) %>%
  filter(SYMBOL %in% myokine_list$SYMBOL,
         !is.na(log2FoldChange)) %>%
  distinct(SYMBOL, .keep_all = TRUE) %>%
  left_join(myokine_list, by = "SYMBOL") %>%
  mutate(
    DEG_status = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange >  0.5 ~ "UP (High)",
      !is.na(padj) & padj < 0.05 & log2FoldChange < -0.5 ~ "DOWN (Low)",
      !is.na(padj) & padj < 0.05                          ~ "DE_low_FC",
      TRUE ~ "NS"
    ),
    Direction = ifelse(log2FoldChange > 0, "UP (High)", "DOWN (Low)"),
    Significance = case_when(
      !is.na(padj) & padj < 0.001 ~ "***",
      !is.na(padj) & padj < 0.01  ~ "**",
      !is.na(padj) & padj < 0.05  ~ "*",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(Category, log2FoldChange)

message("  Mioquinas encontradas en dataset: ", nrow(myokine_expr))
message("  UP in High: ", sum(myokine_expr$DEG_status == "UP (High)"))
message("  DOWN in Low: ", sum(myokine_expr$DEG_status == "DOWN (Low)"))

# ── C) Overlap con CSV de secretados ──────────────────────
if (exists("sec_full") && !is.null(sec_full)) {
  myokine_expr <- myokine_expr %>%
    mutate(
      in_secreted_csv  = SYMBOL %in% sec_full$SYMBOL,
      secreted_tier    = sec_full$secreted_tier_clean[
        match(SYMBOL, sec_full$SYMBOL)],
      secreted_tier    = ifelse(is.na(secreted_tier),
                                "Not in secreted CSV", secreted_tier)
    )
  n_overlap <- sum(myokine_expr$in_secreted_csv, na.rm = TRUE)
  message("  Overlap con CSV secretados: ", n_overlap, " genes")
} else {
  myokine_expr$in_secreted_csv <- NA
  myokine_expr$secreted_tier   <- "Unknown"
  message("  sec_full no disponible — cruce con secretados omitido")
}

# Guardar tabla
write.xlsx(
  myokine_expr %>%
    dplyr::select(SYMBOL, Category, log2FoldChange, padj, pvalue,
                  DEG_status, Significance, in_secreted_csv, secreted_tier),
  "10_Secretory/04_Myokines/Myokines_expression_table.xlsx",
  rowNames = FALSE
)

# ── D) Lollipop integrado ─────────────────────────────────
cat_colors_myo <- c(
  "Classic myokines"   = "#E74C3C",
  "Angiogenic/trophic" = "#2980B9",
  "Metabolic"          = "#8E44AD",
  "Cachexia/atrophy"   = "#E67E22",
  "Anti-inflammatory"  = "#27AE60"
)

alpha_vals <- c("***" = 1.0, "**" = 0.90, "*" = 0.75, "NS" = 0.30)

p_myo_lolly <- ggplot(
  myokine_expr %>% arrange(log2FoldChange),
  aes(x     = log2FoldChange,
      y     = reorder(SYMBOL, log2FoldChange),
      color = Category)
) +
  geom_segment(
    aes(x    = 0, xend = log2FoldChange,
        y    = reorder(SYMBOL, log2FoldChange),
        yend = reorder(SYMBOL, log2FoldChange),
        alpha = Significance),
    linewidth = 1.4
  ) +
  geom_point(
    aes(size  = -log10(pmax(padj, 1e-30, na.rm = TRUE)),
        alpha = Significance,
        shape = ifelse(!is.na(in_secreted_csv) &
                         in_secreted_csv, "In secreted CSV", "Myokine only")),
  ) +
  geom_vline(xintercept =  0,   linetype = "solid",
             color = "grey25", linewidth = 0.6) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed",
             color = "grey60", linewidth = 0.4) +
  scale_color_manual(values = cat_colors_myo, name = "Myokine category") +
  scale_alpha_manual(values = alpha_vals,
                     name   = "Significance") +
  scale_shape_manual(values = c("In secreted CSV" = 18,
                                "Myokine only"    = 16),
                     name   = "Overlap") +
  scale_size_continuous(range = c(3, 12), name = "-log10(padj)") +
  facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
  labs(
    title    = "Myokine-encoding genes — LLC1 High vs Low",
    subtitle = paste0(
      "UP in High: ", sum(myokine_expr$DEG_status == "UP (High)"),
      "  |  DOWN in Low: ", sum(myokine_expr$DEG_status == "DOWN (Low)"),
      "  |  ◆ = also in secreted CSV",
      if (exists("sec_full") && !is.null(sec_full))
        paste0("  (n=", sum(myokine_expr$in_secreted_csv, na.rm=TRUE), ")")
      else ""
    ),
    x = "log2FC (High / Low)", y = NULL
  ) +
  theme_bw(base_size = 15) +
  theme(
    strip.text         = element_text(face = "bold", size = 13),
    strip.background   = element_rect(fill = "#F0F0F0", colour = "grey70"),
    axis.text.y        = element_text(size = 15, face = "italic"),
    axis.text.x        = element_text(size = 13),
    axis.title.x       = element_text(size = 14, face = "bold"),
    legend.text        = element_text(size = 13),
    legend.title       = element_text(size = 13, face = "bold"),
    plot.title         = element_text(face = "bold", size = 17),
    plot.subtitle      = element_text(size = 12, color = "grey35"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank()
  )

h_myo <- max(10, nrow(myokine_expr) * 0.52 + 4)
ggsave("10_Secretory/04_Myokines/Myokines_lollipop.png",
       p_myo_lolly, width = 13, height = h_myo,
       dpi = 300, limitsize = FALSE)
message("✓ Lollipop mioquinas guardado")

# ── E) Heatmap de mioquinas significativas ────────────────
if (heatmaps_ok) {
  myo_sig <- myokine_expr %>%
    filter(!is.na(padj), padj < 0.05,
           abs(log2FoldChange) >= 0.5,
           ensembl_clean %in% rownames(vst_mat)) %>%
    arrange(Category, padj)
  
  message("  Mioquinas sig para heatmap: ", nrow(myo_sig))
  
  if (nrow(myo_sig) >= 3) {
    mat_myo   <- vst_mat[myo_sig$ensembl_clean, samples_ok, drop = FALSE]
    rownames(mat_myo) <- myo_sig$SYMBOL
    mat_z_myo <- t(scale(t(mat_myo)))
    mat_z_myo[mat_z_myo >  2] <-  2
    mat_z_myo[mat_z_myo < -2] <- -2
    mat_z_myo <- mat_z_myo[complete.cases(mat_z_myo), , drop = FALSE]
    
    ann_row_myo <- data.frame(
      Category = myo_sig$Category[match(rownames(mat_z_myo), myo_sig$SYMBOL)],
      row.names = rownames(mat_z_myo)
    )
    present_cats <- unique(ann_row_myo$Category)
    cat_pal_sub  <- cat_colors_myo[names(cat_colors_myo) %in% present_cats]
    
    fs_myo <- max(12, min(20, 260 / nrow(mat_z_myo)))
    h_myo_hm <- max(5, nrow(mat_z_myo) * 0.52 + 3.5)
    
    tryCatch(
      pheatmap(
        mat_z_myo,
        annotation_row    = ann_row_myo,
        annotation_col    = ann_col_h,
        annotation_colors = list(Category  = cat_pal_sub,
                                 Condition = cond_colors),
        cluster_rows      = nrow(mat_z_myo) > 2,
        cluster_cols      = TRUE,
        show_rownames     = TRUE,
        show_colnames     = TRUE,
        fontsize_row      = fs_myo,
        fontsize_col      = 14,
        fontsize          = 13,
        color             = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
        breaks            = seq(-2, 2, length.out = 101),
        border_color      = "grey85",
        main              = paste0("Myokines — LLC1 High vs Low\n(",
                                   nrow(mat_z_myo), " sig genes, padj<0.05)"),
        filename          = "10_Secretory/04_Myokines/Myokines_heatmap.png",
        width             = 10,
        height            = h_myo_hm
      ),
      error = function(e) message("  Error heatmap mioquinas: ", e$message)
    )
    message("✓ Heatmap mioquinas guardado")
  } else {
    message("  Pocas mioquinas sig — omitiendo heatmap")
  }
}

message("✓ Análisis mioquinas completado")
message("  Archivos en 10_Secretory/04_Myokines/:")
message("    Myokines_expression_table.xlsx")
message("    Myokines_lollipop.png")
message("    Myokines_heatmap.png  (si heatmaps_ok=TRUE)")


# ============================================================
# RESUMEN FINAL
# ============================================================
message("\n", strrep("=", 62))
message(" ANÁLISIS CELL STATE, METABOLIC & SECRETORY — COMPLETADO")
message(strrep("=", 62))
message("08_CellState/")
message("  00_Summary/  → bubble resumen global + tabla Excel")
message("  01_Senescence/ → GSEA + lollipop + heatmap + tabla")
message("  02_EMT/        → GSEA + lollipop + heatmap + tabla")
message("  03_Quiescence/ → GSEA + lollipop + heatmap + tabla")
message("  04_Proliferation_state/ → GSEA + lollipop + heatmap")
message("09_Metabolic/")
message("  01_Glycolysis/      → Warburg / HIF1 / glucólisis")
message("  02_OXPHOS/          → firmas manuales OXPHOS")
message("  03_Lipid_metabolism/→ GSEA + lollipop + tabla")
message("  04_mTOR/            → mTORC1 + traducción")
message("  05_Autophagy/       → autofagia / mitofagia")
message("  06_Glutamine/       → glutaminolisis / TCA")
message("10_Secretory/")
message("  01_SASP/            → secretoma senescente + tabla")
message("  02_Cytokines/       → citoquinas / quimioquinas")
message("  03_Exocytosis/      → secreción vesicular")
message("  04_Myokines/        → mioquinas + cruce con secretados CSV")
message("11_Integrated_Scoring/")
message("  Signature_scores_heatmap.png  → estado por muestra")
message("  Signature_scores_per_sample.xlsx")
message(strrep("=", 62), "\n")


# ============================================================
# ============================================================
# PARTE 4 — CIFS_COMBINED: PANEL TRIPLE-FUENTE (146 GENES)
#           Propio (58) + Freire 2020 (25) + Core-CCTF 2025 (71)
# ============================================================
# ============================================================

# ============================================================
# 19) CIFS_COMBINED — Panel triple-fuente (146 genes)
#
#   Fuente 1: CIFS propio (58 genes, 4 categorías, Sección 18)
#   Fuente 2: Freire et al. 2020 CIFs (25 genes, Table S1,
#             J Cachexia Sarcopenia Muscle 11:947-961)
#   Fuente 3: Core-CCTF, Cury/Freire/Carvalho 2025/2026
#             (71 genes, Genes & Diseases 13:101883)
#
#   Unión total: 146 genes únicos (símbolos humanos).
#   Overlap entre las 3 fuentes: solo LIF.
#
#   Este módulo:
#   A) Define las 3 listas con trazabilidad de origen
#   B) Resuelve ortología humano→ratón vía biomaRt (NO
#      toupper()/ALIAS como resolve_to_mouse_entrez(), que
#      falla silenciosamente en genes sin ortólogo directo,
#      p.ej. CXCL8/IL8)
#   C) Corre GSEA custom (run_gsea_custom, ya definida en
#      Sección 11) para el panel combinado Y para cada fuente
#      por separado, para poder comparar señal entre ellas
#   D) Expresión individual de cada gen (lollipop + heatmap)
#   E) Tabla final con trazabilidad completa de origen
# ============================================================
message("\n", strrep("═", 60))
message(" CIFS_COMBINED — Panel triple-fuente (146 genes)")
message(strrep("═", 60))

dir.create("07_GSEA/10_CIFS_Combined", recursive = TRUE, showWarnings = FALSE)

# ── A) Las 3 listas fuente ──────────────────────────────────
cifs_own_146 <- list(
  Cytokines_Ligands = c(
    "LIF","VEGFD","PTN","EREG","WNT11","WNT7B","DKK2","BMP8B",
    "IGFBP7","SEMA3B","NTN1","NTN4","CX3CL1","IL18BP","TGFBI"
  ),
  ECM_Immunomodulatory = c(
    "FN1","THBS1","THBS2","LUM","DCN","HSPG2",
    "LCN2","CLU","ADAMTS1","ADAMTS9","MMP14",
    "MASP1","C3","C1RL","C1S1"
  ),
  Redox_DAMPs = c(
    "PRDX1","PRDX2","PRDX3","PRDX6",
    "S100A1","S100A3","S100A10","LGALS1",
    "HSPA5","HSPA2","HSPA1L","HSPA12B","ENO3"
  ),
  Shed_Receptors = c(
    "IL6RA","IL6ST","IL1R1","IL10RB","IL17RD","OSMR",
    "TGFBR2","TGFBR3","PDGFRA","TNFRSF18","TNFRSF21",
    "EFNB2","SEMA6B","SEMA6C","SEMA4C"
  )
)
cifs_own_flat <- unique(unlist(cifs_own_146))  # 58 genes

freire_cif_2020 <- c(
  "CD40LG","FGF2","CSF3","CSF2","HGF","IFNG","IL10","IL15",
  "IL17A","IL1B","IL4","IL6","CXCL8","LEP","LIF","CCL2","CSF1",
  "MMP13","PDGFB","TNFSF11","CXCL12","TGFA","TNF","TNFSF10","VEGFA"
)  # 25 genes — Freire et al. 2020, Table S1

core_cctf_2025 <- c(
  "PF4","IL7R","TNFRSF6B","IL6","CXCL3","TNFRSF14","IL3RA","IL4R","IL15RA",
  "TNFRSF11B","FAS","BMP2","TNFRSF1B","CCL15","CCL19","CXCL17","CCL22","CCL20",
  "CXCL10","CXCL9","CXCL14","CXCL13","IL17RA",
  "TGFB3","CSF2","IL17RE","IL20RA","CCL28","GDF11","CCL11","IL11","CCL3L3",
  "IFNAR1","IL7","TNFRSF25","IL23A","IL12RB1","OSM","INHBB","IL2RB","CXCL1",
  "BMP7","CCL26","TNFRSF18","TNFRSF11A","TNFSF11","OSMR",
  "TGFB2","CXCL6","TNFRSF12A","CCL4","TNFRSF1A","IL1RAP","CCL4L2","TGFBR1",
  "CCL24","IL13RA1","ACVR1","CCL3","CSF1R","CSF2RA","CD4","TGFB1","CCL5",
  "LIF","CXCL8","BMP4","INHBA","CXCL5","IL1RN","CCL18"
)  # 71 genes — Cury, Freire & Carvalho 2025/2026, Genes & Diseases 13:101883
   # NOTA: extraído de las Figuras S1/S2 (imágenes) del suplementario;
   #       verificar contra la tabla fuente si Sarah Cury/Robson la comparten.

gene_to_owncat <- list()
for (cat in names(cifs_own_146)) {
  for (g in cifs_own_146[[cat]]) {
    gene_to_owncat[[g]] <- c(gene_to_owncat[[g]], cat)
  }
}

cifs_combined_source_tbl <- data.frame(
  SYMBOL_human = union(union(cifs_own_flat, freire_cif_2020), core_cctf_2025),
  stringsAsFactors = FALSE
) %>%
  mutate(
    in_own    = SYMBOL_human %in% cifs_own_flat,
    in_freire = SYMBOL_human %in% freire_cif_2020,
    in_core   = SYMBOL_human %in% core_cctf_2025,
    Sources = paste(
      c("Own_CIFS", "Freire_CIF_2020", "CoreCCTF_Cury2025")[c(in_own, in_freire, in_core)],
      collapse = "|"
    ),
    Own_category = sapply(SYMBOL_human, function(g) {
      cats <- gene_to_owncat[[g]]
      if (is.null(cats)) NA_character_ else paste(cats, collapse = ";")
    })
  ) %>%
  dplyr::select(SYMBOL_human, Sources, Own_category)

message("CIFS_Combined: ", nrow(cifs_combined_source_tbl), " genes únicos (3 fuentes)")


# ── B) Ortología humano → ratón vía biomaRt ─────────────────
message("\nResolviendo ortología humano→ratón (biomaRt)...")

cifs_orthologs <- tryCatch({
  human_mart_cifs <- biomaRt::useEnsembl(biomart = "genes",
                                         dataset = "hsapiens_gene_ensembl")
  mouse_mart_cifs <- biomaRt::useEnsembl(biomart = "genes",
                                         dataset = "mmusculus_gene_ensembl")
  orth_raw <- biomaRt::getLDS(
    attributes  = c("hgnc_symbol"),
    filters     = "hgnc_symbol",
    values      = cifs_combined_source_tbl$SYMBOL_human,
    mart        = human_mart_cifs,
    attributesL = c("mgi_symbol", "external_gene_name"),
    martL       = mouse_mart_cifs,
    uniqueRows  = TRUE
  )
  colnames(orth_raw) <- c("SYMBOL_human", "SYMBOL_mouse_MGI", "SYMBOL_mouse_ensembl")
  orth_raw %>%
    mutate(SYMBOL_mouse = ifelse(SYMBOL_mouse_MGI != "" & !is.na(SYMBOL_mouse_MGI),
                                 SYMBOL_mouse_MGI, SYMBOL_mouse_ensembl)) %>%
    filter(SYMBOL_mouse != "") %>%
    distinct(SYMBOL_human, SYMBOL_mouse, .keep_all = TRUE)
}, error = function(e) {
  message("  ⚠ biomaRt getLDS falló (", e$message, ")")
  message("  Fallback: usando resolve_to_mouse_symbol() (toupper/ALIAS,")
  message("  menos preciso — no detecta genes sin ortólogo real)")
  data.frame(
    SYMBOL_human = cifs_combined_source_tbl$SYMBOL_human,
    SYMBOL_mouse = resolve_to_mouse_symbol(cifs_combined_source_tbl$SYMBOL_human),
    stringsAsFactors = FALSE
  ) %>% filter(!is.na(SYMBOL_mouse))
})

cifs_combined_final <- cifs_combined_source_tbl %>%
  left_join(
    cifs_orthologs %>% dplyr::select(SYMBOL_human, SYMBOL_mouse),
    by = "SYMBOL_human"
  ) %>%
  group_by(SYMBOL_human, Sources, Own_category) %>%
  summarise(SYMBOL_mouse = paste(unique(na.omit(SYMBOL_mouse)), collapse = ";"),
            .groups = "drop") %>%
  mutate(
    n_mouse_orthologs = ifelse(SYMBOL_mouse == "", 0, lengths(strsplit(SYMBOL_mouse, ";"))),
    ortholog_status = case_when(
      n_mouse_orthologs == 0 ~ "SIN ortólogo — revisar manualmente",
      n_mouse_orthologs == 1 ~ "OK — 1:1",
      n_mouse_orthologs > 1  ~ "Múltiples ortólogos — revisar"
    )
  ) %>%
  arrange(desc(n_mouse_orthologs == 0), Sources, SYMBOL_human)

message("  Ortología resuelta: ")
print(table(cifs_combined_final$ortholog_status))

sin_ortologo <- cifs_combined_final %>% filter(n_mouse_orthologs == 0)
if (nrow(sin_ortologo) > 0) {
  message("  ⚠ Sin ortólogo directo: ", paste(sin_ortologo$SYMBOL_human, collapse = ", "))
}

write.xlsx(cifs_combined_final,
          "07_GSEA/10_CIFS_Combined/CIFS_Combined_146_source_and_orthologs.xlsx",
          rowNames = FALSE)

# Vector plano de símbolos de ratón para GSEA/filtros
cifs_combined_mouse_vector <- cifs_combined_final %>%
  filter(n_mouse_orthologs >= 1) %>%
  pull(SYMBOL_mouse) %>%
  strsplit(";") %>%
  unlist() %>%
  unique()

message("  Vector final para GSEA: ", length(cifs_combined_mouse_vector), " símbolos de ratón")


# ── C) GSEA — panel combinado + cada fuente por separado ────
#
#   IMPORTANTE: run_gsea_custom() (Sección 11) espera símbolos
#   HUMANOS y los traduce internamente vía toupper()+ALIAS.
#   Aquí ya tenemos símbolos de RATÓN resueltos por biomaRt
#   (más precisos que el heurístico toupper/ALIAS), así que
#   NO reutilizamos run_gsea_custom() para no romper el
#   matching por sensibilidad a mayúsculas. En su lugar,
#   mapeamos SYMBOL(ratón) → ENTREZID directamente vía res_df
#   (ya confiable, calculado en la Sección 3).
message("\n── GSEA CIFS_Combined (panel completo + por fuente) ────")

own_mouse_v   <- resolve_to_mouse_symbol(cifs_own_flat) %>% na.omit() %>% unique() %>% as.character()
freire_mouse_v <- resolve_to_mouse_symbol(freire_cif_2020) %>% na.omit() %>% unique() %>% as.character()
core_mouse_v  <- resolve_to_mouse_symbol(core_cctf_2025) %>% na.omit() %>% unique() %>% as.character()

cifs_combined_gsea_sets_mouse <- list(
  CIFS_Combined_All  = cifs_combined_mouse_vector,
  CIFS_Own           = own_mouse_v,
  CIFS_Freire2020    = freire_mouse_v,
  CIFS_CoreCCTF2025  = core_mouse_v
)

symbol_to_entrez_lut <- setNames(res_df$ENTREZID, toupper(res_df$SYMBOL))

run_gsea_custom_mouse <- function(gs_list_mouse, set_name, outdir,
                                  min_size = 5, nperm = 10000, padj_cutoff = 0.25) {
  gs_entrez <- lapply(gs_list_mouse, function(syms) {
    ids <- symbol_to_entrez_lut[toupper(syms)]
    as.character(na.omit(unique(ids)))
  })
  gs_entrez <- gs_entrez[sapply(gs_entrez, length) >= min_size]
  if (length(gs_entrez) == 0) {
    message("  [", set_name, "] Sin gene sets con ≥", min_size, " genes mapeados a res_df.")
    return(invisible(NULL))
  }

  set.seed(42)
  res_raw <- tryCatch(
    fgsea::fgsea(pathways = gs_entrez, stats = ranked_vector,
                minSize = min_size, maxSize = 1000, nPermSimple = nperm),
    error = function(e) { message("  [", set_name, "] Error fgsea: ", e$message); NULL }
  )
  if (is.null(res_raw) || nrow(res_raw) == 0) return(invisible(NULL))

  res_df_g <- as.data.frame(res_raw)
  res_df_g$leadingEdge_SYMBOL <- safe_leading_edge_symbols(res_raw$leadingEdge)
  res_df_g$leadingEdge        <- safe_leading_edge_ids(res_raw$leadingEdge)

  res_gsea <- res_df_g %>%
    mutate(
      Direction      = ifelse(NES > 0, "Enriched in High", "Enriched in Low"),
      n_genes_mapped = sapply(pathway, function(p) length(gs_entrez[[p]]))
    ) %>%
    arrange(padj)

  write.csv(res_gsea, file.path(outdir, paste0("GSEA_", set_name, "_results.csv")), row.names = FALSE)

  for (pw in res_gsea$pathway) {
    tryCatch({
      nes_val  <- round(res_gsea$NES[res_gsea$pathway == pw], 3)
      padj_val <- signif(res_gsea$padj[res_gsea$pathway == pw], 3)
      n_genes  <- res_gsea$size[res_gsea$pathway == pw]
      p_enr <- fgsea::plotEnrichment(gs_entrez[[pw]], ranked_vector) +
        labs(title = pw, subtitle = paste0("NES=", nes_val, "  padj=", padj_val, "  n=", n_genes)) +
        theme_classic(base_size = 13)
      ggsave(file.path(outdir, paste0("GSEA_enrichment_", pw, ".png")),
            p_enr, width = 8, height = 4.5, dpi = 300)
    }, error = function(e) NULL)
  }
  res_gsea
}

res_cifs_combined <- run_gsea_custom_mouse(
  gs_list_mouse = cifs_combined_gsea_sets_mouse,
  set_name      = "CIFS_Combined",
  outdir        = "07_GSEA/10_CIFS_Combined",
  min_size      = 5, nperm = 10000, padj_cutoff = 0.25
)

if (!is.null(res_cifs_combined) && nrow(res_cifs_combined) > 0) {
  message("  NES por fuente:")
  print(res_cifs_combined %>% dplyr::select(pathway, NES, padj, n_genes_mapped))
}


# ── D) Expresión individual — lollipop + heatmap ────────────
message("\n── Expresión individual de los 146 genes CIFS_Combined ──")

cifs_combined_expr <- as.data.frame(res_df) %>%
  filter(toupper(SYMBOL) %in% toupper(cifs_combined_mouse_vector),
         !is.na(log2FoldChange)) %>%
  distinct(SYMBOL, .keep_all = TRUE)

# Unir origen (Sources / SYMBOL_human) por coincidencia case-insensitive
# entre SYMBOL (ratón, res_df) y el primer ortólogo de ratón resuelto
cifs_lut <- cifs_combined_final %>%
  mutate(SYMBOL_mouse_first = sapply(strsplit(SYMBOL_mouse, ";"), `[`, 1)) %>%
  filter(SYMBOL_mouse_first != "")

cifs_combined_expr$Sources <-
  cifs_lut$Sources[match(toupper(cifs_combined_expr$SYMBOL), toupper(cifs_lut$SYMBOL_mouse_first))]
cifs_combined_expr$SYMBOL_human <-
  cifs_lut$SYMBOL_human[match(toupper(cifs_combined_expr$SYMBOL), toupper(cifs_lut$SYMBOL_mouse_first))]

cifs_combined_expr <- cifs_combined_expr %>%
  mutate(
    Direction = ifelse(log2FoldChange > 0, "UP (High)", "DOWN (Low)"),
    Sig_DE = case_when(
      !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 0.5 ~ "DEG",
      !is.na(padj) & padj < 0.05                               ~ "DE_lowFC",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(Sources, log2FoldChange)

message("  Genes CIFS_Combined encontrados en dataset LLC1: ", nrow(cifs_combined_expr),
        " de ", length(cifs_combined_mouse_vector))
message("  DEGs significativos (padj<0.05, |log2FC|>=0.5): ",
        sum(cifs_combined_expr$Sig_DE == "DEG"))

write.xlsx(cifs_combined_expr, "07_GSEA/10_CIFS_Combined/CIFS_Combined_expression_table.xlsx",
          rowNames = FALSE)

if (nrow(cifs_combined_expr) >= 2) {
  source_colors_cc <- c(
    "Own_CIFS"          = "#8E44AD",
    "Freire_CIF_2020"   = "#16A085",
    "CoreCCTF_Cury2025" = "#E67E22"
  )
  # Para genes con >1 fuente, usar la primera para el color (visual simplificado)
  cifs_combined_expr$Source_display <- sapply(
    strsplit(ifelse(is.na(cifs_combined_expr$Sources), "Unknown", cifs_combined_expr$Sources), "\\|"),
    function(x) x[1]
  )

  p_cifs_combined <- ggplot(
    cifs_combined_expr,
    aes(x = log2FoldChange, y = reorder(SYMBOL, log2FoldChange), color = Source_display)
  ) +
    geom_segment(aes(x = 0, xend = log2FoldChange,
                     y = reorder(SYMBOL, log2FoldChange),
                     yend = reorder(SYMBOL, log2FoldChange)),
                 linewidth = 1.3, alpha = 0.78) +
    geom_point(aes(size = -log10(pmax(padj, 1e-30, na.rm = TRUE)), alpha = Sig_DE), shape = 16) +
    geom_vline(xintercept = 0, linetype = "solid", color = "grey25", linewidth = 0.6) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey60", linewidth = 0.4) +
    scale_color_manual(values = source_colors_cc, name = "Fuente") +
    scale_alpha_manual(values = c("DEG" = 0.95, "DE_lowFC" = 0.65, "NS" = 0.30), name = "Significancia") +
    scale_size_continuous(range = c(2.5, 9), name = "-log10(padj)") +
    labs(
      title    = "CIFS Combined (146 genes, 3 fuentes) — LLC1 High vs Low",
      subtitle = paste0(nrow(cifs_combined_expr), " genes en dataset  |  ",
                        sum(cifs_combined_expr$Sig_DE == "DEG"), " DEGs sig."),
      x = "log2FC (High / Low)", y = NULL
    ) +
    theme_bw(base_size = 13) +
    theme(
      axis.text.y        = element_text(size = 9, face = "italic"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      plot.title         = element_text(face = "bold", size = 15),
      plot.subtitle      = element_text(size = 11, color = "grey40")
    )

  h_cc <- max(10, nrow(cifs_combined_expr) * 0.22 + 3)
  ggsave("07_GSEA/10_CIFS_Combined/CIFS_Combined_lollipop.png",
         p_cifs_combined, width = 11, height = h_cc, dpi = 300, limitsize = FALSE)
  message("✓ Lollipop CIFS_Combined guardado")
}

# ── Heatmap de los CIFS_Combined significativos ─────────────
if (heatmaps_ok) {
  cifs_cc_sig <- cifs_combined_expr %>%
    filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) >= 0.5,
           ensembl_clean %in% rownames(vst_mat)) %>%
    arrange(padj)

  if (nrow(cifs_cc_sig) >= 3) {
    mat_cc   <- vst_mat[cifs_cc_sig$ensembl_clean, samples_ok, drop = FALSE]
    rownames(mat_cc) <- cifs_cc_sig$SYMBOL
    mat_z_cc <- t(scale(t(mat_cc)))
    mat_z_cc[mat_z_cc >  2] <-  2
    mat_z_cc[mat_z_cc < -2] <- -2
    mat_z_cc <- mat_z_cc[complete.cases(mat_z_cc), , drop = FALSE]

    fs_cc <- max(10, min(18, 260 / nrow(mat_z_cc)))
    h_cc_hm <- max(5, nrow(mat_z_cc) * 0.45 + 3)

    tryCatch(
      pheatmap(
        mat_z_cc,
        annotation_col    = ann_col_h,
        annotation_colors = list(Condition = cond_colors),
        cluster_rows      = nrow(mat_z_cc) > 2,
        cluster_cols      = FALSE,
        show_rownames     = TRUE,
        show_colnames     = TRUE,
        fontsize_row      = fs_cc,
        fontsize_col      = 13,
        fontsize          = 12,
        color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
        breaks            = seq(-2, 2, length.out = 101),
        border_color      = "grey85",
        main              = paste0("CIFS_Combined — ", nrow(mat_z_cc),
                                   " genes sig. (padj<0.05, 3 fuentes)"),
        filename          = "07_GSEA/10_CIFS_Combined/CIFS_Combined_heatmap.png",
        width             = 9,
        height            = h_cc_hm
      ),
      error = function(e) message("  Error heatmap CIFS_Combined: ", e$message)
    )
    message("✓ Heatmap CIFS_Combined guardado (", nrow(mat_z_cc), " genes)")
  } else {
    message("  <3 genes CIFS_Combined significativos — heatmap omitido")
  }
}

message("\n✓ Módulo CIFS_Combined completado")
message("  Archivos en 07_GSEA/10_CIFS_Combined/:")
message("    CIFS_Combined_146_source_and_orthologs.xlsx")
message("    CIFS_Combined_expression_table.xlsx")
message("    CIFS_Combined_lollipop.png")
message("    CIFS_Combined_heatmap.png  (si heatmaps_ok=TRUE y ≥3 genes sig.)")
message("    GSEA_CIFS_Combined_results.csv  (NES por fuente: All/Own/Freire/CoreCCTF)")


# ============================================================
# ============================================================
# PARTE 5 — LIGANDO-RECEPTOR COMMUNICATION SCORE + SANKEY
# ============================================================
# ============================================================
dir.create("11_LR_CommScore", recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 1) CONFIGURACIÓN — EDITA ESTAS DOS LÍNEAS
# ============================================================
# Ruta a tus counts crudos: filas = genes (ENSEMBL, con o sin versión),
# columnas = muestras (S1HP, S2HP, S3HP, S4LP, S5LP, S6LP, etc.)
# Usa el mismo archivo de conteos que la PARTE 1 (separado por tabuladores).
# (Antes apuntaba a "All_LLC.csv", que no existe en la carpeta.)
raw_counts_path <- "counts_LLC_limpio.csv"

# Si ya tienes 'dds' (DESeqDataSet) cargado en la sesión, el script lo
# usa automáticamente y ESTA ruta se ignora.

# NOTA: las longitudes exónicas se obtienen en vivo desde Ensembl (biomaRt),
# usando el genoma de referencia actual de Ensembl para ratón (GRCm39).
# Si tu alineamiento fue contra un build distinto (ej. GRCm38/mm10), los
# IDs de gen son en su mayoría estables entre builds, pero avísame si
# necesitas fijar una versión de Ensembl específica.


# ============================================================
# 2) OBTENER RAW COUNTS
# ============================================================
message("── Cargando raw counts ─────────────────────────────────")

if (exists("dds") && requireNamespace("DESeq2", quietly = TRUE)) {
  message("  Usando 'dds' ya cargado en la sesión")
  raw_counts <- as.data.frame(DESeq2::counts(dds, normalized = FALSE))
  raw_counts <- tibble::rownames_to_column(raw_counts, "gene_id")
} else {
  if (!file.exists(raw_counts_path)) {
    stop("No encuentro '", raw_counts_path, "'. Edita 'raw_counts_path' en la ",
         "sección 1, o instala DESeq2 (BiocManager::install('DESeq2')) si quieres usar 'dds'.")
  }
  raw_counts <- read.delim(raw_counts_path, check.names = FALSE)
  colnames(raw_counts)[1] <- "gene_id"
  message("  Leído: ", raw_counts_path, "  (", nrow(raw_counts), " genes x ",
          ncol(raw_counts) - 1, " muestras)")
}

raw_counts$ensembl_clean <- sub("\\..*$", "", raw_counts$gene_id)
sample_cols <- setdiff(colnames(raw_counts), c("gene_id", "ensembl_clean"))

counts_mat <- raw_counts %>%
  dplyr::distinct(ensembl_clean, .keep_all = TRUE) %>%
  column_to_rownames("ensembl_clean") %>%
  dplyr::select(all_of(sample_cols)) %>%
  as.matrix()


# ============================================================
# 3) LONGITUD EXÓNICA POR GEN (UNIÓN DE EXONES, EN pb) — vía biomaRt
#    Solo se consultan los genes presentes en tus counts (rápido).
# ============================================================
message("── Calculando longitudes exónicas (unión de exones) vía biomaRt ──")

mart <- useEnsembl(biomart = "genes", dataset = "mmusculus_gene_ensembl")

gene_ids <- rownames(counts_mat)

exon_coords <- getBM(
  attributes = c("ensembl_gene_id", "chromosome_name",
                 "exon_chrom_start", "exon_chrom_end"),
  filters = "ensembl_gene_id",
  values = gene_ids,
  mart = mart
)

symbol_map <- getBM(
  attributes = c("ensembl_gene_id", "mgi_symbol"),
  filters = "ensembl_gene_id",
  values = gene_ids,
  mart = mart
)

message("  Coordenadas de exones obtenidas para ", length(unique(exon_coords$ensembl_gene_id)),
        " genes de ", length(gene_ids), " solicitados")

# Unir exones solapados por gen y sumar el ancho => longitud exónica "real"
gr <- GRanges(seqnames = exon_coords$ensembl_gene_id,
              ranges = IRanges(start = exon_coords$exon_chrom_start,
                               end = exon_coords$exon_chrom_end))
exon_union_width <- sum(width(GenomicRanges::reduce(split(gr, seqnames(gr)))))

gene_length_df <- tibble(
  ensembl_clean = names(exon_union_width),
  exon_length_bp = as.numeric(exon_union_width)
)

# Mapeo ENSEMBL -> SYMBOL (para usarlo más adelante, reemplaza org.Mm.eg.db)
ensembl_to_symbol <- symbol_map %>%
  dplyr::distinct(ensembl_gene_id, mgi_symbol) %>%
  dplyr::filter(mgi_symbol != "") %>%
  dplyr::rename(ensembl_clean = ensembl_gene_id, SYMBOL = mgi_symbol)

message("  Longitudes calculadas para ", nrow(gene_length_df), " genes")
write.csv(gene_length_df, "11_LR_CommScore/Gene_exonic_lengths.csv", row.names = FALSE)


# ============================================================
# 4) CALCULAR TPM
# ============================================================
message("── Calculando TPM ──────────────────────────────────────")

common_genes <- intersect(rownames(counts_mat), gene_length_df$ensembl_clean)
message("  Genes con counts + longitud: ", length(common_genes),
        " de ", nrow(counts_mat), " en counts_mat")

len_vec <- setNames(gene_length_df$exon_length_bp, gene_length_df$ensembl_clean)[common_genes]
counts_sub <- counts_mat[common_genes, , drop = FALSE]

rpk <- counts_sub / (len_vec / 1000)                # reads per kilobase
tpm_mat <- t(t(rpk) / colSums(rpk, na.rm = TRUE)) * 1e6

tpm_df <- as.data.frame(tpm_mat) %>%
  rownames_to_column("ensembl_clean")

write.csv(tpm_df, "11_LR_CommScore/TPM_matrix.csv", row.names = FALSE)
message("  ✓ TPM_matrix.csv guardado (", nrow(tpm_df), " genes x ",
        ncol(tpm_df) - 1, " muestras)")


# ============================================================
# 5) FACTORS (Condición por muestra) — AJUSTA SI ES NECESARIO
# ============================================================
if (!exists("factors")) {
  message("  'factors' no existe en sesión — infiriendo Condition por nombre")
  factors <- tibble(
    ID = sample_cols,
    Condition = ifelse(grepl("HP|High", sample_cols, ignore.case = TRUE), "High", "Low")
  )
  message("  Revisa 11_LR_CommScore/factors_check.csv y corrige si hace falta")
  write.csv(factors, "11_LR_CommScore/factors_check.csv", row.names = FALSE)
}

samples_low  <- factors$ID[factors$Condition == "Low"]
samples_high <- factors$ID[factors$Condition == "High"]


# ============================================================
# 6) MAPEAR TPM A SYMBOL
# ============================================================
tpm_df <- tpm_df %>%
  left_join(ensembl_to_symbol, by = "ensembl_clean")

get_mean_tpm <- function(symbol, samples) {
  # Soporta nombres compuestos tipo "Lrp5/Lrp6" o "Itga5/Itgb1": busca
  # cada gen por separado y promedia los que sí se encuentren en tpm_df.
  candidates <- trimws(unlist(strsplit(symbol, "[/,;]")))
  candidates <- candidates[candidates != ""]
  
  per_gene_mean <- sapply(candidates, function(g) {
    idx <- which(!is.na(tpm_df$SYMBOL) & toupper(tpm_df$SYMBOL) == toupper(g))
    if (length(idx) == 0) return(NA_real_)
    vals <- as.numeric(tpm_df[idx[1], intersect(samples, colnames(tpm_df))])
    mean(vals, na.rm = TRUE)
  })
  
  if (all(is.na(per_gene_mean))) return(NA_real_)
  mean(per_gene_mean, na.rm = TRUE)
}


# ============================================================
# 7) CIFS (mejor NES / leading-edge) x GENES SECRETADOS
# ============================================================
message("── Cruce CIFS (mejor NES) x secretados ─────────────────")

# Tus 18 genes CIFS de mejor NES (leading-edge, ya hardcodeados)
cifs_best_nes <- c("Lgals1","S100a1","Prdx1","S100a10","Lox","Fn1","Lif",
                   "Dkk2","Adamts1","C3","Loxl2","Thbs1","Dcn","Lum",
                   "Hspa5","Lcn2","Clu","Mmp14")

# Cargar cifs_hits y sec_full desde sesión, o desde CSV si no existen
if (!exists("cifs_hits")) {
  cifs_hits <- read.csv("07_GSEA/09_CIFS/CIFS_genes_expression.csv")
}
if (!exists("sec_full")) {
  sec_candidates <- list.files("07_GSEA/08_Secreted_genes", pattern = "\\.csv$",
                               full.names = TRUE, recursive = TRUE)
  # sec_full puede no existir como archivo — si falla, usar sólo cifs_hits$in_secreted_csv
  sec_full <- NULL
}

to_logical_flexible <- function(x) {
  if (is.logical(x)) return(x)
  x_chr <- trimws(tolower(as.character(x)))
  x_chr %in% c("true", "1", "yes", "si", "sí", "t")
}

cifs_hits$in_secreted_csv_bool <- to_logical_flexible(cifs_hits$in_secreted_csv)

message("  Diagnóstico: SYMBOL en cifs_best_nes = ",
        sum(toupper(cifs_hits$SYMBOL) %in% toupper(cifs_best_nes)),
        " | in_secreted_csv TRUE = ", sum(cifs_hits$in_secreted_csv_bool, na.rm = TRUE))

overlap_df <- cifs_hits %>%
  dplyr::filter(toupper(SYMBOL) %in% toupper(cifs_best_nes),
                in_secreted_csv_bool) %>%
  dplyr::distinct(SYMBOL, .keep_all = TRUE)

message("  Genes en ambas listas (CIFS mejor NES ∩ secretados): ", nrow(overlap_df))

if (nrow(overlap_df) < 10) {
  message("  <10 genes — relajando filtro: incluyendo TODAS las categorías CIFS")
  overlap_df <- cifs_hits %>%
    dplyr::filter(in_secreted_csv_bool) %>%
    dplyr::distinct(SYMBOL, .keep_all = TRUE)
  message("  Genes tras relajar filtro: ", nrow(overlap_df))
}

if (nrow(overlap_df) == 0) {
  message("  ⚠ Sigue en 0. Usando solo CIFS mejor NES (sin cruce con secretados) ",
          "para no bloquear el pipeline — CONFIRMA con tu lista de secretados real:")
  overlap_df <- cifs_hits %>%
    dplyr::filter(toupper(SYMBOL) %in% toupper(cifs_best_nes)) %>%
    dplyr::distinct(SYMBOL, .keep_all = TRUE)
  message("  Genes CIFS (sin cruce con secretados): ", nrow(overlap_df))
}

write.csv(overlap_df, "11_LR_CommScore/CIFS_x_Secreted_overlap.csv", row.names = FALSE)


# ============================================================
# 8) TABLA CURADA: TIPO (Ligando/Receptor) + PAREJA PREDICHA
#
#    *** EDITA ESTA TABLA con tu criterio biológico ***
#    Basada en literatura general de señalización; hay que
#    validar caso por caso (algunas parejas son de baja confianza
#    porque el receptor exacto no está anotado en tu panel CIFS).
# ============================================================
lr_annotation <- tribble(
  ~SYMBOL,    ~Type,       ~Predicted_Partner, ~Partner_Type, ~Confidence, ~Notes,
  "Lif",      "Ligand",    "Il6st",            "Receptor",    "High",   "LIF-LIFR-IL6ST complex",
  "Dkk2",     "Ligand",    "Lrp5/Lrp6",        "Receptor",    "Medium", "Co-receptores Wnt (promedio de Lrp5 y Lrp6)",
  "Fn1",       "Ligand",   "Itga5/Itgb1",      "Receptor",    "Medium", "Heterodimero de integrina de fibronectina (promedio de Itga5 e Itgb1)",
  "Thbs1",    "Ligand",    "Tgfbr2",           "Receptor",    "Medium", "THBS1 activa TGF-b latente -> señaliza via TGFBR2",
  "Dcn",      "Ligand",    "Tgfbr2",           "Receptor",    "Medium", "Decorina secuestra TGF-b; también EGFR/MET",
  "Lum",      "Ligand",    "Tgfbr2",           "Receptor",    "Low",    "Lumican, ECM SLRP similar a Dcn",
  "C3",       "Ligand",    "Il6st",            "Receptor",    "Low",    "Receptor real es C3ar1 (no en panel); placeholder",
  "Adamts1",  "Enzyme",    NA,                 NA,            "NA",     "Proteasa ECM, no ligando clásico",
  "Loxl2",    "Enzyme",    NA,                 NA,            "NA",     "Enzima entrecruzadora de colágeno",
  "Lox",      "Enzyme",    NA,                 NA,            "NA",     "Enzima entrecruzadora de colágeno",
  "Mmp14",    "Enzyme",    NA,                 NA,            "NA",     "Metaloproteasa de membrana",
  "Lcn2",     "Ligand",    "Il6st",            "Receptor",    "Low",    "Receptor real Slc22a17/24p3R (no en panel); placeholder",
  "Clu",      "Ligand",    "Tgfbr2",           "Receptor",    "Low",    "Receptor real Lrp2/Vldlr (no en panel); placeholder",
  "Hspa5",    "DAMP",      "Tgfbr2",           "Receptor",    "Low",    "BiP/GRP78, receptor de superficie no estándar; placeholder",
  "S100a1",   "DAMP",      "Il6ra",            "Receptor",    "Low",    "Receptor real Ager/RAGE (no en panel); placeholder",
  "S100a10",  "DAMP",      "Il6ra",            "Receptor",    "Low",    "Forma complejo con Anexina A2; receptor no estándar",
  "Prdx1",    "DAMP",      "Il1r1",            "Receptor",    "Low",    "DAMP intracelular liberado; vía TLR4 (no en panel)",
  "Lgals1",   "Ligand",    "Il10rb",           "Receptor",    "Low",    "Galectina-1; receptor real CD45/neuropilina-1",
  "Il6ra",    "Receptor",  "Lif",              "Ligand",      "Low",    "IL6RA no se une a LIF directamente; solo comparte gp130 como co-receptor",
  "Il6st",    "Receptor",  "Lif",              "Ligand",      "High",   "gp130, co-receptor compartido LIF/IL6/OSM",
  "Il1r1",    "Receptor",  NA,                 "Ligand",      "NA",     "Ligando Il1b/Il1a no está en el panel CIFS",
  "Il10rb",   "Receptor",  NA,                 "Ligand",      "NA",     "Ligando Il10/Il22 no está en el panel CIFS",
  "Il17rd",   "Receptor",  NA,                 "Ligand",      "NA",     "Modulador de señal FGF, no clásico IL17",
  "Osmr",     "Receptor",  NA,                 "Ligand",      "NA",     "Ligando Osm no está en el panel CIFS",
  "Tgfbr2",   "Receptor",  "Thbs1",            "Ligand",      "Medium", "Activado por THBS1/latente TGF-b",
  "Tgfbr3",   "Receptor",  "Thbs1",            "Ligand",      "Low",    "Co-receptor TGF-b (betaglicano)",
  "Pdgfra",   "Receptor",  NA,                 "Ligand",      "NA",     "Ligando Pdgfa/c no está en el panel CIFS",
  "Tnfrsf18", "Receptor",  NA,                 "Ligand",      "NA",     "Ligando Tnfsf18/GITRL no está en el panel CIFS",
  "Tnfrsf21", "Receptor",  NA,                 "Ligand",      "NA",     "Ligando App no está en el panel CIFS"
)

lr_xlsx_path <- "11_LR_CommScore/Tabla_curada_LigandoReceptor_EDITABLE.xlsx"

if (file.exists(lr_xlsx_path)) {
  message("  >>> Encontré una tabla YA EXISTENTE — usando TUS EDICIONES de: ", lr_xlsx_path, " <<<")
  lr_annotation <- openxlsx::read.xlsx(lr_xlsx_path)
} else {
  openxlsx::write.xlsx(lr_annotation, lr_xlsx_path)
  message("  Tabla creada por primera vez (aún sin ediciones tuyas): ", lr_xlsx_path)
}
message("  >>> Edita el Excel y vuelve a correr el script para que tus cambios se apliquen <<<")
message("  (si quieres que el script regenere la tabla desde cero, borra el archivo .xlsx primero)")


# ============================================================
# 9) SEPARAR PARES EN DOS DIRECCIONES DE EVIDENCIA
#
#    Sankey A: genes clasificados como Ligando/DAMP -> su receptor
#              predicho (evidencia "desde el ligando")
#    Sankey B: genes clasificados como Receptor -> su ligando
#              predicho (evidencia "desde el receptor")
#
#    Separarlos evita mezclar flujos duplicados/redundantes en un
#    solo diagrama.
# ============================================================
message("── Separando pares Ligando-driven vs Receptor-driven ──")

pairs_ligand_driven <- lr_annotation %>%
  dplyr::filter(Type %in% c("Ligand", "DAMP"), !is.na(Predicted_Partner)) %>%
  dplyr::mutate(Ligand_symbol = SYMBOL, Receptor_symbol = Predicted_Partner) %>%
  dplyr::distinct(Ligand_symbol, Receptor_symbol, .keep_all = TRUE)

pairs_receptor_driven <- lr_annotation %>%
  dplyr::filter(Type == "Receptor", !is.na(Predicted_Partner)) %>%
  dplyr::mutate(Receptor_symbol = SYMBOL, Ligand_symbol = Predicted_Partner) %>%
  dplyr::distinct(Ligand_symbol, Receptor_symbol, .keep_all = TRUE)

message("  Pares ligando-driven: ", nrow(pairs_ligand_driven))
message("  Pares receptor-driven: ", nrow(pairs_receptor_driven))


# ============================================================
# 10) COMMUNICATION SCORE (CS) y RATIO (R) — función reutilizable
# ============================================================
compute_cs <- function(pairs_df) {
  pairs_df %>%
    rowwise() %>%
    dplyr::mutate(
      TPM_ligand_Low    = get_mean_tpm(Ligand_symbol,  samples_low),
      TPM_ligand_High   = get_mean_tpm(Ligand_symbol,  samples_high),
      TPM_receptor_Low  = get_mean_tpm(Receptor_symbol, samples_low),
      TPM_receptor_High = get_mean_tpm(Receptor_symbol, samples_high),
      CS_Low  = TPM_ligand_Low  * TPM_receptor_Low,     # control = pase bajo
      CS_High = TPM_ligand_High * TPM_receptor_High,    # tratamiento = pase alto
      R = (CS_High + 1e-6) / (CS_Low + 1e-6)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(CS_Low) | !is.na(CS_High)) %>%
    dplyr::arrange(desc(R))
}

cs_results_ligand   <- compute_cs(pairs_ligand_driven)
cs_results_receptor <- compute_cs(pairs_receptor_driven)

write.csv(cs_results_ligand,   "11_LR_CommScore/CommScore_LigandDriven.csv",   row.names = FALSE)
write.csv(cs_results_receptor, "11_LR_CommScore/CommScore_ReceptorDriven.csv", row.names = FALSE)
message("  ✓ CommScore_LigandDriven.csv (",   nrow(cs_results_ligand),   " pares)")
message("  ✓ CommScore_ReceptorDriven.csv (", nrow(cs_results_receptor), " pares)")


# ============================================================
# 11) SOMBREADO: distintos tonos del mismo color por gen
# ============================================================
lighten_hex <- function(hex, factor = 0.6) {
  rgb_col <- grDevices::col2rgb(hex) / 255
  rgb_col <- rgb_col + (1 - rgb_col) * factor
  grDevices::rgb(rgb_col[1], rgb_col[2], rgb_col[3])
}

# Paleta de colores MÁXIMAMENTE distinguibles (basada en Kelly's 22 colors
# / Sasha Trubetskoy), pensada para que ningún par de categorías se confunda
# aunque haya muchas.
# Paleta "Red-Blue" (grDevices, incluida en R base) — gradiente continuo
# muestreado en n puntos parejos, buen contraste y sin repetir tonos.
sankey_palette_name <- "Red-Blue"

make_distinct_palette <- function(genes) {
  n <- length(genes)
  if (n == 0) return(setNames(character(0), character(0)))
  cols <- grDevices::hcl.colors(n, palette = sankey_palette_name)
  setNames(cols, genes)
}


# ============================================================
# 12) FUNCIÓN: SANKEY ggalluvial (con sombras por gen + etiquetas repelidas)
# ============================================================
if (!requireNamespace("ggrepel", quietly = TRUE)) {
  tryCatch(install.packages("ggrepel"), error = function(e) message("No se pudo instalar ggrepel: ", e$message))
}

make_lr_sankey <- function(cs_df, shade_gene_col, title, subtitle, out_png, origin_col = NULL,
                           highlight_receptors = NULL, value_col = "CS_Low", color_by = "gene") {
  
  # color_by = "gene"  -> un color distinguible por gen (comportamiento original)
  # color_by = "ratio" -> gradiente continuo según log2(R), más neutro/mutado
  
  # Solo pase bajo (control) por defecto (value_col="CS_Low"); puede
  # graficarse otra columna (ej. "R") pasando value_col="R".
  keep_cols <- unique(c("Ligand_symbol", "Receptor_symbol", value_col, "R"))
  if (!is.null(origin_col) && origin_col %in% colnames(cs_df)) keep_cols <- c(keep_cols, origin_col)
  keep_cols <- intersect(keep_cols, colnames(cs_df))
  
  sankey_long <- cs_df %>%
    dplyr::select(dplyr::all_of(keep_cols))
  colnames(sankey_long)[colnames(sankey_long) == value_col] <- "CS"
  sankey_long <- sankey_long %>%
    dplyr::filter(!is.na(CS), CS > 0) %>%
    dplyr::mutate(CS_visual = sqrt(CS))   # comprime el rango (sqrt, no log) para no
  # distorsionar demasiado la magnitud real
  # flujos chicos sigan siendo visibles
  
  has_origin <- !is.null(origin_col) && origin_col %in% colnames(sankey_long)
  
  if (color_by == "ratio" && "R" %in% colnames(sankey_long)) {
    
    sankey_long <- sankey_long %>%
      dplyr::mutate(log2R = log2(R))
    
    ribbon_layer <- geom_alluvium(aes(fill = log2R), width = 1/6,
                                  alpha = 0.9, color = "grey30", linewidth = 0.15)
    linetype_scale <- NULL
    linewidth_scale <- NULL
    
    # Gradiente diverging MUTADO (menos saturado que un rojo/azul típico),
    # centrado en log2R = 0 (sin diferencia entre High y Low)
    r_range <- range(sankey_long$log2R, na.rm = TRUE)
    fill_scale <- scale_fill_gradient2(
      name = "log2(R)\nHigh/Low",
      low = "#E8A9A6", mid = "grey88", high = "#6E96B3",  # tintes mutados de LOW_COLOR/HIGH_COLOR (antes invertidos)
      midpoint = 0,
      breaks = c(floor(r_range[1]), 0, ceiling(r_range[2])),
      labels = c(paste0("Más en Low\n(", round(2^floor(r_range[1]), 2), "x)"),
                 "Sin cambio",
                 paste0("Más en High\n(", round(2^ceiling(r_range[2]), 2), "x)"))
    )
    
    base_plot <- ggplot(sankey_long,
                        aes(axis1 = Ligand_symbol, axis2 = Receptor_symbol, y = CS_visual)) +
      ribbon_layer +
      geom_stratum(width = 1/6, fill = "grey92", color = "grey30") +
      scale_x_discrete(limits = c("Ligando", "Receptor"), expand = c(.18, .18)) +
      fill_scale +
      labs(title = title,
           subtitle = paste0(subtitle, " (ancho = sqrt(", value_col, "); color = log2(R) High/Low)"),
           y = paste0("sqrt(", value_col, ")")) +
      theme_minimal(base_size = 13) +
      theme(axis.text.y = element_blank(), panel.grid = element_blank(),
            legend.position = "right")
    
  } else {
    
    gene_order <- sankey_long %>%
      dplyr::group_by(.data[[shade_gene_col]]) %>%
      dplyr::summarise(tot = sum(CS), .groups = "drop") %>%
      dplyr::arrange(desc(tot)) %>%
      dplyr::pull(.data[[shade_gene_col]])
    
    pal_gene <- make_distinct_palette(gene_order)
    
    sankey_long <- sankey_long %>%
      dplyr::mutate(gene_color = pal_gene[.data[[shade_gene_col]]])
    
    if (!is.null(highlight_receptors) && identical(highlight_receptors, "auto_smallest2")) {
      receptor_totals <- sankey_long %>%
        dplyr::group_by(Receptor_symbol) %>%
        dplyr::summarise(tot = sum(CS_visual), .groups = "drop") %>%
        dplyr::arrange(tot)
      highlight_receptors <- utils::head(receptor_totals$Receptor_symbol, 2)
      message("  Auto-detectados como los 2 receptores más chicos (relleno mostaza): ",
              paste(highlight_receptors, collapse = ", "))
    }
    do_highlight <- !is.null(highlight_receptors)
    
    # En vez de usar el color por gen, sobreescribimos el RELLENO completo
    # de las bandas que llegan a los receptores destacados con un color
    # de alto contraste (mostaza), en vez de tocar el borde.
    highlight_fill_colour <- "#D4AC0D"
    sankey_long <- sankey_long %>%
      dplyr::mutate(.fill_key = if (do_highlight) {
        ifelse(Receptor_symbol %in% highlight_receptors,
               paste0("HILITE::", Receptor_symbol),
               as.character(.data[[shade_gene_col]]))
      } else {
        as.character(.data[[shade_gene_col]])
      })
    
    flow_pal <- setNames(sankey_long$gene_color, as.character(sankey_long[[shade_gene_col]]))
    flow_pal <- flow_pal[!duplicated(names(flow_pal))]
    if (do_highlight) {
      hilite_keys <- unique(sankey_long$.fill_key[grepl("^HILITE::", sankey_long$.fill_key)])
      flow_pal <- c(flow_pal, setNames(rep(highlight_fill_colour, length(hilite_keys)), hilite_keys))
    }
    
    ribbon_layer <- geom_alluvium(aes(fill = .fill_key), width = 1/6,
                                  alpha = 0.9, color = "grey30", linewidth = 0.15)
    
    base_plot <- ggplot(sankey_long,
                        aes(axis1 = Ligand_symbol, axis2 = Receptor_symbol, y = CS_visual)) +
      ribbon_layer +
      geom_stratum(width = 1/6, fill = "grey92", color = "grey30") +
      scale_x_discrete(limits = c("Ligando", "Receptor"), expand = c(.18, .18)) +
      scale_fill_manual(values = flow_pal, guide = "none") +
      labs(title = title,
           subtitle = paste0(subtitle, " (ancho = sqrt(", value_col, ") para visibilidad; valores reales en el CSV)"),
           y = paste0("sqrt(", value_col, ")")) +
      theme_minimal(base_size = 13) +
      theme(axis.text.y = element_blank(), panel.grid = element_blank(),
            legend.position = "none")
  }
  
  n_labels <- length(unique(c(sankey_long$Ligand_symbol, sankey_long$Receptor_symbol))) + 1
  plot_height <- max(8, n_labels * 1.0)
  
  # Genes "encontrados" = tienen su propia fila en la tabla curada
  # (vienen realmente del cruce CIFS x secretados). Ya no se muestran
  # etiquetas en la figura -- se agregan manualmente en PowerPoint.
  found_genes <- unique(lr_annotation$SYMBOL)
  
  message("  Ligandos en este Sankey: ", paste(unique(sankey_long$Ligand_symbol), collapse = ", "))
  message("  Receptores en este Sankey: ", paste(unique(sankey_long$Receptor_symbol), collapse = ", "))
  
  p <- base_plot
  
  ggsave(out_png, p, width = if (color_by == "ratio") 11 else 9,
         height = plot_height + (if (has_origin) 0.8 else 0),
         dpi = 300, limitsize = FALSE)
  message("  ✓ ", out_png, "  (altura=", round(plot_height, 1), "in)")
  invisible(p)
}

message("── Generando Sankey A: Ligandos secretados -> Receptores predichos ──")
make_lr_sankey(
  cs_results_ligand, shade_gene_col = "Ligand_symbol",
  title = "Comunicación LLC1: Ligandos secretados -> Receptores predichos",
  subtitle = "Evidencia desde el ligando (Ligand/DAMP -> Predicted_Partner). Solo pase bajo (control). Ancho = CS",
  out_png = "11_LR_CommScore/Sankey_A_LigandDriven.png"
)

message("── Generando Sankey B: Receptores -> Ligandos predichos ──")
make_lr_sankey(
  cs_results_receptor, shade_gene_col = "Receptor_symbol",
  title = "Comunicación LLC1: Receptores -> Ligandos predichos",
  subtitle = "Evidencia desde el receptor (Receptor -> Predicted_Partner). Solo pase bajo (control). Ancho = CS",
  out_png = "11_LR_CommScore/Sankey_B_ReceptorDriven.png"
)


# ============================================================
# 13) SANKEY — networkD3 (interactivo, HTML) — solo pase bajo
# ============================================================
make_lr_sankey_html <- function(cs_df, out_html) {
  cs_df <- cs_df %>% dplyr::filter(!is.na(CS_Low), CS_Low > 0)
  
  nodes <- data.frame(name = unique(c(cs_df$Ligand_symbol, cs_df$Receptor_symbol)))
  
  links_lr <- cs_df %>%
    dplyr::transmute(source = Ligand_symbol, target = Receptor_symbol, value = CS_Low)
  
  links_all <- links_lr %>%
    dplyr::mutate(source_id = match(source, nodes$name) - 1,
                  target_id = match(target, nodes$name) - 1)
  
  sankey_html <- sankeyNetwork(
    Links = links_all, Nodes = nodes,
    Source = "source_id", Target = "target_id", Value = "value",
    NodeID = "name", fontSize = 14, nodeWidth = 25
  )
  htmlwidgets::saveWidget(sankey_html, out_html)
  message("  ✓ ", out_html)
}

message("── Generando Sankeys interactivos (networkD3) ──")
make_lr_sankey_html(cs_results_ligand,   "11_LR_CommScore/Sankey_A_LigandDriven_interactive.html")
make_lr_sankey_html(cs_results_receptor, "11_LR_CommScore/Sankey_B_ReceptorDriven_interactive.html")

# ============================================================
# 14) EXPORTAR FORMATO SANKEYMATIC (alternativa web, sankeymatic.com)
#     solo pase bajo, 2 ejes: Ligando -> Receptor
# ============================================================
export_sankeymatic <- function(cs_df, out_txt) {
  df <- cs_df %>% dplyr::filter(!is.na(CS_Low), CS_Low > 0) %>% dplyr::arrange(desc(CS_Low))
  
  lines <- sprintf("%s [%.2f] %s", df$Ligand_symbol, df$CS_Low, df$Receptor_symbol)
  lines <- unique(lines)
  writeLines(lines, out_txt)
  message("  ✓ ", out_txt, " (pega este contenido en sankeymatic.com/build)")
}

message("── Exportando formato SankeyMATIC (respaldo web) ──")
export_sankeymatic(cs_results_ligand,   "11_LR_CommScore/SankeyMATIC_LigandDriven.txt")
export_sankeymatic(cs_results_receptor, "11_LR_CommScore/SankeyMATIC_ReceptorDriven.txt")
message("\n", strrep("=", 60))
message(" LISTO — revisa 11_LR_CommScore/:")
message("   Tabla_curada_LigandoReceptor_EDITABLE.xlsx  <- EDITA ESTO PRIMERO")

# ============================================================
# 15) SANKEY COMBINADO — SOLO CONEXIONES VALIDADAS (Confidence Medium/High)
#     Une lo mejor de Sankey A y B en una sola figura limpia,
#     descartando los placeholders de baja confianza.
# ============================================================
message("── Generando Sankey combinado (solo Confidence Medium/High) ──")

# Marcamos, para cada par, de qué lado vino la evidencia real ("encontrado")
# y cuál lado fue la pareja predicha por literatura:
#   - "Ligando encontrado"  = el ligando es tu hit real (CIFS x secretados);
#                             el receptor fue predicho para ese ligando
#   - "Receptor encontrado" = el receptor es tu hit real; el ligando fue
#                             predicho para ese receptor
#   - "Ambos confirmados"   = la misma pareja aparece desde AMBAS direcciones
#                             (mayor confianza: cada gen valida al otro)
pld <- pairs_ligand_driven   %>% dplyr::mutate(.origin = "Ligando encontrado")
prd <- pairs_receptor_driven %>% dplyr::mutate(.origin = "Receptor encontrado")

both_confirmed <- dplyr::inner_join(
  pld %>% dplyr::select(Ligand_symbol, Receptor_symbol),
  prd %>% dplyr::select(Ligand_symbol, Receptor_symbol),
  by = c("Ligand_symbol", "Receptor_symbol")
)

pairs_validated <- dplyr::bind_rows(pld, prd) %>%
  dplyr::filter(Confidence %in% c("High", "Medium")) %>%
  dplyr::mutate(
    .origin = dplyr::if_else(
      paste(Ligand_symbol, Receptor_symbol) %in% paste(both_confirmed$Ligand_symbol, both_confirmed$Receptor_symbol),
      "Ambos confirmados", .origin
    )
  ) %>%
  dplyr::distinct(Ligand_symbol, Receptor_symbol, .keep_all = TRUE)

message("  Pares validados (Medium/High): ", nrow(pairs_validated))
message("  Por origen: ", paste(names(table(pairs_validated$.origin)), table(pairs_validated$.origin), sep = "=", collapse = ", "))

cs_results_validated <- compute_cs(pairs_validated)
write.csv(cs_results_validated, "11_LR_CommScore/CommScore_Validated.csv", row.names = FALSE)

make_lr_sankey(
  cs_results_validated, shade_gene_col = "Ligand_symbol",
  title = "Comunicación LLC1: red validada (confianza Media/Alta)",
  subtitle = "Solo pares con soporte de literatura razonable (excluye placeholders). Solo pase bajo (control).",
  out_png = "11_LR_CommScore/Sankey_C_Validated.png",
  origin_col = ".origin",
  highlight_receptors = "auto_smallest2"
)
message("   Sankey_C_Validated.png  <- la más honesta para el paper")

message("── Generando Sankey D: basado en el RATIO R (no en CS) ──")
make_lr_sankey(
  cs_results_validated, shade_gene_col = "Ligand_symbol",
  title = "Comunicación LLC1: red validada, ponderada por RATIO (High/Low)",
  subtitle = "Ancho = ratio R = CS_High/CS_Low (no el CS absoluto). Pares con confianza Media/Alta.",
  out_png = "11_LR_CommScore/Sankey_D_Ratio.png",
  origin_col = ".origin",
  highlight_receptors = NULL,
  value_col = "R",
  color_by = "ratio"
)
message("   Sankey_D_Ratio.png  <- misma red, pero el ancho representa el ratio, no el CS")
message("   CommScore_LigandDriven.csv / CommScore_ReceptorDriven.csv")
message("   Sankey_A_LigandDriven.png / Sankey_B_ReceptorDriven.png")
message("   Sankey_A_LigandDriven_interactive.html / Sankey_B_ReceptorDriven_interactive.html")
message(strrep("=", 60))


# ============================================================
# 16) FIGURA SUPLEMENTARIA: RATIO R (CS_High / CS_Low) — lollipop
#     Para los pares validados (Confidence Medium/High)
# ============================================================
message("── Generando figura suplementaria de ratio R ───────────")

r_plot_df <- cs_results_validated %>%
  dplyr::mutate(
    pair_label = paste0(Ligand_symbol, " → ", Receptor_symbol),
    log2R = log2(R),
    direction = ifelse(log2R < 0, "Mayor en Low (control)", "Mayor en High (tratamiento)")
  ) %>%
  dplyr::arrange(log2R) %>%
  dplyr::mutate(pair_label = factor(pair_label, levels = pair_label))

p_ratio <- ggplot(r_plot_df, aes(x = log2R, y = pair_label, color = direction)) +
  geom_segment(aes(x = 0, xend = log2R, y = pair_label, yend = pair_label), linewidth = 1) +
  geom_point(size = 4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c("Mayor en Low (control)" = LOW_COLOR,
                                "Mayor en High (tratamiento)" = HIGH_COLOR)) +
  labs(title = "Ratio de Communication Score: High / Low",
       subtitle = "log2(R) < 0 = mayor comunicación en pase bajo (control)",
       x = "log2(R) = log2(CS_High / CS_Low)", y = NULL, color = NULL) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

ggsave("11_LR_CommScore/Suplementaria_RatioR_Validated.png", p_ratio,
       width = 9, height = max(4, nrow(r_plot_df) * 0.5), dpi = 300)

write.csv(r_plot_df %>% dplyr::select(pair_label, CS_Low, CS_High, R, log2R, Confidence),
          "11_LR_CommScore/Suplementaria_RatioR_Validated.csv", row.names = FALSE)

message("  ✓ Suplementaria_RatioR_Validated.png / .csv")
