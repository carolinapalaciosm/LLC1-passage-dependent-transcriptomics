# ---------------------------------------------------------------------------
# Supplementary Tables S1-S4, Datasets S1, and Figures S2B,C, S4 and S5.
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(officer); library(openxlsx); library(ggplot2); library(DESeq2) })
WD  <- "/path/to/LLC1_Validacion_Final"
OUT <- "/path/to/output/Supplementary"
dir.create(OUT, showWarnings = FALSE)
setwd(WD)
COL <- c(LP = "#EC817D", HP = "#1F6B9E")
LPs <- c("S4LP", "S5LP", "S6LP"); HPs <- c("S1HP", "S2HP", "S3HP")
rc <- function(f) read.csv(f, check.names = FALSE)

# ------------------------------------------------------------------ data
res  <- rc("OUTPUT_LLC1_REANALYSIS/00_QC/DESeq2_mapped_and_deduplicated.csv")
full <- rc("02_DESeq2_Results/DESeq2_results_High_vs_Low_full.csv")
tpm  <- rc("OUTPUT_LLC1_AUTOCRINE_LR_REANALYSIS/01_TPM/TPM_summary_LP_HP_and_per_sample.csv")
cnt  <- read.delim("counts_LLC_limpio.csv", check.names = FALSE)

lookup <- function(genes, category) {
  do.call(rbind, lapply(genes, function(g) {
    r <- res[res$gene_symbol == g, ][1, ]; t <- tpm[tpm$symbol_upper == toupper(g), ][1, ]
    data.frame(Category = category, Gene = g,
               `Mean TPM LP` = round(t$mean_TPM_LP, 2), `Mean TPM HP` = round(t$mean_TPM_HP, 2),
               `log2FC (HP vs LP)` = round(r$log2FoldChange, 3),
               `Adjusted P` = signif(r$padj, 3),
               `DE (adj. P < 0.05, |log2FC| >= 0.5)` = ifelse(is.na(r$padj), "Not detected (removed by low-count filter)",
                   ifelse(r$padj < 0.05 & abs(r$log2FoldChange) >= 0.5, ifelse(r$log2FoldChange > 0, "Higher in HP", "Higher in LP"), "No")),
               check.names = FALSE)
  }))
}

# ------------------------------------------------------------------ Table S3
S3 <- rbind(
  lookup(c("Canx", "Calr", "Sec61b", "Rtn4", "Atl3", "Ckap4", "Hspa5", "Pdia3"), "ER structure / ER markers"),
  lookup(c("Dnm1l", "Fis1", "Mff", "Mfn1", "Mfn2", "Opa1"), "Mitochondrial dynamics"),
  lookup(c("Ppargc1a", "Ppargc1b", "Tfam", "Nrf1", "Esrra"), "Mitochondrial biogenesis"),
  lookup(c("Bcl2", "Bcl2l1", "Mcl1", "Bax", "Bak1", "Bad", "Bid", "Bbc3", "Pmaip1"), "BCL-2 family"))
# mtDNA-encoded read fraction
mt_ids <- sprintf("ENSMUSG%011d", 64336:64372)   # the 37 mouse mtDNA-encoded genes (chrM)
mt_ids <- intersect(mt_ids, cnt$Geneid)
lib <- colSums(cnt[, c(LPs, HPs)])
mtf <- colSums(cnt[cnt$Geneid %in% mt_ids, c(LPs, HPs)]) / lib * 100
mt_tab <- data.frame(Sample = names(mtf), Group = ifelse(names(mtf) %in% LPs, "LP", "HP"),
                     `Library size (reads)` = as.numeric(lib), `mtDNA-encoded reads (%)` = round(as.numeric(mtf), 2), check.names = FALSE)
mt_test <- t.test(mtf[HPs], mtf[LPs])
cat("mt genes:", length(mt_ids), " mean LP", mean(mtf[LPs]), " HP", mean(mtf[HPs]), " p", mt_test$p.value, "\n")

# ------------------------------------------------------------------ Table S4
S4 <- rbind(
  lookup(c("Pthlh", "Hspa1a", "Hspa1b", "Hsp90aa1", "Il6", "Lif", "Tnf", "Tnfsf12", "Gdf15", "Inhba", "Mstn"), "Tumor-derived mediator"),
  lookup(c("Lifr", "Il6st", "Il6ra", "Tnfrsf12a", "Tlr4"), "Receptor"))

# ------------------------------------------------------------------ Table S2 (replication)
S2 <- data.frame(check.names = FALSE,
 Assay = c("RNA-seq", "Cell area by growth phase", "Rounded / adherent area fraction", "Confocal: nucleus, ER, F-actin",
           "Confocal: mitochondria", "Flow cytometry (viability, cell cycle)", "alamarBlue", "Fluo-4 + ATP", "Fluo-4 + FCCP", "Rhod-2 + FCCP"),
 `Observational unit` = c("RNA sample (one per flask)", "Individual cell", "Microscopic field", "Individual cell (integrated Z-stack)",
           "Individual cell (integrated Z-stack)", "Cell suspension (events per preparation)", "Well", "Individual cell (photomultiplier)",
           "Individual cell (photomultiplier)", "Individual cell, before and after FCCP"),
 `n LP` = c("3", "30 per phase", "8 (4 per phase, phases 3-4)", "34", "13", "[verify]", "[verify]", "10", "6", "23"),
 `n HP` = c("3", "40 per phase", "8 (4 per phase, phases 3-4)", "21", "11", "[verify]", "[verify]", "8", "9", "15"),
 `Passages` = c("LP P4-P6; HP P10-P14", "LP P4-P6; HP P10-P14", "LP P4-P6; HP P10-P14", "LP P4-P6; HP P10-P14", "LP P4-P6; HP P10-P14",
                "LP P4-P6; HP P10-P14", "LP P4-P6; HP P10-P14", "LP P4-P6; HP P10-P15", "LP P4-P6; HP P10-P15", "LP P4-P6; HP P10-P15"),
 `Biological replication / independence` = c("Independent culture flasks from a common parental stock",
   "Separate wells of a six-well plate per passage group; within-plate observations", "Separate wells of the corresponding plate; within-plate observations",
   "Five coverslips per passage group; cells within coverslips are not independent", "Separate coverslips; cells within coverslips are not independent",
   "[number of independent preparations]", "[number of wells and independent experiments]", "Independent plates for ATP and FCCP; [number of preparations]",
   "Independent plates; [number of preparations]", "[number of preparations]; before/after values from the same cells"),
 `Statistical test` = c("DESeq2 Wald test, Benjamini-Hochberg; GSEA (fgsea)", "Student's t or Mann-Whitney U (exploratory)", "Welch's t-test (exploratory)",
   "Student's t or Mann-Whitney U (exploratory)", "Student's t or Mann-Whitney U (exploratory)", "Student's t or Mann-Whitney U", "Student's t or Mann-Whitney U",
   "Student's t or Mann-Whitney U per peak (exploratory)", "Student's t or Mann-Whitney U per peak (exploratory)", "Welch's t-test LP vs HP (before and after FCCP); paired t-test before vs after"))

# ------------------------------------------------------------------ Table S1 (literature audit template)
NR <- "Not reported"
S1 <- data.frame(check.names = FALSE,
 Study = c("Talbert et al., 2019 (Cell Rep)", "Brown et al., 2018 (J Cachexia Sarcopenia Muscle)", "He et al., 2013 (J Clin Invest)",
           "Chiappalupi et al., 2020 (J Cachexia Sarcopenia Muscle)", "Zhang et al., 2017 (Sci Rep)", "Zhang et al., 2017 (Nat Commun)",
           "Alves et al., 2022 (Front Physiol)", "Xu et al., 2022 (Am J Cancer Res)", "Kir et al., 2014 (Nature)", "Johnston et al., 2015 (Cell)"),
 `LLC source / authentication` = c("National Cancer Institute (Key Resources table); authentication NR", NR,
   "NR (model 'previously described', Tanaka et al. 2009)", NR, "National Cancer Institute, Frederick, MD; authentication NR",
   "National Cancer Institute, Frederick, MD; authentication NR", "ATCC (catalog number NR); authentication NR",
   "ATCC CRL-1642; authentication NR", "NR (parental cells and subclones)", "European Collection of Cell Cultures (ECACC); catalog number NR"),
 `Passage number` = c(NR, NR, NR, NR, NR, NR, "Single-cell clones used at the second passage after cloning; parental passage NR",
   "Parental passage NR; subclones passaged 5–8 times", NR, NR),
 `Medium / glucose / serum` = c(NR, "DMEM, 10% FBS, 1% P/S (conditioned medium); glucose NR", NR, "High-glucose DMEM, 10% FBS, P/S",
   NR, "DMEM or RPMI 1640 with 10% FBS (not assigned to LLC); glucose NR", "DMEM, 10% FBS, 1% P/S; glucose NR",
   "DMEM-based medium, 10% heat-inactivated FBS, 1% P/S/glutamine; glucose NR", "DMEM, 10% FBS, P/S; glucose NR", "DMEM; serum NR (0.5% FCS for Fn14 assay); glucose NR"),
 `Confluence / split ratio` = c(NR, "Grown to 100% confluence (conditioned medium); split ratio NR", NR, NR,
   "NR (conditioned medium from 48-h cultures)", "NR (conditioned medium from 48-h cultures)", "50% confluence for conditioned medium; split ratio NR",
   "Passaged twice weekly; confluence and split ratio NR", "~33% confluence at seeding for 24-h conditioned medium; split ratio NR", NR),
 Mycoplasma = c(NR, NR, NR, NR, NR, "Stated mycoplasma-free; method NR", NR, "MycoAlert (Lonza)", NR, NR),
 `Cells injected / site / host` = c("5 × 10^5 cells, intramuscular (right gluteus); male C57BL/6J; age NR",
   "1 × 10^6 cells, s.c. hind flank; male C57BL/6J, 8 weeks", NR, "1 × 10^6 cells, s.c. hind flank; C57BL/6 WT and Ager-/-, 10 weeks; sex NR",
   "5 × 10^1 cells as published (typographical error cannot be excluded); s.c. right flank; male C57BL/6 or TLR4-/-, 7 weeks",
   "1 × 10^6 cells, s.c. right flank; male C57BL/6, 7 weeks", "10^5 cells, s.c.; male C57BL/6, 12 weeks",
   "1 × 10^6 cells, s.c. right flank; female C57BL/6N, 6–8 weeks", "5 × 10^6 cells, s.c. flank",
   "Not used in vivo (C26 used for in vivo studies)"),
 `Main outcome` = c("Euthanasia at day 21 (tumor volume or >20% weight-loss criteria); muscle transcriptome",
   "~40% lower muscle cross-sectional area at 4 weeks", "Pax7 elevation in LLC-bearing muscle; no numeric LLC weight data in text",
   "Day 25: ~25% body, ~70% fat and ~34% TA mass loss; 60% mortality at day 25",
   "Muscle wasting at day 21 (body/muscle mass, grip strength); prevented in TLR4-/- mice",
   "Cachexia monitored by body weight to day 21; serum Hsp70/Hsp90 ~3–4-fold higher; no PTHrP release by LLC cells, discrepancy with Kir et al. attributed to LLC sub-strains",
   "Parental LLC reduced body and muscle mass; attenuated with clone #10 at similar tumor growth",
   "Tumor growth differed among subclones; cachexia NR",
   "Tumor-derived PTHrP drove adipose browning and loss of muscle mass and strength; prevented by PTHrP neutralization",
   "LLC used only for in vitro Fn14 expression (compared with C26)"))

# ------------------------------------------------------------------ Figures
theme_p <- theme_classic(base_size = 11) + theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11))
# S2B/C: adherent and total confluence per field
cf <- rc("OUTPUT_Confluencia_Manual/datos_confluencia_completos.csv"); cf$Group <- factor(cf$Condicion, levels = c("LP", "HP"))
tt <- rc("OUTPUT_Confluencia_Manual/ttest_pooled_F3_F4.csv")
bx <- function(var, lab, title) {
  p <- tt$p[tt$Metrica == var]
  ggplot(cf, aes(Group, .data[[var]], fill = Group)) + geom_boxplot(width = 0.55, outlier.shape = NA) +
    geom_jitter(width = 0.08, shape = 18, size = 2.5) + scale_fill_manual(values = COL) +
    annotate("text", x = 1.5, y = max(cf[[var]]) * 1.06, label = sprintf("P = %.3f", p), size = 3.5) +
    labs(x = NULL, y = lab, title = title) + theme_p }
g2b <- bx("PctAreaAdherida", "Adherent area (% of field)", "B  Adherent area, phases 3-4")
g2c <- bx("PctConfluenciaTotal", "Total confluence (% of field)", "C  Total confluence, phases 3-4")
png(file.path(OUT, "FigS2BC_adherent_confluence.png"), width = 7, height = 3.6, units = "in", res = 300)
gridExtra_ok <- requireNamespace("gridExtra", quietly = TRUE)
if (gridExtra_ok) gridExtra::grid.arrange(g2b, g2c, ncol = 2) else { print(g2b) }
dev.off()

# S4: all expressed receptor-validated pairs
lr <- rc("OUTPUT_LLC1_AUTOCRINE_LR_REANALYSIS/10_AllExpressed_Crosstalk/All_expressed_LR_pairs_ranked_by_DeltaCS.csv")
tc <- function(x) paste0(substr(x, 1, 1), tolower(substring(x, 2)))
lr$Ligand <- paste0(lr$gene_symbol, ifelse(lr$is_passage_significant, "*", ""))
lr$Receptor <- sapply(strsplit(lr$receptor_label, "_"), function(v) paste(tc(v), collapse = "/"))
lr$Ligand <- factor(lr$Ligand, levels = unique(lr$Ligand[order(-ave(lr$mean_CS, lr$Ligand, FUN = max))]))
lr$Receptor <- factor(lr$Receptor, levels = rev(unique(lr$Receptor[order(lr$Ligand)])))
lim <- max(abs(lr$Delta_CS_log2))
g4 <- ggplot(lr, aes(Ligand, Receptor, size = mean_CS, fill = Delta_CS_log2)) + geom_point(shape = 21, colour = "grey30") +
  scale_fill_gradient2(low = COL["LP"], mid = "grey92", high = COL["HP"], midpoint = 0, limits = c(-lim, lim), name = "log2(CS HP / CS LP)") +
  scale_size_area(max_size = 9, name = "Mean CS") + labs(x = "Ligand (* differentially expressed)", y = "Receptor") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), axis.text.y = element_text(face = "italic"))
ggsave(file.path(OUT, "FigS4_ligand_receptor.png"), g4, width = 7, height = 7.5, dpi = 300)

# S5: RNA-seq QC
dds <- readRDS("VALIDACION_FINAL/dds_DESeq2.rds")
vs <- assay(vst(dds, blind = TRUE)); vs <- vs[, c(LPs, HPs)]
cm <- cor(vs); saveRDS(min(cm), "/path/to/work/rmin.rds");cmd <- as.data.frame(as.table(cm)); names(cmd) <- c("A", "B", "r")
cmd$A <- factor(cmd$A, levels = c(LPs, HPs)); cmd$B <- factor(cmd$B, levels = rev(c(LPs, HPs)))
libd <- data.frame(Sample = factor(names(lib), levels = c(LPs, HPs)), M = lib / 1e6, Group = factor(ifelse(names(lib) %in% LPs, "LP", "HP"), levels = c("LP", "HP")))
mtd <- data.frame(Sample = factor(names(mtf), levels = c(LPs, HPs)), P = mtf, Group = libd$Group)
gA <- ggplot(libd, aes(Sample, M, fill = Group)) + geom_col(colour = "black", width = 0.7) + scale_fill_manual(values = COL) +
  labs(x = NULL, y = "Assigned reads (millions)", title = "A  Library size") + theme_p + theme(axis.text.x = element_text(angle = 45, hjust = 1))
gB <- ggplot(cmd, aes(A, B, fill = r)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.3f", r)), size = 2.6) +
  scale_fill_gradient(low = "white", high = "#4A4A4A", name = "Pearson r") + labs(x = NULL, y = NULL, title = "B  Sample correlation (VST)") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(face = "bold", size = 11), legend.position = "right")
gC <- ggplot(mtd, aes(Sample, P, fill = Group)) + geom_col(colour = "black", width = 0.7) + scale_fill_manual(values = COL) +
  labs(x = NULL, y = "mtDNA-encoded reads (%)", title = "C  Mitochondrial-genome reads") + theme_p + theme(axis.text.x = element_text(angle = 45, hjust = 1))
png(file.path(OUT, "FigS5_RNAseq_QC.png"), width = 10, height = 3.6, units = "in", res = 300)
if (gridExtra_ok) gridExtra::grid.arrange(gA, gB, gC, ncol = 3, widths = c(1, 1.35, 1)) else print(gA)
dev.off()

# ------------------------------------------------------------------ Excel: Tables S1-S4
hs <- createStyle(textDecoration = "bold", fgFill = "#E8E8E8", border = "Bottom", wrapText = TRUE)
add <- function(wb, name, df, title = NULL) {
  addWorksheet(wb, name); r0 <- 1
  if (!is.null(title)) { writeData(wb, name, title, startRow = 1); addStyle(wb, name, createStyle(textDecoration = "bold"), 1, 1); r0 <- 3 }
  writeData(wb, name, df, startRow = r0, headerStyle = hs); freezePane(wb, name, firstActiveRow = r0 + 1)
  setColWidths(wb, name, 1:ncol(df), widths = pmin(pmax(nchar(names(df)) + 2, 12), 45))
}
wb <- createWorkbook()
add(wb, "Table S1", S1, "Table S1. Literature audit of passage and culture reporting in LLC-based cachexia studies cited in the main text. NR, not reported in the Methods; P/S, penicillin/streptomycin; s.c., subcutaneous.")
add(wb, "Table S2", S2, "Table S2. Experimental design and replication structure for each assay.")
add(wb, "Table S3", S3, "Table S3. Selected ER, mitochondrial dynamics, biogenesis and BCL-2 family genes. TPM, transcripts per million; log2FC, HP versus LP (DESeq2).")
writeData(wb, "Table S3", "Mitochondrial-genome-encoded read fraction per sample", startRow = nrow(S3) + 6)
writeData(wb, "Table S3", mt_tab, startRow = nrow(S3) + 7, headerStyle = hs)
writeData(wb, "Table S3", sprintf("Mean LP = %.2f%%, mean HP = %.2f%%; Welch's t-test P = %.3f (n = 3 flasks per group).",
                                  mean(mtf[LPs]), mean(mtf[HPs]), mt_test$p.value), startRow = nrow(S3) + 15)
add(wb, "Table S4", S4, "Table S4. Established cachexia-related mediators and receptors, reported irrespective of significance.")
saveWorkbook(wb, file.path(OUT, "Tables_S1-S4_LLC1.xlsx"), overwrite = TRUE)

# ------------------------------------------------------------------ Excel: Dataset S1
heat <- do.call(dplyr::bind_rows, lapply(list.files("OUTPUT_LLC1_REANALYSIS/05_Heatmaps", "justification.csv$", full.names = TRUE), rc))
cifs <- rc("CIFS_TRIPLE_combined_human.csv")
sheets <- list(
  "01_DESeq2_full" = full,
  "02_GSEA_GO_BP" = rc("OUTPUT_LLC1_REANALYSIS/01_GSEA_GO/GSEA_GO_full.csv"),
  "03_GSEA_Reactome" = rc("OUTPUT_LLC1_REANALYSIS/02_GSEA_Reactome/GSEA_Reactome_full.csv"),
  "04_Themed_GSEA" = rc("OUTPUT_LLC1_REANALYSIS/03_Concordance/themed_GSEA_results.csv"),
  "05_Theme_summary" = rc("OUTPUT_LLC1_REANALYSIS/03_Concordance/theme_summary.csv"),
  "06_LeadingEdge_candidates" = rc("OUTPUT_LLC1_REANALYSIS/04_LeadingEdge/leading_edge_ranked_candidates.csv"),
  "07_Priority_gene_lists" = rc("OUTPUT_LLC1_REANALYSIS/04_LeadingEdge/a_priori_biological_gene_list_EDIT_BEFORE_FINAL.csv"),
  "08_Heatmap_gene_selection" = heat,
  "09_CellState_signatures" = rc("OUTPUT_Figura7_corregida/FINAL_Fig7A_table.csv"),
  "10_CellState_heatmap_genes" = rc("OUTPUT_Figura7_corregida/FINAL_Fig7B_genes.csv"),
  "11_Panel_sources" = cifs,
  "12_Panel_DE_genes" = rc("OUTPUT_Figura6_CIFS/FINAL_Fig6_CIFS_genes.csv"),
  "13_Panel_GSEA_category" = rc("OUTPUT_Figura6_CIFS/FINAL_Fig6_CIFS_GSEA_by_category.csv"),
  "14_Secretome_catalog" = rc("OUTPUT_LLC1_REANALYSIS/06_Secretome/all_145_catalog_intersected.csv"),
  "15_LR_scores" = lr[, setdiff(names(lr), c("Ligand", "Receptor"))],
  "16_LR_excluded" = rc("OUTPUT_LLC1_AUTOCRINE_LR_REANALYSIS/04_LR_Curated/Excluded_Interactions_With_Reasons.csv"),
  "17_LR_TPM_sensitivity" = rc("OUTPUT_LLC1_AUTOCRINE_LR_REANALYSIS/08_SupplementaryTables/Receptor_TPM_threshold_sensitivity.csv"),
  "18_TPM" = tpm,
  "19_Sequencing_QC" = mt_tab,
  "20_Morphology_fields" = rc("OUTPUT_Confluencia_Manual/datos_confluencia_completos.csv"))
readme <- data.frame(Sheet = names(sheets), Content = c(
  "DESeq2 results, HP versus LP (positive log2FoldChange = higher in HP); all tested genes.",
  "GSEA (fgseaMultilevel) of GO Biological Process gene sets; genes ranked by DESeq2 Wald statistic. Includes leading edge.",
  "GSEA of Reactome gene sets; genes ranked by DESeq2 Wald statistic. Includes leading edge.",
  "GO BP and Reactome gene sets assigned to biological themes by pathway-name rules.",
  "Number of significant gene sets and best gene set per theme and collection.",
  "Leading-edge genes per theme with frequency, priority flag and selection rule.",
  "Curated biological-priority gene lists used for heatmap gene selection (defined during reanalysis, not preregistered).",
  "Genes displayed in heatmaps (Figs 2-5) with selection rationale.",
  "Cell-state signatures (Fig. 7A): MSigDB gene set, NES and adjusted P (genes ranked by log2 fold change).",
  "Genes displayed in Fig. 7B with log2 fold change and adjusted P.",
  "Source list of the extracellular signaling / cachexia-inducing factor panel (human symbols, sources, category).",
  "Panel genes shown in Fig. 6 with category, log2 fold change and adjusted P.",
  "Category-level GSEA of the panel (Fig. 6B).",
  "Secretome-associated catalog (145 genes) intersected with DESeq2 results; annotations and ligand eligibility.",
  "Receptor-validated ligand-receptor pairs (OmniPath) with TPM, group and per-sample communication scores and Delta CS (Fig. S4).",
  "Interactions excluded from scoring, with reasons.",
  "Sensitivity of the number of retained interactions to the receptor TPM threshold.",
  "TPM per sample and group means/SD (gene lengths from Ensembl release 79 exonic unions).",
  "Library size and mitochondrial-genome-encoded read fraction per sample.",
  "Field-level morphology measurements at growth phases 3 and 4 (Fig. 2C, Fig. S2)."))
wb2 <- createWorkbook(); add(wb2, "README", readme, "Dataset S1. Supporting data for the LLC1 passage study. LP, low passage (P4-P6); HP, high passage (P10-P14).")
for (n in names(sheets)) add(wb2, n, sheets[[n]])
saveWorkbook(wb2, file.path(OUT, "Dataset_S1_LLC1.xlsx"), overwrite = TRUE)

saveRDS(list(S1 = S1, S2 = S2, S3 = S3, S4 = S4, mt_tab = mt_tab, mtf = mtf, mt_p = mt_test$p.value, readme = readme),
        "/path/to/work/supp_objs.rds")
cat("gridExtra:", gridExtra_ok, "\nDone\n")
print(S3); print(S4)
