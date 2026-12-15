# ---------------------------------------------------------------------------
# Step 2. Reanalysis behind the figures of the submitted manuscript:
# GO Biological Process and Reactome GSEA ranked by the signed Wald statistic,
# leading-edge gene selection, expanded secretome catalogue and the autocrine
# ligand-receptor analysis. Writes OUTPUT_LLC1_REANALYSIS/ and
# OUTPUT_LLC1_AUTOCRINE_LR_REANALYSIS/.
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

#!/usr/bin/env Rscript
# LLC1 | REANALYSIS v3.0 | 2026-11-14
# GO BP + Reactome, biological leading-edge review, expanded secretome, LP/HP lollipop plots
# NON-DESTRUCTIVE: writes only under OUT_DIR.
# Original source filenames (from LLC1_Master_Transcriptomics_Pipeline(1).R):
#   counts_LLC.csv and Factors.csv (semicolon-delimited read.csv2);
#   02_DESeq2_Results/DESeq2_results_High_vs_Low_full.csv.
#   Optional validated saved object: VALIDACION_FINAL/dds_DESeq2.rds.
# No external VST file required: VST is computed from the validated dds.
# If dds RDS is missing, count matrix + Factors.csv can recreate dds
# using the SAME filter and contrast as the historical pipeline.
# Requires catalog CSV alongside script or in the working directory.
# Original DESeq2 result CSV is preferred and is NOT overwritten.
options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(readr)
  library(tibble); library(stringr); library(msigdbr); library(fgsea)
  library(pheatmap); library(RColorBrewer)
  library(org.Mm.eg.db); library(AnnotationDbi); library(DESeq2)
  library(SummarizedExperiment)
})
# Files relative to getwd(): setwd() to your ORIGINAL project folder first.
DESEQ_FILE <- "02_DESeq2_Results/DESeq2_results_High_vs_Low_full.csv"
COUNTS_FILE <- "counts_LLC.csv"
META_FILE <- "Factors.csv"
DDS_RDS_FILE <- "VALIDACION_FINAL/dds_DESeq2.rds"
CATALOG_FILE <- "LLC1_secretome_unified_mouse_serum_literature.csv"
OUT_DIR <- "OUTPUT_LLC1_REANALYSIS"
FDR_DEG <- 0.05
FDR_GSEA <- 0.05
MAX_HEATMAP_GENES <- 15L
DIRS <- c("00_QC","01_GSEA_GO","02_GSEA_Reactome","03_Concordance",
          "04_LeadingEdge","05_Heatmaps","06_Secretome","07_Lollipop","08_Excel_Summary")
for (x in DIRS) dir.create(file.path(OUT_DIR,x),recursive=TRUE,showWarnings=FALSE)
writeLines(capture.output(sessionInfo()),file.path(OUT_DIR,"00_QC","sessionInfo.txt"))

if (!file.exists(META_FILE)) stop("Missing original Factors.csv in getwd(): ",getwd())
if (!file.exists(CATALOG_FILE)) stop("Place LLC1_secretome_unified_mouse_serum_literature.csv in getwd(): ",getwd())
if (!file.exists(DESEQ_FILE) && !file.exists(DDS_RDS_FILE) &&
    !file.exists(COUNTS_FILE) && !exists("dds",inherits=TRUE))
    stop("Missing original DESeq2 results and dds/counts; check getwd(): ",getwd())
read_table <- function(p) as.data.frame(readr::read_csv(p,show_col_types=FALSE,name_repair="minimal",guess_max=100000))
get_col <- function(x,candidates,required=TRUE) {
  m <- names(x)[match(tolower(candidates),tolower(names(x)),nomatch=0)]
  m <- m[!is.na(m) & nzchar(m)]
  if (!length(m)) {if(required) stop("Missing any of: ",paste(candidates,collapse=", ")); return(NULL)}
  m[1]
}
normalize_mouse_symbol <- function(s) {
  # Input user catalog uses uppercase; retain original but matching is case-insensitive.
  toupper(trimws(as.character(s)))
}
# OUT_DIR lives under OneDrive; its sync client transiently locks files right after
# creation, which makes a device-based writer (pdf()/png() via pheatmap, ggsave())
# occasionally fail with "cannot open file" on a batch of fast consecutive writes.
# Retry with a short backoff instead of aborting the whole run on that one figure.
write_with_retry <- function(write_fn,tries=6,wait=2) {
  for (i in seq_len(tries)) {
    ok <- tryCatch({write_fn(); TRUE},error=function(e) e)
    if (isTRUE(ok)) return(invisible(TRUE))
    if (i==tries) stop(ok)
    message("File I/O retry ",i,"/",tries,": ",conditionMessage(ok))
    Sys.sleep(wait)
  }
}
# htmlwidgets::saveWidget(selfcontained=TRUE) can fail to embed one dependency
# file (observed once: a OneDrive-style transient I/O failure while pandoc was
# creating the nested "*_files/" subfolder it needs mid-embedding -- a WARNING,
# not an R error, so write_with_retry alone would not catch or retry it). This
# verifies the saved HTML truly has no leftover external reference and raises a
# real error (which write_with_retry DOES catch) if the embed was incomplete.
save_selfcontained_widget <- function(widget,path) {
  # The 3rd+ networkD3::sankeyNetwork widget saved with selfcontained=TRUE in one
  # R session reproducibly fails to embed its own "sankeyNetwork-binding-x.y.z"
  # dependency (confirmed deterministic across 12 retries over 2 runs, including
  # after cd-ing into the target directory -- not a transient OneDrive lock, an
  # htmlwidgets/pandoc limitation on repeated same-widget-type embedding within
  # one session). Rather than let a cosmetic single-file-portability issue abort
  # the whole pipeline, degrade gracefully to selfcontained=FALSE (the widget
  # still works fine, just needs its "*_files" folder kept alongside the HTML).
  dir_part <- dirname(path); file_part <- basename(path)
  old_wd <- getwd(); on.exit(setwd(old_wd))
  setwd(dir_part)
  embedded_ok <- tryCatch({
    htmlwidgets::saveWidget(widget,file_part,selfcontained=TRUE)
    html_txt <- paste(readLines(file_part,warn=FALSE),collapse="\n")
    !grepl('(src|href)="(?!data:)[^"]',html_txt,perl=TRUE)
  },error=function(e) FALSE)
  if (!isTRUE(embedded_ok)) {
    message("  Note: ",path," saved as non-selfcontained (dependency folder alongside it) -- ",
            "a known htmlwidgets limitation on repeated widget saves in one R session, not a data issue.")
    htmlwidgets::saveWidget(widget,file_part,selfcontained=FALSE)
  }
}
# Read the exact original metadata file, respecting original read.csv2 convention.
meta <- read.csv2(META_FILE,header=TRUE,check.names=FALSE,stringsAsFactors=FALSE)
if (!all(c("ID","Condition") %in% names(meta))) {
  # Some users export from Excel in comma format: accept only when headers match.
  meta <- read.csv(META_FILE,header=TRUE,check.names=FALSE,stringsAsFactors=FALSE)
}
if (!all(c("ID","Condition") %in% names(meta))) stop("Factors.csv must have ID and Condition columns")
meta$sample <- as.character(meta$ID)
meta$condition <- as.character(meta$Condition)
if (!all(meta$condition %in% c("Low","High","LP","HP"))) stop("Unexpected condition in Factors.csv")
meta$condition <- ifelse(meta$condition %in% c("Low","LP"),"LP","HP")
if(anyDuplicated(meta$sample)) stop("Duplicate sample IDs in Factors.csv")

# Reuse dds from the current R environment, or saved dds; otherwise reconstruct.
# Reconstructing is a LAST RESORT and must be audited against previous DESeq2 results.
if (exists("dds",inherits=TRUE) && inherits(get("dds",inherits=TRUE),"DESeqDataSet")) {
  dds <- get("dds",inherits=TRUE)
  dds_source <- "Existing dds in R environment"
} else if (file.exists(DDS_RDS_FILE)) {
  dds <- readRDS(DDS_RDS_FILE)
  if(!inherits(dds,"DESeqDataSet")) stop("RDS is not a DESeqDataSet")
  dds_source <- DDS_RDS_FILE
} else if (file.exists(COUNTS_FILE)) {
  counts_input <- read.csv2(COUNTS_FILE,row.names=1,header=TRUE,check.names=FALSE)
  if(ncol(counts_input)<2) stop("counts_LLC.csv delimiter incorrect; original is read.csv2")
  counts_input <- as.matrix(counts_input)
  storage.mode(counts_input) <- "numeric"
  if(anyNA(counts_input) || any(counts_input<0)) stop("Invalid or negative counts in counts_LLC.csv")
  keep <- rowSums(counts_input>=10)>2
  counts_input <- counts_input[keep,,drop=FALSE]
  if(!setequal(colnames(counts_input),meta$sample)) stop("Counts columns do not match Factors.csv IDs")
  meta_ord <- meta[match(colnames(counts_input),meta$sample),]
  cond <- factor(ifelse(meta_ord$condition=="LP","Low","High"),levels=c("Low","High"))
  cd <- data.frame(condition=cond,row.names=meta_ord$sample)
  dds <- DESeq2::DESeqDataSetFromMatrix(countData=round(counts_input),colData=cd,design=~condition)
  dds <- DESeq2::DESeq(dds)
  dds_source <- "Recreated from counts_LLC.csv and Factors.csv using original filter"
} else stop("Need original count matrix or validated dds RDS to compute VST")

if (!setequal(colnames(dds),meta$sample)) stop("dds sample IDs do not match Factors.csv")
if (file.exists(DESEQ_FILE)) {
  res <- read_table(DESEQ_FILE)
  deseq_source <- DESEQ_FILE
} else {
  message("Existing DESeq2 results CSV missing; computing results from dds")
  rr_deseq <- DESeq2::results(dds,contrast=c("condition","High","Low"))
  res <- data.frame(gene=rownames(rr_deseq),as.data.frame(rr_deseq),check.names=FALSE)
  deseq_source <- "dds: results High vs Low"
}
writeLines(c(paste("DESeq2 source:",deseq_source),paste("dds source:",dds_source),
             paste("Factors source:",META_FILE)),
           file.path(OUT_DIR,"00_QC","original_input_provenance.txt"))
lcol <- get_col(res,c("log2FoldChange","log2FC"))
pcol <- get_col(res,c("padj","FDR"))
scol <- get_col(res,c("stat","WaldStatistic","wald_stat"))
gcol <- get_col(res,c("SYMBOL","gene_symbol","symbol"),FALSE)
ecol <- get_col(res,c("ensembl_clean","ENSEMBL","gene_id","Geneid","gene"),FALSE)
if(is.null(gcol) && is.null(ecol)) stop("DESeq2 file requires SYMBOL or an Ensembl gene ID.")
res$gene_symbol <- if(!is.null(gcol)) as.character(res[[gcol]]) else NA_character_
res$ensembl_id <- if(!is.null(ecol)) sub("\\..*$","",as.character(res[[ecol]])) else NA_character_
if(all(is.na(res$gene_symbol)|res$gene_symbol=="")) {
  res$gene_symbol <- as.character(AnnotationDbi::mapIds(org.Mm.eg.db,keys=unique(res$ensembl_id),
                     column="SYMBOL",keytype="ENSEMBL",multiVals="first")[res$ensembl_id])
}
res$symbol_upper <- normalize_mouse_symbol(res$gene_symbol)
res$lfc <- as.numeric(res[[lcol]]);res$qval <- as.numeric(res[[pcol]])
res$wald_stat <- as.numeric(res[[scol]])
res <- res %>% filter(!is.na(symbol_upper),symbol_upper!="",symbol_upper!="NA",!is.na(wald_stat)) %>%
  arrange(desc(abs(wald_stat))) %>% distinct(symbol_upper,.keep_all=TRUE)
if(nrow(res)<1000) stop("Unusually low number of ranked genes: check input/mapping.")
ranked <- setNames(res$wald_stat,res$symbol_upper)
ranked <- sort(ranked,decreasing=TRUE)
if(anyDuplicated(names(ranked))) stop("Duplicate ranked gene IDs after deduplication.")
if(!any(res$lfc>0) || !any(res$lfc<0)) stop("Check High vs Low contrast / signs.")
write_csv(res,file.path(OUT_DIR,"00_QC","DESeq2_mapped_and_deduplicated.csv"))

# Native mouse MSigDB (not GO vs GEO); keep version & provenance
msig <- as.data.frame(msigdbr::msigdbr(db_species="MM",species="Mus musculus"))
col_cat <- get_col(msig,c("gs_collection","gs_cat"))
col_sub <- get_col(msig,c("gs_subcollection","gs_subcat"),FALSE)
col_name <- get_col(msig,c("gs_name"))
col_gene <- get_col(msig,c("gene_symbol"))
msig$symbol_upper <- normalize_mouse_symbol(msig[[col_gene]])
cat_levels <- sort(unique(as.character(msig[[col_cat]])))
writeLines(c(paste("Available MSigDB categories:",paste(cat_levels,collapse=" | ")),
             paste("msigdbr version:",as.character(utils::packageVersion("msigdbr"))),
             paste("fgsea version:",as.character(utils::packageVersion("fgsea")))),
           file.path(OUT_DIR,"00_QC","gene_set_provenance.txt"))
go <- msig[as.character(msig[[col_cat]])=="C5" &
            grepl("GO:BP|GOBP", if(!is.null(col_sub)) as.character(msig[[col_sub]]) else as.character(msig[[col_name]]),ignore.case=TRUE),]
if(!nrow(go)) go <- msig[grepl("^GOBP_",as.character(msig[[col_name]])),]
react <- msig[grepl("REACTOME",as.character(msig[[col_name]]),ignore.case=TRUE),]
if(!nrow(go) || !nrow(react)) stop("GO BP / Reactome not found in this MSigDB version. Check collection metadata.")
to_sets <- function(df) {
  sp <- split(df$symbol_upper,df[[col_name]])
  lapply(sp,function(x) unique(x[!is.na(x) & x!=""]))
}
run_sets <- function(sets,short) {
  # Force serial execution: a BiocParallel SNOW worker hung (0% CPU, no progress)
  # on this machine when fgsea auto-selected a parallel backend. Serial is plenty
  # fast for this gene-set size and avoids that failure mode entirely.
  x <- fgsea::fgseaMultilevel(pathways=sets,stats=ranked,minSize=10,maxSize=500,eps=0,
                               BPPARAM=BiocParallel::SerialParam())
  x <- as.data.frame(x) %>% arrange(padj)
  x$leadingEdge <- vapply(x$leadingEdge,function(g) paste(g,collapse=";"),character(1))
  write_csv(x,file.path(OUT_DIR,paste0(if(short=="GO") "01_GSEA_GO" else "02_GSEA_Reactome"),
                            paste0("GSEA_",short,"_full.csv")))
  x$database <- short
  x
}
g <- run_sets(to_sets(go),"GO")
rr <- run_sets(to_sets(react),"Reactome")
allg <- bind_rows(g,rr)
write_csv(allg,file.path(OUT_DIR,"03_Concordance","GSEA_GO_Reactome_combined.csv"))

# Curated ontology themes: cross-database comparison by PROCESS, not identical pathway names
themes <- list(
  ECM_adhesion="EXTRACELLULAR_MATRIX|ECM_|COLLAGEN|FOCAL_ADHESION|INTEGRIN|CELL_SUBSTRATE_ADHESION",
  ER_proteostasis="ENDOPLASMIC_RETICULUM|UNFOLDED_PROTEIN|PROTEIN_FOLDING|ER_ASSOCIATED_DEGRADATION|ERAD",
  Mitochondria_OXPHOS="MITOCHONDRI|RESPIRATORY_CHAIN|OXIDATIVE_PHOSPHORYLATION|ELECTRON_TRANSPORT",
  Calcium="CALCIUM|CA2|CA_ION",
  Senescence="SENESCEN",
  Quiescence="QUIESCEN|STEM_CELL_QUIESCENCE",
  Cell_cycle="CELL_CYCLE|DNA_REPLICATION|E2F|MITOTIC|CELL_DIVISION",
  Secretion_vesicles="SECRETION|EXOCYTOSIS|VESICLE_MEDIATED|EXTRACELLULAR_VESICLE",
  Inflammation="CYTOKINE|CHEMOKINE|INFLAMM|TNF|INTERLEUKIN"
)
allg$theme <- vapply(allg$pathway,function(p) {
 hit <- names(themes)[vapply(themes,function(patt) grepl(patt,p,ignore.case=TRUE),logical(1))]
 if(length(hit)) hit[1] else "Other"
},character(1))
target <- allg %>% filter(theme!="Other",!is.na(padj))
write_csv(target,file.path(OUT_DIR,"03_Concordance","themed_GSEA_results.csv"))
concordance <- target %>% group_by(theme,database) %>% summarise(
  n_FDR05=sum(padj<FDR_GSEA),best_pathway=if(any(padj<FDR_GSEA)) pathway[which.min(padj)] else NA_character_,
  best_NES=if(any(padj<FDR_GSEA)) NES[which.min(padj)] else NA_real_,.groups="drop")
write_csv(concordance,file.path(OUT_DIR,"03_Concordance","theme_summary.csv"))

# Leading-edge eligibility is pathway-specific; do not silently label curated genes 'leading edge'.
# Optional preregistered biological priority genes: editable BEFORE plotting.
priority <- list(
 ECM_adhesion=c("FN1","LOX","LOXL2","THBS1","COL1A1","COL1A2","MMP14","VCAN","LUM","DCN"),
 ER_proteostasis=c("HSPA5","XBP1","ATF4","DDIT3","CANX","CALR","PDIA3","HSP90B1","ERN1"),
 Mitochondria_OXPHOS=c("NDUFS1","NDUFA9","SDHA","UQCRC1","COX4I1","ATP5F1A","TFAM"),
 Calcium=c("ITPR1","ITPR2","ATP2A2","ATP2B1","STIM1","ORAI1","RYR1","PLCB1","CAMK2D"),
 Senescence=c("CDKN1A","CDKN2A","TRP53","LMNB1","GLB1","SERPINE1","IL6","IL1A","MMP3","IGFBP3"),
 Quiescence=c("CDKN1B","RB1","FOXO3","NR2F1","BHLHE41","CCND1","SOX9","NOTCH1"),
 Cell_cycle=c("MCM2","MCM3","MCM4","PCNA","MKI67","CDK1","CCNB1","E2F1"),
 Secretion_vesicles=c("RAB27A","RAB27B","CD63","TSG101","PDCD6IP","VAMP3","STX4"),
 Inflammation=c("IL6","LIF","TNF","CCL2","CXCL1","GDF15","CSF3")
)
selected <- list()
for (th in names(priority)) {
 subset_paths <- target %>% filter(theme==th,padj<FDR_GSEA) %>% arrange(padj) %>% slice_head(n=5)
 if(!nrow(subset_paths)) next
 all_le <- unlist(strsplit(subset_paths$leadingEdge,";",fixed=TRUE))
 tab <- table(all_le)
 candidate <- res %>% filter(symbol_upper %in% names(tab)) %>%
  mutate(theme=th,leading_edge_frequency=as.integer(tab[symbol_upper]),
   biological_priority=symbol_upper %in% priority[[th]],
   priority_score=as.integer(biological_priority)*100 + leading_edge_frequency,
   selection_rule="leading_edge_membership_plus_prespecified_biological_priority") %>%
  arrange(desc(biological_priority),desc(leading_edge_frequency),qval)
 if(nrow(candidate)) selected[[th]] <- candidate
}
selected_df <- bind_rows(selected)
write_csv(selected_df,file.path(OUT_DIR,"04_LeadingEdge","leading_edge_ranked_candidates.csv"))
write_csv(tibble(theme=rep(names(priority),lengths(priority)),
                 priority_gene=unlist(priority,use.names=FALSE)),
          file.path(OUT_DIR,"04_LeadingEdge","a_priori_biological_gene_list_EDIT_BEFORE_FINAL.csv"))

# Top 8 representative genes per process, with an explicit, reproducible selection
# rationale per gene (NOT cherry-picked after the fact: rule is fixed below, applied
# identically to every theme). Ranking already done above: a priori biological
# priority first, then recurrence across independent leading edges, then FDR.
n_considered <- sapply(names(priority), function(th)
  nrow(target %>% filter(theme==th,padj<FDR_GSEA) %>% arrange(padj) %>% slice_head(n=5)))
make_reason <- function(bp,freq,n_cons,qv,lf) {
  qv_s <- formatC(qv,format="e",digits=2); lf_s <- sprintf("%.2f",lf)
  if (bp && n_cons>0 && freq==n_cons) {
    sprintf("Gen de la lista a priori del proceso; presente en el leading edge de TODOS (%d/%d) los pathways top significativos (FDR=%s, log2FC=%s).",freq,n_cons,qv_s,lf_s)
  } else if (bp) {
    sprintf("Gen de la lista a priori del proceso; presente en el leading edge de %d/%d pathways top significativos (FDR=%s, log2FC=%s).",freq,n_cons,qv_s,lf_s)
  } else if (freq>=2) {
    sprintf("No esta en la lista a priori, pero aparece de forma recurrente en el leading edge de %d/%d pathways independientes -- senal convergente entre gene sets (FDR=%s, log2FC=%s).",freq,n_cons,qv_s,lf_s)
  } else {
    sprintf("Seleccionado por fuerte significancia individual dentro del leading edge de un pathway top (FDR=%s, log2FC=%s); unico hit (1/%d), no esta en la lista a priori -- interpretar con cautela.",qv_s,lf_s,n_cons)
  }
}
top8_list <- list()
for (th in names(selected)) {
  nc <- n_considered[[th]]
  top8_list[[th]] <- selected[[th]] %>% slice_head(n=8) %>%
    mutate(n_pathways_considered=nc,
           higher_in=ifelse(lfc<0,"Low (LP)","High (HP)"),
           selection_criterion=mapply(make_reason,biological_priority,leading_edge_frequency,
                                       qval,lfc,MoreArgs=list(n_cons=nc)))
}
top8_df <- bind_rows(top8_list) %>%
  dplyr::select(theme,symbol_upper,gene_symbol,higher_in,leading_edge_frequency,n_pathways_considered,
         biological_priority,qval,lfc,selection_criterion)
write_csv(top8_df,file.path(OUT_DIR,"04_LeadingEdge","top8_representative_genes_per_theme.csv"))

# VST from existing validated DESeq2 dds (ENSEMBL IDs -> mouse symbols)
vsd <- DESeq2::varianceStabilizingTransformation(dds,blind=FALSE)
vst_mat <- SummarizedExperiment::assay(vsd)
vst_ids <- sub("\\..*$","",rownames(vst_mat))
if(sum(toupper(vst_ids) %in% res$symbol_upper)<100) {
  idmap <- AnnotationDbi::mapIds(org.Mm.eg.db,keys=unique(vst_ids),
             keytype="ENSEMBL",column="SYMBOL",multiVals="first")
  rownames(vst_mat) <- normalize_mouse_symbol(idmap[vst_ids])
} else rownames(vst_mat) <- normalize_mouse_symbol(vst_ids)
vst_mat <- vst_mat[!is.na(rownames(vst_mat)) & rownames(vst_mat)!="",,drop=FALSE]
vst_mat <- vst_mat[!duplicated(rownames(vst_mat)),,drop=FALSE]
if(!all(meta$condition %in% c("Low","High","LP","HP"))) stop("Condition must be Low/High or LP/HP")
meta$condition <- ifelse(meta$condition %in% c("Low","LP"),"LP","HP")
if(!setequal(meta$sample,colnames(vst_mat))) stop("VST columns must exactly match metadata sample IDs.")
if(anyDuplicated(meta$sample)) stop("Duplicate sample IDs.")
meta <- meta[match(colnames(vst_mat),meta$sample),]
# Heatmap columns must read LP before HP left-to-right; colnames(vst_mat) inherits
# the counts file's original column order (alphabetical, so HP first here), not
# Factors.csv's LP-then-HP order, so reorder explicitly instead of relying on it.
sample_order <- meta$sample[order(factor(meta$condition,levels=c("LP","HP")))]
vst_mat <- vst_mat[,sample_order,drop=FALSE]
meta <- meta[match(sample_order,meta$sample),]
ann <- data.frame(Condition=meta$condition,row.names=meta$sample)
# Same Low/High convention and RdBu diverging scale as
# LLC1_Master_Transcriptomics_Pipeline (cols_passage; breaks seq(-2,2)).
cols_passage <- c(LP="#EC817D",HP="#1F6B9E")
heat_colors <- rev(colorRampPalette(RColorBrewer::brewer.pal(11,"RdBu"))(100))
heat_breaks <- seq(-2,2,length.out=101)
for(th in unique(selected_df$theme)) {
  candidate <- selected_df %>% filter(theme==th) %>% slice_head(n=MAX_HEATMAP_GENES)
  ids <- intersect(candidate$symbol_upper,rownames(vst_mat))
  if(length(ids)<3) next
  mat <- vst_mat[ids,,drop=FALSE]
  z <- t(scale(t(mat))); z[!is.finite(z)] <- 0
  z[z < -2] <- -2; z[z > 2] <- 2
  hm_w <- 8; hm_h <- max(4.5,length(ids)*0.25+2.5)
  for (ext in c("pdf","png")) {
    write_with_retry(function() pheatmap::pheatmap(z,annotation_col=ann,annotation_colors=list(Condition=cols_passage),
       color=heat_colors,breaks=heat_breaks,border_color=NA,cluster_cols=FALSE,
       filename=file.path(OUT_DIR,"05_Heatmaps",paste0("Heatmap_",th,".",ext)),
       width=hm_w,height=hm_h,
       main=paste("Pathway leading-edge genes:",gsub("_"," ",th))))
  }
  write_csv(candidate %>% filter(symbol_upper %in% ids),
            file.path(OUT_DIR,"05_Heatmaps",paste0("Heatmap_",th,"_gene_justification.csv")))
}

# ---------- Curated marker-gene heatmaps: Senescence / Quiescence ----------
# Senescence and quiescence rarely clear genome-wide GSEA significance at FDR<0.05 in
# an n=3/group design (confirmed in this run: the best Senescence GO/Reactome pathway
# has padj=0.26, and zero GO/Reactome pathway names even contain "QUIESCEN"), so the
# FDR-gated theme loop above never populates them. LLC1_Master_Transcriptomics_Pipeline
# plotted Senescence the same way: a fixed, literature-curated marker panel, independent
# of pathway-level significance (its DE direction/magnitude is annotated per gene, not
# used to exclude genes). Reproduced here, decoupled from FDR_GSEA, and labeled "curated
# panel" in the title/filename so it is never mistaken for an FDR-validated theme
# heatmap. No equivalent curated Quiescence panel existed before; this one draws on
# established G0/quiescence regulators (CDKN1B/p27, RB1, FOXO3, NOTCH1, SPRY1, BTG2,
# NR2F1) plus CCND1/MKI67 as inverse (proliferation) reference markers.
curated_markers <- list(
  Senescence_markers=c("CDKN1A","CDKN2A","TRP53","RB1","LMNB1","HMGA1","MKI67","PCNA","CCND1","CDKN1B","SERPINE1"),
  Quiescence_markers=c("CDKN1B","RB1","FOXO3","NOTCH1","SPRY1","BTG2","SOX9","NR2F1","CCND1","MKI67")
)
for (sig_name in names(curated_markers)) {
  ids <- intersect(curated_markers[[sig_name]],rownames(vst_mat))
  if(length(ids)<3) { message("  [",sig_name,"] <3 marker genes detected in this dataset; skipping heatmap."); next }
  mat <- vst_mat[ids,,drop=FALSE]
  z <- t(scale(t(mat))); z[!is.finite(z)] <- 0
  z[z < -2] <- -2; z[z > 2] <- 2
  hm_w <- 8; hm_h <- max(4.5,length(ids)*0.25+2.5)
  for (ext in c("pdf","png")) {
    write_with_retry(function() pheatmap::pheatmap(z,annotation_col=ann,annotation_colors=list(Condition=cols_passage),
       color=heat_colors,breaks=heat_breaks,border_color=NA,cluster_cols=FALSE,
       filename=file.path(OUT_DIR,"05_Heatmaps",paste0("Heatmap_",sig_name,".",ext)),
       width=hm_w,height=hm_h,
       main=paste0("Curated marker panel (not FDR-gated): ",gsub("_"," ",sig_name))))
  }
  write_csv(res %>% filter(symbol_upper %in% ids) %>% dplyr::select(symbol_upper,gene_symbol,lfc,qval) %>%
            mutate(higher_in=ifelse(lfc<0,"Low (LP)","High (HP)"),
                   selection_criterion="Pre-specified literature marker (curated panel, independent of GSEA/FDR significance)"),
            file.path(OUT_DIR,"05_Heatmaps",paste0("Heatmap_",sig_name,"_gene_justification.csv")))
}

# Expanded secretome: preserve all original machinery, separately flag published blood candidates.
catalog <- read_table(CATALOG_FILE)
stopifnot(all(c("GENE_SYMBOL_UPPER","Origin","Functional_class",
                 "Eligible_circulating_subset") %in% names(catalog)))
catalog$symbol_upper <- normalize_mouse_symbol(catalog$GENE_SYMBOL_UPPER)
cat_df <- catalog %>% distinct(symbol_upper,.keep_all=TRUE)
if(nrow(cat_df)!=145) warning("Catalog has ",nrow(cat_df)," genes, expected v1=145; check for updates.")
secret <- inner_join(res,cat_df,by="symbol_upper") %>%
 mutate(Direction=case_when(qval<FDR_DEG & lfc<0~"LP_up",
                             qval<FDR_DEG & lfc>0~"HP_up",TRUE~"not_significant"),
        Molecular_class=ifelse(Origin=="Literature expansion",
          "Circulating candidate","EV biogenesis/associated machinery"),
        # The catalog already curates the vesicle-machinery subgroup in Origin
        # ("Original: ESCRT" / "Exosomes" / "Membrane organizers" / "Microvesicles";
        # same taxonomy as vesicle_genes in LLC1_Master_Transcriptomics_Pipeline).
        # Surface it instead of the generic "Original user list" placeholder.
        Functional_class=case_when(
          grepl("^Original: ",Origin) ~ sub("^Original: ","",Origin),
          is.na(Functional_class)|Functional_class=="" ~ "Unclassified",
          TRUE ~ Functional_class))
write_csv(secret,file.path(OUT_DIR,"06_Secretome","all_145_catalog_intersected.csv"))
for (di in c("LP_up","HP_up")) {
  data <- secret %>% filter(Direction==di)
  write_csv(data,file.path(OUT_DIR,"06_Secretome",paste0("Secretome_",di,".csv")))
}

# Lollipop plots of secretome DEGs, one per direction (LP_up / HP_up), colored by
# Functional_class. Palette and theme match LLC1_Master_Transcriptomics_Pipeline's
# own conventions: theme_bw() for GSEA/score-style point plots, "grey50" guide
# lines, and the SAME vesicle-category hex colors as its Heatmap_VesicleGenes
# (cat_colors: ESCRT/Exosomes/Membrane organizers/Microvesicles) so this figure
# reads consistently with the rest of the project. Literature-expansion functional
# classes (circulating candidates) get additional Set1-family hues; anything still
# unmapped folds into a neutral grey "Other" instead of cycling hues indefinitely.
vesicle_hex <- c("ESCRT"="#E41A1C","Exosomes"="#377EB8",
                  "Membrane organizers"="#4DAF4A","Microvesicles"="#984EA3")
extra_hex <- c("#FF7F00","#A65628","#F781BF","#FFFF33")
other_hex <- "grey70"
fc_rank <- secret %>% filter(Direction %in% c("LP_up","HP_up"),!Functional_class %in% names(vesicle_hex)) %>%
  dplyr::count(Functional_class,sort=TRUE) %>% pull(Functional_class)
fc_extra <- setNames(extra_hex[seq_along(head(fc_rank,length(extra_hex)))],head(fc_rank,length(extra_hex)))
fc_colors <- c(vesicle_hex,fc_extra,"Other"=other_hex)
make_lollipop <- function(di) {
 dat <- secret %>% filter(Direction==di)
 if(!nrow(dat)) {message("No significant genes in ",di);return(invisible(NULL))}
 dat <- dat %>%
   mutate(Functional_class_plot=ifelse(Functional_class %in% names(fc_colors),Functional_class,"Other")) %>%
   arrange(abs(lfc)) %>%
   mutate(symbol_label=factor(symbol_upper,levels=symbol_upper))
 p <- ggplot(dat,aes(x=lfc,y=symbol_label)) +
   geom_segment(aes(xend=0,yend=symbol_label,color=Functional_class_plot),linewidth=1) +
   geom_point(aes(color=Functional_class_plot,size=-log10(qval))) +
   geom_vline(xintercept=0,linetype="dashed",color="grey50") +
   scale_color_manual(values=fc_colors,breaks=names(fc_colors)[names(fc_colors) %in% unique(dat$Functional_class_plot)],
                       name="Functional class") +
   scale_size_continuous(name="-log10(FDR)",range=c(2,6)) +
   labs(title=paste0("Secretoma -- ",di," (High vs Low)"),x="log2FoldChange",y=NULL) +
   theme_bw(base_size=16) +
   theme(panel.grid=element_blank(),
         axis.text.y=element_text(size=13,color="black"),
         axis.text.x=element_text(size=13,color="black"),
         axis.title=element_text(size=15),
         plot.title=element_text(size=17,face="bold"),
         legend.title=element_text(size=14),
         legend.text=element_text(size=13),
         legend.position="right")
 lp_w <- 10; lp_h <- max(5,nrow(dat)*0.38+3)
 write_with_retry(function() ggsave(file.path(OUT_DIR,"07_Lollipop",paste0("Lollipop_",di,".pdf")),p,width=lp_w,height=lp_h,limitsize=FALSE))
 write_with_retry(function() ggsave(file.path(OUT_DIR,"07_Lollipop",paste0("Lollipop_",di,".png")),p,width=lp_w,height=lp_h,dpi=300,limitsize=FALSE))
 write_csv(dat %>% dplyr::select(symbol_upper,gene_symbol,lfc,qval,Molecular_class,Functional_class,Direction),
           file.path(OUT_DIR,"07_Lollipop",paste0("Lollipop_",di,"_data.csv")))
}
make_lollipop("LP_up");make_lollipop("HP_up")

# Excel summary for biological interpretation: EVERY leading-edge gene per curated
# process, and every significant secretome gene (LP_up/HP_up), each with its
# official gene name/function (org.Mm.eg.db::GENENAME, keyed by ENSEMBL -- not an
# interpretive claim, just the annotation database's description of the gene).
if (!requireNamespace("openxlsx",quietly=TRUE))
  install.packages("openxlsx",repos="https://cloud.r-project.org",type="binary")
gene_function <- function(ensembl_ids) {
  as.character(AnnotationDbi::mapIds(org.Mm.eg.db,keys=unique(ensembl_ids),
    column="GENENAME",keytype="ENSEMBL",multiVals="first")[ensembl_ids])
}
leading_all <- selected_df %>%
  mutate(higher_in=ifelse(lfc<0,"Low (LP)","High (HP)"),
         gene_function=gene_function(ensembl_id)) %>%
  dplyr::select(theme,symbol_upper,gene_symbol,gene_function,higher_in,
                leading_edge_frequency,biological_priority,qval,lfc) %>%
  arrange(theme,desc(biological_priority),desc(leading_edge_frequency),qval)
secretome_all <- secret %>% filter(Direction %in% c("LP_up","HP_up")) %>%
  mutate(gene_function=gene_function(ensembl_id)) %>%
  dplyr::select(Direction,symbol_upper,gene_symbol,gene_function,Molecular_class,Functional_class,
                Evidence_compartment,Mouse_blood_evidence,Evidence_notes,qval,lfc) %>%
  arrange(Direction,qval)
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb,"README")
openxlsx::writeData(wb,"README",data.frame(Nota=c(
  "Generado por LLC1_reanalisis_unificado_CORREGIDO_v3.R",
  "Hoja 'Leading_edge_genes': TODOS los genes leading-edge de GSEA (GO+Reactome) por proceso curado.",
  "Hoja 'Secretome_genes': genes del catalogo de secretoma significativos (FDR<0.05) en LP_up o HP_up.",
  "gene_function = nombre/descripcion oficial del gen segun org.Mm.eg.db (GENENAME) -- es la",
  "  anotacion de la base de datos, NO una interpretacion biologica; usar junto con",
  "  Functional_class/Evidence_notes (secretoma) o el proceso curado (leading edge) para el analisis.",
  "higher_in / Direction: sentido del cambio en el contraste High vs Low (HP=High passage, LP=Low passage).",
  "Functional_class para genes de maquinaria de vesiculas (Origin='Original: ...') usa la",
  "  categoria ya curada en el catalogo (ESCRT/Exosomes/Membrane organizers/Microvesicles),",
  "  la misma taxonomia que vesicle_genes en LLC1_Master_Transcriptomics_Pipeline.",
  paste("Fecha de generacion:",Sys.Date())
),check.names=FALSE),colNames=FALSE)
openxlsx::addWorksheet(wb,"Leading_edge_genes"); openxlsx::writeData(wb,"Leading_edge_genes",leading_all)
openxlsx::addWorksheet(wb,"Secretome_genes"); openxlsx::writeData(wb,"Secretome_genes",secretome_all)
openxlsx::setColWidths(wb,"README",cols=1,widths=110)
openxlsx::setColWidths(wb,"Leading_edge_genes",cols=1:ncol(leading_all),widths="auto")
openxlsx::setColWidths(wb,"Secretome_genes",cols=1:ncol(secretome_all),widths="auto")
openxlsx::saveWorkbook(wb,file.path(OUT_DIR,"08_Excel_Summary","LLC1_gene_function_summary.xlsx"),overwrite=TRUE)

writeLines(c(
 paste("Ranked genes:",length(ranked)),paste("GO terms:",nrow(g)),
 paste("Reactome terms:",nrow(rr)),
 paste("Catalog:",nrow(cat_df),"All genes used in heatmaps must belong to reported pathways.",
 "Caution: no inference of measured tumor secretion from transcriptomic expression.",
 "Lollipop x-axis = log2FoldChange, point size = -log10(FDR), never measured protein abundance.")
),file.path(OUT_DIR,"00_QC","README_RESULTS.txt"))
message("Done. Inspect QC, provenance and gene justification BEFORE publishing.")

# ============================================================
# PART 6 -- AUTOCRINE LIGAND-RECEPTOR REANALYSIS (LLC1 LP vs HP)
# Passage-dependent putative autocrine signaling: BOTH ligands and receptors
# are identified from the LLC1 transcriptome itself (NOT tumor-muscle
# communication). Reuses dds/res/meta/cat_df/secret from PARTS 1-5 above;
# does NOT refit DESeq2 or touch its outputs. Non-destructive: writes only
# under LR_OUT_DIR. Positive log2FoldChange = enriched in HP; negative =
# enriched in LP (DESeq2::results(dds, contrast=c("condition","High","Low")),
# already validated above).
#
# TWO DEVIATIONS FROM THE ORIGINAL SPEC WERE REQUIRED ON THIS MACHINE, BOTH
# INVESTIGATED AND DOCUMENTED (full detail also in 09_Methods_and_References):
#
#  1) GENE LENGTHS FOR TPM. The historical pipeline queries Ensembl's live
#     BioMart web service (GRCm39) for exonic union length. That service is
#     unreachable from this machine -- tested three ways (default host,
#     explicit "www" host, a dated Jun-2026 archive mirror); all three either
#     return "no supported new Ensembl equivalent for this URL" or time out
#     after 5+ minutes -- even though general internet access and the
#     OmniPath REST API work fine. User-approved fallback: the SAME
#     union-of-exons length definition computed from EnsDb.Mmusculus.v79
#     (Ensembl release 79, GRCm38) -- an offline, *Ensembl*-based annotation,
#     not a different provider/convention, just an older frozen release
#     instead of a live current one. Its CRAN/Bioconductor wrapper package
#     would not install on this machine (R CMD INSTALL fails at the
#     lazy-load step for a reason that did not reproduce when the exact same
#     bundled SQLite file was opened directly with ensembldb::EnsDb()), so
#     this script downloads and caches that one SQLite file itself and opens
#     it directly with ensembldb (the same underlying query engine the
#     wrapper package would have used) -- no annotation content is
#     substituted, only the installation mechanism is bypassed.
#  2) OMNIPATH ORGANISM RESOLUTION. The installed OmnipathR (3.14.x) resolves
#     its "organism" argument by web-scraping two external reference pages
#     (Ensembl's species list and the OMA orthology species list), and BOTH
#     have changed structure/format since this OmnipathR version was
#     released, so EVERY organism-aware call fails before any OmniPath
#     interaction data is even requested -- confirmed to fail identically
#     for organism=9606 (human, OmniPath's own native curation species, the
#     default). The two broken internal helpers are patched in this R
#     session with static 2-row lookup tables (human/mouse NCBI taxon ID +
#     scientific name -- the same stable public fact those pages used to
#     serve, NOT interaction data). Interactions are then retrieved for
#     HUMAN via intercell_network() -- OmniPath's curation is intrinsically
#     human-centric regardless of organism argument -- and translated to
#     mouse orthologs locally via babelgene, which is the standard,
#     equally-valid route to mouse LR pairs in any case.
# ============================================================
LR_OUT_DIR <- "OUTPUT_LLC1_AUTOCRINE_LR_REANALYSIS"
LR_DIRS <- c("00_QC","01_TPM","02_Secretome","03_OmniPath","04_LR_Curated",
             "05_CommunicationScores","06_Sankey_LP","07_Sankey_HP",
             "08_SupplementaryTables","09_Methods_and_References","10_AllExpressed_Crosstalk")
for (x in LR_DIRS) dir.create(file.path(LR_OUT_DIR,x),recursive=TRUE,showWarnings=FALSE)
RECEPTOR_TPM_THRESHOLD <- 1       # predefined "detectably expressed" cutoff; sensitivity analysis below
CS_EPSILON <- 0.01                # pseudocount for log2(CS ratio); real expressed-gene TPM products are >>0.01
suppressPackageStartupMessages({
  if (!requireNamespace("ensembldb",quietly=TRUE)) BiocManager::install("ensembldb",update=FALSE,ask=FALSE,type="binary")
  if (!requireNamespace("GenomicFeatures",quietly=TRUE)) BiocManager::install("GenomicFeatures",update=FALSE,ask=FALSE,type="binary")
  if (!requireNamespace("OmnipathR",quietly=TRUE)) BiocManager::install("OmnipathR",update=FALSE,ask=FALSE,type="binary")
  if (!requireNamespace("babelgene",quietly=TRUE)) install.packages("babelgene",repos="https://cloud.r-project.org",type="binary")
  if (!requireNamespace("networkD3",quietly=TRUE)) install.packages("networkD3",repos="https://cloud.r-project.org",type="binary")
  if (!requireNamespace("htmlwidgets",quietly=TRUE)) install.packages("htmlwidgets",repos="https://cloud.r-project.org",type="binary")
  if (!requireNamespace("ggalluvial",quietly=TRUE)) install.packages("ggalluvial",repos="https://cloud.r-project.org",type="binary")
  library(ensembldb); library(GenomicFeatures); library(OmnipathR)
  library(babelgene); library(networkD3); library(htmlwidgets); library(ggalluvial)
})

# ---------- 00_QC ----------
lr_qc <- c(
  paste("dds samples:",paste(colnames(dds),collapse=", ")),
  paste("Factors.csv samples:",paste(meta$sample,collapse=", ")),
  "Contrast confirmed: DESeq2::results(dds, contrast=c('condition','High','Low')); positive log2FC = HP, negative = LP.",
  paste("Ranked/mapped genes reused from base reanalysis (res):",nrow(res)),
  paste("Duplicated symbol_upper in res after dedup (expect 0):",sum(duplicated(res$symbol_upper))),
  paste("res rows with missing ensembl_id:",sum(is.na(res$ensembl_id)|res$ensembl_id=="")),
  paste("Secretome catalog genes (cat_df, deduplicated):",nrow(cat_df))
)
write_with_retry(function() writeLines(lr_qc,file.path(LR_OUT_DIR,"00_QC","qc_summary.txt")))
write_with_retry(function() writeLines(capture.output(sessionInfo()),file.path(LR_OUT_DIR,"00_QC","sessionInfo.txt")))

# ---------- 01_TPM ----------
message("LR module: gene lengths (EnsDb.Mmusculus.v79, offline) + TPM...")
ENSDB_CACHE <- file.path(Sys.getenv("LOCALAPPDATA"),"LLC1_annotation_cache","EnsDb.Mmusculus.v79.sqlite")
ENSDB_URL <- "https://bioconductor.org/packages/3.20/data/annotation/src/contrib/EnsDb.Mmusculus.v79_2.99.0.tar.gz"
if (!file.exists(ENSDB_CACHE)) {
  message("  Downloading EnsDb.Mmusculus.v79 annotation (one-time, ~44MB)...")
  dir.create(dirname(ENSDB_CACHE),recursive=TRUE,showWarnings=FALSE)
  tmp_tar <- tempfile(fileext=".tar.gz")
  dl_ok <- tryCatch({download.file(ENSDB_URL,tmp_tar,mode="wb",quiet=TRUE);TRUE},error=function(e) FALSE)
  if (!dl_ok || !file.exists(tmp_tar))
    stop("Gene lengths cannot be computed: cannot reach bioconductor.org to fetch EnsDb.Mmusculus.v79, ",
         "and the live Ensembl BioMart service is also unreachable from this machine (see PART 6 header). ",
         "Re-run once one of those is reachable; no alternative length source will be substituted silently.")
  tmp_dir <- tempfile(); dir.create(tmp_dir)
  untar(tmp_tar,exdir=tmp_dir)
  src <- file.path(tmp_dir,"EnsDb.Mmusculus.v79","inst","extdata","EnsDb.Mmusculus.v79.sqlite")
  if (!file.exists(src)) stop("Downloaded EnsDb.Mmusculus.v79 archive did not contain the expected SQLite file.")
  file.copy(src,ENSDB_CACHE)
}
edb <- ensembldb::EnsDb(ENSDB_CACHE)
exbg <- GenomicFeatures::exonsBy(edb,by="gene")
exon_len <- sum(GenomicRanges::width(GenomicRanges::reduce(exbg)))
gene_length_df <- tibble(ensembl_clean=names(exon_len),exon_length_bp=as.numeric(exon_len))
write_with_retry(function() write_csv(gene_length_df,file.path(LR_OUT_DIR,"01_TPM","Gene_exonic_lengths_EnsDb79.csv")))

raw_counts <- DESeq2::counts(dds,normalized=FALSE)
rownames(raw_counts) <- sub("\\..*$","",rownames(raw_counts))
if (anyDuplicated(rownames(raw_counts))) raw_counts <- rowsum(raw_counts,rownames(raw_counts))
common_genes <- intersect(rownames(raw_counts),gene_length_df$ensembl_clean)
if (length(common_genes) < 5000)
  stop("Only ",length(common_genes)," genes have both counts and an EnsDb79 length; check ID formats before computing TPM.")
len_vec <- setNames(gene_length_df$exon_length_bp,gene_length_df$ensembl_clean)[common_genes]
counts_sub <- raw_counts[common_genes,,drop=FALSE]
rpk <- counts_sub/(len_vec/1000)
tpm_mat <- t(t(rpk)/colSums(rpk,na.rm=TRUE))*1e6
ensembl_to_symbol <- res %>% dplyr::filter(!is.na(ensembl_id),ensembl_id!="") %>%
  distinct(ensembl_id,.keep_all=TRUE) %>% dplyr::select(ensembl_id,symbol_upper,gene_symbol)
tpm_df <- as.data.frame(tpm_mat) %>% rownames_to_column("ensembl_clean") %>%
  left_join(ensembl_to_symbol,by=c("ensembl_clean"="ensembl_id"))
write_with_retry(function() write_csv(tpm_df,file.path(LR_OUT_DIR,"01_TPM","TPM_matrix.csv")))

lp_samples <- meta$sample[meta$condition=="LP"]; hp_samples <- meta$sample[meta$condition=="HP"]
sample_cols_present <- intersect(c(lp_samples,hp_samples),names(tpm_df))
tpm_long <- tpm_df %>% dplyr::filter(!is.na(symbol_upper)) %>%
  tidyr::pivot_longer(cols=all_of(sample_cols_present),names_to="sample",values_to="TPM") %>%
  mutate(condition=ifelse(sample %in% lp_samples,"LP","HP"))
tpm_per_sample_wide <- tpm_long %>% dplyr::select(symbol_upper,sample,TPM) %>%
  tidyr::pivot_wider(names_from=sample,values_from=TPM,values_fn=mean)
tpm_summary <- tpm_long %>% group_by(symbol_upper,condition) %>%
  summarise(mean_TPM=mean(TPM),sd_TPM=sd(TPM),.groups="drop") %>%
  tidyr::pivot_wider(names_from=condition,values_from=c(mean_TPM,sd_TPM)) %>%
  left_join(tpm_per_sample_wide,by="symbol_upper")
write_with_retry(function() write_csv(tpm_summary,file.path(LR_OUT_DIR,"01_TPM","TPM_summary_LP_HP_and_per_sample.csv")))

# ---------- 02_Secretome: ligand classification (reuses catalog annotation fixed in PART 5) ----------
message("LR module: classifying secretome catalog into ligand / non-ligand categories...")
vesicle_classes <- c("ESCRT","Exosomes","Membrane organizers","Microvesicles")
ligand_annotated <- secret %>%
  mutate(
    LR_role = case_when(
      Functional_class %in% vesicle_classes ~ "EV biogenesis/trafficking machinery (no established ligand activity)",
      grepl("receptor",Functional_class,ignore.case=TRUE) ~ "Membrane receptor subject to shedding (NOT a ligand)",
      Molecular_class=="Circulating candidate" ~ "Candidate extracellular ligand",
      TRUE ~ "Unclassified"
    ),
    is_ligand_candidate = LR_role=="Candidate extracellular ligand"
  )
write_with_retry(function() write_csv(ligand_annotated,file.path(LR_OUT_DIR,"02_Secretome","Secretome_All_candidates.csv")))
write_with_retry(function() write_csv(ligand_annotated %>% dplyr::filter(Direction=="LP_up"),file.path(LR_OUT_DIR,"02_Secretome","Secretome_LP_up.csv")))
write_with_retry(function() write_csv(ligand_annotated %>% dplyr::filter(Direction=="HP_up"),file.path(LR_OUT_DIR,"02_Secretome","Secretome_HP_up.csv")))
ligand_candidates <- ligand_annotated %>% dplyr::filter(is_ligand_candidate) %>% distinct(symbol_upper,.keep_all=TRUE)
message("  Ligand candidates (excl. EV machinery and shed receptors): ",nrow(ligand_candidates)," of ",nrow(cat_df)," catalog genes")

# ---------- 03_OmniPath ----------
message("LR module: querying OmniPath (organism-resolution helpers patched; see PART 6 header note #2)...")
.ensembl_species_fallback <- data.frame(`Common name`=c("Human","Mouse"),`Scientific name`=c("Homo sapiens","Mus musculus"),`Taxon ID`=c(9606L,10090L),check.names=FALSE)
.oma_species_fallback <- data.frame(oma_code=c("HUMAN","MOUSE"),ncbi_tax_id=c(9606L,10090L),latin_name=c("Homo sapiens","Mus musculus"),genome_source=c("Ensembl","Ensembl"),oma_version=c(NA_character_,NA_character_),gtdb_tax_id=c(NA_integer_,NA_integer_))
assignInNamespace("ensembl_organisms_raw",function() .ensembl_species_fallback,ns="OmnipathR")
assignInNamespace("oma_organisms",function() .oma_species_fallback,ns="OmnipathR")
omnipath_raw <- tryCatch(OmnipathR::intercell_network(organism=9606),error=function(e) e)
if (inherits(omnipath_raw,"error"))
  stop("OmniPath query failed even after patching the known-broken organism-resolution helpers: ",
       conditionMessage(omnipath_raw),". Per protocol, no fabricated interaction data is substituted; ",
       "re-run once omnipathdb.org is reachable.")
writeLines(c(paste("OmnipathR package version:",as.character(utils::packageVersion("OmnipathR"))),
             paste("Query organism: 9606 (human; OmniPath's native curation species)"),
             paste("Retrieval date:",Sys.Date()),
             paste("Rows retrieved:",nrow(omnipath_raw))),
           file.path(LR_OUT_DIR,"03_OmniPath","omnipath_provenance.txt"))
lr_edges_human <- omnipath_raw %>%
  dplyr::filter(transmitter_intercell_source==TRUE,receiver_intercell_target==TRUE) %>%
  distinct(source_genesymbol,target_genesymbol,.keep_all=TRUE)
write_with_retry(function() write_csv(lr_edges_human %>% dplyr::select(source_genesymbol,target_genesymbol,is_directed,
                  is_stimulation,is_inhibition,sources,n_resources,n_references,category_intercell_source,category_intercell_target),
                  file.path(LR_OUT_DIR,"03_OmniPath","OmniPath_human_ligand_receptor_edges.csv")))
message("  OmniPath human ligand->receptor edges (transmitter->receiver): ",nrow(lr_edges_human))

# IMPORTANT: category_intercell_source/target above come from intercell_network()'s
# already-joined, deduplicated edge table, where a gene's category can be picked
# somewhat arbitrarily among several it carries across different source databases
# (confirmed by inspection: e.g. a LIF->STAT3/JAK1/MAPK1 text-mined kinase-substrate
# edge showed category_intercell_target=="receptor", while the real LIF->IL6ST/LIFR
# cytokine-receptor edges showed "adhesion"). The "receiver" boolean alone is also
# too permissive: it is TRUE for any node that can receive a signal in ANY resource,
# including single-resource, low-confidence calls (e.g. STAT3 is tagged category=
# "receptor" by one resource, scConnect, consensus_score=1 out of ~22 possible).
# A target is only accepted as a genuine cell-surface receptor below if it (or, for
# a complex, ALL of its subunits) has an explicit category=="receptor" annotation
# in OmnipathR::intercell() with consensus_score >= RECEPTOR_CONSENSUS_THRESHOLD --
# i.e., multiple independent curated resources agree, not just one text-mining hit.
RECEPTOR_CONSENSUS_THRESHOLD <- 5
intercell_hs <- OmnipathR::intercell(organism=9606)
receptor_genes_hs <- intercell_hs %>%
  dplyr::filter(category=="receptor",consensus_score>=RECEPTOR_CONSENSUS_THRESHOLD) %>%
  distinct(genesymbol) %>% pull(genesymbol)
message("  Human genes meeting receptor category + consensus_score>=",RECEPTOR_CONSENSUS_THRESHOLD,": ",length(receptor_genes_hs))

# Human -> mouse ortholog translation (babelgene; local, no network dependency).
# Complex targets are encoded by OmniPath as "COMPLEX:GENE1_GENE2"; their
# individual subunit symbols must be queried too, not just the raw complex string.
raw_syms <- unique(c(lr_edges_human$source_genesymbol,lr_edges_human$target_genesymbol))
complex_syms <- raw_syms[grepl("^COMPLEX:",raw_syms)]
simple_syms <- raw_syms[!grepl("^COMPLEX:",raw_syms)]
complex_subunit_syms <- unique(unlist(lapply(complex_syms,function(x) strsplit(sub("^COMPLEX:","",x),"_",fixed=TRUE)[[1]])))
human_genes_needed <- unique(c(simple_syms,complex_subunit_syms))
orth <- babelgene::orthologs(genes=human_genes_needed,species="mouse",human=TRUE)
orth_ambiguous <- orth %>% dplyr::count(human_symbol) %>% dplyr::filter(n>1)
write_with_retry(function() write_csv(orth_ambiguous,file.path(LR_OUT_DIR,"03_OmniPath","Ambiguous_human_mouse_orthologs.csv")))
orth_map <- orth %>% arrange(desc(support)) %>% distinct(human_symbol,.keep_all=TRUE) %>%
  transmute(human_symbol,mouse_symbol=toupper(symbol))
message("  Human genes needing mouse orthologs: ",length(human_genes_needed),
        "; resolved 1:1 (best support kept if ambiguous): ",nrow(orth_map),
        "; ambiguous (>1 mouse ortholog): ",nrow(orth_ambiguous))

# ---------- 04_LR_Curated ----------
message("LR module: curating ligand-receptor pairs against expression...")
is_complex <- function(x) grepl("^COMPLEX:",x)
# OmniPath encodes complexes as "COMPLEX:GENE1_GENE2_..." in the genesymbol field already
complex_components <- function(x) strsplit(sub("^COMPLEX:","",x),"_",fixed=TRUE)[[1]]
expr_lookup <- setNames(pmax(tpm_summary$mean_TPM_LP,tpm_summary$mean_TPM_HP,na.rm=TRUE),tpm_summary$symbol_upper)
tpm_lp_lookup <- setNames(tpm_summary$mean_TPM_LP,tpm_summary$symbol_upper)
tpm_hp_lookup <- setNames(tpm_summary$mean_TPM_HP,tpm_summary$symbol_upper)

translate_receptor <- function(target_field) {
  if (is_complex(target_field)) {
    comps_hs <- complex_components(target_field)
    comps_mm <- orth_map$mouse_symbol[match(comps_hs,orth_map$human_symbol)]
    not_receptor <- !comps_hs %in% receptor_genes_hs
    label_parts <- ifelse(is.na(comps_mm),paste0(comps_hs,"(no mouse ortholog)"),
                    ifelse(not_receptor,paste0(comps_mm,"(not receptor-annotated)"),comps_mm))
    list(label=paste(label_parts,collapse="+"),subunits=comps_mm,is_complex=TRUE,
         all_receptor_annotated=!any(not_receptor))
  } else {
    mm <- orth_map$mouse_symbol[match(target_field,orth_map$human_symbol)]
    is_rec <- target_field %in% receptor_genes_hs
    list(label=mm,subunits=mm,is_complex=FALSE,all_receptor_annotated=is_rec)
  }
}
subunit_status <- function(subunits,all_receptor_annotated) {
  if (any(is.na(subunits))) return("Incomplete: at least one subunit has no mouse ortholog")
  if (!all_receptor_annotated) return(paste0("Not accepted as receptor: lacks OmniPath category=='receptor' with consensus_score>=",RECEPTOR_CONSENSUS_THRESHOLD," for at least one subunit"))
  paste(sprintf("%s(TPM_LP=%.2f,TPM_HP=%.2f,%s)",subunits,
                tpm_lp_lookup[subunits] %>% tidyr::replace_na(0),
                tpm_hp_lookup[subunits] %>% tidyr::replace_na(0),
                ifelse(!is.na(expr_lookup[subunits]) & expr_lookup[subunits]>=RECEPTOR_TPM_THRESHOLD,"expressed","below_threshold")),
        collapse="; ")
}
receptor_expressed <- function(subunits,all_receptor_annotated) {
  if (any(is.na(subunits)) || !all_receptor_annotated) return(FALSE)
  all(!is.na(expr_lookup[subunits]) & expr_lookup[subunits]>=RECEPTOR_TPM_THRESHOLD)
}

lr_edges_candidate_ligands <- lr_edges_human %>%
  left_join(orth_map,by=c("source_genesymbol"="human_symbol")) %>%
  dplyr::rename(ligand_mouse_symbol=mouse_symbol) %>%
  dplyr::filter(ligand_mouse_symbol %in% ligand_candidates$symbol_upper)
message("  OmniPath edges whose ligand matches our secretome ligand candidates: ",nrow(lr_edges_candidate_ligands))

`%||%` <- function(a,b) if (is.null(a)||length(a)==0||is.na(a)) b else a
master_rows <- vector("list",nrow(lr_edges_candidate_ligands))
for (i in seq_len(nrow(lr_edges_candidate_ligands))) {
  row <- lr_edges_candidate_ligands[i,]
  rt <- translate_receptor(row$target_genesymbol)
  master_rows[[i]] <- tibble(
    ligand_mouse_symbol=row$ligand_mouse_symbol, ligand_human_symbol=row$source_genesymbol,
    receptor_label=rt$label %||% NA_character_, receptor_human_symbol=row$target_genesymbol,
    is_receptor_complex=rt$is_complex, receptor_subunit_status=subunit_status(rt$subunits,rt$all_receptor_annotated),
    receptor_expressed=receptor_expressed(rt$subunits,rt$all_receptor_annotated),
    is_directed=row$is_directed,is_stimulation=row$is_stimulation,is_inhibition=row$is_inhibition,
    interaction_sources=row$sources,n_resources=row$n_resources,n_references=row$n_references
  )
}
lr_master <- bind_rows(master_rows) %>%
  left_join(ligand_candidates %>% dplyr::select(symbol_upper,gene_symbol,Direction,qval,lfc,Functional_class,Evidence_notes),
            by=c("ligand_mouse_symbol"="symbol_upper")) %>%
  distinct(ligand_mouse_symbol,receptor_label,.keep_all=TRUE)

lr_curated <- lr_master %>% dplyr::filter(receptor_expressed)
lr_excluded <- lr_master %>% dplyr::filter(!receptor_expressed) %>%
  mutate(exclusion_reason=dplyr::case_when(
    grepl("no mouse ortholog|Incomplete",receptor_subunit_status) ~ "Receptor/complex subunit has no reliable mouse ortholog",
    grepl("^Not accepted as receptor",receptor_subunit_status) ~ receptor_subunit_status,
    TRUE ~ paste0("Receptor (or a required complex subunit) below TPM threshold (",RECEPTOR_TPM_THRESHOLD,"): ",receptor_subunit_status)))
no_partner_ligands <- ligand_candidates %>% dplyr::filter(!symbol_upper %in% lr_master$ligand_mouse_symbol) %>%
  transmute(ligand_mouse_symbol=symbol_upper,gene_symbol,Direction,qval,lfc,
            exclusion_reason="No OmniPath-curated receptor interaction found for this ligand (human ortholog)")
lr_excluded_full <- bind_rows(
  lr_excluded %>% dplyr::select(ligand_mouse_symbol,gene_symbol,Direction,qval,lfc,receptor_label,exclusion_reason),
  no_partner_ligands
)
write_with_retry(function() write_csv(lr_master,file.path(LR_OUT_DIR,"04_LR_Curated","Ligand_Receptor_Master_Curated.csv")))
write_with_retry(function() write_csv(lr_curated %>% dplyr::filter(Direction=="LP_up"),file.path(LR_OUT_DIR,"04_LR_Curated","Ligand_Receptor_LP_up.csv")))
write_with_retry(function() write_csv(lr_curated %>% dplyr::filter(Direction=="HP_up"),file.path(LR_OUT_DIR,"04_LR_Curated","Ligand_Receptor_HP_up.csv")))
write_with_retry(function() write_csv(lr_excluded_full,file.path(LR_OUT_DIR,"04_LR_Curated","Excluded_Interactions_With_Reasons.csv")))
message("  Curated pairs with an expressed receptor: ",nrow(lr_curated)," (",sum(lr_curated$Direction=="LP_up")," LP_up-ligand, ",
        sum(lr_curated$Direction=="HP_up")," HP_up-ligand); excluded: ",nrow(lr_excluded_full))

# Receptor-threshold sensitivity analysis. Restricted to rows that already pass the
# categorical gate (OmniPath category=='receptor', consensus_score>=RECEPTOR_CONSENSUS_THRESHOLD,
# valid mouse ortholog for every subunit) -- varying the TPM cutoff cannot rescue a
# row that fails that gate, so including those would understate/misstate sensitivity.
lr_category_valid <- lr_master %>%
  dplyr::filter(!grepl("no mouse ortholog|Incomplete|^Not accepted as receptor",receptor_subunit_status))
thresh_grid <- c(0.5,1,2,5,10)
sens <- lapply(thresh_grid,function(th) {
  n_pass <- sum(sapply(lr_category_valid$receptor_label,function(lbl) {
    if (is.na(lbl)) return(FALSE)
    subs <- strsplit(lbl,"+",fixed=TRUE)[[1]]
    all(!is.na(expr_lookup[subs]) & expr_lookup[subs]>=th)
  }))
  tibble(TPM_threshold=th,n_receptor_interactions_passing=n_pass,n_category_valid_candidate_interactions=nrow(lr_category_valid))
}) %>% bind_rows()
write_with_retry(function() write_csv(sens,file.path(LR_OUT_DIR,"08_SupplementaryTables","Receptor_TPM_threshold_sensitivity.csv")))

# ---------- 05_CommunicationScores ----------
message("LR module: computing Communication Scores...")
get_mean <- function(symbols,lookup) { v <- lookup[symbols]; if(any(is.na(v))) NA_real_ else mean(v) }
get_sample_val <- function(symbols,sample_col) {
  v <- tpm_summary[[sample_col]][match(symbols,tpm_summary$symbol_upper)]
  if (any(is.na(v))) NA_real_ else mean(v)
}
cs_table <- lr_curated %>% rowwise() %>% mutate(
  receptor_subunits=list(strsplit(receptor_label,"+",fixed=TRUE)[[1]]),
  TPM_ligand_LP=get_mean(ligand_mouse_symbol,tpm_lp_lookup), TPM_ligand_HP=get_mean(ligand_mouse_symbol,tpm_hp_lookup),
  TPM_receptor_LP=get_mean(unlist(receptor_subunits),tpm_lp_lookup), TPM_receptor_HP=get_mean(unlist(receptor_subunits),tpm_hp_lookup),
  CS_LP=TPM_ligand_LP*TPM_receptor_LP, CS_HP=TPM_ligand_HP*TPM_receptor_HP,
  Delta_CS_log2=log2((CS_HP+CS_EPSILON)/(CS_LP+CS_EPSILON))
) %>% ungroup()
for (s in sample_cols_present) {
  cs_table[[paste0("CS_",s)]] <- vapply(seq_len(nrow(cs_table)),function(i) {
    subs <- cs_table$receptor_subunits[[i]]
    lig_v <- tpm_df[[s]][match(cs_table$ligand_mouse_symbol[i],tpm_df$symbol_upper)]
    rec_v <- mean(tpm_df[[s]][match(subs,tpm_df$symbol_upper)])
    if (is.na(lig_v)||is.na(rec_v)) NA_real_ else lig_v*rec_v
  },numeric(1))
}
cs_out <- cs_table %>% dplyr::select(-receptor_subunits) %>%
  dplyr::select(ligand_mouse_symbol,gene_symbol,receptor_label,is_receptor_complex,receptor_subunit_status,
                interaction_sources,n_resources,n_references,Direction,qval,lfc,
                TPM_ligand_LP,TPM_ligand_HP,TPM_receptor_LP,TPM_receptor_HP,CS_LP,CS_HP,Delta_CS_log2,
                dplyr::starts_with("CS_S"))
write_with_retry(function() write_csv(cs_out,file.path(LR_OUT_DIR,"05_CommunicationScores","LLC1_Ligand_Receptor_Communication_Scores.csv")))
writeLines(c(paste("Pseudocount epsilon used in Delta_CS_log2 = log2((CS_HP+eps)/(CS_LP+eps)):",CS_EPSILON),
             "Justification: real expressed-gene TPM products are >> epsilon; it only prevents log(0) for pairs near zero in one condition.",
             "CS = mean(TPM_ligand) x mean(TPM_receptor); for receptor complexes, mean(TPM) across required subunits.",
             "These are transcript-level coexpression-potential scores: NOT binding affinity, NOT secretion, NOT receptor activation,",
             "NOT measured signaling intensity, and NOT evidence of autocrine signaling in individual cells.",
             "No significance test is applied to Delta_CS (no inferential procedure was prespecified for it)."),
           file.path(LR_OUT_DIR,"05_CommunicationScores","README_interpretation_caveats.txt"))

# ---------- 06/07 Sankey (LP-enriched and HP-enriched ligands) ----------
message("LR module: building Sankey diagrams...")
make_lr_sankey <- function(direction_filter,cs_col,out_dir,title_txt) {
  dat <- cs_out %>% dplyr::filter(Direction==direction_filter,!is.na(.data[[cs_col]]),.data[[cs_col]]>0)
  if (!nrow(dat)) { message("    No curated, expressed interactions for ",direction_filter,"; skipping Sankey."); return(invisible(NULL)) }
  dat <- dat %>% distinct(ligand_mouse_symbol,receptor_label,.keep_all=TRUE)
  nodes <- data.frame(name=unique(c(dat$ligand_mouse_symbol,dat$receptor_label)))
  links_expr <- dat %>% transmute(source=match(ligand_mouse_symbol,nodes$name)-1L,
                                   target=match(receptor_label,nodes$name)-1L,
                                   value=.data[[cs_col]])
  html_expr <- networkD3::sankeyNetwork(Links=as.data.frame(links_expr),Nodes=nodes,Source="source",Target="target",
                                         Value="value",NodeID="name",fontSize=13,nodeWidth=24,sinksRight=TRUE)
  write_with_retry(function() save_selfcontained_widget(html_expr,file.path(out_dir,paste0("Sankey_",direction_filter,"_CommunicationScore.html"))))
  links_count <- dat %>% transmute(source=match(ligand_mouse_symbol,nodes$name)-1L,
                                    target=match(receptor_label,nodes$name)-1L,value=1)
  html_count <- networkD3::sankeyNetwork(Links=as.data.frame(links_count),Nodes=nodes,Source="source",Target="target",
                                          Value="value",NodeID="name",fontSize=13,nodeWidth=24,sinksRight=TRUE)
  write_with_retry(function() save_selfcontained_widget(html_count,file.path(out_dir,paste0("Sankey_",direction_filter,"_GenePairCount_robustness.html"))))
  # Static alluvial styled like LLC1_Master_Transcriptomics_Pipeline's PARTE 5 LR
  # Sankeys (make_lr_sankey): geom_alluvium/geom_stratum with a grey30 border,
  # grey92 nodes, theme_minimal with blank y-axis text and no panel grid, and the
  # "Comunicacion LLC1: ..." title convention. Ligands are colored with this
  # project's established categorical palette (same hues as the 07_Lollipop
  # figures) instead of master's ad hoc make_distinct_palette, for consistency
  # across the project; unlike master's final version, strata keep text labels
  # here (readable without manual PowerPoint annotation).
  ligand_pal_hex <- c("#2a78d6","#eb6834","#1baf7a","#eda100","#e87ba4","#008300","#6250d6","#e34948")
  ligand_levels <- unique(dat$ligand_mouse_symbol)
  ligand_colors <- setNames(ligand_pal_hex[((seq_along(ligand_levels)-1) %% length(ligand_pal_hex))+1],ligand_levels)
  p_static <- ggplot(dat,aes(axis1=ligand_mouse_symbol,axis2=receptor_label,y=.data[[cs_col]])) +
    ggalluvial::geom_alluvium(aes(fill=ligand_mouse_symbol),width=1/6,alpha=0.9,color="grey30",linewidth=0.15) +
    ggalluvial::geom_stratum(width=1/6,fill="grey92",color="grey30") +
    geom_text(stat=ggalluvial::StatStratum,aes(label=after_stat(stratum)),size=3.2) +
    scale_x_discrete(limits=c("Ligand","Receptor"),expand=c(.18,.18)) +
    scale_fill_manual(values=ligand_colors,name="Ligand") +
    labs(title=title_txt,
         subtitle=paste0("Width = Communication Score (",cs_col,")"),y=paste0("Communication Score (",cs_col,")")) +
    theme_minimal(base_size=13) +
    theme(axis.text.y=element_blank(),panel.grid=element_blank(),legend.position="right")
  pdf_h <- max(5,length(unique(c(dat$ligand_mouse_symbol,dat$receptor_label)))*0.5+2)
  write_with_retry(function() ggsave(file.path(out_dir,paste0("Sankey_",direction_filter,"_static.pdf")),p_static,width=9,height=pdf_h,limitsize=FALSE))
  write_with_retry(function() ggsave(file.path(out_dir,paste0("Sankey_",direction_filter,"_static.png")),p_static,width=9,height=pdf_h,dpi=300,limitsize=FALSE))
  write_with_retry(function() write_csv(dat,file.path(out_dir,paste0("Sankey_",direction_filter,"_data.csv"))))
}
make_lr_sankey("LP_up","CS_LP",file.path(LR_OUT_DIR,"06_Sankey_LP"),
                "Putative autocrine ligand-receptor interactions associated with low-passage LLC1 cells")
make_lr_sankey("HP_up","CS_HP",file.path(LR_OUT_DIR,"07_Sankey_HP"),
                "Putative autocrine ligand-receptor interactions associated with high-passage LLC1 cells")

# ---------- 10_AllExpressed_Crosstalk: full baseline landscape, not filtered to DE-significant ligands ----------
# Rationale: with n=3/group, many real shifts in autocrine/paracrine potential will
# not clear a strict FDR cutoff on the LIGAND side alone. This view keeps every
# curated, receptor-validated pair (lr_curated) regardless of the ligand's own
# significance, so a trend in Communication Score (even non-significant) can still
# help justify hypotheses about passage-dependent crosstalk remodeling -- it is
# still coexpression-potential only, never evidence of an established change.
message("LR module: building the full expressed-pairs crosstalk landscape (not filtered to DE-significant ligands)...")
ALL_DIR <- file.path(LR_OUT_DIR,"10_AllExpressed_Crosstalk")
dir.create(ALL_DIR,recursive=TRUE,showWarnings=FALSE)
dat_all <- cs_out %>% dplyr::filter(!is.na(CS_LP),!is.na(CS_HP),(CS_LP>0|CS_HP>0)) %>%
  distinct(ligand_mouse_symbol,receptor_label,.keep_all=TRUE) %>%
  mutate(mean_CS=(CS_LP+CS_HP)/2,is_passage_significant=Direction %in% c("LP_up","HP_up"))
write_with_retry(function() write_csv(dat_all %>% arrange(desc(abs(Delta_CS_log2))),
                  file.path(ALL_DIR,"All_expressed_LR_pairs_ranked_by_DeltaCS.csv")))
sig_ligands <- unique(dat_all$ligand_mouse_symbol[dat_all$is_passage_significant])
message("  All expressed, receptor-validated ligand-receptor pairs (any Direction): ",nrow(dat_all),
        "; from a passage-significant ligand: ",sum(dat_all$is_passage_significant)," (",paste(sig_ligands,collapse=", "),")")
if (nrow(dat_all)>0) {
  nodes_all <- data.frame(name=unique(c(dat_all$ligand_mouse_symbol,dat_all$receptor_label)))
  r_range <- range(dat_all$Delta_CS_log2,na.rm=TRUE)
  # Static figure: a ligand x receptor dot plot (CellChat/CellPhoneDB convention),
  # not an alluvial/Sankey. With 8 ligands and 27 receptors of very unequal flow,
  # an alluvial diagram forces many receptor strata into a sliver a few pixels
  # tall, so even repelled labels (tried first) end up visually detached from
  # their stratum and read as mismatched. A dot plot gives every receptor its own
  # full-height row regardless of its Communication Score, so labels never compete
  # for space. Ligands are ordered by total mean CS (strongest first); each
  # receptor is placed under its single strongest ligand (ties broken by CS) and
  # ordered by CS within that group, so related receptors cluster visually.
  ligand_order <- dat_all %>% group_by(ligand_mouse_symbol) %>%
    summarise(tot=sum(mean_CS),.groups="drop") %>% arrange(desc(tot)) %>% pull(ligand_mouse_symbol)
  receptor_order <- dat_all %>% group_by(receptor_label) %>% slice_max(mean_CS,n=1,with_ties=FALSE) %>%
    ungroup() %>% mutate(ligand_rank=match(ligand_mouse_symbol,ligand_order)) %>%
    arrange(ligand_rank,desc(mean_CS)) %>% pull(receptor_label)
  dat_all_plot <- dat_all %>%
    mutate(ligand_mouse_symbol=factor(ligand_mouse_symbol,levels=ligand_order),
           receptor_label=factor(receptor_label,levels=rev(receptor_order)))
  x_labels <- setNames(paste0(ligand_order,ifelse(ligand_order %in% sig_ligands,"*","")),ligand_order)
  p_all <- ggplot(dat_all_plot,aes(x=ligand_mouse_symbol,y=receptor_label)) +
    geom_point(aes(size=mean_CS,fill=Delta_CS_log2),shape=21,color="grey30",stroke=0.3) +
    scale_size_continuous(name="Mean CS\n((CS_LP+CS_HP)/2)",range=c(2,11)) +
    scale_fill_gradient2(name="log2(CS_HP/CS_LP)",low="#E8A9A6",mid="grey88",high="#6E96B3",midpoint=0,
                          breaks=c(floor(r_range[1]),0,ceiling(r_range[2]))) +
    scale_x_discrete(labels=x_labels) +
    labs(title="LLC1 communication: all expressed, receptor-validated ligand-receptor pairs",
         subtitle=paste0("Dot size = mean Communication Score; color = log2(CS_HP/CS_LP) -- shown regardless of DE significance.\n",
                          "*Ligand also significantly DE between passages",
                          if(length(sig_ligands)) paste0(" (",paste(sig_ligands,collapse=", "),")") else " (none)"),
         x="Ligand",y="Receptor") +
    theme_minimal(base_size=16) +
    theme(panel.grid=element_blank(),
          axis.text.x=element_text(angle=45,hjust=1,face="bold",size=13,color="black"),
          axis.text.y=element_text(size=13,color="black"),
          axis.title=element_text(size=15),
          plot.title=element_text(size=17,face="bold"),
          plot.subtitle=element_text(size=12),
          legend.title=element_text(size=14),
          legend.text=element_text(size=13),
          legend.position="right")
  pdf_h_all <- max(7,length(unique(dat_all$receptor_label))*0.38+3)
  write_with_retry(function() ggsave(file.path(ALL_DIR,"AllExpressed_LR_static.pdf"),p_all,width=12,height=pdf_h_all,limitsize=FALSE))
  write_with_retry(function() ggsave(file.path(ALL_DIR,"AllExpressed_LR_static.png"),p_all,width=12,height=pdf_h_all,dpi=300,limitsize=FALSE))
  links_all <- dat_all %>% transmute(source=match(ligand_mouse_symbol,nodes_all$name)-1L,
                                      target=match(receptor_label,nodes_all$name)-1L,value=mean_CS)
  html_all <- networkD3::sankeyNetwork(Links=as.data.frame(links_all),Nodes=nodes_all,Source="source",Target="target",
                                        Value="value",NodeID="name",fontSize=13,nodeWidth=24,sinksRight=TRUE)
  write_with_retry(function() save_selfcontained_widget(html_all,file.path(ALL_DIR,"AllExpressed_LR_interactive.html")))
}

# ---------- 09_Methods_and_References ----------
methods_txt <- c(
"METHODS -- LLC1 Autocrine Ligand-Receptor Reanalysis (passage-dependent, LP vs HP)",
"",
"Experimental design and differential expression. RNA-seq of Lewis lung carcinoma (LLC1, ATCC CRL-1642)",
"cells at low passage (LP, P4-P6, n=3) versus high passage (HP, P10-P14, n=3) was analyzed with DESeq2",
"(contrast High vs Low; positive log2FoldChange = enriched in HP, negative = enriched in LP). This",
"differential expression analysis, the experimental design, and the normalized expression data were not",
"modified for this module; they are reused from the validated base reanalysis in this same script.",
"",
"Gene annotation. Ensembl gene identifiers were mapped to mouse gene symbols via org.Mm.eg.db, reusing",
"the mapping already performed and QC-checked in the base reanalysis (duplicated/ambiguous symbols are",
"resolved by keeping, per symbol, the row with the largest |Wald statistic|; see 00_QC).",
"",
"TPM calculation. Raw (non-normalized) counts were taken from the validated DESeqDataSet. Gene length was",
"defined as the union of exonic coordinates per gene (GenomicRanges::reduce on exonsBy(by='gene')), summed",
"to a single exonic length in bp, matching the historical pipeline's definition. Length source: the live",
"Ensembl BioMart service used historically (GRCm39) was unreachable from the analysis machine (tested with",
"the default host, an explicit host, and a dated archive mirror -- all failed or timed out), so lengths",
"were instead computed from EnsDb.Mmusculus.v79 (Ensembl release 79, GRCm38), an offline, Ensembl-based",
"annotation opened directly via its SQLite file with the ensembldb package (its CRAN/Bioconductor wrapper",
"package would not install on this machine; the underlying data and query engine are unaffected). TPM was",
"computed per sample as RPK = counts / (length_kb), TPM = 1e6 x RPK / sum(RPK). TPM was used only for",
"expression-level description and the Communication Score below, never for differential-expression testing.",
"A receptor was called 'detectably expressed' at TPM >= 1 (predefined); a sensitivity analysis across",
"TPM thresholds of 0.5, 1, 2, 5 and 10 is reported in 08_SupplementaryTables/Receptor_TPM_threshold_sensitivity.csv.",
"",
"Secretome-associated ligand candidate list. A previously constructed catalog of 145 genes (31 ESCRT, 14",
"membrane-organizer, 28 exosome-associated, 19 microvesicle-associated, and 53 genes supported by literature",
"on proteins measured in mouse serum/plasma) was intersected with the DESeq2 results. EV biogenesis/",
"trafficking machinery genes (ESCRT/Exosomes/Membrane organizers/Microvesicles) and genes annotated as",
"membrane receptors subject to shedding (e.g., EGFR) were explicitly excluded from ligand status and kept",
"only in the full annotation table; only the literature-supported circulating-protein genes not already",
"classified as receptors were treated as ligand candidates.",
"",
"Ligand-receptor database. Curated ligand-receptor interactions were retrieved from OmniPath via OmnipathR::",
"intercell_network(), filtered to edges where the source carries a transmitter/ligand role and the target a",
"receiver/receptor role. The installed OmnipathR version resolves its organism argument by web-scraping two",
"external species-list pages (Ensembl and OMA), both of which have changed format since that OmnipathR",
"release and broke every organism-aware call, including for organism=9606 (human, the default/native",
"curation species). The two internal helper functions were patched in-session with static 2-row lookup",
"tables supplying only the same stable public fact those pages served (NCBI taxon ID and scientific name",
"for human and mouse) -- no interaction data was fabricated or substituted. A target gene (or, for a",
"receptor complex, every one of its subunits) was accepted as a genuine cell-surface receptor only if it",
"carries an explicit category=='receptor' annotation in OmnipathR::intercell() with consensus_score >= 5",
"(i.e., multiple independent curated resources agree) -- the broader 'receiver' role flag used by",
"intercell_network()'s pre-joined edge table proved too permissive on inspection (e.g., a single",
"low-confidence, single-resource annotation labeled STAT3, a transcription factor, as a 'receptor', while",
"collapsing the correct IL6ST/LIFR cytokine-receptor annotations under an unrelated category); interactions",
"targeting a gene that fails this categorical gate are recorded in Excluded_Interactions_With_Reasons.csv.",
"Interactions were retrieved for human and translated to mouse orthologs with the babelgene package (local reference table, no live query);",
"genes with more than one candidate mouse ortholog were flagged (Ambiguous_human_mouse_orthologs.csv) and",
"resolved by keeping the highest-support ortholog. Receptor complexes reported by OmniPath (e.g.,",
"LIF receptor = LIFR + IL6ST) were required to have ALL subunits pass the expression threshold to be",
"retained; per-subunit expression status is recorded for every curated interaction.",
"",
"Communication Score. For each curated, expressed ligand-receptor pair, CS_LP = mean(TPM_ligand in LP) x",
"mean(TPM_receptor in LP) (mean across subunits for complexes), and analogously CS_HP. Delta_CS =",
"log2((CS_HP + 0.01) / (CS_LP + 0.01)); the pseudocount (0.01) is negligible relative to any genuinely",
"expressed gene's TPM and only prevents log(0). Per-sample scores (matched ligand/receptor TPM within the",
"same biological replicate) are also reported. These scores describe transcript-level coexpression",
"potential only: they are not binding affinity, do not demonstrate secretion or receptor activation, are",
"not a measure of signaling intensity, and do not establish autocrine signaling in individual cells. No",
"significance test is applied to Delta_CS, since no inferential procedure was prespecified for it.",
"",
"Visualization. Two independent Sankey diagrams (ligand -> receptor) were built per passage state (LP-",
"enriched ligands; HP-enriched ligands), using identical category definitions and comparable score scales:",
"an interactive HTML version weighted by Communication Score, a second interactive HTML weighted by gene-",
"pair counts (robustness check), and a static vector (PDF) alluvial diagram via ggalluvial. A third,",
"complementary view (10_AllExpressed_Crosstalk) shows every curated, receptor-validated pair regardless of",
"whether the ligand itself reached DE significance between passages, colored by log2(CS_HP/CS_LP): with",
"n=3 biological replicates per group, a real shift in autocrine/paracrine potential may not clear a strict",
"FDR cutoff on the ligand side alone, so this view is offered to help generate hypotheses about passage-",
"dependent crosstalk remodeling -- it carries the same caveats as the Communication Score itself (not",
"significance-tested, not a measure of signaling intensity) and should be read as descriptive, not confirmatory.",
"",
"Limitations. This analysis establishes, at most: (1) ligand transcriptional enrichment, (2) receptor",
"expression, (3) biologically documented ligand-receptor compatibility (OmniPath curation), and (4)",
"coexpression-based interaction potential. It does NOT establish experimentally demonstrated signaling,",
"ligand secretion, receptor activation, or autocrine communication between individual cells; functional",
"validation would be required for any of those claims.",
"",
"References (see also 03_OmniPath/omnipath_provenance.txt for the exact retrieval date and package version):",
"- Turei D et al. (2021) Molecular Systems Biology 17:e9923. OmniPath: guidelines and gold standard for",
"  biological knowledge. doi:10.15252/msb.20209923",
"- Love MI, Huber W, Anders S (2014) Genome Biology 15:550. DESeq2. doi:10.1186/s13059-014-0550-8",
"- Rainer J et al. ensembldb: Bioconductor package for Ensembl-based annotation.",
"  https://bioconductor.org/packages/ensembldb",
"- babelgene R package (human-mouse-rat ortholog mapping): https://cran.r-project.org/package=babelgene"
)
write_with_retry(function() writeLines(methods_txt,file.path(LR_OUT_DIR,"09_Methods_and_References","Methods.txt")))
message("LR module done. Inspect 09_Methods_and_References/Methods.txt and 04_LR_Curated/Excluded_Interactions_With_Reasons.csv BEFORE interpreting the Sankeys.")
