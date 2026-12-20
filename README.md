# Passage-dependent divergence in Lewis lung carcinoma (LLC1) cells

Analysis code for the study comparing low-passage (LP, P4–P6) and high-passage
(HP, P10–P14) LLC1 cells by RNA sequencing, quantitative morphology, confocal
organelle imaging, live-cell Ca²⁺ measurements and a multiplex immunoassay of
conditioned medium.

> **Manuscript:** Palacios-Montoya C, Milán AF, Hernández V, Rodríguez KG,
> Sepúlveda-Rivera J, Narváez-Sánchez R, Giraldo MA, Carvalho RF, Fernández GJ,
> Calderón JC. *Passage-Dependent Functional and Structural Divergence in Lewis
> Lung Carcinoma Cells: Implications for Cancer Cachexia Models.* Submitted.
> DOI to be added on acceptance.

## Data availability
The raw sequencing reads and the gene-level count matrix are deposited in NCBI
GEO under accession **GSE——— (to be added)**.

This repository contains the analysis code and the gene set enrichment result
tables cited in the manuscript (`gsea_original_run/`). The enrichment statistics
reported in Figures 2D, 3D, 4D, 5F and 6C come from these tables; gene set
membership changes between MSigDB releases, so they are provided to make those
values verifiable without re-running the analysis. No other data files are
tracked here.

The analysis also uses measurements that are provided as supplementary datasets
with the manuscript:

| Input | Where it comes from |
|---|---|
| `counts_LLC_limpio.csv`, `Factors.csv` | GEO submission |
| Confocal volume fractions | Supplementary Dataset S1 |
| Morphology and confluence per field | Supplementary Dataset S1 |
| Ca²⁺ recordings (Fluo-4, Rhod-2) | Supplementary Dataset S1 |
| Multiplex immunoassay | Supplementary Dataset S2 | GSEA result tables | `gsea_original_run/` in this repository |

## How to run

Scripts, Fiji macros, and software versions are in [`LLC1-passage-transcriptomics/`](LLC1-passage-transcriptomics/). The example below uses paths relative to the repository root once you have configured the input paths.

Every script was written against a fixed folder layout on the original analysis
machine, so **the paths at the top of each script must be edited before running**.
Set them to the folder that holds the inputs listed above. Scripts are numbered in
execution order; steps 01 and 02 must run first because everything else reads the
objects they write.

```r
# install the packages listed in LLC1-passage-transcriptomics/docs/software_versions.md, then
source("LLC1-passage-transcriptomics/R/01_deseq2_and_primary_gsea.R")
source("LLC1-passage-transcriptomics/R/02_reanalysis_gsea_leadingedge_secretome_LR.R")
# ... and so on
```

## What each script does

### Transcriptomics

| Script | Produces | Appears as |
|---|---|---|
| `LLC1-passage-transcriptomics/R/01_deseq2_and_primary_gsea.R` | DESeq2 object, differential expression table, QC, PCA, volcano, first-round GSEA | Inputs for everything below |
| `LLC1-passage-transcriptomics/R/02_reanalysis_gsea_leadingedge_secretome_LR.R` | GO BP and Reactome GSEA ranked by the signed Wald statistic, leading-edge gene selection, expanded secretome catalogue, autocrine ligand–receptor analysis | Figures 2–5 enrichment panels, Figure S4 |
| `LLC1-passage-transcriptomics/R/03_figure1_differential_expression.R` | Heatmap of the top DEGs, PCA, ranked fold changes, functional classification | Figure 1 |
| `LLC1-passage-transcriptomics/R/04_figure6_signalling_panel.R` | Curated 58-gene panel heatmap and per-category GSEA lollipops | Figure 6A, 6C |
| `LLC1-passage-transcriptomics/R/05_figure7_cell_state.R` | Proliferation, quiescence and senescence signatures from named MSigDB gene sets | Figure 7 |

### Imaging and assays

| Script | Produces | Appears as |
|---|---|---|
| `LLC1-passage-transcriptomics/R/06_morphology_confluence.R` | Adherent and rounded-cell area fractions, Welch's t-tests | Figure 2C, Figure S2B,C |
| `LLC1-passage-transcriptomics/R/imaging_and_assays/07_milliplex_extract_belysa.R` | Tidy workbook from the Belysa export: per-well concentrations, duplicate CVs, standard curves, controls | Dataset S2 |
| `LLC1-passage-transcriptomics/R/imaging_and_assays/08_milliplex_figure.R` | Five analytes on a broken ordinate with per-analyte limits of quantification | Figure 6B |
| `LLC1-passage-transcriptomics/R/imaging_and_assays/09_rhod2_statistics.R` | Rhod-2 integrated density, paired and unpaired tests, linear mixed model with cell as random effect | Figure 5D |
| `LLC1-passage-transcriptomics/R/imaging_and_assays/10_supplementary_tables_and_figures.R` | Supplementary Tables S1–S4, Dataset S1, Figures S2B,C, S4, S5 | Supporting Information |
| `LLC1-passage-transcriptomics/R/imaging_and_assays/11_statistics_dataset_S3.R` | Every comparison recomputed from raw data with assumption checks, Hedges' g and 95% CI, rank-biserial r, achieved power and minimum detectable effect | Dataset S3 |

### Fiji macros

`LLC1-passage-transcriptomics/fiji/` holds the ImageJ macros used for the morphological quantification:
total confluence per field, classification of rounded versus adherent cells, and
the combined manual workflow. They are run inside Fiji, not from R.

## Methodological notes

- Differential expression uses DESeq2 with passage group as the only explanatory
  variable and LP as reference. DEGs are defined by Benjamini–Hochberg-adjusted
  *P* < 0.05 and |log₂ fold change| ≥ 0.5; positive values mean higher in HP.
- GSEA for Figures 2–5 ranks genes by the **signed Wald statistic**, not by fold
  change, and restricts gene sets to 10–500 genes.
- Heatmap genes are selected from the leading edges of significant gene sets by a
  predefined rule, described in the Supplementary Methods. They are not hand-picked.
- The ligand–receptor analysis is **autocrine**: both ligand and receptor
  abundance come from the LLC1 RNA-seq itself, and always have. No external
  skeletal-muscle dataset was used at any stage, despite what an earlier draft of
  the manuscript stated. The communication score is the product of the mean ligand
  and mean receptor transcripts per million within each group; because receptors
  are measured in the same cells, the score does not reduce to the ligand ratio.
  What changed between versions is the source of the pairs: a hand-curated list
  was replaced by OmniPath pairs with a predefined receptor expression threshold.
- Microscopy and Ca²⁺ measurements come from several cells per coverslip, field or
  recording day, so they are not independent biological replicates. Script 11
  reports linear mixed models alongside the simple tests, and the manuscript
  treats these comparisons as exploratory.

## Reproducibility

`LLC1-passage-transcriptomics/docs/software_versions.md` lists the R version, the package versions and the
external software used. Note that `msigdbr` gene set contents change between
releases, so GSEA results are tied to the version recorded there.

## Licence

Code is released under the MIT licence (see `LICENSE`). The manuscript and its
figures are not covered by this licence.
