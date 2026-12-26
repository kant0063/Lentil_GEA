## ============================================================
## 00_config.R — Shared configuration for lentil GEA pipeline
## Source this at the top of every script: source("00_config.R")
## ============================================================

## ── Working directory ────────────────────────────────────────────────────────
## Set to the root of the project (where this file lives)
# setwd("/path/to/lentil_pipeline")

## ── Input files ──────────────────────────────────────────────────────────────
VCF_FILE      <- "../lentil_VCF.vcf"              # raw VCF from Lorenzetti et al. 2024
LATLON_FILE   <- "../Lat_long_lentil_12_5_25.csv"  # sample coordinates (LENS IDs)
BIOCLIM_FILE  <- "../Lentil_bioclim_data_extracted_V2.csv"  # WorldClim + ISRIC extractions

## Annotation files for GO enrichment (script 11/12)
## Obtain from Phytozome v13 / BLAST output
GFF_FILE      <- "../Lentil_v2_0.gff3"            # gene models (Lcu.2RBY)
TAIR_XLS      <- "../L.culinaris_tair-02032010.xls"
SPROT_XLS     <- "../L.culinaris_sprot-02032010.xls"
TREMBL_XLS    <- "../L.culinaris_trembl-02032010.xls"
GO_ANNOTATION_FILE <- NULL  # auto-built by script 11; set path if already built

## ── Output directories ───────────────────────────────────────────────────────
DIR_RESULTS <- "results"
DIR_FIGURES <- "figures"
DIR_OFFSET  <- "results/genetic_offset"
DIR_GO      <- "figures/go"

for (d in c(DIR_RESULTS, DIR_FIGURES, DIR_OFFSET, DIR_GO,
            "figures/genetic_offset")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

## ── QC thresholds ────────────────────────────────────────────────────────────
MISS_FILTER  <- 0.05   # max missing rate per SNP
LD_THRESHOLD <- 0.2    # r² threshold for LD pruning
MAF_FILTER   <- 0.05   # minor allele frequency minimum

## ── Population parameters ────────────────────────────────────────────────────
## Ethiopian accessions are excluded from spatially explicit analyses
EXCLUDE_POPS   <- c("Ethiopia")          # populations to exclude for Italy-only panel
CORE_SIZE      <- 50L                    # greedy core collection size

## ── eGWAS parameters ─────────────────────────────────────────────────────────
FDR_THRESHOLD  <- 0.20                   # Benjamini–Hochberg FDR
N_PCS_MAX      <- 3L                     # max PCs to try in model 2
LFMM_K         <- 7L                     # latent factors for LFMM2
TESS3_K_MAX    <- 7L                     # max K for TESS3

## ── Collinearity filter ───────────────────────────────────────────────────────
COLLINEAR_R    <- 0.90                   # |r| threshold to remove collinear env vars

## ── Mediterranean domain (genetic offset) ────────────────────────────────────
MED_LON_MIN  <- -10; MED_LON_MAX <- 40
MED_LAT_MIN  <-  30; MED_LAT_MAX <- 45

## ── CMIP6 models for genetic offset ──────────────────────────────────────────
CMIP6_MODELS <- c("ACCESS-ESM1-5","BCC-CSM2-MR","CanESM5",
                  "CNRM-CM6-1","IPSL-CM6A-LR","MIROC6")
CMIP6_SSPS   <- c("ssp245","ssp585")
CMIP6_PERIODS <- c("2041-2060","2081-2100")
## geodata period strings (use in geodata::cmip6_world calls)
CMIP6_PERIOD_STR <- c("2041-2060" = "2040-2060", "2081-2100" = "2061-2080")

## ── Colour palette ────────────────────────────────────────────────────────────
POP_COLORS <- c(
  Center   = "#E41A1C", Ethiopia = "#FF7F00", Greece   = "#A6D854",
  Italy    = "#4DAF4A", North    = "#377EB8", Sardinia = "#984EA3",
  Sicily   = "#F781BF", South    = "#A65628", Tunisia  = "#999999"
)

cat("Config loaded. R version:", as.character(getRversion()), "\n")
