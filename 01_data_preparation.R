## ============================================================
## 01_data_preparation.R
## Load VCF, apply QC, match LENS IDs, filter collinear env vars
## Outputs: results/lentil_geno_full.rds, lentil_geno_italy.rds,
##          lentil_meta_full.rds, lentil_meta_italy.rds,
##          lentil_bioclim.rds, lentil_snp_info.rds
## ============================================================
source("00_config.R")
library(vcfR)
library(dplyr)
library(tidyr)

## ── [1/6] Load VCF ──────────────────────────────────────────────────────────
cat("[1/6] Loading VCF:", VCF_FILE, "\n")
vcf <- read.vcfR(VCF_FILE, verbose = FALSE)
cat("  SNPs:", nrow(vcf@fix), "  Samples:", ncol(vcf@gt) - 1, "\n")

## ── [2/6] Extract genotype matrix ───────────────────────────────────────────
cat("[2/6] Extracting genotype matrix...\n")
gt_raw <- extract.gt(vcf, element = "GT", as.numeric = FALSE)
## extract.gt returns markers × samples; apply(,1,) also returns markers-indexed
## Convert GT strings to 0/1/2 dosage
gt_to_dosage <- function(x) {
  x <- gsub("\\|", "/", x)
  ifelse(x == "0/0", 0L,
  ifelse(x %in% c("0/1","1/0"), 1L,
  ifelse(x == "1/1", 2L, NA_integer_)))
}

## Build numeric matrix (markers × samples) then transpose to samples × markers
geno_num <- apply(gt_raw, 1, gt_to_dosage)
## apply over rows of a matrix returns samples × markers already (transposes)
## Assign correct dimnames
rownames(geno_num) <- colnames(gt_raw)        # samples
colnames(geno_num) <- {                        # marker IDs from VCF
  ids <- vcf@fix[, "ID"]
  if (all(is.na(ids)) || all(ids == ".")) {
    paste(vcf@fix[,"CHROM"], vcf@fix[,"POS"], sep = "_")
  } else {
    ids
  }
}
cat("  Geno matrix:", nrow(geno_num), "samples ×", ncol(geno_num), "SNPs\n")

## ── [3/6] QC: missing rate filter ───────────────────────────────────────────
cat("[3/6] Applying QC filters (miss ≤", MISS_FILTER, ", MAF ≥", MAF_FILTER, ")...\n")
miss_per_snp <- colMeans(is.na(geno_num))
maf_per_snp  <- apply(geno_num, 2, function(x) {
  x <- x[!is.na(x)]
  p <- mean(x) / 2
  min(p, 1 - p)
})
keep_snps <- miss_per_snp <= MISS_FILTER & maf_per_snp >= MAF_FILTER
geno_qc   <- geno_num[, keep_snps, drop = FALSE]
cat("  SNPs after QC:", ncol(geno_qc), "\n")

## ── [4/6] Build SNP info table ───────────────────────────────────────────────
cat("[4/6] Building SNP info table...\n")
fix_df <- as.data.frame(vcf@fix[keep_snps, c("CHROM","POS","ID")],
                        stringsAsFactors = FALSE)
fix_df$POS <- as.integer(fix_df$POS)
fix_df$marker <- colnames(geno_qc)
rownames(fix_df) <- NULL
saveRDS(fix_df, file.path(DIR_RESULTS, "lentil_snp_info.rds"))
cat("  SNP info saved:", nrow(fix_df), "SNPs\n")

## ── [5/6] Match LENS IDs to metadata ─────────────────────────────────────────
cat("[5/6] Matching LENS IDs to metadata...\n")
meta_raw <- read.csv(LATLON_FILE, stringsAsFactors = FALSE)
cat("  Metadata rows:", nrow(meta_raw), "\n")

## Identify coordinate and ID columns
lon_col <- intersect(c("Longitude_numeric","Longitude","Lon","lon","x"), names(meta_raw))[1]
lat_col <- intersect(c("Latitude_numeric","Latitude","Lat","lat","y"),  names(meta_raw))[1]
id_col  <- intersect(c("ID","LENS_ID","Sample","sample_id","Genotype"),  names(meta_raw))[1]
pop_col <- intersect(c("Population","Area","pop","group","Region"),       names(meta_raw))[1]

if (is.na(id_col)) stop("Cannot find sample ID column in metadata. Check LATLON_FILE.")

meta_raw$sample_id_clean <- gsub("\\s+","", meta_raw[[id_col]])
rownames(geno_qc) <- gsub("\\s+","", rownames(geno_qc))

## Match on LENS number extracted from both sides
extract_lens <- function(x) regmatches(x, regexpr("LENS[-_]\\d+[-_]\\d+[-_]\\w+", x, perl=TRUE))

matched <- match(rownames(geno_qc), meta_raw$sample_id_clean)
n_matched <- sum(!is.na(matched))
cat("  Direct matches:", n_matched, "/", nrow(geno_qc), "\n")

## Build full metadata frame aligned to geno rows
meta_full <- data.frame(
  sample    = rownames(geno_qc),
  stringsAsFactors = FALSE
)
if (!is.na(lon_col)) meta_full$Longitude_numeric <- as.numeric(meta_raw[[lon_col]])[matched]
if (!is.na(lat_col)) meta_full$Latitude_numeric  <- as.numeric(meta_raw[[lat_col]])[matched]
if (!is.na(pop_col)) meta_full$Population        <- meta_raw[[pop_col]][matched]

## Italy-only panel: samples with valid coordinates and not in excluded populations
has_coords  <- !is.na(meta_full$Longitude_numeric) & !is.na(meta_full$Latitude_numeric)
not_exclude <- if (!is.na(pop_col)) {
  !(meta_full$Population %in% EXCLUDE_POPS)
} else rep(TRUE, nrow(meta_full))
italy_idx <- which(has_coords & not_exclude)
cat("  Italy+islands panel (georeferenced, non-Ethiopia):", length(italy_idx), "samples\n")

geno_full  <- geno_qc
geno_italy <- geno_qc[italy_idx, , drop = FALSE]
meta_italy <- meta_full[italy_idx, , drop = FALSE]

saveRDS(geno_full,  file.path(DIR_RESULTS, "lentil_geno_full.rds"))
saveRDS(geno_italy, file.path(DIR_RESULTS, "lentil_geno_italy.rds"))
saveRDS(meta_full,  file.path(DIR_RESULTS, "lentil_meta_full.rds"))
saveRDS(meta_italy, file.path(DIR_RESULTS, "lentil_meta_italy.rds"))

## Also write Mediterranean sample coordinates for script 10b
write.csv(meta_italy, file.path(DIR_RESULTS, "mediterranean_samples.csv"),
          row.names = FALSE, quote = FALSE)

## ── [6/6] Load bioclim data and filter collinear variables ───────────────────
cat("[6/6] Loading bioclim data and filtering collinear variables (|r| >",
    COLLINEAR_R, ")...\n")
bioclim_raw <- read.csv(BIOCLIM_FILE, stringsAsFactors = FALSE)
## Align bioclim to italy panel
bc_id_col <- intersect(names(bioclim_raw),
                       c("ID","sample","LENS_ID","Genotype","sample_id"))[1]
if (!is.na(bc_id_col)) {
  bc_idx <- match(meta_italy$sample, bioclim_raw[[bc_id_col]])
  bioclim <- bioclim_raw[bc_idx, , drop = FALSE]
} else {
  bioclim <- bioclim_raw[italy_idx, , drop = FALSE]
}

## Keep only numeric columns
num_cols <- sapply(bioclim, is.numeric)
bioclim  <- bioclim[, num_cols, drop = FALSE]
cat("  Bioclim variables before filter:", ncol(bioclim), "\n")

## Remove highly correlated variables (greedy: highest mean |r| removed first)
cor_mat <- cor(bioclim, use = "pairwise.complete.obs")
cor_mat[is.na(cor_mat)] <- 0
diag(cor_mat) <- 0

remove_cols <- character(0)
remaining   <- colnames(bioclim)
repeat {
  cm    <- cor(bioclim[, remaining, drop = FALSE], use = "pairwise.complete.obs")
  diag(cm) <- 0
  max_r <- max(abs(cm), na.rm = TRUE)
  if (max_r <= COLLINEAR_R) break
  ## Remove variable with highest mean absolute correlation
  mean_r <- colMeans(abs(cm), na.rm = TRUE)
  drop   <- names(which.max(mean_r))
  remove_cols <- c(remove_cols, drop)
  remaining   <- setdiff(remaining, drop)
}

bioclim_filt <- bioclim[, remaining, drop = FALSE]
cat("  Bioclim variables after filter:", ncol(bioclim_filt),
    "(removed:", length(remove_cols), ")\n")
cat("  Retained:", paste(remaining, collapse=", "), "\n")

saveRDS(bioclim_filt, file.path(DIR_RESULTS, "lentil_bioclim.rds"))
saveRDS(remaining,    file.path(DIR_RESULTS, "lentil_env_vars.rds"))

cat("\n[01] Data preparation complete.\n")
cat("  Full panel:", nrow(geno_full), "samples ×", ncol(geno_full), "SNPs\n")
cat("  Italy panel:", nrow(geno_italy), "samples ×", ncol(geno_italy), "SNPs\n")
cat("  Env vars retained:", length(remaining), "\n")
