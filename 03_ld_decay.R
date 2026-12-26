## ============================================================
## 03_ld_decay.R
## LD decay estimation per chromosome and genome-wide
## Outputs: results/ld_decay_summary.csv,
##          results/ld_decay_parameters.csv,
##          results/ld_decay_genome_wide_parameters.csv,
##          figures/03_ld_decay_genome_wide.png
## ============================================================
source("00_config.R")
library(SNPRelate)
library(ggplot2)
library(dplyr)

geno_italy <- readRDS(file.path(DIR_RESULTS, "lentil_geno_italy.rds"))
snp_info   <- readRDS(file.path(DIR_RESULTS, "lentil_snp_info.rds"))

## ── Write GDS file ───────────────────────────────────────────────────────────
cat("[1/3] Creating GDS file...\n")
tmp_gds <- tempfile(fileext=".gds")
snpgdsCreateGeno(tmp_gds,
  genmat      = t(geno_italy),
  sample.id   = rownames(geno_italy),
  snp.id      = colnames(geno_italy),
  snp.chromosome = snp_info$CHROM[match(colnames(geno_italy), snp_info$marker)],
  snp.position   = snp_info$POS[match(colnames(geno_italy), snp_info$marker)],
  snpfirstdim = TRUE)
gds <- snpgdsOpen(tmp_gds)

## ── Exponential decay model ───────────────────────────────────────────────────
## Model: E[r²] = a * exp(-b * d) + c
## Half-decay: d_{1/2} = -ln(0.5 / a) / b
fit_ld_decay <- function(dist_bp, r2_vals) {
  df <- data.frame(d = dist_bp, r2 = r2_vals)
  df <- df[!is.na(df$r2) & df$d > 0, ]
  if (nrow(df) < 20) return(NULL)
  ## Nonlinear least squares
  tryCatch(
    nls(r2 ~ a * exp(-b * d) + c,
        data  = df,
        start = list(a=0.5, b=1e-6, c=0.0),
        control = nls.control(maxiter=200, warnOnly=TRUE)),
    error = function(e) NULL
  )
}

## ── Per-chromosome LD ────────────────────────────────────────────────────────
cat("[2/3] Computing per-chromosome LD decay...\n")
chroms <- unique(snp_info$CHROM)
results_list <- list()
params_list  <- list()

for (chr in chroms) {
  chr_snps <- snp_info$marker[snp_info$CHROM == chr]
  chr_snps <- intersect(chr_snps, colnames(geno_italy))
  if (length(chr_snps) < 50) next
  cat("  Chromosome:", chr, "(", length(chr_snps), "SNPs)\n")

  ld <- snpgdsLDMat(gds, snp.id=chr_snps, method="r", slide=200,
                    verbose=FALSE)
  r2 <- ld$LD^2
  ## Pairwise distances
  pos_chr <- snp_info$POS[match(chr_snps, snp_info$marker)]
  dists   <- abs(outer(pos_chr, pos_chr, "-"))

  idx_lower <- lower.tri(r2)
  df_chr <- data.frame(
    chrom = chr,
    dist  = dists[idx_lower],
    r2    = r2[idx_lower]
  )
  df_chr <- df_chr[df_chr$dist > 0 & df_chr$dist < 5e6, ]

  ## Bin and summarize
  df_chr$bin <- cut(df_chr$dist, breaks=seq(0, 5e6, 1e4), labels=FALSE)
  bin_summary <- df_chr |>
    group_by(chrom, bin) |>
    summarise(mean_r2=mean(r2,na.rm=TRUE), mid_dist=mean(dist,na.rm=TRUE), n=n(), .groups="drop")
  results_list[[chr]] <- bin_summary

  ## Fit decay model
  fit <- fit_ld_decay(bin_summary$mid_dist, bin_summary$mean_r2)
  if (!is.null(fit)) {
    co <- coef(fit)
    half <- if(co["b"] > 0) -log(0.5) / co["b"] else NA
    r2_02_dist <- if(co["b"] > 0) -log((0.2 - co["c"]) / co["a"]) / co["b"] else NA
    params_list[[chr]] <- data.frame(
      chromosome=chr, a=co["a"], b=co["b"], c=co["c"],
      half_decay=half, r2_02_distance=r2_02_dist
    )
  }
}

## ── Genome-wide ──────────────────────────────────────────────────────────────
cat("[3/3] Genome-wide LD decay...\n")
## Sample SNP pairs across all chromosomes
all_snps <- colnames(geno_italy)
set.seed(42)
samp_snps <- sample(all_snps, min(3000, length(all_snps)))
ld_all <- snpgdsLDMat(gds, snp.id=samp_snps, method="r", slide=500, verbose=FALSE)
r2_all <- ld_all$LD^2
pos_all <- snp_info$POS[match(samp_snps, snp_info$marker)]
dists_all <- abs(outer(pos_all, pos_all, "-"))
idx_lower <- lower.tri(r2_all)
df_gw <- data.frame(dist=dists_all[idx_lower], r2=r2_all[idx_lower])
df_gw <- df_gw[df_gw$dist > 0 & df_gw$dist < 1e7, ]
df_gw$bin <- cut(df_gw$dist, breaks=seq(0,1e7,1e4), labels=FALSE)
gw_bin <- df_gw |>
  group_by(bin) |>
  summarise(mean_r2=mean(r2,na.rm=TRUE), mid_dist=mean(dist,na.rm=TRUE), .groups="drop")

fit_gw <- fit_ld_decay(gw_bin$mid_dist, gw_bin$mean_r2)
gw_params <- if (!is.null(fit_gw)) {
  co <- coef(fit_gw)
  half <- if(co["b"]>0) -log(0.5)/co["b"] else NA
  r2_02 <- if(co["b"]>0) -log((0.2-co["c"])/co["a"])/co["b"] else NA
  data.frame(a=co["a"], b=co["b"], c=co["c"],
             half_decay=half, r2_02_distance=r2_02, chromosome="Genome-wide")
} else data.frame(a=NA,b=NA,c=NA,half_decay=NA,r2_02_distance=NA,chromosome="Genome-wide")

cat("  Genome-wide half-decay:", round(gw_params$half_decay/1e6, 2), "Mb\n")
cat("  r²=0.2 distance:", round(gw_params$r2_02_distance/1e6, 2), "Mb\n")

## Save
all_params <- bind_rows(params_list)
write.csv(all_params,  file.path(DIR_RESULTS, "ld_decay_parameters.csv"),          row.names=FALSE)
write.csv(gw_params,   file.path(DIR_RESULTS, "ld_decay_genome_wide_parameters.csv"), row.names=FALSE)
write.csv(bind_rows(results_list),
          file.path(DIR_RESULTS, "ld_decay_summary.csv"), row.names=FALSE)

## ── Plot ─────────────────────────────────────────────────────────────────────
pred_df <- data.frame(
  dist = seq(0, 5e6, 1e4)
)
if (!is.null(fit_gw)) {
  co <- coef(fit_gw)
  pred_df$r2 <- co["a"] * exp(-co["b"] * pred_df$dist) + co["c"]
}

p_ld <- ggplot(gw_bin, aes(mid_dist/1e6, mean_r2)) +
  geom_point(alpha=0.3, size=0.8, colour="#2C5F2D") +
  geom_line(data=pred_df, aes(dist/1e6, r2), colour="#E41A1C", linewidth=1) +
  geom_hline(yintercept=0.2, linetype="dashed", colour="grey40") +
  annotate("text", x=4, y=0.22,
           label=paste0("Half-decay: ", round(gw_params$half_decay/1e6,2), " Mb"),
           size=3.5) +
  labs(x="Distance (Mb)", y="Mean r²", title="Genome-wide LD decay") +
  theme_bw(base_size=12)

ggsave(file.path(DIR_FIGURES, "03_ld_decay_genome_wide.png"),
       p_ld, width=7, height=5, dpi=180)

snpgdsClose(gds); unlink(tmp_gds)
cat("\n[03] LD decay complete.\n")
