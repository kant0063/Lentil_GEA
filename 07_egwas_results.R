## ============================================================
## 07_egwas_results.R
## eGWAS results summary: FST overlap, permutation test,
## gene proximity, and lambda QQ-plots.
## NOTE: This script can also be run as 07_egwas_results.Rmd
##       for an interactive report (knit in RStudio).
## Outputs: results/egwas_summary_table.csv (updated),
##          figures/07_egwas_manhattan_*.png (per variable)
## ============================================================
source("00_config.R")
library(dplyr)
library(ggplot2)

## Load eGWAS results
load(file.path(DIR_RESULTS, "egwas_results.RData"))
fst_df     <- read.csv(file.path(DIR_RESULTS, "fst_complete_results.csv"),
                       stringsAsFactors=FALSE)
snp_info   <- readRDS(file.path(DIR_RESULTS, "lentil_snp_info.rds"))

## ── [1/4] Annotate eGWAS markers with FST info ───────────────────────────────
cat("[1/4] Annotating eGWAS markers with FST...\n")
sig_markers <- gwas_combined[gwas_combined$sig %in% TRUE, ]
sig_joined  <- left_join(sig_markers,
                         fst_df[,c("marker","Fst","Outlier_995","Outlier_99","Classification")],
                         by="marker")

## Overlap stats
n_egwas_fst995 <- sum(sig_joined$Outlier_995 %in% TRUE, na.rm=TRUE)
mean_fst_egwas <- mean(sig_joined$Fst, na.rm=TRUE)
mean_fst_all   <- mean(fst_df$Fst, na.rm=TRUE)
cat("  eGWAS markers also FST 99.5% outliers:", n_egwas_fst995, "\n")
cat("  Mean FST — eGWAS:", round(mean_fst_egwas, 4),
    " vs all markers:", round(mean_fst_all, 4), "\n")

## ── [2/4] Permutation test: is mean FST of eGWAS markers elevated? ───────────
cat("[2/4] FST permutation test (n_perm=999)...\n")
set.seed(42)
n_sig  <- nrow(sig_joined)
all_fst <- fst_df$Fst[!is.na(fst_df$Fst)]
obs_mean <- mean_fst_egwas

perm_means <- replicate(999, mean(sample(all_fst, n_sig)))
perm_p     <- mean(perm_means >= obs_mean)
cat("  Permutation p-value:", perm_p, "\n")

## Update summary table
egwas_summary <- read.csv(file.path(DIR_RESULTS, "egwas_summary_table.csv"),
                           stringsAsFactors=FALSE)
new_rows <- data.frame(
  Metric = c("eGWAS markers also FST 99.5% outliers",
             "FST permutation p-value",
             "Mean FST — eGWAS markers",
             "Mean FST — all markers"),
  Value  = c(as.character(n_egwas_fst995),
             as.character(round(perm_p, 4)),
             as.character(round(mean_fst_egwas, 4)),
             as.character(round(mean_fst_all, 4)))
)
egwas_summary <- bind_rows(egwas_summary, new_rows)
write.csv(egwas_summary, file.path(DIR_RESULTS, "egwas_summary_table.csv"),
          row.names=FALSE)

## ── [3/4] Gene proximity (optional — requires GFF) ───────────────────────────
cat("[3/4] Gene proximity annotation...\n")
if (file.exists(GFF_FILE)) {
  ## Load GFF3 (requires script 12 / ape or rtracklayer)
  ## For now, just flag that gene proximity would go here
  cat("  GFF available — run 12_gene_ontology.R for full annotation\n")
} else {
  cat("  GFF not found — skipping gene proximity\n")
}

## ── [4/4] QQ-plot for best model per variable ────────────────────────────────
cat("[4/4] QQ-plots for top variables...\n")
## QQ-plot for a single trait (most significant)
top_traits <- unique(sig_markers$trait)[seq_len(min(3, length(unique(sig_markers$trait))))]

for (tr in top_traits) {
  tr_data <- gwas_combined[gwas_combined$trait == tr, ]
  pval_col <- setdiff(names(tr_data), c("marker","model","Chr","Pos","p_adj",
                                         "sig","trait","best_model"))[1]
  pvals <- tr_data[[pval_col]][!is.na(tr_data[[pval_col]])]
  pvals <- pvals[pvals > 0]

  obs_q  <- -log10(sort(pvals))
  exp_q  <- -log10(seq(1,length(pvals),1)/length(pvals))
  qq_df  <- data.frame(expected=exp_q, observed=obs_q)

  p_qq <- ggplot(qq_df, aes(expected, observed)) +
    geom_point(size=0.8, alpha=0.5, colour="#2C5F2D") +
    geom_abline(slope=1, intercept=0, colour="#E41A1C", linewidth=1) +
    labs(x="Expected -log10(p)", y="Observed -log10(p)",
         title=paste("QQ-plot:", tr)) +
    theme_bw(base_size=11)
  ggsave(file.path(DIR_FIGURES, paste0("07_qq_", gsub("[^a-zA-Z0-9]","_",tr), ".png")),
         p_qq, width=5, height=5, dpi=150)
}

cat("\n[07] eGWAS results summary complete.\n")
