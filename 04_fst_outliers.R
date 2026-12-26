## ============================================================
## 04_fst_outliers.R
## Per-locus FST (Weir & Cockerham) + OutFLANK outlier detection
## NOTE: Populations defined by geographic sampling groups from
## Lorenzetti et al. 2024. These are broad collection regions
## (administrative groupings) that may not perfectly align with
## genetic subpopulations (Reviewer comment 1).
## Outputs: results/fst_complete_results.csv,
##          results/fst_chromosome_summary.csv,
##          results/fst_high_outliers_995.csv,
##          results/fst_high_outliers_99.csv,
##          results/fst_low_outliers.csv,
##          figures/04_fst_manhattan.png,
##          figures/04_fst_distribution.png
## ============================================================
source("00_config.R")
library(hierfstat)
library(OutFLANK)
library(ggplot2)
library(dplyr)

geno_italy <- readRDS(file.path(DIR_RESULTS, "lentil_geno_italy.rds"))
meta_italy <- readRDS(file.path(DIR_RESULTS, "lentil_meta_italy.rds"))
snp_info   <- readRDS(file.path(DIR_RESULTS, "lentil_snp_info.rds"))

pop_vec <- factor(meta_italy$Population)
cat("Populations:", paste(levels(pop_vec), collapse=", "), "\n")
cat("NOTE: Populations defined by geographic sampling groups (Lorenzetti et al. 2024).\n")
cat("      These represent broad collection regions, not necessarily genetic units.\n\n")

## ── [1/3] Per-locus FST (Weir & Cockerham) ──────────────────────────────────
cat("[1/3] Computing per-locus FST...\n")
## hierfstat expects pop code as first column
hf_data <- as.data.frame(cbind(pop=as.integer(pop_vec), geno_italy + 1))
fst_res <- Fst(hf_data)

## Per-SNP summary FST (average across pairwise comparisons)
fst_per_snp <- fst_res$Fst
names(fst_per_snp) <- colnames(geno_italy)
fst_per_snp[fst_per_snp < 0] <- 0  # negative values to 0

## Join with SNP info
fst_df <- data.frame(
  marker = colnames(geno_italy),
  Fst    = fst_per_snp,
  stringsAsFactors = FALSE
)
fst_df <- left_join(fst_df,
  snp_info[, c("marker","CHROM","POS")], by="marker")

## Percentile thresholds
q995 <- quantile(fst_df$Fst, 0.995, na.rm=TRUE)
q99  <- quantile(fst_df$Fst, 0.990, na.rm=TRUE)
q95  <- quantile(fst_df$Fst, 0.950, na.rm=TRUE)
q5   <- quantile(fst_df$Fst, 0.005, na.rm=TRUE)

fst_df$Outlier_995 <- fst_df$Fst >= q995
fst_df$Outlier_99  <- fst_df$Fst >= q99
fst_df$Outlier_95  <- fst_df$Fst >= q95
fst_df$Low_FST     <- fst_df$Fst <= q5
fst_df$Classification <- case_when(
  fst_df$Outlier_995 ~ "High FST (99.5%)",
  fst_df$Outlier_99  ~ "High FST (99%)",
  fst_df$Outlier_95  ~ "High FST (95%)",
  fst_df$Low_FST     ~ "Low FST",
  TRUE               ~ "Background"
)

cat("  FST outliers (99.5%):", sum(fst_df$Outlier_995, na.rm=TRUE), "\n")
cat("  FST outliers (99%):",   sum(fst_df$Outlier_99,  na.rm=TRUE), "\n")
cat("  FST outliers (95%):",   sum(fst_df$Outlier_95,  na.rm=TRUE), "\n")

## ── [2/3] OutFLANK ───────────────────────────────────────────────────────────
cat("[2/3] Running OutFLANK...\n")
n_pops <- nlevels(pop_vec)
tryCatch({
  of_input <- MakeDiploidFSTMat(t(geno_italy + 1),
                                locusNames=colnames(geno_italy),
                                popNames=pop_vec)
  of_out <- OutFLANK(of_input, NumberOfSamples=n_pops,
                     qthreshold=0.05, Hmin=0.05)
  fst_df$OutFLANK_flag <- of_out$results$OutlierFlag[match(fst_df$marker,
                                                             of_out$results$LocusName)]
  cat("  OutFLANK outliers:", sum(of_out$results$OutlierFlag, na.rm=TRUE), "\n")
}, error=function(e) {
  cat("  OutFLANK error (may be too few pops):", e$message, "\n")
  fst_df$OutFLANK_flag <<- NA
})

## Save
write.csv(fst_df, file.path(DIR_RESULTS, "fst_complete_results.csv"), row.names=FALSE)
write.csv(fst_df[fst_df$Outlier_995 %in% TRUE, ],
          file.path(DIR_RESULTS, "fst_high_outliers_995.csv"), row.names=FALSE)
write.csv(fst_df[fst_df$Outlier_99 %in% TRUE, ],
          file.path(DIR_RESULTS, "fst_high_outliers_99.csv"),  row.names=FALSE)
write.csv(fst_df[fst_df$Outlier_95 %in% TRUE, ],
          file.path(DIR_RESULTS, "fst_high_outliers_95.csv"),  row.names=FALSE)
write.csv(fst_df[fst_df$Low_FST %in% TRUE, ],
          file.path(DIR_RESULTS, "fst_low_outliers.csv"),      row.names=FALSE)

## Chromosome summary
chr_sum <- fst_df |>
  group_by(chrom=CHROM) |>
  summarise(total=n(), out_995=sum(Outlier_995,na.rm=TRUE),
            out_99=sum(Outlier_99,na.rm=TRUE), out_95=sum(Outlier_95,na.rm=TRUE))
write.csv(chr_sum, file.path(DIR_RESULTS, "fst_chromosome_summary.csv"), row.names=FALSE)

## ── [3/3] Plots ──────────────────────────────────────────────────────────────
cat("[3/3] Plotting...\n")
chroms <- unique(fst_df$CHROM)
fst_plot <- fst_df[!is.na(fst_df$CHROM) & !is.na(fst_df$POS), ]
fst_plot$chrom_short <- gsub("LCU\\.2RBY\\.CHR","Chr", fst_plot$CHROM, ignore.case=TRUE)
fst_plot$chrom_num   <- as.integer(gsub("[^0-9]","", fst_plot$chrom_short))
fst_plot <- fst_plot[order(fst_plot$chrom_num, fst_plot$POS), ]
fst_plot$index       <- seq_len(nrow(fst_plot))
fst_plot$col_alt     <- ifelse(fst_plot$chrom_num %% 2 == 0, "#377EB8","#4DAF4A")

p_mh <- ggplot(fst_plot, aes(index, Fst, colour=col_alt)) +
  geom_point(size=0.5, alpha=0.5) +
  scale_colour_identity() +
  geom_hline(yintercept=q95,  linetype="dashed", colour="#F5A623", linewidth=0.6) +
  geom_hline(yintercept=q99,  linetype="dashed", colour="#E8661A", linewidth=0.6) +
  geom_hline(yintercept=q995, linetype="dashed", colour="#E41A1C", linewidth=0.6) +
  labs(x="Genomic position", y=expression(F[ST]),
       title="Per-locus FST across the lentil genome") +
  theme_bw(base_size=11) +
  theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(),
        panel.grid=element_blank())
ggsave(file.path(DIR_FIGURES, "04_fst_manhattan.png"),
       p_mh, width=12, height=4.5, dpi=180)

p_dist <- ggplot(chr_sum, aes(x=gsub("LCU.2RBY.","",chrom,ignore.case=TRUE))) +
  geom_col(aes(y=out_95), fill="#F5A623", alpha=0.7) +
  geom_col(aes(y=out_99), fill="#E8661A", alpha=0.8) +
  geom_col(aes(y=out_995), fill="#E41A1C") +
  labs(x="Chromosome", y="Number of outlier SNPs",
       title="FST outliers by chromosome and threshold") +
  theme_bw(base_size=12)
ggsave(file.path(DIR_FIGURES, "04_fst_distribution.png"),
       p_dist, width=8, height=5, dpi=180)

cat("\n[04] FST outlier analysis complete.\n")
cat("  Mean FST:", round(mean(fst_df$Fst, na.rm=TRUE), 4), "\n")
