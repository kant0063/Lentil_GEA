## ============================================================
## 05_rda_partial_mem.R
## Partial RDA with Moran's Eigenvector Maps (MEM) spatial correction
## Three-fraction variance partitioning: pure-env / pure-space / confounded
## Addresses Reviewer comment 12 (spatial autocorrelation).
## Outputs: results/rda_site_scores.csv, rda_variance_partitioning.csv,
##          rda_anova_terms.csv, rda_candidate_snps.csv,
##          figures/05_rda_biplot.png, 05_rda_variance_partition.png,
##          figures/05_env_correlations.png, 05_rda_candidate_snps.png
## ============================================================
source("00_config.R")
library(vegan)
library(adespatial)
library(ggplot2)
library(dplyr)

geno_italy <- readRDS(file.path(DIR_RESULTS, "lentil_geno_italy.rds"))
meta_italy <- readRDS(file.path(DIR_RESULTS, "lentil_meta_italy.rds"))
bioclim    <- readRDS(file.path(DIR_RESULTS, "lentil_bioclim.rds"))

## Mean-impute genotype NAs for RDA
geno_imp <- geno_italy
for (j in seq_len(ncol(geno_imp))) {
  na_i <- is.na(geno_imp[,j])
  if (any(na_i)) geno_imp[na_i,j] <- mean(geno_imp[,j], na.rm=TRUE)
}

## Centre and scale genotype matrix
Y <- scale(geno_imp, center=TRUE, scale=FALSE)

## Environmental predictor matrix (already collinearity-filtered)
X_env <- as.matrix(bioclim)
X_env[is.na(X_env)] <- 0

## Geographic coordinates
coords <- cbind(meta_italy$Longitude_numeric, meta_italy$Latitude_numeric)

## ── [1/5] Env variable correlation heatmap ───────────────────────────────────
cat("[1/5] Environmental correlation heatmap...\n")
cor_mat <- cor(X_env, use="pairwise.complete.obs")
cor_df  <- reshape2::melt(cor_mat)
names(cor_df) <- c("Var1","Var2","r")

p_cor <- ggplot(cor_df, aes(Var1, Var2, fill=r)) +
  geom_tile() +
  scale_fill_gradient2(low="#E41A1C", mid="white", high="#377EB8",
                       midpoint=0, limits=c(-1,1), name="Pearson r") +
  labs(title="Environmental variable correlation matrix") +
  theme_bw(base_size=9) +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=7),
        axis.text.y=element_text(size=7),
        axis.title=element_blank())
ggsave(file.path(DIR_FIGURES, "05_env_correlations.png"),
       p_cor, width=10, height=9, dpi=180)

## ── [2/5] MEM computation (spatial eigenvectors) ─────────────────────────────
cat("[2/5] Computing Moran's Eigenvector Maps (MEM)...\n")
mem <- dbmem(coords, MEM.autocor="positive")
## Forward selection of significant MEMs
rda_full_mem <- rda(Y ~ ., data=as.data.frame(mem))
sel_mem <- tryCatch(
  forward.sel(Y, as.data.frame(mem), adjR2thresh=RsquareAdj(rda_full_mem)$adj.r.squared),
  error=function(e) {
    cat("  MEM forward selection failed, using all MEMs:", e$message, "\n")
    NULL
  }
)
if (!is.null(sel_mem) && nrow(sel_mem) > 0) {
  X_space <- as.data.frame(mem)[, sel_mem$variables, drop=FALSE]
  cat("  MEMs selected:", nrow(sel_mem), "\n")
} else {
  X_space <- as.data.frame(mem)[, 1:min(5, ncol(mem)), drop=FALSE]
  cat("  Using first", ncol(X_space), "MEMs (selection failed)\n")
}

## ── [3/5] Plain RDA (uncorrected) ────────────────────────────────────────────
cat("[3/5] Unconstrained RDA (for comparison)...\n")
rda_plain <- rda(Y ~ ., data=as.data.frame(X_env))
r2_plain  <- RsquareAdj(rda_plain)$adj.r.squared
cat("  Plain RDA adj-R²:", round(r2_plain * 100, 2), "%\n")

## Significance test per term
set.seed(42)
anova_plain <- anova(rda_plain, by="term", permutations=999)
write.csv(as.data.frame(anova_plain),
          file.path(DIR_RESULTS, "rda_anova_terms.csv"))

## ── [4/5] Variance partitioning (partial RDA) ────────────────────────────────
cat("[4/5] Variance partitioning (env | MEM)...\n")
vp <- varpart(Y, X_env, X_space)

pure_env   <- vp$part$fract[2,"Adj.R.squared"]   # X1 | X2
pure_space <- vp$part$fract[4,"Adj.R.squared"]   # X2 | X1
confounded <- vp$part$fract[3,"Adj.R.squared"]   # X1∩X2
residual   <- 1 - vp$part$fract[1,"Adj.R.squared"]

vp_df <- data.frame(
  Fraction   = c("Pure_Environment","Pure_Space","Confounded","Residual"),
  Adj_R2     = round(c(pure_env, pure_space, confounded, residual), 4)
)
write.csv(vp_df, file.path(DIR_RESULTS, "rda_variance_partitioning.csv"), row.names=FALSE)
cat("  Pure environment:", round(pure_env*100,2), "%\n")
cat("  Pure space (MEM):", round(pure_space*100,2), "%\n")
cat("  Confounded:      ", round(confounded*100,2), "%\n")

## Variance partition barplot (Figure 5)
vp_plot <- vp_df[vp_df$Fraction != "Residual", ]
vp_plot$pct <- paste0(round(vp_plot$Adj_R2*100,1), "%")
p_vp <- ggplot(vp_plot, aes(x=Fraction, y=Adj_R2, fill=Fraction,
                             label=pct)) +
  geom_col(width=0.6, show.legend=FALSE) +
  geom_text(vjust=-0.3, size=4.5, fontface="bold") +
  scale_fill_manual(values=c(Pure_Environment="#2C5F2D", Pure_Space="#97BC62",
                             Confounded="#D4E8A2")) +
  scale_y_continuous(labels=scales::percent, limits=c(0, max(vp_plot$Adj_R2)*1.25)) +
  labs(x=NULL, y="Adjusted R²",
       title="Variance partitioning: environment vs space") +
  theme_bw(base_size=12)
ggsave(file.path(DIR_FIGURES, "05_rda_variance_partition.png"),
       p_vp, width=7, height=5, dpi=180)

## ── [5/5] Partial RDA biplot and candidate SNPs ───────────────────────────────
cat("[5/5] Partial RDA biplot and candidate SNPs...\n")
all_preds <- cbind(as.data.frame(X_env), X_space)
rda_part  <- rda(Y ~ . + Condition(as.matrix(X_space)), data=all_preds)
## Note: use proper conditioned formula
rda_part  <- rda(Y, X_env, X_space)

scores_sites <- as.data.frame(scores(rda_part, display="sites"))
scores_sites$sample     <- rownames(scores_sites)
scores_sites$Population <- meta_italy$Population
scores_bp <- as.data.frame(scores(rda_part, display="bp", scaling=2))
scores_bp$variable <- rownames(scores_bp)

## Percentage variance
pct_rda <- round(summary(rda_part)$cont$importance[2,1:2] * 100, 2)
write.csv(scores_sites, file.path(DIR_RESULTS, "rda_site_scores.csv"), row.names=FALSE)

p_rda <- ggplot(scores_sites, aes(RDA1, RDA2, colour=Population)) +
  geom_point(size=2.5, alpha=0.9) +
  scale_colour_manual(values=POP_COLORS, na.value="grey60") +
  geom_segment(data=scores_bp,
               aes(x=0, y=0, xend=RDA1*0.5, yend=RDA2*0.5),
               arrow=arrow(length=unit(0.2,"cm")), colour="#E41A1C",
               inherit.aes=FALSE, linewidth=0.6) +
  geom_text(data=scores_bp,
            aes(x=RDA1*0.55, y=RDA2*0.55, label=variable),
            size=2.8, colour="#E41A1C", inherit.aes=FALSE) +
  labs(x=paste0("RDA1 (",pct_rda[1],"%)"), y=paste0("RDA2 (",pct_rda[2],"%)"),
       title="Partial RDA biplot (MEM-conditioned)") +
  theme_bw(base_size=12) + theme(legend.title=element_blank())
ggsave(file.path(DIR_FIGURES, "05_rda_biplot.png"),
       p_rda, width=9, height=7, dpi=180)

## Candidate SNPs via Mahalanobis distance on RDA axes
snp_scores <- as.data.frame(scores(rda_part, display="species", scaling=2))
snp_scores$marker <- rownames(snp_scores)
mah <- mahalanobis(snp_scores[,1:2],
                   colMeans(snp_scores[,1:2]),
                   cov(snp_scores[,1:2]))
thresh <- quantile(mah, 0.999, na.rm=TRUE)
cand   <- snp_scores[mah >= thresh, ]
cand$Mahal_distance <- mah[mah >= thresh]
cand$SNP_index      <- which(mah >= thresh)
snp_info_local <- readRDS(file.path(DIR_RESULTS, "lentil_snp_info.rds"))
cand <- left_join(cand, snp_info_local[,c("marker","CHROM","POS")], by="marker")
write.csv(cand, file.path(DIR_RESULTS, "rda_candidate_snps.csv"), row.names=FALSE)
cat("  Candidate SNPs (Mahal >99.9th):", nrow(cand), "\n")

## Candidate SNP scatter
p_cand <- ggplot(snp_scores, aes(RDA1, RDA2)) +
  geom_point(size=0.5, colour="grey70", alpha=0.5) +
  geom_point(data=cand, aes(RDA1, RDA2, colour=CHROM), size=2) +
  labs(title="Partial RDA candidate SNPs (Mahalanobis >99.9th percentile)",
       colour="Chromosome") +
  theme_bw(base_size=12)
ggsave(file.path(DIR_FIGURES, "05_rda_candidate_snps.png"),
       p_cand, width=8, height=6, dpi=180)

cat("\n[05] Partial RDA complete.\n")
