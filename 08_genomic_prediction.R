## ============================================================
## 08_genomic_prediction.R
## Greedy core selection (IBS-based) + 10-fold CV + GEBV heatmap
## Uses Italy-only panel; 50-accession core = training set.
## Outputs: results/core_ids.csv, GEBVs_*.csv, cv_results_*.rds,
##          figures/08_cv_accuracy.png
## ============================================================
source("00_config.R")
library(SNPRelate)
library(rrBLUP)
library(ggplot2)
library(dplyr)

geno_italy <- readRDS(file.path(DIR_RESULTS, "lentil_geno_italy.rds"))
meta_italy <- readRDS(file.path(DIR_RESULTS, "lentil_meta_italy.rds"))
bioclim    <- readRDS(file.path(DIR_RESULTS, "lentil_bioclim.rds"))
env_vars   <- readRDS(file.path(DIR_RESULTS, "lentil_env_vars.rds"))

n_samp <- nrow(geno_italy)
cat("Italy panel:", n_samp, "samples ×", ncol(geno_italy), "SNPs\n")

## Impute missing
geno_imp <- geno_italy
for (j in seq_len(ncol(geno_imp))) {
  na_i <- is.na(geno_imp[,j])
  if (any(na_i)) geno_imp[na_i,j] <- mean(geno_imp[,j], na.rm=TRUE)
}

## ── [1/4] IBS-based greedy core collection ───────────────────────────────────
cat("[1/4] Greedy core collection (n =", CORE_SIZE, ")...\n")
tmp_gds <- tempfile(fileext=".gds")
snpgdsCreateGeno(tmp_gds,
  genmat=t(geno_imp), sample.id=rownames(geno_imp),
  snp.id=colnames(geno_imp), snpfirstdim=TRUE)
gds <- snpgdsOpen(tmp_gds)
ibs <- snpgdsIBS(gds, num.thread=2, autosome.only=FALSE, verbose=FALSE)
snpgdsClose(gds); unlink(tmp_gds)

## Greedy selection: pick sample maximising minimum IBS distance to already selected
ibs_dist <- 1 - ibs$ibs    # convert to distance
rownames(ibs_dist) <- colnames(ibs_dist) <- rownames(geno_imp)
selected  <- character(0)
remaining <- rownames(geno_imp)

## Seed: most central individual (highest mean distance to all others)
seed <- names(which.max(rowMeans(ibs_dist)))
selected  <- seed
remaining <- setdiff(remaining, seed)

for (i in seq_len(CORE_SIZE - 1)) {
  ## For each candidate, compute min distance to current core
  d_to_core <- apply(ibs_dist[remaining, selected, drop=FALSE], 1, min)
  next_sel  <- names(which.max(d_to_core))
  selected  <- c(selected, next_sel)
  remaining <- setdiff(remaining, next_sel)
}

core_df <- data.frame(
  ID               = selected,
  Longitude_numeric = meta_italy$Longitude_numeric[match(selected, meta_italy$sample)],
  Latitude_numeric  = meta_italy$Latitude_numeric[match(selected, meta_italy$sample)]
)
write.csv(core_df, file.path(DIR_RESULTS, "core_ids.csv"), row.names=FALSE)
cat("  Core collection saved:", CORE_SIZE, "accessions\n")

## Training / prediction split
train_idx <- which(rownames(geno_imp) %in% selected)
pred_idx  <- setdiff(seq_len(n_samp), train_idx)

## ── [2/4] Kinship / kernel matrices ──────────────────────────────────────────
cat("[2/4] Computing kinship matrices...\n")
K_rrblup <- A.mat(geno_imp - 1, min.MAF=MAF_FILTER)

## Gaussian and exponential kernel (for GBLUP variants)
eucl_dist <- as.matrix(dist(geno_imp))
max_d     <- max(eucl_dist)
K_gauss   <- exp(-(eucl_dist / max_d)^2)
K_exp     <- exp(-eucl_dist / max_d)

## ── [3/4] 10-fold cross-validation ──────────────────────────────────────────
cat("[3/4] 10-fold cross-validation...\n")
set.seed(42)
folds <- cut(sample(seq_len(n_samp)), breaks=10, labels=FALSE)

cv_results <- lapply(list(rrBLUP=K_rrblup, `GBLUP-Gaussian`=K_gauss), function(K_mat) {
  sapply(env_vars, function(trait) {
    y <- as.numeric(bioclim[[trait]])
    names(y) <- rownames(geno_imp)
    if (var(y, na.rm=TRUE) == 0) return(NA)

    cors <- numeric(10)
    for (fold in 1:10) {
      test_idx  <- which(folds == fold)
      train_y   <- y; train_y[test_idx] <- NA
      res <- tryCatch(
        mixed.solve(train_y, K=K_mat),
        error=function(e) NULL
      )
      if (is.null(res)) { cors[fold] <- NA; next }
      pred_y <- res$u + res$beta
      cors[fold] <- tryCatch(
        cor(pred_y[test_idx], y[test_idx], use="complete.obs"),
        error=function(e) NA
      )
    }
    mean(cors, na.rm=TRUE)
  })
})

for (nm in names(cv_results)) {
  saveRDS(cv_results[[nm]], file.path(DIR_RESULTS, paste0("cv_results_", nm, ".rds")))
}

## ── [4/4] Full GEBV prediction and plots ─────────────────────────────────────
cat("[4/4] GEBV prediction and plots...\n")
gebv_list <- list()
for (nm in names(cv_results)) {
  K_mat <- if(nm=="rrBLUP") K_rrblup else K_gauss
  gebv_mat <- sapply(env_vars, function(trait) {
    y <- as.numeric(bioclim[[trait]]); names(y) <- rownames(geno_imp)
    if (var(y, na.rm=TRUE) == 0) return(rep(NA, n_samp))
    res <- tryCatch(mixed.solve(y, K=K_mat), error=function(e) NULL)
    if (is.null(res)) return(rep(NA, n_samp))
    as.numeric(res$u + res$beta)
  })
  rownames(gebv_mat) <- rownames(geno_imp)
  gebv_df <- as.data.frame(gebv_mat)
  gebv_df$sample <- rownames(gebv_mat)

  ## Training set GEBVs
  gebv_train <- gebv_df[train_idx, ]
  write.csv(gebv_df,    file.path(DIR_RESULTS, paste0("GEBVs_",nm,"_all.csv")),      row.names=FALSE)
  write.csv(gebv_train, file.path(DIR_RESULTS, paste0("GEBVs_",nm,"_training.csv")), row.names=FALSE)
  gebv_list[[nm]] <- gebv_df
}

## CV accuracy plot (Figure 6)
cv_df <- bind_rows(lapply(names(cv_results), function(nm) {
  data.frame(variable=names(cv_results[[nm]]),
             accuracy=cv_results[[nm]],
             model=nm)
}))

p_cv <- ggplot(cv_df, aes(x=variable, y=accuracy, colour=model, group=model)) +
  geom_point(size=2.5) +
  geom_hline(yintercept=0, linetype="dashed", colour="grey50") +
  scale_colour_manual(values=c(rrBLUP="#E41A1C", `GBLUP-Gaussian`="#4DAF4A")) +
  labs(x="Environmental variable", y="Prediction accuracy (Pearson r)",
       title="Genomic prediction accuracy — 10-fold CV",
       colour="Model") +
  theme_bw(base_size=11) +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=8))
ggsave(file.path(DIR_FIGURES, "08_cv_accuracy.png"),
       p_cv, width=10, height=6, dpi=180)

cat("\n[08] Genomic prediction complete.\n")
cat("  Mean CV accuracy (rrBLUP):",
    round(mean(cv_results$rrBLUP, na.rm=TRUE), 3), "\n")
cat("  Best trait:",
    env_vars[which.max(cv_results$rrBLUP)],
    round(max(cv_results$rrBLUP, na.rm=TRUE), 3), "\n")
