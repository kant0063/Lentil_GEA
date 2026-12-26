## ============================================================
## 06_egwas.R
## Environmental GWAS: 3 models per env variable
## Model 1: naive | Model 2: PC-corrected | Model 3: K-corrected
## Best model = lambda (genomic inflation) closest to 1.0
## Outputs: results/egwas_all_results.csv, egwas_results.RData,
##          egwas_lambda_values.csv, egwas_summary_table.csv,
##          figures/06_lambda_heatmap.png
## ============================================================
source("00_config.R")
library(rrBLUP)
library(SNPRelate)
library(dplyr)
library(tidyr)
library(ggplot2)

geno_italy <- readRDS(file.path(DIR_RESULTS, "lentil_geno_italy.rds"))
meta_italy <- readRDS(file.path(DIR_RESULTS, "lentil_meta_italy.rds"))
bioclim    <- readRDS(file.path(DIR_RESULTS, "lentil_bioclim.rds"))
env_vars   <- readRDS(file.path(DIR_RESULTS, "lentil_env_vars.rds"))
snp_info   <- readRDS(file.path(DIR_RESULTS, "lentil_snp_info.rds"))

## Genotype matrix for GWAS: impute missing, keep all SNPs (not LD-pruned)
geno_gwas <- geno_italy
for (j in seq_len(ncol(geno_gwas))) {
  na_i <- is.na(geno_gwas[,j])
  if (any(na_i)) geno_gwas[na_i,j] <- mean(geno_gwas[,j], na.rm=TRUE)
}
n_samp <- nrow(geno_gwas)
n_snps <- ncol(geno_gwas)
cat("GWAS genotype matrix:", n_samp, "samples ×", n_snps, "SNPs\n")

## Filter to MAF ≥ threshold for GWAS
maf  <- apply(geno_gwas, 2, function(x) { p <- mean(x)/2; min(p,1-p) })
keep <- maf >= MAF_FILTER & apply(geno_gwas, 2, var) > 0
geno_gwas <- geno_gwas[, keep, drop=FALSE]
snp_info_gwas <- snp_info[match(colnames(geno_gwas), snp_info$marker), ]
cat("After MAF filter:", ncol(geno_gwas), "SNPs\n")

## ── Kinship matrix ────────────────────────────────────────────────────────────
cat("Computing kinship matrix (A.mat)...\n")
K <- A.mat(geno_gwas - 1, min.MAF=MAF_FILTER)

## ── PCs from kinship ──────────────────────────────────────────────────────────
pca_k <- prcomp(K, scale.=FALSE, center=TRUE)
PC_df <- as.data.frame(pca_k$x[, 1:min(N_PCS_MAX, ncol(pca_k$x)), drop=FALSE])
rownames(PC_df) <- rownames(geno_gwas)
pc_col_names <- colnames(PC_df)
cat("PCs computed:", paste(pc_col_names, collapse=", "), "\n")

## ── Lambda (genomic inflation) function ───────────────────────────────────────
compute_lambda <- function(pvals) {
  pvals <- pvals[!is.na(pvals) & pvals > 0 & pvals < 1]
  if (length(pvals) < 100) return(NA)
  chisq <- qchisq(1 - pvals, df=1)
  median(chisq, na.rm=TRUE) / qchisq(0.5, df=1)
}

## ── Safe GWAS wrapper ────────────────────────────────────────────────────────
safe_gwas <- function(y, gmat, X_fixed=NULL, K_mat=NULL, model_name="model") {
  ## Handles 'X not full rank' by reducing covariates
  df_pheno <- data.frame(y=y, gid=rownames(gmat))
  gdata    <- data.frame(gid=rownames(gmat))

  if (!is.null(X_fixed)) {
    ## Try decreasing PC counts until full rank
    all_pcs <- colnames(X_fixed)
    for (n_pc in c(length(all_pcs), length(all_pcs)-1, 1, 0)) {
      if (n_pc == 0) {
        X_use <- NULL; break
      }
      X_use <- X_fixed[, all_pcs[1:n_pc], drop=FALSE]
      ## Check rank of [1 | X_use]
      design <- cbind(1, X_use)
      if (Matrix::rankMatrix(design)[1] == ncol(design)) break
      X_use <- NULL  # loop continues
    }
  } else {
    X_use <- NULL
  }

  result <- tryCatch({
    gwas_res <- GWAS(
      pheno   = df_pheno,
      geno    = cbind(gdata, t(gmat)),
      fixed   = if(!is.null(X_use)) as.formula(paste("~",paste(colnames(X_use),collapse="+"))) else NULL,
      K       = K_mat,
      min.MAF = MAF_FILTER,
      P3D     = TRUE,
      plot    = FALSE
    )
    ## rrBLUP::GWAS already returns a 'marker' column; don't add it again
    colnames(gwas_res)[colnames(gwas_res) == "y"] <- "pval"
    gwas_res$model <- model_name
    gwas_res
  }, error=function(e) {
    cat("    ", model_name, "error:", e$message, "\n")
    NULL
  })
  result
}

## ── Run eGWAS for each environmental variable ─────────────────────────────────
cat("\nRunning eGWAS for", length(env_vars), "environmental variables...\n")
all_results  <- list()
lambda_rows  <- list()
egwas_models <- list()

for (trait in env_vars) {
  cat("[Trait:", trait, "]\n")
  y <- as.numeric(bioclim[[trait]])
  names(y) <- rownames(geno_gwas)

  if (var(y, na.rm=TRUE) == 0 || sum(!is.na(y)) < 10) {
    cat("  Skipping — no variance or too few non-NA values\n"); next
  }
  ## Centre trait
  y_c <- y - mean(y, na.rm=TRUE)

  model1 <- safe_gwas(y_c, geno_gwas, X_fixed=NULL,   K_mat=NULL, model_name="model1")
  model2 <- safe_gwas(y_c, geno_gwas, X_fixed=PC_df,  K_mat=NULL, model_name="model2")
  model3 <- safe_gwas(y_c, geno_gwas, X_fixed=NULL,   K_mat=K,    model_name="model3")

  for (mod in list(model1, model2, model3)) {
    if (is.null(mod)) next
    nm <- mod$model[1]
    ## Identify p-value column (last numeric column besides marker/model cols)
    pval_col <- setdiff(names(mod), c("marker","model","Chr","Pos"))[1]
    lam <- compute_lambda(mod[[pval_col]])
    n_m <- if(!is.null(mod)) nrow(mod) else NA
    lambda_rows[[paste(trait, nm, sep=".")]] <- data.frame(
      variable=trait, model=nm, n_markers=n_m, lambda=lam,
      lambda_diff=abs(1-lam), stringsAsFactors=FALSE
    )
  }

  ## Select best model (lambda closest to 1.0)
  lam_vals <- sapply(list(model1,model2,model3), function(m) {
    if(is.null(m)) return(Inf)
    pval_col <- setdiff(names(m), c("marker","model","Chr","Pos"))[1]
    abs(1 - compute_lambda(m[[pval_col]]))
  })
  best_idx <- which.min(lam_vals)
  best_mod <- list(model1,model2,model3)[[best_idx]]
  best_nm  <- c("model1","model2","model3")[best_idx]
  cat("  Best model: model", best_idx, "(lambda diff =", round(lam_vals[best_idx],3), ")\n")

  if (!is.null(best_mod)) {
    pval_col <- setdiff(names(best_mod), c("marker","model","Chr","Pos"))[1]
    ## BH correction
    best_mod$p_adj   <- p.adjust(best_mod[[pval_col]], method="BH")
    best_mod$sig     <- best_mod$p_adj <= FDR_THRESHOLD
    best_mod$trait   <- trait
    best_mod$best_model <- best_nm
    all_results[[trait]] <- best_mod
    egwas_models[[trait]] <- list(model1=model1, model2=model2, model3=model3,
                                   best=best_nm)
  }
}

## ── Compile and save ──────────────────────────────────────────────────────────
cat("\nCompiling results...\n")
gwas_combined <- bind_rows(all_results)
lambda_df     <- bind_rows(lambda_rows)

## Mark best model per variable in lambda table
lambda_df <- lambda_df |>
  group_by(variable) |>
  mutate(best_model = model[which.min(lambda_diff)],
         is_best    = model == best_model) |>
  ungroup()

write.csv(gwas_combined, file.path(DIR_RESULTS, "egwas_all_results.csv"),  row.names=FALSE)
write.csv(lambda_df,     file.path(DIR_RESULTS, "egwas_lambda_values.csv"), row.names=FALSE)

## Significant markers
sig_markers <- gwas_combined[gwas_combined$sig %in% TRUE, ]
cat("Total significant associations:", nrow(sig_markers), "\n")
cat("Unique significant markers:",     length(unique(sig_markers$marker)), "\n")

## Summary table
egwas_summary <- data.frame(
  Metric = c("Total significant associations","Unique markers",
             "Environmental variables with hits"),
  Value  = c(as.character(nrow(sig_markers)),
             as.character(length(unique(sig_markers$marker))),
             as.character(length(unique(sig_markers$trait))))
)
write.csv(egwas_summary, file.path(DIR_RESULTS, "egwas_summary_table.csv"), row.names=FALSE)

## Save full RData for script 07
score_col <- "pval"
LD_DECAY_BP <- tryCatch({
  gw <- read.csv(file.path(DIR_RESULTS, "ld_decay_genome_wide_parameters.csv"))
  as.numeric(gw$r2_02_distance[1])
}, error=function(e) 17000)

save(gwas_combined, lambda_df, sig_markers, egwas_models,
     K, PC_df, snp_info_gwas, geno_gwas, bioclim_gwas=bioclim,
     env_vars, score_col, FDR_THRESHOLD, LD_DECAY_BP, N_PCS_MAX, pc_col_names,
     file=file.path(DIR_RESULTS, "egwas_results.RData"))

## ── Lambda heatmap ─────────────────────────────────────────────────────────
cat("Plotting lambda heatmap...\n")
p_lam <- ggplot(lambda_df, aes(x=model, y=variable, fill=lambda)) +
  geom_tile(colour="white", linewidth=0.3) +
  geom_tile(data=lambda_df[lambda_df$is_best %in% TRUE,],
            colour="#1A2E1A", linewidth=1.5, fill=NA) +
  scale_fill_gradient2(low="#E41A1C", mid="white", high="#377EB8",
                       midpoint=1, limits=c(0.4,1.6), oob=scales::squish,
                       name=expression(lambda)) +
  scale_x_discrete(labels=c(model1="Naive",model2="PC-corrected",model3="K-corrected")) +
  labs(x=NULL, y="Environmental variable",
       title=expression("eGWAS genomic inflation factor " * lambda * " by model"),
       subtitle="Black border = best model (λ closest to 1.0)") +
  theme_bw(base_size=10) +
  theme(axis.text.y=element_text(size=7))
ggsave(file.path(DIR_FIGURES, "06_lambda_heatmap.png"),
       p_lam, width=8, height=max(6, length(env_vars)*0.4), dpi=180)

cat("\n[06] eGWAS complete.\n")
cat("  Significant associations:", nrow(sig_markers), "\n")
cat("  Unique markers:", length(unique(sig_markers$marker)), "\n")
cat("  Variables with hits:", length(unique(sig_markers$trait)), "\n")
