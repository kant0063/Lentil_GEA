## ============================================================
## 02_population_structure.R
## PCA (SNPRelate), DAPC (adegenet), TESS3 spatial ancestry
## Runs both full panel (all 101) and Italy-only (no Ethiopia).
## Addresses Reviewer comments 4 (Ethiopia exclusion) and 5 (DAPC).
## Outputs: lentil_pca_full/italy.rds, lentil_dapc_full/italy.rds,
##          lentil_tess3_italy.rds, tess3_qmatrix_K*.csv,
##          figures/02_pca_*.png, 02_dapc_*.png,
##          02_tess3_barplot_K*.png, 02_tess3_map_K*_SUPP.png
## ============================================================
source("00_config.R")
library(SNPRelate)
library(adegenet)
library(tess3r)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

## Load data
geno_full  <- readRDS(file.path(DIR_RESULTS, "lentil_geno_full.rds"))
geno_italy <- readRDS(file.path(DIR_RESULTS, "lentil_geno_italy.rds"))
meta_full  <- readRDS(file.path(DIR_RESULTS, "lentil_meta_full.rds"))
meta_italy <- readRDS(file.path(DIR_RESULTS, "lentil_meta_italy.rds"))

## Helper: impute missing with column mean
impute_mean <- function(m) {
  for (j in seq_len(ncol(m))) {
    na_idx <- is.na(m[,j])
    if (any(na_idx)) m[na_idx,j] <- mean(m[,j], na.rm=TRUE)
  }
  m
}

## ── [1/5] PCA — full panel ──────────────────────────────────────────────────
cat("[1/5] PCA — full panel (n =", nrow(geno_full), ")...\n")

tmp_gds <- tempfile(fileext=".gds")
snpgdsCreateGeno(tmp_gds,
  genmat     = t(geno_full),
  sample.id  = rownames(geno_full),
  snp.id     = colnames(geno_full),
  snpfirstdim = TRUE)
gds <- snpgdsOpen(tmp_gds)
pca_full <- snpgdsPCA(gds, autosome.only=FALSE, verbose=FALSE)
snpgdsClose(gds); unlink(tmp_gds)
saveRDS(pca_full, file.path(DIR_RESULTS, "lentil_pca_full.rds"))

pca_full_df <- data.frame(
  sample = pca_full$sample.id,
  PC1 = pca_full$eigenvect[,1],
  PC2 = pca_full$eigenvect[,2],
  PC3 = pca_full$eigenvect[,3],
  Population = meta_full$Population[match(pca_full$sample.id, meta_full$sample)]
)
var_pct <- round(pca_full$varprop * 100, 2)

p1 <- ggplot(pca_full_df, aes(PC1, PC2, colour=Population)) +
  geom_point(size=2.2, alpha=0.85) +
  stat_ellipse(aes(group=Population), type="norm", level=0.95, linetype=2, linewidth=0.5) +
  scale_colour_manual(values=POP_COLORS, na.value="grey60") +
  labs(x=paste0("PC1 (",var_pct[1],"%)"), y=paste0("PC2 (",var_pct[2],"%)"),
       title="PCA — full panel (all populations)") +
  theme_bw(base_size=12) + theme(legend.title=element_blank())

p2 <- ggplot(pca_full_df, aes(PC1, PC3, colour=Population)) +
  geom_point(size=2.2, alpha=0.85) +
  stat_ellipse(aes(group=Population), type="norm", level=0.95, linetype=2, linewidth=0.5) +
  scale_colour_manual(values=POP_COLORS, na.value="grey60") +
  labs(x=paste0("PC1 (",var_pct[1],"%)"), y=paste0("PC3 (",var_pct[3],"%)")) +
  theme_bw(base_size=12) + theme(legend.title=element_blank())

ggsave(file.path(DIR_FIGURES, "02_pca_full.png"),
       p1 + p2 + plot_layout(guides="collect"), width=12, height=5, dpi=180)

## ── [2/5] PCA — Italy-only panel ───────────────────────────────────────────
cat("[2/5] PCA — Italy+islands panel (n =", nrow(geno_italy), ")...\n")

tmp_gds2 <- tempfile(fileext=".gds")
snpgdsCreateGeno(tmp_gds2,
  genmat     = t(geno_italy),
  sample.id  = rownames(geno_italy),
  snp.id     = colnames(geno_italy),
  snpfirstdim = TRUE)
gds2 <- snpgdsOpen(tmp_gds2)
## LD pruning for structure analysis
set.seed(42)
snp_pruned <- snpgdsLDpruning(gds2, ld.threshold=sqrt(LD_THRESHOLD),
                               autosome.only=FALSE, verbose=FALSE)
pca_italy <- snpgdsPCA(gds2, snp.id=unlist(snp_pruned), autosome.only=FALSE, verbose=FALSE)
snpgdsClose(gds2); unlink(tmp_gds2)
saveRDS(pca_italy, file.path(DIR_RESULTS, "lentil_pca_italy.rds"))

pca_it_df <- data.frame(
  sample = pca_italy$sample.id,
  PC1 = pca_italy$eigenvect[,1],
  PC2 = pca_italy$eigenvect[,2],
  Population = meta_italy$Population[match(pca_italy$sample.id, meta_italy$sample)]
)
var_pct2 <- round(pca_italy$varprop * 100, 2)

p_it <- ggplot(pca_it_df, aes(PC1, PC2, colour=Population)) +
  geom_point(size=2.5, alpha=0.9) +
  stat_ellipse(aes(group=Population), type="norm", level=0.95, linetype=2, linewidth=0.5) +
  scale_colour_manual(values=POP_COLORS, na.value="grey60") +
  labs(x=paste0("PC1 (",var_pct2[1],"%)"), y=paste0("PC2 (",var_pct2[2],"%)"),
       title="PCA — Italy+islands (no Ethiopia)") +
  theme_bw(base_size=12) + theme(legend.title=element_blank())

## ── [3/5] DAPC — full panel ─────────────────────────────────────────────────
cat("[3/5] DAPC — full panel...\n")
geno_imp_full <- impute_mean(geno_full)
pop_full <- factor(meta_full$Population)
genind_full <- df2genind(geno_imp_full, ind.names=rownames(geno_imp_full), pop=pop_full)
dapc_full <- dapc(genind_full, pop=pop_full, n.pca=15, n.da=length(levels(pop_full))-1)
saveRDS(dapc_full, file.path(DIR_RESULTS, "lentil_dapc_full.rds"))

dapc_full_df <- data.frame(
  sample     = rownames(dapc_full$ind.coord),
  DA1        = dapc_full$ind.coord[,1],
  DA2        = if(ncol(dapc_full$ind.coord)>1) dapc_full$ind.coord[,2] else 0,
  Population = dapc_full$grp
)
var_da_full <- round(dapc_full$eig / sum(dapc_full$eig) * 100, 1)

p_dapc_full <- ggplot(dapc_full_df, aes(DA1, DA2, colour=Population)) +
  geom_point(size=2.2, alpha=0.85) +
  stat_ellipse(aes(group=Population), type="norm", level=0.95, linetype=2, linewidth=0.5) +
  scale_colour_manual(values=POP_COLORS, na.value="grey60") +
  labs(x=paste0("DA1 (",var_da_full[1],"%)"), y=paste0("DA2 (",var_da_full[2],"%)"),
       title="DAPC — full panel (all populations)") +
  theme_bw(base_size=12) + theme(legend.title=element_blank())

ggsave(file.path(DIR_FIGURES, "02_dapc_full.png"),
       p_dapc_full, width=7, height=5, dpi=180)

## ── [4/5] DAPC — Italy-only panel ───────────────────────────────────────────
cat("[4/5] DAPC — Italy+islands panel...\n")
geno_imp_it <- impute_mean(geno_italy)
pop_it      <- factor(meta_italy$Population)
genind_it   <- df2genind(geno_imp_it, ind.names=rownames(geno_imp_it), pop=pop_it)
dapc_italy  <- dapc(genind_it, pop=pop_it, n.pca=15, n.da=length(levels(pop_it))-1)
saveRDS(dapc_italy, file.path(DIR_RESULTS, "lentil_dapc_italy.rds"))

dapc_it_df <- data.frame(
  sample     = rownames(dapc_italy$ind.coord),
  DA1        = dapc_italy$ind.coord[,1],
  DA2        = if(ncol(dapc_italy$ind.coord)>1) dapc_italy$ind.coord[,2] else 0,
  Population = dapc_italy$grp
)
var_da_it <- round(dapc_italy$eig / sum(dapc_italy$eig) * 100, 1)

p_dapc_it <- ggplot(dapc_it_df, aes(DA1, DA2, colour=Population)) +
  geom_point(size=2.5, alpha=0.9) +
  stat_ellipse(aes(group=Population), type="norm", level=0.95, linetype=2, linewidth=0.5) +
  scale_colour_manual(values=POP_COLORS, na.value="grey60") +
  labs(x=paste0("LD1 (",var_da_it[1],"%)"), y=paste0("LD2 (",var_da_it[2],"%)"),
       title="DAPC — Italy+islands (no Ethiopia)") +
  theme_bw(base_size=12) + theme(legend.title=element_blank())

## Combined PCA + DAPC for Italy panel (Figure 2)
ggsave(file.path(DIR_FIGURES, "02_pca_italy.png"),  p_it,      width=7, height=5, dpi=180)
ggsave(file.path(DIR_FIGURES, "02_dapc_italy.png"), p_dapc_it, width=7, height=5, dpi=180)

## ── [5/5] TESS3 spatial ancestry ─────────────────────────────────────────────
## NOTE: TESS3 barplots are the PRIMARY display (Reviewer comment 12).
##       Interpolated maps are SUPPLEMENTARY with caveat about sample size.
cat("[5/5] TESS3 spatial ancestry (K =", paste(2:TESS3_K_MAX, collapse=","), ")...\n")

coords <- cbind(meta_italy$Longitude_numeric, meta_italy$Latitude_numeric)
geno_tess <- geno_imp_it
geno_tess[geno_tess > 2] <- 2
geno_tess[geno_tess < 0] <- 0

tess_obj <- tess3(X        = geno_tess,
                  coord    = coords,
                  K        = 2:TESS3_K_MAX,
                  method   = "projected.ls",
                  ploidy   = 2,
                  rep      = 5,
                  col.palette = tess3r::CreatePalette())
saveRDS(tess_obj, file.path(DIR_RESULTS, "lentil_tess3_italy.rds"))

for (k in 2:TESS3_K_MAX) {
  qmat <- qmatrix(tess_obj, K = k)
  qdf  <- as.data.frame(qmat)
  qdf$sample     <- rownames(geno_tess)
  qdf$Population <- meta_italy$Population
  write.csv(qdf, file.path(DIR_RESULTS, sprintf("tess3_qmatrix_K%d.csv", k)),
            row.names=FALSE)

  ## Barplot (PRIMARY — Figure 3)
  qlong <- tidyr::pivot_longer(qdf, cols=starts_with("V"),
                               names_to="Cluster", values_to="Ancestry")
  p_bar <- ggplot(qlong, aes(x=sample, y=Ancestry, fill=Cluster)) +
    geom_col(width=1) +
    facet_grid(. ~ Population, scales="free_x", space="free_x") +
    scale_fill_brewer(palette="Set2") +
    labs(title=paste0("TESS3 ancestry proportions — K = ", k,
                      "\nItaly+islands panel (no Ethiopia)"),
         x="Individuals", y="Ancestry proportions") +
    theme_minimal(base_size=11) +
    theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(),
          panel.spacing=unit(0.3,"lines"), strip.text=element_text(size=8),
          legend.position="none")
  ggsave(file.path(DIR_FIGURES, sprintf("02_tess3_barplot_K%d.png", k)),
         p_bar, width=10, height=4, dpi=180)

  ## Interpolated map (SUPPLEMENTARY — with caveat)
  map_grid <- try(plot(tess_obj, K=k, interpolation.model=FieldsKrigModel(10),
                       resolution=c(200,200), col.palette=tess3r::CreatePalette(),
                       map.polygon=maps::map("world", regions=c("Italy","Greece",
                                            "Tunisia","Algeria","Libya","Croatia"),
                                            fill=TRUE, plot=FALSE)),
                  silent=TRUE)
  if (!inherits(map_grid,"try-error")) {
    png(file.path(DIR_FIGURES, sprintf("02_tess3_map_K%d_SUPP.png", k)),
        width=1200, height=900, res=150)
    plot(tess_obj, K=k, interpolation.model=FieldsKrigModel(10),
         resolution=c(200,200), col.palette=tess3r::CreatePalette(),
         main=paste("TESS3 spatial ancestry K =", k,
                    "\n(Supplementary — interpret with caution; n=79)"))
    dev.off()
  }
  cat("  K =", k, "done\n")
}

cat("\n[02] Population structure complete.\n")
