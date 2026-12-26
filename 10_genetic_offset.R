## ============================================================
## 10_genetic_offset.R
## LFMM2-based genetic offset restricted to Mediterranean domain.
## Downloads WorldClim (current) and CMIP6 (future) climate rasters.
## Addresses Reviewer comment 16 (restrict to study region) and 8.
## Outputs: results/genetic_offset/*.tif, figures/genetic_offset/*.png,
##          results/lfmm_B_matrix.csv, results/lfmm_candidate_snps.csv
## ============================================================
source("00_config.R")
library(LEA)
library(terra)
library(geodata)
library(ggplot2)
library(dplyr)

## Load data
geno_italy <- readRDS(file.path(DIR_RESULTS, "lentil_geno_italy.rds"))
meta_italy <- readRDS(file.path(DIR_RESULTS, "lentil_meta_italy.rds"))
env_vars   <- readRDS(file.path(DIR_RESULTS, "lentil_env_vars.rds"))

lon_col <- intersect(c("Longitude_numeric","Longitude"), names(meta_italy))[1]
lat_col <- intersect(c("Latitude_numeric","Latitude"),  names(meta_italy))[1]

## Mediterranean filter
in_med <- !is.na(meta_italy[[lon_col]]) & !is.na(meta_italy[[lat_col]]) &
          meta_italy[[lon_col]] >= MED_LON_MIN & meta_italy[[lon_col]] <= MED_LON_MAX &
          meta_italy[[lat_col]] >= MED_LAT_MIN & meta_italy[[lat_col]] <= MED_LAT_MAX

geno_med <- geno_italy[in_med, , drop=FALSE]
lon_med  <- meta_italy[[lon_col]][in_med]
lat_med  <- meta_italy[[lat_col]][in_med]
n_samp   <- nrow(geno_med)
cat("[1/10] Mediterranean samples:", n_samp, "\n")

## Save sample coordinates for 10b
write.csv(data.frame(lon=lon_med, lat=lat_med),
          file.path(DIR_RESULTS, "mediterranean_samples.csv"), row.names=FALSE)

## ── [2/10] Filter to WorldClim bio variables only (CMIP6 compatibility) ──────
## Soil variables cannot be projected; use only bio_* variables
bio_vars <- env_vars[grepl("bio", env_vars, ignore.case=TRUE)]
cat("[2/10] Bio variables for LFMM:", length(bio_vars), "\n")

## ── [3/10] Impute and prep genotype matrix ───────────────────────────────────
cat("[3/10] Preparing genotype matrix...\n")
geno_imp <- geno_med
for (j in seq_len(ncol(geno_imp))) {
  na_i <- is.na(geno_imp[,j])
  if (any(na_i)) geno_imp[na_i,j] <- mean(geno_imp[,j], na.rm=TRUE)
}
## Remove zero-variance SNPs
var_ok   <- apply(geno_imp, 2, function(x) var(x, na.rm=TRUE) > 0)
geno_imp <- geno_imp[, var_ok, drop=FALSE]
cat("   SNPs after variance filter:", ncol(geno_imp), "\n")

## ── [4/10] Download WorldClim current climate ─────────────────────────────────
cat("[4/10] Downloading WorldClim (current)...\n")
wc_cache <- file.path(DIR_RESULTS, "wc_current.rds")
if (file.exists(wc_cache)) {
  wc_r <- readRDS(wc_cache)
} else {
  wc_r <- geodata::worldclim_global(var="bio", res=10,
                                     path=file.path(tempdir(),"wc"))
  saveRDS(wc_r, wc_cache)
}

## Normalize WorldClim layer names → bio_1 .. bio_19
normalize_bio <- function(nm) {
  gsub(".*bioc?[_]?0*(\\d+).*", "bio_\\1", nm, perl=TRUE, ignore.case=TRUE)
}
names(wc_r) <- normalize_bio(names(wc_r))

## Crop to Mediterranean
med_ext <- terra::ext(MED_LON_MIN, MED_LON_MAX, MED_LAT_MIN, MED_LAT_MAX)
wc_med  <- terra::crop(wc_r, med_ext)

## Match bio_vars to available WorldClim layers
common_bio <- intersect(bio_vars, names(wc_med))
if (length(common_bio) == 0) stop("No matching bio vars between pipeline and WorldClim")
wc_curr <- wc_med[[common_bio]]
cat("   WorldClim layers used:", paste(common_bio, collapse=", "), "\n")

## ── [5/10] Extract current climate at sample locations ─────────────────────
cat("[5/10] Extracting current climate at sample sites...\n")
pts    <- terra::vect(cbind(lon_med, lat_med), crs="EPSG:4326")
curr_m <- terra::extract(wc_curr, pts)[,-1,drop=FALSE]
## Impute island NAs with column medians
for (j in seq_len(ncol(curr_m))) {
  na_i <- is.na(curr_m[,j])
  if (any(na_i)) curr_m[na_i,j] <- median(curr_m[!na_i,j], na.rm=TRUE)
}
## Remove zero-variance columns
var_ok_bio <- sapply(curr_m, function(x) var(x, na.rm=TRUE) > 0)
curr_m  <- curr_m[, var_ok_bio, drop=FALSE]
wc_curr <- wc_curr[[names(curr_m)]]
env_vars_med <- names(curr_m)
cat("   Bio vars with variance:", length(env_vars_med), "\n")

## ── [6/10] Write geno LEA file and run LFMM2 ─────────────────────────────────
cat("[6/10] Running LFMM2...\n")
## Convert to 0/1/2 integers for LEA
geno_int <- matrix(as.integer(round(geno_imp)), nrow=nrow(geno_imp))
geno_int[geno_int < 0] <- 0L; geno_int[geno_int > 2] <- 2L

tmpdir    <- file.path(tempdir(), "lfmm_lentil")
dir.create(tmpdir, showWarnings=FALSE)
geno_file <- file.path(tmpdir, "geno.lfmm")
write.lfmm(geno_int, geno_file)

## Cap K to avoid SVD failures
n_env <- ncol(curr_m)
K_use <- min(LFMM_K, floor(n_samp/2) - 1L, n_env)
cat("   LFMM2 K =", K_use, "\n")

lfmm_mod <- lfmm2(input=geno_file, env=as.matrix(curr_m),
                  K=K_use, effect.sizes=TRUE)
cat("   LFMM2 fitted\n")

## Save B matrix (effect sizes)
B <- lfmm_mod@B
colnames(B) <- env_vars_med
B_df <- as.data.frame(B); B_df$marker <- colnames(geno_imp)
write.csv(B_df, file.path(DIR_RESULTS, "lfmm_B_matrix.csv"), row.names=FALSE)

## Candidate SNPs
pv_full <- lfmm2.test(object=lfmm_mod, input=geno_file,
                      env=as.matrix(curr_m), full=TRUE)
pv_vec  <- as.numeric(pv_full$pvalues)
p_adj   <- p.adjust(pv_vec, method="BH")
cand_idx <- which(pv_vec < 1e-5)
cat("   Candidate SNPs (p < 1e-5):", length(cand_idx), "\n")
if (length(cand_idx) > 0) {
  cand_df <- data.frame(snp_index=cand_idx,
                        marker=colnames(geno_imp)[cand_idx],
                        pval=pv_vec[cand_idx],
                        p_adj=p_adj[cand_idx])
  write.csv(cand_df, file.path(DIR_RESULTS, "lfmm_candidate_snps.csv"), row.names=FALSE)
}

## ── [7/10] Genetic offset function ──────────────────────────────────────────
cat("[7/10] Setting up offset computation...\n")
## B^T B for Euclidean offset in effect-size space
BtB <- t(B) %*% B

compute_offset_raster <- function(curr_r, fut_r, BtB_m, common_vars) {
  fut_common  <- fut_r[[common_vars]]
  fut_aligned <- terra::resample(fut_common, curr_r, method="bilinear")
  diff_r <- fut_aligned - curr_r
  terra::app(diff_r, fun=function(de) {
    if (anyNA(de)) return(NA_real_)
    sqrt(as.numeric(t(de) %*% BtB_m %*% de))
  })
}

## ── [8/10] CMIP6 projections ────────────────────────────────────────────────
cat("[8/10] Computing CMIP6 offset maps...\n")
dir.create(DIR_OFFSET, recursive=TRUE, showWarnings=FALSE)
dir.create("figures/genetic_offset", recursive=TRUE, showWarnings=FALSE)

offset_means <- list()

for (ssp in CMIP6_SSPS) {
  for (period in CMIP6_PERIODS) {
    cat(sprintf("  Scenario: %s %s\n", ssp, period))
    model_rasters <- list()

    for (mod_name in CMIP6_MODELS) {
      cat("    Model:", mod_name, "... ")
      fut_cache <- file.path(DIR_RESULTS, sprintf("fut_%s_%s_%s.rds",
                              mod_name, ssp, CMIP6_PERIOD_STR[period]))
      tryCatch({
        if (file.exists(fut_cache)) {
          fut_r <- readRDS(fut_cache)
        } else {
          fut_r <- geodata::cmip6_world(
            model  = mod_name,
            ssp    = sub("ssp","",ssp),
            time   = CMIP6_PERIOD_STR[period],
            var    = "bioc", res = 10,
            path   = file.path(tempdir(),"cmip6"))
          saveRDS(fut_r, fut_cache)
        }
        names(fut_r)   <- normalize_bio(names(fut_r))
        fut_med        <- terra::crop(fut_r, med_ext)
        common_fut     <- intersect(env_vars_med, names(fut_med))
        if (length(common_fut) == 0) { cat("no common vars\n"); next }
        BtB_sel <- BtB[common_fut, common_fut]
        off_r   <- compute_offset_raster(wc_curr[[common_fut]], fut_med,
                                         BtB_sel, common_fut)
        model_rasters[[mod_name]] <- off_r

        ## Save individual model tif and png
        tif_fn <- file.path(DIR_OFFSET, sprintf("offset_%s_%s_%s.tif", mod_name, ssp, period))
        terra::writeRaster(off_r, tif_fn, overwrite=TRUE)

        off_df <- as.data.frame(off_r, xy=TRUE)
        names(off_df)[3] <- "offset"
        off_df <- off_df[!is.na(off_df$offset),]
        p_mod <- ggplot(off_df, aes(x,y,fill=offset)) +
          geom_raster(interpolate=TRUE) +
          geom_polygon(data=ggplot2::map_data("world"),
                       aes(long,lat,group=group), fill=NA, colour="grey40",
                       linewidth=0.3, inherit.aes=FALSE) +
          scale_fill_gradientn(colours=c("#0D0887","#7E03A8","#CC4678",
                                         "#F89441","#F0F921"),
                               name="Offset", oob=scales::squish,
                               limits=c(0,quantile(off_df$offset,.98,na.rm=TRUE))) +
          coord_sf(xlim=c(MED_LON_MIN,MED_LON_MAX),
                   ylim=c(MED_LAT_MIN,MED_LAT_MAX), expand=FALSE) +
          labs(title=sprintf("%s | %s | %s",mod_name,toupper(ssp),period),
               x="Longitude (°E)", y="Latitude (°N)") +
          theme_bw(base_size=11) + theme(panel.grid=element_blank())
        ggsave(file.path("figures/genetic_offset",
                         sprintf("offset_%s_%s_%s.png",mod_name,ssp,period)),
               p_mod, width=7, height=5, dpi=180)
        cat("OK\n")
      }, error=function(e) cat("ERROR:", e$message, "\n"))
    }

    if (length(model_rasters) == 0) next

    ## Mean across models
    stk    <- terra::rast(model_rasters)
    mean_r <- terra::app(stk, mean, na.rm=TRUE)
    key    <- paste0(ssp,"_",period)
    offset_means[[key]] <- mean_r
    terra::writeRaster(mean_r,
      file.path(DIR_OFFSET, sprintf("mean_offset_%s_%s.tif",ssp,period)),
      overwrite=TRUE)
  }
}

## ── [9/10] Grand-mean and combined mean png ──────────────────────────────────
cat("[9/10] Grand-mean offset map...\n")
pts_df <- data.frame(lon=lon_med, lat=lat_med)

make_offset_map <- function(r, title_str, pts=NULL, fn=NULL, w=8, h=5.5) {
  df <- as.data.frame(r, xy=TRUE); names(df)[3] <- "offset"
  df <- df[!is.na(df$offset),]
  if(nrow(df)==0){message("No data: ",title_str);return(invisible(NULL))}
  cap <- quantile(df$offset,.98,na.rm=TRUE)
  p <- ggplot(df,aes(x,y,fill=offset)) +
    geom_raster(interpolate=TRUE) +
    geom_polygon(data=ggplot2::map_data("world"),
                 aes(long,lat,group=group),fill=NA,colour="grey40",
                 linewidth=0.3,inherit.aes=FALSE) +
    scale_fill_gradientn(colours=c("#0D0887","#7E03A8","#CC4678","#F89441","#F0F921"),
                         name="Genetic\nOffset",limits=c(0,cap),oob=scales::squish) +
    coord_sf(xlim=c(MED_LON_MIN,MED_LON_MAX),ylim=c(MED_LAT_MIN,MED_LAT_MAX),expand=FALSE) +
    labs(title=title_str,x="Longitude (°E)",y="Latitude (°N)") +
    theme_bw(base_size=12) + theme(panel.grid=element_blank())
  if(!is.null(pts)&&nrow(pts)>0)
    p <- p + geom_point(data=pts,aes(lon,lat),inherit.aes=FALSE,
                        shape=21,fill="white",colour="black",size=1.8,stroke=0.5)
  if(!is.null(fn)) ggsave(fn,p,width=w,height=h,dpi=200)
  invisible(p)
}

## Save mean offset maps with correct zoom
for (key in names(offset_means)) {
  parts <- strsplit(key,"_(?=[0-9])",perl=TRUE)[[1]]
  make_offset_map(offset_means[[key]],
    sprintf("Mean CMIP6 offset | %s | %s",toupper(parts[1]),parts[2]),
    pts=pts_df,
    fn=file.path("figures/genetic_offset",
                 sprintf("mean_offset_%s.png",key)))
}

## Grand mean
if(length(offset_means)>1){
  grand <- terra::app(terra::rast(offset_means), mean, na.rm=TRUE)
  terra::writeRaster(grand,
    file.path(DIR_OFFSET,"offset_ALL_COMBINED_MEAN.tif"), overwrite=TRUE)
  make_offset_map(grand,
    "Mediterranean Genetic Offset\nGrand mean — all CMIP6 models, SSPs, periods",
    pts=pts_df,
    fn=file.path("figures/genetic_offset","offset_ALL_COMBINED_MEAN.png"),
    w=9, h=6)
}

cat("\n[10] Genetic offset complete.\n")
cat("  Scenarios computed:", length(offset_means), "\n")
cat("  Run 10b_fix_offset_zoom.R after this if map extents need adjustment.\n")
