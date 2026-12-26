## Fix genetic offset maps — replot saved .tif rasters zoomed to Mediterranean
## Uses only terra + ggplot2 (no CRAN packages needed)
## Add this as script 10b_fix_offset_zoom.R in the pipeline

library(terra)
library(ggplot2)
library(dplyr)

## ── Config ───────────────────────────────────────────────────────────────────
OUT_DIR    <- "figures/genetic_offset"
TIF_DIR    <- "results/genetic_offset"
META_FILE  <- "results/mediterranean_samples.csv"  # saved by script 10

MED_LON_MIN <- -10; MED_LON_MAX <- 40
MED_LAT_MIN <-  30; MED_LAT_MAX <- 45

MODELS  <- c("ACCESS-ESM1-5","BCC-CSM2-MR","CanESM5","CNRM-CM6-1","IPSL-CM6A-LR","MIROC6")
SSPS    <- c("ssp245","ssp585")
PERIODS <- c("2041-2060","2081-2100")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
cat("[1/3] Loading sample coordinates...\n")

## Sample point overlay
pts_df <- tryCatch(
  read.csv(META_FILE),
  error = function(e) NULL
)
if (is.null(pts_df)) {
  meta <- tryCatch(readRDS("results/lentil_meta_italy.rds"), error = function(e) NULL)
  if (!is.null(meta)) {
    lon_col <- intersect(c("Longitude_numeric","Longitude","lon"), names(meta))[1]
    lat_col <- intersect(c("Latitude_numeric","Latitude","lat"),  names(meta))[1]
    pts_df  <- data.frame(lon = as.numeric(meta[[lon_col]]),
                          lat = as.numeric(meta[[lat_col]]))
    pts_df  <- pts_df[complete.cases(pts_df) &
                      pts_df$lon >= MED_LON_MIN & pts_df$lon <= MED_LON_MAX &
                      pts_df$lat >= MED_LAT_MIN & pts_df$lat <= MED_LAT_MAX, ]
  }
}
cat("  Sample points:", if (!is.null(pts_df)) nrow(pts_df) else 0, "\n")

## ── Helper ───────────────────────────────────────────────────────────────────
plot_offset <- function(r, title_str, pts = NULL, fn = NULL, w = 8, h = 5.5) {
  df <- as.data.frame(r, xy = TRUE)
  names(df)[3] <- "offset"
  df <- df[!is.na(df$offset), ]
  if (nrow(df) == 0) { message("  No data for: ", title_str); return(invisible(NULL)) }

  cap <- quantile(df$offset, 0.98, na.rm = TRUE)

  ## World borders from maps package (available via apt r-cran-maps)
  world <- ggplot2::map_data("world")

  p <- ggplot(df, aes(x = x, y = y, fill = offset)) +
    geom_raster(interpolate = TRUE) +
    ## Country borders
    geom_polygon(data = world, aes(x = long, y = lat, group = group),
                 fill = NA, colour = "grey40", linewidth = 0.3,
                 inherit.aes = FALSE) +
    scale_fill_gradientn(
      colours = c("#0D0887","#4B0C6B","#7E03A8","#A92395",
                  "#CC4678","#E96B5A","#F89441","#FDC328","#F0F921"),
      name    = "Genetic\nOffset",
      limits  = c(0, cap),
      oob     = scales::squish
    ) +
    coord_sf(
      xlim   = c(MED_LON_MIN, MED_LON_MAX),
      ylim   = c(MED_LAT_MIN, MED_LAT_MAX),
      expand = FALSE
    ) +
    labs(title = title_str, x = "Longitude (°E)", y = "Latitude (°N)") +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(size = 11, face = "bold"),
      panel.grid    = element_blank(),
      legend.position = "right"
    )

  if (!is.null(pts) && nrow(pts) > 0) {
    p <- p + geom_point(
      data = pts, aes(x = lon, y = lat), inherit.aes = FALSE,
      shape = 21, fill = "white", colour = "black",
      size = 1.8, stroke = 0.5
    )
  }

  if (!is.null(fn)) {
    ggsave(fn, p, width = w, height = h, dpi = 200)
    message("  Saved: ", fn)
  }
  invisible(p)
}

## ── Replot all individual model maps ─────────────────────────────────────────
cat("[2/3] Replotting individual model maps...\n")
all_rasters <- list()

for (ssp in SSPS) for (period in PERIODS) {
  model_rasters <- list()
  for (mod in MODELS) {
    tif <- file.path(TIF_DIR, sprintf("offset_%s_%s_%s.tif", mod, ssp, period))
    if (!file.exists(tif)) { message("  Missing: ", tif); next }
    r <- terra::rast(tif)
    model_rasters[[mod]] <- r
    fn <- file.path(OUT_DIR, sprintf("offset_%s_%s_%s.png", mod, ssp, period))
    ttl <- sprintf("%s | %s | %s", mod, toupper(ssp), period)
    plot_offset(r, ttl, pts = pts_df, fn = fn, w = 7, h = 5)
  }
  ## Mean across models for this scenario×period
  if (length(model_rasters) > 0) {
    stk  <- terra::rast(model_rasters)
    mean_r <- terra::app(stk, mean, na.rm = TRUE)
    key  <- paste0(ssp, "_", period)
    all_rasters[[key]] <- mean_r
    fn_mean <- file.path(OUT_DIR, sprintf("mean_offset_%s_%s.png", ssp, period))
    ttl_mean <- sprintf("Mean across CMIP6 models | %s | %s", toupper(ssp), period)
    plot_offset(mean_r, ttl_mean, pts = pts_df, fn = fn_mean, w = 8, h = 5.5)
  }
}

## ── Grand mean (all models, SSPs, periods) ───────────────────────────────────
cat("[3/3] Generating grand-mean offset map...\n")
if (length(all_rasters) > 0) {
  grand_stk  <- terra::rast(all_rasters)
  grand_mean <- terra::app(grand_stk, mean, na.rm = TRUE)
  plot_offset(grand_mean,
    "Mediterranean Genetic Offset\nGrand mean — all CMIP6 models, SSPs, periods",
    pts = pts_df,
    fn  = file.path(OUT_DIR, "offset_ALL_COMBINED_MEAN.png"),
    w = 9, h = 6)
}

cat("\nAll offset maps regenerated with correct Mediterranean zoom.\n")
cat("Re-run build_pptx_v2.js to update the PowerPoint.\n")
