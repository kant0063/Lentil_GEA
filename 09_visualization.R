## ============================================================
## 09_visualization.R
## 5-panel collection map, environmental network, GEBV heatmap
## Outputs: figures/09_collection_map.png,
##          figures/09_env_network.png,
##          figures/09_gebv_heatmap.png
## ============================================================
source("00_config.R")
library(ggplot2)
library(sf)
library(dplyr)
library(maps)
library(patchwork)
library(igraph)
library(reshape2)

meta_italy <- readRDS(file.path(DIR_RESULTS, "lentil_meta_italy.rds"))
bioclim    <- readRDS(file.path(DIR_RESULTS, "lentil_bioclim.rds"))
env_vars   <- readRDS(file.path(DIR_RESULTS, "lentil_env_vars.rds"))

## ── [1/3] 5-panel collection map (Figure 1) ─────────────────────────────────
cat("[1/3] Collection map...\n")
pts <- meta_italy[!is.na(meta_italy$Longitude_numeric) &
                  !is.na(meta_italy$Latitude_numeric), ]
pts$Population <- factor(pts$Population)

world <- ggplot2::map_data("world")
italy <- ggplot2::map_data("world", region="Italy")

## Colour palette for populations
pop_cols_local <- POP_COLORS[levels(pts$Population)]

## Panel A: all Italy
pA <- ggplot(pts, aes(Longitude_numeric, Latitude_numeric, colour=Population)) +
  geom_polygon(data=italy, aes(long,lat,group=group),
               fill="#F5F0E8", colour="grey70", linewidth=0.3, inherit.aes=FALSE) +
  geom_point(size=2.5, alpha=0.9) +
  scale_colour_manual(values=pop_cols_local, na.value="grey60") +
  coord_sf(xlim=c(6,19), ylim=c(36,48), expand=FALSE) +
  annotate("rect", xmin=11.5,xmax=16.5,ymin=35,ymax=38.5,
           colour="red",fill=NA,linewidth=0.6,linetype="dashed") +
  labs(x="Longitude (°E)", y="Latitude (°N)",
       title="A. All sites — Italy", colour="Area") +
  theme_bw(base_size=9) + theme(legend.position="bottom",
                                 legend.text=element_text(size=7))

## Panel B: Southern Sicily & Islands
pB <- ggplot(pts, aes(Longitude_numeric, Latitude_numeric, colour=Population)) +
  geom_polygon(data=world, aes(long,lat,group=group),
               fill="#F5F0E8", colour="grey70", linewidth=0.3, inherit.aes=FALSE) +
  geom_point(size=2.8, alpha=0.9) +
  scale_colour_manual(values=pop_cols_local, na.value="grey60") +
  coord_sf(xlim=c(11.5,16.5), ylim=c(35,38.5), expand=FALSE) +
  labs(x=NULL, y=NULL, title="B. Southern Sicily & Islands") +
  theme_bw(base_size=9) + theme(legend.position="none")

## Panel C: Lampedusa
lamp <- pts[pts$Latitude_numeric < 36.5 & pts$Longitude_numeric > 11 &
            pts$Longitude_numeric < 13.5, ]
pC <- ggplot(lamp, aes(Longitude_numeric, Latitude_numeric, colour=Population)) +
  geom_polygon(data=world, aes(long,lat,group=group),
               fill="#F5F0E8", colour="grey70", linewidth=0.3, inherit.aes=FALSE) +
  geom_point(size=3.5, alpha=0.9) +
  ggrepel::geom_text_repel(aes(label=sample), size=2.2, max.overlaps=5,
                            inherit.aes=TRUE) +
  scale_colour_manual(values=pop_cols_local, na.value="grey60") +
  coord_sf(xlim=c(12.0,13.3), ylim=c(35.3,36.0), expand=FALSE) +
  labs(x=NULL, y=NULL, title="C. Lampedusa") +
  theme_bw(base_size=9) + theme(legend.position="none")

## Panel D: Pontine Islands (Latium coast)
ponti <- pts[pts$Latitude_numeric > 40.8 & pts$Latitude_numeric < 41.5 &
             pts$Longitude_numeric > 12.5 & pts$Longitude_numeric < 13.5, ]
pD <- ggplot(pts, aes(Longitude_numeric, Latitude_numeric, colour=Population)) +
  geom_polygon(data=world, aes(long,lat,group=group),
               fill="#F5F0E8", colour="grey70", linewidth=0.3, inherit.aes=FALSE) +
  geom_point(size=3.5, alpha=0.9) +
  scale_colour_manual(values=pop_cols_local, na.value="grey60") +
  coord_sf(xlim=c(12.5,13.5), ylim=c(40.8,41.5), expand=FALSE) +
  labs(x=NULL, y=NULL, title="D. Latium / Pontine Is.") +
  theme_bw(base_size=9) + theme(legend.position="none")

## Panel E: Tremiti Islands
trem <- pts[pts$Latitude_numeric > 42.0 & pts$Latitude_numeric < 42.3 &
            pts$Longitude_numeric > 15.3 & pts$Longitude_numeric < 15.6, ]
pE <- ggplot(pts, aes(Longitude_numeric, Latitude_numeric, colour=Population)) +
  geom_polygon(data=world, aes(long,lat,group=group),
               fill="#F5F0E8", colour="grey70", linewidth=0.3, inherit.aes=FALSE) +
  geom_point(size=3.5, alpha=0.9) +
  ggrepel::geom_text_repel(aes(label=sample), size=2.2, max.overlaps=5,
                            inherit.aes=TRUE) +
  scale_colour_manual(values=pop_cols_local, na.value="grey60") +
  coord_sf(xlim=c(15.4,16.5), ylim=c(41.9,42.9), expand=FALSE) +
  labs(x=NULL, y=NULL, title="E. Adriatic / Tremiti Is.") +
  theme_bw(base_size=9) + theme(legend.position="none")

layout <- "AABCDE"
p_map <- pA + pB + pC + pD + pE +
  plot_layout(design=layout, guides="collect") &
  theme(legend.position="bottom")

ggsave(file.path(DIR_FIGURES, "09_collection_map.png"),
       p_map, width=14, height=7, dpi=180)
cat("  Collection map saved\n")

## ── [2/3] Environmental correlation network ───────────────────────────────────
cat("[2/3] Environmental network...\n")
cor_mat <- cor(bioclim, use="pairwise.complete.obs")
diag(cor_mat) <- 0

## Build graph
adj <- abs(cor_mat) >= 0.3
g   <- graph_from_adjacency_matrix(adj, mode="undirected", diag=FALSE)
E(g)$weight <- cor_mat[get.edgelist(g)]  # signed
E(g)$color  <- ifelse(E(g)$weight > 0, "#2C5F2D", "#E41A1C")
E(g)$width  <- abs(E(g)$weight) * 3
V(g)$size   <- degree(g) * 1.5 + 5

## Node type colour
node_type <- case_when(
  grepl("^bio_0?[1-9]$|^bio_1[0-9]$", names(V(g))) ~ "Bioclimatic",
  grepl("^(AWC|BLDFIE|CECSOL|CLYPPT|CRFVOL|OC|ORCD|PHI|SLT|SND|TEX|WWP)",
        names(V(g))) ~ "Soil",
  TRUE ~ "Geographic"
)
V(g)$color <- c(Bioclimatic="#E41A1C", Soil="#4DAF4A", Geographic="#377EB8")[node_type]

set.seed(42)
lo <- layout_with_fr(g)

png(file.path(DIR_FIGURES, "09_env_network.png"), width=1200, height=900, res=150)
plot(g, layout=lo,
     vertex.label=V(g)$name, vertex.label.cex=0.5,
     vertex.label.color="black",
     edge.color=E(g)$color, edge.width=E(g)$width,
     main="Environmental variable correlation network\n(|r| > 0.3; green=positive, red=negative)")
legend("bottomleft", legend=c("Bioclimatic","Soil","Geographic"),
       col=c("#E41A1C","#4DAF4A","#377EB8"), pch=16, cex=0.8, bty="n")
dev.off()
cat("  Environmental network saved\n")

## ── [3/3] GEBV heatmap ────────────────────────────────────────────────────────
cat("[3/3] GEBV heatmap...\n")
gebv_path <- file.path(DIR_RESULTS, "GEBVs_rrBLUP_all.csv")
if (file.exists(gebv_path)) {
  gebv_df <- read.csv(gebv_path, stringsAsFactors=FALSE)
  gebv_mat <- as.matrix(gebv_df[, env_vars[env_vars %in% names(gebv_df)]])
  rownames(gebv_mat) <- gebv_df$sample

  ## Z-score
  gebv_z <- scale(gebv_mat)

  ## Melt for ggplot
  gebv_long <- melt(gebv_z, varnames=c("sample","variable"), value.name="GEBV")
  gebv_long$Population <- meta_italy$Population[match(gebv_long$sample, meta_italy$sample)]

  p_hm <- ggplot(gebv_long, aes(variable, sample, fill=GEBV)) +
    geom_tile() +
    scale_fill_gradient2(low="#377EB8", mid="white", high="#E41A1C",
                         midpoint=0, name="GEBV\n(z-score)") +
    facet_grid(Population ~ ., scales="free_y", space="free_y") +
    labs(x="Environmental variable", y="Accession",
         title="Genomic Estimated Adaptive Values (GEAVs) — rrBLUP") +
    theme_bw(base_size=9) +
    theme(axis.text.x=element_text(angle=45, hjust=1, size=7),
          axis.text.y=element_blank(), axis.ticks.y=element_blank(),
          strip.text.y=element_text(angle=0, size=7))
  ggsave(file.path(DIR_FIGURES, "09_gebv_heatmap.png"),
         p_hm, width=10, height=8, dpi=180)
  cat("  GEBV heatmap saved\n")
} else {
  cat("  GEBVs not found — run 08_genomic_prediction.R first\n")
}

cat("\n[09] Visualization complete.\n")
