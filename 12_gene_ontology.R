## ============================================================
## 12_gene_ontology.R
## GO enrichment for eGWAS and RDA candidate genes using topGO.
## Uses base R throughout (topGO masks dplyr functions).
## Requires GFF3 annotation and gene2go file from script 11.
## Outputs: results/go/go_enrichment_*.csv,
##          figures/go/go_barplot_*.png
## ============================================================
source("00_config.R")

## Load topGO without loading dplyr (which it masks)
suppressPackageStartupMessages({
  library(topGO)
  library(ggplot2)
})

## ── [1/7] Setup — locate input files ────────────────────────────────────────
cat("[1/7] Setting up GO enrichment...\n")

## gene2go file (from script 11 or 00_config.R)
go_file <- if (!is.null(GO_ANNOTATION_FILE) && file.exists(GO_ANNOTATION_FILE)) {
  GO_ANNOTATION_FILE
} else {
  file.path(DIR_RESULTS, "lentil_gene2go.tsv")
}
if (!file.exists(go_file)) stop("gene2go file not found. Run 11_build_gene2go.R first.")
cat("  Gene2GO file:", go_file, "\n")

## ── [2/7] Load GFF3 ─────────────────────────────────────────────────────────
cat("[2/7] Loading GFF3...\n")
LD_DECAY_BP <- tryCatch({
  gw <- read.csv(file.path(DIR_RESULTS, "ld_decay_genome_wide_parameters.csv"))
  val <- as.numeric(gw$r2_02_distance[1])
  if (is.na(val)) 17000L else as.integer(val)
}, error=function(e) {
  tryCatch({
    load(file.path(DIR_RESULTS, "egwas_results.RData"))
    as.integer(LD_DECAY_BP)
  }, error=function(e2) 17000L)
})
cat("  LD decay window:", LD_DECAY_BP, "bp\n")

gff <- NULL
if (file.exists(GFF_FILE)) {
  ## Parse GFF3 — tab-delimited, skip header lines
  gff_lines <- readLines(GFF_FILE)
  gff_lines <- gff_lines[!startsWith(gff_lines, "#")]
  gff_mat   <- do.call(rbind, strsplit(gff_lines, "\t"))
  gff_df    <- as.data.frame(gff_mat, stringsAsFactors=FALSE)
  names(gff_df) <- c("seqid","source","type","start","end","score","strand","phase","attributes")
  gff_df    <- gff_df[gff_df$type == "gene", , drop=FALSE]
  gff_df$start <- as.integer(gff_df$start)
  gff_df$end   <- as.integer(gff_df$end)
  gff_df$seqid <- tolower(gff_df$seqid)   # normalise chromosome case

  ## Extract gene ID from attributes
  gff_df$gene_id <- regmatches(gff_df$attributes,
                                regexpr("ID=[^;]+", gff_df$attributes))
  gff_df$gene_id <- sub("ID=","", gff_df$gene_id)
  cat("  GFF3 genes loaded:", nrow(gff_df), "\n")
  gff <- gff_df
} else {
  cat("  GFF3 not found (", GFF_FILE, ") — gene proximity will be skipped\n")
}

## ── [3/7] Load GO annotation ─────────────────────────────────────────────────
cat("[3/7] Loading GO annotation...\n")
go_raw <- tryCatch(
  read.table(go_file, sep="\t", header=TRUE, stringsAsFactors=FALSE,
             comment.char="", quote=""),
  error=function(e) read.csv(go_file, stringsAsFactors=FALSE)
)

## Find query and go columns
qcol <- intersect(c("query_id","gene_id","Gene","locus"), names(go_raw))[1]
gcol <- intersect(c("go_id","GO_ID","go","GO"), names(go_raw))[1]
if (is.na(qcol) || is.na(gcol)) stop("Cannot identify query/GO columns in gene2go file")

go_df <- go_raw[, c(qcol, gcol), drop=FALSE]
names(go_df) <- c("gene","go_id")
go_df <- go_df[!is.na(go_df$gene) & !is.na(go_df$go_id) &
               grepl("^GO:", go_df$go_id), , drop=FALSE]
cat("  GO annotations:", nrow(go_df), "gene-GO pairs,",
    length(unique(go_df$gene)), "unique genes\n")

## Build topGO gene2GO list
gene2go_list <- split(go_df$go_id, go_df$gene)

## ── [4/7] Load candidate gene lists ─────────────────────────────────────────
cat("[4/7] Loading candidate genes...\n")

## Helper: load candidate SNPs and find nearby genes in GFF
find_nearby_genes <- function(cand_df, gff_df, window_bp) {
  if (is.null(gff_df) || nrow(gff_df) == 0) return(character(0))
  genes <- character(0)
  for (i in seq_len(nrow(cand_df))) {
    chr <- tolower(as.character(cand_df$chrom[i]))
    pos <- as.integer(cand_df$pos[i])
    if (is.na(chr) || is.na(pos)) next
    nearby <- gff_df[gff_df$seqid == chr &
                     gff_df$end   >= pos - window_bp &
                     gff_df$start <= pos + window_bp, , drop=FALSE]
    if (nrow(nearby) > 0) genes <- c(genes, nearby$gene_id)
  }
  unique(genes)
}

## Load eGWAS candidates
load_candidates <- function(path, chrom_col=NULL, pos_col=NULL) {
  if (!file.exists(path)) { cat("  Not found:", path, "\n"); return(NULL) }
  df <- read.csv(path, stringsAsFactors=FALSE)
  ## Handle both 'marker' and 'snp_index' naming
  if (!"marker" %in% names(df) && "snp_index" %in% names(df)) {
    snp_info <- readRDS(file.path(DIR_RESULTS, "lentil_snp_info.rds"))
    df$marker <- snp_info$marker[df$snp_index]
    df$chrom  <- snp_info$CHROM[df$snp_index]
    df$pos    <- snp_info$POS[df$snp_index]
  } else {
    ## Try to get chrom/pos from snp_info
    if (!"chrom" %in% names(df)) {
      snp_info <- readRDS(file.path(DIR_RESULTS, "lentil_snp_info.rds"))
      m <- match(df$marker, snp_info$marker)
      df$chrom <- snp_info$CHROM[m]
      df$pos   <- snp_info$POS[m]
    }
  }
  df$chrom <- tolower(as.character(df$chrom))
  df
}

cands_egwas <- load_candidates(file.path(DIR_RESULTS, "lfmm_candidate_snps.csv"))
cands_rda   <- load_candidates(file.path(DIR_RESULTS, "rda_candidate_snps.csv"))

## ── [5/7] Find nearby genes ─────────────────────────────────────────────────
cat("[5/7] Finding nearby genes (window =", LD_DECAY_BP, "bp)...\n")
genes_egwas <- if (!is.null(cands_egwas)) {
  find_nearby_genes(cands_egwas, gff, LD_DECAY_BP)
} else character(0)
genes_rda   <- if (!is.null(cands_rda)) {
  find_nearby_genes(cands_rda, gff, LD_DECAY_BP)
} else character(0)
cat("  Genes near eGWAS candidates:", length(genes_egwas), "\n")
cat("  Genes near RDA candidates:",   length(genes_rda),   "\n")

## ── [6/7] topGO enrichment ──────────────────────────────────────────────────
cat("[6/7] Running topGO enrichment...\n")
all_genes <- names(gene2go_list)
dir.create(file.path(DIR_RESULTS,"go"), showWarnings=FALSE)
dir.create(file.path(DIR_FIGURES,"go"), showWarnings=FALSE)

run_topgo <- function(candidate_genes, universe, gene2go, ontology="BP",
                      label="candidates") {
  if (length(candidate_genes) == 0) {
    cat("  No candidates for", label, "\n"); return(NULL)
  }
  score_vec           <- as.integer(universe %in% candidate_genes)
  names(score_vec)    <- universe

  go_data <- tryCatch(
    new("topGOdata",
        ontology   = ontology,
        allGenes   = setNames(factor(score_vec), universe),
        geneSel    = function(x) x == 1,
        annot      = annFUN.gene2GO,
        gene2GO    = gene2go),
    error=function(e) { cat("topGOdata error:", e$message, "\n"); NULL }
  )
  if (is.null(go_data)) return(NULL)

  res_fisher <- runTest(go_data, algorithm="classic", statistic="fisher")
  res_ks     <- tryCatch(
    runTest(go_data, algorithm="elim", statistic="ks"),
    error=function(e) res_fisher
  )

  tbl <- tryCatch(
    GenTable(go_data, classicFisher=res_fisher, elimKS=res_ks,
             orderBy="classicFisher", ranksOf="classicFisher", topNodes=20),
    error=function(e) NULL
  )
  if (!is.null(tbl)) {
    tbl$candidate_set <- label
    tbl$ontology      <- ontology
    tbl$classicFisher <- suppressWarnings(as.numeric(tbl$classicFisher))
    write.csv(tbl, file.path(DIR_RESULTS,"go",
                              paste0("go_enrichment_",label,"_",ontology,".csv")),
              row.names=FALSE)
    ## Barplot
    tbl_sig <- tbl[!is.na(tbl$classicFisher) & tbl$classicFisher < 0.1, , drop=FALSE]
    if (nrow(tbl_sig) > 0) {
      p_bar <- ggplot(tbl_sig[seq_len(min(15,nrow(tbl_sig))),],
                      aes(x=reorder(Term, -classicFisher), y=-log10(classicFisher),
                          fill=-log10(classicFisher))) +
        geom_col(show.legend=FALSE) +
        scale_fill_viridis_c(option="plasma", direction=-1) +
        coord_flip() +
        labs(x=NULL, y="-log10(Fisher p)", ontology=ontology,
             title=paste0("GO enrichment (", ontology, "): ", label)) +
        theme_bw(base_size=10)
      ggsave(file.path(DIR_FIGURES,"go",
                        paste0("go_barplot_",label,"_",ontology,".png")),
             p_bar, width=8, height=max(4,nrow(tbl_sig)*0.3+2), dpi=180)
    }
  }
  tbl
}

## Run for each ontology and candidate set
for (ont in c("BP","MF","CC")) {
  cat("  Ontology:", ont, "\n")
  if (length(genes_egwas) > 0)
    run_topgo(genes_egwas, all_genes, gene2go_list, ont, "LFMM_candidates")
  if (length(genes_rda) > 0)
    run_topgo(genes_rda,   all_genes, gene2go_list, ont, "RDA_candidates")
}

## ── [7/7] Summary ────────────────────────────────────────────────────────────
go_files <- list.files(file.path(DIR_RESULTS,"go"), pattern="*.csv", full.names=TRUE)
cat("\n[12] GO enrichment complete.\n")
cat("  Results:", length(go_files), "files in", file.path(DIR_RESULTS,"go"), "\n")
