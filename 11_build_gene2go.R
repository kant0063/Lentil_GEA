## ============================================================
## 11_build_gene2go.R
## Builds gene→GO mapping from XLS BLAST annotations + TAIR GAF.
## Uses base R throughout to avoid Bioconductor masking of dplyr.
## Outputs: results/lentil_gene2go.tsv, results/gene2go_summary.csv
## ============================================================
source("00_config.R")
library(readxl)
library(BiocManager)
## Note: do NOT load dplyr here — Bioconductor masking will break select()
## All data manipulation uses base R

## ── [1/5] Read BLAST XLS files ──────────────────────────────────────────────
cat("[1/5] Reading BLAST annotation XLS files...\n")
read_blast_xls <- function(path, source_name) {
  if (!file.exists(path)) {
    cat("  Missing:", path, "\n"); return(NULL)
  }
  df <- tryCatch(
    as.data.frame(readxl::read_xls(path, col_names=FALSE)),
    error=function(e) {
      tryCatch(
        as.data.frame(readxl::read_xlsx(path, col_names=FALSE)),
        error=function(e2) { cat("  Could not read", path, ":", e2$message, "\n"); NULL }
      )
    }
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)
  ## Standard BLAST tabular: col1=query, col2=subject, col3=%id, ..., col12=bitscore, col13=evalue
  ## Use positional indexing (not rename which may fail on unnamed cols)
  if (ncol(df) >= 12) {
    out <- data.frame(
      query_id  = as.character(df[[1]]),
      subject   = as.character(df[[2]]),
      pct_id    = suppressWarnings(as.numeric(df[[3]])),
      evalue    = suppressWarnings(as.numeric(df[[min(ncol(df), 11)]])),
      source    = source_name,
      stringsAsFactors = FALSE
    )
  } else {
    out <- data.frame(
      query_id = as.character(df[[1]]),
      subject  = as.character(df[[2]]),
      pct_id   = NA_real_,
      evalue   = NA_real_,
      source   = source_name,
      stringsAsFactors = FALSE
    )
  }
  out <- out[!is.na(out$query_id) & out$query_id != "", , drop=FALSE]
  cat("  Loaded", source_name, ":", nrow(out), "hits\n")
  out
}

tair_hits   <- read_blast_xls(TAIR_XLS,   "TAIR")
sprot_hits  <- read_blast_xls(SPROT_XLS,  "SwissProt")
trembl_hits <- read_blast_xls(TREMBL_XLS, "TrEMBL")

all_hits <- do.call(rbind, Filter(Negate(is.null), list(tair_hits, sprot_hits, trembl_hits)))
if (is.null(all_hits) || nrow(all_hits) == 0) {
  stop("No BLAST hits loaded. Check XLS file paths in 00_config.R.")
}
cat("[1/5] Total BLAST hits:", nrow(all_hits), "\n")

## Keep best hit per query (by evalue then pct_id)
all_hits <- all_hits[!is.na(all_hits$query_id), , drop=FALSE]
all_hits <- all_hits[order(all_hits$query_id,
                           all_hits$evalue,
                           -all_hits$pct_id,
                           na.last=TRUE), , drop=FALSE]
best_hits <- all_hits[!duplicated(all_hits$query_id), , drop=FALSE]
cat("  Best hits per query:", nrow(best_hits), "\n")

## ── [2/5] Download TAIR GAF for GO terms ────────────────────────────────────
cat("[2/5] Loading TAIR GO annotation (GAF)...\n")
gaf_file <- file.path(DIR_RESULTS, "tair.gaf.gz")
if (!file.exists(gaf_file)) {
  cat("  Downloading TAIR GAF from TAIR FTP...\n")
  url <- "https://www.arabidopsis.org/download_files/GO_and_PO_Annotations/Gene_Ontology_Annotations/ATH_GO_GOSLIM.txt.gz"
  download.file(url, destfile=gaf_file, mode="wb")
}

## Parse GAF — tab-delimited, skip lines starting with !
gaf_con  <- gzfile(gaf_file, "r")
gaf_lines <- readLines(gaf_con); close(gaf_con)
gaf_lines <- gaf_lines[!startsWith(gaf_lines, "!")]
gaf_mat   <- do.call(rbind, strsplit(gaf_lines, "\t"))
gaf_df    <- as.data.frame(gaf_mat, stringsAsFactors=FALSE)

## Standard GAF columns: 1=DB, 2=DB_Object_ID, 3=DB_Object_Symbol, 5=GO_ID
if (ncol(gaf_df) >= 5) {
  tair_go <- data.frame(
    at_id = paste0("AT", toupper(gaf_df[[2]])),
    go_id = gaf_df[[5]],
    stringsAsFactors = FALSE
  )
  tair_go <- tair_go[grepl("^GO:", tair_go$go_id), , drop=FALSE]
  tair_go <- unique(tair_go)
  cat("  TAIR GO annotations:", nrow(tair_go), "gene-GO pairs\n")
} else {
  cat("  Could not parse TAIR GAF (", ncol(gaf_df), "columns)\n")
  tair_go <- NULL
}

## ── [3/5] Extract AT gene IDs from BLAST subjects ───────────────────────────
cat("[3/5] Mapping lentil queries to GO terms via TAIR...\n")
## TAIR subjects look like AT2G46280.2 — extract AT gene ID
tair_subset <- best_hits[best_hits$source == "TAIR", , drop=FALSE]
tair_subset$at_id <- toupper(regmatches(
  tair_subset$subject,
  regexpr("AT[0-9MCG]G[0-9]+", tair_subset$subject, ignore.case=TRUE)
))

## Join with GO annotations
if (!is.null(tair_go) && nrow(tair_subset) > 0) {
  query2go <- merge(tair_subset[, c("query_id","at_id"), drop=FALSE],
                    tair_go, by="at_id", all.x=FALSE)
  query2go <- unique(query2go[, c("query_id","go_id"), drop=FALSE])
  cat("  Lentil queries with GO terms:", length(unique(query2go$query_id)), "\n")
  cat("  Total query-GO pairs:", nrow(query2go), "\n")
} else {
  cat("  No TAIR GO mapping possible\n")
  query2go <- data.frame(query_id=character(), go_id=character())
}

## ── [4/5] Save gene2go mapping ──────────────────────────────────────────────
cat("[4/5] Saving gene2go mapping...\n")
write.table(query2go, file.path(DIR_RESULTS, "lentil_gene2go.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)

## Summary table
n_per_gene <- table(query2go$query_id)
summary_df <- data.frame(
  query_id = names(n_per_gene),
  n_go_terms = as.integer(n_per_gene),
  stringsAsFactors = FALSE
)
summary_df <- summary_df[order(-summary_df$n_go_terms), , drop=FALSE]
write.csv(summary_df, file.path(DIR_RESULTS, "gene2go_summary.csv"),
          row.names=FALSE)
cat("  gene2go saved:", nrow(query2go), "query-GO pairs,",
    length(unique(query2go$query_id)), "unique lentil queries\n")

## ── [5/5] Set GO_ANNOTATION_FILE for downstream use ─────────────────────────
cat("[5/5] Gene2GO file saved to:", file.path(DIR_RESULTS, "lentil_gene2go.tsv"), "\n")
cat("  Set GO_ANNOTATION_FILE in 00_config.R to this path, or\n")
cat("  script 12 will auto-detect it from results/lentil_gene2go.tsv\n")

cat("\n[11] gene2go build complete.\n")
