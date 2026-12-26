# Lentil GEA Pipeline

**Manuscript:** "Managing the Genetic Diversity of *Lens culinaris* for Adaptation to Climate Change"  
**Authors:** Adhikari · Lorenzetti · Carlesi · Dell'Acqua · Kantar  
**Pipeline version:** December 2026 (revised for resubmission)

---

## Overview

This pipeline implements genome–environment association (GEA) analysis of a Mediterranean lentil germplasm collection (n = 101 accessions, 179,279 SNPs). Key analyses:

1. **Population structure** — PCA, DAPC, TESS3 spatial ancestry (Ethiopia excluded from spatially explicit analyses per reviewer recommendation)
2. **LD decay** — Exponential decay model, genome-wide half-decay ~1.7 Mb
3. **FST outlier analysis** — Weir & Cockerham FST + OutFLANK
4. **Partial RDA** — MEM-conditioned variance partitioning (pure-env = 8.79%, pure-space = 0.24%, confounded = 4.32%)
5. **eGWAS** — Three models per variable, best selected by genomic inflation factor λ
6. **Genomic prediction** — Greedy core collection + 10-fold CV
7. **Genetic offset** — LFMM2 + CMIP6 projections restricted to Mediterranean domain
8. **GO enrichment** — topGO using TAIR-proxy GO annotations

---

## Required Input Files

Place these in the **parent directory** of `lentil_pipeline/` (paths set in `00_config.R`):

| File | Description | Source |
|------|-------------|--------|
| `lentil_VCF.vcf` | SNP calls (n = 179,279 SNPs × 101 samples) | Lorenzetti et al. 2024, figshare |
| `Lat_long_lentil_12_5_25.csv` | Sample coordinates (LENS IDs, lat/lon) | Lorenzetti et al. 2024 supplementary |
| `Lentil_bioclim_data_extracted_V2.csv` | Pre-extracted WorldClim + ISRIC values per sample | Extracted in GIS |
| `Lentil_v2_0.gff3` | Gene models (Phytozome v13, ML-238) | Phytozome |
| `L.culinaris_tair-02032010.xls` | BLAST vs TAIR | Phytozome BLAST |
| `L.culinaris_sprot-02032010.xls` | BLAST vs Swiss-Prot | Phytozome BLAST |
| `L.culinaris_trembl-02032010.xls` | BLAST vs TrEMBL | Phytozome BLAST |

---

## Package Installation

```r
# Run once to install all dependencies
source("install_packages.R")
```

If CRAN is accessible, all packages install automatically. If not, the script falls back to GitHub source installation (requires GitHub access).

**Core packages required:**
```
vcfR, SNPRelate, gdsfmt, adegenet, tess3r, rrBLUP,
LEA, hierfstat, OutFLANK, adespatial, vegan, geodata,
ggplot2, dplyr, tidyr, terra, sf, patchwork, ggrepel,
gridExtra, reshape2, data.table, igraph, BiocManager,
readxl, topGO (Bioconductor)
```

---

## Run Order

```bash
# From inside lentil_pipeline/
Rscript 01_data_preparation.R
Rscript 02_population_structure.R
Rscript 03_ld_decay.R
Rscript 04_fst_outliers.R
Rscript 05_rda_partial_mem.R
Rscript 06_egwas.R
Rscript 07_egwas_results.R        # or knit 07_egwas_results.Rmd
Rscript 08_genomic_prediction.R
Rscript 09_visualization.R
Rscript 10_genetic_offset.R
Rscript 10b_fix_offset_zoom.R    # always run after 10 to fix map extent
Rscript 11_build_gene2go.R
Rscript 12_gene_ontology.R
```

---

## Script Descriptions

| Script | Description | Key outputs |
|--------|-------------|-------------|
| `00_config.R` | Shared configuration — all file paths and parameters | Sourced by all scripts |
| `01_data_preparation.R` | Load VCF, QC, LENS ID matching, collinearity filter | `lentil_geno_*.rds`, `lentil_meta_*.rds`, `lentil_bioclim.rds` |
| `02_population_structure.R` | PCA + DAPC + TESS3; full + Italy-only panels | `02_pca_*.png`, `02_dapc_*.png`, `02_tess3_barplot_K*.png`, `02_tess3_map_K*_SUPP.png` |
| `03_ld_decay.R` | LD decay per chromosome + genome-wide | `ld_decay_genome_wide_parameters.csv`, `03_ld_decay_genome_wide.png` |
| `04_fst_outliers.R` | Weir & Cockerham FST + OutFLANK | `fst_complete_results.csv`, `fst_chromosome_summary.csv`, `04_fst_manhattan.png` |
| `05_rda_partial_mem.R` | Partial RDA with MEM eigenvectors, variance partitioning | `rda_variance_partitioning.csv`, `05_rda_biplot.png`, `05_rda_variance_partition.png` |
| `06_egwas.R` | eGWAS: 3 models per env variable, best λ selection | `egwas_all_results.csv`, `egwas_results.RData`, `06_lambda_heatmap.png` |
| `07_egwas_results.R` | eGWAS results summary: FST overlap, permutation test | `egwas_summary_table.csv`, QQ-plots |
| `08_genomic_prediction.R` | Greedy core selection + 10-fold CV + GEBV | `core_ids.csv`, `GEBVs_*.csv`, `08_cv_accuracy.png` |
| `09_visualization.R` | Collection map, environmental network, GEBV heatmap | `09_collection_map.png`, `09_env_network.png`, `09_gebv_heatmap.png` |
| `10_genetic_offset.R` | LFMM2 genetic offset (Mediterranean domain, CMIP6) | `genetic_offset/*.tif`, `genetic_offset/mean_offset_*.png` |
| `10b_fix_offset_zoom.R` | Re-plot saved .tif rasters with correct Mediterranean zoom | Overwrites `genetic_offset/*.png` |
| `11_build_gene2go.R` | Build gene→GO mapping from BLAST XLS + TAIR GAF | `lentil_gene2go.tsv`, `gene2go_summary.csv` |
| `12_gene_ontology.R` | GO enrichment for eGWAS and RDA candidates (topGO) | `go/go_enrichment_*.csv`, `go/go_barplot_*.png` |

---

## Key Parameters (in `00_config.R`)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `MISS_FILTER` | 0.05 | Maximum SNP missing rate |
| `LD_THRESHOLD` | 0.2 | r² threshold for LD pruning |
| `MAF_FILTER` | 0.05 | Minimum allele frequency |
| `COLLINEAR_R` | 0.90 | Collinearity filter threshold |
| `CORE_SIZE` | 50 | Core collection size |
| `FDR_THRESHOLD` | 0.20 | eGWAS FDR threshold |
| `LFMM_K` | 7 | LFMM2 latent factors |
| `TESS3_K_MAX` | 7 | Maximum K for TESS3 |
| `MED_LAT/LON_MIN/MAX` | 30–45°N, −10–40°E | Mediterranean domain for genetic offset |
| `CMIP6_MODELS` | 6 models | ACCESS-ESM1-5, BCC-CSM2-MR, CanESM5, CNRM-CM6-1, IPSL-CM6A-LR, MIROC6 |

---

## Notes on Ethiopian Accessions

Ethiopian accessions (n = 8) are included in the VCF and in full-panel PCA and DAPC (Supplementary Figure S1), which confirm their strong genetic divergence along PC1. They are **excluded** from all spatially explicit analyses (TESS3, partial RDA, genomic prediction, eGWAS, genetic offset) because:

1. They lack precise georeferences (country-level only)
2. They constitute a genetically distinct outlier that would dominate spatial models
3. The study focus is Mediterranean adaptation (Reviewer comment 4)

---

## Reviewer Revisions Addressed

| Comment | Script | Change |
|---------|--------|--------|
| RC1: Population definition for FST | `04` | Explicit note that populations = Lorenzetti geographic groups |
| RC4: Ethiopia in spatially explicit analyses | `01`, `02` | Restricted to Italy+islands panel |
| RC5: Add DAPC | `02` | DAPC added for full + Italy panels |
| RC10: TESS3 interpolated maps | `02` | Barplots primary; maps supplementary |
| RC12: Spatial autocorrelation in RDA | `05` | Partial RDA with MEM; variance partitioning |
| RC16: Genetic offset extent | `10`, `10b` | Restricted to Mediterranean domain |

---

## Data Availability

- SNP data: https://doi.org/10.6084/m9.figshare.26197109.v1
- Pipeline code: https://github.com/kant0063/Lentil_GEA
