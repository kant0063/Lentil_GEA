## install_packages.R — Run once to install all pipeline dependencies
## Works via GitHub source when CRAN is blocked.
## If CRAN is available: install.packages(c("vcfR","SNPRelate","rrBLUP",...))

repos <- tryCatch({
  options(repos=c(CRAN="https://cloud.r-project.org"))
  nrow(available.packages()) > 0
}, error=function(e) FALSE)

if (repos) {
  ## CRAN is available — straightforward install
  cran_pkgs <- c(
    "vcfR","rrBLUP","hierfstat","OutFLANK","adespatial","geodata","tess3r",
    "ggplot2","dplyr","tidyr","terra","vegan","adegenet","sf","scales",
    "patchwork","ggrepel","gridExtra","reshape2","data.table","spdep","maps"
  )
  install.packages(cran_pkgs, Ncpus=4, dependencies=TRUE)

  if (!requireNamespace("BiocManager", quietly=TRUE))
    install.packages("BiocManager")
  BiocManager::install(c("SNPRelate","gdsfmt","LEA"), ask=FALSE, update=FALSE)

} else {
  ## CRAN blocked — install from GitHub source
  message("CRAN blocked; installing from GitHub source...")
  if (!requireNamespace("remotes", quietly=TRUE))
    install.packages("remotes", repos=NULL, type="source")
  library(remotes)

  github_pkgs <- c(
    "cran/vcfR","cran/rrBLUP","cran/hierfstat","whitlock/OutFLANK",
    "bcm-uga/TESS3_encho_sen","adeverse/adespatial","rspatial/geodata",
    "zhengxwen/SNPRelate","zhengxwen/gdsfmt","bcm-uga/LEA"
  )
  for (pkg in github_pkgs) {
    nm <- basename(pkg)
    if (!nm %in% rownames(installed.packages())) {
      message("Installing ", nm, " ...")
      tryCatch(install_github(pkg, upgrade="never"),
               error=function(e) message(nm, " failed: ", e$message))
    }
  }
}

## Verify
needed <- c("vcfR","SNPRelate","LEA","tess3r","rrBLUP","hierfstat","adespatial")
ok  <- needed[needed %in% rownames(installed.packages())]
bad <- needed[!needed %in% rownames(installed.packages())]
cat("Installed:", paste(ok, collapse=", "), "\n")
if (length(bad)) cat("MISSING:", paste(bad, collapse=", "), "\n")
