# CRAN Packages
cran_pkgs <- c("tidyverse", "writexl", "broom", "glue", "devtools", "BiocManager")
install.packages(cran_pkgs[!(cran_pkgs %in% installed.packages()[,"Package"])], repos = "https://cloud.r-project.org")

# Bioconductor Packages
BiocManager::install(c("edgeR", "cmapR", "SomaScan.db", "fgsea"), version = "3.20", update = FALSE, ask = FALSE)
devtools::install_version("msigdbr", version = "24.1.0", upgrade = "never")
