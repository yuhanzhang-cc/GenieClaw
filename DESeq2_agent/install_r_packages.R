# Set CRAN mirror
options(repos = c(CRAN = "https://cloud.r-project.org/"))

# Install BiocManager if not already installed
if (!require("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

# Install required Bioconductor packages
BiocManager::install(c(
    "clusterProfiler",
    "org.Hs.eg.db",
    "enrichplot",
    "pathview"
), ask = FALSE, update = FALSE)

cat("Installation complete!\n")
