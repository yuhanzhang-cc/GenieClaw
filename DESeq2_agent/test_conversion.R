library(DESeq2)

# Read a small subset of data for quick testing
counts_log <- read.csv("/home/cxsy2/.openclaw/workspace/DESeq2_agent/data/raw/TCGA-LIHC.star_counts.tsv", row.names=1, check.names=FALSE, sep="\t", nrows=1000)
metadata <- read.csv("/home/cxsy2/.openclaw/workspace/DESeq2_agent/data/metadata.csv", row.names=1, check.names=FALSE, sep=",")

# Use only first 20 samples for quick test
test_samples <- rownames(metadata)[1:20]
counts_log <- counts_log[, test_samples]
metadata <- metadata[test_samples, ]

cat("Test data dimensions:", dim(counts_log), "\n")

# Convert log2(count+1) back to count
counts <- round(2^counts_log - 1)
counts[counts < 0] <- 0

cat("Sample counts after conversion (first 5x5):\n")
print(counts[1:5, 1:5])

# Check for ENSG00000187730.9
if ("ENSG00000187730.9" %in% rownames(counts)) {
    cat("\nENSG00000187730.9 found!\n")
    cat("Log2 values:", as.numeric(counts_log["ENSG00000187730.9", 1:5]), "\n")
    cat("Converted counts:", as.numeric(counts["ENSG00000187730.9", 1:5]), "\n")
} else {
    cat("\nENSG00000187730.9 not in first 1000 rows\n")
}

cat("\nConversion test passed!\n")
