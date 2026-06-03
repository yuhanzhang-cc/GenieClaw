#!/usr/bin/env bash
# ============================================================
# download_hg38.sh — Download hg38 reference genome
# ============================================================
# Usage:
#   bash scripts/download_hg38.sh
#
# Downloads the hg38 primary assembly from UCSC.
# Places it at: data/genomes/hg38.fa
# Also creates a samtools index (.fai) for fast random access.
#
# Required tools: wget, gzip, samtools (for indexing)
# ============================================================
set -euo pipefail

GENOME_DIR="$(cd "$(dirname "$0")/.." && pwd)/data/genomes"
mkdir -p "$GENOME_DIR"

HG38_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz"
OUT_FA="$GENOME_DIR/hg38.fa"
OUT_GZ="$GENOME_DIR/hg38.fa.gz"

echo "============================================"
echo "  hg38 Reference Genome Download"
echo "============================================"
echo "  Destination: $OUT_FA"
echo ""

# Download if not already present
if [ -f "$OUT_FA" ]; then
    echo "[SKIP] $OUT_FA already exists."
    SIZE=$(du -h "$OUT_FA" | cut -f1)
    echo "       Size: $SIZE"
else
    if [ ! -f "$OUT_GZ" ]; then
        echo "[DOWNLOAD] Fetching hg38.fa.gz from UCSC (~980 MB)..."
        echo "           This may take several minutes depending on network speed."
        wget -q --show-progress -O "$OUT_GZ" "$HG38_URL" || {
            echo "ERROR: Download failed. Check network or try a mirror:"
            echo "  https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
            exit 1
        }
        echo "[OK] Download complete."
    fi

    echo "[EXTRACT] Decompressing..."
    gunzip -c "$OUT_GZ" > "$OUT_FA"
    rm "$OUT_GZ"
    echo "[OK] Decompressed."
fi

# Index with samtools (for fast random access in pipeline)
echo ""
echo "[INDEX] Creating samtools FASTA index..."
if command -v samtools &> /dev/null; then
    samtools faidx "$OUT_FA"
    echo "[OK] Index created: hg38.fa.fai"
else
    echo "[WARN] samtools not found in PATH. Install with: conda install -c bioconda samtools"
    echo "       The index is optional but recommended for faster pipeline runs."
fi

SIZE=$(du -h "$OUT_FA" | cut -f1)
echo ""
echo "============================================"
echo "  Done! hg38.fa is ready ($SIZE)"
echo "  Path: $OUT_FA"
echo "============================================"
