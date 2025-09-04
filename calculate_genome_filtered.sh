#!/bin/bash

# Set directories
VCF_DIR="$HOME/Desktop/Bvan_filtered_vcfs_ddrad"
OUT_DIR="$VCF_DIR/genome_outputs"
mkdir -p "$OUT_DIR"

# List of population codes
POPULATIONS=("CS" "DC" "DD" "EC" "EF" "ER" "GH" "IM" "MW" "OM" "OP")

# Loop through each VCF and run PLINK
for POP in "${POPULATIONS[@]}"; do
  VCF_FILE="$VCF_DIR/Bvan_${POP}_ddrad.vcf.gz"
  OUT_PREFIX="$OUT_DIR/Bvan_${POP}"

  if [[ -f "$VCF_FILE" ]]; then
    echo "Processing $VCF_FILE..."
    # Step 1: Convert VCF to binary PLINK format
    plink --vcf "$VCF_FILE" --make-bed --double-id --out "$OUT_PREFIX"

    # Step 2: Calculate genome-wide pairwise relatedness
    if [[ -f "${OUT_PREFIX}.bed" ]]; then
      plink --bfile "$OUT_PREFIX" --genome --out "$OUT_PREFIX"
    else
      echo "❌ Failed to create .bed file for $POP"
    fi
  else
    echo "❌ VCF for $POP not found: $VCF_FILE"
  fi
done