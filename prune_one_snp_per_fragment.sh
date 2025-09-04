#!/bin/bash

# Define variables
VCF_DIR=~/Desktop/Bvan_filtered_vcfs_ddrad
BED_FILE=~/Desktop/valid_ddrad_fragments.bed
OUT_DIR=~/Desktop/pruned_vcfs
mkdir -p "$OUT_DIR"

# Ensure bedtools is available
if ! command -v bedtools &> /dev/null; then
  echo "❌ Error: bedtools not found. Please install it first (e.g., with Homebrew: brew install bedtools)"
  exit 1
fi

# List of population codes
populations="CS DC DD EC EF ER GH IM MW OM OP"

for pop in $populations; do
    echo "Processing population $pop..."

    VCF_FILE="${VCF_DIR}/Bvan_${pop}_ddrad.vcf.gz"
    SNP_BED="${OUT_DIR}/Bvan_${pop}_random_snps.bed"
    PRUNED_VCF="${OUT_DIR}/Bvan_${pop}_pruned.vcf.gz"

    # Step 1: Extract all SNPs as BED (0-based)
    bcftools view -H "$VCF_FILE" | awk '{print $1"\t"$2-1"\t"$2}' > "${OUT_DIR}/all_snps_${pop}.bed"

    # Step 2: Intersect with valid fragments
    bedtools intersect -a "$BED_FILE" -b "${OUT_DIR}/all_snps_${pop}.bed" -wa -wb > "${OUT_DIR}/temp_${pop}.bed"

    # Step 3: Randomly select one SNP per fragment (POS columns: 4, 5, 6 = chr, start, end)
    awk 'BEGIN {srand()}
    {
        key = $1"\t"$2"\t"$3
        line[key] = (key in line ? line[key] RS : "") $4"\t"$5"\t"$6
    }
    END {
        for (k in line) {
            split(line[k], entries, "\n")
            pick = int(rand() * length(entries)) + 1
            print entries[pick]
        }
    }' "${OUT_DIR}/temp_${pop}.bed" > "$SNP_BED"

    # Step 4: Extract pruned SNPs
    bcftools view -R "$SNP_BED" "$VCF_FILE" -Oz -o "$PRUNED_VCF"
    tabix -p vcf "$PRUNED_VCF"

    # Cleanup
    rm "${OUT_DIR}/all_snps_${pop}.bed"
    rm "${OUT_DIR}/temp_${pop}.bed"

    echo "✅ Finished processing $pop"
done

echo "🎉 All populations processed."