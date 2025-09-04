#!/bin/bash

# Set paths
FULL_DIR="$HOME/Desktop/Bvan/Bvan_vcfs"
FILTERED_DIR="$HOME/Desktop/Bvan/terpenoid_filtered"
TEMP_DIR="$HOME/Desktop/Bvan/tmp_pi"
OUT_CSV="$HOME/Desktop/Bvan/pi_summary.csv"

mkdir -p "$TEMP_DIR"

# List of population codes
POPULATIONS=("CS" "DC" "DD" "EC" "EF" "ER" "GH" "IM" "MW" "OM" "OP")

# Start CSV with header
echo "Population,full,terpenoid_filtered" > "$OUT_CSV"

# Loop through populations
for POP in "${POPULATIONS[@]}"; do
    echo "Processing population: $POP"

    # Paths
    FULL_VCF="${FULL_DIR}/Bvan_${POP}.vcf.gz"
    FILTERED_VCF="${FILTERED_DIR}/Bvan_${POP}.vcf.gz"

    # Output files
    FULL_OUT="${TEMP_DIR}/${POP}_full"
    FILTERED_OUT="${TEMP_DIR}/${POP}_filtered"

    # Calculate pi for full VCF
    vcftools --gzvcf "$FULL_VCF" --site-pi --out "$FULL_OUT" &> /dev/null
    FULL_MEAN_PI=$(awk '{sum+=$3} END {if (NR>0) print sum/NR; else print "NA"}' "${FULL_OUT}.sites.pi")

    # Calculate pi for filtered VCF
    vcftools --gzvcf "$FILTERED_VCF" --site-pi --out "$FILTERED_OUT" &> /dev/null
    FILTERED_MEAN_PI=$(awk '{sum+=$3} END {if (NR>0) print sum/NR; else print "NA"}' "${FILTERED_OUT}.sites.pi")

    # Append to CSV
    echo "${POP},${FULL_MEAN_PI},${FILTERED_MEAN_PI}" >> "$OUT_CSV"
done

echo "Nucleotide diversity summary written to:"
echo "$OUT_CSV"

rm -r "$TEMP_DIR"