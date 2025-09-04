#!/bin/bash

# Directory containing VCFs and sample lists
cd ~/Desktop/pruned_vcfs

# List of your 2-letter population IDs
populations="CS DC DD EC EF ER GH IM MW OM OP"

for pop in $populations
do
    echo "Processing $pop..."

    # Run VCFtools to calculate Fis (heterozygosity)
    vcftools --gzvcf Bvan_${pop}_pruned.vcf.gz --het --out Bvan_${pop}_het

    # Run VCFtools to calculate allele frequencies (for He)
    vcftools --gzvcf Bvan_${pop}_pruned.vcf.gz --freq --out Bvan_${pop}_freq

    echo "Finished $pop"
done

echo "All populations processed."