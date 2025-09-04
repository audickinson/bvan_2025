mkdir -p ~/Desktop/Bvan_filtered_vcfs_ddrad

for vcf in ~/Desktop/Bvan_vcfs/*.vcf.gz; do
    base=$(basename "$vcf" .vcf.gz)
    bcftools view -R ~/Desktop/valid_ddrad_fragments.bed \
        "$vcf" -Oz \
        -o ~/Desktop/Bvan_filtered_vcfs_ddrad/${base}_ddrad.vcf.gz
done