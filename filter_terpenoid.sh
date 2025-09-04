# Paths (adjust if your username/path differs)
VCF=~/Desktop/Bvan/Bvan_vcfs/annotated.vcf.gz
GENES=~/Desktop/Bvan/terpenoid_transcripts.txt
OUTDIR=~/Desktop/Bvan/Bvan_vcfs

# Ensure bgzip + index exist (safe to re-run)
tabix -p vcf "$VCF" 2>/dev/null || true

# Create a sites list (CHROM \t POS) matching effect + gene/transcript list
bcftools query -f '%CHROM\t%POS\t%INFO/ANN\n' "$VCF" \
| awk -v OFS="\t" -v GENES="$GENES" '
BEGIN{
  # load gene/transcript IDs (one per line)
  while ((getline line < GENES) > 0) {
    g[line]=1
  }
}
{
  ann = $3
  n = split(ann, entries, ",")
  keep=0
  for (i=1;i<=n;i++) {
    # Split ANN entry into SnpEff fields:
    # 1:Allele | 2:Effect | 3:Impact | 4:Gene_Name | 5:Gene_ID | 6:Feature_Type | 7:Feature_ID | ...
    split(entries[i], f, "|")
    eff = f[2]
    gene = f[4]
    feat = f[7]
    if (eff ~ /(missense_variant|stop_gained|stop_lost|start_lost)/ && ( (gene in g) || (feat in g) )) {
      keep=1; break
    }
  }
  if (keep) print $1,$2
}' \
| sort -u > "$OUTDIR/terp_nonsyn.sites"

# Quick sanity check
wc -l "$OUTDIR/terp_nonsyn.sites"
head "$OUTDIR/terp_nonsyn.sites"