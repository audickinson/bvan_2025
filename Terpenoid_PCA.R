# terpenoid PCA

library(SNPRelate)

# convert VCF to GDS
snpgdsVCF2GDS("~/Desktop/Bvan/terpenoid_filtered/merged.vcf.gz", "merged.gds", method="biallelic.only")

genofile <- snpgdsOpen("~/Desktop/Bvan/terpenoid_filtered/merged.gds")

pca <- snpgdsPCA(genofile, autosome.only = FALSE)  # set to TRUE if only autosomes

pc.percent <- pca$varprop * 100
pca_df <- data.frame(
  sample = pca$sample.id,
  PC1 = pca$eigenvect[, 1],
  PC2 = pca$eigenvect[, 2]
)

library(ggplot2)
ggplot(pca_df, aes(PC1, PC2)) +
  geom_point(size = 3) +
  labs(
    x = paste0("PC1 (", round(pc.percent[1], 2), "%)"),
    y = paste0("PC2 (", round(pc.percent[2], 2), "%)")
  ) +
  theme_minimal()

# color PCA
# Extract population from sample names in PCA results
samples <- pca$sample.id
pop <- sub("^[^_]*_[^_]*_", "", samples)

pca_df <- data.frame(
  sample = samples,
  pop = pop,
  PC1 = pca$eigenvect[, 1],
  PC2 = pca$eigenvect[, 2]
)

pc.percent <- pca$varprop * 100

library(ggplot2)

ggplot(pca_df, aes(PC1, PC2, color = pop)) +
  geom_point(size = 3) +
  labs(
    x = paste0("PC1 (", round(pc.percent[1], 2), "%)"),
    y = paste0("PC2 (", round(pc.percent[2], 2), "%)"),
    color = "Population"
  ) +
  theme_minimal()




#### repeating for synonymous CDS sites only 


library(SeqArray)

# convert VCF to GDS
snpgdsVCF2GDS("~/Desktop/Bvan/Bvan_vcfs/terp_nonsyn.vcf.gz", "~/Desktop/Bvan/Bvan_vcfs/terp_nonsyn.gds", method="biallelic.only")

genofile <- snpgdsOpen("~/Desktop/Bvan/terpenoid_filtered/merged.gds")

pca <- snpgdsPCA(genofile, autosome.only = FALSE)  # set to TRUE if only autosomes

pc.percent <- pca$varprop * 100
pca_df <- data.frame(
  sample = pca$sample.id,
  PC1 = pca$eigenvect[, 1],
  PC2 = pca$eigenvect[, 2]
)

library(ggplot2)
ggplot(pca_df, aes(PC1, PC2)) +
  geom_point(size = 3) +
  labs(
    x = paste0("PC1 (", round(pc.percent[1], 2), "%)"),
    y = paste0("PC2 (", round(pc.percent[2], 2), "%)")
  ) +
  theme_minimal()

# color PCA
# Extract population from sample names in PCA results
samples <- pca$sample.id
pop <- sub("^[^_]*_[^_]*_", "", samples)

pca_df <- data.frame(
  sample = samples,
  pop = pop,
  PC1 = pca$eigenvect[, 1],
  PC2 = pca$eigenvect[, 2]
)

pc.percent <- pca$varprop * 100

library(ggplot2)

ggplot(pca_df, aes(PC1, PC2, color = pop)) +
  geom_point(size = 3) +
  labs(
    x = paste0("PC1 (", round(pc.percent[1], 2), "%)"),
    y = paste0("PC2 (", round(pc.percent[2], 2), "%)"),
    color = "Population"
  ) +
  theme_minimal()


