sites <- read.delim("~/Desktop/Bvan_vcfs/Bvan_IM_sites.tsv", header=FALSE)
annotations <- read.delim("~/Desktop/Bvan_2020_0761_1108.v1.transcript_summary.tsv")

library(GenomicRanges)
library(data.table)
library(dplyr)
library(DESeq2)
library(readr)
library(data.table)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(clusterProfiler)
library(GO.db)
library(enrichplot)
library(pathview)
library(KEGGREST)
library(stringr)

# Convert `sites` to a GRanges object
sites_gr <- GRanges(seqnames = sites$V1,
                    ranges = IRanges(start = sites$V2, end = sites$V2))

# Convert `annotations` to a GRanges object
annotations_gr <- GRanges(seqnames = annotations$seqid,
                          ranges = IRanges(start = annotations$START, end = annotations$STOP),
                          TID = annotations$TID)  # Preserve the TID as metadata

# Find overlaps: which variants fall within which annotation
hits <- findOverlaps(sites_gr, annotations_gr)

# Extract the TID of the annotation each site overlaps
overlap_tids <- mcols(annotations_gr)$TID[subjectHits(hits)]

# Count overlaps per transcript
tid_counts <- data.table(TID = overlap_tids)[, .N, by = TID]

# Optionally: merge with the original annotations to include all transcripts, including those with 0 variants
final_counts <- merge(data.table(TID = annotations$TID), tid_counts, by = "TID", all.x = TRUE)
final_counts[is.na(N), N := 0]  # Replace NA with 0 for transcripts with no overlapping sites


# Convert both to data.tables if not already
setDT(annotations)
setDT(final_counts)
rownames(final_counts) <- final_counts$TID

# Merge CDS_LEN into final_counts
final_counts <- merge(final_counts, annotations[, .(TID, CDS_LEN)], by = "TID", all.x = TRUE)

# Calculate rate = N / CDS_LEN
final_counts[, rate := N / CDS_LEN]

# Filter for relevant columns where GOS are annotated
go_data <- annotations %>% 
  dplyr::select(TID, GOS) %>% 
  filter(GOS != "" & GOS != "-") # Exclude rows where GOS is empty or placeholder

# Split GO terms and create a gene-to-GO mapping
go_mapping <- go_data %>%
  separate_rows(GOS, sep=";") %>%  # Split GO terms into separate rows
  group_by(TID) %>%
  summarize(GO_terms = paste(unique(GOS), collapse=", ")) # Combine GO terms for each gene

# Split GO terms and assign names (gene IDs)
gene2go <- strsplit(annotations$GOS, split = ",")
names(gene2go) <- annotations$TID

# Remove genes with no GO terms (if any)
gene2go <- gene2go[sapply(gene2go, length) > 0]

# Extract GO IDs and their descriptions
go_ids <- keys(GO.db)
go_names <- select(GO.db, keys = go_ids, columns = "TERM", keytype = "GOID")

# Rename columns to match TERM2NAME format
term2name <- go_names[, c("GOID", "TERM")]
colnames(term2name) <- c("GO", "Description")

# Ordering by t-statistic
gene_rankings <- final_counts$rate # Use t-statistic
names(gene_rankings) <- final_counts$TID
gene_rankings <- sort(gene_rankings, decreasing = TRUE)

# Perform GSEA
gsea_results <- GSEA(geneList = gene_rankings, 
                     TERM2GENE = stack(gene2go), 
                     TERM2NAME = term2name,
                     pvalueCutoff = 0.10, 
                     nPermSimple = 100000, 
                     eps = 0, 
                     scoreType = "pos")

View(gsea_results@result)





# Removing redundant obsolete GO terms
gsea_results@result <- gsea_results@result[!grepl("^GO:\\d+$", gsea_results@result$Description), ]

# Extract "tags" percentage from the leading_edge column
gsea_results@result$tags_percent <- as.numeric(str_extract(gsea_results@result$leading_edge, "(?<=tags=)\\d+(?=%)"))

# Estimate "Count" based on setSize and tags percentage
gsea_results@result$Count <- round(gsea_results@result$setSize * (gsea_results@result$tags_percent / 100))

## Filter GSEA results for upregulated terms
gsea_up <- gsea_results
gsea_up@result <- gsea_results@result %>% filter(NES > 0) %>% arrange(desc(NES)) %>% head(20)

# Filter GSEA results for downregulated terms
gsea_down <- gsea_results
gsea_down@result <- gsea_results@result %>% filter(NES < 0) %>% arrange(NES) %>% head(20)

# Plot upregulated functions
dotplot(gsea_up, showCategory = 20) + ggtitle("Upregulated GO Terms")

# Plot downregulated functions
dotplot(gsea_down, showCategory = 20) + ggtitle("Downregulated GO Terms")

# View(gsea_results@result)


