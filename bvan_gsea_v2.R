# Grange exons

library(rtracklayer)
library(GenomicRanges)
library(data.table)

# Import the GFF3 file
gff_path <- "~/Desktop/Bvan_2020_0761_1108.v1.gff3.gz"  # adjust path as needed
gff <- import(gff_path)

# Filter for CDS entries
cds_gr <- gff[gff$type == "CDS"]

# Check a few entries
cds_gr[1:5]


# Create GRanges object with SNP sites
sites <- read.delim("~/Desktop/Bvan_vcfs/Bvan_IM_sites.tsv", header=FALSE)
sites_gr <- GRanges(seqnames = sites$V1,
                    ranges = IRanges(start = sites$V2, end = sites$V2))


# Count overlaps: which SNPs fall into which CDS
hits <- findOverlaps(sites_gr, cds_gr)

# Optional: get transcript IDs or Parent gene IDs
cds_ids <- as.character(cds_gr$Parent[subjectHits(hits)])
cds_counts <- data.table(TID = cds_ids)[, .N, by = .(TID)]


# Sum CDS lengths per TID
cds_lengths <- data.table(
  TID = as.character(cds_gr$Parent),
  width = width(cds_gr)
)[, .(CDS_LEN = sum(width)), by = TID]

# Merge counts and lengths
final_counts <- merge(cds_lengths, cds_counts, by = "TID", all.x = TRUE)
final_counts[is.na(N), N := 0]  # Fill missing counts with 0

# Compute rate
final_counts[, rate := N / CDS_LEN]

# Turn into data frame and add row names 
final_counts <- as.data.frame(final_counts)
rownames(final_counts) <- final_counts$TID

# Import annotations
annotations <- read.delim("~/Desktop/Bvan_2020_0761_1108.v1.transcript_summary.tsv")


# Multiply rate by 100 to view percentage nucleotide variability
final_counts$rate <- final_counts$rate * 100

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

# Ordering by rate
gene_rankings <- final_counts$rate 
names(gene_rankings) <- final_counts$TID
gene_rankings <- sort(gene_rankings, decreasing = TRUE)

# Perform GSEA
gsea_results <- GSEA(geneList = gene_rankings, 
                     TERM2GENE = stack(gene2go), 
                     TERM2NAME = term2name,
                     pvalueCutoff = 0.99, 
                     nPermSimple = 100000, 
                     eps = 0, 
                     scoreType = "pos")

View(gsea_results@result)

# lots of ties still :(
# and results don't make any sense


final_counts <- merge(
  final_counts,
  annotations[, c("TID", "PREFERRED_NAME", "EGGNOG_FREE_TEXT_DESC")],
  by = "TID",
  all.x = TRUE
)



ggplot(final_counts, aes(x=rate)) + geom_histogram() +
  theme_classic()

