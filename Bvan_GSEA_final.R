# Bvan GSEA take 3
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


# Import annotations
annotations <- read.delim("~/Desktop/Bvan/Bvan_etc/Bvan_2020_0761_1108.v1.transcript_summary.tsv")

# Import snpEff output
genes <- read.table("~/Desktop/Bvan/Bvan_vcfs/snpeff_summary.genes.txt",
                                         header = FALSE,
                                         sep = "",
                                         fill = TRUE,
                                         comment.char = "#")

genes <- as.data.frame(genes)

# Manually set column names
genes <- setNames(genes, c("GeneName",	"GeneId",	"TranscriptId",	"BioType", "variants_impact_HIGH",	"variants_impact_LOW",	
    "variants_impact_MODERATE",	"variants_impact_MODIFIER",	"variants_effect_3_prime_UTR_variant",	
    "variants_effect_5_prime_UTR_premature_start_codon_gain_variant",	"variants_effect_5_prime_UTR_variant",	
    "variants_effect_downstream_gene_variant",	"variants_effect_initiator_codon_variant", "variants_effect_intron_variant",
    "variants_effect_missense_variant",	"variants_effect_splice_acceptor_variant",	"variants_effect_splice_donor_variant",	
    "variants_effect_splice_region_variant",	"variants_effect_start_lost",	"variants_effect_stop_gained",	
    "variants_effect_stop_lost",	"variants_effect_stop_retained_variant",	"variants_effect_synonymous_variant",	
    "variants_effect_upstream_gene_variant"))


# 1. Add IMPACT_SUM = HIGH + MODERATE
genes$IMPACT_SUM <- as.numeric(genes$variants_impact_HIGH) + 
  as.numeric(genes$variants_impact_MODERATE)

# 2. Merge in CDS length from annotations by transcript ID
# Ensure both TranscriptId and TID are character for a clean join
genes$TranscriptId <- as.character(genes$TranscriptId)
annotations$TID <- as.character(annotations$TID)

# Merge: adds a new column CDS_LEN to 'genes' from 'annotations'
genes <- merge(genes, annotations[, c("TID", "CDS_LEN")],
               by.x = "TranscriptId", by.y = "TID",
               all.x = TRUE)

# 3. Add BURDEN_SCORE = IMPACT_SUM / CDS_LEN
genes$BURDEN_SCORE <- genes$IMPACT_SUM / genes$CDS_LEN

# 4. Add BURDEN_SCORE_JITTERED
set.seed(42)  # for reproducibility if desired
genes$BURDEN_SCORE_JITTERED <- genes$BURDEN_SCORE + runif(nrow(genes), -1e-6, 1e-6)

# Remove NAs
genes <- genes[!is.na(genes$BURDEN_SCORE), ]


# ------------------
#     BEGIN GSEA
#------------------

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
gene_rankings <- genes$BURDEN_SCORE_JITTERED
names(gene_rankings) <- genes$TranscriptId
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
# Nothing in there


# ------------------
#     KEGG GSEA
# ------------------


# Prepare Ranked List of Genes (log2FoldChange or t-statistic)

gene_data <- merge(genes, annotations, by.x = "TranscriptId", by.y = "TID", all.x = TRUE)

# Ensure KEGG terms are properly formatted
gene_data <- gene_data %>%
  mutate(KEGG_KO = gsub("ko:", "", KEGG_KO)) %>%   # Remove "ko:" prefix
  filter(!is.na(KEGG_KO) & KEGG_KO != "")

# Expand genes with multiple KO terms
expanded_data <- gene_data %>%
  separate_rows(KEGG_KO, sep = ",") %>%
  filter(KEGG_KO != "")

# Aggregate statistics per KO term
ko_stat <- expanded_data %>%
  group_by(KEGG_KO) %>%
  summarise(stat = mean(BURDEN_SCORE_JITTERED, na.rm = TRUE)) %>%
  ungroup()

# Create ranked gene list using KEGG KO terms
gene_list <- setNames(ko_stat$stat, ko_stat$KEGG_KO)

# Sort in descending order
gene_list <- sort(gene_list, decreasing = TRUE)

# Extract KEGG KO terms, ensuring they're properly formatted
kegg_kos <- gene_data$KEGG_KO 
kegg_kos <- gsub("ko:", "", kegg_kos)  # Remove "ko:" prefix

kegg_results <- gseKEGG(geneList = gene_list,
                        organism = "ko",
                        keyType = "kegg",
                        minGSSize    = 15,
                        pvalueCutoff = 0.05,
                        eps = 0,
                        verbose  = FALSE, 
                        scoreType = "pos")

View(kegg_results@result)

# Remove rows where ID matches any value in human_diseases
human_diseases <- c("ko05200", "ko05202", "ko05206", "ko05205", "ko05204", "ko05207", "ko05208", "ko05203", 
                    "ko05230", "ko05231", "ko05235", "ko05210", "ko05212", "ko05225", "ko05226", "ko05214", 
                    "ko05216", "ko05221", "ko05220", "ko05217", "ko05218", "ko05211", "ko05219", "ko05215", 
                    "ko05213", "ko05224", "ko05222", "ko05223", "ko05166", "ko05170", "ko05161", "ko05160", 
                    "ko05171", "ko05164", "ko05162", "ko05168", "ko05163", "ko05167", "ko05169", "ko05165", 
                    "ko05110", "ko05120", "ko05130", "ko05132", "ko05131", "ko05135", "ko05133", "ko05134", 
                    "ko05150", "ko05152", "ko05100", "ko05146", "ko05144", "ko05145", "ko05140", "ko05142", 
                    "ko05143", "ko05310", "ko05322", "ko05323", "ko05320", "ko05321", "ko05330", "ko05332", 
                    "ko05340", "ko05010", "ko05012", "ko05014", "ko05016", "ko05017", "ko05020", "ko05022", 
                    "ko05030", "ko05031", "ko05032", "ko05033", "ko05034", "ko05417", "ko05418", "ko05410", 
                    "ko05412", "ko05414", "ko05415", "ko05416", "ko04930", "ko04940", "ko04950", "ko04936", 
                    "ko04932", "ko04931", "ko04933", "ko04934", "ko01501", "ko01502", "ko01503", "ko01521", 
                    "ko01524", "ko01523", "ko01522")
kegg_results@result <- kegg_results@result %>%
  filter(!ID %in% human_diseases)

# Generate a dot plot
dotplot(kegg_results, showCategory = 10, title = "Enriched Pathways" , split=".sign") + facet_grid(.~.sign)

# View(kegg_results@result)

# Filter annotations for pathway ko00909 (Sesquiterpenoid and triterpenoid biosynthesis)
terpenoid_transcripts <- annotations |>
  dplyr::filter(grepl("ko00909", KEGG_PATHWAY)) |>
  dplyr::pull(GID) |>
  unique()

# View list of transcript IDs
head(terpenoid_transcripts)
length(terpenoid_transcripts)

# Export list of terpenoid genes

writeLines(terpenoid_transcripts, "terpenoid_transcripts.txt")


