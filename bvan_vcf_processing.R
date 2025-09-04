library(vcfR)

vcf_path <- "~/Desktop/Bvan_vcfs/Bvan_DD.vcf.gz"
vcf <- read.vcfR(vcf_path, verbose = TRUE)


# Load the sample names
samples <- readLines("~/Desktop/sample_names.txt")

# Extract the 2-letter population codes from the end of each sample name
pop_codes <- sub(".*_([A-Z]{2})$", "\\1", samples)

# Group sample names by population
sample_by_pop <- split(samples, pop_codes)

# See how many samples per population
sapply(sample_by_pop, length)