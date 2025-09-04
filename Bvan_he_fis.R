# Replace 'XY' with your population ID
pop_id <- "CS"
het_file <- paste0("Bvan_", pop_id, "_het.het")
freq_file <- paste0("Bvan_", pop_id, "_freq.frq")

# Read in the heterozygosity file
het_data <- read.table(het_file, header = TRUE)
summary_fis <- summary(het_data$F)

# Read the first line manually to see how many columns there are
first_line <- readLines(freq_file, n = 1)
n_cols <- length(strsplit(first_line, "\t")[[1]])

# Define custom column names
# The last two will be the two alleles and their frequencies, e.g., T:0.65, C:0.35
col_names <- c("CHROM", "POS", "N_ALLELES", "N_CHR", "ALLELE1", "ALLELE2")

# Read the data using fixed column names and disabling row name inference
freq_data <- read.table(freq_file,
                        header = FALSE,
                        sep = "\t",
                        col.names = col_names,
                        stringsAsFactors = FALSE,
                        row.names = NULL,
                        fill = TRUE)

# Drop the first row, which is the old header line
freq_data <- freq_data[-1, ]

# Extract numeric frequencies from the allele columns
freq_data$ALLELE1_FREQ <- as.numeric(sub(".*:(.*)", "\\1", freq_data$ALLELE1))
freq_data$ALLELE2_FREQ <- as.numeric(sub(".*:(.*)", "\\1", freq_data$ALLELE2))

# Compute the minor allele frequency (MAF) (smallest of ref_freq and alt_freq)
maf <- pmin(freq_data$ALLELE1_FREQ, freq_data$ALLELE2_FREQ)

# Compute expected heterozygosity for each SNP: He = 2 * p * q
freq_data$He <- 2 * maf * (1 - maf)

# Compute the mean expected heterozygosity
mean_he <- mean(freq_data$He, na.rm = TRUE)

cat("Population:", pop_id, "\n")
cat("Fis summary:\n")
print(summary_fis)
cat("\nMean expected heterozygosity (He):", mean_he, "\n")

