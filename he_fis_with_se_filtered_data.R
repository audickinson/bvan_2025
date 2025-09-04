# he_fis_with_se_filtered_data

# He and Fis with standard errors

# Vector of population IDs
pop_ids <- c("CS", "DC", "DD", "EC", "EF", "ER", "GH", "IM", "MW", "OM", "OP")

# Initialize results data frame
results <- data.frame(Population = character(),
                      mean_he = numeric(), he_se = numeric(),
                      mean_fis = numeric(), fis_se = numeric(),
                      stringsAsFactors = FALSE)

for (pop_id in pop_ids) {
  cat("Processing population:", pop_id, "\n")
  
  # File names
  het_file <- paste0("Bvan_", pop_id, "_het.het")
  freq_file <- paste0("Bvan_", pop_id, "_freq.frq")
  
  # Read heterozygosity file and compute mean Fis
  het_data <- read.table(het_file, header = TRUE)
  mean_fis <- mean(het_data$F, na.rm = TRUE)
  fis_se <- sd(het_data$F, na.rm = TRUE) / sqrt(sum(!is.na(het_data$F)))
  
  # Read first line to count columns
  first_line <- readLines(freq_file, n = 1)
  n_cols <- length(strsplit(first_line, "\t")[[1]])
  
  # Column names
  col_names <- c("CHROM", "POS", "N_ALLELES", "N_CHR", "ALLELE1", "ALLELE2")
  
  # Read frequency file
  freq_data <- read.table(freq_file,
                          header = FALSE,
                          sep = "\t",
                          col.names = col_names,
                          stringsAsFactors = FALSE,
                          row.names = NULL,
                          fill = TRUE)
  
  # Remove header row mistakenly read as data
  freq_data <- freq_data[-1, ]
  
  # Extract numeric frequencies
  freq_data$ALLELE1_FREQ <- as.numeric(sub(".*:(.*)", "\\1", freq_data$ALLELE1))
  freq_data$ALLELE2_FREQ <- as.numeric(sub(".*:(.*)", "\\1", freq_data$ALLELE2))
  
  # Compute MAF and He
  freq_data$MAF <- pmin(freq_data$ALLELE1_FREQ, freq_data$ALLELE2_FREQ)
  freq_data$He <- 2 * freq_data$MAF * (1 - freq_data$MAF)
  
  mean_he <- mean(freq_data$He, na.rm = TRUE)
  he_se <- sd(freq_data$He, na.rm = TRUE) / sqrt(sum(!is.na(freq_data$He)))
  
  # Append to results
  results <- rbind(results, data.frame(
    Population = pop_id,
    mean_he = mean_he,
    he_se = he_se,
    mean_fis = mean_fis,
    fis_se = fis_se,
    stringsAsFactors = FALSE
  ))
}

# View the summary table
print(results)

# Write to CSV
write.csv(results, file = "filtered_Bvan_population_heterozygosity_summary_with_SE.csv", row.names = FALSE)
