pop_codes <- c("CS", "DC", "DD", "EC", "EF", "ER", "GH", "IM", "MW", "OM", "OP")
out_dir <- "genome_outputs"

# Prepare storage
results <- data.frame(
  Population = character(),
  Mean_Pairwise_r = numeric(),
  SE_Pairwise_r = numeric(),
  stringsAsFactors = FALSE
)

# Loop through populations
for (pop in pop_codes) {
  file <- file.path(out_dir, paste0("Bvan_", pop, ".genome"))
  if (file.exists(file)) {
    dat <- read.table(file, header = TRUE)
    
    # Exclude self comparisons
    pairwise_r <- dat$PI_HAT[dat$IID1 != dat$IID2]
    
    # Compute mean and standard error
    avg_r <- mean(pairwise_r, na.rm = TRUE)
    se_r <- sd(pairwise_r, na.rm = TRUE) / sqrt(sum(!is.na(pairwise_r)))
    
    # Store results
    results <- rbind(results, data.frame(
      Population = pop,
      Mean_Pairwise_r = round(avg_r, 6),
      SE_Pairwise_r = round(se_r, 6)
    ))
  } else {
    warning(paste("Missing file for", pop))
  }
}

# Write to CSV
write.csv(results, "mean_relatedness_by_population.csv", row.names = FALSE)