
library(data.table)
library(GenomicRanges)
library(dplyr)
library(tidyverse)
library(GO.db)
library(clusterProfiler)


# Skip metadata lines (starting with ##) and read from the header line
vcf_lines <- readLines("~/Desktop/Bvan_filtered_vcfs_ddrad/Bvan_CS_ddrad.vcf.gz")
header_line <- grep("^#CHROM", vcf_lines)
vcf <- fread("~/Desktop/Bvan_filtered_vcfs_ddrad/Bvan_CS_ddrad.vcf.gz", skip = header_line - 1)

head(vcf)
