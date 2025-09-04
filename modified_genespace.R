run_genespace_modified <- function(gsParam, overwrite = FALSE,
                                   overwriteBed = overwrite,
                                   overwriteSynHits = overwrite, overwriteInBlkOF = TRUE,
                                   makePairwiseFiles = FALSE,
                                   # New parameters for your existing OrthoFinder results
                                   existing_orthofinder_dir = "/Users/sdbg/Desktop/Bvan/Bvan_orthofinder/Results_July11",
                                   force_use_existing = TRUE) {
  
  # Store the original orthofinder path
  gsParam$paths$rawOrthofinder <- gsParam$paths$orthofinder
  
  cat("\n############################",
      strwrap("1. Using existing orthofinder results (MODIFIED VERSION)",
              indent = 0, exdent = 8), sep = "\n")
  
  if (force_use_existing) {
    cat("\tForcing use of existing orthofinder results...\n")
    
    # Set up the paths to your existing OrthoFinder results
    gsParam$paths$rawOrthofinder <- existing_orthofinder_dir
    gsParam$paths$orthofinder <- existing_orthofinder_dir
    
    # Copy your existing results to the GENESPACE results directory
    cat("\tCopying existing OrthoFinder results to GENESPACE results directory...\n")
    
    # Create results directory if it doesn't exist
    if (!dir.exists(gsParam$paths$results)) {
      dir.create(gsParam$paths$results, recursive = TRUE)
    }
    
    # Copy the essential files
    orthogroups_file <- file.path(existing_orthofinder_dir, "Orthogroups", "Orthogroups.tsv")
    unassigned_file <- file.path(existing_orthofinder_dir, "Orthogroups", "Orthogroups_UnassignedGenes.tsv")
    species_tree_file <- file.path(existing_orthofinder_dir, "Species_Tree", "SpeciesTree_rooted.txt")
    
    # Copy files to results directory
    if (file.exists(orthogroups_file)) {
      file.copy(orthogroups_file, file.path(gsParam$paths$results, "Orthogroups.tsv"), overwrite = TRUE)
      cat("\t\tCopied Orthogroups.tsv\n")
    } else {
      stop("Could not find Orthogroups.tsv in the specified directory")
    }
    
    if (file.exists(unassigned_file)) {
      file.copy(unassigned_file, file.path(gsParam$paths$results, "Orthogroups_UnassignedGenes.tsv"), overwrite = TRUE)
      cat("\t\tCopied Orthogroups_UnassignedGenes.tsv\n")
    }
    
    if (file.exists(species_tree_file)) {
      file.copy(species_tree_file, file.path(gsParam$paths$results, "SpeciesTree_rooted.txt"), overwrite = TRUE)
      cat("\t\tCopied SpeciesTree_rooted.txt\n")
    }
    
    # Generate SpeciesIDs.txt from the Orthogroups.tsv file
    cat("\tGenerating SpeciesIDs.txt from existing orthogroups...\n")
    
    # Read the orthogroups file to extract species names
    og_data <- read.delim(orthogroups_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
    species_names <- colnames(og_data)[-1] # Remove the first column (Orthogroup)
    
    # Create SpeciesIDs mapping (simple 0-based indexing)
    species_ids <- data.frame(
      species = species_names,
      id = 0:(length(species_names) - 1)
    )
    
    # Write SpeciesIDs.txt
    species_ids_file <- file.path(gsParam$paths$results, "SpeciesIDs.txt")
    write.table(species_ids, species_ids_file, sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = FALSE)
    cat("\t\tGenerated SpeciesIDs.txt\n")
    
    # Generate SequenceIDs.txt - this is the missing file!
    cat("\tGenerating SequenceIDs.txt from existing orthogroups...\n")
    
    # Create SequenceIDs.txt by extracting all gene IDs from the orthogroups file
    # Format should be: geneID:speciesID (colon-separated)
    sequence_entries <- c()
    
    for (i in 2:ncol(og_data)) {
      species_name <- colnames(og_data)[i]
      species_id <- i - 2  # 0-based indexing
      
      # Extract all gene IDs for this species (removing empty entries)
      genes <- unlist(strsplit(og_data[, i], ", "))
      genes <- genes[genes != "" & !is.na(genes)]
      
      # Create colon-separated entries
      if (length(genes) > 0) {
        species_entries <- paste(genes, species_id, sep = ":")
        sequence_entries <- c(sequence_entries, species_entries)
      }
    }
    
    # Remove any empty or NA entries
    sequence_entries <- sequence_entries[!is.na(sequence_entries) & sequence_entries != ""]
    
    # Write SequenceIDs.txt as single column with colon-separated values
    sequence_ids_file <- file.path(gsParam$paths$results, "SequenceIDs.txt")
    writeLines(sequence_entries, sequence_ids_file)
    cat("\t\tGenerated SequenceIDs.txt\n")
    
    # Force the system to recognize we have results
    noResults <- FALSE
    
  } else {
    # Original complex logic (keeping for reference, but we'll skip this)
    gsParam <- set_syntenyParams(gsParam)
    if ("synteny" %in% names(gsParam)) {
      noResults <- is.na(gsParam$synteny$SpeciesIDs)
    } else {
      noResults <- TRUE
    }
    
    if (noResults) {
      if (dir.exists(gsParam$paths$rawOrthofinder)) {
        chkOf <- find_ofFiles(gsParam$paths$rawOrthofinder)
        noOrthofinder <- is.na(chkOf[[1]])
      } else {
        noOrthofinder <- TRUE
      }
    } else {
      noOrthofinder <- FALSE
    }
    
    if (!noOrthofinder && noResults) {
      with(gsParam, copy_of2results(orthofinderDir = paths$rawOrthofinder,
                                    resultsDir = paths$results))
      if (dir.exists(gsParam$paths$rawOrthofinder)) {
        chkOf <- find_ofFiles(gsParam$paths$rawOrthofinder)
        noOrthofinder <- is.na(chkOf[[1]])
        noResults <- noOrthofinder
      } else {
        noOrthofinder <- TRUE
      }
    }
    
    print(noResults)
    
    if (!noResults) {
      spids <- names(read_orthofinderSpeciesIDs(file.path(gsParam$paths$results, "SpeciesIDs.txt")))
      gid <- unique(c(gsParam$genomeIDs, gsParam$outgroup))
      gid <- gid[!is.na(gid)]
      ps <- all(gid %in% spids) && all(spids %in% gid)
      if (ps) {
        cat("\t... found existing run, not re-running orthofinder\n")
      } else {
        stop("genomes in the existing orthofinder run do not exactly match specified genomeIDs\n")
      }
    }
    
    if (noResults)
      tmp <- run_orthofinder(gsParam = gsParam, verbose = TRUE)
  }
  
  # Continue with the rest of the original function...
  gsParam <- set_syntenyParams(gsParam)
  gsParam <<- gsParam
  
  # Re-order genomes by species tree if available
  tmp <- gsParam$synteny$speciesTree
  if (requireNamespace("ape", quietly = T)) {
    if (!is.na(tmp) && !is.null(tmp)) {
      if (file.exists(tmp) && length(gsParam$genomeIDs) > 2) {
        treLabs <- get_orderedTips(treFile = gsParam$synteny$speciesTree,
                                   ladderize = TRUE, genomeIDs = gsParam$genomeIDs)
        cat(strwrap(sprintf("re-ordering genomeIDs by the species tree: %s",
                            paste(treLabs, collapse = ", ")), indent = 8, exdent = 16), sep = "\n")
        gsParam$genomeIDs <- treLabs
      }
    }
  }
  
  # Check for HOGs
  useHOGs <- gsParam$params$useHOGs
  if (useHOGs) {
    # Check if hogs path exists and is not NULL/NA
    if (is.null(gsParam$synteny$hogs) || length(gsParam$synteny$hogs) == 0 || is.na(gsParam$synteny$hogs)) {
      useHOGs <- FALSE
    } else {
      if (!file.exists(gsParam$synteny$hogs)) {
        useHOGs <- FALSE
      }
    }
  }
  gsParam$params$useHOGs <- useHOGs
  useHOGs <- NULL
  
  # Continue with bed file processing...
  hasBed <- FALSE
  bedf <- gsParam$synteny$combBed
  
  # Safety check for bed file path
  if (is.null(bedf) || length(bedf) == 0 || is.na(bedf)) {
    cat("\tWarning: combBed path not set properly, will regenerate bed files\n")
    hasBed <- FALSE
  } else {
    if (file.exists(bedf))
      hasBed <- is.data.table(read_combBed(bedf))
  }
  
  if (overwriteBed)
    hasBed <- FALSE
  
  if (!hasBed) {
    cat("\n############################",
        strwrap("2. Combining and annotating bed files w/ OGs and tandem array info ... ",
                indent = 0, exdent = 8), sep = "\n")
    bed <- annotate_bed(gsParam = gsParam)
  } else {
    cat("\n############################",
        strwrap("2. Annotated/concatenated bed file exists",
                indent = 0, exdent = 8), sep = "\n")
  }
  
  # Continue with blast hits processing...
  hasHits <- FALSE
  if (all(file.exists(gsParam$synteny$blast$synHits)))
    if (!overwriteSynHits)
      hasHits <- TRUE
  
  if (!hasHits) {
    cat("\n############################",
        strwrap("3. Combining and annotating the blast files with orthogroup info ...",
                indent = 0, exdent = 8), sep = "\n")
    gsParam <- annotate_blast(gsParam = gsParam)
  } else {
    cat("\n############################",
        strwrap("3. Annotated/blast files exists",
                indent = 0, exdent = 8), sep = "\n")
  }
  
  # Generate dotplots for raw hits
  dpFiles <- with(gsParam$synteny$blast,
                  file.path(file.path(gsParam$paths$wd, "dotplots",
                                      sprintf("%s_vs_%s.rawHits.pdf", query, target))))
  if (!all(file.exists(dpFiles)) || overwrite) {
    cat("\t##############\n\tGenerating dotplots for all hits ... ")
    nu <- plot_hits(gsParam = gsParam, type = "raw")
    cat("Done!\n")
  }
  
  # Continue with synteny analysis...
  bed <- read_combBed(bedf)
  hasSynFiles <- all(file.exists(gsParam$synteny$blast$synHits))
  hasOg <- all(!is.na(bed$og))
  
  if (!hasOg || !hasSynFiles || overwrite) {
    cat("\n############################",
        strwrap("4. Flagging synteny for each pair of genomes ...",
                indent = 0, exdent = 8), sep = "\n")
    gsParam <- synteny(gsParam = gsParam)
  }
  
  # Build synteny-constrained orthogroups
  cat("\n############################",
      strwrap("5. Building synteny-constrained orthogroups ... ",
              indent = 0, exdent = 8), sep = "\n")
  
  if (gsParam$params$orthofinderInBlk & overwriteInBlkOF) {
    cat("\t##############\n\tRunning Orthofinder within syntenic regions\n")
    tmp <- run_orthofinderInBlk(gsParam = gsParam, overwrite = overwriteSynHits)
    cat("\t##############\n\tPulling syntenic orthogroups\n")
  }
  
  gsParam <- syntenic_orthogroups(gsParam, updateArrays = gsParam$params$orthofinderInBlk)
  cat("\tDone!\n")
  gsParam <<- gsParam
  
  # Continue with the rest of the original function...
  cat("\n############################",
      strwrap("6. Integrating syntenic positions across genomes ... ",
              indent = 0, exdent = 8), sep = "\n")
  
  dpFiles <- with(gsParam$synteny$blast,
                  file.path(file.path(gsParam$paths$wd, "dotplots",
                                      sprintf("%s_vs_%s.synHits.pdf", query, target))))
  if (!all(file.exists(dpFiles)) || overwrite) {
    cat("\t##############\n\tGenerating syntenic dotplots ... ")
    nu <- plot_hits(gsParam = gsParam, type = "syntenic")
    cat("Done!\n")
  }
  
  cat("\t##############\n\tInterpolating syntenic positions of genes ... \n")
  nsynPos <- interp_synPos(gsParam)
  cat("\tDone!\n")
  gsParam <<- gsParam
  
  # Final steps...
  cat("\n############################",
      strwrap("7. Final block coordinate calculation and riparian plotting ... ",
              indent = 0, exdent = 8), sep = "\n")
  
  cat("\t##############\n\tCalculating syntenic blocks by reference chromosomes ... \n")
  reg <- nophase_blks(gsParam = gsParam, useRegions = T)
  cat(sprintf("\t\tn regions (aggregated by %s gene radius): %s\n",
              gsParam$params$blkRadius, nrow(reg)))
  fwrite(reg, file = file.path(gsParam$paths$results, "syntenicRegion_coordinates.csv"))
  
  blk <- nophase_blks(gsParam = gsParam, useRegions = F)
  cat(sprintf("\t\tn blocks (collinear sets of > %s genes): %s\n",
              gsParam$params$blkSize, nrow(blk)))
  fwrite(blk, file = file.path(gsParam$paths$results, "syntenicBlock_coordinates.csv"))
  
  # Handle haploid genomes and riparian plots
  hapGenomes <- names(gsParam$ploidy)[gsParam$ploidy == 1]
  bed <- read_combBed(file.path(gsParam$paths$results, "combBed.txt"))
  minChrSize <- gsParam$params$blkSize * 2
  
  isOK <- og <- chr <- genome <- NULL
  bed[, `:=`(isOK, uniqueN(og) >= minChrSize), by = c("genome", "chr")]
  ok4pg <- bed[, list(propOK = (sum(isOK)/.N) > 0.75), by = "genome"]
  ok4rip <- bed[, list(nGood = (uniqueN(chr[isOK]) < 100)), by = "genome"]
  
  if (length(hapGenomes) == 0) {
    cat(strwrap("NOTE!!! No genomes provided with ploidy < 2. Phasing of polyploid references is not currently supported internally. You will need to make custom riparian plots",
                indent = 8, exdent = 8), sep = "\n")
  } else {
    okg <- subset(ok4rip, genome %in% hapGenomes)
    if (any(!okg$nGood)) {
      cat(strwrap(sprintf("**WARNING**: genomes %s have > 100 chromosomes in the synteny map. This is too complex to make riparian plots.\n",
                          paste(okg$genome[!okg$nGood], collapse = ", ")),
                  indent = 8, exdent = 16), sep = "\n")
      hapGenomes <- hapGenomes[!hapGenomes %in% okg$genome[!okg$nGood]]
    }
    
    if (length(hapGenomes) > 0) {
      cat("\t##############\n\tBuilding ref.-phased blks and riparian plots for haploid genomes:\n")
      labs <- align_charLeft(hapGenomes)
      names(labs) <- hapGenomes
      
      for (i in hapGenomes) {
        plotf <- file.path(gsParam$paths$riparian, sprintf("%s_geneOrder.rip.pdf", i))
        srcf <- file.path(gsParam$paths$riparian, sprintf("%s_geneOrder_rSourceData.rda", i))
        blkf <- file.path(gsParam$paths$riparian, sprintf("%s_phasedBlks.csv", i))
        
        rip <- plot_riparian(gsParam = gsParam, useRegions = TRUE,
                             refGenome = i, pdfFile = plotf)
        cat(sprintf("\t\t%s: %s phased blocks\n", labs[i], nrow(rip$blks)))
        srcd <- rip$plotData
        save(srcd, file = srcf)
        fwrite(rip$blks, file = blkf)
        
        plotf <- file.path(gsParam$paths$riparian, sprintf("%s_bp.rip.pdf", i))
        srcf <- file.path(gsParam$paths$riparian, sprintf("%s_bp_rSourceData.rda", i))
        
        rip <- plot_riparian(gsParam = gsParam, useOrder = FALSE, useRegions = TRUE,
                             refGenome = i, pdfFile = plotf)
        srcd <- rip$plotData
        save(srcd, file = srcf)
      }
      cat("\tDone!\n")
    }
  }
  
  gsParam <<- gsParam
  
  # Build syntenic pan-gene sets
  cat("\n############################",
      strwrap("8. Constructing syntenic pan-gene sets ... ",
              indent = 0, exdent = 8), sep = "\n")
  
  gids <- gsParam$genomeIDs
  tp <- paste(ok4pg$genome[!ok4pg$propOK], collapse = ", ")
  if (any(!ok4pg$propOK))
    cat(strwrap(sprintf("**WARNING**: genomes %s have < 75%% of genes on chromosomes that contain > %s genes. Synteny is not a useful metric for these genomes. Be very careful with your pan-gene sets.\n",
                        tp, minChrSize), indent = 8, exdent = 16), sep = "\n")
  
  labs <- align_charLeft(gids)
  names(labs) <- gids
  
  for (i in gids) {
    cat(sprintf("\t%s: ", labs[i]))
    pgref <- syntenic_pangenes(gsParam = gsParam, refGenome = i)
    with(pgref, cat(sprintf("n pos. = %s, synOgs = %s, array mem. = %s, NS orthos %s\n",
                            uniqueN(pgID), sum(flag == "PASS"), sum(flag == "array"),
                            sum(flag == "NSOrtho"))))
  }
  
  if (makePairwiseFiles) {
    cat("Building pairwise hits files ...\n")
    pull_pairwise(gsParam, verbose = TRUE)
    cat("Done!")
  }
  
  # Final output and save
  gpFile <- file.path(gsParam$paths$results, "gsParams.rda")
  
  cat("\n############################",
      strwrap(sprintf("GENESPACE run complete!\n All results are stored in %s in the following subdirectories:",
                      gsParam$paths$wd), indent = 0, exdent = 0),
      "\tsyntenic block dotplots: /dotplots (...synHits.pdf)",
      "\tannotated blast files : /syntenicHits",
      "\tannotated/combined bed : /results/combBed.txt",
      "\tsyntenic block coords. : /results/blkCoords.txt",
      "\tsyn. blk. by ref genome: /riparian/refPhasedBlkCoords.txt",
      "\tpan-genome annotations : /pangenes (...pangenes.txt.gz)",
      "\triparian plots : /riparian",
      "\tgenespace param. list : /results/gsParams.rda",
      "############################",
      strwrap(sprintf("**NOTE** the genespace parameter object is returned or can be loaded\n into R via `load('%s', verbose = TRUE)`. Then you can customize your\n riparian plots by calling `plot_riparian(gsParam = gsParam, ...)`. The\n source data and ggplot2 objects are also stored in the /riparian\n directory and can also be accessed by `load(...)`. ",
                      gpFile), indent = 0, exdent = 8),
      strwrap("**NOTE** To query genespace results by position or gene,\n use `query_genespace(...)`. See specifications in ?query_genespace for\n details.",
              indent = 0, exdent = 8),
      "############################",
      sep = "\n")
  
  save(gsParam, file = gpFile)
  return(gsParam)
}
