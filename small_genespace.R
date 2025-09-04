
# SMALL GENESPACE TRYING TO GET IT TO WORK

library(GENESPACE)
setwd("~/Desktop/Bvan")



# Define your working directory
genespace_wd <- "~/Desktop/Bvan/genespace"

# List your species shortnames (must match your file names!)
species <- c("Aann.v1", "Atri.v1", "Bvan_2020_0761_1108.v1") 

# Run parser
parsed <- parse_annotations(
  rawGenomeRepo = "~/Desktop/Bvan",
  genomeDirs = species,
  genomeIDs = species,
  presets = "none",
  genespaceWd = "~/Desktop/Bvan",
  headerEntryIndex = 1,
  headerSep = " ",
  headerStripText = "",
  gffStripText = "",
  convertSpecialCharacters = "\\.",
  troubleShoot = TRUE
)

Sys.setenv(PATH = paste("/opt/anaconda3/envs/orthofinder/bin", Sys.getenv("PATH"), sep = ":"))
system("which orthofinder", intern=TRUE)

gpar <- init_genespace(
  wd = "/Users/sdbg/Desktop/Bvan/genespace",
  path2mcscanx = "/Users/sdbg/tools_mcscan/MCScanX/"
)

gpar <- run_genespace(gpar)
