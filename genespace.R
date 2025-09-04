
library(GENESPACE)
setwd("~/Desktop/Bvan")

# Define your working directory
genespace_wd <- "~/Desktop/Bvan"

# List your species shortnames (must match your file names!)
species <- c("Aann.v1", "Atri.v1", "Bvan_2020_0761_1108.v1", "Cbon.v1", "Clav.v1", "Csum.v1", "Ebre.v1", "Ecan.v1")  # Replace with your actual names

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
  wd = "~/Desktop/Bvan",
  path2mcscanx = "~/tools_mcscan/MCScanX/",
  rawOrthofinderDir = "bvan_orthofinder/OrthoFinder/Results_MyRun"
)


gpar <- run_genespace(gpar)
