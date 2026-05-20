# download_geo_data.R
# ----------------------------------------------------------------------------
# Downloads RNA-seq supplementary files from NCBI GEO accession GSE268718
# into data/raw/.
#
# This script is intended to be run once per machine. After successful
# completion, run_all_analyses.R will find the data in data/raw/ and
# proceed without re-downloading.
#
# Notes:
#   - GSE268718 was originally deposited with Hampton et al. 2024
#     (https://doi.org/10.1152/ajplung.00272.2024) and includes the
#     samples reported in the present study.
#   - Raw FASTQ files are available from the linked SRA bioproject.
#     This script only retrieves the processed count matrix and
#     associated sample metadata at the Series level.
# ----------------------------------------------------------------------------

# --- packages ---------------------------------------------------------------
required <- c("GEOquery", "here")
for (pkg in required) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required. Install with BiocManager::install() ",
         "(GEOquery) or install.packages() (here), then re-run.")
  }
}

library(GEOquery)
library(here)

# --- parameters -------------------------------------------------------------
geo_accession <- "GSE268718"
dest_dir      <- here("data", "raw")

# --- prepare destination ----------------------------------------------------
if (!dir.exists(dest_dir)) {
  dir.create(dest_dir, recursive = TRUE)
}

# --- download supplementary files -------------------------------------------
message("Downloading supplementary files from ", geo_accession,
        " to ", dest_dir, " ...")

files <- getGEOSuppFiles(
  GEO          = geo_accession,
  baseDir      = dest_dir,
  makeDirectory = FALSE,
  fetch_files  = TRUE
)

message("Downloaded files:")
print(files)

# --- unpack any compressed files --------------------------------------------
gz_files <- list.files(dest_dir, pattern = "\\.gz$", full.names = TRUE)
for (f in gz_files) {
  message("Unpacking ", basename(f))
  R.utils::gunzip(f, remove = FALSE, overwrite = TRUE)
}

# --- rename to canonical name (drop the GSE prefix that GEO adds) -----------
prefixed  <- file.path(dest_dir, "GSE268718_featurecounts.readcounts.ann.tsv")
canonical <- file.path(dest_dir, "featurecounts.readcounts.ann.tsv")
if (file.exists(prefixed) && !file.exists(canonical)) {
  file.rename(prefixed, canonical)
  message("Renamed ", basename(prefixed), " -> ", basename(canonical))
}

message("Done. Files placed in ", dest_dir)
message("Run run_all_analyses.R next.")
