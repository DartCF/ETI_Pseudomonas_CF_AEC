# run_all_analyses.R
# ----------------------------------------------------------------------------
# Top-level orchestration script for the Hampton et al. (in press) analysis.
#
# Runs (in order):
#   1. Sources helper functions from analysis/functions.R
#   2. Verifies that GEO data are present in data/raw/
#      (and triggers download_geo_data.R if not)
#   3. Renders 01_rnaseq_differential_expression.Rmd  -> Figures 1, 3; Table 1
#   4. Sources volcano_transcriptional_responses.R    -> Figure 2
#   5. Renders 04_elisa_analysis.Rmd                  -> Figure 4; Table 2
#   6. Writes sessionInfo.txt for reproducibility
#
# Run from the project root:
#   source("run_all_analyses.R")
# or:
#   Rscript run_all_analyses.R
# ----------------------------------------------------------------------------

library(here)
library(rmarkdown)

# --- 1. helper functions ----------------------------------------------------
source(here("R", "functions.R"))

# --- 2. confirm GEO data are present ----------------------------------------
# Edit the expected filename below to match the supplementary file deposited
# at GEO (e.g., "GSE268718_featurecounts.readcounts.ann.tsv").

expected_counts_file <- here("data", "raw",
                             "featurecounts.readcounts.ann.tsv")

if (!file.exists(expected_counts_file)) {
  message("Expected count matrix not found at:\n  ", expected_counts_file,
          "\nRunning download_geo_data.R ...")
  source(here("download_geo_data.R"))
}

# --- 3. RNA-seq differential expression  (Figures 1, 3; Table 1) ------------
message("\n--- Rendering 01_rnaseq_differential_expression.Rmd ---")
rmarkdown::render(
  input       = here("analysis", "01_rnaseq_differential_expression.Rmd"),
  output_dir  = here("results"),
  envir       = new.env()
)

# --- 4. volcano plots  (Figure 2) -------------------------------------------
message("\n--- Sourcing volcano_transcriptional_responses.R ---")
source(here("analysis", "volcano_transcriptional_responses.R"))

# --- 5. ELISA analysis  (Figure 4; Table 2) ---------------------------------
message("\n--- Rendering 04_elisa_analysis.Rmd ---")
rmarkdown::render(
  input       = here("analysis", "04_elisa_analysis.Rmd"),
  output_dir  = here("results"),
  envir       = new.env()
)

# --- 6. session info --------------------------------------------------------
session_path <- here("sessionInfo.txt")
writeLines(capture.output(sessionInfo()), session_path)
message("Wrote ", session_path)

message("\nAll analyses complete.")
message("Manuscript figures are in results/figures/")
message("Manuscript tables are in results/tables/")
