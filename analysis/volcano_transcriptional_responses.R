# =============================================================================
# volcano_transcriptional_responses.R
# Figure 2: Transcriptional responses — five-panel volcano plot
#
# Reads:
#   results/de_results/results_geno.rds        — multi-coeff results from fit_geno
#   results/de_results/results_wt_pa14.rds     — WT PA14 response (fit_geno)
#   results/de_results/results_PA14.rds        — CF DMSO PA14 response (fit_eti)
#   results/de_results/results_interaction.rds — ETI × PA14 interaction (fit_eti)
#
# Writes:
#   results/figures/Figure_2_volcano_5panel.pdf
#
# Panel layout (3 top row, 2 bottom row):
#   A) CF vs WT at baseline (CF_PC - WT_PC)
#   B) WT PA14 response (WT_PA - WT_PC)
#   C) CF DMSO PA14 response (CF_PA - CF_PC)
#   D) Genotype × PA14 interaction (difference in PA14 responses, CF vs WT)
#   E) ETI × PA14 interaction in CF cells (does ETI alter PA14 response?)
#
# Note on interpretation:
#   Panels B and C show the per-genotype PA14 responses directly, making
#   panel D (their difference) immediately interpretable. Panel E asks a
#   separate question: within CF cells, does ETI change the PA14 response?
#   Positive logFC in E means ETI increases the PA14 response.
#
# Significance threshold: p < 0.05 (unadjusted), |log2FC| > 1
# Labels: cf_pa_genes highlight set (key immune/defense genes)
# =============================================================================

library(here)
library(ggplot2)
library(ggrepel)
library(patchwork)

source(here("R", "functions.R"))

# Base font size for all panels (ggplot2 default is 11; increased for legibility
# at journal print size per Bruce's review comments, March 2026 checklist)
BASE_SIZE <- 15
theme_set(theme_bw(base_size = BASE_SIZE))


OUT_PDF <- here("results", "figures", "Figure_2_volcano_5panel.pdf")

# ---- Load results ------------------------------------------------------------

results_geno <- readRDS(here("results", "de_results", "results_geno.rds"))
results_wt   <- readRDS(here("results", "de_results", "results_wt_pa14.rds"))
results_cf   <- readRDS(here("results", "de_results", "results_PA14.rds"))
results_ixn  <- readRDS(here("results", "de_results", "results_interaction.rds"))

# ---- Export per-panel fold change / p-value tables --------------------------
#
# One combined CSV with a 'panel' column for easy filtering.
# Columns retained from each source object:
#   Gene.Name, Gene.ID (if present), logFC, P.Value, adj.P.Val, panel
#
# Individual CSVs are also written so each panel can be opened independently.
#
# Shared helper: extract the relevant columns from a results data frame and
# standardise to common output column names.

extract_panel_cols <- function(df, logfc_col, pval_col,
                               panel_label, label_col = "Gene.Name") {

  # Always return the same four columns so rbind() works across all panels.
  # Gene.ID and adj.P.Val are omitted: inspection of the RDS objects confirmed
  # both are absent from all five result data frames (all-NA in prior output).
  data.frame(
    panel     = panel_label,
    Gene.Name = df[[label_col]],
    logFC     = df[[logfc_col]],
    P.Value   = df[[pval_col]],
    stringsAsFactors = FALSE
  )
}

panel_A_df <- extract_panel_cols(results_geno, "logFC_GenoCF",
                                 "P.Value_GenoCF",
                                 "A_CF_vs_WT_baseline")

panel_B_df <- extract_panel_cols(results_wt,   "logFC", "P.Value",
                                 "B_WT_PA14_response")

panel_C_df <- extract_panel_cols(results_cf,   "logFC", "P.Value",
                                 "C_CF_DMSO_PA14_response")

panel_D_df <- extract_panel_cols(results_geno, "logFC_GenoCF_x_PathogenPA",
                                 "P.Value_GenoCF_x_PathogenPA",
                                 "D_Genotype_x_PA14_interaction")

panel_E_df <- extract_panel_cols(results_ixn,  "logFC", "P.Value",
                                 "E_ETI_x_PA14_interaction")

# Combined file (all five panels, same columns)
all_panels <- do.call(rbind, list(panel_A_df, panel_B_df, panel_C_df,
                                  panel_D_df, panel_E_df))

OUT_CSV_ALL <- here("results", "de_results",
                    "Figure_2_volcano_all_panels_logFC_pval.csv")
write.csv(all_panels, OUT_CSV_ALL, row.names = FALSE)
cat(sprintf("Combined CSV written to %s  (%d rows)\n",
            OUT_CSV_ALL, nrow(all_panels)))

# Individual panel CSVs for convenience
panel_list   <- list(panel_A_df, panel_B_df, panel_C_df,
                     panel_D_df, panel_E_df)
panel_labels <- c("A_CF_vs_WT_baseline",
                  "B_WT_PA14_response",
                  "C_CF_DMSO_PA14_response",
                  "D_Genotype_x_PA14_interaction",
                  "E_ETI_x_PA14_interaction")

for (i in seq_along(panel_list)) {
  out_path <- here("results", "de_results",
                   paste0("Figure_2_panel_", panel_labels[i], "_logFC_pval.csv"))
  write.csv(panel_list[[i]], out_path, row.names = FALSE)
  cat(sprintf("  Panel CSV written: %s\n", basename(out_path)))
}

# ---- Panel A: CF vs WT baseline ---------------------------------------------

p_A <- create_volcano_plot(
  results_geno,
  logfc_col       = "logFC_GenoCF",
  pval_col        = "P.Value_GenoCF",
  label_col       = "Gene.Name",
  title           = "A)  CF vs WT Baseline",
  highlight_genes = cf_pa_genes,
  n_labels        = 10,
  p_threshold     = 0.05,
  fc_threshold    = 1
)

# ---- Panel B: WT PA14 response ----------------------------------------------

p_B <- create_volcano_plot(
  results_wt,
  logfc_col       = "logFC",
  pval_col        = "P.Value",
  label_col       = "Gene.Name",
  title           = "B)  WT Response to PA14",
  highlight_genes = cf_pa_genes,
  n_labels        = 10,
  p_threshold     = 0.05,
  fc_threshold    = 1
)

# ---- Panel C: CF DMSO PA14 response -----------------------------------------

p_C <- create_volcano_plot(
  results_cf,
  logfc_col       = "logFC",
  pval_col        = "P.Value",
  label_col       = "Gene.Name",
  title           = "C)  CF Response to PA14 (no ETI)",
  highlight_genes = cf_pa_genes,
  n_labels        = 10,
  p_threshold     = 0.05,
  fc_threshold    = 1
)

# ---- Panel D: Genotype x PA14 interaction ------------------------------------

p_D <- create_volcano_plot(
  results_geno,
  logfc_col       = "logFC_GenoCF_x_PathogenPA",
  pval_col        = "P.Value_GenoCF_x_PathogenPA",
  label_col       = "Gene.Name",
  title           = "D)  Genotype \u00d7 PA14 Interaction",
  highlight_genes = cf_pa_genes,
  n_labels        = 10,
  p_threshold     = 0.05,
  fc_threshold    = 1
)

# ---- Panel E: ETI x PA14 interaction (CF cells only) ------------------------
# Positive logFC = ETI increases the PA14 response in CF cells
# This is the primary result of the paper

p_E <- create_volcano_plot(
  results_ixn,
  logfc_col       = "logFC",
  pval_col        = "P.Value",
  label_col       = "Gene.Name",
  title           = "E)  ETI \u00d7 PA14 Interaction (CF only)",
  highlight_genes = cf_pa_genes,
  n_labels        = 10,
  p_threshold     = 0.05,
  fc_threshold    = 1
)

# ---- Compose: 3 top, 2 bottom -----------------------------------------------
# patchwork: wrap 5 plots into 3 columns; bottom row centres panels D and E
# by adding an empty placeholder on the right

top_row    <- p_A | p_B | p_C
bottom_row <- p_D | p_E | plot_spacer()

fig2 <- (top_row / bottom_row +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    theme = theme(plot.tag = element_text(face = "bold", size = BASE_SIZE + 2))
  )) &
  theme(
    text        = element_text(size = BASE_SIZE),
    axis.text   = element_text(size = BASE_SIZE - 2),
    axis.title  = element_text(size = BASE_SIZE),
    plot.title  = element_text(size = BASE_SIZE, face = "bold"),
    legend.text = element_text(size = BASE_SIZE - 2)
  )

cairo_pdf(OUT_PDF, width = 16, height = 11)
print(fig2)
dev.off()

cat(sprintf("Figure 2 written to %s\n", OUT_PDF))
