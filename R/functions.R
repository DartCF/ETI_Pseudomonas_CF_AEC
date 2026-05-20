# ==============================================================================
# functions.R - Shared utilities for ETI_Pseudomonas_CF_AEC project
# ==============================================================================
# 
# This file contains functions used across analysis scripts for:
# - Data normalization
# - Differential expression analysis
# - Visualization
#
# Functions are extracted and adapted from Lily Taub's original scripts:
# - DIABLO_functions.R (protein analysis)
# - ETIxPA_Results.Rmd (visualization)
# - CFTRxPseudomonas_LTUpdated.Rmd (RNA-seq workflow)
#
# Style: Base R preferred; minimal use of tidyverse pipes
# ==============================================================================

library(edgeR)
library(limma)
library(ggplot2)
library(RColorBrewer)

# ------------------------------------------------------------------------------
# PROJECT-LEVEL CONSTANTS
# ------------------------------------------------------------------------------

#' Immune and defense genes of interest for volcano plot labeling
#'
#' Used in: volcano_transcriptional_responses.R, 01_rnaseq_differential_expression.Rmd
#' Any script that sources functions.R has access to this vector.
cf_pa_genes <- c(
  "IL6", "IL1B", "TNF",
  "CXCL1", "CXCL2", "CXCL8",
  "CXCL10", 
  "CCL2", "CCL20",
  "CSF2", "CSF3",
  "MMP1", "MMP9", "MMP10",
  "NFKB1", "NFKBIA",
  "TLR4", "TLR5", "MYD88", "IRAK4", "VEGFA"
)

# ------------------------------------------------------------------------------
# PROTEIN NORMALIZATION AND DIFFERENTIAL EXPRESSION
# ------------------------------------------------------------------------------

#' Normalize protein intensity data using median normalization
#'
#' @param raw_intensity Matrix of raw protein intensities (proteins x samples)
#' @param n_samples Number of samples (for validation)
#' @return List with log_transformed and log_normalized matrices
#' 
#' @details
#' 1. Filters proteins with any zero values
#' 2. Log2 transforms intensities
#' 3. Normalizes by difference between grand median and sample median
#'
#' Adapted from DIABLO_functions.R (Lily Taub)
normalize_protein_median <- function(raw_intensity, n_samples) {
  
  if (!is.matrix(raw_intensity) && !is.data.frame(raw_intensity)) {
    stop("Input raw_intensity must be a matrix or data frame.")
  }
  if (ncol(raw_intensity) != n_samples) {
    stop("Disagreement between matrix dimensions and number of samples.")
  }
  
  # Drop proteins with any 0 counts
  raw_intensity_filtered <- raw_intensity[rowSums(raw_intensity > 0) == n_samples, ]
  
  # Log transform
  intensity_log2 <- log2(raw_intensity_filtered)
  sample_medians <- apply(intensity_log2, 2, median)
  
  # Grand median
  grand_med <- mean(sample_medians)
  
  # Calculate normalization factor per sample
  norm_factor <- sample_medians - grand_med
  
  # Normalize log2 transformed data
  intensity_log2_norm <- sweep(intensity_log2, 2, norm_factor, FUN = "-")
  
  return(list(
    log_transformed = intensity_log2,
    log_normalized = intensity_log2_norm,
    n_proteins_input = nrow(raw_intensity),
    n_proteins_kept = nrow(intensity_log2_norm)
  ))
}


#' Calculate protein log2 fold change with paired t-test
#'
#' @param exp_data Matrix of normalized protein expression (proteins x samples)
#' @param metadata Data frame with sample metadata (must include Donor column)
#' @param protein_annot Data frame with protein annotations
#' @param factor_var Column name in metadata defining the comparison groups
#' @param treatment_group Value in factor_var for treatment condition
#' @param reference_group Value in factor_var for reference condition
#' @return Data frame with UniProt, gene name, logFC, and p-value
#'
#' @details
#' Calculates log2FC as treatment_mean - reference_mean (data already log2).
#' P-values from one-sample t-test on per-donor differences (tests if mean diff != 0).
#'
#' Adapted from DIABLO_functions.R (Lily Taub)
calculate_protein_logFC <- function(exp_data, metadata, protein_annot, 
                                     factor_var, treatment_group, reference_group) {
  
  if (!is.matrix(exp_data)) stop("exp_data must be in matrix format.")
  if (!is.data.frame(metadata)) stop("metadata must be in dataframe format.")
  if (is.null(protein_annot)) stop("Must provide protein annotation data.")
  if (sum(colnames(exp_data) %in% metadata$protID) < ncol(exp_data)) {
    stop("All samples must be in metadata.")
  }
  
  # Get protein IDs
  protein_ids <- rownames(exp_data)
  
  # Get unique donors
  donors <- unique(metadata$Donor)
  
  # Initialize results matrix
  logFC_by_donor <- matrix(NA, nrow = length(protein_ids), ncol = length(donors))
  rownames(logFC_by_donor) <- protein_ids
  colnames(logFC_by_donor) <- donors
  
  # Calculate log2FC for each donor
  for (donor in donors) {
    donor_meta <- metadata[metadata$Donor == donor, ]
    
    # Get sample IDs for treatment and reference
    treat_samples <- donor_meta[donor_meta[[factor_var]] == treatment_group, "protID"]
    ref_samples <- donor_meta[donor_meta[[factor_var]] == reference_group, "protID"]
    
    if (length(treat_samples) > 0 && length(ref_samples) > 0) {
      # Calculate mean expression for each condition
      treat_mean <- rowMeans(exp_data[, treat_samples, drop = FALSE])
      ref_mean <- rowMeans(exp_data[, ref_samples, drop = FALSE])
      
      # log2FC = treatment - reference (already log2 transformed)
      logFC_by_donor[, donor] <- treat_mean - ref_mean
    }
  }
  
  # Calculate mean logFC and p-values across donors
  mean_logFC <- rowMeans(logFC_by_donor, na.rm = TRUE)
  
  # One-sample t-test for each protein (testing if mean logFC != 0)
  pvals <- apply(logFC_by_donor, 1, function(x) {
    x_clean <- x[!is.na(x)]
    if (length(x_clean) >= 2) {
      t.test(x_clean, mu = 0)$p.value
    } else {
      NA
    }
  })
  
  # Build results data frame
  results <- data.frame(
    UniProt = protein_ids,
    logFC = mean_logFC,
    pvalue = pvals,
    stringsAsFactors = FALSE
  )
  
  # Add gene names from annotation
  # Handle different annotation column names
  if ("Accession.Number..UniProt.ID." %in% colnames(protein_annot)) {
    annot_subset <- protein_annot[, c("Accession.Number..UniProt.ID.", "Alternate.ID")]
    colnames(annot_subset) <- c("UniProt", "GeneName")
  } else if ("UniProt" %in% colnames(protein_annot)) {
    annot_subset <- protein_annot[, c("UniProt", "GeneName")]
  } else {
    warning("Could not match protein annotation columns. Returning without gene names.")
    results <- results[order(results$pvalue), ]
    return(results)
  }
  
  results <- merge(results, annot_subset, by = "UniProt", all.x = TRUE)
  results <- results[order(results$pvalue), ]
  results <- results[, c("UniProt", "GeneName", "logFC", "pvalue")]
  
  return(results)
}


# ------------------------------------------------------------------------------
# RNA-SEQ UTILITIES
# ------------------------------------------------------------------------------

#' Standard RNA-seq normalization with TMM
#'
#' @param raw_counts Matrix of raw counts (genes x samples)
#' @param group Factor defining sample groups for filtering
#' @param min_count Minimum count threshold for filterByExpr
#' @param min_total Minimum total count threshold
#' @return List with DGEList object and log-CPM matrix
normalize_rnaseq <- function(raw_counts, group, min_count = 10, min_total = 15) {
  
  # Create DGEList
  dge <- DGEList(counts = raw_counts, remove.zeros = TRUE)
  
  # Filter low-expression genes
  keep <- filterByExpr(dge, min.count = min_count, min.total.count = min_total, group = group)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  

  # TMM normalization
  dge <- calcNormFactors(dge, method = "TMM")
  
  # Calculate log-CPM
  lcpm <- cpm(dge, log = TRUE)
  
  return(list(
    dge = dge,
    lcpm = lcpm,
    n_genes_input = nrow(raw_counts),
    n_genes_kept = nrow(dge)
  ))
}


#' Calculate paired per-donor log2 fold change for RNA-seq data
#'
#' @param lcpm Log-CPM matrix (genes x samples), rownames are gene symbols
#' @param samples_pa Character vector of sample IDs for PA14 condition
#' @param samples_pc Character vector of sample IDs for PC condition
#' @return Named numeric vector of mean paired log2FC (genes as names)
#'
#' @details
#' Computes per-donor log2FC as lcpm[PA] - lcpm[PC], then takes the mean
#' across donors. Requires samples_pa and samples_pc to be in matched donor
#' order. This is the RNA-seq analogue of the paired t-test used for ELISA
#' validation, and should be used to set directional hypotheses for ELISA.
#'
#' Compare to calculate_response() in 01_rnaseq_differential_expression.Rmd,
#' which computes rowMeans(PA) - rowMeans(PC) (identical result for balanced
#' designs but this version makes the pairing explicit).
calculate_response_paired <- function(lcpm, samples_pa, samples_pc) {
  if (length(samples_pa) != length(samples_pc)) {
    stop("samples_pa and samples_pc must have the same length (one per donor).")
  }
  lfc_per_donor <- lcpm[, samples_pa, drop = FALSE] - lcpm[, samples_pc, drop = FALSE]
  rowMeans(lfc_per_donor)
}


#' Run limma-voom with duplicateCorrelation for repeated donors
#'
#' @param dge DGEList object (already filtered and normalized)
#' @param design Design matrix
#' @param block Factor for blocking (e.g., Donor)
#' @param contrasts Contrast matrix (optional)
#' @return List with fit object and voom object
run_limma_voom_blocked <- function(dge, design, block, contrasts = NULL) {
  
  # Voom transformation
  v <- voom(dge, design, plot = FALSE)
  

  # Estimate correlation within blocks
  dupcor <- duplicateCorrelation(v, design, block = block)
  
  # Fit model with blocking
  fit <- lmFit(v, design, block = block, correlation = dupcor$consensus.correlation)
  
  # Apply contrasts if provided
  if (!is.null(contrasts)) {
    fit <- contrasts.fit(fit, contrasts)
  }
  
  # Empirical Bayes
 fit <- eBayes(fit)
  
  return(list(
    fit = fit,
    voom = v,
    correlation = dupcor$consensus.correlation
  ))
}


#' Extract results from limma fit for multiple coefficients
#'
#' @param fit eBayes fit object
#' @param coefs Character vector of coefficient names
#' @param annot Gene annotation data frame (optional)
#' @return Data frame with results for all coefficients
extract_limma_results <- function(fit, coefs, annot = NULL) {
  
  results_list <- lapply(coefs, function(coef) {
    tt <- topTable(fit, coef = coef, number = Inf, sort.by = "none")
    tt <- tt[, c("logFC", "P.Value", "adj.P.Val")]
    colnames(tt) <- paste0(c("logFC_", "P.Value_", "FDR_"), coef)
    tt$gene_id <- rownames(tt)
    return(tt)
  })
  
  # Merge all results
  results <- results_list[[1]]
  if (length(results_list) > 1) {
    for (i in 2:length(results_list)) {
      results <- merge(results, results_list[[i]], by = "gene_id")
    }
  }
  
  # Add annotation if provided
  if (!is.null(annot) && "Ensembl.ID" %in% colnames(annot)) {
    results <- merge(annot, results, by.x = "Ensembl.ID", by.y = "gene_id", all.y = TRUE)
  }
  
  return(results)
}


# ------------------------------------------------------------------------------
# VISUALIZATION FUNCTIONS
# ------------------------------------------------------------------------------
#' Create volcano plot with optional highlighted genes of interest
#'
#' @param results_df Data frame with DE results
#' @param title Plot title
#' @param logfc_col Column name for log2 fold change
#' @param pval_col Column name for p-values
#' @param label_col Column containing gene names for labeling
#' @param highlight_genes Vector of gene names to always label. If supplied,
#'   these are labeled regardless of significance; n_labels is ignored.
#' @param n_labels Number of top significant genes to label when
#'   highlight_genes is NULL
#' @param p_threshold P-value threshold for significance
#' @param fc_threshold log2 fold change threshold for significance
#' @param label_size Text size for repelled labels
#' @param label_force Repulsion strength between labels (ggrepel `force`)
#' @param seed Random seed for ggrepel; required for reproducible label
#'   positions across renders
#' @return ggplot object

create_volcano_plot <- function(results_df,
                                title           = "Volcano Plot",
                                logfc_col       = "logFC",
                                pval_col        = "P.Value",
                                label_col       = "Gene.Name",
                                highlight_genes = NULL,
                                n_labels        = 10,
                                p_threshold     = 0.05,
                                fc_threshold    = 1,
                                label_size      = 3.8,
                                label_force     = 3,
                                seed            = 42) {
  
  library(ggplot2)
  library(ggrepel)
  
  # Build plot data
  plot_data <- data.frame(
    logFC     = results_df[[logfc_col]],
    neglog10p = -log10(results_df[[pval_col]]),
    Gene      = results_df[[label_col]]
  )
  
  # Significance categories
  plot_data$significance <- "Not significant"
  plot_data$significance[abs(plot_data$logFC) > fc_threshold &
                           results_df[[pval_col]] < p_threshold] <- "Significant"
  
  # Base plot
  p <- ggplot(plot_data, aes(x = logFC, y = neglog10p)) +
    geom_point(aes(color = significance), alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("Not significant" = "grey60",
                                  "Significant"     = "firebrick")) +
    geom_hline(yintercept = -log10(p_threshold), linetype = "dashed",
               color = "grey40", linewidth = 0.5) +
    geom_vline(xintercept = c(-fc_threshold, fc_threshold), linetype = "dashed",
               color = "grey40", linewidth = 0.5) +
    labs(title = title,
         x = expression(log[2] ~ Fold ~ Change),
         y = expression(-log[10] ~ P-value)) +
    theme_bw(base_size = 14) +
    theme(legend.position = "none",
          plot.title      = element_text(hjust = 0.5, face = "bold"))
  
  # Determine which genes to label
  # Priority: highlight_genes if provided, otherwise top n_labels by p-value
  if (!is.null(highlight_genes) && length(highlight_genes) > 0) {
    label_data <- plot_data[plot_data$Gene %in% highlight_genes, ]
  } else if (n_labels > 0) {
    plot_data_sorted <- plot_data[order(plot_data$neglog10p, decreasing = TRUE), ]
    label_data <- head(plot_data_sorted, n_labels)
  } else {
    label_data <- NULL
  }
  
  # Add labels with white background
  if (!is.null(label_data) && nrow(label_data) > 0) {
    p <- p + geom_label_repel(
      data               = label_data,
      aes(label = Gene),
      size               = label_size,
      fontface           = "bold",
      fill               = "white",
      alpha              = 0.85,
      label.padding      = unit(0.12, "lines"),
      label.size         = 0,
      min.segment.length = 0,
      segment.color      = "grey20",
      segment.size       = 0.6,
      box.padding        = 0.35,
      point.padding      = 0.25,
      force              = label_force,
      force_pull         = 0.5,
      max.iter           = 20000,
      max.overlaps       = Inf,
      seed               = seed
    )
  }
  
  return(p)
}

#' Create line plot showing expression across conditions by donor
#'
#' @param gene Gene ID or name to plot
#' @param exp_data Expression matrix (genes x samples)
#' @param metadata Sample metadata with Donor and Group columns
#' @param group_col Column defining groups on x-axis
#' @param donor_col Column defining donors (for connecting lines)
#' @param title Plot title (defaults to gene name)
#' @return ggplot object
#'
#' Adapted from ETIxPA_Results.Rmd (Lily Taub)
create_line_plot <- function(gene, exp_data, metadata, 
                              group_col = "Group", donor_col = "Donor",
                              title = NULL) {
  
  if (is.null(title)) title <- gene
  
  # Extract expression for this gene
  if (gene %in% rownames(exp_data)) {
    expr <- exp_data[gene, ]
  } else {
    stop(paste("Gene", gene, "not found in expression matrix"))
  }
  
  # Build plotting data frame
  plot_df <- data.frame(
    Sample = names(expr),
    Expression = as.numeric(expr),
    stringsAsFactors = FALSE
  )
  
  # Match to metadata
  if ("Sample" %in% colnames(metadata)) {
    plot_df <- merge(plot_df, metadata, by = "Sample")
  } else if ("rnaID" %in% colnames(metadata)) {
    plot_df <- merge(plot_df, metadata, by.x = "Sample", by.y = "rnaID")
  } else if ("protID" %in% colnames(metadata)) {
    plot_df <- merge(plot_df, metadata, by.x = "Sample", by.y = "protID")
  }
  
  p <- ggplot(plot_df, aes_string(x = group_col, y = "Expression", 
                                   color = donor_col, group = donor_col)) +
    geom_point(size = 2) +
    geom_line(linewidth = 0.5) +
    labs(x = "", y = "log2 Expression", title = title) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(hjust = 0.5)
    )
  
  return(p)
}


#' Create PCA plot colored by group
#'
#' @param exp_data Expression matrix (genes x samples)
#' @param metadata Sample metadata
#' @param color_col Column to use for coloring points
#' @param label_col Column to use for labels (optional)
#' @param title Plot title
#' @return ggplot object
create_pca_plot <- function(exp_data, metadata, color_col, 
                             label_col = NULL, title = "PCA") {
  
  # Run PCA on transposed data (samples as rows)
  pca_res <- prcomp(t(exp_data), center = TRUE, scale. = TRUE)
  
  # Extract variance explained
  var_explained <- summary(pca_res)$importance[2, 1:2] * 100
  
  # Build plotting data frame
  plot_df <- data.frame(
    PC1 = pca_res$x[, 1],
    PC2 = pca_res$x[, 2],
    Sample = rownames(pca_res$x),
    stringsAsFactors = FALSE
  )
  
  # Match to metadata
  if ("rnaID" %in% colnames(metadata)) {
    plot_df <- merge(plot_df, metadata, by.x = "Sample", by.y = "rnaID")
  } else if ("protID" %in% colnames(metadata)) {
    plot_df <- merge(plot_df, metadata, by.x = "Sample", by.y = "protID")
  } else if ("Sample" %in% colnames(metadata)) {
    plot_df <- merge(plot_df, metadata, by = "Sample")
  }
  
  # Base plot
  p <- ggplot(plot_df, aes_string(x = "PC1", y = "PC2", color = color_col)) +
    geom_point(size = 3) +
    labs(
      x = sprintf("PC1 (%.1f%%)", var_explained[1]),
      y = sprintf("PC2 (%.1f%%)", var_explained[2]),
      title = title
    ) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
  
  # Add labels if requested
  if (!is.null(label_col) && label_col %in% colnames(plot_df)) {
    p <- p + geom_text(aes_string(label = label_col), vjust = -0.5, size = 3)
  }
  
  return(p)
}

# ============================================================
# create_pca_arrow_plot - PCA with arrows showing paired samples
# ============================================================
#' @param exp_data Expression matrix (genes x samples)
#' @param metadata Data frame with sample info
#' @param color_col Column to use for coloring (e.g., "Geno")
#' @param pair_col Column defining the pairing condition (e.g., "Pathogen")
#' @param donor_col Column identifying paired samples (e.g., "Donor")
#' @param start_level Level of pair_col for arrow start (e.g., "PC")
#' @param end_level Level of pair_col for arrow end (e.g., "PA")
#' @param title Plot title
#' @param label_donor Optional: donor ID to label (e.g., "DD55J")

create_pca_arrow_plot <- function(exp_data, metadata, color_col,
                                  pair_col, donor_col, 
                                  start_level, end_level,
                                  title = "PCA", label_donor = NULL) {
  
  # Run PCA on transposed data (samples as rows)
  pca_res <- prcomp(t(exp_data), center = TRUE, scale. = TRUE)
  
  # Extract variance explained
  var_explained <- summary(pca_res)$importance[2, 1:2] * 100
  
  # Build plotting data frame
  plot_df <- data.frame(
    PC1 = pca_res$x[, 1],
    PC2 = pca_res$x[, 2],
    Sample = rownames(pca_res$x),
    stringsAsFactors = FALSE
  )
  
  # Match to metadata
  if ("rnaID" %in% colnames(metadata)) {
    plot_df <- merge(plot_df, metadata, by.x = "Sample", by.y = "rnaID")
  } else if ("protID" %in% colnames(metadata)) {
    plot_df <- merge(plot_df, metadata, by.x = "Sample", by.y = "protID")
  } else if ("Sample" %in% colnames(metadata)) {
    plot_df <- merge(plot_df, metadata, by = "Sample")
  }
  
  # Split into start and end samples
  start_samples <- plot_df[plot_df[[pair_col]] == start_level, ]
  end_samples <- plot_df[plot_df[[pair_col]] == end_level, ]
  
  # Create arrow data by merging on donor
  arrow_df <- merge(
    start_samples[, c(donor_col, "PC1", "PC2", color_col)],
    end_samples[, c(donor_col, "PC1", "PC2")],
    by = donor_col,
    suffixes = c("_start", "_end")
  )
  
  # Build plot
  p <- ggplot() +
    # Arrows
    geom_segment(
      data = arrow_df,
      aes(x = PC1_start, y = PC2_start, 
          xend = PC1_end, yend = PC2_end,
          color = .data[[color_col]]),
      arrow = arrow(length = unit(0.12, "inches"), type = "closed"),
      linewidth = 0.8,
      show.legend = FALSE
    ) +
    # Start points (open circles)
    geom_point(
      data = start_samples,
      aes(x = PC1, y = PC2, color = .data[[color_col]], shape = "Unexposed"),
      size = 2.5
    ) +
    # End points (filled circles)
    geom_point(
      data = end_samples,
      aes(x = PC1, y = PC2, color = .data[[color_col]], shape = "PA14"),
      size = 3
    ) +
    scale_shape_manual(
      name = "Condition",
      values = c("Unexposed" = 1, "PA14" = 16)
    ) +
    guides(
      color = guide_legend(order = 1, override.aes = list(shape = 16, size = 3)),
      shape = guide_legend(order = 2)
    ) +
    labs(
      x = sprintf("PC1 (%.1f%%)", var_explained[1]),
      y = sprintf("PC2 (%.1f%%)", var_explained[2]),
      title = title,
      caption = paste0("Arrows: ", start_level, " → ", end_level)
    ) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      panel.grid.minor = element_blank(),
      plot.caption = element_text(hjust = 0, face = "italic")
    )
  
  # Optional: label specific donor
  if (!is.null(label_donor)) {
    label_data <- end_samples[end_samples[[donor_col]] == label_donor, ]
    if (nrow(label_data) > 0) {
      p <- p + geom_text(
        data = label_data,
        aes(x = PC1, y = PC2, label = .data[[donor_col]]),
        vjust = -1, hjust = 0.5, size = 3.5, fontface = "italic"
      )
    }
  }
  
  return(p)
}

# ------------------------------------------------------------------------------
# UTILITY FUNCTIONS
# ------------------------------------------------------------------------------

#' Save figure with consistent settings and log to manifest
#'
#' @param plot ggplot object
#' @param filename Filename (without path)
#' @param width Width in inches
#' @param height Height in inches
#' @param results_dir Results directory path
#' @return Invisible path to saved file
save_figure <- function(plot, filename, width = 7, height = 5, 
                        results_dir = "results/figures/") {
  
  filepath <- file.path(results_dir, filename)
  
  ggsave(filepath, plot, width = width, height = height, dpi = 300)
  
  message(sprintf("Saved: %s", filepath))
  
  return(invisible(filepath))
}


#' Summarize differential expression results
#'
#' @param results Data frame with DE results
#' @param pval_col P-value column name
#' @param logfc_col LogFC column name
#' @param pval_thresh P-value threshold
#' @param logfc_thresh LogFC threshold
#' @return Named vector with counts
summarize_de_results <- function(results, pval_col, logfc_col,
                                  pval_thresh = 0.05, logfc_thresh = 1) {
  
  sig <- results[[pval_col]] < pval_thresh & abs(results[[logfc_col]]) > logfc_thresh
  up <- sig & results[[logfc_col]] > 0
  down <- sig & results[[logfc_col]] < 0
  
  c(
    total_tested = nrow(results),
    significant = sum(sig, na.rm = TRUE),
    upregulated = sum(up, na.rm = TRUE),
    downregulated = sum(down, na.rm = TRUE)
  )
}
