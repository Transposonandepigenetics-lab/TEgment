#!/usr/bin/env Rscript

suppressMessages({
  library(DESeq2)
  library(ggplot2)
  library(data.table)
  library(ggrepel)
  library(optparse)
})

option_list <- list(
  make_option(c("--in_dir"), type="character", default=NULL, help="Input directory containing TE classification step files", metavar="character"),
  make_option(c("--out_dir"), type="character", default=NULL, help="Output directory for DESeq2 results", metavar="character"),
  make_option(c("--samplesheet"), type="character", default=NULL, help="Path to samplesheet CSV with 'sample_id' and 'group' columns"),
  make_option(c("--control_group"), type="character", default="control", help="Control group name"),
  make_option(c("--treatment_group"), type="character", default="treatment", help="Treatment group name"),
  make_option(c("--input_files_pattern"), type="character", default="step2_keepAssemblyExons.cntTable", help="File pattern for the primary input count tables to run DESeq2 on."),
  make_option(c("--alpha"), type="double", default=0.05, help="Significance level for padj"),
  make_option(c("--svalue_cutoff"), type="double", default=0.01, help="Significance level for s-values"),
  make_option(c("--lfc_threshold"), type="double", default=1.0, help="Log2 fold change threshold"),
  make_option("--use_lfc_shrinkage", action="store_true", default=FALSE, help="Use LFC shrinkage (apeglm)"),
  make_option(c("--min_count_sum_for_filtering"), type="integer", default=10, help="Minimum total count for a feature across samples to be kept."),
  make_option(c("--min_samples_with_min_count"), type="integer", default=2, help="Minimum number of samples that must have at least --min_count_per_sample_for_filtering."),
  make_option(c("--min_count_per_sample_for_filtering"), type="integer", default=10, help="Minimum count in a sample for it to contribute to --min_samples_with_min_count.")
)

opt <- parse_args(OptionParser(option_list=option_list))

stopifnot(!is.null(opt$in_dir), !is.null(opt$out_dir), !is.null(opt$samplesheet))

samplesheet <- fread(opt$samplesheet)
stopifnot(all(c("sample_id", "group") %in% names(samplesheet)))

samples <- samplesheet[group %in% c(opt$control_group, opt$treatment_group)]
stopifnot(nrow(samples) > 0)

metadata <- data.frame(
  sample = samples$sample_id,
  condition = factor(samples$group, levels = c(opt$control_group, opt$treatment_group)),
  row.names = samples$sample_id
)

dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

step_titles <- list(
  "step0_removeUnknownSat" = "Remove Unknown/Satellite TEs",
  "step1_removeRrna" = "Remove TEs intersecting rRNA",
  "step2_keepAssemblyExons" = "TEs that intersect assembly exons",
  "step3_removeReadthrough" = "Readthrough TEs",
  "step4_removeRef3utr" = "TEs that intersect ref 3'UTR",
  "step5_removeRef5utr" = "TEs that intersect ref 5'UTR",
  "step6_removeStandaloneTEs" = "Standalone TEs",
  "step7_removeLncExons" = "TEs that intersect lncRNA exons",
  "step_intron_retention" = "Intron retention",
  "step8_removeChimericInitiation" = "TE-initiated",
  "step9_removeChimericTermination" = "TE-terminated",
  "step10_removeChimericExonized" = "TE-exonized",
  "step11_removeExonic" = "TE-exonic",
  "step12_removePseudogeneExons" = "TEs that intersect pseudogene exons"
)

build_significance_mask <- function(res, p_col_name, cutoff_val, lfc_cutoff) {
  if (!p_col_name %in% names(res) || !"log2FoldChange" %in% names(res)) {
    return(rep(FALSE, nrow(res)))
  }

  p_vals <- suppressWarnings(as.numeric(res[[p_col_name]]))
  lfc_vals <- suppressWarnings(as.numeric(res$log2FoldChange))
  !is.na(p_vals) & !is.na(lfc_vals) & p_vals < cutoff_val & abs(lfc_vals) >= lfc_cutoff
}

save_significant_results <- function(res, file_prefix, cutoff_val, p_col_name, lfc_cutoff) {
  if (!p_col_name %in% names(res)) return()
  sig_mask <- build_significance_mask(res, p_col_name, cutoff_val, lfc_cutoff)
  sig <- res[sig_mask, , drop = FALSE]
  if (nrow(sig) > 0) {
    filename <- sprintf("%s_significant_results_%s_%s.csv",
                        file_prefix,
                        p_col_name,
                        gsub("\\.", "", as.character(cutoff_val)))
    write.csv(as.data.frame(sig), file.path(opt$out_dir, filename), row.names = FALSE)
  }
}

plot_volcano <- function(res_df, file_prefix, title_text, p_cutoff_val, lfc_cutoff_plot, p_col_name, x_lab, y_lab, feature_info = NULL) {
  if (nrow(res_df) == 0 || !p_col_name %in% names(res_df) || !"feature_id" %in% names(res_df)) return()

  if (is.null(rownames(res_df))) {
      rownames(res_df) <- make.unique(as.character(res_df$feature_id))
  }

  if (!is.null(feature_info)) {
    res_df <- merge(res_df, feature_info, by.x = "feature_id", by.y = "family", all.x = TRUE)
    res_df$superfamily[is.na(res_df$superfamily)] <- 'Unknown'
    res_df$family <- res_df$feature_id
  } else {
    res_df$family <- sapply(strsplit(as.character(res_df$feature_id), ":"), function(x) if(length(x) > 1) x[[2]] else x[[1]])
    res_df$superfamily <- sapply(strsplit(as.character(res_df$feature_id), ":"), function(x) if(length(x) > 1) tail(x, 1) else 'Unknown')
  }

  res_df$neg_log10_p <- -log10(res_df[[p_col_name]])

  is_significant <- build_significance_mask(res_df, p_col_name, p_cutoff_val, lfc_cutoff_plot)

  res_df$color_group <- ifelse(is_significant, as.character(res_df$superfamily), 'Insignificant')

  superfamily_colors <- c(
      'SINE' = '#1f77b4', 'LINE' = '#ff7f0e', 'LTR' = '#2ca02c', 'DNA' = '#d62728',
      'Retroposon' = '#9467bd', 'Insignificant' = '#D3D3D3'
  )

  top_indices <- head(order(res_df[[p_col_name]], -abs(res_df$log2FoldChange)), 20)
  res_df$label <- ""
  res_df$label[top_indices] <- res_df$family[top_indices]

  lfc_vals <- suppressWarnings(as.numeric(res_df$log2FoldChange))
  down_count <- sum(is_significant & lfc_vals <= -lfc_cutoff_plot, na.rm = TRUE)
  up_count <- sum(is_significant & lfc_vals >= lfc_cutoff_plot, na.rm = TRUE)
  plot_subtitle <- paste("DOWN:", down_count, "   ", "UP:", up_count)

  p <- ggplot(res_df, aes(x = log2FoldChange, y = neg_log10_p, color = color_group, label = label)) +
    geom_point(alpha = 0.8, size = 2.0) +
    scale_color_manual(values = superfamily_colors, name = "TE Superfamily") +
    geom_text_repel(max.overlaps = Inf, size=3.0, col = 'black',
                    box.padding = 0.5, point.padding = 0.5,
                    segment.color = 'grey50') +
    geom_vline(xintercept = c(-lfc_cutoff_plot, lfc_cutoff_plot), linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(p_cutoff_val), linetype = "dashed", color = "grey50") +
    labs(
      title = title_text,
      subtitle = plot_subtitle,
      x = x_lab,
      y = y_lab,
      caption = paste("total variables =", nrow(res_df))
    ) +
    theme_bw() +
    theme(legend.position = "right")

  png_filename <- sprintf("%s_volcano_plot_%s_%s_lfc%s.png",
                          file_prefix,
                          p_col_name,
                          gsub("\\.", "", as.character(p_cutoff_val)),
                          gsub("\\.", "", as.character(lfc_cutoff_plot)))
  ggsave(file.path(opt$out_dir, png_filename), plot = p, width = 10, height = 8, units = "in", dpi = 300)
}

parse_step_title <- function(step_filename) {
  base_name <- sub("_classified\\.cntTable$", "", step_filename)
  base_name <- sub("\\.cntTable$", "", base_name)
  
  suffix <- ""
  if (grepl("_classified\\.cntTable$", step_filename)) {
    suffix <- " - Classified TEs"
  } else if (base_name == "step2_keepAssemblyExons") {
    suffix <- " - TEs Intersecting Assembly"
  }

  main_title <- step_titles[[base_name]]
  if (is.null(main_title)) {
    main_title <- paste0(toupper(substring(gsub("_", " ", base_name), 1, 1)),
                       substring(gsub("_", " ", base_name), 2))
  }
  return(paste0(main_title, suffix))
}

sanitize_for_filename <- function(x) {
  tolower(gsub("^_|_$", "", gsub("_+", "_", gsub("[[:space:][:punct:]]+", "_", x))))
}

resolve_label_prefix <- function(step_filename, entity_suffix) {
  base_name <- sub("_classified\\.cntTable$", "", step_filename)
  base_name <- sub("\\.cntTable$", "", base_name)

  name_mapping <- c(
    "step0_removeUnknownSat" = "unknown_satellite",
    "step1_removeRrna" = "rrna_overlap",
    "step2_keepAssemblyExons" = "assembly_intersected",
    "step3_removeReadthrough" = "readthrough",
    "step4_removeRef3utr" = "3_utr_embedded",
    "step5_removeRef5utr" = "5_utr_embedded",
    "step6_removeStandaloneTEs" = "standalone",
    "step7_removeLncExons" = "lncrna_embedded",
    "step8_removeChimericInitiation" = "TE_initiated",
    "step9_removeChimericTermination" = "TE_terminated",
    "step10_removeChimericExonized" = "pc_exonized",
    "step11_removeExonic" = "pc_exonic",
    "step12_removePseudogeneExons" = "pseudogene_embedded",
    "step_intron_retention" = "intron_retention",
    "all_steps_classified_remaining" = "unclassified",
    "unfiltered_TEs" = "unfiltered",
    "te_family_level_from_step_2_data" = "family_level"
  )

  if (base_name %in% names(name_mapping)) {
    return(paste0(unname(name_mapping[[base_name]]), "_", entity_suffix))
  }

  paste0(sanitize_for_filename(base_name), "_", entity_suffix)
}

remove_zero_sum_samples <- function(count_matrix, meta) {
  keep <- colSums(count_matrix, na.rm = TRUE) > 0
  if (!any(keep)) return(NULL)

  new_mat <- count_matrix[, keep, drop = FALSE]
  new_meta <- meta[colnames(new_mat), , drop = FALSE]

  if (ncol(new_mat) < 2 || length(unique(new_meta$condition)) < 2) return(NULL)

  list(counts = new_mat, meta = new_meta)
}

read_count_table_for_step_file <- function(sample_name, step_file_basename) {
  file_path <- file.path(opt$in_dir, paste0(sample_name, ".", step_file_basename))
  if (!file.exists(file_path)) return(NULL)

  dt <- tryCatch(fread(file_path, header = FALSE, skip = 1, sep = "\t", quote = ""), error = function(e) NULL)
  if (is.null(dt) || ncol(dt) != 2) return(NULL)

  setnames(dt, c("feature_id", sample_name))
  dt
}

merge_step_data_for_file_pattern <- function(step_pattern, sample_ids) {
  dfs <- lapply(sample_ids, function(sid) read_count_table_for_step_file(sid, step_pattern))
  dfs <- Filter(Negate(is.null), dfs)

  if (length(dfs) == 0) return(NULL)

  merged <- Reduce(function(x, y) merge(x, y, by = "feature_id", all = TRUE), dfs)
  mat <- as.matrix(setDF(merged)[, -1])
  rownames(mat) <- merged$feature_id
  mat[is.na(mat)] <- 0
  mat
}

discover_analysis_step_files <- function(input_dir, sample_ids) {
  patterns <- unique(unlist(lapply(sample_ids, function(sid) {
    files <- list.files(input_dir, pattern = sprintf("^%s\\..+\\.cntTable$", sid))
    sub(sprintf("^%s\\.", sid), "", files)
  })))
  patterns[patterns != ""]
}

run_deseq_analysis <- function(count_matrix, meta, label_prefix, main_title, alpha_de, lfc_de, feature_info = NULL, write_output_files = TRUE) {
  if (is.null(count_matrix) || nrow(count_matrix) < 1 || ncol(count_matrix) < 2) return(NULL)
  count_matrix <- round(as.matrix(count_matrix))

  filtered <- remove_zero_sum_samples(count_matrix, meta)
  if (is.null(filtered)) return(NULL)

  keep <- (rowSums(filtered$counts) >= opt$min_count_sum_for_filtering &
             rowSums(filtered$counts >= opt$min_count_per_sample_for_filtering) >= opt$min_samples_with_min_count)
  counts_filtered <- filtered$counts[keep, , drop = FALSE]

  if (nrow(counts_filtered) < 1) {
    write.csv(data.frame(), file.path(opt$out_dir, paste0(label_prefix, "_results_empty_after_filtering.csv")))
    return(NULL)
  }

  dds <- tryCatch({
    DESeq(DESeqDataSetFromMatrix(countData = counts_filtered, colData = filtered$meta, design = ~ condition),
          sfType = "poscounts", quiet = FALSE)
  }, error = function(e) {
    message(paste("Error in DESeq for", main_title, ":", e$message))
    return(NULL)
  })

  if (is.null(dds)) return(NULL)

  results_name <- paste0("condition_", opt$treatment_group, "_vs_", opt$control_group)
  res <- results(dds, name = results_name, alpha = alpha_de)

  shrinkage_performed <- FALSE
  res_df <- if (opt$use_lfc_shrinkage) {
    message(paste("Performing LFC shrinkage with apeglm for", main_title))
    shrinkage_performed <- TRUE
    tryCatch({
      res_lfc <- lfcShrink(dds, coef = results_name, type = "apeglm")
      as.data.frame(res_lfc)
    }, error = function(e) {
      message(paste("apeglm shrinkage failed for", main_title, ", using standard results. Error:", e$message))
      as.data.frame(res)
    })
  } else {
    as.data.frame(res)
  }

  p_col_name <- if ("svalue" %in% colnames(res_df)) "svalue" else "padj"
  cutoff_val <- if (p_col_name == "svalue") opt$svalue_cutoff else alpha_de
  y_lab_text <- if (p_col_name == "svalue") bquote(~-Log[10]~italic(s-value)) else bquote(~-Log[10]~italic(P)[adj])
  x_lab_text <- if (shrinkage_performed) "Shrunken Log2 Fold Change" else "Log2 Fold Change"

  message(paste("For", main_title, ": Using column '", p_col_name, "' for significance with a cutoff of ", cutoff_val, ".", sep=""))

  if (!is.null(res_df[[p_col_name]])) {
      res_df <- res_df[order(res_df[[p_col_name]]), ]
  }

  res_df$feature_id <- rownames(res_df)

  if (!grepl("Family Level", main_title, ignore.case = TRUE)) {
    res_df <- res_df[grepl(":", res_df$feature_id), ]
  }

  if (write_output_files) {
    write.csv(res_df, file.path(opt$out_dir, paste0(label_prefix, "_DESeq2_results_all.csv")), row.names = FALSE)
    save_significant_results(res_df, label_prefix, cutoff_val, p_col_name, lfc_de)
    plot_volcano(res_df, label_prefix, main_title, cutoff_val, lfc_de, p_col_name, x_lab_text, y_lab_text, feature_info = feature_info)
  }
  
  return(res_df)
}

aggregate_and_run_family_analysis <- function(sample_ids, meta_df, alpha_val, lfc_val) {
  message("Starting TE family-level analysis based on 'step2_keepAssemblyExons' data.")
  step_pattern <- "step2_keepAssemblyExons.cntTable"

  locus_counts <- merge_step_data_for_file_pattern(step_pattern, sample_ids)
  if (is.null(locus_counts) || nrow(locus_counts) == 0) {
    message("[INFO] No data found for TE family-level analysis from Step 2.")
    return()
  }

  locus_counts <- locus_counts[grepl(":", rownames(locus_counts)), , drop = FALSE]
  if (nrow(locus_counts) == 0) {
    message("[INFO] No valid TE features found in Step 2 data for family aggregation.")
    return()
  }

  locus_info <- data.frame(id = rownames(locus_counts))
  locus_info$family <- sapply(strsplit(locus_info$id, ":"), `[`, 2)
  locus_info$superfamily <- sapply(strsplit(locus_info$id, ":"), function(x) tail(x, 1))

  family_superfamily_map <- unique(locus_info[, c("family", "superfamily")])
  family_superfamily_map <- family_superfamily_map[!duplicated(family_superfamily_map$family), ]
  rownames(family_superfamily_map) <- NULL

  family_names <- sapply(strsplit(rownames(locus_counts), ":"), function(x) x[2])
  family_counts <- rowsum(locus_counts, group = family_names, reorder = FALSE, na.rm = TRUE)

  parsed_title <- "TE Family Level (from Step 2 data)"
  label_prefix <- "family_level_TEs"

  meta_subset <- meta_df[intersect(rownames(meta_df), colnames(family_counts)), , drop = FALSE]
  family_counts_subset <- family_counts[, rownames(meta_subset), drop = FALSE]

  if (nrow(family_counts_subset) > 0 && ncol(family_counts_subset) > 0) {
    run_deseq_analysis(family_counts_subset, meta_subset, label_prefix, parsed_title, alpha_val, lfc_val, feature_info = family_superfamily_map)
  } else {
    message(sprintf("[WARN] No data left to analyze for: %s", parsed_title))
  }
}


message("Starting single global DESeq2 analysis for TE loci.")
primary_counts <- merge_step_data_for_file_pattern(opt$input_files_pattern, metadata$sample)

if (is.null(primary_counts) || nrow(primary_counts) == 0) {
  stop("No data found for the primary DESeq2 analysis based on the input pattern. Exiting.")
}

global_res_df <- run_deseq_analysis(
  primary_counts, metadata,
  resolve_label_prefix(opt$input_files_pattern, "TEs"),
  "Global TE Locus Analysis",
  opt$alpha, opt$lfc_threshold,
  write_output_files = FALSE
)

if (is.null(global_res_df)) {
  stop("The global DESeq2 analysis did not produce any results. Cannot proceed with per-step reporting.")
}

message("\n--- Generating Reports for Each Classification Step ---")
all_step_files <- discover_analysis_step_files(opt$in_dir, metadata$sample)

for (step_file_pattern in all_step_files) {
  parsed_title <- parse_step_title(step_file_pattern)
  message(paste("Processing step:", parsed_title))

  step_counts <- merge_step_data_for_file_pattern(step_file_pattern, metadata$sample)
  if (is.null(step_counts) || nrow(step_counts) == 0) {
    message(paste("  No TEs found for step:", parsed_title, "- Skipping."))
    next
  }
  te_ids_for_step <- rownames(step_counts)

  step_res_df <- global_res_df[global_res_df$feature_id %in% te_ids_for_step, ]

  if (nrow(step_res_df) > 0) {
    label_prefix <- resolve_label_prefix(step_file_pattern, "TEs")
    p_col_name <- if ("svalue" %in% colnames(step_res_df)) "svalue" else "padj"
    cutoff_val <- if (p_col_name == "svalue") opt$svalue_cutoff else opt$alpha
    shrinkage_performed <- "svalue" %in% colnames(step_res_df)
    y_lab_text <- if (p_col_name == "svalue") bquote(~-Log[10]~italic(s-value)) else bquote(~-Log[10]~italic(P)[adj])
    x_lab_text <- if (shrinkage_performed) "Shrunken Log2 Fold Change" else "Log2 Fold Change"

    write.csv(step_res_df, file.path(opt$out_dir, paste0(label_prefix, "_DESeq2_results.csv")), row.names = FALSE)
    save_significant_results(step_res_df, label_prefix, cutoff_val, p_col_name, opt$lfc_threshold)
    plot_volcano(step_res_df, label_prefix, parsed_title, cutoff_val, opt$lfc_threshold, p_col_name, x_lab_text, y_lab_text)
  } else {
    message(paste("  No overlapping TEs found in global results for step:", parsed_title, "- Skipping report generation."))
  }
}

message("\n--- Running TE Family-Level Aggregation and Analysis ---")
aggregate_and_run_family_analysis(metadata$sample, metadata, opt$alpha, opt$lfc_threshold)

message("\n--- Pipeline Finished ---")