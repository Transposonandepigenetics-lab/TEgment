#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(rtracklayer)
  library(tools)
})

option_list <- list(
  make_option(c("-m", "--merged_counts_file"), type="character", default=NULL),
  make_option("--telocal_counts_dir", type="character", default=NULL),
  make_option(c("-s", "--samplesheet"), type="character", default=NULL),
  make_option(c("-o", "--output_dir"), type="character", default=NULL),
  make_option("--control_group", type="character", default="control"),
  make_option("--treatment_group", type="character", default="treatment"),
  make_option("--gtf_file", type="character", default=NULL),
  make_option("--analysis_type", type="character", default="genes"),
  make_option("--alpha", type="double", default=0.05, help="Significance level for padj"),
  make_option("--svalue_cutoff", type="double", default=0.01, help="Significance level for s-values"),
  make_option("--lfc_threshold", type="double", default=1.0),
  make_option("--use_lfc_shrinkage", action="store_true", default=FALSE),
  make_option("--min_count_sum_for_filtering", type="integer", default=10),
  make_option("--min_samples_with_min_count", type="integer", default=2),
  make_option("--min_count_per_sample_for_filtering", type="integer", default=10)
)

opt <- parse_args(OptionParser(option_list=option_list))

stopifnot(!is.null(opt$samplesheet), !is.null(opt$output_dir))

analysis_types <- trimws(unlist(strsplit(opt$analysis_type, ",")))

if ("genes" %in% analysis_types && is.null(opt$merged_counts_file))
  stop("--merged_counts_file required for 'genes' analysis")

dir.create(opt$output_dir, showWarnings=FALSE, recursive=TRUE)

samplesheet <- fread(opt$samplesheet)
stopifnot(all(c("sample_id", "group") %in% colnames(samplesheet)))

metadata <- samplesheet[group %in% c(opt$control_group, opt$treatment_group)]
if (nrow(metadata) == 0) stop("No samples found for specified groups")

metadata <- data.frame(
  sample = metadata$sample_id,
  condition = factor(metadata$group, levels = c(opt$control_group, opt$treatment_group)),
  stringsAsFactors = FALSE
)
rownames(metadata) <- metadata$sample

gene_map_data <- NULL
if (!is.null(opt$gtf_file) && file.exists(opt$gtf_file)) {
  gtf <- tryCatch(import(opt$gtf_file), error = function(e) NULL)
  if (!is.null(gtf)) {
    gene_features <- gtf[gtf$type == "gene"]
    if (length(gene_features) > 0) {
      possible_type_cols <- c("gene_type", "gene_biotype", "biotype")
      type_col <- intersect(possible_type_cols, colnames(mcols(gene_features)))[1]
      
      if (is.na(type_col)) {
          mcols(gene_features)$gene_type <- "unknown"
          type_col <- "gene_type"
      }

      gene_map_data <- unique(data.frame(
        gene_id = gene_features$gene_id,
        gene_name = ifelse(is.na(gene_features$gene_name), gene_features$gene_id, gene_features$gene_name),
        gene_type = tolower(ifelse(is.na(mcols(gene_features)[[type_col]]), "unknown", as.character(mcols(gene_features)[[type_col]]))),
        stringsAsFactors = FALSE
      ))
      gene_map_data$gene_id_no_version <- sub("\\..*$", "", gene_map_data$gene_id)
    }
  }
}

build_significance_mask <- function(res_df, p_col_name, p_cutoff_val, lfc_cutoff) {
  if (!p_col_name %in% names(res_df) || !"log2FoldChange" %in% names(res_df)) {
    return(rep(FALSE, nrow(res_df)))
  }

  p_vals <- suppressWarnings(as.numeric(res_df[[p_col_name]]))
  lfc_vals <- suppressWarnings(as.numeric(res_df$log2FoldChange))
  !is.na(p_vals) & !is.na(lfc_vals) & p_vals < p_cutoff_val & abs(lfc_vals) >= lfc_cutoff
}

plot_volcano <- function(res_df, file_prefix, title_text, p_cutoff_val, lfc_cutoff_plot, p_col_name, x_lab, y_lab, config_opts, plot_type = "gene") {
  if (nrow(res_df) == 0 || !p_col_name %in% names(res_df)) return()

  res_df$neg_log10_p <- -log10(res_df[[p_col_name]])
  is_significant <- build_significance_mask(res_df, p_col_name, p_cutoff_val, lfc_cutoff_plot)
  lfc_vals <- suppressWarnings(as.numeric(res_df$log2FoldChange))
  down_regulated <- is_significant & lfc_vals <= -lfc_cutoff_plot
  up_regulated <- is_significant & lfc_vals >= lfc_cutoff_plot

  if (plot_type == "TE" && "gene_name" %in% names(res_df)) {
    res_df$feature_id <- res_df$gene_name
    res_df$family <- sapply(strsplit(as.character(res_df$feature_id), ":"), function(x) if(length(x) > 1) x[[2]] else NA)
    res_df$superfamily <- sapply(strsplit(as.character(res_df$feature_id), ":"), function(x) if(length(x) > 1) tail(x, 1) else 'Unknown')
    
    res_df$color_group <- ifelse(is_significant, as.character(res_df$superfamily), 'Insignificant')
    
    plot_colors <- c(
        'SINE' = '#1f77b4', 'LINE' = '#ff7f0e', 'LTR' = '#2ca02c', 'DNA' = '#d62728',
        'Retroposon' = '#9467bd', 'RNA' = '#8c564b', 'Satellite' = '#e377c2',
        'Simple_repeat' = '#7f7f7f', 'Unknown' = '#bcbd22', 'Insignificant' = '#D3D3D3'
    )
    legend_title <- "TE Superfamily"
    
    sig_res <- res_df[is_significant, ]
    top_indices <- head(order(sig_res[[p_col_name]], -abs(sig_res$log2FoldChange)), 20)
    labels_to_plot <- if(nrow(sig_res) > 0) sig_res[top_indices, "feature_id"] else c()

    res_df$label <- ""
    if(length(labels_to_plot) > 0) {
      rows_to_label <- res_df$feature_id %in% labels_to_plot
      res_df$label[rows_to_label] <- res_df$family[rows_to_label]
    }
  } else {
    if (!"gene_name" %in% names(res_df)) return()
    res_df$color_group <- ifelse(is_significant, "Significant", "Insignificant")
    plot_colors <- c('Significant' = '#d62728', 'Insignificant' = '#D3D3D3')
    legend_title <- "Significance"
    
    sig_res <- res_df[is_significant, ]
    top_indices <- head(order(sig_res[[p_col_name]], -abs(sig_res$log2FoldChange)), 20)
    labels_to_plot <- if(nrow(sig_res) > 0) sig_res[top_indices, "gene_name"] else c()
    
    res_df$label <- ""
    if(length(labels_to_plot) > 0) {
        res_df$label[res_df$gene_name %in% labels_to_plot] <- res_df$gene_name[res_df$gene_name %in% labels_to_plot]
    }
  }

  down_count <- sum(down_regulated, na.rm = TRUE)
  up_count <- sum(up_regulated, na.rm = TRUE)
  plot_subtitle <- paste("DOWN:", down_count, "    ", "UP:", up_count)

  p <- ggplot(res_df, aes(x = log2FoldChange, y = neg_log10_p, color = color_group, label = label)) +
    geom_point(alpha = 0.8, size = 2.0) +
    scale_color_manual(values = plot_colors, name = legend_title) +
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
  ggsave(file.path(config_opts$output_dir, png_filename), plot = p, width = 10, height = 8, units = "in", dpi = 300)
}

generate_deseq_outputs <- function(res_df, analysis_prefix, plot_title, config_opts) {
  if (nrow(res_df) == 0) {
    return()
  }
  
  p_col <- if ("svalue" %in% colnames(res_df)) "svalue" else "padj"
  cutoff <- if (p_col == "svalue") config_opts$svalue_cutoff else config_opts$alpha
  
  shrinkage_performed <- any(grepl("lfcSE", colnames(res_df), fixed = TRUE)) && config_opts$use_lfc_shrinkage
  y_lab_text <- if (p_col == "svalue") bquote(~-Log[10]~italic(s-value)) else bquote(~-Log[10]~italic(P)[adj])
  x_lab_text <- if (shrinkage_performed) "Shrunken Log2 Fold Change" else "Log2 Fold Change"
  
  write.csv(res_df, file.path(config_opts$output_dir, paste0(analysis_prefix, "_DESeq2_results.csv")), row.names = FALSE)
  
  sig_mask <- build_significance_mask(res_df, p_col, cutoff, config_opts$lfc_threshold)
  sig_res <- res_df[sig_mask, , drop = FALSE]
  sig_filename <- paste0(analysis_prefix, "_DESeq2_significant_results_", p_col, "_", gsub("\\.", "", as.character(cutoff)), ".csv")
  write.csv(sig_res, file.path(config_opts$output_dir, sig_filename), row.names = FALSE)
  
  plot_type <- if (grepl("^TE", analysis_prefix, ignore.case = TRUE)) "TE" else "gene"

  plot_volcano(
    res_df = res_df,
    file_prefix = analysis_prefix,
    title_text = paste(plot_title, 'Differential Expression'),
    p_cutoff_val = cutoff,
    lfc_cutoff_plot = config_opts$lfc_threshold,
    p_col_name = p_col,
    x_lab = x_lab_text,
    y_lab = y_lab_text,
    config_opts = config_opts,
    plot_type = plot_type
  )
}

perform_deseq_analysis <- function(dds, analysis_prefix, current_gene_map, config_opts) {
  
  if (nrow(counts(dds)) < 2) {
    write.csv(data.frame(), file.path(config_opts$output_dir, paste0(analysis_prefix, "_DESeq2_results_empty.csv")))
    return(NULL)
  }
  
  dds <- tryCatch(DESeq(dds, quiet = FALSE), error = function(e) {
    saveRDS(dds, file.path(config_opts$output_dir, paste0(analysis_prefix, "_dds_failed.rds")))
    return(NULL)
  })
  
  if (is.null(dds)) return(NULL)
  
  output_dir_normalized <- file.path(config_opts$output_dir, "..", "gene_counts_merged")
  dir.create(output_dir_normalized, showWarnings = FALSE, recursive = TRUE)

  raw_counts <- counts(dds, normalized = FALSE)
  raw_counts_df <- as.data.frame(raw_counts)
  setDT(raw_counts_df, keep.rownames = "feature_id")
  fwrite(raw_counts_df, file.path(output_dir_normalized, paste0(analysis_prefix, "_raw_counts.tsv")), sep = "\t")
  message(paste("Saved raw counts to:", file.path(output_dir_normalized, paste0(analysis_prefix, "_raw_counts.tsv"))))

  cpm_counts <- sweep(raw_counts, 2, colSums(raw_counts) / 1e6, FUN = "/")
  cpm_counts_df <- as.data.frame(cpm_counts)
  setDT(cpm_counts_df, keep.rownames = "feature_id")
  fwrite(cpm_counts_df, file.path(output_dir_normalized, paste0(analysis_prefix, "_CPM_normalized_counts.tsv")), sep = "\t")
  message(paste("Saved CPM normalized counts to:", file.path(output_dir_normalized, paste0(analysis_prefix, "_CPM_normalized_counts.tsv"))))

  mr_counts <- counts(dds, normalized = TRUE)
  mr_counts_df <- as.data.frame(mr_counts)
  setDT(mr_counts_df, keep.rownames = "feature_id")
  fwrite(mr_counts_df, file.path(output_dir_normalized, paste0(analysis_prefix, "_MR_normalized_counts.tsv")), sep = "\t")
  message(paste("Saved MR normalized counts to:", file.path(output_dir_normalized, paste0(analysis_prefix, "_MR_normalized_counts.tsv"))))

  results_name <- paste0("condition_", config_opts$treatment_group, "_vs_", config_opts$control_group)

  res <- results(dds,
                 name = results_name,
                 alpha = config_opts$alpha)
  
  shrinkage_performed <- FALSE
  res_df <- if (config_opts$use_lfc_shrinkage) {
      message(paste("Performing LFC shrinkage with apeglm for", analysis_prefix))
      shrinkage_performed <- TRUE
      res_lfc <- lfcShrink(dds,
                           coef = results_name,
                   type = "apeglm", quiet = TRUE)
      as.data.frame(res_lfc)
  } else {
      as.data.frame(res)
  }
  
  p_col <- if ("svalue" %in% colnames(res_df)) "svalue" else "padj"
  
  if (!is.null(res_df[[p_col]])) {
    res_df <- res_df[order(res_df[[p_col]]), ]
  }
  
  res_df$gene_name <- rownames(res_df)
  
  if (!is.null(current_gene_map)) {
      ids_output_dir <- file.path(config_opts$output_dir, "differential_expression_ids")
      dir.create(ids_output_dir, recursive = TRUE, showWarnings = FALSE)
      
      res_df_ids <- res_df
      ids_output_file <- file.path(ids_output_dir, paste0(analysis_prefix, "_DESeq2_results.csv"))
      write.csv(res_df_ids, ids_output_file, row.names = FALSE)
      
      p_col <- if ("svalue" %in% colnames(res_df_ids)) "svalue" else "padj"
      cutoff <- if (p_col == "svalue") config_opts$svalue_cutoff else config_opts$alpha
      sig_mask_ids <- build_significance_mask(res_df_ids, p_col, cutoff, config_opts$lfc_threshold)
      sig_res_ids <- res_df_ids[sig_mask_ids, , drop = FALSE]
      sig_filename_ids <- paste0(analysis_prefix, "_DESeq2_significant_results_", p_col, "_", gsub("\\.", "", as.character(cutoff)), ".csv")
      write.csv(sig_res_ids, file.path(ids_output_dir, sig_filename_ids), row.names = FALSE)
      
      map_subset <- unique(current_gene_map[, c("gene_name", "gene_id_no_version", "gene_type")])
      res_df <- merge(res_df, map_subset, by="gene_name", all.x = TRUE, sort=FALSE)
      res_df$gene_id <- res_df$gene_id_no_version
      res_df$gene_id_no_version <- NULL
  } else {
      res_df$gene_id <- res_df$gene_name
      res_df$gene_type <- "TE"
      undesired_classes <- c("Satellite", "Unknown", "Simple_repeat", "Low_complexity", "ARTEFACT")
      last_field <- sub(".*:", "", res_df$gene_name)
      keep <- !tolower(last_field) %in% tolower(undesired_classes)
      res_df <- res_df[keep, , drop = FALSE]
  }
  
  final_cols <- c("gene_name", "gene_id", "gene_type", "baseMean", "log2FoldChange", "lfcSE", "stat", p_col)
  res_df <- res_df[, final_cols[final_cols %in% colnames(res_df)]]
  
  generate_deseq_outputs(res_df, analysis_prefix, analysis_prefix, config_opts)

  vsd <- vst(dds, blind = FALSE)
  pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
  percentVar <- round(100 * attr(pca_data, "percentVar"))
  
  pca_plot <- ggplot(pca_data, aes(PC1, PC2, color = condition, label = name)) +
    geom_point(size = 3) + geom_text_repel(size = 3, max.overlaps = Inf) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    labs(title = paste("PCA Plot -", analysis_prefix)) + coord_fixed()
  ggsave(file.path(config_opts$output_dir, paste0(analysis_prefix, "_PCA_plot.png")), pca_plot, width = 7, height = 7)
}

if ("genes" %in% analysis_types) {
  gene_counts_data <- fread(opt$merged_counts_file)
  count_cols <- intersect(colnames(gene_counts_data), metadata$sample)
  stopifnot(length(count_cols) > 0)

  gene_counts_matrix <- as.matrix(gene_counts_data[, ..count_cols])
  rownames(gene_counts_matrix) <- sub("\\..*$", "", gene_counts_data[[1]])
  
  if (!is.null(gene_map_data)) {
      map_idx <- match(rownames(gene_counts_matrix), gene_map_data$gene_id_no_version)
      gene_names_for_rows <- gene_map_data$gene_name[map_idx]
      gene_names_for_rows[is.na(gene_names_for_rows)] <- rownames(gene_counts_matrix)[is.na(gene_names_for_rows)]
      gene_counts_matrix <- rowsum(gene_counts_matrix, group = gene_names_for_rows, reorder = FALSE)
  }

  metadata_genes <- metadata[metadata$sample %in% colnames(gene_counts_matrix),]
  gene_counts_matrix <- gene_counts_matrix[, rownames(metadata_genes), drop = FALSE]

  dds_all <- DESeqDataSetFromMatrix(
      countData = round(gene_counts_matrix),
      colData = metadata_genes,
      design = ~condition
  )

  keep <- rowSums(counts(dds_all)) >= opt$min_count_sum_for_filtering &
          rowSums(counts(dds_all) >= opt$min_count_per_sample_for_filtering) >= opt$min_samples_with_min_count
  dds_all <- dds_all[keep, ]

  if (nrow(dds_all) > 1) {
    dds_analyzed <- tryCatch(DESeq(dds_all, quiet = FALSE), error = function(e) {
        saveRDS(dds_all, file.path(opt$output_dir, "genes_all_dds_failed.rds"))
        return(NULL)
    })

    if (!is.null(dds_analyzed)) {
      
      output_dir_normalized <- file.path(opt$output_dir, "..", "gene_counts_merged")
      dir.create(output_dir_normalized, showWarnings = FALSE, recursive = TRUE)
      
      raw_counts <- counts(dds_analyzed, normalized=FALSE)
      raw_counts_df <- as.data.frame(raw_counts)
      setDT(raw_counts_df, keep.rownames = "gene_name")
      fwrite(raw_counts_df, file.path(output_dir_normalized, "genes_raw_counts_genenames.tsv"), sep="\t")
      message(paste("Saved raw counts with gene names to:", output_dir_normalized))
      
      if (!is.null(gene_map_data)) {
          raw_counts_df_ids <- merge(raw_counts_df, gene_map_data[, c("gene_name", "gene_id")], by="gene_name", all.x=TRUE)
          raw_counts_df_ids$gene_id[is.na(raw_counts_df_ids$gene_id)] <- raw_counts_df_ids$gene_name[is.na(raw_counts_df_ids$gene_id)]
          setcolorder(raw_counts_df_ids, c("gene_id"))
          raw_counts_df_ids[, gene_name := NULL]
          setnames(raw_counts_df_ids, "gene_id", "gene_identifier")
          fwrite(raw_counts_df_ids, file.path(output_dir_normalized, "genes_raw_counts_gene_ids.tsv"), sep="\t")
          message(paste("Saved raw counts with gene IDs to:", output_dir_normalized))
      }
      
      cpm_counts <- sweep(raw_counts, 2, colSums(raw_counts) / 1e6, FUN = "/")
      cpm_counts_df <- as.data.frame(cpm_counts)
      setDT(cpm_counts_df, keep.rownames = "gene_name")
      fwrite(cpm_counts_df, file.path(output_dir_normalized, "genes_CPM_normalized_counts_genenames.tsv"), sep="\t")
      message(paste("Saved CPM normalized counts with gene names to:", output_dir_normalized))
      
      if (!is.null(gene_map_data)) {
          cpm_counts_df_ids <- merge(cpm_counts_df, gene_map_data[, c("gene_name", "gene_id")], by="gene_name", all.x=TRUE)
          cpm_counts_df_ids$gene_id[is.na(cpm_counts_df_ids$gene_id)] <- cpm_counts_df_ids$gene_name[is.na(cpm_counts_df_ids$gene_id)]
          setcolorder(cpm_counts_df_ids, c("gene_id"))
          cpm_counts_df_ids[, gene_name := NULL]
          setnames(cpm_counts_df_ids, "gene_id", "gene_identifier")
          fwrite(cpm_counts_df_ids, file.path(output_dir_normalized, "genes_CPM_normalized_counts_gene_ids.tsv"), sep="\t")
          message(paste("Saved CPM normalized counts with gene IDs to:", output_dir_normalized))
      }
      
      normalized_counts <- counts(dds_analyzed, normalized=TRUE)
      normalized_counts_df <- as.data.frame(normalized_counts)
      setDT(normalized_counts_df, keep.rownames = "gene_name")
      fwrite(normalized_counts_df, file.path(output_dir_normalized, "genes_MR_normalized_counts_genenames.tsv"), sep="\t")
      message(paste("Saved MR normalized counts with gene names to:", output_dir_normalized))

      if (!is.null(gene_map_data)) {
          normalized_counts_df_ids <- merge(normalized_counts_df, gene_map_data[, c("gene_name", "gene_id")], by="gene_name", all.x=TRUE)
          normalized_counts_df_ids$gene_id[is.na(normalized_counts_df_ids$gene_id)] <- normalized_counts_df_ids$gene_name[is.na(normalized_counts_df_ids$gene_id)]
          setcolorder(normalized_counts_df_ids, c("gene_id"))
          normalized_counts_df_ids[, gene_name := NULL]
          setnames(normalized_counts_df_ids, "gene_id", "gene_identifier")
          fwrite(normalized_counts_df_ids, file.path(output_dir_normalized, "genes_MR_normalized_counts_gene_ids.tsv"), sep="\t")
          message(paste("Saved MR normalized counts with gene IDs to:", output_dir_normalized))
      }

      results_name <- paste0("condition_", opt$treatment_group, "_vs_", opt$control_group)
    res <- results(dds_analyzed, name = results_name, alpha = opt$alpha)
      
    res_df_all <- if (opt$use_lfc_shrinkage) {
          message("Performing LFC shrinkage with apeglm for all genes")
      lfcShrink(dds_analyzed, coef = results_name, type = "apeglm", quiet = TRUE)
      } else {
          as.data.frame(res)
      }
      res_df_all <- as.data.frame(res_df_all)
      res_df_all$gene_name <- rownames(res_df_all)
      
      if (!is.null(gene_map_data)) {
          ids_output_dir <- file.path(opt$output_dir, "differential_expression_ids")
          dir.create(ids_output_dir, recursive = TRUE, showWarnings = FALSE)
          
          map_subset_full <- unique(gene_map_data[, c("gene_name", "gene_id", "gene_type")])
          res_df_all_with_ids <- merge(res_df_all, map_subset_full, by = "gene_name", all.x = TRUE, sort = FALSE)
          
          res_df_ids_all <- res_df_all_with_ids
          res_df_ids_all$gene_name <- ifelse(!is.na(res_df_ids_all$gene_id), res_df_ids_all$gene_id, res_df_ids_all$gene_name)
          res_df_ids_all$gene_id <- NULL
          
          p_col <- if ("svalue" %in% colnames(res_df_ids_all)) "svalue" else "padj"
          cutoff <- if (p_col == "svalue") opt$svalue_cutoff else opt$alpha
          
          write.csv(res_df_ids_all, file.path(ids_output_dir, "genes_all_DESeq2_results.csv"), row.names = FALSE)
            sig_mask_ids <- build_significance_mask(res_df_ids_all, p_col, cutoff, opt$lfc_threshold)
            sig_res_ids <- res_df_ids_all[sig_mask_ids, , drop = FALSE]
          sig_filename_ids <- paste0("genes_all_DESeq2_significant_results_", p_col, "_", gsub("\\.", "", as.character(cutoff)), ".csv")
          write.csv(sig_res_ids, file.path(ids_output_dir, sig_filename_ids), row.names = FALSE)
          
          pc_df_ids <- res_df_ids_all[!is.na(res_df_ids_all$gene_type) & res_df_ids_all$gene_type == "protein_coding",]
          if(nrow(pc_df_ids) > 0) {
              write.csv(pc_df_ids, file.path(ids_output_dir, "genes_protein_coding_DESeq2_results.csv"), row.names = FALSE)
              sig_mask_pc_ids <- build_significance_mask(pc_df_ids, p_col, cutoff, opt$lfc_threshold)
              sig_pc_ids <- pc_df_ids[sig_mask_pc_ids, , drop = FALSE]
              sig_filename_pc_ids <- paste0("genes_protein_coding_DESeq2_significant_results_", p_col, "_", gsub("\\.", "", as.character(cutoff)), ".csv")
              write.csv(sig_pc_ids, file.path(ids_output_dir, sig_filename_pc_ids), row.names = FALSE)
          }
          
          lncrna_types <- c("lncrna", "lincrna", "antisense", "sense_intronic", "sense_overlapping", "macro_lncrna", "bidirectional_promoter_lncrna")
          lnc_filter_pattern <- paste(lncrna_types, collapse = "|")
          lnc_df_ids <- res_df_ids_all[!is.na(res_df_ids_all$gene_type) & grepl(lnc_filter_pattern, res_df_ids_all$gene_type),]
          if(nrow(lnc_df_ids) > 0) {
              write.csv(lnc_df_ids, file.path(ids_output_dir, "genes_lncrna_DESeq2_results.csv"), row.names = FALSE)
              sig_mask_lnc_ids <- build_significance_mask(lnc_df_ids, p_col, cutoff, opt$lfc_threshold)
              sig_lnc_ids <- lnc_df_ids[sig_mask_lnc_ids, , drop = FALSE]
              sig_filename_lnc_ids <- paste0("genes_lncrna_DESeq2_significant_results_", p_col, "_", gsub("\\.", "", as.character(cutoff)), ".csv")
              write.csv(sig_lnc_ids, file.path(ids_output_dir, sig_filename_lnc_ids), row.names = FALSE)
          }
          
          map_subset <- unique(gene_map_data[, c("gene_name", "gene_type")])
          res_df_all <- merge(res_df_all, map_subset, by = "gene_name", all.x = TRUE, sort = FALSE)
      } else {
          res_df_all$gene_type <- "unknown"
      }

      generate_deseq_outputs(res_df_all, "genes_all", "All Genes", opt)
      
      vsd <- vst(dds_analyzed, blind = FALSE)
      pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
      percentVar <- round(100 * attr(pca_data, "percentVar"))
      pca_plot <- ggplot(pca_data, aes(PC1, PC2, color = condition, label = name)) +
          geom_point(size = 3) + geom_text_repel(size = 3, max.overlaps = Inf) +
          xlab(paste0("PC1: ", percentVar[1], "% variance")) +
          ylab(paste0("PC2: ", percentVar[2], "% variance")) +
          labs(title = "PCA Plot - All Genes") + coord_fixed()
      ggsave(file.path(opt$output_dir, "genes_all_PCA_plot.png"), pca_plot, width = 7, height = 7)

      if (!is.null(gene_map_data)) {
          pc_df <- res_df_all[!is.na(res_df_all$gene_type) & res_df_all$gene_type == "protein_coding",]
          if(nrow(pc_df) > 0) generate_deseq_outputs(pc_df, "genes_protein_coding", "Protein-Coding Genes", opt)
          
          lncrna_types <- c("lncrna", "lincrna", "antisense", "sense_intronic", "sense_overlapping", "macro_lncrna", "bidirectional_promoter_lncrna")
          lnc_filter_pattern <- paste(lncrna_types, collapse = "|")
          lnc_df <- res_df_all[!is.na(res_df_all$gene_type) & grepl(lnc_filter_pattern, res_df_all$gene_type),]
          if(nrow(lnc_df) > 0) generate_deseq_outputs(lnc_df, "genes_lncrna", "lncRNA Genes", opt)
      }
    }
  }
}


message(paste("All requested DESeq2 analyses completed. Results in:", opt$output_dir))