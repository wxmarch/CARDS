required_packages <- c(
  "data.table",
  "dplyr",
  "ggplot2",
  "pheatmap",
  "limma",
  "ggprism"
)

invisible(lapply(required_packages, library, character.only = TRUE))

# Run this script from the project root so that relative paths resolve correctly.

# Analysis switches
use_best_samples <- TRUE
use_uniprot_kb <- FALSE
drop_mild_group <- FALSE
drop_bad_samples <- FALSE
draw_pca <- TRUE
run_deg <- TRUE
draw_volcano <- TRUE
draw_heatmap <- TRUE

# Analysis parameters
best_samples <- c(
  "pat5", "pat753", "pat15", "pat29", "pat751", "pat678",
  "pat2", "pat19", "pat20", "pat18", "pat3", "pat28"
)
bad_samples <- c("pat12", "pat744")
target_genes <- c("S100A8", "S100A9", "MMP9")
logfc_cutoff <- 1
padj_cutoff <- 0.05

get_gene_column <- function(df) {
  candidate_columns <- c("gene.name", "gene_name", "gene name")
  matched_column <- candidate_columns[candidate_columns %in% colnames(df)][1]

  if (is.na(matched_column)) {
    stop("Cannot find a gene name column in exprMatrix.txt.")
  }

  matched_column
}

add_gene_annotation <- function(deg_table, gene_lookup) {
  deg_table %>%
    mutate(
      Accession = rownames(.),
      gene = unname(gene_lookup[rownames(.)])
    )
}

build_contrast_definitions <- function(group_levels) {
  contrast_definitions <- character(0)

  if (all(c("severe", "ctrl") %in% group_levels)) {
    contrast_definitions["severe_vs_ctrl"] <- "severe - ctrl"
  }

  if (all(c("mild", "ctrl") %in% group_levels)) {
    contrast_definitions["mild_vs_ctrl"] <- "mild - ctrl"
  }

  if (all(c("severe", "mild") %in% group_levels)) {
    contrast_definitions["severe_vs_mild"] <- "severe - mild"
  }

  contrast_definitions
}

expr_data <- data.frame(fread("exprMatrix.txt"))
group_data <- data.frame(fread("group.txt"))
gene_column <- get_gene_column(expr_data)

if (use_best_samples) {
  expr_data <- expr_data[, c("Accession", gene_column, best_samples), drop = FALSE]
  group_data <- group_data[group_data$sampleid %in% best_samples, , drop = FALSE]
  group_data <- group_data[match(best_samples, group_data$sampleid), , drop = FALSE]
}

if (use_uniprot_kb) {
  if (!file.exists("idmapping.tsv")) {
    stop("idmapping.tsv is required when use_uniprot_kb is TRUE.")
  }

  id_map <- data.frame(fread("idmapping.tsv"))
  expr_data <- merge(
    id_map,
    expr_data,
    by.x = "From",
    by.y = "Accession",
    all.x = TRUE
  )[, -3]
  expr_data <- expr_data[!duplicated(expr_data), , drop = FALSE]
  colnames(expr_data)[1:2] <- c("Accession", gene_column)
}

if (drop_mild_group) {
  group_data <- group_data[group_data$group != "mild", , drop = FALSE]
}

if (drop_bad_samples) {
  group_data <- group_data[group_data$group != "mild", , drop = FALSE]
  group_data <- group_data[!(group_data$sampleid %in% bad_samples), , drop = FALSE]
}

sample_columns <- intersect(group_data$sampleid, colnames(expr_data))
group_data <- group_data[group_data$sampleid %in% sample_columns, , drop = FALSE]
group_data <- group_data[match(sample_columns, group_data$sampleid), , drop = FALSE]
expr_data <- expr_data[, c("Accession", gene_column, sample_columns), drop = FALSE]

group_label <- paste(unique(group_data$group), collapse = ".")
if (drop_bad_samples) {
  group_label <- paste(group_label, "deleted", sep = ".")
}

output_dir <- if (use_best_samples) {
  file.path("analyze result", "best")
} else {
  "analyze result"
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
message("Groups in analysis: ", group_label)

# Build the expression matrix, remove incomplete rows, and apply log2 transform.
expr_matrix <- expr_data[, sample_columns, drop = FALSE]
rownames(expr_matrix) <- expr_data$Accession
expr_matrix <- na.omit(expr_matrix)
expr_matrix_log <- log2(expr_matrix + 1)

stopifnot(identical(colnames(expr_matrix_log), group_data$sampleid))

if (draw_pca) {
  # Apply the same standardization strategy as the original script:
  # sample-wise scaling followed by gene-wise centering.
  pca_input <- scale(expr_matrix_log)
  pca_input <- t(scale(t(pca_input), center = TRUE, scale = FALSE))

  pca_result <- prcomp(t(pca_input), center = FALSE, scale. = FALSE)
  pca_scores <- as.data.frame(pca_result$x[, 1:2, drop = FALSE])
  pca_scores$group <- group_data$group
  pca_scores$sampleid <- rownames(pca_scores)
  pca_var <- summary(pca_result)$importance["Proportion of Variance", 1:2] * 100
  palette_colors <- if (length(unique(group_data$group)) <= 2) {
    c("#00AFBB", "#FC4E07")
  } else {
    c("#00AFBB", "#E7B800", "#FC4E07")
  }

  pca_plot <- ggplot(
    pca_scores,
    aes(x = PC1, y = PC2, color = group)
  ) +
    geom_point(size = 3) +
    geom_text(aes(label = sampleid), vjust = -0.8, size = 3.5, show.legend = FALSE) +
    scale_color_manual(values = palette_colors) +
    labs(
      x = sprintf("PC1 (%.1f%%)", pca_var[1]),
      y = sprintf("PC2 (%.1f%%)", pca_var[2]),
      color = NULL
    ) +
    theme_bw() +
    theme(
      text = element_text(size = 14, face = "plain", color = "black"),
      axis.title = element_text(size = 16, face = "plain", color = "black"),
      axis.text = element_text(size = 14, face = "plain", color = "black"),
      legend.title = element_text(size = 16, face = "plain", color = "black"),
      legend.text = element_text(size = 14, face = "plain", color = "black"),
      legend.background = element_blank(),
      legend.position = c(0.9, 0.1)
    )

  if (length(unique(pca_scores$group)) > 1) {
    pca_plot <- pca_plot +
      stat_ellipse(
        aes(group = group),
        level = 0.8,
        linewidth = 0.8,
        show.legend = FALSE
      )
  }

  ggsave(
    filename = file.path(output_dir, paste("01.PCA_0.8", group_label, "label.pdf", sep = "_")),
    plot = pca_plot,
    width = 8,
    height = 6
  )
}

deg_results <- list()

if (run_deg) {
  # limma expects log-transformed expression values.
  design <- model.matrix(~ 0 + group, data = group_data)
  colnames(design) <- levels(factor(group_data$group))
  contrast_definitions <- build_contrast_definitions(colnames(design))

  if (!length(contrast_definitions)) {
    stop("No supported contrasts can be built from the current group labels.")
  }

  fit <- lmFit(expr_matrix_log, design)
  contrast_matrix <- do.call(
    makeContrasts,
    c(as.list(contrast_definitions), list(levels = design))
  )
  fit2 <- eBayes(contrasts.fit(fit, contrast_matrix))

  gene_lookup <- setNames(expr_data[[gene_column]], expr_data$Accession)
  deg_results <- lapply(names(contrast_definitions), function(contrast_name) {
    add_gene_annotation(
      topTable(fit2, coef = contrast_name, adjust.method = "BH", number = Inf),
      gene_lookup = gene_lookup
    )
  })
  names(deg_results) <- names(contrast_definitions)

  for (contrast_name in names(deg_results)) {
    suffix <- if (use_best_samples) "_best" else ""
    write.csv(
      deg_results[[contrast_name]],
      file = file.path(output_dir, paste0("02.deg_", contrast_name, suffix, ".csv")),
      row.names = FALSE
    )

    message(contrast_name, " target genes:")
    print(deg_results[[contrast_name]][deg_results[[contrast_name]]$gene %in% target_genes, , drop = FALSE])
  }
}

if (draw_volcano && length(deg_results)) {
  for (contrast_name in names(deg_results)) {
    contrast_data <- deg_results[[contrast_name]]
    contrast_data$adj.P.Val.log <- -log10(pmax(contrast_data$adj.P.Val, .Machine$double.xmin))
    contrast_data$DEG <- ifelse(
      contrast_data$adj.P.Val < padj_cutoff & contrast_data$logFC > logfc_cutoff,
      "Up-regulated",
      ifelse(
        contrast_data$adj.P.Val < padj_cutoff & contrast_data$logFC < -logfc_cutoff,
        "Down-regulated",
        "Not Significant"
      )
    )

    volcano_plot <- ggplot(
      contrast_data,
      aes(x = logFC, y = adj.P.Val.log, colour = factor(DEG))
    ) +
      geom_point(alpha = 0.8, size = 3.5) +
      scale_color_manual(values = c("#546de5", "#d2dae2", "#ff4757")) +
      coord_cartesian(xlim = c(-3, 7)) +
      geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), lty = 4, col = "black", lwd = 0.8) +
      geom_hline(yintercept = -log10(padj_cutoff), lty = 4, col = "black", lwd = 0.8) +
      labs(x = "log2(fold change)", y = "-log10(adj.P.Val)", colour = NULL) +
      theme(plot.title = element_text(hjust = 0.5), legend.position = "right") +
      theme_prism(border = TRUE)

    ggsave(
      filename = file.path(
        output_dir,
        paste("03.volcano", contrast_name, logfc_cutoff, padj_cutoff, "best.pdf", sep = "_")
      ),
      plot = volcano_plot,
      width = 8,
      height = 6
    )

    labelled_plot <- volcano_plot +
      geom_text(
        data = contrast_data %>% filter(gene %in% target_genes),
        aes(label = gene),
        vjust = 1,
        hjust = 0.5,
        size = 4,
        color = "black",
        fontface = "bold",
        check_overlap = TRUE
      )

    ggsave(
      filename = file.path(
        output_dir,
        paste("03.volcano", contrast_name, logfc_cutoff, padj_cutoff, "targetgene_best.pdf", sep = "_")
      ),
      plot = labelled_plot,
      width = 8,
      height = 6
    )
  }
}

significant_deg_results <- lapply(deg_results, function(df) {
  df[abs(df$logFC) > logfc_cutoff & df$adj.P.Val < padj_cutoff, , drop = FALSE]
})

if (draw_heatmap && length(significant_deg_results)) {
  # Row-wise z-score normalization makes expression patterns comparable across proteins.
  heat_matrix <- t(scale(t(expr_matrix_log))) %>% as.matrix()
  heat_matrix[heat_matrix > 2] <- 2
  heat_matrix[heat_matrix < -2] <- -2

  stopifnot(identical(colnames(heat_matrix), group_data$sampleid))
  group_info <- data.frame(Group = group_data$group, row.names = group_data$sampleid)

  for (contrast_name in names(significant_deg_results)) {
    deg_sig <- significant_deg_results[[contrast_name]]
    heat_genes <- intersect(deg_sig$Accession, rownames(heat_matrix))

    if (!length(heat_genes)) {
      message("Skip heatmap for ", contrast_name, ": no significant proteins passed the cutoff.")
      next
    }

    heat_data <- heat_matrix[heat_genes, , drop = FALSE]
    heatmap_plot <- pheatmap(
      heat_data,
      annotation_col = group_info,
      color = colorRampPalette(c("blue", "white", "red"))(50),
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      treeheight_row = 0,
      treeheight_col = 0,
      show_rownames = TRUE,
      show_colnames = TRUE,
      fontsize_col = 10,
      main = "Protein Expression Heatmap",
      silent = TRUE
    )

    pdf(
      file = file.path(
        output_dir,
        paste("04.heatmap_deg", contrast_name, "expr", group_label, logfc_cutoff, padj_cutoff, "proteinname.best.pdf", sep = "_")
      ),
      width = 5,
      height = max(6, nrow(heat_data) * 0.18)
    )
    grid::grid.newpage()
    grid::grid.draw(heatmap_plot$gtable)
    dev.off()
  }
}

if ("severe_vs_ctrl" %in% names(deg_results)) {
  print(deg_results[["severe_vs_ctrl"]][deg_results[["severe_vs_ctrl"]]$gene %in% target_genes, , drop = FALSE])
}
