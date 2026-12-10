# ============================================================================
# LIVER CANCER TRANSCRIPTOMICS AND CANDIDATE BIOMARKER DISCOVERY
# Dataset: GSE77314 | Beginner-friendly, complete R workflow
# ============================================================================
# HOW TO USE:
# 1. Open RStudio and create a project in a dedicated, writable folder.
# 2. Open this script and click Source, or run sections in order with Cmd+Enter.
# 3. Select the two original Excel workbooks when prompted.
# 4. Allow internet access for package installation, KEGG and STRING downloads.
# 5. Review the CSV tables and PNG figures in the generated output folders.
#
# R basics: <- assigns a value; c() combines values; # starts a comment.
# %>% passes the preceding result into the next operation.
# A data.frame is a table; a matrix contains values of one common type.
# stopifnot() stops execution when an essential assumption fails.
# CSV is a portable table; RDS preserves an R object for later use.
#
# Scientific scope: processed expression, not raw FASTQ analysis. Expression
# units and the repeated limits 0.026 and 86 are not yet verified. Differences
# are in original units, not log2 fold changes. Published direction comparison
# is provisional. STRING edges are functional associations, not necessarily
# physical interactions. Candidate tests reuse the discovery cohort.
# Independent validation (e.g. TCGA-LIHC) is not performed by this script.
# Database updates can change results. Existing output files may be replaced.

# ============================================================================
# SECTION 01 | INSTALL AND LOAD PACKAGES
# ============================================================================

# CRAN supplies general R tools; Bioconductor supplies genomics tools.
# Install only missing packages to avoid unnecessary downloads and updates.
cran_packages <- c(
  "readxl", "dplyr", "ggplot2", "ggrepel", "pheatmap",
  "igraph", "stringr", "png", "BiocManager"
)

missing_cran <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_cran) > 0) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

bioc_packages <- c(
  "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "enrichplot", "STRINGdb"
)

missing_bioc <- bioc_packages[
  !vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

# Load packages so their functions are available in this R session.
for (pkg in c(setdiff(cran_packages, "BiocManager"), bioc_packages)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package installation failed: ", pkg)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

# Display figures in RStudio as well as saving them to disk.
# Set FALSE if you want faster, file-only execution.
SHOW_PLOTS <- TRUE

# Close leftover file devices before starting a new analysis.
grDevices::graphics.off()

save_and_show_plot <- function(filename, plot, ...) {

  # Save first so a display problem cannot prevent the PNG from being written.
  ggplot2::ggsave(filename = filename, plot = plot, ...)
  message("Plot saved: ", normalizePath(filename))

  # Explicit printing is needed when running a script with Source.
  if (SHOW_PLOTS) {
    tryCatch(print(plot), error = function(e) {
      warning("Plot saved, but display failed: ", conditionMessage(e))
    })
  }

  invisible(plot)
}

# All relative output paths are inside the current working directory.
message("Working directory: ", getwd())

# ============================================================================
# SECTION 02 | INPUT FILES AND QUALITY CONTROL
# ============================================================================
# Read the processed expression matrix and reference DEG workbook. Check
# sample pairing, missing values and constant features.

# Use the original output names so intermediate files remain compatible.
for (folder in c("GSE77314_Plots", "GSE77314_Module_Enrichment", "GSE77314_Biomarker_Results", "GSE77314_Sensitivity_Results")) dir.create(folder, showWarnings = FALSE, recursive = TRUE)
# Input setup: use repository files when available; otherwise select them once.
dir.create("data", showWarnings = FALSE)
prepare_input <- function(destination, prompt, sheet, required_columns) {
  if (!file.exists(destination)) {
    message(prompt)
    selected <- file.choose()
    if (!grepl("\\.xlsx$", selected, ignore.case = TRUE)) {
      stop("Please select an .xlsx workbook.")
    }
    preview <- readxl::read_excel(selected, sheet = sheet, n_max = 0)
    if (!all(required_columns %in% names(preview))) {
      stop("Incorrect workbook selected: ", selected)
    }
    if (!file.copy(selected, destination, overwrite = FALSE)) {
      stop("Could not copy workbook to ", destination)
    }
  }
  preview <- readxl::read_excel(destination, sheet = sheet, n_max = 0)
  if (!all(required_columns %in% names(preview))) {
    stop("Incorrect input workbook: ", destination)
  }
  message("Input verified: ", destination)
}
prepare_input("data/GSE77314_expression.xlsx",
              "Select the original expression workbook containing Sheet5.",
              "Sheet5", c("gene_short_name"))
prepare_input("data/GSE77314_published_DEG.xlsx",
              "Select the published differential expression workbook.",
              1, c("gene", "significant", "log2(fold_change)"))

set.seed(123)

# Import processed expression and published comparison tables.
expression_data <- readxl::read_excel("data/GSE77314_expression.xlsx", sheet = "Sheet5")
published_deg <- readxl::read_excel("data/GSE77314_published_DEG.xlsx", sheet = 1)
stopifnot(names(expression_data)[1] == "gene_short_name")
sample_names <- names(expression_data)[-1]
stopifnot(all(grepl("^S[0-9]+[NT]$", sample_names)))
metadata <- data.frame(Sample = sample_names, Patient = sub("[NT]$", "", sample_names),
  Condition = ifelse(grepl("N$", sample_names), "Non_Tumor", "Tumor"))
stopifnot(nrow(metadata) == 100, length(unique(metadata$Patient)) == 50,
  all(table(metadata$Patient, metadata$Condition) == 1))
expression_matrix <- as.matrix(expression_data[, -1])
stopifnot(is.numeric(expression_matrix), all(is.finite(expression_matrix)))
gene_annotation <- data.frame(Feature_ID = sprintf("Feature_%05d", seq_len(nrow(expression_data))),
  Gene_Name = expression_data$gene_short_name)
rownames(expression_matrix) <- gene_annotation$Feature_ID
gene_variance <- apply(expression_matrix, 1, var)
clean_matrix <- expression_matrix[gene_variance > 0, , drop = FALSE]
duplicate_genes <- expression_data %>% dplyr::count(gene_short_name, sort = TRUE) %>% dplyr::filter(n > 1)
write.csv(duplicate_genes, "Duplicate_Gene_Names.csv", row.names = FALSE)
write.csv(metadata, "Sample_Metadata.csv", row.names = FALSE)
sample_qc <- data.frame(
  Sample = colnames(expression_matrix),
  Median = apply(expression_matrix, 2, median),
  Mean = colMeans(expression_matrix),
  SD = apply(expression_matrix, 2, sd),
  Maximum_86 = colSums(expression_matrix == 86),
  Minimum_0026 = colSums(expression_matrix == 0.026)
)

write.csv(sample_qc, "Sample_QC.csv", row.names = FALSE)
png("GSE77314_Plots/00_Expression_Distribution.png", width = 1800, height = 1200, res = 150)
hist(as.vector(expression_matrix), breaks = 100, col = "steelblue", main = "Expression distribution", xlab = "Expression values")
dev.off()

# Show the same histogram in RStudio after closing the PNG device.
if (SHOW_PLOTS) {
  hist(as.vector(expression_matrix), breaks = 100, col = "steelblue",
       main = "Expression distribution", xlab = "Expression values")
}

# ============================================================================
# SECTION 03 | PRINCIPAL COMPONENT ANALYSIS
# ============================================================================
# PCA summarizes expression variation without using condition labels to fit
# the components. The sensitivity check excludes boundary-containing rows
# only temporarily.

# Verify sample order

stopifnot(
  identical(colnames(clean_matrix), metadata$Sample)
)

# Perform exploratory PCA

pca_result <- prcomp(
  t(clean_matrix),
  center = TRUE,
  scale. = FALSE
)

# Calculate explained variance

variance_explained <-
  pca_result$sdev^2 / sum(pca_result$sdev^2) * 100

head(variance_explained)

# Create PCA dataframe

pca_data <- data.frame(
  Sample = metadata$Sample,
  Patient = metadata$Patient,
  Condition = metadata$Condition,
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2]
)

# Plot PCA

pca_plot <- ggplot(pca_data, aes(
  x = PC1,
  y = PC2,
  color = Condition
)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = c(
    "Non_Tumor" = "steelblue",
    "Tumor" = "tomato"
  )) +
  labs(
    title = "PCA of Liver Cancer Samples",
    subtitle = "GSE77314",
    x = paste0("PC1 (",
               round(variance_explained[1], 2), "%)"),
    y = paste0("PC2 (",
               round(variance_explained[2], 2), "%)")
  ) +
  theme_bw()

save_and_show_plot(
  "GSE77314_Plots/00_PCA_Plot.png", plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)
# Exclude rows containing unusual boundary values
# For sensitivity analysis only

keep_rows <- gene_variance > 0 &
  rowSums(expression_matrix == 86) == 0 &
  rowSums(expression_matrix == 0.026) == 0

sensitivity_matrix <- expression_matrix[
  keep_rows,
]

dim(sensitivity_matrix)

pca_sensitivity <- prcomp(
  t(sensitivity_matrix),
  center = TRUE,
  scale. = FALSE
)

sensitivity_data <- data.frame(
  PC1 = pca_sensitivity$x[, 1],
  PC2 = pca_sensitivity$x[, 2],
  Condition = metadata$Condition
)

sensitivity_plot <- ggplot(sensitivity_data, aes(
  x = PC1,
  y = PC2,
  color = Condition
)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = c(
    "Non_Tumor" = "steelblue",
    "Tumor" = "tomato"
  )) +
  labs(
    title = "PCA Sensitivity Analysis",
    subtitle = "Excluding boundary-value features"
  ) +
  theme_bw()

# Calculate explained variance

sensitivity_variance <-
  pca_sensitivity$sdev^2 /
  sum(pca_sensitivity$sdev^2) * 100

round(sensitivity_variance[1:5], 2)

save_and_show_plot("GSE77314_Plots/00_PCA_Sensitivity.png", plot = sensitivity_plot, width = 8, height = 6, dpi = 300)


# ============================================================================
# SECTION 04 | PAIRED DIFFERENTIAL EXPRESSION
# ============================================================================
# Compare tumor with matched non-tumor tissue using paired Wilcoxon tests.
# BH correction addresses multiple testing; median paired differences show
# direction.

# Exploratory Paired Differential Expression
# Dataset: GSE77314

# 1. Verify sample metadata

stopifnot(
  identical(colnames(expression_matrix),
            metadata$Sample)
)

stopifnot(
  all(table(metadata$Patient,
            metadata$Condition) == 1)
)

# 2. Identify tumor and non-tumor samples

normal_samples <- metadata[
  metadata$Condition == "Non_Tumor", ]

tumor_samples <- metadata[
  metadata$Condition == "Tumor", ]

# 3. Arrange samples by patient

normal_samples <- normal_samples[
  order(normal_samples$Patient), ]

tumor_samples <- tumor_samples[
  order(tumor_samples$Patient), ]

# 4. Verify correct patient pairing

stopifnot(
  identical(normal_samples$Patient,
            tumor_samples$Patient)
)

# 5. Remove constant expression features

analysis_matrix <- expression_matrix[
  gene_variance > 0, , drop = FALSE
]

# 6. Separate expression matrices

normal_matrix <- analysis_matrix[
  , normal_samples$Sample
]

tumor_matrix <- analysis_matrix[
  , tumor_samples$Sample
]

# 7. Calculate median paired differences

median_difference <- apply(
  tumor_matrix - normal_matrix,
  1,
  median
)

# 8. Perform paired Wilcoxon test

p_values <- sapply(
  seq_len(nrow(analysis_matrix)),
  function(i) {

    differences <- tumor_matrix[i, ] -
      normal_matrix[i, ]

    if (all(differences == 0)) {
      return(1)
    }

    wilcox.test(
      tumor_matrix[i, ],
      normal_matrix[i, ],
      paired = TRUE,
      exact = FALSE
    )$p.value
  }
)

# 9. Adjust p-values using BH correction

adjusted_p <- p.adjust(
  p_values,
  method = "BH"
)

# 10. Create results table

deg_results <- data.frame(
  Feature_ID = rownames(analysis_matrix),
  Gene_Name = gene_annotation$Gene_Name[
    match(
      rownames(analysis_matrix),
      gene_annotation$Feature_ID
    )
  ],
  Median_Normal = apply(
    normal_matrix, 1, median
  ),
  Median_Tumor = apply(
    tumor_matrix, 1, median
  ),
  Median_Difference = median_difference,
  P_Value = p_values,
  Adjusted_P_Value = adjusted_p
)

# 11. Classify expression differences

deg_results$Status <- ifelse(
  deg_results$Adjusted_P_Value < 0.05 &
    deg_results$Median_Difference > 0,
  "Higher_in_Tumor",
  ifelse(
    deg_results$Adjusted_P_Value < 0.05 &
      deg_results$Median_Difference < 0,
    "Lower_in_Tumor",
    "Unclassified"
  )
)

# 12. Sort results by adjusted p-value

deg_results <- deg_results[
  order(deg_results$Adjusted_P_Value), ]


dim(deg_results)

table(deg_results$Status)

head(deg_results, 10)


# 15. Export results

write.csv(
  deg_results,
  "04_Exploratory_Paired_DEG_Results.csv",
  row.names = FALSE
)

# ============================================================================
# SECTION 05 | PUBLISHED RESULTS COMPARISON
# ============================================================================
# Compare gene symbols and directions with the published list. This is not
# independent validation.

# Validation Against Published DEG Results
# Dataset: GSE77314

# 1. Extract statistically significant features

significant_features <- deg_results %>%
  dplyr::filter(Adjusted_P_Value < 0.05)

# 2. Count significant features

cat("\nTotal statistically significant features:\n")
print(nrow(significant_features))

# 3. Check significant features with zero
# median paired difference

cat("\nSignificant features with zero median difference:\n")
print(sum(significant_features$Median_Difference == 0))

# 4. Extract significant directional features

significant_deg <- significant_features %>%
  dplyr::filter(Status %in% c(
    "Higher_in_Tumor",
    "Lower_in_Tumor"
  ))

# 5. Count unique significant gene names

our_deg_genes <- unique(significant_deg$Gene_Name)

cat("\nOur unique significant gene names:\n")
print(length(our_deg_genes))

# 6. Extract published significant gene names

published_deg_genes <- unique(
  published_deg$gene[
    published_deg$significant == "yes"
  ]
)

cat("\nPublished significant gene names:\n")
print(length(published_deg_genes))

# 7. Identify overlapping gene names

overlapping_genes <- intersect(
  our_deg_genes,
  published_deg_genes
)

cat("\nOverlapping significant gene names:\n")
print(length(overlapping_genes))

# 8. Identify gene names unique to our analysis

our_only_genes <- setdiff(
  our_deg_genes,
  published_deg_genes
)

cat("\nGene names significant only in our analysis:\n")
print(length(our_only_genes))

# 9. Identify gene names unique to published list

published_only_genes <- setdiff(
  published_deg_genes,
  our_deg_genes
)

cat("\nPublished significant names not recovered:\n")
print(length(published_only_genes))

# 10. Calculate published gene recovery percentage

recovery_percentage <- round(
  length(overlapping_genes) /
    length(published_deg_genes) * 100,
  2
)

cat("\nPublished gene recovery percentage:\n")
print(recovery_percentage)

# 11. Calculate overlap relative to our results

overlap_percentage <- round(
  length(overlapping_genes) /
    length(our_deg_genes) * 100,
  2
)

cat("\nPercentage of our genes matching published results:\n")
print(overlap_percentage)

# 12. Check conflicting expression directions
# among repeated gene names

conflicting_genes <- significant_deg %>%
  dplyr::group_by(Gene_Name) %>%
  dplyr::summarise(
    Number_of_Features = n(),
    Number_of_Directions = dplyr::n_distinct(Status),
    .groups = "drop"
  ) %>%
  dplyr::filter(Number_of_Directions > 1)

cat("\nGene names with conflicting directions:\n")
print(nrow(conflicting_genes))

# 13. Merge overlapping results

comparison_results <- significant_deg %>%
  dplyr::inner_join(
    published_deg,
    by = c("Gene_Name" = "gene")
  )

# 14. Compare expression direction
# Assuming value_2 represents tumor.
# This assumption still needs verification.

comparison_results$Published_Direction <- ifelse(
  comparison_results$`log2(fold_change)` > 0,
  "Higher_in_Tumor",
  ifelse(
    comparison_results$`log2(fold_change)` < 0,
    "Lower_in_Tumor",
    "Unclassified"
  )
)

comparison_results$Direction_Match <- ifelse(
  comparison_results$Status ==
    comparison_results$Published_Direction,
  "Match",
  "Mismatch"
)


cat("\nProvisional direction agreement:\n")
print(table(comparison_results$Direction_Match))

# 16. Create comparison summary

comparison_summary <- data.frame(
  Category = c(
    "Our significant gene names",
    "Published significant gene names",
    "Overlapping gene names",
    "Our analysis only",
    "Published list only",
    "Conflicting direction gene names"
  ),
  Count = c(
    length(our_deg_genes),
    length(published_deg_genes),
    length(overlapping_genes),
    length(our_only_genes),
    length(published_only_genes),
    nrow(conflicting_genes)
  )
)

cat("\nFinal comparison summary:\n")
print(comparison_summary)

# 17. Export comparison results

write.csv(
  comparison_results,
  "05_Published_DEG_Comparison.csv",
  row.names = FALSE
)

write.csv(
  comparison_summary,
  "06_DEG_Comparison_Summary.csv",
  row.names = FALSE
)

write.csv(
  conflicting_genes,
  "07_Conflicting_Gene_Names.csv",
  row.names = FALSE
)


getwd()


# ============================================================================
# SECTION 06 | DIFFERENTIAL EXPRESSION FIGURES
# ============================================================================
# Plot statistical significance against median paired differences, not log2
# fold changes.

# Differential Expression Visualization
# Dataset: GSE77314

# 1. Create output folder

dir.create(
  "GSE77314_Plots",
  showWarnings = FALSE
)

# 2. Prepare significance plot data

plot_data <- deg_results %>%
  dplyr::mutate(
    Neg_Log10_FDR = -log10(
      pmax(Adjusted_P_Value, .Machine$double.xmin)
    ),
    Plot_Status = dplyr::case_when(
      Status == "Higher_in_Tumor" ~ "Higher",
      Status == "Lower_in_Tumor" ~ "Lower",
      Adjusted_P_Value < 0.05 ~
        "Significant, zero median difference",
      TRUE ~ "Not significant"
    )
  )

# 3. Select top 10 directional features

top_labels <- plot_data %>%
  dplyr::filter(Plot_Status %in% c("Higher", "Lower")) %>%
  dplyr::arrange(
    Adjusted_P_Value,
    dplyr::desc(abs(Median_Difference))
  ) %>%
  dplyr::distinct(Gene_Name, .keep_all = TRUE) %>%
  dplyr::slice_head(n = 10)

# 4. Install ggrepel if required

# 5. Generate volcano-style significance plot

volcano_plot <- ggplot(
  plot_data,
  aes(
    x = Median_Difference,
    y = Neg_Log10_FDR,
    color = Plot_Status
  )
) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  geom_text_repel(
    data = top_labels,
    aes(label = Gene_Name),
    color = "black",
    size = 3,
    max.overlaps = 20,
    seed = 123
  ) +
  scale_color_manual(
    values = c(
      "Higher" = "firebrick",
      "Lower" = "royalblue",
      "Not significant" = "grey70",
      "Significant, zero median difference" =
        "darkorange"
    )
  ) +
  labs(
    title = "Differential Expression in Liver Cancer",
    subtitle = "GSE77314 | 50 paired patients",
    x = "Median Paired Expression Difference",
    y = "-log10(Adjusted P-value)",
    color = "Expression Status"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "bottom"
  )


# 6. Save significance plot

save_and_show_plot(
  "GSE77314_Plots/01_Significance_Plot.png",
  plot = volcano_plot,
  width = 12,
  height = 8,
  dpi = 300
)

# 7. Prepare expression classification counts

deg_counts <- plot_data %>%
  dplyr::count(Plot_Status, name = "Count")

# 8. Generate classification bar plot

deg_barplot <- ggplot(
  deg_counts,
  aes(
    x = Plot_Status,
    y = Count,
    fill = Plot_Status
  )
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = Count),
    vjust = -0.5,
    size = 4
  ) +
  scale_fill_manual(
    values = c(
      "Higher" = "firebrick",
      "Lower" = "royalblue",
      "Not significant" = "grey70",
      "Significant, zero median difference" =
        "darkorange"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    title = "Differential Expression Classification",
    x = "Expression Status",
    y = "Number of Features"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    )
  )


save_and_show_plot(
  "GSE77314_Plots/02_DEG_Classification.png",
  plot = deg_barplot,
  width = 11,
  height = 7,
  dpi = 300
)

# 9. Prepare published overlap data

overlap_data <- data.frame(
  Category = c(
    "Our Analysis Only",
    "Common Genes",
    "Published Only"
  ),
  Count = c(
    length(our_only_genes),
    length(overlapping_genes),
    length(published_only_genes)
  )
)

# 10. Generate overlap bar plot

overlap_plot <- ggplot(
  overlap_data,
  aes(
    x = Category,
    y = Count,
    fill = Category
  )
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = Count),
    vjust = -0.5,
    size = 5
  ) +
  scale_fill_manual(
    values = c(
      "Our Analysis Only" = "steelblue",
      "Common Genes" = "seagreen",
      "Published Only" = "orange"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    title = "Comparison with Published DEG Results",
    x = "Gene Name Category",
    y = "Number of Unique Gene Names"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")


save_and_show_plot(
  "GSE77314_Plots/03_Published_Overlap.png",
  plot = overlap_plot,
  width = 9,
  height = 6,
  dpi = 300
)

# 11. Prepare direction agreement data

direction_data <- comparison_results %>%
  dplyr::count(Direction_Match, name = "Count") %>%
  dplyr::mutate(
    Percentage = round(
      Count / sum(Count) * 100, 2
    )
  )

# 12. Generate direction agreement plot

direction_plot <- ggplot(
  direction_data,
  aes(
    x = Direction_Match,
    y = Percentage,
    fill = Direction_Match
  )
) +
  geom_col(width = 0.6) +
  geom_text(
    aes(label = paste0(Percentage, "%")),
    vjust = -0.5,
    size = 5
  ) +
  scale_fill_manual(
    values = c(
      "Match" = "seagreen",
      "Mismatch" = "firebrick"
    )
  ) +
  scale_y_continuous(limits = c(0, 110)) +
  labs(
    title = "Provisional Expression Direction Agreement",
    subtitle = "Assuming published value_2 is tumor",
    x = "Direction Agreement",
    y = "Percentage of Matched Records"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")


save_and_show_plot(
  "GSE77314_Plots/04_Direction_Agreement.png",
  plot = direction_plot,
  width = 8,
  height = 6,
  dpi = 300
)


print(deg_counts)

print(overlap_data)

print(direction_data)


list.files("GSE77314_Plots")


normalizePath("GSE77314_Plots")

# ============================================================================
# SECTION 07 | HEATMAP AND CLUSTERING
# ============================================================================
# Row Z-scores show relative expression for each feature. Clustering
# selected features in the same cohort is descriptive, not predictive
# accuracy.

# Heatmap and Hierarchical Clustering
# Dataset: GSE77314
# Top 50 Differential Expression Features

# 1. Install and load pheatmap

# 2. Create output folder

dir.create(
  "GSE77314_Plots",
  showWarnings = FALSE
)

# 3. Select eligible significant features
# Exclude ambiguous and numeric gene names

heatmap_candidates <- deg_results %>%
  dplyr::filter(
    Adjusted_P_Value < 0.05,
    !is.na(Gene_Name),
    Gene_Name != "",
    !grepl("^[0-9]+$", Gene_Name),
    !Gene_Name %in% conflicting_genes$Gene_Name
  )

# 4. Select top 25 higher-expression features

top_higher <- heatmap_candidates %>%
  dplyr::filter(Status == "Higher_in_Tumor") %>%
  dplyr::arrange(
    Adjusted_P_Value,
    dplyr::desc(abs(Median_Difference))
  ) %>%
  dplyr::distinct(Gene_Name, .keep_all = TRUE) %>%
  dplyr::slice_head(n = 25)

# 5. Select top 25 lower-expression features

top_lower <- heatmap_candidates %>%
  dplyr::filter(Status == "Lower_in_Tumor") %>%
  dplyr::arrange(
    Adjusted_P_Value,
    dplyr::desc(abs(Median_Difference))
  ) %>%
  dplyr::distinct(Gene_Name, .keep_all = TRUE) %>%
  dplyr::slice_head(n = 25)

# 6. Combine selected features

top_50_genes <- dplyr::bind_rows(
  top_higher,
  top_lower
)

# 7. Check selected features

print(dim(top_50_genes))

print(table(top_50_genes$Status))

# 8. Extract expression values

heatmap_matrix <- expression_matrix[
  top_50_genes$Feature_ID,
  ,
  drop = FALSE
]

# 9. Assign gene names

rownames(heatmap_matrix) <-
  top_50_genes$Gene_Name

# 10. Perform row-wise Z-score scaling

heatmap_scaled <- t(
  scale(t(heatmap_matrix))
)

# 11. Validate scaled matrix

stopifnot(
  all(is.finite(heatmap_scaled))
)

print(dim(heatmap_scaled))

# 12. Create sample annotations

annotation_col <- data.frame(
  Condition = metadata$Condition
)

rownames(annotation_col) <- metadata$Sample

annotation_col <- annotation_col[
  colnames(heatmap_scaled),
  ,
  drop = FALSE
]

# 13. Create gene annotations

annotation_row <- data.frame(
  Expression = top_50_genes$Status
)

rownames(annotation_row) <-
  top_50_genes$Gene_Name

# 14. Define annotation colors

annotation_colors <- list(
  Condition = c(
    Non_Tumor = "seagreen",
    Tumor = "darkorange"
  ),
  Expression = c(
    Higher_in_Tumor = "firebrick",
    Lower_in_Tumor = "royalblue"
  )
)

# 15. Define heatmap colors

heatmap_colors <- colorRampPalette(
  c(
    "navy",
    "white",
    "firebrick3"
  )
)(100)

# 16. Generate hierarchical clustering heatmap

heatmap_plot <- pheatmap(
  heatmap_scaled,
  color = heatmap_colors,
  annotation_col = annotation_col,
  annotation_row = annotation_row,
  annotation_colors = annotation_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize_row = 8,
  border_color = NA,
  main = "GSE77314: Top 50 Expression Features"
)

# 17. Save heatmap as PNG

pheatmap(
  heatmap_scaled,
  color = heatmap_colors,
  annotation_col = annotation_col,
  annotation_row = annotation_row,
  annotation_colors = annotation_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_method = "complete",
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize_row = 8,
  border_color = NA,
  main = "GSE77314: Top 50 Expression Features",
  filename = "GSE77314_Plots/05_Top50_Heatmap.png",
  width = 14,
  height = 12
)

# 18. Save selected gene information

write.csv(
  top_50_genes,
  "08_Top50_Expression_Features.csv",
  row.names = FALSE
)

# 19. Save standardized expression matrix

write.csv(
  heatmap_scaled,
  "09_Top50_Zscore_Matrix.csv"
)


print(
  top_50_genes %>%
    dplyr::select(
      Gene_Name,
      Median_Difference,
      Adjusted_P_Value,
      Status
    )
)


list.files("GSE77314_Plots")


normalizePath("GSE77314_Plots")

# Hierarchical Clustering Assessment
# Dataset: GSE77314

# 1. Extract sample hierarchical clustering

sample_tree <- heatmap_plot$tree_col

# 2. Divide samples into two major clusters

sample_clusters <- cutree(
  sample_tree,
  k = 2
)

# 3. Create clustering results table

cluster_results <- data.frame(
  Sample = names(sample_clusters),
  Cluster = as.integer(sample_clusters)
)

# 4. Add original sample metadata

cluster_results <- cluster_results %>%
  dplyr::left_join(
    metadata,
    by = "Sample"
  )

# 5. Compare clusters with tissue conditions

cluster_table <- table(
  cluster_results$Cluster,
  cluster_results$Condition
)

cat("\nCluster distribution:\n")

print(cluster_table)

# 6. Identify majority condition in each cluster

cluster_labels <- cluster_results %>%
  dplyr::count(Cluster, Condition) %>%
  dplyr::group_by(Cluster) %>%
  dplyr::arrange(dplyr::desc(n), Condition) %>%
  dplyr::slice_head(n = 1) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    Cluster,
    Majority_Condition = Condition
  )

# 7. Assign majority condition to each sample

cluster_results <- cluster_results %>%
  dplyr::left_join(
    cluster_labels,
    by = "Cluster"
  ) %>%
  dplyr::mutate(
    Agreement = ifelse(
      Condition == Majority_Condition,
      "Match",
      "Mismatch"
    )
  )

# 8. Calculate descriptive cluster agreement

cluster_agreement <- mean(
  cluster_results$Agreement == "Match"
) * 100

cat("\nCluster agreement percentage:\n")

print(round(cluster_agreement, 2))

# 9. Identify discordant samples

discordant_samples <- cluster_results %>%
  dplyr::filter(Agreement == "Mismatch")

cat("\nSamples clustering with opposite condition:\n")

print(discordant_samples)

# 10. Prepare cluster visualization

cluster_plot_data <- cluster_results %>%
  dplyr::count(Cluster, Condition)

# 11. Generate cluster distribution plot

cluster_plot <- ggplot(
  cluster_plot_data,
  aes(
    x = factor(Cluster),
    y = n,
    fill = Condition
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  geom_text(
    aes(label = n),
    position = position_dodge(width = 0.8),
    vjust = -0.5
  ) +
  scale_fill_manual(
    values = c(
      Non_Tumor = "seagreen",
      Tumor = "darkorange"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Hierarchical Clustering of Liver Cancer Samples",
    subtitle = paste0(
      "Descriptive cluster agreement: ",
      round(cluster_agreement, 2),
      "%"
    ),
    x = "Sample Cluster",
    y = "Number of Samples",
    fill = "Tissue Condition"
  ) +
  theme_bw(base_size = 12)


# 12. Save clustering plot

save_and_show_plot(
  "GSE77314_Plots/06_Cluster_Distribution.png",
  plot = cluster_plot,
  width = 9,
  height = 6,
  dpi = 300
)

# 13. Save clustering results

write.csv(
  cluster_results,
  "10_Sample_Clustering_Results.csv",
  row.names = FALSE
)

# 14. Save discordant samples

write.csv(
  discordant_samples,
  "11_Discordant_Samples.csv",
  row.names = FALSE
)


print(cluster_table)

print(table(cluster_results$Agreement))

print(discordant_samples)


# ============================================================================
# SECTION 08 | GENE IDENTIFIER MAPPING
# ============================================================================
# Map unambiguous gene symbols to Entrez IDs for enrichment.

# 5. Prepare eligible gene names
# Exclude numeric and conflicting gene names

eligible_results <- deg_results %>%
  dplyr::filter(
    !is.na(Gene_Name),
    Gene_Name != "",
    !grepl("^[0-9]+$", Gene_Name),
    !Gene_Name %in% conflicting_genes$Gene_Name
  )

# 6. Extract higher-expression gene names

higher_genes <- eligible_results %>%
  dplyr::filter(Status == "Higher_in_Tumor") %>%
  dplyr::pull(Gene_Name) %>%
  unique()

# 7. Extract lower-expression gene names

lower_genes <- eligible_results %>%
  dplyr::filter(Status == "Lower_in_Tumor") %>%
  dplyr::pull(Gene_Name) %>%
  unique()

# 8. Prepare background gene names
# Use eligible genes tested in our analysis

background_genes <- unique(
  eligible_results$Gene_Name
)

# 9. Identify valid human gene symbols

valid_symbols <- AnnotationDbi::keys(
  org.Hs.eg.db,
  keytype = "SYMBOL"
)

valid_background <- intersect(
  background_genes,
  valid_symbols
)

# 10. Map gene symbols to Entrez IDs

gene_mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = valid_background,
  columns = c("ENTREZID"),
  keytype = "SYMBOL"
)

gene_mapping <- gene_mapping %>%
  dplyr::filter(!is.na(ENTREZID)) %>%
  dplyr::distinct()

# 11. Identify ambiguous mappings

ambiguous_symbols <- gene_mapping %>%
  dplyr::group_by(SYMBOL) %>%
  dplyr::summarise(
    Number_of_IDs = dplyr::n_distinct(ENTREZID),
    .groups = "drop"
  ) %>%
  dplyr::filter(Number_of_IDs > 1)

# 12. Remove ambiguous mappings

gene_mapping <- gene_mapping %>%
  dplyr::filter(
    !SYMBOL %in% ambiguous_symbols$SYMBOL
  )

# 13. Map higher-expression genes

higher_mapping <- gene_mapping %>%
  dplyr::filter(SYMBOL %in% higher_genes)

# 14. Map lower-expression genes

lower_mapping <- gene_mapping %>%
  dplyr::filter(SYMBOL %in% lower_genes)

# 15. Create unique Entrez ID lists

higher_entrez <- unique(
  higher_mapping$ENTREZID
)

lower_entrez <- unique(
  lower_mapping$ENTREZID
)

background_entrez <- unique(
  gene_mapping$ENTREZID
)

# 16. Check conflicting Entrez IDs

conflicting_entrez <- intersect(
  higher_entrez,
  lower_entrez
)

higher_entrez <- setdiff(
  higher_entrez,
  conflicting_entrez
)

lower_entrez <- setdiff(
  lower_entrez,
  conflicting_entrez
)

# 17. Create mapping summary

mapping_summary <- data.frame(
  Category = c(
    "Higher expression",
    "Lower expression",
    "Background"
  ),
  Original_Symbols = c(
    length(higher_genes),
    length(lower_genes),
    length(background_genes)
  ),
  Mapped_Symbols = c(
    dplyr::n_distinct(higher_mapping$SYMBOL),
    dplyr::n_distinct(lower_mapping$SYMBOL),
    dplyr::n_distinct(gene_mapping$SYMBOL)
  ),
  Final_Entrez_IDs = c(
    length(higher_entrez),
    length(lower_entrez),
    length(background_entrez)
  )
)

mapping_summary$Mapping_Percentage <- round(
  mapping_summary$Mapped_Symbols /
    mapping_summary$Original_Symbols * 100,
  2
)


cat("\nGene mapping summary:\n")
print(mapping_summary)

cat("\nAmbiguous gene symbols:\n")
print(nrow(ambiguous_symbols))

cat("\nConflicting Entrez IDs:\n")
print(length(conflicting_entrez))

# 19. Identify unmapped gene symbols

unmapped_genes <- setdiff(
  background_genes,
  gene_mapping$SYMBOL
)

cat("\nUnmapped gene symbols:\n")
print(length(unmapped_genes))

print(head(unmapped_genes, 20))

# 20. Save mapping results

write.csv(
  gene_mapping,
  "12_Gene_ID_Mapping.csv",
  row.names = FALSE
)

write.csv(
  mapping_summary,
  "13_Gene_Mapping_Summary.csv",
  row.names = FALSE
)

write.csv(
  data.frame(Gene_Name = unmapped_genes),
  "14_Unmapped_Genes.csv",
  row.names = FALSE
)

# 21. Save enrichment input lists

saveRDS(
  list(
    Higher = higher_entrez,
    Lower = lower_entrez,
    Background = background_entrez
  ),
  "15_Enrichment_Input.rds"
)

# 22. Record software versions

sessionInfo()
# ============================================================================
# SECTION 09 | GENE ONTOLOGY
# ============================================================================
# GO describes biological processes, molecular functions and cellular
# components. Enrichment is overrepresentation, not direct proof of pathway
# activity.

# Gene Ontology Enrichment Analysis
# Dataset: GSE77314
# Hepatocellular Carcinoma

# 1. Create output folders

dir.create(
  "GSE77314_GO_Results",
  showWarnings = FALSE
)

dir.create(
  "GSE77314_Plots",
  showWarnings = FALSE
)

# 2. Load saved enrichment input

enrichment_input <- readRDS(
  "15_Enrichment_Input.rds"
)

higher_entrez <- enrichment_input$Higher
lower_entrez <- enrichment_input$Lower
background_entrez <- enrichment_input$Background

# 3. Validate input

stopifnot(
  all(higher_entrez %in% background_entrez),
  all(lower_entrez %in% background_entrez),
  length(intersect(higher_entrez, lower_entrez)) == 0
)


cat("\nGO enrichment input:\n")

print(c(
  Higher = length(higher_entrez),
  Lower = length(lower_entrez),
  Background = length(background_entrez)
))

# 5. Create GO enrichment function

run_go <- function(gene_list, ontology) {

  enrichGO(
    gene = gene_list,
    universe = background_entrez,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = ontology,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 1,
    minGSSize = 10,
    maxGSSize = 500,
    readable = TRUE
  )
}

# 6. Higher-expression GO analysis

cat("\nRunning higher-expression BP...\n")

go_higher_BP <- run_go(
  higher_entrez, "BP"
)

cat("\nRunning higher-expression MF...\n")

go_higher_MF <- run_go(
  higher_entrez, "MF"
)

cat("\nRunning higher-expression CC...\n")

go_higher_CC <- run_go(
  higher_entrez, "CC"
)

# 7. Lower-expression GO analysis

cat("\nRunning lower-expression BP...\n")

go_lower_BP <- run_go(
  lower_entrez, "BP"
)

cat("\nRunning lower-expression MF...\n")

go_lower_MF <- run_go(
  lower_entrez, "MF"
)

cat("\nRunning lower-expression CC...\n")

go_lower_CC <- run_go(
  lower_entrez, "CC"
)

# 8. Combine enrichment objects

go_results <- list(
  Higher_BP = go_higher_BP,
  Higher_MF = go_higher_MF,
  Higher_CC = go_higher_CC,
  Lower_BP = go_lower_BP,
  Lower_MF = go_lower_MF,
  Lower_CC = go_lower_CC
)

# 9. Count significant GO terms

go_summary <- data.frame(
  Category = names(go_results),
  Significant_Terms = sapply(
    go_results,
    function(x) nrow(as.data.frame(x))
  )
)

cat("\nGO enrichment summary:\n")

print(go_summary)

# 10. Export all GO enrichment tables

for (result_name in names(go_results)) {

  write.csv(
    as.data.frame(go_results[[result_name]]),
    file = paste0(
      "GSE77314_GO_Results/",
      result_name,
      "_GO.csv"
    ),
    row.names = FALSE
  )
}

# 11. Create GO dot plot function

create_go_plot <- function(
    result,
    plot_title,
    file_name
) {

  if (nrow(as.data.frame(result)) == 0) {

    message(
      "No significant terms: ",
      plot_title
    )

    return(NULL)
  }

  p <- enrichplot::dotplot(
    result,
    showCategory = 15,
    font.size = 10,
    color = "p.adjust"
  ) +
    labs(
      title = plot_title,
      subtitle = "GSE77314 | Liver Cancer",
      x = "Gene Ratio"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(
        face = "bold"
      ),
      axis.text.y = element_text(
        size = 10
      )
    )


  save_and_show_plot(
    filename = paste0(
      "GSE77314_Plots/",
      file_name
    ),
    plot = p,
    width = 12,
    height = 9,
    dpi = 300
  )

  return(p)
}

# 12. Higher-expression GO dot plots

plot_higher_BP <- create_go_plot(
  go_higher_BP,
  "Higher Expression: Biological Process",
  "07_GO_Higher_BP.png"
)

plot_higher_MF <- create_go_plot(
  go_higher_MF,
  "Higher Expression: Molecular Function",
  "08_GO_Higher_MF.png"
)

plot_higher_CC <- create_go_plot(
  go_higher_CC,
  "Higher Expression: Cellular Component",
  "09_GO_Higher_CC.png"
)

# 13. Lower-expression GO dot plots

plot_lower_BP <- create_go_plot(
  go_lower_BP,
  "Lower Expression: Biological Process",
  "10_GO_Lower_BP.png"
)

plot_lower_MF <- create_go_plot(
  go_lower_MF,
  "Lower Expression: Molecular Function",
  "11_GO_Lower_MF.png"
)

plot_lower_CC <- create_go_plot(
  go_lower_CC,
  "Lower Expression: Cellular Component",
  "12_GO_Lower_CC.png"
)

# for each analysis

for (result_name in names(go_results)) {

  cat("\n================================\n")
  cat(result_name, "\n")
  cat("================================\n")

  result_table <- as.data.frame(
    go_results[[result_name]]
  )

  if (nrow(result_table) > 0) {

    print(
      result_table %>%
        dplyr::arrange(p.adjust) %>%
        dplyr::select(
          ID,
          Description,
          GeneRatio,
          BgRatio,
          p.adjust,
          Count
        ) %>%
        head(10)
    )
  }
}

# 15. Save GO summary

write.csv(
  go_summary,
  "GSE77314_GO_Results/GO_Summary.csv",
  row.names = FALSE
)

# 16. Save complete GO objects

saveRDS(
  go_results,
  "GSE77314_GO_Results/GO_Results.rds"
)


cat("\nFinal GO enrichment summary:\n")

print(go_summary)


list.files("GSE77314_GO_Results")

list.files("GSE77314_Plots")

# ============================================================================
# SECTION 10 | KEGG PATHWAYS
# ============================================================================
# Compare pathway membership with the mapped tested-gene background. KEGG
# requires internet access.

# KEGG Pathway Enrichment Analysis
# Dataset: GSE77314
# Hepatocellular Carcinoma

# 1. Create output directories

dir.create(
  "GSE77314_KEGG_Results",
  showWarnings = FALSE
)

dir.create(
  "GSE77314_Plots",
  showWarnings = FALSE
)


cat("\nGO enrichment summary:\n")
print(go_summary)

# 3. Correct Lower MF plot labels

if (nrow(as.data.frame(go_lower_MF)) > 0) {

  corrected_lower_MF <- enrichplot::dotplot(
    go_lower_MF,
    showCategory = 15,
    font.size = 9,
    label_format = 45
  ) +
    labs(
      title = "Lower Expression: Molecular Function",
      subtitle = "GSE77314 | Liver Cancer"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 9),
      plot.title = element_text(face = "bold")
    )


  save_and_show_plot(
    "GSE77314_Plots/11_GO_Lower_MF_Corrected.png",
    plot = corrected_lower_MF,
    width = 14,
    height = 14,
    dpi = 300
  )
}

# 4. Load enrichment input

enrichment_input <- readRDS(
  "15_Enrichment_Input.rds"
)

higher_entrez <- enrichment_input$Higher
lower_entrez <- enrichment_input$Lower
background_entrez <- enrichment_input$Background

# 5. Validate gene lists

stopifnot(
  all(higher_entrez %in% background_entrez),
  all(lower_entrez %in% background_entrez),
  length(intersect(higher_entrez, lower_entrez)) == 0
)


cat("\nKEGG input gene counts:\n")

print(c(
  Higher = length(higher_entrez),
  Lower = length(lower_entrez),
  Background = length(background_entrez)
))

# 7. Create KEGG enrichment function

run_kegg <- function(gene_list) {

  enrichKEGG(
    gene = gene_list,
    organism = "hsa",
    keyType = "ncbi-geneid",
    universe = background_entrez,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 1,
    minGSSize = 10,
    maxGSSize = 500,
    use_internal_data = FALSE
  )
}

# 8. Higher-expression KEGG analysis

cat("\nRunning higher-expression KEGG...\n")

kegg_higher <- run_kegg(higher_entrez)

# 9. Lower-expression KEGG analysis

cat("\nRunning lower-expression KEGG...\n")

kegg_lower <- run_kegg(lower_entrez)

# 10. Check KEGG results

if (is.null(kegg_higher) || is.null(kegg_lower)) {
  stop("KEGG returned NULL. Check mapping and connection.")
}

# 11. Convert Entrez IDs to gene symbols

kegg_higher_readable <- setReadable(
  kegg_higher,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID"
)

kegg_lower_readable <- setReadable(
  kegg_lower,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID"
)

# 12. Create results tables

kegg_higher_table <- as.data.frame(
  kegg_higher_readable
)

kegg_lower_table <- as.data.frame(
  kegg_lower_readable
)

# 13. Create KEGG summary

kegg_summary <- data.frame(
  Category = c(
    "Higher expression",
    "Lower expression"
  ),
  Input_Genes = c(
    length(higher_entrez),
    length(lower_entrez)
  ),
  Significant_Pathways = c(
    nrow(kegg_higher_table),
    nrow(kegg_lower_table)
  )
)

cat("\nKEGG enrichment summary:\n")
print(kegg_summary)


cat("\nTop higher-expression KEGG pathways:\n")

if (nrow(kegg_higher_table) > 0) {

  print(
    kegg_higher_table %>%
      dplyr::arrange(p.adjust) %>%
      dplyr::select(
        ID,
        Description,
        GeneRatio,
        BgRatio,
        p.adjust,
        Count
      ) %>%
      head(15)
  )
}


cat("\nTop lower-expression KEGG pathways:\n")

if (nrow(kegg_lower_table) > 0) {

  print(
    kegg_lower_table %>%
      dplyr::arrange(p.adjust) %>%
      dplyr::select(
        ID,
        Description,
        GeneRatio,
        BgRatio,
        p.adjust,
        Count
      ) %>%
      head(15)
  )
}

# 16. Create KEGG dot plot function

create_kegg_plot <- function(
    result,
    plot_title,
    file_name
) {

  if (nrow(as.data.frame(result)) == 0) {

    message(
      "No significant pathways: ",
      plot_title
    )

    return(NULL)
  }

  p <- enrichplot::dotplot(
    result,
    showCategory = 15,
    font.size = 10,
    color = "p.adjust",
    label_format = 45
  ) +
    labs(
      title = plot_title,
      subtitle = "GSE77314 | Liver Cancer",
      x = "Gene Ratio"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      axis.text.y = element_text(size = 10)
    )


  save_and_show_plot(
    filename = file.path(
      "GSE77314_Plots",
      file_name
    ),
    plot = p,
    width = 13,
    height = 11,
    dpi = 300
  )

  return(p)
}

# 17. Higher-expression KEGG dot plot

plot_kegg_higher <- create_kegg_plot(
  kegg_higher_readable,
  "KEGG Pathways: Higher Expression",
  "13_KEGG_Higher_Dotplot.png"
)

# 18. Lower-expression KEGG dot plot

plot_kegg_lower <- create_kegg_plot(
  kegg_lower_readable,
  "KEGG Pathways: Lower Expression",
  "14_KEGG_Lower_Dotplot.png"
)

# 19. Create KEGG bar plots

if (nrow(kegg_higher_table) > 0) {

  kegg_higher_bar <- barplot(
    kegg_higher_readable,
    showCategory = 15,
    color = "p.adjust",
    font.size = 10
  ) +
    labs(
      title = "Higher Expression: KEGG Pathways"
    ) +
    theme_bw()


  save_and_show_plot(
    "GSE77314_Plots/15_KEGG_Higher_Barplot.png",
    plot = kegg_higher_bar,
    width = 13,
    height = 11,
    dpi = 300
  )
}

if (nrow(kegg_lower_table) > 0) {

  kegg_lower_bar <- barplot(
    kegg_lower_readable,
    showCategory = 15,
    color = "p.adjust",
    font.size = 10
  ) +
    labs(
      title = "Lower Expression: KEGG Pathways"
    ) +
    theme_bw()


  save_and_show_plot(
    "GSE77314_Plots/16_KEGG_Lower_Barplot.png",
    plot = kegg_lower_bar,
    width = 13,
    height = 11,
    dpi = 300
  )
}

# 20. Export KEGG tables

write.csv(
  kegg_higher_table,
  "GSE77314_KEGG_Results/KEGG_Higher.csv",
  row.names = FALSE
)

write.csv(
  kegg_lower_table,
  "GSE77314_KEGG_Results/KEGG_Lower.csv",
  row.names = FALSE
)

write.csv(
  kegg_summary,
  "GSE77314_KEGG_Results/KEGG_Summary.csv",
  row.names = FALSE
)

# 21. Save enrichment objects

saveRDS(
  list(
    Higher = kegg_higher_readable,
    Lower = kegg_lower_readable
  ),
  "GSE77314_KEGG_Results/KEGG_Results.rds"
)

# 22. Record analysis date

writeLines(
  as.character(Sys.Date()),
  "GSE77314_KEGG_Results/Analysis_Date.txt"
)


cat("\nFinal KEGG summary:\n")
print(kegg_summary)


list.files("GSE77314_KEGG_Results")
list.files("GSE77314_Plots")


# ============================================================================
# SECTION 11 | STRING NETWORK CANDIDATES
# ============================================================================
# Select 250 genes per expression direction as an exploratory network
# subset, not a universal biological cutoff.

# Protein-Protein Interaction Analysis
# Dataset: GSE77314
ppi_candidates <- eligible_results %>%
  dplyr::filter(
    Adjusted_P_Value < 0.05,
    Status %in% c(
      "Higher_in_Tumor",
      "Lower_in_Tumor"
    )
  ) %>%
  dplyr::inner_join(
    gene_mapping,
    by = c("Gene_Name" = "SYMBOL")
  ) %>%
  dplyr::filter(
    !ENTREZID %in% conflicting_entrez
  ) %>%
  dplyr::mutate(
    Absolute_Difference =
      abs(Median_Difference)
  )

# 4. Rank higher-expression genes

ppi_higher <- ppi_candidates %>%
  dplyr::filter(Status == "Higher_in_Tumor") %>%
  dplyr::arrange(
    Adjusted_P_Value,
    dplyr::desc(Absolute_Difference),
    Gene_Name
  ) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE) %>%
  dplyr::slice_head(n = 250)

# 5. Rank lower-expression genes

ppi_lower <- ppi_candidates %>%
  dplyr::filter(Status == "Lower_in_Tumor") %>%
  dplyr::arrange(
    Adjusted_P_Value,
    dplyr::desc(Absolute_Difference),
    Gene_Name
  ) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE) %>%
  dplyr::slice_head(n = 250)

# 6. Combine selected genes

ppi_selected <- dplyr::bind_rows(
  ppi_higher,
  ppi_lower
)


cat("\nPPI candidate gene summary:\n")

print(table(ppi_selected$Status))

cat("\nTotal selected genes:\n")

print(nrow(ppi_selected))

cat("\nUnique Entrez IDs:\n")

print(dplyr::n_distinct(ppi_selected$ENTREZID))


cat("\nTop 10 higher-expression genes:\n")

print(
  ppi_higher %>%
    dplyr::select(
      Gene_Name,
      ENTREZID,
      Median_Difference,
      Adjusted_P_Value
    ) %>%
    head(10)
)


cat("\nTop 10 lower-expression genes:\n")

print(
  ppi_lower %>%
    dplyr::select(
      Gene_Name,
      ENTREZID,
      Median_Difference,
      Adjusted_P_Value
    ) %>%
    head(10)
)

# 10. Check for duplicate identifiers

cat("\nDuplicate Entrez IDs:\n")

print(
  sum(duplicated(ppi_selected$ENTREZID))
)

# 11. Check for conflicting genes

cat("\nOverlapping directional genes:\n")

print(
  intersect(
    ppi_higher$ENTREZID,
    ppi_lower$ENTREZID
  )
)

# 12. Create PPI output directory

dir.create(
  "GSE77314_PPI_Results",
  showWarnings = FALSE
)

# 13. Save selected genes

write.csv(
  ppi_higher,
  "GSE77314_PPI_Results/PPI_Higher_250.csv",
  row.names = FALSE
)

write.csv(
  ppi_lower,
  "GSE77314_PPI_Results/PPI_Lower_250.csv",
  row.names = FALSE
)

write.csv(
  ppi_selected,
  "GSE77314_PPI_Results/PPI_Selected_500.csv",
  row.names = FALSE
)


print(
  list.files("GSE77314_PPI_Results")
)


# ============================================================================
# SECTION 12 | STRING MAPPING AND ASSOCIATIONS
# ============================================================================
# Map candidate symbols to proteins and retain unique associations at
# confidence 0.70 or higher.

# Part 2: STRING Mapping and Interactions

# 1. Create STRING database cache directory

dir.create(
  "STRING_Cache",
  showWarnings = FALSE
)

# 2. Initialize STRING database

string_db <- STRINGdb$new(
  version = "12.0",
  species = 9606,
  score_threshold = 700,
  input_directory = normalizePath(
    "STRING_Cache"
  )
)

# 3. Prepare candidate gene data

ppi_input <- as.data.frame(ppi_selected)

ppi_input$ENTREZID <- as.character(
  ppi_input$ENTREZID
)

# 4. Map gene symbols to STRING IDs
# Retain unmapped genes for validation

string_mapping_all <- string_db$map(
  ppi_input,
  "Gene_Name",
  takeFirst = TRUE,
  removeUnmappedRows = FALSE
)

# 5. Identify successfully mapped genes

string_mapped <- string_mapping_all %>%
  dplyr::filter(
    !is.na(STRING_id),
    STRING_id != ""
  )

# 6. Identify unmapped genes

string_unmapped <- string_mapping_all %>%
  dplyr::filter(
    is.na(STRING_id) |
      STRING_id == ""
  )


cat("\nTotal input genes:\n")
print(nrow(ppi_input))

cat("\nSuccessfully mapped genes:\n")
print(nrow(string_mapped))

cat("\nUnmapped genes:\n")
print(nrow(string_unmapped))

cat("\nMapping percentage:\n")

print(
  round(
    nrow(string_mapped) /
      nrow(ppi_input) * 100,
    2
  )
)


cat("\nMapped genes by direction:\n")

print(table(string_mapped$Status))


cat("\nUnmapped gene names:\n")

print(string_unmapped$Gene_Name)

# 10. Check duplicate STRING identifiers

duplicate_string_ids <- string_mapped %>%
  dplyr::count(STRING_id, sort = TRUE) %>%
  dplyr::filter(n > 1)

cat("\nDuplicate STRING identifiers:\n")

print(duplicate_string_ids)

# 11. Check conflicting STRING directions

conflicting_string_ids <- string_mapped %>%
  dplyr::group_by(STRING_id) %>%
  dplyr::summarise(
    Number_of_Directions =
      dplyr::n_distinct(Status),
    .groups = "drop"
  ) %>%
  dplyr::filter(Number_of_Directions > 1)

cat("\nConflicting STRING identifiers:\n")

print(conflicting_string_ids)

# 12. Prepare unique STRING protein list

string_nodes <- string_mapped %>%
  dplyr::filter(
    !STRING_id %in%
      conflicting_string_ids$STRING_id
  ) %>%
  dplyr::arrange(
    Adjusted_P_Value,
    dplyr::desc(Absolute_Difference),
    Gene_Name
  ) %>%
  dplyr::distinct(
    STRING_id,
    .keep_all = TRUE
  )

# 13. Retrieve protein associations

ppi_interactions <- string_db$get_interactions(
  string_nodes$STRING_id
)

# 14. Retain high-confidence associations
# Restrict both endpoints to selected proteins

ppi_interactions <- ppi_interactions %>%
  dplyr::filter(
    combined_score >= 700,
    from %in% string_nodes$STRING_id,
    to %in% string_nodes$STRING_id,
    from != to
  )

# 15. Remove duplicate undirected edges

ppi_interactions <- ppi_interactions %>%
  dplyr::mutate(
    Protein_A = pmin(from, to),
    Protein_B = pmax(from, to)
  ) %>%
  dplyr::arrange(dplyr::desc(combined_score)) %>%
  dplyr::distinct(
    Protein_A,
    Protein_B,
    .keep_all = TRUE
  )


cat("\nUnique STRING proteins:\n")

print(nrow(string_nodes))

cat("\nHigh-confidence interactions:\n")

print(nrow(ppi_interactions))

cat("\nInteraction score summary:\n")

print(
  summary(
    ppi_interactions$combined_score
  )
)

# 17. Identify connected proteins

connected_proteins <- unique(
  c(
    ppi_interactions$from,
    ppi_interactions$to
  )
)

cat("\nConnected proteins:\n")

print(length(connected_proteins))

# 18. Identify isolated proteins

isolated_proteins <- string_nodes %>%
  dplyr::filter(
    !STRING_id %in% connected_proteins
  )

cat("\nIsolated proteins:\n")

print(nrow(isolated_proteins))

# PPI Analysis - Corrected Steps 19 to 25
# Dataset: GSE77314

# 19. Verify required objects

stopifnot(
  exists("ppi_interactions"),
  exists("string_nodes")
)

stopifnot(
  all(c("from", "to", "combined_score") %in%
        colnames(ppi_interactions)),
  all(c("STRING_id", "Gene_Name", "Status") %in%
        colnames(string_nodes))
)

# Create interaction table

ppi_named_interactions <- as.data.frame(
  ppi_interactions
)

# Match STRING protein identifiers

index_A <- match(
  ppi_named_interactions$from,
  string_nodes$STRING_id
)

index_B <- match(
  ppi_named_interactions$to,
  string_nodes$STRING_id
)

# Assign gene names

ppi_named_interactions$Gene_A <-
  string_nodes$Gene_Name[index_A]

ppi_named_interactions$Gene_B <-
  string_nodes$Gene_Name[index_B]

# Assign expression directions

ppi_named_interactions$Status_A <-
  string_nodes$Status[index_A]

ppi_named_interactions$Status_B <-
  string_nodes$Status[index_B]

# Validate gene mapping

stopifnot(
  !anyNA(ppi_named_interactions$Gene_A),
  !anyNA(ppi_named_interactions$Gene_B),
  !anyNA(ppi_named_interactions$Status_A),
  !anyNA(ppi_named_interactions$Status_B)
)

cat("\nInteraction table successfully created:\n")
print(dim(ppi_named_interactions))

# 20. Classify interaction types

ppi_named_interactions$Interaction_Type <-
  dplyr::case_when(

    ppi_named_interactions$Status_A ==
      "Higher_in_Tumor" &
      ppi_named_interactions$Status_B ==
      "Higher_in_Tumor" ~ "Higher-Higher",

    ppi_named_interactions$Status_A ==
      "Lower_in_Tumor" &
      ppi_named_interactions$Status_B ==
      "Lower_in_Tumor" ~ "Lower-Lower",

    TRUE ~ "Higher-Lower"
  )


cat("\nTotal input genes:\n")
print(nrow(ppi_input))

cat("\nSuccessfully mapped genes:\n")
print(nrow(string_mapped))

cat("\nUnmapped genes:\n")
print(nrow(string_unmapped))

cat("\nSTRING mapping percentage:\n")
print(round(
  nrow(string_mapped) / nrow(ppi_input) * 100,
  2
))

cat("\nUnique STRING proteins:\n")
print(nrow(string_nodes))

cat("\nHigh-confidence interactions:\n")
print(nrow(ppi_named_interactions))

cat("\nConnected proteins:\n")
print(length(unique(c(
  ppi_named_interactions$from,
  ppi_named_interactions$to
))))

cat("\nIsolated proteins:\n")
print(nrow(isolated_proteins))

cat("\nInteraction types:\n")
print(table(
  ppi_named_interactions$Interaction_Type
))

cat("\nMissing Gene A names:\n")
print(sum(is.na(
  ppi_named_interactions$Gene_A
)))

cat("\nMissing Gene B names:\n")
print(sum(is.na(
  ppi_named_interactions$Gene_B
)))

cat("\nInteraction confidence scores:\n")
print(summary(
  ppi_named_interactions$combined_score
))

cat("\nFirst 10 protein interactions:\n")

print(head(
  ppi_named_interactions[, c(
    "Gene_A",
    "Gene_B",
    "combined_score",
    "Interaction_Type"
  )],
  10
))

# 22. Save all mapping and interaction results

dir.create(
  "GSE77314_PPI_Results",
  showWarnings = FALSE
)

write.csv(
  string_mapping_all,
  "GSE77314_PPI_Results/STRING_Mapping_All.csv",
  row.names = FALSE
)

write.csv(
  string_nodes,
  "GSE77314_PPI_Results/STRING_Nodes.csv",
  row.names = FALSE
)

write.csv(
  string_unmapped,
  "GSE77314_PPI_Results/STRING_Unmapped.csv",
  row.names = FALSE
)

write.csv(
  ppi_named_interactions,
  "GSE77314_PPI_Results/STRING_Interactions.csv",
  row.names = FALSE
)

write.csv(
  isolated_proteins,
  "GSE77314_PPI_Results/STRING_Isolated_Proteins.csv",
  row.names = FALSE
)

# 23. Save complete network input

saveRDS(
  list(
    Nodes = string_nodes,
    Interactions = ppi_named_interactions,
    Isolated = isolated_proteins,
    Unmapped = string_unmapped,
    STRING_Version = "12.0",
    Confidence_Threshold = 700,
    Analysis_Date = Sys.Date()
  ),
  "GSE77314_PPI_Results/STRING_Network_Input.rds"
)

# 24. Validate saved results

cat("\nSaved PPI files:\n")

print(list.files(
  "GSE77314_PPI_Results"
))

cat("\nNetwork input file saved successfully:\n")

print(file.exists(
  "GSE77314_PPI_Results/STRING_Network_Input.rds"
))


# ============================================================================
# SECTION 13 | NETWORK CONSTRUCTION AND HUBS
# ============================================================================
# Degree counts associations; other centrality metrics describe network position.

# PPI Part 3: Network Construction
# Dataset: GSE77314

# Load saved STRING results

ppi_data <- readRDS(
  "GSE77314_PPI_Results/STRING_Network_Input.rds"
)

string_nodes <- ppi_data$Nodes
ppi_named_interactions <- ppi_data$Interactions

# Prepare network vertices

network_vertices <- data.frame(
  name = string_nodes$STRING_id,
  Gene_Name = string_nodes$Gene_Name,
  Status = string_nodes$Status,
  Median_Difference =
    string_nodes$Median_Difference,
  Adjusted_P_Value =
    string_nodes$Adjusted_P_Value
)

# Prepare network edges

network_edges <- data.frame(
  from = ppi_named_interactions$from,
  to = ppi_named_interactions$to,
  Confidence =
    ppi_named_interactions$combined_score / 1000
)

# Construct undirected network

ppi_graph <- igraph::graph_from_data_frame(
  d = network_edges,
  directed = FALSE,
  vertices = network_vertices
)

# Validate network

stopifnot(
  igraph::is_simple(ppi_graph)
)

cat("\nTotal network nodes:\n")
print(igraph::vcount(ppi_graph))

cat("\nTotal network edges:\n")
print(igraph::ecount(ppi_graph))

cat("\nNetwork density:\n")
print(igraph::edge_density(ppi_graph))

cat("\nAverage degree:\n")
print(mean(igraph::degree(ppi_graph)))

cat("\nConnected components:\n")
print(igraph::components(ppi_graph)$no)

cat("\nLargest connected component:\n")
print(max(
  igraph::components(ppi_graph)$csize
))

cat("\nIsolated proteins:\n")
print(sum(
  igraph::degree(ppi_graph) == 0
))

# Calculate network centrality measures

# Degree centrality

degree_values <- igraph::degree(
  ppi_graph
)

# Betweenness centrality

betweenness_values <- igraph::betweenness(
  ppi_graph,
  directed = FALSE,
  weights = NA,
  normalized = TRUE
)

# Harmonic centrality
# Suitable for disconnected networks

harmonic_values <- igraph::harmonic_centrality(
  ppi_graph,
  weights = NA,
  normalized = TRUE
)

# Eigenvector centrality

eigenvector_values <- igraph::eigen_centrality(
  ppi_graph,
  directed = FALSE,
  weights = NA
)$vector

# Combine centrality results

hub_results <- data.frame(
  STRING_ID = igraph::V(ppi_graph)$name,

  Gene_Name =
    igraph::V(ppi_graph)$Gene_Name,

  Status =
    igraph::V(ppi_graph)$Status,

  Median_Difference =
    igraph::V(ppi_graph)$Median_Difference,

  Adjusted_P_Value =
    igraph::V(ppi_graph)$Adjusted_P_Value,

  Degree = as.numeric(degree_values),

  Betweenness =
    as.numeric(betweenness_values),

  Harmonic_Centrality =
    as.numeric(harmonic_values),

  Eigenvector =
    as.numeric(eigenvector_values)
)

# Rank proteins by connectivity

hub_results <- hub_results %>%
  dplyr::arrange(
    dplyr::desc(Degree),
    dplyr::desc(Betweenness),
    Gene_Name
  ) %>%
  dplyr::mutate(
    Rank = dplyr::row_number()
  )

# Top 20 connected proteins

top_20_hubs <- hub_results %>%
  dplyr::filter(Degree > 0) %>%
  dplyr::slice_head(n = 20)

cat("\nTop 20 hub genes:\n")

print(
  top_20_hubs %>%
    dplyr::select(
      Rank,
      Gene_Name,
      Status,
      Degree,
      Betweenness,
      Harmonic_Centrality,
      Eigenvector
    )
)

# Direction-specific hub genes

# Higher-expression network

higher_graph <- igraph::induced_subgraph(
  ppi_graph,
  vids = which(
    igraph::V(ppi_graph)$Status ==
      "Higher_in_Tumor"
  )
)

# Lower-expression network

lower_graph <- igraph::induced_subgraph(
  ppi_graph,
  vids = which(
    igraph::V(ppi_graph)$Status ==
      "Lower_in_Tumor"
  )
)

# Function to rank direction-specific hubs

rank_direction_hubs <- function(graph) {

  data.frame(
    Gene_Name = igraph::V(graph)$Gene_Name,

    Status = igraph::V(graph)$Status,

    Degree = as.numeric(
      igraph::degree(graph)
    ),

    Betweenness = as.numeric(
      igraph::betweenness(
        graph,
        directed = FALSE,
        weights = NA,
        normalized = TRUE
      )
    )
  ) %>%
    dplyr::filter(Degree > 0) %>%
    dplyr::arrange(
      dplyr::desc(Degree),
      dplyr::desc(Betweenness),
      Gene_Name
    ) %>%
    dplyr::mutate(
      Rank = dplyr::row_number()
    )
}

higher_hubs <- rank_direction_hubs(
  higher_graph
)

lower_hubs <- rank_direction_hubs(
  lower_graph
)

top_10_higher_hubs <- head(
  higher_hubs, 10
)

top_10_lower_hubs <- head(
  lower_hubs, 10
)

cat("\nTop 10 higher-expression hubs:\n")
print(top_10_higher_hubs)

cat("\nTop 10 lower-expression hubs:\n")
print(top_10_lower_hubs)

# Top 20 hub gene visualization

dir.create(
  "GSE77314_Plots",
  showWarnings = FALSE
)

hub_plot <- ggplot(
  top_20_hubs,
  aes(
    x = reorder(Gene_Name, Degree),
    y = Degree,
    fill = Status
  )
) +
  geom_col(width = 0.75) +

  geom_text(
    aes(label = Degree),
    hjust = -0.2,
    size = 3.5
  ) +

  coord_flip() +

  scale_fill_manual(
    values = c(
      "Higher_in_Tumor" = "#D73027",
      "Lower_in_Tumor" = "#4575B4"
    ),
    labels = c(
      "Higher_in_Tumor" = "Higher expression",
      "Lower_in_Tumor" = "Lower expression"
    )
  ) +

  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.15)
    )
  ) +

  labs(
    title = "Top 20 Hub Genes",
    subtitle = "GSE77314 | STRING confidence >= 0.7",
    x = "Gene",
    y = "Degree Centrality",
    fill = "Expression"
  ) +

  theme_minimal(base_size = 13) +

  theme(
    plot.title = element_text(
      face = "bold"
    ),
    legend.position = "bottom"
  )


save_and_show_plot(
  "GSE77314_Plots/17_Top20_Hub_Genes.png",
  plot = hub_plot,
  width = 10,
  height = 9,
  dpi = 300
)

# PPI network visualization

# Remove isolated proteins for plotting only

connected_graph <- igraph::induced_subgraph(
  ppi_graph,
  vids = which(
    igraph::degree(ppi_graph) > 0
  )
)

# Node colors

igraph::V(connected_graph)$color <- ifelse(
  igraph::V(connected_graph)$Status ==
    "Higher_in_Tumor",
  "#D73027",
  "#4575B4"
)

# Node size based on degree

igraph::V(connected_graph)$size <-
  3 + 1.4 * sqrt(
    igraph::degree(connected_graph)
  )

# Label only top 20 hub proteins

igraph::V(connected_graph)$label <- ifelse(
  igraph::V(connected_graph)$name %in%
    top_20_hubs$STRING_ID,

  igraph::V(connected_graph)$Gene_Name,

  NA_character_
)

# Reproducible network layout

set.seed(123)

network_layout <- igraph::layout_with_fr(
  connected_graph,
  weights = NA,
  niter = 2000
)

# Function to draw network

draw_ppi <- function() {

  plot(
    connected_graph,
    layout = network_layout,
    vertex.frame.color = NA,
    vertex.label.color = "black",
    vertex.label.cex = 0.8,
    vertex.label.family = "sans",
    vertex.label.dist = 0.5,
    edge.color = adjustcolor(
      "gray50",
      alpha.f = 0.25
    ),
    edge.width = 0.6,
    main = "GSE77314 Protein Association Network"
  )

  legend(
    "bottomleft",
    legend = c(
      "Higher expression",
      "Lower expression"
    ),
    col = c("#D73027", "#4575B4"),
    pch = 19,
    pt.cex = 1.5,
    bty = "n"
  )

  mtext(
    sprintf("%d connected proteins | %d associations", igraph::vcount(connected_graph), igraph::ecount(connected_graph)),
    side = 1,
    line = 1,
    cex = 0.9
  )
}

# Display network only in an interactive R session.

if (SHOW_PLOTS) draw_ppi()

# Save high-resolution network

png(
  "GSE77314_Plots/18_PPI_Network.png",
  width = 3600,
  height = 3000,
  res = 300
)

draw_ppi()

dev.off()

# Save PPI network results

network_summary <- data.frame(
  Network = c(
    "Combined",
    "Higher expression",
    "Lower expression"
  ),

  Nodes = c(
    igraph::vcount(ppi_graph),
    igraph::vcount(higher_graph),
    igraph::vcount(lower_graph)
  ),

  Edges = c(
    igraph::ecount(ppi_graph),
    igraph::ecount(higher_graph),
    igraph::ecount(lower_graph)
  ),

  Density = c(
    igraph::edge_density(ppi_graph),
    igraph::edge_density(higher_graph),
    igraph::edge_density(lower_graph)
  ),

  Average_Degree = c(
    mean(igraph::degree(ppi_graph)),
    mean(igraph::degree(higher_graph)),
    mean(igraph::degree(lower_graph))
  )
)

print(network_summary)

write.csv(
  network_summary,
  "GSE77314_PPI_Results/PPI_Network_Summary.csv",
  row.names = FALSE
)

write.csv(
  hub_results,
  "GSE77314_PPI_Results/All_Hub_Gene_Rankings.csv",
  row.names = FALSE
)

write.csv(
  top_20_hubs,
  "GSE77314_PPI_Results/Top20_Hub_Genes.csv",
  row.names = FALSE
)

write.csv(
  top_10_higher_hubs,
  "GSE77314_PPI_Results/Top10_Higher_Hubs.csv",
  row.names = FALSE
)

write.csv(
  top_10_lower_hubs,
  "GSE77314_PPI_Results/Top10_Lower_Hubs.csv",
  row.names = FALSE
)

# Save graph for future R analysis

saveRDS(
  ppi_graph,
  "GSE77314_PPI_Results/PPI_Graph.rds"
)

# Export network for Cytoscape

igraph::write_graph(
  ppi_graph,
  "GSE77314_PPI_Results/PPI_Network.graphml",
  format = "graphml"
)

cat("\nSaved PPI results:\n")

print(
  list.files("GSE77314_PPI_Results")
)

cat("\nPPI Part 3 completed successfully!\n")


# ============================================================================
# SECTION 14 | LOUVAIN COMMUNITY DETECTION
# ============================================================================
# Group proteins by network connectivity; modules are exploratory.

# PPI Part 4: Functional Module Detection
# Dataset: GSE77314

# 1. Load saved PPI graph

ppi_graph <- readRDS(
  "GSE77314_PPI_Results/PPI_Graph.rds"
)

# 2. Remove isolated proteins

module_graph <- igraph::induced_subgraph(
  ppi_graph,
  vids = which(
    igraph::degree(ppi_graph) > 0
  )
)

# Validate input

stopifnot(
  igraph::vcount(module_graph) > 0,
  igraph::ecount(module_graph) > 0
)

# 3. Perform Louvain community detection

set.seed(123)

louvain_modules <- igraph::cluster_louvain(
  module_graph,
  weights = igraph::E(module_graph)$Confidence
)


cat("\nTotal proteins analyzed:\n")
print(igraph::vcount(module_graph))

cat("\nTotal modules detected:\n")
print(length(louvain_modules))

cat("\nNetwork modularity:\n")
print(igraph::modularity(louvain_modules))

cat("\nModule sizes:\n")
print(igraph::sizes(louvain_modules))

# 5. Create module membership table

module_membership <- data.frame(

  STRING_ID =
    igraph::V(module_graph)$name,

  Gene_Name =
    igraph::V(module_graph)$Gene_Name,

  Status =
    igraph::V(module_graph)$Status,

  Module = as.integer(
    igraph::membership(louvain_modules)
  ),

  Degree = as.numeric(
    igraph::degree(module_graph)
  ),

  Median_Difference =
    igraph::V(module_graph)$Median_Difference,

  Adjusted_P_Value =
    igraph::V(module_graph)$Adjusted_P_Value
)

# 6. Summarize individual modules

module_summary <- module_membership %>%
  dplyr::group_by(Module) %>%
  dplyr::summarise(

    Total_Genes = dplyr::n(),

    Higher_Genes = sum(
      Status == "Higher_in_Tumor"
    ),

    Lower_Genes = sum(
      Status == "Lower_in_Tumor"
    ),

    Mean_Degree = mean(Degree),

    Top_Hub = Gene_Name[
      which.max(Degree)
    ],

    .groups = "drop"

  ) %>%
  dplyr::arrange(
    dplyr::desc(Total_Genes)
  )

cat("\nModule summary:\n")
print(module_summary, n = Inf)

# 7. Select major modules

major_modules <- module_summary %>%
  dplyr::filter(Total_Genes >= 5)

cat("\nMajor modules containing at least 5 genes:\n")
print(major_modules, n = Inf)

# 8. Retrieve genes in major modules

major_module_genes <- module_membership %>%
  dplyr::filter(
    Module %in% major_modules$Module
  ) %>%
  dplyr::arrange(
    Module,
    dplyr::desc(Degree)
  )

# 9. Calculate within-module connectivity

module_membership$Within_Module_Degree <- 0L

for (m in unique(module_membership$Module)) {

  selected_ids <- module_membership$STRING_ID[
    module_membership$Module == m
  ]

  subgraph <- igraph::induced_subgraph(
    module_graph,
    vids = selected_ids
  )

  local_degree <- igraph::degree(subgraph)

  idx <- match(
    names(local_degree),
    module_membership$STRING_ID
  )

  module_membership$Within_Module_Degree[idx] <-
    as.integer(local_degree)
}

# 10. Identify top five hubs per major module

module_top_hubs <- module_membership %>%
  dplyr::filter(
    Module %in% major_modules$Module
  ) %>%
  dplyr::group_by(Module) %>%
  dplyr::arrange(
    dplyr::desc(Within_Module_Degree),
    dplyr::desc(Degree),
    Gene_Name,
    .by_group = TRUE
  ) %>%
  dplyr::slice_head(n = 5) %>%
  dplyr::ungroup()

cat("\nTop five hubs per major module:\n")

print(
  module_top_hubs %>%
    dplyr::select(
      Module,
      Gene_Name,
      Status,
      Degree,
      Within_Module_Degree
    ),
  n = Inf
)

# Save module analysis

dir.create(
  "GSE77314_Module_Results",
  showWarnings = FALSE
)

write.csv(
  module_membership,
  "GSE77314_Module_Results/Module_Membership.csv",
  row.names = FALSE
)

write.csv(
  module_summary,
  "GSE77314_Module_Results/Module_Summary.csv",
  row.names = FALSE
)

write.csv(
  major_modules,
  "GSE77314_Module_Results/Major_Modules.csv",
  row.names = FALSE
)

write.csv(
  module_top_hubs,
  "GSE77314_Module_Results/Module_Top_Hubs.csv",
  row.names = FALSE
)

saveRDS(

  list(
    Graph = module_graph,
    Communities = louvain_modules,
    Membership = module_membership,
    Summary = module_summary,
    Top_Hubs = module_top_hubs,
    Modularity = igraph::modularity(
      louvain_modules
    )
  ),

  "GSE77314_Module_Results/Module_Analysis.rds"
)

# Final validation

cat("\nTotal assigned proteins:\n")
print(nrow(module_membership))

cat("\nTotal genes across modules:\n")
print(sum(module_summary$Total_Genes))

cat("\nDuplicate protein assignments:\n")
print(sum(
  duplicated(module_membership$STRING_ID)
))

cat("\nSaved module analysis files:\n")
print(list.files("GSE77314_Module_Results"))

cat("\nPPI Part 4 completed successfully!\n")

major_ids <- major_modules$Module
# ============================================================================
# SECTION 15 | FUNCTIONAL MODULE FIGURES
# ============================================================================
# Use a reproducible layout and direct ggplot segments to limit memory use.

# STEP 17: FINAL MODULE VISUALIZATION

cat("\nSTEP 17: Module visualization\n")

# Generate network coordinates

set.seed(123)

network_coordinates <- igraph::layout_with_fr(
  module_graph,
  weights = NA,
  niter = 1000
)

# Prepare node data

node_data <- data.frame(
  STRING_ID = igraph::V(module_graph)$name,
  Gene_Name = igraph::V(module_graph)$Gene_Name,
  Degree = as.numeric(
    igraph::degree(module_graph)
  ),
  x = network_coordinates[, 1],
  y = network_coordinates[, 2]
)

idx <- match(
  node_data$STRING_ID,
  module_membership$STRING_ID
)

stopifnot(!anyNA(idx))

node_data$Module <- module_membership$Module[idx]

node_data$Module_Group <- ifelse(
  node_data$Module %in% major_ids,
  paste("Module", node_data$Module),
  "Other modules"
)

module_levels <- c(
  paste("Module", sort(major_ids)),
  "Other modules"
)

node_data$Module_Group <- factor(
  node_data$Module_Group,
  levels = module_levels
)

leading_hubs <- module_top_hubs %>%
  dplyr::group_by(Module) %>%
  dplyr::slice_head(n = 1) %>%
  dplyr::ungroup()

node_data$Hub_Label <- ifelse(
  node_data$STRING_ID %in%
    leading_hubs$STRING_ID,
  node_data$Gene_Name,
  ""
)

# Prepare edges

edge_data <- igraph::as_data_frame(
  module_graph,
  what = "edges"
)

from_index <- match(
  edge_data$from,
  node_data$STRING_ID
)

to_index <- match(
  edge_data$to,
  node_data$STRING_ID
)

stopifnot(
  !anyNA(from_index),
  !anyNA(to_index)
)

edge_data$x <- node_data$x[from_index]
edge_data$y <- node_data$y[from_index]
edge_data$xend <- node_data$x[to_index]
edge_data$yend <- node_data$y[to_index]

module_palette <- c(
  "Module 1" = "#E69F00",
  "Module 2" = "#0072B2",
  "Module 3" = "#009E73",
  "Module 4" = "#CC79A7",
  "Module 5" = "#D55E00",
  "Module 12" = "#56B4E9",
  "Module 13" = "#B2182B",
  "Module 18" = "#6A3D9A",
  "Other modules" = "#BDBDBD"
)

# Plot 19: Functional network

module_plot_corrected <- ggplot() +

  geom_segment(
    data = edge_data,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    color = "gray55",
    alpha = 0.25,
    linewidth = 0.3
  ) +

  geom_point(
    data = node_data,
    aes(
      x = x,
      y = y,
      color = Module_Group,
      size = Degree
    ),
    alpha = 0.9
  ) +

  ggrepel::geom_text_repel(
    data = node_data,
    aes(
      x = x,
      y = y,
      label = Hub_Label
    ),
    size = 4,
    fontface = "bold",
    box.padding = 0.8,
    point.padding = 0.5,
    max.overlaps = Inf,
    seed = 123
  ) +

  scale_color_manual(
    values = module_palette
  ) +

  scale_size_continuous(
    range = c(2, 7)
  ) +

  scale_x_continuous(
    expand = expansion(mult = 0.15)
  ) +

  scale_y_continuous(
    expand = expansion(mult = 0.15)
  ) +

  coord_equal() +

  labs(
    title = "Functional PPI Network Modules",
    subtitle = paste0(
      "GSE77314 | 258 proteins | 29 modules\n",
      "Louvain modularity = ",
      round(igraph::modularity(louvain_modules), 3)
    ),
    color = "Network module",
    size = "Degree"
  ) +

  theme_void(base_size = 12) +

  theme(
    plot.title = element_text(
      size = 15,
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    plot.title.position = "plot",
    legend.position = "right",
    plot.margin = margin(20, 25, 20, 25)
  )

save_and_show_plot(
  "GSE77314_Plots/19_PPI_Functional_Modules_Final.png",
  plot = module_plot_corrected,
  width = 14,
  height = 10,
  dpi = 300,
  bg = "white"
)

# Plot 20: Module expression distribution

module_plot_data <- module_membership %>%
  dplyr::filter(Module %in% major_ids) %>%
  dplyr::count(
    Module,
    Status,
    name = "Gene_Count"
  )

module_totals <- module_plot_data %>%
  dplyr::group_by(Module) %>%
  dplyr::summarise(
    Total = sum(Gene_Count),
    .groups = "drop"
  )

stopifnot(
  sum(module_totals$Total) == sum(module_membership$Module %in% major_ids)
)

module_expression_corrected <- ggplot(
  module_plot_data,
  aes(
    x = factor(Module),
    y = Gene_Count,
    fill = Status
  )
) +

  geom_col(width = 0.65) +

  geom_text(
    aes(
      label = ifelse(
        Gene_Count >= 3,
        Gene_Count,
        ""
      )
    ),
    position = position_stack(vjust = 0.5),
    color = "white",
    fontface = "bold",
    size = 4
  ) +

  geom_text(
    data = module_totals,
    aes(
      x = factor(Module),
      y = Total,
      label = Total
    ),
    inherit.aes = FALSE,
    vjust = -0.5,
    fontface = "bold"
  ) +

  scale_fill_manual(
    values = c(
      "Higher_in_Tumor" = "#D73027",
      "Lower_in_Tumor" = "#4575B4"
    ),
    labels = c(
      "Higher_in_Tumor" = "Higher expression",
      "Lower_in_Tumor" = "Lower expression"
    )
  ) +

  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +

  labs(
    title = "Expression Across PPI Modules",
    subtitle = "GSE77314 | Eight major Louvain communities",
    x = "Network module",
    y = "Number of genes",
    fill = NULL
  ) +

  theme_minimal(base_size = 13) +

  theme(
    plot.title = element_text(
      size = 15,
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 20)
  )

save_and_show_plot(
  "GSE77314_Plots/20_Module_Expression_Final.png",
  plot = module_expression_corrected,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

cat("\nSTEP 17 completed successfully!\n")

gc()

# ============================================================================
# SECTION 16 | MODULE ENRICHMENT
# ============================================================================
# Use the selected mapped network as background. Returned-test FDR adjusts
# returned terms, not every possible hypothesis; interpret exploratorily.

# STEP 18: MODULE-SPECIFIC GO AND KEGG ENRICHMENT

cat("\nSTEP 18: Module-specific enrichment\n")

string_nodes$ENTREZID <- as.character(
  string_nodes$ENTREZID
)

module_membership$ENTREZID <-
  string_nodes$ENTREZID[
    match(
      module_membership$STRING_ID,
      string_nodes$STRING_id
    )
  ]

module_background <- unique(
  string_nodes$ENTREZID
)

module_background <- module_background[
  !is.na(module_background) &
    module_background != ""
]

module_gene_lists <- lapply(
  major_ids,
  function(m) {

    ids <- module_membership$ENTREZID[
      module_membership$Module == m
    ]

    unique(ids[
      !is.na(ids) & ids != ""
    ])
  }
)

names(module_gene_lists) <- paste0(
  "Module_", major_ids
)

stopifnot(
  all(
    unlist(module_gene_lists) %in%
      module_background
  )
)

cat("\nModule gene counts:\n")
print(lengths(module_gene_lists))

cat("\nBackground genes:\n")
print(length(module_background))

# GO enrichment

module_go_results <- lapply(
  module_gene_lists,
  function(genes) {

    clusterProfiler::enrichGO(
      gene = genes,
      universe = module_background,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      minGSSize = 3,
      maxGSSize = 500,
      readable = TRUE
    )
  }
)

# KEGG enrichment
# Requires internet access

module_kegg_results <- lapply(
  module_gene_lists,
  function(genes) {

    clusterProfiler::enrichKEGG(
      gene = genes,
      organism = "hsa",
      keyType = "ncbi-geneid",
      universe = module_background,
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      pAdjustMethod = "BH",
      minGSSize = 3,
      maxGSSize = 500,
      use_internal_data = FALSE
    )
  }
)

# Function to combine enrichment results

combine_enrichment <- function(results) {

  combined <- dplyr::bind_rows(
    lapply(
      names(results),
      function(m) {

        result <- as.data.frame(
          results[[m]]
        )

        result$Module <- rep(
          m,
          nrow(result)
        )

        result
      }
    )
  )

  if (nrow(combined) > 0) {

    combined$Returned_Test_FDR <- p.adjust(
      combined$pvalue,
      method = "BH"
    )

  } else {

    combined <- data.frame(
      Module = character(),
      Description = character(),
      Count = integer(),
      pvalue = numeric(),
      p.adjust = numeric(),
      Returned_Test_FDR = numeric()
    )
  }

  combined
}

module_go_table <- combine_enrichment(
  module_go_results
)

module_kegg_table <- combine_enrichment(
  module_kegg_results
)

module_go_significant <- module_go_table %>%
  dplyr::filter(
    Returned_Test_FDR < 0.05
  )

module_kegg_significant <- module_kegg_table %>%
  dplyr::filter(
    Returned_Test_FDR < 0.05
  )

# Top five terms per module

get_top_terms <- function(data) {

  data %>%
    dplyr::group_by(Module) %>%
    dplyr::arrange(
      Returned_Test_FDR,
      .by_group = TRUE
    ) %>%
    dplyr::slice_head(n = 5) %>%
    dplyr::ungroup()
}

module_go_top5 <- get_top_terms(
  module_go_significant
)

module_kegg_top5 <- get_top_terms(
  module_kegg_significant
)

# Save enrichment tables

write.csv(
  module_go_table,
  "GSE77314_Module_Enrichment/All_GO_Results.csv",
  row.names = FALSE
)

write.csv(
  module_go_significant,
  "GSE77314_Module_Enrichment/Significant_GO.csv",
  row.names = FALSE
)

write.csv(
  module_kegg_table,
  "GSE77314_Module_Enrichment/All_KEGG_Results.csv",
  row.names = FALSE
)

write.csv(
  module_kegg_significant,
  "GSE77314_Module_Enrichment/Significant_KEGG.csv",
  row.names = FALSE
)

# Enrichment summary

enrichment_summary <- data.frame(
  Module = names(module_gene_lists),

  Input_Genes = as.integer(
    lengths(module_gene_lists)
  ),

  Significant_GO = sapply(
    names(module_gene_lists),
    function(m) {
      sum(module_go_significant$Module == m)
    }
  ),

  Significant_KEGG = sapply(
    names(module_gene_lists),
    function(m) {
      sum(module_kegg_significant$Module == m)
    }
  )
)

print(enrichment_summary)

write.csv(
  enrichment_summary,
  "GSE77314_Module_Enrichment/Enrichment_Summary.csv",
  row.names = FALSE
)

# Function to generate enrichment dotplots

plot_module_enrichment <- function(
    data,
    plot_title,
    filename) {

  if (nrow(data) == 0) {

    cat(
      "\nNo significant results for:",
      plot_title,
      "\n"
    )

    return(invisible(NULL))
  }

  # Sort module labels numerically (Module_2 before Module_12).
  module_labels <- unique(as.character(data$Module))
  module_labels <- module_labels[order(as.integer(sub("^Module_", "", module_labels)))]
  data$Module <- factor(data$Module, levels = module_labels)

  p <- ggplot(
    data,
    aes(
      x = Module,
      y = Description,
      size = Count,
      color = -log10(
        pmax(Returned_Test_FDR, 1e-300)
      )
    )
  ) +

    geom_point() +

    scale_color_gradient(
      low = "#4575B4",
      high = "#D73027"
    ) +

    scale_size_continuous(
      range = c(3, 9)
    ) +

    scale_y_discrete(
      labels = function(x) {
        stringr::str_wrap(x, width = 50)
      }
    ) +

    labs(
      title = plot_title,
      subtitle = "GSE77314 | Major PPI modules",
      x = "Network module",
      y = NULL,
      color = "-log10(FDR)",
      size = "Gene count"
    ) +

    theme_bw(base_size = 12) +

    theme(
      plot.title = element_text(
        face = "bold",
        size = 15
      ),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      axis.text.y = element_text(
        size = 9
      )
    )

  save_and_show_plot(
    filename,
    plot = p,
    width = 14,
    height = max(
      8,
      length(unique(data$Description)) * 0.4 + 3
    ),
    dpi = 300,
    bg = "white"
  )

  invisible(p)
}

module_go_plot <- plot_module_enrichment(
  module_go_top5,
  "Module-Specific GO Enrichment",
  "GSE77314_Plots/21_Module_GO_Enrichment.png"
)

module_kegg_plot <- plot_module_enrichment(
  module_kegg_top5,
  "Module-Specific KEGG Enrichment",
  "GSE77314_Plots/22_Module_KEGG_Enrichment.png"
)

saveRDS(
  list(
    GO = module_go_results,
    KEGG = module_kegg_results,
    GO_Table = module_go_table,
    KEGG_Table = module_kegg_table,
    Summary = enrichment_summary,
    Background = module_background,
    Analysis_Date = Sys.Date()
  ),
  "GSE77314_Module_Enrichment/Module_Enrichment.rds"
)

cat("\nSTEP 18 completed successfully!\n")

gc()


# ============================================================================
# SECTION 17 | EIGHT CANDIDATE GENES
# ============================================================================
# Aggregate repeated features by median and standardize each gene across
# samples. The eight genes are analyst-selected candidates.

# STEP 19: CANDIDATE HUB GENE EXPRESSION HEATMAP

cat("\nSTEP 19: Candidate gene heatmap\n")

# Exploratory candidate gene panel

candidate_genes <- c(
  "CDK1",
  "CDC20",
  "MCM7",
  "SNRPB",
  "CYP1A2",
  "ESR1",
  "ALDH6A1",
  "APOF"
)

# Check original expression data

if (!exists("expression_data")) {

  stop(
    paste(
      "Original expression_data object not found.",
      "Reload Sheet5 of GSE77314_expression.xlsx",
      "before continuing."
    )
  )
}

stopifnot(
  "gene_short_name" %in%
    colnames(expression_data)
)

sample_names <- colnames(expression_data)[
  colnames(expression_data) != "gene_short_name"
]

stopifnot(
  length(sample_names) == 100,
  all(grepl("[NT]$", sample_names))
)

# Recreate sample metadata

metadata <- data.frame(
  Sample = sample_names,

  Patient = sub(
    "[NT]$",
    "",
    sample_names
  ),

  Condition = ifelse(
    grepl("N$", sample_names),
    "Non_Tumor",
    "Tumor"
  )
)

pairing_table <- table(
  metadata$Patient,
  metadata$Condition
)

stopifnot(
  nrow(pairing_table) == 50,
  all(pairing_table == 1)
)

# Extract candidate gene expression

candidate_expression <- expression_data %>%
  dplyr::filter(
    gene_short_name %in% candidate_genes
  )

# Record duplicate features

candidate_feature_counts <- candidate_expression %>%
  dplyr::count(
    gene_short_name,
    name = "Feature_Count"
  )

print(candidate_feature_counts)

write.csv(
  candidate_feature_counts,
  paste0(
    "GSE77314_Biomarker_Results/",
    "Candidate_Feature_Counts.csv"
  ),
  row.names = FALSE
)

# Aggregate duplicate features using median expression
# Exploratory gene-level representation

candidate_expression <- candidate_expression %>%
  dplyr::group_by(gene_short_name) %>%
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(sample_names),
      ~ median(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

missing_candidates <- setdiff(
  candidate_genes,
  candidate_expression$gene_short_name
)

cat("\nMissing candidate genes:\n")
print(missing_candidates)

stopifnot(
  nrow(candidate_expression) > 0
)

candidate_matrix <- as.matrix(
  candidate_expression[, sample_names]
)

rownames(candidate_matrix) <-
  candidate_expression$gene_short_name

storage.mode(candidate_matrix) <- "double"

stopifnot(
  all(is.finite(candidate_matrix))
)

# Remove constant rows

variable_rows <- apply(
  candidate_matrix,
  1,
  sd
) > 0

candidate_matrix <- candidate_matrix[
  variable_rows,
  ,
  drop = FALSE
]

stopifnot(
  nrow(candidate_matrix) > 0
)

# Arrange candidate genes

candidate_order <- intersect(
  candidate_genes,
  rownames(candidate_matrix)
)

candidate_matrix <- candidate_matrix[
  candidate_order,
  ,
  drop = FALSE
]

# Arrange samples by condition

sample_order <- order(
  factor(
    metadata$Condition,
    levels = c("Non_Tumor", "Tumor")
  ),
  metadata$Patient
)

ordered_samples <- metadata$Sample[
  sample_order
]

candidate_matrix <- candidate_matrix[
  ,
  ordered_samples,
  drop = FALSE
]

# Row-wise Z-score transformation

candidate_zscore <- t(
  scale(
    t(candidate_matrix)
  )
)

# Heatmap annotations

annotation_col <- data.frame(
  Condition = metadata$Condition[
    match(
      colnames(candidate_zscore),
      metadata$Sample
    )
  ]
)

rownames(annotation_col) <-
  colnames(candidate_zscore)

annotation_colors <- list(
  Condition = c(
    Non_Tumor = "#4575B4",
    Tumor = "#D73027"
  )
)

# Plot 23: Candidate gene heatmap
# A symmetric range makes white represent zero, rather than the midpoint
# between an unequal negative minimum and positive maximum.
stopifnot(all(is.finite(candidate_zscore)))
max_z <- max(abs(candidate_zscore))
stopifnot(max_z > 0)
heatmap_breaks <- seq(-max_z, max_z, length.out = 101)


candidate_heatmap_plot <- pheatmap::pheatmap(
  candidate_zscore,

  cluster_rows = FALSE,
  cluster_cols = FALSE,

  annotation_col = annotation_col,
  annotation_colors = annotation_colors,

  show_colnames = FALSE,
  show_rownames = TRUE,

  gaps_col = 50,

  color = colorRampPalette(
    c("#2166AC", "white", "#B2182B")
  )(100),

  breaks = heatmap_breaks,

  border_color = NA,

  fontsize_row = 12,

  main = "Candidate Hub Gene Expression",

  filename = paste0(
    "GSE77314_Plots/",
    "23_Candidate_Hub_Gene_Heatmap.png"
  ),

  width = 13,
  height = 6
)

# Draw the saved heatmap in the RStudio Plots tab as well.
if (SHOW_PLOTS) {
  grid::grid.newpage()
  grid::grid.draw(candidate_heatmap_plot$gtable)
}

write.csv(
  candidate_matrix,
  paste0(
    "GSE77314_Biomarker_Results/",
    "Candidate_Expression_Matrix.csv"
  )
)

write.csv(
  candidate_zscore,
  paste0(
    "GSE77314_Biomarker_Results/",
    "Candidate_Zscore_Matrix.csv"
  )
)

cat("\nSTEP 19 completed successfully!\n")

# ============================================================================
# SECTION 18 | NETWORK CONFIDENCE SENSITIVITY
# ============================================================================
# Hold the mapped protein set fixed while increasing confidence. Compare
# edges, connectivity and degree ranks.

# STEP 20: PPI NETWORK SENSITIVITY ANALYSIS

cat("\nSTEP 20: Network sensitivity analysis\n")

# Compare STRING confidence thresholds
# Existing network contains scores >= 700

thresholds <- c(
  700,
  800,
  900,
  950
)

# Prepare original vertices

sensitivity_vertices <- data.frame(
  name = string_nodes$STRING_id,
  Gene_Name = string_nodes$Gene_Name,
  Status = string_nodes$Status
)

sensitivity_summary <- list()
sensitivity_rankings <- list()

for (threshold in thresholds) {

  selected_edges <- ppi_named_interactions %>%
    dplyr::filter(
      combined_score >= threshold
    )

  graph_temp <- igraph::graph_from_data_frame(

    d = selected_edges %>%
      dplyr::select(
        from,
        to,
        combined_score
      ),

    directed = FALSE,

    vertices = sensitivity_vertices
  )

  degree_temp <- igraph::degree(
    graph_temp
  )

  component_temp <- igraph::components(
    graph_temp
  )

  sensitivity_summary[[
    as.character(threshold)
  ]] <- data.frame(

    Confidence = threshold / 1000,

    Nodes = igraph::vcount(
      graph_temp
    ),

    Edges = igraph::ecount(
      graph_temp
    ),

    Connected_Proteins = sum(
      degree_temp > 0
    ),

    Isolated_Proteins = sum(
      degree_temp == 0
    ),

    Largest_Component = max(
      component_temp$csize
    ),

    Density = igraph::edge_density(
      graph_temp
    ),

    Mean_Degree = mean(
      degree_temp
    )
  )

  sensitivity_rankings[[
    as.character(threshold)
  ]] <- data.frame(

    STRING_ID = igraph::V(graph_temp)$name,

    Gene_Name = igraph::V(graph_temp)$Gene_Name,

    Status = igraph::V(graph_temp)$Status,

    Degree = as.numeric(degree_temp),

    Confidence = threshold / 1000

  ) %>%

    dplyr::arrange(
      dplyr::desc(Degree),
      Gene_Name
    ) %>%

    dplyr::mutate(
      Rank = rank(
        -Degree,
        ties.method = "min"
      )
    )
}

sensitivity_summary <- dplyr::bind_rows(
  sensitivity_summary
)

sensitivity_rankings <- dplyr::bind_rows(
  sensitivity_rankings
)

print(sensitivity_summary)

# Candidate hub stability

candidate_stability <- sensitivity_rankings %>%
  dplyr::filter(
    Gene_Name %in% candidate_genes
  )

print(candidate_stability)

# Calculate degree rank correlations

reference_rank <- sensitivity_rankings %>%
  dplyr::filter(Confidence == 0.7) %>%
  dplyr::select(
    STRING_ID,
    Reference_Degree = Degree
  )

rank_correlations <- lapply(
  thresholds,
  function(threshold) {

    current_rank <- sensitivity_rankings %>%
      dplyr::filter(
        Confidence == threshold / 1000
      ) %>%
      dplyr::left_join(
        reference_rank,
        by = "STRING_ID"
      )

    data.frame(
      Confidence = threshold / 1000,

      Spearman_Correlation = cor(
        current_rank$Degree,
        current_rank$Reference_Degree,
        method = "spearman"
      )
    )
  }
)

rank_correlations <- dplyr::bind_rows(
  rank_correlations
)

print(rank_correlations)

# Plot 24: Network sensitivity

sensitivity_plot <- ggplot(
  sensitivity_summary,
  aes(
    x = Confidence,
    y = Edges
  )
) +

  geom_line(
    color = "#4575B4",
    linewidth = 1.2
  ) +

  geom_point(
    color = "#D73027",
    size = 3
  ) +

  geom_text(
    aes(label = Edges),
    vjust = -1
  ) +

  scale_x_continuous(
    breaks = thresholds / 1000
  ) +

  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.15))
  ) +

  labs(
    title = "PPI Network Confidence Sensitivity",
    subtitle = "GSE77314 | Fixed 468-protein candidate set",
    x = "STRING confidence threshold",
    y = "Number of protein associations"
  ) +

  theme_minimal(base_size = 13)

save_and_show_plot(
  "GSE77314_Plots/24_Network_Sensitivity.png",
  plot = sensitivity_plot,
  width = 10,
  height = 7,
  dpi = 300
)

# Plot 25: Candidate degree stability

stability_plot <- ggplot(
  candidate_stability,
  aes(
    x = Confidence,
    y = Degree,
    color = Gene_Name,
    group = Gene_Name
  )
) +

  geom_line(linewidth = 1) +

  geom_point(size = 2.5) +

  scale_x_continuous(
    breaks = thresholds / 1000
  ) +

  labs(
    title = "Candidate Hub Connectivity Stability",
    subtitle = "Across STRING confidence thresholds",
    x = "STRING confidence threshold",
    y = "Degree centrality",
    color = "Candidate gene"
  ) +

  theme_minimal(base_size = 13)

save_and_show_plot(
  "GSE77314_Plots/25_Candidate_Hub_Stability.png",
  plot = stability_plot,
  width = 11,
  height = 7,
  dpi = 300
)

# Save sensitivity results

write.csv(
  sensitivity_summary,
  paste0(
    "GSE77314_Sensitivity_Results/",
    "Network_Sensitivity_Summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  sensitivity_rankings,
  paste0(
    "GSE77314_Sensitivity_Results/",
    "All_Confidence_Rankings.csv"
  ),
  row.names = FALSE
)

write.csv(
  candidate_stability,
  paste0(
    "GSE77314_Sensitivity_Results/",
    "Candidate_Hub_Stability.csv"
  ),
  row.names = FALSE
)

write.csv(
  rank_correlations,
  paste0(
    "GSE77314_Sensitivity_Results/",
    "Degree_Rank_Correlations.csv"
  ),
  row.names = FALSE
)

cat("\nSTEP 20 completed successfully!\n")

# ============================================================================
# SECTION 19 | PAIRED CANDIDATE EXPRESSION
# ============================================================================
# Test eight candidates in the discovery cohort. These p-values do not
# establish independent diagnostic performance.

# STEP 21: CANDIDATE BIOMARKER INVESTIGATION

cat("\nSTEP 21: Candidate biomarker investigation\n")

# Identify paired tumor and non-tumor samples

patients <- sort(
  unique(metadata$Patient)
)

normal_samples <- metadata$Sample[
  match(
    patients,
    metadata$Patient[
      metadata$Condition == "Non_Tumor"
    ]
  )
]

normal_metadata <- metadata %>%
  dplyr::filter(
    Condition == "Non_Tumor"
  )

tumor_metadata <- metadata %>%
  dplyr::filter(
    Condition == "Tumor"
  )

normal_samples <- normal_metadata$Sample[
  match(
    patients,
    normal_metadata$Patient
  )
]

tumor_samples <- tumor_metadata$Sample[
  match(
    patients,
    tumor_metadata$Patient
  )
]

stopifnot(
  length(patients) == 50,
  !anyNA(normal_samples),
  !anyNA(tumor_samples)
)

# Paired candidate gene analysis

biomarker_results <- lapply(

  rownames(candidate_matrix),

  function(gene) {

    normal_values <- as.numeric(
      candidate_matrix[
        gene,
        normal_samples
      ]
    )

    tumor_values <- as.numeric(
      candidate_matrix[
        gene,
        tumor_samples
      ]
    )

    differences <- tumor_values -
      normal_values

    test_p <- if (
      all(differences == 0)
    ) {

      1

    } else {

      wilcox.test(
        tumor_values,
        normal_values,
        paired = TRUE,
        exact = FALSE
      )$p.value
    }

    data.frame(

      Gene_Name = gene,

      Number_of_Pairs = length(
        differences
      ),

      Normal_Median = median(
        normal_values
      ),

      Tumor_Median = median(
        tumor_values
      ),

      Median_Paired_Difference = median(
        differences
      ),

      Higher_Tumor_Pairs = sum(
        differences > 0
      ),

      Lower_Tumor_Pairs = sum(
        differences < 0
      ),

      Equal_Pairs = sum(
        differences == 0
      ),

      P_Value = test_p
    )
  }
)

biomarker_results <- dplyr::bind_rows(
  biomarker_results
)

biomarker_results$Adjusted_P_Value <-
  p.adjust(
    biomarker_results$P_Value,
    method = "BH"
  )

biomarker_results$Direction <- ifelse(

  biomarker_results$Median_Paired_Difference > 0,

  "Higher_in_Tumor",

  ifelse(
    biomarker_results$Median_Paired_Difference < 0,
    "Lower_in_Tumor",
    "No_Median_Change"
  )
)

biomarker_results$Validation_Status <-
  "Discovery cohort only"

print(biomarker_results)

# Integrate module and network information

candidate_network_info <- module_membership %>%
  dplyr::filter(
    Gene_Name %in% candidate_genes
  ) %>%
  dplyr::select(
    Gene_Name,
    Module,
    Degree,
    Within_Module_Degree
  )

biomarker_results <- biomarker_results %>%
  dplyr::left_join(
    candidate_network_info,
    by = "Gene_Name"
  )

write.csv(
  biomarker_results,
  paste0(
    "GSE77314_Biomarker_Results/",
    "Candidate_Biomarker_Analysis.csv"
  ),
  row.names = FALSE
)

# Prepare long-format expression data

candidate_long <- dplyr::bind_rows(

  lapply(
    rownames(candidate_matrix),
    function(gene) {

      data.frame(
        Gene_Name = gene,

        Sample = colnames(
          candidate_matrix
        ),

        Expression = as.numeric(
          candidate_matrix[gene, ]
        )
      )
    }
  )
)

candidate_long <- candidate_long %>%
  dplyr::left_join(
    metadata,
    by = "Sample"
  )

candidate_long$Condition <- factor(
  candidate_long$Condition,
  levels = c(
    "Non_Tumor",
    "Tumor"
  )
)

# Plot 26: Paired expression boxplots

biomarker_plot <- ggplot(

  candidate_long,

  aes(
    x = Condition,
    y = Expression
  )

) +

  geom_line(
    aes(group = Patient),
    color = "gray65",
    alpha = 0.25,
    linewidth = 0.3
  ) +

  geom_boxplot(
    aes(fill = Condition),
    width = 0.5,
    alpha = 0.7,
    outlier.shape = NA
  ) +

  geom_point(
    aes(color = Condition),
    alpha = 0.5,
    size = 1.2
  ) +

  facet_wrap(
    ~ Gene_Name,
    scales = "free_y",
    ncol = 4
  ) +

  scale_fill_manual(
    values = c(
      Non_Tumor = "#4575B4",
      Tumor = "#D73027"
    )
  ) +

  scale_color_manual(
    values = c(
      Non_Tumor = "#4575B4",
      Tumor = "#D73027"
    )
  ) +

  labs(
    title = "Paired Candidate Gene Expression",
    subtitle = "GSE77314 | 50 matched tissue pairs",
    x = NULL,
    y = "Original expression units"
  ) +

  theme_bw(base_size = 12) +

  theme(
    legend.position = "none",
    strip.text = element_text(
      face = "bold"
    )
  )

save_and_show_plot(
  "GSE77314_Plots/26_Candidate_Expression_Boxplots.png",
  plot = biomarker_plot,
  width = 14,
  height = 9,
  dpi = 300
)

# Prepare external validation template

external_validation <- data.frame(

  Gene_Name = candidate_genes,

  Discovery_Dataset = "GSE77314",

  External_Dataset = NA_character_,

  External_Sample_Size = NA_integer_,

  External_Effect_Size = NA_real_,

  External_Adjusted_P_Value = NA_real_,

  Direction_Agreement = NA_character_,

  Validation_Status = "Pending"
)

write.csv(
  external_validation,
  paste0(
    "GSE77314_Biomarker_Results/",
    "External_Validation_Template.csv"
  ),
  row.names = FALSE
)

saveRDS(
  list(
    Candidates = candidate_genes,
    Expression = candidate_matrix,
    Zscore = candidate_zscore,
    Metadata = metadata,
    Results = biomarker_results,
    External_Validation = external_validation
  ),
  paste0(
    "GSE77314_Biomarker_Results/",
    "Candidate_Biomarker_Results.rds"
  )
)

cat("\nDiscovery-cohort investigation completed.\n")

cat(
  "Independent biomarker validation remains pending.\n"
)

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
cat("\nCOMPLETE ANALYSIS FINISHED\n")


# ============================================================================
# SECTION 20 | FINAL PORTFOLIO AND REPRODUCIBILITY
# ============================================================================

# Copy the selected figures only after the corrected heatmap has been saved.
# This creates a local portfolio folder; it does not publish anything online.
portfolio_dir <- "GitHub_Portfolio"
figure_dir <- file.path(portfolio_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

figure_names <- c(
  "PCA.png" = "00_PCA_Plot.png",
  "Differential_Expression.png" = "01_Significance_Plot.png",
  "Gene_Expression_Heatmap.png" = "05_Top50_Heatmap.png",
  "GO_Enrichment.png" = "07_GO_Higher_BP.png",
  "KEGG_Enrichment.png" = "13_KEGG_Higher_Dotplot.png",
  "Hub_Genes.png" = "17_Top20_Hub_Genes.png",
  "PPI_Network_Modules.png" = "19_PPI_Functional_Modules_Final.png",
  "Biomarker_Heatmap.png" = "23_Candidate_Hub_Gene_Heatmap.png",
  "Network_Robustness.png" = "24_Network_Sensitivity.png",
  "Biomarker_Expression.png" = "26_Candidate_Expression_Boxplots.png"
)

source_paths <- file.path("GSE77314_Plots", unname(figure_names))
destination_paths <- file.path(figure_dir, names(figure_names))

# Check each source before copying. A missing or empty figure is a failure.
valid_source <- file.exists(source_paths) &
  !is.na(file.info(source_paths)$size) & file.info(source_paths)$size > 0

copied <- rep(FALSE, length(source_paths))
if (any(valid_source)) {
  copied[valid_source] <- file.copy(
    source_paths[valid_source], destination_paths[valid_source], overwrite = TRUE
  )
}

figure_validation <- data.frame(
  Figure = names(figure_names),
  Source_Available = valid_source,
  Copied = copied
)

print(figure_validation)
write.csv(figure_validation, file.path(portfolio_dir, "Figure_Validation.csv"),
          row.names = FALSE)

# Save software versions to help reproduce the analysis later.
writeLines(capture.output(sessionInfo()), file.path(portfolio_dir, "Session_Info.txt"))

cat("\nPortfolio figures copied: ", sum(copied), "/", length(copied), "\n", sep = "")
cat("Portfolio folder: ", normalizePath(portfolio_dir), "\n", sep = "")
if (!all(copied)) warning("Some portfolio figures are missing. Review Figure_Validation.csv.")
cat("Independent biomarker validation: PENDING\n")

# ============================================================================
# FINAL CHECK | LOCATE ALL GENERATED PLOTS
# ============================================================================

plot_files <- list.files("GSE77314_Plots", pattern = "[.]png$", full.names = TRUE)
plot_sizes <- file.info(plot_files)$size
plot_inventory <- data.frame(
  File = basename(plot_files),
  Size_KB = round(plot_sizes / 1024, 2),
  Valid = !is.na(plot_sizes) & plot_sizes > 0
)
print(plot_inventory)
write.csv(plot_inventory, file.path(portfolio_dir, "All_Plot_Inventory.csv"), row.names = FALSE)
cat("\nSaved PNG files: ", sum(plot_inventory$Valid), "\n", sep = "")
cat("Plots folder: ", normalizePath("GSE77314_Plots"), "\n", sep = "")
# Open Finder automatically on Mac when running interactively.
if (SHOW_PLOTS && Sys.info()[["sysname"]] == "Darwin") {
  # Finder is optional; keep RStudio in the foreground.
  message("PNG folder: ", normalizePath("GSE77314_Plots"))
}


# ============================================================================
# FINAL STEP | REPLAY SAVED FIGURES IN THE RSTUDIO PLOTS PANE
# ============================================================================
# This uses the actual PNG files, so base plots, heatmaps and ggplots all
# use the same display mechanism. No statistical analysis is repeated.
# Close any remaining file device before drawing to the screen.

display_saved_plots <- function(folder = "GSE77314_Plots") {

  files <- sort(list.files(folder, pattern = "[.]png$", full.names = TRUE))
  if (!length(files)) stop("No PNG plots found in: ", folder)

  grDevices::graphics.off()

  for (file in files) {
    message("Displaying: ", basename(file))
    img <- png::readPNG(file, native = TRUE)
    grid::grid.newpage()

    # Preserve the image aspect ratio within the graphics pane.
    dimensions <- dim(img)
    pane_width <- grid::convertWidth(grid::unit(1, "npc"), "inches", valueOnly = TRUE)
    pane_height <- grid::convertHeight(grid::unit(1, "npc"), "inches", valueOnly = TRUE)
    ratio <- (dimensions[2] / dimensions[1]) / (pane_width / pane_height)
    grid::grid.raster(img, width = grid::unit(min(1, ratio), "npc"),
                      height = grid::unit(min(1, 1 / ratio), "npc"))
  }

  message("Displayed ", length(files), " PNG plots. Use the Plots history arrows.")
  invisible(files)
}

if (SHOW_PLOTS && interactive()) {
  display_saved_plots()
}

# The final plot remains visible. Run display_saved_plots() again if needed.
message("FINISHED: analysis and plot export complete.")
