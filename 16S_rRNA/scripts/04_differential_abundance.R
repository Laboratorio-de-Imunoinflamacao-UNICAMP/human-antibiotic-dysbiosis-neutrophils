############################################################
# Script: 04_differential_abundance.R
# Purpose: Identify taxa associated with antibiotic treatment
#          using MaAsLin3 while accounting for the paired
#          Pre-Abx / Post-Abx study design across multiple
#          taxonomic ranks.
# Input: processed MPSE object with curated sample metadata
#        and non-rarefied abundance counts
# Output: MaAsLin3 abundance and prevalence results,
#         significant associations, and coefficient plots
# Author: Bruna Toledo
############################################################


## =========================================================
## 1. Load libraries
## =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(openxlsx)
  library(maaslin3)
  library(MicrobiotaProcess)
  library(SummarizedExperiment)
})


## =========================================================
## 2. Define input and output paths
## =========================================================

input_file <- "results/intermediate/mpse_taxonomy.rds"

out_dir_tables <-
  "results/tables/differential_abundance"

out_dir_figures <-
  "results/figures/differential_abundance"

out_dir_intermediate <-
  "results/intermediate"

out_dir_maaslin <-
  "results/maaslin3/differential_abundance"


dir.create(out_dir_tables, recursive = TRUE, showWarnings = FALSE)

dir.create(out_dir_figures, recursive = TRUE, showWarnings = FALSE)

dir.create(out_dir_intermediate, recursive = TRUE, showWarnings = FALSE)

dir.create(out_dir_maaslin, recursive = TRUE, showWarnings = FALSE)


## =========================================================
## 3. Analysis settings
## =========================================================

# Column identifying the paired subject
subject_var <- "subject"

# Treatment/time variable
condition_var <- "condition"

# Reference condition
reference_condition <- "Pre-Abx"

# Comparison condition
comparison_condition <- "Post-Abx"

# Taxonomic ranks to analyze
taxonomic_levels <- c(
  "Phylum",
  "Class",
  "Order",
  "Family",
  "Genus"
)

# Significance threshold applied to MaAsLin3-adjusted q-values
q_threshold <- 0.05


## =========================================================
## 4. Load processed MPSE object
## =========================================================

mpse <- readRDS(input_file)


## =========================================================
## 5. Extract non-rarefied counts, taxonomy and metadata
## =========================================================

# Use non-rarefied abundance counts.

otu_table <- assay(mpse, "Abundance") %>%
  as.data.frame() %>%
  rownames_to_column("OTU")

# Total sequencing depth per sample
read_depth <- colSums(
  otu_table %>%
    column_to_rownames("OTU"),
  na.rm = TRUE
)


read_depth <- tibble(
  Sample = names(read_depth),
  reads = as.numeric(read_depth)
)

tax_table <- mp_extract_taxonomy(mpse) %>%
  as.data.frame()


sample_metadata <- mp_extract_sample(mpse) %>%
  as.data.frame() %>%
  dplyr::select(
    Sample,
    condition,
    subject
  ) %>%
  left_join(
    read_depth,
    by = "Sample"
  )


# Check sample IDs
if (anyDuplicated(sample_metadata$Sample)) {
  stop("Duplicated sample IDs detected in metadata.")
}

if (any(is.na(sample_metadata$reads))) {
  stop("Missing read depth for one or more samples.")
}


# MaAsLin3 uses row names to match metadata and abundance data
sample_metadata <- sample_metadata %>%
  column_to_rownames("Sample")


## =========================================================
## 6. Check required metadata variables
## =========================================================

required_metadata <- c(
  condition_var,
  subject_var
)


missing_metadata <- setdiff(
  required_metadata,
  colnames(sample_metadata)
)


if (length(missing_metadata) > 0) {
  
  stop(
    "Missing required metadata variable(s): ",
    paste(missing_metadata, collapse = ", ")
  )
}


## =========================================================
## 7. Prepare metadata
## =========================================================

# Explicitly define Pre-Abx as the reference condition.

sample_metadata[[condition_var]] <- factor(
  sample_metadata[[condition_var]],
  levels = c(
    reference_condition,
    comparison_condition
  )
)


# Subject is included as a blocking factor.

sample_metadata[[subject_var]] <- factor(
  sample_metadata[[subject_var]]
)


# Check whether unexpected condition values were converted to NA.

if (any(is.na(sample_metadata[[condition_var]]))) {
  
  stop(
    "Unexpected values detected in '",
    condition_var,
    "'. Expected only '",
    reference_condition,
    "' and '",
    comparison_condition,
    "'."
  )
}


message(
  "Reference condition: ",
  reference_condition
)


## =========================================================
## 8. Check paired study structure
## =========================================================

subject_summary <- sample_metadata %>%
  rownames_to_column("sample_id") %>%
  group_by(
    .data[[subject_var]]
  ) %>%
  summarise(
    n_samples = n(),
    n_conditions = n_distinct(.data[[condition_var]]),
    .groups = "drop"
  )


incomplete_subjects <- subject_summary %>%
  filter(
    n_samples != 2 |
      n_conditions != 2
  )


if (nrow(incomplete_subjects) > 0) {
  
  warning(
    nrow(incomplete_subjects),
    " subject(s) do not have exactly one Pre-Abx ",
    "and one Post-Abx sample."
  )
}


message("Subjects included: ", n_distinct(sample_metadata[[subject_var]]))

message("Samples included: ", nrow(sample_metadata))


## =========================================================
## 9. Define helper function to aggregate counts by taxonomy
## =========================================================

aggregate_by_tax <- function(
    otu_df,
    tax_df,
    rank
) {
  
  otu_df %>%
    left_join(
      tax_df %>%
        select(
          OTU,
          !!sym(rank)
        ),
      by = "OTU"
    ) %>%
    filter(
      !is.na(.data[[rank]]),
      .data[[rank]] != ""
    ) %>%
    select(-OTU) %>%
    group_by(
      .data[[rank]]
    ) %>%
    summarise(
      across(
        where(is.numeric),
        sum,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    column_to_rownames(
      var = rank
    ) %>%
    as.matrix()
}


## =========================================================
## 10. Build taxonomic count matrices
## =========================================================

matrix_list <- lapply(
  taxonomic_levels,
  function(level) {
    
    aggregate_by_tax(
      otu_df = otu_table,
      tax_df = tax_table,
      rank = level
    )
  }
)


names(matrix_list) <- taxonomic_levels


for (level in names(matrix_list)) {
  
  mat <- matrix_list[[level]]
  
  if (is.null(rownames(mat))) {
    
    rownames(mat) <- paste0(
      level,
      "_",
      seq_len(nrow(mat))
    )
  }
  
  matrix_list[[level]] <- mat
}


## =========================================================
## 11. Report number of taxa at each taxonomic level
## =========================================================

taxa_summary <- tibble(
  taxonomic_level = names(matrix_list),
  n_taxa = vapply(
    matrix_list,
    nrow,
    integer(1)
  )
)


print(taxa_summary)


## =========================================================
## 12. Align abundance matrices and metadata
## =========================================================

sample_order <- colnames(
  matrix_list[[1]]
)


missing_samples <- setdiff(
  sample_order,
  rownames(sample_metadata)
)


if (length(missing_samples) > 0) {
  
  stop(
    "Samples present in abundance table but missing ",
    "from metadata: ",
    paste(missing_samples, collapse = ", ")
  )
}


extra_metadata_samples <- setdiff(
  rownames(sample_metadata),
  sample_order
)


if (length(extra_metadata_samples) > 0) {
  
  message(
    length(extra_metadata_samples),
    " metadata sample(s) are not present in the abundance ",
    "matrix and will not be included."
  )
}


sample_metadata <- sample_metadata[
  sample_order,
  ,
  drop = FALSE
]


for (level in names(matrix_list)) {
  
  matrix_list[[level]] <-
    matrix_list[[level]][
      ,
      sample_order,
      drop = FALSE
    ]
}


if (!identical(
  rownames(sample_metadata),
  colnames(matrix_list[[1]])
)) {
  
  stop(
    "Sample order mismatch remains after alignment."
  )
}


## =========================================================
## 13. Create MaAsLin3 model formula
## =========================================================

# Subject is modeled as a fixed blocking factor.
#
# The coefficient for conditionPost-Abx therefore represents
# the Post-Abx versus Pre-Abx difference while accounting for
# subject-specific baseline differences.

maaslin_formula <- as.formula(
  paste0("~ ", condition_var, " + (1 | ", subject_var,")")
)

## =========================================================
## 14. Run MaAsLin3 across taxonomic levels
## =========================================================

maaslin_results <- list()
for (level in names(matrix_list)) {
  message(
    "Running MaAsLin3 for level: ",
    level
  )
  # MaAsLin3 expects:
  # rows    = samples
  # columns = microbial features
  feature_data <- as.data.frame(
    t(matrix_list[[level]])
  )
  # Ensure all abundance columns are numeric.
  feature_data[] <- lapply(
    feature_data,
    function(x) {
      as.numeric(as.character(x))
    }
  )
  rownames(feature_data) <- sample_order
  # Check alignment again before model fitting.
  if (!identical(
    rownames(feature_data),
    rownames(sample_metadata)
  )) {
    stop(
      "Feature data and metadata are not aligned for ",
      level,
      "."
    )
  }
  level_output <- file.path(
    out_dir_maaslin,
    tolower(level)
  )
  dir.create(
    level_output,
    recursive = TRUE,
    showWarnings = FALSE
  )
  fit <- maaslin3(
    input_data = feature_data,
    input_metadata = sample_metadata,
    output = level_output,
    formula = maaslin_formula,
    normalization = "TSS",
    transform = "LOG",
    min_prevalence = 0.25,
    min_abundance = 0,
    min_variance = 0,
    correction = "BH",
    standardize = TRUE,
    small_random_effects = TRUE,
    median_comparison_abundance = TRUE,
    median_comparison_prevalence = FALSE,
    augment = TRUE,
    max_significance = q_threshold,
    coef_plot_vars = "condition Post-Abx",
    heatmap_vars = "condition Post-Abx",
    plot_associations = TRUE,
    plot_summary_plot = TRUE,
    save_models = TRUE
  )
  maaslin_results[[level]] <- fit
}


## =========================================================
## 15. Import MaAsLin3 significant results from each level
## =========================================================

significant_results <- list()


for (level in taxonomic_levels) {
  
  level_dir <- file.path(
    out_dir_maaslin,
    tolower(level)
  )
  
  
  significant_file <- file.path(
    level_dir,
    "significant_results.tsv"
  )
  
  
  if (!file.exists(significant_file)) {
    
    warning(
      "significant_results.tsv not found for level: ",
      level
    )
    
    next
  }
  
  
  df <- read.delim(
    significant_file,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  
  # Add taxonomic level for combined export
  df$taxonomic_level <- level
  
  
  significant_results[[level]] <- df
}


## =========================================================
## 16. Combine significant results across taxonomic levels
## =========================================================

significant_results_combined <- bind_rows(
  significant_results
) %>%
  filter(
    !is.na(qval_individual),
    qval_individual <= 0.05
  ) %>%
  mutate(
    model = factor(
      model,
      levels = c("abundance", "prevalence")
    )
  ) %>%
  arrange(
    model
  )


## =========================================================
## 17. Export significant results to Excel
## =========================================================

significant_results_file <- file.path(
  out_dir_tables,
  "maaslin3_significant_results.xlsx"
)


wb <- createWorkbook()


# One combined sheet
addWorksheet(
  wb,
  "significant_results"
)

writeData(
  wb,
  sheet = "significant_results",
  x = significant_results_combined
)


# One sheet per taxonomic level
for (level in names(significant_results)) {
  
  addWorksheet(
    wb,
    sheetName = level
  )
  
  writeData(
    wb,
    sheet = level,
    x = significant_results[[level]]
  )
}


saveWorkbook(
  wb,
  file = significant_results_file,
  overwrite = TRUE
)


## =========================================================
## 18. Define abundance coefficient plot
## =========================================================

plot_maaslin_abundance <- function(
    df,
    level_name
) {
  
  plot_df <- df %>%
    filter(
      taxonomic_level == level_name,
      model == "abundance",
      !is.na(qval_individual),
      qval_individual <= 0.05,
      !is.na(coef)
    )
  
  
  if (nrow(plot_df) == 0) {
    return(NULL)
  }
  
  
  plot_df <- plot_df %>%
    mutate(
      
      direction = ifelse(
        coef > 0,
        comparison_condition,
        reference_condition
      ),
      
      direction = factor(
        direction,
        levels = c(
          reference_condition,
          comparison_condition
        )
      )
    )
  
  
  ggplot(
    plot_df,
    aes(
      x = reorder(feature, coef),
      y = coef,
      fill = direction
    )
  ) +
    
    geom_col() +
    
    geom_hline(
      yintercept = 0,
      linewidth = 0.4
    ) +
    
    coord_flip() +
    
    labs(
      title = paste(
        "Differential abundance at",
        level_name,
        "level"
      ),
      x = "",
      y = "MaAsLin3 coefficient",
      fill = ""
    ) +
    
    scale_fill_manual(
      values = c(
        "Pre-Abx" = "#87255B99",
        "Post-Abx" = "#3C548866"
      )
    ) +
    
    theme_minimal() +
    
    theme(
      legend.position = "bottom"
    )
}


## =========================================================
## 19. Generate abundance coefficient plots
## =========================================================

for (level in taxonomic_levels) {
  
  p <- plot_maaslin_abundance(
    df = significant_results_combined,
    level_name = level
  )
  
  
  if (!is.null(p)) {
    
    ggsave(
      filename = file.path(
        out_dir_figures,
        paste0(
          "maaslin3_",
          tolower(level),
          "_abundance_q05.pdf"
        )
      ),
      plot = p,
      width = 7,
      height = 5
    )
    
  } else {
    
    message(
      level,
      ": no significant abundance associations with q <= 0.05."
    )
  }
}


## =========================================================
## 20. Save results objects for downstream use
## =========================================================

saveRDS(
  significant_results_combined,
  file.path(
    out_dir_intermediate,
    "maaslin3_q05.rds"
  )
)


# =========================================================
## END OF SCRIPT
## =========================================================