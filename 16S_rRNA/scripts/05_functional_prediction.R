############################################################
# Script: 05_functional_prediction.R
# Purpose: Analyze PICRUSt2-predicted MetaCyc pathway
#          abundances and identify pathways associated with
#          antibiotic treatment using MaAsLin3 while
#          accounting for the paired Pre-Abx / Post-Abx
#          study design.
# Input: PICRUSt2 MetaCyc pathway abundance table and
#        curated sample metadata
# Output: MaAsLin3 results, significant MetaCyc pathways,
#         annotated tables, coefficient plots and session info
# Author: Bruna Toledo
############################################################


## =========================================================
## 1. Load libraries
## =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(openxlsx)
  library(maaslin3)
  library(MicrobiotaProcess)
})


## =========================================================
## 2. Define input and output paths
## =========================================================

metadata_file <-
  "results/intermediate/mpse_taxonomy.rds"

picrust_dir <-
  "picrust/all_output"

metacyc_annotation_file <-
  "picrust/METACYC_path_abun_unstrat_descrip.tsv"


out_dir_tables <-
  "results/tables/functional_prediction"

out_dir_figures <-
  "results/figures/functional_prediction"

out_dir_intermediate <-
  "results/intermediate"

out_dir_maaslin <-
  "results/maaslin3/functional_prediction/metacyc"

out_dir_env <-
  "environment"


dir.create(
  out_dir_tables,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  out_dir_figures,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  out_dir_intermediate,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  out_dir_maaslin,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  out_dir_env,
  recursive = TRUE,
  showWarnings = FALSE
)


## =========================================================
## 3. Analysis settings
## =========================================================

subject_var <- "subject"

condition_var <- "condition"

reference_condition <- "Pre-Abx"

comparison_condition <- "Post-Abx"

q_threshold <- 0.05


## =========================================================
## 4. Load metadata from MPSE object
## =========================================================

mpse <- readRDS(
  metadata_file
)


sample_metadata <- mp_extract_sample(
  mpse
) %>%
  as.data.frame() %>%
  dplyr::select(
    Sample,
    subject,
    condition
  )


if (anyDuplicated(
  sample_metadata$Sample
)) {
  
  stop(
    "Duplicated sample IDs detected in metadata."
  )
}


sample_metadata[[condition_var]] <- factor(
  sample_metadata[[condition_var]],
  levels = c(
    reference_condition,
    comparison_condition
  )
)


sample_metadata[[subject_var]] <- factor(
  sample_metadata[[subject_var]]
)


if (any(is.na(
  sample_metadata[[condition_var]]
))) {
  
  stop(
    "Unexpected values detected in condition."
  )
}


sample_metadata <- sample_metadata %>%
  column_to_rownames(
    "Sample"
  )


metadata_samples <- rownames(
  sample_metadata
)


## =========================================================
## 5. Check paired study structure
## =========================================================

subject_summary <- sample_metadata %>%
  rownames_to_column(
    "sample_id"
  ) %>%
  group_by(
    .data[[subject_var]]
  ) %>%
  summarise(
    n_samples = n(),
    n_conditions = n_distinct(
      .data[[condition_var]]
    ),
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


message(
  "Subjects included: ",
  n_distinct(
    sample_metadata[[subject_var]]
  )
)


message(
  "Samples included: ",
  nrow(sample_metadata)
)


## =========================================================
## 6. Define PICRUSt2 sample renaming map
## =========================================================

sample_labels <- c(
  
  "M061"  = "S6_T1",
  "M071"  = "S7_T1",
  "M081"  = "S8_T1",
  "M091"  = "S9_T1",
  "M101"  = "S10_T1",
  "M111"  = "S11_T1",
  "M121"  = "S12_T1",
  "M131"  = "S13_T1",
  "S15T1" = "S15_T1",
  "S16T1" = "S16_T1",
  "S2T1"  = "S2_T1",
  # Correcting S3 mislabelling
  "S3T1"  = "S3_T2",
  "S4T1"  = "S4_T1",
  "S5T1"  = "S5_T1",
  
  "M062"  = "S6_T2",
  "M072"  = "S7_T2",
  "M082"  = "S8_T2",
  "M092"  = "S9_T2",
  "M102"  = "S10_T2",
  "M112"  = "S11_T2",
  "M122"  = "S12_T2",
  "M132"  = "S13_T2",
  "S15T2" = "S15_T2",
  "S16T2" = "S16_T2",
  "S2T2"  = "S2_T2",
  # Correcting S3 mislabelling
  "S3T2"  = "S3_T1",
  "S4T2"  = "S4_T2",
  "S5T2"  = "S5_T2"
)


## =========================================================
## 7. Load PICRUSt2 MetaCyc abundance table
## =========================================================

metacyc_data <- read.delim(
  file.path(
    picrust_dir,
    "pathways_out",
    "path_abun_unstrat.tsv"
  ),
  row.names = 1,
  check.names = FALSE
)


## =========================================================
## 8. Rename and align PICRUSt2 samples
## =========================================================

rename_and_subset_columns <- function(
    df,
    sample_map,
    target_samples
) {
  
  new_names <- sample_map[
    colnames(df)
  ]
  
  
  if (any(is.na(new_names))) {
    
    missing_cols <- colnames(df)[
      is.na(new_names)
    ]
    
    stop(
      "Missing sample label mapping for columns: ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }
  
  
  colnames(df) <- unname(
    new_names
  )
  
  
  if (anyDuplicated(
    colnames(df)
  )) {
    
    stop(
      "Duplicated sample IDs detected after PICRUSt2 renaming."
    )
  }
  
  
  missing_target <- setdiff(
    target_samples,
    colnames(df)
  )
  
  
  if (length(missing_target) > 0) {
    
    stop(
      "The following metadata samples are missing ",
      "from the MetaCyc abundance table: ",
      paste(
        missing_target,
        collapse = ", "
      )
    )
  }
  
  
  df[
    ,
    target_samples,
    drop = FALSE
  ]
}


metacyc_abundance <- rename_and_subset_columns(
  df = metacyc_data,
  sample_map = sample_labels,
  target_samples = metadata_samples
)


## =========================================================
## 9. Check alignment
## =========================================================

if (!identical(
  colnames(metacyc_abundance),
  rownames(sample_metadata)
)) {
  
  stop(
    "MetaCyc abundance data and metadata are not aligned."
  )
}


## =========================================================
## 10. Report number of MetaCyc pathways
## =========================================================

metacyc_summary <- tibble(
  functional_level = "MetaCyc",
  n_features = nrow(
    metacyc_abundance
  )
)


print(
  metacyc_summary
)


## =========================================================
## 11. Export raw MetaCyc abundance table
## =========================================================

metacyc_export <- metacyc_abundance %>%
  as.data.frame() %>%
  rownames_to_column(
    "feature"
  )


write.xlsx(
  metacyc_export,
  file.path(
    out_dir_tables,
    "PICRUSt2_MetaCyc_abundance.xlsx"
  ),
  overwrite = TRUE
)


## =========================================================
## 12. Create MaAsLin3 model formula
## =========================================================

# Condition is the variable of interest.
#
# Subject is modeled as a random intercept to account
# for paired Pre-Abx/Post-Abx observations.

maaslin_formula <- as.formula(
  paste0(
    "~ ",
    condition_var,
    " + (1 | ",
    subject_var,
    ")"
  )
)


message(
  "MaAsLin3 formula: ",
  deparse(
    maaslin_formula
  )
)


## =========================================================
## 13. Prepare MetaCyc data for MaAsLin3
## =========================================================

# MaAsLin3 expects:
# rows    = samples
# columns = functional features

feature_data <- as.data.frame(
  t(
    metacyc_abundance
  )
)


feature_data[] <- lapply(
  feature_data,
  function(x) {
    as.numeric(
      as.character(x)
    )
  }
)


rownames(feature_data) <-
  metadata_samples


if (!identical(
  rownames(feature_data),
  rownames(sample_metadata)
)) {
  
  stop(
    "Feature data and metadata are not aligned."
  )
}


## =========================================================
## 14. Run MaAsLin3 for MetaCyc pathways
## =========================================================

maaslin_result_picrust <- maaslin3(
  
  input_data = feature_data,
  
  input_metadata = sample_metadata,
  
  output = out_dir_maaslin,
  
  formula = maaslin_formula,
  
  normalization = "TSS",
  
  transform = "LOG",
  
  min_prevalence = 0,
  
  min_abundance = 0,
  
  min_variance = 0,
  
  correction = "BH",
  
  standardize = FALSE,
  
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


## =========================================================
## 15. Import significant MaAsLin3 results
## =========================================================

significant_file_picrust <- file.path(
  out_dir_maaslin,
  "significant_results.tsv"
)


if (!file.exists(
  significant_file_picrust
)) {
  
  stop(
    "MaAsLin3 significant_results.tsv was not found."
  )
}


significant_results_picrust <- read.delim(
  significant_file_picrust,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
) %>%
  filter(
    metadata == condition_var,
    !is.na(qval_individual),
    qval_individual <= q_threshold
  ) %>%
  mutate(
    model = factor(
      model,
      levels = c(
        "abundance",
        "prevalence"
      )
    )
  ) %>%
  arrange(
    model,
    qval_individual
  )


## =========================================================
## 16. Add MetaCyc pathway descriptions
## =========================================================

metacyc_meta <- read.delim(
  metacyc_annotation_file,
  row.names = 1,
  check.names = FALSE
)


metacyc_description <- tibble::tibble(
  feature = rownames(metacyc_meta),
  description = metacyc_meta$description
)


significant_results_picrust <- dplyr::bind_rows(
  significant_results_picrust
) %>%
  dplyr::left_join(
    metacyc_description,
    by = "feature"
  )

significant_results_picrust <- significant_results_picrust[,c(1,16,2:15)]


## =========================================================
## 17. Export significant MetaCyc results
## =========================================================

write.xlsx(
  significant_results_picrust,
  file.path(
    out_dir_tables,
    "PICRUSt2_MetaCyc_MaAsLin3_significant.xlsx"
  ),
  overwrite = TRUE
)


## =========================================================
## 18. Define abundance coefficient plot
## =========================================================

plot_metacyc_abundance <- function(
    df,
    top_n = 40
) {
  
  plot_df <- df %>%
    filter(
      model == "abundance",
      !is.na(qval_individual),
      qval_individual <= q_threshold,
      !is.na(coef)
    )
  
  
  if (nrow(plot_df) == 0) {
    
    return(NULL)
  }
  
  
  plot_df <- plot_df %>%
    mutate(
      
      plot_label = ifelse(
        is.na(description) |
          description == "",
        feature,
        description
      )
    ) %>%
    slice_max(
      order_by = abs(coef),
      n = min(
        top_n,
        nrow(plot_df)
      ),
      with_ties = FALSE
    ) %>%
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
      x = reorder(
        plot_label,
        coef
      ),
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
      title = "Differentially abundant MetaCyc pathways",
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
## 19. Generate abundance coefficient plot
## =========================================================

p_metacyc <- plot_metacyc_abundance(
  df = significant_results_picrust,
  top_n = 40
)


if (!is.null(
  p_metacyc
)) {
  
  ggsave(
    filename = file.path(
      out_dir_figures,
      "PICRUSt2_MetaCyc_MaAsLin3_abundance_q05.pdf"
    ),
    plot = p_metacyc,
    width = 12,
    height = 6
  )
  
} else {
  
  message(
    "No significant MetaCyc abundance associations ",
    "with q <= ",
    q_threshold,
    "."
  )
}


## =========================================================
## 20. Save result objects
## =========================================================

saveRDS(
  significant_results_picrust,
  file.path(
    out_dir_intermediate,
    "PICRUSt2_MetaCyc_MaAsLin3_q05.rds"
  )
)


## =========================================================
## 21. Save analysis settings
## =========================================================

analysis_settings_picrust <- tibble(
  
  parameter = c(
    "functional_profile",
    "model_formula",
    "reference_condition",
    "comparison_condition",
    "subject_variable",
    "normalization",
    "transform",
    "min_prevalence",
    "min_abundance",
    "min_variance",
    "small_random_effects",
    "multiple_testing_correction",
    "significance_threshold"
  ),
  
  value = c(
    "MetaCyc",
    deparse(
      maaslin_formula
    ),
    reference_condition,
    comparison_condition,
    subject_var,
    "TSS",
    "LOG",
    "0",
    "0",
    "0",
    "TRUE",
    "BH",
    paste0(
      "qval_individual <= ",
      q_threshold
    )
  )
)


write.xlsx(
  list(
    Analysis_settings = analysis_settings_picrust ,
    MetaCyc_summary = metacyc_summary,
    Subject_summary = subject_summary
  ),
  file = file.path(
    out_dir_tables,
    "PICRUSt2_MetaCyc_MaAsLin3_analysis_settings.xlsx"
  ),
  overwrite = TRUE
)


## =========================================================
## 22. Save session information
## =========================================================

session_file <- file.path(
  out_dir_env,
  "sessionInfo_16S.txt"
)


writeLines(
  capture.output(
    sessionInfo()
  ),
  session_file
)


## =========================================================
## END OF SCRIPT
## =========================================================