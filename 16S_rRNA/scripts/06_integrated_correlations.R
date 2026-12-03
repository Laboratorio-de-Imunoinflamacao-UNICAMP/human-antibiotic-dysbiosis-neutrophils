# =========================================================
# Script: 06_integrated_correlations.R
# Project: Antibiotic-induced dysbiosis study
# Purpose: evaluate associations among gut microbiota, SCFA,
#          and cytokines across antibiotic treatment
#          using correlation analysis with permutation-based
#          p-values and BH multiple-testing correction
# 
# Author: Vinicius Rodovalho (updated by Bruna Toledo)
# =========================================================

# ---------------------------------------------------------
# 1) Load libraries
# ---------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(igraph)
  library(ggraph)
  library(readxl)
  library(svglite)
  library(ggplot2)
  library(ggrepel)
  library(stringr)
  library(openxlsx)
  library(correlation)
})

# WGCNA is only required when correlation_method = "biweight".
# It is therefore called explicitly as WGCNA::bicor() below.


# ---------------------------------------------------------
# 3) Analysis parameters
# ---------------------------------------------------------
# Taxonomic level to include in the correlation analysis.
# Options: "Phylum", "Class", "Order", "Family", "Genus", or "all".
# When "all" is selected, taxa from all five taxonomic levels are
# combined into a single abundance table.
tax_level <- "all"

# Correlation method.
# Options: "spearman", "kendall", "pearson", or "biweight".
correlation_method <- "spearman"

# Thresholds used to define correlations retained for the network.
r_threshold <- 0.5
p_adj_threshold <- 0.05

# Number of permutations used to obtain empirical p-values.
n_perm <- 999

# Restrict taxa to MaAsLin3-significant features before correlation.
use_maaslin_filter <- TRUE

# MaAsLin3 result columns.
maaslin_feature_col <- "feature"
maaslin_qval_col <- "qval_joint"
maaslin_qval_cutoff <- 0.05
maaslin_level_col <- "taxonomic_level"

# Metadata columns present in each input table.
meta_cols <- c(
  "SampleID",
  "Subject",
  "Condition"
)

# Colors used for condition-specific points in scatter plots.
condition_colors <- c(
  "Pre-Abx" = "#4C72B0",
  "Post-Abx" = "#C44E52"
)


# ---------------------------------------------------------
# 4) Define input and output directories
# ---------------------------------------------------------
data_dir <- file.path("datasets")

save_name <- paste(
  "correlations",
  tax_level,
  correlation_method,
  sep = "_"
)

tables_dir <- paste0(
  "tables_",
  save_name
)

figures_dir <- paste0(
  "figures_",
  save_name
)

figures_tiff_dir <- file.path(
  figures_dir,
  "TIFF"
)

figures_svg_dir <- file.path(
  figures_dir,
  "SVG"
)

dir.create(
  tables_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  figures_tiff_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  figures_svg_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ---------------------------------------------------------
# 5) Helper functions: input and feature-name cleaning
# ---------------------------------------------------------
clean_names_trim <- function(df) {
  df %>%
    rename_with(str_trim)
}

read_tsv_clean <- function(file) {
  read_tsv(
    file.path(
      data_dir,
      file
    ),
    na = c(
      "NA",
      "na",
      ""
    ),
    show_col_types = FALSE
  ) %>%
    clean_names_trim()
}

# Normalize feature names to facilitate matching between the abundance
# tables and MaAsLin3 output despite differences in punctuation or case.
norm_name <- function(x) {
  x %>%
    as.character() %>%
    str_replace_all(
      "[ .()\\[\\]/,-]+",
      "_"
    ) %>%
    str_replace_all(
      "_+",
      "_"
    ) %>%
    str_replace_all(
      "^_|_$",
      ""
    ) %>%
    tolower()
}

# ---------------------------------------------------------
# save plots
# ---------------------------------------------------------
save_plot_formats <- function(
    plot,
    filename_base,
    width = 8,
    height = 6,
    dpi = 600
) {
  
  ggsave(
    filename = file.path(
      figures_tiff_dir,
      paste0(
        filename_base,
        ".tiff"
      )
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    compression = "lzw"
  )
  
  ggsave(
    filename = file.path(
      figures_svg_dir,
      paste0(
        filename_base,
        ".svg"
      )
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = "svg"
  )
}

# ---------------------------------------------------------
# 6) Load input data
# ---------------------------------------------------------
class_abundance <- read_tsv_clean(
  "class_abundance.tsv"
)

genus_abundance <- read_tsv_clean(
  "genus_abundance.tsv"
)

phylum_abundance <- read_tsv_clean(
  "phylum_abundance.tsv"
)

family_abundance <- read_tsv_clean(
  "family_abundance.tsv"
)

order_abundance <- read_tsv_clean(
  "order_abundance.tsv"
)

cytokines <- read_tsv_clean(
  "cytokines.tsv"
)

scfa <- read_tsv_clean(
  "scfa.tsv"
)

maaslin3_significant_results <- read_excel(
  file.path(
    data_dir,
    "maaslin3_significant_results.xlsx"
  )
) %>%
  clean_names_trim()


# ---------------------------------------------------------
# 7) Select taxonomic abundance table
# ---------------------------------------------------------
if (tolower(tax_level) == "all") {

  abundance_tables <- list(
    phylum_abundance,
    class_abundance,
    order_abundance,
    family_abundance,
    genus_abundance
  )

  # Confirm identical SampleID ordering across abundance tables.
  ids_reference <- abundance_tables[[1]]$SampleID

  stopifnot(
    all(
      vapply(
        abundance_tables,
        function(df) {
          identical(
            df$SampleID,
            ids_reference
          )
        },
        logical(1)
      )
    )
  )

  taxa_raw <- abundance_tables[[1]]

  for (df in abundance_tables[-1]) {
    taxa_raw <- bind_cols(
      taxa_raw,
      df %>%
        select(
          -all_of(meta_cols)
        )
    )
  }

  # Taxonomic prefixes should make feature names unique across levels.
  duplicated_features <- names(taxa_raw)[
    duplicated(
      names(taxa_raw)
    )
  ]

  if (length(duplicated_features) > 0) {
    stop(
      "Duplicate feature names across taxonomic levels: ",
      paste(
        head(
          duplicated_features,
          5
        ),
        collapse = ", "
      )
    )
  }

  message(
    "tax_level = 'all': combined ",
    ncol(taxa_raw) - length(meta_cols),
    " taxa across five taxonomic levels."
  )

} else {

  taxa_raw <- switch(
    tolower(tax_level),
    phylum = phylum_abundance,
    class = class_abundance,
    order = order_abundance,
    family = family_abundance,
    genus = genus_abundance,
    stop(
      "Unknown tax_level: ",
      tax_level
    )
  )
}


# ---------------------------------------------------------
# 8) Restrict taxa to MaAsLin3-significant features
# ---------------------------------------------------------
if (use_maaslin_filter) {

  stopifnot(
    maaslin_feature_col %in%
      names(maaslin3_significant_results)
  )

  maaslin_filtered <- maaslin3_significant_results

  # When a single taxonomic level is analyzed, retain only the
  # corresponding MaAsLin3 rows. For tax_level = "all", retain all levels.
  if (
    tolower(tax_level) != "all" &&
      maaslin_level_col %in% names(maaslin_filtered)
  ) {

    maaslin_filtered <- maaslin_filtered %>%
      filter(
        tolower(
          .data[[maaslin_level_col]]
        ) == tolower(tax_level)
      )
  }

  # Apply the MaAsLin3 q-value threshold when the specified column exists.
  if (
    !is.na(maaslin_qval_col) &&
      maaslin_qval_col %in% names(maaslin_filtered)
  ) {

    maaslin_filtered <- maaslin_filtered %>%
      filter(
        .data[[maaslin_qval_col]] <
          maaslin_qval_cutoff
      )
  }

  significant_features_normalized <- unique(
    norm_name(
      maaslin_filtered[[maaslin_feature_col]]
    )
  )

  abundance_feature_columns <- setdiff(
    names(taxa_raw),
    meta_cols
  )

  abundance_feature_columns_normalized <- norm_name(
    abundance_feature_columns
  )

  keep_columns <- abundance_feature_columns[
    abundance_feature_columns_normalized %in%
      significant_features_normalized
  ]

  message(
    "MaAsLin3-significant ",
    tax_level,
    " features: ",
    length(significant_features_normalized)
  )

  message(
    "Matched in abundance table: ",
    length(keep_columns),
    " of ",
    length(abundance_feature_columns),
    " taxa."
  )

  if (length(keep_columns) == 0) {

    warning(
      "No taxa matched the MaAsLin3 features. ",
      "Check feature names and taxonomic level. ",
      "Proceeding without the MaAsLin3 taxa filter."
    )

  } else {

    unmatched_features <- setdiff(
      significant_features_normalized,
      abundance_feature_columns_normalized
    )

    if (length(unmatched_features) > 0) {
      message(
        "Unmatched MaAsLin3 features (first 10):"
      )
      print(
        head(
          unmatched_features,
          10
        )
      )
    }

    taxa_raw <- taxa_raw %>%
      select(
        all_of(meta_cols),
        all_of(keep_columns)
      )
  }
}


# ---------------------------------------------------------
# 9) Transform microbiota, cytokine, and SCFA data
# ---------------------------------------------------------
# CLR transformation is applied to taxonomic relative abundances.
# A pseudocount equal to half of the minimum non-zero abundance is used
# when a pseudocount is not explicitly supplied.
clr_transform <- function(
    df,
    id_cols = meta_cols,
    pseudocount = NULL
) {

  features <- df %>%
    select(
      -all_of(id_cols)
    )

  feature_matrix <- as.matrix(features)

  if (is.null(pseudocount)) {
    pseudocount <- min(
      feature_matrix[feature_matrix > 0],
      na.rm = TRUE
    ) / 2
  }

  feature_matrix <- feature_matrix + pseudocount

  log_matrix <- log(
    feature_matrix
  )

  clr_matrix <- sweep(
    log_matrix,
    1,
    rowMeans(log_matrix),
    "-"
  )

  bind_cols(
    df %>%
      select(
        all_of(id_cols)
      ),
    as.data.frame(clr_matrix)
  )
}

# Z-score transformation is applied to cytokine and SCFA variables.
zscore_transform <- function(
    df,
    id_cols = meta_cols
) {

  features <- df %>%
    select(
      -all_of(id_cols)
    )

  standardized <- features %>%
    mutate(
      across(
        everything(),
        ~ (. - mean(., na.rm = TRUE)) /
          sd(., na.rm = TRUE)
      )
    )

  bind_cols(
    df %>%
      select(
        all_of(id_cols)
      ),
    standardized
  )
}

taxa_clr <- clr_transform(
  taxa_raw
)

cytokines_z <- zscore_transform(
  cytokines
)

scfa_z <- zscore_transform(
  scfa
)


# ---------------------------------------------------------
# 10) Identify common samples across all datasets
# ---------------------------------------------------------
common_ids <- Reduce(
  intersect,
  list(
    taxa_clr$SampleID,
    cytokines_z$SampleID,
    scfa_z$SampleID
  )
)

message(
  "Samples present in all three datasets: ",
  length(common_ids)
)

message(
  paste(
    sort(common_ids),
    collapse = ", "
  )
)


# ---------------------------------------------------------
# 11) Build feature matrices
# ---------------------------------------------------------
to_feature_matrix <- function(
    df,
    ids,
    id_cols = meta_cols
) {

  df <- df %>%
    filter(
      SampleID %in% ids
    ) %>%
    arrange(
      match(
        SampleID,
        ids
      )
    )

  ids_ordered <- df$SampleID

  output <- df %>%
    select(
      -all_of(id_cols)
    ) %>%
    as.data.frame()

  rownames(output) <- ids_ordered

  output
}

# Remove zero-variance variables because their correlations are undefined.
drop_constant <- function(mat) {

  keep <- vapply(
    mat,
    function(column) {
      sd_value <- sd(
        column,
        na.rm = TRUE
      )

      !is.na(sd_value) &&
        sd_value > 0
    },
    logical(1)
  )

  mat[
    ,
    keep,
    drop = FALSE
  ]
}

taxa_mat <- to_feature_matrix(
  taxa_clr,
  common_ids
) %>%
  drop_constant()

cyto_mat <- to_feature_matrix(
  cytokines_z,
  common_ids
) %>%
  drop_constant()

scfa_mat <- to_feature_matrix(
  scfa_z,
  common_ids
) %>%
  drop_constant()

condition_df <- taxa_clr %>%
  filter(
    SampleID %in% common_ids
  ) %>%
  transmute(
    sample = SampleID,
    condition = Condition
  )

message(
  "Features after filtering — taxa: ",
  ncol(taxa_mat),
  " | cytokines: ",
  ncol(cyto_mat),
  " | SCFA: ",
  ncol(scfa_mat)
)


# ---------------------------------------------------------
# 12) Correlation helper functions
# ---------------------------------------------------------
fast_cor <- function(
    x,
    y,
    method
) {

  switch(
    method,
    pearson = cor(
      x,
      y,
      method = "pearson",
      use = "pairwise.complete.obs"
    ),
    spearman = cor(
      x,
      y,
      method = "spearman",
      use = "pairwise.complete.obs"
    ),
    kendall = cor(
      x,
      y,
      method = "kendall",
      use = "pairwise.complete.obs"
    ),
    biweight = WGCNA::bicor(
      x,
      y
    )
  )
}

correlation_methods <- c(
  correlation_method
)

get_coef_col <- function(df) {
  intersect(
    names(df),
    c(
      "r",
      "rho",
      "tau",
      "coefficient"
    )
  )[1]
}


# ---------------------------------------------------------
# 13) Run permutation-based correlation analysis
# ---------------------------------------------------------
# Every variable in X is correlated with every variable in Y.
# Empirical p-values are generated by repeatedly shuffling the rows of X,
# which breaks the X-Y sample correspondence while preserving the internal
# structure of each data block. BH correction is then applied within each
# comparison and correlation method.
run_correlations <- function(
    X_df,
    Y_df,
    X_role,
    Y_role,
    methods = correlation_methods,
    n_perm = 999,
    seed = 42
) {
  
  set.seed(seed)
  
  lapply(
    methods,
    function(method) {
      
      # ---------------------------------------------------
      # Observed correlations
      # ---------------------------------------------------
      observed <- correlation::correlation(
        X_df,
        Y_df,
        method = method,
        p_adjust = "none"
      ) %>%
        as.data.frame() %>%
        mutate(
          method = method
        )
      
      coefficient_column <- get_coef_col(
        observed
      )
      
      observed_rho <- observed[[
        coefficient_column
      ]]
      
      pairs <- observed[
        ,
        c(
          "Parameter1",
          "Parameter2"
        )
      ]
      
      
      # ---------------------------------------------------
      # Permutation distribution
      # ---------------------------------------------------
      permuted_rhos <- replicate(
        n_perm,
        {
          
          shuffled <- X_df[
            sample(
              nrow(X_df)
            ),
            ,
            drop = FALSE
          ]
          
          mapply(
            function(parameter_1, parameter_2) {
              
              fast_cor(
                shuffled[[parameter_1]],
                Y_df[[parameter_2]],
                method
              )
              
            },
            pairs$Parameter1,
            pairs$Parameter2
          )
        }
      )
      
      
      # replicate() returns a vector instead of a matrix
      # when only one correlation pair is evaluated.
      if (is.null(dim(permuted_rhos))) {
        
        permuted_rhos <- matrix(
          permuted_rhos,
          nrow = 1
        )
      }
      
      
      # ---------------------------------------------------
      # Empirical permutation p-values
      # +1 correction:
      #
      # p = (number of permuted statistics at least as
      #      extreme as observed + 1) /
      #     (number of valid permutations + 1)
      #
      # This prevents empirical p-values equal to zero.
      # ---------------------------------------------------
      n_extreme <- rowSums(
        abs(permuted_rhos) >=
          abs(observed_rho),
        na.rm = TRUE
      )
      
      n_valid_perm <- rowSums(
        !is.na(permuted_rhos)
      )
      
      observed$p_perm <- (
        n_extreme + 1
      ) / (
        n_valid_perm + 1
      )
      
      
      # ---------------------------------------------------
      # Standardize coefficient name and add comparison
      # ---------------------------------------------------
      observed <- observed %>%
        rename(
          rho = all_of(
            coefficient_column
          )
        ) %>%
        mutate(
          comparison = paste(
            X_role,
            "vs",
            Y_role
          )
        )
      
      observed
    }
  ) %>%
    
    bind_rows() %>%
    
    # -----------------------------------------------------
  # BH multiple-testing correction
  # -----------------------------------------------------
  group_by(
    method
  ) %>%
    
    mutate(
      p_perm_adj = p.adjust(
        p_perm,
        method = "BH"
      )
    ) %>%
    
    ungroup()
}

cor_taxa_cyto <- run_correlations(
  taxa_mat,
  cyto_mat,
  "Taxa",
  "Cytokines",
  n_perm = n_perm
)

cor_taxa_scfa <- run_correlations(
  taxa_mat,
  scfa_mat,
  "Taxa",
  "SCFA",
  n_perm = n_perm
)

cor_cyto_scfa <- run_correlations(
  cyto_mat,
  scfa_mat,
  "Cytokines",
  "SCFA",
  n_perm = n_perm
)

cor_results <- bind_rows(
  cor_taxa_cyto,
  cor_taxa_scfa,
  cor_cyto_scfa
)


# ---------------------------------------------------------
# 14) Retain significant correlations
# ---------------------------------------------------------
cor_sig <- cor_results %>%
  filter(
    abs(rho) > r_threshold,
    p_perm_adj < p_adj_threshold
  )

edges <- cor_sig %>%
  select(
    Parameter1,
    Parameter2,
    rho,
    p_perm_adj,
    method,
    comparison
  )


# ---------------------------------------------------------
# 15) Build correlation network
# ---------------------------------------------------------
if (nrow(edges) > 0) {

  correlation_network <- graph_from_data_frame(
    edges,
    directed = FALSE
  )

  taxa_nodes <- colnames(
    taxa_mat
  )

  cytokine_nodes <- colnames(
    cyto_mat
  )

  scfa_nodes <- colnames(
    scfa_mat
  )

  V(correlation_network)$type <- dplyr::case_when(
    V(correlation_network)$name %in% taxa_nodes ~ "Bacteria",
    V(correlation_network)$name %in% cytokine_nodes ~ "Cytokine",
    V(correlation_network)$name %in% scfa_nodes ~ "SCFA",
    TRUE ~ "Other"
  )
  
  nodes <- tibble(
    node = V(correlation_network)$name,
    type = V(correlation_network)$type,
    degree = igraph::degree(
      correlation_network
    ),
    strength = igraph::strength(
      correlation_network,
      weights = abs(
        E(correlation_network)$rho
      )
    )
  )

  p_network <- ggraph(
    correlation_network,
    layout = "fr"
  ) +
    geom_edge_link(
      aes(
        width = abs(rho),
        colour = rho
      ),
      alpha = 0.45
    ) +
    geom_node_point(
      aes(
        shape = type
      ),
      size = 4
    ) +
    geom_node_text(
      aes(
        label = name
      ),
      repel = TRUE,
      size = 3
    ) +
    scale_edge_colour_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(
        -1,
        1
      ),
      name = "Correlation"
    ) +
    scale_edge_width_continuous(
      range = c(
        0.5,
        3
      ),
      name = "abs(rho)"
    ) +
    scale_shape_manual(
      values = c(
        Bacteria = 16,
        Cytokine = 17,
        SCFA = 15,
        Other = 4
      ),
      name = "Node type"
    ) +
    theme_void()

  print(
    p_network
  )

  save_plot_formats(
    plot = p_network,
    filename_base = paste0(
      "correlation_network_",
      correlation_method
    ),
    width = 10,
    height = 8
  )

} else {

  nodes <- tibble(
    node = character(),
    type = character(),
    degree = numeric(),
    strength = numeric()
  )

  message(
    "No significant correlations detected. Network not created."
  )
}

# ---------------------------------------------------------
# Build correlation network - Filtered by strength
# ---------------------------------------------------------
if (nrow(edges) > 0) {
  
  correlation_network <- graph_from_data_frame(
    edges,
    directed = FALSE
  )
  
  taxa_nodes <- colnames(
    taxa_mat
  )
  
  cytokine_nodes <- colnames(
    cyto_mat
  )
  
  scfa_nodes <- colnames(
    scfa_mat
  )
  
  V(correlation_network)$type <- dplyr::case_when(
    V(correlation_network)$name %in% taxa_nodes ~ "Bacteria",
    V(correlation_network)$name %in% cytokine_nodes ~ "Cytokine",
    V(correlation_network)$name %in% scfa_nodes ~ "SCFA",
    TRUE ~ "Other"
  )
  
  nodes <- tibble(
    node = V(correlation_network)$name,
    type = V(correlation_network)$type,
    degree = igraph::degree(
      correlation_network
    ),
    strength = igraph::strength(
      correlation_network,
      weights = abs(
        E(correlation_network)$rho
      )
    )
  )
  
  
  # -------------------------------------------------------
  # Filter bacterial taxa by strength for visualization
  # -------------------------------------------------------
  strength_threshold <- 1
  
  selected_bacteria <- nodes %>%
    filter(
      type == "Bacteria",
      strength >= strength_threshold
    ) %>%
    pull(
      node
    )
  
  
  # -------------------------------------------------------
  # Keep all cytokines and SCFA
  # -------------------------------------------------------
  selected_nodes <- c(
    selected_bacteria,
    nodes %>%
      filter(
        type %in% c(
          "Cytokine",
          "SCFA"
        )
      ) %>%
      pull(
        node
      )
  )
  
  
  # -------------------------------------------------------
  # Filter edges for visualization
  # -------------------------------------------------------
  edges_plot <- edges %>%
    filter(
      Parameter1 %in% selected_nodes,
      Parameter2 %in% selected_nodes
    )
  
  
  # -------------------------------------------------------
  # Rebuild filtered network
  # -------------------------------------------------------
  correlation_network_plot <- graph_from_data_frame(
    edges_plot,
    directed = FALSE
  )
  
  
  V(correlation_network_plot)$type <- dplyr::case_when(
    V(correlation_network_plot)$name %in% taxa_nodes ~ "Bacteria",
    V(correlation_network_plot)$name %in% cytokine_nodes ~ "Cytokine",
    V(correlation_network_plot)$name %in% scfa_nodes ~ "SCFA",
    TRUE ~ "Other"
  )
  
  
  # -------------------------------------------------------
  # Plot network
  # -------------------------------------------------------
  p_network <- ggraph(
    correlation_network_plot,
    layout = "fr"
  ) +
    geom_edge_link(
      aes(
        width = abs(rho),
        colour = rho
      ),
      alpha = 0.45
    ) +
    geom_node_point(
      aes(
        shape = type
      ),
      size = 4
    ) +
    geom_node_text(
      aes(
        label = name
      ),
      repel = TRUE,
      size = 3
    ) +
    scale_edge_colour_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(
        -1,
        1
      ),
      name = "Correlation"
    ) +
    scale_edge_width_continuous(
      range = c(
        0.5,
        3
      ),
      name = "abs(rho)"
    ) +
    scale_shape_manual(
      values = c(
        Bacteria = 16,
        Cytokine = 17,
        SCFA = 15,
        Other = 4
      ),
      name = "Node type"
    ) +
    theme_void()
  
  print(
    p_network
  )
  
  save_plot_formats(
    plot = p_network,
    filename_base = paste0(
      "correlation_network_strength_",
      correlation_method
    ),
    width = 10,
    height = 8
  )
  
} else {
  
  nodes <- tibble(
    node = character(),
    type = character(),
    degree = numeric(),
    strength = numeric()
  )
  
  message(
    "No significant correlations detected. Network not created."
  )
}

# ---------------------------------------------------------
# Build correlation network - Chord Diagram
# ---------------------------------------------------------


library(circlize)
library(scales)
library(ComplexHeatmap)
library(grid)


if (nrow(edges) > 0) {
  
  # -------------------------------------------------------
  # Build graph and node metrics
  # -------------------------------------------------------
  correlation_network <- graph_from_data_frame(
    edges,
    directed = FALSE
  )
  
  taxa_nodes <- colnames(
    taxa_mat
  )
  
  cytokine_nodes <- colnames(
    cyto_mat
  )
  
  scfa_nodes <- colnames(
    scfa_mat
  )
  
  V(correlation_network)$type <- dplyr::case_when(
    V(correlation_network)$name %in% taxa_nodes ~ "Bacteria",
    V(correlation_network)$name %in% cytokine_nodes ~ "Cytokine",
    V(correlation_network)$name %in% scfa_nodes ~ "SCFA",
    TRUE ~ "Other"
  )
  
  nodes <- tibble(
    node = V(correlation_network)$name,
    type = V(correlation_network)$type,
    degree = igraph::degree(
      correlation_network
    ),
    strength = igraph::strength(
      correlation_network,
      weights = abs(
        E(correlation_network)$rho
      )
    )
  )
  
  
  # -------------------------------------------------------
  # Filter bacterial taxa by node strength for visualization
  # -------------------------------------------------------
  strength_threshold <- 1
  
  selected_bacteria <- nodes %>%
    filter(
      type == "Bacteria",
      strength >= strength_threshold
    ) %>%
    pull(
      node
    )
  
  
  # -------------------------------------------------------
  # Keep all cytokines and SCFA
  # -------------------------------------------------------
  selected_nodes <- c(
    selected_bacteria,
    cytokine_nodes[
      cytokine_nodes %in% nodes$node
    ],
    scfa_nodes[
      scfa_nodes %in% nodes$node
    ]
  )
  
  
  # -------------------------------------------------------
  # Retain edges connecting selected nodes
  # -------------------------------------------------------
  chord_edges <- edges %>%
    filter(
      Parameter1 %in% selected_nodes,
      Parameter2 %in% selected_nodes
    ) %>%
    mutate(
      abs_rho = abs(
        rho
      )
    )
  
  
  # -------------------------------------------------------
  # Non-linear color mapping
  # Higher gamma increases visual separation between
  # moderate and strong correlations
  # -------------------------------------------------------
  color_gamma <- 2
  
  
  # -------------------------------------------------------
  # Continuous correlation color scale
  # -------------------------------------------------------
  cor_col_fun <- circlize::colorRamp2(
    c(
      -1,
      0,
      1
    ),
    c(
      "#9191D5",
      "white",
      "#FF8787"
    )
  )
  
  
  # -------------------------------------------------------
  # Add transformed values for color mapping
  # rho itself is not modified
  # -------------------------------------------------------
  chord_edges <- chord_edges %>%
    mutate(
      rho_color = sign(
        rho
      ) * abs(
        rho
      )^color_gamma,
      
      link_col = cor_col_fun(
        rho_color
      )
    )
  
  
  # -------------------------------------------------------
  # Legend values
  # Labels show original rho values
  # Positions use transformed color scale
  # -------------------------------------------------------
  legend_rho <- c(
    -1,
    -0.5,
    0,
    0.5,
    1
  )
  
  legend_at <- sign(
    legend_rho
  ) * abs(
    legend_rho
  )^color_gamma
  
  legend_labels <- formatC(
    legend_rho,
    format = "f",
    digits = 1
  )
  
  
  # -------------------------------------------------------
  # Define node order
  # Cytokines -> SCFA -> Bacteria
  # -------------------------------------------------------
  cytokine_order <- nodes %>%
    filter(
      node %in% selected_nodes,
      type == "Cytokine"
    ) %>%
    arrange(
      desc(degree),
      desc(strength),
      node
    ) %>%
    pull(
      node
    )
  
  scfa_order <- nodes %>%
    filter(
      node %in% selected_nodes,
      type == "SCFA"
    ) %>%
    arrange(
      desc(degree),
      desc(strength),
      node
    ) %>%
    pull(
      node
    )
  
  bacteria_order <- nodes %>%
    filter(
      node %in% selected_nodes,
      type == "Bacteria"
    ) %>%
    arrange(
      desc(strength),
      desc(degree),
      node
    ) %>%
    pull(
      node
    )
  
  sector_order <- c(
    cytokine_order,
    scfa_order,
    bacteria_order
  )
  
  
  # -------------------------------------------------------
  # Node colors by biological type
  # -------------------------------------------------------
  grid_colors <- nodes %>%
    filter(
      node %in% selected_nodes
    ) %>%
    mutate(
      color = case_when(
        type == "Bacteria" ~ "#66C2A5",
        type == "Cytokine" ~ "#FC8D62",
        type == "SCFA" ~ "#E78AC3",
        TRUE ~ "grey70"
      )
    ) %>%
    select(
      node,
      color
    ) %>%
    tibble::deframe()
  
  
  # -------------------------------------------------------
  # Helper to draw chord diagram
  # -------------------------------------------------------
  draw_chord_plot <- function() {
    
    circos.clear()
    
    circos.par(
      start.degree = 90,
      
      gap.degree = c(
        rep(
          3,
          length(cytokine_order) - 1
        ),
        10,
        rep(
          3,
          length(scfa_order) - 1
        ),
        14,
        rep(
          1,
          length(bacteria_order) - 1
        ),
        14
      ),
      
      track.margin = c(
        0.01,
        0.01
      ),
      
      cell.padding = c(
        0,
        0,
        0,
        0
      ),
      
      canvas.xlim = c(
        -1.45,
        1.55
      ),
      
      canvas.ylim = c(
        -1.45,
        1.30
      ),
      
      points.overflow.warning = FALSE
    )
    
    
    # -----------------------------------------------------
    # Chord links
    # Width = abs(rho)
    # Color = transformed rho
    # -----------------------------------------------------
    chordDiagram(
      x = chord_edges %>%
        select(
          from = Parameter1,
          to = Parameter2,
          value = abs_rho
        ),
      
      order = sector_order,
      
      grid.col = grid_colors,
      
      col = chord_edges$link_col,
      
      transparency = 0,
      
      annotationTrack = "grid",
      
      preAllocateTracks = list(
        track.height = 0.16
      ),
      
      directional = 0,
      
      link.sort = TRUE,
      
      link.largest.ontop = TRUE
    )
    
    
    # -----------------------------------------------------
    # Node labels
    # -----------------------------------------------------
    circos.trackPlotRegion(
      track.index = 1,
      
      panel.fun = function(x, y) {
        
        sector_name <- get.cell.meta.data(
          "sector.index"
        )
        
        xlim <- get.cell.meta.data(
          "xlim"
        )
        
        ylim <- get.cell.meta.data(
          "ylim"
        )
        
        circos.text(
          x = mean(
            xlim
          ),
          
          y = ylim[1] + 0.35,
          
          labels = sector_name,
          
          facing = "clockwise",
          
          niceFacing = TRUE,
          
          adj = c(
            0,
            0.5
          ),
          
          cex = 0.65
        )
      },
      
      bg.border = NA
    )
    
    
    # -----------------------------------------------------
    # Vertical correlation legend
    # -----------------------------------------------------
    cor_legend <- ComplexHeatmap::Legend(
      title = "Correlation",
      
      col_fun = cor_col_fun,
      
      at = legend_at,
      
      labels = legend_labels,
      
      direction = "vertical",
      
      title_position = "topleft",
      
      labels_gp = grid::gpar(
        fontsize = 8
      ),
      
      title_gp = grid::gpar(
        fontsize = 9
      ),
      
      legend_height = grid::unit(
        35,
        "mm"
      )
    )
    
    
    # -----------------------------------------------------
    # Draw legend on the right
    # -----------------------------------------------------
    ComplexHeatmap::draw(
      cor_legend,
      
      x = grid::unit(
        0.94,
        "npc"
      ),
      
      y = grid::unit(
        0.50,
        "npc"
      ),
      
      just = c(
        "right",
        "center"
      )
    )
  }
  
  
  # -------------------------------------------------------
  # Save TIFF
  # -------------------------------------------------------
  tiff(
    filename = file.path(
      figures_tiff_dir,
      paste0(
        "chord_diagram_",
        correlation_method,
        ".tiff"
      )
    ),
    
    width = 150,
    height = 150,
    units = "mm",
    res = 600,
    compression = "lzw"
  )
  
  draw_chord_plot()
  
  dev.off()
  
  
  # -------------------------------------------------------
  # Save SVG
  # -------------------------------------------------------
  svglite::svglite(
    file = file.path(
      figures_svg_dir,
      paste0(
        "chord_diagram_",
        correlation_method,
        ".svg"
      )
    ),
    
    width = 150 / 25.4,
    height = 150 / 25.4
  )
  
  draw_chord_plot()
  
  dev.off()
  
  
  # -------------------------------------------------------
  # Display in current session
  # -------------------------------------------------------
  draw_chord_plot()
  
  
} else {
  
  nodes <- tibble(
    node = character(),
    type = character(),
    degree = numeric(),
    strength = numeric()
  )
  
  message(
    "No significant correlations detected. Chord diagram not created."
  )
}


# ---------------------------------------------------------
# 16) Plot individual significant correlations
# ---------------------------------------------------------
all_features <- cbind(
  taxa_mat,
  cyto_mat,
  scfa_mat
)

all_features$sample <- rownames(
  taxa_mat
)

coefficient_labels <- c(
  spearman = "rho",
  kendall = "tau",
  pearson = "r",
  biweight = "r_bi"
)

for (current_method in correlation_methods) {

  edges_method <- cor_sig %>%
    filter(
      method == current_method
    ) %>%
    select(
      Parameter1,
      Parameter2,
      rho,
      p_perm_adj,
      comparison
    )

  if (nrow(edges_method) == 0) {
    message(
      "No significant correlations for method: ",
      current_method
    )
    next
  }

  for (i in seq_len(nrow(edges_method))) {

    variable_1 <- edges_method$Parameter1[i]
    variable_2 <- edges_method$Parameter2[i]
    rho_value <- round(
      edges_method$rho[i],
      3
    )
    p_value <- edges_method$p_perm_adj[i]

    plot_df <- data.frame(
      x = all_features[[variable_2]],
      y = all_features[[variable_1]],
      sample = all_features$sample
    )

    plot_df$group <- factor(
      condition_df$condition[
        match(
          plot_df$sample,
          condition_df$sample
        )
      ],
      levels = names(condition_colors)
    )

    p_correlation <- ggplot(
      plot_df,
      aes(
        x = x,
        y = y
      )
    ) +
      geom_smooth(
        method = "lm",
        formula = y ~ x,
        se = TRUE,
        color = "gray40",
        fill = "gray85",
        alpha = 0.4,
        linewidth = 0.7
      ) +
      geom_point(
        aes(
          fill = group
        ),
        shape = 21,
        size = 3,
        color = "black",
        stroke = 0.5
      ) +
      scale_fill_manual(
        values = condition_colors,
        name = "Group",
        drop = FALSE
      ) +
      geom_text_repel(
        aes(
          label = sample
        ),
        size = 2.8,
        color = "gray30"
      ) +
      labs(
        title = paste0(
          variable_1,
          " ~ ",
          variable_2,
          " (",
          edges_method$comparison[i],
          ")"
        ),
        subtitle = paste0(
          "[",
          current_method,
          "] ",
          coefficient_labels[current_method],
          " = ",
          rho_value,
          " | p_adj = ",
          formatC(
            p_value,
            format = "e",
            digits = 2
          )
        ),
        x = variable_2,
        y = variable_1
      ) +
      theme_bw(
        base_size = 15
      )

    print(
      p_correlation
    )
    
    filename_base <- paste(
      current_method,
      variable_1,
      "vs",
      variable_2,
      sep = "_"
    ) %>%
      str_replace_all(
        "[^A-Za-z0-9_-]+",
        "_"
      )
    
    save_plot_formats(
      plot = p_correlation,
      filename_base = filename_base,
      width = 7,
      height = 6
    )
  }
}


# ---------------------------------------------------------
# 17) Export results to Excel workbook
# ---------------------------------------------------------

analysis_parameters <- tibble(
  parameter = c(
    "tax_level",
    "correlation_method",
    "r_threshold",
    "p_adj_threshold",
    "n_perm",
    "use_maaslin_filter",
    "maaslin_qval_col",
    "maaslin_qval_cutoff",
    "n_common_samples",
    "n_taxa",
    "n_cytokines",
    "n_scfa",
    "n_total_correlations",
    "n_significant_correlations",
    "n_network_nodes",
    "n_network_edges"
  ),
  value = as.character(
    c(
      tax_level,
      correlation_method,
      r_threshold,
      p_adj_threshold,
      n_perm,
      use_maaslin_filter,
      maaslin_qval_col,
      maaslin_qval_cutoff,
      length(common_ids),
      ncol(taxa_mat),
      ncol(cyto_mat),
      ncol(scfa_mat),
      nrow(cor_results),
      nrow(cor_sig),
      nrow(nodes),
      nrow(edges)
    )
  )
)

correlation_workbook <- createWorkbook()

results_to_export <- list(
  Analysis_parameters = analysis_parameters,
  All_correlations = cor_results,
  Taxa_vs_Cytokines = cor_taxa_cyto,
  Taxa_vs_SCFA = cor_taxa_scfa,
  Cytokines_vs_SCFA = cor_cyto_scfa,
  Significant_correlations = cor_sig,
  Network_edges = edges,
  Network_nodes = nodes
)

for (sheet_name in names(results_to_export)) {
  
  addWorksheet(
    correlation_workbook,
    sheet_name
  )
  
  writeData(
    correlation_workbook,
    sheet_name,
    results_to_export[[sheet_name]]
  )
  
  freezePane(
    correlation_workbook,
    sheet_name,
    firstRow = TRUE
  )
  
  setColWidths(
    correlation_workbook,
    sheet_name,
    cols = seq_len(
      ncol(
        results_to_export[[sheet_name]]
      )
    ),
    widths = "auto"
  )
}

saveWorkbook(
  correlation_workbook,
  file = file.path(
    tables_dir,
    paste0(
      save_name,
      "_results.xlsx"
    )
  ),
  overwrite = TRUE
)

# ---------------------------------------------------------
## 18. Save results objects for downstream use
# ---------------------------------------------------------

correlation_results_object <- list(
  parameters = analysis_parameters,
  all_correlations = cor_results,
  taxa_vs_cytokines = cor_taxa_cyto,
  taxa_vs_scfa = cor_taxa_scfa,
  cytokines_vs_scfa = cor_cyto_scfa,
  significant_correlations = cor_sig,
  network_edges = edges,
  network_nodes = nodes
)

saveRDS(
  correlation_results_object,
  "network-correlations.rds"
  )


# ---------------------------------------------------------
# 19) Session information
# ---------------------------------------------------------

session_file <- "sessionInfo_correlation.txt"


writeLines(
  capture.output(
    sessionInfo()
  ),
  session_file
)


## =========================================================
## END OF SCRIPT
## =========================================================