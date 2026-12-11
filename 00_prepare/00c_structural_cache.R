# 00c_structural_cache.R
#
# Single-cell proteomics of chemically fixed cells
# ALPHAFOLD STRUCTURAL CACHE (no figure)
#
# Builds the per-residue AlphaFold solvent-accessibility and pLDDT table
# consumed by the fixation-bias analyses in 01d (bulk) and 02d (single-cell).
# Slow to build and stable, so it is cached rather than recomputed.
#

suppressPackageStartupMessages({
  library(tidyverse)
})

# --- Loading structural data with caching ------------------------------------
load_structural_data_with_cache <- function(path_to_csvs, cache_file_path = "structural_data_cache.rds", plddt_threshold = 70) {
  if (file.exists(cache_file_path)) {
    cat(sprintf("Found cache file. Loading processed structural data from:\n  %s\n", cache_file_path))
    return(readRDS(cache_file_path))
  }
  cat("Cache file not found. Running the initial data loading and filtering process...\n")
  csv_files <- list.files(path = path_to_csvs, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_files) == 0) stop("No CSV files found in the specified directory: ", path_to_csvs)
  structural_data <- map_dfr(csv_files, ~{
    protein_id <- tools::file_path_sans_ext(basename(.x))
    read_csv(.x, show_col_types = FALSE) %>%
      mutate(protein_id = protein_id, .before = 1)
  })
  cat(sprintf("Loaded data for %d proteins and %d total residues.\n", n_distinct(structural_data$protein_id), nrow(structural_data)))
  filtered_data <- structural_data %>% filter(plDDT >= plddt_threshold)
  cat(sprintf("Filtered out residues with pLDDT < %d. Retained %d residues.\n", plddt_threshold, nrow(filtered_data)))
  cat(sprintf("Saving processed data to cache file for future use:\n  %s\n", cache_file_path))
  save_object("struct_cache", filtered_data)
  return(filtered_data)
}

# --- Build cache (opt-in) -----------------------------------------------
# Sourcing this file for the function alone leaves BUILD_CACHE = FALSE, so
# nothing runs. To (re)build the cache, set BUILD_CACHE <- TRUE and execute.
BUILD_CACHE  <- FALSE
CSV_DIR      <- DIR_STRUCT_CSVS
CACHE_OUT    <- PATH_STRUCT_CACHE
PLDDT_THRESH <- 70

if (isTRUE(BUILD_CACHE)) {
  structural_data <- load_structural_data_with_cache(
    path_to_csvs    = CSV_DIR,
    cache_file_path = CACHE_OUT,
    plddt_threshold = PLDDT_THRESH
  )
  cat(sprintf("Cache ready: %d residues across %d proteins.\n",
              nrow(structural_data), n_distinct(structural_data$protein_id)))
}
