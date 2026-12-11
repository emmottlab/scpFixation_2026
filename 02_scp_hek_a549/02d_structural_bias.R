# 02d_structural_bias.R
#
# Single-cell proteomics of chemically fixed cells
# SUPPLEMENTARY FIGURE S17 — structural and compositional fixation bias (single-cell)
#
# The single-cell counterpart of S4. 
#

suppressPackageStartupMessages({
  # tidyverse components (explicit — umbrella metapackage not installed;
  # forcats/readr unused so intentionally omitted)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(stringr)
  library(purrr)
  library(data.table)
  library(Biostrings)
  library(SingleCellExperiment)
  library(scp)
  library(patchwork)
  library(scales)
  library(gridExtra)
  library(org.Hs.eg.db)
  library(GO.db)
  library(Cairo)
})

# Resolve namespace conflicts
select  <- dplyr::select
filter  <- dplyr::filter
count   <- dplyr::count
rename  <- dplyr::rename
mutate  <- dplyr::mutate
arrange <- dplyr::arrange
summarise <- dplyr::summarise
summarize <- dplyr::summarize

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
FASTA_PATH   <- PATH_FASTA
STRUCT_CACHE <- PATH_STRUCT_CACHE

RDS_FILES <- list(
  Unfixed      = OUTPUTS$path[OUTPUTS$id == "sce_U"],
  Formaldehyde = OUTPUTS$path[OUTPUTS$id == "sce_F"],
  Methanol     = OUTPUTS$path[OUTPUTS$id == "sce_M"],
  FA_Methanol  = OUTPUTS$path[OUTPUTS$id == "sce_FM"]
)

COND_LABELS <- c(
  Unfixed      = "Unfixed",
  Formaldehyde = "Formaldehyde",
  Methanol     = "Methanol",
  FA_Methanol  = "FA + Methanol"
)

COND_COLS <- c(
  Unfixed      = "#4477AA",
  Formaldehyde = "#EE6677",
  Methanol     = "#228833",
  FA_Methanol  = "#CCBB44"
)

# Histone gene name pattern — new HGNC nomenclature (H2AC, H2BC, H3C, H4C,
# H1-X) plus legacy HIST prefix for any older entries
HISTONE_PATTERN <- "^H[1-4][ABCZ]|^H[1-4]-[0-9]|^HIST"

# =============================================================================
# 0.  Load SCE objects and extract per-condition data tables
# =============================================================================
cat("\n=== Loading SCE objects ===\n")

sce_list <- lapply(names(RDS_FILES), function(cond) {
  f <- RDS_FILES[[cond]]
  cat("  Loading:", f, "\n")
  readRDS(f)
})
names(sce_list) <- names(RDS_FILES)

# Helper: extract a tidy per-peptide summary from one SCE
extract_peptide_summary <- function(sce, cond_name) {
  # Raw log-transformed intensities (peptides x cells)
  # NOTE: scpModelInput only returns features that passed the n/p filter (2 here),
  # which is a subset of all rowData rows. Must subset rowData accordingly.
  raw_mat  <- scpModelInput(sce)
  # Batch-corrected residuals (peptides x cells)
  corr_mat <- scpModelResiduals(sce)

  # Subset rowData to only modelled (filtered) features
  rd <- as.data.frame(rowData(sce)[rownames(raw_mat), , drop = FALSE],
                      stringsAsFactors = FALSE)
  rd$peptide <- rownames(raw_mat)  # Sequence is the row name

  # Cell-type annotation from colData
  ct <- sce$CellType

  # Per-peptide per-cell-type means
  hek_idx  <- which(ct == "Hek")
  a549_idx <- which(ct == "A549")

  rd$raw_mean_all  <- rowMeans(raw_mat,  na.rm = TRUE)
  rd$corr_mean_all <- rowMeans(corr_mat, na.rm = TRUE)
  rd$raw_mean_Hek  <- if (length(hek_idx)  > 0) rowMeans(raw_mat[, hek_idx,  drop=FALSE], na.rm=TRUE) else NA_real_
  rd$raw_mean_A549 <- if (length(a549_idx) > 0) rowMeans(raw_mat[, a549_idx, drop=FALSE], na.rm=TRUE) else NA_real_
  rd$corr_mean_Hek  <- if (length(hek_idx)  > 0) rowMeans(corr_mat[, hek_idx,  drop=FALSE], na.rm=TRUE) else NA_real_
  rd$corr_mean_A549 <- if (length(a549_idx) > 0) rowMeans(corr_mat[, a549_idx, drop=FALSE], na.rm=TRUE) else NA_real_
  rd$n_cells       <- ncol(sce)
  rd$n_Hek         <- length(hek_idx)
  rd$n_A549        <- length(a549_idx)
  rd$condition     <- cond_name

  # Extract canonical UniProt accession (6-char, no isoform suffix e.g. -2)
  rd$uniprot_id <- str_extract(rd$Leading.razor.protein, "[A-Z][A-Z0-9]{5}|[OPQ][0-9][A-Z0-9]{3}[0-9]")

  rd
}

pep_list <- lapply(names(sce_list), function(cond)
  extract_peptide_summary(sce_list[[cond]], cond))
names(pep_list) <- names(sce_list)

pep_all <- bind_rows(pep_list) %>%
  mutate(condition = factor(condition, levels = names(RDS_FILES)))

cat("  Total peptide-condition rows:", nrow(pep_all), "\n")
cat("  Peptides per condition:\n")
print(table(pep_all$condition))

# =============================================================================
# SECTION A — Solvent Accessibility Analysis
# =============================================================================
cat("\n=== Section A: Solvent Accessibility ===\n")

# ---------------------------------------------------------------------------
# A0. Load structural data (already pLDDT-filtered cache)
# ---------------------------------------------------------------------------
cat("  Loading structural cache...\n")
struct_raw <- readRDS(STRUCT_CACHE)
cat("  Cache rows:", nrow(struct_raw), "| proteins:", n_distinct(struct_raw$protein_id), "\n")

struct_dt <- as.data.table(struct_raw)
# The column named "...2" is the ACTUAL residue number in the full protein
# (with gaps where pLDDT < 70 residues were excluded during cache building).

setnames(struct_dt, "...2", "residue_pos")
setkey(struct_dt, protein_id, residue_pos)

# ---------------------------------------------------------------------------
# A1. Read FASTA — build protein_id → sequence lookup
# ---------------------------------------------------------------------------
cat("  Reading FASTA...\n")
fasta_seqs <- readAAStringSet(FASTA_PATH)
fasta_headers <- names(fasta_seqs)
cat("  Total FASTA entries:", length(fasta_headers), "\n")
forward_idx <- grepl("^sp\\|", fasta_headers)
cat("  Forward entries:", sum(forward_idx), "| Decoys excluded:", sum(!forward_idx), "\n")
fasta_seqs_fwd <- fasta_seqs[forward_idx]
fasta_headers_fwd <- fasta_headers[forward_idx]
# Extract canonical UniProt ID from sp|P12345|GENE_HUMAN format
fasta_ids <- str_extract(fasta_headers_fwd, "(?<=\\|)[A-Za-z0-9-]+(?=\\|)")
# Remove isoform suffix for matching (P12345-2 → P12345); keep canonical isoform first
fasta_ids_clean <- str_remove(fasta_ids, "-[0-9]+$")
fasta_df <- tibble(
  protein_id = fasta_ids_clean,
  full_sequence = as.character(fasta_seqs_fwd)
) %>%
  filter(!is.na(protein_id)) %>%
  distinct(protein_id, .keep_all = TRUE)  # keeps canonical isoform (first entry)
cat("  Unique canonical proteins in FASTA:", nrow(fasta_df), "\n")

# ---------------------------------------------------------------------------
# A2. Map identified peptides to positions in protein sequence
#     Then compute mean relative ASA per peptide per condition
# ---------------------------------------------------------------------------
cat("  Mapping peptides to structural positions...\n")

# Get unique protein IDs we need from structural cache
all_prots_needed <- unique(pep_all$uniprot_id)
all_prots_needed <- all_prots_needed[!is.na(all_prots_needed)]
struct_sub <- struct_dt[protein_id %in% all_prots_needed]
cat("  Structural data filtered to needed proteins:", n_distinct(struct_sub$protein_id),
    "of", length(all_prots_needed), "requested\n")

# For each condition, join peptide sequences with FASTA to find start/end
locate_peptides <- function(pep_df, fasta_df, struct_dt) {
  # Join with FASTA
  pep_fasta <- pep_df %>%
    select(peptide, Sequence, uniprot_id, condition) %>%
    filter(!is.na(uniprot_id)) %>%
    left_join(fasta_df, by = c("uniprot_id" = "protein_id")) %>%
    filter(!is.na(full_sequence))

  # Locate peptide in protein sequence
  locs <- str_locate(pep_fasta$full_sequence, pep_fasta$Sequence)
  pep_fasta$start <- locs[, "start"]
  pep_fasta$end   <- locs[, "end"]
  pep_fasta <- pep_fasta %>% filter(!is.na(start))

  pep_dt <- as.data.table(pep_fasta[, c("peptide","Sequence","uniprot_id","condition","start","end")])
  setnames(pep_dt, "uniprot_id", "protein_id")

  # Non-equi join: for each peptide, find structural residues in [start, end]
  result_raw <- struct_dt[pep_dt,
    on = .(protein_id = protein_id, residue_pos >= start, residue_pos <= end),
    .(peptide    = i.peptide,
      Sequence   = i.Sequence,
      condition  = i.condition,
      mean_rel_asa = mean(relative_asa, na.rm = TRUE),
      mean_abs_asa = mean(absolute_asa, na.rm = TRUE),
      n_residues   = .N),
    by = .EACHI
  ]
  # Select only the columns we computed (drop all join key columns)
  result <- result_raw[, .(peptide, Sequence, condition, mean_rel_asa, mean_abs_asa, n_residues)]
  # Remove rows with no structural coverage
  result <- result[n_residues > 0 & !is.na(mean_rel_asa)]
  as_tibble(result)
}

asa_all <- bind_rows(lapply(names(pep_list), function(cond) {
  cat("    Processing:", cond, "\n")
  locate_peptides(pep_list[[cond]], fasta_df, struct_sub)
})) %>%
  mutate(condition = factor(condition, levels = names(RDS_FILES)))

cat("  Peptides with ASA data:", nrow(asa_all), "\n")
cat("  Per condition:\n")
print(asa_all %>% count(condition))

# ---------------------------------------------------------------------------
# A3. Between-condition ASA analysis
#     (a) Peptide-level distributions
#     (b) Protein-level aggregated (truly independent observations)
# ---------------------------------------------------------------------------
cat("  Running between-condition ASA statistics...\n")

# --- (a) Peptide-level ---
# Note: multiple peptides per protein = non-independent; we show this but
# flag it and use protein-level for inference
pep_asa_stats <- asa_all %>%
  group_by(condition) %>%
  summarise(
    n_peptides = n(),
    median_asa = median(mean_rel_asa, na.rm = TRUE),
    mean_asa   = mean(mean_rel_asa,   na.rm = TRUE),
    .groups = "drop"
  )
cat("  Peptide-level ASA summary:\n")
print(pep_asa_stats)

# --- (b) Protein-level: aggregate median ASA per protein per condition ---
# This makes observations independent (one value per protein per condition)
prot_asa <- asa_all %>%
  # Rejoin to get protein ID
  left_join(
    pep_all %>% select(peptide = Sequence, uniprot_id, condition),
    by = c("Sequence" = "peptide", "condition")
  ) %>%
  filter(!is.na(uniprot_id)) %>%
  group_by(condition, uniprot_id) %>%
  summarise(
    prot_median_asa = median(mean_rel_asa, na.rm = TRUE),
    n_peptides_with_asa = n(),
    .groups = "drop"
  )

# Wilcoxon vs Unfixed (protein-level, paired where protein is in both)
conditions_fixed <- setdiff(levels(asa_all$condition), "Unfixed")
wilcox_results_prot <- map_dfr(conditions_fixed, function(cond) {
  unfixed_prots <- prot_asa %>% filter(condition == "Unfixed") %>%
    select(uniprot_id, asa_unfixed = prot_median_asa)
  fixed_prots <- prot_asa %>% filter(condition == cond) %>%
    select(uniprot_id, asa_fixed = prot_median_asa)

  # Paired test (proteins in both conditions)
  paired_df <- inner_join(unfixed_prots, fixed_prots, by = "uniprot_id")
  n_paired <- nrow(paired_df)

  # Unpaired test (all proteins in each condition)
  unpaired_unfixed <- unfixed_prots$asa_unfixed
  unpaired_fixed   <- fixed_prots$asa_fixed

  if (n_paired >= 5) {
    wt_paired <- wilcox.test(paired_df$asa_fixed, paired_df$asa_unfixed,
                             paired = TRUE, exact = FALSE)
    tibble(
      comparison = paste(cond, "vs Unfixed"),
      condition  = cond,
      n_paired   = n_paired,
      n_unfixed  = length(unpaired_unfixed),
      n_fixed    = length(unpaired_fixed),
      median_asa_unfixed = median(paired_df$asa_unfixed, na.rm = TRUE),
      median_asa_fixed   = median(paired_df$asa_fixed,   na.rm = TRUE),
      delta_asa  = median(paired_df$asa_fixed - paired_df$asa_unfixed, na.rm = TRUE),
      p_value    = wt_paired$p.value,
      test       = "Wilcoxon paired (shared proteins)"
    )
  } else {
    wt_unpaired <- wilcox.test(unpaired_fixed, unpaired_unfixed, exact = FALSE)
    tibble(
      comparison = paste(cond, "vs Unfixed"),
      condition  = cond,
      n_paired   = n_paired,
      n_unfixed  = length(unpaired_unfixed),
      n_fixed    = length(unpaired_fixed),
      median_asa_unfixed = median(unpaired_unfixed, na.rm = TRUE),
      median_asa_fixed   = median(unpaired_fixed,   na.rm = TRUE),
      delta_asa  = median(unpaired_fixed, na.rm=TRUE) - median(unpaired_unfixed, na.rm=TRUE),
      p_value    = wt_unpaired$p.value,
      test       = "Wilcoxon unpaired (insufficient shared proteins)"
    )
  }
})
wilcox_results_prot <- wilcox_results_prot %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         sig   = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05  ~ "*",   TRUE          ~ "ns"))
cat("  Protein-level Wilcoxon results:\n")
print(wilcox_results_prot %>% select(comparison, n_paired, delta_asa, p_adj, sig))

# --- Build BiasFig_01 ---
plot_data_pep <- asa_all %>%
  mutate(condition_label = COND_LABELS[as.character(condition)])
plot_data_prot <- prot_asa %>%
  mutate(condition_label = COND_LABELS[as.character(condition)])

# Density plot (peptide-level — labelled as non-independent)
p_asa_density <- ggplot(plot_data_pep,
    aes(x = mean_rel_asa, colour = condition, fill = condition)) +
  geom_density(linewidth = 1.1, alpha = 0.12) +
  scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) +
  scale_colour_manual(values = COND_COLS, labels = COND_LABELS) +
  scale_fill_manual(  values = COND_COLS, labels = COND_LABELS) +
  labs(
    title    = "Peptide Solvent Accessibility by Fixation Condition",
    subtitle = "Peptide-level (non-independent within protein; see boxplot B for inference)",
    x        = "Mean Relative Solvent Accessibility (ASA, %)",
    y        = "Density",
    colour   = "Condition", fill = "Condition"
  ) +
  theme_classic(base_size = 14) +
  theme(plot.subtitle = element_text(size = 10, colour = "grey50"))

# Boxplot (protein-level — independent)
p_asa_box <- ggplot(plot_data_prot,
    aes(x = condition, y = prot_median_asa, fill = condition)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, notch = FALSE) +
  geom_jitter(width = 0.15, alpha = 0.15, size = 0.5) +
  scale_fill_manual(values = COND_COLS, labels = COND_LABELS) +
  scale_x_discrete(labels = COND_LABELS) +
  labs(
    title    = "Protein-Aggregated ASA by Condition",
    subtitle = "Median ASA per protein per condition — independent observations",
    x        = NULL, y = "Median Relative ASA (%)",
    fill     = "Condition"
  ) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "none",
        plot.subtitle = element_text(size = 10, colour = "grey50"))

# ---------------------------------------------------------------------------
# Ordered vs disordered/uncovered peptide panel
# Peptides WITHOUT structural cache coverage likely fall in low-pLDDT (IDR)
# regions. We can't assign them ASA values, but we can test whether their
# relative abundance differs across conditions — if disordered peptides are
# depleted in fixed conditions it could indicate cross-linking of flexible
# regions, or loss of soluble disordered proteins.
# ---------------------------------------------------------------------------
covered_seqs <- unique(asa_all$Sequence)  # peptides that got ASA data

coverage_df <- pep_all %>%
  mutate(asa_class = if_else(Sequence %in% covered_seqs,
                             "Structurally covered\n(pLDDT≥70)",
                             "No structural coverage\n(likely IDR / not in AlphaFold)")) %>%
  group_by(condition, asa_class) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(condition) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup()

# Fisher's exact: is fraction of covered peptides the same as in Unfixed?
cov_wide <- coverage_df %>%
  select(condition, asa_class, n) %>%
  pivot_wider(names_from = condition, values_from = n, values_fill = 0L)

cov_fisher <- map_dfr(setdiff(names(RDS_FILES), "Unfixed"), function(cond_name) {
  if (!cond_name %in% colnames(cov_wide)) return(NULL)
  mat <- matrix(c(
    cov_wide %>% filter(grepl("^Structurally covered", asa_class)) %>% pull(cond_name),
    cov_wide %>% filter(!grepl("^Structurally covered", asa_class)) %>% pull(cond_name),
    cov_wide %>% filter(grepl("^Structurally covered", asa_class)) %>% pull("Unfixed"),
    cov_wide %>% filter(!grepl("^Structurally covered", asa_class)) %>% pull("Unfixed")
  ), nrow = 2)
  ft <- tryCatch(fisher.test(mat), error = function(e) NULL)
  if (is.null(ft)) return(NULL)
  unfixed_frac <- cov_wide %>% filter(grepl("^Structurally covered", asa_class)) %>%
    pull("Unfixed") / sum(cov_wide %>% pull("Unfixed"))
  fixed_frac   <- cov_wide %>% filter(grepl("^Structurally covered", asa_class)) %>%
    pull(cond_name) / sum(cov_wide %>% pull(cond_name))
  tibble(condition = cond_name, OR = round(ft$estimate, 2),
         frac_covered_unfixed = round(unfixed_frac, 3),
         frac_covered_fixed   = round(fixed_frac, 3),
         p_value = ft$p.value)
}) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         sig   = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05  ~ "*",   TRUE          ~ "ns"))

p_coverage <- ggplot(coverage_df,
    aes(x = condition, y = frac, fill = asa_class)) +
  geom_col(position = "stack", colour = "white", width = 0.7) +
  scale_fill_manual(
    values = c("Structurally covered\n(pLDDT≥70)" = "#4477AA",
               "No structural coverage\n(likely IDR / not in AlphaFold)"  = "#CCCCCC"),
    name = NULL
  ) +
  scale_x_discrete(labels = COND_LABELS) +
  scale_y_continuous(labels = percent_format()) +
  geom_text(
    data = cov_fisher,
    aes(x = condition, y = 1.04,
        label = paste0(sig, "\nOR=", OR)),
    size = 3, inherit.aes = FALSE
  ) +
  labs(
    title    = "Structural Coverage of Peptides per Condition",
    subtitle = paste0(
      "Grey = no AlphaFold structural coverage (likely intrinsically disordered / pLDDT<70 region).\n",
      "ASA cannot be assigned to these; they are likely constitutively accessible to proteases.\n",
      "Coverage is a proxy for structural order, not a direct order/disorder call.\n",
      "Fisher's exact vs Unfixed tests whether fixation shifts the covered/uncovered balance."
    ),
    x = NULL, y = "Fraction of peptides"
  ) +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "right",
        plot.subtitle = element_text(size = 9, colour = "grey40"))

# ---------------------------------------------------------------------------
# A4. ASA coverage summary and within-protein scatter
#     Fig 02 reports:
#     (A) Filtering funnel — where are peptides lost from ASA analysis
#     (B) Per-protein ASA scatter: Unfixed vs each fixed condition (shared proteins)
#     (C) ΔASA boxplot (fixed – unfixed) with Wilcoxon vs 0
# ---------------------------------------------------------------------------
cat("  Building ASA coverage summary and within-protein scatter...\n")

asa_with_uprot <- asa_all %>%
  left_join(pep_all %>% select(peptide = Sequence, uniprot_id, condition),
            by = c("Sequence" = "peptide", "condition")) %>%
  filter(!is.na(uniprot_id))
# Within-protein: scatter of protein median ASA per condition vs Unfixed
within_prot_asa <- asa_with_uprot
prots_in_unfixed  <- within_prot_asa %>% filter(condition == "Unfixed") %>% pull(uniprot_id) %>% unique()
prots_in_any_fixed <- within_prot_asa %>% filter(condition != "Unfixed") %>% pull(uniprot_id) %>% unique()
prots_for_test    <- intersect(prots_in_unfixed, prots_in_any_fixed)
cat("  Proteins shared with Unfixed:", length(prots_for_test), "\n")

within_prot_summary <- within_prot_asa %>%
  filter(uniprot_id %in% prots_for_test) %>%
  group_by(uniprot_id, condition) %>%
  summarise(prot_mean_asa = mean(mean_rel_asa, na.rm = TRUE),
            n_peps = n(), .groups = "drop")

within_delta <- within_prot_summary %>%
  left_join(
    within_prot_summary %>% filter(condition == "Unfixed") %>%
      select(uniprot_id, asa_unfixed = prot_mean_asa),
    by = "uniprot_id"
  ) %>%
  filter(condition != "Unfixed") %>%
  mutate(delta_asa = prot_mean_asa - asa_unfixed,
         condition = factor(condition, levels = setdiff(names(RDS_FILES), "Unfixed")))

within_wilcox <- within_delta %>%
  group_by(condition) %>%
  summarise(
    n = n(),
    median_delta = median(delta_asa, na.rm = TRUE),
    p_value = {
      d <- na.omit(delta_asa)
      if (length(d) >= 5) wilcox.test(d, exact = FALSE)$p.value else NA_real_
    },
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         sig   = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05  ~ "*",   TRUE          ~ "ns"))
cat("  Within-protein ΔASA:\n"); print(within_wilcox)

# ΔASA boxplot
p_delta_box <- ggplot(within_delta, aes(x = condition, y = delta_asa, fill = condition)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1.2) +
  geom_text(data = within_wilcox,
            aes(x = condition, y = Inf, label = paste0(sig, "\nn=", n)),
            vjust = 1.2, size = 3.5, inherit.aes = FALSE) +
  scale_fill_manual(values = COND_COLS[setdiff(names(COND_COLS), "Unfixed")],
                    labels = COND_LABELS[setdiff(names(COND_LABELS), "Unfixed")]) +
  scale_x_discrete(labels = COND_LABELS) +
  labs(title = "ΔASA vs Unfixed", subtitle = "Fixed − Unfixed, per shared protein",
       x = NULL, y = "ΔASA (%)") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none",
        plot.subtitle = element_text(size = 9, colour = "grey50"))

# =============================================================================
# SECTION B — Histone Analysis (H1 hypothesis)
# =============================================================================
cat("\n=== Section B: Histone Analysis ===\n")

# ---------------------------------------------------------------------------
# B1. Identify histone peptides by Gene.names pattern
# ---------------------------------------------------------------------------
hist_pep <- pep_all %>%
  filter(!is.na(Gene.names)) %>%
  # A peptide is a histone if any gene in its gene group matches
  mutate(is_histone = grepl(HISTONE_PATTERN, Gene.names, perl = TRUE)) %>%
  # Classify histone type
  mutate(
    histone_class = case_when(
      !is_histone ~ NA_character_,
      grepl("^H1", Gene.names, perl = TRUE) ~ "H1 (linker)",
      grepl("^H2A|^HIST.*H2A", Gene.names, perl = TRUE) ~ "H2A (core)",
      grepl("^H2B|^HIST.*H2B", Gene.names, perl = TRUE) ~ "H2B (core)",
      grepl("^H3|^HIST.*H3", Gene.names, perl = TRUE) ~ "H3 (core)",
      grepl("^H4|^HIST.*H4", Gene.names, perl = TRUE) ~ "H4 (core)",
      TRUE ~ "Other histone"
    )
  )

n_hist_per_cond <- hist_pep %>%
  filter(is_histone) %>%
  group_by(condition) %>%
  summarise(n_histone_peps = n(),
            n_histone_prots = n_distinct(uniprot_id),
            .groups = "drop")

n_total_per_cond <- hist_pep %>%
  group_by(condition) %>%
  summarise(n_total_peps = n(), .groups = "drop")

histone_frac <- left_join(n_hist_per_cond, n_total_per_cond, by = "condition") %>%
  mutate(histone_frac_pep = n_histone_peps / n_total_peps)

cat("  Histone peptides per condition:\n")
print(histone_frac)

# If very few histones detected (< 5 total), warn and use broader pattern
if (sum(n_hist_per_cond$n_histone_peps) < 5) {
  warning("Fewer than 5 histone peptides detected; check gene name format or HISTONE_PATTERN")
}

# ---------------------------------------------------------------------------
# B1b. INFERENTIAL TEST — is the histone fraction of the proteome depleted
#      in each fixed condition relative to Unfixed?
#      Fisher's exact on a 2x2 of (histone vs non-histone peptides) x
#      (fixed vs Unfixed), BH-corrected across the three contrasts.
#      Counts are used at the peptide level: this is an identification-rate
#      test (is a histone peptide over/under-represented among all IDs),
#      not an abundance comparison, so peptide counts are the correct unit.
# ---------------------------------------------------------------------------
histone_fisher <- map_dfr(setdiff(names(RDS_FILES), "Unfixed"), function(cond_name) {
  u <- histone_frac %>% filter(condition == "Unfixed")
  f <- histone_frac %>% filter(condition == cond_name)
  if (nrow(u) == 0 || nrow(f) == 0) return(NULL)
  # 2x2: rows = histone / non-histone; cols = fixed / unfixed
  mat <- matrix(c(f$n_histone_peps, f$n_total_peps - f$n_histone_peps,
                  u$n_histone_peps, u$n_total_peps - u$n_histone_peps),
                nrow = 2)
  ft <- tryCatch(fisher.test(mat), error = function(e) NULL)
  if (is.null(ft)) return(NULL)
  tibble(condition   = cond_name,
         frac_unfixed = u$histone_frac_pep,
         frac_fixed   = f$histone_frac_pep,
         n_hist_fixed = f$n_histone_peps,
         n_hist_unfix = u$n_histone_peps,
         OR          = unname(round(ft$estimate, 3)),
         p_value     = ft$p.value)
}) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         sig   = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05  ~ "*",   TRUE          ~ "ns"))

cat("  Histone fraction Fisher's exact tests (vs Unfixed):\n")
print(histone_fisher %>% select(condition, frac_unfixed, frac_fixed, OR, p_adj, sig))

# Significance labels for the fraction plot (Unfixed = reference, no star)
hist_frac_sig <- histone_frac %>%
  left_join(histone_fisher %>% select(condition, sig), by = "condition") %>%
  mutate(sig = if_else(is.na(sig), "", sig))

# Fraction of proteome (with Fisher's exact significance vs Unfixed)
p_hist_frac <- ggplot(hist_frac_sig, aes(x = condition, y = histone_frac_pep, fill = condition)) +
  geom_col(colour = "white", width = 0.7) +
  geom_text(aes(label = sig), vjust = -0.4, size = 5) +
  scale_fill_manual(values = COND_COLS, labels = COND_LABELS) +
  scale_x_discrete(labels = COND_LABELS) +
  scale_y_continuous(labels = percent_format(accuracy = 0.1),
                     expand = expansion(mult = c(0, 0.12))) +
  labs(
    title    = "Histone Fraction of Peptides",
    subtitle = "Fisher's exact vs Unfixed (BH-adj): *** <.001  ** <.01  * <.05  ns",
    x = NULL, y = "% of Peptides", fill = "Condition"
  ) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none",
        plot.subtitle = element_text(size = 8.5, colour = "grey50"))

# =============================================================================
# SECTION C — Subcellular Compartment Analysis (H2 hypothesis)
# =============================================================================
cat("\n=== Section C: Subcellular Compartment Analysis ===\n")

# ---------------------------------------------------------------------------
# C1. Map proteins to GO Cellular Component via org.Hs.eg.db
# ---------------------------------------------------------------------------
all_uniprots <- unique(pep_all$uniprot_id)
all_uniprots <- all_uniprots[!is.na(all_uniprots)]
cat("  Querying GO CC for", length(all_uniprots), "UniProt IDs...\n")

go_cc_raw <- tryCatch(
  suppressMessages(
    AnnotationDbi::select(  # explicit — dplyr::select is masked above
      org.Hs.eg.db,
      keys    = all_uniprots,
      keytype = "UNIPROT",
      columns = c("GOALL", "ONTOLOGYALL", "EVIDENCEALL")
    )
  ),
  error = function(e) { message("GO CC query failed: ", e$message); NULL }
)

if (!is.null(go_cc_raw)) {
  go_cc <- go_cc_raw %>%
    filter(ONTOLOGYALL == "CC", !is.na(GOALL)) %>%
    # Exclude non-experimental evidence codes for higher confidence
    filter(!EVIDENCEALL %in% c("IEA", "NAS")) %>%
    select(uniprot_id = UNIPROT, go_id = GOALL) %>%
    distinct()
  cat("  GO CC annotations retrieved:", nrow(go_cc), "entries for",
      n_distinct(go_cc$uniprot_id), "proteins\n")

  # Collapse GO CC terms to broad compartments using Term lookup
  go_terms <- AnnotationDbi::select(  # explicit — dplyr::select masked above
    GO.db, keys = unique(go_cc$go_id), columns = c("TERM"), keytype = "GOID"
  ) %>% as_tibble()

  go_cc_terms <- go_cc %>%
    left_join(go_terms, by = c("go_id" = "GOID")) %>%
    filter(!is.na(TERM))

  # Assign broad compartments based on GO term text
  go_cc_terms <- go_cc_terms %>%
    mutate(
      compartment = case_when(
        grepl("nucleus|nucleolus|chromatin|chromosom|nuclear", TERM, ignore.case=TRUE) ~ "Nucleus",
        grepl("cytoplasm|cytosol|cytoplasmic", TERM, ignore.case=TRUE) ~ "Cytoplasm",
        grepl("mitochond", TERM, ignore.case=TRUE) ~ "Mitochondria",
        grepl("endoplasmic reticulum|ER lumen|ER membrane", TERM, ignore.case=TRUE) ~ "ER",
        grepl("plasma membrane|cell membrane|membrane|extracellular", TERM, ignore.case=TRUE) ~ "Membrane/Extracellular",
        grepl("ribosom", TERM, ignore.case=TRUE) ~ "Ribosome",
        TRUE ~ "Other/Multiple"
      )
    )

  # For proteins with multiple compartments, assign priority:
  # Nucleus > Mitochondria > ER > Ribosome > Cytoplasm > Membrane > Other
  compartment_priority <- c("Nucleus", "Mitochondria", "ER", "Ribosome",
                            "Cytoplasm", "Membrane/Extracellular", "Other/Multiple")

  prot_compartment <- go_cc_terms %>%
    mutate(comp_rank = match(compartment, compartment_priority)) %>%
    group_by(uniprot_id) %>%
    slice_min(comp_rank, with_ties = FALSE) %>%
    ungroup() %>%
    select(uniprot_id, compartment, go_term_example = TERM)

  cat("  Proteins with compartment annotation:", nrow(prot_compartment), "\n")
  cat("  Compartment distribution:\n")
  print(table(prot_compartment$compartment))

  # Join compartment to peptide data
  pep_comp <- pep_all %>%
    left_join(prot_compartment, by = "uniprot_id") %>%
    mutate(compartment = if_else(is.na(compartment), "Unannotated", compartment),
           compartment = factor(compartment,
             levels = c(compartment_priority, "Unannotated")))

  # ---------------------------------------------------------------------------
  # C2. ID counts per compartment per condition
  # ---------------------------------------------------------------------------
  comp_ids <- pep_comp %>%
    group_by(condition, compartment) %>%
    summarise(
      n_peps  = n(),
      n_prots = n_distinct(uniprot_id),
      .groups = "drop"
    ) %>%
    group_by(condition) %>%
    mutate(
      frac_peps  = n_peps  / sum(n_peps),
      frac_prots = n_prots / sum(n_prots)
    ) %>%
    ungroup()

  comp_cols <- c(
    Nucleus              = "#8B1A1A",
    Cytoplasm            = "#4DAF4A",
    Mitochondria         = "#FF7F00",
    ER                   = "#984EA3",
    Ribosome             = "#A65628",
    `Membrane/Extracellular` = "#377EB8",
    `Other/Multiple`     = "#999999",
    Unannotated          = "#DDDDDD"
  )

  p_comp_frac <- ggplot(comp_ids %>% filter(compartment != "Unannotated"),
      aes(x = condition, y = frac_peps, fill = compartment)) +
    geom_col(position = "fill", colour = "white", linewidth = 0.3, width = 0.75) +
    scale_fill_manual(values = comp_cols, name = "Compartment") +
    scale_x_discrete(labels = COND_LABELS) +
    scale_y_continuous(labels = percent_format()) +
    labs(
      title    = "Compartment Fraction (Annotated Peptides)",
      subtitle = "Unannotated excluded; proportional view",
      x = NULL, y = "% of Annotated Peptides"
    ) +
    theme_classic(base_size = 14) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          plot.subtitle = element_text(size = 10, colour = "grey50"))

} else {
  cat("  WARNING: GO CC query failed — BiasFig_04 not produced\n")
}

# =============================================================================
# CONSOLIDATED FIGURE — Fixation Bias Controls (publication version)
# =============================================================================
# The five detailed BiasFig PDFs above are retained as supplementary material.
# For the main text, the bias analysis is condensed into ONE figure: four
# orthogonal bias tests, of which only structural coverage (panel D) shows a
# reproducible shift (dissected separately in BiasFig_05 / depth controls).
# Panels reuse the already-computed objects — no recomputation, identical stats.
# Redundant descriptive panels (ID counts, coverage funnel, intensity grids,
# per-condition class/signal stacks) and the two all-"ns" stats-table panels
# are dropped; their inferential results are folded into subtitles + caption.
# -----------------------------------------------------------------------------
compact_thm <- theme(
  plot.title    = element_text(size = 12, face = "bold"),
  plot.subtitle = element_text(size = 8,  colour = "grey45"),
  axis.title    = element_text(size = 10),
  axis.text     = element_text(size = 9),
  legend.title  = element_text(size = 9),
  legend.text   = element_text(size = 8),
  legend.key.size = unit(0.4, "cm")
)

# Clean stat annotation for panel B (spell out Delta; avoids cairo glyph gap)
sig_labs_clean <- wilcox_results_prot %>%
  transmute(condition = condition,
            label = paste0(sig, "\n(Delta=", round(delta_asa, 1), ")"))

pc_density <- p_asa_density +
  labs(title = "Peptide solvent accessibility", subtitle = NULL) +
  compact_thm + theme(legend.position = "right")

pc_box <- p_asa_box +
  geom_text(data = sig_labs_clean, aes(x = condition, y = 100, label = label),
            inherit.aes = FALSE, size = 2.8, vjust = 1, lineheight = 0.85) +
  labs(title = "Protein-aggregated ASA", subtitle = NULL) +
  compact_thm

pc_delta <- p_delta_box +
  labs(title = "Within-protein Delta-ASA", subtitle = NULL, y = "Delta-ASA (%)") +
  compact_thm

pc_cov <- p_coverage +
  labs(title = "Structural coverage of peptides", subtitle = NULL) +
  compact_thm + theme(legend.position = "right")

pc_hist <- p_hist_frac +
  labs(title = "Histone peptide fraction", subtitle = NULL) +
  compact_thm

pc_comp <- p_comp_frac +
  labs(title = "Subcellular compartment fraction", subtitle = NULL) +
  compact_thm + theme(legend.position = "right")

fig_combined <- (pc_density | pc_box) /
                (pc_delta   | pc_cov) /
                (pc_hist    | pc_comp) +
  plot_layout(heights = c(1, 1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))

save_figure("FigS17",
       fig_combined, width = 13, height = 13)
CairoPNG(sub("\\.pdf$", ".png", figure_path("FigS17")),
         width = 13, height = 13, units = "in", dpi = 160)
print(fig_combined)
dev.off()
cat("  Saved: BiasFig_Combined_FixationControls.pdf/png\n")

# =============================================================================
# Session info
# =============================================================================
cat("\n=== Analysis complete ===\n")
cat("Outputs:\n")
for (f in c(figure_path("FigS17"), sub("\\.pdf$", ".png", figure_path("FigS17")))) {
  exists_flag <- if (file.exists(f)) "OK" else "MISSING"
  cat(" ", exists_flag, f, "\n")
}

cat("\nKey methodological notes:\n")
cat("  • ASA structural cache: pLDDT≥70 residues only (pre-filtered)\n")
cat("  • Residue position: uses actual position column ('...2'), NOT row_number()\n")
cat("    (Stephen's script had a bug here — row numbers after pLDDT filtering\n")
cat("     create gaps that misalign with peptide start/end positions)\n")
cat("  • Between-condition ASA: Wilcoxon paired at PROTEIN level (independent obs)\n")
cat("  • Within-protein ASA: tests protease access hypothesis (blocked unfolding)\n")
cat("  • Intensities: both raw log-transformed AND scplainer corrected residuals\n")
cat("  • GO CC: non-IEA evidence only for higher annotation confidence\n")
