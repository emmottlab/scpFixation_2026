# 01a_qc_overview.R
#
# Single-cell proteomics of chemically fixed cells
# SUPPLEMENTARY FIGURE S1 — bulk HEK/A549 DIA quality control
#
# Library-free DIA quality control for the bulk arm: identification depth,
# normalisation and the PCA that shows separation by cell type rather than by
# fixation regime.
#

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
  library(viridis)
  library(scales)
  library(Cairo)
  library(matrixStats)
  library(ggrepel)
})

# Resolve any dplyr masking
filter    <- dplyr::filter
select    <- dplyr::select
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
rename    <- dplyr::rename

# ============================================================
# INPUT: Spectronaut DIA reports
# ============================================================
DIA_DIR    <- DIR_DIA
DIA_PREFIX <- "20260717_151550_LN_202607_A549-HEK_fixation_bulk_"
dia_path   <- function(suffix) file.path(DIA_DIR, paste0(DIA_PREFIX, suffix))
PROT_WIDE  <- dia_path("Report-protein.tsv")          # pivoted PG.Quantity matrix
PROT_LONG  <- dia_path("Report-protein-normal.tsv")   # long: accession/description
PEP_LONG   <- dia_path("Report-peptide-normal.tsv")   # long: precursor-level
cat(sprintf("Reading Spectronaut DIA output from: %s\n", DIA_DIR))

# Drop this low-quality outlier run (see header note)
DROP_SAMPLES <- "HEK_Unfixed_1"

# ============================================================
# COLOUR SCHEME — matches SCP analysis
# ============================================================
COND_COLS <- c(
  Unfixed      = "#4477AA",
  Formaldehyde = "#EE6677",
  Methanol     = "#228833",
  FA_Methanol  = "#CCBB44"
)
CT_COLS <- c(HEK = "#7B2D8B", A549 = "#E6A817")

# ============================================================
# SECTION 0: Sample metadata parser
# ============================================================
# Parses cell type, condition and replicate from a Spectronaut raw-file token
# such as "20250523_QEXHFSR_CPR_StHo_SA_Hek_Formaldehyde_and_methanol__1_DIA".
# Returns a clean sample label  <cell>_<condition>_<rep>.
parse_dia_meta <- function(raw_tokens) {
  tibble(raw = raw_tokens) %>%
    mutate(
      cell_type = case_when(
        grepl("_Hek_",  raw, ignore.case = TRUE) ~ "HEK",
        grepl("_A549_", raw, ignore.case = TRUE) ~ "A549",
        TRUE ~ NA_character_
      ),
      condition = case_when(
        grepl("Formaldehyde_and_methanol", raw, ignore.case = TRUE) ~ "FA_Methanol",
        grepl("Formaldehyde",              raw, ignore.case = TRUE) ~ "Formaldehyde",
        grepl("Methanol",                  raw, ignore.case = TRUE) ~ "Methanol",
        grepl("Unfixed",                   raw, ignore.case = TRUE) ~ "Unfixed",
        TRUE ~ NA_character_
      ),
      rep = str_match(raw, "_(\\d)_DIA")[, 2]
    ) %>%
    filter(!is.na(cell_type), !is.na(condition), !is.na(rep)) %>%
    mutate(
      sample   = paste0(cell_type, "_", condition, "_", rep),
      group    = paste0(cell_type, "_", condition),
      cond_fct = factor(condition,
                        levels = c("Unfixed", "Formaldehyde", "Methanol", "FA_Methanol"))
    )
}

# ============================================================
# SECTION 1: ID counts at precursor / peptide / protein level
# ============================================================
cat("\n=== Section 1: ID counts ===\n")

## 1a. Precursor + peptide counts (long peptide report) ----
cat("  Loading peptide report (precursor-level)...\n")
pep_dt <- fread(PEP_LONG, sep = "\t", check.names = FALSE, showProgress = FALSE)
setnames(pep_dt, old = names(pep_dt), new = trimws(names(pep_dt)))
# stripped peptide sequence: drop flanking underscores, modifications in [...], charge suffix
pep_dt[, pep_seq := gsub("\\[[^]]*\\]", "", EG.PrecursorId)]
pep_dt[, pep_seq := gsub("_|\\.[0-9]+$", "", pep_seq)]
pep_dt[, raw := R.FileName]

pep_meta_all <- parse_dia_meta(unique(pep_dt$raw))
map_dt <- as.data.table(pep_meta_all[, c("raw","sample","cell_type","condition")])
pep_dt <- pep_dt[raw %in% map_dt$raw]
pep_dt[map_dt, on = "raw", c("sample","cell_type","condition") :=
         .(sample, cell_type, condition)]
pep_dt <- pep_dt[!(sample %in% DROP_SAMPLES)]

# precursors per sample (unique EG.PrecursorId with a quantity)
prec_counts <- pep_dt[!is.na(PG.Quantity) & PG.Quantity > 0,
                      .(Precursors = uniqueN(EG.PrecursorId)), by = sample]
# peptides per sample (unique stripped sequence)
pep_counts_s <- pep_dt[!is.na(PG.Quantity) & PG.Quantity > 0,
                       .(Peptides = uniqueN(pep_seq)), by = sample]
# peptides per protein (for anno$Peptides) — max across samples
pep_per_prot <- pep_dt[, .(Peptides = uniqueN(pep_seq)),
                       by = .(protein_id = sub("^([A-Za-z0-9-]+).*", "\\1", PG.ProteinAccessions))]

meta_pep <- pep_meta_all %>% filter(!(sample %in% DROP_SAMPLES))
prec_counts  <- as_tibble(prec_counts)  %>% left_join(meta_pep %>% select(sample, cell_type, condition, cond_fct), by = "sample")
pep_counts   <- as_tibble(pep_counts_s) %>% left_join(meta_pep %>% select(sample, cell_type, condition, cond_fct), by = "sample")

## 1b. Protein annotation (long protein report) ----
cat("  Loading protein report (annotation)...\n")
prot_long <- fread(PROT_LONG, sep = "\t", check.names = FALSE, showProgress = FALSE,
                   select = c("PG.ProteinAccessions","PG.ProteinDescriptions","PG.ProteinNames"))
setnames(prot_long, old = names(prot_long), new = trimws(names(prot_long)))
prot_long <- unique(prot_long)
prot_long[, protein_id := sub("^([A-Za-z0-9-]+).*", "\\1", PG.ProteinAccessions)]

## 1c. Protein matrix (pivoted protein report) ----
cat("  Loading protein matrix (pivoted)...\n")
pg_wide <- fread(PROT_WIDE, sep = "\t", check.names = FALSE, showProgress = FALSE)
setnames(pg_wide, old = names(pg_wide), new = trimws(names(pg_wide)))
qcols   <- grep("PG\\.Quantity$", names(pg_wide), value = TRUE)
# raw-file token from each quant column header  "[n] <rawfile>.raw.PG.Quantity"
raw_from_col <- sub("\\.raw\\.PG\\.Quantity$", "", sub("^\\[[0-9]+\\]\\s*", "", qcols))
col_meta <- parse_dia_meta(raw_from_col) %>% mutate(col = qcols[match(raw, raw_from_col)])

# protein id per row (first accession token)
pg_wide[, protein_id := sub("^([A-Za-z0-9-]+).*", "\\1", PG.ProteinGroups)]
# drop contaminant / decoy rows if any accession prefix indicates so
pg_wide <- pg_wide[!grepl("^(CON_|REV_|Cont_)", PG.ProteinGroups)]

# build numeric matrix
mat_raw <- as.matrix(pg_wide[, ..qcols])
mode(mat_raw) <- "numeric"
rownames(mat_raw) <- pg_wide$protein_id
colnames(mat_raw) <- col_meta$sample[match(qcols, col_meta$col)]
# drop the outlier sample column(s)
mat_raw <- mat_raw[, !(colnames(mat_raw) %in% DROP_SAMPLES), drop = FALSE]
# collapse duplicate protein_id rows (rare) by max total signal
if (any(duplicated(rownames(mat_raw)))) {
  ord <- order(rowSums(mat_raw, na.rm = TRUE), decreasing = TRUE)
  mat_raw <- mat_raw[ord, ][!duplicated(rownames(mat_raw)[ord]), ]
}
mat_raw[mat_raw == 0] <- NA
mat_log <- log2(mat_raw)

# canonical sample metadata (ordered as matrix columns)
meta <- parse_dia_meta(raw_from_col) %>%
  filter(!(sample %in% DROP_SAMPLES)) %>%
  distinct(sample, .keep_all = TRUE) %>%
  mutate(col = sample) %>%
  arrange(match(sample, colnames(mat_log)))
mat_log <- mat_log[, meta$sample, drop = FALSE]

prot_counts <- tibble(sample = colnames(mat_log),
                      Proteins = colSums(!is.na(mat_log))) %>%
  left_join(meta %>% select(sample, cell_type, condition, cond_fct), by = "sample")

cat(sprintf("  Protein groups: %d  |  samples: %d (dropped: %s)\n",
            nrow(mat_log), ncol(mat_log), paste(DROP_SAMPLES, collapse = ", ")))

# ---- ID count figure (QC_01) ----
make_id_plot <- function(df, y_col, ttl) {
  ggplot(df, aes(x = cond_fct, y = .data[[y_col]], fill = cond_fct)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_point(aes(shape = cell_type), size = 2,
               position = position_jitter(width = 0.12), alpha = 0.8) +
    scale_fill_manual(values = COND_COLS, guide = "none") +
    labs(x = NULL, y = "Count", title = ttl) +
    theme_classic(base_size = 13) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title  = element_text(hjust = 0.5, face = "bold"))
}
p_prec <- make_id_plot(prec_counts, "Precursors", "Precursors")
p_pep  <- make_id_plot(pep_counts,  "Peptides",   "Peptides")
p_prot <- make_id_plot(prot_counts, "Proteins",   "Protein groups")

ggsave(diagnostic_path("BulkHEKA549_QC_01_IDcounts.pdf"),
       (p_prec / p_pep / p_prot) + plot_annotation(tag_levels = "A"),
       width = 8, height = 11, device = cairo_pdf)

# ============================================================
# SECTION 2: Per-sample intensity distributions
# ============================================================
cat("\n=== Section 2: intensity distributions ===\n")
dist_df <- as.data.frame(mat_log) %>%
  rownames_to_column("protein_id") %>%
  pivot_longer(-protein_id, names_to = "sample", values_to = "log2_intensity") %>%
  filter(!is.na(log2_intensity)) %>%
  left_join(meta[, c("sample","cell_type","condition","cond_fct")], by = "sample")

p_dens <- ggplot(dist_df, aes(x = log2_intensity, fill = cond_fct, colour = cond_fct)) +
  geom_density(alpha = 0.15) +
  scale_fill_manual(values = COND_COLS, name = "Condition") +
  scale_colour_manual(values = COND_COLS, name = "Condition") +
  labs(x = "log2 intensity", y = "Density", title = "Per-sample intensity distributions") +
  theme_classic(base_size = 13) + theme(plot.title = element_text(hjust = 0.5))

p_box <- ggplot(dist_df,
                aes(x = reorder(sample, as.numeric(cond_fct)),
                    y = log2_intensity, fill = cond_fct)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  scale_fill_manual(values = COND_COLS, name = "Condition") +
  labs(x = NULL, y = "log2 intensity") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))

ggsave(diagnostic_path("BulkHEKA549_QC_02_Distributions.pdf"),
       p_dens / p_box + plot_annotation(tag_levels = "A"),
       width = 12, height = 9, device = cairo_pdf)

# ============================================================
# SECTION 3: Missing values
# ============================================================
cat("\n=== Section 3: missing values ===\n")
missing_grp <- map_dfr(unique(meta$group), function(grp) {
  sm  <- meta %>% filter(group == grp) %>% pull(sample)
  fm  <- rowMeans(is.na(mat_log[, sm, drop = FALSE]))
  ct  <- unique(meta$cell_type[meta$group == grp])
  cn  <- unique(meta$condition[meta$group == grp])
  tibble(group = grp, cell_type = ct, condition = cn, frac_missing = fm)
})
p_miss_bar <- missing_grp %>%
  mutate(bin = cut(frac_missing, breaks = seq(0, 1, 0.1), include.lowest = TRUE)) %>%
  group_by(condition, cell_type, bin) %>%
  summarise(n = dplyr::n(), .groups = "drop") %>%
  group_by(condition, cell_type) %>%
  mutate(frac = n / sum(n),
         cond_fct = factor(condition, levels = names(COND_COLS))) %>%
  ggplot(aes(bin, frac, fill = cond_fct)) +
  geom_col() + facet_grid(cell_type ~ cond_fct) +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  labs(x = "Missing fraction (per group)", y = "Proportion of proteins",
       title = "Per-group missingness distribution") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
        plot.title = element_text(hjust = 0.5))

p_miss_samp <- tibble(
  sample    = colnames(mat_log),
  frac_miss = colMeans(is.na(mat_log))
) %>%
  left_join(meta[, c("sample","cell_type","condition","cond_fct")], by = "sample") %>%
  ggplot(aes(x = reorder(sample, frac_miss), y = frac_miss, fill = cond_fct)) +
  geom_col() +
  scale_fill_manual(values = COND_COLS, name = "Condition") +
  labs(x = NULL, y = "Missing fraction", title = "Per-sample missingness") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
        plot.title = element_text(hjust = 0.5))

ggsave(diagnostic_path("BulkHEKA549_QC_03_MissingValues.pdf"),
       p_miss_bar / p_miss_samp + plot_annotation(tag_levels = "A"),
       width = 12, height = 10, device = cairo_pdf)

# ============================================================
# SECTION 4: PCA
# ============================================================
cat("\n=== Section 4: PCA ===\n")
keep_pca    <- rowMeans(is.na(mat_log)) <= 0.5
mat_pca_imp <- mat_log[keep_pca, ]
mat_pca_imp <- t(apply(mat_pca_imp, 1, function(x) {
  x[is.na(x)] <- mean(x, na.rm = TRUE); x
}))
colnames(mat_pca_imp) <- colnames(mat_log)

pca_res <- prcomp(t(mat_pca_imp), scale. = TRUE, center = TRUE)
pca_var <- round(100 * pca_res$sdev^2 / sum(pca_res$sdev^2), 1)
pca_df  <- as.data.frame(pca_res$x[, 1:2]) %>%
  rownames_to_column("sample") %>%
  left_join(meta[, c("sample","cell_type","condition","cond_fct")], by = "sample")

p_pca_ct <- ggplot(pca_df, aes(PC1, PC2, colour = cell_type, shape = cond_fct)) +
  geom_point(size = 3, alpha = 0.9) +
  scale_colour_manual(values = CT_COLS, name = "Cell type") +
  scale_shape_manual(values = c(16, 17, 15, 18), name = "Condition") +
  labs(title = "PCA — colour: cell type",
       x = sprintf("PC1 (%.1f%%)", pca_var[1]),
       y = sprintf("PC2 (%.1f%%)", pca_var[2])) +
  theme_classic(base_size = 13) + theme(plot.title = element_text(hjust = 0.5))

p_pca_fix <- ggplot(pca_df, aes(PC1, PC2, colour = cond_fct, shape = cell_type)) +
  geom_point(size = 3, alpha = 0.9) +
  scale_colour_manual(values = COND_COLS, name = "Condition") +
  scale_shape_manual(values = c(17, 16), name = "Cell type") +
  labs(title = "PCA — colour: fixation",
       x = sprintf("PC1 (%.1f%%)", pca_var[1]),
       y = sprintf("PC2 (%.1f%%)", pca_var[2])) +
  theme_classic(base_size = 13) + theme(plot.title = element_text(hjust = 0.5))

p_scree <- tibble(PC = 1:min(10, length(pca_var)), var = pca_var[1:min(10, length(pca_var))]) %>%
  ggplot(aes(PC, var)) +
  geom_col(fill = "grey60") + geom_line() + geom_point() +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "PC", y = "% Variance", title = "Scree plot") +
  theme_classic(base_size = 13) + theme(plot.title = element_text(hjust = 0.5))

pca_fig <- (p_pca_ct | p_pca_fix) / p_scree + plot_annotation(tag_levels = "A")
save_figure("FigS01", pca_fig,
       width = 12, height = 10)
ggsave(diagnostic_path("BulkHEKA549_QC_04_PCA.png"), pca_fig,
       width = 12, height = 10, dpi = 300, type = "cairo")

# ============================================================
# SECTION 5: Sample–sample correlation
# ============================================================
cat("\n=== Section 5: correlation ===\n")
cor_mat <- cor(mat_pca_imp, use = "everything", method = "pearson")
ann_col <- meta %>%
  select(sample, cell_type, condition) %>%
  column_to_rownames("sample")

CairoPDF(diagnostic_path("BulkHEKA549_QC_05_Correlation.pdf"), width = 10, height = 9)
pheatmap(cor_mat,
         annotation_row    = ann_col,
         annotation_col    = ann_col,
         annotation_colors = list(cell_type = CT_COLS, condition = COND_COLS),
         show_rownames = FALSE, show_colnames = FALSE,
         main = "Sample–sample Pearson correlation (log2, row-mean imputed)")
dev.off()

# ============================================================
# SECTION 6: CV analysis (SCoPE2-style: complete cases, median-normalised)
# ============================================================
cat("\n=== Section 6: CV analysis ===\n")
mat_lin      <- 2^mat_log
col_medians  <- colMedians(mat_lin, na.rm = TRUE)
mat_lin_norm <- sweep(mat_lin, 2, col_medians, FUN = "/")

cv_df <- map_dfr(unique(meta$group), function(grp) {
  sm     <- meta %>% filter(group == grp) %>% pull(sample)
  n_reps <- length(sm)
  sub    <- mat_lin_norm[, sm, drop = FALSE]
  n_valid  <- rowSums(!is.na(sub))
  min_obs  <- max(3L, n_reps)
  sub_cc   <- sub[n_valid >= min_obs, , drop = FALSE]
  cv_vals <- apply(sub_cc, 1, function(x) {
    x <- x[!is.na(x)]
    if (length(x) < 3) return(NA_real_)
    sd(x) / mean(x) * 100
  })
  cv_vals <- cv_vals[is.finite(cv_vals) & cv_vals > 0]
  tibble(
    group     = grp,
    cell_type = unique(meta$cell_type[meta$group == grp]),
    condition = unique(meta$condition[meta$group == grp]),
    cond_fct  = factor(unique(meta$condition[meta$group == grp]), levels = names(COND_COLS)),
    n_reps    = n_reps, n_complete = nrow(sub_cc), CV = cv_vals
  )
})

sample_totals <- tibble(sample = colnames(mat_lin), col_median = col_medians) %>%
  left_join(meta[, c("sample","cell_type","condition","group")], by = "sample") %>%
  group_by(group) %>% mutate(z = scale(col_median)[, 1]) %>% ungroup()
outlier_samples <- sample_totals %>% filter(abs(z) > 2)
if (nrow(outlier_samples) > 0) {
  cat("  Potential loading outliers (column median > 2 SD from group mean):\n")
  print(outlier_samples %>% select(sample, group, col_median, z))
}

p_cv <- ggplot(cv_df, aes(x = cond_fct, y = CV, fill = cond_fct)) +
  geom_violin(alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white") +
  facet_wrap(~ cell_type) +
  scale_fill_manual(values = COND_COLS) +
  coord_cartesian(ylim = c(0, 100)) +
  geom_hline(yintercept = 20, linetype = "dashed", colour = "red", linewidth = 0.6) +
  annotate("text", x = 0.5, y = 21, label = "20% reference", hjust = 0, size = 3, colour = "red") +
  labs(title = "Within-condition CV (SCoPE2-style: complete cases, median-normalised)",
       subtitle = "Red dashed = 20% reference  |  CV on linear intensities, column-median normalised",
       x = NULL, y = "CV (%)") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none",
        plot.title = element_text(hjust = 0.5))

p_loading <- sample_totals %>%
  mutate(cond_fct = factor(condition, levels = names(COND_COLS))) %>%
  ggplot(aes(x = reorder(sample, col_median), y = log2(col_median), fill = cond_fct)) +
  geom_col() +
  facet_wrap(~ cell_type, scales = "free_x") +
  scale_fill_manual(values = COND_COLS, name = "Condition") +
  labs(title = "Column median intensity per sample (loading check)",
       x = NULL, y = "log2(Median intensity)") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        plot.title = element_text(hjust = 0.5))

median_cv <- cv_df %>%
  group_by(group, n_reps, n_complete) %>%
  summarise(median_CV = round(median(CV, na.rm = TRUE), 1), .groups = "drop") %>%
  distinct(group, .keep_all = TRUE)
cat("Median CV per group:\n"); print(median_cv)

ggsave(diagnostic_path("BulkHEKA549_QC_06_CV.pdf"),
       p_cv / p_loading + plot_annotation(tag_levels = "A"),
       width = 12, height = 10, device = cairo_pdf)

# ============================================================
# SECTION 7: Normalise + save checkpoint
# ============================================================
cat("\n=== Section 7: Normalisation + checkpoint ===\n")

# Median normalisation: subtract column median so all samples share a median
mat_norm <- sweep(mat_log, 2, colMedians(mat_log, na.rm = TRUE), FUN = "-")

# Protein annotation table (drop-in compatible with downstream scripts:
# protein_id, Gene.names, Protein.names, Majority.protein.IDs, Peptides)
anno <- prot_long %>%
  as_tibble() %>%
  transmute(protein_id,
            Gene.names          = PG.ProteinNames,
            Protein.names       = PG.ProteinDescriptions,
            Majority.protein.IDs = PG.ProteinAccessions) %>%
  distinct(protein_id, .keep_all = TRUE) %>%
  left_join(as_tibble(pep_per_prot), by = "protein_id") %>%
  mutate(Peptides = ifelse(is.na(Peptides), 0L, Peptides))
# keep only proteins present in the matrix, ordered to match
anno <- anno %>% filter(protein_id %in% rownames(mat_norm))

qc_summary <- bind_rows(
  prec_counts %>% group_by(condition, cell_type) %>%
    summarise(mean_IDs = round(mean(Precursors), 1), level = "Precursor", .groups = "drop"),
  pep_counts  %>% group_by(condition, cell_type) %>%
    summarise(mean_IDs = round(mean(Peptides),   1), level = "Peptide",   .groups = "drop"),
  prot_counts %>% group_by(condition, cell_type) %>%
    summarise(mean_IDs = round(mean(Proteins),   1), level = "Protein",   .groups = "drop")
)
save_object("bulk_qc_summary", qc_summary)

save_object(
  "bulk_proteins",
  list(
    mat         = mat_norm,       # median-normalised log2 matrix
    mat_raw_log = mat_log,        # unnormalised log2 matrix
    mat_pca_imp = mat_pca_imp,    # imputed matrix used for PCA
    meta        = meta,           # sample metadata
    anno        = anno            # protein annotation
  )
)
cat(sprintf("Saved: BulkHEKA549_proteins_filtered.rds  (%d proteins x %d samples)\n",
            nrow(mat_norm), ncol(mat_norm)))
