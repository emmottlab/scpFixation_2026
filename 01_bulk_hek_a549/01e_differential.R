# 01e_differential.R
#
# Single-cell proteomics of chemically fixed cells
# DIFFERENTIAL ABUNDANCE TABLES (bulk HEK/A549) — no figure
#
# limma differential abundance for the two contrasts the manuscript uses:
# A549 versus HEK-293T within each condition, and each fixed condition versus
# unfixed. Writes the tables consumed by Figure 1.
#

# Spectronaut DIA peptide report (for the peptide-level UpSet; see bulk_1_QC_Overview.R).
DIA_DIR    <- DIR_DIA
DIA_PREFIX <- "20260717_151550_LN_202607_A549-HEK_fixation_bulk_"
dia_path   <- function(suffix) file.path(DIA_DIR, paste0(DIA_PREFIX, suffix))
PEP_LONG   <- dia_path("Report-peptide-normal.tsv")
DROP_SAMPLES <- "HEK_Unfixed_1"   # low-quality outlier run (see bulk_1_QC_Overview.R)

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr)
  library(data.table)
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(pheatmap)
  library(viridis)
  library(Cairo)
  library(matrixStats)
  library(UpSetR)
})

filter    <- dplyr::filter
select    <- dplyr::select
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
rename    <- dplyr::rename

COND_COLS <- c(
  Unfixed      = "#4477AA",
  Formaldehyde = "#EE6677",
  Methanol     = "#228833",
  FA_Methanol  = "#CCBB44"
)
CT_COLS <- c(HEK = "#7B2D8B", A549 = "#E6A817")
COND_LABELS <- c(
  Unfixed      = "Unfixed",
  Formaldehyde = "Formaldehyde",
  Methanol     = "Methanol",
  FA_Methanol  = "FA + Methanol"
)

# ============================================================
# LOAD CHECKPOINT
# ============================================================
cat("\n=== Loading checkpoint ===\n")
ck   <- read_output("bulk_proteins")
mat  <- ck$mat        # median-normalised log2 matrix
meta <- ck$meta
anno <- ck$anno
cat(sprintf("  %d proteins × %d samples\n", nrow(mat), ncol(mat)))

# ============================================================
# SECTION 1: Protein overlap & Jaccard analysis
# ============================================================
cat("\n=== Section 1: Protein overlap ===\n")

# Presence = detected in ≥1 replicate within the group
presence <- map_dfr(unique(meta$group), function(grp) {
  sm     <- meta %>% filter(group == grp) %>% pull(sample)
  present <- rowSums(!is.na(mat[, sm, drop = FALSE])) >= 1
  tibble(
    protein   = rownames(mat),
    group     = grp,
    condition = unique(meta$condition[meta$group == grp]),
    cell_type = unique(meta$cell_type[meta$group == grp]),
    present   = present
  )
})

# ---- Peptide-level presence (from Spectronaut DIA peptide report) ----
# Loaded separately so the UpSet can compare protein vs peptide overlap patterns.
cat("  Loading DIA peptide report for peptide-level UpSet...\n")
pep_dt <- fread(PEP_LONG, sep = "\t", check.names = FALSE, showProgress = FALSE,
                select = c("R.FileName", "EG.PrecursorId", "PG.Quantity"))
setnames(pep_dt, old = names(pep_dt), new = trimws(names(pep_dt)))
# stripped peptide sequence: drop flanking underscores, [modifications], charge suffix
pep_dt[, peptide := gsub("\\[[^]]*\\]", "", EG.PrecursorId)]
pep_dt[, peptide := gsub("_|\\.[0-9]+$", "", peptide)]
pep_dt[, `:=`(
  cell_type = fifelse(grepl("_Hek_", R.FileName, ignore.case = TRUE), "HEK",
              fifelse(grepl("_A549_", R.FileName, ignore.case = TRUE), "A549", NA_character_)),
  condition = fcase(
    grepl("Formaldehyde_and_methanol", R.FileName, ignore.case = TRUE), "FA_Methanol",
    grepl("Formaldehyde",              R.FileName, ignore.case = TRUE), "Formaldehyde",
    grepl("Methanol",                  R.FileName, ignore.case = TRUE), "Methanol",
    grepl("Unfixed",                   R.FileName, ignore.case = TRUE), "Unfixed",
    default = NA_character_),
  rep = str_match(R.FileName, "_(\\d)_DIA")[, 2]
)]
pep_dt <- pep_dt[!is.na(cell_type) & !is.na(condition) & !is.na(rep)]
pep_dt[, sample := paste0(cell_type, "_", condition, "_", rep)]
pep_dt <- pep_dt[!(sample %in% DROP_SAMPLES) & !is.na(PG.Quantity) & PG.Quantity > 0]
pep_dt[, group := paste0(cell_type, "_", condition)]

# present in a group if the stripped sequence is detected in >= 1 of its samples
pres_dt <- unique(pep_dt[, .(peptide, group, condition, cell_type)])
pres_dt[, present := TRUE]
# expand to peptide x group grid so absent combinations are FALSE
all_pep <- unique(pres_dt$peptide); all_grp <- unique(pres_dt[, .(group, condition, cell_type)])
grid <- CJ(peptide = all_pep, group = all_grp$group)
grid[all_grp, on = "group", c("condition","cell_type") := .(condition, cell_type)]
grid[pres_dt, on = .(peptide, group), present := i.present]
grid[is.na(present), present := FALSE]
pep_presence <- as_tibble(grid)
cat(sprintf("  Peptides loaded: %d sequences × %d groups\n",
            n_distinct(pep_presence$peptide), n_distinct(pep_presence$group)))

# Overlap vs Unfixed (per cell line)
# Primary metric: % of Unfixed proteins also detected in the fixed condition
# (= N_intersection / N_unfixed × 100).  More intuitive than Jaccard since
# it directly answers "what fraction of Unfixed IDs survive fixation?"
# Jaccard = |A∩B|/|A∪B| is penalised by proteins unique to either set, so
# Jaccard 0.75 ≠ "75% shared" — it corresponds to ~85-90% recovery.
jaccard_df <- map_dfr(c("HEK", "A549"), function(ct) {
  u_prots <- presence %>%
    filter(cell_type == ct, condition == "Unfixed", present) %>%
    pull(protein)
  map_dfr(setdiff(names(COND_COLS), "Unfixed"), function(cond) {
    f_prots <- presence %>%
      filter(cell_type == ct, condition == cond, present) %>%
      pull(protein)
    n_inter <- length(intersect(u_prots, f_prots))
    tibble(
      cell_type   = ct,
      condition   = cond,
      Jaccard     = n_inter / length(union(u_prots, f_prots)),
      pct_recover = n_inter / length(u_prots) * 100,
      N_unfixed   = length(u_prots),
      N_fixed     = length(f_prots),
      N_shared    = n_inter
    )
  })
}) %>%
  mutate(cond_fct = factor(condition, levels = names(COND_COLS)[-1]))

write.csv(jaccard_df, table_path("BulkHEKA549_Jaccard.csv"), row.names = FALSE)

p_jacc <- ggplot(jaccard_df,
                 aes(x = cond_fct, y = pct_recover, fill = cond_fct)) +
  geom_col(alpha = 0.8) +
  geom_text(aes(label = sprintf("%.1f%%\n(J=%.3f)\nn=%d shared",
                                pct_recover, Jaccard, N_shared)),
            vjust = -0.3, size = 3.2) +
  facet_wrap(~ cell_type) +
  scale_fill_manual(values = COND_COLS) +
  scale_y_continuous(limits = c(0, 115), expand = c(0, 0),
                     labels = function(x) paste0(x, "%")) +
  labs(title = "% of Unfixed proteins recovered in each fixed condition",
       subtitle = "Jaccard index shown in brackets — J = intersection/union, not % shared",
       x = NULL, y = "% of Unfixed proteins also detected") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "none",
        plot.title    = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 10, colour = "grey40"))

# ---- UpSet helper: build integer presence matrix per cell line ----
# feat_col: column name in the presence/pep_presence tibble ("protein"/"peptide")
make_upset_data <- function(df, ct, feat_col) {
  df %>%
    filter(cell_type == ct) %>%
    select(all_of(c(feat_col, "condition", "present"))) %>%
    distinct() %>%
    pivot_wider(names_from = condition, values_from = present,
                values_fill = FALSE, values_fn = any) %>%
    select(-all_of(feat_col)) %>%
    mutate(across(everything(), as.integer)) %>%
    as.data.frame()
}

draw_upset <- function(df, ct, level, col_vec = COND_COLS) {
  # Embed cell-type and level into axis labels — grid::grid.text() and
  # base title() both fail after upset()'s grid rendering.
  # Qualify as UpSetR::upset — ComplexUpset (loaded by bulk_MainFig02) also
  # exports upset() with a different signature and would mask this otherwise.
  # print() is required when the script is source()d (return values do not
  # auto-print outside an interactive REPL). UpSetR calls grid.newpage()
  # internally, so the pdf() device is opened with onefile = FALSE below to
  # avoid an extra blank leading page.
  print(UpSetR::upset(df,
        sets            = names(COND_COLS),
        nintersects     = 20,
        order.by        = "freq",
        main.bar.color  = "grey30",
        sets.bar.color  = unname(col_vec),
        text.scale      = 1.4,
        mainbar.y.label = sprintf("%s %s intersection size", ct, level),
        sets.x.label    = sprintf("%s %s per condition",     ct, level),
        mb.ratio        = c(0.65, 0.35)))
}

# Pre-compute all four upset data frames BEFORE removing dplyr masks
ud_hek_prot  <- make_upset_data(presence,     "HEK",  "protein")
ud_a549_prot <- make_upset_data(presence,     "A549", "protein")
ud_hek_pep   <- make_upset_data(pep_presence, "HEK",  "peptide")
ud_a549_pep  <- make_upset_data(pep_presence, "A549", "peptide")

# Save Jaccard plot separately
ggsave(diagnostic_path("BulkHEKA549_Comp_01a_Overlap_Jaccard.pdf"), p_jacc,
       width = 10, height = 6, device = cairo_pdf)

# UpSet plots — each saved to its own PDF to avoid multi-page device issues.
# Remove dplyr global masks before calling upset() (they interfere with
# UpSetR's internal rendering when loaded via library(tidyverse)).
filter_bk    <- filter;    rm(filter,    envir = .GlobalEnv)
select_bk    <- select;    rm(select,    envir = .GlobalEnv)
mutate_bk    <- mutate;    rm(mutate,    envir = .GlobalEnv)
summarise_bk <- summarise; rm(summarise, envir = .GlobalEnv)
rename_bk    <- rename;    rm(rename,    envir = .GlobalEnv)

pdf(diagnostic_path("BulkHEKA549_Comp_01b_UpSet_HEK_Protein.pdf"), width = 12, height = 8, onefile = FALSE)
draw_upset(ud_hek_prot,  "HEK",  "Protein"); dev.off()

pdf(diagnostic_path("BulkHEKA549_Comp_01c_UpSet_A549_Protein.pdf"), width = 12, height = 8, onefile = FALSE)
draw_upset(ud_a549_prot, "A549", "Protein"); dev.off()

pdf(diagnostic_path("BulkHEKA549_Comp_01d_UpSet_HEK_Peptide.pdf"), width = 12, height = 8, onefile = FALSE)
draw_upset(ud_hek_pep,   "HEK",  "Peptide"); dev.off()

pdf(diagnostic_path("BulkHEKA549_Comp_01e_UpSet_A549_Peptide.pdf"), width = 12, height = 8, onefile = FALSE)
draw_upset(ud_a549_pep,  "A549", "Peptide"); dev.off()

# Restore dplyr masks
filter    <- filter_bk;    select    <- select_bk
mutate    <- mutate_bk;    summarise <- summarise_bk
rename    <- rename_bk

# ============================================================
# SECTION 2: limma — prepare matrix and design
# ============================================================
cat("\n=== Section 2: limma differential expression ===\n")

# Keep proteins with ≥2 non-NA values in at least 2 groups
min_obs_filter <- function(mat, meta, min_obs = 2, min_groups = 2) {
  group_obs <- map(unique(meta$group), function(grp) {
    sm <- meta %>% filter(group == grp) %>% pull(sample)
    rowSums(!is.na(mat[, sm, drop = FALSE]))
  })
  sufficient <- Reduce("+", lapply(group_obs, function(x) as.integer(x >= min_obs)))
  rownames(mat)[sufficient >= min_groups]
}

keep_prots  <- min_obs_filter(mat, meta, min_obs = 2, min_groups = 2)
mat_de      <- mat[keep_prots, ]
cat(sprintf("  Proteins passing min-obs filter: %d\n", length(keep_prots)))

# Minimum-value imputation for the remaining NAs (within each sample)
# Replace with minimum observed value in that sample minus a small shift
impute_min <- function(m) {
  for (j in seq_len(ncol(m))) {
    na_idx <- is.na(m[, j])
    if (any(na_idx)) {
      m[na_idx, j] <- min(m[, j], na.rm = TRUE) - 0.5
    }
  }
  m
}
mat_imp <- impute_min(mat_de)

# Design matrix — 8 groups (CellType × Condition)
groups     <- factor(meta$group,
                     levels = c("HEK_Unfixed",  "HEK_Formaldehyde",  "HEK_Methanol",  "HEK_FA_Methanol",
                                "A549_Unfixed", "A549_Formaldehyde", "A549_Methanol", "A549_FA_Methanol"))
design     <- model.matrix(~0 + groups)
colnames(design) <- levels(groups)

# Fit the full model once for both contrast sets
fit_full   <- lmFit(mat_imp[, meta$sample], design)

# ============================================================
# SECTION 3: Contrast A — A549 vs HEK per fixation condition
# ============================================================
ct_contrasts <- makeContrasts(
  A549_vs_HEK_Unfixed      = A549_Unfixed      - HEK_Unfixed,
  A549_vs_HEK_Formaldehyde = A549_Formaldehyde - HEK_Formaldehyde,
  A549_vs_HEK_Methanol     = A549_Methanol     - HEK_Methanol,
  A549_vs_HEK_FA_Methanol  = A549_FA_Methanol  - HEK_FA_Methanol,
  levels = design
)
fit_ct   <- contrasts.fit(fit_full, ct_contrasts)
fit_ct   <- eBayes(fit_ct, trend = TRUE)

da_ct_list <- lapply(colnames(ct_contrasts), function(cn) {
  tt <- topTable(fit_ct, coef = cn, number = Inf, sort.by = "none",
                 adjust.method = "BH")
  tt %>%
    rownames_to_column("protein_id") %>%
    rename(padj = adj.P.Val, pvalue = P.Value) %>%
    left_join(anno[, c("protein_id","Gene.names")], by = "protein_id") %>%
    mutate(contrast  = cn,
           condition = str_extract(cn, "Unfixed|Formaldehyde|Methanol|FA_Methanol"),
           sig       = padj < 0.05 & abs(logFC) > 0.5)
})
da_ct <- bind_rows(da_ct_list)
save_object("bulk_da_celltype", da_ct)

## Volcano plots — A549 vs HEK per condition ----
make_volcano <- function(df, title) {
  df_plot <- df %>% mutate(sig = padj < 0.05 & abs(logFC) > 0.5)
  top_lab <- df_plot %>% arrange(padj) %>% head(20)
  ggplot(df_plot, aes(x = logFC, y = -log10(pvalue))) +
    geom_point(aes(colour = sig), size = 0.8, alpha = 0.6) +
    scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#E64B35"),
                        guide = "none") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "red",
               linewidth = 0.5) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", colour = "grey50",
               linewidth = 0.5) +
    geom_text_repel(data = top_lab,
                    aes(label = coalesce(Gene.names, protein_id)),
                    size = 2.5, max.overlaps = 12, force = 2) +
    labs(title = title,
         x = "log2FC (A549 − HEK)",
         y = expression(-log[10](p))) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5))
}

pv_U  <- make_volcano(da_ct_list[[1]], "Unfixed")
pv_F  <- make_volcano(da_ct_list[[2]], "Formaldehyde")
pv_M  <- make_volcano(da_ct_list[[3]], "Methanol")
pv_FM <- make_volcano(da_ct_list[[4]], "FA + Methanol")

ggsave(diagnostic_path("BulkHEKA549_Comp_02_CellType_Volcanos.pdf"),
       (pv_U | pv_F) / (pv_M | pv_FM) + plot_annotation(tag_levels = "A"),
       width = 14, height = 10, device = cairo_pdf)

# ============================================================
# SECTION 4: LFC Concordance — Spearman ρ vs Unfixed
# ============================================================
cat("\n=== Section 4: LFC concordance ===\n")

lfc_wide <- da_ct %>%
  select(protein_id, logFC, condition) %>%
  pivot_wider(names_from = condition, values_from = logFC)

# ---- Detection filter: remove the "+" cross-hair artifact ----
# When a protein is not detected in a condition it receives a minimum-value
# imputed intensity (min - 0.5) in both cell lines.  The A549 vs HEK LFC is
# then ≈ 0, regardless of the true biology, producing horizontal or vertical
# arms in the scatter (a "+").  The fix: for each scatter comparison (fixed
# condition vs Unfixed) restrict to proteins with ≥1 *real* (non-NA,
# pre-imputation) observation in all 4 relevant groups:
#   HEK_Unfixed, A549_Unfixed, HEK_<cond>, A549_<cond>.

# Build per-group detection counts from the original NA-containing matrix
detect_grp <- map_dfr(unique(meta$group), function(grp) {
  sm <- meta %>% filter(group == grp) %>% pull(sample)
  tibble(
    protein_id = rownames(mat),
    group      = grp,
    n_det      = rowSums(!is.na(mat[, sm, drop = FALSE]))
  )
})

# Returns protein IDs with ≥1 real observation in all 4 groups for a contrast
det_filter <- function(cond) {
  grps <- c("HEK_Unfixed", "A549_Unfixed",
            paste0("HEK_", cond), paste0("A549_", cond))
  detect_grp %>%
    filter(group %in% grps) %>%
    group_by(protein_id) %>%
    summarise(pass = all(n_det >= 1), .groups = "drop") %>%
    filter(pass) %>%
    pull(protein_id)
}

spearman_df <- map_dfr(c("Formaldehyde", "Methanol", "FA_Methanol"), function(cond) {
  if (!cond %in% colnames(lfc_wide)) {
    return(tibble(condition = cond, rho = NA, pvalue = NA, N = 0))
  }
  det <- det_filter(cond)
  df_sub <- lfc_wide %>%
    filter(protein_id %in% det,
           !is.na(Unfixed), !is.na(.data[[cond]]))
  ct <- cor.test(df_sub$Unfixed, df_sub[[cond]],
                 method = "spearman", exact = FALSE)
  tibble(condition = cond, rho = ct$estimate, pvalue = ct$p.value, N = nrow(df_sub))
}) %>%
  mutate(cond_fct = factor(condition, levels = names(COND_COLS)[-1]))

cat("Spearman ρ of A549-vs-HEK LFCs vs Unfixed (detection-filtered):\n")
print(spearman_df)

p_spearman <- ggplot(spearman_df, aes(x = cond_fct, y = rho, fill = cond_fct)) +
  geom_col(alpha = 0.85) +
  scale_fill_manual(values = COND_COLS) +
  scale_y_continuous(limits = c(0, 1)) +
  geom_text(aes(label = sprintf("ρ=%.3f\nn=%d", rho, N)),
            vjust = -0.3, size = 4) +
  labs(title = "LFC concordance with Unfixed (A549 vs HEK)",
       x = NULL, y = "Spearman ρ") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5))

## Scatter plots — LFC per fixed condition vs Unfixed ----
# det_prots: proteins that pass the 4-group detection filter; passing NULL
# uses all proteins (unfiltered, i.e. will show the "+" artefact).
make_lfc_scatter <- function(lfc_wide, cond, col, det_prots = NULL) {
  df <- lfc_wide %>%
    filter(!is.na(Unfixed), !is.na(.data[[cond]]))
  if (!is.null(det_prots)) {
    df <- df %>% filter(protein_id %in% det_prots)
  }
  sr <- cor(df$Unfixed, df[[cond]], method = "spearman")
  pr <- cor(df$Unfixed, df[[cond]], method = "pearson")
  ggplot(df, aes(x = Unfixed, y = .data[[cond]])) +
    geom_point(alpha = 0.25, size = 0.7, colour = col) +
    geom_smooth(method = "lm", se = FALSE, colour = "steelblue", linewidth = 0.8) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -3.2,
             label = sprintf("Pearson r = %.3f", pr), size = 3.5) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -1.2,
             label = sprintf("Spearman ρ = %.3f", sr), size = 3.5) +
    labs(title = COND_LABELS[cond],
         x = "Unfixed (log2FC A549−HEK)",
         y = sprintf("%s (log2FC A549−HEK)", COND_LABELS[cond]),
         subtitle = sprintf("n = %d proteins (detected in all 4 groups)", nrow(df))) +
    theme_classic(base_size = 13) + theme(plot.title = element_text(hjust = 0.5))
}

p_scat_F  <- make_lfc_scatter(lfc_wide, "Formaldehyde", COND_COLS["Formaldehyde"],
                               det_filter("Formaldehyde"))
p_scat_M  <- make_lfc_scatter(lfc_wide, "Methanol",     COND_COLS["Methanol"],
                               det_filter("Methanol"))
p_scat_FM <- make_lfc_scatter(lfc_wide, "FA_Methanol",  COND_COLS["FA_Methanol"],
                               det_filter("FA_Methanol"))

ggsave(diagnostic_path("BulkHEKA549_Comp_03_LFC_Concordance.pdf"),
       p_spearman / (p_scat_F | p_scat_M | p_scat_FM) +
         plot_annotation(tag_levels = "A"),
       width = 14, height = 10, device = cairo_pdf)

# ============================================================
# SECTION 5: Heatmap of top DA proteins (A549 vs HEK)
# ============================================================
# NOTE on imputation and heatmap honesty:
#   mat_imp assigns min(col) - 0.5 to every missing value before limma, so
#   proteins not detected in a fixed condition receive uniformly low values.
#   Row-scaling then exaggerates this: imputed-low → deep blue stripe across
#   an entire fixation condition.  The apparent "condition differences" in the
#   heatmap are therefore a mix of real biology and missing-data artefact.
#
#   To distinguish the two, we use the original NA-containing matrix here.
#   pheatmap row-scales with na.rm = TRUE and renders NA cells as light grey.
#   Grey cells = not detected in this replicate; coloured cells = real signal.
#   Compare this with the SCP heatmap (scplainer, no minimum-value imputation)
#   to judge which patterns are reproducible.
# ============================================================
cat("\n=== Section 5: Heatmap top DA proteins ===\n")

# Top 50 proteins: significant in Unfixed (padj < 0.05, |logFC| > 0.5) AND
# detected in every individual run (no NAs across all 31 samples).
# This guarantees zero grey cells when displaying the full column set.
all_detected_prots <- detect_grp %>%
  group_by(protein_id) %>%
  summarise(n_groups_detected = sum(n_det >= 1), .groups = "drop") %>%
  filter(n_groups_detected == length(unique(meta$group))) %>%
  pull(protein_id)

# Stricter: require non-NA in every one of the 31 samples
complete_prots <- rownames(mat)[rowSums(is.na(mat)) == 0]

top_prots <- da_ct %>%
  filter(condition == "Unfixed", !is.na(padj),
         padj < 0.05, abs(logFC) > 0.5,
         protein_id %in% complete_prots) %>%
  arrange(padj) %>%
  slice_head(n = 50) %>%
  pull(protein_id)

cat(sprintf("  Complete proteins (no NAs in any run): %d\n", length(complete_prots)))
cat(sprintf("  Sig. in Unfixed AND complete across all runs: %d (showing top %d)\n",
            sum(complete_prots %in%
              (da_ct %>% filter(condition=="Unfixed", padj<0.05, abs(logFC)>0.5) %>% pull(protein_id))),
            length(top_prots)))

# Full 31-sample display — no NAs because proteins were filtered to those
# detected in every individual run.  Row-scale + hierarchical clustering
# on both axes; cell_type should dominate the column clustering.

row_labs <- anno$Gene.names[match(top_prots, anno$protein_id)]
row_labs[is.na(row_labs) | row_labs == ""] <- top_prots[is.na(row_labs) | row_labs == ""]

top_mat <- mat[top_prots, ]   # complete — zero NAs guaranteed

col_ord <- meta %>% arrange(cell_type, cond_fct) %>% pull(sample)

col_ann <- meta %>%
  select(sample, cell_type, condition) %>%
  column_to_rownames("sample") %>%
  as.data.frame()

pdf(diagnostic_path("BulkHEKA549_Comp_04_Heatmap.pdf"), width = 14, height = 12)
pheatmap(top_mat[, col_ord],
         scale             = "row",
         annotation_col    = col_ann[col_ord, , drop = FALSE],
         annotation_colors = list(cell_type = CT_COLS, condition = COND_COLS),
         color             = viridis(100, option = "D"),
         breaks            = seq(-3, 3, length.out = 101),
         labels_row        = row_labs,
         show_colnames     = FALSE,
         cluster_rows      = TRUE,
         cluster_cols      = TRUE,
         clustering_method = "complete",
         main = sprintf("Top %d DA proteins: sig. Unfixed & detected in every run (%d eligible)",
                        length(top_prots),
                        sum(complete_prots %in%
                          (da_ct %>% filter(condition=="Unfixed", padj<0.05,
                                            abs(logFC)>0.5) %>% pull(protein_id)))),
         fontsize_row      = 8)
dev.off()

# ============================================================
# SECTION 6: Contrast B — Fixed vs Unfixed per cell line
# ============================================================
cat("\n=== Section 6: Fixed vs Unfixed contrasts ===\n")

fix_contrasts <- makeContrasts(
  HEK_F_vs_U   = HEK_Formaldehyde  - HEK_Unfixed,
  HEK_M_vs_U   = HEK_Methanol      - HEK_Unfixed,
  HEK_FM_vs_U  = HEK_FA_Methanol   - HEK_Unfixed,
  A549_F_vs_U  = A549_Formaldehyde  - A549_Unfixed,
  A549_M_vs_U  = A549_Methanol      - A549_Unfixed,
  A549_FM_vs_U = A549_FA_Methanol   - A549_Unfixed,
  levels = design
)
fit_fix <- contrasts.fit(fit_full, fix_contrasts)
fit_fix <- eBayes(fit_fix, trend = TRUE)

da_fix_list <- lapply(colnames(fix_contrasts), function(cn) {
  tt <- topTable(fit_fix, coef = cn, number = Inf, sort.by = "none",
                 adjust.method = "BH")
  tt %>%
    rownames_to_column("protein_id") %>%
    rename(padj = adj.P.Val, pvalue = P.Value) %>%
    left_join(anno[, c("protein_id", "Gene.names")], by = "protein_id") %>%
    mutate(
      contrast  = cn,
      cell_type = if_else(grepl("^HEK", cn), "HEK", "A549"),
      condition = case_when(
        grepl("_FM_", cn) ~ "FA_Methanol",
        grepl("_F_",  cn) ~ "Formaldehyde",
        grepl("_M_",  cn) ~ "Methanol"
      ),
      sig = padj < 0.05 & abs(logFC) > 0.5
    )
})
da_fix <- bind_rows(da_fix_list)
save_object("bulk_da_fixation", da_fix)

## Volcano plots — fixed vs unfixed (3 conditions × 2 cell lines = 6 panels) ----
make_fix_volcano <- function(df, ct, cond) {
  col <- COND_COLS[cond]
  df_plot <- df %>%
    filter(cell_type == ct, condition == cond) %>%
    mutate(sig = padj < 0.05 & abs(logFC) > 0.5)
  top_lab <- df_plot %>% arrange(padj) %>% head(15)
  ggplot(df_plot, aes(x = logFC, y = -log10(pvalue))) +
    geom_point(aes(colour = sig), size = 0.8, alpha = 0.6) +
    scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = col),
                        guide = "none") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "red",
               linewidth = 0.5) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed",
               colour = "grey50", linewidth = 0.5) +
    geom_text_repel(data = top_lab,
                    aes(label = coalesce(Gene.names, protein_id)),
                    size = 2.5, max.overlaps = 10) +
    labs(title = sprintf("%s: %s vs Unfixed", ct, COND_LABELS[cond]),
         x = "log2FC (fixed − unfixed)",
         y = expression(-log[10](p))) +
    theme_classic(base_size = 12) + theme(plot.title = element_text(hjust = 0.5, size = 11))
}

p_fix_grid <- (
  make_fix_volcano(da_fix, "HEK",  "Formaldehyde") |
  make_fix_volcano(da_fix, "HEK",  "Methanol")     |
  make_fix_volcano(da_fix, "HEK",  "FA_Methanol")
) / (
  make_fix_volcano(da_fix, "A549", "Formaldehyde") |
  make_fix_volcano(da_fix, "A549", "Methanol")     |
  make_fix_volcano(da_fix, "A549", "FA_Methanol")
)

ggsave(diagnostic_path("BulkHEKA549_Comp_05_Fixation_Volcanos.pdf"),
       p_fix_grid + plot_annotation(tag_levels = "A"),
       width = 15, height = 10, device = cairo_pdf)

# ============================================================
# SECTION 7: Summary statistics
# ============================================================
cat("\n=== Summary: DA hits ===\n")

sig_ct <- da_ct %>% filter(sig) %>%
  group_by(condition) %>% summarise(n_sig = n(), .groups = "drop")
cat("A549 vs HEK significant hits per condition:\n")
print(sig_ct)

sig_fix <- da_fix %>% filter(sig) %>%
  group_by(cell_type, condition) %>% summarise(n_sig = n(), .groups = "drop")
cat("\nFixed vs Unfixed significant hits per cell line × condition:\n")
print(sig_fix)

cat("\n=== Comparison complete ===\n")
