# 01b_supp_qc.R
#
# Single-cell proteomics of chemically fixed cells
# SUPPLEMENTARY FIGURE S2 — bulk HEK/A549 identification and correlation QC
#
# Per-run identification counts, replicate correlation and coefficient of
# variation for the bulk arm.
#
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(viridis)
  library(Cairo)
  library(matrixStats)
})

filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate
summarise <- dplyr::summarise; rename <- dplyr::rename

# ============================================================
# PARAMETERS
# ============================================================
COND_LEV  <- c("Unfixed", "Formaldehyde", "Methanol", "FA_Methanol")
COND_COLS <- c(Unfixed = "#4477AA", Formaldehyde = "#EE6677",
               Methanol = "#228833", FA_Methanol = "#CCBB44")
CT_COLS   <- c(HEK = "#7B2D8B", A549 = "#E6A817")
MIN_COMPLETE <- 3   # min complete observations per group for CV

theme_set(theme_classic(base_size = 15))

# ============================================================
# SECTION 1: Load checkpoint
# ============================================================
ck   <- read_output("bulk_proteins")
mat  <- ck$mat; meta <- ck$meta
meta$condition <- factor(meta$condition, levels = COND_LEV)
meta$cell_type <- factor(meta$cell_type, levels = c("HEK", "A549"))
# short sample labels for axes: <cell>_<cond><rep-index>
meta <- meta %>% group_by(group) %>%
  mutate(slab = paste0(cell_type, "_", substr(condition, 1, 2), row_number())) %>%
  ungroup()
slab <- setNames(meta$slab, meta$sample)

# ============================================================
# SECTION 2 (Panel A): ID depth at precursor / peptide / protein level
# ============================================================
idc <- read_output("bulk_qc_summary") %>%
  mutate(condition = factor(condition, levels = COND_LEV),
         cell_type = factor(cell_type, levels = c("HEK", "A549")),
         level = factor(level, levels = c("Precursor", "Peptide", "Protein")))

p_id <- ggplot(idc, aes(condition, mean_IDs, fill = condition, alpha = cell_type)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65,
           colour = "grey25", linewidth = 0.3) +
  facet_wrap(~ level, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  scale_alpha_manual(values = c(HEK = 0.55, A549 = 1), name = "Cell line") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Mean identifications") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 10),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"))

# ============================================================
# SECTION 3 (Panel B): Per-sample intensity distributions
# ============================================================
dist_df <- as_tibble(mat, rownames = "protein_id") %>%
  pivot_longer(-protein_id, names_to = "sample", values_to = "int") %>%
  filter(is.finite(int)) %>%
  left_join(meta %>% select(sample, condition, cell_type, slab), by = "sample")
samp_ord <- meta %>% arrange(cell_type, condition) %>% pull(slab)
dist_df$slab <- factor(dist_df$slab, levels = samp_ord)

p_dist <- ggplot(dist_df, aes(slab, int, fill = condition)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3) +
  scale_fill_manual(values = COND_COLS, name = "Condition") +
  labs(x = NULL, y = "log2 intensity (norm.)") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))

# ============================================================
# SECTION 4 (Panel C): Data completeness per sample
# ============================================================
comp_df <- tibble(sample = colnames(mat),
                  pct_complete = 100 * colMeans(!is.na(mat))) %>%
  left_join(meta %>% select(sample, condition, cell_type, slab), by = "sample")
comp_df$slab <- factor(comp_df$slab, levels = samp_ord)

p_comp <- ggplot(comp_df, aes(slab, pct_complete, fill = condition)) +
  geom_col(colour = "grey25", linewidth = 0.2, width = 0.8) +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, 100)) +
  labs(x = NULL, y = "% proteins quantified") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))

# ============================================================
# SECTION 5 (Panel D): Sample correlation heatmap
# ============================================================
cor_mat <- cor(ck$mat_pca_imp, use = "everything", method = "pearson")
colnames(cor_mat) <- slab[colnames(cor_mat)]
rownames(cor_mat) <- slab[rownames(cor_mat)]
ord <- meta %>% arrange(cell_type, condition) %>% pull(slab)
cor_long <- as_tibble(cor_mat, rownames = "s1") %>%
  pivot_longer(-s1, names_to = "s2", values_to = "r") %>%
  mutate(s1 = factor(s1, levels = ord), s2 = factor(s2, levels = rev(ord)))

p_cor <- ggplot(cor_long, aes(s1, s2, fill = r)) +
  geom_tile() +
  scale_fill_viridis(name = "Pearson r", option = "D", limits = c(min(cor_mat), 1)) +
  labs(x = NULL, y = NULL) +
  coord_equal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
        axis.text.y = element_text(size = 6),
        legend.key.height = unit(1.1, "cm"))

# ============================================================
# SECTION 6 (Panel E): Within-condition CV (SCoPE2-style)
# ============================================================
# CV on complete cases per group, linear intensities, column-median normalised.
lin <- 2 ^ ck$mat_raw_log
lin <- sweep(lin, 2, matrixStats::colMedians(lin, na.rm = TRUE), "/")

cv_df <- map_dfr(unique(meta$group), function(grp) {
  cols <- meta$sample[meta$group == grp]
  if (length(cols) < MIN_COMPLETE) return(NULL)
  sub  <- lin[, cols, drop = FALSE]
  sub_cc <- sub[rowSums(is.na(sub)) == 0, , drop = FALSE]
  if (nrow(sub_cc) < 1) return(NULL)
  cvv <- apply(sub_cc, 1, function(x) sd(x) / mean(x) * 100)
  cvv <- cvv[is.finite(cvv) & cvv > 0]
  m   <- meta[match(grp, meta$group), ]
  tibble(group = grp, condition = m$condition, cell_type = m$cell_type, CV = cvv)
}) %>% mutate(condition = factor(condition, levels = COND_LEV),
              cell_type = factor(cell_type, levels = c("HEK", "A549")))

med_cv <- cv_df %>% group_by(condition, cell_type) %>%
  summarise(m = median(CV), .groups = "drop")

p_cv <- ggplot(cv_df, aes(condition, CV, fill = condition)) +
  geom_hline(yintercept = 20, linetype = "dashed", colour = "red", linewidth = 0.4) +
  geom_violin(scale = "width", alpha = 0.85, linewidth = 0.3) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  facet_wrap(~ cell_type, nrow = 1) +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  coord_cartesian(ylim = c(0, 120)) +
  labs(x = NULL, y = "Within-condition CV (%)") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 10),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(face = "bold"))

# ============================================================
# SECTION 7: Assemble
# ============================================================
design <- "
AAA
BBC
DDE
"
fig <- p_id + p_dist + p_comp + p_cor + p_cv +
  plot_layout(design = design, heights = c(1, 1, 1.1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 17))

CairoPDF(figure_path("FigS02"), width = 14, height = 16)
print(fig)
invisible(dev.off())

CairoPNG(sub("\\.pdf$", ".png", figure_path("FigS02")), width = 14, height = 16, units = "in", dpi = 300)
print(fig)
invisible(dev.off())

cat("bulk_SuppFigure_QC done. (pdf + png)\n")
cat("  correlation range:", round(range(cor_mat[lower.tri(cor_mat)]), 3), "\n")
print(as.data.frame(med_cv))
