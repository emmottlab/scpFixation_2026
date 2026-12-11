# 02b_main_figure_identity.R
#
# Single-cell proteomics of chemically fixed cells
# MANUSCRIPT FIGURE 2 — fixed-cell SCP preserves cell type identity
#
# Per-condition APCA embeddings with silhouette scores (A-D) and a marker
# heatmap of the top up- and down-regulated proteins in unfixed cells (E).
#

ROOT_DIR    <- DIR_OBJECTS   # per-condition sce objects written by 02a
CONDITIONS  <- c("Unfixed", "Formaldehyde", "Methanol", "FA_Methanol")
N_UP        <- 20     # top A549-high markers from Unfixed
N_DN        <- 20     # top HEK-high markers from Unfixed
PADJ_CUT    <- 0.05
MIN_DET     <- 0.60   # marker must be detected in >= this fraction of cells IN
                      # EVERY condition before entering the effect-size ranking.
                      # Removes sparse / condition-specific rows (the white gaps):
                      # raises heatmap fill from ~63% to ~96% with 40 markers still
                      # available. Set to 0 to recover the pure effect-size selection.
N_APCA_PC   <- 5      # components used for silhouette score
HEAT_LIM    <- 3      # z-score colour saturation (+/-)

ct_colors        <- c(A549 = "#440154", Hek = "#fde725")
condition_colors <- c(Unfixed      = "#440154",
                      Formaldehyde = "#31688e",
                      Methanol     = "#35b779",
                      FA_Methanol  = "#fde725")
fix_ann_colors   <- c(Unfixed      = "#c7e9c0",
                      Formaldehyde = "#74c476",
                      Methanol     = "#238b45",
                      FA_Methanol  = "#00441b")

# ============================================================
# LIBRARIES
# ============================================================
suppressPackageStartupMessages({
  library(scp)
  library(SingleCellExperiment)
  library(scater)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(viridis)
  library(RColorBrewer)
  library(matrixStats)
  library(cluster)
  library(pheatmap)
  library(grid)
  library(Cairo)
})

# ============================================================
# SECTION 1: LOAD MODELS
# ============================================================
sce_list <- lapply(CONDITIONS, function(cond)
  readRDS(file.path(ROOT_DIR, sprintf("sce_HEKA549_%s.rds", cond))))
names(sce_list) <- CONDITIONS
cat("Loaded", length(sce_list), "per-condition models\n")

# ============================================================
# SECTION 2: TOP ROW — per-condition APCA + silhouette score
# ============================================================
sil_score <- function(sce, k = N_APCA_PC) {
  apca <- reducedDim(sce, "APCA_CellType")
  ct   <- sce$CellType
  keep <- ct %in% c("A549", "Hek") & complete.cases(apca[, seq_len(k)])
  lab  <- as.integer(factor(ct[keep]))
  d    <- dist(apca[keep, seq_len(k)])
  mean(silhouette(lab, d)[, 3])
}

apca_panel <- function(sce, cond, tag_sil) {
  pv   <- attr(reducedDim(sce, "APCA_CellType"), "proportionVariance")
  xlab <- sprintf("APCA1 (%.1f%%)", pv[1] * 100)
  ylab <- sprintf("APCA2 (%.1f%%)", pv[2] * 100)
  plotReducedDim(sce, "APCA_CellType", colour_by = "CellType") +
    scale_colour_manual(values = ct_colors, name = "Cell type") +
    labs(title = cond, x = xlab, y = ylab) +
    annotate("label", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4,
             label = sprintf("silhouette = %.3f", tag_sil),
             size = 4.2, fill = "white", alpha = 0.7) +
    theme_classic(base_size = 16) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold"))
}

sil_vals   <- vapply(sce_list, sil_score, numeric(1))
apca_panels <- Map(function(sce, cond) apca_panel(sce, cond, sil_vals[[cond]]),
                   sce_list, names(sce_list))

# ============================================================
# SECTION 3: DA in Unfixed — ranked cell-type markers
# ============================================================
da_unfixed <- scpDifferentialAnalysis(
  sce_list[["Unfixed"]],
  contrasts = list(CellType = c("CellType", "A549", "Hek")))
da_unfixed <- scpAnnotateResults(da_unfixed, rowData(sce_list[["Unfixed"]]),
                                 by = "feature", by2 = "Sequence")
da_u <- as.data.frame(da_unfixed[[1]])

# Collapse peptide → protein: one representative (smallest padj) per protein
prot_da <- da_u %>%
  dplyr::filter(!is.na(padj), !is.na(Leading.razor.protein),
                Leading.razor.protein != "") %>%
  arrange(padj) %>%
  distinct(Leading.razor.protein, .keep_all = TRUE)

sig_da    <- prot_da %>% dplyr::filter(padj < PADJ_CUT)

# ---- Detection-conditioning (MIN_DET) --------------------------------------
# Aggregate each candidate protein to a per-cell value (median of its peptides)
# and require detection in >= MIN_DET of cells within EVERY condition. This is
# applied BEFORE the effect-size ranking so the heatmap shows strong markers
# that are also well-quantified across all conditions, rather than sparse rows
# that render as white gaps. prot_block() is defined here (also reused in
# Section 4 for the plotted matrix).
prot_block <- function(sce, prots) {
  rd  <- as.data.frame(rowData(sce))
  mat <- assay(sce)
  out <- matrix(NA_real_, nrow = length(prots), ncol = ncol(mat),
                dimnames = list(prots, colnames(mat)))
  for (i in seq_along(prots)) {
    peps <- rd$Sequence[!is.na(rd$Leading.razor.protein) &
                          rd$Leading.razor.protein == prots[i]]
    peps <- intersect(peps, rownames(mat))
    if (length(peps) > 0)
      out[i, ] <- colMedians(mat[peps, , drop = FALSE], na.rm = TRUE)
  }
  out
}

if (MIN_DET > 0) {
  cand <- sig_da$Leading.razor.protein
  # per-condition detection fraction (A549 + Hek cells pooled within condition)
  det_cond <- vapply(CONDITIONS, function(cond) {
    sce  <- sce_list[[cond]]
    keep <- sce$CellType %in% c("A549", "Hek")
    blk  <- prot_block(sce[, keep], cand)
    rowMeans(!is.na(blk))
  }, numeric(length(cand)))
  det_mincond <- apply(det_cond, 1, min)
  sig_da <- sig_da[det_mincond >= MIN_DET, , drop = FALSE]
  cat(sprintf("Detection filter (>= %.0f%%/condition): %d of %d sig proteins retained\n",
              100 * MIN_DET, nrow(sig_da), length(cand)))
}

up_prots  <- sig_da %>% dplyr::filter(Estimate > 0) %>%
  arrange(desc(Estimate)) %>% slice_head(n = N_UP)
dn_prots  <- sig_da %>% dplyr::filter(Estimate < 0) %>%
  arrange(Estimate)         %>% slice_head(n = N_DN)
marker_df <- bind_rows(mutate(up_prots, Direction = "A549-high"),
                       mutate(dn_prots, Direction = "HEK-high"))
marker_prots <- marker_df$Leading.razor.protein
cat("Selected", nrow(up_prots), "A549-high +", nrow(dn_prots),
    "HEK-high markers from Unfixed\n")

# Row labels: first gene name, fall back to accession
gene_of <- function(p) {
  g <- marker_df$Gene.names[match(p, marker_df$Leading.razor.protein)]
  g[is.na(g) | g == ""] <- p[is.na(g) | g == ""]
  vapply(strsplit(g, ";"), `[`, character(1), 1)
}
row_labels <- gene_of(marker_prots)

# ============================================================
# SECTION 4: Cross-condition protein matrix
# ============================================================
# Aggregate peptides → protein per cell (colMedians) for each condition,
# then cbind across conditions. prot_block() defined in Section 3.
blocks   <- lapply(sce_list, prot_block, prots = marker_prots)
full_mat <- do.call(cbind, blocks)

# Column annotation: ordered by condition then cell type.
# unname() the list before rbind to prevent list-name prefixing of rownames.
col_ann <- do.call(rbind, unname(Map(function(sce, cond) {
  data.frame(Fixation = factor(cond, levels = CONDITIONS),
             CellType = sce$CellType,
             row.names = colnames(sce))
}, sce_list, names(sce_list))))
col_ann <- col_ann[col_ann$CellType %in% c("A549", "Hek"), , drop = FALSE]
col_ann$CellType <- factor(col_ann$CellType, levels = c("A549", "Hek"))
col_ord  <- order(col_ann$Fixation, col_ann$CellType)
col_ann  <- col_ann[col_ord, , drop = FALSE]
full_mat <- full_mat[, rownames(col_ann), drop = FALSE]

# Drop rows entirely missing across all cells
ok_rows    <- rowSums(!is.na(full_mat)) > 0
full_mat   <- full_mat[ok_rows, , drop = FALSE]
row_labels <- row_labels[ok_rows]
row_gap    <- sum(marker_df$Direction[ok_rows] == "A549-high")

# Row z-score, clamped to ±HEAT_LIM
zmat <- t(scale(t(full_mat)))
zmat[is.na(zmat)] <- 0
zmat[zmat >  HEAT_LIM] <-  HEAT_LIM
zmat[zmat < -HEAT_LIM] <- -HEAT_LIM

ann_colors <- list(CellType = ct_colors, Fixation = fix_ann_colors)
breaksList <- seq(-HEAT_LIM, HEAT_LIM, by = 0.1)
heat_pal   <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(length(breaksList) - 1)

# pheatmap:: explicit to avoid masking by ComplexHeatmap
ph <- pheatmap::pheatmap(
  zmat,
  scale             = "none",
  cluster_rows      = FALSE,
  cluster_cols      = FALSE,
  gaps_row          = row_gap,
  annotation_col    = col_ann,
  annotation_colors = ann_colors,
  labels_row        = row_labels,
  show_colnames     = FALSE,
  color             = heat_pal,
  breaks            = breaksList,
  fontsize_row      = 9,
  main              = "Unfixed cell-type markers across fixation conditions",
  silent            = TRUE)

# ============================================================
# SECTION 5: ASSEMBLE + SAVE
# ============================================================
top_row <- wrap_plots(apca_panels, nrow = 1) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

fig <- (top_row / wrap_elements(full = ph$gtable)) +
  plot_layout(heights = c(1, 1.7)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 18))

save_figure("Fig02",
       fig, width = 15, height = 13)
CairoPNG(sub("\\.pdf$", ".png", figure_path("Fig02")),
         width = 15, height = 13, units = "in", dpi = 160)
print(fig)
dev.off()

