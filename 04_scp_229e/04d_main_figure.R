# 04d_main_figure.R
#
# Single-cell proteomics of chemically fixed cells
# MANUSCRIPT FIGURE 5 — single-cell proteomics of HCoV-229E infection
#
# APCA coloured by sample, viral load, cell class and pseudotime (A-E), the
# Lorenz/Gini summary of viral load inequality (F), the discriminative viral
# peptide heatmap (G) and the host peptides covarying with viral load (H).
#
# NOTE: panels A-F and H use the modelled object (1,070 cells); panel G uses
# the parallel PIF 0.9 peptide object (1,249 cells). See config.R SECTION 5b.
#
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(viridis)
  library(Cairo)
})

# ------------------------------- PARAMETERS -----------------------------------
SCE_CORR <- OUTPUTS$path[OUTPUTS$id == "sce_229E"]
SCE_PEP  <- OUTPUTS$path[OUTPUTS$id == "sce_pep_229E"]
RES_RDS  <- OUTPUTS$path[OUTPUTS$id == "bystander_229E"]
TRAJ_RDS <- OUTPUTS$path[OUTPUTS$id == "trajectory_229E"]

class_levels <- c("Mock", "Bystander", "Early", "Low", "High", "Very high")
class_cols   <- c(Mock = "#b0b0b0", Bystander = "#4d9221", Early = "#a1d76a",
                  Low = "#fdae61", High = "#f46d43", `Very high` = "#a50026")
celltype_cols <- c(Mock = "#3182bd", Infected = "#de2d26")

# 6 reviewed HCoV-229E accessions -> protein names
prot_names <- c(P15130 = "Nucleocapsid", P15423 = "Spike", P15422 = "Membrane",
                P19741 = "Envelope", P19739 = "NS4a", P0C6X1 = "pp1ab")

theme_main <- theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 15),
        axis.text = element_text(colour = "black"),
        legend.key.size = unit(0.9, "lines"))

# ==============================================================================
# LOAD
# ==============================================================================
cat("Loading canonical objects...\n")
sce  <- readRDS(SCE_CORR)                 # corrected protein SCE (1_)
pep  <- readRDS(SCE_PEP)                  # peptide SCE (built by 2_)
res  <- readRDS(RES_RDS)                  # Analysis C results
traj <- readRDS(TRAJ_RDS)                 # principal-curve pseudotime + MST test

stopifnot("CellClass_corr" %in% colnames(colData(sce)),
          "Viral_signal_corr" %in% colnames(colData(sce)),
          "APCA_CellType" %in% reducedDimNames(sce))

cd <- as.data.frame(colData(sce))
cd$CellClass_corr <- factor(as.character(cd$CellClass_corr), levels = class_levels)
cat("Cell classes (corrected):\n"); print(table(cd$CellClass_corr))

# ------------------------------------------------------------------------------
# APCA embedding (CellType-anchored component analysis from scplainer / 1_)
# PC1 tracks the infection axis; used for the two top overview panels.
# ------------------------------------------------------------------------------
apca   <- reducedDim(sce, "APCA_CellType")
pv     <- attr(apca, "proportionVariance")
# Use the embedding + fitted principal curve prepared by 2_ (already sign-oriented
# so that PC1 increases with viral load).
emb <- traj$emb                               # PC1, PC2, pseudotime, CellClass, CellType, Viral
emb$CellClass <- factor(as.character(emb$CellClass), levels = class_levels)
curve_df <- traj$curve                        # ordered projection points for the curve
ax1 <- if (!is.null(pv)) sprintf("APCA PC1 (%.1f%%)", 100 * pv[1]) else "APCA PC1"
ax2 <- if (!is.null(pv)) sprintf("APCA PC2 (%.1f%%)", 100 * pv[2]) else "APCA PC2"

# ==============================================================================
# PANEL A — APCA embedding coloured by cell class
# ==============================================================================
pA <- ggplot(emb, aes(PC1, PC2, colour = CellClass)) +
  geom_point(size = 1.9, alpha = 0.85) +
  scale_colour_manual(values = class_cols, name = "Cell class",
                      drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(title = "Viral load classification",
       x = ax1, y = ax2) +
  theme_main +
  theme(legend.key.size = unit(0.8, "lines"))

# ==============================================================================
# PANEL B — APCA embedding coloured by cell TYPE (Mock vs Infected)
# ==============================================================================
pB <- ggplot(emb, aes(PC1, PC2, colour = CellType)) +
  geom_point(size = 1.9, alpha = 0.8) +
  scale_colour_manual(values = celltype_cols, name = "Cell type") +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(title = "Mock vs infected cells",
       x = ax1, y = ax2) +
  theme_main

# ==============================================================================
# PANEL C — APCA embedding coloured by continuous viral signal
# ==============================================================================
pC <- ggplot(emb, aes(PC1, PC2, colour = Viral)) +
  geom_point(size = 1.9, alpha = 0.9) +
  scale_colour_viridis(option = "magma", direction = 1,
                       name = "Viral\nsignal\n(log2)") +
  labs(title = "Viral load (Raw values)",
       x = ax1, y = ax2) +
  theme_main

# ==============================================================================
# PANEL D — APCA embedding coloured by pseudotime, principal curve overlaid
# ==============================================================================
sp_pt <- traj$spearman_pt_viral
pD_traj <- ggplot(emb, aes(PC1, PC2)) +
  geom_point(aes(colour = pseudotime), size = 1.9, alpha = 0.9) +
  geom_path(data = curve_df, aes(PC1, PC2), linewidth = 1.2, colour = "black") +
  scale_colour_viridis(option = "viridis", direction = 1, name = "Pseudo-\ntime") +
  labs(title = "Pseudotime analysis",
       x = ax1, y = ax2) +
  theme_main

# ==============================================================================
# PANEL E — Cell-class composition (infected plate; % infected framing)
# ==============================================================================
inf_plate <- cd %>% filter(CellType == "Infected")
n_inf_plate <- nrow(inf_plate)

# Measured infection status among infected-plate cells:
#   Bystander = viral load indistinguishable from mock; all other classes = infected
compA <- inf_plate %>%
  mutate(CellClass_corr = factor(as.character(CellClass_corr), levels = class_levels)) %>%
  count(CellClass_corr, .drop = FALSE) %>%
  mutate(pct = 100 * n / sum(n))

pct_infected  <- 100 * sum(inf_plate$CellClass_corr != "Bystander") / n_inf_plate
pct_bystander <- 100 * mean(inf_plate$CellClass_corr == "Bystander")
pct_highvh    <- 100 * mean(inf_plate$CellClass_corr %in% c("High", "Very high"))

cat(sprintf("Infected plate: n=%d  infected=%.0f%%  bystander=%.0f%%  High/VeryHigh=%.0f%%\n",
            n_inf_plate, pct_infected, pct_bystander, pct_highvh))

pE <- ggplot(compA %>% filter(CellClass_corr != "Mock"),
             aes(x = CellClass_corr, y = pct, fill = CellClass_corr)) +
  geom_col(colour = "black", linewidth = 0.3, width = 0.8) +
  geom_text(aes(label = sprintf("%.0f%%\n(n=%d)", pct, n)),
            vjust = -0.25, size = 4.2, lineheight = 0.9) +
  scale_fill_manual(values = class_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = sprintf("Infected-plate composition (n=%d)", n_inf_plate),
       x = NULL, y = "% of infected-plate cells") +
  theme_main +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# ==============================================================================
# PANEL F — Viral-load concentration (Lorenz) curve
# ==============================================================================
# Linearise corrected signal on infected-plate cells; show cumulative share.
vs_lin <- 2^(inf_plate$Viral_signal_corr)
vs_lin <- vs_lin - min(vs_lin)                     # anchor floor at 0
ord    <- order(vs_lin)
cum    <- cumsum(vs_lin[ord]) / sum(vs_lin)
frac   <- seq_along(cum) / length(cum)
lorenz <- data.frame(frac_cells = c(0, frac),
                     cum_signal = c(0, cum))

# Gini coefficient
gini <- 1 - 2 * sum((lorenz$cum_signal[-1] + lorenz$cum_signal[-nrow(lorenz)]) / 2 *
                    diff(lorenz$frac_cells))
# Share carried by top 10% / top 25%
share_top10 <- 1 - approx(lorenz$frac_cells, lorenz$cum_signal, 0.90)$y
share_top25 <- 1 - approx(lorenz$frac_cells, lorenz$cum_signal, 0.75)$y
cat(sprintf("Viral-load Gini=%.2f  top10%%=%.0f%% of signal  top25%%=%.0f%%\n",
            gini, 100*share_top10, 100*share_top25))

pF <- ggplot(lorenz, aes(frac_cells, cum_signal)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
  geom_line(linewidth = 1.3, colour = "#a50026") +
  annotate("segment", x = 0.90, xend = 0.90, y = 0, yend = 1 - share_top10,
           linetype = 3, colour = "grey40") +
  annotate("text", x = 0.03, y = 0.93, hjust = 0, size = 4.4,
           label = sprintf("Gini = %.2f", gini)) +
  annotate("text", x = 0.03, y = 0.83, hjust = 0, size = 4.0, colour = "#a50026",
           label = sprintf("top 10%% carry %.0f%% of viral signal", 100*share_top10)) +
  scale_x_continuous(labels = percent, expand = c(0, 0)) +
  scale_y_continuous(labels = percent, expand = c(0, 0)) +
  coord_equal() +
  labs(title = "Viral load per-cell distribution",
       x = "Cumulative fraction of infected-plate cells\n(ranked low \u2192 high load)",
       y = "Cumulative fraction of viral signal") +
  theme_main

# ==============================================================================
# PANEL G — Viral-peptide intensity heatmap (cells ordered by viral signal)
# ==============================================================================
rd_p  <- as.data.frame(rowData(pep))
isv   <- !is.na(rd_p$gene) & rd_p$gene == "229E"
vmat  <- assay(pep)[isv, , drop = FALSE]
vprot <- sub(";.*", "", rd_p$Leading.razor.protein[isv])

# keep discriminative peptides; order rows by protein then mean intensity
disc  <- res$disc_peps
keep  <- rownames(vmat) %in% disc
vmat  <- vmat[keep, , drop = FALSE]
vprot <- vprot[keep]
vname <- ifelse(vprot %in% names(prot_names), prot_names[vprot], vprot)

# cells: order by corrected viral signal (align pep cols to corrected sce)
# Restrict to cells PRESENT in the corrected SCE first. Peptide-SCE cells with
# no corrected viral signal (e.g. dropped in QC / drift filtering) otherwise get
# NA from vs_corr_all and order() sorts NA LAST, parking them as a ragged,
# low-detection block against the right edge of the heatmap. Inner-joining on the
# shared cell set removes that artefact; the genuine left->right detection
# gradient among matched cells (real viral biology) is preserved.
vs_corr_all <- setNames(sce$Viral_signal_corr, colnames(sce))
shared_cells <- intersect(colnames(vmat), names(vs_corr_all)[!is.na(vs_corr_all)])
n_dropped_hm <- ncol(vmat) - length(shared_cells)
if (n_dropped_hm > 0)
  message(sprintf("  [heatmap] dropped %d peptide-SCE cell(s) absent from corrected SCE (would NA-sort to right edge)", n_dropped_hm))
vmat  <- vmat[, shared_cells, drop = FALSE]
cell_ord    <- colnames(vmat)[order(vs_corr_all[colnames(vmat)])]
n_cells_hm  <- length(cell_ord)   # cells shown on the heatmap x-axis (live count)
row_ord     <- order(vname, rowMeans(vmat, na.rm = TRUE))

hm <- as.data.frame(vmat) %>%
  mutate(peptide = rownames(vmat), protein = vname) %>%
  pivot_longer(-c(peptide, protein), names_to = "cell", values_to = "intensity") %>%
  mutate(cell    = factor(cell, levels = cell_ord),
         peptide = factor(peptide, levels = rownames(vmat)[row_ord]),
         protein = factor(vname[row_ord][match(peptide, rownames(vmat)[row_ord])],
                          levels = unique(vname[row_ord])))

pG <- ggplot(hm, aes(cell, peptide, fill = intensity)) +
  geom_tile() +
  scale_fill_viridis(option = "magma", na.value = "grey92", name = "log2\nintensity") +
  facet_grid(protein ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(title = "Viral-peptide intensities",
       x = sprintf("Infected-plate & mock cells (n = %d) \u2192 increasing viral signal", n_cells_hm), y = NULL) +
  theme_classic(base_size = 16) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text.y.left = element_text(angle = 0, size = 10, face = "bold"),
        strip.background = element_blank(),
        plot.title = element_text(face = "bold", size = 15),
        panel.spacing = unit(1, "pt"))

# ==============================================================================
# PANEL H — Analysis C: HOST proteins associated with viral load
# ==============================================================================
# Report ALL significant host peptides (padj<0.05), split by direction of
# association. Two carry large effects (CFAP36, WDR36, |coef|>0.5); the rest
# are small but significant, and six are NEGATIVE — host proteins that fall as
# viral load rises. Gene symbols resolved from UniProt accessions.
da <- res$da_C
da$prot <- sub(";.*", "", rd_p$Leading.razor.protein[match(da$feature, rownames(rd_p))])
da$gene_raw <- rd_p$Gene.names[match(da$feature, rownames(rd_p))]

# Map the accessions present among significant host peptides to gene symbols.
# Display symbols for panel H. The search output already carries Gene.names,
# so this table is only a fallback for blank annotations — every entry below
# agrees with the annotation, and the check further down enforces that.
#
# Q86SR1 previously read "NOLC1" here, which overrode a CORRECT annotation
# with a wrong symbol: Q86SR1 is GALNT10 (NOLC1 is Q14978; both confirmed at
# UniProt). Five further entries (P55265 ADAR, Q9BPU6 DPYSL5, Q9NZI8 IGF2BP1,
# P35613 BSG, Q99613 EIF3C) were hits of a superseded generation of this
# analysis and no longer appear; they have been removed.
acc2sym <- c(Q96G28 = "CFAP36", Q8NI36 = "WDR36", Q86SR1 = "GALNT10",
             P04075 = "ALDOA",  P62805 = "H4C1",  P16403 = "H1-2")

# Accessions where the table DELIBERATELY overrides the search annotation,
# because the annotation itself is wrong. Each needs a reason, so that a
# correction is never confused with the kind of accident that produced the
# NOLC1 mislabel.
acc_override_ok <- c(
  P16403 = paste("MaxQuant reports H1-5 for this razor group; the H1 variants are",
                 "near-identical and group together. P16403 is H1-2 and P16401 is",
                 "H1-5 (UniProt), so the annotation is the wrong group member.")
)

# Any OTHER disagreement is an error: relabelling a protein silently is how the
# NOLC1 mislabel survived.
.ann <- sub(";.*", "", da$gene_raw[match(names(acc2sym), da$prot)])
.bad <- !is.na(.ann) & .ann != "" & .ann != unname(acc2sym) &
        !(names(acc2sym) %in% names(acc_override_ok))
if (any(.bad))
  stop("acc2sym disagrees with the search annotation for: ",
       paste(sprintf("%s (table says %s, data says %s)",
                     names(acc2sym)[.bad], acc2sym[.bad], .ann[.bad]),
             collapse = "; "),
       "\nIf the table is right and the annotation wrong, add the accession to ",
       "acc_override_ok with a reason.", call. = FALSE)

da$sym <- ifelse(da$prot %in% names(acc2sym), acc2sym[da$prot],
                 ifelse(!is.na(da$gene_raw) & da$gene_raw != "",
                        sub(";.*", "", da$gene_raw), da$prot))

sig  <- !is.na(da$padj) & da$padj < 0.05 & !da$viral
lolli <- da[sig, ] %>%
  mutate(Direction = ifelse(Estimate > 0, "Increasing with viral load", "Decreasing with viral load"),
         big = abs(Estimate) > 0.5,
         label = sym) %>%
  arrange(Estimate) %>%
  mutate(label = factor(label, levels = unique(label)))
n_up   <- sum(lolli$Estimate > 0); n_dn <- sum(lolli$Estimate < 0)
cat(sprintf("Panel H: %d sig host peptides (%d up / %d down); large-effect: %s\n",
            nrow(lolli), n_up, n_dn,
            paste(lolli$sym[lolli$big], collapse = ", ")))

dir_cols <- c("Increasing with viral load" = "#b2182b", "Decreasing with viral load" = "#2166ac")
pH <- ggplot(lolli, aes(Estimate, label, colour = Direction)) +
  geom_segment(aes(x = 0, xend = Estimate, yend = label), linewidth = 0.9) +
  geom_point(aes(size = big)) +
  geom_vline(xintercept = 0, colour = "grey70") +
  # No significance asterisk here. Every peptide plotted is already significant
  # (padj < 0.05, the filter above), so a * reads as a significance marker when
  # it in fact flagged |estimate| > 0.5 — which point size already encodes.
  scale_colour_manual(values = dir_cols, name = NULL) +
  scale_size_manual(values = c(`FALSE` = 3, `TRUE` = 5), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.10, 0.14))) +
  labs(title = "Host proteins varying with viral load",
       x = "Association with viral load (coef, log2 per unit signal)", y = NULL) +
  theme_main +
  theme(legend.position = c(0.99, 0.03), legend.justification = c(1, 0),
        legend.background = element_rect(fill = alpha("white", 0.7), colour = NA))

# ==============================================================================
# COMPOSE
# ==============================================================================
cat("Composing figure...\n")
# Display order (A-H) per user layout:
#   A = Mock vs infected (pB)      B = viral signal (pC)
#   C = composition (pE)           D = cell class (pA)
#   E = pseudotime + curve (pD)    F = Lorenz (pF)
#   G = viral-peptide heatmap (full width)
#   H = host lollipop (full width)
# patchwork assigns tags by the order plots are added, so list them A..H here.
design <- "
AABB
CCDD
EEFF
GGGG
HHHH
"
fig <- pB + pC + pE + pA + pD_traj + pF + pG + pH +
  plot_layout(design = design, heights = c(1, 1, 1, 0.85, 0.8)) +
  plot_annotation(tag_levels = "A")
tag_theme <- theme(plot.tag = element_text(size = 18, face = "bold"))
fig <- fig & tag_theme

save_figure("Fig05", fig, width = 15, height = 24)
# save_figure() above reports the registry path it wrote.
