# 04e_supp_bulk_229e.R
#
# Single-cell proteomics of chemically fixed cells
# SUPPLEMENTARY FIGURE S18 — bulk HCoV-229E infection of Huh-7 cells
#
# Differential abundance of the bulk 229E infection experiment, against which
# the single-cell effect sizes are compared.
#
# The classification and trajectory panels this script also draws are NOT in
# the manuscript; they are retained as diagnostics rather than deleted,
# because they document how the cell classes and pseudotime were derived.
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
BULK_DIR  <- DIR_BULK229E

theme_supp <- theme_classic(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 14),
        axis.text = element_text(colour = "black"))

viral_cols <- c(Nucleocapsid = "#e6194b", Spike = "#3cb44b", Membrane = "#4363d8",
                Envelope = "#911eb4", nsp1 = "#f58231", nsp2 = "#42a5f5",
                `ORF 1a` = "#f58231", `ORF 1b` = "#a65628")

# ==============================================================================
# S1 — BULK-DIA PROTEOME RESPONSE
# ==============================================================================
cat("Building S1 (bulk proteome)...\n")
bulk <- read.csv(file.path(BULK_DIR, "Bulk_229E_hits.csv"))
isg  <- read.csv(file.path(BULK_DIR, "Bulk_229E_ISG_hits.csv"))

bulk <- bulk %>%
  mutate(neglog10p = -log10(adj.P.Val),
         Significance = factor(Significance,
           levels = c("Upregulated", "Downregulated", "Not Significant")))

n_up   <- sum(bulk$Significance == "Upregulated")
n_down <- sum(bulk$Significance == "Downregulated")
n_isg  <- nrow(isg)

# ---- S1A: volcano ------------------------------------------------------------
vir <- bulk %>% filter(is_viral)
s1a <- ggplot(bulk, aes(logFC, neglog10p)) +
  geom_point(aes(colour = Significance), size = 0.7, alpha = 0.5) +
  geom_point(data = vir, colour = "black", size = 2.4) +
  geom_text_repel(data = vir, aes(label = label_name), size = 3.6,
                  fontface = "italic", box.padding = 0.5, min.segment.length = 0,
                  max.overlaps = Inf) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey50") +
  scale_colour_manual(values = c(Upregulated = "#d73027",
                                 Downregulated = "#4575b4",
                                 `Not Significant` = "grey75"), name = NULL) +
  labs(title = "Bulk-DIA proteome response to 229E infection",
       x = "log2 FC (Infected / Mock)", y = "-log10 adj. P") +
  theme_supp + theme(plot.subtitle = element_text(size = 11),
                     legend.position = c(0.18, 0.85))

# ---- S1B: viral protein fold changes -----------------------------------------
vir_b <- vir %>%
  mutate(prot = label_name) %>%
  arrange(logFC) %>% mutate(prot = factor(prot, levels = prot))
s1b <- ggplot(vir_b, aes(logFC, prot)) +
  geom_col(fill = "#a50026", width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", logFC)), hjust = -0.2, size = 4) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Viral protein abundance (bulk)",
       x = "log2 FC (Infected / Mock)", y = NULL) +
  theme_supp

# ---- S1C: host hit category (ISG vs other, up vs down) -----------------------
cat_df <- bulk %>%
  filter(Significance %in% c("Upregulated", "Downregulated"), !is_viral) %>%
  mutate(Class = ifelse(Category == "ISG", "ISG", "Other host")) %>%
  count(Significance, Class)
s1c <- ggplot(cat_df, aes(Significance, n, fill = Class)) +
  geom_col(position = "stack", width = 0.7, colour = "black", linewidth = 0.3) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 4) +
  scale_fill_manual(values = c(ISG = "#fdae61", `Other host` = "#4575b4"), name = NULL) +
  labs(title = "Host hits by category",
       x = NULL, y = "host proteins") +
  theme_supp + theme(plot.subtitle = element_text(size = 11))

# ---- S1D: top upregulated host proteins --------------------------------------
top_host <- bulk %>%
  filter(Significance == "Upregulated", !is_viral, !is.na(Gene)) %>%
  arrange(desc(logFC)) %>% head(15) %>%
  mutate(Gene = factor(Gene, levels = rev(Gene)),
         Class = ifelse(Category == "ISG", "ISG", "Other host"))
s1d <- ggplot(top_host, aes(logFC, Gene, colour = Class)) +
  geom_segment(aes(x = 0, xend = logFC, yend = Gene), linewidth = 0.9) +
  geom_point(size = 3.5) +
  scale_colour_manual(values = c(ISG = "#e08214", `Other host` = "#2166ac"), name = NULL) +
  labs(title = "Top upregulated host proteins",
       x = "log2 FC (Infected / Mock)", y = NULL) +
  theme_supp + theme(legend.position = c(0.8, 0.2))

S1 <- (s1a | s1b) / (s1c | s1d) +
  plot_annotation(tag_levels = "A",
    theme = theme(plot.title = element_text(face = "bold", size = 17)))
save_figure("FigS18", S1, width = 15, height = 12)
# PNG companion of Fig. S18 (save_figure already wrote the PDF+PNG pair at
# 300 dpi; this lower-dpi copy is redundant and has been dropped).

# ==============================================================================
# S2 — HOW THE SIX INFECTION CLASSES ARE DEFINED
# ==============================================================================
# Documents the classification cascade used to assign every cell to one of six
# classes on the batch-corrected data (built in 1_scplainer_229E.R):
#   1. Viral_signal (corrected) = median of viral peptide rows per cell.
#   2. Intensity thresholds on infected cells above the mock background:
#        Low  = mock Q95 .. inf Q80 ; High = inf Q80 .. inf Q95 ; Very high >= inf Q95.
#   3. Cells below the Low threshold are split by CO-DETECTION: count of
#      discriminative viral peptides (SNR>=1) that clear their own per-peptide
#      mock Q95. >=1 => Early (genuine low-level infection); 0 => Bystander.
# Panels: (A) decision-tree schematic with live counts; (B) viral-signal
# histogram with the three thresholds; (C) co-detection count separating
# Bystander vs Early; (D) final viral signal by class (validates ordering).
# Input: Bulk/Classification_audit.rds (written by 2_analysis_229E.R).
cat("Building S2 (classification scheme)...\n")
aud <- read_output("classaudit_229E")
class_levels_s4 <- aud$class_levels
class_cols_s4 <- c(Mock = "#b0b0b0", Bystander = "#4d9221", Early = "#a1d76a",
                   Low = "#fdae61", High = "#f46d43", `Very high` = "#a50026")
cdf <- data.frame(vs = aud$vs, ct = aud$ct,
                  cls = factor(as.character(aud$cls), levels = class_levels_s4))

# ---- S4A: decision-tree schematic with live counts ---------------------------
# Hand-placed nodes/edges describing the cascade; labels carry the real N.
nd <- function(x, y, lab, fill, w = 1.9, h = 0.62)
  data.frame(x = x, y = y, lab = lab, fill = fill, w = w, h = h)
nodes <- rbind(
  nd(5.0, 7.3, sprintf("All QC cells\n(n = %d)", aud$n_mock + aud$n_inf), "white", 2.3),
  nd(2.4, 6.0, sprintf("Mock plate\nMock (n = %d)", aud$n_mock), class_cols_s4["Mock"], 2.1),
  nd(6.6, 6.0, sprintf("Infected plate\n(n = %d)", aud$n_inf), "white", 2.1),
  nd(8.7, 4.6, sprintf("\u2265 inf Q95\nVery high (n = %d)", aud$n_vhigh), class_cols_s4["Very high"]),
  nd(8.7, 3.7, sprintf("\u2265 inf Q80\nHigh (n = %d)", aud$n_high), class_cols_s4["High"]),
  nd(8.7, 2.8, sprintf("\u2265 mock Q95\nLow (n = %d)", aud$n_low), class_cols_s4["Low"]),
  nd(5.2, 1.4, sprintf("Below Low threshold\n(n = %d): split by\nco-detection", aud$n_none), "white", 2.6, 0.95),
  nd(3.0, 0.2, sprintf("\u2265 1 disc. peptide\nEarly (n = %d)", aud$n_early), class_cols_s4["Early"]),
  nd(7.4, 0.2, sprintf("0 disc. peptides\nBystander (n = %d)", aud$n_bys), class_cols_s4["Bystander"])
)
nodes$txtcol <- ifelse(nodes$fill %in% c(class_cols_s4["Very high"], class_cols_s4["High"]),
                       "white", "black")
edges <- data.frame(
  x    = c(5.0, 5.0, 6.6, 6.6, 6.6, 6.6, 5.2, 5.2),
  y    = c(7.0, 7.0, 5.7, 5.7, 5.7, 5.7, 1.0, 1.0),
  xend = c(2.4, 6.6, 8.7, 8.7, 8.7, 5.2, 3.0, 7.4),
  yend = c(6.3, 6.3, 4.6, 3.7, 2.8, 1.9, 0.5, 0.5))
s4A <- ggplot() +
  geom_segment(data = edges, aes(x, y, xend = xend, yend = yend),
               linewidth = 0.5, colour = "grey45",
               arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +
  geom_tile(data = nodes, aes(x, y, width = w, height = h, fill = I(fill)),
            colour = "black", linewidth = 0.4) +
  geom_text(data = nodes, aes(x, y, label = lab, colour = I(txtcol)),
            size = 3.2, lineheight = 0.9) +
  coord_cartesian(xlim = c(0.8, 10), ylim = c(-0.4, 7.8), clip = "off") +
  labs(title = "Classification cascade (batch-corrected data)") +
  theme_void(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5))

# ---- S4B: viral-signal histogram with thresholds -----------------------------
thr_df <- data.frame(
  x = c(aud$mock_Q95, aud$q80, aud$q95),
  lab = c("mock Q95", "inf Q80", "inf Q95"))
s4B <- ggplot(cdf, aes(vs, fill = cls)) +
  geom_histogram(bins = 55, colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = class_cols_s4, name = "Cell class") +
  geom_vline(data = thr_df, aes(xintercept = x), linetype = "dashed",
             linewidth = 0.5, colour = "black") +
  geom_text(data = thr_df, aes(x = x, y = Inf, label = lab), inherit.aes = FALSE,
            angle = 90, vjust = -0.4, hjust = 1.05, size = 3.1) +
  labs(title = "Viral signal and intensity thresholds",
       x = "Corrected viral signal (log2)", y = "Cells") +
  theme_supp + theme(plot.subtitle = element_text(size = 10),
                     legend.key.size = unit(0.8, "lines"))

# ---- S4C: co-detection rule that splits Bystander from Early ------------------
# Cells below the Low intensity threshold are separated by co-detection: a cell
# is Early if >=1 discriminative viral peptide (SNR>=1 vs mock) exceeds that
# peptide's own mock Q95 background, else Bystander. The per-cell counts are
# computed on the corrected assay inside 1_scplainer_229E.R and are not re-derived
# here; this panel documents the rule and its canonical outcome.
split_df <- data.frame(
  cls = factor(c("Early", "Bystander"), levels = c("Early", "Bystander")),
  n   = c(aud$n_early, aud$n_bys),
  rule = c("\u2265 1 discriminative peptide\nabove its mock Q95",
           "0 discriminative peptides\nabove mock Q95"))
s4C <- ggplot(split_df, aes(cls, n, fill = cls)) +
  geom_col(width = 0.65, colour = "black", linewidth = 0.3) +
  geom_text(aes(label = n), vjust = -0.4, size = 4.2, fontface = "bold") +
  geom_text(aes(y = 0, label = rule), vjust = -0.3, size = 3.1,
            lineheight = 0.9, colour = "grey20") +
  scale_fill_manual(values = class_cols_s4[c("Early", "Bystander")], guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Co-detection splits Bystander from Early",
       x = NULL, y = "Cells") +
  theme_supp + theme(plot.subtitle = element_text(size = 10))

# ---- S4D: final viral signal by class (ordering validation) ------------------
s4D <- ggplot(cdf, aes(cls, vs, fill = cls)) +
  geom_violin(scale = "width", alpha = 0.85, colour = "black", linewidth = 0.3) +
  geom_boxplot(width = 0.15, outlier.size = 0.4, fill = "white", linewidth = 0.3) +
  scale_fill_manual(values = class_cols_s4, guide = "none") +
  labs(title = "Viral signal rises monotonically across classes",
       x = NULL, y = "Corrected viral signal (log2)") +
  theme_supp + theme(plot.subtitle = element_text(size = 10),
                     axis.text.x = element_text(angle = 30, hjust = 1))

S4 <- (s4A | s4B) / (s4C | s4D) +
  plot_annotation(tag_levels = "A",
    caption = paste0("Classification runs on the batch-corrected assay (1_scplainer_229E.R). Infected-plate cells are binned by corrected\n",
                     "viral signal against the mock background (Low / High / Very high); cells below the Low threshold are separated into Early\n",
                     "vs Bystander by co-detection of discriminative viral peptides (SNR \u2265 1 vs mock), each scored against per-peptide mock Q95."),
    theme = theme(plot.title = element_text(face = "bold", size = 17),
                  plot.caption = element_text(hjust = 0, size = 9.5, face = "italic")))
save_diagnostic("SuppFig_Classification.pdf", S4, width = 15, height = 12)
# PNG companion dropped; save_diagnostic() writes the PDF.

# ==============================================================================
# S3 — INFECTION TRAJECTORY IS A SINGLE, NON-BRANCHING LINEAGE
# ==============================================================================
# Evidence that the APCA infection axis is one continuous trajectory, not a
# branching tree. The APCA cloud is a near-isotropic 2-D continuum (PC1/PC2 ~
# 2.7%/1.8%, silhouette ~ 0.1), so k-means clusters on it are weak bins rather
# than real groups -- panels A-C are therefore CAVEATS on the cluster view, and
# the single-lineage claim rests on D-F, which use the continuous pseudotime and
# do not depend on any clustering:
#   (A) cluster reproducibility (ARI) declines with k while silhouette stays ~0.1
#       -> no discrete cluster structure to begin with;
#   (B) the centroid MST is a path only at k = 3-4 (too few nodes to branch) and
#       grows hubs (max degree -> 6) as k rises -> the path->hub transition is the
#       signature of binning a 2-D continuum, NOT a stable biological branch;
#   (C) the k = 7 cluster MST is a degree-4 hub, shown only to display that mean
#       viral signal increases smoothly along it;
#   (D) pseudotime rises monotonically across the ordered viral classes;
#   (E) pseudotime tracks viral signal as one sigmoid (Spearman rho ~ 0.69), with
#       no second branch peeling off;
#   (F) orthogonal residual distance from the fitted principal curve stays small
#       and flat -> no hidden second arm.
# Input: Bulk/Trajectory_results.rds (built by 2_analysis_229E.R).
cat("Building S3 (single-trajectory demonstration)...\n")
traj <- read_output("trajectory_229E")
class_levels <- c("Mock", "Bystander", "Early", "High", "Low", "Very high")  # placeholder; reset below
class_levels <- c("Mock", "Bystander", "Early", "Low", "High", "Very high")
class_cols   <- c(Mock = "#b0b0b0", Bystander = "#4d9221", Early = "#a1d76a",
                  Low = "#fdae61", High = "#f46d43", `Very high` = "#a50026")

emb   <- traj$emb
emb$CellClass <- factor(as.character(emb$CellClass), levels = class_levels)
mst   <- traj$mst
pv    <- traj$propVar
sp_pt <- traj$spearman_pt_viral

# ---- S5A: cluster MST at the chosen k (viral signal overlaid) ------------------
# Nodes are k-means clusters on the APCA embedding (PC1-10) with NO class input;
# viral signal (magma fill) is overlaid afterwards. At k = 7 the MST is a degree-4
# hub, not a path (see B) -- imposing discrete clusters on a continuum yields a
# hub-and-spoke, so this panel is descriptive, not evidence of topology. What it
# does show honestly is that mean viral signal increases smoothly along the tree.
kmc     <- traj$mst_kmeans
cent_km <- kmc$centroids2d            # PC1, PC2, cluster, mean_viral, n
kscan   <- kmc$topology_scan          # k, max_degree, is_path, frac_linear, silhouette, ari_mean, ari_sd
edges_km <- data.frame(
  x    = cent_km$PC1[match(kmc$edges$from, cent_km$cluster)],
  y    = cent_km$PC2[match(kmc$edges$from, cent_km$cluster)],
  xend = cent_km$PC1[match(kmc$edges$to,   cent_km$cluster)],
  yend = cent_km$PC2[match(kmc$edges$to,   cent_km$cluster)])
s4A <- ggplot() +
  geom_point(data = emb, aes(PC1, PC2), colour = "grey85", size = 1.0, alpha = 0.55) +
  geom_segment(data = edges_km, aes(x, y, xend = xend, yend = yend),
               linewidth = 1.1, colour = "black") +
  geom_point(data = cent_km, aes(PC1, PC2, fill = mean_viral, size = n),
             shape = 21, colour = "black", stroke = 0.8) +
  scale_fill_viridis_c(option = "magma", name = "Mean viral\nsignal (log2)") +
  scale_size_continuous(range = c(4, 9), guide = "none") +
  labs(title = sprintf("Viral signal increases smoothly along cluster MST (k = %d)", kmc$k),
       x = sprintf("APCA PC1 (%.1f%%)", 100 * pv[1]),
       y = sprintf("APCA PC2 (%.1f%%)", 100 * pv[2])) +
  theme_supp + theme(legend.key.size = unit(0.8, "lines"))

# ---- S5B: cluster-MST degree vs k (dimensionality diagnostic) ------------------
# The MST minimises total edge length. Points strung along a 1-D filament give a
# path at every k; points filling a 2-D area give a branching tree (interior
# nodes become hubs). Here the centroid MST is a path ONLY at k = 3-4 -- where a
# tree on so few nodes cannot branch -- then grows hubs as k rises, max degree
# climbing to 6. That path->hub transition is the signature of binning a near-
# isotropic 2-D continuum (PC1/PC2 ~ 2.7%/1.8%), not a stable biological branch.
s4B <- ggplot(kscan, aes(k, max_degree)) +
  geom_hline(yintercept = 3, linetype = 2, colour = "#b2182b", linewidth = 0.7) +
  annotate("text", x = max(kscan$k), y = 3.25, hjust = 1, vjust = 1, size = 3.1,
           colour = "#b2182b", label = "hub threshold (degree \u2265 3)") +
  annotate("text", x = 3.2, y = 1.55, hjust = 0, size = 3.1, colour = "grey35",
           label = "path only (k = 3-4)") +
  geom_line(colour = "grey40", linewidth = 0.6) +
  geom_point(size = 2.6, colour = "#2166ac") +
  scale_x_continuous(breaks = seq(4, 30, 4)) +
  scale_y_continuous(limits = c(1, 6.3), breaks = 1:6) +
  labs(title = "Cluster-MST grows hubs as k rises",
       x = "Number of k-means clusters (k)", y = "Max MST node degree") +
  theme_supp

# ---- S5C: cluster reproducibility across k (bootstrap ARI + silhouette) --------
stab <- rbind(
  data.frame(k = kscan$k, value = kscan$ari_mean, sd = kscan$ari_sd,
             metric = "Bootstrap ARI"),
  data.frame(k = kscan$k, value = kscan$silhouette, sd = NA,
             metric = "Mean silhouette"))
s4C <- ggplot(stab, aes(k, value, colour = metric)) +
  geom_vline(xintercept = kmc$k, linetype = 3, colour = "grey55") +
  geom_errorbar(aes(ymin = value - sd, ymax = value + sd), width = 0.4,
                linewidth = 0.4, na.rm = TRUE) +
  geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
  scale_colour_manual(values = c("Bootstrap ARI" = "#1b7837",
                                 "Mean silhouette" = "#762a83"), name = NULL) +
  scale_x_continuous(breaks = seq(4, 30, 4)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "Weak cluster separation at all k (silhouette \u2248 0.1)",
       x = "Number of k-means clusters (k)", y = "Index value (0\u20131)") +
  theme_supp + theme(legend.position = c(0.80, 0.88),
                     legend.key.size = unit(0.9, "lines"))

# ---- S5D: pseudotime distribution by ordered class ----------------------------
s4D <- ggplot(emb, aes(CellClass, pseudotime, fill = CellClass)) +
  geom_boxplot(outlier.size = 0.5, width = 0.7, colour = "black") +
  scale_fill_manual(values = class_cols, guide = "none") +
  labs(title = "Pseudotime rises monotonically across classes",
       x = "Cell class", y = "Pseudotime (0\u20131)") +
  theme_supp + theme(plot.title = element_text(size = 13),
                     axis.text.x = element_text(angle = 30, hjust = 1))

# ---- S5E: pseudotime vs viral signal ------------------------------------------
s4E <- ggplot(emb, aes(pseudotime, Viral, colour = CellClass)) +
  geom_point(size = 1.6, alpha = 0.8) +
  geom_smooth(method = "loess", se = FALSE, colour = "black", linewidth = 1) +
  scale_colour_manual(values = class_cols, name = "Cell class") +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(title = "Pseudotime tracks viral signal",
       subtitle = sprintf("Single monotonic sigmoid (Spearman \u03c1 = %.2f)", sp_pt),
       x = "Pseudotime (0\u20131)", y = "Corrected viral signal (log2)") +
  theme_supp + theme(legend.key.size = unit(0.8, "lines"))

# ---- S5F: residual distance from the principal curve --------------------------
# A single tight trajectory: residuals small and flat along pseudotime; a hidden
# branch would show a growing/bimodal residual arm.
s4F <- ggplot(emb, aes(pseudotime, resid_dist)) +
  geom_point(aes(colour = CellClass), size = 1.5, alpha = 0.7) +
  geom_smooth(method = "loess", se = FALSE, colour = "black", linewidth = 1) +
  scale_colour_manual(values = class_cols, guide = "none") +
  labs(title = "Cells stay close to the fitted curve",
       x = "Pseudotime (0\u20131)", y = "Distance from principal curve (APCA units)") +
  theme_supp

S5 <- (s4C | s4B) / (s4A | s4D) / (s4E | s4F) +
  plot_annotation(tag_levels = "A",
    theme = theme(plot.title = element_text(face = "bold", size = 17)))
save_diagnostic("SuppFig_Trajectory.pdf", S5, width = 13, height = 16.5)
# PNG companion dropped; save_diagnostic() writes the PDF.

cat("\nAll supplementary figures written.\n")
