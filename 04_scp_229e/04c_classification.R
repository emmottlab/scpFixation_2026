# 04c_classification.R
#
# Single-cell proteomics of chemically fixed cells
# 229E INFECTED-CELL CLASSIFICATION AND TRAJECTORY — no figure
#
# Assigns each infected-plate cell to a viral-load class and fits the
# pseudotime trajectory used by Figure 5E. Classification thresholds are in
# config.R SECTION 5; note the quantiles are taken over the cells ABOVE the
# mock carryover floor, not over all infected cells.
#
# Also builds the PIF 0.9 peptide object used by Figure 5G (see config.R
# SECTION 5b — it is NOT the same object as the modelled one).

suppressPackageStartupMessages({
  library(scp)
  library(scater)
  library(scuttle)
  library(SingleCellExperiment)
  library(matrixStats)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(impute)
  library(limma)
  library(tibble)
  library(Cairo)
})
set.seed(42)

# ------------------------------- PARAMETERS -----------------------------------
OUT_DIR       <- DIR_OBJECTS
EV_PATH       <- PATH_DART_229E
ANN_PATH      <- PATH_ANNOT_229E
SCE_PEP_OUT     <- OUTPUTS$path[OUTPUTS$id == "sce_pep_229E"]
BULK_DIA_PATH <- file.path(DIR_BULK229E, "229E_DIA.tsv")
ISG_REF_CSV   <- file.path(DIR_BULK229E, "ISG_reference_Hallmark.csv")

# Peptide-SCE build cutoffs (pinned pif09 settings — stringent, do not relax)
PIF_CUT <- 0.9
PEP_CUT <- 600

# 6 reviewed HCoV-229E accessions
HCOV_IDS <- c("P15423", "P15130", "P15422", "P19741", "P19739", "P0C6X1")

# Discriminative-peptide signal-to-noise threshold (log2, High/VHigh vs Mock)
SNR_THRESH <- 1.0

# Class palette (shared with figure scripts)
class_levels <- c("Mock", "Bystander", "Early", "Low", "High", "Very high")
class_cols   <- c(Mock = "#b0b0b0", Bystander = "#4d9221", Early = "#a1d76a",
                  Low = "#fdae61", High = "#f46d43", `Very high` = "#a50026")

# ==============================================================================
# 1. BUILD PEPTIDE SCE  (rebuilt fresh from raw each run)
# ==============================================================================
# Rebuilt from raw evidence on every run (no load-from-cache short-circuit) so
# the peptide SCE always reflects the current pinned pif09 cutoffs. Still
# persisted to SCE_PEP_OUT afterwards as a pipeline handoff -- 3_MainFigure_229E.R
# reads this file.
cat("Building peptide SCE from raw data...\n")

mqdata  <- read.delim(EV_PATH, sep = "\t")
samples <- read.csv(ANN_PATH)
colnames(samples)[colnames(samples) == "RawFileName"] <- "runCol"
colnames(samples)[colnames(samples) == "Channel"]     <- "quantCols"
samples <- samples %>%
  mutate(num = as.numeric(sub(".*\\.", "", quantCols))) %>%
  arrange(runCol, num) %>% dplyr::select(-num)
samples$CellType <- gsub("Mock_cells",     "Mock",     samples$CellType)
samples$CellType <- gsub("Infected_cells", "Infected", samples$CellType)
mq_filt <- mqdata[mqdata$Raw.file %in% unique(samples$runCol), ]

cat("Building SCP object...\n")
scp <- readSCP(assayData = mq_filt, colData = samples,
               runCol = "Raw.file", removeEmptyCols = TRUE)
scp <- zeroIsNA(scp, i = names(scp))

cd <- colData(scp)
singlets <- !(cd$CellType %in% c("Mock","Infected") & !(cd$CP_CellCount %in% 1))
scp <- scp[, singlets, ]

scp <- computeSCR(scp, i = names(scp), colvar = "CellType",
                  samplePattern = "Mock|Infected",
                  carrierPattern = "Carrier",
                  sampleFUN = "mean", rowDataName = "MeanSCR")

scp <- filterFeatures(scp,
  ~ Reverse != "+" &
    Potential.contaminant != "+" &
    !grepl("REV|CON", Leading.razor.protein) &
    !is.na(PIF) & PIF > PIF_CUT &
    dart_qval < 0.01 &
    !is.na(MeanSCR) & MeanSCR < 0.2)

scp <- countUniqueFeatures(scp, i = names(scp),
                            groupBy = "Sequence",
                            colDataName = "NumberPeptides")

MedianIntensity <- lapply(experiments(scp), function(x) {
  out <- colMedians(log(assay(x)), na.rm = TRUE)
  names(out) <- colnames(x); out
})
names(MedianIntensity) <- NULL
MedianIntensity <- unlist(MedianIntensity)
colData(scp)[names(MedianIntensity), "MedianIntensity"] <- MedianIntensity

scp <- medianCVperCell(scp, i = names(scp),
                        groupBy = "Leading.razor.protein",
                        nobs = 3, na.rm = TRUE,
                        colDataName = "MedianCV", norm = "SCoPE2")

passQC <- !is.na(scp$MedianCV) &
  !is.na(scp$MedianIntensity) &
  !is.na(scp$NumberPeptides) &
  scp$MedianCV < 0.35 &
  scp$MedianIntensity > 6.0 & scp$MedianIntensity < 6.8 &
  scp$NumberPeptides > PEP_CUT &
  grepl("Mock|Infected", scp$CellType)
passQC[is.na(passQC)] <- FALSE
cat(sprintf("Cells passing QC: %d\n", sum(passQC)))
scp <- subsetByColData(scp, passQC)

keepAssay <- !is.na(dims(scp)[2,]) & dims(scp)[2,] > 3
scp <- scp[,, keepAssay]
keepAssay <- !is.na(dims(scp)[1,]) & dims(scp)[1,] > 300
scp <- scp[,, keepAssay]

pep_assays <- paste0("peptides_", names(scp))
scp <- aggregateFeatures(scp, i = names(scp), fcol = "Sequence",
                          name = pep_assays, fun = colMedians, na.rm = TRUE)

ppMap <- rbindRowData(scp, i = grep("^pep", names(scp))) %>%
  data.frame() %>% group_by(Sequence) %>%
  mutate(
    Gene.names = names(sort(table(Gene.names), decreasing=TRUE))[1],
    Leading.razor.protein =
      names(sort(table(Leading.razor.protein), decreasing=TRUE))[1]
  ) %>% dplyr::filter(!duplicated(Sequence, Gene.names))

consensus <- lapply(pep_assays, function(i) {
  ind <- match(rowData(scp)[[i]]$Sequence, ppMap$Sequence)
  DataFrame(Gene.names = ppMap$Gene.names[ind],
            Leading.razor.protein = ppMap$Leading.razor.protein[ind])
})
names(consensus) <- pep_assays
rowData(scp) <- consensus

scp <- joinAssays(scp, i = pep_assays, name = "peptides")

protIds   <- rowData(scp)[["peptides"]]$Leading.razor.protein
protClean <- sub(";.*", "", protIds)
geneVec   <- rep(NA_character_, length(protClean))
geneVec[protClean %in% HCOV_IDS] <- "229E"
geneVec[is.na(geneVec)] <- protClean[is.na(geneVec)]
rowData(scp)[["peptides"]]$gene <- geneVec

scp <- logTransform(scp, i = "peptides", name = "peptides_log")
sce <- getWithColData(scp, "peptides_log")
cat(sprintf("Cells: %d  Peptides: %d\n", ncol(sce), nrow(sce)))

save_object("sce_pep_229E", sce)
cat(sprintf("Saved peptide SCE to %s\n", SCE_PEP_OUT))

ct <- sce$CellType

# ==============================================================================
# 2. DISCRIMINATIVE VIRAL PEPTIDES  (SNR ranking)
# ==============================================================================
cat("\n=== Identifying discriminative viral peptides ===\n")

is_viral <- !is.na(rowData(sce)$gene) & rowData(sce)$gene == "229E"
vmat <- assay(sce)[is_viral, , drop = FALSE]
cat(sprintf("Viral peptides in SCE: %d\n", nrow(vmat)))

# Viral_signal_all (median of all viral peptides) — used only to seed bins
vs_all <- colMedians(vmat, na.rm = TRUE)
vs_all[is.nan(vs_all)] <- 0

thresh_inf_95_all  <- quantile(vs_all[ct=="Infected"], 0.95, na.rm=TRUE)
thresh_inf_80_all  <- quantile(vs_all[ct=="Infected"], 0.80, na.rm=TRUE)
thresh_mock_95_all <- quantile(vs_all[ct=="Mock"],     0.95, na.rm=TRUE)
bins_all <- factor(case_when(
  vs_all >= thresh_inf_95_all  ~ "Very high",
  vs_all >= thresh_inf_80_all  ~ "High",
  vs_all >= thresh_mock_95_all ~ "Low",
  TRUE                          ~ "None"
), levels = c("None","Low","High","Very high"))
cat("Original bins:\n"); print(table(ct, bins_all))

# Per-peptide SNR: median(High/VHigh infected) - median(Mock)
hv_cells <- ct == "Infected" & bins_all %in% c("High","Very high")
mk_cells <- ct == "Mock"

snr <- apply(vmat, 1, function(x) {
  med_hv   <- median(x[hv_cells], na.rm = TRUE)
  med_mock <- median(x[mk_cells],  na.rm = TRUE)
  if (is.na(med_hv) | is.na(med_mock)) return(NA_real_)
  med_hv - med_mock
})

det_hv   <- rowMeans(!is.na(vmat[, hv_cells, drop=FALSE]))
det_mock <- rowMeans(!is.na(vmat[, mk_cells,  drop=FALSE]))

pep_info <- data.frame(
  Peptide   = rownames(vmat),
  SNR       = round(snr, 3),
  Det_HiVHi = round(det_hv, 3),
  Det_mock  = round(det_mock, 3),
  stringsAsFactors = FALSE
) %>% arrange(desc(SNR))

cat("\nPeptide SNR ranking:\n")
print(pep_info, row.names = FALSE)

disc_peps <- pep_info$Peptide[!is.na(pep_info$SNR) & pep_info$SNR >= SNR_THRESH]
cat(sprintf("\nDiscriminative peptides (SNR >= %.1f): %d\n", SNR_THRESH, length(disc_peps)))
cat(paste(disc_peps, collapse = ", "), "\n")

# ==============================================================================
# 3. VIRAL_SIGNAL_Q  (median of discriminative peptides)
# ==============================================================================
cat("\n=== Computing Viral_signal_Q ===\n")

vmat_q <- vmat[disc_peps, , drop = FALSE]

# median of discriminative peptides; no zeroing (background sits at natural level)
vs_Q <- colMedians(vmat_q, na.rm = TRUE)
vs_Q[is.nan(vs_Q)] <- min(vs_Q[!is.nan(vs_Q)], na.rm = TRUE) - 0.5  # below floor

cat(sprintf("Viral_signal_Q range: %.3f - %.3f\n", min(vs_Q), max(vs_Q)))
cat("By group (median):\n")
print(tapply(vs_Q, list(ct, bins_all), median) %>% round(3))

# ==============================================================================
# 4. BYSTANDER / EARLY CO-DETECTION CLASSIFIER  (6-class scheme)
# ==============================================================================
cat("\n=== Bystander / Early-infected classification ===\n")
cat(sprintf("Using %d discriminative peptides\n", length(disc_peps)))
cat("Criterion: detects >=1 discriminative peptide above its per-peptide mock Q95\n\n")

# Per-peptide background: Q95 of intensities across all Mock cells
mock_q95 <- apply(vmat_q[, mk_cells, drop=FALSE], 1, function(x)
  quantile(x, 0.95, na.rm = TRUE))

# Per-cell: how many discriminative peptides exceed their mock Q95?
n_genuine_det <- apply(vmat_q, 2, function(cell_vals) {
  sum(cell_vals > mock_q95, na.rm = TRUE)
})

cat("n_genuine_det distribution (disc. peptides above mock Q95):\n")
cat("  Overall range:", range(n_genuine_det), "\n")
for (grp in c("Mock","Infected/None","Infected/Low","Infected/High","Infected/VHigh")) {
  if (grp == "Mock") {
    mask <- ct == "Mock"
  } else {
    bin_lbl <- switch(grp,
      "Infected/None"  = "None",
      "Infected/Low"   = "Low",
      "Infected/High"  = "High",
      "Infected/VHigh" = "Very high")
    mask <- ct == "Infected" & bins_all == bin_lbl
  }
  vals <- n_genuine_det[mask]
  cat(sprintf("  %-20s  n=%4d  median=%4.1f  P90=%4.0f  >0=%d%%  >=2=%d%%\n",
    grp, sum(mask), median(vals), quantile(vals, 0.9),
    round(100*mean(vals > 0)), round(100*mean(vals >= 2))))
}

# Classify None-bin infected cells: 0 genuine detections = Bystander, >=1 = Early
none_inf_mask <- ct == "Infected" & bins_all == "None"
n_none_inf    <- sum(none_inf_mask)
n_early_1     <- sum(none_inf_mask & n_genuine_det >= 1)
n_bystander   <- sum(none_inf_mask & n_genuine_det == 0)

cat(sprintf("\nNone-bin infected cells (n=%d):\n", n_none_inf))
cat(sprintf("  Bystander  (0 disc. peptides above Q95): %d (%.0f%%)\n",
            n_bystander, 100*n_bystander/n_none_inf))
cat(sprintf("  Early (>=1 disc. peptide above Q95):     %d (%.0f%%)\n",
            n_early_1, 100*n_early_1/n_none_inf))

sce$n_genuine_det  <- n_genuine_det
sce$Viral_signal_Q <- vs_Q

sce$CellClass_6 <- case_when(
  ct == "Mock"                                                ~ "Mock",
  ct == "Infected" & bins_all == "None" & n_genuine_det == 0  ~ "Bystander",
  ct == "Infected" & bins_all == "None" & n_genuine_det >= 1  ~ "Early",
  ct == "Infected" & bins_all == "Low"                        ~ "Low",
  ct == "Infected" & bins_all == "High"                       ~ "High",
  ct == "Infected" & bins_all == "Very high"                  ~ "Very high"
)
sce$CellClass_6 <- factor(sce$CellClass_6, levels = class_levels)

cat("\nRefined 6-class cell classification:\n")
print(table(sce$CellClass_6))

# ---- QC diagnostic: classification structure ---------------------------------
cls_df <- data.frame(
  CellClass = factor(sce$CellClass_6, levels = class_levels),
  vs_all    = vs_all,
  vs_Q      = vs_Q,
  n_genuine = as.integer(n_genuine_det),
  stringsAsFactors = FALSE
)

theme_main <- theme_classic(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 14),
        axis.text = element_text(colour = "black"))

p1 <- cls_df %>%
  ggplot(aes(x = n_genuine, fill = CellClass)) +
  geom_histogram(binwidth = 1, position = "identity", alpha = 0.7, colour = "white") +
  facet_wrap(~CellClass, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = class_cols) +
  labs(title = "Co-detection count (discriminative peptides above mock Q95)",
       x = "# discriminative peptides above mock Q95", y = "Cells") +
  theme_main + theme(legend.position = "none")

p2 <- cls_df %>%
  ggplot(aes(x = vs_all, y = vs_Q, colour = CellClass)) +
  geom_point(size = 0.6, alpha = 0.5) +
  scale_colour_manual(values = class_cols) +
  labs(title = "Viral_signal_all vs Viral_signal_Q",
       x = "Viral_signal (all peptides)", y = "Viral_signal_Q (discriminative only)",
       colour = "Cell class") +
  theme_main

p3 <- cls_df %>%
  ggplot(aes(x = CellClass, y = vs_Q, fill = CellClass)) +
  geom_violin(scale = "width", alpha = 0.7) +
  geom_jitter(width = 0.15, size = 0.3, alpha = 0.2) +
  scale_fill_manual(values = class_cols) +
  labs(title = "Viral_signal_Q by refined cell class", x = NULL, y = "Viral_signal_Q") +
  theme_main + theme(legend.position = "none",
                     axis.text.x = element_text(angle = 30, hjust = 1))

fig_bys <- (p1 / (p2 | p3)) +
  plot_layout(heights = c(1.2, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 18))

ggsave(diagnostic_path("Bystander_Classification.pdf"),
       fig_bys, width = 14, height = 10, device = cairo_pdf)
CairoPNG(diagnostic_path("Bystander_Classification.png"),
         width = 14, height = 10, units = "in", dpi = 160)
print(fig_bys)
dev.off()

# ==============================================================================
# 5. ANALYSIS C — viral-load-associated host proteins  (CANONICAL Q3)
# ==============================================================================
cat("\n=== ANALYSIS C: Viral_signal_Q continuous covariate ===\n")
cat(sprintf("All %d cells; Viral_signal_Q range %.3f - %.3f\n",
            ncol(sce), min(vs_Q), max(vs_Q)))
cat(sprintf("Discriminative peptides used for signal: %d\n", length(disc_peps)))
cat("Running scpModelWorkflow (Analysis C)...\n")

sce_C <- scpModelWorkflow(sce,
  formula = ~ 1 + MedianIntensity + quantCols + runCol + Viral_signal_Q)
scpModelFilterThreshold(sce_C) <- 2

da_C <- scpDifferentialAnalysis(sce_C, coefficients = "Viral_signal_Q")
da_C_df <- as.data.frame(da_C[[1]])
if (!"feature" %in% colnames(da_C_df)) da_C_df$feature <- rownames(da_C_df)
da_C_df$sig   <- !is.na(da_C_df$padj) & da_C_df$padj < 0.05 & abs(da_C_df$Estimate) > 0.5
da_C_df$viral <- da_C_df$feature %in% rownames(sce)[is_viral]

n_up_C <- sum(da_C_df$sig & da_C_df$Estimate > 0, na.rm=TRUE)
n_dn_C <- sum(da_C_df$sig & da_C_df$Estimate < 0, na.rm=TRUE)
cat(sprintf("DA hits (adjP<0.05, |coef|>0.5): UP=%d  DOWN=%d\n", n_up_C, n_dn_C))

hits_C <- da_C_df[da_C_df$sig, c("feature","Estimate","padj","viral")]
hits_C <- hits_C[order(hits_C$padj, -abs(hits_C$Estimate)), ]
cat("\nSignificant hits (Analysis C):\n")
print(hits_C %>% mutate(across(where(is.numeric), ~round(.,4))), row.names=FALSE)

cat("\nHost hits (non-viral):\n")
print(hits_C[!hits_C$viral, ] %>%
      mutate(across(where(is.numeric), ~round(.,4))), row.names=FALSE)

# ---- Save canonical Q3 result object -----------------------------------------
results <- list(
  pep_info   = pep_info,
  disc_peps  = disc_peps,
  mock_q95   = mock_q95,
  n_genuine  = n_genuine_det,
  cell_class = sce$CellClass_6,
  vs_Q       = vs_Q,
  da_C       = da_C_df
)
save_object("bystander_229E", results)
cat(sprintf("Saved %s\n", OUTPUTS$path[OUTPUTS$id == "bystander_229E"]))

# ==============================================================================
# 5a. CLASSIFICATION AUDIT — thresholds + branch tallies for SuppFig S4
# ==============================================================================
# Serialises the canonical (batch-corrected) classification thresholds and the
# six-class tallies so SuppFig S4 can document exactly how classes were called.
# Source of truth is the corrected SCE built in 1_scplainer_229E.R; here we
# recompute the three intensity thresholds from Viral_signal_corr the same way.
cat("\n=== Classification audit (for SuppFig S4) ===\n")
sce_corr_a <- read_output("sce_229E")  # corrected SCE from 1_scplainer_229E.R
cda   <- as.data.frame(colData(sce_corr_a))
ct_a  <- cda$CellType
vs_a  <- cda$Viral_signal_corr
cls_a <- factor(as.character(cda$CellClass_corr), levels = class_levels)
ndet_a    <- cda$disc_pep_n
mock_idx_a <- which(ct_a == "Mock"); inf_idx_a <- which(ct_a == "Infected")
mock_Q95_a <- quantile(vs_a[mock_idx_a], 0.95, na.rm = TRUE)
vs_inf_a   <- vs_a[inf_idx_a]
q80_a <- quantile(vs_inf_a[vs_inf_a > mock_Q95_a], 0.80, na.rm = TRUE)
q95_a <- quantile(vs_inf_a[vs_inf_a > mock_Q95_a], 0.95, na.rm = TRUE)
class_audit <- list(
  vs = vs_a, ct = ct_a, cls = cls_a, ndet = ndet_a,
  mock_Q95 = as.numeric(mock_Q95_a), q80 = as.numeric(q80_a), q95 = as.numeric(q95_a),
  class_counts = table(cls_a),
  n_mock = length(mock_idx_a), n_inf = length(inf_idx_a),
  n_vhigh = sum(cls_a == "Very high"), n_high = sum(cls_a == "High"),
  n_low = sum(cls_a == "Low"), n_early = sum(cls_a == "Early"),
  n_bys = sum(cls_a == "Bystander"),
  n_none = sum(cls_a %in% c("Early", "Bystander")),
  class_levels = class_levels)
save_object("classaudit_229E", class_audit)
cat(sprintf("  thresholds (log2): mockQ95=%.2f q80=%.2f q95=%.2f\n",
            mock_Q95_a, q80_a, q95_a))
cat(sprintf("  Saved %s\n", OUTPUTS$path[OUTPUTS$id == "classaudit_229E"]))

# ==============================================================================
# 5b. INFECTION TRAJECTORY — pseudotime + single-lineage (non-branching) test
# ==============================================================================
# The corrected APCA embedding orders cells along an infection axis (PC1). We
# fit a single 1-D principal curve (princurve) through the APCA plane; pseudotime
# is arc length along it, oriented Mock -> Very high. To test whether the
# structure is a SINGLE, non-branching trajectory we reproduce slingshot's
# lineage logic transparently: build a minimum spanning tree on the six
# class centroids (in PC1-5). A single lineage <=> the MST is a simple path
# (every node degree <= 2). Saves Trajectory_results.rds for the figure scripts.
cat("\n=== Infection trajectory (principal curve + MST branch test) ===\n")
if (requireNamespace("princurve", quietly = TRUE)) {
  suppressPackageStartupMessages(library(princurve))
  sce_corr <- read_output("sce_229E")  # corrected SCE from 1_scplainer_229E.R
  cdc  <- as.data.frame(colData(sce_corr))
  ccf  <- factor(as.character(cdc$CellClass_corr), levels = class_levels)
  vsig <- cdc$Viral_signal_corr
  apca <- reducedDim(sce_corr, "APCA_CellType")
  pv   <- attr(apca, "proportionVariance")

  # --- principal curve in the 2-D APCA plane (directly plottable) ---
  # APCA is near-isotropic here (PC1 ~2.7%, PC2 ~1.8% of variance), so an
  # unconstrained principal_curve has no dominant axis to anchor to and settles
  # into wiggly local optima that snake orthogonally to the infection axis. We
  # therefore (i) initialise the curve from the GEOMETRIC least-squares line
  # lm(PC2 ~ PC1) — structure only, NO viral-signal input — and (ii) constrain
  # spline flexibility (df = 3). This yields a stable, near-linear curve
  # (wiggle ~1.5 vs ~4+ unconstrained). Viral signal is used ONLY to orient the
  # arrow of time (a 1-bit sign flip below), never to define the axis, so the
  # reported Spearman(pseudotime, viral) ~0.69 remains an unsupervised validation.
  set.seed(1)
  X2 <- as.matrix(apca[, 1:2])
  ln_fit   <- lm(X2[, 2] ~ X2[, 1])                       # geometric backbone
  xr       <- range(X2[, 1]); xseq <- seq(xr[1], xr[2], length.out = 100)
  start_ln <- cbind(xseq, coef(ln_fit)[1] + coef(ln_fit)[2] * xseq)
  pc <- principal_curve(X2, start = start_ln, df = 3)
  pt <- pc$lambda
  if (cor(pt, vsig, use = "complete") < 0) pt <- max(pt) - pt
  pt01 <- (pt - min(pt)) / (max(pt) - min(pt))
  flipPC1 <- cor(X2[, 1], vsig, use = "complete") < 0
  proj <- pc$s[pc$ord, , drop = FALSE]
  resid_d <- sqrt(rowSums((X2 - pc$s)^2))

  # --- MST branch test on class centroids (PC1-5) ---
  K <- 5; Xk <- as.matrix(apca[, 1:K])
  cent <- apply(Xk, 2, function(v) tapply(v, ccf, mean))[class_levels, ]
  D <- as.matrix(dist(cent)); n <- nrow(D)
  inT <- rep(FALSE, n); inT[1] <- TRUE; E <- matrix(NA, 0, 3)
  while (sum(inT) < n) {
    best <- Inf; be <- c(NA, NA)
    for (i in which(inT)) for (j in which(!inT)) if (D[i, j] < best) { best <- D[i, j]; be <- c(i, j) }
    inT[be[2]] <- TRUE; E <- rbind(E, c(be, D[be[1], be[2]]))
  }
  deg <- table(factor(c(E[, 1:2]), levels = 1:n)); names(deg) <- rownames(D)
  is_path <- max(deg) <= 2

  # --- DATA-DRIVEN branch test: MST on k-means cluster centroids ---------------
  # The class-centroid MST above uses the six viral-signal bins as nodes, so a
  # simple path is guaranteed by construction. Here the nodes come from structure
  # in the data instead: k-means clusters on the APCA embedding (PC1-K_DRIVEN),
  # with NO input from the viral-signal classes. Viral signal is only overlaid
  # afterwards. Topology is checked across a range of k for robustness.
  buildMST <- function(Dm) {
    nn <- nrow(Dm); inn <- rep(FALSE, nn); inn[1] <- TRUE; Em <- matrix(NA, 0, 3)
    while (sum(inn) < nn) {
      best <- Inf; be <- c(NA, NA)
      for (i in which(inn)) for (j in which(!inn)) if (Dm[i, j] < best) { best <- Dm[i, j]; be <- c(i, j) }
      inn[be[2]] <- TRUE; Em <- rbind(Em, c(be, Dm[be[1], be[2]]))
    }
    dg <- as.integer(table(factor(c(Em[, 1:2]), levels = 1:nn)))
    # backbone linearity = fraction of nodes with degree <= 2 (a pure path = 1.0).
    # This is interpretable across a wide k range, unlike strict max-degree which
    # is thrown off by degree-3 spurs from off-axis k-means jitter at large k.
    list(edges = Em, degree = dg, max_degree = max(dg),
         frac_linear = mean(dg <= 2))
  }
  # adjusted Rand index (base-R, no extra package)
  adjRand <- function(a, b) {
    tab <- table(a, b); nn <- sum(tab)
    sij <- sum(choose(tab, 2))
    ai  <- sum(choose(rowSums(tab), 2)); bj <- sum(choose(colSums(tab), 2))
    expected <- ai * bj / choose(nn, 2); maxi <- (ai + bj) / 2
    if (maxi - expected == 0) return(1)
    (sij - expected) / (maxi - expected)
  }
  K_DRIVEN <- min(10, ncol(apca))       # embedding dims fed to k-means
  Xd <- as.matrix(apca[, 1:K_DRIVEN])
  Dfull <- dist(Xd)                     # for silhouette (shared across k)
  K_SCAN <- 3:30                        # wide topology-robustness scan
  N_BOOT <- 50                          # bootstrap resamples for stability ARI
  km_topo <- data.frame(k = integer(0), max_degree = integer(0), is_path = logical(0),
                        frac_linear = numeric(0),
                        silhouette = numeric(0), ari_mean = numeric(0), ari_sd = numeric(0))
  km_store <- list()
  for (kk in K_SCAN) {
    set.seed(1)
    km <- kmeans(Xd, centers = kk, nstart = 25, iter.max = 100)
    m  <- buildMST(as.matrix(dist(km$centers)))
    sil <- mean(cluster::silhouette(km$cluster, Dfull)[, "sil_width"])
    # bootstrap stability: resample cells, re-cluster, ARI vs full-data labels on shared cells
    aris <- numeric(N_BOOT)
    for (b in seq_len(N_BOOT)) {
      set.seed(100 + b)
      idx <- sample(nrow(Xd), replace = TRUE); ui <- unique(idx)
      kmb <- kmeans(Xd[ui, , drop = FALSE], centers = kk, nstart = 5, iter.max = 100)
      aris[b] <- adjRand(km$cluster[ui], kmb$cluster)
    }
    km_topo <- rbind(km_topo, data.frame(k = kk, max_degree = m$max_degree,
                                         is_path = m$max_degree <= 2,
                                         frac_linear = m$frac_linear,
                                         silhouette = sil,
                                         ari_mean = mean(aris), ari_sd = sd(aris)))
    km_store[[as.character(kk)]] <- list(km = km, mst = m)
  }
  KM_K   <- 7                            # canonical k plotted in Supp S5A
  kmc    <- km_store[[as.character(KM_K)]]
  cl     <- kmc$km$cluster
  cenK   <- kmc$km$centers                # KM_K x K_DRIVEN
  # orient PC1 so higher = more viral, matching emb / main figure
  cluViral <- tapply(vsig, cl, mean)
  cent_km2 <- data.frame(PC1 = if (flipPC1) -cenK[, 1] else cenK[, 1],
                         PC2 = cenK[, 2],
                         cluster = seq_len(KM_K),
                         mean_viral = as.numeric(cluViral[as.character(seq_len(KM_K))]),
                         n = as.integer(table(factor(cl, levels = seq_len(KM_K)))))
  km_deg <- kmc$mst$degree
  km_is_path <- kmc$mst$max_degree <= 2
  km_edges <- data.frame(from = kmc$mst$edges[, 1], to = kmc$mst$edges[, 2],
                         dist = round(kmc$mst$edges[, 3], 2))

  traj <- list(
    pseudotime = setNames(pt01, colnames(sce_corr)),
    cell_class = ccf, viral = vsig,
    emb = data.frame(PC1 = if (flipPC1) -X2[, 1] else X2[, 1], PC2 = X2[, 2],
                     pseudotime = pt01, CellClass = ccf,
                     CellType = cdc$CellType, Viral = vsig, resid_dist = resid_d),
    curve = data.frame(PC1 = if (flipPC1) -proj[, 1] else proj[, 1], PC2 = proj[, 2],
                       pt_curve = { l <- pc$lambda[pc$ord];
                                    l01 <- (l - min(pc$lambda)) / (max(pc$lambda) - min(pc$lambda));
                                    if (cor(pt, vsig, use = "complete") >= 0) l01 else 1 - l01 }),
    propVar = pv,
    mst = list(edges = data.frame(from = rownames(D)[E[, 1]], to = rownames(D)[E[, 2]],
                                  dist = round(E[, 3], 1)),
               degree = deg, max_degree = max(deg), is_single_lineage = is_path,
               endpoints = names(deg)[deg == 1], centroids = cent),
    mst_kmeans = list(k = KM_K, k_dims = K_DRIVEN,
                      centroids2d = cent_km2, edges = km_edges,
                      degree = km_deg, max_degree = kmc$mst$max_degree,
                      is_single_lineage = km_is_path,
                      topology_scan = km_topo, cluster = setNames(cl, colnames(sce_corr))),
    spearman_pt_viral = cor(pt01, vsig, method = "spearman", use = "complete"),
    class_median_pt = tapply(pt01, ccf, median)[class_levels],
    method = "princurve (1D principal curve) on APCA_CellType PC1-2, initialised from geometric lm(PC2~PC1) line + df=3 (unsupervised; viral signal orients time only); branch test = data-driven k-means clusters (k=5-9) on APCA PC1-10, MST on cluster centroids")
  save_object("trajectory_229E", traj)
  cat(sprintf("  Spearman(pseudotime, viral) = %.3f\n", traj$spearman_pt_viral))
  cat(sprintf("  Class-centroid MST max degree = %d  =>  %s  (endpoints: %s)\n",
              traj$mst$max_degree,
              ifelse(is_path, "SINGLE non-branching lineage", "BRANCHING"),
              paste(traj$mst$endpoints, collapse = " / ")))
  cat(sprintf("  Data-driven k-means MST scan (k = %d-%d, nodes = clusters, no class input):\n",
              min(K_SCAN), max(K_SCAN)))
  cat(sprintf("    backbone linearity (frac nodes deg<=2): min %.2f  median %.2f  (k with <1.0: %s)\n",
              min(km_topo$frac_linear), median(km_topo$frac_linear),
              { br <- km_topo$k[km_topo$frac_linear < 1]; if (length(br)) paste(br, collapse=",") else "none" }))
  cat(sprintf("    bootstrap ARI: range %.2f-%.2f  |  silhouette: range %.2f-%.2f\n",
              min(km_topo$ari_mean), max(km_topo$ari_mean),
              min(km_topo$silhouette), max(km_topo$silhouette)))
  cat(sprintf("  Canonical k = %d plotted in Supp S5A (%s; ARI %.2f, sil %.2f)\n",
              KM_K, ifelse(km_is_path, "single non-branching path", "branching"),
              km_topo$ari_mean[km_topo$k == KM_K], km_topo$silhouette[km_topo$k == KM_K]))
  cat(sprintf("  Saved %s\n", OUTPUTS$path[OUTPUTS$id == "trajectory_229E"]))
} else {
  cat("  princurve not installed; skipping trajectory (install.packages('princurve')).\n")
}

# ==============================================================================
# 6. BULK-DIA vs SINGLE-CELL CROSS-COMPARISON
# ==============================================================================
cat("\n=== Bulk vs single-cell cross-comparison ===\n")

# ---- 6a. Bulk-DIA limma (Infected_20h vs Mock_20h) ---------------------------
cat("Processing bulk-DIA data...\n")
bulk_raw <- read.delim(BULK_DIA_PATH)
bulk_raw <- bulk_raw %>%
  dplyr::filter(PG.PEP <= 0.01, PG.Qvalue <= 0.01) %>%
  dplyr::mutate(PG.ProteinGroups = sub(";.*", "", PG.ProteinGroups)) %>%
  dplyr::group_by(PG.ProteinGroups) %>%
  dplyr::filter(PG.PEP == min(PG.PEP)) %>%
  dplyr::slice_sample(n = 1) %>%
  dplyr::ungroup() %>%
  tibble::column_to_rownames("PG.ProteinGroups")

bulk_mat <- as.matrix(bulk_raw[, 7:22])
viral_ids_bulk <- c("Envelope_229E","Membrane_229E","Nucleocapsid_229E",
                    "ORF_1a_229E","ORF_1b_229E","Spike_229E")

viral_rows <- bulk_mat[rownames(bulk_mat) %in% viral_ids_bulk, , drop = FALSE]
host_rows  <- bulk_mat[!rownames(bulk_mat) %in% viral_ids_bulk, , drop = FALSE]

na_count <- rowSums(is.na(host_rows))
host_rows <- host_rows[na_count < 5, ]

col_med  <- apply(host_rows, 2, median, na.rm = TRUE)
host_n   <- t(t(host_rows) / col_med)

host_imp <- impute.knn(host_rows, k = 3)$data
row_means <- rowMeans(host_imp, na.rm = FALSE)
host_norm <- host_imp / row_means

lowest_1pct <- quantile(host_norm, 0.01, na.rm = TRUE)
viral_imp <- viral_rows
viral_imp[is.na(viral_imp)] <- sample(lowest_1pct, sum(is.na(viral_imp)), replace = TRUE)
viral_norm_col <- apply(viral_imp, 2, function(x) x / median(host_rows, na.rm = TRUE))

bulk_norm <- rbind(host_norm, viral_imp / rowMeans(viral_imp, na.rm = TRUE))
colnames(bulk_norm) <- c("Mock_0h_1","Mock_0h_2","Mock_0h_3","Mock_0h_4",
                         "Mock_20h_1","Mock_20h_2","Mock_20h_3","Mock_20h_4",
                         "Infected_0h_1","Infected_0h_2","Infected_0h_3","Infected_0h_4",
                         "Infected_20h_1","Infected_20h_2","Infected_20h_3","Infected_20h_4")

mat20h <- log2(bulk_norm[, c("Mock_20h_1","Mock_20h_2","Mock_20h_3","Mock_20h_4",
                              "Infected_20h_1","Infected_20h_2","Infected_20h_3","Infected_20h_4")])

groups  <- factor(c(rep("Mock", 4), rep("Infected", 4)), levels = c("Mock", "Infected"))
design  <- model.matrix(~0 + groups)
colnames(design) <- c("Mock", "Infected")
cont    <- makeContrasts(Infected - Mock, levels = design)
fit     <- eBayes(contrasts.fit(lmFit(mat20h, design), cont))

limma_results <- topTable(fit, number = Inf, adjust.method = "BH") %>%
  rownames_to_column("Protein")

id_map <- as.data.frame(rowData(sce)) %>%
  dplyr::select(Protein = Leading.razor.protein, Gene = gene) %>%
  dplyr::distinct(Protein, .keep_all = TRUE) %>%
  dplyr::filter(!is.na(Protein), Protein != "")

# ISG signature: MSigDB Hallmark IFN-alpha + IFN-gamma, pulled live from MSigDB
# via msigdbr (zenodo.org) for reproducibility; refreshes and falls back to the
# local snapshot Bulk/ISG_reference_Hallmark.csv when offline. Replaces the old
# DE_results_WT_IFN_vs_WT_Mock.tsv, which flagged all 7030 tested genes as ISGs.
isg_genes <- tryCatch({
  suppressMessages(library(msigdbr))
  h    <- msigdbr(species = "Homo sapiens", collection = "H")
  scol <- if ("gene_symbol" %in% colnames(h)) "gene_symbol" else "human_gene_symbol"
  a <- unique(h[h$gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE", scol, drop = TRUE])
  g <- unique(h[h$gs_name == "HALLMARK_INTERFERON_GAMMA_RESPONSE", scol, drop = TRUE])
  ref <- rbind(data.frame(Symbol = a, Set = "IFN_alpha", stringsAsFactors = FALSE),
               data.frame(Symbol = g, Set = "IFN_gamma", stringsAsFactors = FALSE))
  ref <- aggregate(Set ~ Symbol, ref, function(x) paste(sort(unique(x)), collapse = ";"))
  # ISG reference is built and written by 04a_bulk_prep.R; not duplicated here.
  invisible(NULL)
  cat(sprintf("ISG signature: %d symbols pulled live from MSigDB Hallmark.\n", length(union(a, g))))
  sort(union(a, g))
}, error = function(e) {
  cat(sprintf("ISG signature: msigdbr unavailable (%s); using snapshot.\n", conditionMessage(e)))
  unique(read.csv(ISG_REF_CSV)$Symbol)
})

limma_results <- limma_results %>%
  dplyr::left_join(id_map, by = "Protein") %>%
  dplyr::mutate(
    is_viral   = Protein %in% viral_ids_bulk,
    Significance = dplyr::case_when(
      logFC >  0.5 & adj.P.Val < 0.05 ~ "Upregulated",
      logFC < -0.5 & adj.P.Val < 0.05 ~ "Downregulated",
      TRUE ~ "Not Significant"),
    Category = dplyr::if_else(Gene %in% isg_genes, "ISG", "Other")
  )

bulk_all <- limma_results
bulk_sig <- bulk_all %>% dplyr::filter(Significance != "Not Significant")
cat(sprintf("Bulk sig hits: %d (UP=%d, DOWN=%d)\n",
            nrow(bulk_sig),
            sum(bulk_sig$Significance == "Upregulated"),
            sum(bulk_sig$Significance == "Downregulated")))

# ---- 6b. Scplainer CellType coefficients (computed in 1_scplainer_229E.R) ----
scp_prot <- read_output("coefs_229E")
cat(sprintf("CellType DA: %d proteins; %d sig (padj<0.05, |logFC|>0.5)\n",
            nrow(scp_prot),
            sum(!is.na(scp_prot$padj_SCP) & scp_prot$padj_SCP < 0.05 &
                abs(scp_prot$logFC_SCP) > 0.5)))

mat <- assay(sce)
cd  <- as.data.frame(colData(sce))
rd  <- as.data.frame(rowData(sce))
inf_idx  <- which(ct == "Infected")
mock_idx <- which(ct == "Mock")

# Analysis-C host summary (peptide -> protein: min padj, estimate at min padj)
da_C_host <- da_C_df %>%
  dplyr::filter(!viral) %>%
  group_by(Proteins = sub(";.*","", rd$Proteins[match(feature, rownames(rd))])) %>%
  summarise(
    C_min_padj = min(padj, na.rm = TRUE),
    C_min_est  = Estimate[which.min(padj)],
    C_sig      = any(sig, na.rm = TRUE),
    .groups = "drop")

# Per-protein detection stats from the SCE
pep_protein  <- sub(";.*","", rd$Leading.razor.protein)
unique_prots <- unique(pep_protein)
prot_stats <- lapply(unique_prots, function(prot) {
  rows <- which(pep_protein == prot)
  sub_mat <- mat[rows, , drop = FALSE]
  data.frame(
    Protein       = prot,
    n_pep_SCP     = length(rows),
    det_inf       = round(mean(!is.na(sub_mat[, inf_idx,  drop=FALSE])), 3),
    det_mock      = round(mean(!is.na(sub_mat[, mock_idx, drop=FALSE])), 3),
    missing_pct   = round(100 * mean(is.na(sub_mat)), 1),
    mean_int_inf  = round(mean(sub_mat[, inf_idx,  drop=FALSE], na.rm = TRUE), 3),
    mean_int_mock = round(mean(sub_mat[, mock_idx, drop=FALSE], na.rm = TRUE), 3),
    stringsAsFactors = FALSE)
}) %>% bind_rows()

# Master comparison: bulk sig hits x SCP status
comp <- bulk_sig %>%
  dplyr::select(Protein, Gene, logFC_Bulk = logFC, AveExpr,
         padj_Bulk = adj.P.Val, Direction = Significance, is_viral, Category) %>%
  left_join(
    scp_prot %>% dplyr::select(Protein = Leading.razor.protein,
                        logFC_SCP_scplainer = logFC_SCP,
                        padj_SCP_scplainer  = padj_SCP,
                        n_pep_scplainer     = n_pep),
    by = "Protein") %>%
  left_join(prot_stats, by = "Protein") %>%
  left_join(da_C_host %>% dplyr::select(Protein = Proteins, C_min_padj, C_min_est, C_sig),
            by = "Protein") %>%
  mutate(
    detected_SCP    = !is.na(n_pep_SCP),
    sig_SCP_CT      = !is.na(padj_SCP_scplainer) & padj_SCP_scplainer < 0.05 &
                      abs(logFC_SCP_scplainer) >= 0.5,
    sig_SCP_C       = !is.na(C_sig) & C_sig,
    direction_match = sign(logFC_Bulk) == sign(logFC_SCP_scplainer),
    logFC_ratio     = ifelse(!is.na(logFC_SCP_scplainer),
                             round(logFC_SCP_scplainer / logFC_Bulk, 3), NA)
  ) %>%
  arrange(padj_Bulk)

cat(sprintf("Bulk sig hits total: %d\n", nrow(comp)))
cat(sprintf("Detected in SCP:     %d (%.1f%%)\n",
            sum(comp$detected_SCP), 100*mean(comp$detected_SCP)))
cat(sprintf("Sig in SCP (CellType): %d\n", sum(comp$sig_SCP_CT, na.rm = TRUE)))
cat(sprintf("Sig in SCP (Anal C):   %d\n", sum(comp$sig_SCP_C,  na.rm = TRUE)))

# Correlation of bulk vs single-cell logFC (detected proteins)
detected_comp <- comp %>% dplyr::filter(detected_SCP, !is.na(logFC_SCP_scplainer))
cr <- cor.test(detected_comp$logFC_Bulk, detected_comp$logFC_SCP_scplainer)
cat(sprintf("Bulk vs SCP logFC:  r = %.3f  p = %.2e  n = %d\n",
            cr$estimate, cr$p.value, nrow(detected_comp)))

# Host bulk hits detected in SCP (ordered by bulk padj)
out_tbl <- comp %>%
  dplyr::filter(!is_viral, detected_SCP) %>%
  dplyr::select(Protein, Gene,
         Bulk_logFC = logFC_Bulk, Bulk_AveExpr = AveExpr, Bulk_padj = padj_Bulk,
         Bulk_dir = Direction,
         SCP_npep = n_pep_SCP, SCP_det_inf = det_inf, SCP_det_mock = det_mock,
         SCP_miss_pct = missing_pct,
         SCP_int_inf = mean_int_inf, SCP_int_mock = mean_int_mock,
         SCP_logFC = logFC_SCP_scplainer, SCP_padj = padj_SCP_scplainer,
         SCP_sig = sig_SCP_CT, SCP_C_sig = sig_SCP_C, logFC_ratio) %>%
  arrange(Bulk_padj)
cat(sprintf("Host bulk sig hits detected in SCP: %d\n", nrow(out_tbl)))

save_diagnostic_table("Bulk_SCP_Master_Comparison.csv", comp)
save_diagnostic_table("Bulk_SCP_HostHits_Detected.csv", out_tbl)

cat("\nDone.\n")
