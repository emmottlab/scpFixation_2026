# 04b_scplainer_229e.R
#
# Single-cell proteomics of chemically fixed cells
# SUPPLEMENTARY FIGURES S19-S21 — scplainer processing of the 229E single-cell data
#
# Minimal processing, QC filtering, the learned-direction drift filter, the
# scplainer linear model and APCA for the HCoV-229E arm. Writes the canonical
# processed object that every 229E figure is built from.
#
library(scp)
library(scpImaging)
library(ggplot2)
library(dplyr)
library(scales)
library(ggrain)
library(patchwork)
library(scater)
library(viridis)
library(EnsDb.Hsapiens.v86)
library(matrixStats)
library(Cairo)

# ============================================================
# SECTION 1: DATA LOADING & MINIMAL PROCESSING
# ============================================================

# Load the scpImaging-updated scpAnnotator file
samples <- read.csv(PATH_ANNOT_229E)

# Load the DART-ID processed MaxQuant data
mqSCPdata <- read.delim(PATH_DART_229E,
                         sep = "\t")

# Tidy column names
colnames(samples)[colnames(samples) == "RawFileName"] <- "runCol"
colnames(samples)[colnames(samples) == "Channel"]     <- "quantCols"

samples <- samples %>%
  mutate(num = as.numeric(sub(".*\\.", "", quantCols))) %>%
  arrange(runCol, num) %>%
  dplyr::select(-num)

samples$CellType <- gsub("Mock_cells",     "Mock",     samples$CellType)
samples$CellType <- gsub("Infected_cells", "Infected", samples$CellType)

# Filter to runs present in annotation
mqSCPdata_filtered <- mqSCPdata[mqSCPdata$Raw.file %in% samples$runCol, ]

# Create SCP object
scp <- readSCP(assayData     = mqSCPdata_filtered,
               colData       = samples,
               runCol        = "Raw.file",
               removeEmptyCols = TRUE)

### Data processing begins

# Replace 0 with NA
scp <- zeroIsNA(scp, i = names(scp))

# ---- Doublet inspection ----
plot_data <- samples %>% dplyr::filter(CellType %in% c("Mock", "Infected"))
summarise(plot_data, count = n(), .by = CP_CellCount)

panelCellCount <- ggplot(plot_data, aes(x = factor(CP_CellCount))) +
  geom_bar(fill = "steelblue") +
  labs(title = "Singlet / Multiplet distribution",
       x = "Isolated cells per well", y = "Frequency") +
  theme_classic(base_size = 16)

# Remove multiplets
cd       <- colData(scp)
multiplets <- cd$CellType %in% c("Mock", "Infected") & !(cd$CP_CellCount %in% 1)
scp      <- scp[, !multiplets, ]

# ---- Sample-to-carrier ratio ----
scp <- computeSCR(scp, i = names(scp), colvar = "CellType",
                  samplePattern = "Mock|Infected", carrierPattern = "Carrier",
                  sampleFUN = "mean", rowDataName = "MeanSCR")

pMinProc1 <- ggplot(as.data.frame(rowData(scp[[1]]))) +
  aes(x = MeanSCR) +
  geom_histogram(bins = 50, alpha = 0.8, fill = "grey", color = "black") +
  geom_vline(xintercept = c(1/100, 0.2), lty = c(2, 1),
             color = "red", linewidth = 1) +
  scale_x_log10(breaks = c(10, 1, 0.1, 0.01, 0.001)) +
  labs(x = expression(paste("Mean SCR (log"["10"], ")")), y = "Frequency") +
  theme_classic(base_size = 16)

pif <- ggplot(as.data.frame(rowData(scp[[1]]))) +
  aes(x = PIF) +
  geom_histogram(bins = 50, alpha = 0.8, fill = "grey", color = "black") +
 # geom_vline(xintercept = c(1/100, 0.2), lty = c(2, 1),
#             color = "red", linewidth = 1) +
#  scale_x_log10(breaks = c(10, 1, 0.1, 0.01, 0.001)) +
  labs(x = "Precursor Ion Fraction (PIF)", y = "Frequency") +
  theme_classic(base_size = 16)

# ---- Feature filtering ----
scp <- filterFeatures(
  scp, ~ Reverse != "+" &
    Potential.contaminant != "+" &
    !grepl("REV|CON", Leading.razor.protein) &
    !is.na(PIF) & PIF > 0.7 &
    dart_qval < 0.01 &
    !is.na(MeanSCR) & MeanSCR < 0.2
)

# ---- Cell-level QC metrics ----
scp <- countUniqueFeatures(scp, i = names(scp), groupBy = "Sequence",
                            colDataName = "NumberPeptides")

MedianIntensity <- lapply(experiments(scp), function(x) {
  out <- colMedians(log(assay(x)), na.rm = TRUE)
  names(out) <- colnames(x)
  out
})
names(MedianIntensity)          <- NULL
MedianIntensity                 <- unlist(MedianIntensity)
colData(scp)[names(MedianIntensity), "MedianIntensity"] <- MedianIntensity

scp <- medianCVperCell(scp, i = names(scp), groupBy = "Leading.razor.protein",
                        nobs = 3, na.rm = TRUE, colDataName = "MedianCV",
                        norm = "SCoPE2")

# QC plots (pMinProc2–4) -- kept for figure generation
pMinProc2 <- colData(scp) |> data.frame() |>
  ggplot() + aes(x = CellType, y = NumberPeptides, fill = CellType) +
  geom_rain() + scale_fill_viridis_d() +
  geom_hline(yintercept = 1400, color = "red", linetype = "dashed", linewidth = 1) +
  labs(x = "Cell Type", y = "Number of Peptides") +
  theme_classic(base_size = 16) + theme(legend.position = "none")
pMinProc2

pMinProc3 <- colData(scp) |> data.frame() |>
  ggplot() + aes(x = MedianIntensity, y = CellType, fill = CellType) +
  geom_violin(alpha = 0.7) +
  geom_vline(xintercept = c(6.0, 6.8), color = "red", linetype = "dashed", linewidth = 1) +
  scale_fill_viridis_d() +
  labs(x = "Median Reporter Ion Intensity", y = "Cell Type") +
  theme_classic(base_size = 16) + theme(legend.position = "none")
pMinProc3

pMinProc4 <- colData(scp) |> data.frame() |>
  ggplot() + aes(x = MedianCV, y = CellType, fill = CellType) +
  geom_violin(alpha = 0.7) +
  geom_vline(xintercept = 0.35, color = "red", linetype = "dashed", linewidth = 1) +
  scale_fill_viridis_d() +
  labs(x = "Median CV per Cell", y = "Cell Type") +
  theme_classic(base_size = 16) + theme(legend.position = "none")
pMinProc4

# ---- Apply cell QC thresholds ----
# Univariate rails relaxed from the original stringent set (CV<0.31, Int>6.25,
# nPep>1600). Removed cells were only marginally
# lower quality (100% pass reasonable bars) and slightly Infected-enriched, so
# the stringent rails were discarding recoverable infected cells. The residual
# low-quality "drift cloud" that survives these rails is removed separately by
# the learned-direction filter in SECTION 2 (below), not by tighter rails.
passQC <- !is.na(scp$MedianCV) & scp$MedianCV < 0.35 &
  scp$MedianIntensity > 6.0 & scp$MedianIntensity < 6.8 &
  scp$NumberPeptides > 1400 &
  grepl("Mock|Infected", scp$CellType)
scp <- subsetByColData(scp, passQC)

# Keep assays with ≥3 cells and ≥300 peptides
scp <- scp[, , dims(scp)[2, ] > 3 ]
scp <- scp[, , dims(scp)[1, ] > 300]

# ---- PSM → peptide aggregation ----
peptideAssays <- paste0("peptides_", names(scp))
scp <- aggregateFeatures(scp, i = names(scp), fcol = "Sequence",
                          name = peptideAssays, fun = colMedians, na.rm = TRUE)

# Majority-vote protein / gene name assignment
ppMap <- rbindRowData(scp, i = grep("^pep", names(scp))) %>%
  data.frame() %>%
  group_by(Sequence) %>%
  mutate(Gene.names          = names(sort(table(Gene.names),          decreasing = TRUE))[1],
         Leading.razor.protein = names(sort(table(Leading.razor.protein), decreasing = TRUE))[1]) %>%
  dplyr::select(Sequence, Gene.names, Leading.razor.protein) %>%
  dplyr::filter(!duplicated(Sequence, Gene.names))

consensus <- lapply(peptideAssays, function(i) {
  ind <- match(rowData(scp)[[i]]$Sequence, ppMap$Sequence)
  DataFrame(Gene.names            = ppMap$Gene.names[ind],
            Leading.razor.protein = ppMap$Leading.razor.protein[ind])
})
names(consensus)  <- peptideAssays
rowData(scp)      <- consensus

scp <- joinAssays(scp, i = peptideAssays, name = "peptides")

# ---- Map viral proteins ----
# 6 reviewed HCoV-229E accessions (same set used for Viral_signal_Q in SECTION 3):
#   P15423 Spike | P15130 Nucleocapsid | P15422 Membrane |
#   P19741 Envelope | P19739 NS4a | P0C6X1 pp1ab
hcov_229e_ids <- c("P15423", "P15130", "P15422", "P19741", "P19739", "P0C6X1")

proteinIds_clean <- sub(";.*", "", rowData(scp)[["peptides"]]$Leading.razor.protein)
geneName         <- rep(NA_character_, length(proteinIds_clean))

human_ids <- proteinIds_clean[!proteinIds_clean %in% hcov_229e_ids]
if (length(human_ids) > 0) {
  conv <- transcripts(EnsDb.Hsapiens.v86,
                      columns = c("uniprot_id", "gene_name"),
                      return.type = "data.frame",
                      filter = UniprotFilter(human_ids))
  geneName[!proteinIds_clean %in% hcov_229e_ids] <-
    conv$gene_name[match(human_ids, conv$uniprot_id)]
}
geneName[proteinIds_clean %in% hcov_229e_ids] <- "229E"
rowData(scp)[["peptides"]]$gene <- geneName

scp <- logTransform(scp, i = "peptides", name = "peptides_log")

# ============================================================
# DRIFT-CLOUD DETECTION (learned-direction, axis-invariant)
# ============================================================
# A residual low-quality population survives the univariate rails as a diffuse
# cloud in the upper-right of the APCA embedding (high MedianCV / low precision).
# It is a continuous tail, not a discrete cluster, so it cannot be isolated by
# clustering the QC-regressed APCA. Instead we:
#   (1) run a DETECTION fit + APCA on the post-rail cells,
#   (2) anchor a physical "badness" score  b = z(MedianCV) - z(MedianIntensity)
#       (robust z: median / MAD) whose SIGN is meaningful,
#   (3) regress b onto the current APCA1/APCA2 to learn the degradation
#       direction THIS run (tracks arbitrary PCA sign/rotation — a hardcoded
#       APCA1+APCA2 diagonal flips to the wrong corner under refit; the learned
#       direction is axis-invariant, Jaccard 1.00 across all sign/swap combos),
#   (4) project cells on that unit direction and cut the upper tail at
#       median + DRIFT_K * MAD.
# The flagged cells are removed; the main scplainer fit below is then the FINAL
# refit on the clean set. Under the relaxed QC rails the low-quality population
# is a right-skewed CONTINUUM rather than a detached cloud, so a single MAD-cut
# always leaves a soft tail (post-refit re-flag ~6% at K=2.5). K is therefore
# set to 2.0 to trim more of that tail in the one detect->remove->refit pass;
# a post-refit stability count is printed as a diagnostic (it is a soft-tail
# gradient measure here, not an expect-zero convergence check).
DRIFT_K <- 2.0

.detect_drift <- function(sce_det) {
  sce_det <- scpModelWorkflow(sce_det,
    formula = ~ 1 + MedianIntensity + quantCols + runCol + CellType,
    name = "drift_detect", verbose = FALSE)
  mn  <- scpModelNames(sce_det)[1]
  ca  <- scpComponentAnalysis(sce_det, ncomp = 10, method = "APCA",
                              effect = "CellType", name = mn)
  # Annotate exactly as the main flow does, so a `cell` key column exists and
  # APCA coordinates align 1:1 with colData QC metrics.
  cc  <- ca$bySample$APCA_CellType
  A   <- as.matrix(cc[, 1:2])                       # APCA1, APCA2 (this run)
  cells <- rownames(cc)
  cd  <- colData(sce_det)[cells, , drop = FALSE]    # rownames match cell IDs
  stopifnot(nrow(cd) == nrow(A), !anyNA(cd$MedianCV), !anyNA(cd$MedianIntensity))
  rz  <- function(x) (x - median(x, na.rm = TRUE)) / mad(x, na.rm = TRUE)
  badness <- rz(cd$MedianCV) - rz(cd$MedianIntensity)
  beta <- coef(lm(badness ~ A[, 1] + A[, 2]))[2:3]  # degradation direction
  u    <- beta / sqrt(sum(beta^2))                  # unit vector, sign anchored
  proj <- as.numeric(A %*% u)
  thr  <- median(proj) + DRIFT_K * mad(proj)
  list(flag_cells = cells[proj > thr], n = length(cells))
}

sce_det <- getWithColData(scp, "peptides_log")
det     <- .detect_drift(sce_det)
drift_cells <- det$flag_cells
cat(sprintf("\n[drift filter] detection fit on %d cells; flagged %d drift-cloud cells (%.1f%%)\n",
            det$n, length(drift_cells), 100 * length(drift_cells) / det$n))

# Remove flagged cells from the master object -> everything downstream is clean.
# Index by colData rownames (the same cell identifier passQC used), not the
# per-assay colnames() CharacterList.
keep_drift <- !(rownames(colData(scp)) %in% drift_cells)
scp <- subsetByColData(scp, keep_drift)
rm(sce_det)

# ---- Missing value reporting ----
reportMissingValues(scp, "peptides", by = scp$CellType)

ji <- jaccardIndex(scp, "peptides", by = scp$CellType)
pRep1 <- ggplot(ji) + aes(x = jaccard) +
  geom_histogram(alpha = 0.8, fill = "grey", color = "black") +
  facet_grid(~ by) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "Jaccard Index", y = "Frequency") +
  theme_classic(base_size = 16) + theme(panel.spacing.x = unit(2, "lines"))

csc <- cumulativeSensitivityCurve(scp, "peptides", by = scp$CellType,
                                   batch = scp$runCol, niters = 10, nsteps = 30)
predCSC <- predictSensitivity(csc, nSample = 1:45)
pRep2   <- ggplot(csc) + aes(x = SampleSize, y = Sensitivity, colour = by) +
  geom_point(size = 1) + geom_line(data = predCSC) +
  scale_color_viridis_d() +
  labs(x = "Number of runs", y = "Sensitivity (Cumulative Peptide IDs)",
       title = "Peptide sensitivity") +
  theme_classic(base_size = 16)
pRep1 <- pRep1 + labs(title = "Peptide overlap")

# Protein-level reporting
scp <- aggregateFeatures(scp, i = "peptides", fcol = "Leading.razor.protein",
                          name = "proteins", fun = colMedians, na.rm = TRUE)
ji_prot <- jaccardIndex(scp, "proteins", by = scp$CellType)
pRep3 <- ggplot(ji_prot) + aes(x = jaccard) +
  geom_histogram(alpha = 0.8, fill = "grey", color = "black") +
  facet_grid(~ by) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "Jaccard Index", y = "Frequency", title = "Protein overlap") +
  theme_classic(base_size = 16) + theme(panel.spacing.x = unit(2, "lines"))
csc_prot    <- cumulativeSensitivityCurve(scp, "proteins", by = scp$CellType,
                                           batch = scp$runCol, niters = 10, nsteps = 30)
predCSC_prot <- predictSensitivity(csc_prot, nSample = 1:45)
pRep4 <- ggplot(csc_prot) + aes(x = SampleSize, y = Sensitivity, colour = by) +
  geom_point(size = 1) + geom_line(data = predCSC_prot) +
  scale_color_viridis_d() +
  labs(x = "Number of runs", y = "Sensitivity (Cumulative Protein IDs)",
       title = "Protein sensitivity") +
  theme_classic(base_size = 16)

save_figure("FigS21",
       (pRep1 | pRep2) / (pRep3 | pRep4) + plot_annotation(tag_levels = "A"),
       width = 12, height = 8, dpi = 300)

# ---- scplainer linear model: CellType ----
sce <- getWithColData(scp, "peptides_log")
sce <- scpModelWorkflow(sce,
  formula = ~ 1 + MedianIntensity + quantCols + runCol + CellType,
  name    = "APCA_model",
  verbose = TRUE)

# Dynamically determine model name (robust across sessions and scp versions).
# scpModelWorkflow default is "model"; we pass "APCA_model" but verify.
model_name <- scpModelNames(sce)[1]
cat(sprintf("\nModel stored under name: '%s'\n", model_name))

scpModelFilterThreshold(sce) <- 2

pMinProc5 <- scpModelFilterPlot(sce) +
  theme_classic(base_size = 16) + scale_fill_viridis_d() +
  labs(title = NULL, x = "n/p ratio", y = "Frequency")
pMinProc5

vaRes <- scpVarianceAnalysis(sce, name = model_name)
vaRes <- scpAnnotateResults(vaRes, rowData(sce), by = "feature", by2 = "Sequence")
pMinProc6 <- scpVariancePlot(vaRes) +
  theme_classic(base_size = 16) + scale_fill_viridis_d() +
  theme(axis.ticks.x = element_blank())
pMinProc6

save_figure("FigS19",
       (pMinProc1 + pMinProc2) / (pMinProc3 + pMinProc4) / (pMinProc5 + pMinProc6) +
         plot_annotation(tag_levels = "A"),
       width = 12, height = 14, dpi = 300)

# ---- APCA (10 components, effect = CellType) ----
caRes     <- scpComponentAnalysis(sce, ncomp = 10, method = "APCA", effect = "CellType",
                                  name = model_name)
caResCells <- caRes$bySample
sce$cell  <- colnames(sce)
caResCells <- scpAnnotateResults(caResCells, colData(sce), by = "cell")
sce        <- addReducedDims(sce, caResCells)

proportion_variance <- metadata(caRes$bySample$APCA_CellType)$proportionVariance
pc1_label <- sprintf("APCA1 (%s)", scales::percent(proportion_variance[1], accuracy = 0.1))
pc2_label <- sprintf("APCA2 (%s)", scales::percent(proportion_variance[2], accuracy = 0.1))

# Store proportion variance as attribute on the reducedDim matrix so that
# 2_analysis_229E.R can retrieve correct axis labels after loading the RDS.
{
  tmp_rdim <- reducedDim(sce, "APCA_CellType")
  attr(tmp_rdim, "proportionVariance") <- proportion_variance
  reducedDim(sce, "APCA_CellType") <- tmp_rdim
  rm(tmp_rdim)
}

# ---- Drift-filter stability diagnostic ----
# Re-apply the learned-direction rule to the FINAL refit embedding. Because the
# heavy tail was already removed, this should flag ~0 cells (on a fixed
# embedding the rule converges 46 -> 3 -> 1 -> 0). A large count here would mean
# the refit re-introduced a drift population and the cut should be revisited.
{
  A_f  <- as.matrix(reducedDim(sce, "APCA_CellType")[, 1:2])
  rz_f <- function(x) (x - median(x, na.rm = TRUE)) / mad(x, na.rm = TRUE)
  bad_f <- rz_f(sce$MedianCV) - rz_f(sce$MedianIntensity)
  beta_f <- coef(lm(bad_f ~ A_f[, 1] + A_f[, 2]))[2:3]
  u_f    <- beta_f / sqrt(sum(beta_f^2))
  proj_f <- as.numeric(A_f %*% u_f)
  reflag <- sum(proj_f > median(proj_f) + DRIFT_K * mad(proj_f))
  cat(sprintf("[drift filter] post-refit stability: %d cells would be re-flagged (expect near 0)\n",
              reflag))
}

p1 <- plotReducedDim(sce, "APCA_CellType", colour_by = "CellType") +
  labs(x = pc1_label, y = pc2_label) + scale_color_viridis_d() + theme_classic(base_size = 16)
p2 <- plotReducedDim(sce, "APCA_CellType", colour_by = "MedianCV") +
  labs(x = pc1_label, y = pc2_label) + scale_fill_viridis_c() + theme_classic(base_size = 16)
p3 <- plotReducedDim(sce, "APCA_CellType", colour_by = "MedianIntensity") +
  labs(x = pc1_label, y = pc2_label) + scale_fill_viridis_c() + theme_classic(base_size = 16)
p4 <- plotReducedDim(sce, "APCA_CellType", colour_by = "NumberPeptides") +
  labs(x = pc1_label, y = pc2_label) + scale_fill_viridis_c() + theme_classic(base_size = 16)
p5 <- plotReducedDim(sce, "APCA_CellType", colour_by = "quantCols") +
  labs(title = "TMT Reporter", x = pc1_label, y = pc2_label) +
  scale_color_viridis_d() + theme_classic(base_size = 16) + theme(legend.position = "none")
p6 <- plotReducedDim(sce, "APCA_CellType", colour_by = "runCol") +
  labs(title = "Raw file", x = pc1_label, y = pc2_label) +
  scale_color_viridis_d() + theme_classic(base_size = 16) + theme(legend.position = "none")
p7 <- plotReducedDim(sce, "APCA_CellType", colour_by = "Diameter") +
  labs(title = "Cell Diameter", x = pc1_label, y = pc2_label) +
  scale_fill_viridis_c() + theme_classic(base_size = 16)
p8 <- plotReducedDim(sce, "APCA_CellType", colour_by = "Elongation") +
  labs(title = "Cell Elongation", x = pc1_label, y = pc2_label) +
  scale_fill_viridis_c() + theme_classic(base_size = 16)
p0 <- ggplot(data.frame(
    Component = seq_along(proportion_variance),
    Variance  = as.numeric(proportion_variance)),
  aes(x = Component, y = Variance)) +
  geom_line(color = "skyblue", linewidth = 1) + geom_point(color = "steelblue", size = 3) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_x_continuous(breaks = seq_along(proportion_variance)) +
  labs(x = "Component", y = "Variance Explained") + theme_classic(base_size = 16)

save_figure("FigS20",
       (p1 | p2) / (p3 | p4) / (p5 | p6) / (p7 | p8) / p0 +
         plot_annotation(tag_levels = "A"),
       width = 10, height = 18, dpi = 300)

# ---- 2b. CellType DA — extract before batch correction removes the term ----
cat("\n=== CellType differential analysis (Infected vs Mock) ===\n")
da_CT <- scpDifferentialAnalysis(sce,
  contrasts = list(c("CellType", "Infected", "Mock")),
  name      = model_name)
da_CT <- scpAnnotateResults(da_CT, rowData(sce), by = "feature", by2 = "Sequence")
ct_df <- as.data.frame(da_CT[[1]])

n_pep_per_prot <- ct_df %>%
  dplyr::filter(!is.na(Leading.razor.protein)) %>%
  dplyr::group_by(Leading.razor.protein) %>%
  dplyr::summarise(n_pep = dplyr::n(), .groups = "drop")

scp_prot_CT <- ct_df %>%
  dplyr::filter(!is.na(padj), !is.na(Leading.razor.protein)) %>%
  dplyr::group_by(Leading.razor.protein) %>%
  dplyr::slice_min(padj, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(n_pep_per_prot, by = "Leading.razor.protein") %>%
  dplyr::rename(logFC_SCP = Estimate, padj_SCP = padj)

cat(sprintf("CellType DA: %d proteins; %d sig (padj<0.05, |logFC|>0.5)\n",
            nrow(scp_prot_CT),
            sum(!is.na(scp_prot_CT$padj_SCP) & scp_prot_CT$padj_SCP < 0.05 &
                abs(scp_prot_CT$logFC_SCP) > 0.5)))

save_object("coefs_229E", scp_prot_CT)

# ============================================================
# SECTION 3: BATCH CORRECTION → VIRAL SIGNAL → CELL CLASSIFICATION
#
# Order:
#   1. scpKeepEffect() extracts corrected assay (removes run/channel/MI effects)
#   2. Viral signal Q computed from corrected viral peptide rows
#   3. High/VHigh threshold → identify discriminative peptides
#   4. Discriminative peptide detection → Bystander vs Early discrimination
#   5. Final 6-class vector stored in colData
#   6. APCA reducedDims (computed on model above) copied into corrected SCE
# ============================================================

# ---- 3a. Extract batch-corrected assay ----
cat("\n===  Extracting batch-corrected assay (scpKeepEffect) ===\n")
cat("Keeps: global mean + CellType effect + residuals\n")
cat("Removes: runCol, quantCols, MedianIntensity batch effects\n\n")

sce_corr <- scpKeepEffect(sce,
  effects   = "CellType",
  intercept = TRUE,
  name      = model_name)   # uses the dynamically detected model name

mat_corr <- assay(sce_corr)
rd_corr  <- as.data.frame(rowData(sce_corr))
ct_orig  <- as.character(colData(sce_corr)$CellType)  # "Mock" | "Infected"

cat(sprintf("Corrected assay: %d peptides × %d cells  |  NA fraction: %.1f%%\n",
            nrow(mat_corr), ncol(mat_corr),
            100 * mean(is.na(mat_corr))))

mock_idx <- which(ct_orig == "Mock")
inf_idx  <- which(ct_orig != "Mock")

# ---- 3b. Viral signal Q on corrected assay ----
viral_acc <- c("P15423", "P15130", "P15422", "P19741", "P19739", "P0C6X1")
v_rows    <- which(grepl(paste(viral_acc, collapse = "|"), rd_corr$Leading.razor.protein))
cat(sprintf("Viral peptide rows in corrected assay: %d\n", length(v_rows)))

vs_Q_corr <- apply(mat_corr[v_rows, , drop = FALSE], 2, median, na.rm = TRUE)
vs_Q_corr[is.nan(vs_Q_corr)] <- 0

vs_inf    <- vs_Q_corr[inf_idx]
mock_Q95  <- quantile(vs_Q_corr[mock_idx], 0.95, na.rm = TRUE)
q80       <- quantile(vs_inf[vs_inf > mock_Q95], 0.80, na.rm = TRUE)
q95       <- quantile(vs_inf[vs_inf > mock_Q95], 0.95, na.rm = TRUE)

cat(sprintf("Thresholds — mock Q95: %.3f  |  inf Q80: %.3f  |  inf Q95: %.3f\n",
            mock_Q95, q80, q95))

# ---- 3c. Discriminative peptides: SNR (HV vs Mock) >= 1.0 ----
hv_idx     <- inf_idx[vs_inf >= q80]   # High + Very high cells
mean_hv    <- rowMeans(mat_corr[v_rows, hv_idx,   drop = FALSE], na.rm = TRUE)
mean_mock  <- rowMeans(mat_corr[v_rows, mock_idx,  drop = FALSE], na.rm = TRUE)
snr_hv     <- mean_hv - mean_mock
disc_rows  <- v_rows[!is.na(snr_hv) & snr_hv >= 1.0]
cat(sprintf("Discriminative peptides (corrected SNR >= 1.0): %d\n", length(disc_rows)))

# Per-peptide mock Q95 for Bystander/Early discrimination
per_pep_mock_q95 <- apply(
  mat_corr[disc_rows, mock_idx, drop = FALSE], 1,
  function(x) quantile(x, 0.95, na.rm = TRUE)
)

# ---- 3d. Classify all infected-plate cells ----
n_det_above <- vapply(seq_along(inf_idx), function(j) {
  vals <- mat_corr[disc_rows, inf_idx[j]]
  sum(!is.na(vals) & vals > per_pep_mock_q95, na.rm = TRUE)
}, integer(1L))

class_order <- c("Mock", "Bystander", "Early", "Low", "High", "Very high")

cc_corr <- character(ncol(sce_corr))
cc_corr[mock_idx] <- "Mock"
cc_corr[inf_idx]  <- dplyr::case_when(
  vs_inf >= q95       ~ "Very high",
  vs_inf >= q80       ~ "High",
  vs_inf >= mock_Q95  ~ "Low",
  n_det_above >= 1    ~ "Early",
  TRUE                ~ "Bystander"
)

cat("\n=== Corrected cell class counts ===\n")
print(table(factor(cc_corr, levels = class_order)))

# ---- 3e. Store in colData ----
colData(sce_corr)$CellClass_corr      <- factor(cc_corr, levels = class_order)
colData(sce_corr)$Viral_signal_corr   <- vs_Q_corr
colData(sce_corr)$disc_pep_n          <- as.integer(c(rep(NA, length(mock_idx)), n_det_above)[
  order(c(mock_idx, inf_idx))])

# ---- 3f. Copy APCA reducedDims from model-fitted SCE ----
# The APCA_CellType dims were computed on the scplainer model above —
# carry them into the corrected SCE so downstream scripts can use them.
reducedDims(sce_corr) <- reducedDims(sce)

# ---- 3g. Save ----
save_object("sce_229E", sce_corr)
cat("\nSaved sce_229E_processed.rds\n")
cat(sprintf("  %d cells  |  %d modelled peptides  |  APCA_CellType dims: %s\n",
            ncol(sce_corr), nrow(sce_corr),
            paste(dim(reducedDim(sce_corr, "APCA_CellType")), collapse = " x ")))
