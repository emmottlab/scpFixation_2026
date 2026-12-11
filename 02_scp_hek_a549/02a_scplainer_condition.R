# 02a_scplainer_condition.R
#
# Single-cell proteomics of chemically fixed cells
# SUPPLEMENTARY FIGURES S5-S16 — per-condition scplainer processing (HEK/A549)
#
# Replaces the four near-identical scripts 1_scplainer_HEKA549_<cond>.R, which
# differed in only 28 of 357 lines: a header and eight parameters, of which
# four were substantive (the per-condition QC thresholds). Those now live in
# QC_HEKA549 in config.R, and the body below runs once per condition.
#
# For each of Unfixed, Formaldehyde, Methanol and FA_Methanol this produces
# the three reporting figures and the modelled SingleCellExperiment that the
# main figures are built from:
#
#   Unfixed       -> FigS05 (filtering), FigS06 (PCA), FigS07 (sensitivity), sce_U
#   Formaldehyde  -> FigS08,             FigS09,       FigS10,               sce_F
#   Methanol      -> FigS11,             FigS12,       FigS13,               sce_M
#   FA_Methanol   -> FigS14,             FigS15,       FigS16,               sce_FM
#
# Inputs:  DART-ID ev_updated.txt per condition, scpAnnotator annotation
#          (with cellenONE Diameter/Elongation added by 00a).
# Outputs: see the registry in config.R.

# ============================================================
# LIBRARIES
# ============================================================
library(scp)
library(ggplot2)
library(dplyr)
library(scpImaging)
library(scales)
library(ggrain)
library(patchwork)
library(scater)
library(viridis)
library(tidyr)
library(tibble)
library(broom)
library(ggrepel)
library(matrixStats)
library(Cairo)

# ============================================================
# PER-CONDITION PIPELINE
# ============================================================
# The whole analysis for one fixation condition. Parameters come from the
# QC_HEKA549 row for that condition; everything else is identical across the
# four, which is the reason this is one function and not four scripts.

run_condition <- function(condition) {

  qc <- QC_HEKA549[QC_HEKA549$condition == condition, ]
  stopifnot(nrow(qc) == 1L)

  CONDITION_CODE  <- CONDITION_CODES[[condition]]
  CONDITION_NAME  <- condition
  DART_PATH       <- file.path(DIR_DATA, "scpFix_DART-ID/Dart_ID_Hek_A549",
                               qc$dart_dir, "ev_updated.txt")
  THRESH_PEPTIDES <- qc$peptides   # gap between failed wells and the main cluster (panel B)
  THRESH_CV       <- qc$cv         # p85 of the median-CV distribution (panel D)
  THRESH_INT_LO   <- qc$int_lo     # p10 of the intensity distribution (panel C)
  THRESH_INT_HI   <- qc$int_hi     # p99.5 of the intensity distribution (panel C)

  # SCR_UPPER is a shared constant from config.R, not a per-condition one, but
  # it must be bound HERE rather than inherited. filterFeatures() checks the
  # variables in its formula against the rowData columns plus
  # ls(environment(formula)), and ls() is non-recursive: it sees only this
  # frame's own bindings, not config.R's. Ordinary lexical scoping would find
  # SCR_UPPER, but that check does not use ordinary scoping, so without this
  # line it is reported as a missing rowData column. In the original four
  # scripts the formula sat at top level, where the constant was already in
  # the formula's own environment.
  SCR_UPPER       <- get("SCR_UPPER")

  # Registry ids for this condition's three figures and its saved object.
  FIG_FILTERING   <- qc$fig_filtering
  FIG_PCA         <- qc$fig_pca
  FIG_SENSITIVITY <- qc$fig_sensitivity
  OBJ_SCE         <- qc$obj_sce

  message("\n--- ", condition, " (", CONDITION_CODE, ") ---")

  # ============================================================
  # SECTION 1: DATA LOADING & MINIMAL PROCESSING
  # ============================================================

  # Load annotation (all conditions)
  samples <- read.csv(PATH_ANNOT_HEKA549)

  # Load DART-ID processed MaxQuant data for this condition
  mqSCPdata <- read.delim(DART_PATH, sep = "\t")

  # Tidy column names
  colnames(samples)[colnames(samples) == "RawFileName"] <- "runCol"
  colnames(samples)[colnames(samples) == "Channel"]     <- "quantCols"

  samples <- samples %>%
    mutate(num = as.numeric(sub(".*\\.", "", quantCols))) %>%
    arrange(runCol, num) %>%
    dplyr::select(-num)

  # Subset annotation to this condition only
  samples <- samples %>%
    dplyr::filter(FixationMethod == CONDITION_CODE | is.na(FixationMethod))

  # Filter MQ data to runs present in annotation
  mqSCPdata_filtered <- mqSCPdata[mqSCPdata$Raw.file %in% samples$runCol, ]

  # Create SCP object
  scp <- readSCP(assayData       = mqSCPdata_filtered,
                 colData         = samples,
                 runCol          = "Raw.file",
                 removeEmptyCols = TRUE)

  # Replace 0 with NA
  scp <- zeroIsNA(scp, i = names(scp))

  # ---- Doublet inspection ----
  plot_data <- as.data.frame(colData(scp)) %>%
    dplyr::filter(CellType %in% c("A549", "Hek"))
  summarise(plot_data, count = n(), .by = CP_CellCount)

  panelCellCount <- ggplot(plot_data, aes(x = factor(CP_CellCount))) +
    geom_bar(fill = "steelblue") +
    labs(title = paste("Singlet / Multiplet distribution —", CONDITION_NAME),
         x = "Isolated cells per well", y = "Frequency") +
    theme_classic(base_size = 16)

  # Remove multiplets
  cd         <- colData(scp)
  multiplets <- cd$CellType %in% c("A549", "Hek") & !(cd$CP_CellCount %in% 1)
  scp        <- scp[, !multiplets, ]

  # ---- Sample-to-carrier ratio ----
  scp <- computeSCR(scp, i = names(scp), colvar = "CellType",
                    samplePattern = "A549|Hek", carrierPattern = "Carrier",
                    sampleFUN = "mean", rowDataName = "MeanSCR")

  pMinProc1 <- ggplot(as.data.frame(rowData(scp[[1]]))) +
    aes(x = MeanSCR) +
    geom_histogram(bins = 50, alpha = 0.8, fill = "grey", color = "black") +
    geom_vline(xintercept = c(1/100, SCR_UPPER), lty = c(2, 1),
               color = "red", linewidth = 1) +
    scale_x_log10(breaks = c(10, 1, 0.1, 0.01, 0.001)) +
    labs(x = expression(paste("Mean SCR (log"["10"], ")")), y = "Frequency") +
    theme_classic(base_size = 16)

  # ---- Feature filtering ----
  scp <- filterFeatures(
    scp, ~ Reverse != "+" &
      Potential.contaminant != "+" &
      !grepl("REV|CON", Leading.razor.protein) &
      !is.na(PIF) & PIF > 0.7 &  # PIF >0.7; Stephen uses 0.6 but 0.7 reduces co-fragmentation interference
      dart_qval < 0.01 &
      !is.na(MeanSCR) & MeanSCR < SCR_UPPER
  )

  # ---- Cell-level QC metrics ----
  scp <- countUniqueFeatures(scp, i = names(scp), groupBy = "Sequence",
                              colDataName = "NumberPeptides")

  MedianIntensity <- lapply(experiments(scp), function(x) {
    out <- colMedians(log(assay(x)), na.rm = TRUE)
    names(out) <- colnames(x)
    out
  })
  names(MedianIntensity) <- NULL
  MedianIntensity        <- unlist(MedianIntensity)
  colData(scp)[names(MedianIntensity), "MedianIntensity"] <- MedianIntensity

  scp <- medianCVperCell(scp, i = names(scp), groupBy = "Leading.razor.protein",
                          nobs = 3, na.rm = TRUE, colDataName = "MedianCV",
                          norm = "SCoPE2")

  # QC plots (pMinProc2-4)
  pMinProc2 <- colData(scp) |> data.frame() |>
    dplyr::filter(CellType %in% c("A549", "Hek")) |>
    ggplot() + aes(x = CellType, y = NumberPeptides, fill = CellType) +
    geom_rain() + scale_fill_viridis_d() +
    geom_hline(yintercept = THRESH_PEPTIDES, color = "red", linetype = "dashed", linewidth = 1) +
    labs(x = "Cell Type", y = "Number of Peptides") +
    theme_classic(base_size = 16) + theme(legend.position = "none")

  pMinProc3 <- colData(scp) |> data.frame() |>
    dplyr::filter(CellType %in% c("A549", "Hek")) |>
    ggplot() + aes(x = MedianIntensity, y = CellType, fill = CellType) +
    geom_violin(alpha = 0.7) +
    geom_vline(xintercept = c(THRESH_INT_LO, THRESH_INT_HI),
               color = "red", linetype = "dashed", linewidth = 1) +
    scale_fill_viridis_d() +
    labs(x = "Median Reporter Ion Intensity", y = "Cell Type") +
    theme_classic(base_size = 16) + theme(legend.position = "none")

  pMinProc4 <- colData(scp) |> data.frame() |>
    dplyr::filter(CellType %in% c("A549", "Hek")) |>
    ggplot() + aes(x = MedianCV, y = CellType, fill = CellType) +
    geom_violin(alpha = 0.7) +
    geom_vline(xintercept = THRESH_CV, color = "red", linetype = "dashed", linewidth = 1) +
    scale_fill_viridis_d() +
    labs(x = "Median CV per Cell", y = "Cell Type") +
    theme_classic(base_size = 16) + theme(legend.position = "none")

  # ---- Apply cell QC thresholds ----
  passQC <- !is.na(scp$MedianCV)           & scp$MedianCV < THRESH_CV           &
            scp$MedianIntensity > THRESH_INT_LO & scp$MedianIntensity < THRESH_INT_HI &
            scp$NumberPeptides > THRESH_PEPTIDES &
            grepl("A549|Hek", scp$CellType)
  scp <- subsetByColData(scp, passQC)

  # Keep assays with >= 4 cells and >= 300 peptides
  scp <- scp[, , dims(scp)[2, ] > 3]
  scp <- scp[, , dims(scp)[1, ] > 300]

  # ---- PSM -> peptide aggregation ----
  peptideAssays <- paste0("peptides_", names(scp))
  scp <- aggregateFeatures(scp, i = names(scp), fcol = "Sequence",
                            name = peptideAssays, fun = colMedians, na.rm = TRUE)

  # Majority-vote protein / gene name assignment
  ppMap <- rbindRowData(scp, i = grep("^pep", names(scp))) %>%
    data.frame() %>%
    group_by(Sequence) %>%
    mutate(
      Gene.names            = names(sort(table(Gene.names),            decreasing = TRUE))[1],
      Leading.razor.protein = names(sort(table(Leading.razor.protein), decreasing = TRUE))[1]
    ) %>%
    dplyr::select(Sequence, Gene.names, Leading.razor.protein) %>%
    dplyr::filter(!duplicated(Sequence))

  consensus <- lapply(peptideAssays, function(i) {
    ind <- match(rowData(scp)[[i]]$Sequence, ppMap$Sequence)
    DataFrame(Gene.names            = ppMap$Gene.names[ind],
              Leading.razor.protein = ppMap$Leading.razor.protein[ind])
  })
  names(consensus) <- peptideAssays
  rowData(scp)     <- consensus

  scp <- joinAssays(scp, i = peptideAssays, name = "peptides")
  scp <- logTransform(scp, i = "peptides", name = "peptides_log")

  # ---- Missing value reporting — peptide level ----
  reportMissingValues(scp, "peptides", by = scp$CellType)

  ji <- jaccardIndex(scp, "peptides", by = scp$CellType)
  pRep1 <- ggplot(ji) + aes(x = jaccard) +
    geom_histogram(alpha = 0.8, fill = "grey", color = "black") +
    facet_grid(~ by) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    labs(x = "Jaccard Index", y = "Frequency", title = "Peptide overlap") +
    theme_classic(base_size = 16) + theme(panel.spacing.x = unit(2, "lines"))

  csc     <- cumulativeSensitivityCurve(scp, "peptides", by = scp$CellType,
                                         batch = scp$runCol, niters = 10, nsteps = 30)
  predCSC <- predictSensitivity(csc, nSample = 1:45)
  pRep2   <- ggplot(csc) + aes(x = SampleSize, y = Sensitivity, colour = by) +
    geom_point(size = 1) + geom_line(data = predCSC) +
    scale_color_viridis_d() +
    labs(x = "Number of runs", y = "Sensitivity (Cumulative Peptide IDs)",
         title = "Peptide sensitivity") +
    theme_classic(base_size = 16)

  # ---- Protein aggregation ----
  scp <- aggregateFeatures(scp, i = "peptides", fcol = "Leading.razor.protein",
                            name = "proteins", fun = colMedians, na.rm = TRUE)

  ji_prot <- jaccardIndex(scp, "proteins", by = scp$CellType)
  pRep3 <- ggplot(ji_prot) + aes(x = jaccard) +
    geom_histogram(alpha = 0.8, fill = "grey", color = "black") +
    facet_grid(~ by) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    labs(x = "Jaccard Index", y = "Frequency", title = "Protein overlap") +
    theme_classic(base_size = 16) + theme(panel.spacing.x = unit(2, "lines"))

  csc_prot     <- cumulativeSensitivityCurve(scp, "proteins", by = scp$CellType,
                                              batch = scp$runCol, niters = 10, nsteps = 30)
  predCSC_prot <- predictSensitivity(csc_prot, nSample = 1:45)
  pRep4 <- ggplot(csc_prot) + aes(x = SampleSize, y = Sensitivity, colour = by) +
    geom_point(size = 1) + geom_line(data = predCSC_prot) +
    scale_color_viridis_d() +
    labs(x = "Number of runs", y = "Sensitivity (Cumulative Protein IDs)",
         title = "Protein sensitivity") +
    theme_classic(base_size = 16)

  save_figure(FIG_SENSITIVITY,
              (pRep1 | pRep2) / (pRep3 | pRep4) + plot_annotation(tag_levels = "A"),
              width = 12, height = 8)

  # ---- scplainer linear model ----
  sce <- getWithColData(scp, "peptides_log")
  sce <- scpModelWorkflow(sce,
    formula = ~ 1 + MedianIntensity + quantCols + runCol + CellType)

  scpModelFilterThreshold(sce) <- 2

  pMinProc5 <- scpModelFilterPlot(sce) +
    theme_classic(base_size = 16) + scale_fill_viridis_d() +
    labs(title = NULL, x = "n/p ratio", y = "Frequency")

  vaRes <- tryCatch(
    scpVarianceAnalysis(sce),
    error = function(e) {
      message("scpVarianceAnalysis failed: ", conditionMessage(e))
      NULL
    }
  )
  if (!is.null(vaRes)) {
    vaRes <- scpAnnotateResults(vaRes, rowData(sce), by = "feature", by2 = "Sequence")
    pMinProc6 <- scpVariancePlot(vaRes) +
      theme_classic(base_size = 16) + scale_fill_viridis_d() +
      theme(axis.ticks.x = element_blank())
  } else {
    pMinProc6 <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, size = 5,
               label = "Variance analysis unavailable\n(sparse data post-QC)") +
      theme_void(base_size = 16)
  }

  save_figure(FIG_FILTERING,
              (pMinProc1 + pMinProc2) / (pMinProc3 + pMinProc4) / (pMinProc5 + pMinProc6) +
                plot_annotation(tag_levels = "A"),
              width = 12, height = 14)

  # ---- APCA (up to 10 components, effect = CellType) ----
  ncomp_max <- max(2L, min(10L, nrow(sce) - 1L, ncol(sce) - 1L))
  caRes <- tryCatch(
    scpComponentAnalysis(sce, ncomp = ncomp_max, method = "APCA", effect = "CellType"),
    error = function(e) {
      message("scpComponentAnalysis failed: ", conditionMessage(e))
      NULL
    }
  )

  apca_placeholder <- function(label = "APCA unavailable\n(sparse data post-QC)") {
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, size = 5, label = label) +
      theme_void(base_size = 16)
  }

  if (!is.null(caRes)) {
    caResCells <- caRes$bySample
    sce$cell   <- colnames(sce)
    caResCells <- scpAnnotateResults(caResCells, colData(sce), by = "cell")
    sce        <- addReducedDims(sce, caResCells)

    proportion_variance <- metadata(caRes$bySample$APCA_CellType)$proportionVariance
    pc1_label <- sprintf("PC1 (%s)", scales::percent(proportion_variance[1], accuracy = 0.1))
    pc2_label <- sprintf("PC2 (%s)", scales::percent(proportion_variance[2], accuracy = 0.1))

    p1 <- plotReducedDim(sce, "APCA_CellType", colour_by = "CellType") +
      labs(x = pc1_label, y = pc2_label) +
      scale_color_viridis_d() + theme_classic(base_size = 16)
    p2 <- plotReducedDim(sce, "APCA_CellType", colour_by = "MedianCV") +
      labs(x = pc1_label, y = pc2_label) +
      scale_fill_viridis_c() + theme_classic(base_size = 16)
    p3 <- plotReducedDim(sce, "APCA_CellType", colour_by = "MedianIntensity") +
      labs(x = pc1_label, y = pc2_label) +
      scale_fill_viridis_c() + theme_classic(base_size = 16)
    p4 <- plotReducedDim(sce, "APCA_CellType", colour_by = "NumberPeptides") +
      labs(x = pc1_label, y = pc2_label) +
      scale_fill_viridis_c() + theme_classic(base_size = 16)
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
    p0 <- ggplot(
      data.frame(Component = seq_along(proportion_variance),
                 Variance  = as.numeric(proportion_variance)),
      aes(x = Component, y = Variance)) +
      geom_line(color = "skyblue", linewidth = 1) +
      geom_point(color = "steelblue", size = 3) +
      scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
      scale_x_continuous(breaks = seq_along(proportion_variance)) +
      labs(x = "Component", y = "Variance Explained") +
      theme_classic(base_size = 16)
  } else {
    p0 <- p1 <- p2 <- p3 <- p4 <- p5 <- p6 <- p7 <- p8 <- apca_placeholder()
  }

  save_figure(FIG_PCA,
              (p1 | p2) / (p3 | p4) / (p5 | p6) / (p7 | p8) / p0 +
                plot_annotation(tag_levels = "A"),
              width = 10, height = 18)

  # ---- Save RDS checkpoint ----
  save_object(OBJ_SCE, sce)
  # save_object() reports the path it wrote; RDS_OUT no longer exists.

  invisible(sce)
}

# ============================================================
# RUN ALL FOUR CONDITIONS
# ============================================================
for (cond in CONDITIONS) run_condition(cond)
