# config.R
#
# Single-cell proteomics of chemically fixed cells — shared configuration file.
#
# Every constant that appears in more than one script lives here, so a
# threshold is changed in a single location

# ============================================================
# SECTION 1: PATHS
# ============================================================
# All paths are relative to the repository root. Raw inputs are large and
# are not tracked in git; see README.md for where to obtain them (PRIDE
# PXD078889 for HEK/A549, PXD079135 for HCoV-229E).

DIR_DATA    <- "data"       # raw and externally-supplied inputs
DIR_OBJECTS <- "objects"    # intermediate .rds written by the pipeline
DIR_FIGURES <- "figures"    # manuscript figures, named by figure number
DIR_TABLES  <- "tables"     # exported .csv

# Raw input locations (unchanged from the original analysis)
PATH_ANNOT_HEKA549 <- file.path(DIR_DATA, "scpFix_scpAnnotator/SCPannotator_Hek_a549/scp_sample_annotation_updated.csv")
PATH_ANNOT_229E    <- file.path(DIR_DATA, "scpFix_scpAnnotator/SCPannotator_229E/scp_sample_annotation_updated.csv")
PATH_DART_229E     <- file.path(DIR_DATA, "scpFix_DART-ID/Dart_id_HCoV_229E/229E_versene/ev_updated.txt")
PATH_FASTA         <- file.path(DIR_DATA, "2024-01-10-decoys-contam-Human_ONLYsp.fasta")
PATH_STRUCT_CACHE  <- file.path(DIR_OBJECTS, "structural_data_cache.rds")

# Raw data directories. In the original tree these were addressed relative to
# whichever folder a script happened to run from; here every path is anchored
# to DIR_DATA so all scripts run from the repository root.
DIR_DIA       <- file.path(DIR_DATA, "newHEKA549DIA")                              # Spectronaut directDIA reports
DIR_OPEN      <- file.path(DIR_DATA, "Bulk_HEKA549", "Open_search", "label_free_DDA")  # FragPipe open search
DIR_BULK229E  <- file.path(DIR_DATA, "Bulk")                                       # bulk 229E inputs
DIR_DART_HEK  <- file.path(DIR_DATA, "scpFix_DART-ID", "Dart_ID_Hek_A549")
DIR_ACCESS    <- file.path(DIR_DATA, "Accessability")

# scpAnnotator input tables (read by stage 00; the *_updated.csv files that
# the rest of the pipeline reads are written by 00a / 00b).
PATH_ANNOT_TABLE_HEKA549 <- file.path(DIR_DATA, "scpFix_scpAnnotator/SCPannotator_Hek_a549/scp_sample_annotation_table.csv")
PATH_ANNOT_TABLE_229E    <- file.path(DIR_DATA, "scpFix_scpAnnotator/SCPannotator_229E/scp_sample_annotation_table.csv")
PATH_CELLPROF_HEKA549    <- file.path(DIR_DATA, "scpFix_cellenONEfiles/CellenONE_files_Hek_a549/CellprofilerOutput/ImageAttributesCellMask.csv")
PATH_CELLPROF_229E       <- file.path(DIR_DATA, "scpFix_cellenONEfiles/CellenONE_files_229E/CellprofilerOutput/ImageAttributesCellMask.csv")

# cellenONE image directories used by stage 00. scpImaging reads scpImg_Initial
# and writes the cropped / mask / overlay folders alongside it.
DIR_CELLENONE_HEKA549 <- file.path(DIR_DATA, "scpFix_cellenONEfiles", "CellenONE_files_Hek_a549")
DIR_CELLENONE_229E    <- file.path(DIR_DATA, "scpFix_cellenONEfiles", "CellenONE_files_229E")

# Source CSVs for the AlphaFold structural cache (00c). These are a one-off
# external delivery, not part of the PRIDE deposition, and are not
# redistributed with this repository; 00c only runs when BUILD_CACHE is TRUE,
# and the cached .rds it produces is what the rest of the pipeline consumes.
DIR_STRUCT_CSVS <- file.path(DIR_DATA, "ProteinAccessability_CSVs")

# ============================================================
# SECTION 2: EXPERIMENTAL DESIGN
# ============================================================
# Fixation conditions, in the order used throughout the manuscript.
CONDITIONS      <- c("Unfixed", "Formaldehyde", "Methanol", "FA_Methanol")
CONDITION_CODES <- c(Unfixed = "U", Formaldehyde = "F", Methanol = "M", FA_Methanol = "FM")

# Condition palette — the four viridis discrete values, written out rather than
# called, so config.R sources without any package attached and the palette
# cannot shift under a viridisLite update. Equals viridisLite::viridis(4)
# (checked against viridisLite 0.4.3).
CONDITION_COLS <- setNames(c("#440154FF", "#31688EFF", "#35B779FF", "#FDE725FF"),
                           CONDITIONS)

# The six reviewed HCoV-229E UniProt accessions. Used for viral signal in the
# single-cell arm and for the viral rows of the bulk 229E analysis.
VIRAL_ACCESSIONS <- c(
  "P15423",  # Spike (S)
  "P15130",  # Nucleocapsid (N)
  "P15422",  # Membrane (M)
  "P19741",  # Envelope (E)
  "P19739",  # ns4a
  "P0C6X1"   # ORF1ab polyprotein (pp1ab)
)

# ============================================================
# SECTION 3: QUALITY CONTROL RAILS
# ============================================================
# Univariate rails applied to PSMs before aggregation. Shared by both arms.
PIF_MIN     <- 0.7    # precursor ion fraction; 0.7 rather than 0.6 to reduce co-fragmentation interference
DART_QVAL   <- 0.01   # DART-ID spectral q-value
SCR_UPPER   <- 0.1    # single-cell-to-carrier ratio ceiling; SCP literature standard (Leduc et al. 2022)

# Per-condition cell-level rails for the HEK/A549 arm. These are the only
# values that genuinely differ between conditions, which is why the four
# per-condition scripts collapse into one parameterised script (02a).
#   peptides  : gap between failed wells and the main cluster (panel B)
#   cv        : p85 of the median-CV distribution — trims the high-variance tail (panel D)
#   int_lo/hi : p10 and p99.5 of the intensity distribution (panel C)
QC_HEKA549 <- data.frame(
  condition = CONDITIONS,
  peptides  = c(  750,    700,    700,    800 ),
  cv        = c(0.332,  0.336,  0.334,  0.342 ),
  int_lo    = c( 5.87,   5.91,   5.82,   6.03 ),
  int_hi    = c( 6.68,   6.86,   6.69,   7.09 ),
  dart_dir  = c("Fixation_unfixed", "Fixation_formaldehyde",
                "Fixation_methanol", "Fixation_formaldehyde_and_methanol"),
  # Registry ids for the three reporting figures and the saved object that
  # each condition produces (see SECTION 6).
  fig_filtering   = c("FigS05", "FigS08", "FigS11", "FigS14"),
  fig_pca         = c("FigS06", "FigS09", "FigS12", "FigS15"),
  fig_sensitivity = c("FigS07", "FigS10", "FigS13", "FigS16"),
  obj_sce         = c("sce_U",  "sce_F",  "sce_M",  "sce_FM"),
  stringsAsFactors = FALSE
)

# Cell-level rails for the 229E arm. 
QC_229E <- list(
  scr_upper = 0.2,
  cv_max    = 0.35,
  int_lo    = 6.0,
  int_hi    = 6.8,
  pep_min   = 1400,
  drift_k   = 2.0    # MAD multiplier for the drift-cloud cut
)

# ============================================================
# SECTION 4: MODELLING
# ============================================================
# scplainer linear model. The same formula is used for both arms; CellType
# is Infected/Mock in the 229E arm and A549/HEK in the HEK/A549 arm.
MODEL_FORMULA   <- ~ 1 + MedianIntensity + quantCols + runCol + CellType
MODEL_NAME      <- "APCA_model"
NP_THRESHOLD    <- 2      # n/p ratio for feature selection (scpModelFilterThreshold)

# Differential abundance significance, applied identically in both arms.
PADJ_CUTOFF <- 0.05
LFC_CUTOFF  <- 0.5

# ============================================================
# SECTION 5: 229E INFECTED-CELL CLASSIFICATION
# ============================================================
# Per-cell viral load is the MEDIAN of batch-corrected log2 intensities over
# the viral peptide rows (not a sum), with undetected cells set to zero.
# Mock cells carry a non-zero apparent signal through isotopic carryover
# within a TMTpro set, so the mock distribution sets a floor.
#
# Cells ABOVE the floor are split at the 80th and 95th percentiles OF THAT
# ABOVE-FLOOR SUBSET — not of the whole infected distribution. Applying the
# quantiles to all infected cells would give ~170 High and ~42 Very high
# instead of the correct 46 and 16.
CLASS_MOCK_FLOOR_Q <- 0.95   # mock quantile used as the carryover floor
CLASS_HIGH_Q       <- 0.80   # within above-floor cells: Low | High
CLASS_VHIGH_Q      <- 0.95   # within above-floor cells: High | Very high
CLASS_SNR_THRESH   <- 1.0    # log2 units over mock for a "discriminative" viral peptide
CLASS_ORDER        <- c("Mock", "Bystander", "Early", "Low", "High", "Very high")

# ============================================================
# SECTION 5b: THE TWO 229E OBJECTS — READ THIS BEFORE QUOTING NUMBERS
# ============================================================
# The 229E arm produces TWO single-cell objects. They are NOT nested, and
# their numbers must never be mixed:
#
#   sce_229E_processed.rds        1,070 cells x 5,887 peptides -> 1,751 proteins
#     The canonical modelled object. Every quantitative result in the paper
#     comes from this: cell classes, viral load, the differential abundance
#     hits, panels A-F and H of Figure 5.
#
#   sce_229E_peptides_pif09.rds   1,249 cells x 9,152 peptides
#     A parallel peptide-level object built under a different precursor-purity
#     QC (PIF 0.9). Used ONLY for the viral peptide heatmap, Figure 5G.
#
# They share 1,054 cells and 5,658 peptides, but each contains cells and
# peptides the other does not. Quoting "9,152 peptides across 1,070 cells"
# describes no object that exists; that pairing reached a manuscript draft
# once and had to be corrected. The discriminative viral peptide counts also
# differ between them (20 of 48 viral rows in the PIF 0.9 object, 16 of 38 in
# the modelled object) for the same reason.

# ============================================================
# SECTION 6: OUTPUT REGISTRY
# ============================================================
# Single-writer-per-output. Each output file is owned by exactly one script;
# save_figure() and save_object() in helpers.R refuse to write a path the
# calling script does not own, and run_all.R checks the registry has no
# duplicate paths before anything runs.
#
# This exists because 22 output filenames in the previous tree were written
# by more than one script. MainFig_02_HEKA549.pdf had two writers, which is
# how the manuscript Figure 3 came to be produced by an archived script while
# a different 8-panel version sat in the live tree under the same name.

OUTPUTS <- read.csv(text = "
id,                       path,                                                  owner
Fig01,                    figures/Fig01_Bulk_HEKA549.pdf,                        01f_main_figure.R
Fig02,                    figures/Fig02_SCP_CellIdentity.pdf,                    02b_main_figure_identity.R
Fig03,                    figures/Fig03_SCP_Performance.pdf,                     02c_main_figure_performance.R
Fig04,                    figures/Fig04_Inactivation_TCID50.pdf,                 03a_tcid50.R
Fig05,                    figures/Fig05_SCP_229E.pdf,                            04d_main_figure.R
FigS01,                   figures/FigS01_Bulk_QC_PCA.pdf,                        01a_qc_overview.R
FigS02,                   figures/FigS02_Bulk_QC_Overview.pdf,                   01b_supp_qc.R
FigS03,                   figures/FigS03_Bulk_ModPeptides.pdf,                   01c_modified_peptides.R
FigS04,                   figures/FigS04_Bulk_FixationBias.pdf,                  01d_fixation_bias.R
FigS05,                   figures/FigS05_SCP_Filtering_Unfixed.pdf,              02a_scplainer_condition.R
FigS06,                   figures/FigS06_SCP_PCA_Unfixed.pdf,                    02a_scplainer_condition.R
FigS07,                   figures/FigS07_SCP_Sensitivity_Unfixed.pdf,            02a_scplainer_condition.R
FigS08,                   figures/FigS08_SCP_Filtering_Formaldehyde.pdf,         02a_scplainer_condition.R
FigS09,                   figures/FigS09_SCP_PCA_Formaldehyde.pdf,               02a_scplainer_condition.R
FigS10,                   figures/FigS10_SCP_Sensitivity_Formaldehyde.pdf,       02a_scplainer_condition.R
FigS11,                   figures/FigS11_SCP_Filtering_Methanol.pdf,             02a_scplainer_condition.R
FigS12,                   figures/FigS12_SCP_PCA_Methanol.pdf,                   02a_scplainer_condition.R
FigS13,                   figures/FigS13_SCP_Sensitivity_Methanol.pdf,           02a_scplainer_condition.R
FigS14,                   figures/FigS14_SCP_Filtering_FA_Methanol.pdf,          02a_scplainer_condition.R
FigS15,                   figures/FigS15_SCP_PCA_FA_Methanol.pdf,                02a_scplainer_condition.R
FigS16,                   figures/FigS16_SCP_Sensitivity_FA_Methanol.pdf,        02a_scplainer_condition.R
FigS17,                   figures/FigS17_SCP_StructuralBias.pdf,                 02d_structural_bias.R
FigS18,                   figures/FigS18_Bulk229E_DE.pdf,                        04e_supp_bulk_229e.R
FigS19,                   figures/FigS19_SCP229E_Filtering.pdf,                  04b_scplainer_229e.R
FigS20,                   figures/FigS20_SCP229E_PCA.pdf,                        04b_scplainer_229e.R
FigS21,                   figures/FigS21_SCP229E_Sensitivity.pdf,                04b_scplainer_229e.R
sce_U,                    objects/sce_HEKA549_Unfixed.rds,                       02a_scplainer_condition.R
sce_F,                    objects/sce_HEKA549_Formaldehyde.rds,                  02a_scplainer_condition.R
sce_M,                    objects/sce_HEKA549_Methanol.rds,                      02a_scplainer_condition.R
sce_FM,                   objects/sce_HEKA549_FA_Methanol.rds,                   02a_scplainer_condition.R
sce_229E,                 objects/sce_229E_processed.rds,                        04b_scplainer_229e.R
coefs_229E,               objects/scplainer_CellType_coefs.rds,                  04b_scplainer_229e.R
sce_pep_229E,             objects/sce_229E_peptides_pif09.rds,                   04c_classification.R
bystander_229E,           objects/Bystander_Refined_results.rds,                 04c_classification.R
trajectory_229E,          objects/Trajectory_results.rds,                        04c_classification.R
classaudit_229E,          objects/Classification_audit.rds,                      04c_classification.R
annot_hek_a549,           data/scpFix_scpAnnotator/SCPannotator_Hek_a549/scp_sample_annotation_updated.csv, 00a_cellenone_hek_a549.R
annot_229e,               data/scpFix_scpAnnotator/SCPannotator_229E/scp_sample_annotation_updated.csv,    00b_cellenone_229e.R
struct_cache,             objects/structural_data_cache.rds,                     00c_structural_cache.R
bulk_proteins,            objects/BulkHEKA549_proteins_filtered.rds,             01a_qc_overview.R
bulk_da_celltype,         tables/BulkHEKA549_DA_CellType.csv,                    01e_differential.R
bulk_da_fixation,         tables/BulkHEKA549_DA_FixedVsUnfixed.csv,              01e_differential.R
bulk229e_hits,            tables/Bulk_229E_hits.csv,                             04a_bulk_prep.R
bulk229e_isg,             tables/Bulk_229E_ISG_hits.csv,                         04a_bulk_prep.R
bulk_qc_summary,          tables/BulkHEKA549_QC_summary.csv,                     01a_qc_overview.R
fig01_depthqc,            tables/Fig01_DepthQC.csv,                              01f_main_figure.R
fig01_concordance,        tables/Fig01_Concordance.csv,                          01f_main_figure.R
fig01_overlap,            tables/Fig01_ProteinOverlap.csv,                       01f_main_figure.R
fig01_compartment,        tables/Fig01_CompartmentBias.csv,                      01f_main_figure.R
fig03_depthqc,            tables/Fig03_DepthQC.csv,                              02c_main_figure_performance.R
fig03_concordance,        tables/Fig03_Concordance.csv,                          02c_main_figure_performance.R
fig03_overlap,            tables/Fig03_ProteinOverlap.csv,                       02c_main_figure_performance.R
fig03_compartment,        tables/Fig03_CompartmentBias.csv,                      02c_main_figure_performance.R
", strip.white = TRUE, stringsAsFactors = FALSE)
