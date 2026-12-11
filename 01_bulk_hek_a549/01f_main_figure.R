# 01f_main_figure.R
#
# Single-cell proteomics of chemically fixed cells
# MANUSCRIPT FIGURE 1 — chemical fixation is compatible with bulk proteome analysis
#
# Eleven panels: identification depth and quantitative quality (A-D), biological
# concordance against unfixed cells (E-F), protein turnover on fixation (G-I),
# and the subcellular compartment composition of the lost and gained sets (J-K).
#
# Spectronaut DIA reports (see bulk_1_QC_Overview.R).
DIA_DIR    <- DIR_DIA
DIA_PREFIX <- "20260717_151550_LN_202607_A549-HEK_fixation_bulk_"
dia_path   <- function(suffix) file.path(DIA_DIR, paste0(DIA_PREFIX, suffix))
PROT_WIDE  <- dia_path("Report-protein.tsv")
PEP_LONG   <- dia_path("Report-peptide-normal.tsv")
DROP_SAMPLES <- "HEK_Unfixed_1"   # low-quality outlier run (see bulk_1_QC_Overview.R)

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(Cairo)
  library(ComplexUpset)
  library(org.Hs.eg.db)
  library(GO.db)
})

select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
rename    <- dplyr::rename
summarise <- dplyr::summarise
summarize <- dplyr::summarize
count     <- dplyr::count
arrange   <- dplyr::arrange
slice_min <- dplyr::slice_min

# ============================================================
# PARAMETERS
# ============================================================
CONDITIONS  <- c("Unfixed", "Formaldehyde", "Methanol", "FA_Methanol")
FIXED       <- c("Formaldehyde", "Methanol", "FA_Methanol")
COND_COLS <- c(Unfixed = "#4477AA", Formaldehyde = "#EE6677",
               Methanol = "#228833", FA_Methanol = "#CCBB44")
COND_LAB  <- c(Unfixed = "Unfixed", Formaldehyde = "Formaldehyde",
               Methanol = "Methanol", FA_Methanol = "FA + Methanol")
CELL_COLS <- c(HEK = "#7B2D8B", A549 = "#E6A817")   # house cell-line palette
CELL_LVL  <- c("HEK", "A549")
PADJ_CUT    <- 0.05
MIN_COMP_N  <- 10
MIN_PEP_CV  <- 2      # minimum razor+unique peptides for a protein to enter panel D (CV)

COMP_PRIOR <- c("Nucleus", "Mitochondria", "ER", "Ribosome", "Cytoplasm",
                "Membrane/Extracellular", "Other/Multiple")
COMP_LVL   <- c(COMP_PRIOR[COMP_PRIOR != "Other/Multiple"], "Unannotated")

theme_fig <- theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1),
        axis.text   = element_text(colour = "black"),
        plot.title  = element_text(face = "bold"))

cond_of_col <- function(col) case_when(
  grepl("Formaldehyde_and_methanol|Formaldehyde.and.methanol", col) ~ "FA_Methanol",
  grepl("Formaldehyde", col) ~ "Formaldehyde",
  grepl("Methanol",     col) ~ "Methanol",
  grepl("Unfixed",      col) ~ "Unfixed",
  TRUE ~ NA_character_)
cell_of_col <- function(col) case_when(
  grepl("_Hek_",  col) ~ "HEK",
  grepl("_A549_", col) ~ "A549",
  TRUE ~ NA_character_)

# ============================================================
# SECTION 1: PER-SAMPLE DEPTH + QC  (panels A-D)
# ============================================================
cat("\n=== Section 1: per-sample depth ===\n")
ck   <- read_output("bulk_proteins")
meta <- ck$meta
anno <- ck$anno
mat_raw <- ck$mat_raw_log     # un-normalised log2, per-sample signal + CV

## 1a/1b. Build wide protein + peptide tables from the Spectronaut DIA reports.
##   pg_raw:  one row per protein group, per-sample PG.Quantity columns whose
##            names carry the raw-file token so cond_of_col/cell_of_col work.
##   pep_raw: one row per stripped peptide, per-sample detection-count columns
##            (same column names) — used only for presence (>0) downstream.
dia_sample_cols <- function(raw_tokens) {
  # keep only real samples; drop the outlier; name columns "Intensity.<n>_<rawtoken>"
  keep <- !is.na(cond_of_col(raw_tokens)) & !is.na(cell_of_col(raw_tokens))
  raw_tokens[keep]
}

# --- protein wide matrix ---
pg_wide <- fread(PROT_WIDE, sep = "\t", check.names = FALSE, showProgress = FALSE)
setnames(pg_wide, old = names(pg_wide), new = trimws(names(pg_wide)))
qcols_raw <- grep("PG\\.Quantity$", names(pg_wide), value = TRUE)
raw_tok   <- sub("\\.raw\\.PG\\.Quantity$", "", sub("^\\[[0-9]+\\]\\s*", "", qcols_raw))
pg_raw <- as.data.frame(pg_wide[, ..qcols_raw])
colnames(pg_raw) <- raw_tok                       # column name = raw-file token
pg_raw[pg_raw == 0] <- NA
pg_raw$protein_id <- sub("^([A-Za-z0-9-]+).*", "\\1", pg_wide$PG.ProteinGroups)
pg_raw <- pg_raw[!grepl("^(CON_|REV_|Cont_)", pg_wide$PG.ProteinGroups), ]
# per-sample intensity columns (exclude the dropped outlier sample)
drop_tok <- raw_tok[ paste0(cell_of_col(raw_tok), "_", cond_of_col(raw_tok), "_",
                            str_match(raw_tok, "_(\\d)_DIA")[,2]) %in% DROP_SAMPLES ]
pg_int_cols <- setdiff(raw_tok[!is.na(cond_of_col(raw_tok)) & !is.na(cell_of_col(raw_tok))], drop_tok)

prot_depth <- tibble(col = pg_int_cols,
                     condition = cond_of_col(pg_int_cols),
                     cell_type = cell_of_col(pg_int_cols)) %>%
  filter(!is.na(condition), !is.na(cell_type)) %>%
  mutate(NumberProteins = map_int(col, ~ sum(pg_raw[[.x]] > 0, na.rm = TRUE)))

# --- peptide depth per sample (from long peptide report) ---
pep_dt <- fread(PEP_LONG, sep = "\t", check.names = FALSE, showProgress = FALSE,
                select = c("R.FileName", "EG.PrecursorId", "PG.Quantity"))
setnames(pep_dt, old = names(pep_dt), new = trimws(names(pep_dt)))
pep_dt[, pep_seq := gsub("\\[[^]]*\\]", "", EG.PrecursorId)]
pep_dt[, pep_seq := gsub("_|\\.[0-9]+$", "", pep_seq)]
pep_dt <- pep_dt[!is.na(PG.Quantity) & PG.Quantity > 0]
pep_dt[, `:=`(condition = cond_of_col(R.FileName), cell_type = cell_of_col(R.FileName),
              rep = str_match(R.FileName, "_(\\d)_DIA")[, 2])]
pep_dt <- pep_dt[!is.na(condition) & !is.na(cell_type) & !is.na(rep)]
pep_dt[, sample := paste0(cell_type, "_", condition, "_", rep)]
pep_dt <- pep_dt[!(sample %in% DROP_SAMPLES)]
pep_depth <- as_tibble(pep_dt[, .(NumberPeptides = uniqueN(pep_seq)),
                              by = .(sample, condition, cell_type)]) %>%
  mutate(col = sample)

## 1c. median signal / sample (un-normalised log2 checkpoint)
sig_depth <- tibble(sample = colnames(mat_raw),
                    MedianIntensity = apply(mat_raw, 2, median, na.rm = TRUE)) %>%
  left_join(meta %>% select(sample, condition, cell_type), by = "sample")

## 1d. per-protein CV within each group (condition x cell line), linear scale.
##     Restricted to proteins with >= MIN_PEP_CV razor+unique peptides for
##     ID confidence (NOT to lower the CV — CV is abundance-, not
##     peptide-count-driven; the median is near-identical either way).
pep_ct  <- setNames(anno$Peptides, anno$protein_id)
cv_keep <- rownames(mat_raw)[which(pep_ct[rownames(mat_raw)] >= MIN_PEP_CV)]
mat_cv  <- mat_raw[rownames(mat_raw) %in% cv_keep, , drop = FALSE]
cat(sprintf("Panel D: %d of %d protein groups pass >=%d-peptide filter\n",
            nrow(mat_cv), nrow(mat_raw), MIN_PEP_CV))
cv_df <- map_dfr(unique(meta$group), function(grp) {
  sm  <- meta %>% filter(group == grp) %>% pull(sample)
  if (length(sm) < 2) return(NULL)
  sub <- 2^mat_cv[, sm, drop = FALSE]                 # de-log to linear
  keep <- rowSums(!is.na(sub)) >= 2
  sub <- sub[keep, , drop = FALSE]
  cv  <- apply(sub, 1, function(x) sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE)) * 100
  tibble(condition = unique(meta$condition[meta$group == grp]),
         cell_type = unique(meta$cell_type[meta$group == grp]),
         CV = cv)
})

# assemble depth long frames with condition + cell-line factors
fct  <- function(x) factor(x, levels = CONDITIONS)
fctc <- function(x) factor(x, levels = CELL_LVL)
pep_depth$cond_fct  <- fct(pep_depth$condition);  pep_depth$cell_fct  <- fctc(pep_depth$cell_type)
prot_depth$cond_fct <- fct(prot_depth$condition); prot_depth$cell_fct <- fctc(prot_depth$cell_type)
sig_depth$cond_fct  <- fct(sig_depth$condition);  sig_depth$cell_fct  <- fctc(sig_depth$cell_type)
cv_df$cond_fct      <- fct(cv_df$condition);      cv_df$cell_fct      <- fctc(cv_df$cell_type)

# depth summary now stratified by cell line (the HEK-vs-A549 gap was the
# dominant source of within-condition spread when the lines were pooled).
med_by <- function(df, val) df %>%
  group_by(condition, cell_type) %>%
  summarise(m = median(.data[[val]], na.rm = TRUE), .groups = "drop")
depth_summary <- med_by(pep_depth, "NumberPeptides") %>% rename(med_peptides = m) %>%
  left_join(med_by(prot_depth, "NumberProteins") %>% rename(med_proteins = m),
            by = c("condition", "cell_type")) %>%
  left_join(med_by(sig_depth, "MedianIntensity") %>% rename(med_intensity = m),
            by = c("condition", "cell_type")) %>%
  left_join(med_by(cv_df, "CV") %>% rename(med_CV = m),
            by = c("condition", "cell_type")) %>%
  mutate(condition = factor(condition, levels = CONDITIONS),
         cell_type = factor(cell_type, levels = CELL_LVL)) %>%
  arrange(condition, cell_type)
save_object("fig01_depthqc", depth_summary)
print(depth_summary)

# panels A-C: box + jitter, DODGED by cell line (HEK vs A549). Pooling the two
# lines inflated the apparent within-condition spread because HEK is quantified
# ~30% deeper than A549 in every condition; dodging shows each line's own,
# much tighter, replicate spread.
box_depth <- function(df, y, ylab, title) {
  ggplot(df, aes(x = cond_fct, y = .data[[y]], fill = cell_fct)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.7,
                 position = position_dodge(width = 0.8)) +
    geom_point(shape = 21, size = 2, colour = "grey25", show.legend = FALSE,
               position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
    scale_fill_manual(values = CELL_COLS, name = "Cell line") +
    scale_x_discrete(labels = COND_LAB) +
    labs(x = NULL, y = ylab, title = title) +
    theme_fig + theme(legend.position = "none")
}
pA <- box_depth(pep_depth,  "NumberPeptides",  "Peptides / sample",     "Peptide depth")
pB <- box_depth(prot_depth, "NumberProteins",  "Proteins / sample",     "Protein depth")
pC <- box_depth(sig_depth,  "MedianIntensity", "Median log2 intensity", "Signal intensity")
# panel D: per-protein CV (>=2-peptide proteins), violin + box, dodged by cell line
pD <- ggplot(cv_df, aes(x = cond_fct, y = CV, fill = cell_fct)) +
  geom_violin(scale = "width", alpha = 0.85, colour = "grey30",
              position = position_dodge(width = 0.8)) +
  geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white",
               position = position_dodge(width = 0.8)) +
  scale_fill_manual(values = CELL_COLS, name = "Cell line") +
  scale_x_discrete(labels = COND_LAB) +
  coord_cartesian(ylim = c(0, quantile(cv_df$CV, 0.98, na.rm = TRUE))) +
  labs(x = NULL, y = "Per-protein CV (%)",
       title = sprintf("Quantitative precision (\u2265%d pep)", MIN_PEP_CV)) +
  theme_fig + theme(legend.position = "none")

# ============================================================
# SECTION 2: DA CONCORDANCE + SHARED HITS  (panels E-F)
# ============================================================
cat("\n=== Section 2: DA concordance ===\n")
da_all <- read_output("bulk_da_celltype")
da_list <- split(da_all, da_all$condition)

lfc_wide <- da_all %>% select(protein_id, logFC, condition) %>%
  pivot_wider(names_from = condition, values_from = logFC)

conc_df <- map_dfr(FIXED, function(cond) {
  sub   <- lfc_wide %>% filter(!is.na(Unfixed) & !is.na(.data[[cond]]))
  ct    <- cor.test(sub$Unfixed, sub[[cond]], method = "spearman", exact = FALSE)
  sig_u <- da_list[["Unfixed"]] %>% filter(sig %in% c(TRUE, "TRUE")) %>% pull(protein_id)
  sig_c <- da_list[[cond]]      %>% filter(sig %in% c(TRUE, "TRUE")) %>% pull(protein_id)
  jac   <- length(intersect(sig_u, sig_c)) / length(union(sig_u, sig_c))
  tibble(Condition = cond, rho = unname(ct$estimate), N = nrow(sub),
         Jaccard = jac, shared = length(intersect(sig_u, sig_c)))
})
conc_df$Condition <- factor(conc_df$Condition, levels = FIXED)
save_object("fig01_concordance", conc_df)
print(conc_df)

pE <- ggplot(conc_df, aes(x = Condition, y = rho, fill = Condition)) +
  geom_col(colour = "grey30") +
  geom_text(aes(label = sprintf("%.2f", rho)), vjust = -0.4, size = 4) +
  scale_fill_manual(values = COND_COLS[FIXED]) +
  scale_x_discrete(labels = COND_LAB[FIXED]) + ylim(0, 1) +
  labs(x = NULL, y = expression(Spearman~rho~"(logFC vs Unfixed)"),
       title = "DA log-FC concordance") + theme_fig
pF <- ggplot(conc_df, aes(x = Condition, y = Jaccard, fill = Condition)) +
  geom_col(colour = "grey30") +
  geom_text(aes(label = shared), vjust = -0.4, size = 4) +
  scale_fill_manual(values = COND_COLS[FIXED]) +
  scale_x_discrete(labels = COND_LAB[FIXED]) +
  ylim(0, max(conc_df$Jaccard) * 1.25) +
  labs(x = NULL, y = "Jaccard of sig. hits vs Unfixed",
       title = "Shared differential hits") + theme_fig

# ============================================================
# SECTION 3: PROTEIN PRESENCE SETS  (turnover, abundance, UpSet, compartments)
# ============================================================
cat("\n=== Section 3: protein presence sets ===\n")
# a protein is present in a condition if quantified in >=1 sample (either line)
pg_long <- tibble(col = pg_int_cols, condition = cond_of_col(pg_int_cols)) %>%
  filter(!is.na(condition))
prot_sets <- lapply(CONDITIONS, function(cond) {
  cols <- pg_long %>% filter(condition == cond) %>% pull(col)
  present <- rowSums(pg_raw[, cols, drop = FALSE] > 0, na.rm = TRUE) >= 1
  unique(pg_raw$protein_id[present])
})
names(prot_sets) <- CONDITIONS
U_prot <- prot_sets[["Unfixed"]]

# mean Unfixed log2 intensity per protein (for abundance control).
# Average over DETECTED (>0) Unfixed samples only — including zeros would
# conflate low abundance with sparse detection.
unf_cols <- pg_long %>% filter(condition == "Unfixed") %>% pull(col)
unf_mat  <- as.matrix(pg_raw[, unf_cols, drop = FALSE])
unf_mat[unf_mat == 0] <- NA
pg_unf_mean <- tibble(protein_id = pg_raw$protein_id,
  mean_int = rowMeans(log2(unf_mat), na.rm = TRUE)) %>%
  filter(is.finite(mean_int)) %>%
  group_by(protein_id) %>% summarise(mean_int = max(mean_int), .groups = "drop")

# -- panel G: protein turnover vs Unfixed
turn <- map_dfr(FIXED, function(cond) {
  p <- prot_sets[[cond]]
  tibble(condition = cond,
         retained = length(intersect(U_prot, p)),
         lost     = length(setdiff(U_prot, p)),
         gained   = length(setdiff(p, U_prot)))
}) %>%
  pivot_longer(c(retained, lost, gained), names_to = "cat", values_to = "n") %>%
  mutate(condition = factor(condition, levels = FIXED, labels = COND_LAB[FIXED]),
         cat = factor(cat, levels = c("gained", "lost", "retained"),
                      labels = c("Gained (fixed only)", "Lost (vs Unfixed)", "Retained")))
pTurn <- ggplot(turn, aes(condition, n, fill = cat)) +
  geom_col(width = 0.7, colour = "grey20", linewidth = 0.2) +
  scale_fill_manual(values = c("Retained" = "grey75",
                               "Lost (vs Unfixed)" = "#B2182B",
                               "Gained (fixed only)" = "#2166AC"), name = NULL) +
  labs(x = NULL, y = "Proteins (detected)", title = "Protein overlap between conditions") +
  theme_classic(base_size = 13) +
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.title = element_text(face = "bold", size = 12),
        legend.position = "top", legend.text = element_text(size = 9)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# -- panel H: abundance control (are lost proteins lower-abundance in Unfixed?)
lost_any <- Reduce(union, lapply(FIXED, function(cond) setdiff(U_prot, prot_sets[[cond]])))
Uab <- pg_unf_mean %>% filter(protein_id %in% U_prot, is.finite(mean_int)) %>%
  mutate(status = ifelse(protein_id %in% lost_any, "Lost", "Retained"))
pw   <- wilcox.test(mean_int ~ status, data = Uab)$p.value
psig <- if (pw < 0.05) sprintf("Wilcoxon p = %.1e", pw) else sprintf("Wilcoxon p = %.2f (n.s.)", pw)
pAbund <- ggplot(Uab, aes(status, mean_int, fill = status)) +
  geom_violin(width = 0.85, alpha = 0.5, linewidth = 0.3, colour = "grey30") +
  geom_boxplot(width = 0.16, outlier.size = 0.3, linewidth = 0.35, fill = "white") +
  scale_fill_manual(values = c("Lost" = "#B2182B", "Retained" = "grey60"), guide = "none") +
  annotate("text", x = 1.5, y = max(Uab$mean_int, na.rm = TRUE) * 0.995, label = psig, size = 3.4) +
  labs(x = NULL, y = "Unfixed protein intensity (log2)", title = "Lost proteins are low-abundance") +
  theme_classic(base_size = 13) +
  theme(axis.text = element_text(colour = "black"),
        plot.title = element_text(face = "bold", size = 12))

# -- panel I: UpSet of protein-ID sets
all_prot <- unique(unlist(prot_sets))
memb <- as.data.frame(sapply(CONDITIONS, function(c) all_prot %in% prot_sets[[c]]))
colnames(memb) <- CONDITIONS
memb_pat <- apply(memb, 1, function(r) paste(CONDITIONS[r], collapse = "+"))
overlap_tab <- as.data.frame(table(Intersection = memb_pat), stringsAsFactors = FALSE)
overlap_tab <- overlap_tab[order(-overlap_tab$Freq), ]
colnames(overlap_tab)[2] <- "N_Proteins"
save_object("fig01_overlap", overlap_tab)
# Qualified as ComplexUpset::upset — UpSetR (attached by 01e) exports an
# upset() with an incompatible signature, and whichever package is attached
# last wins the search path.
pUpset <- ComplexUpset::upset(
  memb, intersect = CONDITIONS, name = NULL,
  sort_intersections_by = "cardinality", min_size = 1,
  base_annotations = list(
    "Proteins" = intersection_size(text = list(size = 3), fill = "grey35") +
      theme_classic(base_size = 12) +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())),
  set_sizes = (upset_set_size(geom = geom_bar(fill = "grey50")) +
                 theme(axis.text.x = element_text(size = 8))),
  matrix = intersection_matrix(geom = geom_point(size = 2.4)),
  width_ratio = 0.28, height_ratio = 0.5) + labs(x = NULL)

# ============================================================
# SECTION 4: COMPARTMENT BIAS of LOST / GAINED proteins  (panels J-K)
# ============================================================
cat("\n=== Section 4: compartment bias ===\n")
all_up <- all_prot[!is.na(all_prot)]
cc <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = all_up,
        keytype = "UNIPROT", columns = c("GOALL", "ONTOLOGYALL", "EVIDENCEALL"))) %>%
  dplyr::filter(ONTOLOGYALL == "CC", !is.na(GOALL), !EVIDENCEALL %in% c("IEA", "NAS")) %>%
  dplyr::select(uniprot = UNIPROT, go_id = GOALL) %>% distinct() %>%
  left_join(suppressMessages(AnnotationDbi::select(GO.db, keys = unique(.$go_id),
              columns = "TERM", keytype = "GOID")), by = c("go_id" = "GOID")) %>%
  dplyr::filter(!is.na(TERM)) %>%
  mutate(compartment = case_when(
    grepl("nucleus|nucleolus|chromatin|chromosom|nuclear", TERM, ignore.case = TRUE) ~ "Nucleus",
    grepl("cytoplasm|cytosol|cytoplasmic", TERM, ignore.case = TRUE)                 ~ "Cytoplasm",
    grepl("mitochond", TERM, ignore.case = TRUE)                                     ~ "Mitochondria",
    grepl("endoplasmic reticulum|ER lumen|ER membrane", TERM, ignore.case = TRUE)    ~ "ER",
    grepl("plasma membrane|cell membrane|membrane|extracellular", TERM, ignore.case = TRUE) ~ "Membrane/Extracellular",
    grepl("ribosom", TERM, ignore.case = TRUE)                                       ~ "Ribosome",
    TRUE ~ "Other/Multiple"))
comp_of <- cc %>% mutate(r = match(compartment, COMP_PRIOR)) %>%
  group_by(uniprot) %>% slice_min(r, with_ties = FALSE) %>% ungroup() %>%
  dplyr::select(uniprot, compartment) %>% deframe()
get_comp <- function(up) ifelse(is.na(up) | !up %in% names(comp_of), "Unannotated", comp_of[up])

fisher_dir <- function(df, hit) {
  do.call(rbind, lapply(COMP_LVL, function(k) {
    a <- sum(df$comp == k & df$grp == hit)
    b <- sum(df$comp == k & df$grp != hit)
    c2 <- sum(df$comp != k & df$grp == hit)
    d2 <- sum(df$comp != k & df$grp != hit)
    if (a + b < MIN_COMP_N) return(NULL)
    ft <- fisher.test(matrix(c(a, c2, b, d2), 2))
    data.frame(compartment = k, n_comp = a + b, OR = unname(ft$estimate), p = ft$p.value)
  }))
}
comp_res <- do.call(rbind, lapply(FIXED, function(cond) {
  lost   <- setdiff(U_prot, prot_sets[[cond]])
  dL <- tibble(protein_id = U_prot, comp = get_comp(U_prot),
               grp = ifelse(U_prot %in% lost, "lost", "retained"))
  rL <- cbind(condition = cond, direction = "LOST", fisher_dir(dL, "lost"))
  Fp <- prot_sets[[cond]]; gained <- setdiff(Fp, U_prot)
  dG <- tibble(protein_id = Fp, comp = get_comp(Fp),
               grp = ifelse(Fp %in% gained, "gained", "shared"))
  rG <- cbind(condition = cond, direction = "GAINED", fisher_dir(dG, "gained"))
  rbind(rL, rG)
}))
comp_all <- comp_res %>% group_by(condition, direction) %>%
  mutate(padj = p.adjust(p, "BH")) %>% ungroup()
save_object("fig01_compartment", comp_all %>% arrange(direction, condition, desc(OR)))

comp_dot <- function(dir_lab, ttl) {
  d <- comp_all %>% dplyr::filter(direction == dir_lab) %>%
    mutate(condition = factor(condition, levels = FIXED, labels = COND_LAB[FIXED]),
           compartment = factor(compartment, levels = rev(COMP_LVL)),
           log2OR = log2(OR),
           sig = cut(padj, c(-Inf, 0.001, 0.01, 0.05, Inf),
                     labels = c("***", "**", "*", "")))
  d <- d %>% filter(is.finite(log2OR))
  lim <- max(abs(d$log2OR), na.rm = TRUE); if (!is.finite(lim) || lim == 0) lim <- 1
  ggplot(d, aes(condition, compartment)) +
    geom_point(aes(size = n_comp, fill = log2OR), shape = 21, colour = "grey30", stroke = 0.3) +
    geom_text(aes(label = sig), vjust = 0.72, size = 5) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-lim, lim), name = expression(log[2]~OR)) +
    scale_size_area(max_size = 11, name = "n proteins") +
    labs(x = NULL, y = NULL, title = ttl) +
    theme_classic(base_size = 13) +
    theme(axis.text = element_text(colour = "black"),
          axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title = element_text(face = "bold", size = 12),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3))
}
pLost   <- comp_dot("LOST",   "Proteins detected in Unfixed,\ndepleted in fixed cells")
pGained <- comp_dot("GAINED", "Proteins enriched in fixed cells,\nabsent in Unfixed")

# ============================================================
# SECTION 5: ASSEMBLE + SAVE
# ============================================================
cat("\n=== Section 5: assemble ===\n")
# depth row: emit the cell-line legend from ONE panel only (pA, box glyph) so
# guides="collect" gathers a single legend. Enabling it on the violin panel too
# would collect two visually-distinct glyph legends.
pA <- pA + theme(legend.position = "right",
                 legend.title = element_text(size = 11),
                 legend.text  = element_text(size = 10))
row12 <- (pA | pB | pC | pD) +
  plot_layout(guides = "collect")
row3  <- (pE | pF | pTurn | pAbund)
row4  <- wrap_elements(full = pUpset)
row5  <- (pLost | pGained)
fig <- (row12 / row3 / row4 / row5) +
  plot_layout(heights = c(1, 1.05, 1.15, 1.3)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 18))

save_figure("Fig01", fig, width = 15, height = 19, dpi = 300)
# PNG companion of Fig. 1 dropped: save_figure() already writes a 300 dpi PNG
# alongside the PDF, and this second call wrote a 150 dpi copy to the repo root.
cat("\nSaved: MainFig_Bulk_HEKA549.pdf / .png\n")
cat("\n=== DONE ===\n")
