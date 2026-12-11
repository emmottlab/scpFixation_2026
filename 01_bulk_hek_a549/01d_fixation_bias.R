# 01d_fixation_bias.R
#
# Single-cell proteomics of chemically fixed cells
# SUPPLEMENTARY FIGURE S4 — structural and compositional fixation bias (bulk)
#
# Tests whether fixation biases which peptides are identified, by solvent
# accessibility, predicted disorder, histone content and subcellular
# compartment. 

# MaxQuant txt folder + per-sample label-free intensity columns (see bulk_1_QC_Overview.R).
# Spectronaut DIA peptide report (see bulk_1_QC_Overview.R).
DIA_DIR    <- DIR_DIA
DIA_PREFIX <- "20260717_151550_LN_202607_A549-HEK_fixation_bulk_"
dia_path   <- function(suffix) file.path(DIA_DIR, paste0(DIA_PREFIX, suffix))
PEP_LONG   <- dia_path("Report-peptide-normal.tsv")
DROP_SAMPLES <- "HEK_Unfixed_1"   # low-quality outlier run (see bulk_1_QC_Overview.R)

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr)
  library(data.table)
  library(Biostrings)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(Cairo)
  library(org.Hs.eg.db)
  library(GO.db)
})

# Namespace conflicts (AnnotationDbi masks dplyr::select)
select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
rename    <- dplyr::rename
summarise <- dplyr::summarise
summarize <- dplyr::summarize
count     <- dplyr::count
arrange   <- dplyr::arrange

# ============================================================
# PARAMETERS
# ============================================================
FASTA_PATH   <- PATH_FASTA
STRUCT_CACHE <- PATH_STRUCT_CACHE

COND_COLS <- c(
  Unfixed      = "#4477AA",
  Formaldehyde = "#EE6677",
  Methanol     = "#228833",
  FA_Methanol  = "#CCBB44"
)
COND_LABELS <- c(
  Unfixed      = "Unfixed",
  Formaldehyde = "Formaldehyde",
  Methanol     = "Methanol",
  FA_Methanol  = "FA + Methanol"
)
HISTONE_PATTERN <- "^H[1-4][ABCZ]|^H[1-4]-[0-9]|^HIST"
MIN_SHARED      <- 10        # min shared peptides/proteins for a paired test

# Compartment palette + priority (mirror SCP panel F)
COMP_PRIOR <- c("Nucleus", "Mitochondria", "ER", "Ribosome",
                "Cytoplasm", "Membrane/Extracellular", "Other/Multiple")
COMP_COLS <- c(
  Nucleus                  = "#8B1A1A",
  Cytoplasm                = "#4DAF4A",
  Mitochondria             = "#FF7F00",
  ER                       = "#984EA3",
  Ribosome                 = "#A65628",
  `Membrane/Extracellular` = "#377EB8",
  `Other/Multiple`         = "#999999"
)

# ============================================================
# SECTION 0: Structural data + FASTA
# ============================================================
cat("\n=== Loading structural data + FASTA ===\n")

struct_dt <- as.data.table(readRDS(STRUCT_CACHE))
if ("...2" %in% colnames(struct_dt)) setnames(struct_dt, "...2", "residue_pos")
setkey(struct_dt, protein_id, residue_pos)
cat(sprintf("  Structural data: %d residues, %d proteins\n",
            nrow(struct_dt), uniqueN(struct_dt$protein_id)))

fasta_seqs    <- readAAStringSet(FASTA_PATH)
forward_idx   <- grepl("^sp\\|", names(fasta_seqs))
fasta_seqs_fwd    <- fasta_seqs[forward_idx]
fasta_ids         <- str_extract(names(fasta_seqs_fwd), "(?<=\\|)[A-Za-z0-9-]+(?=\\|)")
fasta_df          <- tibble(protein_id = str_remove(fasta_ids, "-[0-9]+$"),
                            full_sequence = as.character(fasta_seqs_fwd)) %>%
  filter(!is.na(protein_id)) %>% distinct(protein_id, .keep_all = TRUE)
cat(sprintf("  FASTA: %d unique forward proteins\n", nrow(fasta_df)))

# ============================================================
# SECTION 1: Peptide presence per condition (pooled across cell lines)
# ============================================================
cat("\n=== Loading DIA peptide report ===\n")

cond_of_raw <- function(col) case_when(
  grepl("Formaldehyde_and_methanol", col, ignore.case = TRUE) ~ "FA_Methanol",
  grepl("Formaldehyde",              col, ignore.case = TRUE) ~ "Formaldehyde",
  grepl("Methanol",                  col, ignore.case = TRUE) ~ "Methanol",
  grepl("Unfixed",                   col, ignore.case = TRUE) ~ "Unfixed",
  TRUE ~ NA_character_)
cell_of_raw <- function(col) case_when(
  grepl("_Hek_",  col, ignore.case = TRUE) ~ "HEK",
  grepl("_A549_", col, ignore.case = TRUE) ~ "A549",
  TRUE ~ NA_character_)

pepdia <- fread(PEP_LONG, sep = "\t", check.names = FALSE, showProgress = FALSE,
                select = c("R.FileName","EG.PrecursorId","PG.ProteinAccessions",
                           "PG.ProteinNames","PG.Quantity"))
setnames(pepdia, old = names(pepdia), new = trimws(names(pepdia)))
# stripped peptide sequence: drop flanking underscores, [modifications], charge suffix
pepdia[, Sequence := gsub("\\[[^]]*\\]", "", EG.PrecursorId)]
pepdia[, Sequence := gsub("_|\\.[0-9]+$", "", Sequence)]
pepdia[, `:=`(condition = cond_of_raw(R.FileName), cell = cell_of_raw(R.FileName),
              rep = str_match(R.FileName, "_(\\d)_DIA")[, 2])]
pepdia <- pepdia[!is.na(condition) & !is.na(cell) & !is.na(rep) &
                   !is.na(PG.Quantity) & PG.Quantity > 0]
pepdia[, sample := paste0(cell, "_", condition, "_", rep)]
pepdia <- pepdia[!(sample %in% DROP_SAMPLES)]

# A peptide is present in a condition if quantified in >=1 sample of that
# condition (either cell line) — pools A549 + HEK, matching SCP pooling.
pep_presence <- as_tibble(unique(pepdia[, .(
  Sequence, Proteins = PG.ProteinAccessions, Gene.names = PG.ProteinNames, condition)])) %>%
  mutate(present = TRUE,
         protein_id = str_remove(str_extract(Proteins, "^[A-Za-z0-9-]+"), "-[0-9]+$"),
         cond_fct   = factor(condition, levels = names(COND_COLS)))
cat(sprintf("  Present condition-peptide pairs: %d\n", nrow(pep_presence)))

# ============================================================
# SECTION 2: Mean relative ASA per peptide (non-equi join)
# ============================================================
cat("\n=== Mapping peptides to ASA ===\n")

pep_with_pos <- pep_presence %>%
  distinct(Sequence, protein_id, condition) %>%
  left_join(fasta_df, by = "protein_id") %>%
  filter(!is.na(full_sequence)) %>%
  mutate(pos = str_locate(full_sequence, fixed(Sequence)),
         start = pos[, "start"], end = pos[, "end"]) %>%
  filter(!is.na(start)) %>%
  select(Sequence, protein_id, condition, start, end)

pep_dt     <- as.data.table(pep_with_pos)
struct_sub <- struct_dt[protein_id %in% unique(pep_dt$protein_id)]
result_raw <- struct_sub[pep_dt,
  on = .(protein_id = protein_id, residue_pos >= start, residue_pos <= end),
  .(Sequence = i.Sequence, condition = i.condition, protein_id = i.protein_id,
    mean_rel_asa = mean(relative_asa, na.rm = TRUE), n_residues = .N),
  by = .EACHI, allow.cartesian = TRUE]
result <- unique(
  result_raw[n_residues > 0 & !is.na(mean_rel_asa),
             .(Sequence, condition, protein_id, mean_rel_asa)],
  by = c("Sequence", "condition"))
cat(sprintf("  Peptides with ASA data: %d\n", nrow(result)))

asa_plot_df <- as_tibble(result) %>%
  mutate(cond_fct = factor(condition, levels = names(COND_COLS)))

# ============================================================
# SECTION 3: Panel B stats — protein-aggregated ASA (paired Wilcoxon)
# ============================================================
prot_asa <- as_tibble(result) %>%
  group_by(condition, protein_id) %>%
  summarise(prot_median_asa = median(mean_rel_asa, na.rm = TRUE), .groups = "drop") %>%
  mutate(cond_fct = factor(condition, levels = names(COND_COLS)))

asa_prot_stats <- map_dfr(setdiff(names(COND_COLS), "Unfixed"), function(cond) {
  u <- prot_asa %>% filter(condition == "Unfixed")
  f <- prot_asa %>% filter(condition == cond)
  shared <- intersect(u$protein_id, f$protein_id)
  if (length(shared) < MIN_SHARED)
    return(tibble(condition = cond, n_shared = length(shared),
                  delta_asa = NA, p_value = NA))
  up <- u %>% filter(protein_id %in% shared) %>% arrange(protein_id) %>% pull(prot_median_asa)
  fp <- f %>% filter(protein_id %in% shared) %>% arrange(protein_id) %>% pull(prot_median_asa)
  wt <- wilcox.test(fp, up, paired = TRUE)
  tibble(condition = cond, n_shared = length(shared),
         delta_asa = median(fp - up), p_value = wt$p.value)
}) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         sig   = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05  ~ "*",   TRUE          ~ "ns"),
         cond_fct = factor(condition, levels = names(COND_COLS)))
write.csv(asa_prot_stats, table_path("BiasFig_Bulk_ASA_stats.csv"), row.names = FALSE)
cat("\nProtein-aggregated ASA (paired Wilcoxon vs Unfixed):\n"); print(asa_prot_stats)

# ============================================================
# SECTION 4: Panel C — within-protein Delta-ASA (fixed - Unfixed)
# ============================================================
within_delta <- prot_asa %>%
  left_join(prot_asa %>% filter(condition == "Unfixed") %>%
              select(protein_id, asa_unfixed = prot_median_asa),
            by = "protein_id") %>%
  filter(condition != "Unfixed", !is.na(asa_unfixed)) %>%
  mutate(delta_asa = prot_median_asa - asa_unfixed,
         cond_fct  = factor(condition, levels = setdiff(names(COND_COLS), "Unfixed")))

within_wilcox <- within_delta %>%
  group_by(condition) %>%
  summarise(n = n(), median_delta = median(delta_asa, na.rm = TRUE),
            p_value = { d <- na.omit(delta_asa)
                        if (length(d) >= 5) wilcox.test(d, exact = FALSE)$p.value else NA_real_ },
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         sig   = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05  ~ "*",   TRUE          ~ "ns"),
         cond_fct = factor(condition, levels = setdiff(names(COND_COLS), "Unfixed")))
cat("\nWithin-protein Delta-ASA:\n"); print(within_wilcox)

# ============================================================
# SECTION 5: Panel D — structural coverage (covered / uncovered) + Fisher
# ============================================================
covered_seqs <- unique(result$Sequence)
CLASS_COV <- "Structurally covered\n(pLDDT>=70)"
CLASS_UNC <- "No structural coverage\n(likely IDR / not in AlphaFold)"

coverage_df <- pep_presence %>%
  distinct(Sequence, condition) %>%
  mutate(asa_class = if_else(Sequence %in% covered_seqs, CLASS_COV, CLASS_UNC)) %>%
  group_by(condition, asa_class) %>% summarise(n = n(), .groups = "drop") %>%
  group_by(condition) %>% mutate(frac = n / sum(n)) %>% ungroup() %>%
  mutate(cond_fct = factor(condition, levels = names(COND_COLS)))

cov_wide <- coverage_df %>% select(condition, asa_class, n) %>%
  pivot_wider(names_from = condition, values_from = n, values_fill = 0L)
cov_fisher <- map_dfr(setdiff(names(COND_COLS), "Unfixed"), function(cond) {
  if (!cond %in% colnames(cov_wide)) return(NULL)
  cov_f <- cov_wide %>% filter(asa_class == CLASS_COV) %>% pull(cond)
  unc_f <- cov_wide %>% filter(asa_class == CLASS_UNC) %>% pull(cond)
  cov_u <- cov_wide %>% filter(asa_class == CLASS_COV) %>% pull("Unfixed")
  unc_u <- cov_wide %>% filter(asa_class == CLASS_UNC) %>% pull("Unfixed")
  ft <- fisher.test(matrix(c(cov_f, unc_f, cov_u, unc_u), nrow = 2))
  tibble(condition = cond, OR = unname(ft$estimate),
         frac_cov_unfixed = cov_u / (cov_u + unc_u),
         frac_cov_fixed   = cov_f / (cov_f + unc_f), p_value = ft$p.value)
}) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         sig   = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05  ~ "*",   TRUE          ~ "ns"),
         cond_fct = factor(condition, levels = names(COND_COLS)))
write.csv(cov_fisher, table_path("BiasFig_Bulk_Coverage_stats.csv"), row.names = FALSE)
cat("\nStructural-coverage Fisher (vs Unfixed):\n"); print(cov_fisher)

# ============================================================
# SECTION 6: Panel E — histone peptide fraction + Fisher
# ============================================================
histone_frac <- pep_presence %>%
  distinct(Sequence, condition, Gene.names) %>%
  mutate(is_hist = grepl(HISTONE_PATTERN, Gene.names)) %>%
  group_by(condition) %>%
  summarise(n_hist = sum(is_hist), n_total = n(),
            histone_frac = n_hist / n_total, .groups = "drop") %>%
  mutate(cond_fct = factor(condition, levels = names(COND_COLS)))

histone_fisher <- map_dfr(setdiff(names(COND_COLS), "Unfixed"), function(cond) {
  u <- histone_frac %>% filter(condition == "Unfixed")
  f <- histone_frac %>% filter(condition == cond)
  if (nrow(u) == 0 || nrow(f) == 0) return(NULL)
  ft <- fisher.test(matrix(c(f$n_hist, f$n_total - f$n_hist,
                             u$n_hist, u$n_total - u$n_hist), nrow = 2))
  tibble(condition = cond, frac_unfixed = u$histone_frac,
         frac_fixed = f$histone_frac, OR = unname(ft$estimate), p_value = ft$p.value)
}) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         sig   = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                           p_adj < 0.05  ~ "*",   TRUE          ~ "ns"))
write.csv(histone_fisher, table_path("BiasFig_Bulk_Histone_stats.csv"), row.names = FALSE)
cat("\nHistone-fraction Fisher (vs Unfixed):\n"); print(histone_fisher)

hist_frac_sig <- histone_frac %>%
  left_join(histone_fisher %>% select(condition, sig), by = "condition") %>%
  mutate(sig = if_else(is.na(sig), "", sig))

# ============================================================
# SECTION 7: Panel F — subcellular compartment fraction (peptide-level)
# ============================================================
cat("\n=== Compartment annotation (GO CC) ===\n")
all_up <- unique(pep_presence$protein_id); all_up <- all_up[!is.na(all_up)]
cc <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = all_up,
        keytype = "UNIPROT", columns = c("GOALL", "ONTOLOGYALL", "EVIDENCEALL"))) %>%
  dplyr::filter(ONTOLOGYALL == "CC", !is.na(GOALL), !EVIDENCEALL %in% c("IEA", "NAS")) %>%
  dplyr::select(uniprot = UNIPROT, go_id = GOALL) %>% distinct() %>%
  left_join(suppressMessages(AnnotationDbi::select(GO.db, keys = unique(.$go_id),
              columns = "TERM", keytype = "GOID")),
            by = c("go_id" = "GOID")) %>%
  dplyr::filter(!is.na(TERM)) %>%
  mutate(compartment = case_when(
    grepl("nucleus|nucleolus|chromatin|chromosom|nuclear", TERM, ignore.case = TRUE) ~ "Nucleus",
    grepl("mitochond", TERM, ignore.case = TRUE)                                     ~ "Mitochondria",
    grepl("endoplasmic reticulum|ER lumen|ER membrane", TERM, ignore.case = TRUE)    ~ "ER",
    grepl("ribosom", TERM, ignore.case = TRUE)                                       ~ "Ribosome",
    grepl("cytoplasm|cytosol|cytoplasmic", TERM, ignore.case = TRUE)                 ~ "Cytoplasm",
    grepl("plasma membrane|cell membrane|membrane|extracellular", TERM, ignore.case = TRUE) ~ "Membrane/Extracellular",
    TRUE ~ "Other/Multiple"))
prot_comp <- cc %>% mutate(r = match(compartment, COMP_PRIOR)) %>%
  group_by(uniprot) %>% slice_min(r, with_ties = FALSE) %>% ungroup() %>%
  select(protein_id = uniprot, compartment)

pep_comp <- pep_presence %>%
  distinct(Sequence, condition, protein_id) %>%
  left_join(prot_comp, by = "protein_id") %>%
  mutate(compartment = if_else(is.na(compartment), "Unannotated", compartment))

comp_ids <- pep_comp %>%
  filter(compartment != "Unannotated") %>%
  group_by(condition, compartment) %>% summarise(n_peps = n(), .groups = "drop") %>%
  group_by(condition) %>% mutate(frac_peps = n_peps / sum(n_peps)) %>% ungroup() %>%
  mutate(condition   = factor(condition, levels = names(COND_COLS)),
         compartment = factor(compartment, levels = COMP_PRIOR))

# Global chi-square across conditions + per-compartment Fisher vs Unfixed
comp_counts <- comp_ids %>%
  select(condition, compartment, n_peps) %>%
  pivot_wider(names_from = compartment, values_from = n_peps, values_fill = 0)
chisq_mat <- as.matrix(comp_counts[, -1]); rownames(chisq_mat) <- as.character(comp_counts$condition)
chisq_res <- chisq.test(chisq_mat)
cat(sprintf("  Global compartment chi-square: X2=%.2f df=%d p=%.3f\n",
            chisq_res$statistic, chisq_res$parameter, chisq_res$p.value))
comp_fisher <- map_dfr(setdiff(names(COND_COLS), "Unfixed"), function(cond) {
  map_dfr(COMP_PRIOR, function(comp) {
    nf  <- comp_ids %>% filter(condition == cond, compartment == comp) %>% pull(n_peps) %>% sum()
    ofr <- comp_ids %>% filter(condition == cond, compartment != comp) %>% pull(n_peps) %>% sum()
    nu  <- comp_ids %>% filter(condition == "Unfixed", compartment == comp) %>% pull(n_peps) %>% sum()
    ou  <- comp_ids %>% filter(condition == "Unfixed", compartment != comp) %>% pull(n_peps) %>% sum()
    ft  <- tryCatch(fisher.test(matrix(c(nf, ofr, nu, ou), nrow = 2)),
                    error = function(e) list(estimate = NA, p.value = 1))
    tibble(condition = cond, compartment = comp, n_fixed = nf, n_unfixed = nu,
           OR = as.numeric(ft$estimate), p_value = ft$p.value)
  })
}) %>% mutate(p_adj = p.adjust(p_value, method = "bonferroni"),
             sig = case_when(p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**",
                             p_adj < 0.05 ~ "*", TRUE ~ "ns"))
comp_out <- bind_rows(
  tibble(condition = "GLOBAL", compartment = "chi-square",
         OR = NA, p_value = chisq_res$p.value,
         p_adj = NA, sig = sprintf("X2=%.2f df=%d", chisq_res$statistic, chisq_res$parameter)),
  comp_fisher)
write.csv(comp_out, table_path("BiasFig_Bulk_Compartment_stats.csv"), row.names = FALSE)
cat("\nCompartment Fisher (vs Unfixed):\n"); print(comp_fisher)

# ============================================================
# SECTION 8: PANELS
# ============================================================
compact_thm <- theme(
  plot.title    = element_text(size = 12, face = "bold"),
  plot.subtitle = element_text(size = 8,  colour = "grey45"),
  axis.title    = element_text(size = 10),
  axis.text     = element_text(size = 9),
  legend.title  = element_text(size = 9),
  legend.text   = element_text(size = 8),
  legend.key.size = unit(0.4, "cm"))

# (A) peptide ASA density
pc_density <- ggplot(asa_plot_df,
    aes(x = mean_rel_asa, colour = cond_fct, fill = cond_fct)) +
  geom_density(alpha = 0.15, linewidth = 1) +
  scale_x_continuous(limits = c(0, 100)) +
  scale_colour_manual(values = COND_COLS, labels = COND_LABELS, name = "Condition") +
  scale_fill_manual(values   = COND_COLS, labels = COND_LABELS, name = "Condition") +
  labs(title = "Peptide solvent accessibility",
       x = "Mean relative ASA (%)", y = "Density") +
  theme_classic(base_size = 14) + compact_thm + theme(legend.position = "right")

# (B) protein-aggregated ASA box
sig_labs_B <- asa_prot_stats %>%
  transmute(cond_fct, label = paste0(sig, "\n(Delta=", round(delta_asa, 1), ")"))
pc_box <- ggplot(prot_asa, aes(x = cond_fct, y = prot_median_asa, fill = cond_fct)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.12, size = 0.5) +
  geom_text(data = sig_labs_B, aes(x = cond_fct, y = 100, label = label),
            inherit.aes = FALSE, size = 2.8, vjust = 1, lineheight = 0.85) +
  scale_fill_manual(values = COND_COLS) +
  scale_x_discrete(labels = COND_LABELS) +
  labs(title = "Protein-aggregated ASA", x = NULL, y = "Median relative ASA (%)") +
  theme_classic(base_size = 14) + compact_thm +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")

# (C) within-protein Delta-ASA box
pc_delta <- ggplot(within_delta, aes(x = cond_fct, y = delta_asa, fill = cond_fct)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 1) +
  geom_text(data = within_wilcox, aes(x = cond_fct, y = Inf, label = paste0(sig, "\nn=", n)),
            vjust = 1.2, size = 3, inherit.aes = FALSE) +
  scale_fill_manual(values = COND_COLS[setdiff(names(COND_COLS), "Unfixed")]) +
  scale_x_discrete(labels = COND_LABELS[setdiff(names(COND_LABELS), "Unfixed")]) +
  labs(title = "Within-protein Delta-ASA", x = NULL, y = "Delta-ASA (%)") +
  theme_classic(base_size = 14) + compact_thm +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")

# (D) structural coverage stacked bar
pc_cov <- ggplot(coverage_df, aes(x = cond_fct, y = frac, fill = asa_class)) +
  geom_col(position = "stack", colour = "white", width = 0.7) +
  scale_fill_manual(values = setNames(c("#4477AA", "#CCCCCC"), c(CLASS_COV, CLASS_UNC)),
                    name = NULL) +
  scale_x_discrete(labels = COND_LABELS) +
  scale_y_continuous(labels = percent_format()) +
  geom_text(data = cov_fisher, aes(x = cond_fct, y = 1.04, label = paste0(sig, "\nOR=", round(OR, 2))),
            size = 3, inherit.aes = FALSE) +
  labs(title = "Structural coverage of peptides", x = NULL, y = "Fraction of peptides") +
  theme_classic(base_size = 14) + compact_thm + theme(legend.position = "right")

# (E) histone peptide fraction
pc_hist <- ggplot(hist_frac_sig, aes(x = cond_fct, y = histone_frac, fill = cond_fct)) +
  geom_col(colour = "white", width = 0.7) +
  geom_text(aes(label = sig), vjust = -0.4, size = 5) +
  scale_fill_manual(values = COND_COLS) +
  scale_x_discrete(labels = COND_LABELS) +
  scale_y_continuous(labels = percent_format(accuracy = 0.1),
                     expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Histone peptide fraction", x = NULL, y = "% of peptides") +
  theme_classic(base_size = 14) + compact_thm +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")

# (F) subcellular compartment fraction
pc_comp <- ggplot(comp_ids, aes(x = condition, y = frac_peps, fill = compartment)) +
  geom_col(position = "fill", colour = "white", linewidth = 0.3, width = 0.75) +
  scale_fill_manual(values = COMP_COLS, name = "Compartment") +
  scale_x_discrete(labels = COND_LABELS) +
  scale_y_continuous(labels = percent_format()) +
  labs(title = "Subcellular compartment fraction", x = NULL, y = "% of annotated peptides") +
  theme_classic(base_size = 14) + compact_thm +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right")

# ============================================================
# SECTION 9: ASSEMBLE + SAVE
# ============================================================
fig_combined <- (pc_density | pc_box) /
                (pc_delta   | pc_cov) /
                (pc_hist    | pc_comp) +
  plot_layout(heights = c(1, 1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))

save_figure("FigS04", fig_combined,
       width = 13, height = 13)
CairoPNG(diagnostic_path("BiasFig_Bulk_FixationControls.png"), width = 13, height = 13,
         units = "in", dpi = 160)
print(fig_combined); dev.off()
cat("\nSaved: BiasFig_Bulk_FixationControls.pdf / .png\n")

cat("\n=== DONE ===\n")
