# 02c_main_figure_performance.R
#
# Single-cell proteomics of chemically fixed cells
# MANUSCRIPT FIGURE 3 — quantitative impact of fixation on SCP performance
#
# PROVENANCE: this is the eleven-panel (A-K) version, promoted out of
# _archive_superseded/5_MainFigure2_HEKA549.R. It, not the eight-panel
# 3_MainFigure2_HEKA549.R that sat in the live tree under the same output
# name, is the script that produced the Figure 3 in the manuscript — the
# legend describes panels A-K and the Results cite 3J and 3K, which the
# eight-panel version does not contain. The eight-panel variant is archived.
#
# Ported from _archive_superseded/5_MainFigure2_HEKA549.R. Analysis logic unchanged; outputs route through the
# registry in config.R so each file has exactly one writing script.

CONDITIONS  <- c("Unfixed", "Formaldehyde", "Methanol", "FA_Methanol")
FIXED       <- c("Formaldehyde", "Methanol", "FA_Methanol")
PADJ_CUT    <- 0.05
MIN_COMP_N  <- 10       # min peptides in a compartment bucket to test (Fisher)

condition_colors <- c(Unfixed      = "#440154",
                      Formaldehyde = "#31688e",
                      Methanol     = "#35b779",
                      FA_Methanol  = "#fde725")
# compartment dotplots label the three fixed conditions
COND_LAB <- c(Formaldehyde = "Formaldehyde", Methanol = "Methanol",
              FA_Methanol  = "FA + Methanol")

# ============================================================
# LIBRARIES
# ============================================================
suppressPackageStartupMessages({
  library(scp)
  library(SingleCellExperiment)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(patchwork)
  library(viridis)
  library(matrixStats)
  library(ComplexUpset)
  library(stringr)
  library(org.Hs.eg.db)
  library(GO.db)
  library(AnnotationDbi)
})

# ============================================================
# SECTION 1: LOAD MODELS
# ============================================================
sce_list <- lapply(CONDITIONS, function(cond)
  readRDS(file.path(DIR_OBJECTS, sprintf("sce_HEKA549_%s.rds", cond))))
names(sce_list) <- CONDITIONS
cat("Loaded", length(sce_list), "per-condition models\n")

# ============================================================
# SECTION 2: PER-CELL DEPTH + QC METRICS
# ============================================================
depth_df <- do.call(rbind, lapply(CONDITIONS, function(cond) {
  sce <- sce_list[[cond]]
  cd  <- as.data.frame(colData(sce))
  mat <- assay(sce)
  # proteins per cell: distinct Leading.razor.protein among detected peptides
  rd  <- as.data.frame(rowData(sce))
  lp  <- rd$Leading.razor.protein
  n_prot <- apply(mat, 2, function(col) {
    length(unique(lp[!is.na(col)]))
  })
  data.frame(Condition = cond,
             CellType  = cd$CellType,
             NumberPeptides  = cd$NumberPeptides,
             NumberProteins  = n_prot,
             MedianIntensity = cd$MedianIntensity,
             MedianCV        = cd$MedianCV,
             stringsAsFactors = FALSE)
}))
depth_df <- depth_df[depth_df$CellType %in% c("A549", "Hek"), ]
depth_df$Condition <- factor(depth_df$Condition, levels = CONDITIONS)

# summary table
depth_summary <- depth_df %>%
  group_by(Condition) %>%
  summarise(n_cells = n(),
            med_peptides = median(NumberPeptides),
            med_proteins = median(NumberProteins),
            med_intensity = median(MedianIntensity),
            med_CV = median(MedianCV), .groups = "drop")
save_object("fig03_depthqc", depth_summary)

theme_fig <- theme_classic(base_size = 14) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.title = element_text(face = "bold"))

viol <- function(y, ylab, title) {
  ggplot(depth_df, aes(x = Condition, y = .data[[y]], fill = Condition)) +
    geom_violin(scale = "width", alpha = 0.85, colour = "grey30") +
    geom_boxplot(width = 0.12, outlier.size = 0.3, fill = "white") +
    scale_fill_manual(values = condition_colors) +
    labs(x = NULL, y = ylab, title = title) + theme_fig
}

pA <- viol("NumberPeptides", "Peptides / cell", "Peptide depth")
pB <- viol("NumberProteins", "Proteins / cell", "Protein depth")
pC <- viol("MedianIntensity", "Median log2 intensity", "Signal intensity")
pD <- viol("MedianCV", "Median CV", "Quantitative precision")

# ============================================================
# SECTION 3: PER-CONDITION DA (A549 vs HEK) — concordance vs Unfixed
# ============================================================
da_one <- function(sce) {
  da <- scpDifferentialAnalysis(sce,
          contrasts = list(CellType = c("CellType", "A549", "Hek")))
  da <- scpAnnotateResults(da, rowData(sce), by = "feature", by2 = "Sequence")
  as.data.frame(da[[1]])
}
da_list <- lapply(sce_list, da_one)
for (cond in CONDITIONS) da_list[[cond]]$Condition <- cond
# per-condition annotation can differ in column count — bind shared columns only
common_cols <- Reduce(intersect, lapply(da_list, colnames))
da_all <- do.call(rbind, lapply(da_list, function(d) d[, common_cols, drop = FALSE]))

# LFC concordance vs Unfixed (per shared peptide feature)
lfc_wide <- da_all %>%
  dplyr::select(feature, Estimate, Condition) %>%
  pivot_wider(names_from = Condition, values_from = Estimate)

conc_df <- do.call(rbind, lapply(CONDITIONS[-1], function(cond) {
  sub <- lfc_wide %>% dplyr::filter(!is.na(Unfixed) & !is.na(.data[[cond]]))
  ct  <- cor.test(sub$Unfixed, sub[[cond]], method = "spearman", exact = FALSE)
  # significant-hit overlap (Jaccard) vs Unfixed
  sig_u <- da_list[["Unfixed"]] %>%
    dplyr::filter(!is.na(padj), padj < PADJ_CUT) %>% pull(feature)
  sig_c <- da_list[[cond]] %>%
    dplyr::filter(!is.na(padj), padj < PADJ_CUT) %>% pull(feature)
  jac <- length(intersect(sig_u, sig_c)) / length(union(sig_u, sig_c))
  data.frame(Condition = cond, rho = unname(ct$estimate),
             N = nrow(sub), Jaccard = jac,
             shared = length(intersect(sig_u, sig_c)))
}))
conc_df$Condition <- factor(conc_df$Condition, levels = CONDITIONS[-1])
save_object("fig03_concordance", conc_df)

pE <- ggplot(conc_df, aes(x = Condition, y = rho, fill = Condition)) +
  geom_col(colour = "grey30") +
  geom_text(aes(label = sprintf("%.2f", rho)), vjust = -0.4, size = 4) +
  scale_fill_manual(values = condition_colors[CONDITIONS[-1]]) +
  ylim(0, 1) +
  labs(x = NULL, y = expression(Spearman~rho~"(LFC vs Unfixed)"),
       title = "DA log-FC concordance") + theme_fig

pF <- ggplot(conc_df, aes(x = Condition, y = Jaccard, fill = Condition)) +
  geom_col(colour = "grey30") +
  geom_text(aes(label = shared), vjust = -0.4, size = 4) +
  scale_fill_manual(values = condition_colors[CONDITIONS[-1]]) +
  ylim(0, max(conc_df$Jaccard) * 1.25) +
  labs(x = NULL, y = "Jaccard of sig. hits vs Unfixed",
       title = "Shared differential hits") + theme_fig

# ============================================================
# SECTION 4: PROTEIN IDENTIFICATION OVERLAP (UpSet)
# ============================================================
# Protein = distinct Leading.razor.protein detected in each condition
# (a protein counts as present if any of its peptides is quantified).
prot_sets <- lapply(sce_list, function(sce) {
  rd <- as.data.frame(rowData(sce))
  unique(rd$Leading.razor.protein[!is.na(rd$Leading.razor.protein)])
})
all_prot <- unique(unlist(prot_sets))
memb <- as.data.frame(sapply(CONDITIONS, function(c) all_prot %in% prot_sets[[c]]))
colnames(memb) <- CONDITIONS

# export the per-intersection counts (degree + exact membership pattern)
memb_pat <- apply(memb, 1, function(r) paste(CONDITIONS[r], collapse = "+"))
overlap_tab <- as.data.frame(table(Intersection = memb_pat),
                             stringsAsFactors = FALSE)
overlap_tab <- overlap_tab[order(-overlap_tab$Freq), ]
colnames(overlap_tab)[2] <- "N_Proteins"
save_object("fig03_overlap", overlap_tab)

pG <- ComplexUpset::upset(
  memb, intersect = CONDITIONS, name = NULL,
  sort_intersections_by = "cardinality", min_size = 100,
  base_annotations = list(
    "Proteins" = intersection_size(text = list(size = 3), fill = "grey35") +
      theme_classic(base_size = 12) +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())),
  set_sizes = (upset_set_size(geom = geom_bar(fill = "grey50")) +
                 theme(axis.text.x = element_text(size = 8))),
  matrix = intersection_matrix(geom = geom_point(size = 2.4)),
  width_ratio = 0.28, height_ratio = 0.5) +
  labs(x = NULL)

# ============================================================
# SECTION 5: SUBCELLULAR-COMPARTMENT BIAS of dropped / gained peptides
# ============================================================
# Which modelled peptides drop out when a sample is fixed (LOST: in Unfixed,
# absent in a fixed condition) or appear only when fixed (GAINED)? Each
# peptide's leading protein is assigned to one GO-CC compartment bucket, and
# every compartment is tested for over/under-representation among the
# LOST / GAINED set vs the rest (Fisher exact, BH within condition).

# -- peptide -> leading UniProt (+ mean intensity), modelled (scpModelInput) set
model_pep <- function(sce) {
  ids <- rownames(scpModelInput(sce))
  rd  <- as.data.frame(rowData(sce))[ids, , drop = FALSE]
  up  <- str_extract(rd$Leading.razor.protein,
                     "[A-Z][A-Z0-9]{5}|[OPQ][0-9][A-Z0-9]{3}[0-9]")
  mi  <- rowMeans(assay(sce)[ids, , drop = FALSE], na.rm = TRUE)
  data.frame(peptide = ids, uniprot = up, mean_int = mi, stringsAsFactors = FALSE)
}
pep <- lapply(sce_list, model_pep)
U   <- pep[["Unfixed"]]

# -- GO-CC compartment map (priority-ordered buckets, non-electronic evidence)
COMP_PRIOR <- c("Nucleus", "Mitochondria", "ER", "Ribosome", "Cytoplasm",
                "Membrane/Extracellular", "Other/Multiple")
all_up <- unique(unlist(lapply(pep, function(x) x$uniprot))); all_up <- all_up[!is.na(all_up)]
cc <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = all_up,
        keytype = "UNIPROT", columns = c("GOALL", "ONTOLOGYALL", "EVIDENCEALL"))) %>%
  dplyr::filter(ONTOLOGYALL == "CC", !is.na(GOALL), !EVIDENCEALL %in% c("IEA", "NAS")) %>%
  dplyr::select(uniprot = UNIPROT, go_id = GOALL) %>% distinct() %>%
  left_join(AnnotationDbi::select(GO.db, keys = unique(.$go_id),
              columns = "TERM", keytype = "GOID"),
            by = c("go_id" = "GOID")) %>%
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
get_comp <- function(up) ifelse(is.na(up) | !up %in% names(comp_of),
                                "Unannotated", comp_of[up])
COMP_LVL <- c(COMP_PRIOR[COMP_PRIOR != "Other/Multiple"], "Unannotated")

# -- Fisher enrichment per compartment, LOST and GAINED, per fixed condition
fisher_dir <- function(df, comp_col, grp_col, hit) {
  do.call(rbind, lapply(COMP_LVL, function(k) {
    a <- sum(df[[comp_col]] == k & df[[grp_col]] == hit)
    b <- sum(df[[comp_col]] == k & df[[grp_col]] != hit)
    cc <- sum(df[[comp_col]] != k & df[[grp_col]] == hit)
    dd <- sum(df[[comp_col]] != k & df[[grp_col]] != hit)
    if (a + b < MIN_COMP_N) return(NULL)
    ft <- fisher.test(matrix(c(a, cc, b, dd), 2))
    data.frame(compartment = k, n_comp = a + b,
               OR = unname(ft$estimate), p = ft$p.value)
  }))
}
comp_res <- do.call(rbind, lapply(FIXED, function(cond) {
  lost <- setdiff(U$peptide, pep[[cond]]$peptide)
  dL <- U %>% mutate(comp = get_comp(uniprot),
                     grp = ifelse(peptide %in% lost, "lost", "retained"))
  rL <- cbind(condition = cond, direction = "LOST",
              fisher_dir(dL, "comp", "grp", "lost"))
  Fp <- pep[[cond]]; gained <- setdiff(Fp$peptide, U$peptide)
  dG <- Fp %>% mutate(comp = get_comp(uniprot),
                      grp = ifelse(peptide %in% gained, "gained", "shared"))
  rG <- cbind(condition = cond, direction = "GAINED",
              fisher_dir(dG, "comp", "grp", "gained"))
  rbind(rL, rG)
}))
comp_all <- comp_res %>% group_by(condition, direction) %>%
  mutate(padj = p.adjust(p, "BH")) %>% ungroup()
save_object("fig03_compartment", comp_all %>% arrange(direction, condition, desc(OR)))

# -- peptide turnover per fixed condition (retained / lost / gained)
turn <- do.call(rbind, lapply(FIXED, function(cond) {
  p <- pep[[cond]]$peptide
  data.frame(condition = cond,
             retained = length(intersect(U$peptide, p)),
             lost     = length(setdiff(U$peptide, p)),
             gained   = length(setdiff(p, U$peptide)))
})) %>%
  pivot_longer(c(retained, lost, gained), names_to = "cat", values_to = "n") %>%
  mutate(condition = factor(condition, levels = FIXED, labels = COND_LAB[FIXED]),
         cat = factor(cat, levels = c("gained", "lost", "retained"),
                      labels = c("Gained (fixed only)", "Lost (vs Unfixed)", "Retained")))
pTurn <- ggplot(turn, aes(condition, n, fill = cat)) +
  geom_col(width = 0.7, colour = "grey20", linewidth = 0.2) +
  scale_fill_manual(values = c("Retained" = "grey75",
                               "Lost (vs Unfixed)" = "#B2182B",
                               "Gained (fixed only)" = "#2166AC"), name = NULL) +
  labs(x = NULL, y = "Peptides (modelled)", title = "Peptide turnover on fixation") +
  theme_classic(base_size = 13) +
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.title = element_text(face = "bold", size = 12),
        legend.position = "top", legend.text = element_text(size = 9)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# -- abundance control: are lost peptides simply lower-abundance in Unfixed?
lost_any <- Reduce(union, lapply(FIXED, function(cond) setdiff(U$peptide, pep[[cond]]$peptide)))
Uab <- U %>% mutate(status = ifelse(peptide %in% lost_any, "Lost", "Retained"))
pw  <- wilcox.test(mean_int ~ status, data = Uab)$p.value
psig <- if (pw < 0.05) sprintf("Wilcoxon p = %.1e", pw) else sprintf("Wilcoxon p = %.2f (n.s.)", pw)
pAbund <- ggplot(Uab, aes(status, mean_int, fill = status)) +
  geom_violin(width = 0.85, alpha = 0.5, linewidth = 0.3, colour = "grey30") +
  geom_boxplot(width = 0.16, outlier.size = 0.3, linewidth = 0.35, fill = "white") +
  scale_fill_manual(values = c("Lost" = "#B2182B", "Retained" = "grey60"), guide = "none") +
  annotate("text", x = 1.5, y = max(Uab$mean_int, na.rm = TRUE) * 0.995,
           label = psig, size = 3.4) +
  labs(x = NULL, y = "Unfixed peptide intensity (log2)",
       title = "Dropout not driven by abundance") +
  theme_classic(base_size = 13) +
  theme(axis.text = element_text(colour = "black"),
        plot.title = element_text(face = "bold", size = 12))

# -- dotplots (log2 OR fill, size = n peptides, BH stars)
comp_dot <- function(dir_lab, ttl) {
  d <- comp_all %>% dplyr::filter(direction == dir_lab) %>%
    mutate(condition = factor(condition, levels = FIXED, labels = COND_LAB[FIXED]),
           compartment = factor(compartment, levels = rev(COMP_LVL)),
           log2OR = log2(OR),
           sig = cut(padj, c(-Inf, 0.001, 0.01, 0.05, Inf),
                     labels = c("***", "**", "*", "")))
  lim <- max(abs(d$log2OR), na.rm = TRUE)
  ggplot(d, aes(condition, compartment)) +
    geom_point(aes(size = n_comp, fill = log2OR), shape = 21,
               colour = "grey30", stroke = 0.3) +
    geom_text(aes(label = sig), vjust = 0.72, size = 5) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-lim, lim),
                         name = expression(log[2]~OR)) +
    scale_size_area(max_size = 11, name = "n peptides") +
    labs(x = NULL, y = NULL, title = ttl) +
    theme_classic(base_size = 13) +
    theme(axis.text = element_text(colour = "black"),
          axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title = element_text(face = "bold", size = 12),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3))
}
pH <- comp_dot("LOST",   "Peptides identified in Unfixed cells,\ndepleted in fixed cells")
pI <- comp_dot("GAINED", "Peptides enriched in fixed cells,\nabsent in Unfixed")

# ============================================================
# SECTION 6: ASSEMBLE + SAVE
# ============================================================
# ComplexUpset returns a composite (patchwork) object; wrap_elements() lets it
# take a single tag and sit as one panel in the outer patchwork layout.
row12 <- (pA | pB | pC | pD)
row3  <- (pE | pF | pTurn | pAbund)
row4  <- wrap_elements(full = pG)
row5  <- (pH | pI)
fig <- (row12 / row3 / row4 / row5) +
  plot_layout(heights = c(1, 1.05, 1.15, 1.3)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 18))

save_figure("Fig03", fig,
       width = 15, height = 19, dpi = 300)
