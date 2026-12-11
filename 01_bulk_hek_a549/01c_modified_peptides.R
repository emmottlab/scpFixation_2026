# 01c_modified_peptides.R
#
# Single-cell proteomics of chemically fixed cells
# SUPPLEMENTARY FIGURE S3 — formaldehyde-induced peptide modifications
#
# Open search of the DDA runs, used to quantify the residual
# formaldehyde adducts that survive the fixation and clean-up protocol.
#
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(stringr); library(purrr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(Cairo)
})

filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate
summarise <- dplyr::summarise; rename <- dplyr::rename
# slice/slice_max/slice_min are masked by S4Vectors when it is loaded in the
# session (gives "Rle of type 'list' is not supported"); pin them to dplyr.
slice <- dplyr::slice; slice_max <- dplyr::slice_max; slice_min <- dplyr::slice_min

# ============================================================
# PARAMETERS
# ============================================================
OPEN_DIR  <- DIR_OPEN
COND_CODE <- c(Unfixed = "U", Formaldehyde = "F", Methanol = "M", FA_Methanol = "FM")
COND_LEV  <- names(COND_CODE)
MASS_BIN  <- 0.02          # binning width (Da) for mass-shift aggregation
MIN_PCT   <- 0.30          # ignore shifts below this max %PSMs (noise floor)

COND_COLS <- c(Unfixed = "#4477AA", Formaldehyde = "#EE6677",
               Methanol = "#228833", FA_Methanol = "#CCBB44")
CT_COLS   <- c(HEK = "#7B2D8B", A549 = "#E6A817")

# Curated identities for open-search mass-shifts FragPipe left "Unannotated".
# These bulk runs were searched with carbamidomethyl (CAM, +57.021) set as a
# FIXED modification on Cys, but reduction was incomplete, so cysteines locked
# in native mixed disulfides were never reduced/alkylated. They therefore report
# as (true adduct - CAM): S-cysteinylation 119.004 - 57.021 = +61.983, and
# S-glutathionylation 305.068 - 57.021 = +248.047. Both are Cys-enriched, elute
# earlier (more polar), and are quenched by fixation (thiol capping) — consistent
# with endogenous mixed disulfides rather than search artefacts.
CURATED <- tibble::tibble(
  massbin = round(c(61.982, 248.047) / 0.02) * 0.02,
  curated = c("S-cysteinylation (-CAM)", "S-glutathionylation (-CAM)")
)

theme_set(theme_classic(base_size = 16))

# ============================================================
# SECTION 1: Parse modsummary (per-file percent_PSMs)
# ============================================================
# Returns a long tibble: condition, cell_type, replicate, mod, mass, massbin, pct
read_modsummary <- function(cond) {
  fn <- file.path(OPEN_DIR, COND_CODE[[cond]], "global.modsummary.tsv")
  df <- read.delim(fn, check.names = FALSE, stringsAsFactors = FALSE)
  pcol <- grep("_percent_PSMs$", names(df), value = TRUE)
  long <- df %>%
    select(mod = 1, mass = 2, all_of(pcol)) %>%
    mutate(mass = suppressWarnings(as.numeric(mass))) %>%
    filter(!is.na(mass)) %>%
    pivot_longer(all_of(pcol), names_to = "file", values_to = "pct") %>%
    mutate(
      pct       = suppressWarnings(as.numeric(pct)),
      pct       = ifelse(is.na(pct), 0, pct),
      cell_type = ifelse(grepl("_Hek_|_HEK_", file), "HEK",
                  ifelse(grepl("_A549_", file), "A549", NA_character_)),
      condition = cond,
      massbin   = round(mass / MASS_BIN) * MASS_BIN
    )
  long
}

mods <- map_dfr(COND_LEV, read_modsummary) %>%
  mutate(condition = factor(condition, levels = COND_LEV),
         cell_type = factor(cell_type, levels = c("HEK", "A549")))

# Representative (non-Unannotated) name per mass bin
binname <- mods %>%
  filter(!grepl("^Unannotated", mod), mod != "None") %>%
  group_by(massbin) %>% slice(1) %>% ungroup() %>%
  select(massbin, mod_name = mod)

# ============================================================
# SECTION 2: Total modification burden per condition x cell line
# ============================================================
# "None" = unmodified PSM fraction; modified burden = 100 - None (per file).
burden <- mods %>%
  filter(mod == "None") %>%
  group_by(condition, cell_type, file) %>%
  summarise(none = mean(pct), .groups = "drop") %>%
  mutate(modified = 100 - none)

p_burden <- ggplot(burden, aes(condition, modified, fill = condition)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.85) +
  geom_point(aes(shape = cell_type), size = 2, position = position_jitter(width = 0.12),
             colour = "grey20") +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  scale_shape_manual(values = c(HEK = 16, A549 = 17), name = "Cell line") +
  labs(x = NULL, y = "Modified PSMs (%)") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

# ============================================================
# SECTION 3: Formaldehyde adduct (+12) per condition x cell line
# ============================================================
fa_adduct <- mods %>%
  filter(abs(massbin - 12.0) < MASS_BIN/2, grepl("formaldehyde", mod, ignore.case = TRUE)) %>%
  group_by(condition, cell_type, file) %>%
  summarise(pct = sum(pct), .groups = "drop")

p_fa <- ggplot(fa_adduct, aes(condition, pct, fill = condition)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.85) +
  geom_point(aes(shape = cell_type), size = 2, position = position_jitter(width = 0.12),
             colour = "grey20") +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  scale_shape_manual(values = c(HEK = 16, A549 = 17), name = "Cell line") +
  labs(x = NULL, y = "Formaldehyde adduct\n(+12 Da, % PSMs)") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

# ============================================================
# SECTION 4: Ranked fixation-shifted mass-shift landscape
# ============================================================
# Mean %PSMs per condition (pooled files), then Formaldehyde - Unfixed delta.
bin_cond <- mods %>%
  filter(mod != "None", mod != "Isotope error") %>%
  group_by(massbin, condition) %>%
  summarise(pct = mean(pct), .groups = "drop")

bin_wide <- bin_cond %>%
  pivot_wider(names_from = condition, values_from = pct, values_fill = 0) %>%
  left_join(binname, by = "massbin") %>%
  left_join(CURATED, by = "massbin") %>%
  mutate(label = case_when(
           !is.na(curated)  ~ curated,
           !is.na(mod_name) ~ mod_name,
           TRUE             ~ sprintf("%+.2f", massbin)),
         maxpct = pmax(Unfixed, Formaldehyde, Methanol, FA_Methanol),
         delta  = Formaldehyde - Unfixed) %>%
  filter(maxpct >= MIN_PCT)

# top enriched + depleted on fixation
top_shift <- bind_rows(
  bin_wide %>% slice_max(delta, n = 8),
  bin_wide %>% slice_min(delta, n = 6)
) %>% distinct() %>% arrange(delta)

shift_long <- top_shift %>%
  select(label, delta, all_of(COND_LEV)) %>%
  pivot_longer(all_of(COND_LEV), names_to = "condition", values_to = "pct") %>%
  mutate(condition = factor(condition, levels = COND_LEV),
         label = factor(label, levels = top_shift$label))

p_land <- ggplot(shift_long, aes(pct, label, fill = condition)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = COND_COLS, name = "Condition") +
  labs(x = "Mean PSMs (%)", y = NULL) +
  theme(legend.position = "right",
        axis.text.y = element_text(size = 11))

# ============================================================
# SECTION 5: +12 adduct residue specificity + N-term localisation
# ============================================================
read_profile_12 <- function(cond) {
  fn <- file.path(OPEN_DIR, COND_CODE[[cond]], "global.profile.tsv")
  # Header line has one fewer field than data rows (trailing tab / CRLF), which
  # makes read.delim promote column 1 to row names and shift every named column.
  # Read header and data separately and align the first length(hdr) columns.
  hdr <- sub("\r$", "", strsplit(readLines(fn, n = 1), "\t")[[1]])
  df  <- read.delim(fn, header = FALSE, skip = 1, check.names = FALSE,
                    stringsAsFactors = FALSE)
  names(df)[seq_along(hdr)] <- hdr
  r  <- df[which(abs(as.numeric(df$peak_apex) - 12.0) < 0.02)[1], ]
  if (nrow(r) == 0 || is.na(r$peak_apex[1])) return(NULL)
  tibble(
    condition = cond,
    nterm     = as.numeric(r$`n-term_localization_rate`),
    AA        = c(r$AA1, r$AA2, r$AA3),
    score     = as.numeric(c(r$AA1_enrichment_score, r$AA2_enrichment_score,
                             r$AA3_enrichment_score))
  ) %>% filter(!is.na(AA), AA != "")
}
aa_spec <- map_dfr(c("Formaldehyde", "Methanol", "FA_Methanol"), read_profile_12) %>%
  mutate(condition = factor(condition, levels = COND_LEV))

# AA enrichment (Formaldehyde condition) — the mechanistic fingerprint
aa_fa <- aa_spec %>% filter(condition == "Formaldehyde") %>%
  mutate(AA = factor(AA, levels = rev(AA)))

p_aa <- ggplot(aa_fa, aes(score, AA)) +
  geom_col(fill = COND_COLS["Formaldehyde"], width = 0.65, alpha = 0.9) +
  geom_text(aes(label = AA), hjust = -0.3, size = 5) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Fold enrichment over background", y = "Residue") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# N-term localisation rate across fixative conditions
nterm_tab <- aa_spec %>% distinct(condition, nterm)
p_nterm <- ggplot(nterm_tab, aes(condition, nterm, fill = condition)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.0f%%", nterm)), vjust = -0.4, size = 4.5) +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "N-terminal\nlocalisation (%)") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

# ============================================================
# SECTION 6: Assemble main figure
# ============================================================
design <- "
AABB
CCCC
DDEF
"
fig <- p_burden + p_fa + p_land + p_aa + p_nterm +
  plot_layout(design = design, heights = c(1, 1.15, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 18))

CairoPDF(figure_path("FigS03"), width = 13, height = 14)
print(fig)
invisible(dev.off())

CairoPNG(sub("\\.pdf$", ".png", figure_path("FigS03")), width = 13, height = 14, units = "in", dpi = 300)
print(fig)
invisible(dev.off())

# ============================================================
# SECTION 7: Write stats tables
# ============================================================
write.csv(
  bin_wide %>% arrange(desc(delta)) %>%
    select(massbin, modification = label, Unfixed, Formaldehyde, Methanol,
           FA_Methanol, delta_FA_vs_Unfixed = delta),
  table_path("BulkHEKA549_ModShift_stats.csv"), row.names = FALSE)

write.csv(
  aa_spec %>% select(condition, residue = AA, enrichment_score = score,
                     nterm_localization = nterm),
  table_path("BulkHEKA549_ModAA_specificity.csv"), row.names = FALSE)

cat("bulk_0 done:\n",
    "  formaldehyde +12 adduct — Unfixed vs Formaldehyde (mean % PSMs):\n")
print(bin_wide %>% filter(abs(massbin - 12) < 0.01) %>%
        select(Unfixed, Formaldehyde, Methanol, FA_Methanol))
cat("  modified burden range: ",
    sprintf("%.1f–%.1f%%\n", min(burden$modified), max(burden$modified)))
