# 03a_tcid50.R
#
# Single-cell proteomics of chemically fixed cells
# MANUSCRIPT FIGURE 4 — viral inactivation by fixation strategy
#
#
# Inputs:   none - values in text.
# Outputs:  Fig04_Inactivation_TCID50.pdf / .png

library(dplyr)
library(ggplot2)
library(viridis)
library(patchwork)

set.seed(1)

# ============================================================
# SECTION 1: TCID50 DATA
# ============================================================
# Titres in TCID50/mL. Three biological replicates per virus x regime x
# passage. Regimes: U unfixed, F formaldehyde, M methanol, FM sequential
# formaldehyde then methanol.

LOD_LOG10 <- 2.021   # limit of detection, log10 TCID50/mL

# --- Murine norovirus (non-enveloped) ---
MNV_p0_U  <- c(21500000, 14700000, 1000000)
MNV_p0_F  <- c(0, 0, 0)
MNV_p0_M  <- c(3160, 1810, 3160)
MNV_p0_FM <- c(0, 0, 0)

MNV_p1_U  <- c(308000, 734000, 541000)
MNV_p1_F  <- c(0, 0, 0)
MNV_p1_M  <- c(5000, 15080, 7340)
MNV_p1_FM <- c(0, 0, 0)

MNV_p2_U  <- c(73400000, 15800000, 15800000)
MNV_p2_F  <- c(1080, 580, 1080)
MNV_p2_M  <- c(5000000, 1080000, 50000)
MNV_p2_FM <- c(0, 0, 0)

# --- HCoV-229E (enveloped) ---
E229_p0_U  <- c(316000, 7500000, 133000)
E229_p0_F  <- c(0, 0, 0)
E229_p0_M  <- c(0, 0, 0)
E229_p0_FM <- c(0, 0, 0)

E229_p1_U  <- c(158000, 341000, 50000)
E229_p1_F  <- c(500, 1500, 0)
E229_p1_M  <- c(500, 341, 0)
E229_p1_FM <- c(0, 0, 0)

E229_p2_U  <- c(500000, 232000, 232000)
E229_p2_F  <- c(158, 232, 341)
E229_p2_M  <- c(158, 341, 232)
E229_p2_FM <- c(0, 0, 0)

# ============================================================
# SECTION 2: ASSEMBLE LONG-FORM TABLE
# ============================================================
# Collect the vectors above into one tidy frame. Names follow the pattern
# <virus>_<passage>_<regime>, which is parsed back into columns.

titre_vectors <- list(
  MNV_p0_U = MNV_p0_U, MNV_p0_F = MNV_p0_F, MNV_p0_M = MNV_p0_M, MNV_p0_FM = MNV_p0_FM,
  MNV_p1_U = MNV_p1_U, MNV_p1_F = MNV_p1_F, MNV_p1_M = MNV_p1_M, MNV_p1_FM = MNV_p1_FM,
  MNV_p2_U = MNV_p2_U, MNV_p2_F = MNV_p2_F, MNV_p2_M = MNV_p2_M, MNV_p2_FM = MNV_p2_FM,
  E229_p0_U = E229_p0_U, E229_p0_F = E229_p0_F, E229_p0_M = E229_p0_M, E229_p0_FM = E229_p0_FM,
  E229_p1_U = E229_p1_U, E229_p1_F = E229_p1_F, E229_p1_M = E229_p1_M, E229_p1_FM = E229_p1_FM,
  E229_p2_U = E229_p2_U, E229_p2_F = E229_p2_F, E229_p2_M = E229_p2_M, E229_p2_FM = E229_p2_FM
)

titres <- bind_rows(lapply(names(titre_vectors), function(nm) {
  parts <- strsplit(nm, "_", fixed = TRUE)[[1]]   # virus, passage, regime
  data.frame(
    Virus    = ifelse(parts[1] == "E229", "229E", "MNV"),
    Passage  = parts[2],
    Fixation = parts[3],
    Value    = titre_vectors[[nm]],
    stringsAsFactors = FALSE
  )
}))

titres$Fixation <- factor(titres$Fixation, levels = c("U", "F", "M", "FM"))
titres$Passage  <- factor(titres$Passage,  levels = c("p0", "p1", "p2"))

# Undetected wells (0 TCID50/mL) plot at zero; see note in the header.
titres$log10_Value <- log10(titres$Value)
titres$log10_Value[!is.finite(titres$log10_Value)] <- 0

# ============================================================
# SECTION 3: PANELS
# ============================================================

FIXATION_LABELS <- c(
  "U"  = "U: Unfixed",
  "F"  = "F: Formaldehyde",
  "M"  = "M: Methanol",
  "FM" = "FM: Formaldehyde & Methanol"
)

titre_panel <- function(virus, title, show_legend) {
  ggplot(filter(titres, Virus == virus),
         aes(x = Passage, y = log10_Value, fill = Fixation)) +
    geom_boxplot(position = position_dodge(width = 0.7), width = 0.6) +
    geom_jitter(size = 2, alpha = 0.7,
                position = position_jitterdodge(dodge.width = 0.7, jitter.width = 0.1)) +
    geom_hline(yintercept = LOD_LOG10, linetype = "dotted",
               colour = "red", linewidth = 1.2) +
    scale_fill_viridis_d(labels = FIXATION_LABELS) +
    facet_wrap(~ Fixation, scales = "free_x", strip.position = "top", nrow = 1) +
    labs(title = title, x = "Passage Number",
         y = expression(log[10] ~ TCID[50] / ml)) +
    ylim(0, 8) +
    theme_classic(base_size = 14) +
    theme(
      legend.title    = element_text(size = 14),
      legend.text     = element_text(size = 12),
      axis.title      = element_text(size = 14),
      axis.text       = element_text(size = 12),
      axis.text.x     = element_text(angle = 0, hjust = 0.5),
      plot.title      = element_text(size = 16, face = "bold", hjust = 0.5),
      strip.placement = "outside",
      strip.background = element_rect(fill = "gray90", colour = "black", linewidth = 1),
      strip.text      = element_text(size = 14, face = "bold"),
      panel.border    = element_rect(colour = "black", fill = NA),
      panel.spacing   = unit(1, "lines"),
      legend.position = if (show_legend) "bottom" else "none"
    )
}

plot_mnv  <- titre_panel("MNV",  "MNV (Non-enveloped)",     show_legend = TRUE)
plot_229e <- titre_panel("229E", "HCoV-229E (Enveloped)",   show_legend = FALSE)

# ============================================================
# SECTION 4: ASSEMBLE AND SAVE
# ============================================================
fig04 <- (plot_mnv / plot_229e) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_figure("Fig04", fig04, width = 10, height = 7, dpi = 600)
