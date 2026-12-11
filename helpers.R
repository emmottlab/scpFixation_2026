# helpers.R
#
# Shared functions for the fixation SCP pipeline. Sourced after config.R.
#
# The save_* functions enforce the single-writer rule described in
# config.R SECTION 6: a script may only write outputs it owns.

# ============================================================
# SECTION 1: OUTPUT REGISTRY ENFORCEMENT
# ============================================================

# Name of the script currently being sourced. Works both when a script is
# run with Rscript and when it is sourced from run_all.R.
.current_script <- function() {
  # When sourced, sys.frames() carries the ofile of the sourcing call
  for (i in seq_len(sys.nframe())) {
    ofile <- tryCatch(get("ofile", envir = sys.frame(i), inherits = FALSE),
                      error = function(e) NULL)
    if (!is.null(ofile)) return(basename(ofile))
  }
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  nm <- if (length(f)) basename(f) else NA_character_
  # Only trust a name that looks like an R script. Called from the console
  # rather than from a sourced file, the frame walk above can pick up an
  # unrelated `ofile`; a wrong name is worse than no name, because
  # .resolve_output() treats NA as "unidentified, allow" but a wrong name as
  # "different script, block".
  if (!is.na(nm) && !grepl("\\.[Rr]$", nm)) nm <- NA_character_
  nm
}

# Look up a registered output, checking that the caller owns it.
.resolve_output <- function(id) {
  row <- OUTPUTS[OUTPUTS$id == id, ]
  if (nrow(row) == 0L)
    stop("Output id '", id, "' is not in the registry in config.R. ",
         "Add it there (with its owning script) before writing it.", call. = FALSE)
  caller <- .current_script()
  if (!is.na(caller) && caller != row$owner)
    stop("Output '", id, "' is owned by ", row$owner, " but ", caller,
         " tried to write it. Two scripts must never write the same file.",
         call. = FALSE)
  dir.create(dirname(row$path), showWarnings = FALSE, recursive = TRUE)
  row$path
}

# Save a figure as both PDF (vector, for the manuscript) and PNG (for review).
# Width and height are in inches, as in the original scripts.
save_figure <- function(id, plot, width, height, dpi = 300) {
  path <- .resolve_output(id)
  ggplot2::ggsave(path, plot, width = width, height = height,
                  units = "in", dpi = dpi, device = cairo_pdf)
  ggplot2::ggsave(sub("\\.pdf$", ".png", path), plot, width = width,
                  height = height, units = "in", dpi = dpi)
  message(sprintf("  [%s] %s  (%.1f x %.1f in)", id, path, width, height))
  invisible(path)
}

figure_path <- function(id) .resolve_output(id)

# Save an intermediate object or table through the same ownership check.
save_object <- function(id, x) {
  path <- .resolve_output(id)
  if (grepl("\\.csv$", path)) utils::write.csv(x, path, row.names = FALSE)
  else                        saveRDS(x, path)
  message(sprintf("  [%s] %s", id, path))
  invisible(path)
}

# Diagnostic figures: QC plots and intermediate volcanos that are NOT
# manuscript figures but that justify the thresholds in config.R and are worth
# keeping.
save_diagnostic <- function(filename, plot, width, height, dpi = 300) {
  dir.create(file.path(DIR_FIGURES, "diagnostics"), showWarnings = FALSE, recursive = TRUE)
  path <- file.path(DIR_FIGURES, "diagnostics", filename)
  ggplot2::ggsave(path, plot, width = width, height = height,
                  units = "in", dpi = dpi)
  invisible(path)
}

# Path-only variants, for the raw ggsave()/CairoPDF()/pdf()/write.csv() calls
# carried over from the original scripts. Wrapping just the filename keeps
# every other argument (device, onefile, dpi) exactly as it was, instead of
# re-expressing the call through save_diagnostic().
diagnostic_path <- function(filename) {
  d <- file.path(DIR_FIGURES, "diagnostics")
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  file.path(d, filename)
}

table_path <- function(filename) {
  dir.create(DIR_TABLES, showWarnings = FALSE, recursive = TRUE)
  file.path(DIR_TABLES, filename)
}

# Diagnostic tables, same rationale.
save_diagnostic_table <- function(filename, x) {
  dir.create(DIR_TABLES, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(DIR_TABLES, filename)
  utils::write.csv(x, path, row.names = FALSE)
  invisible(path)
}

# Read a registered output written by an earlier stage. Reading is not
# ownership-restricted; only writing is.
read_output <- function(id) {
  row <- OUTPUTS[OUTPUTS$id == id, ]
  if (nrow(row) == 0L) stop("Unknown output id: ", id, call. = FALSE)
  if (!file.exists(row$path))
    stop("Output '", id, "' (", row$path, ") does not exist yet. ",
         "It is written by ", row$owner, " — run that stage first.", call. = FALSE)
  if (grepl("\\.csv$", row$path)) utils::read.csv(row$path) else readRDS(row$path)
}

# ============================================================
# SECTION 2: SHARED ANALYSIS HELPERS
# ============================================================

# Strip the isoform/group suffix from a protein accession string:
# "P62805;Q6DRA6" -> "P62805". Used wherever Leading.razor.protein is
# compared against a reference accession list.
first_accession <- function(x) sub(";.*", "", x)

# TRUE for peptides mapping to one of the six HCoV-229E proteins.
is_viral <- function(accessions) first_accession(accessions) %in% VIRAL_ACCESSIONS

# Per-cell viral load: MEDIAN of the viral peptide rows of a (batch-corrected)
# assay matrix, with all-missing cells set to zero rather than NaN. Defined
# once here because the classification in 04c and the figure in 04d must use
# exactly the same quantity.
viral_load <- function(mat, viral_rows) {
  vs <- apply(mat[viral_rows, , drop = FALSE], 2, median, na.rm = TRUE)
  vs[is.nan(vs)] <- 0
  vs
}

# Significance flag used identically in both arms.
is_significant <- function(padj, logFC) {
  !is.na(padj) & !is.na(logFC) & padj < PADJ_CUTOFF & abs(logFC) >= LFC_CUTOFF
}

# Common theme for manuscript panels, matching the original scripts.
theme_scp <- function(base_size = 14) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      axis.title   = ggplot2::element_text(size = base_size),
      axis.text    = ggplot2::element_text(size = base_size - 2),
      plot.title   = ggplot2::element_text(size = base_size + 2, face = "bold", hjust = 0.5),
      strip.text   = ggplot2::element_text(size = base_size, face = "bold"),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA)
    )
}
