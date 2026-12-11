# run_all.R
#
# Orchestrator for the fixation SCP analysis. Runs every stage in order and
# verifies that each manuscript figure was produced.
#
# Usage, from a shell:
#         Rscript run_all.R            # everything
#         Rscript run_all.R 02 04      # selected stages only
#
# Usage, from inside an R session:
#         source("run_all.R")                      # everything
#         STAGES <- c("02", "04"); source("run_all.R")   # selected stages only
#
# (commandArgs() sees nothing when the file is source()d, so the STAGES
# variable is the interactive equivalent of the command-line arguments.)
#
# Stages:
#   00  prepare   cellenONE morphology annotation, structural cache
#   01  bulk HEK/A549 (DIA)            -> Fig 1, Fig S1-S4
#   02  SCP HEK/A549 (TMTpro DDA)      -> Fig 2, Fig 3, Fig S5-S17
#   03  viral inactivation (TCID50)    -> Fig 4
#   04  SCP HCoV-229E                  -> Fig 5, Fig S18-S21

source("config.R")
source("helpers.R")

# ============================================================
# PRE-Run: the registry must name exactly one owner per path
# ============================================================
dup <- OUTPUTS$path[duplicated(OUTPUTS$path)]
if (length(dup))
  stop("Output registry has more than one owner for: ",
       paste(unique(dup), collapse = ", "),
       "\nEvery output must be written by exactly one script.")

message(sprintf("Output registry: %d paths, all uniquely owned.", nrow(OUTPUTS)))

# ============================================================
# RUN STAGES
# ============================================================
stages <- c("00_prepare", "01_bulk_hek_a549", "02_scp_hek_a549",
            "03_inactivation", "04_scp_229e")

codes     <- substr(stages, 1, 2)
requested <- if (exists("STAGES", inherits = TRUE)) as.character(STAGES) else commandArgs(trailingOnly = TRUE)

if (length(requested)) {
  requested <- sprintf("%02d", suppressWarnings(as.integer(requested)))
  unknown   <- setdiff(requested, codes)
  if (length(unknown))
    stop("Unknown stage(s): ", paste(unknown, collapse = ", "),
         ". Valid stages are ", paste(codes, collapse = ", "), ".", call. = FALSE)
  stages <- stages[codes %in% requested]
}
message("Running stage(s): ", paste(substr(stages, 1, 2), collapse = ", "))

# The repository root is the working directory for every script. A stray
# setwd() would silently break every relative path in the scripts that follow,
# so the directory is captured here and checked rather than trusted.
PROJECT_ROOT <- normalizePath(getwd())

# ---- Isolation ---------------------------------------------------------------
# Each script runs in its OWN R process, which is how they were written and
# originally validated. Running them all in one session shares the package
# search path between them, and two of them need incompatible packages:
# 01e_differential.R attaches UpSetR while 01f_main_figure.R and
# 02c_main_figure_performance.R need ComplexUpset, and both export an upset()
# with a different signature. Whichever is attached last wins, so in a shared
# session one of them silently calls the wrong function.
#
# Scripts never pass data in memory — everything goes through the registry as
# files — so isolation costs only R start-up time. Set ISOLATE <- FALSE to run
# everything in this session instead (faster, but reintroduces masking).
ISOLATE <- TRUE
RSCRIPT <- file.path(R.home("bin"), "Rscript")

run_one <- function(path) {
  if (!ISOLATE) {
    source(path, local = new.env(), chdir = FALSE)
    if (!identical(normalizePath(getwd()), PROJECT_ROOT)) {
      warning(basename(path), " changed the working directory -- restoring.", call. = FALSE)
      setwd(PROJECT_ROOT)
    }
    return(invisible(NULL))
  }
  code <- sprintf('source("config.R"); source("helpers.R"); source("%s")', path)
  status <- system2(RSCRIPT, args = c("-e", shQuote(code)))
  if (!identical(as.integer(status), 0L))
    stop(basename(path), " failed (exit status ", status, "). ",
         "Fix it and re-run that stage with: Rscript run_all.R ",
         substr(basename(dirname(path)), 1, 2), call. = FALSE)
  invisible(NULL)
}

for (stage in stages) {
  scripts <- sort(list.files(stage, pattern = "\\.R$", full.names = TRUE))
  message("\n=== ", stage, " (", length(scripts), " scripts) ===")
  for (s in scripts) {
    message("--> ", basename(s))
    run_one(s)
  }
}

# ============================================================
# POST-Run: every manuscript figure must exist
# ============================================================
figs    <- OUTPUTS[grepl("^Fig", OUTPUTS$id), ]
missing <- figs[!file.exists(figs$path), ]

if (nrow(missing)) {
  message("\nMISSING FIGURES:")
  for (i in seq_len(nrow(missing)))
    message(sprintf("  %-8s %s  (owner: %s)",
                    missing$id[i], missing$path[i], missing$owner[i]))
  stop(nrow(missing), " manuscript figure(s) were not produced.")
}

message(sprintf("\nComplete. All %d manuscript figures present in %s/.",
                nrow(figs), DIR_FIGURES))

# ============================================================
# POST-Run: warn about outputs older than the script that owns them
# ============================================================
src_of <- function(owner) {
  hit <- list.files(stages, pattern = paste0("^", owner, "$"), full.names = TRUE)
  if (length(hit)) hit[1] else NA_character_
}
have  <- OUTPUTS[file.exists(OUTPUTS$path), ]
srcs  <- vapply(have$owner, src_of, character(1))
stale <- have[!is.na(srcs) &
              file.mtime(have$path) < file.mtime(ifelse(is.na(srcs), have$path, srcs)), ]

if (nrow(stale)) {
  message("\nOUTPUTS OLDER THAN THE SCRIPT THAT WRITES THEM (", nrow(stale), "):")
  for (o in unique(stale$owner))
    message(sprintf("  %-34s %s", o,
                    paste(stale$id[stale$owner == o], collapse = ", ")))
  message("Re-run those stages if the edit changed what the script computes.")
} else {
  message("Every output post-dates the script that writes it.")
}
