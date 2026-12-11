# 04a_bulk_prep.R
#
# Single-cell proteomics of chemically fixed cells
# BULK HCoV-229E DIFFERENTIAL ABUNDANCE TABLES — no figure
#
# Consolidates the bulk 229E analysis that was previously spread across the
# Bulk/ directory. Writes the limma table and the interferon-stimulated gene
# subset consumed by Figure S18.
#
SEED             <- 1
P_VAL_THRESHOLD  <- 0.05
LOG2FC_THRESHOLD <- 0.5
# FDR-controlled significance: proteins (and the ISG subset) are called on the
# BH-adjusted p-value, matching 2_analysis_229E.R (which already thresholds on
# adj.P.Val) and the S1A volcano, whose y-axis is -log10 adj.P.Val with a dashed
# line at adj.P = 0.05. 
SIG_P_COLUMN     <- "adj.P.Val"
PEP_MAX          <- 0.01     # protein-group PEP filter
QVAL_MAX         <- 0.01     # protein-group q-value filter
MAX_NA_PER_ROW   <- 5        # keep host proteins with < MAX_NA_PER_ROW missing
KNN_K            <- 3        # impute.knn neighbours
UNIPROT_BATCH    <- 250      # accessions per UniProt REST call
UNIPROT_TRIES    <- 3        # download retries per batch (2*attempt s backoff)
VIRAL_PROTEINS   <- c("Envelope_229E", "Membrane_229E", "Nucleocapsid_229E",
                      "ORF_1a_229E", "ORF_1b_229E", "Spike_229E")

set.seed(SEED)

# ---- LIBRARIES --------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(reshape2)
  library(limma)
  library(impute)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})
# AnnotationDbi masks dplyr verbs; restore the ones used below.
select   <- dplyr::select
filter   <- dplyr::filter
mutate   <- dplyr::mutate
rename   <- dplyr::rename
distinct <- dplyr::distinct

# Paths are anchored to config.R; nothing here depends on the working
# directory beyond the repository root.
# after the LIBRARIES block rather than in PARAMETERS.
BULK_DIR <- DIR_BULK229E

# =============================================================================
# 1. LOAD & COLLAPSE DIA PROTEIN REPORT
# =============================================================================
cat("[1] Loading DIA report...\n")
Data <- read.delim(file.path(BULK_DIR, "229E_DIA.tsv"))

# One row per protein group: keep the precursor with the lowest PEP (ties are
# equivalent at protein-group level; slice_sample breaks them arbitrarily).
Data <- Data %>%
  group_by(PG.ProteinGroups) %>%
  filter(PG.PEP == min(PG.PEP)) %>%
  slice_sample(n = 1) %>%
  ungroup()

Data <- Data %>%
  filter(PG.PEP <= PEP_MAX & PG.Qvalue <= QVAL_MAX)

# First accession in the group becomes the protein id / row name.
Data$PG.ProteinGroups <- sub(";.*", "", Data$PG.ProteinGroups)
Data <- Data %>% column_to_rownames("PG.ProteinGroups")

# Columns 7:22 are the 16 PG.Quantity channels
# (Infected 0h x4, Infected 20h x4, Mock 0h x4, Mock 20h x4).
Filtered_data1 <- Data[, 7:22]

# =============================================================================
# 2. SEPARATE VIRAL PROTEINS, FILTER HOST SPARSITY, RE-COMBINE
# =============================================================================
cat("[2] Filtering + column-median normalisation...\n")
matched_rows   <- Filtered_data1[rownames(Filtered_data1) %in% VIRAL_PROTEINS, ]
Filtered_data1 <- Filtered_data1[!rownames(Filtered_data1) %in% VIRAL_PROTEINS, ]

# Keep host proteins with < MAX_NA_PER_ROW missing channels.
NA_count <- rowSums(is.na(Filtered_data1))
subset_dat <- Filtered_data1[NA_count < MAX_NA_PER_ROW, ]

# Viral proteins re-appended at the bottom (kept regardless of sparsity).
Datm_2 <- rbind(subset_dat, matched_rows)
Datm_2 <- data.matrix(Datm_2)

# Column-median normalisation for differential loading.
col_med <- apply(Datm_2, 2, median, na.rm = TRUE)
Datm_3  <- t(t(Datm_2) / col_med)

# =============================================================================
# 3. VIRAL MISSING-VALUE IMPUTATION (draw from lowest 1% of signal)
# =============================================================================
# Pool of the lowest 1% of all normalised values.
melt_vals   <- melt(Datm_3)
low_ordered <- melt_vals[order(melt_vals$value, decreasing = FALSE), ]
n_low       <- round(nrow(low_ordered) * 0.01)
lowest_pool <- low_ordered$value[seq_len(n_low)]

# Viral rows are the final length(VIRAL_PROTEINS) rows (dynamic tail index;
# original hardcoded 6484:6489).
n_all      <- nrow(Datm_3)
viral_idx  <- (n_all - length(VIRAL_PROTEINS) + 1):n_all
viral_data <- Datm_3[viral_idx, ]
host_data  <- Datm_3[-viral_idx, ]

n_missing <- sum(is.na(viral_data))
if (n_missing > 0) {
  viral_data[is.na(viral_data)] <-
    sample(lowest_pool, n_missing, replace = TRUE)
}

Datm_2 <- rbind(host_data, viral_data)

# =============================================================================
# 4. KNN IMPUTATION + ROW-MEAN NORMALISATION
# =============================================================================
cat("[4] impute.knn + row normalisation...\n")
Datm_3 <- impute.knn(Datm_2, k = KNN_K)$data
Datm_4 <- Datm_3 / rowMeans(Datm_3, na.rm = FALSE)

# Reorder to Mock-first (cols 9:16 = Mock, 1:8 = Infected) and label channels.
matt <- Datm_4[, c(9:16, 1:8)]
colnames(matt) <- c("Mock_0h_1", "Mock_0h_2", "Mock_0h_3", "Mock_0h_4",
                    "Mock_20h_1", "Mock_20h_2", "Mock_20h_3", "Mock_20h_4",
                    "Infected_0h_1", "Infected_0h_2", "Infected_0h_3", "Infected_0h_4",
                    "Infected_20h_1", "Infected_20h_2", "Infected_20h_3", "Infected_20h_4")
matt2 <- log2(matt)

# =============================================================================
# 5. LIMMA: INFECTED 20h vs MOCK 20h
# =============================================================================
cat("[5] limma DE (Infected 20h vs Mock 20h)...\n")
de_input <- as.data.frame(matt2) %>%
  rownames_to_column("Protein") %>%
  select(Protein, contains("Infected_20h"), contains("Mock_20h"))

data_matrix <- de_input %>% select(-Protein) %>% as.matrix()
rownames(data_matrix) <- de_input$Protein

infected_samples <- colnames(data_matrix)[grepl("Infected_20h", colnames(data_matrix))]
mock_samples     <- colnames(data_matrix)[grepl("Mock_20h", colnames(data_matrix))]
groups <- factor(
  c(rep("Infected", length(infected_samples)), rep("Mock", length(mock_samples))),
  levels = c("Mock", "Infected"))

design <- model.matrix(~0 + groups)
colnames(design) <- c("Mock", "Infected")

fit       <- lmFit(data_matrix, design)
fit_cont  <- contrasts.fit(fit, makeContrasts(Infected - Mock, levels = design))
fit_cont  <- eBayes(fit_cont)
limma_results <- topTable(fit_cont, number = Inf, adjust.method = "BH") %>%
  rownames_to_column("Protein")

# =============================================================================
# 6. ANNOTATION: gene names, significance, viral flags
# =============================================================================
cat("[6] Annotating (gene names fetched live from UniProt)...\n")
# Accession -> primary gene symbol is gathered fresh from the UniProt REST API
# on every run, rather than read from a frozen Identified_Proteins_List.csv that
# could drift out of date. Only the host accessions actually present in the DE
# table are queried (viral rows are named "*_229E" and are annotated by the
# label_name block below, so they are excluded from the lookup and keep Gene=NA,
# exactly as under the old frozen map).
fetch_uniprot_genes <- function(accs, batch = UNIPROT_BATCH, tries = UNIPROT_TRIES) {
  accs <- unique(accs)
  out  <- vector("list", ceiling(length(accs) / batch))
  for (i in seq_along(out)) {
    chunk <- accs[((i - 1) * batch + 1):min(i * batch, length(accs))]
    url <- paste0("https://rest.uniprot.org/uniprotkb/accessions?accessions=",
                  paste(chunk, collapse = ","),
                  "&fields=accession,gene_primary&format=tsv")
    tf <- tempfile(fileext = ".tsv"); ok <- FALSE
    for (attempt in seq_len(tries)) {
      r <- tryCatch(download.file(url, tf, quiet = TRUE, method = "libcurl"),
                    error = function(e) 1L)
      if (identical(r, 0L) && file.exists(tf) && file.size(tf) > 0) { ok <- TRUE; break }
      Sys.sleep(2 * attempt)
    }
    if (!ok) stop("UniProt fetch failed for batch ", i, " after ", tries, " attempts")
    tab <- read.delim(tf, stringsAsFactors = FALSE, check.names = FALSE)
    unlink(tf)
    out[[i]] <- data.frame(Protein = tab[[1]], Gene = tab[[2]],
                           stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# Host accessions only: drop the named viral rows before querying.
host_acc <- setdiff(limma_results$Protein, VIRAL_PROTEINS)
scp_id_map <- fetch_uniprot_genes(host_acc) %>%
  mutate(Gene = ifelse(Gene == "", NA_character_, Gene)) %>%
  distinct(Protein, .keep_all = TRUE)
n_annot <- sum(host_acc %in% scp_id_map$Protein[!is.na(scp_id_map$Gene)])
cat(sprintf("    UniProt: %d/%d host accessions annotated with a gene symbol\n",
            n_annot, length(host_acc)))
limma_results <- limma_results %>% left_join(scp_id_map, by = "Protein")

sig_p <- limma_results[[SIG_P_COLUMN]]
limma_results$Significance <- "Not Significant"
limma_results$Significance[limma_results$logFC >  LOG2FC_THRESHOLD &
                           sig_p < P_VAL_THRESHOLD] <- "Upregulated"
limma_results$Significance[limma_results$logFC < -LOG2FC_THRESHOLD &
                           sig_p < P_VAL_THRESHOLD] <- "Downregulated"

limma_results <- limma_results %>%
  mutate(
    is_viral = Protein %in% VIRAL_PROTEINS,
    label_name = dplyr::case_when(
      Protein == "ORF_1b_229E"       ~ "ORF 1b",
      Protein == "Envelope_229E"     ~ "Envelope",
      Protein == "ORF_1a_229E"       ~ "ORF 1a",
      Protein == "Membrane_229E"     ~ "Membrane",
      Protein == "Spike_229E"        ~ "Spike",
      Protein == "Nucleocapsid_229E" ~ "Nucleocapsid",
      TRUE ~ NA_character_))

# =============================================================================
# 7. ISG CATEGORY (org.Hs.eg.db replaces biomaRt)
# =============================================================================
# ISG membership is defined by a curated interferon signature: the union of
# MSigDB Hallmark INTERFERON_ALPHA_RESPONSE and INTERFERON_GAMMA_RESPONSE
# (type I + type II). This replaces the former DE_results_WT_IFN_vs_WT_Mock.tsv,
# which was NOT an ISG list -- it was the full 7030-gene tested background of an
# IFN-vs-Mock contrast (3939 genes DOWN, adj.P up to 1.0), all of which the old
# code flagged as "ISG".
#
# For reproducibility the signature is pulled LIVE from MSigDB via msigdbr
# (downloads from zenodo.org on first use, then package-cached). On success the
# local snapshot Bulk/ISG_reference_Hallmark.csv is refreshed; if the package or
# network is unavailable the run falls back to that snapshot so the pipeline
# still completes offline. Symbols are mapped to UniProt via org.Hs.eg.db below.
cat("[7] ISG signature: MSigDB Hallmark IFN-alpha + IFN-gamma...\n")
ISG_REF_CSV <- file.path(BULK_DIR, "ISG_reference_Hallmark.csv")
isg_symbols <- tryCatch({
  suppressMessages(library(msigdbr))
  h   <- msigdbr(species = "Homo sapiens", collection = "H")
  scol <- if ("gene_symbol" %in% colnames(h)) "gene_symbol" else "human_gene_symbol"
  a <- unique(h[h$gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE", scol, drop = TRUE])
  g <- unique(h[h$gs_name == "HALLMARK_INTERFERON_GAMMA_RESPONSE", scol, drop = TRUE])
  syms <- sort(union(a, g))
  # refresh the offline snapshot (Symbol + which set(s))
  ref <- rbind(data.frame(Symbol = a, Set = "IFN_alpha", stringsAsFactors = FALSE),
               data.frame(Symbol = g, Set = "IFN_gamma", stringsAsFactors = FALSE))
  ref <- aggregate(Set ~ Symbol, ref, function(x) paste(sort(unique(x)), collapse = ";"))
  save_diagnostic_table("ISG_reference_Hallmark.csv", ref[order(ref$Symbol), ])
  cat(sprintf("      pulled %d symbols live from MSigDB (%d IFN-a, %d IFN-g); snapshot refreshed.\n",
              length(syms), length(a), length(g)))
  syms
}, error = function(e) {
  cat(sprintf("      msigdbr unavailable (%s); falling back to snapshot %s\n",
              conditionMessage(e), basename(ISG_REF_CSV)))
  unique(read.csv(ISG_REF_CSV)$Symbol)
})

isg_map <- suppressMessages(
  AnnotationDbi::select(org.Hs.eg.db, keys = isg_symbols,
                        keytype = "SYMBOL", columns = "UNIPROT"))
isg_uniprot <- unique(na.omit(isg_map$UNIPROT))

limma_results <- limma_results %>%
  mutate(Category = ifelse(Protein %in% isg_uniprot, "ISG", "Other"))

# =============================================================================
# 8. WRITE OUTPUTS
# =============================================================================
cat("[8] Writing CSVs...\n")
# Significant-ISG subset: two-sided (|logFC| > threshold), since 229E net-
# SUPPRESSES ISGs at the proteome level (coronavirus IFN antagonism) rather than
# inducing them -- the significant ISGs are down-regulated. S1 reads only nrow();
# rendered panels use Category.
isg_hits <- limma_results %>%
  filter(Category == "ISG" &
         .data[[SIG_P_COLUMN]] < P_VAL_THRESHOLD & abs(logFC) > LOG2FC_THRESHOLD)

save_object("bulk229e_hits", limma_results)
save_object("bulk229e_isg", isg_hits)

# ---- summary ----------------------------------------------------------------
cat(sprintf(
  "Done. proteins=%d  up=%d  down=%d  viral=%d  ISG(category)=%d  ISG_sig=%d\n",
  nrow(limma_results),
  sum(limma_results$Significance == "Upregulated"),
  sum(limma_results$Significance == "Downregulated"),
  sum(limma_results$is_viral),
  sum(limma_results$Category == "ISG"),
  nrow(isg_hits)))
