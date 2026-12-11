# scpFixation_2026
Repository for the Holmes et al. paper "Chemical fixation enables single-cell proteomics of infectious virus-containing samples"

Uploading in progress, please check back in a few days!

This repository contains analysis code for the manuscript. It regenerates every figure in
the paper from the deposited raw data.

## What is here

| Stage | Contents | Figures |
|---|---|---|
| `00_prepare/` | cellenONE image annotation, AlphaFold structural cache | — |
| `01_bulk_hek_a549/` | bulk HEK-293T / A549 library-free DIA | Fig. 1, S1–S4 |
| `02_scp_hek_a549/` | single-cell TMTpro DDA, four fixation conditions | Fig. 2, 3, S5–S17 |
| `03_inactivation/` | TCID50 viral inactivation | Fig. 4 |
| `04_scp_229e/` | HCoV-229E infection, bulk and single-cell | Fig. 5, S18–S21 |

`config.R` holds every path, threshold and the output registry.
`helpers.R` holds shared functions. `run_all.R` runs the pipeline in order.

Mass spectrometry data are deposited at PRIDE:

- **PXD078889** — bulk and single-cell HEK-293T / A549 fixation series
- **PXD079135** — HCoV-229E infection, bulk and single-cell

Raw files are not tracked in git (`data/` is gitignored).

**Run scripts from the repository root**, not from inside a stage folder

## Running

From a shell:

```sh
Rscript run_all.R          # everything, in order
Rscript run_all.R 02 04    # selected stages
```

From inside an R session (RStudio and similar):

```r
source("run_all.R")                            # everything
STAGES <- c("02", "04"); source("run_all.R")   # selected stages
```

## Scripts
Note that while you can run individual sections, they should be run in order. 

### 00_prepare
| Script | Purpose | Output |
|---|---|---|
| `00a_cellenone_hek_a549.R` | scpImaging doublet detection and phenotyping, HEK/A549 | updated annotation |
| `00b_cellenone_229e.R` | the same for the 229E arm | updated annotation |
| `00c_structural_cache.R` | per-residue AlphaFold accessibility and pLDDT | `structural_data_cache.rds` |

### 01_bulk_hek_a549
| Script | Purpose | Output |
|---|---|---|
| `01a_qc_overview.R` | DIA QC, normalisation, PCA | **Fig. S1**, filtered protein object |
| `01b_supp_qc.R` | identification counts, replicate correlation, CV | **Fig. S2** |
| `01c_modified_peptides.R` | open search for formaldehyde adducts | **Fig. S3** |
| `01d_fixation_bias.R` | accessibility, disorder, histone, compartment tests | **Fig. S4** |
| `01e_differential.R` | limma: cell type, and fixed vs unfixed | DA tables |
| `01f_main_figure.R` | eleven-panel bulk figure | **Fig. 1** |

### 02_scp_hek_a549
| Script | Purpose | Output |
|---|---|---|
| `02a_scplainer_condition.R` | per-condition processing, run four times | **Fig. S5–S16**, four `sce` objects |
| `02b_main_figure_identity.R` | APCA per condition plus marker heatmap | **Fig. 2** |
| `02c_main_figure_performance.R` | eleven-panel performance figure | **Fig. 3** |
| `02d_structural_bias.R` | single-cell counterpart of S4 | **Fig. S17** |

### 03_inactivation
| Script | Purpose | Output |
|---|---|---|
| `03a_tcid50.R` | TCID50 across fixation regimes, two viruses | **Fig. 4** |

### 04_scp_229e
| Script | Purpose | Output |
|---|---|---|
| `04a_bulk_prep.R` | bulk 229E limma and ISG subset | DA tables |
| `04b_scplainer_229e.R` | 229E single-cell processing and model | **Fig. S19–S21**, modelled object |
| `04c_classification.R` | viral-load classes, pseudotime, peptide object | classification objects |
| `04d_main_figure.R` | eight-panel 229E figure | **Fig. 5** |
| `04e_supp_bulk_229e.R` | bulk 229E differential abundance | **Fig. S18** |

Initial code by Stephen Holmes, further analysis Ed Emmott. Claude Code was used to support consolidation and organisation of the final scripts. 
