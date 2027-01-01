# Result tables

Shared columns. `class` is NR (nuclear receptor) or CTL (control transcription factor). `group` splits the nuclear receptors into `ketosteroid` (glucocorticoid, mineralocorticoid, androgen, and progesterone receptors) and `other_NR`. `rho` is the Spearman correlation between a motif's deviation z score and position along the smooth muscle cell to fibromyocyte axis defined by marker genes; positive values mean that accessibility rises toward the fibromyocyte end. `p` is unadjusted and `q` is adjusted by the Benjamini-Hochberg method.

*P* values of pooled correlations treat nuclei as observations and are very small for almost every motif. Use effect sizes and the sample-level tables for interpretation.

## Step 1: public ChIP experiments (Figure 1)

| File | Content |
|---|---|
| `census_chipatlas_nr_experiments.csv` | one row per nuclear-receptor experiment in ChIP-Atlas |
| `census_by_tissue.csv`, `census_by_receptor.csv` | human experiments by tissue class and by receptor |
| `census_totals.csv` | totals by genome: all records, transcription-factor records, vascular transcription-factor records, nuclear-receptor experiments, vascular experiments |
| `census_remap.csv` | datasets by receptor in ReMap 2022 (taxid 9606, human; 10090, mouse) |

## Step 2: expression in coronary artery (Figure 2)

| File | Content |
|---|---|
| `rna_detection.csv` | detection rate by gene and cell type; `percentile_vs_matched` ranks it among 200 genes of similar overall abundance |
| `rna_donor_level.csv` | detection rate by donor, cell type, and gene |
| `rna_donors.csv` | sex of each donor, and whether the donor was younger than 18 |
| `rna_smc_vs_modulated_smc.csv` | paired change within donors from smooth muscle cells to modulated smooth muscle cells, in percentage points |
| `rna_sex.csv` | female and male donors compared |
| `rna_state_genes.csv` | genes that differ between smooth muscle and modulated smooth muscle cells within 35 donors; `share_up` is the fraction of donors with a higher value in modulated cells |

Columns ending in `_adults_only` repeat the test without donors younger than 18.

## Steps 3 to 6: coronary chromatin (Figure 3)

| File | Content |
|---|---|
| `coronary_peaks.bed.gz` | the 107,321 peaks analyzed; no header |
| `motif_thresholds.csv` | score threshold and number of matched peaks for each matrix; `set` is main, alternative, or background (the other JASPAR matrices) |
| `motif_hits.npz` | peaks by 64 motifs, sparse; motifs are in the order of `config/motifs.csv` |
| `coronary_nuclei.csv.gz` | one row per nucleus: sample, cell type, UMAP, axis position, marker accessibility (counts per 10,000) |
| `coronary_nuclei_motif_z.npz` | deviation z scores, motifs by nuclei, in the row order of the previous file; read with `load_nuclei()` in `code/lib.py` |
| `coronary_motif_trajectory.csv` | 64 main motifs on the marker-defined axis: `rho`, mean z by sextile, comparison by sex, mean z by cell type |
| `coronary_within_sample.csv` | correlations calculated within each sample (supplemental table) |
| `coronary_alternative_matrices.csv` | `rho` for 77 alternative matrices of 18 factors |

## Step 10: comparison with all JASPAR motifs (Figures 3 and S1)

Three settings: `all_marker`, all mesenchymal nuclei on the marker-defined axis; `smc_marker`, only smooth muscle and fibromyocyte clusters, same axis; `smc_rna`, the same nuclei on an axis defined by RNA-derived genes.

| File | Content |
|---|---|
| `all_motif_trajectory.csv` | 879 matrices: `rho`, median within-sample `rho`, samples with the same sign, and percentile of the absolute `rho` among the 808 matrices of other factors, in each setting; `peak_matched_percentile_*` uses only the 100 other matrices closest in number of matched peaks; `cluster` groups similar motifs |
| `motif_background_tests.csv` | nuclear-receptor motifs compared with the others |
| `trajectory_validation.csv` | correlation of the marker-defined axis with RNA-derived genes that did not define it |
| `axis_reliability.csv`, `axis_reliability_splits.csv` | agreement between two axes built from random halves of the same genes, and correlation with the held-out genes; 200 splits |
| `depth_sensitivity.csv` | the first setting repeated in subsets of nuclei chosen by sequencing depth, and without the largest sample (supplemental table) |
| `cluster_comparison.csv` | mean deviation in fibromyocyte minus smooth muscle clusters within each of 40 samples: median difference, one-sample t statistic, Wilcoxon *P*, and percentiles among the 808 other matrices |
| `trajectory_sextiles.csv` | mean accessibility of the gene sets by sextile |
| `axis_sensitivity.csv` | `rho` of the 12 highlighted motifs on 8 axes, before and after adjustment for technical covariates |

## Step 11: comparison with chromVAR (optional)

| File | Content |
|---|---|
| `chromvar_comparison.csv` | correlation of z scores (`r_z`) and `rho` from both implementations, in 5,000 nuclei |

## Step 7: normal arteries (Figure S2)

| File | Content |
|---|---|
| `aorta_nuclei*`, `tibial_nuclei*` | the same per-nucleus data for normal aorta and tibial artery |
| `normal_artery_comparison.csv` | `rho` in each vessel; `retention` is the absolute value of `rho` divided by its absolute coronary value, for motifs with a coronary value above 0.08 |
| `count_convention_sensitivity.csv` | `rho` when cut sites, binarized counts, or overlapping fragments are counted. The coronary data exist only as one count matrix, so `fragment_coronary` equals `cut_coronary` |

## Step 8: genetic variants (Figure 4)

| File | Content |
|---|---|
| `variant_input_checks.csv` | number of input variants and peaks, and check of alleles against hg38 |
| `caqtl_location.csv`, `caqtl_distance_histogram.csv` | position of caQTL lead variants relative to their peak |
| `caqtl_motif_concordance.csv`, `caqtl_class_concordance.csv` | how often the allele that strengthens a motif also increases accessibility |
| `caqtl_all_motifs.csv` | the same for every JASPAR matrix with at least 5 informative variants |
| `gwas_matched_classes.csv`, `gwas_matched_motifs.csv` | main test: motif disruption by CAD variants compared with matched common variants; confidence intervals resample independent regions. The subset `all, without 3 short motifs` leaves out SOX10, Nr1H2, and Nr1h3, which match far more peaks than the others |
| `gwas_matched_balance.csv` | allele frequency, GC content, and substitution types of both sets |
| `gwas_class_enrichment.csv`, `gwas_motif_enrichment.csv` | sensitivity analysis: motif disruption by CAD variants compared with random variants in the same peaks; `detectable_or` is the smallest odds ratio detectable with 80% power |

## Step 9: published enrichment results (Figure 5)

| File | Content |
|---|---|
| `published_enrichment_summary.csv` | counts and tests quoted in the paper; the source tables are not redistributed (see `DATA.md`) |
