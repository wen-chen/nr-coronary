# nr-coronary

Code and results for:

> Wen Chen, Qinhui Tuo. **Nuclear Receptor Motifs Are Not Prominent in Smooth Muscle State or Coronary Risk Variants in Human Coronary Chromatin.** 2026.

Nuclear receptors are absent from published maps of transcriptional drivers in human coronary artery. This repository reanalyzes public data to ask whether their motifs stand out. It counts nuclear-receptor ChIP experiments, measures receptor expression in coronary single-nucleus RNA data, compares the accessibility of nuclear-receptor motifs with that of all other JASPAR motifs along the smooth muscle cell to fibromyocyte axis, and tests whether variants associated with coronary artery disease (CAD) disrupt nuclear-receptor motifs.

In short, they do not stand out. Apparent associations with cell state depend on which cells are included and on the genes that define the axis.

There are two ways to use it:

| | Redraw the figures | Repeat the whole analysis |
|---|---|---|
| Starts from | tables in `results/` | public raw data |
| Command | `bash run.sh figures` | `bash run.sh all` |
| Download | 76 MB, for Figure 5 only | 9.6 GB |
| Memory | 2 GB | 64 GB (a single step uses up to 31 GB) |
| Time | about 1 minute | about 15 minutes after the download |

Times are from a 24-core Linux workstation.

## Install

Python 3.12 or later:

```bash
git clone https://github.com/wen-chen/nr-coronary.git
cd nr-coronary
python3 -m venv venv && source venv/bin/activate
pip install -r requirements.txt
```

Only step 2 needs R, with the packages Matrix and SeuratObject. The optional step 11 needs the Bioconductor package chromVAR. We tested the code on Linux.

## Redraw the figures

```bash
bash run.sh figures
```

This writes PDF and PNG files to `figures/`. Each figure also has its own script, for example `python3 code/plot_figure3.py`. Figures 1 to 4, S1, and S2 need no download. Figure 5 redraws tables published by two other studies whose licenses do not allow us to redistribute them, so the command first downloads those tables from the publisher.

## Repeat the whole analysis

```bash
python3 code/download.py     # 9.6 GB into data/raw/, each file checked by MD5
bash run.sh all                 # writes to rerun/ and compares the output with results/
```

If `Rscript` is not on your path, set `RSCRIPT=/path/to/Rscript`. To keep the data or the output elsewhere, set `NRC_RAW`, `NRC_WORK`, `NRC_RESULTS`, or `NRC_FIGURES`. `NRC_THREADS` limits the number of threads.

The steps can also be run one at a time, in this order. Run alone, they write to `results/` unless `NRC_RESULTS` is set.

| Step | Script | What it does | Used in |
|---|---|---|---|
| 1 | `01_census.py` | counts nuclear-receptor ChIP experiments in ChIP-Atlas and ReMap 2022 | Figure 1 |
| 2 | `02_rna_detection.R`, `02_rna_stats.py`, `02_rna_state_genes.R` | receptor and enzyme detection by cell type; donor-level tests; genes that mark smooth muscle state | Figures 2, 3 |
| 3 | `03_coronary_matrix.py` | merges 44 snATAC libraries on consensus peaks; quality control | Figure 3 |
| 4 | `04_coronary_annotation.py` | latent semantic indexing, clusters, cell types | Figure 3 |
| 5 | `05_motif_scan.py` | matches 64 main motifs, 77 alternative matrices, and the other 815 JASPAR matrices to peaks | Figures 3, S1, S2 |
| 6 | `06_coronary_trajectory.py` | motif deviations against position on the marker-defined axis; within-sample and by-sex analyses | Figure 3, supplemental table of within-sample correlations |
| 7 | `07_normal_arteries.py` | the same analysis in normal aorta and tibial artery | Figure S2 |
| 8 | `08_variants.py` | caQTL direction concordance; CAD variants against matched common variants | Figures 4, S1 |
| 9 | `09_published_enrichment.py` | parses the enrichment tables of two published studies | Figure 5 |
| 10 | `10_motif_background.py` | compares receptor motifs with all JASPAR motifs, in different cells and on different axes; tests how reliable the axes are; compares cell clusters without an axis; repeats the main comparison in subsets of nuclei | Figures 3, S1, supplemental table of nuclei subsets |
| 11 | `11_chromvar_check.py`, `11_chromvar_run.R` | optional: compares our deviation scores with the R package chromVAR | Methods |

Step 7 needs the output of step 6, and step 10 needs steps 2 and 6. Steps 1, 2, and 9 are independent of the others. `run.sh` does not run step 11; its commands are at the top of the Python script.

Step 8 uses common variants from dbSNP, which we supply as `config/common_snvs.csv.gz`. `make_common_snvs.py` shows how they were extracted.

Steps 3 and 4 start from two files that we supply: the consensus peak set and the cell annotation used in the paper. To derive them again from the raw data, use `bash run.sh all --rebuild`.

## How closely a rerun agrees

`check_results.py` compares every table with the shipped version.

- **Default run.** We tested this in a new Python 3.12 environment. All counts, odds ratios, and expression statistics were identical, trajectory correlations agreed to within 0.002, percentiles to within two ranks, and the figures looked the same. In the per-nucleus tables, 14 of 110,326 nuclei moved by more than 0.002 along the trajectory, because the linear algebra library rounds differently. The check allows for this and prints the number.
- **With `--rebuild`.** The peak set is identical. Clustering depends on rounding in the matrix decomposition, and 2 of 52,058 mesenchymal nuclei changed label in our test. Correlations with the trajectory changed by at most 0.0001, and sex-comparison *P* values by at most 0.02. The UMAP layout also changes; it is used for display only. The check therefore reports differences after a rebuild.
- **ChIP-Atlas and ReMap** are live databases. If ChIP-Atlas has been updated, `download.py` reports it and the counts in step 1 will differ. The shipped `census_*.csv` files hold the version used in the paper.

## What the code does not cover

- The paper also counts how often the two source studies name nuclear receptors in their main text. That was done on the published PDFs, which we cannot share.
- The paper mentions a mouse time course (GSE321762) that failed a negative control and was set aside. It contributes no result and is not included.

## Contents

```
code/       analysis steps 01-11, one plotting script per figure, shared functions (lib.py)
config/     motif lists, marker genes, gene coordinates, common variants, sample sheet, consensus peaks, cell annotation, download list
data/       motif matrices; downloaded files go to data/raw/
results/    all output tables (columns are described in results/README.md)
figures/    figures as published
DATA.md     source, license, and preprocessing of every dataset
```

## Reading the results

- The unit of analysis for group comparisons is the donor or sample, not the nucleus.
- Different matrices for the same factor gave correlations that differed by a median of 0.0808. Smaller differences between motifs should not be interpreted.
- The glucocorticoid, mineralocorticoid, androgen, and progesterone receptors bind the same palindrome. Their motif signals cannot be assigned to one receptor.
- A motif correlation means little by itself. Compare it with the `percentile_*` columns of `all_motif_trajectory.csv`, and compare the three settings.
- Both state axes are imprecise (`axis_reliability.csv`). `cluster_comparison.csv` compares smooth muscle and fibromyocyte clusters within samples and does not depend on an axis.
- Motif accessibility does not measure receptor activity. The results do not show that a receptor has no role in the artery.
- Only 2 CAD variants disrupted a 3-ketosteroid motif, so enrichment of that class is untested rather than absent.

## License and citation

Code is under the MIT License. The data files and figures have their own terms, listed in [DATA.md](DATA.md); the figures are under the same license as the paper. To cite this work, see [CITATION.cff](CITATION.cff). For questions, please open an issue.
