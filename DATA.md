# Data sources

All input data are public. `python3 code/download.py` fetches every file that is not in this repository and checks it by MD5; the links, sizes, and checksums are in `config/downloads.csv`. No registration is needed.

To download by hand, save each file as `data/raw/<group>/<file>`, using the names in that table, and run `python3 code/download.py --check`.

## Overview

| Dataset | Group | Size | Used in | In this repository |
|---|---|---|---|---|
| Coronary artery snATAC, GSE175621 (44 libraries) | `coronary` | 0.84 GB | steps 3-6, 8 | derived results |
| Coronary artery snRNA, GSE328800 | `rna` | 3.7 GB | step 2 | derived results |
| Normal aorta and tibial artery snATAC, GSE184462 | `arteries` | 3.8 GB | step 7 | derived results |
| ChIP-Atlas experiment list | `census` | 0.39 GB | step 1 | nuclear-receptor rows |
| ReMap 2022 | queried online | none | step 1 | dataset counts |
| Human genome hg38 | `genome` | 0.84 GB | steps 5, 8 | no |
| Turner et al 2022, Supplementary Data 3 | `published` | 36 KB | step 9 | **no: not redistributable** |
| Amrute et al 2026, Supplementary Tables | `published` | 76 MB | steps 8, 9 | **no: not redistributable** |
| dbSNP 155 Common variants in the coronary peaks | in `config/` | 3 MB | step 8 | yes |
| JASPAR 2024 motifs | in `data/motifs/` | 1 MB | steps 5, 8 | yes |
| HOCOMOCO v11 motifs | in `data/motifs/` | 0.4 MB | step 5 | yes |

## Files that we do not redistribute

**Turner et al 2022** ([doi:10.1038/s41588-022-01069-0](https://doi.org/10.1038/s41588-022-01069-0)), Supplementary Data 3. The article is under an exclusive license to the publisher.
Step 9 reads the sheet (header in row 4), which holds −log10 *P* for 332 HOMER motifs in 9 cell types, and ranks the motifs within each cell type. Motifs with the HOMER family label "NR" count as nuclear receptors.

**Amrute et al 2026** ([doi:10.1038/s41586-026-11275-z](https://doi.org/10.1038/s41586-026-11275-z)), Supplementary Tables 1-50. The article is under CC BY-NC-ND 4.0, which does not allow adapted versions to be shared.

- Step 8 reads the caQTL lead variants and the CAD variant sets, and scores each variant against the 64 motifs. Scores for single variants are written to `work/`; only the summary tables are in `results/`.
- Step 9 reads Supplementary Table 38, the enrichment of 100 transcription-factor target sets. A spreadsheet had converted three gene-set overlaps to dates ("4/76" to "Apr-76"). The script restores them and checks every overlap against the listed genes.

The parsed tables go to `work/`, which git ignores. Please do not commit them.

## Preprocessing of the other data

**GSE175621.** Input is the filtered peak-by-cell matrix of each library. Peaks of all libraries are merged into 158,514 consensus peaks (`config/consensus_peaks.bed.gz`), and counts are transferred to them. After quality control, 107,321 peaks and 77,536 nuclei from 43 libraries remain; GSM5342798 is lost because it has almost no nuclei. The sample sheet is `config/coronary_samples.csv`. The sex comparison uses 42 samples, because GSM5342802 has only 7 mesenchymal nuclei.

**GSE328800.** Input is the authors' annotated Seurat object, with their cell types. `results/rna_donors.csv` keeps only the sample name, sex, and whether the donor was younger than 18; other donor details are in the GEO record.

**GSE184462.** Input is the fragment files of four aortas and two tibial arteries, with the authors' cell metadata. Fragments are counted on the coronary peaks. The six samples come from four donors; donor identity is not in GEO and was taken from the parallel ENCODE records (see `DONOR` in `code/07_normal_arteries.py`).

**dbSNP 155.** `config/common_snvs.csv.gz` holds the 224,998 single-nucleotide variants of the UCSC track dbSnp155Common that lie in the 107,321 coronary peaks and have a minor allele frequency of at least 1% in the 1000 Genomes data. `code/make_common_snvs.py` repeats the extraction (2-GB download, needs pyBigWig).

**ChIP-Atlas.** Experiments with a nuclear receptor as antigen, for hg38 and mm10, are in `results/census_chipatlas_nr_experiments.csv`. The receptor list is `config/nuclear_receptors.txt`.

**ReMap 2022.** `python3 code/01_census.py --remap` queries the ReMap interface for each receptor and keeps the number of datasets.

**Gene coordinates.** Coordinates in `config/marker_genes.csv` and `config/gene_bodies.csv.gz` are those of the longest RefSeq transcript on hg38 (UCSC refGene).

## Terms

| Files | Terms |
|---|---|
| Code | MIT |
| `data/motifs/JASPAR2024_*` | CC BY 4.0, [JASPAR](https://jaspar.elixir.no/) |
| `data/motifs/HOCOMOCOv11_*` | WTFPL or CC BY, as stated by [HOCOMOCO](https://hocomoco14.autosome.org/downloads) for the collection |
| `config/common_snvs.csv.gz` | public domain, [dbSNP](https://www.ncbi.nlm.nih.gov/snp/); positions selected by us |
| `results/census_chipatlas_nr_experiments.csv` | CC BY 4.0, [ChIP-Atlas](https://chip-atlas.org/); rows selected and tissue labels grouped by us |
| `results/census_remap.csv` | counts from [ReMap 2022](https://remap.univ-amu.fr/), CC BY-NC 4.0 |
| Our other tables in `results/` and `config/` | CC BY 4.0 |
| `figures/` | same license as the paper; not covered by the MIT or CC BY licenses above |

Please also cite the original studies when you use their data. Full references are in the paper.
