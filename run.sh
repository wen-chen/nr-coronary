#!/usr/bin/env bash
# bash run.sh figures   redraw the figures from results/ (about 1 minute; downloads 76 MB for Figure 5)
# bash run.sh all       repeat the whole analysis from the raw data into rerun/ and compare it with results/
#                    (download first: python3 code/download.py)
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
plots() { local p=(); for f in 1 2 3 4 5 S1 S2; do "$PY" "code/plot_figure$f.py" & p+=($!); done; for i in "${p[@]}"; do wait "$i"; done; }
case "${1:-}" in
  figures)
    "$PY" code/download.py published
    "$PY" code/09_published_enrichment.py > /dev/null
    plots ;;
  all)
    shift                                       # extra option: --rebuild (see README)
    export NRC_RESULTS="${NRC_RESULTS:-$PWD/rerun/results}" NRC_FIGURES="${NRC_FIGURES:-$PWD/rerun/figures}"
    mkdir -p "$NRC_RESULTS"
    "$PY" code/download.py --check
    "$PY" code/01_census.py --remap
    "${RSCRIPT:-Rscript}" code/02_rna_detection.R "${NRC_RAW:-data/raw}/rna/GSE328800_coronary_RNA_annotated.rds" "$NRC_RESULTS"
    "${RSCRIPT:-Rscript}" code/02_rna_state_genes.R "${NRC_RAW:-data/raw}/rna/GSE328800_coronary_RNA_annotated.rds" "$NRC_RESULTS"
    "$PY" code/02_rna_stats.py
    "$PY" code/03_coronary_matrix.py "$@"
    "$PY" code/04_coronary_annotation.py "$@"
    "$PY" code/05_motif_scan.py
    "$PY" code/06_coronary_trajectory.py
    "$PY" code/07_normal_arteries.py
    "$PY" code/08_variants.py
    "$PY" code/09_published_enrichment.py
    "$PY" code/10_motif_background.py
    plots
    "$PY" code/check_results.py "$NRC_RESULTS" ;;
  *) sed -n '2,5p' "$0"; exit 1 ;;
esac
