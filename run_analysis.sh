#!/usr/bin/env bash
# run_analysis.sh -- full reproduction pipeline for
# "Ranking allele-specific DNA probes using the stability of uninterrupted matched segments"
#
#   1. code/build_scores.py    raw panel data -> results/master_scores.csv
#   2. code/s_tables.py        -> results/supplementary/S*.csv  (computed tables)
#   3. code/make_figures.R     -> figures/fig3..fig5.png
#
# Requirements: Python >= 3.9 with pandas, numpy, scipy and the ViennaRNA 2.8
# Python bindings (pip install ViennaRNA-py or conda install -c bioconda viennarna);
# R >= 4.2 with ggplot2, dplyr, tidyr.
#
# Usage: bash code/run_analysis.sh   (from the repository root)

set -euo pipefail
cd "$(dirname "$0")/.."

echo "[1/3] scoring panels -> results/master_scores.csv"
python3 code/build_scores.py

echo "[2/3] building supplementary tables -> results/supplementary/"
python3 code/s_tables.py

echo "[3/3] rendering figures -> figures/"
Rscript code/make_figures.R

echo "done. Tables in results/supplementary/, figures in figures/."
