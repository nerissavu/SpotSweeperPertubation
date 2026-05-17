#!/usr/bin/env bash
# Run SpotSweeper findArtifacts() on one simulated dryspot sample and write
# per-sample plots / RDS / CSV under results/. Always invokes from the repo
# root so the R script's relative paths resolve correctly, regardless of where
# you call this script from.
#
# Usage:
#   scripts/run_hangnail.sh <dryspot_dir>
#
# Example:
#   scripts/run_hangnail.sh data/processed/simulated_dryspot_output/HCC5NR_mild_dryspot_2
#   scripts/run_hangnail.sh data/processed/simulated_dryspot_output/HCC5NR_extreme_dryspot_2
#
# Output filenames are derived from the input dir's basename, e.g.
#   results/spotsweeper_HCC5NR_mild_dryspot_2.png
#   results/spe_HCC5NR_mild_dryspot_2_spotsweeper.rds
#   results/spe_HCC5NR_mild_dryspot_2_plot_data.csv

set -euo pipefail

cd "$(dirname "$0")/.."

input_dir="${1:?Usage: $0 <dryspot_dir>  (e.g. data/processed/simulated_dryspot_output/HCC5NR_mild_dryspot_2)}"

exec Rscript src/R/run_hangnail.R "$input_dir"
