#!/usr/bin/env bash
# Run SpotSweeper findArtifacts() on one real Visium sample.
# Always invokes from the repo root so paths in the R script resolve correctly,
# regardless of where you call this script from.
#
# Usage:
#   scripts/run_spotsweeper.sh <input_dir>
#
# Example:
#   scripts/run_spotsweeper.sh data/processed/visium/HCC1R/outs
#
# Output: data/processed/<sample_id>_with_artifacts_hdf5/  (sample_id derived from <input_dir>'s parent name)

set -euo pipefail

cd "$(dirname "$0")/.."

input_dir="${1:?Usage: $0 <input_dir>  (e.g. data/processed/visium/HCC1R/outs)}"

exec Rscript src/R/spotsweeper_artifacts.R "$input_dir"
