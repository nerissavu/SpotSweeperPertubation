#!/usr/bin/env bash
# Download raw HCC Visium-HD tarballs (GEO GSE238264) into data/raw/.
#
# Usage:
#   bash scripts/download_data.sh
#
# Existing files are skipped. Re-run safely after partial downloads.

set -euo pipefail

cd "$(dirname "$0")/.."
mkdir -p data/raw

# GEO sample accession -> short sample name used in this repo.
declare -A SAMPLES=(
  [GSM7661255]=HCC1R
  [GSM7661256]=HCC2R
  [GSM7661257]=HCC3R
  [GSM7661258]=HCC4R
  [GSM7661259]=HCC5NR
  [GSM7661260]=HCC6NR
  [GSM7661261]=HCC7NR
)

base="https://ftp.ncbi.nlm.nih.gov/geo/samples"

for gsm in "${!SAMPLES[@]}"; do
  name=${SAMPLES[$gsm]}
  # GEO bucket: replace the last 3 digits of the accession with "nnn".
  bucket="${gsm:0:7}nnn"
  out="data/raw/${gsm}_${name}.tar.gz"
  if [[ -f "$out" ]]; then
    echo "[skip] $out already present"
    continue
  fi
  url="${base}/${bucket}/${gsm}/suppl/${gsm}_${name}.tar.gz"
  echo "[fetch] $url"
  wget --show-progress -O "$out" "$url" || { rm -f "$out"; exit 1; }
done

echo
echo "Done. Raw tarballs are in data/raw/."
echo "Next: open notebooks/qc_all_samples.ipynb and run end-to-end."
