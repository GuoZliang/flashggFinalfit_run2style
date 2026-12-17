#!/usr/bin/env bash
# Reuse the conventional signal fits and per-category cards without replacing
# the nominal backgrounds. Build four-truth workspaces in an external directory.
set -eo pipefail
repo=$(cd "$(dirname "$0")/../../.." && pwd)
source "$repo/setup.sh"
: "${ROOT_IO:?Export ROOT_IO before running}"
: "${WORK:?Choose an external work directory}"
base=$(realpath -m "$WORK")/single
analysis=$(realpath "${ANALYSIS_DIR:-$repo}")
input=$(realpath "$ROOT_IO")/tuples/split_tuples
case "$base" in "$repo"/*) echo 'Choose WORK outside the checkout' >&2; exit 2;; esac
ulimit -s unlimited
mkdir -p "$base"
cd "$base"
for group in ggH VBF; do
  count=6
  if [[ $group == VBF ]]; then count=5; fi
  cats=()
  for ((i=1;i<=count;i++)); do
    cat=${group}cat$i
    cats+=("$cat")
    card=Datacard_tutorial_${cat}_mu_inclusive
    test -s "$analysis/Combine/$card.root" || { echo "Run run_fits.sh first. Missing $card.root" >&2; exit 1; }
    cp "$analysis/Combine/$card.root" "$card.root"
  done
  mkdir -p "$group/plots"
  "$repo/Background/bin/fTest" -i "$input/$group/ws/allData_combined.root" \
    -f "$(IFS=,; echo "${cats[*]}")" --saveMultiPdf "$base/$group/background.root" \
    --outDir "$base/$group/plots" -d "$base/$group/fTest.dat" --isData 1 \
    --year all --catOffset 0 --nBinsPerGeV 4 --fitForToy
  for cat in "${cats[@]}"; do
    card=Datacard_tutorial_${cat}
    test -s "$base/$group/CMS-HGG_multipdf_$cat.root"
    awk -v sig="$analysis/Combine/Models/signal" -v bkg="$base/$group" '
      $1=="shapes" {
        if ($2=="data_obs" || $2=="bkg_mass") $4=bkg "/CMS-HGG_multipdf_" $3 ".root"
        else { n=split($4,parts,"/"); $4=sig "/" parts[n] }
      }
      {print}
    ' "$analysis/Combine/$card.txt" > "${card}_toy.txt"
    text2workspace.py "${card}_toy.txt" -m 125 -o "${card}_mu_inclusive_toy.root"
  done
done
