#!/usr/bin/env bash
# Run from a CMSSW shell. All fit products live in the caller's work area.
set -eo pipefail
repo=$(cd "$(dirname "$0")" && pwd)
source "$repo/setup.sh"
: "${ROOT_IO:?Set ROOT_IO to the directory containing tuples/}"
: "${WORK:?Set WORK to an external analysis directory}"
mkdir -p "$WORK"
work=$(realpath "$WORK")
input=$(realpath "$ROOT_IO")/tuples/split_tuples/ggH
cats=ggHcat1,ggHcat2,ggHcat3,ggHcat4,ggHcat5,ggHcat6
ulimit -s unlimited
case "$work" in "$repo"|"$repo"/*) echo "Choose WORK outside the source tree" >&2; exit 2;; esac
cd "$work"
case "${1:-}" in
  data)
    cd "$repo/Trees2WS"
    python3 trees2ws_data.py --inputConfig config_tutorial.py \
      --inputTreeFile "$input/allData_combined.root" --outputWSDir "$work" \
      --applyMassCut --massCutRange 100,180
    ;;
  signal)
    export FINALFIT_SIGNAL_DIR="$work/Signal"
    mkdir -p "$FINALFIT_SIGNAL_DIR/outdir_tutorial_combined/signalFit/output"
    file=output_signal_M125_13TeV_cats_pythia8.root
    test -s "$input/$file"
    if [[ ! -e "$work/$file" && ! -L "$work/$file" ]]; then ln -s "$input/$file" "$work/$file"; fi
    [[ "$input/$file" -ef "$work/$file" ]] || { echo "Conflicting signal input in WORK" >&2; exit 2; }
    cd "$repo/Trees2WS"
    python3 trees2ws.py --inputConfig config_tutorial.py --inputTreeFile "$work/$file" \
      --inputMass 125 --productionMode ggh --year combined
    cd "$FINALFIT_SIGNAL_DIR"
    for cat in ${cats//,/ }; do
      python3 "$repo/Signal/scripts/signalFit.py" --inputWSDir "$work/ws_GG2H" \
        --ext tutorial_combined --proc GG2H --cat "$cat" --year combined --analysis tutorial \
        --massPoints 125 --scales Scale --smears Smearing --useDCB --skipVertexScenarioSplit \
        --skipSystematics --skipBeamspotReweigh
      python3 "$repo/Signal/scripts/packageSignal.py" --cat "$cat" --outputExt packaged \
        --massPoints 125 --exts tutorial_combined --mergeYears
      test -s "outdir_packaged/CMS-HGG_sigfit_packaged_$cat.root"
    done
    ;;
  card) python3 "$repo/Datacard/build_ggH.py";;
  mc)
    mkdir -p DYshapes
    "$repo/Background/bin/fitDYshapes" --cats "$cats" --tries 4 --no-plots --outdir DYshapes
    python3 "$repo/Combine/check_mc.py"
    ;;
  A|cores|truth)
    model=$1
    shift
    case "$model" in
      A)
        orders=${1:-2,2,2,2,2,3}
        [[ $orders =~ ^[1-5](,[1-5]){5}$ ]] || exit 2
        IFS=, read -ra degrees <<< "$orders"
        map=""
        for i in {0..5}; do map+="ggHcat$((i+1)):${degrees[i]},"; done
        flags=(--transfer2Order 2 --transfer2OrderMap "${map%,}" --floatPublicCore)
        ;;
      cores) python3 "$repo/Combine/check_mc.py"; flags=(--perCatFamilies);;
      truth) flags=(--fitForToy);;
    esac
    mkdir -p "$model/plots"
    "$repo/Background/bin/fTest" -i "$work/ws/allData_combined.root" -f "$cats" \
      --saveMultiPdf "$work/$model/background.root" --outDir "$work/$model/plots" \
      -d "$work/$model/fTest.dat" --isData 1 --year all --catOffset 0 --nBinsPerGeV 4 "${flags[@]}"
    test -s "$model/background.root"
    if [[ "$model" == A ]]; then printf '[%s]\n' "$orders" > "$model/orders.json"; fi
    ;;
  *) echo "Usage: bash prepare.sh {data|signal|card|mc|cores|truth|A [orders]}" >&2; exit 2;;
esac
