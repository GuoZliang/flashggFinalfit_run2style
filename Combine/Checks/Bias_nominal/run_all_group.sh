#!/usr/bin/env bash
# Build the selected ggH workspaces, then run locally or prepare HTCondor jobs.
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
if [[ ${1:-} == -h || ${1:-} == --help ]]; then
  echo "Usage: bash run_all_group.sh [ggH [NTOYS [SPLIT]]] [--model A|B21|B334455|E24] [--tag NAME] [--reuse] [--local|--prepare-only|--submit] [--target overall|cat1..cat6|all] [--truth FAMILY|all] [--seed N] [--baseline-only]"
  exit 0
fi
source "$here/../../../setup.sh"
: "${WORK:?Export an external work directory}"
model=A
tag=nominal
count=1000
split=50
mode=prepare
reuse=false
extra=()
if [[ ${1:-} == ggH ]]; then
  shift
  if [[ ${1:-} =~ ^[0-9]+$ ]]; then count=$1; shift; fi
  if [[ ${1:-} =~ ^[0-9]+$ ]]; then split=$1; shift; fi
fi
while (( $# )); do
  case "$1" in
    --model) model=${2:?Missing model}; shift 2 ;;
    --tag) tag=${2:?Missing tag}; shift 2 ;;
    --n-toys) count=${2:?Missing count}; shift 2 ;;
    --split) split=${2:?Missing split}; shift 2 ;;
    --reuse) reuse=true; shift ;;
    --local|--submit|--prepare-only) mode=${1#--}; shift ;;
    --target|--truth|--seed) extra+=("$1" "${2:?Missing option value}"); shift 2 ;;
    --baseline-only) extra+=("$1"); shift ;;
    *) echo "Unknown argument $1. Use --help." >&2; exit 2 ;;
  esac
done
case "$model" in A|B21|B334455|E24) ;; *) echo "Invalid model" >&2; exit 2;; esac
[[ $count =~ ^[1-9][0-9]*$ && $split =~ ^[1-9][0-9]*$ && $tag =~ ^[[:alnum:]_-][[:alnum:]_.-]*$ ]] || exit 2
base="$WORK/toys/$model/$tag"
if [[ -e "$base" ]]; then echo "Campaign exists. Choose another tag: $base" >&2; exit 2; fi
if ! "$reuse"; then bash "$here/prepare_group_files.sh" "$model"; fi
args=(--model "$model" --tag "$tag" --n-toys "$count" --split "$split" "${extra[@]}")
driver="$here/create_group_bias_jobs.py"
if [[ "$mode" == local ]]; then
  exec python3 "$driver" local "${args[@]}"
fi
python3 "$driver" prepare "${args[@]}"
if [[ "$mode" == submit ]]; then
  condor_submit "$base/submit.sub"
else
  printf 'Prepared only. Submit with: condor_submit %q\n' "$base/submit.sub"
fi
printf 'After completion: python3 %q merge %q\n' "$driver" "$base/campaign.json"
