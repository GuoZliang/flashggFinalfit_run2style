#!/usr/bin/env bash
# The original 11 single-channel tests. Use run_all_group.sh for joint fits.
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source "$here/../../../setup.sh"
: "${WORK:?Set WORK to an external directory}"
base=$(realpath -m "$WORK")/single
mode=prepare
reuse=false
args=()
while (( $# )); do
    case "$1" in
        --submit|--prepare-only|--merge) mode=${1#--}; shift ;;
        --reuse) reuse=true; shift ;;
        --n-toys|--split|--seed) args+=("$1" "${2:?Missing value}"); shift 2 ;;
        *) echo "Usage: bash run_all.sh [--reuse] [--submit|--prepare-only|--merge] [--n-toys N] [--split N] [--seed N]" >&2; exit 2 ;;
    esac
done
if [[ $mode == merge ]]; then
    cd "$base"
    exec python3 "$here/create_condor_jobs.py" --merge
fi
if [[ -e $base/condor/manifest.json || -e $base/BiasJobs ]]; then echo "Use a fresh WORK for a new campaign" >&2; exit 2; fi
if ! "$reuse"; then bash "$here/preparefiles.sh"; fi
cd "$base"
python3 "$here/create_condor_jobs.py" "${args[@]}"
if [[ $mode == submit ]]; then
    condor_submit condor/submit.sub
else
    echo "Prepared only. To submit: (cd $base && condor_submit condor/submit.sub)"
fi
echo "After completion: bash $here/run_all.sh --merge"
