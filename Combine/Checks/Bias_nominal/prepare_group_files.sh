#!/usr/bin/env bash
# Starting with split input trees, build one truth and the selected nominal workspaces.
set -eo pipefail
cd "$(dirname "$0")/../../.."
source ./setup.sh
: "${WORK:?Export WORK before running}"
: "${ROOT_IO:?Export ROOT_IO before running}"
if (( $# == 0 )); then set -- A B21 B334455 E24; fi
need_mc=false
for model in "$@"; do
    case "$model" in
        A) ;;
        B21|B334455|E24) need_mc=true ;;
        *) echo "Choose A, B21, B334455 or E24" >&2; exit 2 ;;
    esac
done
bash prepare.sh data
bash prepare.sh signal
bash prepare.sh card
if "$need_mc"; then
    bash prepare.sh mc
    bash prepare.sh cores
fi
bash prepare.sh truth
python3 Combine/Checks/Bias_nominal/build.py truth
for model in "$@"; do
    if [[ $model == A ]]; then bash prepare.sh A; fi
    python3 Combine/Checks/Bias_nominal/build.py "$model"
done
