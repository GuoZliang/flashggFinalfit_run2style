#!/usr/bin/env bash
# Standard combined ggH + VBF production. For bias studies use prepare_group_files.sh.
set -eo pipefail
cd "$(dirname "$0")"
source ./setup.sh
: "${ROOT_IO:?Set ROOT_IO to the input tree directory}"
if (( $# )); then echo "Usage: bash run_fits.sh" >&2; exit 2; fi
cats=$(python3 category_config.py all | paste -sd, -)
bash Background/fitDYshapes.sh --cats "$cats"
for stage in Tree2WS Signal Background Datacard Combine; do
    echo "Running $stage"
    bash -eo pipefail "$stage.sh"
done
