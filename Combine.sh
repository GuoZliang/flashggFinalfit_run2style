#!/usr/bin/env bash
set -eo pipefail
cd Combine
bash -e copy.sh
bash run_workspace.sh
bash run_sig.sh
