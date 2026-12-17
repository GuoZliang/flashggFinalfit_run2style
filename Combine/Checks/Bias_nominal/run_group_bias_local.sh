#!/usr/bin/env bash
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source "$here/../../../setup.sh"
exec python3 "$here/create_group_bias_jobs.py" local "$@"
