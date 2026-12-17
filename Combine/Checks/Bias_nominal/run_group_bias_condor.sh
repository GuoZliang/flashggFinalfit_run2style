#!/usr/bin/env bash
set -eo pipefail
: "${CMSSW_BASE:?Submit from a configured CMSSW shell}"
: "${FINALFIT_ROOT:?Source the repository setup.sh before submission}"
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$CMSSW_BASE/src"
eval "$(scram runtime -sh)"
source "$FINALFIT_ROOT/setup.sh"
exec python3 "$FINALFIT_ROOT/Combine/Checks/Bias_nominal/create_group_bias_jobs.py" job "$1" "$2"
