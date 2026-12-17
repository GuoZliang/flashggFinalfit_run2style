#!/usr/bin/env bash
set -eo pipefail
base=$PWD
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$CMSSW_BASE/src"
eval "$(scram runtime -sh)"
cd "$base"
source "$FINALFIT_ROOT/setup.sh"
exec python3 "$FINALFIT_ROOT/Combine/Checks/Bias_nominal/create_condor_jobs.py" --job "$1"
