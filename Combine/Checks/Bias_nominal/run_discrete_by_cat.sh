#!/usr/bin/env bash
# Legacy single-channel jobs. The six-channel study uses run_group_bias_condor.sh.
set -eo pipefail
cat_name=$1
index=$2
release=$3
export SCRAM_ARCH=$4
n=$5
seed=$6
sandbox=$PWD
source /cvmfs/cms.cern.ch/cmsset_default.sh
scram project CMSSW "$release"
cd "$release/src"
eval "$(scram runtime -sh)"
tar -xzf "$sandbox/bias_headers.tar.gz"
cd "$sandbox"
export PATH="$sandbox:$PATH" BIAS_LIBRARY_DIR="$sandbox"
export LD_LIBRARY_PATH="$sandbox:$LD_LIBRARY_PATH"
chmod +x combine
mkdir BiasResults
cd BiasResults
python3 ../RunBiasStudy_discrete.py -b "$cat_name" --toyIndex "$index" \
    -d "../Datacard_toy_$cat_name.root" -w "../Datacard_fit_$cat_name.root" \
    -n "$n" -s "$seed" --statOnly
