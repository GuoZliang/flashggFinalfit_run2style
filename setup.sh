# Source from a configured CMSSW area.
: "${CMSSW_BASE:?Run cmsenv in the CMSSW release first}"
export FINALFIT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONPATH="$FINALFIT_ROOT/tools:$FINALFIT_ROOT/Signal/tools:$FINALFIT_ROOT/Combine:${PYTHONPATH:-}"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
