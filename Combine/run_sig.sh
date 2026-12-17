#!/bin/bash
set -eo pipefail

LOGFILE="run_Signifiance_results_$(date +%Y%m%d_%H%M%S).log"
CSVFILE="run_Signifiance_results_$(date +%Y%m%d_%H%M%S).csv"

categories=(ggH ggHcat{1..6} VBF VBFcat{1..5} All)

echo "Category,Significance" > "$CSVFILE"

run_combine() {
    local category=$1
    local datacard="Datacard_tutorial_${category}_mu_inclusive.root"

    echo ">>> Running on $category ($datacard)" | tee -a "$LOGFILE"

    if ! output=$(combine -M Significance "$datacard" -m 125 -t -1 --expectSignal 1 --setParameterRanges MH=120,130 -v 3 --freezeParameters MH 2>&1); then
        echo "$output" >> "$LOGFILE"
        echo "Combine failed for $category. Check $LOGFILE" >&2
        return 1
    fi

    echo "$output" >> "$LOGFILE"
    echo "" >> "$LOGFILE"

    val_sig=$(echo "$output" | grep "Significance:" | awk '{print $2}')

    python3 -c 'import math, sys; sys.exit(0 if math.isfinite(float(sys.argv[1])) else 1)' "$val_sig"
    echo "$category,$val_sig" >> "$CSVFILE"
}

for cat in "${categories[@]}"; do
    run_combine "$cat"
done

echo "All combine jobs finished."
echo "Full log: $LOGFILE"
echo "Summary CSV: $CSVFILE"
