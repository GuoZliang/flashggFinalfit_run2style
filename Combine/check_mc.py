"""Reject mixed input samples or missing MC parameters before building cores."""
import csv
from pathlib import Path

for family in ("2Exp", "2PowerLaw", "DYCoreMod", "DYSplineCoreMod"):
    path = Path("DYshapes") / f"fit_results_{family}.csv"
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    if sorted(r["cat"] for r in rows) != [f"ggHcat{i}" for i in range(1, 7)]:
        raise ValueError(f"Expected exactly one ggH row per category in {path}")
    print(family, {row["cat"]: row["fit_status"] for row in rows})
