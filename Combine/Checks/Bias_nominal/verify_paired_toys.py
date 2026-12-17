"""Verify equality of generated counts and observables for all paired toy inputs."""
from pathlib import Path
import argparse
import json
from create_group_bias_jobs import jobs
import ROOT

ROOT.gInterpreter.Declare(r"""
#include "RooAbsData.h"
#include "RooArgSet.h"
bool sameToy(const RooAbsData& a, const RooAbsData& b) {
    if (a.numEntries() != b.numEntries() || a.sumEntries() != b.sumEntries()) return false;
    for (int i = 0; i < a.numEntries(); ++i) {
        const auto& pa = *a.get(i);
        const auto& pb = *b.get(i);
        if (pa.getCatIndex("CMS_channel") != pb.getCatIndex("CMS_channel") ||
            pa.getRealValue("CMS_hgg_mass") != pb.getRealValue("CMS_hgg_mass") ||
            a.weight() != b.weight()) return false;
    }
    return true;
}
""")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("manifests", nargs="+", type=Path)
paths = parser.parse_args().manifests
if len(paths) < 2:
    parser.error("Provide two or more campaign.json files")
configs = [json.loads(path.read_text()) for path in paths]
for name in ("targets", "truths", "seed", "n", "split"):
    if any(c[name] != configs[0][name] for c in configs[1:]):
        raise ValueError(f"Unpaired {name}")
n = 0
for batch in zip(*(jobs(path.parent, c) for path,c in zip(paths, configs))):
    files = []
    for folder, _, _, expected in batch:
        path, = (folder / "BiasToys").glob("*.root")
        files.append(ROOT.TFile.Open(str(path)))
    for i in range(1, expected[-1] + 1):
        toys = [f.Get(f"toys/toy_{i}") for f in files]
        if not all(toys) or any(not ROOT.sameToy(toys[0], toy) for toy in toys[1:]):
            raise ValueError(f"Different toy {i} in {expected}")
        n += 1
    for f in files:
        f.Close()
print(f"Verified {n} paired toys across {len(paths)} campaigns")
