#!/usr/bin/env python3
"""Plan and merge independent single-category tests from conventional cards."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
from hashlib import sha256

HERE = Path(__file__).resolve().parent
CATS = [f"ggHcat{i}" for i in range(1, 7)] + [f"VBFcat{i}" for i in range(1, 6)]


def paths(cat):
    stem = f"Datacard_tutorial_{cat}_mu_inclusive"
    return [Path(stem + suffix) for suffix in ("_toy.root", ".root")]


def plan(a):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    for lib in ("libHiggsAnalysisCombinedLimit", "libflashggFinalFitDYCore"):
        if ROOT.gSystem.Load(lib) < 0:
            raise RuntimeError(lib)
    if min(a.n_toys, a.split, a.seed) < 1 or a.seed > 2000000000 or (a.n_toys-1)//a.split >= 100000:
        raise ValueError("Use positive toy counts and seed, and fewer than 100001 splits")
    jobs = []
    for c, cat in enumerate(CATS):
        for path in paths(cat):
            with ROOT.TFile.Open(str(path)) as f:
                w = f.Get("w")
                mp, = [p for p in w.allPdfs() if p.InheritsFrom("RooMultiPdf")]
                idx, = [k for k in w.allCats() if k.GetName().startswith("pdfindex")]
                if cat not in mp.GetName().split("_") or mp.getNumPdfs() != idx.numTypes():
                    raise ValueError(f"Invalid envelope in {path}")
                if path.name.endswith("_toy.root"):
                    n = mp.getNumPdfs()
                    if n != 4:
                        raise ValueError(f"Expected four truth families in {path}")
        for pdf in range(n):
            for part, start in enumerate(range(0, a.n_toys, a.split)):
                jobs.append([cat, pdf, part, a.n_toys, a.split, a.seed + c*1000000 + pdf*100000])
    if Path('BiasJobs').exists() or Path('condor/manifest.json').exists():
        raise FileExistsError("Use a fresh WORK for a new campaign")
    Path('condor/logs').mkdir(exist_ok=True, parents=True)
    hashes = {str(p): sha256(p.read_bytes()).hexdigest() for cat in CATS for p in paths(cat)}
    Path('condor/manifest.json').write_text(json.dumps(dict(jobs=jobs, hashes=hashes), indent=2))
    submit = f"""executable = {HERE}/run_bias_condor.sh
initialdir = {Path.cwd()}
arguments = $(Process)
should_transfer_files = NO
getenv = True
request_cpus = 1
request_memory = 3000MB
output = condor/logs/$(ClusterId).$(ProcId).out
error = condor/logs/$(ClusterId).$(ProcId).err
log = condor/logs/$(ClusterId).log
+Group = "long"
+HepJob_Experiment = "CMS"
+HepJob_RealGroup = "CMS"
+HepJob_VirtualGroup = "CMS"
+HepJob_Walltime = "default"
accounting_group = CMS.CMS.default
queue {len(jobs)}
"""
    Path("condor/submit.sub").write_text(submit)
    print(f"Prepared {len(jobs)} jobs in {Path.cwd()}/condor")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n-toys", type=int, default=2000)
    p.add_argument("--split", type=int, default=200)
    p.add_argument("--seed", type=int, default=12000)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--job", type=int)
    group.add_argument("--merge", action="store_true")
    a = p.parse_args()
    if not a.merge and a.job is None:
        plan(a)
        return
    cfg = json.loads(Path("condor/manifest.json").read_text())
    if a.job is not None and not 0 <= a.job < len(cfg["jobs"]):
        p.error("Invalid job number")
    for i, (cat, pdf, part, n, split, seed) in enumerate(cfg["jobs"]):
        if a.job is not None and i != a.job:
            continue
        folder = Path("BiasJobs") / cat / f"pdf{pdf}" / f"split{part}"
        out = f"bias_{cat}_{pdf}_{part}.csv"
        if a.merge:
            with (folder / out).open() as f:
                row, = csv.DictReader(f)
            if (row['category'], int(row['toy_index']), int(row['split']), int(row['seed']), int(row['n_toys'])) != (
                    cat, pdf, part, seed + part, min(split, n - split*part)):
                raise ValueError(f"Unexpected batch {folder}")
            continue
        toy, fit = paths(cat)
        for path in (toy, fit):
            if sha256(path.read_bytes()).hexdigest() != cfg["hashes"][str(path)]:
                raise ValueError(f"Workspace changed: {path}")
        folder.mkdir(parents=True, exist_ok=False)
        cmd = [sys.executable, str(HERE / "RunGroupBiasStudy.py"), "--single-channel",
               "-d", str(toy.resolve()), "-w", str(fit.resolve()), "-b", cat,
               "--toyIndex", str(pdf), "--toySplit", str(part), "-n", str(n),
               "--split", str(split), "--seed", str(seed), "--statOnly", "--outCSV", out]
        subprocess.run(cmd, cwd=folder, check=True)
        return
    rows = []
    for cat in CATS:
        outdir = Path('summary') / cat
        subprocess.run([sys.executable, str(HERE / 'merge_group_bias_results.py'),
                        '--group', cat, '--input-dir', 'BiasJobs', '--output-dir', str(outdir)], check=True)
        with (outdir / 'bias_group_summary.csv').open() as f:
            rows.extend(csv.DictReader(f))
    if len(rows) != len(CATS)*4:
        raise ValueError("Expected 44 category and truth combinations")
    with Path("summary/single_channel.csv").open('w') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
