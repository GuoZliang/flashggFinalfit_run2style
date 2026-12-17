"""Generate and fit v3p0 Asimovs using a shared set of six-channel inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
import os
from pathlib import Path
import shlex
import subprocess

RUN = Path(os.environ["WORK"]).resolve()
if not __debug__:
    raise RuntimeError("Run without -O so workspace checks are active")
if RUN.is_relative_to(Path(__file__).resolve().parents[1]):
    raise ValueError("Choose WORK outside the repository")

FAMILIES = ("2exp_old3", "mBW3", "bwzexp1", "dytFcheb1")
MODELS = ("B21", "B334455", "E24", "A")
TARGETS = ("overall", *(f"cat{i}" for i in range(1, 7)))
INDEX = "pdfindex_ggH_13TeV"
WIDTHS = [f"CMS_hmm_sigma_ggH_ggHcat{i}" for i in range(1, 7)]


def workspace(model, target):
    filename = "fit.root" if target == "overall" else "per_cat.root"
    return RUN / model / filename


def settings(target):
    values = ["r=1", *(f"{name}=0" for name in WIDTHS)]
    frozen = ["MH", *WIDTHS]
    if target != "overall":
        values.append(f"targetCat={target[3:]}")
        frozen.append("targetCat")
    return values, frozen


def generate(task):
    target, truth = task
    family = FAMILIES.index(truth)
    out = RUN / "inputs" / target / truth
    out.mkdir(parents=True, exist_ok=True)
    values, frozen = settings(target)
    values.append(f"{INDEX}={family}")
    frozen.append(INDEX)
    cmd = ["combine", "-M", "GenerateOnly", "-d", str(workspace("truth", target)),
           "-m", "125", "-t", "-1", "--expectSignal", "1", "--saveToys",
           "--setParameters", ",".join(values), "--freezeParameters", ",".join(frozen)]
    with (out / "generate.log").open("w") as log:
        subprocess.run(cmd, cwd=out, check=True, stdout=log, stderr=subprocess.STDOUT)
    file, = out.glob("higgsCombine*.GenerateOnly*.root")
    return file


def check_inputs(paths):
    import ROOT
    observed = {}
    for path in paths:
        file = ROOT.TFile.Open(str(path))
        data = file.Get("toys/toy_asimov")
        assert data and data.numEntries() > 0
        counts = {}
        for i in range(data.numEntries()):
            row = data.get(i)
            label = row.getCatLabel("CMS_channel")
            counts[label] = counts.get(label, 0.) + data.weight()
        assert counts.keys() == {f"ggHcat{i}" for i in range(1, 7)} and all(x > 0 for x in counts.values())
        target, truth = path.parent.parent.name, path.parent.name
        observed[target, truth] = counts
        print(target, truth, json.dumps(counts, sort_keys=True), flush=True)
        file.Close()
    for truth in FAMILIES:
        for target in TARGETS[1:]:
            cat = "ggH" + target
            active = observed[target, truth][cat]
            inclusive = observed["overall", truth][cat]
            backgrounds = [observed[other, truth][cat] for other in TARGETS[1:] if other != target]
            assert all(math.isclose(x, backgrounds[0], rel_tol=1e-8) for x in backgrounds)
            assert active > backgrounds[0], (truth, target, active, backgrounds[0])
            assert math.isclose(active, inclusive, rel_tol=1e-8), (truth, target, active, inclusive)


def fit(model, target, truth, retry=False, timeout=None):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    out = RUN / "fits" / model / target / truth
    source, = (RUN / "inputs" / target / truth).glob("higgsCombine*.GenerateOnly*.root")
    assert source.is_file()
    out.mkdir(parents=True, exist_ok=True)
    cmd = ["combine", "-m", "125", "-M", "MultiDimFit", "-P", "r",
           "--algo", "singles", "--robustFit", "1", "--saveSpecifiedIndex", INDEX,
           "--setParameterRanges", "r=-20,20", "--cminDefaultMinimizerStrategy", "1",
           "--cminFallbackAlgo", "Minuit2,Migrad,1:0.1",
           "--cminFallbackAlgo", "Minuit2,Simplex,1:0.5",
           "--X-rtd", "MINIMIZER_freezeDisassociatedParams",
           "--X-rtd", "MINIMIZER_multiMin_hideConstants",
           "--X-rtd", "MINIMIZER_multiMin_maskConstraints"]
    values, frozen = settings(target)
    replacements = {
        "-d": workspace(model, target), "-t": -1, "--toysFile": source,
        "-n": "_v3p0", "--setParameters": ",".join(values),
        "--freezeParameters": ",".join(frozen),
    }
    for flag, value in replacements.items():
        cmd.extend([flag, str(value)])
    cmd.append("--saveFitResult")
    if retry:
        out = out / "retry"
        out.mkdir(exist_ok=True)
        cmd.extend(["--maxFailedSteps", "12", "--cminFallbackAlgo", "Minuit2,Migrad,2:0.1"])
    with (out / "fit.log").open("w") as log:
        log.write(shlex.join(cmd) + "\n")
        log.flush()
        try:
            status = subprocess.run(cmd, cwd=out, stdout=log, stderr=subprocess.STDOUT,
                                    timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            log.write(f"\nTime limit reached after {timeout} seconds.\n")
            status = 124
    row = {"model": model, "target": target, "truth": truth, "exit_code": status}
    if status == 0:
        file, = out.glob("higgsCombine_v3p0.MultiDimFit*.root")
        fit_file = ROOT.TFile.Open(str(file))
        tree = fit_file.Get("limit")
        points = [(e.r, e.quantileExpected, e.pdfindex_ggH_13TeV) for e in tree]
        if points:
            best, _, index = points[0]
            ends = sorted(r for r, q, _ in points[1:] if abs(abs(q) - .32) < 1e-3)
            row.update(rhat=best, index=index, lo68=None, hi68=None, pull=None)
            if len(ends) == 2:
                lo, hi = ends
                row.update(lo68=lo, hi68=hi)
                if -19.9996 < lo < best < hi < 19.9996:
                    row["pull"] = (best - 1.) / ((hi - lo) / 2.)
        fit_file.Close()
        diagnostic = out / "multidimfit_v3p0.root"
        if diagnostic.exists():
            file = ROOT.TFile.Open(str(diagnostic))
            result = file.Get("fit_mdf")
            if result:
                row.update(fit_status=result.status(), cov_qual=result.covQual())
            file.Close()
    row["retry"] = retry
    tmp = out / "result.tmp"
    tmp.write_text(json.dumps(row, indent=2) + "\n")
    tmp.replace(out / "result.json")
    print(row, flush=True)
    if status:
        return row

    if not retry and row.get("pull") is None:
        return fit(model, target, truth, retry=True, timeout=timeout)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("generate", "fit"))
    parser.add_argument("--model", choices=MODELS, default="E24")
    parser.add_argument("--target", choices=TARGETS)
    parser.add_argument("--truth", choices=FAMILIES)
    parser.add_argument("--timeout", type=int, help="Seconds per MultiDimFit attempt")
    args = parser.parse_args()
    if args.timeout is not None and (args.timeout <= 0 or args.action != "fit"):
        parser.error("--timeout requires fit and a positive number of seconds")
    targets = (args.target,) if args.target else TARGETS
    truths = (args.truth,) if args.truth else FAMILIES
    cases = [(target, truth) for target in targets for truth in truths]
    if args.action == "generate":
        if args.target or args.truth:
            parser.error("Generate the full paired input set for channel checks")
        import ROOT
        ROOT.gROOT.SetBatch(True)
        with ThreadPoolExecutor(max_workers=2) as pool:
            check_inputs(list(pool.map(generate, cases)))
        return
    rows = [fit(args.model, target, truth, timeout=args.timeout) for target, truth in cases]
    columns = ["model", "target", "truth", "exit_code", "retry", "rhat", "lo68", "hi68",
               "pull", "index", "fit_status", "cov_qual"]
    name = f"{args.target or 'all'}_{args.truth or 'all'}.csv"
    path = RUN / "fits" / args.model / name
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    print(path)
    if any(row["exit_code"] for row in rows):
        raise SystemExit("Some fits failed or timed out. Check exit_code in the CSV.")


if __name__ == "__main__":
    main()
