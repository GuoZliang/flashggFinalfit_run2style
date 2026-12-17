#!/usr/bin/env python3
"""Prepare, run and merge a reproducible split toy campaign on a shared filesystem."""
import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TRUTHS = ("2exp_old3", "mBW3", "bwzexp1", "dytFcheb1")
TARGETS = ("overall", "cat1", "cat2", "cat3", "cat4", "cat5", "cat6")
MODELS = ("A", "B21", "B334455", "E24")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def jobs(base, cfg):
    for target in cfg["targets"]:
        ws = "fit.root" if target == "overall" else "per_cat.root"
        truth = Path(cfg["work"]) / "truth" / ws
        fit = Path(cfg["work"]) / cfg["model"] / ws
        for family in cfg["truths"]:
            k = TRUTHS.index(family)
            seed = cfg["seed"] + 1000000 * TARGETS.index(target) + 100000 * k
            for part, start in enumerate(range(0, cfg["n"], cfg["split"])):
                folder = base / target / "BiasJobs_group/ggH" / f"pdf{k}" / f"split{part}"
                output = f"bias_ggH_{k}_{part}.csv"
                cmd = ["python3", str(HERE / "RunGroupBiasStudy.py"), "-d", str(truth),
                       "-w", str(fit), "--target", target, "--toyIndex", str(k),
                       "-n", str(cfg["n"]), "--split", str(cfg["split"]),
                       "--toySplit", str(part), "--seed", str(seed), "--statOnly",
                       "--outCSV", output]
                if cfg.get("recover"):
                    cmd.append("--recover")
                yield folder, cmd, output, (target, family, part, seed + part,
                                            min(cfg["split"], cfg["n"] - start))


def prepare(args):
    work = Path(os.environ["WORK"]).resolve()
    if work.is_relative_to(HERE.parents[2]):
        raise SystemExit("Use an external WORK directory")
    if min(args.n_toys, args.split, args.seed) < 1 or args.seed > 2000000000:
        raise SystemExit("Use positive counts and a seed in [1,2000000000]")
    if (args.n_toys - 1) // args.split >= 100000:
        raise SystemExit("Use fewer splits to keep seed ranges disjoint")
    targets = list(TARGETS) if args.target == "all" else [args.target]
    truths = list(TRUTHS) if args.truth == "all" else [args.truth]
    cfg = dict(model=args.model, work=str(work), targets=targets, truths=truths,
               n=args.n_toys, split=args.split, seed=args.seed, recover=not args.baseline_only)
    base = work / "toys" / args.model / args.tag
    files = {Path(cmd[i]) for _, cmd, _, _ in jobs(base, cfg) for i in (3, 5)}
    cfg["sha256"] = {str(p): digest(p) for p in sorted(files)}
    orders = work / args.model / "orders.json"
    cfg["orders"] = json.loads(orders.read_text()) if orders.is_file() else None
    base.mkdir(parents=True, exist_ok=False)
    (base / "logs").mkdir()
    manifest = base / "campaign.json"
    manifest.write_text(json.dumps(cfg, indent=2) + "\n")
    count = sum(1 for _ in jobs(base, cfg))
    lines = ["executable = " + str(HERE / "run_group_bias_condor.sh"),
             f"initialdir = {base}", f"arguments = {manifest} $(Process)",
             "should_transfer_files = NO", "getenv = True", "request_cpus = 1",
             "request_memory = 3000MB", "output = logs/$(Cluster).$(Process).out",
             "error = logs/$(Cluster).$(Process).err", "log = logs/$(Cluster).log",
             f"queue {count}"]
    (base / "submit.sub").write_text("\n".join(lines) + "\n")
    print(f"{count} jobs in {base}", flush=True)
    return manifest


def execute(path, action, index=None):
    path = path.resolve()
    cfg = json.loads(path.read_text())
    base = path.parent
    if action != "merge":
        for filename, expected in cfg["sha256"].items():
            if digest(Path(filename)) != expected:
                raise SystemExit(f"Workspace changed since preparation: {filename}")
    found = False
    summaries = []
    expected_dirs = set()
    for i, (folder, cmd, output, expected) in enumerate(jobs(base, cfg)):
        if index is not None and i != index:
            continue
        found = True
        if action == "merge":
            expected_dirs.add(folder)
            with (folder / output).open() as f:
                row, = csv.DictReader(f)
            got = (row["target"], row["toy_function"], int(row["split"]),
                   int(row["seed"]), int(row["n_toys"]))
            if got != expected:
                raise SystemExit(f"Wrong batch in {folder}: {got} vs {expected}")
        else:
            folder.mkdir(parents=True, exist_ok=False)
            print(i, shlex.join(cmd), flush=True)
            with (folder / "run.log").open("w") as log:
                subprocess.run(cmd, cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
    if not found:
        raise SystemExit("Unknown job index")
    if action == "merge":
        actual = set(base.glob("*/BiasJobs_group/ggH/pdf*/split*"))
        if actual != expected_dirs:
            raise ValueError(f"Unexpected batch directories: {actual ^ expected_dirs}")
        for target in cfg["targets"]:
            subprocess.run([sys.executable, str(HERE / "merge_group_bias_results.py")],
                           cwd=base / target, check=True)
            with (base / target / "summary_group/bias_group_summary.csv").open() as f:
                for row in csv.DictReader(f):
                    if int(row["n_requested"]) != cfg["n"]:
                        raise ValueError(f"Unexpected toy count in {target}")
                    summaries.append(dict(model=cfg["model"], orders=cfg.get("orders"), **row))
        if len(summaries) != len(cfg["targets"]) * len(cfg["truths"]):
            raise ValueError("Incomplete campaign")
        with (base / "summary.csv").open("w") as stream:
            out = csv.DictWriter(stream, fieldnames=summaries[0])
            out.writeheader()
            out.writerows(summaries)
        print(base / "summary.csv")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    for mode in ("local", "prepare"):
        q = sub.add_parser(mode)
        q.add_argument("--model", choices=MODELS, required=True)
        q.add_argument("--baseline-only", action="store_true", help="Skip interval recovery")
        q.add_argument("--tag", required=True)
        q.add_argument("--target", choices=(*TARGETS, "all"), default="overall")
        q.add_argument("--truth", choices=(*TRUTHS, "all"), default="all")
        q.add_argument("--n-toys", type=int, default=1)
        q.add_argument("--split", type=int, default=25)
        q.add_argument("--seed", type=int, default=12000)
    for mode in ("job", "merge"):
        q = sub.add_parser(mode)
        q.add_argument("manifest", type=Path)
        if mode == "job":
            q.add_argument("index", type=int)
    args = p.parse_args()
    if args.action in ("prepare", "local"):
        if not args.tag or Path(args.tag).name != args.tag or args.tag in (".", ".."):
            p.error("Use a single directory name for --tag")
        manifest = prepare(args)
        if args.action == "local":
            execute(manifest, "local")
            execute(manifest, "merge")
    else:
        execute(args.manifest, args.action, getattr(args, "index", None))


if __name__ == "__main__":
    main()
