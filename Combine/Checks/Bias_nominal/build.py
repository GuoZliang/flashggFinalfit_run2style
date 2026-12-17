"""Build the selected six-channel model and its two Combine workspaces."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess

import ROOT as R
from background_models import CATS, DEFAULTS, INDEX, stem
from sidebands import build, prepare_root


RUN = Path(__file__).resolve().parent
WORK = Path(os.environ["WORK"]).resolve()
if not __debug__:
    raise RuntimeError("Run without -O so workspace checks are active")
if WORK.is_relative_to(Path(__file__).resolve().parents[3]):
    raise ValueError("Choose WORK outside the repository")

TRUTHS = ("2exp_old3", "mBW3", "bwzexp1", "dytFcheb1")


def card_text(background):
    signal = Path(os.environ.get("SIGNAL_DIR", WORK / "Signal/outdir_packaged")).resolve()
    template = WORK / "Datacard/Datacard_tutorial_ggH.txt"
    if not template.is_file():
        subprocess.run(["bash", str(RUN.parents[2] / "prepare.sh"), "card"], check=True)
    lines = []
    for line in template.read_text().splitlines():
        parts = line.split()
        if parts[:1] == ["shapes"]:
            process, cat = parts[1:3]
            if process in ("bkg_mass", "data_obs"):
                parts[3] = str(background)
            else:
                path = signal / Path(parts[3]).name
                if not path.is_file():
                    raise FileNotFoundError(path)
                parts[3] = str(path)
            line = " ".join(parts)
        lines.append(line)
    return "\n".join(lines) + "\n"


def convert(card, root, single=False):
    command = ["text2workspace.py", str(card), "-o", str(root), "-m", "125"]
    env = os.environ.copy()
    if single:
        command += ["-P", "SingleCategorySignal:singleCategorySignal", "--PO", "higgsMassRange=122,128"]
        env["PYTHONPATH"] = str(RUN) + ":" + env.get("PYTHONPATH", "")

    with root.with_suffix(".log").open("w") as f:
        subprocess.run(command, check=True, stdout=f, stderr=subprocess.STDOUT, env=env)


def validate_single(path):
    file = R.TFile.Open(str(path))
    w = file.Get("w")
    assert w.var("targetCat").isConstant()
    sim = w.obj("ModelConfig").GetPdf()
    assert sim.indexCat().numTypes() == 6
    w.var("r").setVal(1.)
    for i in range(1, 7):
        w.var("targetCat").setVal(i)
        for j, cat in enumerate(CATS, 1):
            yield_ = w.function(f"n_exp_final_bin{cat}_proc_ggH_combined_hgg").getVal()
            assert yield_ > 0 if i == j else yield_ == 0, (path, i, cat, yield_)
    file.Close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["truth", "A", *DEFAULTS])
    parser.add_argument("--orders", help="Six comma-separated degrees in [1,5] for B or E")
    args = parser.parse_args()
    prepare_root()
    folder = WORK / args.model
    folder.mkdir(exist_ok=True)
    if args.model in DEFAULTS:
        orders = DEFAULTS[args.model]
        if args.orders:
            orders = tuple(map(int, args.orders.split(",")))
            if len(orders) != 6 or not all(1 <= n <= 5 for n in orders):
                parser.error("Provide six orders from 1 to 5")
        build(folder, args.model, orders)
        (folder / "orders.json").write_text(json.dumps(orders) + "\n")
    elif args.orders:
        parser.error("Use prepare.sh A for A orders. Truth orders are fixed.")
    background = folder / "background.root"
    with R.TFile.Open(str(background)) as file:
        w = file.Get("multipdf")
        count = 4 if args.model == "truth" or args.model.startswith("B") else 3
        if w.cat(INDEX).numTypes() != count:
            raise ValueError("Unexpected discrete index size")
        mass = w.var("CMS_hgg_mass")
        obs = R.RooArgSet(mass)
        free = [set() for _ in range(count)]
        for cat in CATS:
            multi = w.pdf(stem(cat))
            if multi.getNumPdfs() != count:
                raise ValueError(f"Incomplete envelope in {cat}")
            for state in range(count):
                pdf = multi.getPdf(state)
                free[state].update(v.GetName() for v in pdf.getParameters(obs) if not v.isConstant())
                for j in range(161):
                    mass.setVal(110. + j / 4.)
                    density = pdf.getVal(obs)
                    if not math.isfinite(density) or density <= 0.:
                        raise ValueError(f"Invalid {pdf.GetName()} at {mass.getVal()} GeV")
            if args.model == "truth":
                for state, label in enumerate(TRUTHS):
                    if label not in multi.getPdf(state).GetName():
                        raise ValueError(f"Unexpected truth order in {cat}: {multi.getPdf(state).GetName()}")
        if args.model in DEFAULTS and any(len(names) != sum(orders) for names in free):
            raise ValueError("Unexpected number of free shape parameters")
        print("Floating shapes per branch:", [len(names) for names in free])
    card = folder / "card.txt"
    card.write_text(card_text(background))
    convert(card, folder / "fit.root")
    convert(card, folder / "per_cat.root", single=True)
    validate_single(folder / "per_cat.root")
    print(f"Verified all six signal targets in {folder}")


if __name__ == "__main__":
    main()
