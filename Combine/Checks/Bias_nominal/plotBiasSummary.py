#!/usr/bin/env python3
"""Compare joint campaigns by truth and target with usable counts and bootstrap intervals."""
import argparse
import csv
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from create_group_bias_jobs import TARGETS, TRUTHS


def load(files):
    data = {}
    for path in files:
        with path.open() as f:
            for row in csv.DictReader(f):
                key = row["model"], row["target"], row["toy_function"]
                if key in data:
                    raise ValueError(f"Duplicate {key}. Compare one campaign per preset.")
                if key[1] not in TARGETS or key[2] not in TRUTHS:
                    raise ValueError(f"Unknown target or truth in {path}")
                data[key] = row
    if not data:
        raise ValueError("No campaign rows")
    return data


def plot(data, out):
    models = list(dict.fromkeys(k[0] for k in data))
    targets = [t for t in TARGETS if any(k[1] == t for k in data)]
    truths = [t for t in TRUTHS if any(k[2] == t for k in data)]
    colors = dict(zip(models, ("#006899", "#CF5515", "#327748", "#87458D")))
    n = len(targets) * (len(models) + 1)
    fig, axes = plt.subplots(1, len(truths), sharey=True, squeeze=False,
                             figsize=(2 + 3.9 * len(truths), 2.5 + n * .28))
    ticks = [i * (len(models) + 1) + (len(models) - 1) / 2 for i in range(len(targets))]
    for ax, truth in zip(axes[0], truths):
        ax.set_title(truth, fontweight="bold", pad=13)
        ax.axvspan(-.2, .2, color="#E4F0E8")
        ax.axvline(0, color="#596671", lw=.8)
        for i, target in enumerate(targets):
            for j, model in enumerate(models):
                y = i * (len(models) + 1) + j
                row = data.get((model, target, truth))
                color = colors[model]
                if not row:
                    label = "absent"
                else:
                    label = f"{row['n_pulls']}/{row['n_requested']}"
                    mu, lo, hi = (float(row[k]) for k in
                                  ("pull_mean", "pull_mean_lo95", "pull_mean_hi95"))
                    if math.isfinite(mu):
                        if math.isfinite(lo) and math.isfinite(hi):
                            ax.plot([lo, hi], [y, y], color=color, lw=1.7)
                        ax.plot(mu, y, "o", ms=5, color=color)
                ax.text(1.02, y, label, transform=ax.get_yaxis_transform(),
                        va="center", fontsize=8, color=color)
            ax.axhline(y + 1, color="#E2E5E8", lw=.8)
        ax.set_yticks(ticks, targets)
        ax.set_ylim(n - 1.5, -1)
        ax.set_xlabel("Mean pull")
        ax.spines[["top", "right", "left"]].set_visible(False)
    handles = [Line2D([], [], marker="o", lw=1.5, color=colors[m], label=m) for m in models]
    fig.legend(handles=handles, loc="upper center", ncol=len(handles), frameon=False)
    fig.text(.5, .02, "95% bootstrap intervals   |   Shading: ±0.2   |   Counts: usable / requested",
             ha="center", fontsize=8)
    fig.tight_layout(rect=(0, .065, 1, 1 - .47 / fig.get_figheight()))
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"mean_pulls.{ext}", dpi=180, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", nargs="+", type=Path)
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    plot(load(args.tables), args.output)
