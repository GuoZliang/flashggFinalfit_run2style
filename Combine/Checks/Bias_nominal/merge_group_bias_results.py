#!/usr/bin/env python3
"""Merge the per-batch group bias study outputs.

Reads BiasJobs_group/<group>/pdf<k>/split*/bias_*.csv and
BiasJobs_group/<group>/pdf<k>/split*/BiasFits/values_*.txt (written by
RunGroupBiasStudy.py) and produces

  summary_group/bias_group_summary.csv
      one row per toy family with the exact median / mean / RMS of
      (rhat - r_injected) and of the normalised pull over ALL toys;
  summary_group/bias_group_summary.txt
      a human readable table;
  summary_group/pulls_<group>_<family>.{png,pdf}
      pull distribution of all toys of that family, with a Gaussian fit and
      the median / mean / RMS printed in the plot;
  summary_group/pulls_all_families_<group>.{png,pdf}
      the same distributions on one panel for an at-a-glance comparison;
  summary_group/bias_group_<group>.{png,pdf}
      median bias vs toy family index.

Usage (from Bias_nominal):
    python3 merge_group_bias_results.py --group ggH
"""
import argparse
import csv
import glob
import math
import numpy as np
import os

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--group', default='ggH')
parser.add_argument('--input-dir', default='BiasJobs_group')
parser.add_argument('--output-dir', default='summary_group')
parser.add_argument('--pull-min', type=float, default=-5.0)
parser.add_argument('--pull-max', type=float, default=5.0)
parser.add_argument('--pull-bins', type=int, default=40)
args = parser.parse_args()

import ROOT as r
r.gROOT.SetBatch(True)


def median(values):
    values = sorted(values)
    n = len(values)
    if n == 0:
        return float('nan')
    return 0.5 * (values[(n - 1) // 2] + values[n // 2])


def mean(values):
    return sum(values) / len(values) if values else float('nan')


def rms(values):
    if len(values) < 2:
        return float('nan')
    m = mean(values)
    return math.sqrt(sum((v - m) ** 2 for v in values) / (len(values) - 1))


# toy index -> (toy_function, [biases], [pulls], best-fit index counts)
results = {}
requested, covered, widths, stages = {}, {}, {}, {}
seeds = set()
sample = None
for pattern in sorted(glob.glob(
        os.path.join(args.input_dir, args.group, 'pdf*', 'split*'))):
    ipdf = int(os.path.basename(os.path.dirname(pattern))[3:])
    csv_path, = glob.glob(os.path.join(pattern, 'bias_*.csv'))
    with open(csv_path) as stream:
        row, = csv.DictReader(stream)
    signal = float(row['injection'])
    key = row['target'], signal
    if sample is None:
        sample = key
    seed = int(row['seed'])
    if key != sample or seed in seeds or seed <= 0 or int(row['toy_index']) != ipdf:
        raise ValueError(f"Inconsistent target, injection, index or repeated seed in {pattern}")
    seeds.add(seed)
    name, biases, pulls, counts = results.setdefault(ipdf, [row['toy_function'], [], [], {}])
    if name != row['toy_function']:
        raise ValueError(f"Truth mismatch in {pattern}")
    requested[ipdf] = requested.get(ipdf, 0) + int(row['n_toys'])
    covered.setdefault(ipdf, 0)
    widths.setdefault(ipdf, [])
    path, = glob.glob(os.path.join(pattern, 'BiasFits', 'values_*.txt'))
    stage_counts = stages.setdefault(ipdf, {})
    recovery = glob.glob(os.path.join(pattern, "recovery", "*", "result.csv"))
    if recovery:
        rec, = recovery
        with open(rec) as stream:
            records = list(csv.DictReader(stream))
        if len(records) != int(row["n_toys"]):
            raise ValueError(f"Incomplete recovery in {pattern}")
        for record in records:
            stage = record["source"]
            stage_counts[stage] = stage_counts.get(stage, 0) + 1
    else:
        for stage, key in (("baseline", "n_valid"), ("failed", "n_failed")):
            stage_counts[stage] = stage_counts.get(stage, 0) + int(row[key])
    ids = set()
    before = len(pulls)
    with open(path) as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():
                continue
            itoy, best, low, high, value, ix = line.split()
            if itoy in ids:
                raise ValueError(f"Duplicate toy in {path}")
            ids.add(itoy)
            rhat, lo, hi, pull = map(float, (best, low, high, value))
            if math.isfinite(rhat):
                biases.append(rhat - signal)
                counts[int(ix)] = counts.get(int(ix), 0) + 1
            if math.isfinite(pull):
                pulls.append(pull)
                widths[ipdf].append((hi - lo) / 2)
                covered[ipdf] += int(lo <= signal <= hi)
    if len(pulls) - before != int(row['n_valid']) or len(ids) > int(row['n_toys']):
        raise ValueError(f"Per-toy totals disagree with {csv_path}")


def bootstrap(pulls, seed):
    if len(pulls) < 2:
        return math.nan, math.nan
    rng = np.random.default_rng(seed)
    x = np.asarray(pulls)
    means = np.concatenate([rng.choice(x, size=(50, len(x))).mean(axis=1) for _ in range(40)])
    return np.percentile(means, [2.5, 97.5])


if not results:
    raise SystemExit(f'No results found under {args.input_dir}/{args.group}')

os.makedirs(args.output_dir, exist_ok=True)
summary_csv = os.path.join(args.output_dir, 'bias_group_summary.csv')
rows = []
for ipdf in sorted(results):
    toy_function, biases, pulls, counts = results[ipdf]
    low, high = bootstrap(pulls, 12000 + ipdf)
    rows.append({
        'interval_sources': str(stages[ipdf]),
        'target': sample[0], 'injection': sample[1],
        'n_requested': requested[ipdf], 'n_failed': requested[ipdf] - len(pulls),
        'valid_fraction': len(pulls) / requested[ipdf],
        'coverage68': covered[ipdf] / len(pulls) if pulls else math.nan,
        'mean_half_width': mean(widths[ipdf]),
        'pull_mean_lo95': low, 'pull_mean_hi95': high,
        'inside_0p2': abs(mean(pulls)) < 0.2 if pulls else '',
        'group': args.group,
        'toy_index': ipdf,
        'toy_function': toy_function,
        'n_toys': requested[ipdf], 'n_best': len(biases),
        'n_pulls': len(pulls),
        'bias_median': median(biases),
        'bias_mean': mean(biases),
        'bias_rms': rms(biases),
        'pull_median': median(pulls),
        'pull_mean': mean(pulls),
        'pull_rms': rms(pulls),
        'bestfit_index_counts': str(counts),
    })

fieldnames = list(rows[0].keys())
with open(summary_csv, 'w', newline='') as stream:
    writer = csv.DictWriter(stream, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)

summary_txt = os.path.join(args.output_dir, 'bias_group_summary.txt')
with open(summary_txt, 'w') as stream:
    header = (f'{"group":6s} {"toy function":28s} {"N":>6s} '
              f'{"bias med":>10s} {"bias mean":>10s} {"bias rms":>9s} '
              f'{"pull med":>9s} {"pull mean":>10s} {"pull rms":>9s}')
    stream.write(header + '\n')
    stream.write('-' * len(header) + '\n')
    for row in rows:
        stream.write(
            f'{row["group"]:6s} {row["toy_function"]:28s} {row["n_toys"]:6d} '
            f'{row["bias_median"]:10.4f} {row["bias_mean"]:10.4f} '
            f'{row["bias_rms"]:9.4f} {row["pull_median"]:9.3f} '
            f'{row["pull_mean"]:10.3f} {row["pull_rms"]:9.3f}\n')
print(open(summary_txt).read())
print(f'Wrote {summary_csv}')


# ----------------------------------------------------------------------
# Pull distributions: one plot per toy family, plus a combined panel
# ----------------------------------------------------------------------
r.gStyle.SetOptStat(0)
r.gStyle.SetTitleStyle(0)

def fill_pull_hist(name, title, pulls):
    hist = r.TH1F(name, title, args.pull_bins, args.pull_min, args.pull_max)
    for value in pulls:
        hist.Fill(value)
    hist.SetStats(0)
    hist.SetMarkerStyle(20)
    hist.SetMarkerSize(0.6)
    hist.SetLineWidth(2)
    hist.GetXaxis().SetTitle('(r_{hat} - r_{inj}) / sigma_{68}')
    hist.GetYaxis().SetTitle('toys')
    # leave room for the statistics box above the peak
    hist.SetMinimum(0.0)
    hist.SetMaximum(1.70 * hist.GetMaximum())
    return hist


def fit_and_annotate(hist, pulls, x=0.56, y=0.88, size=0.036):
    """Draw a Gaussian fit (if possible) and a compact statistics box.

    Returns the three Gaussian parameters as a tuple, or None if the fit
    failed.  The parameters are kept so that the multi-panel canvas can draw
    its own copy of the curve (the TF1 owned by the histogram dies with the
    per-family canvas).
    """
    mu = sig = mu_err = sig_err = chi2 = ndf = float('nan')
    pars = None
    if hist.GetEntries() >= 5:
        result = hist.Fit('gaus', 'SQ0')
        func = hist.GetFunction('gaus')
        if func and int(result) == 0:
            func.SetLineColor(r.kRed)
            func.SetLineWidth(2)
            func.Draw('SAME')
            mu, mu_err = func.GetParameter(1), func.GetParError(1)
            sig, sig_err = func.GetParameter(2), func.GetParError(2)
            chi2, ndf = func.GetChisquare(), func.GetNDF()
            pars = (func.GetParameter(0), mu, sig)
    med = median(pulls)
    line = r.TLine(med, 0.0, med, hist.GetMaximum())
    line.SetLineStyle(2)
    line.SetLineColor(r.kGray + 2)
    line.Draw('SAME')
    text = r.TLatex()
    text.SetNDC(True)
    text.SetTextSize(size)
    rows_txt = [
        f'N = {len(pulls)}',
        f'median = {med:+.3f}',
        f'mean = {mean(pulls):+.3f}',
        f'RMS  = {rms(pulls):.3f}',
        f'Gauss: {mu:+.3f} #pm {mu_err:.3f}',
        f'#sigma = {sig:.3f} #pm {sig_err:.3f}',
        f'#chi^{{2}}/ndf = {chi2:.0f}/{ndf:.0f}',
    ]
    for irow, row_txt in enumerate(rows_txt):
        text.DrawLatex(x, y - irow * 1.25 * size, row_txt)
    return pars


pull_hists = {}
fit_pars = {}
for ipdf in sorted(results):
    toy_function, biases, pulls, counts = results[ipdf]
    if not pulls:
        print(f'[WARNING] no valid pulls for toy family {toy_function} -- skipping plot')
        continue
    hist = fill_pull_hist(
        f'pull_{args.group}_{ipdf}',
        f'{args.group} pull, truth = {toy_function}', pulls)
    pull_hists[ipdf] = hist

    canvas = r.TCanvas(f'c_pull_{ipdf}', '', 800, 600)
    canvas.SetLeftMargin(0.13)
    canvas.SetBottomMargin(0.13)
    hist.Draw('E1')
    fit_pars[ipdf] = fit_and_annotate(hist, pulls)
    for ext in ('png', 'pdf'):
        canvas.SaveAs(os.path.join(args.output_dir,
                                   f'pulls_{args.group}_{toy_function}.{ext}'))
    canvas.Close()
    print(f'Wrote {args.output_dir}/pulls_{args.group}_{toy_function}.(png|pdf)')

if pull_hists:
    ncols = 2 if len(pull_hists) == 4 else 3
    nrows = int(math.ceil(len(pull_hists) / ncols))
    panel = r.TCanvas('c_pulls_all', '', 500 * ncols, 420 * nrows)
    panel.Divide(ncols, nrows)
    for index, ipdf in enumerate(sorted(pull_hists)):
        panel.cd(index + 1)
        r.gPad.SetLeftMargin(0.15)
        r.gPad.SetBottomMargin(0.17)
        r.gPad.SetRightMargin(0.05)
        r.gPad.SetTopMargin(0.16)
        hist = pull_hists[ipdf]
        hist.SetTitle(pull_hists[ipdf].GetTitle())
        hist.GetXaxis().SetTitle('pull')
        hist.GetYaxis().SetTitle('')
        hist.GetXaxis().SetTitleSize(0.050)
        hist.GetXaxis().SetLabelSize(0.045)
        hist.GetXaxis().SetTitleOffset(1.00)
        hist.GetYaxis().SetTitleSize(0.050)
        hist.GetYaxis().SetLabelSize(0.045)
        hist.GetYaxis().SetTitleOffset(0.80)
        hist.GetYaxis().SetMaxDigits(3)
        hist.Draw('E1')
        # Draw a fresh Gaussian with the parameters found on the per-family
        # canvas: the TF1 owned by the histogram is gone once that canvas is
        # closed, so it must not be reused here.
        pars = fit_pars.get(ipdf)
        if pars is not None:
            curve = r.TF1(f'gaus_panel_{ipdf}', 'gaus',
                          args.pull_min, args.pull_max)
            curve.SetParameters(*pars)
            curve.SetLineColor(r.kRed)
            curve.SetLineWidth(2)
            curve.Draw('SAME')
        med = median(results[ipdf][2])
        line = r.TLine(med, 0.0, med, hist.GetMaximum())
        line.SetLineStyle(2)
        line.SetLineColor(r.kGray + 2)
        line.Draw('SAME')
        label = r.TLatex()
        label.SetNDC(True)
        label.SetTextSize(0.040)
        label.DrawLatex(0.19, 0.86, f'N = {hist.GetEntries():.0f}, median = {med:+.2f}')
        if pars is not None:
            label.DrawLatex(0.19, 0.78,
                            f'Gauss #mu = {pars[1]:+.2f}, '
                            f'#sigma = {pars[2]:.2f}')
    for ext in ('png', 'pdf'):
        panel.SaveAs(os.path.join(args.output_dir,
                                  f'pulls_all_families_{args.group}.{ext}'))
    panel.Close()
    print(f'Wrote {args.output_dir}/pulls_all_families_{args.group}.(png|pdf)')


# Quick summary plot: median bias vs toy function index.
from array import array
finite = [row for row in rows if math.isfinite(row['bias_median'])]
if not finite:
    print('No finite best fits. See n_failed in the CSV.')
    raise SystemExit(0)
xvals = array('d', [float(row['toy_index']) for row in finite])
yvals = array('d', [row['bias_median'] for row in finite])
canvas = r.TCanvas('c_group_bias', '', 900, 600)
graph = r.TGraph(len(finite), xvals, yvals)
graph.SetMarkerStyle(20)
graph.SetTitle(f'{args.group}: {sample[0]} bias (median of rhat - injected);function index;median bias')
graph.Draw('AP')
for ext in ('png', 'pdf'):
    canvas.SaveAs(os.path.join(args.output_dir, f'bias_group_{args.group}.{ext}'))
canvas.Close()
print(f'Wrote {args.output_dir}/bias_group_{args.group}.(png|pdf)')
