#!/usr/bin/env python3
"""Joint discrete profiling for six-channel overall or single-signal toys."""
import argparse
import csv
import glob
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('-d', '--toyDatacard', required=True,
                    help='group workspace used to GENERATE pseudo-data')
parser.add_argument('-w', '--fitDatacard', required=True,
                    help='nominal group workspace used to FIT pseudo-data')
parser.add_argument('--toyWorkspace', default='w')
parser.add_argument('--fitWorkspace', default='w')
parser.add_argument('-b', '--BDTCategory', default='ggH',
                    help='group name (ggH / VBF), used in file names and CSV')
parser.add_argument('--toyIndex', type=int, default=0)
parser.add_argument('-n', '--nToys', type=int, default=100)
parser.add_argument('-e', '--expectSignal', type=float, default=1.)
parser.add_argument('-m', '--mH', type=float, default=125.)
parser.add_argument('--poi', default='r')
parser.add_argument('-s', '--seed', type=int, default=-1,
                    help='base seed; split j uses seed+j to stay reproducible')
parser.add_argument('--split', type=int, default=-1,
                    help='toys per batch (default: all nToys in one go)')
parser.add_argument('--toySplit', type=int, default=-1,
                    help='index of the batch to run (default: all batches)')
parser.add_argument('--listFunctions', action='store_true',
                    help='print the generating and fitting families and exit')
parser.add_argument('--dryRun', action='store_true')
parser.add_argument('--algo', default='singles', choices=['singles', 'none'],
                    help="MultiDimFit algorithm.  'singles' (default) gives "
                         "rhat and the two-sided 68%% interval (needed for the "
                         "pull); 'none' only fits rhat and is faster")
parser.add_argument('--fast', action='store_true',
                    help='Drop --robustFit and the fallback minimisers and use '
                         'strategy 0 (about 10-30x faster per toy; use only '
                         'after checking that the pulls are unchanged)')
parser.add_argument('--statOnly', action='store_true',
                    help='freeze the signal-shape parameters in toy and fit')
parser.add_argument('--outCSV', default=None)
parser.add_argument('-c', '--combineOptions', default=(
    '--setParameterRanges r=-20,20 '
    '--cminDefaultMinimizerStrategy 1 '
    '--X-rtd MINIMIZER_freezeDisassociatedParams '
    '--X-rtd MINIMIZER_multiMin_hideConstants '
    '--X-rtd MINIMIZER_multiMin_maskConstraints'
))
parser.add_argument('--single-channel', action='store_true', help='Use one isolated nominal category and its matching truth')
parser.add_argument('--target', choices=['overall'] + [f'cat{i}' for i in range(1,7)], default='overall')
parser.add_argument('--recover', action='store_true', help='Retry missing singles intervals and scan the same toys')
args = parser.parse_args()
if args.recover and (args.algo != "singles" or args.expectSignal != 1 or args.poi != "r"
                     or args.fast or args.combineOptions != parser.get_default("combineOptions")):
    parser.error("Interval recovery uses the standard robust singles settings with injected r=1")
if args.nToys <= 0 or args.toyIndex < 0:
    parser.error('--nToys must be positive and --toyIndex >= 0')
if os.path.abspath(args.toyDatacard) == os.path.abspath(args.fitDatacard):
    parser.error('Use different workspaces for toy generation and nominal fit')

# --fast: strategy 0 and no robust-fit retries.
if args.fast:
    args.combineOptions = (
        '--setParameterRanges r=-20,20 '
        '--cminDefaultMinimizerStrategy 0 '
        '--X-rtd MINIMIZER_freezeDisassociatedParams '
        '--X-rtd MINIMIZER_multiMin_hideConstants '
        '--X-rtd MINIMIZER_multiMin_maskConstraints'
    )

import ROOT as r

library_dir = os.environ.get('BIAS_LIBRARY_DIR')
if not library_dir:
    base, arch = os.environ.get('CMSSW_BASE'), os.environ.get('SCRAM_ARCH')
    if base and arch:
        library_dir = os.path.join(base, 'lib', arch)
if not library_dir:
    raise RuntimeError('Initialize CMSSW (cmsenv) or set BIAS_LIBRARY_DIR')
for lib in ('libHiggsAnalysisCombinedLimit.so', 'libflashggFinalFitDYCore.so'):
    library = os.path.join(library_dir, lib)
    if r.gSystem.Load(library) < 0:
        raise RuntimeError(f'Cannot load {library}')
r.gROOT.SetBatch(True)


def argset_list(argset):
    iterator = argset.createIterator()
    found = []
    while True:
        item = iterator.Next()
        if not item:
            break
        found.append(item)
    return found


def load_group_workspace(path, workspace_name):
    """Return (file, workspace, [multipdfs], index-name, [member names]).

    A group workspace must contain one RooMultiPdf per category and exactly
    ONE pdf index shared by all of them.
    """
    tf = r.TFile.Open(path)
    if not tf or tf.IsZombie():
        raise RuntimeError(f'Cannot open ROOT workspace: {path}')
    ws = tf.Get(workspace_name)
    if not ws:
        raise RuntimeError(f'Workspace {workspace_name!r} missing in {path}')

    multipdfs = [pdf for pdf in argset_list(ws.allPdfs())
                 if pdf.InheritsFrom('RooMultiPdf')]
    indices = [cat for cat in argset_list(ws.allCats())
               if cat.GetName().startswith('pdfindex')]
    if not multipdfs:
        raise RuntimeError(f'No RooMultiPdf found in {path}')
    if len(indices) != 1:
        raise RuntimeError(
            f'{path}: expected ONE shared pdfindex for the whole group, found '
            f'{[i.GetName() for i in indices]}.  Rebuild the background with '
            f'group mode (RunBackgroundScripts.py --groupMode) and make the '
            f'card point every channel at the same background file.')
    index = indices[0]
    nstates = index.numTypes()
    for mp in multipdfs:
        if mp.getNumPdfs() != nstates:
            raise RuntimeError(
                f'{path}: {mp.GetName()} has {mp.getNumPdfs()} pdfs but the '
                f'shared index has {nstates} states -- the envelope of this '
                f'category is not compatible with the shared index.')
    names = [multipdfs[0].getPdf(i).GetName() for i in range(nstates)]
    return tf, ws, multipdfs, index.GetName(), names


toy_file, toy_ws, toy_mps, toy_index_name, toy_names = load_group_workspace(
    args.toyDatacard, args.toyWorkspace)
fit_file, fit_ws, fit_mps, fit_index_name, fit_names = load_group_workspace(
    args.fitDatacard, args.fitWorkspace)

print(f'TOY: {len(toy_mps)} channel envelopes, pdfindex={toy_index_name}, '
      f'{len(toy_names)} families')
for i, name in enumerate(toy_names):
    print(f'    toy index {i}: {name}')
print(f'FIT: {len(fit_mps)} channel envelopes, pdfindex={fit_index_name}, '
      f'{len(fit_names)} families')
for i, name in enumerate(fit_names):
    print(f'    fit index {i}: {name}')

# The same index name in both workspaces is what makes the study meaningful:
# toy family k is injected with one command and one family is chosen in the
# fit for the whole group.
if toy_index_name != fit_index_name:
    print(f'[WARNING] toy and fit index names differ '
          f'({toy_index_name} vs {fit_index_name}).  Both are set/fitted '
          f'explicitly so this still works, but check that this is intended.')

if args.single_channel:
    if args.target != 'overall' or args.recover:
        parser.error("Single-channel cards do not use targetCat or joint interval recovery")
    for mps in (toy_mps, fit_mps):
        if len(mps) != 1 or args.BDTCategory not in mps[0].GetName().split("_"):
            raise ValueError(f"Expected a single envelope for {args.BDTCategory}")
elif len(toy_mps) != 6 or len(fit_mps) != 6:
    raise ValueError("Expected all six ggH channels")
target_values, target_frozen = [], []
for ws in (toy_ws,fit_ws):
    if bool(ws.var('targetCat')) != (args.target != 'overall'):
        raise ValueError("Use fit.root for overall and per_cat.root for cat1 through cat6")
if args.target != 'overall':
    target_values = ['targetCat=' + args.target[3:]]
    target_frozen = ['targetCat']

if args.listFunctions:
    raise SystemExit(0)
if args.toyIndex >= len(toy_names):
    raise RuntimeError(f'--toyIndex {args.toyIndex} outside 0..{len(toy_names)-1}')


def short_family_name(pdf_name):
    """Strip the bookkeeping prefix from an envelope member name.

    'env_pdf_1_13TeV_2exp_old3' -> '2exp_old3'
    'prefit_pdf_1_13TeV_mBW_pub_cheb_t2' -> 'mBW_pub_cheb_t2'
    """
    import re
    return re.sub(r'^(?:env|prefit)_pdf_\d+_13TeV_', '', pdf_name)


def signal_shape_vars(ws, label):
    """Signal-shape nuisances of all channels (CMS_hmm_{peak,sigma}_*)."""
    names = sorted(
        v.GetName() for v in argset_list(ws.allVars())
        if v.GetName().startswith('CMS_hmm_peak_')
        or v.GetName().startswith('CMS_hmm_sigma_')
    )
    print(f'{label}: signal-shape parameters to freeze: {names}', flush=True)
    return names


toy_signal_vars = signal_shape_vars(toy_ws, 'TOY') if args.statOnly else []
fit_signal_vars = signal_shape_vars(fit_ws, 'FIT') if args.statOnly else []


def call(cmd):
    print('RUN:', shlex.join(cmd), flush=True)
    if not args.dryRun:
        subprocess.run(cmd, check=True)


# Resolve combine robustly: plain 'combine' can be ImageMagick's binary when
# the shell hash is stale or PATH was not set by cmsenv.
COMBINE = os.path.join(os.environ.get('CMSSW_BASE', ''),
                       'bin', os.environ.get('SCRAM_ARCH', ''), 'combine')
if not (COMBINE and os.path.isfile(COMBINE)):
    COMBINE = shutil.which('combine') or 'combine'


def move_combine_output(label, method, destination):
    if args.dryRun:
        return
    candidates = glob.glob(f'higgsCombine_{label}.{method}.mH*.root')
    if len(candidates) != 1:
        raise RuntimeError(
            f'Expected exactly one Combine {method} output; found {candidates}')
    shutil.move(candidates[0], destination)
    if not os.path.isfile(destination) or os.path.getsize(destination) == 0:
        raise RuntimeError(f'Missing/empty Combine output: {destination}')


# ---------------------------------------------------------------------------
# Batch bookkeeping
# ---------------------------------------------------------------------------
split = args.split if args.split > 0 else args.nToys
if split > args.nToys:
    split = args.nToys
nbatches = int(math.ceil(args.nToys / split))
if args.toySplit >= 0:
    if args.toySplit >= nbatches:
        raise RuntimeError(f'--toySplit {args.toySplit} outside 0..{nbatches-1}')
    batches = [args.toySplit]
else:
    batches = list(range(nbatches))

for directory in ('BiasToys', 'BiasFits', 'BiasPlots', 'recovery'):
    Path(directory).mkdir(exist_ok=True)

for ibatch in batches:
    ntoys = min(split, args.nToys - ibatch * split)
    seed = args.seed + ibatch if args.seed >= 0 else -1
    batch_tag = f'{args.BDTCategory}_toyPDF{args.toyIndex}_split{ibatch}'
    toy_output = f'BiasToys/{batch_tag}.root'
    fit_output = f'BiasFits/{batch_tag}_discrete.root'
    for output in (toy_output, fit_output):
        if Path(output).exists() and not args.dryRun:
            raise RuntimeError(f'Refusing to overwrite an existing result: {output}')

    # ---- generate one pseudo-experiment per toy -------------------------
    toy_cmd = [
        COMBINE, '-m', str(args.mH), '-d', args.toyDatacard,
        '-M', 'GenerateOnly', '--expectSignal', str(args.expectSignal),
        '-s', str(seed), '--saveToys', '-t', str(ntoys),
        '-n', f'_{batch_tag}',
        '--setParameters', ','.join([
            f'{toy_index_name}={args.toyIndex}',
            f'{args.poi}={args.expectSignal}',
            *target_values,
            *(f'{name}=0' for name in toy_signal_vars),
        ]),
        '--freezeParameters', ','.join([toy_index_name, 'MH', *target_frozen, *toy_signal_vars]),
    ]
    call(toy_cmd)
    move_combine_output(batch_tag, 'GenerateOnly', toy_output)

    # ---- joint discrete-profiling fit of the whole group ---------------
    fit_cmd = [
        COMBINE, '-m', str(args.mH), '-d', args.fitDatacard,
        '-M', 'MultiDimFit', '-P', args.poi, '--algo', args.algo,
        *([] if args.fast else [
            '--robustFit', '1',
            '--cminFallbackAlgo', 'Minuit2,Migrad,1:0.1',
            '--cminFallbackAlgo', 'Minuit2,Simplex,1:0.5',
        ]),
        '--saveSpecifiedIndex', fit_index_name,
        *shlex.split(args.combineOptions),
        '-t', str(ntoys), '-n', f'_{batch_tag}_discrete',
        '--toysFile', toy_output,
        '--setParameters', ','.join([
            f'{args.poi}={args.expectSignal}',
            *target_values,
            *(f'{name}=0' for name in fit_signal_vars),
        ]),
        '--freezeParameters', ','.join(['MH', *target_frozen, *fit_signal_vars]),
    ]
    # CRITICAL: the fit index is NOT frozen -- it is profiled over the group.
    call(fit_cmd)
    move_combine_output(f'{batch_tag}_discrete', 'MultiDimFit', fit_output)

    if args.dryRun:
        continue

    # ---- per-toy aggregation -------------------------------------------
    tf = r.TFile.Open(fit_output)
    if not tf or tf.IsZombie():
        raise RuntimeError(f'Cannot open discrete fit output: {fit_output}')
    tree = tf.Get('limit')
    if not tree:
        raise RuntimeError(f'Missing limit tree in {fit_output}')
    if not tree.GetBranch(fit_index_name):
        raise RuntimeError(
            f'--saveSpecifiedIndex failed: no {fit_index_name} branch in '
            f'{fit_output}')

    groups = {}
    for entry in range(tree.GetEntries()):
        tree.GetEntry(entry)
        itoy = int(getattr(tree, 'iToy'))
        q = float(getattr(tree, 'quantileExpected'))
        value = float(getattr(tree, args.poi))
        by_toy = groups.setdefault(itoy, {})
        if abs(q + 1.) < 1.e-4:
            by_toy['best'] = value
            by_toy['fit_index'] = int(getattr(tree, fit_index_name))
        elif abs(q + 0.32) < 0.005:
            # combine writes the lower interval edge with quantileExpected=-0.32
            by_toy['low'] = value
        elif abs(q - 0.32) < 0.005:
            by_toy['high'] = value

    if args.recover:
        from run_batch import recover_batch
        groups = recover_batch(toy_output, fit_output, fit_cmd, len(fit_names), ntoys,
                               Path("recovery") / batch_tag)
    best_counts = {i: 0 for i in range(len(fit_names))}
    for toy in groups.values():
        ix = toy.get('fit_index')
        if ix is None:
            continue
        if ix not in best_counts:
            raise RuntimeError(f'Unexpected profiled fit index {ix} in {fit_output}')
        best_counts[ix] += 1

    # Interval quality cuts, as in the per-category study.
    poi_range = None
    tokens = shlex.split(args.combineOptions)
    for pos, tok in enumerate(tokens):
        spec = tokens[pos + 1] if tok == '--setParameterRanges' and pos + 1 < len(tokens) else (
            tok.split('=', 1)[1] if tok.startswith('--setParameterRanges=') else None)
        if spec is None:
            continue
        for assignment in spec.split(':'):
            name, equal, limits = assignment.partition('=')
            if equal and name == args.poi:
                poi_range = tuple(map(float, limits.split(',', 1)))
                break
    boundary_tol = max(1.e-6, 1.e-5 * (poi_range[1] - poi_range[0])) if poi_range else 0.

    biases, pulls = [], []
    for toy in groups.values():
        if 'best' not in toy:
            continue
        best = toy['best']
        biases.append(best - args.expectSignal)
        if not all(k in toy for k in ('best', 'low', 'high')):
            continue
        lo, hi = toy['low'], toy['high']
        if not all(math.isfinite(x) for x in (best, lo, hi)) or not lo < best < hi:
            continue
        if poi_range and (lo <= poi_range[0] + boundary_tol
                          or hi >= poi_range[1] - boundary_tol):
            continue
        toy['pull'] = (best - args.expectSignal) / (0.5 * (hi - lo))
        pulls.append(toy['pull'])

    n_valid = len(pulls)
    # NOTE: the counter must use the size of THIS batch (ntoys), not args.nToys
    # (which is the total over all batches).
    n_failed = ntoys - n_valid
    print(f'Toy PDF {args.toyIndex} split {ibatch}: {n_valid}/{ntoys} valid pulls, '
          f'{n_failed} invalid/missing')
    print('Best-fit PDF selection counts:', best_counts)

    # Keep the raw per-toy numbers: the merging script needs them to combine
    # several batches into exact median / RMS values.
    values_file = f'BiasFits/values_{batch_tag}.txt'
    with open(values_file, 'w') as stream:
        stream.write('# iToy rhat low high pull fit_index\n')
        for itoy in sorted(groups):
            toy = groups[itoy]
            best = toy.get('best', float('nan'))
            lo = toy.get('low', float('nan'))
            hi = toy.get('high', float('nan'))
            pull = toy.get('pull', float('nan'))
            stream.write(f'{itoy} {best:.8g} {lo:.8g} {hi:.8g} {pull:.8g} '
                         f'{toy.get("fit_index", -1)}\n')

    # ---- pull histogram + gaussian fit (for plots/diagnostics) ----------
    label = batch_tag
    hist = r.TH1F(f'pull_{label}', f'{args.BDTCategory} group pull;Pull;Toys',
                  160, -8, 8)
    for pull in pulls:
        hist.Fill(pull)
    canvas = r.TCanvas(f'c_{label}', '', 800, 600)
    hist.Draw()
    mu = mu_err = sigma = sigma_err = chi2 = float('nan')
    if len(pulls) >= 5:
        result = hist.Fit('gaus', 'SQ0')
        fit = hist.GetFunction('gaus')
        if fit and int(result) == 0:
            mu, mu_err = fit.GetParameter(1), fit.GetParError(1)
            sigma, sigma_err = fit.GetParameter(2), fit.GetParError(2)
            chi2 = fit.GetChisquare()
    for ext in ('pdf', 'png'):
        canvas.SaveAs(f'BiasPlots/{label}_discrete_pulls.{ext}')
    canvas.Close()

    # Robust estimators: the median bias is the number quoted for the group.
    def median(values):
        values = sorted(values)
        if not values:
            return float('nan')
        n = len(values)
        return 0.5 * (values[(n - 1) // 2] + values[n // 2])

    def mean(values):
        return sum(values) / len(values) if values else float('nan')

    def rms(values):
        if len(values) < 2:
            return float('nan')
        m = mean(values)
        return math.sqrt(sum((v - m) ** 2 for v in values) / (len(values) - 1))

    bias_median = median(biases)
    bias_mean = mean(biases)
    bias_std = rms(biases)
    pull_median = median(pulls)
    best_function_counts = {fit_names[i]: n for i, n in best_counts.items()}

    toy_name = toy_names[args.toyIndex]
    short_names = [short_family_name(name) for name in toy_names]
    if len(set(short_names)) == len(short_names):
        toy_name = short_family_name(toy_names[args.toyIndex])

    fieldnames = [
        'target', 'seed', 'injection', 'category', 'toy_function', 'toy_index', 'fit_function', 'fit_method',
        'n_toys', 'bias_median', 'bias_mean', 'bias_std',
        'pull_median', 'pull_mean', 'pull_std',
        'bias_pull', 'bias_pull_err', 'fit_sigma', 'fit_sigma_err',
        'fit_chi2', 'fit_valid', 'n_valid', 'n_failed',
        'bestfit_index_counts', 'bestfit_function_counts',
        'split', 'n_split_toys',
    ]
    outcsv = args.outCSV or (
        f'bias_group_{args.BDTCategory}_pdf{args.toyIndex}_split{ibatch}.csv')
    if Path(outcsv).exists():
        raise RuntimeError(f'Refusing to overwrite existing CSV: {outcsv}')
    with open(outcsv, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerow({
            'target': args.target, 'seed': seed, 'injection': args.expectSignal,
            'category': args.BDTCategory,
            'toy_function': toy_name,
            'toy_index': args.toyIndex,
            'fit_function': 'discrete',
            'fit_method': 'discrete',
            'n_toys': ntoys,
            'bias_median': bias_median,
            'bias_mean': bias_mean,
            'bias_std': bias_std,
            'pull_median': pull_median,
            'pull_mean': mean(pulls),
            'pull_std': rms(pulls),
            'bias_pull': mu,
            'bias_pull_err': mu_err,
            'fit_sigma': sigma,
            'fit_sigma_err': sigma_err,
            'fit_chi2': chi2,
            'fit_valid': 1 if n_valid >= 5 else 0,
            'n_valid': n_valid,
            'n_failed': n_failed,
            'bestfit_index_counts': str(best_counts),
            'bestfit_function_counts': str(best_function_counts),
            'split': ibatch,
            'n_split_toys': ntoys,
        })
    tf.Close()
    print(f'Wrote {outcsv}; bias(median) = {bias_median:.4f}, '
          f'pull(median) = {pull_median:.3f}')

toy_file.Close()
fit_file.Close()
