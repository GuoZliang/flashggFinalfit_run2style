# Nominal bias studies

Use this directory for joint ggH tests and independent category tests. Commands below start at
the repository root, after the [installation and input setup](../../../README.md).
Always set `WORK` outside the source tree. Keep a given workspace set unchanged
until all its campaigns finish.

## Combined driver

Run this from the checkout root with a new external `WORK` and the split
trees described in the main README. This runs the complete ggH preparation,
generates random toys, fits and merges them locally.

```bash
bias=Combine/Checks/Bias_nominal
bash "$bias/run_all_group.sh" ggH 2 2 --model E24 --target cat2 \
  --truth bwzexp1 --tag local-demo --local
cat "$WORK/toys/E24/local-demo/summary.csv"
```

The original positional arguments are group, toy count per truth and target,
and split size. This driver covers the six ggH channels. It defaults to A,
overall, four truths, 1,000 toys per truth and 50 per split.
Use `--reuse` with existing matching truth and nominal workspaces to skip
preparation. Without it, run in a fresh work area. The default batch mode
writes job descriptions without submitting. Use `--submit` explicitly to
queue them, then run the printed merge command after completion. For example,
to plan a full E24 campaign using the workspaces prepared above, run

```bash
bash "$bias/run_all_group.sh" ggH 1000 25 --model E24 --target all \
  --tag production --reuse --prepare-only
```

Use different tags for different campaigns. Existing campaign directories
are preserved. The stages below give finer control over the same workflow.

## Two distinct questions

1. **Asimov** fits one expected spectrum for each truth and signal target.
   It is a quick check of the fitted signal strength and likelihood interval.
2. **Fluctuated toys** repeatedly generate pseudo-experiments, profile the
   alternative background families, then measure the distribution of fitted
   signal strengths. The mean normalized pull is the primary toy statistic.

`overall` injects signal in all six channels with one common strength.
`catN` injects signal in channel N and sets the other five signal yields to
zero during both generation and fitting. All six background channels remain
in the likelihood. `SingleCategorySignal.py` implements that switch in
`per_cat.root`. Never reduce the input card to a single bin for this test.

## Stage 1. Prepare paired workspaces

```bash
bias=Combine/Checks/Bias_nominal
bash "$bias/prepare_group_files.sh" A B21 B334455 E24
```

This invokes `prepare.sh` for the data and signal trees, the original
Datacard yields and card writers, the MC fit, fTest and the fixed truth set.
`build.py` then creates one background file, a resolved card and two Combine
workspaces per model. Omit unneeded model names. With no names it builds all
four. If the files already exist, start at the next stage. For individual
stages, custom orders and the equations see the root README.

| Output in `$WORK` | Meaning |
|---|---|
| `Datacard/Datacard_tutorial_ggH.txt` | Shared template from `RunYields.py` and `makeDatacard.py --groupBkgModel` |
| `truth/fit.root` and `truth/per_cat.root` | Generators with four ordered truth branches |
| `MODEL/fit.root` and `MODEL/per_cat.root` | Nominal fit workspaces for overall and targeted injection |
| `MODEL/sidebands.csv` | B and E branch prefit diagnostics |
| `MODEL/orders.json` | Local transfer orders, cat1 first |

The truth index is fixed during generation. The fit profiles one shared
`pdfindex_ggH_13TeV` across the six channels. Fit indices are local to the
chosen model. The truth mapping is 0 = `2exp_old3`, 1 = `mBW3`, 2 = `bwzexp1`
and 3 = `dytFcheb1`. The earlier five-truth studies included BWZ gamma.
Their campaign files and thresholds must be interpreted with their own setup.

Inspect the actual RooMultiPdf names before launching a large study.

```bash
python3 "$bias/RunGroupBiasStudy.py" \
  -d "$WORK/truth/per_cat.root" -w "$WORK/E24/per_cat.root" \
  --target cat2 --listFunctions
```

## Stage 2. One Asimov check

```bash
python3 "$bias/asimov.py" generate
python3 "$bias/asimov.py" fit --model E24 --target cat2 --truth bwzexp1 --timeout 900
cat "$WORK/fits/E24/cat2_bwzexp1.csv"
```

Generation checks the 28 input spectra. All fit models reuse them. Omitting
both filters on `fit` runs the full matrix for that model. There is no random
seed or sample mean in an Asimov result.

## Stage 3. Local toy smoke test

```bash
bash "$bias/run_group_bias_local.sh" --model E24 --tag smoke \
  --target cat2 --truth bwzexp1 --n-toys 2 --split 2 --seed 12000
cat "$WORK/toys/E24/smoke/summary.csv"
```

This runs real Combine jobs. Two toys test the software only. To check
the overall fit, use `--target overall` and a fresh tag. Every tag is a new
campaign. `--n-toys` is the number **per target per generating family**.
`--split` is the maximum per process. A short final batch is supported.
Use `--baseline-only` for an explicitly shorter diagnostic with no interval
recovery. Record that choice when comparing results.

## Stage 4. Production splits and merging

For a reproducible comparison, use identical targets, truths, split sizes
and seeds and the same truth workspace across models. Preparing creates
files only. The following prepares 7 × 4 × 40 = 1,120 jobs per model, or
28,000 toys per model. Start with a small local run to estimate resources.

```bash
for model in A B21 B334455 E24; do
  python3 "$bias/create_group_bias_jobs.py" prepare --model "$model" \
    --tag nominal --target all --truth all --n-toys 1000 --split 25 --seed 12000
done
campaign="$WORK/toys/E24/nominal"
condor_submit -dry-run "$campaign/preview.ads" "$campaign/submit.sub"
```

HTCondor jobs require a shared filesystem with the same absolute paths,
CMS CVMFS and the CMSSW environment used for compilation. The submit file
inherits the environment. Check local accounting and queue settings before
submission. Submit from the configured shell.

```bash
condor_submit "$campaign/submit.sub"
```

Use a separate small campaign to test the exact worker locally, e.g.

```bash
python3 "$bias/create_group_bias_jobs.py" prepare --model B21 \
  --tag worker --target overall --truth bwzexp1 --n-toys 2 --split 1
manifest="$WORK/toys/B21/worker/campaign.json"
bash "$bias/run_group_bias_condor.sh" "$manifest" 0
bash "$bias/run_group_bias_condor.sh" "$manifest" 1
python3 "$bias/create_group_bias_jobs.py" merge "$manifest"
```

Each job checks workspace hashes and refuses to overwrite an existing split.
For a failed job, inspect its log, move its incomplete split directory out
of the campaign and rerun only that process number after the job has stopped.
Do not run local and batch workers on the same split simultaneously. Once
all selected campaigns finish, merge each and verify pairing.

```bash
for model in A B21 B334455 E24; do
  python3 "$bias/create_group_bias_jobs.py" merge "$WORK/toys/$model/nominal/campaign.json"
done
python3 "$bias/verify_paired_toys.py" "$WORK"/toys/{A,B21,B334455,E24}/nominal/campaign.json
```

The driver assigns seeds by target, truth and split, independent of model.
`verify_paired_toys.py` compares every generated entry by category, mass and
weight. Identical seeds alone are insufficient evidence of identical inputs.

## What happens inside a batch

* `RunGroupBiasStudy.py` checks the six RooMultiPdfs and shared index in
  the two workspaces. GenerateOnly uses a positive toy count and injected
  $r=1$ at 125 GeV. The driver freezes MH and signal peak/width parameters
  using the original `--statOnly` convention. This flag leaves other
  nuisances, including the card's signal MCStat terms, in place.
* The fit uses `MultiDimFit --algo singles --robustFit 1` with the nominal
  index floating. It stores the selected index per toy and the lower and
  upper interval values. The standard signal range is $[-20,20]$.
* `run_batch.py` and `interval_checks.py` port the original production
  recovery sequence. Valid baseline results are kept. Missing intervals
  trigger a singles retry on the original batch with additional minimizer
  fallback. For remaining failures a floating-index grid is attempted when
  the baseline minimum exists. The last step scans each fixed branch and
  combines likelihoods on a common NLL reference, retrying with strategy 2
  if necessary. The branch count is read from the model. A/E have three,
  B has four. A failed command stops the job. An unusable interval after
  recovery stays in the failure count.
* Each split stores `BiasToys/`, `BiasFits/`, `BiasPlots/`, `run.log` and a
  CSV below `TARGET/BiasJobs_group/ggH/pdfK/splitJ/`. With recovery enabled,
  `recovery/*/result.csv` keeps the baseline, final interval and source for
  each requested toy. The standard driver uses one worker per split.
* `merge_group_bias_results.py` recomputes statistics from per-toy values,
  checks valid counts and duplicate seeds, and writes per-target CSV, text
  and PDF/PNG plots under `TARGET/summary_group/`. Use the manifest-aware
  `merge` command above so missing jobs cannot silently reduce the sample.

## Interpreting results

Read `$WORK/toys/MODEL/TAG/summary.csv`, one row per target and truth.
For usable intervals the pull is

$$
p_j=\frac{\hat r_j-r_{\rm inj}}{(r_{j,\rm hi}-r_{j,\rm lo})/2}.
$$

The historical point-estimate screen is $|\overline p|<0.2$ **for each
truth separately**. `inside_0p2` is blank with no usable pulls. Inspect
`n_failed`, `valid_fraction`, `interval_sources`, `pull_rms`, `coverage68`
and the 95% bootstrap interval for the mean (2,000 resamples) alongside
the point estimate. The pull and coverage use only usable intervals.
Raw bias uses finite best fits, even if the interval failed. The Gaussian
overlay is diagnostic. Never average truth families to hide a failing case.

## Compare models

With Matplotlib 3.6 or later, make one panel per truth. Rows show the target
and each model's mean pull, bootstrap limits and usable count. Missing tests
are labeled absent. A row with zero valid pulls has no point.

```bash
python3 "$bias/plotBiasSummary.py" -o "$WORK/comparison" \
  "$WORK"/toys/{A,B21,B334455,E24}/nominal/summary.csv
```

## Independent categories

Start from the root after `bash run_fits.sh` and `source setup.sh`. Keep
`ROOT_IO` unchanged. If reusing an existing compatible production, set
`ANALYSIS_DIR` to its checkout root. The default is this checkout.

```bash
bias=Combine/Checks/Bias_nominal
export WORK=/absolute/path/to/new/shared/campaign
bash "$bias/run_all.sh" --prepare-only
(cd "$WORK/single" && condor_submit -dry-run jobs.dry condor/submit.sub)
# Submit once from the same CMSSW environment
(cd "$WORK/single" && condor_submit condor/submit.sub)
# After all workers finish
bash "$bias/run_all.sh" --merge
```

* `preparefiles.sh` copies 11 nominal Combine workspaces, runs fTest with
  `--fitForToy` for ggH and VBF separately, rewrites the shape paths in
  the individual cards and builds 11 truth workspaces with text2workspace.
  Each card imports only one category. Standard output files stay intact.
* `create_condor_jobs.py` checks each envelope, records workspace hashes and
  plans 2,000 toys per category and truth in batches of 200 (440 jobs).
  Override with `--n-toys N --split S --seed K`. Use `--reuse` only for
  already prepared pairs without a plan. On a fresh campaign `--submit`
  prepares and submits directly. Without it the driver stops after planning.
* `run_bias_condor.sh` uses the shared checkout, CMSSW and work directory.
  It calls `RunGroupBiasStudy.py --single-channel` in a separate
  `BiasJobs/<cat>/pdf<index>/split<part>` directory. Each job uses the
  nominal card's discrete index and records its fitted family and intervals.
  Joint recovery and the signal selector are disabled for these cards.
* `--merge` checks the expected category, truth, seed, split and count for
  every batch before generating per-category plots and
  `$WORK/single/summary/single_channel.csv` with 44 rows. Inspect failed
  intervals before using any bias summary.

## Older one-channel tools

`RunBiasStudy.py`, `RunBiasStudy_discrete.py`, `biasUtils.py`,
`plotBiasResults.py`, `merge_bias_results.py` and `create_discrete_bias_jobs.py`
are retained for single-channel cards with one RooMultiPdf. Their inputs
and output layout differ from those of the joint study. The standalone
worker `run_discrete_by_cat.sh` is for that older transfer-based batch mode.
Use the group scripts for both overall and targeted tests of the four presets.
