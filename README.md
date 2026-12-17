# flashggFinalFit for Run 2 style H → μμ studies

This repository contains the analysis source tree and a dedicated
[Bias_nominal workflow](Combine/Checks/Bias_nominal/README.md). It uses the
existing flashggFinalFit `hgg` object names. It is experimental. Previous
run directories, datasets, generated cards and fit outputs are excluded.

**Which entry point should I run?**

For independent fits to 11 categories, see [single-channel tests](#single-channel-tests).
For the end-to-end ggH bias driver, see [run_all_group.sh](Combine/Checks/Bias_nominal/README.md#combined-driver).
For the standard ggH plus VBF analysis, see [standard production](#standard-ggh-and-vbf-production).

| Goal | Entry point from this directory | Inputs and outputs |
|---|---|---|
| Test A, B21, B334455 or E24 | `bash Combine/Checks/Bias_nominal/prepare_group_files.sh E24` | Six ggH categories only. All fit products go to `$WORK`. |
| Check expected signal bias | `python3 Combine/Checks/Bias_nominal/asimov.py` | Deterministic pseudo-data, overall or one signal category. |
| Measure toy bias and coverage | `bash Combine/Checks/Bias_nominal/run_group_bias_local.sh` | Fluctuated pseudo-experiments. For options and HTCondor see [the study guide](Combine/Checks/Bias_nominal/README.md). |
| Test each conventional category independently | `bash Combine/Checks/Bias_nominal/run_all.sh --prepare-only` | Requires the standard analysis products. Creates a plan under `$WORK/single`. |
| Run the conventional final-fit chain | `bash run_fits.sh` | Six ggH and five VBF categories. Uses the standard in-tree output layout. |

Both paths start with data, signal MC and DY MC. The standard path uses
`Tree2WS.sh`, `Signal.sh`, `Background.sh`, `Datacard.sh` and `Combine.sh`.
The bias path isolates its work products so switching the fitted background
cannot replace the generating workspace. It uses the same Trees2WS converters,
signal fits, DYCore, fTest, yield extraction and grouped datacard machinery.

```text
Input trees
  +-- Trees2WS (data) ---------------------> fTest --fitForToy ----> truth
  |                                           +-- shared cores ---> A
  +-- Background/fitDYshapes + DYCore ------> fTest MC cores ------> B21 / B334455 / E24
  +-- Trees2WS (signal) --> Signal ---------> packaged signal + Datacard yields
                                               |
                 group card template + selected background + signal
                                               |
                                   text2workspace.py
                                      /          \
                              fit.root         per_cat.root
                             (overall)      (one active signal)
                                      \          /
                           Asimov or random toys, then fit
```

Each nominal model and the generator have their own pair of workspaces.
The toy generator fixes the truth index. The nominal fit profiles a shared
index over the six categories. In a `catN` test, only the signal in N is
active. All categories still constrain their backgrounds.

## Presets


| Build name | Orders in cat1…cat6 | Branches | Floating shape parameters per branch |
|---|---|---|---|
| A | 2,2,2,2,2,3 | double exponential, DY, modified BW | 13 local + 3 shared |
| B21 | 3,3,3,4,4,4 | Pow, Exp, Mod, Pow × exponential Bernstein | 21 |
| B334455 | 3,3,4,4,5,5 | same four as B21 | 24 |
| E24 | 4,4,4,4,4,4 | Exp, Pow, Mod | 24 |

Counts exclude rates, signal nuisances and the discrete index. B334455 is the
retained higher-order candidate. In the earlier partial Asimov comparison it had
one threshold exceedance in 12 resolved per-category cases versus two in 12 for
B335455. Both had 12 unresolved per-category cases and four unresolved overall
cases. This is a provisional choice. Repeat the tests with the actual input
sample before drawing physics conclusions. Fresh MC fits, truth fits and starting
values can differ from archived fits.

## Installation

Use Bash on EL9 with CMS CVMFS. Start in an empty parent directory. The checkout name **flashggFinalFit** is required for SCRAM library names,
includes and the FEWZ input path. Do not build two copies in the same release.

```bash
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
cmsrel CMSSW_14_1_0_pre4
cd CMSSW_14_1_0_pre4/src
eval "$(scram runtime -sh)"
git clone https://github.com/cms-analysis/HiggsAnalysis-CombinedLimit.git HiggsAnalysis/CombinedLimit
git -C HiggsAnalysis/CombinedLimit checkout 07b56c67ba6e4304b42c3a6cdba710d59c719192
git clone --no-checkout https://github.com/cms-analysis/CombineHarvester.git CombineHarvester
git -C CombineHarvester sparse-checkout init --cone
git -C CombineHarvester sparse-checkout set CombineTools
git -C CombineHarvester checkout 94017ba5a3a657f7b88669b1a525b19d34ea41a2
git clone https://github.com/GuoZliang/flashggFinalfit_run2style.git flashggFinalFit
scram b -j 4
eval "$(scram runtime -sh)"
cd flashggFinalFit
source ./setup.sh
python3 -c 'import ROOT, numpy, scipy, pandas, uproot, awkward'
command -v combine
command -v text2workspace.py
make -C Background -j2
```

SCRAM builds `DYCore` and its ROOT dictionaries. Make builds the background
library and the `fTest` and `fitDYshapes` executables. After changes to DYCore,
rerun SCRAM and rebuild Background. If you move the checkout, run
`make -C Background clean` before rebuilding because the library search path
is embedded in the binaries. Use the release's PyROOT and compatible Python
packages. Run Python with assertions enabled.

## Input and environment

In a new shell, source CMS defaults, enter the release's `src` directory,
run `eval "$(scram runtime -sh)"`, then enter `flashggFinalFit`. Run all
subsequent commands from this repository root unless indicated otherwise.

```bash
source ./setup.sh
export ROOT_IO=/absolute/path/to/ntuples_v3p0
export WORK=$(mktemp -d "$HOME/ggH-fit.XXXXXXXX")
echo "$WORK"
input="$ROOT_IO/tuples/split_tuples/ggH"
ls "$input"/{allData_combined,output_bkg,output_signal_M125_13TeV_cats_pythia8}.root
```

Keep the absolute path printed above. Re-export it to resume a run. Choose a
fresh work directory outside the checkout for a new sample or independent scan.
Paths should contain no spaces. The three input files have top-level trees
with N = 1,…,6.

| File | Tree | Required branches |
|---|---|---|
| `allData_combined.root` | `Data_13TeV_ggHcatN` | `CMS_hgg_mass` |
| `output_bkg.root` | `ggh_bkg_ggHcatN` | `CMS_hgg_mass`, `weight` |
| `output_signal_M125_13TeV_cats_pythia8.root` | `ggh_125_13TeV_ggHcatN` | `CMS_hgg_mass`, `weight` |

Mass is in GeV. The signal normalization assumes the combined sample's weight
convention. Check `tools/commonObjects.py` (combined luminosity entry 0.001)
and the expected yields before substituting other samples. The only bundled
ROOT file, `Background/DYshapes/fewz_spline.root`, contains the fixed
`fewz_spline_smear` theory input needed by the spline classes.

## First run with six ggH categories

For a single preset, run the following after the setup above. The first
command builds all its prerequisites. The second runs two fluctuated toys
with a single generating function. This is a software smoke test.

```bash
bias=Combine/Checks/Bias_nominal
bash "$bias/prepare_group_files.sh" E24
bash "$bias/run_group_bias_local.sh" --model E24 --tag smoke \
  --target cat2 --truth bwzexp1 --n-toys 2 --split 2
cat "$WORK/toys/E24/smoke/summary.csv"
```

The [complete toy procedure](Combine/Checks/Bias_nominal/README.md)
includes overall and per-category tests, paired seeds, interval recovery,
split jobs, merging, plots and diagnostics. Inspect each truth separately
using the mean pull criterion of 0.2. Two toys cannot validate a model.

### Equivalent preparation by stage, followed by an Asimov fit

Skip the preparation steps if the workspaces already exist.

Stop at the first failed command. Inspect the MC status table before using
the cores for a physics result.

```bash
bash prepare.sh data
bash prepare.sh signal
bash prepare.sh card
bash prepare.sh mc
(cd "$WORK" && python3 "$FINALFIT_ROOT/Combine/check_mc.py")
bash prepare.sh cores
bash prepare.sh truth
python3 Combine/build.py truth
python3 Combine/build.py E24
python3 Combine/asimov.py generate
python3 Combine/asimov.py fit --model E24 --target overall --truth bwzexp1
cat "$WORK/fits/E24/overall_bwzexp1.csv"
```

To reuse a packaged signal, set `SIGNAL_DIR` to an absolute directory with
six compatible `CMS-HGG_sigfit_packaged_ggHcatN.root` files. Card generation
also requires the matching `$WORK/ws_GG2H` signal inputs for yield extraction.
Unset it to use `$WORK/Signal/outdir_packaged`. The data step writes
`$WORK/ws/allData_combined.root`. Generation runs once per signal and truth
configuration and checks all 28 inputs. Reuse them across model comparisons.

### Switch models or orders

```bash
bash prepare.sh A
python3 Combine/build.py A
python3 Combine/build.py B21
python3 Combine/build.py B334455
for model in A B21 B334455 E24; do
  python3 Combine/asimov.py fit --model "$model" --target cat2 --truth bwzexp1 --timeout 900
done
```

A uses data and the signal card with no fitted MC core input. B and E reuse
`cores/background.root`. E also reads the original MC for the fractions.
A different order vector replaces the selected model's products. Archive the
model directory and its fit results first or use a separate work area. Model
labels remain unchanged when overriding orders. Use six integers from 1 to 5.

```bash
# Alternative builds after preparing the same inputs
bash prepare.sh A 2,2,3,3,4,4
python3 Combine/build.py A
python3 Combine/build.py B21 --orders 3,3,4,4,5,5
python3 Combine/build.py E24 --orders 3,3,4,4,5,5
```

For A, the order map is passed to fTest. For B and E, inspect `orders.json`
and `sidebands.csv` in the model directory. Rebuild with the default commands
to restore the presets before a default scan. Changing only the fit model
does not require regenerating the truth inputs.

## Standard ggH and VBF production

This separate path requires both `ggH` and `VBF` directories under
`$ROOT_IO/tuples/split_tuples`. It writes converted workspaces next to
the trees and fit outputs under the checkout. Use a writable copy of
inputs and a separate checkout from active runs. The VBF tutorial expects
five categories and the same three filenames with the corresponding VBF
tree prefixes. If VBFcat6 is present it is excluded from the cards and tests.
The DY fitter selects each category from its matching input group even
when both files contain identically named categories. The standard driver
uses the default single MC attempt. Check the `fit_status` columns before
using model parameters. The four alternative presets target ggH only.

```bash
# Alternative to the six-category preparation, with both input groups
bash run_fits.sh
python3 Combine/check_workspaces.py
```

The check opens the 11 individual, two group and one combined workspace.
It checks each index name, category list and family count, then switches
every state to verify the selected PDF in each channel. The reference
counts are three for ggH and four for VBF. Update the check if changing
the standard envelope. Inspect `Combine/run_Signifiance_results_*.csv`
for the expected significances at 125 GeV with unit signal strength.

| Driver | Main scripts and products |
|---|---|
| `Background/fitDYshapes.sh` | Weighted ggH and VBF MC into `Background/DYshapes`. |
| `Tree2WS.sh` | Data and signal conversion to `ws`, `ws_GG2H` and `ws_VBF`. |
| `Signal.sh` | `RunSignalScripts.py`, `RunPackager.py`, `RunPlotter.py`. |
| `Background.sh` | Grouped `RunBackgroundScripts.py`, fTest, and `Plots/makeMultipdfPlot.py`. |
| `Datacard.sh` | Individual cards, group cards and the combined card in `Datacard/`. |
| `Combine.sh` | Stage the cards and shapes, run `RunText2Workspace.py` and expected significance. |
| `Combine/RunFits.py`, `CollectFits.py`, `Plots/` | Additional fits, collection and presentation using the appropriate input configs. |

`Background_toy.sh` is the standard-layout generator driver. It uses
the same output names as `Background.sh`. For a paired bias study use
`prepare_group_files.sh` to keep both backgrounds separate. The original
`Combine/models.py` defines Combine physics model options. The background
presets live in `Combine/Checks/Bias_nominal/background_models.py`.
`Combine/build.py` and `Combine/asimov.py` forward to the study directory for
compatibility. Module READMEs include historical Hgg examples. Use the
commands here for this H → μμ setup.

## Single-channel tests

After `bash run_fits.sh`, keep the same `ROOT_IO` and set `WORK` to a fresh
absolute directory outside the checkout on a shared filesystem.

```bash
bias=Combine/Checks/Bias_nominal
bash "$bias/run_all.sh" --prepare-only --n-toys 1 --split 1
(cd "$WORK/single" && condor_submit -dry-run jobs.dry condor/submit.sub)
# Optional local test of the first job in this smoke campaign
(cd "$WORK/single" && "$FINALFIT_ROOT/$bias/run_bias_condor.sh" 0)
```

This uses **one channel per fit**. Each of the 11 conventional nominal
workspaces is tested against four generating families. In contrast,
`run_all_group.sh --target cat2` retains all six ggH channels and changes
which signal is injected and measured. See the [batch instructions](Combine/Checks/Bias_nominal/README.md#independent-categories)
for a full campaign. Do not submit the smoke plan after running a worker locally.

## How the models are built

Use $110 \le m \le 150$, $x=(m-130)/20$, $z=(m-110)/40$,
$T_k(x)=\cos(k\arccos x)$ and $B_{j,n}(z)=\binom nj z^j(1-z)^{n-j}$.
All expressions below are proportional to PDFs normalized over the mass range.
The category index is $i$, the selected family is $s$ and the local order is $n_i$.
Each category has its own yield. One `pdfindex_ggH_13TeV` selects the same
branch across the six categories. Its integer meaning depends on the model.

### Data, signal and MC

* `Trees2WS/trees2ws_data.py` and `trees2ws.py` use `config_tutorial.py`.
  The data conversion accepts 100–180 GeV. Background fits use 160 bins of
  width 0.25 GeV. The sidebands are 110–120 and 130–150 GeV.
* `Signal/scripts/signalFit.py` fits a double-sided Crystal Ball plus a Gaussian
  at 125 GeV. The wrapper skips vertex splitting, beamspot reweighting and
  systematic variations. `packageSignal.py` packages each category separately.
* `Background/test/fitDYshapes.cpp` fits weighted MC independently in each
  category over the full 110–150 GeV window. The wrapper sets four attempts
  and disables plots. The CSVs in `$WORK/DYshapes` feed
  `DYCore/src/DYCoreParameters.cc`. Run from the work directory when calling
  the binaries directly. Avoid stray CSVs there because the reader checks
  the current directory before `DYshapes/`.

The four `fit_results_*.csv` files correspond to these shapes. Parameters
are category dependent. The first three provide the fixed B and E anchors.

| Suffix | MC shape |
|---|---|
| 2Exp | $f\exp(a_1x+b_1x^2+c_1x^3)+(1-f)\exp(a_2x)$ with $f=1/(1+\exp(-\theta))$ |
| 2PowerLaw | $f y^{-(a_1+b_1y+c_1y^2)}+(1-f)y^{-a_2}$ with $y=m/125$ |
| DYCoreMod | $D(m)[1+\sum_{k=1}^3 c_k T_k(x)]$ |
| DYSplineCoreMod | Same correction on the smeared FEWZ spline, for cross-checks |

$D(m)$ is the fixed sum of parton luminosities times electroweak cross
sections for u, d and s in `DYCore/src/RooDYCore.cc`. For the other
implementations see `RooDYTexpcore.cc`, `RooDYTPowcore.cc`,
`RooDYCoreMod.cc` and `RooDYSplineCoreMod.cc` in the same directory.
`check_mc.py` checks category coverage and prints fit statuses. Nonzero
statuses are allowed for debugging. Examine EDM, parameter errors, limits
and plots before accepting a fit. To try more starts without overwriting the
first set, run the following, compare the CSVs, and rerun cores and all
dependent builds if you replace the input CSVs.

```bash
(cd "$WORK" && "$FINALFIT_ROOT/Background/bin/fitDYshapes" \
  --cats ggHcat1,ggHcat2,ggHcat3,ggHcat4,ggHcat5,ggHcat6 \
  --tries 10 --outdir DYreview)
```

### Background fTest and A

`Background/test/fTest.cpp` coordinates the group fit, family selection and
RooMultiPdf output. `Background/src/PdfModelBuilder.cc` builds the component
PDFs. The wrapper uses the following modes.

* `--fitForToy` fixes the generating branches in order to `2exp_old3`,
  `mBW3`, `bwzexp1` and `dytFcheb1`. The last two use order 1. BWZ gamma
  is excluded. These four branches are kept across categories even at low
  local goodness of fit. Look at the actual workspace members for the
  fixed orders, since the preliminary F-test scan can prefer another order.
* `--perCatFamilies` keeps a common intermediate list of Pow, Exp and Mod
  with Chebyshev and Laurent corrections. `background_models.py` in Bias_nominal extracts the
  fixed cores from the Chebyshev members. The six intermediate members
  are never the final B or E envelope.
* `--transfer2OrderMap` sets the category orders for A. `--floatPublicCore`
  leaves the shared parameters free after the simultaneous prefit. A retains
  the local goodness-of-fit selection. If a branch is lost, inspect the
  fTest output and order choices before proceeding.

For A and the first three B branches define the local correction

$$
L_i(m)=1+\tfrac12\sum_{k=1}^{n_i} a_{ik} T_k(x).
$$

In A multiply $L_i$ by one of the following three shared shapes. Each has
three floating parameters common to the six categories. $I_1,I_2$ are the
integrals of the corresponding exponentials over the mass window.

1. $f e^{a_1(m-m_Z)}/I_1+(1-f)e^{a_2 m}/I_2$.
2. $D(m)[1+\sum_{j=1}^3 b_j B_{j,3}(z)]$. This shared factor is called transfer1.
3. $\exp[\alpha_2(m-125)+\alpha_3(m-125)^2]/[|m-m_Z|^{\alpha_1}+(\Gamma_Z/2)^{\alpha_1}]$.

### B21 and B334455

Let $C_{si}$ denote a fixed MC core. States 0, 1 and 2 are
$C_{si} L_i$ in Pow, Exp and Mod order. The fourth state uses the Pow core with

$$
C_{\mathrm{Pow},i}(m)\exp\left[\tfrac12\sum_{j=1}^{n_i}p_{ij}B_{j,n_i}(u)\right],
\qquad u=\frac{1/m-1/150}{1/110-1/150}.
$$

The local coefficients start at zero with bounds ±2 for both Pow branches
and ±1 for Exp and Mod. Check for invalid PDF evaluations when raising
orders since a linear correction can become negative.

### E24 and mixed orders

The family order is Exp, Pow, Mod. Define $w_i$ as the weighted MC yield
in $110\le m<150$ divided by the sum over categories. For each family use
normalized cores and $C_s=\sum_i w_i C_{si}$. The code interpolates
$(\log C_s+\log C_{si})/2$ on 801 points with a cubic spline. The target
form is

$$
P_{si}(m)\propto\sqrt{C_s(m)C_{si}(m)}
\exp\left[\tfrac12\sum_{k=1}^{n_i}(c_{sk}+\delta_{sik})T_k(x)\right].
$$

For each degree $k$, let $S_k=\{i:n_i\ge k\}$. Enforce
$\sum_{i\in S_k} w_i\delta_{sik}=0$ by solving for the offset of the
largest-weight active category. If just one category is active its offset
is zero. Free common coefficients and free offsets have bounds ±2. The
derived offset is determined by the constraint. For 3,3,4,4,5,5 the first
three degrees involve all categories, degree 4 involves cats 3–6 and degree
5 involves cats 5–6. Inactive categories have no corresponding term.
Each degree has one common parameter and $|S_k|-1$ independent offsets.
The relation defines a weighted mean and leaves $\sum_i n_i$ free shape
parameters per branch. It imposes no extra penalty on the offsets.

### Sidebands, cards and test statistic

`Combine/Checks/Bias_nominal/sidebands.py` fits each B or E branch jointly in the two sidebands
and retries with Minuit strategy 2 for poor status or covariance. The lowest
NLL branch initializes the index. Its sideband fraction extrapolates the
observed sideband count to a full-window starting rate. The final B and E
envelopes have zero discrete correction factor. Review `status`, `cov`,
`bounds` and `p` in `sidebands.csv`. The local diagnostic uses integrated bin
expectations, asymmetric Poisson errors and $120-n_i$ degrees of freedom.
A good local p-value alone cannot establish small signal bias.

`Combine/build.py` writes `card.txt`, `fit.root` and `per_cat.root` in each
model directory using `text2workspace.py`. The card has GG2H and background
with unit rate entries and workspace normalizations. The signal MCStat terms come
from `Datacard/build_ggH.py`, which invokes `generate_datacards.py`,
`RunYields.py` and `makeDatacard.py --groupBkgModel` in a temporary working
directory. Rerun `bash prepare.sh card` after changing signal inputs. The
bias builder replaces the shape paths in this template and preserves the
rates and nuisance lines. Cards contain absolute
paths. Rebuild after moving inputs.

`Combine/Checks/Bias_nominal/SingleCategorySignal.py` sets the signal yield scale to $r$ in the
selected channel and zero in the other five. All six backgrounds remain in
the simultaneous fit. The build checks every target against every channel.
It also prints the distinct floating shape counts per branch and tests
positive, finite starting densities on a 0.25 GeV grid.
`Combine/asimov.py` runs GenerateOnly with `-t -1`, $r=1$, fixed truth index,
fixed mass and zero fixed width shifts. It compares active and inactive
yields against the overall sample. MultiDimFit profiles the fit index and
uses `--algo singles --robustFit 1` with $-20\le r\le20$.

```bash
# Full paired scan, 7 targets times 4 truths per model
for model in A B21 B334455 E24; do
  python3 Combine/asimov.py fit --model "$model" --timeout 900
  cat "$WORK/fits/$model/all_all.csv"
done
```

The reported pull is $(\hat r-1)/[(r_{\rm hi}-r_{\rm lo})/2]$ from the
68% interval. Missing or boundary intervals trigger one retry after a
successful process exit. Use e.g. `--timeout 900` to limit each fit
attempt to 900 seconds. The default is unlimited. Timeouts (exit code 124)
and nonzero Combine exits are recorded in the CSV. The driver returns a
failure after processing the remaining requested cases. Read
`$WORK/fits/MODEL/TARGET/TRUTH/fit.log` and the optional `retry/` directory.
Inspect `fit_status` and `cov_qual` even when a pull exists. Report unresolved
cases separately. For a half-sigma screen count $|\mathrm{pull}|>0.5$ among
valid rows and separate the 24 category cases from the four overall cases.
This deterministic check does not measure the ensemble bias or coverage
of fluctuated pseudoexperiments.



## Provenance and limits

Derived from the [LPC-HH flashggFinalFit](https://github.com/LPC-HH/flashggFinalFit) working tree at base commit
`84943d761bc276e2d2b3db6820a714d44abcac9d` with local analysis changes.
The migration check used an existing CMSSW release and its DYCore build.
On the v3p0 input the four-attempt MC check returned nonzero statuses for
Exp in cats 1, 3, 4, 5 and Pow in cats 4, 6. A separate ten-attempt run
still had nonzero statuses for Exp in cats 1, 4 and Pow in cats 4, 6.
Both corrected DY fits returned zero statuses throughout. The ggH bias
wrapper retains the four-attempt configuration for comparison. Do not treat
convergence of the subsequent sideband fit as validation of these MC inputs.

A can be slow when profiling the shared core. In the migration check its
cat3 fit against bwzexp1 was stopped after more than six minutes in the
initial fit. Its cat2 check also reached a 180-second limit.
A timeout indicates an unresolved test. Inspect the case log
and rerun with a higher limit or no limit before interpreting the result.

### Integration checks for the restored workflow

* The isolated ggH run rebuilt data, all six packaged signal fits, the
  grouped card, MC shapes, cores, truth and E24 from split trees. The
  cat2 / bwzexp1 smoke test produced two usable intervals out of two.
* A, B21, B334455 and E24 passed workspace and channel checks. B21 and E24
  generated identical inputs in a two-toy paired check. Two B21 overall
  splits ran through the batch worker locally and merged successfully.
* A one-toy B334455 cat2 / bwzexp1 check still had no valid interval
  after recovery. The A overall / bwzexp1 one-toy check reached a
  360-second limit. Small smoke samples give no basis for a bias claim.
* HTCondor accepted a dry run for 1,120 jobs. No production campaign was
  submitted. The tests used an existing CMSSW environment and DYCore
  library. A clean installation in a new release remains untested.
* Standard production started with the v3p0 split trees. After correcting
  the group selection we reran the MC stage separately before fTest.
  All four MC tables had 11 distinct categories. With one attempt, Exp
  returned nonzero statuses in all 11 and Pow in six. Both corrected DY
  models had status zero in all categories. Do not use these numbers to
  qualify an MC model.
* All 14 expected significances matched a separate run reusing packaged
  signal workspaces at the precision printed by Combine. The group values
  were 2.37156 (ggH), 1.67860 (VBF) and 2.90567 (combined). ROOT reported
  duplicate state definitions during shared-index construction. All 14
  persisted workspaces passed `Combine/check_workspaces.py`.
* The single-channel plan passed a 440-job dry run. During truth preparation,
  some double-exponential starts reported singular weight-squared covariance
  corrections. The retained best starts had status zero in all 11 categories.
  Check numerical stability separately before interpreting pulls.
* The one-toy-per-case check with pre-existing conventional nominal cards
  merged all 44 rows with 42 valid pulls. The two missing intervals were
  ggHcat4 and ggHcat6 for 2exp_old3. A repeat with newly produced nominal
  cards reached the worker stage and showed missing intervals as well.
  The release does not require this second sample to finish. These checks
  establish workflow execution only.
