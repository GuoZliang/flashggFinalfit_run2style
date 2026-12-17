# Six-category ggH background and Asimov studies

Experimental extraction of the H → μμ workflow from flashggFinalFit. The scope is
the combined 13 TeV sample, ggHcat1 through ggHcat6, and a 125 GeV GG2H signal.
The historical `hgg` object names are part of the workspace interface.
Use this repository in a separate CMSSW area. No previous scan directory, card,
fit CSV, packaged signal or fitted background is required.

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

Use Bash on EL9 with CMS CVMFS. Start in an empty parent directory. Set
`FINALFIT_URL` to the URL of this repository or the path of a committed local
clone. The checkout name **flashggFinalFit** is required for SCRAM library names,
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
git clone "$FINALFIT_URL" flashggFinalFit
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

## First run

Stop at the first failed command. Inspect the MC status table before using
the cores for a physics result.

```bash
bash prepare.sh data
bash prepare.sh signal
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

The signal step may be skipped if `SIGNAL_DIR` points to an absolute directory
containing six compatible `CMS-HGG_sigfit_packaged_ggHcatN.root` files.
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

A needs data and signal only for building the fit workspace. B and E reuse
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
  with Chebyshev and Laurent corrections. `Combine/models.py` extracts the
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

`Combine/sidebands.py` fits each B or E branch jointly in the two sidebands
and retries with Minuit strategy 2 for poor status or covariance. The lowest
NLL branch initializes the index. Its sideband fraction extrapolates the
observed sideband count to a full-window starting rate. The final B and E
envelopes have zero discrete correction factor. Review `status`, `cov`,
`bounds` and `p` in `sidebands.csv`. The local diagnostic uses integrated bin
expectations, asymmetric Poisson errors and $120-n_i$ degrees of freedom.
A good local p-value alone cannot establish small signal bias.

`Combine/build.py` writes `card.txt`, `fit.root` and `per_cat.root` in each
model directory using `text2workspace.py`. The card has GG2H and background
with unit rate entries and workspace normalizations. The six signal MCStat
lnN factors are 1.008, 1.004, 1.003, 1.002, 1.001 and 1.001 for this sample.
Update them in `card_text` for a different sample. Cards contain absolute
paths. Rebuild after moving inputs.

`Combine/SingleCategorySignal.py` sets the signal yield scale to $r$ in the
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

Derived from the flashggFinalFit working tree at base commit
`84943d761bc276e2d2b3db6820a714d44abcac9d` with local analysis changes.
The migration check used an existing CMSSW release and its DYCore build.
On the v3p0 input the four-attempt MC check returned nonzero statuses for
Exp in cats 1, 3, 4, 5 and Pow in cats 4, 6. A separate ten-attempt run
still had nonzero statuses for Exp in cats 1, 4 and Pow in cats 4, 6.
Both corrected DY fits returned zero statuses throughout. The nominal
wrapper retains the four-attempt configuration for comparison. Do not treat
convergence of the subsequent sideband fit as validation of these MC inputs.

A can be slow when profiling the shared core. In the migration check its
cat3 fit against bwzexp1 was stopped after more than six minutes in the
initial fit. Its cat2 check also reached a 180-second limit.
A timeout indicates an unresolved test. Inspect the case log
and rerun with a higher limit or no limit before interpreting the result.
