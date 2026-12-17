#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <set>
#include <algorithm>
#include <cctype>

#include "boost/program_options.hpp"
#include "boost/lexical_cast.hpp"

#include "TFile.h"
#include "TMath.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "RooPlot.h"
#include "RooWorkspace.h"
#include "RooDataSet.h"
#include "RooHist.h"
#include "RooAbsData.h"
#include "RooAbsPdf.h"
#include "RooArgSet.h"
#include "RooFitResult.h"
#include "RooMinimizer.h"
#include "RooRandom.h"
#include "RooMsgService.h"
#include "RooDataHist.h"
#include "RooExtendPdf.h"
#include "RooAddition.h"
#include "RooGenericPdf.h"
#include "RooArgList.h"
#include "TSystem.h"
#include "TRandom3.h"
#include "TLatex.h"
#include "TMacro.h"
#include "TH1F.h"
#include "TH1I.h"
#include "TArrow.h"
#include "TKey.h"

#include "RooCategory.h"
#include "HiggsAnalysis/CombinedLimit/interface/RooMultiPdf.h"

#include "../interface/PdfModelBuilder.h"
#include <Math/PdfFuncMathCore.h>
#include <Math/ProbFunc.h>
#include <Math/QuantFuncMathCore.h>
#include <iomanip>
#include "boost/program_options.hpp"
#include "boost/algorithm/string/split.hpp"
#include "boost/algorithm/string/classification.hpp"
#include "boost/algorithm/string/predicate.hpp"

#include "../../tdrStyle/tdrstyle.C"
#include "../../tdrStyle/CMS_lumi.C"

using namespace std;
using namespace RooFit;
using namespace boost;

namespace po = program_options;

bool BLIND = true;
bool runFtestCheckWithToys=false;
int mgg_low =110; 
int mgg_high =150;
int nBinsForMass;
int nBinsPerGeV;
double SB1_low = 110;
double SB1_high = 120;
double SB2_low = 130;
double SB2_high = 150;

double TEST1_low = 118;
double TEST1_high = 120;
double TEST2_low = 130;
double TEST2_high = 133;

// ---------------------------------------------------------------------------
// Per-category lower bound on the order of the background function finally
// selected by the F-test.  The F-test stops at the first order whose
// improvement over the previous one is not significant, which can leave the
// model at a very low (and very rigid) order that often fails the bias test.
// The number below is the minimum order enforced for that category.
//
//   value >= 2   -> the final order is raised to at least this value
//   value 0 or 1 -> no lower bound (exactly the behaviour without this feature)
//
// A category that is not listed here (e.g. VBFcat*, or cat0/cat1/... when
// running without flashgg categories) falls back to minOrderDefault.
// The command line option --minOrder <n> only changes that fallback, so
// categories listed below keep their dedicated value.
// ---------------------------------------------------------------------------
std::map<std::string,int> minOrderByCat = {
  {"ggHcat1", 3},
  {"ggHcat2", 3},
  {"ggHcat3", 3},
  {"ggHcat4", 4},
  {"ggHcat5", 4},
  {"ggHcat6", 4},
  {"VBFcat1", 3},
  {"VBFcat2", 2},
  {"VBFcat3", 2},
  {"VBFcat4", 2},
  {"VBFcat5", 3},
  {"VBFcat6", 3},
};

// Fallback used when the category name is not listed in minOrderByCat.
// 0 (or 1) means "no lower bound".
int minOrderDefault = 0;

// ---------------------------------------------------------------------------
// Number of starting points used for the sum-of-exponentials (2Exp) fit.
// The 2Exp likelihood has many local minima and the result depends strongly
// on the starting values, so the fit is repeated from this many different
// configurations and the best result (lowest NLL) is kept.  Every starting
// configuration is guaranteed to give a monotonically falling pdf
// (see PdfModelBuilder::set2ExpMonotonicInitValues).
// Can be changed with --n2ExpStarts.
// ---------------------------------------------------------------------------
int n2ExpStartPoints = 100;

// ---------------------------------------------------------------------------
// Categories for which the six-parameter 2Exp model is replaced by the plain
// exponential when generating toys (--fitForToy): they do not have enough
// events to constrain the 2Exp shape, so the fit tends to produce pathological
// curves.  Add a category name here to switch it as well.
// Only used in the --fitForToy list; the nominal background families for the
// final fit are not affected.
// ---------------------------------------------------------------------------
const std::set<std::string> catsUsingExponentialInsteadOf2Exp = {
  "VBFcat1",
  "VBFcat2",
};

bool usesExponentialInsteadOf2Exp(const std::string& catname){
  return catsUsingExponentialInsteadOf2Exp.count(catname) > 0;
}

// Returns the minimum order requested for a category, or minOrderDefault when
// the category is not listed.
int getMinOrderForCategory(const std::string& catname){
  std::map<std::string,int>::const_iterator it = minOrderByCat.find(catname);
  if (it != minOrderByCat.end()){
    std::cout << "[INFO] Requested minimum order for category " << catname
              << " = " << it->second << std::endl;
    return it->second;
  }
  std::cout << "[INFO] Category " << catname
            << " is not listed in minOrderByCat, falling back to minimum order "
            << minOrderDefault << std::endl;
  return minOrderDefault;
}

RooRealVar *intLumi_ = new RooRealVar("IntLumi","hacked int lumi", 1000.);

TRandom3 *RandomGen = new TRandom3();

unsigned int getFitRetrySeed(const char *pdfName, int retry)
{
  unsigned int seed = 24681357u;
  for (const char *character = pdfName; *character != '\0'; ++character) {
    seed = seed * 33u + static_cast<unsigned int>(*character);
  }
  return seed + 1009u * static_cast<unsigned int>(retry);
}

// ===========================================================================
// Shared transfer1 correction for the DYTheory ("core * transfer") families
// ===========================================================================
// Every DYTheory family is built by PdfModelBuilder as
//
//     core_cat(m) * transfer2_cat(m)
//
// where core_cat is the fixed MC shape and transfer2_cat is the empirical
// correction (Chebyshev / power law / Laurent).  In the new scheme a further
// correction is applied on top of it:
//
//     core_cat(m) * transfer2_cat(m) * transfer1_group_family(m)
//
// with a third order Bernstein transfer1 (3 parameters)
//
//     transfer1(x) = 1 + b1*B1(x) + b2*B2(x) + b3*B3(x)
//
// x = (m-mgg_low)/(mgg_high-mgg_low) in [0,1],
// B1 = 3 x (1-x)^2,  B2 = 3 x^2 (1-x),  B3 = x^3.
//
// The three parameters b1,b2,b3 are the SAME for every category of a group
// (all ggH categories together, all VBF categories together) for a given
// family.  They are therefore determined by a simultaneous fit to all
// categories of the group (see runGlobalFit below), not by independent
// per-category fits.  The non-DYTheory families are completely untouched.
// ---------------------------------------------------------------------------

// Per-category transfer2 order used for the DYTheory families.  Empty by
// default -> every category falls back to transfer2OrderDefault (2).
// Add entries exactly like in minOrderByCat to force a different order for a
// specific category, or use --transfer2OrderMap on the command line.
std::map<std::string,int> transfer2OrderByCat = {
  // {"ggHcat1", 3},
  // {"ggHcat2", 4},
  // ...
};

// Fallback transfer2 order for categories not listed in transfer2OrderByCat.
int transfer2OrderDefault = 2;

int getTransfer2OrderForCategory(const std::string& catname){
  std::map<std::string,int>::const_iterator it = transfer2OrderByCat.find(catname);
  if (it != transfer2OrderByCat.end()){
    std::cout << "[INFO] transfer2 order for category " << catname
              << " = " << it->second << " (per-category setting)" << std::endl;
    return it->second;
  }
  return transfer2OrderDefault;
}

// true for every family built as core*transfer2, i.e. every DYTheory* entry
// of getPdf(); the other families are left untouched.
bool isDYTheoryFamily(const std::string& type){
  return type.compare(0, 8, "DYTheory") == 0;
}

// ---------------------------------------------------------------------------
// transfer2 sum rule
// ---------------------------------------------------------------------------
// The model of a category is
//
//     f_c(m) = core_c(m) * t2_c(m) * t1(m),
//     t2_c(m) = 1 + 0.5 * sum_i a_i^c f_i(m).
//
// A common shift a_i^c -> a_i^c + delta_i in *every* category of a group can be
// absorbed by the shared transfer1 parameters b_i: the two corrections are
// nearly degenerate (the eigen-analysis of the global-fit covariance shows
// correlations up to 0.99 between b_i and the leading a_i of the
// highest-yield category, with 5-6 of the 15 shape directions flat).
//
// Only the *relative* t2 corrections between categories are physical, so the
// degeneracy is a pure gauge freedom.  We fix the gauge with
//
//     sum_c w_c a_i^c = 0        for every order i,
//
// and impose it *inside the model* by solving for one reference category
// (PdfModelBuilder::setExternalCorrectionCoefficients):
//
//     a_i^c        = atil_i^c                              (c != ref)
//     a_i^{ref}    = -(1/w_ref) sum_{c != ref} w_c atil_i^c
//
// so the constraint holds in every fit that uses the workspace (nominal
// F-test, envelope bias fits and toy fits alike).
//
// NB: the more obvious symmetric form
//
//     a_i^c = atil_i^c - sum_c' w_c' atil_i^c'
//
// is algebraically equivalent and satisfies the same constraint, but it leaves
// an EXACT null direction in parameter space (adding the same constant to all
// atil_i^c changes nothing).  The Hessian then becomes exactly singular,
// Minuit reports a non-positive-definite covariance and combine's
// --robustFit / --cminFallbackAlgo machinery keeps re-minimising: a single toy
// fit went from ~2 min to tens of minutes.  Solving for one category has
// exactly N-1 free parameters per order and no redundancy.
// The reference category is the one with the largest weight, so its solved
// coefficient is a weighted average of the others and stays numerically small.
//
// STATUS: disabled by default.  The solve-for-reference form removes the null
// direction of the simultaneous fit, but the reference category's pdf then
// depends on the other categories' coefficients *through their sum only*, so
// its single-category goodness-of-fit is evaluated with a frozen (constant)
// coefficient and degrades badly (ggHcat6 chi2/ndof 0.93 -> 1.93 for
// DYTheoryExp_lau, family rejected -> the shared pdf index becomes invalid).
// It also forbids the coherent shape correction a_c = A that a theory
// mismodelling would naturally produce.  Kept here, switched off.

bool useSumRule = false;
std::string sumRuleGroups = "ggH";        // comma separated, or "all"
// "equal" (default) or "yield".  With yield weights the two high-statistics
// categories carry 92% of the weight, so the low-statistics ones have to
// over-compensate (|a| ~ 2) in order to keep the weighted mean at zero, which
// drives the linear t2 factor negative.  Equal weights keep the centred
// coefficients small and remove the flat direction just as well.
std::string sumRuleWeightMode = "equal";

// filled in main() once the categories and their data are known
std::map<std::string,std::vector<std::string> > sumRuleCats;          // group -> cat names
std::map<std::string,std::map<std::string,double> > sumRuleWeights;   // group -> cat -> weight

// "group|family|order" -> cat -> { a_0, a_1, ... }
std::map<std::string,std::map<std::string,std::vector<RooAbsReal*> > >
    sumRuleCoefCache;

// every free ("raw") coefficient created by sumRuleCoefficients, with the
// category it belongs to -- needed to hold the other categories fixed during
// the per-category model-selection fits (see holdOtherCategoriesTransfer2).
std::vector<RooRealVar*> allTransfer2Raws;
std::map<RooRealVar*,std::string> transfer2RawCat;

// During a per-category model-selection fit only the coefficients of the
// category being fitted may float.  The coefficients of the other categories
// enter through the sum rule but are completely unconstrained by a single
// category's sidebands; letting them float turns the fit into a random walk
// (chi2/ndof of hundreds for some families).  Holding them at the values found
// by the simultaneous fit is the exact analogue of the pre-sum-rule
// behaviour, where a per-category fit only floated that category's own
// coefficients.
void holdOtherCategoriesTransfer2(const std::string& keepCat, bool freeze){
  if (!useSumRule) return;
  for (std::size_t i = 0; i < allTransfer2Raws.size(); ++i){
    std::map<RooRealVar*,std::string>::const_iterator it =
        transfer2RawCat.find(allTransfer2Raws[i]);
    if (it == transfer2RawCat.end()) continue;
    if (it->second == keepCat) continue;
    allTransfer2Raws[i]->setConstant(freeze);
  }
}

// ---------------------------------------------------------------------------
// Shared pdf index per group
// ---------------------------------------------------------------------------
// Every category of a group uses the SAME RooCategory as the discrete index of
// its RooMultiPdf.  RooMultiPdf names the states _pdf0, _pdf1, ... so the same
// index object works for all of them provided the envelope members are in the
// same order (they are: every category is filled from the same family list).
//
// The profiler then has to explore n_families hypotheses per point of the
// scan instead of n_families^(n_categories): for ggH that is 6 instead of
// 6^6 = 46656, which is what made the envelope bias fits take tens of hours.
// The physics assumption is that all categories prefer the same core-function
// family, which is what AN2019_124 assumes anyway (one truth family fits all
// categories).
std::map<std::string,RooCategory*> sharedPdfIndexMap;
std::map<std::string,std::vector<std::string> > envelopeMembersByGroup;

// Scheme for the pdf index of the envelope multipdfs:
//   true  -> ONE index for the whole group (pdfindex_<group>_<ext>):
//            the discrete profiling scans n_families hypotheses instead of
//            n_families^(n_categories), but then every channel of the group
//            depends on the same category and combine's channel masking
//            (MINIMIZER_multiMin_maskChannels) cannot mask anything, so every
//            change of the discrete state re-evaluates all channels.
//   false -> one index per category (pdfindex_<cat>_<ext>): combine can mask
//            all channels except the one whose index moved.
bool useSharedPdfIndex = true;

RooCategory* getPerCategoryPdfIndex(const std::string& catname, const char* ext){
  const std::string nm = Form("pdfindex_%s_%s", catname.c_str(), ext);
  return new RooCategory(nm.c_str(), "c");
}

RooCategory* getSharedPdfIndex(const std::string& group, const char* ext){
  const std::string key = group + "::" + std::string(ext);
  std::map<std::string,RooCategory*>::iterator it = sharedPdfIndexMap.find(key);
  if (it != sharedPdfIndexMap.end()) return it->second;
  RooCategory* idx =
      new RooCategory(Form("pdfindex_%s_%s", group.c_str(), ext), "c");
  sharedPdfIndexMap[key] = idx;
  return idx;
}

bool sumRuleEnabledForGroup(const std::string& group){
  if (!useSumRule) return false;
  if (sumRuleGroups == "all") return true;
  std::vector<std::string> items;
  split(items, sumRuleGroups, boost::is_any_of(","));
  for (std::size_t i = 0; i < items.size(); ++i)
    if (items[i] == group) return true;
  return false;
}

// the builders that support setExternalCorrectionCoefficients()
bool sumRuleSupportedFamily(const std::string& family){
  return family == "DYTheoryPow_cheb" || family == "DYTheoryPow_lau" ||
         family == "DYTheoryExp_cheb" || family == "DYTheoryExp_lau" ||
         family == "DYTheoryMod_cheb" || family == "DYTheoryMod_lau";
}

// must reproduce the range used by the corresponding PdfModelBuilder builder
void transfer2CoefRange(const std::string& family, double& lo, double& hi){
  lo = -1.0; hi = 1.0;                       // *_cheb, except Pow
  if (family == "DYTheoryPow_cheb") { lo = -2.0; hi = 2.0; }
  if (family == "DYTheoryExp_lau" || family == "DYTheoryMod_lau"){
    lo = -0.70; hi = 0.70;
  }
}

std::vector<RooAbsReal*> sumRuleCoefficients(const std::string& group,
                                             const std::string& family,
                                             int order,
                                             const std::string& catname){
  std::vector<RooAbsReal*> empty;
  if (order <= 0) return empty;
  if (!sumRuleEnabledForGroup(group)) return empty;
  if (!sumRuleSupportedFamily(family)) return empty;

  std::map<std::string,std::vector<std::string> >::const_iterator icats =
      sumRuleCats.find(group);
  if (icats == sumRuleCats.end() || icats->second.size() < 2) return empty;
  const std::vector<std::string>& cats = icats->second;

  const std::string key = group + "|" + family + "|" + Form("%d", order);
  std::map<std::string,std::map<std::string,std::vector<RooAbsReal*> > >::iterator
      icache = sumRuleCoefCache.find(key);

  if (icache == sumRuleCoefCache.end()){
    double lo = -1.0, hi = 1.0;
    transfer2CoefRange(family, lo, hi);

    // weights, renormalised to sum to one
    std::vector<double> w(cats.size(), 1.0 / cats.size());
    std::map<std::string,std::map<std::string,double> >::const_iterator iw =
        sumRuleWeights.find(group);
    if (sumRuleWeightMode == "yield" && iw != sumRuleWeights.end()){
      double tot = 0.;
      for (std::size_t i = 0; i < cats.size(); ++i){
        std::map<std::string,double>::const_iterator iwc = iw->second.find(cats[i]);
        if (iwc != iw->second.end()) tot += iwc->second;
      }
      if (tot > 0.){
        for (std::size_t i = 0; i < cats.size(); ++i){
          std::map<std::string,double>::const_iterator iwc = iw->second.find(cats[i]);
          w[i] = (iwc != iw->second.end()) ? iwc->second / tot : 0.;
        }
      }
    }

    // Reference category: the constraint is used to *solve for* this one
    // instead of symmetrically subtracting the weighted mean from all of them
    // (see the comment block at the top: the symmetric form has an exact null
    // direction and makes the Hessian singular).  The solved coefficient is
    //   a_ref = -(1/w_ref) sum_{c!=ref} w_c a_c ,
    // so its magnitude is bounded by (1-w_ref)/w_ref * range.  We therefore
    // pick the category with the LARGEST sideband yield: then the derived
    // coefficient stays of the same order as the free ones.  Picking a
    // low-yield category instead would leave the derived coefficient
    // essentially unbounded and would let that category take a huge shape
    // correction (exactly the failure mode seen with the symmetric form).
    // The selection uses the sideband yields, independent of the weight mode.
    const std::map<std::string,double>& yld = iw != sumRuleWeights.end()
        ? iw->second : std::map<std::string,double>();
    std::size_t iref = 0;
    for (std::size_t i = 1; i < cats.size(); ++i){
      std::map<std::string,double>::const_iterator
          ia = yld.find(cats[i]), ib = yld.find(cats[iref]);
      const double ya = (ia != yld.end()) ? ia->second : 0.;
      const double yb = (ib != yld.end()) ? ib->second : 0.;
      if (ya > yb) iref = i;
    }

    std::map<std::string,std::vector<RooAbsReal*> > perCat;

    for (int j = 0; j < order; ++j){
      // free "raw" coefficient for every category except the reference one
      std::vector<RooRealVar*> raw(cats.size(), (RooRealVar*)0);
      for (std::size_t i = 0; i < cats.size(); ++i){
        if (i == iref) continue;
        const std::string nm = Form("at2_%s_%s_o%d_%s_%d", group.c_str(),
                                    family.c_str(), order, cats[i].c_str(), j);
        raw[i] = new RooRealVar(nm.c_str(), nm.c_str(), 0.0, lo, hi);
        allTransfer2Raws.push_back(raw[i]);
        transfer2RawCat[raw[i]] = cats[i];
        perCat[cats[i]].push_back(raw[i]);          // used as it is
      }

      // the reference category is solved for: a_ref = -(1/w_ref) sum w_c atil_c
      RooArgList args;
      std::string formula;
      int nargs = 0;
      for (std::size_t i = 0; i < cats.size(); ++i){
        if (i == iref) continue;
        args.add(*raw[i]);
        if (!formula.empty()) formula += " + ";
        formula += Form("%g*@%d", w[i] / w[iref], nargs);
        ++nargs;
      }
      formula = "-(" + formula + ")";
      const std::string acName =
          Form("ac2_%s_%s_o%d_%s_%d", group.c_str(), family.c_str(), order,
               cats[iref].c_str(), j);
      perCat[cats[iref]].push_back(new RooFormulaVar(
          acName.c_str(),
          "sum-rule constrained transfer2 coefficient (solved)",
          formula.c_str(), args));
    }

    icache = sumRuleCoefCache.insert(std::make_pair(key, perCat)).first;

    std::cout << "[INFO][SUMRULE] " << group << " " << family << " order "
              << order << " : sum_c w_c a_i^c = 0 over " << cats.size()
              << " categories, solved for " << cats[iref] << " (yield "
              << Form("%g", yld.find(cats[iref]) != yld.end()
                             ? yld.find(cats[iref])->second : 0.)
              << "), weights";
    for (std::size_t i = 0; i < cats.size(); ++i)
      std::cout << " " << cats[i] << "=" << Form("%.3f", w[i]);
    std::cout << std::endl;
  }

  std::map<std::string,std::vector<RooAbsReal*> >::const_iterator ic =
      icache->second.find(catname);
  if (ic == icache->second.end()) return empty;
  return ic->second;
}

std::string groupOfCategory(const std::string& catname){
  std::string lower;
  lower.reserve(catname.size());
  for (std::size_t i = 0; i < catname.size(); ++i)
    lower.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(catname[i]))));
  return (lower.find("vbf") != std::string::npos) ? "VBF" : "ggH";
}

// One set of three transfer1 parameters per (group, family).  The very same
// RooRealVar objects are re-used by every category of the group so that the
// simultaneous fit really shares them.
std::map<std::string,std::vector<RooRealVar*> > transfer1ParamsMap;

std::vector<RooRealVar*> getTransfer1Params(const std::string& group,
                                            const std::string& family){
  const std::string key = group + "::" + family;
  std::map<std::string,std::vector<RooRealVar*> >::iterator it =
      transfer1ParamsMap.find(key);
  if (it != transfer1ParamsMap.end()) return it->second;

  std::vector<RooRealVar*> pars;
  for (int i = 1; i <= 3; ++i){
    const std::string name =
        Form("transfer1_%s_%s_b%d", group.c_str(), family.c_str(), i);
    RooRealVar* b = new RooRealVar(name.c_str(), name.c_str(), 0.0, -2.0, 2.0);
    pars.push_back(b);
  }
  transfer1ParamsMap[key] = pars;
  return pars;
}

// Multiply 'base' (= core*transfer2) by the shared transfer1 factor.
//
// transfer1 is an order-3 Bernstein basis in x = (m-mgg_low)/(mgg_high-mgg_low):
//
//   B1 = 3 x (1-x)^2,  B2 = 3 x^2 (1-x),  B3 = x^3
//
// and by default it enters *linearly*:
//
//   transfer1 = 1 + b1*B1 + b2*B2 + b3*B3            (useExpTransfer1 = false)
//
// The alternative form is the exponentiated one, which is positive by
// construction but no longer linear in the parameters:
//
//   transfer1 = exp(b1*B1 + b2*B2 + b3*B3)           (useExpTransfer1 = true)
//
// Both use the same three shared parameters b1,b2,b3.
bool useExpTransfer1 = false;

// Leave the public (group-shared) parameters floating in the workspace.
//
// The core-PDF method of AN2019_124 lets the common core-function parameters
// float in every fit, constrained by all categories together.  Here they are
// determined once by the all-category pre-fit and then, by default, frozen so
// that the per-category model-selection fits cannot move them.  With
// --floatPublicCore the frozen values are released again right before the
// model is written into the workspace, i.e. the bias fits can re-adjust the
// common shape (closer to the AN behaviour, at the price of a strong
// transfer1 <-> per-category transfer2 correlation).
bool freezePublicCoreParams = true;

// every public parameter (transfer1 b_i and the core's own parameters such as
// 2Exp_pub's f,a1,a2) -- filled by the all-category pre-fit
std::vector<RooRealVar*> publicCoreParams;

// freeze / release them all
void setPublicCoreParamsConstant(bool constant){
  for (std::size_t i = 0; i < publicCoreParams.size(); ++i)
    publicCoreParams[i]->setConstant(constant);
}

RooAbsPdf* addTransfer1Factor(RooAbsPdf* base, const std::string& name,
                              RooRealVar* mass,
                              const std::vector<RooRealVar*>& b){
  RooArgList args;
  args.add(*base);   // @0
  args.add(*mass);   // @1
  args.add(*b[0]);   // @2
  args.add(*b[1]);   // @3
  args.add(*b[2]);   // @4

  const std::string x = Form("((@1-%g)/%g)", (double)mgg_low,
                             (double)(mgg_high-mgg_low));
  const std::string B1 = Form("(3*(%s)*(1-(%s))*(1-(%s)))",
                              x.c_str(), x.c_str(), x.c_str());
  const std::string B2 = Form("(3*(%s)*(%s)*(1-(%s)))",
                              x.c_str(), x.c_str(), x.c_str());
  const std::string B3 = Form("((%s)*(%s)*(%s))",
                              x.c_str(), x.c_str(), x.c_str());

  // Linear form: NOT positive by construction, a large |b| can drive the pdf
  // negative (RooFit warns and the fit may wander).
  // Exponential form: positive by construction.
  std::string formula;
  if (useExpTransfer1)
    formula = Form("@0*exp(@2*%s + @3*%s + @4*%s)",
                   B1.c_str(), B2.c_str(), B3.c_str());
  else
    formula = Form("@0*(1 + @2*%s + @3*%s + @4*%s)",
                   B1.c_str(), B2.c_str(), B3.c_str());

  return new RooGenericPdf(name.c_str(), "core*transfer1*transfer2",
                           formula.c_str(), args);
}

// Simultaneous (all-category) fit of several pdfs, each to its own data set,
// sharing whatever RooRealVar objects the pdfs have in common.  Returns the
// minimiser status (0 = converged).
int runGlobalFit(const std::vector<RooAbsPdf*>& pdfs,
                 const std::vector<RooAbsData*>& datas,
                 double* nllOut, int maxTries){
  std::vector<RooAbsReal*> nlls;
  double nllValue = 0.;
  int status = 1;

  {
    RooArgList nllList;
    for (std::size_t i = 0; i < pdfs.size(); ++i){
      RooAbsReal* nll = pdfs[i]->createNLL(*datas[i],
                                           RooFit::Range("SB1,SB2"));
      nlls.push_back(nll);
      nllList.add(*nll);
    }

    RooAddition nllSum("globalTransfer1NLL", "global transfer1 NLL", nllList);

    RooMinimizer minim(nllSum);
    minim.setMinimizerType("Minuit2");
    minim.setPrintLevel(-1);
    minim.setStrategy(2);

    // Status 0 and 1 are both usable minima (status 1 only means the
    // covariance matrix is not positive definite).  Anything worse triggers a
    // single, more robust simplex+migrad sequence.
    status = minim.minimize("Minuit2", "migrad");
    if (status != 0 && status != 1){
      std::cout << "[WARNING] global transfer1 fit returned status " << status
                << " (retrying once with simplex+migrad)" << std::endl;
      status = minim.minimize("Minuit2", "minimize");
    }
    (void)maxTries;
    nllValue = nllSum.getVal();
  }

  for (std::size_t i = 0; i < nlls.size(); ++i) delete nlls[i];
  if (nllOut) *nllOut = nllValue;
  return status;
}


// Scheme C: leading transfer2 coefficients shared by all categories of a group
// (defined after the per-category family lists, used by getPdf below).
std::vector<RooAbsReal*> publicT2Coefficients(const std::string& grp,
                                              const std::string& fam,
                                              int order,
                                              const std::string& cat);

RooAbsPdf* getPdfImpl(PdfModelBuilder &pdfsModel, string type, int order, const char* ext="", const string& cat=""){
  
  if (type=="Bernstein") return pdfsModel.getBernstein(Form("%s_bern%d",ext,order),order); 
  else if (type=="Chebychev") return pdfsModel.getChebychev(Form("%s_cheb%d",ext,order),order); 
  else if (type=="Exponential") return pdfsModel.getExponentialSingle(Form("%s_exp%d",ext,order),order); 
  else if (type=="PowerLaw") return pdfsModel.getPowerLawSingle(Form("%s_pow%d",ext,order),order); 
  else if (type=="Laurent") return pdfsModel.getLaurentSeries(Form("%s_lau%d",ext,order),order); 
  else if (type=="ModBreitWigner") {
    return pdfsModel.getModBreitWigner(Form("%s_mBW3", ext));
  }
  else if (type=="DYTheory") return pdfsModel.getDYTheory(Form("%s_dyt%d",ext,order),order); 
  else if (type=="DYTheory_cheb") return pdfsModel.getDYTheory(Form("%s_dytcheb%d",ext,order),order); 
  else if (type=="DYTheory_pow") return pdfsModel.getDYPowerLaw(Form("%s_dytpow%d",ext,order),order); 
  else if (type=="DYTheory_lau") return pdfsModel.getDYLaurent(Form("%s_dytlau%d",ext,order),order); 
  else if (type=="DYTheory_bern") return pdfsModel.getDYBernstein(Form("%s_dytbern%d",ext,order),order); 
  else if (type=="DYTheoryBern_cheb") return pdfsModel.getDYBernChebychev(Form("%s_dytBcheb%d",ext,order),order); 
  else if (type=="DYTheoryBern_pow") return pdfsModel.getDYBernPowerLaw(Form("%s_dytBpow%d",ext,order),order); 
  else if (type=="DYTheoryBern_lau") return pdfsModel.getDYBernLaurent(Form("%s_dytBlau%d",ext,order),order); 
  else if (type=="DYTheoryBern_bern") return pdfsModel.getDYBernBernstein(Form("%s_dytBbern%d",ext,order),order); 
  else if (type=="DYTheoryExp_cheb") return pdfsModel.getDYExpChebychev(Form("%s_dytEcheb%d",ext,order),order,cat); 
  else if (type=="DYTheoryExp_pow") return pdfsModel.getDYExpPowerLaw(Form("%s_dytEpow%d",ext,order),order,cat); 
  else if (type=="DYTheoryExp_lau") return pdfsModel.getDYExpLaurent(Form("%s_dytElau%d",ext,order),order,cat); 
  else if (type=="DYTheoryPow_cheb") return pdfsModel.getDYPowChebychev(Form("%s_dytPcheb%d",ext,order),order,cat); 
  else if (type=="DYTheoryPow_pow") return pdfsModel.getDYPowPowerLaw(Form("%s_dytPpow%d",ext,order),order,cat); 
  else if (type=="DYTheoryPow_lau") return pdfsModel.getDYPowLaurent(Form("%s_dytPlau%d",ext,order),order,cat); 
  else if (type=="DYTheoryFewz_cheb") return pdfsModel.getDYFewzChebychev(Form("%s_dytFcheb%d",ext,order),order); 
  else if (type=="DYTheoryFewz_pow") return pdfsModel.getDYFewzPowerLaw(Form("%s_dytFpow%d",ext,order),order); 
  else if (type=="DYTheoryFewz_lau") return pdfsModel.getDYFewzLaurent(Form("%s_dytFlau%d",ext,order),order); 
  else if (type=="DYTheoryMod_cheb") return pdfsModel.getDYModChebychev(Form("%s_dytMcheb%d",ext,order),order,cat); 
  else if (type=="DYTheoryMod_pow") return pdfsModel.getDYModPowerLaw(Form("%s_dytMpow%d",ext,order),order,cat); 
  else if (type=="DYTheoryMod_lau") return pdfsModel.getDYModLaurent(Form("%s_dytMlau%d",ext,order),order,cat); 
  else if (type=="DYTheoryFewzMod_cheb") return pdfsModel.getDYFewzModChebychev(Form("%s_dytFMcheb%d",ext,order),order,cat); 
  else if (type=="DYTheoryFewzMod_pow") return pdfsModel.getDYFewzModPowerLaw(Form("%s_dytFMpow%d",ext,order),order,cat); 
  else if (type=="DYTheoryFewzMod_lau") return pdfsModel.getDYFewzModLaurent(Form("%s_dytFMlau%d",ext,order),order,cat); 
  else if (type=="BWZ_exp") return pdfsModel.getBWZExpPoly(Form("%s_bwzexp%d",ext,order),order);
  else if (type=="BWZ_gamma") {
    return pdfsModel.getBWZGamma(Form("%s_bwzgam2", ext));
  }
  else if (type=="2Exp") {
    return pdfsModel.get2Exp(Form("%s_2exp6", ext));
  }
  else if (type=="2Exp_old") {
    // pdf name: <prefix>_2exp_old3 (three parameters: f, a1, a2)
    return pdfsModel.get2ExpOld3(Form("%s_2exp_old3", ext));
  }
  else if (type=="2Exp_new") {
    // pdf name: <prefix>_2exp_new<order>, order = 3,4,5 (number of parameters)
    return pdfsModel.get2ExpNew(Form("%s_2exp_new%d", ext, order), order);
  }
  else if (type=="2PowerLaw") {
    return pdfsModel.get2PowerLaw(Form("%s_2pow6", ext));
  }
  else {
    cerr << "[ERROR] -- getPdf() -- type " << type << " not recognised." << endl;
    return NULL;
  }
}

// Build a background pdf for 'cat'.  For the DYTheory families of a group with
// the sum rule switched on, the per-category transfer2 coefficients are
// replaced by the sum-rule constrained expressions (see sumRuleCoefficients),
// so the constraint is part of the model and survives into the workspace.
RooAbsPdf* getPdf(PdfModelBuilder &pdfsModel, string type, int order, const char* ext="", const string& cat=""){

  std::vector<RooAbsReal*> coefs;
  bool fromSumRule = false;
  if (isDYTheoryFamily(type) && !cat.empty()){
    coefs = sumRuleCoefficients(groupOfCategory(cat), type, order, cat);
    fromSumRule = !coefs.empty();
    // Scheme C: leading transfer2 coefficients shared by all categories.
    if (coefs.empty())
      coefs = publicT2Coefficients(groupOfCategory(cat), type, order, cat);
  }

  if (!coefs.empty()) pdfsModel.setExternalCorrectionCoefficients(coefs);

  RooAbsPdf* pdf = getPdfImpl(pdfsModel, type, order, ext, cat);

  if (!coefs.empty()){
    pdfsModel.clearExternalCorrectionCoefficients();

    // Sanity check: the builder must have used the constrained coefficients,
    // i.e. the raw coefficients behind them must show up in the parameter set
    // of the pdf.  ('coefs' entries are RooFormulaVars, so they themselves are
    // not leaf parameters -- look for the at2_* variables instead.)
    if (fromSumRule && pdf){
      bool found = false;
      const RooArgSet* pars = pdf->getParameters((const RooArgSet*)0);
      if (pars){
        TIterator* it = pars->createIterator();
        RooAbsArg* arg = 0;
        while ((arg = (RooAbsArg*)it->Next())){
          if (std::string(arg->GetName()).compare(0, 4, "at2_") == 0){
            found = true;
            break;
          }
        }
        delete it;
      }
      if (!found)
        std::cout << "[WARNING][SUMRULE] " << type << " " << cat << " order " << order
                  << " : sum-rule coefficients not used by " << pdf->GetName()
                  << " -- constraint NOT applied" << std::endl;
    }
  }

  return pdf;
}

// Single fit attempt (with retries when the minimiser does not converge).
// Prefer runFit() below, which can repeat the fit from several starting points.
void runFitSingleStart(RooAbsPdf *pdf, RooAbsData *data, double *NLL, int *stat_t, int MaxTries){

	int ntries=0;
  	RooArgSet *params_test = pdf->getParameters((const RooArgSet*)(0));
  RooArgSet initialParams;
  params_test->snapshot(initialParams);
	//params_test->Print("v");
	int stat=1;
	double minnll=10e8;
  RooArgSet* obs = pdf->getObservables(*data);
  RooRealVar* m = (RooRealVar*)obs->first();
  std::cout << "[CHECK] has SB1? " << m->hasRange("SB1") << std::endl;
  std::cout << "[CHECK] has SB2? " << m->hasRange("SB2") << std::endl;

  std::cout << "[CHECK] SB1 range: "
            << m->getMin("SB1") << " , "
            << m->getMax("SB1") << std::endl;

  std::cout << "[CHECK] SB2 range: "
            << m->getMin("SB2") << " , "
            << m->getMax("SB2") << std::endl;
	while (stat!=0){
	  if (ntries>=MaxTries) break;
    std::cout << "[CHECK] SB integral = "
              << pdf->createIntegral(*m, RooFit::Range("SB1,SB2"), RooFit::NormSet(*m))->getVal()
              << std::endl;
	  RooFitResult *fitTest = pdf->fitTo(*data,RooFit::Save(1)
    ,RooFit::Range("SB1,SB2"),RooFit::Strategy(ntries == 0 ? 1 : 2)
    ,RooFit::Minimizer("Minuit2","migrad"),RooFit::Offset(kTRUE)
    ,RooFit::RecoverFromUndefinedRegions(10.)
    ,RooFit::Minos(kFALSE),RooFit::Hesse(kTRUE)
    ,RooFit::SumW2Error(kTRUE),RooFit::PrintLevel(-1));
          stat = fitTest->status();
	  minnll = fitTest->minNll();
    std::cout << "[FitResult DEBUG] " << std::endl;
    std::cout << fitTest->status()
          << " "
          << fitTest->covQual()
          << " "
          << fitTest->edm()
          << std::endl;
	  if (stat!=0) {
    RooRandom::randomGenerator()->SetSeed(getFitRetrySeed(pdf->GetName(), ntries));
    const RooArgList &randomizedParams = fitTest->randomizePars();
      bool finite = true;
      TIterator *iterator = randomizedParams.createIterator();
      RooAbsArg *argument = nullptr;
      while ((argument = (RooAbsArg*)iterator->Next())) {
        RooRealVar *variable = dynamic_cast<RooRealVar*>(argument);
        if (variable && !TMath::Finite(variable->getVal())) finite = false;
      }
      delete iterator;
      if (finite) params_test->assignValueOnly(randomizedParams);
      else params_test->assignValueOnly(initialParams);
	  }
	  ntries++; 
	}
	*stat_t = stat;
	*NLL = minnll;
}

// ---------------------------------------------------------------------------
// Multi-start fit.
//
// If nStartPointSets == 1 this is exactly one runFitSingleStart() call from the
// current parameter values (the historical behaviour).
//
// If nStartPointSets > 1 the fit is repeated from nStartPointSets different
// starting configurations and the result with the lowest NLL is kept
// (converged fits are always preferred over failed ones).  For the 2Exp model
// every starting configuration is generated by
// PdfModelBuilder::set2ExpMonotonicInitValues(), i.e. the two exponentials are
// guaranteed to decrease monotonically; other models simply restart from their
// nominal values.
// ---------------------------------------------------------------------------
void runFit(RooAbsPdf *pdf, RooAbsData *data, double *NLL, int *stat_t, int MaxTries,
            PdfModelBuilder *pdfsModel = 0, int nStartPointSets = 1){

  if (nStartPointSets < 1) nStartPointSets = 1;

  RooArgSet *params = pdf->getParameters((const RooArgSet*)(0));
  RooArgSet nominalStart;
  params->snapshot(nominalStart);

  RooArgSet bestParams;
  bool haveBest = false;
  double bestNll = 1e30;
  int bestStat = 1;
  int bestStart = -1;
  int nModelStarts = 0;

  for (int istart = 0; istart < nStartPointSets; ++istart){

    // back to the nominal configuration ...
    params->assignValueOnly(nominalStart);

    // ... then apply the model specific start values (2Exp only)
    bool modelStart = false;
    if (pdfsModel) {
      modelStart = pdfsModel->set2ExpMonotonicInitValues(pdf, istart);
      if (!modelStart) modelStart = pdfsModel->set2ExpNewInitValues(pdf, istart);
    }
    if (modelStart) nModelStarts++;

    double thisNll = 1e30;
    int thisStat = 1;
    runFitSingleStart(pdf, data, &thisNll, &thisStat, MaxTries);

    if (nStartPointSets > 1){
      std::cout << "[INFO] " << pdf->GetName() << " -- start "
                << (istart+1) << "/" << nStartPointSets
                << (modelStart ? " (model start)" : "")
                << " : fit status = " << thisStat
                << ", NLL = " << thisNll;

      // dump the parameters this particular start converged to
      TIterator *parIt = params->createIterator();
      RooAbsArg *parArg = 0;
      while ((parArg = (RooAbsArg*)parIt->Next())) {
        RooRealVar *parVar = dynamic_cast<RooRealVar*>(parArg);
        if (!parVar || parVar->isConstant()) continue;
        if (std::string(parVar->GetName()) == "CMS_hgg_mass") continue;
        std::cout << ", " << parVar->GetName() << " = " << parVar->getVal();
      }
      delete parIt;
      std::cout << std::endl;
    }

    // A converged fit (status 0) is always preferred: the alternatives are
    // almost always fits that ran into a parameter limit (b1/c1 hitting their
    // bounds, which shows up as a slightly lower NLL but is not a real
    // minimum of the model).  Among equally converged fits the lowest NLL wins.
    bool better = false;
    if (!haveBest)                             better = true;
    else if (thisStat == 0 && bestStat != 0)   better = true;
    else if (thisStat == 0 && bestStat == 0)   better = (thisNll < bestNll);
    else if (thisStat != 0 && bestStat != 0)   better = (thisNll < bestNll);

    if (better){
      bestNll = thisNll;
      bestStat = thisStat;
      // 'bestParams' can only be filled once (a second snapshot into the same
      // RooArgSet clashes on the duplicated member names), afterwards the
      // parameter values are simply copied over by name.
      if (!haveBest) params->snapshot(bestParams);
      else           bestParams.assignValueOnly(*params);
      bestStart = istart;
      haveBest = true;
    }
  }

  if (haveBest){
    params->assignValueOnly(bestParams);
    *stat_t = bestStat;
    *NLL = bestNll;
  }

  if (nStartPointSets > 1){
    std::cout << "[INFO] " << pdf->GetName() << " -- kept best of "
              << nStartPointSets << " starts (" << nModelStarts
              << " model-specific starts) : start " << (bestStart+1)
              << ", fit status = " << *stat_t
              << ", NLL = " << *NLL << std::endl;
  }
}

// Dispatch helper for the fit call sites: the sum-of-exponentials models are
// fitted from several different (deterministic) starting points, everything
// else is fitted exactly as before.
void runFitForModel(PdfModelBuilder &pdfsModel, const std::string &type,
                    RooAbsPdf *pdf, RooAbsData *data,
                    double *NLL, int *stat_t, int MaxTries){
  if (type == "2Exp" || type == "2Exp_old" || type == "2Exp_new"){
    runFit(pdf, data, NLL, stat_t, MaxTries, &pdfsModel, n2ExpStartPoints);
  }
  else {
    runFit(pdf, data, NLL, stat_t, MaxTries);
  }
}

double getProbabilityFtest(double chi2, int ndof,RooAbsPdf *pdfNull, RooAbsPdf *pdfTest, RooRealVar *mass, RooAbsData *data, std::string name){
 
  double prob_asym = TMath::Prob(chi2,ndof);
  if (!runFtestCheckWithToys) return prob_asym;

  int ndata = data->sumEntries();
  
  // fit the pdfs to the data and keep this fit Result (for randomizing)
  RooFitResult *fitNullData = pdfNull->fitTo(*data,RooFit::Save(1),RooFit::Range("SB1,SB2"),RooFit::Strategy(1)
		,RooFit::Minimizer("Minuit2","minimize"),RooFit::SumW2Error(kTRUE),RooFit::PrintLevel(-1)); //FIXME
  RooFitResult *fitTestData = pdfTest->fitTo(*data,RooFit::Save(1),RooFit::Range("SB1,SB2"),RooFit::Strategy(1)
		,RooFit::Minimizer("Minuit2","minimize"),RooFit::SumW2Error(kTRUE),RooFit::PrintLevel(-1)); //FIXME

  // Ok we want to check the distribution in toys then 
  // Step 1, cache the parameters of each pdf so as not to upset anything 
  RooArgSet *params_null = pdfNull->getParameters((const RooArgSet*)(0));
  RooArgSet preParams_null;
  params_null->snapshot(preParams_null);
  RooArgSet *params_test = pdfTest->getParameters((const RooArgSet*)(0));
  RooArgSet preParams_test;
  params_test->snapshot(preParams_test);
 
  int ntoys =5000;
  TCanvas *can = new TCanvas();
  can->SetLogy();
  TH1F toyhist(Form("toys_fTest_%s.pdf",pdfNull->GetName()),";Chi2;",60,-2,10);
  TH1I toyhistStatN(Form("Status_%s.pdf",pdfNull->GetName()),";FitStatus;",8,-4,4);
  TH1I toyhistStatT(Form("Status_%s.pdf",pdfTest->GetName()),";FitStatus;",8,-4,4);

  TGraph *gChi2 = new TGraph();
  gChi2->SetLineColor(kGreen+2);
  double w = toyhist.GetBinWidth(1);

  int ipoint=0;

  for (int b=0;b<toyhist.GetNbinsX();b++){
	double x = toyhist.GetBinCenter(b+1);
	if (x>0){
	  gChi2->SetPoint(ipoint,x,(ROOT::Math::chisquared_pdf(x,ndof)));
	  ipoint++;
	}
  }
  int npass =0; int nsuccesst =0;
  mass->setBins(nBinsForMass);
  for (int itoy = 0 ; itoy < ntoys ; itoy++){

        params_null->assignValueOnly(preParams_null);
        params_test->assignValueOnly(preParams_test);
  	RooDataHist *binnedtoy = pdfNull->generateBinned(RooArgSet(*mass),ndata,0,1);

	int stat_n=1;
        int stat_t=1;
	int ntries = 0;
	double nllNull,nllTest;
	// Iterate on the fit 
	int MaxTries = 2;
	while (stat_n!=0){
	  if (ntries>=MaxTries) break;
	  RooFitResult *fitNull = pdfNull->fitTo(*binnedtoy,RooFit::Save(1),RooFit::Range("SB1,SB2"),RooFit::Strategy(1),RooFit::SumW2Error(kFALSE) //FIXME
		,RooFit::Minimizer("Minuit2","minimize"),RooFit::Minos(0),RooFit::Hesse(0),RooFit::PrintLevel(-1));
		//,RooFit::Optimize(0));

	  nllNull = fitNull->minNll();
          stat_n = fitNull->status();
	  if (stat_n!=0) params_null->assignValueOnly(fitNullData->randomizePars());
	  ntries++; 
	}
	
	ntries = 0;
	while (stat_t!=0){
	  if (ntries>=MaxTries) break;
	  RooFitResult *fitTest = pdfTest->fitTo(*binnedtoy,RooFit::Save(1),RooFit::Range("SB1,SB2"),RooFit::Strategy(1),RooFit::SumW2Error(kFALSE) //FIXME
		,RooFit::Minimizer("Minuit2","minimize"),RooFit::Minos(0),RooFit::Hesse(0),RooFit::PrintLevel(-1));
	  nllTest = fitTest->minNll();
          stat_t = fitTest->status();
	  if (stat_t!=0) params_test->assignValueOnly(fitTestData->randomizePars()); 
	  ntries++; 
	}
       
	toyhistStatN.Fill(stat_n);
	toyhistStatT.Fill(stat_t);

        if (stat_t !=0 || stat_n !=0) continue;
	nsuccesst++;
	double chi2_t = 2*(nllNull-nllTest);
	if (chi2_t >= chi2) npass++;
        toyhist.Fill(chi2_t);
  }

  double prob=0;
  if (nsuccesst!=0)  prob = (double)npass / nsuccesst;
  toyhist.Scale(1./(w*toyhist.Integral()));
  toyhist.Draw();
  TArrow lData(chi2,toyhist.GetMaximum(),chi2,0);
  lData.SetLineWidth(2);
  lData.Draw();
  gChi2->Draw("L");
  TLatex *lat = new TLatex();
  lat->SetNDC();
  lat->SetTextFont(42);
  lat->DrawLatex(0.1,0.91,Form("Prob (asymptotic) = %.4f (%.4f)",prob,prob_asym));
  can->SaveAs(name.c_str());

  TCanvas *stas =new TCanvas();
  toyhistStatN.SetLineColor(2);
  toyhistStatT.SetLineColor(1); 
  TLegend *leg = new TLegend(0.2,0.6,0.4,0.87); leg->SetFillColor(0);
  leg->SetTextFont(42);
  leg->AddEntry(&toyhistStatN,"Null Hyp","L");
  leg->AddEntry(&toyhistStatT,"Test Hyp","L");
  toyhistStatN.Draw();
  toyhistStatT.Draw("same");
  leg->Draw();
  stas->SaveAs(Form("%s_fitstatus.pdf",name.c_str()));
  //reassign params
  params_null->assignValueOnly(preParams_null);
  params_test->assignValueOnly(preParams_test);

  delete can; delete stas;
  delete gChi2;
  delete leg;
  delete lat;

  // Still return the asymptotic prob (usually its close to the toys one)
  return prob_asym;

}

// ===========================================================================
// Cores with public (group-shared) parameters
// ===========================================================================
// Every envelope member of a group is built as
//
//     f_c(m) = core(m) * transfer1(m) * transfer2_c(m)
//
// The core owns three parameters that are shared by all categories of the
// group ("public" parameters); transfer1 is the same fixed correction for all
// of them, transfer2 stays per category (that is what the _lau/_cheb suffix
// of the family name refers to, exactly as in DYTheory_cheb).
//
// Three families are available, all implemented in PdfModelBuilder:
//
//   DYTheoryModPub_<t2>   RooDYCoreMod(cat) * transfer2   MC corrected core,
//                         category dependent -> public params = transfer1
//   2Exp_pub_<t2>         2Exp_old(f,a1,a2) * transfer2   built once per group
//                         -> the three exponent parameters are the public ones
//   DYTheoryPub_<t2>      bare DY theory shape * transfer2  built once per group
//                         -> public params = transfer1
//
// Adding or replacing a core only needs a new row in the table below (and the
// corresponding builder); the pre-fit, the workspace, the envelope and the
// datfile entries all follow from it.
// ===========================================================================

// ---------------------------------------------------------------------------
// What a row of the table means
// ---------------------------------------------------------------------------
//   family          name of the model family, also the prefix of the member
//                   names: "2Exp_pub" -> 2Exp_pub_lau / 2Exp_pub_cheb
//
//   withTransfer1   also multiply by the group-wide transfer1 factor.  That is
//                   where the three public parameters come from for the cores
//                   whose own shape has none.
//
//   perCategoryBase does the core object itself depend on the category?
//                   true  -> RooDYCoreMod(cat) inside the builder: one core per
//                            category, so only transfer1 can be shared
//                   false -> the core is category independent; it is built
//                            ONCE for the whole group, so its own parameters
//                            are literally the same RooRealVar objects in
//                            every category
//
// So the public parameters are: 3 from the core (if !perCategoryBase) plus 3
// from transfer1 (if withTransfer1).
// ---------------------------------------------------------------------------

struct SharedCoreSpec {
  std::string family;
  bool        withTransfer1;
  bool        perCategoryBase;
};

// description used in the printouts only
std::string sharedCoreLabel(const SharedCoreSpec& spec){
  std::string s = spec.family;
  if (spec.perCategoryBase) s += "(cat)";
  s += "*t2";
  if (spec.withTransfer1) s += "*transfer1";
  return s;
}

// ---- ggH : three cores x two transfer2 variants = six envelope members
static std::vector<SharedCoreSpec> sharedCoresGGH;
// ---- VBF : no shared-parameter core (per-category F-test, unchanged)
static std::vector<SharedCoreSpec> sharedCoresVBF;

// Transfer2 variants.  "lau" is a Laurent series in 1/m, "cheb" a Chebychev
// polynomial in m-hat.  TEST: only "cheb" is kept for the moment, so every
// core gives exactly one envelope member.
static const char* sharedT2Variants[] = {
//  "lau",
    "cheb"
};
static const int   nSharedT2Variants  = 1;

void initSharedCores(){
  if (!sharedCoresGGH.empty() || !sharedCoresVBF.empty()) return;

  //                family            transfer1  perCategoryBase

  // A) MC-corrected DY core (per category) times the shared transfer1:
  //    the model used before, kept as one of the six members.
  //    TEST: switched off -- it is a second DY shape on top of DYTheoryPub.
//  sharedCoresGGH.push_back({"DYTheoryModPub", true,      true  });

  // B) 2Exp_pub: category independent, so its own three parameters
  //    f, a1, a2 are the public ones; no transfer1 needed.
  sharedCoresGGH.push_back({"2Exp_pub",       false,     false });

  // C) bare DY theory shape (no MC correction) times the shared transfer1.
  sharedCoresGGH.push_back({"DYTheoryPub",    true,      false });

  // D) mBW_pub: modified Breit-Wigner (alpha1, alpha2, alpha3).  Again a
  //    category-independent core whose own three parameters are the public
  //    ones -- the peak-like alternative that the DY/2Exp shapes cannot mimic.
  sharedCoresGGH.push_back({"mBW_pub",        false,     false });
}

const std::vector<SharedCoreSpec>& sharedCoresForGroup(const std::string& grp){
  return (grp == "VBF") ? sharedCoresVBF : sharedCoresGGH;
}

// Envelope member name: <family>_<transfer2>, e.g. DYTheoryModPub_cheb.
std::string sharedMemberId(const SharedCoreSpec& spec, int iVar){
  return spec.family + "_" + sharedT2Variants[iVar];
}

// Flat list of envelope members of a group: used to fill functionClassesGGH.
std::vector<std::string> sharedCoreMemberList(const std::vector<SharedCoreSpec>& cores){
  std::vector<std::string> out;
  for (std::size_t i = 0; i < cores.size(); ++i)
    for (int v = 0; v < nSharedT2Variants; ++v)
      out.push_back(sharedMemberId(cores[i], v));
  return out;
}

bool isSharedCoreMember(const std::string& grp, const std::string& id){
  const std::vector<SharedCoreSpec>& cores = sharedCoresForGroup(grp);
  for (std::size_t i = 0; i < cores.size(); ++i)
    for (int v = 0; v < nSharedT2Variants; ++v)
      if (sharedMemberId(cores[i], v) == id) return true;
  return false;
}

// ---------------------------------------------------------------------------
// Per-category fits with a shared pdf index  (--perCatFamilies)
// ---------------------------------------------------------------------------
// The original per-category ggH model: six DYTheory families, each fitted
// INDEPENDENTLY in every category (no public / group-shared parameters, no
// all-category pre-fit).  The only thing that is shared here is the pdf index:
// every category of the group uses the same RooCategory, so the discrete
// profiling chooses ONE family for all six ggH categories and the NLL that is
// minimised is the sum over the categories.
//
// Order of the list == order of the multipdf states, hence state k means the
// same family in every category of the group.
bool usePerCatFamilies = false;

std::vector<std::string> perCatFamiliesGGH(){
  std::vector<std::string> fams;
  fams.push_back("DYTheoryPow_lau");   // dytPlau
  fams.push_back("DYTheoryPow_cheb");  // dytPcheb
  fams.push_back("DYTheoryExp_cheb");  // dytEcheb
  fams.push_back("DYTheoryExp_lau");   // dytElau
  fams.push_back("DYTheoryMod_lau");   // dytMlau
  fams.push_back("DYTheoryMod_cheb");  // dytMcheb
  return fams;
}

// ---------------------------------------------------------------------------
// Scheme C: per-category families with a partly public transfer2 polynomial
// ---------------------------------------------------------------------------
// Same six families and the same independent per-category fits as scheme B,
// but the transfer2 correction is forced to a fixed order in every category
// and its *leading* coefficients are group-public:
//
//     t2_c(m) = 1 + 0.5 * [ a_0 f_0(m) + a_1 f_1(m)        <- public (shared)
//                         + a_2^c f_2(m) + a_3^c f_3(m) ]  <- per category
//
// One family therefore has publicT2Leading + 6*(order - publicT2Leading)
// = 2 + 6*2 = 14 free shape parameters for the six ggH categories.  The public
// pair is a single RooRealVar object, i.e. it appears in all six channels of
// the workspace exactly like scheme A's public parameters, and is constrained
// by the summed NLL of the group.
bool usePublicT2 = false;        // --publicT2        (implies --perCatFamilies)
int  publicT2Order = 4;          // --publicT2Order
int  publicT2Leading = 2;        // --publicT2Leading
std::string publicT2Mask = "";   // --publicT2Mask (overrides --publicT2Leading)

// The coefficient objects must be created once and then reused by every pdf
// that refers to them (the F-test pdf and the envelope pdf of the same
// category/family), otherwise the workspace ends up with duplicated parameters.
std::map<std::string,std::vector<RooRealVar*> > publicT2PublicCache;  // grp::family
std::map<std::string,std::vector<RooRealVar*> > publicT2CatCache;     // grp::family::cat
std::map<std::string,std::vector<double> >      publicT2JointValues;  // grp::family

bool isChebVariant(const std::string& fam){
  return fam.find("cheb") != std::string::npos;
}

// Which transfer2 coefficients are shared by the categories of the group.
// '1' = public (one RooRealVar seen by all categories), '0' = per category.
// --publicT2Mask gives one character per coefficient, e.g. "0110" for order 4
// with the lowest and the highest order per category and the two middle ones
// public.  Without --publicT2Mask the historical behaviour of
// --publicT2Leading is kept (the first N coefficients are public).
std::vector<bool> publicT2MaskBits(int order){
  std::vector<bool> bits(order, false);
  if (!publicT2Mask.empty()){
    if (static_cast<int>(publicT2Mask.size()) != order){
      std::cout << "[ERROR][PUBT2] --publicT2Mask '" << publicT2Mask
                << "' has " << publicT2Mask.size() << " characters but the "
                << "transfer2 order is " << order << std::endl;
      exit(1);
    }
    for (int i = 0; i < order; ++i){
      const char c = publicT2Mask[i];
      if (c != '0' && c != '1'){
        std::cout << "[ERROR][PUBT2] --publicT2Mask may only contain 0 and 1 "
                  << "(got '" << publicT2Mask << "')" << std::endl;
        exit(1);
      }
      bits[i] = (c == '1');
    }
    return bits;
  }
  for (int i = 0; i < std::min(publicT2Leading, order); ++i) bits[i] = true;
  return bits;
}

// Same ranges as PdfModelBuilder::nextCorrectionCoefficient uses.
double transfer2Limit(const std::string& fam){
  if (fam.find("Pow_cheb") != std::string::npos) return 2.0;
  return isChebVariant(fam) ? 1.0 : 0.70;
}

// External transfer2 coefficients of scheme C.  The public/private pattern is
// given by publicT2MaskBits(order); the returned vector always follows the
// order of the coefficients (a_0, a_1, ...) because PdfModelBuilder consumes
// the list positionally.
std::vector<RooAbsReal*> publicT2Coefficients(const std::string& grp,
                                              const std::string& fam,
                                              int order,
                                              const std::string& cat){
  std::vector<RooAbsReal*> out;
  if (!usePublicT2 || order != publicT2Order || cat.empty()) return out;

  const bool   cheb = isChebVariant(fam);
  const int    i0   = cheb ? 1 : 0;      // naming convention of the builders
  const double lim  = transfer2Limit(fam);
  const std::vector<bool> isPub = publicT2MaskBits(order);
  int nPub = 0;
  for (int i = 0; i < order; ++i) if (isPub[i]) ++nPub;
  const int nPriv = order - nPub;

  const std::string pkey = grp + "::" + fam;
  std::vector<RooRealVar*>& pub = publicT2PublicCache[pkey];
  if (pub.empty()){
    for (int i = 0; i < order; ++i){
      if (!isPub[i]) continue;
      const std::string nm = Form("t2pub_%s_%s_a%d", grp.c_str(),
                                  fam.c_str(), i0 + i);
      pub.push_back(new RooRealVar(nm.c_str(), nm.c_str(), 0.0, -lim, lim));
    }
    std::string pattern = "";
    for (int i = 0; i < order; ++i) pattern += (isPub[i] ? "1" : "0");
    std::cout << "[INFO][PUBT2] group " << grp << " family " << fam
              << " : " << nPub << " public transfer2 coefficient(s), order "
              << order << " (mask " << pattern << ")"
              << " -> " << nPub << " public + " << nPriv
              << " per-category parameter(s) per family" << std::endl;
  }

  const std::string ckey = pkey + "::" + cat;
  std::vector<RooRealVar*>& own = publicT2CatCache[ckey];
  if (own.empty()){
    for (int i = 0; i < order; ++i){
      if (isPub[i]) continue;
      const std::string nm = Form("t2_%s_%s_%s_a%d", grp.c_str(), fam.c_str(),
                                  cat.c_str(), i0 + i);
      own.push_back(new RooRealVar(nm.c_str(), nm.c_str(), 0.0, -lim, lim));
    }
  }

  std::size_t ip = 0, ic = 0;
  for (int i = 0; i < order; ++i){
    if (isPub[i]){
      if (ip < pub.size()) out.push_back(pub[ip++]);
    }
    else{
      if (ic < own.size()) out.push_back(own[ic++]);
    }
  }
  return out;
}

// The core of a category-independent family.  One instance per envelope
// member: shared by all categories of the group (that is what makes its
// parameters public) but never shared with another member.
RooAbsPdf* buildSharedCoreBase(PdfModelBuilder &pdfsModel,
                               const SharedCoreSpec& spec,
                               const std::string& grp,
                               const std::string& variant){
  const std::string prefix = Form("core_%s_%s_%s", grp.c_str(),
                                  spec.family.c_str(), variant.c_str());
  if (spec.family == "2Exp_pub")
    return pdfsModel.get2ExpPub(prefix);          // f, a1, a2 -> public
  if (spec.family == "mBW_pub")
    return pdfsModel.getMBWPpub(prefix);          // alpha1..3 -> public
  if (spec.family == "DYTheoryPub")
    return pdfsModel.getDYTheoryPub(prefix);      // theory shape, no parameters
  return 0;   // perCategoryBase: built separately inside each category
}

// Per-category transfer2 coefficients of a shared core.  Same ranges as the
// corresponding DYTheory builders (lau: +-0.70, cheb: +-1.0).
std::map<std::string,std::vector<RooRealVar*> > genericT2ParamsMap;

std::vector<RooRealVar*> getGenericT2Params(const std::string& grp,
                                            const std::string& memberId,
                                            int order,
                                            const std::string& cat){
  const std::string key = grp + "::" + memberId + "::" + cat;
  std::map<std::string,std::vector<RooRealVar*> >::iterator it =
      genericT2ParamsMap.find(key);
  if (it != genericT2ParamsMap.end()) return it->second;

  const double lim = (memberId.find("cheb") != std::string::npos) ? 1.0 : 0.70;

  std::vector<RooRealVar*> pars;
  for (int i = 0; i < order; ++i){
    const std::string name =
        Form("t2_%s_%s_%s_a%d", grp.c_str(), memberId.c_str(), cat.c_str(), i);
    pars.push_back(new RooRealVar(name.c_str(), name.c_str(), 0.0, -lim, lim));
  }
  genericT2ParamsMap[key] = pars;
  return pars;
}

// core(m) * transfer2_c(m), with the transfer2 form used by the DYTheory
// builders (rescaled factor 1 + 0.5*sum a_i f_i).
RooAbsPdf* addTransfer2Factor(RooAbsPdf* core, const std::string& name,
                              RooRealVar* mass,
                              const std::vector<RooRealVar*>& a,
                              const std::string& variant){
  RooArgList args;
  args.add(*core);   // @0
  args.add(*mass);   // @1

  const double mMin = mass->getMin();
  const double mMax = mass->getMax();

  std::string formula = Form("@0*(1+%.3f*(", 0.50);

  if (variant == "lau"){
    const double mCenter = 0.5*(mMin+mMax);
    const double ymax = std::max(fabs(1./mMin - 1./mCenter),
                                 fabs(1./mMax - 1./mCenter));
    const std::string y = Form("((1./@1-1./%g)/%g)", mCenter, ymax);
    for (std::size_t i = 0; i < a.size(); ++i){
      args.add(*a[i]);
      if (i) formula += " + ";
      formula += Form("@%d*pow(%s,%d)", (int)(args.getSize()-1),
                      y.c_str(), (int)i+1);
    }
  } else {
    const std::string mhat =
        Form("(2*@1-(%g+%g))/(%g-%g)", mMax, mMin, mMax, mMin);
    for (std::size_t i = 0; i < a.size(); ++i){
      args.add(*a[i]);
      if (i) formula += " + ";
      formula += Form("@%d*cos(%d*acos(%s))", (int)(args.getSize()-1),
                      (int)i+1, mhat.c_str());
    }
  }
  formula += "))";

  return new RooGenericPdf(name.c_str(), "core*transfer2",
                           formula.c_str(), args);
}

// Freeze / release the parameters the core itself owns (the public ones for
// the cores that have no transfer1).  Does nothing for a parameterless core.
// NOTE: RooAbsPdf::getVariables() also returns the observable (it is a server
// of the pdf), so it must be excluded explicitly -- freezing the mass would be
// bad news for everything that runs afterwards.  Parameters that the builder
// created as CONSTANT (e.g. the Z mass and width of the modified Breit-Wigner)
// are left alone: only the free ones may be released.
void setCoreParamsConstant(RooAbsPdf* core, RooRealVar* mass, bool constant){
  if (!core) return;
  RooArgSet* vars = core->getVariables();
  if (!vars) return;
  TIter it(vars->createIterator());
  while (RooRealVar* p = dynamic_cast<RooRealVar*>(it())){
    if (p == mass) continue;
    if (constant == false && p->isConstant()) continue;  // keep fixed values fixed
    p->setConstant(constant);
  }
  delete vars;
}

// The core parameters that are actually floating (i.e. the "public" ones).
std::vector<RooRealVar*> coreFloatParams(RooAbsPdf* core, RooRealVar* mass){
  std::vector<RooRealVar*> out;
  if (!core) return out;
  RooArgSet* vars = core->getVariables();
  if (!vars) return out;
  TIter it(vars->createIterator());
  while (RooRealVar* p = dynamic_cast<RooRealVar*>(it())){
    if (p == mass) continue;
    if (p->isConstant()) continue;      // fixed constants are not public parameters
    out.push_back(p);
  }
  delete vars;
  return out;
}

double getGoodnessOfFit(RooRealVar *mass, RooAbsPdf *mpdf, RooAbsData *data, std::string name){

  std::cout << "[INFO] === Running sideband GOF ===" << std::endl;
  
  // -----------------------------
  // 0. Debug: check function inputs
  std::cout << "[DEBUG] mass var: " << mass->GetName() 
            << ", min=" << mass->getMin() 
            << ", max=" << mass->getMax() << std::endl;
  std::cout << "[DEBUG] pdf: " << mpdf->GetName() << std::endl;
  std::cout << "[DEBUG] data: " << data->GetName() 
            << ", entries=" << data->sumEntries() << std::endl;
  std::cout << "[DEBUG] SB ranges: SB1=[" << SB1_low << "," << SB1_high 
            << "], SB2=[" << SB2_low << "," << SB2_high << "]" << std::endl;
            
  // -----------------------------
  // DEBUG: print all PDF parameters and values
  RooArgSet* params = mpdf->getParameters(*data);
  std::cout << "[DEBUG] PDF parameters for " << mpdf->GetName() << ":" << std::endl;
  TIterator* iter = params->createIterator();
  RooRealVar* var = nullptr;
  while((var = (RooRealVar*)iter->Next())) {
      std::cout << "  " << var->GetName() 
                << " = " << var->getVal() 
                << " ?? " << var->getError() << std::endl;
  }
  delete iter;

  // -----------------------------
  // Extract the histogram and curve from the frame.
  RooPlot *plot_chi2 = mass->frame();

  data->plotOn(plot_chi2,
               Binning(nBinsForMass),
               Name("data"));

  mpdf->plotOn(plot_chi2,
               Name("pdf"),
               RooFit::Range("full"),
               RooFit::NormRange("SB1,SB2"));  // Normalize on the two sidebands.
  // -----------------------------
  // 2. ??histogram ??curve
  // -----------------------------
  RooHist *hist  = (RooHist*)plot_chi2->getObject(0);
  RooCurve *curve = (RooCurve*)plot_chi2->getObject(1);

  if (!hist || !curve) {
    std::cout << "[ERROR] Cannot extract RooHist or RooCurve!" << std::endl;
    return -1;
  }

  // -----------------------------
  // Compute the chi-square bin by bin.
  double chi2_fit = 0;
  double chi2_test = 0;
  double chi2_sbtest = 0;

  int n_fit = 0;
  int n_test = 0;
  int n_sbtest = 0;

  for (int i = 0; i < hist->GetN(); i++) {

    double x, y;
    hist->GetPoint(i, x, y);

//    if (y <= 0) continue;

    //double fit_val = curve->interpolate(x);
    //double chi2_bin = (y - fit_val)*(y - fit_val) / y;
    double binWidth = (mgg_high - mgg_low) / double(nBinsForMass);
    double xlow  = x - 0.5 * binWidth;
    double xhigh = x + 0.5 * binWidth;

    mass->setRange("thisBin", xlow, xhigh);

    double nSB = data->sumEntries(
        Form("(%s >= %f && %s <= %f) || (%s >= %f && %s <= %f)",
            mass->GetName(), SB1_low, mass->GetName(), SB1_high,
            mass->GetName(), SB2_low, mass->GetName(), SB2_high)
    );

    RooAbsReal* binInt = mpdf->createIntegral(*mass, RooFit::Range("thisBin"));
    RooAbsReal* sbInt  = mpdf->createIntegral(*mass, RooFit::Range("SB1,SB2"));

    double fit_val = nSB * binInt->getVal() / sbInt->getVal();

    delete binInt;
    delete sbInt;

    double chi2_bin = 0.0;
    
//    if (fit_val > 0) {
//      if (y > 0)
//        chi2_bin = 2.0 * (fit_val - y + y * log(y / fit_val));
//      else
//        chi2_bin = 2.0 * fit_val;
//    }



    double eyl, eyh;

    if (y==0) {
        eyl = 0.0;
        eyh = ROOT::Math::gamma_quantile_c(
                  0.1586552539,
                  1.0,
                  1.0);
    } else {
        eyl = y -
            ROOT::Math::gamma_quantile(
                0.1586552539,
                y,
                1.0);

        eyh =
            ROOT::Math::gamma_quantile_c(
                0.1586552539,
                y+1.0,
                1.0)
            - y;
    }
    
    double sigma =
        (y > fit_val) ? eyl : eyh;

    chi2_bin =
        (y-fit_val)*(y-fit_val)/(sigma*sigma);



    bool in_fit =
        (x >= SB1_low && x <= SB1_high) ||
        (x >= SB2_low && x <= SB2_high);

    bool in_test =
        (x >= TEST1_low && x <= TEST1_high) ||
        (x >= TEST2_low && x <= TEST2_high);

    // --- accumulate ---
    if (in_fit) {
      chi2_fit += chi2_bin;
      n_fit++;
    }

    if (in_test) {
      chi2_test += chi2_bin;
      n_test++;
    }

    if (in_fit || in_test) {
      chi2_sbtest += chi2_bin;
      n_sbtest++;
    }

    // debug
    std::cout << "[BIN] x=" << std::fixed << std::setprecision(3) << x
              << " data=" << y
              << " fit=" << fit_val
              << " chi2=" << chi2_bin
              << " region="
              << (in_fit ? "FIT " : "")
              << (in_test ? "TEST" : "")
              << std::endl;
  }

  // -----------------------------
  // 4. ndof
  // -----------------------------
  // Count only the parameters that were actually determined by the fit that
  // produced this curve.  With the transfer2 sum rule every category's pdf
  // carries the raw coefficients of *all* categories of the group, but the
  // per-category fit holds the other categories' ones fixed (see
  // holdOtherCategoriesTransfer2), so they must not inflate np: doing so
  // shrinks ndof by 8-10 and pushed e.g. ggHcat2 from p=0.12 to p=0.04,
  // i.e. it rejected every function for that category.  The shared transfer1
  // parameters stay in the count because they were fitted on the same
  // sidebands, even though they are frozen by the time we get here.
  int np = 0;
  {
    RooArgSet* parset = mpdf->getParameters(*data);
    if (parset){
      TIterator* itp = parset->createIterator();
      RooAbsArg* ap = 0;
      while ((ap = (RooAbsArg*)itp->Next())){
        if (!ap->isConstant() ||
            std::string(ap->GetName()).compare(0, 10, "transfer1_") == 0)
          ++np;
      }
      delete itp;
    }
    delete parset;
  }

  int ndof_fit = n_fit - np;
  int ndof_test = n_test;
  int ndof_sbtest = n_sbtest - np;

  if (ndof_fit <= 0) {
    std::cout << "[WARNING] ndof <= 0, invalid GOF!" << std::endl;
    return -1;
  }

  // -----------------------------
  // 5. p-value
  // -----------------------------
  double prob_fit    = (ndof_fit    > 0) ? TMath::Prob(chi2_fit,    ndof_fit)    : -1;
  double prob_test   = (ndof_test   > 0) ? TMath::Prob(chi2_test,   ndof_test)   : -1;
  double prob_sbtest = (ndof_sbtest > 0) ? TMath::Prob(chi2_sbtest, ndof_sbtest) : -1;

  // -----------------------------
  // Return the result.
  std::cout << "\n========== GOF SUMMARY ==========" << std::endl;

  std::cout << "[FIT SB] "
            << "chi2=" << chi2_fit
            << " ndof=" << ndof_fit
            << " chi2/ndof=" << (ndof_fit>0 ? chi2_fit/ndof_fit : -1)
            << " p=" << prob_fit << std::endl;

  std::cout << "[TEST BAND] "
            << "chi2=" << chi2_test
            << " ndof=" << ndof_test
            << " chi2/ndof=" << (ndof_test>0 ? chi2_test/ndof_test : -1)
            << " p=" << prob_test << std::endl;

  std::cout << "[SB + TEST] "
            << "chi2=" << chi2_sbtest
            << " ndof=" << ndof_sbtest
            << " chi2/ndof=" << (ndof_sbtest>0 ? chi2_sbtest/ndof_sbtest : -1)
            << " p=" << prob_sbtest << std::endl;

  std::cout << "=================================\n" << std::endl;
  
  delete plot_chi2;

  return prob_fit;
}

void plot(RooRealVar *mass, RooAbsPdf *pdf, RooAbsData *data, string name,vector<string> flashggCats_, int status, double *prob){
  
  // Chi2 taken from full range fit
  RooPlot *plot_chi2 = mass->frame();
  data->plotOn(plot_chi2,Binning(nBinsForMass));
  pdf->plotOn(plot_chi2);

  int np = pdf->getParameters(*data)->getSize()+1; //Because this pdf has no extend
  double chi2 = plot_chi2->chiSquare(np);
 
  *prob = getGoodnessOfFit(mass,pdf,data,name);
  RooPlot *plot = mass->frame();
  mass->setRange("unblindReg_1",mgg_low,SB1_high);
  mass->setRange("unblindReg_2",SB2_low,mgg_high);
  if (BLIND) {
    data->plotOn(plot,Binning(mgg_high-mgg_low),CutRange("unblindReg_1"));
    data->plotOn(plot,Binning(mgg_high-mgg_low),CutRange("unblindReg_2"));
    data->plotOn(plot,Binning(mgg_high-mgg_low),Invisible());
  }
  else data->plotOn(plot,Binning(mgg_high-mgg_low));

 // data->plotOn(plot,Binning(mgg_high-mgg_low));
  TCanvas *canv = new TCanvas();
  pdf->plotOn(plot,RooFit::NormRange("SB1,SB2"));//,RooFit::NormRange("fitdata_1,fitdata_2"));
  pdf->paramOn(plot,RooFit::Layout(0.34,0.96,0.89),RooFit::Format("NEA",AutoPrecision(1)));
  plot->getAttText()->SetTextSize(0.02);
  if (BLIND) plot->SetMinimum(0.0001);
  plot->SetTitle("");
  plot->Draw();
  TLatex *lat = new TLatex();
  lat->SetNDC();
  lat->SetTextFont(42);
  lat->DrawLatex(0.1,0.92,Form("#chi^{2} = %.3f, Prob = %.2f, Fit Status = %d ",chi2*(nBinsForMass-np),*prob,status));
  canv->SaveAs(name.c_str());
 	
	//plot_chi2->Draw();
  //canv->SaveAs((name+"debug").c_str());

  delete canv;
  delete lat;
}
void plot(RooRealVar *mass, RooMultiPdf *pdfs, RooCategory *catIndex, RooAbsData *data, string name, vector<string> flashggCats_, int cat, int bestFitPdf=-1){
  
  std::cout << "\n========== DEBUG START ==========\n";

  //double binWidth = 0.25;
  //int nBins = (mgg_high - mgg_low) / binWidth;
  int nBins = nBinsForMass;

  int color[7] = {kBlue,kRed,kMagenta,kGreen+1,kOrange+7,kAzure+10,kBlack};
  TLegend *leg = new TLegend(0.5,0.55,0.92,0.88);
  leg->SetFillColor(0);
  leg->SetLineColor(1);
  RooPlot *plot = mass->frame();

  mass->setRange("unblindReg_1",mgg_low,SB1_high);
  mass->setRange("unblindReg_2",SB2_low,mgg_high);

  // ===== DEBUG: mass range =====
  std::cout << "[DEBUG] mass range: " 
            << mass->getMin() << " -> " << mass->getMax() << std::endl;

  mass->setRange("unblindReg_1",mgg_low,SB1_high);
  mass->setRange("unblindReg_2",SB2_low,mgg_high);

  std::cout << "[DEBUG] SB1: " << mgg_low << " -> " << SB1_high << "\n";
  std::cout << "[DEBUG] SB2: " << SB2_low << " -> " << mgg_high << "\n";


  if (BLIND) {
    data->plotOn(plot,Binning(nBins),CutRange("unblindReg_1"));
    data->plotOn(plot,Binning(nBins),CutRange("unblindReg_2"));
    data->plotOn(plot,Binning(nBins),Invisible());
  }
  else data->plotOn(plot,Binning(nBins)); 


  std::cout << "[DEBUG] data entries: " << data->numEntries() << std::endl;

  TCanvas *canv = new TCanvas();
  ///start extra bit for ratio plot///
  RooHist *plotdata = (RooHist*)plot->getObject(plot->numItems()-1);
  bool doRatioPlot_=1;
  TPad *pad1 = new TPad("pad1","pad1",0,0.25,1,1);
  TPad *pad2 = new TPad("pad2","pad2",0,0,1,0.35);
  pad1->SetBottomMargin(0.18);
  pad2->SetTopMargin(0.00001);
  pad2->SetBottomMargin(0.25);
  pad1->Draw();
  pad2->Draw();
  pad1->cd();
  // enf extra bit for ratio plot///

  int currentIndex = catIndex->getIndex();
  TObject *datLeg = plot->getObject(int(plot->numItems()-1));
  leg->AddEntry(datLeg,Form("Data - %s",flashggCats_[cat].c_str()),"LEP");
  int style=1;
  RooAbsPdf *pdf;
  RooCurve *nomBkgCurve;
  int bestcol= -1;
  for (int icat=0;icat<catIndex->numTypes();icat++){
    int col;
    if (icat<=6) col=color[icat];
    else {col=kBlack; style++;}
    catIndex->setIndex(icat);
    pdfs->getCurrentPdf()->fitTo(*data,RooFit::Range("SB1,SB2"),RooFit::Minos(0),RooFit::Minimizer("Minuit2","minimize"),RooFit::SumW2Error(kTRUE));	 //FIXME
    pdfs->getCurrentPdf()->plotOn(plot,LineColor(col),LineStyle(style),RooFit::NormRange("SB1,SB2"));//,RooFit::NormRange("fitdata_1,fitdata_2"));
    TObject *pdfLeg = plot->getObject(int(plot->numItems()-1));
    std::string ext = "";
    if (bestFitPdf==icat) {
    ext=" (Best Fit Pdf) ";
    pdf= pdfs->getCurrentPdf();
    nomBkgCurve = (RooCurve*)plot->getObject(plot->numItems()-1);
    bestcol = col;
    }
    leg->AddEntry(pdfLeg,Form("%s%s",pdfs->getCurrentPdf()->GetName(),ext.c_str()),"L");
  }

  // ===== build FULL curve for subtraction =====
  RooPlot *plot_full = mass->frame();

  data->plotOn(plot_full,
              Binning(nBins),
              Name("data"));

  pdf->plotOn(plot_full,
              RooFit::Range("full"),
              RooFit::NormRange("SB1,SB2"));

  RooCurve *fullCurve = (RooCurve*)plot_full->getObject(1);

  plot->SetTitle(Form("Category %s",flashggCats_[cat].c_str()));
  if (BLIND) plot->SetMinimum(0.0001);
  plot->Draw();
  leg->Draw("same");
  CMS_lumi( canv, 0, 0);
  ///start extra bit for ratio plot///
  TH1D *hbplottmp = (TH1D*) pdf->createHistogram("hbplottmp",*mass,Binning(nBins,mgg_low,mgg_high));
  hbplottmp->Scale(plotdata->Integral());

  std::cout << "[DEBUG] plotdata integral = " << plotdata->Integral() << std::endl;
  std::cout << "[DEBUG] hbplottmp integral = " << hbplottmp->Integral() << std::endl;

  hbplottmp->Draw("same");

   // ===== LOWER PANEL DEBUG =====

  int npoints = plotdata->GetN();
  double xtmp,ytmp;//
  int point =0;
  TGraphAsymmErrors *hdatasub = new TGraphAsymmErrors(npoints);

   std::cout << "\n===== DEBUG POINT BY POINT =====\n";

  //hdatasub->SetMarkerSize(defmarkersize);
  for (int ipoint=0; ipoint<npoints; ++ipoint) {
  //double bkgval = hbplottmp->GetBinContent(ipoint+1);
  plotdata->GetPoint(ipoint, xtmp,ytmp);
  double bkgval = fullCurve->interpolate(xtmp);
  std::cout << "[POINT " << ipoint << "] "
              << "x=" << xtmp
              << " y=" << ytmp
              << " bkg=" << bkgval
              << " diff=" << ytmp-bkgval
              << std::endl;
  if (BLIND) {
   if ((xtmp > SB1_high ) && ( xtmp < SB2_low) ) continue;
  }
  std::cout << "[INFO] plotdata->Integral() " <<  plotdata->Integral() << " ( bins " << npoints  << ") hbkgplots[i]->Integral() " << hbplottmp->Integral() << " (bins " << hbplottmp->GetNbinsX() << std::endl;
 double errhi = plotdata->GetErrorYhigh(ipoint);
 double errlow = plotdata->GetErrorYlow(ipoint);
       
 //std::cout << "[INFO]  Channel " << name  << " errhi " << errhi << " errlow " << errlow  << std::endl;
 std::cout << "[INFO] Channel  " << name << " setting point " << point <<" : xtmp "<< xtmp << "  ytmp " << ytmp << " bkgval  " << bkgval << " ytmp-bkgval " << ytmp-bkgval << std::endl;
 bool drawZeroBins_ =1;
 if (!drawZeroBins_) if(fabs(ytmp)<1e-5) continue; 
 hdatasub->SetPoint(point,xtmp,ytmp-bkgval);
 hdatasub->SetPointError(point,0.,0.,errlow,errhi );
 point++;
  } 
  pad2->cd();
  TH1 *hdummy = new TH1D("hdummyweight","",mgg_high-mgg_low,mgg_low,mgg_high);
  hdummy->SetMaximum(hdatasub->GetHistogram()->GetMaximum()+1);
  hdummy->SetMinimum(hdatasub->GetHistogram()->GetMinimum()-1);
  hdummy->GetYaxis()->SetTitle("data - best fit PDF");
  hdummy->GetYaxis()->SetTitleSize(0.12);
  hdummy->GetXaxis()->SetTitle("m_{#gamma#gamma} (GeV)");
  hdummy->GetXaxis()->SetTitleSize(0.12);
  hdummy->Draw("HIST");
  hdummy->GetYaxis()->SetNdivisions(808);

  TLine *line3 = new TLine(mgg_low,0.,mgg_high,0.);
  line3->SetLineColor(bestcol);
  //line3->SetLineStyle(kDashed);
  line3->SetLineWidth(5.0);
  line3->Draw();
  hdatasub->Draw("PESAME");
  // enf extra bit for ratio plot///
  canv->SaveAs(Form("%s.pdf",name.c_str()));
  canv->SaveAs(Form("%s.png",name.c_str()));
  catIndex->setIndex(currentIndex);
  delete canv;

  std::cout << "========== DEBUG END ==========\n\n";
}

void plot(RooRealVar *mass, map<string,RooAbsPdf*> pdfs, RooAbsData *data, string name, vector<string> flashggCats_, int cat, int bestFitPdf=-1){
  
  int color[7] = {kBlue,kRed,kMagenta,kGreen+1,kOrange+7,kAzure+10,kBlack};
  TCanvas *canv = new TCanvas();
  TLegend *leg = new TLegend(0.6,0.65,0.88,0.88);
  leg->SetFillColor(0);
  leg->SetLineColor(0);
  RooPlot *plot = mass->frame();

  mass->setRange("unblindReg_1",mgg_low,SB1_high);
  mass->setRange("unblindReg_2",SB2_low,mgg_high);
  if (BLIND) {
    data->plotOn(plot,Binning(mgg_high-mgg_low),CutRange("unblindReg_1"));
    data->plotOn(plot,Binning(mgg_high-mgg_low),CutRange("unblindReg_2"));
    data->plotOn(plot,Binning(mgg_high-mgg_low),Invisible());
  }
  else data->plotOn(plot,Binning(mgg_high-mgg_low));

  TObject *datLeg = plot->getObject(int(plot->numItems()-1));
	if(flashggCats_.size() >0){
  leg->AddEntry(datLeg,Form("Data - %s",flashggCats_[cat].c_str()),"LEP");
	} else {
  leg->AddEntry(datLeg,Form("Data - %d",cat),"LEP");
	}
  int i=0;
  int style=1;
  for (map<string,RooAbsPdf*>::iterator it=pdfs.begin(); it!=pdfs.end(); it++){
    int col;
    if (i<=6) col=color[i];
    else {col=kBlack; style++;}
    it->second->plotOn(plot,LineColor(col),LineStyle(style),RooFit::NormRange("SB1,SB2"));//,RooFit::NormRange("fitdata_1,fitdata_2"));
    TObject *pdfLeg = plot->getObject(int(plot->numItems()-1));
    std::string ext = "";
    if (bestFitPdf==i) ext=" (Best Fit Pdf) ";
    leg->AddEntry(pdfLeg,Form("%s%s",it->first.c_str(),ext.c_str()),"L");
    i++;
  }
  plot->SetTitle(Form(" %s",flashggCats_[cat].c_str()));
  if (BLIND) plot->SetMinimum(0.0001);
  plot->Draw();
  leg->Draw("same");
  CMS_lumi( canv, 0, 0);
  canv->SaveAs(Form("%s.pdf",name.c_str()));
  canv->SaveAs(Form("%s.png",name.c_str()));
  delete canv;
}

void transferMacros(TFile *inFile, TFile *outFile){
  
  TIter next(inFile->GetListOfKeys());
  TKey *key;
  while ((key = (TKey*)next())){
    if (string(key->ReadObj()->ClassName())=="TMacro") {
      //cout << key->ReadObj()->ClassName() << " : " << key->GetName() << endl;
      TMacro *macro = (TMacro*)inFile->Get(key->GetName());
      outFile->cd();
      macro->Write();
    }
  }
}
int getBestFitFunction(RooMultiPdf *bkg, RooAbsData *data, RooCategory *cat, bool silent=false){


	double global_minNll = 1E10;
	int best_index = 0;
	int number_of_indeces = cat->numTypes();
		
	RooArgSet snap,clean;
	RooArgSet *params = bkg->getParameters((const RooArgSet*)0);
	params->remove(*cat);
	params->snapshot(snap);
	params->snapshot(clean);
	if (!silent) {
		//params->Print("V");
	}
	
	//bkg->setDirtyInhibit(1);
	//RooAbsReal *nllm = bkg->createNLL(*data);
	//RooMinimizer minim(*nllm);
	//minim.setStrategy(1);
	
	for (int id=0;id<number_of_indeces;id++){		
		params->assignValueOnly(clean);
		cat->setIndex(id);

		//RooAbsReal *nllm = bkg->getCurrentPdf()->createNLL(*data);

		if (!silent) {
			/*
			std::cout << "BEFORE  MAKING FIT" << std::endl;
			params->Print("V");
			std::cout << "-----------------------" << std::endl;		
			*/
		}
		
		//minim.minimize("Minuit2","minimize");
		double minNll=0; //(nllm->getVal())+bkg->getCorrection();
		int fitStatus=1;		
		runFit(bkg->getCurrentPdf(),data,&minNll,&fitStatus,/*max iterations*/3);
   
    RooAbsReal* nll_SB   = bkg->getCurrentPdf()->createNLL(*data, Range("SB1,SB2"));
    RooAbsReal* nll_FULL = bkg->getCurrentPdf()->createNLL(*data);

    double val_SB   = nll_SB->getVal();
    double val_FULL = nll_FULL->getVal();

    std::cout 
        << "[DEBUG] " << bkg->getCurrentPdf()->GetName()
        << "  NLL_SB="   << val_SB
        << "  NLL_FULL=" << val_FULL
        << "  SR_contrib=" << (val_FULL - val_SB)
        << std::endl;
   
		// Add the penalty

		minNll=val_SB+bkg->getCorrection();

		if (!silent) {
			/*
			std::cout << "After Minimization ------------------  " <<std::endl;
			std::cout << bkg->getCurrentPdf()->GetName() << " " << minNll <<std::endl;
			bkg->Print("v");
			bkg->getCurrentPdf()->getParameters(*data)->Print("V");
			std::cout << " ------------------------------------  " << std::endl;
	
			params->Print("V");
			*/
			std::cout << "[INFO] AFTER FITTING" << std::endl;
			std::cout << "[INFO] Function was " << bkg->getCurrentPdf()->GetName() <<std::endl;
			std::cout << "[INFO] Correction Applied is " << bkg->getCorrection() <<std::endl;
			std::cout << "[INFO] NLL + c = " <<  minNll << std::endl;
			std::cout << "-----------------------" << std::endl;
		}
			
		if (minNll < global_minNll){
        		global_minNll = minNll;
			snap.assignValueOnly(*params);
        		best_index=id;
		}
	}
    	cat->setIndex(best_index);
	params->assignValueOnly(snap);
	
	if (!silent) {
		std::cout << "[INFO] Best fit Function -- " << bkg->getCurrentPdf()->GetName() << " " << cat->getIndex() <<std::endl;
		//bkg->getCurrentPdf()->getParameters(*data)->Print("v");
	}
 
  std::cout << "PDF = " << bkg->getCurrentPdf()->GetName()
          << "  NLL = " << global_minNll  - bkg->getCorrection()
          << "  correction = " << bkg->getCorrection()
          << "  penalized = " << global_minNll  
          << std::endl;   
 
	return best_index;
}

int main(int argc, char* argv[]){
 
  setTDRStyle();
  writeExtraText = true;       // if extra text
  extraText  = "Preliminary";  // default extra text is "Preliminary"
  lumi_8TeV  = "19.1 fb^{-1}"; // default is "19.7 fb^{-1}"
  lumi_7TeV  = "4.9 fb^{-1}";  // default is "5.1 fb^{-1}"
  lumi_sqrtS = "13 TeV";       // used with iPeriod = 0, e.g. for simulation-only plots (default is an empty string)
  string year_ = "2016";
  //int year_ = 2017;

  string fileName;
  int ncats;
  int singleCategory;
  int catOffset;
  string datfile;
  string outDir;
  string outfilename;
  bool is2011=false;
  bool verbose=false;
  bool saveMultiPdf=false;
  bool fitForToy=false;
  int isFlashgg_ =1;
  string flashggCatsStr_;
  vector<string> flashggCats_;
  bool isData_ =0;
  int nBinsPerGeV;
  string transfer2OrderMapStr;

  po::options_description desc("Allowed options");
  desc.add_options()
    ("help,h",                                                                                  "Show help")
    ("infilename,i", po::value<string>(&fileName),                                              "In file name")
    ("ncats,c", po::value<int>(&ncats)->default_value(5),                                       "Number of categories")
    ("singleCat", po::value<int>(&singleCategory)->default_value(-1),                           "Run A single Category")
    ("datfile,d", po::value<string>(&datfile)->default_value("dat/fTest.dat"),                  "Right results to datfile for BiasStudy")
    ("outDir,D", po::value<string>(&outDir)->default_value("plots/fTest"),                      "Out directory for plots")
    ("saveMultiPdf", po::value<string>(&outfilename),         					"Save a MultiPdf model with the appropriate pdfs")
    ("runFtestCheckWithToys", 									"When running the F-test, use toys to calculate pvals (and make plots) ")
    ("is2011",                                                                                  "Run 2011 config")
    ("is2012",                                                                                  "Run 2012 config")
    ("unblind",  									        "Dont blind plots")
    ("isFlashgg",  po::value<int>(&isFlashgg_)->default_value(1),  								    	        "Use Flashgg output ")
    ("isData",  po::value<bool>(&isData_)->default_value(0),  								    	        "Use Data not MC ")
		("flashggCats,f", po::value<string>(&flashggCatsStr_)->default_value("UntaggedTag_0,UntaggedTag_1,UntaggedTag_2,UntaggedTag_3,UntaggedTag_4,VBFTag_0,VBFTag_1,VBFTag_2,TTHHadronicTag,TTHLeptonicTag,VHHadronicTag,VHTightTag,VHLooseTag,VHEtTag"),       "Flashgg category names to consider")
    ("year", po::value<string>(&year_)->default_value("2016"),       "Dataset year")
    ("catOffset", po::value<int>(&catOffset)->default_value(0),       "Category numbering scheme offset")
    ("nBinsPerGeV", po::value<int>(&nBinsPerGeV)->default_value(4),              "Number of bins per GeV")
    ("minOrder", po::value<int>(&minOrderDefault)->default_value(minOrderDefault),      "Fallback minimum order for categories not listed in minOrderByCat (0 or 1 = no lower bound)")
    ("transfer2Order", po::value<int>(&transfer2OrderDefault)->default_value(transfer2OrderDefault),  "Default transfer2 order for the DYTheory families (per-category overrides via --transfer2OrderMap)")
    ("transfer2OrderMap", po::value<string>(&transfer2OrderMapStr)->default_value(""), "Per-category transfer2 orders for the DYTheory families, e.g. ggHcat1:3,ggHcat2:4")
    ("sumRule", po::value<bool>(&useSumRule)->default_value(useSumRule),  "Impose the transfer2 sum rule sum_c w_c a_i^c = 0 across the categories of a group (removes the transfer1/transfer2 degeneracy)")
    ("sumRuleGroups", po::value<string>(&sumRuleGroups)->default_value(sumRuleGroups), "Groups the sum rule is applied to: comma separated ggH,VBF or 'all'")
    ("sumRuleWeights", po::value<string>(&sumRuleWeightMode)->default_value(sumRuleWeightMode), "Weights of the sum rule: 'yield' (sideband yield, default) or 'equal'")
    ("n2ExpStarts", po::value<int>(&n2ExpStartPoints)->default_value(n2ExpStartPoints),  "Number of monotonically falling starting points tried for the 2Exp fit (best NLL is kept)")
    ("expTransfer1", "Use exp(Bernstein) for the shared transfer1 instead of the default linear Bernstein form")
    ("floatPublicCore", "Leave the public (group-shared) core parameters floating in the workspace instead of freezing them after the all-category pre-fit")
    ("perCatFamilies", "Use the six per-category ggH families (DYTheoryPow_lau/pow, DYTheoryExp_pow/lau, DYTheoryMod_lau/cheb) with INDEPENDENT per-category fits (no public parameters) but ONE pdf index shared by all categories of the group")
    ("publicT2", "Scheme C: like --perCatFamilies, but the transfer2 correction has the same order in every category and its leading coefficients are PUBLIC (one shared RooRealVar per family, so 2+6*2=14 free parameters per family)")
    ("publicT2Order", po::value<int>(&publicT2Order)->default_value(publicT2Order), "Transfer2 order used by --publicT2 (default 4)")
    ("publicT2Leading", po::value<int>(&publicT2Leading)->default_value(publicT2Leading), "Number of leading transfer2 coefficients shared by all categories with --publicT2 (default 2); ignored when --publicT2Mask is given")
    ("publicT2Mask", po::value<string>(&publicT2Mask)->default_value(""), "Public/private pattern of the transfer2 coefficients used by --publicT2, one character per coefficient in increasing order ('1' = shared by all categories, '0' = per category), e.g. 0110 for order 4")
    ("verbose,v",                                                                               "Run with more output")
    ("fitForToy", "Use alternative background functions for toy generation")
  ;
  po::variables_map vm;
  po::store(po::parse_command_line(argc,argv,desc),vm);
  po::notify(vm);
  if (vm.count("help")) { cout << desc << endl; exit(1); }
  if (vm.count("is2011")) is2011=true;
	if (vm.count("unblind")) BLIND=false;
  saveMultiPdf = vm.count("saveMultiPdf");

  if (vm.count("verbose")) verbose=true;
  if (vm.count("runFtestCheckWithToys")) runFtestCheckWithToys=true;
  if (vm.count("fitForToy")) fitForToy=true;
  if (vm.count("expTransfer1")) useExpTransfer1=true;
  if (vm.count("floatPublicCore")) freezePublicCoreParams=false;
  if (vm.count("perCatFamilies")) usePerCatFamilies=true;
  if (vm.count("publicT2")) usePublicT2=true;
  if (usePublicT2) usePerCatFamilies = true;   // scheme C is scheme B + public t2
  std::cout << "[INFO] per-category fits with a shared pdf index: "
            << (usePerCatFamilies ? "YES (no public parameters)" : "no")
            << std::endl;
  if (usePublicT2){
    const std::vector<bool> bits = publicT2MaskBits(publicT2Order);
    std::string pattern = "";
    for (std::size_t i = 0; i < bits.size(); ++i) pattern += (bits[i] ? "1" : "0");
    std::cout << "[INFO] scheme C: transfer2 order " << publicT2Order
              << " in every category, public pattern " << pattern << std::endl;
  }
  std::cout << "[INFO] shared transfer1: "
            << (useExpTransfer1 ? "exp(order-3 Bernstein)"
                                : "1 + order-3 Bernstein (linear)")
            << std::endl;
  std::cout << "[INFO] public core parameters in the workspace: "
            << (freezePublicCoreParams ? "frozen (constant)"
                                       : "floating")
            << std::endl;

  // Parse the optional per-category transfer2 orders ("cat:order,cat:order").
  if (!transfer2OrderMapStr.empty()){
    std::vector<std::string> items;
    split(items, transfer2OrderMapStr, boost::is_any_of(","));
    for (std::size_t i = 0; i < items.size(); ++i){
      std::vector<std::string> kv;
      split(kv, items[i], boost::is_any_of(":"));
      if (kv.size() == 2 && !kv[0].empty()){
        transfer2OrderByCat[kv[0]] = atoi(kv[1].c_str());
        std::cout << "[INFO] Requested transfer2 order " << transfer2OrderByCat[kv[0]]
                  << " for category " << kv[0] << std::endl;
      }
    }
  }

  if (!verbose) {
    RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);
    RooMsgService::instance().setSilentMode(true);
    gErrorIgnoreLevel=kWarning;
  }
	split(flashggCats_,flashggCatsStr_,boost::is_any_of(","));
  
	int startingCategory=0;
  if (singleCategory >-1){
	ncats=singleCategory+1;	
	startingCategory=singleCategory;
  }
	if (isFlashgg_==1){
	
	ncats= flashggCats_.size();

	}

  nBinsForMass = nBinsPerGeV*(mgg_high-mgg_low);

  //if(verbose) std::cout << "Using " << nBinsPerGeV << " bns per GeV" << std::endl;
  std::cout << "Using " << nBinsPerGeV << " bins per GeV" << std::endl;
  std::cout << "Using " << nBinsForMass << " total bins" << std::endl;

  if(verbose) std::cout << "[INFO] SaveMultiPdf? " << saveMultiPdf << std::endl;
  TFile *outputfile;
  RooWorkspace *outputws;

  if (saveMultiPdf){
	outputfile = new TFile(outfilename.c_str(),"RECREATE");
	outputws = new RooWorkspace(); outputws->SetName("multipdf");
  }

  system(Form("mkdir -p %s",outDir.c_str()));
  TFile *inFile = TFile::Open(fileName.c_str());
  RooWorkspace *inWS;
	if(isFlashgg_){
		if (isData_){
			inWS = (RooWorkspace*)inFile->Get("tagsDumper/cms_hgg_13TeV");
		} else {
			inWS = (RooWorkspace*)inFile->Get("cms_hgg_workspace");
		}
	} else {
		inWS = (RooWorkspace*)inFile->Get("cms_hgg_workspace");//FIXME
	}
	if (verbose) std::cout << "[INFO]  inWS open " << inWS << std::endl;
	if (saveMultiPdf){
		transferMacros(inFile,outputfile);

		RooRealVar *intL; 
		RooRealVar *sqrts;

		if (isFlashgg_){
			//intL  = (RooRealVar*)inWS->var("IntLumi");
			intL  = intLumi_;
			sqrts = (RooRealVar*)inWS->var("SqrtS");
			if (!sqrts){ sqrts = new RooRealVar("SqrtS","SqrtS",13); }
		std::cout << "[INFO] got intL and sqrts " << intL << ", " << sqrts << std::endl;


		} else {
			//intL  = (RooRealVar*)inWS->var("IntLumi");
			intL  = intLumi_;
			sqrts = (RooRealVar*)inWS->var("Sqrts");
		}
		outputws->import(*intL);
		outputws->import(*sqrts);
		std::cout << "[INFO] got intL and sqrts " << intL << ", " << sqrts << std::endl;
	}

	// fitForToy : the single toy-generation list (same for ggH and VBF)
	vector<string> functionClasses;
	// !fitForToy : the nominal background families.  They are not the same
	// for ggH and VBF, so two lists are defined and the right one is picked
	// per category in the loop below (see "VBFcat*" / "ggHcat*" selection).
	vector<string> functionClassesGGH;
	vector<string> functionClassesVBF;

  if (!fitForToy){

      initSharedCores();

      // ===========================================================
      // Nominal background models
      // ===========================================================

      // ---- ggH : the shared-parameter cores, each with every transfer2
      //            variant.  The list is derived from the sharedCoresGGH
      //            table so that adding or replacing a core needs no change
      //            here.
      //            With --perCatFamilies the original per-category list is
      //            used instead: no public parameters, only the pdf index is
      //            shared between the categories of the group.
      functionClassesGGH = usePerCatFamilies
          ? perCatFamiliesGGH()
          : sharedCoreMemberList(sharedCoresGGH);
      std::cout << "[INFO] ggH envelope members (" << functionClassesGGH.size()
                << ")" << (usePerCatFamilies ? " [per-category fits, shared index]" : "")
                << ":";
      for (std::size_t ifc = 0; ifc < functionClassesGGH.size(); ++ifc)
        std::cout << " " << functionClassesGGH[ifc];
      std::cout << std::endl;

      // ---- VBF : dytcheb, dytEpow, dytMlau, bern, 2pow ----
      functionClassesVBF.push_back("DYTheory_cheb");     // dytcheb
//      functionClassesVBF.push_back("DYTheoryExp_pow");   // dytEpow
      functionClassesVBF.push_back("DYTheoryMod_lau");   // dytMlau
      functionClassesVBF.push_back("Bernstein");         // bern
//      functionClassesVBF.push_back("DYTheory_lau");
      functionClassesVBF.push_back("DYTheory_pow");


//      functionClassesVBF.push_back("2PowerLaw");         // 2pow

      // Other families that are available but not used by default:
      //   DYTheory_bern / DYTheory_pow / DYTheory_lau / DYTheoryExp_cheb
      //   DYTheoryBern_{bern,cheb,pow,lau}
      //   DYTheoryPow_{cheb,pow,lau}
      //   DYTheoryFewz_{cheb,pow,lau}
      //   DYTheoryMod_{cheb,pow}
      //   DYTheoryFewzMod_{cheb,pow,lau}
      //   Exponential / PowerLaw (single) / Laurent / Chebychev
      

  } 
  else{ 

      // ===========================
      // toy generation models
      // ===========================

//      functionClasses.push_back("Bernstein");
      // Four group-wide truth families for ggH.
//      functionClasses.push_back("2Exp");
      // Run-2 style sum of two exponentials (f, a1, a2) -> pdf name *_2exp_old3
      functionClasses.push_back("2Exp_old");
      // same, but the first exponent can be a polynomial of degree 1..3;
      // the order (3..5) is chosen by the F-test -> *_2exp_new<order>
//      functionClasses.push_back("2Exp_new");
//      functionClasses.push_back("2PowerLaw");
      functionClasses.push_back("ModBreitWigner");
      functionClasses.push_back("BWZ_exp");
      functionClasses.push_back("DYTheoryFewz_cheb");
//      functionClasses.push_back("Exponential");

  }

	map<string,string> namingMap;
  namingMap.insert(pair<string,string>("Bernstein","bern"));
	namingMap.insert(pair<string,string>("Exponential","exp"));
////	namingMap.insert(pair<string,string>("PowerLaw","pow"));
	namingMap.insert(pair<string,string>("DYTheory_bern","dytbern"));
	namingMap.insert(pair<string,string>("DYTheory_cheb","dytcheb"));
	namingMap.insert(pair<string,string>("DYTheory_pow","dytpow"));
	namingMap.insert(pair<string,string>("DYTheory_lau","dytlau")); 
  namingMap.insert(pair<string,string>("DYTheoryBern_bern","dytBbern"));
	namingMap.insert(pair<string,string>("DYTheoryBern_cheb","dytBcheb"));
	namingMap.insert(pair<string,string>("DYTheoryBern_pow","dytBpow"));
	namingMap.insert(pair<string,string>("DYTheoryBern_lau","dytBlau"));
  namingMap.insert(pair<string,string>("DYTheoryExp_cheb","dytEcheb"));
	namingMap.insert(pair<string,string>("DYTheoryExp_pow","dytEpow"));
	namingMap.insert(pair<string,string>("DYTheoryExp_lau","dytElau"));
  namingMap.insert(pair<string,string>("DYTheoryPow_cheb","dytPcheb"));
	namingMap.insert(pair<string,string>("DYTheoryPow_pow","dytPpow"));
	namingMap.insert(pair<string,string>("DYTheoryPow_lau","dytPlau"));
  namingMap.insert(pair<string,string>("DYTheoryFewz_cheb","dytFcheb"));
	namingMap.insert(pair<string,string>("DYTheoryFewz_pow","dytFpow"));
	namingMap.insert(pair<string,string>("DYTheoryFewz_lau","dytFlau"));
  namingMap.insert(pair<string,string>("DYTheoryMod_cheb","dytMcheb"));
	namingMap.insert(pair<string,string>("DYTheoryMod_pow","dytMpow"));
	namingMap.insert(pair<string,string>("DYTheoryMod_lau","dytMlau"));
  namingMap.insert(pair<string,string>("DYTheoryFewzMod_cheb","dytFMcheb"));
	namingMap.insert(pair<string,string>("DYTheoryFewzMod_pow","dytFMpow"));
	namingMap.insert(pair<string,string>("DYTheoryFewzMod_lau","dytFMlau"));
  // cores with public parameters: <family>_<transfer2 variant>
  namingMap.insert(pair<string,string>("DYTheoryModPub_lau","dytMlauPub"));
  namingMap.insert(pair<string,string>("DYTheoryModPub_cheb","dytMchebPub"));
  namingMap.insert(pair<string,string>("2Exp_pub_lau","2expPubLau"));
  namingMap.insert(pair<string,string>("2Exp_pub_cheb","2expPubCheb"));
  namingMap.insert(pair<string,string>("mBW_pub_lau","mBWPubLau"));
  namingMap.insert(pair<string,string>("mBW_pub_cheb","mBWPubCheb"));
  namingMap.insert(pair<string,string>("DYTheoryPub_lau","dytPubLau"));
  namingMap.insert(pair<string,string>("DYTheoryPub_cheb","dytPubCheb"));
  namingMap.insert(pair<string,string>("ModBreitWigner","mBW"));
  namingMap.insert(pair<string,string>("BWZ_exp","bwzexp"));
  namingMap.insert(pair<string,string>("BWZ_gamma","bwzgam"));
  namingMap.insert(pair<string,string>("2Exp","2exp"));
  namingMap.insert(pair<string,string>("2Exp_old","2exp_old"));
  namingMap.insert(pair<string,string>("2Exp_new","2exp_new"));
  namingMap.insert(pair<string,string>("2PowerLaw","2pow"));

	// store results here

	FILE *resFile ;
	if  (singleCategory >-1) resFile = fopen(Form("%s/fTestResults_%s.txt",outDir.c_str(),flashggCats_[singleCategory].c_str()),"w");
	else resFile = fopen(Form("%s/fTestResults.txt",outDir.c_str()),"w");
	vector<map<string,int> > choices_vec;
	vector<map<string,std::vector<int> > > choices_envelope_vec;
	vector<map<string,RooAbsPdf*> > pdfs_vec;

	PdfModelBuilder pdfsModel;
	RooRealVar *mass = (RooRealVar*)inWS->var("CMS_hgg_mass");
//  mass->setRange(mgg_low,mgg_high);
  mass->setMin(mgg_low);
  mass->setMax(mgg_high);
  mass->setRange("SB1",mgg_low,SB1_high);
  mass->setRange("SB2",SB2_low,mgg_high);
  mass->setRange("FULL",mgg_low,mgg_high);
  mass->setRange("full",mgg_low,mgg_high);
	std:: cout << "[INFO] Got mass from ws " << mass << std::endl;
	pdfsModel.setObsVar(mass);
	double upperEnvThreshold = 0.05; // upper threshold on delta(chi2) to include function in envelope (looser than truth function)

	fprintf(resFile,"Truth Model & d.o.f & $\\Delta NLL_{N+1}$ & $p(\\chi^{2}>\\chi^{2}_{(N\\rightarrow N+1)})$ \\\\\n");
	fprintf(resFile,"\\hline\n");

	std::string ext = is2011 ? "7TeV" : "8TeV";
        if( isFlashgg_ ){
          if( year_ == "all" ){ ext = "13TeV"; }
          //else{ ext = "13TeV"; } //FIXME 
          else{ ext = Form("%s_13TeV",year_.c_str()); }
        }
	//if (isFlashgg_) ext = "13TeV";
        //FIXME trying to remove duplicated names for 2016+2017 combination
	//if (isFlashgg_) ext = Form("13TeV_%d",year_);

	// ==================================================================
	// Group-wide (all-category) simultaneous fit for the shared transfer1
	// ==================================================================
	// For every DYTheory family the three transfer1 Bernstein parameters are
	// shared by all categories of a group.  They are determined here, once,
	// by a simultaneous fit to all categories of the group: transfer1 is
	// common, transfer2 stays per category and is floated in the same fit.
	// The fitted transfer1 is then frozen, so the per-category loop below
	// simply re-uses the resulting pdf (with the transfer2 order requested
	// for each category) instead of running an independent per-category
	// F-test.  Non-DYTheory families are not touched.
	// ------------------------------------------------------------------
	mass->setBins(nBinsForMass);

	std::map<int, RooDataHist*> catDataHistMap;
	std::map<int, RooDataSet*>  catDataCutMap;
	std::map<int, std::string>  catNameMap;

	for (int cat = startingCategory; cat < ncats; ++cat){
	  if (isFlashgg_ && cat >= (int)flashggCats_.size()) continue;
	  const std::string cname = isFlashgg_ ? Form("%s", flashggCats_[cat].c_str())
	                                       : Form("cat%d", cat);
	  catNameMap[cat] = cname;

	  RooDataSet* dataFull = 0;
	  if (isData_) dataFull = (RooDataSet*)inWS->data(Form("Data_13TeV_%s", cname.c_str()));
	  else         dataFull = (RooDataSet*)inWS->data(Form("data_mass_%s", cname.c_str()));
	  if (!dataFull){
	    std::cout << "[ERROR] no dataset for category " << cname << std::endl;
	    continue;
	  }

	  RooDataSet* dataCut = (RooDataSet*)dataFull->reduce("(CMS_hgg_mass < 149.999999)");
	  catDataCutMap[cat] = dataCut;

	  const std::string hname =
	      isFlashgg_ ? Form("roohist_data_mass_%s", flashggCats_[cat].c_str())
	                 : Form("roohist_data_mass_cat%d", cat);
	  catDataHistMap[cat] = new RooDataHist(hname.c_str(), "data", *mass, *dataCut);
	}

	// Split the categories by group (ggH / VBF).
	std::map<std::string, std::vector<int> > catsByGroup;
	for (std::map<int,RooDataHist*>::iterator it = catDataHistMap.begin();
	     it != catDataHistMap.end(); ++it){
	  catsByGroup[groupOfCategory(catNameMap[it->first])].push_back(it->first);
	}

	// Bookkeeping for the transfer2 sum rule: the category names of every
	// group and the weight used for each of them (the sideband yield).
	for (std::map<std::string,std::vector<int> >::iterator git = catsByGroup.begin();
	     git != catsByGroup.end(); ++git){
	  std::vector<std::string>& names = sumRuleCats[git->first];
	  for (std::size_t ic = 0; ic < git->second.size(); ++ic){
	    const std::string cname = catNameMap[git->second[ic]];
	    names.push_back(cname);
	    RooAbsData* d = catDataHistMap[git->second[ic]];
	    sumRuleWeights[git->first][cname] = d ? d->sumEntries() : 1.0;
	  }
	  std::cout << "[INFO][SUMRULE] group " << git->first << " categories";
	  for (std::size_t ic = 0; ic < names.size(); ++ic)
	    std::cout << " " << names[ic]
	              << "(" << sumRuleWeights[git->first][names[ic]] << ")";
	  std::cout << std::endl;
	}

	// (category, family) -> globally fitted pdf
	std::map<int, std::map<std::string,RooAbsPdf*> > prefitDYpdfs;

	for (std::map<std::string,std::vector<int> >::iterator git = catsByGroup.begin();
	     git != catsByGroup.end(); ++git){
	  const std::string grp = git->first;
	  const std::vector<int>& cats = git->second;

	  // Scheme B (--perCatFamilies): nothing is shared between the categories
	  // except the pdf index, so every family is fitted independently inside
	  // each category by the F-test below and no all-category pre-fit runs.
	  // Scheme C (--publicT2): the leading transfer2 coefficients are shared,
	  // so a family is only defined by a SIMULTANEOUS fit to all categories.
	  // That joint fit is done here (all parameters of the family float: the
	  // public ones once, the private ones per category) and the resulting
	  // pdfs are added to the envelopes below without any per-category refit.
	  if (usePerCatFamilies){
	    if (!usePublicT2 || fitForToy){
	      std::cout << "[INFO][PERCAT] group " << grp
	                << " : per-category fits, no all-category pre-fit, shared pdf index only"
	                << std::endl;
	      continue;
	    }
	    if (grp != "ggH"){
	      std::cout << "[WARNING][PUBT2] scheme C is implemented for ggH only -- skipping group "
	                << grp << std::endl;
	      continue;
	    }

{
      const std::vector<bool> bits = publicT2MaskBits(publicT2Order);
      std::string pattern = "";
      for (std::size_t i = 0; i < bits.size(); ++i) pattern += (bits[i] ? "1" : "0");
      std::cout << "[INFO][PUBT2] group " << grp
                << " : simultaneous fit of every family to all " << cats.size()
                << " categories (order " << publicT2Order << ", public pattern "
                << pattern << ")" << std::endl;
    }

	    std::vector<std::string> cfams = perCatFamiliesGGH();
	    for (std::size_t ifam = 0; ifam < cfams.size(); ++ifam){
	      const std::string fam = cfams[ifam];
	      std::vector<RooAbsPdf*>  groupPdfs;
	      std::vector<RooAbsData*> groupData;

	      for (std::size_t ic = 0; ic < cats.size(); ++ic){
	        const int cat = cats[ic];
	        const std::string cname = catNameMap[cat];
	        RooAbsPdf* pdf = getPdf(pdfsModel, fam, publicT2Order,
	                                Form("prefit_pdf_%d_%s", (cat+catOffset), ext.c_str()),
	                                cname);
	        if (!pdf){
	          std::cout << "[ERROR][PUBT2] could not build " << fam << " for "
	                    << cname << std::endl;
	          continue;
	        }
	        groupPdfs.push_back(pdf);
	        groupData.push_back(catDataHistMap[cat]);
	        prefitDYpdfs[cat][fam] = pdf;
	      }
	      if (groupPdfs.empty()) continue;

	      double jointNll = 0.;
	      const int st = runGlobalFit(groupPdfs, groupData, &jointNll, 2);
	      std::cout << "[INFO][PUBT2] " << grp << " " << fam << " : simultaneous fit of "
	                << groupPdfs.size() << " categories, status " << st
	                << ", NLL = " << jointNll << std::endl;

	      std::vector<RooRealVar*>& pub = publicT2PublicCache[grp + "::" + fam];
	      std::vector<double>& vals = publicT2JointValues[grp + "::" + fam];
	      vals.clear();
	      std::cout << "[INFO][PUBT2] " << fam << " public coefficients =";
	      for (std::size_t ip = 0; ip < pub.size(); ++ip){
	        vals.push_back(pub[ip]->getVal());
	        std::cout << " " << pub[ip]->getVal();
	      }
	      std::cout << std::endl;
	    }
	    continue;
	  }

	  // Same family-list selection as in the per-category loop below.
	  std::vector<std::string> fams;
	  if (fitForToy)          fams = functionClasses;
	  else if (grp == "VBF")  fams = functionClassesVBF;
	  else                    fams = functionClassesGGH;

	  for (std::size_t ifam = 0; ifam < fams.size(); ++ifam){
	    const std::string fam = fams[ifam];
	    // Toy-generation (--fitForToy) models must stay exactly as before:
	    // no shared transfer1, i.e. no all-category simultaneous fit.
	    // Non-DYTheory families always keep the old per-category F-test, and the
	    // public-parameter cores are handled by the dedicated block below (their
	    // names start with DYTheory but they are not built by getPdf()).
	    if (fitForToy || !isDYTheoryFamily(fam)) continue;
	    if (isSharedCoreMember(grp, fam)) continue;

	    std::vector<RooRealVar*> bparams = getTransfer1Params(grp, fam);
	    std::vector<RooAbsPdf*>  groupPdfs;
	    std::vector<RooAbsData*> groupData;

	    for (std::size_t ic = 0; ic < cats.size(); ++ic){
	      const int cat = cats[ic];
	      const std::string cname = catNameMap[cat];
	      const int order = getTransfer2OrderForCategory(cname);

	      RooAbsPdf* base = getPdf(pdfsModel, fam, order,
	                               Form("prefit_pdf_%d_%s", (cat+catOffset), ext.c_str()),
	                               cname);
	      if (!base){
	        std::cout << "[WARNING] could not build " << fam << " (transfer2 order "
	                  << order << ") for " << cname << std::endl;
	        continue;
	      }

	      RooAbsPdf* wrapped =
	          addTransfer1Factor(base, Form("%s_t1", base->GetName()), mass, bparams);

	      groupPdfs.push_back(wrapped);
	      groupData.push_back(catDataHistMap[cat]);
	      prefitDYpdfs[cat][fam] = wrapped;
	    }

	    if (groupPdfs.empty()) continue;

	    double globalNll = 0.;
	    const int gstat = runGlobalFit(groupPdfs, groupData, &globalNll, 2);

	    std::cout << "[INFO][GLOBAL] group " << grp << " family " << fam
	              << " : simultaneous fit to " << groupPdfs.size()
	              << " categories, status " << gstat
	              << ", NLL = " << globalNll << std::endl;
	    std::cout << "[INFO][GLOBAL] " << grp << " " << fam << " transfer1 =";
	    for (std::size_t ib = 0; ib < bparams.size(); ++ib)
	      std::cout << " " << bparams[ib]->getVal();
	    std::cout << std::endl;

	    // Freeze transfer1 at the globally fitted values: the per-category
	    // pdfs share these objects, so they must not move in the
	    // per-category refits performed later (getBestFitFunction).
	    for (std::size_t ib = 0; ib < bparams.size(); ++ib)
	      bparams[ib]->setConstant(true);
	  }

	  // ------------------------------------------------------------------
	  // Shared-parameter cores (data driven, see the table at the top of
	  // this file).  Every core is combined with each transfer2 variant and
	  // the resulting envelope member is fitted simultaneously to all the
	  // categories of the group, which is what makes the core parameters
	  // "public".
	  // ------------------------------------------------------------------
	  const std::vector<SharedCoreSpec>& scores = sharedCoresForGroup(grp);
	  for (std::size_t icore = 0; icore < scores.size(); ++icore){
	    const SharedCoreSpec& spec = scores[icore];

	    for (int ivar = 0; ivar < nSharedT2Variants; ++ivar){
	      const std::string variant  = sharedT2Variants[ivar];
	      const std::string memberId = sharedMemberId(spec, ivar);

	      // Base object shared by every category of the group.  One instance
	      // per envelope member, so the very same RooRealVar objects show up
	      // in all categories of the group (the public parameters) while the
	      // members themselves stay independent of each other.
	      RooAbsPdf* sharedBase = 0;
	      std::vector<RooRealVar*> corePars;
	      if (!spec.perCategoryBase){
	        sharedBase = buildSharedCoreBase(pdfsModel, spec, grp, variant);
	        if (!sharedBase){
	          std::cout << "[WARNING] could not build the shared core " << memberId
	                    << " for group " << grp << " -- skipping" << std::endl;
	          continue;
	        }
	        corePars = coreFloatParams(sharedBase, mass);
	        std::cout << "[INFO][GLOBAL] group " << grp << " member " << memberId
	                  << " core " << sharedCoreLabel(spec) << ": "
	                  << corePars.size() << " public parameter(s)";
	        for (std::size_t ip = 0; ip < corePars.size(); ++ip)
	          std::cout << " " << corePars[ip]->GetName();
	        std::cout << std::endl;
	      }

	      std::vector<RooRealVar*> bparams;
	      if (spec.withTransfer1) bparams = getTransfer1Params(grp, memberId);

	      // The core's own parameters float during this simultaneous fit.
	      setCoreParamsConstant(sharedBase, mass, false);

	      std::vector<RooAbsPdf*>  groupPdfs;
	      std::vector<RooAbsData*> groupData;

	      for (std::size_t ic = 0; ic < cats.size(); ++ic){
	        const int cat = cats[ic];
	        const std::string cname = catNameMap[cat];
	        const int order = getTransfer2OrderForCategory(cname);

	        RooAbsPdf* pdf = 0;
	        if (spec.perCategoryBase){
	          // RooDYCoreMod is per category, and the builder already adds
	          // that category's transfer2 factor; only transfer1 is left.
	          pdf = pdfsModel.getDYTheoryModPub(
	              Form("prefit_pdf_%d_%s_%s", (cat+catOffset), ext.c_str(),
	                   memberId.c_str()), variant, order, cname);
	        } else {
	          std::vector<RooRealVar*> t2 =
	              getGenericT2Params(grp, memberId, order, cname);
	          pdf = addTransfer2Factor(
	              sharedBase,
	              Form("prefit_pdf_%d_%s_%s_t2", (cat+catOffset), ext.c_str(),
	                   memberId.c_str()),
	              mass, t2, variant);
	        }
	        if (!pdf){
	          std::cout << "[WARNING] could not build " << memberId
	                    << " for " << cname << std::endl;
	          continue;
	        }

	        if (spec.withTransfer1)
	          pdf = addTransfer1Factor(pdf, Form("%s_t1", pdf->GetName()),
	                                   mass, bparams);

	        groupPdfs.push_back(pdf);
	        groupData.push_back(catDataHistMap[cat]);
	        prefitDYpdfs[cat][memberId] = pdf;
	      }

	      if (groupPdfs.empty()) continue;

	      double globalNll = 0.;
	      const int gstat = runGlobalFit(groupPdfs, groupData, &globalNll, 2);

	      std::cout << "[INFO][GLOBAL] group " << grp << " member " << memberId
	                << " : simultaneous fit to " << groupPdfs.size()
	                << " categories, status " << gstat
	                << ", NLL = " << globalNll << std::endl;
	      if (spec.withTransfer1){
	        std::cout << "[INFO][GLOBAL] " << grp << " " << memberId
	                  << " transfer1 =";
	        for (std::size_t ib = 0; ib < bparams.size(); ++ib)
	          std::cout << " " << bparams[ib]->getVal();
	        std::cout << std::endl;
	      }

	      // Everything that is public gets frozen at the simultaneous-fit
	      // values for the per-category refits done later.
	      for (std::size_t ib = 0; ib < bparams.size(); ++ib)
	        bparams[ib]->setConstant(true);
	      if (!corePars.empty()){
	        std::cout << "[INFO][GLOBAL] " << grp << " " << memberId
	                  << " public core parameters =" << std::endl;
	        for (std::size_t ip = 0; ip < corePars.size(); ++ip)
	          std::cout << "    " << corePars[ip]->GetName() << " = "
	                    << corePars[ip]->getVal() << " +/- "
	                    << corePars[ip]->getError() << std::endl;
	      }
	      setCoreParamsConstant(sharedBase, mass, true);

	      // Remember every public parameter so that it can be released again
	      // just before the model is written into the workspace
	      // (--floatPublicCore).
	      for (std::size_t ib = 0; ib < bparams.size(); ++ib)
	        publicCoreParams.push_back(bparams[ib]);
	      for (std::size_t ip = 0; ip < corePars.size(); ++ip)
	        publicCoreParams.push_back(corePars[ip]);
	    }
	  }
	}

	for (int cat=startingCategory; cat<ncats; cat++){
    std::cout << "Cat: " << cat << "| Starting Cat: " << startingCategory << " | nCats: " << ncats << std::endl;
		map<string,int> choices;
		map<string,std::vector<int> > choices_envelope;
		map<string,RooAbsPdf*> pdfs;
		map<string,RooAbsPdf*> allPdfs;
		string catname;
		if (isFlashgg_){
			catname = Form("%s",flashggCats_[cat].c_str());
		} else {
			catname = Form("cat%d",cat);
		}

		// Sum rule: during the fits of this category the coefficients of the
		// other categories of the group stay at their simultaneous-fit values,
		// otherwise they are unconstrained and the per-category fit diverges.
		// They are released again just before the model is written out.
		holdOtherCategoriesTransfer2(catname, true);

		// ------------------------------------------------------------------
		// Select the background family set for this category.
		// A category whose name contains "vbf" (case insensitive, e.g.
		// VBFcat3) uses the VBF families, every other category uses the ggH
		// families.  With --fitForToy both use the single toy-generation list.
		// ------------------------------------------------------------------
		std::string catNameLower;
		catNameLower.reserve(catname.size());
		for (std::size_t ich = 0; ich < catname.size(); ++ich){
		  catNameLower.push_back(static_cast<char>(
		      std::tolower(static_cast<unsigned char>(catname[ich]))));
		}

		const bool isVBFCategory = (catNameLower.find("vbf") != std::string::npos);

		vector<string> functionClassesForCat;
		if (fitForToy){
		  functionClassesForCat = functionClasses;

		  // Categories with too few events to constrain the six parameters of the
		  // 2Exp model use the plain exponential instead, so the fit does not
		  // wander into pathological shapes.  The list of such categories is
		  // catsUsingExponentialInsteadOf2Exp (top of this file); every other
		  // category keeps the nominal toy-generation list.
		  if (usesExponentialInsteadOf2Exp(catname)){
		    bool replaced = false;
		    for (std::size_t ifc = 0; ifc < functionClassesForCat.size(); ++ifc){
		      if (functionClassesForCat[ifc] == "2Exp"){
		        functionClassesForCat[ifc] = "Exponential";
		        replaced = true;
		      }
		    }
		    if (replaced){
		      std::cout << "[INFO] " << catname
		                << ": too few events for the 2Exp model -- using Exponential instead"
		                << std::endl;
		    }
		  }
		} else if (isVBFCategory){
		  functionClassesForCat = functionClassesVBF;
		} else {
		  functionClassesForCat = functionClassesGGH;
		}

		std::cout << "[INFO] Category " << catname << " treated as "
		          << (isVBFCategory ? "VBF" : "ggH")
		          << " -- background families (" << functionClassesForCat.size() << "):";
		for (std::size_t ifc = 0; ifc < functionClassesForCat.size(); ++ifc){
		  std::cout << " " << functionClassesForCat[ifc];
		}
		std::cout << std::endl;

		// Minimum order requested for this category (0 if not listed -> no bound).
		// The lower bound is only meant for the nominal background functions
		// (the !fitForToy list).  When running with --fitForToy the
		// toy-generation functions must stay completely untouched, so the bound
		// is disabled (0) for them and the loop below is the plain F-test again.
		// Scheme C additionally forces the same transfer2 order everywhere, so
		// that the public leading coefficients are the same objects in all cats.
		int catMinOrder = fitForToy ? 0 : getMinOrderForCategory(catname);
		if (usePublicT2 && !fitForToy && !isVBFCategory)
		  catMinOrder = std::max(catMinOrder, publicT2Order);
		if (fitForToy){
		  std::cout << "[INFO] Running toy-generation functions -- per-category minimum"
		            << " order disabled for category " << catname << std::endl;
		}

		// The binned data for every category was built once, before the
		// category loop: it is needed by the all-category transfer1 fit.
		RooDataSet* dataCut = catDataCutMap.count(cat) ? catDataCutMap[cat] : 0;
		RooAbsData* data    = catDataHistMap.count(cat) ? catDataHistMap[cat] : 0;
		if (!data || !dataCut){
		  std::cout << "[ERROR] no binned data for category " << catname
		            << " -- skipping" << std::endl;
		  continue;
		}

		RooArgList storedPdfs("store");

		fprintf(resFile,"\\multicolumn{4}{|c|}{\\textbf{Category %d}} \\\\\n",cat);
		fprintf(resFile,"\\hline\n");

		double MinimimNLLSoFar=1e10;
		int simplebestFitPdfIndex = 0;

		// Standard F-Test to find the truth functions
		for (vector<string>::iterator funcType=functionClassesForCat.begin(); 
				funcType!=functionClassesForCat.end(); funcType++){

			// ------------------------------------------------------------------
			// Shared-parameter cores: the simultaneous (all-category) fit of
			// this core was already performed before this loop.  Here we only
			// re-use the corresponding pdf (its public parameters are frozen)
			// and add it to the envelope, exactly like a DYTheory family.  No
			// per-category F-test is run.
			// ------------------------------------------------------------------
			// Scheme C (--publicT2) takes the same path: its family pdfs come
			// from the simultaneous fit to all categories done above.
			if (!fitForToy && (!usePerCatFamilies || usePublicT2) &&
			    (isDYTheoryFamily(*funcType) ||
			     isSharedCoreMember(isVBFCategory ? "VBF" : "ggH",
			                        *funcType))){
			  if (!prefitDYpdfs.count(cat) || !prefitDYpdfs[cat].count(*funcType)){
			    std::cout << "[WARNING] no global transfer1 result for " << *funcType
			              << " in " << catname << " -- skipping" << std::endl;
			    continue;
			  }

			  RooAbsPdf* bkgPdf = prefitDYpdfs[cat][*funcType];
			  const int order = usePublicT2 ? publicT2Order
			                                : getTransfer2OrderForCategory(catname);

			  choices.insert(pair<string,int>(*funcType, order));
			  pdfs.insert(pair<string,RooAbsPdf*>(Form("%s%d", funcType->c_str(), order), bkgPdf));

			  fprintf(resFile,"%15s & %d & %5.2f & %5.2f \\\\\n",
			          funcType->c_str(), order, 0.0, 1.0);

			  double gofProb = 0;
			  plot(mass, bkgPdf, data,
			       Form("%s/%s%d_%s.pdf", outDir.c_str(), funcType->c_str(), order, catname.c_str()),
			       flashggCats_, 0, &gofProb);

			  if (saveMultiPdf){
			    std::vector<int> pdforders;

			    RooAbsReal* nllThis = bkgPdf->createNLL(*data, RooFit::Range("SB1,SB2"));
			    double myNll = 2.*nllThis->getVal();
			    delete nllThis;

if (usePerCatFamilies && gofProb <= 0.05){
                              std::cout << "[WARNING][PUBT2] " << bkgPdf->GetName()
                                        << " in " << catname << " has GOF " << gofProb
                                        << " < 0.05 but is kept in the envelope anyway "
                                           "(shared pdf index)" << std::endl;
                            }

                            if (gofProb > 0.05 || usePerCatFamilies || fitForToy){
			      std::cout << "[INFO] Adding global-transfer1 function to envelope: "
			                << bkgPdf->GetName() << "  GOF = " << gofProb << std::endl;

			      allPdfs.insert(pair<string,RooAbsPdf*>(
			          Form("%s%d", funcType->c_str(), order), bkgPdf));
			      storedPdfs.add(*bkgPdf);
			      pdforders.push_back(order);

			      if (myNll + bkgPdf->getVariables()->getSize() < MinimimNLLSoFar){
			        simplebestFitPdfIndex = storedPdfs.getSize()-1;
			        MinimimNLLSoFar = myNll + bkgPdf->getVariables()->getSize();
			      }
			    } else {
			      std::cout << "[INFO] Reject global-transfer1 function: "
			                << bkgPdf->GetName() << "  GOF = " << gofProb << std::endl;
			    }

			    choices_envelope.insert(
			        pair<string,std::vector<int> >(*funcType, pdforders));
			  }

			  continue;
			}

/////////////////////////////////////////////////////////////////////////////  
        if (*funcType == "ModBreitWigner" || *funcType == "BWZ_gamma" || *funcType == "2Exp" || *funcType == "2Exp_old" || *funcType == "2PowerLaw") {
          std::vector<int> pdforders;  // pdforders
          int fixedOrder = 0;
          if (*funcType == "ModBreitWigner"){
              fixedOrder = 3;
          }
          if (*funcType == "BWZ_gamma"){
              fixedOrder = 2;
          }
          if (*funcType == "2Exp" || *funcType == "2PowerLaw"){
              fixedOrder = 6;
          }
          if (*funcType == "2Exp_old"){
              fixedOrder = 3;
          }
          
    
          RooAbsPdf *bkgPdf = getPdf(pdfsModel, *funcType, fixedOrder, 
                      Form("env_pdf_%d_%s", (cat+catOffset), ext.c_str()), catname);
    
          
              int fitStatus = 0;
              double thisNll = 0;
              runFitForModel(pdfsModel, *funcType, bkgPdf, data, &thisNll, &fitStatus, 3);
              
       /////////////////////////////////////////// 
              // output (no ftest)
              fprintf(resFile, "%15s & %d & %5.2f & %5.2f \\\\\n", 
                      funcType->c_str(), fixedOrder, 0.0, 1.0);
        
              // store result
              choices.insert({*funcType, fixedOrder});  // order seen as 0
              pdfs.insert({Form("%s%d", funcType->c_str(), fixedOrder), bkgPdf});  // name like "ModBreitWigner0"
              
              // visualization
        
              double gofProb = 0;
              plot(mass, bkgPdf, data, 
              Form("%s/%s%d_%s.pdf", outDir.c_str(), funcType->c_str(), fixedOrder, catname.c_str()),
              flashggCats_, fitStatus, &gofProb);
              
       /////////////////////////////////////////// 
       
              // add
if (saveMultiPdf) {

    if (gofProb > 0.05 || fitForToy) {

        std::cout
            << "[INFO] Adding fixed-order function to envelope : "
            << bkgPdf->GetName()
            << "  GOF = " << gofProb
            << std::endl;

        allPdfs.insert(
            pair<string,RooAbsPdf*>(
                Form("%s%d",
                     funcType->c_str(),
                     fixedOrder),
                bkgPdf));

        storedPdfs.add(*bkgPdf);

        pdforders.push_back(fixedOrder);

        double myNll = 2.*thisNll;

        if (myNll + bkgPdf->getVariables()->getSize()
                < MinimimNLLSoFar){

            simplebestFitPdfIndex =
                storedPdfs.getSize()-1;

            MinimimNLLSoFar =
                myNll +
                bkgPdf->getVariables()->getSize();
        }

    } else {

        std::cout
            << "[INFO] Reject fixed-order function : "
            << bkgPdf->GetName()
            << "  GOF = " << gofProb
            << std::endl;
    }

    choices_envelope.insert(
        pair<string,std::vector<int>>(
            *funcType,
            pdforders));

}


              pdforders.push_back(fixedOrder);
        
              // renew pdf index
              double myNll = 2 * thisNll;
              if ((myNll + bkgPdf->getVariables()->getSize()) < MinimimNLLSoFar) {
//                  simplebestFitPdfIndex = storedPdfs.getSize()-1;
                  MinimimNLLSoFar = myNll + bkgPdf->getVariables()->getSize();
              }
        
              std::cout << "[FORCE] Added fixordered functions to envelope (order=" << fixedOrder << ")\n";
        
              // add debug
              std::cout << "[DEBUG] Stored PDFs count: " << storedPdfs.getSize() << std::endl;
              std::cout << "[DEBUG] Current PDFs: ";
              storedPdfs.Print();
          
    
          // solve conflict
//          if (outputws->obj("roohist_data_mass_NOTAG")) {
//            outputws->removeSet("roohist_data_mass_NOTAG"); 
//            std::cout << "[FIX] Removed duplicate dataset\n";
//          }
    
          continue;  // skip higher order
      }
/////////////////////////////////////////////////////////////////////////////

			double thisNll=0.; double prevNll=0.; double chi2=0.; double prob=0.; 
			int order=1; int prev_order=0; int cache_order=0;

			RooAbsPdf *prev_pdf=NULL;
			RooAbsPdf *cache_pdf=NULL;
			std::vector<int> pdforders;

			// Keeps every pdf that was actually built and fitted, keyed by order.
			// Used to promote the final order up to the category lower bound.
			std::map<int,RooAbsPdf*> fittedPdfs;

			int counter =0;
			//	while (prob<0.05){
			// The F-test may stop below catMinOrder.  Keep running at least until
			// order == catMinOrder so that this order has been fitted and can be
			// used as the final answer.  For catMinOrder <= 1 this is a no-op and
			// the behaviour without this feature is preserved.
      while ((prob<0.05 || order <= catMinOrder) && order < 8){ // FIXME: test up to fifth order
        RooAbsPdf *bkgPdf = getPdf(pdfsModel,*funcType,order,Form("ftest_pdf_%d_%s",(cat+catOffset),ext.c_str()),catname);
				if (!bkgPdf){
					// assume this order is not allowed
					order++;
				}
				else {

					//RooFitResult *fitRes = bkgPdf->fitTo(*data,Save(true),RooFit::Minimizer("Minuit2","minimize"));
					int fitStatus = 0;
					//thisNll = fitRes->minNll();
        bkgPdf->Print();
					runFitForModel(pdfsModel, *funcType, bkgPdf, data, &thisNll, &fitStatus, /*max iterations*/3);//bkgPdf->fitTo(*data,Save(true),RooFit::Minimizer("Minuit2","minimize"));
					if (fitStatus!=0) std::cout << "[WARNING] Warning -- Fit status for " << bkgPdf->GetName() << " at " << fitStatus <<std::endl;

					fittedPdfs[order]=bkgPdf;

					chi2 = 2.*(prevNll-thisNll);
					if (chi2<0. && order>1) chi2=0.;
					if (prev_pdf!=NULL){
						prob = getProbabilityFtest(chi2,order-prev_order,prev_pdf,bkgPdf,mass,data
								,Form("%s/Ftest_from_%s%d_cat%d.pdf",outDir.c_str(),funcType->c_str(),order,(cat+catOffset)));
						std::cout << "[INFO]  F-test Prob(chi2>chi2(data)) == " << prob << std::endl;
					} else {
						prob = 0;
					}
					double gofProb=0;
					// otherwise we get it later ...
					if (!saveMultiPdf) plot(mass,bkgPdf,data,Form("%s/%s%d_%s.pdf",outDir.c_str(),funcType->c_str(),order,catname.c_str()),flashggCats_,fitStatus,&gofProb);
					cout << "[INFO]\t " << *funcType << " " << order << " " << prevNll << " " << thisNll << " " << chi2 << " " << prob << endl;
					//fprintf(resFile,"%15s && %d && %10.2f && %10.2f && %10.2f \\\\\n",funcType->c_str(),order,thisNll,chi2,prob);
					prevNll=thisNll;
					cache_order=prev_order;
					cache_pdf=prev_pdf;
					prev_order=order;
					prev_pdf=bkgPdf;
					order++;
				}
				counter++;
			}

			// ------------------------------------------------------------------
			// Enforce the category lower bound on the selected order.
			// If the F-test stopped below catMinOrder, promote the final function
			// to order catMinOrder (that pdf has already been built and fitted
			// during the loop above), keeping cache_order / cache_pdf consistent:
			// cache_pdf is always the pdf of order cache_order.
			// catMinOrder <= 1 leaves everything as it was without this feature.
			// ------------------------------------------------------------------
			if (catMinOrder > 1 && cache_order < catMinOrder){
				std::map<int,RooAbsPdf*>::iterator itMin = fittedPdfs.find(catMinOrder);
				if (itMin != fittedPdfs.end() && itMin->second){
					std::cout << "[INFO] F-test selected order " << cache_order
					          << " for " << *funcType << " in " << catname
					          << " -- raising it to the category lower bound "
					          << catMinOrder << std::endl;
					cache_order = catMinOrder;
					cache_pdf   = itMin->second;
				} else {
					std::cout << "[WARNING] Requested lower bound order " << catMinOrder
					          << " for " << *funcType << " in " << catname
					          << " is not available, keeping order " << cache_order << std::endl;
				}
			}

			std::cout << "[INFO] " << *funcType << " in " << catname
			          << " : F-test order before envelope overrides = " << cache_order
			          << " (category minimum = " << catMinOrder << ")" << std::endl;

			fprintf(resFile,"%15s & %d & %5.2f & %5.2f \\\\\n",funcType->c_str(),cache_order+1,chi2,prob);
			choices.insert(pair<string,int>(*funcType,cache_order));
			pdfs.insert(pair<string,RooAbsPdf*>(Form("%s%d",funcType->c_str(),cache_order),cache_pdf));

			int truthOrder = cache_order;
            if (fitForToy) {
                if (*funcType == "2Exp_old" || *funcType == "ModBreitWigner") truthOrder = 3;
                else if (*funcType == "BWZ_exp" || *funcType == "DYTheoryFewz_cheb") truthOrder = 1;
            }
            if (fitForToy) std::cout << "[truth] " << catname << " " << *funcType << " order " << truthOrder << std::endl;

			// Now run loop to determine functions inside envelope
			if (saveMultiPdf){
				chi2=0.;
				thisNll=0.;
				prevNll=0.;
				prob=0.;
				order=1;
				prev_order=0;
				cache_order=0;
				std::cout << "[INFO] Determining Envelope Functions for Family " << *funcType << ", cat " << cat << std::endl;
				std::cout << "[INFO] Upper end Threshold for highest order function " << upperEnvThreshold <<std::endl;
        
/*

        if (*funcType == "ModBreitWigner" || *funcType == "BWZ_gamma" || *funcType == "2Exp" || *funcType == "2PowerLaw") {
        
int fixedOrder = 0;

if (*funcType=="ModBreitWigner")
    fixedOrder = 3;
else if (*funcType=="BWZ_gamma")
    fixedOrder = 2;
else
    fixedOrder = 6;

RooAbsPdf *bkgPdf =
    getPdf(pdfsModel,
           *funcType,
           fixedOrder,
           Form("env_pdf_%d_%s",(cat+catOffset),ext.c_str()));
        
    RooAbsPdf *bkgPdf = getPdf(pdfsModel,*funcType,fixedOrder,Form("env_pdf_%d_%s",(cat+catOffset),ext.c_str()));
    if (bkgPdf) {
        int fitStatus = 0;
        double thisNll = 0;
        runFit(bkgPdf,data,&thisNll,&fitStatus,3);
        double gofProb = 0;
        plot(mass,bkgPdf,data,Form("%s/%s_%s.pdf",outDir.c_str(),funcType->c_str(),catname.c_str()),flashggCats_,fitStatus,&gofProb);
        if (gofProb > 0.01) {
            std::cout << "[ACCEPT] Adding "
                      << bkgPdf->GetName()
                      << " with gofProb="
                      << gofProb
                      << std::endl;
            allPdfs.insert(pair<string,RooAbsPdf*>(Form("%s0",funcType->c_str()),bkgPdf));
            storedPdfs.add(*bkgPdf);
            pdforders.push_back(0);
        } 
        else {
            std::cout << "[REJECT] Rejecting "
                      << bkgPdf->GetName()
                      << " with gofProb="
                      << gofProb
                      << std::endl;
        }
    }
    break;
}
*/

				RooAbsPdf *bkgPdf =
    getPdf(pdfsModel,
           *funcType,
           truthOrder,
           Form("env_pdf_%d_%s",
           (cat+catOffset),ext.c_str()), catname);

if (bkgPdf){

    int fitStatus = 0;
    double thisNll = 0;

    runFitForModel(pdfsModel, *funcType, bkgPdf, data, &thisNll, &fitStatus, 3);

    double gofProb = 0;

    plot(mass,bkgPdf,data,
         Form("%s/%s%d_%s.pdf",
         outDir.c_str(),
         funcType->c_str(),
         truthOrder,
         catname.c_str()),
         flashggCats_,
         fitStatus,
         &gofProb);

    // With --perCatFamilies the envelope must contain the same families, in
    // the same order, in every category of the group (they share one pdf
    // index), so the GOF cut must not drop a family from one category only.
    if (usePerCatFamilies && gofProb <= 0.05){
      std::cout << "[WARNING][PERCAT] " << bkgPdf->GetName() << " in " << catname
                << " has GOF " << gofProb
                << " < 0.05 but is kept in the envelope anyway "
                   "(shared pdf index)" << std::endl;
    }

    if (gofProb > 0.05 || usePerCatFamilies || fitForToy){

        std::cout
          << "[INFO] Adding ONLY truth-order pdf to envelope: "
          << bkgPdf->GetName()
          << std::endl;

        allPdfs.insert(
            pair<string,RooAbsPdf*>(
                Form("%s%d",
                funcType->c_str(),
                truthOrder),
                bkgPdf));

        storedPdfs.add(*bkgPdf);

        pdforders.push_back(truthOrder);

        double myNll = 2.*thisNll;

        if ((myNll + bkgPdf->getVariables()->getSize())
            < MinimimNLLSoFar){

            simplebestFitPdfIndex =
                storedPdfs.getSize()-1;

            MinimimNLLSoFar =
                myNll +
                bkgPdf->getVariables()->getSize();
        }
    }
} else if (usePerCatFamilies){
    std::cout << "[ERROR][PERCAT] " << *funcType << " could not be built for "
              << catname << " -- the shared pdf index would have the wrong "
                 "number of states" << std::endl;
}

				fprintf(resFile,"%15s & %d & %5.2f & %5.2f \\\\\n",funcType->c_str(),cache_order+1,chi2,prob);
				choices_envelope.insert(pair<string,std::vector<int> >(*funcType,pdforders));
			}
		}

		fprintf(resFile,"\\hline\n");
		choices_vec.push_back(choices);
		choices_envelope_vec.push_back(choices_envelope);
		pdfs_vec.push_back(pdfs);

		plot(mass,pdfs,data,Form("%s/truths_%s",outDir.c_str(),catname.c_str()),flashggCats_,cat);

		if (saveMultiPdf){

			// Safety net: if every model was rejected by the GOF cut the
			// envelope is empty and RooMultiPdf cannot be built.  Fall back
			// to every pdf that was actually fitted for this category.
			if (storedPdfs.getSize() == 0){
			  std::cout << "[WARNING] no background function passed the GOF cut for "
			            << catname << " -- adding all fitted functions to the envelope"
			            << std::endl;
			  for (std::map<string,RooAbsPdf*>::iterator it = pdfs.begin();
			       it != pdfs.end(); ++it){
			    storedPdfs.add(*(it->second));
			  }
			}
			if (storedPdfs.getSize() == 0){
			  std::cout << "[ERROR] no fitted pdf available for " << catname
			            << " -- skipping multipdf" << std::endl;
			  continue;
			}

			// Put selectedModels into a MultiPdf.
			//
			// All categories of a group share ONE pdf index (see
			// getSharedPdfIndex above): the discrete profiling then scans
			// n_families hypotheses instead of n_families^(n_cats).
			string catname;
			if (isFlashgg_){
				catname = Form("%s",flashggCats_[cat].c_str());
			} else {
				catname = Form("cat%d",(cat+catOffset));
			}
			const std::string grpName = groupOfCategory(catname);

			// The shared index only makes sense if every category of the
			// group has the same envelope members in the same order.
			if (useSharedPdfIndex)
			{
			  std::vector<std::string> members;
			  for (int ip = 0; ip < storedPdfs.getSize(); ++ip)
			    members.push_back(storedPdfs.at(ip)->GetName());
			  std::map<std::string,std::vector<std::string> >::iterator em =
			      envelopeMembersByGroup.find(grpName);
			  if (em == envelopeMembersByGroup.end()){
			    envelopeMembersByGroup[grpName] = members;
			    std::cout << "[INFO][PDFINDEX] group " << grpName
			              << " pdf index shared by all categories, "
			              << members.size() << " states" << std::endl;
			  } else if (em->second.size() != members.size()){
			    std::cout << "[ERROR][PDFINDEX] " << catname << " has "
			              << members.size() << " envelope members but "
			              << em->second.size() << " are expected for group "
			              << grpName << " -- the shared pdf index is NOT valid"
			              << std::endl;
			  } else {
			    // The state *names* carry the category number and the F-test
			    // order, both of which are category specific
			    // (env_pdf_<cat>_<ext>_<family><order>).  Only the family
			    // part has to agree between the categories of a group, so the
			    // names are reduced to <family> before comparing them.
			    for (std::size_t im = 0; im < members.size(); ++im){
			      std::string a = members[im], b = em->second[im];
			      const std::string::size_type pa = a.find("_13TeV_");
			      const std::string::size_type pb = b.find("_13TeV_");
			      if (pa != std::string::npos) a = a.substr(pa + 7);
			      if (pb != std::string::npos) b = b.substr(pb + 7);
			      while (!a.empty() &&
			             std::isdigit(static_cast<unsigned char>(a[a.size()-1])))
			        a.erase(a.size()-1);
			      while (!b.empty() &&
			             std::isdigit(static_cast<unsigned char>(b[b.size()-1])))
			        b.erase(b.size()-1);
			      if (a != b){
			        std::cout << "[ERROR][PDFINDEX] " << catname
			                  << " : state " << im << " is " << members[im]
			                  << " (family " << a << ") but the group index "
			                  << "expects " << em->second[im]
			                  << " (family " << b << ")"
			                  << " -- the shared pdf index is NOT valid"
			                  << std::endl;
			        break;
			      }
			    }
			  }
			}

			RooCategory* catIndexPtr = useSharedPdfIndex
			    ? getSharedPdfIndex(grpName, ext.c_str())
			    : getPerCategoryPdfIndex(catname, ext.c_str());
			if (!useSharedPdfIndex)
			  std::cout << "[INFO][PDFINDEX] " << catname
			            << " : own pdf index " << catIndexPtr->GetName()
			            << " with " << storedPdfs.getSize() << " states"
			            << std::endl;
			RooCategory& catIndex = *catIndexPtr;
			RooMultiPdf *pdf = new RooMultiPdf(Form("CMS_hgg_%s_%s_bkgshape",catname.c_str(),ext.c_str()),"all pdfs",catIndex,storedPdfs);
			//double check the best pdf!
//			int bestFitPdfIndex = getBestFitFunction(pdf,data,&catIndex,!verbose);
      int bestFitPdfIndex = getBestFitFunction(pdf,data,&catIndex,false);
			catIndex.setIndex(bestFitPdfIndex);

			// ------------------------------------------------------------------
			// Normalise the background to the data *sidebands*, exactly like
			// Plots/makeMultipdfPlot.py does:
			//
			//    nBackground = N_data(SB1 u SB2) / integral_pdf(SB1 u SB2)
			//
			// The pdf is unit-normalised over the full mass range, so this is
			// the total yield in [mgg_low,mgg_high] extrapolated from the
			// sidebands.  Initialising with the full-range event count instead
			// would let whatever sits in the signal region bias the
			// normalisation.
			// ------------------------------------------------------------------
			const double nDataSB = data->sumEntries(
			    Form("(%s >= %g && %s <= %g) || (%s >= %g && %s <= %g)",
			         mass->GetName(), SB1_low, mass->GetName(), SB1_high,
			         mass->GetName(), SB2_low, mass->GetName(), SB2_high));

			RooAbsReal *pdfSB = pdf->getCurrentPdf()->createIntegral(
			    *mass, RooFit::Range("SB1,SB2"), RooFit::NormSet(*mass));
			const double fracSB = pdfSB->getVal();
			delete pdfSB;

			const double nBkgSB = (fracSB > 0.) ? nDataSB / fracSB
			                                    : data->sumEntries();

			//RooRealVar nBackground(Form("CMS_hgg_%s_%s_bkgshape_norm",catname.c_str(),ext.c_str()),"nbkg",data->sumEntries(),0,10E8);
			RooRealVar nBackground(Form("CMS_hgg_%s_%s_bkgshape_norm",catname.c_str(),ext.c_str()),"nbkg",nBkgSB,0,std::max(3.*data->sumEntries(),1.5*nBkgSB));
			//nBackground.removeRange(); // bug in roofit will break combine until dev branch brought in

			std::cout << "[INFO] " << catname << " : sideband normalisation -- N_data(SB) = "
			          << nDataSB << ", pdf integral(SB) = " << fracSB
			          << " -> nbkg = " << nBkgSB
			          << " (full-range data count = " << data->sumEntries() << ")"
			          << std::endl;

			std::cout << "// ------------------------------------------------------------------------- //" <<std::endl; 
			std::cout << "[INFO] Created MultiPdf " << pdf->GetName() << ", in Category " << cat << " with a total of " << catIndex.numTypes() << " pdfs"<< std::endl;
			storedPdfs.Print();
			std::cout << "[INFO] Best Fit Pdf = " << bestFitPdfIndex << ", " << storedPdfs.at(bestFitPdfIndex)->GetName() << std::endl;
			std::cout << "// ------------------------------------------------------------------------- //" <<std::endl;
			std::cout << "[INFO] Simple check of index "<< simplebestFitPdfIndex <<std::endl;

			mass->setBins(nBinsForMass);
			RooDataHist dataBinned(Form("roohist_data_mass_%s",catname.c_str()),"data",*mass,*dataCut);

			// Save it (also a binned version of the dataset
			//
			// Release the other categories' transfer2 coefficients: they must be
			// floating in the workspace, otherwise the sum rule cannot act in
			// the bias fits.
			holdOtherCategoriesTransfer2(catname, false);
			// NOTE: the public (group-shared) core parameters are released only
			// after the category loop (see below), not here: they are shared by
			// every category, so releasing them mid-loop would change the ndof
			// of the goodness-of-fit test of every later category.
			//
			// The transfer2 sum rule couples the categories of a group: the
			// constrained coefficient of one category is a function of the raw
			// coefficients of *all* categories, so importing the second (and
			// later) categories re-encounters objects that are already in the
			// workspace.  RooWorkspace::import refuses that unless a conflict
			// policy is given -- RecycleConflictNodes re-uses the existing
			// instance, which is exactly what we want (the same object must be
			// shared by all the categories, otherwise the constraint would not
			// be common).  The datasets and the pdf-index category are unique
			// per category, so they only need to be imported once.
			outputws->import(*pdf, RooFit::RecycleConflictNodes(kTRUE));
			outputws->import(nBackground);
			if (!outputws->cat(catIndex.GetName()))
			  outputws->import(catIndex);
			if (!outputws->data(dataBinned.GetName()))
			  outputws->import(dataBinned);
			if (!outputws->data(data->GetName()))
			  outputws->import(*data);
			plot(mass,pdf,&catIndex,data,Form("%s/multipdf_%s",outDir.c_str(),catname.c_str()),flashggCats_,cat,bestFitPdfIndex);

		}

		}
		if (saveMultiPdf){

			// Scheme C: getBestFitFunction refits every state inside each
			// category, which moves the public transfer2 coefficients away from
			// the simultaneous-fit values.  Put them back so that the stored
			// model is the joint fit of all categories.
			if (usePublicT2 && !publicT2JointValues.empty()){
			  int nrest = 0;
			  for (std::map<std::string,std::vector<double> >::iterator it =
			           publicT2JointValues.begin();
			       it != publicT2JointValues.end(); ++it){
			    std::vector<RooRealVar*>& pub = publicT2PublicCache[it->first];
			    for (std::size_t ip = 0; ip < pub.size() && ip < it->second.size(); ++ip){
			      RooRealVar* v = outputws->var(pub[ip]->GetName());
			      if (v){ v->setVal(it->second[ip]); ++nrest; }
			    }
			  }
			  std::cout << "[INFO][PUBT2] public transfer2 coefficients restored to the "
			            << "joint-fit values: " << nrest << std::endl;
			}

			// Core-PDF behaviour of AN2019_124: the public (group-shared)
			// core parameters stay free in the workspace, i.e. they are
			// constrained by all categories together in every later fit
			// instead of being pinned at the values found on the nominal data.
			// This has to happen *after* the per-category loop: the GOF test
			// and the best-fit-function choice of each category must still see
			// them frozen, exactly as in the nominal model selection.
			if (!freezePublicCoreParams){
			  int nrel = 0;
			  for (std::size_t i = 0; i < publicCoreParams.size(); ++i){
			    RooRealVar* v = outputws->var(publicCoreParams[i]->GetName());
			    if (v && v->isConstant()){ v->setConstant(false); ++nrel; }
			  }
			  std::cout << "[INFO] public core parameters released in the "
			            << "workspace: " << nrel << " of "
			            << publicCoreParams.size() << std::endl;
			}

			outputfile->cd();
			outputws->Write();
			outputfile->Close();

			// With all categories processed in a single job the combined
			// workspace above contains every category.  The rest of the
			// framework (Plots/, Datacard/) expects one file per category,
			// so also write a copy under the usual per-category name.  Every
			// copy holds the full "multipdf" workspace, which is fine because
			// the consumers always select the pdf by category name.
			std::string multiDir = ".";
			const std::string::size_type slash = outfilename.find_last_of("/");
			if (slash != std::string::npos) multiDir = outfilename.substr(0, slash);

			for (int cat = startingCategory; cat < ncats; ++cat){
			  if (isFlashgg_ && cat >= (int)flashggCats_.size()) continue;
			  const std::string perCatName = isFlashgg_
			      ? Form("%s", flashggCats_[cat].c_str())
			      : Form("cat%d", (cat+catOffset));
			  const std::string perCatFile =
			      Form("%s/CMS-HGG_multipdf_%s.root", multiDir.c_str(), perCatName.c_str());
			  if (perCatFile == outfilename) continue;
			  if (gSystem->CopyFile(outfilename.c_str(), perCatFile.c_str(), kTRUE) != 0)
			    std::cout << "[WARNING] could not copy " << outfilename << " to "
			              << perCatFile << std::endl;
			}
		}


		/*FILE *dfile = fopen(datfile.c_str(),"w");
		cout << "[RESULT] Recommended options" << endl;

		for (int cat=startingCategory; cat<ncats; cat++){ 
			cout << "Cat " << cat << endl;
			fprintf(dfile,"cat=%d\n",(cat+catOffset)); 
			for (map<string,int>::iterator it=choices_vec[cat-startingCategory].begin(); it!=choices_vec[cat-startingCategory].end(); it++){
				cout << "\t" << it->first << " - " << it->second << endl;
				fprintf(dfile,"truth=%s:%d:%s%d\n",it->first.c_str(),it->second,namingMap[it->first].c_str(),it->second);
			}
			for (map<string,std::vector<int> >::iterator it=choices_envelope_vec[cat-startingCategory].begin(); it!=choices_envelope_vec[cat-startingCategory].end(); it++){
				std::vector<int> ords = it->second;
				for (std::vector<int>::iterator ordit=ords.begin(); ordit!=ords.end(); ordit++){
					fprintf(dfile,"paul=%s:%d:%s%d\n",it->first.c_str(),*ordit,namingMap[it->first].c_str(),*ordit);
				}
			}
			fprintf(dfile,"\n");
		}
		inFile->Close();

		return 0;
	}*/

    std::string datdir = datfile.substr(0, datfile.find_last_of("/"));

    if (datdir != datfile) {
        std::string cmd = "mkdir -p " + datdir;
        int ret = system(cmd.c_str());
        if (ret != 0) {
            std::cerr << "[error] could not create directory: " << datdir
                      << std::endl;
            return 1;
        }
    }

    FILE *dfile = fopen(datfile.c_str(), "w");
    if (!dfile) {
        std::cerr << "[error] cannot open datfile for writing: " << datfile
                  << std::endl;
        inFile->Close();
        return 1;
    }

  cout << "[RESULT] Recommended options" << endl;

  for (int cat = startingCategory; cat < ncats; cat++) {
      cout << "Cat " << cat << endl;
      fprintf(dfile, "cat=%d\n", (cat + catOffset));
      for (map<string, int>::iterator it =
                choices_vec[cat - startingCategory].begin();
            it != choices_vec[cat - startingCategory].end(); it++) {
          cout << "\t" << it->first << " - " << it->second << endl;
          fprintf(dfile, "truth=%s:%d:%s%d\n", it->first.c_str(), it->second,
                  namingMap[it->first].c_str(), it->second);
      }
      for (map<string, std::vector<int>>::iterator it =
                choices_envelope_vec[cat - startingCategory].begin();
            it != choices_envelope_vec[cat - startingCategory].end(); it++) {
          std::vector<int> ords = it->second;
          for (std::vector<int>::iterator ordit = ords.begin();
                ordit != ords.end(); ordit++) {
              fprintf(dfile, "paul=%s:%d:%s%d\n", it->first.c_str(), *ordit,
                      namingMap[it->first].c_str(), *ordit);
          }
      }
      fprintf(dfile, "\n");
  }
  fclose(dfile);
  inFile->Close();

  return 0;
}