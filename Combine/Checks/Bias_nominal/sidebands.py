"""Joint sideband fitting and channel-level goodness of fit."""
import csv
import json

import numpy as np
import ROOT as R
from scipy.stats import chi2, gamma

from background_models import CATS, INDEX, stem, cores, b_shapes, e_shapes

X = np.arange(110.125, 150., .25)
SB = (X < 120.) | (X > 130.)
NODES, WEIGHTS = np.polynomial.legendre.leggauss(12)
POINTS = X[SB, None] + .125*NODES


def prepare_root():
    R.gROOT.SetBatch(True)
    assert R.gSystem.Load("libHiggsAnalysisCombinedLimit") >= 0
    R.RooMsgService.instance().setGlobalKillBelow(R.RooFit.WARNING)


def floating_parameters(pdf, mass):
    return {
        var.GetName(): var
        for var in pdf.getParameters(R.RooArgSet(mass))
        if var.InheritsFrom("RooRealVar") and not var.isConstant()
    }


def bounds(pars):
    hits=[]
    for name,v in pars.items():
        width=v.getMax()-v.getMin()
        if not (np.isfinite(width) and width > 0):
            continue
        at=(v.getVal()-v.getMin())/width
        if min(at,1-at) <= 1e-4:
            hits.append({"name":name,"value":v.getVal(),"min":v.getMin(),"max":v.getMax(),
                         "at":"low" if at<.5 else "high"})
    return hits


def bin_counts(hist, mass):
    counts=np.zeros(160)
    for i in range(hist.numEntries()):
        x=hist.get(i).getRealValue(mass.GetName())
        if 110 <= x < 150:
            counts[int((x-110)*4)] += hist.weight()
    return counts[SB]


def gof(pdf, mass, data):
    norm=R.RooArgSet(mass)
    sample=[]
    for point in POINTS.ravel():
        mass.setVal(float(point))
        sample.append(pdf.getVal(norm))
    integral=(np.array(sample).reshape(120,-1) @ WEIGHTS)*.125
    assert np.all(integral>0), pdf.GetName()
    expected=data.sum() * integral/integral.sum()
    low=np.zeros(len(data))
    positive=data>0
    low[positive]=data[positive]-gamma.ppf(.1586552539,data[positive])
    high=gamma.isf(.1586552539,data+1)-data
    errs=np.where(data>expected,low,high)
    contributions=((data-expected)/errs)**2
    ftest_pars = [v for v in pdf.getParameters(norm)
                  if not v.isConstant() or v.GetName().startswith("transfer1_")]
    ndf=len(data)-len(ftest_pars)
    assert ndf>0
    return dict(chi2=float(sum(contributions)), ndf=ndf,
                p=float(chi2.sf(sum(contributions),ndf)),
                left_chi2=float(sum(contributions[X[SB]<120])),
                right_chi2=float(sum(contributions[X[SB]>130])))


def snapshot(pars):
    return {name:var.getVal() for name,var in pars.items()}


def restore(pars,values):
    for name,var in pars.items():
        var.setVal(values[name])


def fit_branch(sim,data,pars,ranges):
    options=(R.RooFit.Range(ranges),R.RooFit.Save(),
             R.RooFit.Minimizer("Minuit2","Migrad"),R.RooFit.Offset(True),
             R.RooFit.PrintLevel(-1),R.RooFit.PrintEvalErrors(-1))
    objective=sim.createNLL(data,R.RooFit.Range(ranges),R.RooFit.Offset(False))
    result=sim.fitTo(data,*options,R.RooFit.Strategy(1))
    best_values=snapshot(pars)
    best=(float(objective.getVal()),result.status(),result.covQual())
    if result.status() or result.covQual()<3:
        retry=sim.fitTo(data,*options,R.RooFit.Strategy(2))
        candidate=(float(objective.getVal()),retry.status(),retry.covQual())
        if np.isfinite(candidate[0]) and (candidate[0]<best[0] or
                (abs(candidate[0]-best[0])<.05 and (candidate[1],-candidate[2])<(best[1],-best[2]))):
            best=candidate
        else:
            restore(pars,best_values)
    return best


def import_envelope(w, cat, pdfs, hist, rate, keep, correction):
    name = stem(cat)
    index = R.RooCategory(INDEX, INDEX)
    members = R.RooArgList(*pdfs)
    multi = R.RooMultiPdf(name, name, index, members)
    multi.setCorrectionFactor(correction)
    keep.extend((index, members, multi, rate))
    assert not w.Import(multi, R.RooFit.RecycleConflictNodes())
    assert not w.Import(hist)
    assert not w.Import(rate)


def build(directory, name, orders):
    with R.TFile.Open(str(directory.parent / "cores/background.root")) as file:
        old = file.Get("multipdf")
        w = R.RooWorkspace("multipdf")
        keep = []
        mass = old.var("CMS_hgg_mass")
        make_shapes = e_shapes if name == "E24" else b_shapes
        states = range(3 if name == "E24" else 4)
        shapes = {(i, state): pdf for i, state, pdf in make_shapes(mass, orders, cores(old), keep)}
        for i, cat in enumerate(CATS):
            pdfs = [shapes[i, state] for state in states]
            import_envelope(w, cat, pdfs, old.data(f"roohist_data_mass_{cat}"),
                            old.var(stem(cat) + "_norm"), keep, 0.)
        fit_and_save(directory, name, orders, w, states)


def fit_and_save(directory, name, orders, w, states):
    family = name[0]
    mass = w.var("CMS_hgg_mass")
    mass.setRange("SB1", 110., 120.)
    mass.setRange("SB2", 130., 150.)
    channel = R.RooCategory("fit_channel", "")
    for cat in CATS:
        channel.defineType(cat)
    hists = {cat: w.data(f"roohist_data_mass_{cat}") for cat in CATS}
    data = R.RooDataHist("sideband_data", "", R.RooArgList(mass),
                         R.RooFit.Index(channel), R.RooFit.Import(hists))
    assert abs(data.sumEntries() - sum(h.sumEntries() for h in hists.values())) < 1e-6
    rows, objectives = [], {}
    for state in states:
        w.cat(INDEX).setIndex(state)
        sim = R.RooSimultaneous(f"sideband_state{state}", "", channel)
        pdfs = {cat: w.pdf(stem(cat)).getPdf(state) for cat in CATS}
        parameters = {}
        for cat, pdf in pdfs.items():
            assert not sim.addPdf(pdf, cat)
            cat_params = floating_parameters(pdf, mass)
            if family == "B":
                assert len(cat_params) == orders[CATS.index(cat)]
            parameters.update(cat_params)
        assert len(parameters) == sum(orders), (
            name, state, len(parameters), list(parameters))
        nll, status, cov = fit_branch(sim, data, parameters, "SB1,SB2")
        assert np.isfinite(nll)
        objectives[state] = nll
        for cat, order in zip(CATS, orders):
            result = gof(pdfs[cat], mass, bin_counts(hists[cat], mass))
            ndf = 120 - order
            rows.append(dict(model=name, state=state, cat=cat, order=order, nll=nll,
                             status=status, cov=cov, chi2=result["chi2"], ndf=ndf,
                             p=chi2.sf(result["chi2"], ndf),
                             bounds=json.dumps(bounds(floating_parameters(pdfs[cat], mass)))))
        print(name, state, "sidebands:", status, cov,
              "min p", min(row["p"] for row in rows if row["state"] == state), flush=True)
    best = min(states, key=objectives.get)
    saved = R.RooWorkspace("multipdf")
    keep = []
    norm = R.RooArgSet(mass)
    for cat in CATS:
        pdf_name = stem(cat)
        multi = w.pdf(pdf_name)
        pdfs = [multi.getPdf(state) for state in states]
        fraction = pdfs[best].createIntegral(
            norm, R.RooFit.Range("SB1,SB2"), R.RooFit.NormSet(norm)).getVal()
        rate = bin_counts(hists[cat], mass).sum() / fraction
        rate_var = R.RooRealVar(pdf_name + "_norm", "", rate, 0.,
                                max(w.var(pdf_name + "_norm").getMax(), 1.5 * rate))
        import_envelope(saved, cat, pdfs, hists[cat], rate_var, keep, 0.)
    saved.cat(INDEX).setIndex(best)
    saved.writeToFile(str(directory / "background.root"))
    with (directory / "sidebands.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
