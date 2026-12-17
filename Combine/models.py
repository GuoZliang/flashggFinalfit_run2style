"""Build ggH transfer functions from freshly fitted fTest MC cores."""
from math import comb
import os
from pathlib import Path

import numpy as np
import ROOT as R

CATS = tuple(f"ggHcat{i}" for i in range(1, 7))
INDEX = "pdfindex_ggH_13TeV"
DEFAULTS = {
    "B21": (3, 3, 3, 4, 4, 4),
    "B334455": (3, 3, 4, 4, 5, 5),
    "E24": (4, 4, 4, 4, 4, 4),
}
FAMILIES = ("dytPcheb", "dytEcheb", "dytMcheb")
MATCHED = ("dytEcheb", "dytPcheb", "dytMcheb")


def stem(cat):
    return f"CMS_hgg_{cat}_13TeV_bkgshape"


def cores(workspace):
    result = {}
    for cat in CATS:
        multi = workspace.pdf(stem(cat))
        for family in FAMILIES:
            pdf, = [multi.getPdf(i) for i in range(multi.getNumPdfs())
                    if family in multi.getPdf(i).GetName()]
            core = next(iter(pdf.servers()))
            result[family, cat] = core
    return result


def b_shapes(mass, orders, inputs, keep):
    u = "((1./x[1]-1./150)/(1./110-1./150))"
    for i, (cat, degree) in enumerate(zip(CATS, orders)):
        for state, family in enumerate((*FAMILIES, "dytexpbern")):
            core = inputs[FAMILIES[0] if state == 3 else family, cat]
            name = f"env_pdf_{i}_13TeV_{family}{degree}"
            limit = 2. if state in (0, 3) else 1.
            label = "p" if state == 3 else "a"
            coefficients = [R.RooRealVar(f"{name}_{label}{j}", "", 0., -limit, limit)
                            for j in range(1, degree + 1)]
            if state == 3:
                terms = [f"{comb(degree,j)}*x[{j+1}]*pow({u},{j})*pow(1-{u},{degree-j})"
                         for j in range(1, degree + 1)]
                expr = "x[0]*exp(0.5*(" + "+".join(terms) + "))"
            else:
                terms = [f"x[{j+1}]*cos({j}*acos((x[1]-130)/20))"
                         for j in range(1, degree + 1)]
                expr = "x[0]*(1+0.5*(" + "+".join(terms) + "))"
            pdf = R.RooGenericPdf(name, "", expr, R.RooArgList(core, mass, *coefficients))
            keep.extend([pdf, *coefficients])
            yield i, state, pdf


def mc_weights():
    source = Path(os.environ["ROOT_IO"]) / "tuples/split_tuples/ggH/output_bkg.root"
    totals = []
    for cat in CATS:
        frame = R.RDataFrame(f"ggh_bkg_{cat}", str(source))
        window = frame.Filter("CMS_hgg_mass >= 110 && CMS_hgg_mass < 150")
        totals.append(window.Define("event_weight", "double(weight)").Sum("event_weight").GetValue())
    totals = np.asarray(totals)
    if not np.all(np.isfinite(totals) & (totals > 0)):
        raise ValueError(f"Invalid MC yields: {totals}")
    return totals / totals.sum()


def e_shapes(mass, orders, inputs, keep):
    from array import array

    weights = mc_weights()
    print("Fixed MC fractions", weights.tolist())
    grid = np.linspace(110., 150., 801)
    norm = R.RooArgSet(mass)
    for state, family in enumerate(MATCHED):
        samples = np.empty((6, len(grid)))
        for i, cat in enumerate(CATS):
            for j, m in enumerate(grid):
                mass.setVal(float(m))
                samples[i, j] = inputs[family, cat].getVal(norm)
        if not np.all(np.isfinite(samples) & (samples > 0)):
            raise ValueError(f"Nonpositive {family} anchor")
        inclusive = weights @ samples
        coefficients = {}
        for k in range(1, max(orders) + 1):
            active = [i for i, n in enumerate(orders) if n >= k]
            pivot = max(active, key=lambda i: weights[i])
            prefix = f"E_s{state}_k{k}"
            common = R.RooRealVar(f"E_s{state}_common_k{k}", "", 0., -2., 2.)
            free = [i for i in active if i != pivot]
            offsets = {i: R.RooRealVar(f"{prefix}_cat{i+1}", "", 0., -2., 2.) for i in free}
            if free:
                parts = [f"{weights[i]/weights[pivot]:.17g}*@{j}" for j, i in enumerate(free)]
                offsets[pivot] = R.RooFormulaVar(f"{prefix}_cat{pivot+1}",
                                                 "-(" + "+".join(parts) + ")",
                                                 R.RooArgList(*offsets.values()))
            keep.extend([common, *offsets.values()])
            coefficients[k] = common, offsets
        for i, (cat, degree) in enumerate(zip(CATS, orders)):
            anchor = 0.5 * (np.log(inclusive) + np.log(samples[i]))
            spline = R.RooSpline1D(f"E_s{state}_anchor_cat{i+1}", "", mass, len(grid),
                                    array("d", grid), array("d", anchor), "CSPLINE")
            args = [mass, spline]
            terms = ["x[1]"]
            for k in range(1, degree + 1):
                common, offsets = coefficients[k]
                coefficient = f"x[{len(args)}]"
                args.append(common)
                if i in offsets:
                    coefficient += f"+x[{len(args)}]"
                    args.append(offsets[i])
                terms.append(f"0.5*({coefficient})*cos({k}*acos((x[0]-130)/20))")
            pdf = R.RooGenericPdf(f"E_{family}_{cat}", "", "exp(" + "+".join(terms) + ")",
                                  R.RooArgList(*args))
            keep.extend((spline, pdf))
            yield i, state, pdf

