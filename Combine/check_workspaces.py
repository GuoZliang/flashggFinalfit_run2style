"""Verify the conventional cards, including shared RooMultiPdf state changes."""
from pathlib import Path

import ROOT

ROOT.gROOT.SetBatch(True)
for library in ("libHiggsAnalysisCombinedLimit", "libflashggFinalFitDYCore"):
    if ROOT.gSystem.Load(library) < 0:
        raise RuntimeError(f"Cannot load {library}")

# Expected number of channels and nominal families in the standard analysis.
GROUPS = {"ggH": (6, 3), "VBF": (5, 4)}
CHANNELS = {
    group: [f"{group}cat{i}" for i in range(1, count + 1)]
    for group, (count, _) in GROUPS.items()
}


def check(card, groups):
    path = Path(__file__).resolve().parent / f"Datacard_tutorial_{card}_mu_inclusive.root"
    with ROOT.TFile.Open(str(path)) as source:
        w = source.Get("w")
        pdfs = [pdf for pdf in w.allPdfs() if pdf.InheritsFrom("RooMultiPdf")]
        indices = {c.GetName(): c for c in w.allCats() if c.GetName().startswith("pdfindex_")}
        if set(indices) != {f"pdfindex_{group}_13TeV" for group in groups}:
            raise ValueError(f"{card}: unexpected indices {list(indices)}")
        expected = {cat for cats in groups.values() for cat in cats}
        by_cat = {pdf.GetName().split("_")[-1]: pdf for pdf in pdfs}
        if set(by_cat) != expected or len(pdfs) != len(expected):
            raise ValueError(f"{card}: expected one envelope per channel in {sorted(expected)}")
        for group, cats in groups.items():
            idx = indices[f"pdfindex_{group}_13TeV"]
            n = GROUPS[group][1]
            if idx.numTypes() != n or any(by_cat[c].getNumPdfs() != n for c in cats):
                raise ValueError(f"{card}: expected {n} states in {group}")
            for i in range(n):
                idx.setIndex(i)
                for cat in cats:
                    pdf = by_cat[cat]
                    if pdf.getCurrentPdf().GetName() != pdf.getPdf(i).GetName():
                        raise ValueError(f"{card}: wrong family for {cat} at {i}")
            print(f"{card}: {len(cats)} {group} channels, {n} states verified")


if __name__ == "__main__":
    for group, cats in CHANNELS.items():
        for cat in cats:
            check(cat, {group: [cat]})
        check(group, {group: cats})
    check("All", CHANNELS)
