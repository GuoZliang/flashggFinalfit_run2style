#include "../interface/RooDYSplineCore.h"
#include "TFile.h"
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

// Constructor.
RooDYSplineCore::RooDYSplineCore(const char *name, const char *title,
                                 RooAbsReal &_m)
    : RooAbsPdf(name, title), m("m", "m", this, _m) {}

// ===== copy ctor =====
RooDYSplineCore::RooDYSplineCore(const RooDYSplineCore &other, const char *name)
    : RooAbsPdf(other, name), m("m", this, other.m) {}

// Load the spline on the first evaluation.
Double_t RooDYSplineCore::evaluate() const {

    // Cache the spline across evaluations.
    static TSpline3 *cached = nullptr;

    if (!cached) {

        const char *cmsswBase = std::getenv("CMSSW_BASE");

        if (!cmsswBase) {
            throw std::runtime_error("CMSSW_BASE is not defined");
        }

        std::string filename =
            std::string(cmsswBase) +
            "/src/flashggFinalFit/Background/DYshapes/fewz_spline.root";

        const char *splinename = "fewz_spline_smear";

        TFile *f = TFile::Open(filename.c_str());

        if (!f || f->IsZombie()) {
            std::cerr << "[ERROR] Cannot open spline file: " << filename
                      << std::endl;
            return 1e-12;
        }

        TSpline3 *tmp = (TSpline3 *)f->Get(splinename);

        if (!tmp) {
            std::cerr << "[ERROR] Cannot find spline: " << splinename
                      << std::endl;
            f->Close();
            return 1e-12;
        }

        cached = (TSpline3 *)tmp->Clone();
        cached->SetName("cached_fewz_spline");

        f->Close();

        std::cout << "[INFO] FEWZ spline loaded (lazy)" << std::endl;
    }

    // Evaluate the cached spline.
    double mass = m;

    double xmin = cached->GetXmin();
    double xmax = cached->GetXmax();

    if (mass < xmin || mass > xmax)
        return 1e-12;

    double val = cached->Eval(mass);

    return val > 0 ? val : 1e-12;
}

#include "TClass.h"
ClassImp(RooDYSplineCore)
