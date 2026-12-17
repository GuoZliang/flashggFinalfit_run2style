#ifndef PdfModelBuilder_h 
#define PdfModelBuilder_h

#include <iostream>
#include <vector>
#include <string>
#include <map>

#include "RooRealVar.h"
#include "RooFormulaVar.h"
#include "RooAbsPdf.h"
#include "RooAbsData.h"
#include "RooDataSet.h"
#include "RooProduct.h"
#include "RooWorkspace.h"
#include "TFile.h"

using namespace std;
using namespace RooFit;

class PdfModelBuilder {
  
  public:
    PdfModelBuilder();
    ~PdfModelBuilder();

    void setObsVar(RooRealVar *var);
    void setSignalModifier(RooRealVar *var);
    void setSignalModifierVal(float val);
    void setSignalModifierConstant(bool val);
    void setKeysPdfAttributes(RooDataSet *data, double rho=2);

    void addBkgPdf(string type, int nParams, string name, bool cache=true);

    void setSignalPdf(RooAbsPdf *pdf, RooRealVar *norm=NULL);
    void setSignalPdfFromMC(RooDataSet *data);
    void makeSBPdfs(bool cache=true);

    map<string,RooAbsPdf*> getBkgPdfs();
    map<string,RooAbsPdf*> getSBPdfs();
    RooAbsPdf *getSigPdf();

    void fitToData(RooAbsData *data, bool bkgOnly=true, bool cache=true, bool print=false);
    void plotPdfsToData(RooAbsData *data, int binning, string name, bool bkgOnly=true, string specificPdfName="");
    void plotToysWithPdfs(string prefix, int binning, bool bkgOnly=true);
    void plotHybridToy(string prefix, int binning, vector<float> switchOverMasses, vector<string> functions, bool bkgOnly=true);
    
    void setSeed(int seed);
    void throwToy(string name, int nEvents, bool bkgOnly=true, bool binned=true, bool poisson=true, bool cache=true);
    RooDataSet *makeHybridDataset(vector<float> switchOverMasses, vector<RooDataSet*> dataForHybrid);
    void throwHybridToy(string name, int nEvents, vector<float> switchOverMasses, vector<string> functions, bool bkgOnly=true, bool binned=true, bool poisson=true, bool cache=true);
    map<string,RooAbsData*> getToyData();
    map<string,RooAbsData*> getHybridToyData();

    void saveWorkspace(TFile* file);
    void saveWorkspace(string filename);

    RooAbsPdf* getBernstein(string prefix, int order);
    RooAbsPdf* getChebychev(string prefix, int order);
    RooAbsPdf* getPowerLaw(string prefix, int order);
    RooAbsPdf* getPowerLawSingle(string prefix, int order);
    RooAbsPdf* getPowerLawGeneric(string prefix, int order);
    RooAbsPdf* getExponential(string prefix, int order);
    RooAbsPdf* getExponentialSingle(string prefix, int order);
    RooAbsPdf* getLaurentSeries(string prefix, int order);
    RooAbsPdf* getDYTheory(std::string prefix, int empOrder);
    RooAbsPdf* getDYBernstein(std::string prefix, int order);
    // ---- cores with public (group-shared) parameters ----------------------
    // These three are the "core" part of a core*transfer1*transfer2 model:
    // they carry the shape and (optionally) the transfer2 correction, while
    // the caller adds a transfer1 factor that is shared by every category of
    // a group (hence "Pub" = the public parameters come from transfer1).
    //
    //   DYTheoryPub_<t2>     bare DY theory shape (RooDYCore), no parameters
    //                        at all and no category dependence
    //   DYTheoryModPub_<t2>  the same shape with the MC-based, per-category
    //                        correction applied (like DYTheoryMod_<t2>)
    //   (_t2 is the transfer2 variant, "lau" or "cheb")
    RooAbsPdf* getDYTheoryPub(std::string prefix);
    RooAbsPdf* getDYTheoryModPub(std::string prefix, std::string variant,
                                 int order, std::string cat = "");
    // 2Exp_pub: the Run-2 sum of two exponentials (f, a1, a2) used as a core.
    RooAbsPdf* get2ExpPub(std::string prefix);
    // mBW_pub: the modified Breit-Wigner (alpha1, alpha2, alpha3) used as a core.
    RooAbsPdf* getMBWPpub(std::string prefix);
    RooAbsPdf* getDYChebychev(std::string prefix, int order);
    RooAbsPdf* getDYPowerLaw(std::string prefix, int order);
    RooAbsPdf* getDYLaurent(string prefix, int order);
    RooAbsPdf* getDYBernBernstein(std::string prefix, int order);
    RooAbsPdf* getDYBernChebychev(std::string prefix, int order);
    RooAbsPdf* getDYBernPowerLaw(std::string prefix, int order);
    RooAbsPdf* getDYBernLaurent(string prefix, int order);
    RooAbsPdf* getDYExpChebychev(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getDYExpPowerLaw(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getDYExpLaurent(string prefix, int order, string cat = "");
    RooAbsPdf* getDYPowChebychev(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getDYPowPowerLaw(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getDYPowLaurent(string prefix, int order, string cat = "");
    RooAbsPdf* getDYFewzChebychev(std::string prefix, int order);
    RooAbsPdf* getDYFewzPowerLaw(std::string prefix, int order);
    RooAbsPdf* getDYFewzLaurent(string prefix, int order);    // MC corrected cores: fixed DYCore / DYSplineCore shape multiplied by a
    // per-category Chebyshev correction read from DYshapes/*.csv
    RooAbsPdf* getDYModChebychev(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getDYModPowerLaw(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getDYModLaurent(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getDYFewzModChebychev(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getDYFewzModPowerLaw(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getDYFewzModLaurent(std::string prefix, int order, std::string cat = "");
    RooAbsPdf* getBWZExpPoly(std::string prefix, int order);
    RooAbsPdf* getKeysPdf(string prefix);
    RooAbsPdf* getPdfFromFile(string &prefix);
    RooAbsPdf* getModBreitWigner(string prefix);
    RooAbsPdf* getBWZGamma(string prefix);
    RooAbsPdf* get2Exp(string prefix);
    RooAbsPdf* get2ExpOld3(string prefix);
    RooAbsPdf* get2ExpNew(string prefix, int order);
    RooAbsPdf* get2PowerLaw(string prefix);

    // Alternative reproducible starting points for the 2Exp_new model
    // (f, a1, a2 and, for the higher orders, b1 and c1).
    // Returns false if 'pdf' is not a 2Exp_new pdf.
    bool set2ExpNewInitValues(RooAbsPdf *pdf, unsigned int attempt);

    // Set the parameters of a 2Exp pdf to a starting configuration.
    // The 2Exp model is monotonically falling by construction (see get2Exp),
    // so these are simply different reproducible starting shapes, one per
    // 'attempt'.  Returns false if 'pdf' is not a 2Exp pdf.
    bool set2ExpMonotonicInitValues(RooAbsPdf *pdf, unsigned int attempt);

    // ------------------------------------------------------------------
    // External per-category correction coefficients (transfer2 sum rule)
    // ------------------------------------------------------------------
    // When a non-empty list is set, the DY* builders that create the
    // per-category correction factor
    //
    //     t2(m) = 1 + 0.5 * sum_i a_i f_i(m)
    //
    // consume the entries of the list, in order, instead of creating their
    // own free a_i parameters.  The caller keeps ownership of the objects.
    // fTest.cpp uses this to impose the sum rule
    //
    //     sum_c w_c a_i^c = 0
    //
    // which removes the flat transfer1 <-> transfer2 direction.
    // The list is consumed once: every builder call starts from its first
    // entry again (see clearExternalCorrectionCoefficients).
    void setExternalCorrectionCoefficients(const std::vector<RooAbsReal*>& coefs){
      externalCoefs_ = coefs;
      externalCoefsIndex_ = 0;
    }
    void clearExternalCorrectionCoefficients(){
      externalCoefs_.clear();
      externalCoefsIndex_ = 0;
    }

  private:
   
    // Returns the next externally supplied correction coefficient, or a new
    // free RooRealVar (registered in 'params') when no external list is set
    // or it is exhausted.
    RooAbsReal* nextCorrectionCoefficient(const std::string& name,
                                          double lo, double hi);

    std::vector<RooAbsReal*> externalCoefs_;
    int externalCoefsIndex_;

    vector<string> recognisedPdfTypes;

    map<string,RooAbsPdf*> bkgPdfs;
    map<string,RooAbsPdf*> sbPdfs;
    RooAbsPdf* sigPdf;
    RooAbsReal* sigNorm;
    RooRealVar *bkgYield;
    RooAbsReal *sigYield;
    RooDataSet *keysPdfData;
    double keysPdfRho;

    map<string,RooAbsData*> toyData;
    map<string,RooAbsData*> toyHybridData;
    map<string,RooDataSet*> toyDataSet;
    map<string,RooDataHist*> toyDataHist;

    map<string,RooRealVar*> params;
    map<string,RooFormulaVar*> prods;
    map<string,RooAbsPdf*> utilities;

    RooRealVar *obs_var;
    bool obs_var_set;
    RooRealVar *signalModifier;
    bool signal_modifier_set;
    bool signal_set;
    bool bkgHasFit;
    bool sbHasFit;
    bool keysPdfAttributesSet;
    vector<string> cut_strings;

    RooWorkspace *wsCache;

    int verbosity;

};
#endif
