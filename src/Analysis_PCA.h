#ifndef INC_ANALYSIS_PCA_H
#define INC_ANALYSIS_PCA_H
#include "Analysis.h"
/// One stop shop for principal component analysis 
class Analysis_PCA : public Analysis {
  public:
    Analysis_PCA() {}
    DispatchObject* Alloc() const { return (DispatchObject*)new Analysis_PCA(); }
    void Help() const;

    Analysis::RetType Setup(ArgList&, AnalysisSetup&, int);
    Analysis::RetType Analyze();
  private:
    typedef float Real;
    typedef std::vector<Real> Farray;

    int fitAndCenter(Farray&, DataSet_Coords*) const;

    DataSet_Coords* TgtTraj_;
    AtomMask mask_;
    std::string dsname_;
    Farray fit_and_centered_coords_;
};
#endif
