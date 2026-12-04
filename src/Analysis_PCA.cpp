#include "Analysis_PCA.h"
#include "Coords.h"
#include "CpptrajStdio.h"
#include "StringRoutines.h"
#include <cstddef> //size_t
#include "Trajout_Single.h" // DEBUG

// Analysis_PCA::Help()
void Analysis_PCA::Help() const {

}

// Analysis_PCA::Setup()
Analysis::RetType Analysis_PCA::Setup(ArgList& analyzeArgs, AnalysisSetup& setup, int debugIn)
{
  // Attempt to get coords dataset from datasetlist
  std::string setname = analyzeArgs.GetStringKey("crdset");
  TgtTraj_ = (DataSet_Coords*)setup.DSL().FindCoordsSet( setname );
  if (TgtTraj_ == 0) {
    mprinterr("Error: rms2d: Could not locate COORDS set corresponding to %s\n",
              setname.c_str());
    Help();
    return Analysis::ERR;
  }

  // Get coordinates mask
  std::string maskstr = analyzeArgs.GetStringKey("mask");
  mask_.SetMaskString( maskstr );

  // Data set name
  dsname_ = analyzeArgs.GetStringKey("name");
  if (dsname_.empty())
    dsname_ = setup.DSL().GenerateDefaultName("PCA");

  mprintf("    PCA: Performing principal component analysis on coordinates in '%s'\n", TgtTraj_->legend());
  mprintf("\tAtom selection       : %s\n", mask_.MaskString());
  mprintf("\tOutput data set name : %s\n", dsname_.c_str());

  return Analysis::OK;
}

// Analysis_PCA::Analyze()
Analysis::RetType Analysis_PCA::Analyze() {
  if (TgtTraj_ == 0 || TgtTraj_->Size() < 1) {
    mprinterr("Error: No input frames for PCA.\n");
    return Analysis::ERR;
  }
  // Atom mask
  if (TgtTraj_->Top().SetupIntegerMask( mask_ )) {
    mprinterr("Error: Could not set up atom mask '%s'\n", mask_.MaskString());
    return Analysis::ERR;
  }
  mask_.MaskInfo();
  if (mask_.None()) {
    mprinterr("Error: No atoms selected for mask '%s'\n", mask_.MaskString());
    return Analysis::ERR;
  }
  // Allocate space to hold fit-and-centered coords
  fit_and_centered_coords_.clear();
  size_t coords_size = (TgtTraj_->Size() * mask_.Nselected() * 3);
  mprintf("\tMemory required for fit and centered coords: %s\n", ByteString(coords_size*sizeof(Real), BYTE_DECIMAL).c_str());
  fit_and_centered_coords_.reserve( coords_size );

  if (fitAndCenter(fit_and_centered_coords_, TgtTraj_)) return Analysis::ERR;

  return Analysis::OK;
}

/** Fit and center the coordinates */
int Analysis_PCA::fitAndCenter(Farray& coords, DataSet_Coords* Traj) const {
  Frame frameIn;
  frameIn.SetupFrameFromMask( mask_, Traj->Top().Atoms() );
  size_t frameSize = mask_.Nselected() * 3;
  // DEBUG
  Topology* stripTrajTop = Traj->Top().modifyStateByMask(mask_);
  stripTrajTop->Summary();
  Trajout_Single trajout;
  trajout.InitTrajWrite("temp.crd", ArgList(), DataSetList(), TrajectoryFile::UNKNOWN_TRAJ);
  trajout.SetupTrajWrite(stripTrajTop, CoordinateInfo(), Traj->Size());
  Frame tempout(mask_.Nselected());
  // DEBUG
  // Put selected coordinates into memory
  for (unsigned int idx = 0; idx != TgtTraj_->Size(); idx++) {
    TgtTraj_->GetFrame( idx, frameIn, mask_ );
    for (int ii = 0; ii != frameIn.size(); ii++)
      coords.push_back( frameIn[ii] );
    // Center coords on origin
    Real* frameBegin = &coords[0] + (idx * frameSize);
    Cpptraj::Coords::CenterOnOrigin<Real>(frameBegin, mask_.Nselected());
    // Fit to first frame
    if (idx > 0) {
      double Rot[9];
      Real frmsd = Cpptraj::Coords::RMSD_Fit_Tgt0_Ref0(frameBegin, &coords[0], mask_.Nselected(), Rot);
      mprintf("DEBUG: RM");
      for (unsigned int j = 0; j < 9; j++)
        mprintf(" %11.9f", Rot[j]);
      mprintf("\n");
      Cpptraj::Coords::Rotate(frameBegin, mask_.Nselected(), Rot);
      mprintf("DEBUG: %8u rmsd= %12.4f\n", idx, frmsd);

    }
    // DEBUG
    Real* fptr = frameBegin;
    double* dptr = tempout.xAddress();
    for (int ii = 0; ii < mask_.Nselected(); ii++, fptr += 3, dptr += 3) {
      dptr[0] = (double)fptr[0];
      dptr[1] = (double)fptr[1];
      dptr[2] = (double)fptr[2];
    }
    trajout.WriteSingle(idx, tempout);
  }
  // DEBUG
  delete stripTrajTop;
  trajout.EndTraj();
  // DEBUG
  return 0;
}
