#include "Analysis_PCA.h"
#include "Coords.h"
#include "CpptrajStdio.h"
#include "StringRoutines.h"
#include <cstddef> //size_t
#include "Trajout_Single.h" // DEBUG
//#ifdef CUDA
//# incl ude "cuda_kernels/cuda_coord_covar_matrix.cuh"
//#endif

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
  Farray Mat( frameSize * (frameSize + 1) / 2, 0 );
  Farray Veci( frameSize, 0 );
//  Farray Veci2( frameSize, 0 );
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
    // Covariance matrix calc.
    Real* mat = &Mat[0];
    for (unsigned int ii = 0; ii < frameSize; ii++) {
      const Real Xi = frameBegin[ii];
      // Store veci and veci^2
      Veci[ii]  += Xi;
//      Veci2[ii] += (Xi*Xi);
      for (unsigned int jj = ii; jj < frameSize; jj++) {
        const Real Xj = frameBegin[jj];
        *(mat++) += Xi * Xj;
      }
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
  } // END loop over frames
  // Coord covar matrix
  // Normalize
  Real norm = 1.0 / (Real)Traj->Size();
  for (Farray::iterator it = Veci.begin(); it != Veci.end(); ++it)
    *it *= norm;
//  for (Farray::iterator it = Veci2.begin(); it != Veci2.end(); ++it)
//    *it *= norm;
  for (Farray::iterator it = Mat.begin(); it != Mat.end(); ++it)
    *it *= norm;
  // [Vect^2] - [Vect]^2
//  Farray::iterator v2 = Veci2.begin();
//  for (Farray::iterator v1 = Veci.begin(); v1 != Veci.end(); ++v1)
//    *(v2++) -= ( *v1 * *v1 );
  // Matrix
  Real* mat = &Mat[0];
  for (unsigned int ii = 0; ii < frameSize; ii++) {
    for (unsigned int jj = ii; jj < frameSize; jj++) {
      *mat = (*mat - (Veci[ii] * Veci[jj]));
      ++mat;
    }
  }
/*
  static const unsigned int element_size = 3;
  for (Farray::iterator v1idx2 = Veci.begin(); v1idx2 != Veci.end(); v1idx2 += element_size)
  {
    //if (Mat_->Meta().ScalarType() == MetaData::MWCOVAR)
    //  mass2 = *m2;
    for (unsigned int iidx = 0; iidx < element_size; ++iidx) {
      //M_iterator m1 = m2;
      double Vi = *(v1idx2 + iidx);
      for (Farray::iterator v1idx1 = v1idx2; v1idx1 != Veci.end(); v1idx1 += element_size)
      {
        //if (Mat_->Meta().ScalarType() == MetaData::MWCOVAR)
        //  Mass = sqrt( mass2 * *(m1++) );
        if ( v1idx1 == v1idx2 ) {
          for (unsigned int jidx = iidx; jidx < element_size; ++jidx) {
            *mat = (*mat - (Vi * *(v1idx1 + jidx)));// * Mass;
            ++mat;
          }
        } else {
          for (unsigned int idx = 0; idx < element_size; ++idx) {
            *mat = (*mat - (Vi * *(v1idx1+idx)));// * Mass;
            ++mat;
          }
        }
      }
    }
    //++m2;
  }*/
  // DEBUG
  for (unsigned int yIn = 0; yIn < frameSize; yIn++) {
    for (unsigned int xIn = 0; xIn < frameSize; xIn++) {
      size_t i, j;
      if (yIn > xIn) {
        i = xIn;
        j = yIn;
      } else {
        i = yIn;
        j = xIn;
      }
      long int idx = (long int)((i * frameSize) - (i * (i-1UL) / 2UL) + (j - i));
      mprintf(" %8.3f", Mat[idx]);
    }
    mprintf("\n");
  }
      

    
/*# ifdef CUDA
  Farray covarmat( frameSize * frameSize, 0.0 );
  cuda_coord_covar_matrix(&coords[0], &covarmat[0], Traj->Size(), mask_.Nselected());
  Real* fptr = &covarmat[0];
  for (unsigned int ii = 0; ii < frameSize; ii++) {
    for (unsigned int jj = 0; jj < frameSize; jj++) {
      mprintf(" %8.3f", *fptr);
      fptr++;
    }
    mprintf("\n");
  }
# endif*/
  // DEBUG
  delete stripTrajTop;
  trajout.EndTraj();
  // DEBUG
  return 0;
}
