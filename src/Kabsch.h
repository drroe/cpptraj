#ifndef INC_KABSCH_H
#define INC_KABSCH_H
#include "Diag_3x3.h"
/*! \file Kabsch.h
 *  \brief Implementation of the Kabsch algorithm for finding the optimal rotation matrix between two sets of coordinates.
 *  \author DRR : Based off the original Kabsch implementations in PTRAJ/CPPTRAJ Frame class
 */

/// Normalize given vector
template <typename Real>
void normalize(Real* vIn) {
  Real b = 1.0 / sqrt(vIn[0]*vIn[0] + vIn[1]*vIn[1] + vIn[2]*vIn[2]);
  vIn[0] *= b;
  vIn[1] *= b;
  vIn[2] *= b;
} 

/// Calculate optimal rotation matrix from covariance matrix cov using Kabsch method
template <typename Real>
void Kabsch(Real const* cov, Real& sig3, Real* Rot, Real* Eigenvalue)
{
//  static const char* Title1 = "cov1"; // DEBUG
//  mprintf("    %s %16.10f %16.10f %16.10f\n", Title1, cov[0], cov[1], cov[2]); // DEBUG
//  mprintf("    %s %16.10f %16.10f %16.10f\n", Title1, cov[3], cov[4], cov[5]); // DEBUG
//  mprintf("    %s %16.10f %16.10f %16.10f\n", Title1, cov[6], cov[7], cov[8]); // DEBUG
  // calculate Kabsch matrix multiplied by its transpose: RtR
  Real Evector[9];
  Evector[0] = cov[0]*cov[0] + cov[1]*cov[1] + cov[2]*cov[2];
  Evector[1] = cov[0]*cov[3] + cov[1]*cov[4] + cov[2]*cov[5];
  Evector[2] = cov[0]*cov[6] + cov[1]*cov[7] + cov[2]*cov[8];
  Evector[3] = cov[3]*cov[0] + cov[4]*cov[1] + cov[5]*cov[2];
  Evector[4] = cov[3]*cov[3] + cov[4]*cov[4] + cov[5]*cov[5];
  Evector[5] = cov[3]*cov[6] + cov[4]*cov[7] + cov[5]*cov[8];
  Evector[6] = cov[6]*cov[0] + cov[7]*cov[1] + cov[8]*cov[2];
  Evector[7] = cov[6]*cov[3] + cov[7]*cov[4] + cov[8]*cov[5];
  Evector[8] = cov[6]*cov[6] + cov[7]*cov[7] + cov[8]*cov[8];
  // Diagonalize
  //Vec3 Eigenvalue;
  //Real Eigenvalue[3];
  //if (Evector.Diagonalize_Sort( Eigenvalue )) return 0;
  Diag_3x3_Sort<Real>( Evector, Eigenvalue );
//  static const char* Title = "Evector1"; // DEBUG
//  mprintf("    %s %16.10f %16.10f %16.10f\n", Title, Evector[0], Evector[1], Evector[2]); // DEBUG
//  mprintf("    %s %16.10f %16.10f %16.10f\n", Title, Evector[3], Evector[4], Evector[5]); // DEBUG
//  mprintf("    %s %16.10f %16.10f %16.10f\n", Title, Evector[6], Evector[7], Evector[8]); // DEBUG
//  mprintf("    %s: %8.4f %8.4f %8.4f\n", "Evalue1", Eigenvalue[0], Eigenvalue[1], Eigenvalue[2]); // DEBUG
  // a3 = a1 x a2
  Evector[6] = (Evector[1]*Evector[5]) - (Evector[2]*Evector[4]); 
  Evector[7] = (Evector[2]*Evector[3]) - (Evector[0]*Evector[5]); 
  Evector[8] = (Evector[0]*Evector[4]) - (Evector[1]*Evector[3]);
  // Evector dot transpose cov: b = R . ak
  Real bmat[9];
  bmat[0] = Evector[0]*cov[0] + Evector[1]*cov[3] + Evector[2]*cov[6];
  bmat[1] = Evector[0]*cov[1] + Evector[1]*cov[4] + Evector[2]*cov[7];
  bmat[2] = Evector[0]*cov[2] + Evector[1]*cov[5] + Evector[2]*cov[8];
  normalize<Real>(bmat);
  bmat[3] = Evector[3]*cov[0] + Evector[4]*cov[3] + Evector[5]*cov[6];
  bmat[4] = Evector[3]*cov[1] + Evector[4]*cov[4] + Evector[5]*cov[7];
  bmat[5] = Evector[3]*cov[2] + Evector[4]*cov[5] + Evector[5]*cov[8];
  normalize<Real>(bmat+3);
  bmat[6] = Evector[6]*cov[0] + Evector[7]*cov[3] + Evector[8]*cov[6];
  bmat[7] = Evector[6]*cov[1] + Evector[7]*cov[4] + Evector[8]*cov[7];
  bmat[8] = Evector[6]*cov[2] + Evector[7]*cov[5] + Evector[8]*cov[8];
  normalize<Real>(bmat+6);
  // b3 = b1 x b2
  Real cp[3];
  cp[0] = (bmat[1]*bmat[5]) - (bmat[2]*bmat[4]); 
  cp[1] = (bmat[2]*bmat[3]) - (bmat[0]*bmat[5]); 
  cp[2] = (bmat[0]*bmat[4]) - (bmat[1]*bmat[3]);
  //double sig3;
  if ( (cp[0]*bmat[6] + cp[1]*bmat[7] + cp[2]*bmat[8]) < 0.0 )
    sig3 = -1.0;
  else
    sig3 = 1.0;
  bmat[6] = cp[0];
  bmat[7] = cp[1];
  bmat[8] = cp[2];
  // Rot has the best rotation 
  Rot[0] = (Evector[0]*bmat[0]) + (Evector[3]*bmat[3]) + (Evector[6]*bmat[6]);  
  Rot[1] = (Evector[1]*bmat[0]) + (Evector[4]*bmat[3]) + (Evector[7]*bmat[6]);
  Rot[2] = (Evector[2]*bmat[0]) + (Evector[5]*bmat[3]) + (Evector[8]*bmat[6]);

  Rot[3] = (Evector[0]*bmat[1]) + (Evector[3]*bmat[4]) + (Evector[6]*bmat[7]);
  Rot[4] = (Evector[1]*bmat[1]) + (Evector[4]*bmat[4]) + (Evector[7]*bmat[7]);
  Rot[5] = (Evector[2]*bmat[1]) + (Evector[5]*bmat[4]) + (Evector[8]*bmat[7]);

  Rot[6] = (Evector[0]*bmat[2]) + (Evector[3]*bmat[5]) + (Evector[6]*bmat[8]);
  Rot[7] = (Evector[1]*bmat[2]) + (Evector[4]*bmat[5]) + (Evector[7]*bmat[8]);
  Rot[8] = (Evector[2]*bmat[2]) + (Evector[5]*bmat[5]) + (Evector[8]*bmat[8]);
}

/// Calculate Eigenvalues only from covariance matrix cov using Kabsch method
template <typename Real>
void Kabsch(Real const* cov, Real& sig3, Real* Eigenvalue)
{
  // calculate Kabsch matrix multiplied by its transpose: RtR
  Real Evector[9];
  Evector[0] = cov[0]*cov[0] + cov[1]*cov[1] + cov[2]*cov[2];
  Evector[1] = cov[0]*cov[3] + cov[1]*cov[4] + cov[2]*cov[5];
  Evector[2] = cov[0]*cov[6] + cov[1]*cov[7] + cov[2]*cov[8];
  Evector[3] = cov[3]*cov[0] + cov[4]*cov[1] + cov[5]*cov[2];
  Evector[4] = cov[3]*cov[3] + cov[4]*cov[4] + cov[5]*cov[5];
  Evector[5] = cov[3]*cov[6] + cov[4]*cov[7] + cov[5]*cov[8];
  Evector[6] = cov[6]*cov[0] + cov[7]*cov[1] + cov[8]*cov[2];
  Evector[7] = cov[6]*cov[3] + cov[7]*cov[4] + cov[8]*cov[5];
  Evector[8] = cov[6]*cov[6] + cov[7]*cov[7] + cov[8]*cov[8];
  // Diagonalize
  //Vec3 Eigenvalue;
  //Real Eigenvalue[3];
  //if (Evector.Diagonalize_Sort( Eigenvalue )) return 0;
  Diag_3x3_Sort<Real>( Evector, Eigenvalue );
  //Evector.Print("Evector1");
  //Eigenvalue.Print("Evalue1");
  // a3 = a1 x a2
  Evector[6] = (Evector[1]*Evector[5]) - (Evector[2]*Evector[4]); 
  Evector[7] = (Evector[2]*Evector[3]) - (Evector[0]*Evector[5]); 
  Evector[8] = (Evector[0]*Evector[4]) - (Evector[1]*Evector[3]);
  // Evector dot transpose cov: b = R . ak
  Real bmat[9];
  bmat[0] = Evector[0]*cov[0] + Evector[1]*cov[3] + Evector[2]*cov[6];
  bmat[1] = Evector[0]*cov[1] + Evector[1]*cov[4] + Evector[2]*cov[7];
  bmat[2] = Evector[0]*cov[2] + Evector[1]*cov[5] + Evector[2]*cov[8];
  normalize<Real>(bmat);
  bmat[3] = Evector[3]*cov[0] + Evector[4]*cov[3] + Evector[5]*cov[6];
  bmat[4] = Evector[3]*cov[1] + Evector[4]*cov[4] + Evector[5]*cov[7];
  bmat[5] = Evector[3]*cov[2] + Evector[4]*cov[5] + Evector[5]*cov[8];
  normalize<Real>(bmat+3);
  bmat[6] = Evector[6]*cov[0] + Evector[7]*cov[3] + Evector[8]*cov[6];
  bmat[7] = Evector[6]*cov[1] + Evector[7]*cov[4] + Evector[8]*cov[7];
  bmat[8] = Evector[6]*cov[2] + Evector[7]*cov[5] + Evector[8]*cov[8];
  normalize<Real>(bmat+6);
  // b3 = b1 x b2
  Real cp[3];
  cp[0] = (bmat[1]*bmat[5]) - (bmat[2]*bmat[4]); 
  cp[1] = (bmat[2]*bmat[3]) - (bmat[0]*bmat[5]); 
  cp[2] = (bmat[0]*bmat[4]) - (bmat[1]*bmat[3]);
  //double sig3;
  if ( (cp[0]*bmat[6] + cp[1]*bmat[7] + cp[2]*bmat[8]) < 0.0 )
    sig3 = -1.0;
  else
    sig3 = 1.0;
/*
  bmat[6] = cp[0];
  bmat[7] = cp[1];
  bmat[8] = cp[2];
  // Rot has the best rotation 
  Rot[0] = (Evector[0]*bmat[0]) + (Evector[3]*bmat[3]) + (Evector[6]*bmat[6]);  
  Rot[1] = (Evector[1]*bmat[0]) + (Evector[4]*bmat[3]) + (Evector[7]*bmat[6]);
  Rot[2] = (Evector[2]*bmat[0]) + (Evector[5]*bmat[3]) + (Evector[8]*bmat[6]);

  Rot[3] = (Evector[0]*bmat[1]) + (Evector[3]*bmat[4]) + (Evector[6]*bmat[7]);
  Rot[4] = (Evector[1]*bmat[1]) + (Evector[4]*bmat[4]) + (Evector[7]*bmat[7]);
  Rot[5] = (Evector[2]*bmat[1]) + (Evector[5]*bmat[4]) + (Evector[8]*bmat[7]);

  Rot[6] = (Evector[0]*bmat[2]) + (Evector[3]*bmat[5]) + (Evector[6]*bmat[8]);
  Rot[7] = (Evector[1]*bmat[2]) + (Evector[4]*bmat[5]) + (Evector[7]*bmat[8]);
  Rot[8] = (Evector[2]*bmat[2]) + (Evector[5]*bmat[5]) + (Evector[8]*bmat[8]);*/
}

#endif
