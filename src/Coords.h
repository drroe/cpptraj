#ifndef INC_CPPTRAJ_COORDS_H
#define INC_CPPTRAJ_COORDS_H
#include "Kabsch.h"
namespace Cpptraj {
namespace Coords {

/** Center coordinates on origin */
template <typename Real> void CenterOnOrigin(Real* Xin, unsigned int natom) {
  unsigned int ncoord = natom * 3;
  Real Trans[3];
  Trans[0] = 0;
  Trans[1] = 0;
  Trans[2] = 0;

  for (unsigned int icrd = 0; icrd < ncoord; icrd += 3) {
    Trans[0] += Xin[icrd  ];
    Trans[1] += Xin[icrd+1];
    Trans[2] += Xin[icrd+2];
  }
  Real inv_mass = 1.0 / (Real)(natom);
  Trans[0] *= inv_mass;
  Trans[1] *= inv_mass;
  Trans[2] *= inv_mass;

  Trans[0] = -Trans[0];
  Trans[1] = -Trans[1];
  Trans[2] = -Trans[2];

  for (unsigned int icrd = 0; icrd < ncoord; icrd += 3) {
    Xin[icrd  ] += Trans[0];
    Xin[icrd+1] += Trans[1];
    Xin[icrd+2] += Trans[2];
  }
}

/** Rotate coordinates. */
template <typename Real> void Rotate(Real* Xin, int natom, const double* Rot)
{
  unsigned int icrd = 0;
  for (int iat = 0; iat != natom; iat++, icrd += 3)
  {
    double x = Xin[icrd  ];
    double y = Xin[icrd+1];
    double z = Xin[icrd+2];
    Xin[icrd  ] = x*Rot[0] + y*Rot[1] + z*Rot[2];
    Xin[icrd+1] = x*Rot[3] + y*Rot[4] + z*Rot[5];
    Xin[icrd+2] = x*Rot[6] + y*Rot[7] + z*Rot[8];
  }
}

/** Calculate best-fit RMSD using Kabsch method. Both Tgt and Ref must already be at the origin. */
template <typename Real> Real RMSD_Fit_Tgt0_Ref0(const Real* Tgt, const Real* Ref, int natom, double* Rot)
{
  // Use Kabsch algorithm to calculate optimum rotation matrix.
  // U = [(RtR)^.5][R^-1]
  double mwss = 0.0;
  double rot[9];
  for (unsigned int i = 0; i < 9; i++)
    rot[i] = 0;

  // Calculate covariance matrix of Coords and Reference (R = Xt * Ref)
  unsigned int icrd = 0;
  for (int iat = 0; iat != natom; iat++, icrd += 3)
  {
    double xt = (double)Tgt[icrd  ];
    double yt = (double)Tgt[icrd+1];
    double zt = (double)Tgt[icrd+2];
    double xr = (double)Ref[icrd  ];
    double yr = (double)Ref[icrd+1];
    double zr = (double)Ref[icrd+2];
//    mprintf("CRD1 %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f\n", xt, yt, zt, xr, yr, zr);

    mwss += ( (xt*xt)+(yt*yt)+(zt*zt)+(xr*xr)+(yr*yr)+(zr*zr) );
    // Calculate the Kabsch matrix: R = (rij) = Sum(yni*xnj)
    rot[0] += xt*xr;
    rot[1] += xt*yr;
    rot[2] += xt*zr;

    rot[3] += yt*xr;
    rot[4] += yt*yr;
    rot[5] += yt*zr;

    rot[6] += zt*xr;
    rot[7] += zt*yr;
    rot[8] += zt*zr;
  }
  
  mwss *= 0.5;    // E0 = 0.5*Sum(xn^2+yn^2) 

  double sig3;
  double Eigenvalue[3];
  // calculate Kabsch matrix multiplied by its transpose: RtR
  Kabsch<double>(rot, sig3, Rot, Eigenvalue);

  // E=E0-sqrt(mu1)-sqrt(mu2)-sig3*sqrt(mu3) 
  double rms_return = mwss - sqrt(fabs(Eigenvalue[0])) 
                           - sqrt(fabs(Eigenvalue[1]))
                           - (sig3*sqrt(fabs(Eigenvalue[2])));
  if (rms_return<0) {
    //mprinterr("RMS returned is <0 before sqrt, setting to 0 (%f)\n", rms_return);
    rms_return = 0.0;
  } else
    rms_return = sqrt((2.0*rms_return)/static_cast<double>(natom));

  return static_cast<Real>(rms_return);
}

}
}
#endif
