#ifndef INC_CUDA_RMSD_KABSCH_CUH
#define INC_CUDA_RMSD_KABSCH_CUH
#include "cuda_kabsch.cuh"
/** Calculate best-fit RMSD. Both Tgt and Ref must already be at the origin */
template <typename Real>
//__device__ Real cuda_rmsd_kabsch(const Real* Tgt, const Real* Ref, const Real* Mass, int natom, Real* Rot, Real total_mass)
__device__ Real cuda_rmsd_kabsch(const Real* __restrict__ Tgt,
                                 const Real* __restrict__ Ref,
                                 int natom)
{
  // Use Kabsch algorithm to calculate optimum rotation matrix.
  // U = [(RtR)^.5][R^-1]
  double mwss = 0.0;
  double rot[9];
  for (unsigned int i = 0; i < 9; i++)
    rot[i] = 0;

  // Calculate covariance matrix of Coords and Reference (R = Xt * Ref)

  for (int iat = 0; iat < natom; iat++)
  {
    double xt = static_cast<double>(Tgt[iat * 3    ]);
    double yt = static_cast<double>(Tgt[iat * 3 + 1]);
    double zt = static_cast<double>(Tgt[iat * 3 + 2]);
    double xr = static_cast<double>(Ref[iat * 3    ]);
    double yr = static_cast<double>(Ref[iat * 3 + 1]);
    double zr = static_cast<double>(Ref[iat * 3 + 2]);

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
  //Kabsch<double>(rot, sig3, Rot, Eigenvalue);
  cKabsch<double>(rot, sig3, Eigenvalue);

  // E=E0-sqrt(mu1)-sqrt(mu2)-sig3*sqrt(mu3) 
  Real rms_return = static_cast<Real>(
                      mwss - sqrt(fabs(Eigenvalue[0])) 
                           - sqrt(fabs(Eigenvalue[1]))
                           - (sig3*sqrt(fabs(Eigenvalue[2]))));
  if (rms_return<0) {
    //mprinterr("RMS returned is <0 before sqrt, setting to 0 (%f)\n", rms_return);
    rms_return = 0.0;
  } else {
    Real total_mass = static_cast<Real>( natom );
    rms_return = sqrt((2.0*rms_return)/total_mass);
  }
  //DEBUG
  //printRotTransInfo(U,Trans);
  //fprintf(stdout,"RMS is %lf\n",rms_return);

  return rms_return;
}

/** Calculate best-fit RMSD. Both Tgt and Ref must already be at the origin */
template <typename Real>
//__device__ Real cuda_rmsd_kabsch(const Real* Tgt, const Real* Ref, const Real* Mass, int natom, Real* Rot, Real total_mass)
__device__ Real cuda_mw_rmsd_kabsch(const Real* __restrict__ Tgt,
                                    const Real* __restrict__ Ref,
                                    const Real* __restrict__ Mass,
                                    int natom)
{
  // Use Kabsch algorithm to calculate optimum rotation matrix.
  // U = [(RtR)^.5][R^-1]
  double mwss = 0.0;
  double rot[9];
  for (unsigned int i = 0; i < 9; i++)
    rot[i] = 0;

  // Calculate covariance matrix of Coords and Reference (R = Xt * Ref)
  Real total_mass = 0;
  for (int iat = 0; iat < natom; iat++)
  {
    double xt = static_cast<double>(Tgt[iat * 3    ]);
    double yt = static_cast<double>(Tgt[iat * 3 + 1]);
    double zt = static_cast<double>(Tgt[iat * 3 + 2]);
    double xr = static_cast<double>(Ref[iat * 3    ]);
    double yr = static_cast<double>(Ref[iat * 3 + 1]);
    double zr = static_cast<double>(Ref[iat * 3 + 2]);

    double atom_mass = static_cast<double>( Mass[iat] );
    total_mass += Mass[iat];

    mwss += atom_mass * ( (xt*xt)+(yt*yt)+(zt*zt)+(xr*xr)+(yr*yr)+(zr*zr) );
    // Calculate the Kabsch matrix: R = (rij) = Sum(yni*xnj)
    rot[0] += atom_mass*xt*xr;
    rot[1] += atom_mass*xt*yr;
    rot[2] += atom_mass*xt*zr;

    rot[3] += atom_mass*yt*xr;
    rot[4] += atom_mass*yt*yr;
    rot[5] += atom_mass*yt*zr;

    rot[6] += atom_mass*zt*xr;
    rot[7] += atom_mass*zt*yr;
    rot[8] += atom_mass*zt*zr;
  }
  mwss *= 0.5;    // E0 = 0.5*Sum(xn^2+yn^2) 

  double sig3;
  double Eigenvalue[3];
  // calculate Kabsch matrix multiplied by its transpose: RtR
  //Kabsch<double>(rot, sig3, Rot, Eigenvalue);
  cKabsch<double>(rot, sig3, Eigenvalue);

  // E=E0-sqrt(mu1)-sqrt(mu2)-sig3*sqrt(mu3) 
  Real rms_return = static_cast<Real>(
                      mwss - sqrt(fabs(Eigenvalue[0])) 
                           - sqrt(fabs(Eigenvalue[1]))
                           - (sig3*sqrt(fabs(Eigenvalue[2]))));
  if (rms_return<0) {
    //mprinterr("RMS returned is <0 before sqrt, setting to 0 (%f)\n", rms_return);
    rms_return = 0.0;
  } else {
    rms_return = sqrt((2.0*rms_return)/total_mass);
  }
  //DEBUG
  //printRotTransInfo(U,Trans);
  //fprintf(stdout,"RMS is %lf\n",rms_return);

  return rms_return;
}

#endif
