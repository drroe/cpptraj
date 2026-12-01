#include "FrameDist_RMSD.h"
#include "Constants.h"
#include "CpptrajStdio.h"
#include "Kabsch.h"
#include "Frame.h"
#include <cmath>

using namespace Cpptraj;

/** Set reference, center on origin */
/*void FrameDist_RMSD::SetRef(Frame const& frameIn, AtomMask const& maskIn)
{
  Ref_.SetupFrame(maskIn.Nselected());
  Ref_.SetCoordinates(frameIn, maskIn);
  refTrans_ = Ref_.CenterOnOrigin( useMass_ );
}*/

/** Calculate best-fit RMSD. Both Tgt and Ref must already be at the origin */
double FrameDist_RMSD::RMSD_Fit_Tgt0_Ref0(const double* Tgt, const double* Ref, const double* Mass, int natom, double* Rot, double total_mass)
{
  t_total_.Start();

  t_covar_.Start();
  // Use Kabsch algorithm to calculate optimum rotation matrix.
  // U = [(RtR)^.5][R^-1]
  double mwss = 0.0;
  double rot[9];
  for (unsigned int i = 0; i < 9; i++)
    rot[i] = 0;

  // Calculate covariance matrix of Coords and Reference (R = Xt * Ref)
  unsigned int icrd = 0;
  if (useMass_) {
    for (int iat = 0; iat != natom; iat++, icrd += 3)
    {
      double xt = Tgt[icrd  ];
      double yt = Tgt[icrd+1];
      double zt = Tgt[icrd+2];
      double xr = Ref[icrd  ];
      double yr = Ref[icrd+1];
      double zr = Ref[icrd+2];

      // Use atom_mass to hold mass for this atom if specified
      double atom_mass = Mass[iat];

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
  } else {
    for (int iat = 0; iat != natom; iat++, icrd += 3)
    {
      double xt = Tgt[icrd  ];
      double yt = Tgt[icrd+1];
      double zt = Tgt[icrd+2];
      double xr = Ref[icrd  ];
      double yr = Ref[icrd+1];
      double zr = Ref[icrd+2];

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
  }
  mwss *= 0.5;    // E0 = 0.5*Sum(xn^2+yn^2) 
  //DEBUG
  //mprintf("ROT1:\n%lf %lf %lf\n%lf %lf %lf\n%lf %lf %lf\n",
  //          rot[0],rot[1],rot[2],rot[3],rot[4],rot[5],rot[6],rot[7],rot[8]);
  //mprinterr("MWSS: %lf\n",mwss);
  t_covar_.Stop();
  t_findrot_.Start();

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
    rms_return = sqrt((2.0*rms_return)/total_mass);
  t_findrot_.Stop();
  //DEBUG
  //printRotTransInfo(U,Trans);
  //fprintf(stdout,"RMS is %lf\n",rms_return);

  t_total_.Stop();
  return rms_return;
}

/** Calculate best-fit RMSD. Only reference is at the origin. */
double FrameDist_RMSD::RMSD_Fit_Ref0(const double* Tgt, const double* Ref, const double* Mass, int natom, double* Rot, const double* tgtTrans, double total_mass)
{
  t_total_.Start();

  t_covar_.Start();
  // Use Kabsch algorithm to calculate optimum rotation matrix.
  // U = [(RtR)^.5][R^-1]
  double mwss = 0.0;
  //Matrix_3x3 rot(0.0);
  double rot[9];
  for (unsigned int i = 0; i < 9; i++)
    rot[i] = 0;
  // Calculate covariance matrix of Coords and Reference (R = Xt * Ref)
  unsigned int icrd = 0;
  if (useMass_) {
    for (int iat = 0; iat != natom; iat++, icrd += 3)
    {
      double xt = Tgt[icrd  ] + tgtTrans[0];
      double yt = Tgt[icrd+1] + tgtTrans[1];
      double zt = Tgt[icrd+2] + tgtTrans[2];
      double xr = Ref[icrd  ];
      double yr = Ref[icrd+1];
      double zr = Ref[icrd+2];

      // Use atom_mass to hold mass for this atom if specified
      double atom_mass = Mass[iat];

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
  } else {
    for (int iat = 0; iat != natom; iat++, icrd += 3)
    {
      double xt = Tgt[icrd  ] + tgtTrans[0];
      double yt = Tgt[icrd+1] + tgtTrans[1];
      double zt = Tgt[icrd+2] + tgtTrans[2];
      double xr = Ref[icrd  ];
      double yr = Ref[icrd+1];
      double zr = Ref[icrd+2];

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
  }
  mwss *= 0.5;    // E0 = 0.5*Sum(xn^2+yn^2) 
  //DEBUG
  //mprintf("ROT1:\n%lf %lf %lf\n%lf %lf %lf\n%lf %lf %lf\n",
  //          rot[0],rot[1],rot[2],rot[3],rot[4],rot[5],rot[6],rot[7],rot[8]);
  //mprinterr("MWSS: %lf\n",mwss);
  t_covar_.Stop();
  t_findrot_.Start();

  double sig3;
  double Eigenvalue[3];
  // calculate Kabsch matrix multiplied by its transpose: RtR
  Kabsch<double>(rot, sig3, Rot, Eigenvalue);
  //Kabsch<double>(rot, sig3, Eigenvalue); // DEBUG

  // E=E0-sqrt(mu1)-sqrt(mu2)-sig3*sqrt(mu3) 
  double rms_return = mwss - sqrt(fabs(Eigenvalue[0])) 
                           - sqrt(fabs(Eigenvalue[1]))
                           - (sig3*sqrt(fabs(Eigenvalue[2])));
  if (rms_return<0) {
    //mprinterr("RMS returned is <0 before sqrt, setting to 0 (%f)\n", rms_return);
    rms_return = 0.0;
  } else
    rms_return = sqrt((2.0*rms_return)/total_mass);
  t_findrot_.Stop();
  //DEBUG
  //printRotTransInfo(U,Trans);
  //fprintf(stdout,"RMS is %lf\n",rms_return);
/*  t_move_.Start();
  // Tgt is already the origin. Rotate and translate it.
  for (int i = 0; i < Tgt.size(); i+=3) {
    double* XYZ = Tgt.xAddress() + i;
    double x = XYZ[0] + Trans[0];
    double y = XYZ[1] + Trans[1];
    double z = XYZ[2] + Trans[2];
    XYZ[0] = x*Rot[0] + y*Rot[1] + z*Rot[2] + refTrans_[0];
    XYZ[1] = x*Rot[3] + y*Rot[4] + z*Rot[5] + refTrans_[1];
    XYZ[2] = x*Rot[6] + y*Rot[7] + z*Rot[8] + refTrans_[2];
  }
  t_move_.Stop();*/
  t_total_.Stop();
  return rms_return;
}

/** Calculate best-fit RMSD. Neither Tgt or Ref are at the origin. */
//double FrameDist_RMSD::RMSD_Fit(const double* Tgt, const double* Ref, const double* Mass, int natom, double* Rot, const double* tgtTrans, const double* refTrans, double total_mass)
double FrameDist_RMSD::RMSD_Fit(const double* Tgt, const double* Ref, const double* Mass, int natom, const double* tgtTrans, const double* refTrans, double total_mass)
{
  t_total_.Start();

  t_covar_.Start();
  // Use Kabsch algorithm to calculate optimum rotation matrix.
  // U = [(RtR)^.5][R^-1]
  double mwss = 0.0;
  //Matrix_3x3 rot(0.0);
  double rot[9];
  for (unsigned int i = 0; i < 9; i++)
    rot[i] = 0;
  // Calculate covariance matrix of Coords and Reference (R = Xt * Ref)
  unsigned int icrd = 0;
  if (useMass_) {
    for (int iat = 0; iat != natom; iat++, icrd += 3)
    {
      double xt = Tgt[icrd  ] + tgtTrans[0];
      double yt = Tgt[icrd+1] + tgtTrans[1];
      double zt = Tgt[icrd+2] + tgtTrans[2];
      double xr = Ref[icrd  ] + refTrans[0];
      double yr = Ref[icrd+1] + refTrans[1];
      double zr = Ref[icrd+2] + refTrans[2];

      // Use atom_mass to hold mass for this atom if specified
      double atom_mass = Mass[iat];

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
  } else {
    for (int iat = 0; iat != natom; iat++, icrd += 3)
    {
      double xt = Tgt[icrd  ] + tgtTrans[0];
      double yt = Tgt[icrd+1] + tgtTrans[1];
      double zt = Tgt[icrd+2] + tgtTrans[2];
      double xr = Ref[icrd  ] + refTrans[0];
      double yr = Ref[icrd+1] + refTrans[1];
      double zr = Ref[icrd+2] + refTrans[2];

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
  }
  mwss *= 0.5;    // E0 = 0.5*Sum(xn^2+yn^2) 
  //DEBUG
  //mprintf("ROT1:\n%lf %lf %lf\n%lf %lf %lf\n%lf %lf %lf\n",
  //          rot[0],rot[1],rot[2],rot[3],rot[4],rot[5],rot[6],rot[7],rot[8]);
  //mprinterr("MWSS: %lf\n",mwss);
  t_covar_.Stop();
  t_findrot_.Start();

  double sig3;
  double Eigenvalue[3];
  // calculate Kabsch matrix multiplied by its transpose: RtR
//  Kabsch<double>(rot, sig3, Rot, Eigenvalue);
  Kabsch<double>(rot, sig3, Eigenvalue);

  // E=E0-sqrt(mu1)-sqrt(mu2)-sig3*sqrt(mu3) 
  double rms_return = mwss - sqrt(fabs(Eigenvalue[0])) 
                           - sqrt(fabs(Eigenvalue[1]))
                           - (sig3*sqrt(fabs(Eigenvalue[2])));
  if (rms_return<0) {
    //mprinterr("RMS returned is <0 before sqrt, setting to 0 (%f)\n", rms_return);
    rms_return = 0.0;
  } else
    rms_return = sqrt((2.0*rms_return)/total_mass);
  t_findrot_.Stop();
  //DEBUG
  //printRotTransInfo(U,Trans);
  //fprintf(stdout,"RMS is %lf\n",rms_return);
/*  t_move_.Start();
  // Tgt is already the origin. Rotate and translate it.
  for (int i = 0; i < Tgt.size(); i+=3) {
    double* XYZ = Tgt.xAddress() + i;
    double x = XYZ[0] + Trans[0];
    double y = XYZ[1] + Trans[1];
    double z = XYZ[2] + Trans[2];
    XYZ[0] = x*Rot[0] + y*Rot[1] + z*Rot[2] + refTrans_[0];
    XYZ[1] = x*Rot[3] + y*Rot[4] + z*Rot[5] + refTrans_[1];
    XYZ[2] = x*Rot[6] + y*Rot[7] + z*Rot[8] + refTrans_[2];
  }
  t_move_.Stop();*/
  t_total_.Stop();
  return rms_return;
}

/** Calculate translation to the origin. */
void FrameDist_RMSD::CalcTransToOrigin(const double* Tgt, const double* Mass, int natom, double* Trans, double& total_mass)
{
  t_total_.Start();
  // Sanity check
//  if (Tgt.Natom() != Ref_.Natom()) {
//    mprinterr("Internal Error: FrameDist_RMSD::RMSD_Fit(): Tgt #atom (%i) != Ref #atom (%i)\n",
//              Tgt.Natom(), Ref_.Natom());
//    return -1;
//  }

  t_trans_.Start();
  total_mass = 0.0; //, cp[3], sig3, b[9];
  // Rotation will occur around geometric center/center of mass
  //Trans.Zero();
  Trans[0] = 0;
  Trans[1] = 0;
  Trans[2] = 0;
  if (useMass_) {
    unsigned int icrd = 0;
    for (int iat = 0; iat != natom; iat++, icrd += 3)
    {
      double mass = Mass[iat];
      total_mass += mass;
      Trans[0] += (Tgt[icrd  ] * mass);
      Trans[1] += (Tgt[icrd+1] * mass);
      Trans[2] += (Tgt[icrd+2] * mass);
    }
  } else {
    total_mass = (double)natom;
    unsigned int icrd = 0;
    for (int iat = 0; iat != natom; iat++, icrd += 3)
    {
      Trans[0] += Tgt[icrd  ];
      Trans[1] += Tgt[icrd+1];
      Trans[2] += Tgt[icrd+2];
    }
  }
  if (total_mass < Constants::SMALL) {
    mprinterr("Error: FrameDist_RMSD::RMSD_Fit_TgtTrans(): Divide by zero.\n");
    return;
  }
  Trans[0] /= total_mass;
  Trans[1] /= total_mass;
  Trans[2] /= total_mass;
  //mprintf("  FRAME COM1: %f %f %f\n",Trans[0],Trans[1],Trans[2]); //DEBUG

  // Shift to common COM
  //Trans.Neg();
  Trans[0] = -Trans[0];
  Trans[1] = -Trans[1];
  Trans[2] = -Trans[2];
//  Tgt.Translate(Trans);
  //for (int i = 0; i < natom_; i++) {
  //  mprinterr("\tSHIFTED FRAME %i: %f %f %f\n",i,X_[i*3],X_[i*3+1],X_[i*3+2]); //DEBUG
  //  mprinterr("\tSHIFTED REF %i  : %f %f %f\n",i,Ref.X_[i*3],Ref.X_[i*3+1],Ref.X_[i*3+2]); //DEBUG
  //}
  t_trans_.Stop();
  t_total_.Stop();

  //return RMSD_Fit_Ref0(Tgt, Ref, Mass, natom, Rot, Trans, total_mass);
}

/** \return RMSD between Tgt and Ref that is already at the origin. */
double FrameDist_RMSD::RMSD_Fit(Frame const& Tgt,
                                Frame const& Ref,
                                Matrix_3x3& Rot, Vec3& Trans)
//const
{
  double total_mass;
  CalcTransToOrigin(Tgt.xAddress(), Tgt.massAddress(), Tgt.Natom(), Trans.Dptr(), total_mass);
  return RMSD_Fit_Ref0(Tgt.xAddress(), Ref.xAddress(), Tgt.massAddress(), Tgt.Natom(), Rot.Dptr(), Trans.Dptr(), total_mass);
}

void FrameDist_RMSD::PrintTiming() const {
  t_total_.WriteTiming(1, "New RMS total");
  t_trans_.WriteTiming(2, "Trans  ", t_total_.Total());
  t_covar_.WriteTiming(2, "Covar  ", t_total_.Total());
  t_matmult_.WriteTiming(2, "MatMult", t_total_.Total());
  t_diag_.WriteTiming(2, "Diag   ", t_total_.Total());
  t_findrot_.WriteTiming(2, "FindRot", t_total_.Total());
  //t_move_.WriteTiming(2, "Move   ", t_total_.Total());
}
