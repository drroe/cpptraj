#include "InChI.h"
#include "CpptrajStdio.h"
#ifdef HASLIBINCHI
#include <vector>
#include "inchi_api.h"
#include "Topology.h"
#include "Structure/BondOrder.h"
#include <cstring> // strncpy
#endif

using namespace Cpptraj;

int InChI::SetFromCoords(Topology const& topIn, Frame const& frameIn)
{
# ifdef HASLIBINCHI
  std::vector<inchi_Atom> iAtoms( topIn.Natom() );
  // Atoms and coordinates
  for (int iat = 0; iat != topIn.Natom(); iat++)
  {
    inchi_Atom& atom = iAtoms[iat];
    const double* XYZ = frameIn.XYZ(iat);
    atom.x = XYZ[0];
    atom.y = XYZ[1];
    atom.z = XYZ[2];
    const char* elName = topIn[iat].ElementName();
    strcpy( atom.elname, elName );
  }
  // Get bond orders
  Cpptraj::Structure::BondOrder BO;
  if (BO.DetermineBondOrders(topIn, frameIn)) return 1;
# else
  mprinterr("Error: Cpptraj was compiled without LIBINCHI - cannot determine InChI strings.\n");
  return 1;
# endif
  return 0;
}
