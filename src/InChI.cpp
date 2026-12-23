#include "InChI.h"
#include <vector>
#ifdef HASLIBINCHI
#include "inchi_api.h"
#endif

using namespace Cpptraj;

int InChI::SetFromCoords(Topology const& topIn, Frame const& frameIn)
{
# ifdef HASLIBINCHI
  std::vector<inchi_Atom> iAtoms;
# else
  mprinerr("Error: Cpptraj was compiled without LIBINCHI - cannot determine InChI strings.\n");
  return 1;
# endif
  return 0;
}
