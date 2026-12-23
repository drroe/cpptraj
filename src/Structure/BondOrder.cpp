#include "BondOrder.h"
#include "../CpptrajStdio.h"
#include "../Topology.h"

using namespace Cpptraj::Structure;

BondOrder::BondOrder() {}

int BondOrder::valenceFromElement(Atom::AtomicElementType elt)
{
  switch (elt) {
    case Atom::HELIUM :
      return 0;
    case Atom::HYDROGEN :
    case Atom::LITHIUM :
    case Atom::FLUORINE :
    case Atom::CHLORINE :
    case Atom::BROMINE :
    case Atom::IODINE :
      return 1;
    case Atom::BERYLLIUM :
    case Atom::OXYGEN :
    case Atom::SULFUR : // special
      return 2;
    case Atom::BORON :
    case Atom::NITROGEN : // special
    case Atom::PHOSPHORUS : // special
      return 3;
    case Atom::CARBON :
      return 4;
    default:
      mprintf("Warning: Unknown valence for element %s\n", Atom::ElementName(elt));
  }
  return -1;
}

int BondOrder::DetermineBondOrders(Topology const& topIn, Frame const& frameIn)
{
  typedef std::vector<int> Iarray;
  //Iarray valences( topIn.Natom(), -1 );

  for (int iat = 0; iat != topIn.Natom(); iat++)
  {
    Atom const& atom = topIn[iat];
    int valence = valenceFromElement( atom.Element() );
    int deficit = valence - atom.Nbonds();
    mprintf("DEBUG: Atom %8s valence %2i deficit %2i\n", topIn.AtomMaskName(iat).c_str(), valence, deficit);
  }
  return 0;
}
