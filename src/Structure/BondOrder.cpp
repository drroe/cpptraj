#include "BondOrder.h"
#include "../CpptrajStdio.h"
#include "../DistRoutines.h"
#include "../Topology.h"

using namespace Cpptraj::Structure;

BondOrder::BondOrder() {}

const char* BondOrder::BondTypeStr_[] = {
  "single", "double", "triple", "unknown"
};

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

int BondOrder::adjustValence(int& valence, Atom const& atomIn)
{
  std::vector<int> Valences;
  if (atomIn.Element() == Atom::SULFUR) {
    Valences.push_back(4);
    Valences.push_back(6);
  } else if (atomIn.Element() == Atom::PHOSPHORUS) {
    Valences.push_back(5);
  } else {
    mprinterr("Error: Could not adjust valence for atom %s\n", *(atomIn.Name()));
    return 1;
  }
  bool found = false;
  for (std::vector<int>::const_iterator val = Valences.begin(); val != Valences.end(); ++val)
  {
    int deficit = *val - atomIn.Nbonds();
    if (deficit > -1) {
      valence = *val;
      found = true;
      break;
    }
  }
  if (!found) {
    mprinterr("Error: Could not find suitable valence for %s with %i bonds.\n", *(atomIn.Name()), atomIn.Nbonds());
    return 1;
  }
  return 0;
}

/** Entry for determining bond orders. */
int BondOrder::DetermineBondOrders(Topology const& topIn, Frame const& frameIn) {
  return determineBondOrders_ZhangEtAl(topIn, frameIn);
}

/** Determine bond orders using the method of Zhang et al J. Chem. Inform. 2012 */
int BondOrder::determineBondOrders_ZhangEtAl(Topology const& topIn, Frame const& frameIn) {
  bonds_.clear();
  // Load up the atoms
  typedef std::vector<AtomState> Aarray;
  Aarray Atoms;
  Atoms.reserve( topIn.Natom() );

  for (Topology::atom_iterator at = topIn.begin(); at != topIn.end(); ++at)
  {
    Atoms.push_back( AtomState(at->Element()) );
  }

  return 0;
}

/** Detrmine bond orders via covalent deficits */
int BondOrder::determineBondOrders_deficit(Topology const& topIn, Frame const& frameIn)
{
  Iarray Deficits( topIn.Natom(), -1 );

  for (int iat = 0; iat != topIn.Natom(); iat++)
  {
    Atom const& atom = topIn[iat];
    int valence = valenceFromElement( atom.Element() );
    int deficit = valence - atom.Nbonds();
    // If the deficit is negative we have the wrong base valence for this atom.
    if (deficit < 0) {
      if (adjustValence(valence, atom)) return 1;
      deficit = valence - atom.Nbonds();
    }
    mprintf("DEBUG: Atom %8s valence %2i deficit %2i\n", topIn.AtomMaskName(iat).c_str(), valence, deficit);
    Deficits[iat] = deficit;
  }
  // Loop over heavy atom bonds
  bonds_.clear();
  //determine_orders(topIn, topIn.Bonds(), frameIn, Deficits);

  for (int iat = 0; iat != topIn.Natom(); iat++)
  {
    Atom const& atom = topIn[iat];
    if (atom.Element() == Atom::HYDROGEN) continue;
    if (Deficits[iat] == 0) {
      for (Atom::bond_iterator bat = atom.bondbegin(); bat != atom.bondend(); ++bat) {
        if (iat < *bat) {
          if (Deficits[*bat] == 0)
            bonds_.push_back( BondState(iat, *bat, SINGLE) );
          else {
            mprintf("DEBUG: Bond %s (%i) -- %s (%i)\n",
                    topIn.AtomMaskName(iat).c_str(), Deficits[iat],
                    topIn.AtomMaskName(*bat).c_str(), Deficits[*bat]);
            bonds_.push_back( BondState(iat, *bat, UNKNOWN_ORDER ) );
          }
        }
      }
    } else {
      // Atom has a deficit
      for (Atom::bond_iterator bat = atom.bondbegin(); bat != atom.bondend(); ++bat) {
        if (iat < *bat) {
          mprintf("DEBUG: Deficit Bond %s (%i) -- %s (%i)\n",
                  topIn.AtomMaskName(iat).c_str(), Deficits[iat],
                  topIn.AtomMaskName(*bat).c_str(), Deficits[*bat]);
          bonds_.push_back( BondState(iat, *bat, UNKNOWN_ORDER ) );
        }
      }
    }
  }

  for (BArray::const_iterator it = bonds_.begin(); it != bonds_.end(); ++it) {
    mprintf("DEBUG: Bond %s (%i) -- %s (%i) %s\n",
            topIn.AtomMaskName(it->A1()).c_str(), Deficits[it->A1()],
            topIn.AtomMaskName(it->A2()).c_str(), Deficits[it->A2()],
            BondTypeStr_[it->Order()]);
  }

  return 0;
}

int BondOrder::determine_orders(Topology const& topIn, BondArray const& bondsIn,
                                Frame const& frameIn, Iarray const& Deficits)
{
  for (BondArray::const_iterator bnd = bondsIn.begin(); bnd != bondsIn.end(); ++bnd)
  {
    int a1 = bnd->A1();
    int a2 = bnd->A2();

    if (Deficits[a1] == 0 && Deficits[a2] == 0)
      // bond pairs with no deficit are single
      bonds_.push_back( BondState(a1, a2, SINGLE) );
    else {
      // Get the length
      double blen = DIST_NoImage( frameIn.XYZ(a1), frameIn.XYZ(a2) );
      if (Deficits[a1] > 0 && Deficits[a2] > 0) {
        mprintf("DEBUG: Bond %s (%i) -- %s (%i) dist=%f\n",
              topIn.AtomMaskName(a1).c_str(), Deficits[a1],
              topIn.AtomMaskName(a2).c_str(), Deficits[a2],
              blen);
      }
      bonds_.push_back( BondState(a1, a2, UNKNOWN_ORDER) );
    }
  }

  return 0;
}
