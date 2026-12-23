#ifndef INC_STRUCTURE_BONDORDER_H
#define INC_STRUCTURE_BONDORDER_H
#include <vector>
#include "../Atom.h"
class Frame;
class Topology;
namespace Cpptraj {
namespace Structure {
/// Used to determine bond orders from existing bonds
class BondOrder {
  public:
    BondOrder();

    enum BondType {SINGLE=0, DOUBLE, TRIPLE, UNKNOWN_ORDER};

    class BondState {
      public:
        BondState() : a1_(-1), a2_(-1), order_(UNKNOWN_ORDER) {}
      private:
        int a1_;
        int a2_;
        BondType order_;
    };

    typedef std::vector<BondState> BondArray;

    int DetermineBondOrders(Topology const&, Frame const&);
  private:
    int valenceFromElement(Atom::AtomicElementType);

    BondArray bonds_;
};
}
}
#endif
