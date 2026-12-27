#ifndef INC_STRUCTURE_BONDORDER_H
#define INC_STRUCTURE_BONDORDER_H
#include <vector>
#include "../Atom.h"
class BondArray;
class Frame;
class Topology;
namespace Cpptraj {
namespace Structure {
/// Used to determine bond orders from existing bonds
class BondOrder {
  public:
    BondOrder();

    enum BondType {SINGLE=0, DOUBLE, TRIPLE, UNKNOWN_ORDER};

    typedef std::vector<int> Iarray;
    // -------------------------------------------
    class BondState {
      public:
        BondState() : a1_(-1), a2_(-1), order_(UNKNOWN_ORDER) {}
        BondState(int a1, int a2, BondType order) :
          a1_(a1), a2_(a2), order_(order) {}

        int A1() const { return a1_; }
        int A2() const { return a2_; }
        BondType Order() const { return order_; }
      private:
        int a1_;
        int a2_;
        BondType order_;
    };

    typedef std::vector<BondState> BArray;
    // -------------------------------------------
    class AtomState {
      public:
        AtomState() : elt_(Atom::UNKNOWN_ELEMENT) {}
        AtomState(Atom::AtomicElementType a) : elt_(a) {}

        unsigned int BondedNumber() const { return bondIdxs_.size(); }
      private:
        Atom::AtomicElementType elt_;
        Iarray bondIdxs_;
    };
    // -------------------------------------------


    int DetermineBondOrders(Topology const&, Frame const&);
  private:
    static const char* BondTypeStr_[];

    static int valenceFromElement(Atom::AtomicElementType);
    static int adjustValence(int&, Atom const&);
    int determine_orders(Topology const&, BondArray const&, Frame const&, Iarray const&);

    int determineBondOrders_ZhangEtAl(Topology const&, Frame const&);
    int determineBondOrders_deficit(Topology const&, Frame const&);

    BArray bonds_;
};
}
}
#endif
