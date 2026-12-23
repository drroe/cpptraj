#ifndef INC_CPPTRAJ_INCHI_H
#define INC_CPPTRAJ_INCHI_H
#include <string>
class Topology;
class Frame;
namespace Cpptraj {
/// Internal InChI string representation and routines
class InChI {
  public:
    InChI() {}
    /// CONSTRUCTOR - string and key
    InChI(std::string const& s, std::string const& k) : inchi_(s), inchikey_(k) {}

    int SetFromCoords(Topology const&, Frame const&);

    std::string const& InChI_str() const { return inchi_; }
    std::string const& InChI_key() const { return inchikey_; }
    bool empty() const { return (inchi_.empty() && inchikey_.empty()); }
  private:
    std::string inchi_;
    std::string inchikey_;
};
}
#endif
