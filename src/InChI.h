#ifndef INC_CPPTRAJ_INCHI_H
#define INC_CPPTRAJ_INCHI_H
#include <string>
namespace Cpptraj {
/// Internal InChI string representation and routines
class InChI {
  public:
    InChI() {}

    std::string const& InChI_str() const { return inchi_; }
  private:
    std::string inchi_;
};
}
#endif
