#ifndef INC_STRUCTURE_MODULARRES_H
#define INC_STRUCTURE_MODULARRES_H
#include <string>
#include <vector>
#include <map>
namespace Cpptraj {
namespace Structure {
/// Class for building modular residues from residue fragments
class ModularRes {
  public:
    /// CONSTRUCTOR
    ModularRes();

    /// Read the file containing mapping from PDB residue name to fragments
    int ReadFragMap(std::string const&);
  private:
    typedef std::vector<std::string> Sarray;
    typedef std::pair<std::string, Sarray> ResFragPair;
    typedef std::map<std::string, Sarray> ResFragMap;

    std::string sourceDir_; ///< Directory containing source fragments
    ResFragMap resFragMap; ///< Map PDB residue names to component fragments
};
}
}
#endif
