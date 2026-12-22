#ifndef INC_STRUCTURE_MODULARRES_H
#define INC_STRUCTURE_MODULARRES_H
#include <string>
#include <vector>
#include <map>
#include "../DataSetList.h"
class DataSet_Coords;
class DataSet_Parameters;
namespace Cpptraj {
namespace Structure {
/// Class for building modular residues from residue fragments
class ModularRes {
  public:
    /// CONSTRUCTOR
    ModularRes();

    enum FragmentType { BACKBONE=0, SUGAR, BASE, UNKNOWN_FRAGMENT };

    /// Set the data directory. Directory must exist.
    int SetDataDir(std::string const&);
    /// Set the data directory. Potentially fail silently. 
    int SetDataDir(std::string const&, bool);
    /// Set 3' terminal residue
    void Set3cap(bool b) { is_3cap_ = b; }
    /// Set 5' terminal residue
    void Set5cap(bool b) { is_5cap_ = b; }
    void SetMonophosphate(bool b) { is_monophosphate_ = b; }
    /// Read the file containing mapping from PDB residue name to fragments
    int ReadFragMap(std::string const&);
    /// Load a fragment to a COORDS set. Memory does not need to be freed.
    DataSet_Coords* LoadFragment(std::string const&, std::string const&);
    /// Generate template
    DataSet_Coords* GenerateTemplate(std::string const&);
    /// Run the ModXNA procedure. Memory does not need to be freed.
    DataSet_Coords* RunModXNA(std::string const&,
                              std::string const&, std::string const&, std::string const&);
    /// Move constructed residue data sets to the master DSL
    int MoveResSetsToDSL(DataSetList&);
    /// \return pointer to Modxna parameter set
    DataSet_Parameters* ModxnaParm() const { return modxnaParm_; }

    /// \return Data directory
    std::string const& SourceDir() const { return sourceDir_; }
  private:
    typedef std::vector<std::string> Sarray;
    typedef std::pair<std::string, Sarray> ResFragPair;
    typedef std::map<std::string, Sarray> ResFragMap;
    typedef std::pair<std::string, std::string> NameFilePair;
    typedef std::map<std::string, std::string> NameFileMap;

    static const double CHARGE_5CAP_;
    static const double CHARGE_3CAP_;
    static const double CHARGE_O3p_;
    static const char* fragmentStr_[]; ///< KEEP SYNCED WITH FragmentType

    static int copy_charge(DataSet_Coords const*, const char*, const char*,
                           DataSet_Coords*,       const char*, const char*);
    static int adjust_charge(DataSet_Coords*, const char*, const char*, double);
    static int set_charge(DataSet_Coords*, const char*, const char*, double);
    static bool check_sugar_modifications(std::string const&);
    static bool check_base_modifications(std::string const&);
    static DataSet_Coords* copy_coords(DataSet_Coords_REF&, DataSet_Coords*);

    std::string sourceDir_;   ///< Directory containing source fragments
    ResFragMap resFragMap_;   ///< Map PDB residue names to component fragments
    NameFileMap nameFileMap_; ///< Map fragment names to fragment files
    DataSetList fragmentDSL_; ///< Fragment data set list
    DataSetList residueDSL_;  ///< Constructed residue data set list
    Sarray backboneNames_;
    Sarray sugarNames_;
    Sarray baseNames_;
    DataSet_Parameters* modxnaParm_;
    bool is_3cap_;
    bool is_5cap_;
    bool is_monophosphate_;
};
}
}
#endif
