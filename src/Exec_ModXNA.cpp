#include "Exec_ModXNA.h"
#include "CpptrajStdio.h"
#include "DataIO_Coords.h"

// Exec_ModXNA::Help()
void Exec_ModXNA::Help() const
{

}

// Exec_ModXNA::Execute()
Exec::RetType Exec_ModXNA::Execute(CpptrajState& State, ArgList& argIn)
{
  std::string name = argIn.GetStringKey("name");
  std::string dir = argIn.GetStringKey("dir");
  std::string outfile = argIn.GetStringKey("out");

  std::string backbone = argIn.GetStringNext();
  std::string sugar    = argIn.GetStringNext();
  std::string base     = argIn.GetStringNext();

  if (name.empty()) {
    mprinterr("Error: modxna requires output residue name 'name <resname>'\n");
    return CpptrajState::ERR;
  }
  if (backbone.empty()) {
    mprinterr("Error: No backbone fragment specified.\n");
    return CpptrajState::ERR;
  }
  if (sugar.empty()) {
    mprinterr("Error: No sugar fragment specified.\n");
    return CpptrajState::ERR;
  }
  if (base.empty()) {
    mprinterr("Error: No base fragment specified.\n");
    return CpptrajState::ERR;
  }

  // Determine data directory if needed
  if (dir.empty()) {
    // Check if the MODXNA env var is set.
    const char* env = getenv("MODXNA");
    if (env != 0) {
      //mprintf("Info: Using parameter file defined by $MODXNA environment variable.\n");
      dir.assign(env);
      mprintf("Info: Parameter file path from MODXNA variable: '%s'\n", dir.c_str());
    } 
    // Check if AMBERHOME is set.
    if (dir.empty()) {
      env = getenv("AMBERHOME");
      if (env != 0) {
        dir.assign(env);
        dir += "/dat/modXNA";
      }
      mprintf("Info: Parameter file path from AMBERHOME variable: '%s'\n", dir.c_str());
    }
    // Last, use CPPTRAJHOME
    //if (karpluspath.empty()) {
    //  env = getenv("CPPTRAJHOME");
    //  if (env != 0) {
    //    karpluspath.assign(env);
    //    karpluspath += "/dat/Karplus.txt";
    //  }
    //  mprintf("Info: Parameter file path from CPPTRAJHOME variable: '%s'\n", karpluspath.c_str());
    //}
    // If no path, bail out
    if (dir.empty()) {
      mprinterr("Error: Either the MODXNA or AMBERHOME env. variables must be set.\n");
      return CpptrajState::ERR;
    }
  }

  // Info
  mprintf("    MODXNA: %s = backbone %s, sugar %s, base %s\n", name.c_str(), backbone.c_str(), sugar.c_str(), base.c_str());
  mprintf("\tModXNA directory: %s\n", dir.c_str());
  if (!outfile.empty())
    mprintf("\tOutput to file %s\b", outfile.c_str());

  // Load up each fragment
  DataSetList fragments;

  DataSet_Coords* fragment_bb = load_fragment(fragments, dir, "backbone", backbone);
  if (fragment_bb == 0) return CpptrajState::ERR;
  //mprintf("\tBackbone fragment: %s\n", fragment_bb->legend());
  DataSet_Coords* fragment_sugar = load_fragment(fragments, dir, "sugar", sugar);
  if (fragment_sugar == 0) return CpptrajState::ERR;
  DataSet_Coords* fragment_base = load_fragment(fragments, dir, "base", base);
  if (fragment_base == 0) return CpptrajState::ERR;

  return CpptrajState::OK;
}

DataSet_Coords* Exec_ModXNA::load_fragment(DataSetList& fragments,
                                           std::string const& dir, std::string const& subdir, std::string const& fragName)
const
{
  std::string fname = dir + "/lib_" + subdir + "/" + fragName + ".mol2";
  mprintf("\tLoading %s fragment from %s\n", subdir.c_str(), fname.c_str());

  DataIO_Coords infile;
  if (infile.ReadData(fname, fragments, subdir)) {
    mprinterr("Error: Failed to load %s fragment from file %s\n", subdir.c_str(), fname.c_str());
    return 0;
  }

  DataSet* ds = infile.added_back();
  if (ds->Group() != DataSet::COORDINATES) {
    mprinterr("Internal Error: Exec_ModXNA::load_fragment(): Set '%s' is not coordinates\n", ds->legend());
    return 0;
  }
  return static_cast<DataSet_Coords*>( ds );
}
