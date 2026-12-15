#include "Exec_ModXNA.h"
#include "CpptrajStdio.h"

// Exec_ModXNA::Help()
void Exec_ModXNA::Help() const
{

}

// Exec_ModXNA::Execute()
Exec::RetType Exec_ModXNA::Execute(CpptrajState& State, ArgList& argIn)
{
  std::string name = argIn.GetStringKey("name");
  std::string datadir = argIn.GetStringKey("dir");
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
  if (modxna_.SetDataDir(datadir)) return CpptrajState::ERR;
  std::string const& dir = modxna_.SourceDir();

  // Info
  mprintf("    MODXNA: %s = backbone %s, sugar %s, base %s\n", name.c_str(), backbone.c_str(), sugar.c_str(), base.c_str());
  mprintf("\tModXNA directory: %s\n", dir.c_str());
  if (!outfile.empty())
    mprintf("\tOutput to file %s\b", outfile.c_str());

  // Load up each fragment
  DataSet_Coords* fragment_bb = modxna_.LoadFragment("backbone", backbone);
  if (fragment_bb == 0) return CpptrajState::ERR;
  //mprintf("\tBackbone fragment: %s\n", fragment_bb->legend());
  DataSet_Coords* fragment_sugar = modxna_.LoadFragment("sugar", sugar);
  if (fragment_sugar == 0) return CpptrajState::ERR;
  DataSet_Coords* fragment_base = modxna_.LoadFragment("base", base);
  if (fragment_base == 0) return CpptrajState::ERR;

  return CpptrajState::OK;
}
