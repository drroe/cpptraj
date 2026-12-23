#include "Exec_ModXNA.h"
#include "CpptrajStdio.h"
#include "InChI.h"

// Exec_ModXNA::Help()
void Exec_ModXNA::Help() const
{

}

// Exec_ModXNA::Execute()
Exec::RetType Exec_ModXNA::Execute(CpptrajState& State, ArgList& argIn)
{
  std::string name = argIn.GetStringKey("name");
  // Make sure this residue doesn't already exist
  DataSet* ds = State.DSL().CheckForSet(MetaData(name));
  if (ds != 0) {
    mprinterr("Error: Name '%s' already in use.\n", name.c_str());
    return CpptrajState::ERR;
  }
  std::string datadir = argIn.GetStringKey("dir");
  std::string outfile = argIn.GetStringKey("out");
  bool is_3cap = argIn.hasKey("3cap");
  bool is_5cap = argIn.hasKey("5cap");
  bool is_mono = argIn.hasKey("mono");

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
  // Set options
  modxna_.Set3cap( is_3cap );
  modxna_.Set5cap( is_5cap );
  modxna_.SetMonophosphate( is_mono );

  // Info
  mprintf("    MODXNA: %s = backbone %s, sugar %s, base %s\n", name.c_str(), backbone.c_str(), sugar.c_str(), base.c_str());
  mprintf("\tModXNA directory: %s\n", dir.c_str());
  if (!outfile.empty())
    mprintf("\tOutput to file %s\b", outfile.c_str());
  if (is_3cap)
    mprintf("\tResidue will be 3'-terminal.\n");
  if (is_5cap)
    mprintf("\tResidue will be 5' terminal.\n");
  if (is_mono) // FIXME only 5cap?
    mprintf("\tResidue will be monophosphate.\n");

  DataSet_Coords* crdout = modxna_.RunModXNA(name, backbone, sugar, base);
  if (crdout == 0) return CpptrajState::ERR;
# ifdef HASLIBINCHI
  Cpptraj::InChI INCHI;
  Frame frm = crdout->AllocateFrame();
  crdout->GetFrame(0, frm);
  INCHI.SetFromCoords(crdout->Top(), frm);
# endif
  if (modxna_.MoveResSetsToDSL(State.DSL())) return CpptrajState::ERR;

  return CpptrajState::OK;
}
