#include "AssociatedData_InChI.h"
#include "CpptrajStdio.h"
#include "ArgList.h"

const char* AssociatedData_InChI::HelpText = "";

int AssociatedData_InChI::ProcessAdataArgs(ArgList& argIn) {

  return 0;
}

void AssociatedData_InChI::Ainfo() const {
  if (!INCHI_.InChI_str().empty())
    mprintf(" (InChI: %s)", INCHI_.InChI_str().c_str());
  return;
}
