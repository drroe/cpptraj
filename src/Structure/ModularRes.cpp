#include "ModularRes.h"
#include "../BufferedLine.h"
#include "../CpptrajStdio.h"
#include "../StringRoutines.h"

using namespace Cpptraj::Structure;

/** CONSTRUCTOR */
ModularRes::ModularRes() {}

/** Read residue to fragment map */
int ModularRes::ReadFragMap(std::string const& fnameIn) {
  if (fnameIn.empty()) {
    mprinterr("Internal Error: ModularRes::ReadFragMap(): Filename is null.\n");
    return 1;
  }
  BufferedLine infile;
  if (infile.OpenFileRead(fnameIn)) {
    mprinterr("Error: Could not open residue-fragment map file %s\n", fnameIn.c_str());
    return 1;
  }

  const char* ptr = infile.Line();
  while (ptr != 0) {
    if (ptr[0] == '%') {
      // Line contains a command
      Sarray tokens = SplitString( std::string(ptr), " \t" );
      std::string cmd = ToLower( tokens[0] );
      if (cmd == "%version") {
        mprintf("\tMODULAR DATA FILE %s VERSION %s\n", fnameIn.c_str(), tokens[1].c_str());
      } else {
        mprintf("Warning: Unrecognized command in file '%s' : %s\n", fnameIn.c_str(), tokens[0].c_str());
      }
    } else if (ptr[0] != '#') {
      mprintf("DEBUG: %s\n", ptr);
    }
  }

  return 0;
}
