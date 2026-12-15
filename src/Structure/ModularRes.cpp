#include "ModularRes.h"
#include "../BufferedLine.h"
#include "../CpptrajStdio.h"
#include "../StringRoutines.h"
#include <cstdlib> //getenv

using namespace Cpptraj::Structure;

/** CONSTRUCTOR */
ModularRes::ModularRes() {}

/** Set the data directory. */
int ModularRes::SetDataDir(std::string const& dirIn) {
  sourceDir_ = dirIn;
  if (sourceDir_.empty()) {
    // Check if the MODXNA env var is set.
    const char* env = getenv("MODXNA");
    if (env != 0) {
      //mprintf("Info: Using parameter file defined by $MODXNA environment variable.\n");
      sourceDir_.assign(env);
      mprintf("Info: Parameter file path from MODXNA variable: '%s'\n", sourceDir_.c_str());
    } 
    // Check if AMBERHOME is set.
    if (sourceDir_.empty()) {
      env = getenv("AMBERHOME");
      if (env != 0) {
        sourceDir_.assign(env);
        sourceDir_ += "/dat/modXNA";
      }
      mprintf("Info: Parameter file path from AMBERHOME variable: '%s'\n", sourceDir_.c_str());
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
    if (sourceDir_.empty()) {
      mprinterr("Error: Either the MODXNA or AMBERHOME env. variables must be set.\n");
      return 1;
    }
  }
  return 0;
}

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
