#include "Exec_ParmSearch.h"
#include "CpptrajStdio.h"
#include "DataSet_Parameters.h"

using namespace Cpptraj::Parm;

// Exec_ParmSearch::Help()
void Exec_ParmSearch::Help() const
{

}

/** Get parameter sets from master DataSetList */
void Exec_ParmSearch::get_sets(SetArray& paramSets, DataSetList const& DSL, std::string const& setArg)
const
{
  mprintf("\tParameter data set search string: %s\n", setArg.c_str());
  DataSetList sets = DSL.SelectSets( setArg, DataSet::PARAMETERS );
  for (DataSetList::const_iterator it = sets.begin(); it != sets.end(); ++it)
    paramSets.push_back( static_cast<DataSet_Parameters*>( *it ) );
}


const char* Exec_ParmSearch::searchStr_[] = {
  "bond",
  "angle",
  "dihedral",
  0
};

// Exec_ParmSearch::Execute()
Exec::RetType Exec_ParmSearch::Execute(CpptrajState& State, ArgList& argIn)
{
  SetArray paramSets;
  Sarray types;

  // Get Keywords
  SearchType searchType = UNKNOWN_SEARCH;
  if (argIn.hasKey("bond"))
    searchType = BONDS;
  else if (argIn.hasKey("angle"))
    searchType = ANGLES;
  else if (argIn.hasKey("dih"))
    searchType = DIHEDRALS;

  // Get types
  std::string typesArg = argIn.GetStringKey("types");
  if (!typesArg.empty()) {
    ArgList typesList(typesArg, ",");
    for (int iarg = 0; iarg != typesList.Nargs(); iarg++)
      types.push_back( typesList[iarg] );
  }
  if (!typesArg.empty()) {
    mprintf("\tAtom types:");
    for (Sarray::const_iterator it = types.begin(); it != types.end(); ++it)
      mprintf(" %s", it->c_str());
    mprintf("\n");
  }

  // Base search off types if not specified
  if (searchType == UNKNOWN_SEARCH) {
    if (types.size() == 2)
      searchType = BONDS;
    else if (types.size() == 3)
      searchType = ANGLES;
    else
      searchType = BONDS;
  }
  mprintf("\tSearching for %s parameters.\n", searchStr_[searchType]);

  // Get parameter sets to search
  std::string setArg = argIn.GetStringNext();
  // Always try to at least select something
  if (setArg.empty())
    setArg.assign("*");
  get_sets( paramSets, State.DSL(), setArg );
  setArg = argIn.GetStringNext(); 
  while (!setArg.empty()) {
    get_sets( paramSets, State.DSL(), setArg );
    setArg = argIn.GetStringNext(); 
  }

  if (paramSets.empty()) {
    mprintf("Warning: No parameter sets selected.\n");
    return CpptrajState::OK;
  }
  mprintf("\tParameter sets:");
  for (SetArray::const_iterator it = paramSets.begin(); it != paramSets.end(); ++it) {
    mprintf(" %s", (*it)->legend());
  }
  mprintf("\n");

  // Do the search
  int err = 0;
  for (SetArray::const_iterator it = paramSets.begin(); it != paramSets.end(); ++it) {
    //mprintf("  %s\n", (*it)->legend());
  
    if (searchType == BONDS)
      err += search_bond_params( *it, types );
    else if (searchType == ANGLES)
      err += search_angle_params( *it, types );
  }
  if (err != 0)
    return CpptrajState::ERR;
  return CpptrajState::OK;
}

/// Inline function to convert array of strings to TypeNameHolder
static inline TypeNameHolder toTNH(std::vector<std::string> const& typesIn)
{
  TypeNameHolder typesOut;
  for (std::vector<std::string>::const_iterator it = typesIn.begin(); it != typesIn.end(); ++it)
    typesOut.AddName( NameType( *it ) );
  return typesOut;
}

/** Search for bond parameters */
int Exec_ParmSearch::search_bond_params(DataSet_Parameters const* setIn, Sarray const& typesIn)
const
{
  if (typesIn.size() != 2) {
    mprinterr("Error: Expected 2 atom types for bond search, got %zu\n", typesIn.size());
    return 1;
  }
  TypeNameHolder TNH = toTNH(typesIn);

  ParmHolder<BondParmType>::const_iterator bp = setIn->BP().GetParam( TNH );
  if (bp != setIn->BP().end())
    mprintf("%-2s-%-2s  %7.2f %7.2f %s\n", *TNH[0], *TNH[1], bp->second.Rk(), bp->second.Req(), setIn->legend());

  return 0;
}

/** Search for angle parameters */
int Exec_ParmSearch::search_angle_params(DataSet_Parameters const* setIn, Sarray const& typesIn)
const
{
  if (typesIn.size() != 3) {
    mprinterr("Error: Expected 3 atom types for angle search, got %zu\n", typesIn.size());
    return 1;
  }
  TypeNameHolder TNH = toTNH(typesIn);

  ParmHolder<AngleParmType>::const_iterator ap = setIn->AP().GetParam( TNH );
  if (ap != setIn->AP().end())
    mprintf("%-2s-%-2s-%-2s  %7.2f %7.2f %s\n", *TNH[0], *TNH[1], *TNH[2], ap->second.Tk(), ap->second.Teq(), setIn->legend());

  return 0;
}
