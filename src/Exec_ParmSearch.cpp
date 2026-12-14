#include "Exec_ParmSearch.h"
#include "CpptrajStdio.h"
#include "DataSet_Parameters.h"

// Exec_ParmSearch::Help()
void Exec_ParmSearch::Help() const
{

}

void Exec_ParmSearch::get_sets(SetArray& paramSets, DataSetList const& DSL, std::string const& setArg)
const
{
  mprintf("\tParameter data set search string: %s\n", setArg.c_str());
  DataSetList sets = DSL.SelectSets( setArg, DataSet::PARAMETERS );
  for (DataSetList::const_iterator it = sets.begin(); it != sets.end(); ++it)
    paramSets.push_back( static_cast<DataSet_Parameters*>( *it ) );
}


// Exec_ParmSearch::Execute()
Exec::RetType Exec_ParmSearch::Execute(CpptrajState& State, ArgList& argIn)
{
  SetArray paramSets;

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
  return CpptrajState::OK;
}
