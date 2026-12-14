#ifndef INC_EXEC_PARMSEARCH_H
#define INC_EXEC_PARMSEARCH_H
#include "Exec.h"
class DataSet_Parameters;
/// Search a parameter set (or parameter sets) for parameters 
class Exec_ParmSearch : public Exec {
  public:
    Exec_ParmSearch() : Exec(PARM) {}
    void Help() const;
    DispatchObject* Alloc() const { return (DispatchObject*)new Exec_ParmSearch(); }
    RetType Execute(CpptrajState&, ArgList&);
  private:
    typedef std::vector<DataSet_Parameters*> SetArray;

    void get_sets(SetArray&, DataSetList const&, std::string const&) const;
};
#endif
