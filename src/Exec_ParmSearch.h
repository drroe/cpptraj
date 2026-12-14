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
    typedef std::vector<std::string> Sarray;
    typedef std::vector<DataSet_Parameters*> SetArray;
    enum SearchType { BONDS = 0, ANGLES, DIHEDRALS, UNKNOWN_SEARCH };
    /// Keep synced with SearchType
    static const char* searchStr_[];

    void get_sets(SetArray&, DataSetList const&, std::string const&) const;

    int search_bond_params(DataSet_Parameters const*, Sarray const&) const;
    int search_angle_params(DataSet_Parameters const*, Sarray const&) const;
};
#endif
