#ifndef INC_EXEC_MODXNA_H
#define INC_EXEC_MODXNA_H
#include "Exec.h"
#include "Structure/ModularRes.h"
class DataSet_Coords;
/// Implement ModXNA 
class Exec_ModXNA : public Exec {
  public:
    Exec_ModXNA() : Exec(COORDS) {}
    void Help() const;
    DispatchObject* Alloc() const { return (DispatchObject*)new Exec_ModXNA(); }
    RetType Execute(CpptrajState&, ArgList&);
  private:
    DataSet_Coords* load_fragment(DataSetList&, std::string const&, std::string const&, std::string const&) const;

    Cpptraj::Structure::ModularRes modxna_;
};
#endif
