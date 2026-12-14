#ifndef INC_EXEC_MODXNA_H
#define INC_EXEC_MODXNA_H
#include "Exec.h"
/// Implement ModXNA 
class Exec_ModXNA : public Exec {
  public:
    Exec_ModXNA() : Exec(GENERAL) {}
    void Help() const;
    DispatchObject* Alloc() const { return (DispatchObject*)new Exec_ModXNA(); }
    RetType Execute(CpptrajState&, ArgList&);
};
#endif
