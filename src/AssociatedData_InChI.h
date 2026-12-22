#ifndef INC_ASSOCIATEDDATA_INCHI_H
#define INC_ASSOCIATEDDATA_INCHI_H
#include "AssociatedData.h"
#include "InChI.h"
/// For holding an InChI string 
class AssociatedData_InChI : public AssociatedData {
  public:
    /// Empty CONSTRUCTOR
    AssociatedData_InChI() : AssociatedData(INCHI) {}
    // ----- Inherited functions -------
    static const char* HelpText;
    int ProcessAdataArgs(ArgList&);
    AssociatedData* Copy() const { return new AssociatedData_InChI(*this); }
    void Ainfo() const;
    // ---------------------------------
    Cpptraj::InChI const& InChI_data() const { return INCHI_; }

    void Set_InChI(Cpptraj::InChI const& i) { INCHI_ = i; }
  private:
    Cpptraj::InChI INCHI_; 
};
#endif
