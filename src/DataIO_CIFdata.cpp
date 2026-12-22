#include "DataIO_CIFdata.h"
#include "AssociatedData_InChI.h"
#include "CIFfile.h"
#include "CpptrajStdio.h"
#include "StringRoutines.h" // convertToDouble

/// CONSTRUCTOR
DataIO_CIFdata::DataIO_CIFdata()
{

}

// DataIO_CIFdata::ID_DataFormat()
bool DataIO_CIFdata::ID_DataFormat(CpptrajFile& infile)
{
  return CIFfile::ID_CIF(infile);
}

// DataIO_CIFdata::ReadHelp()
void DataIO_CIFdata::ReadHelp()
{

}

// DataIO_CIFdata::processReadArgs()
int DataIO_CIFdata::processReadArgs(ArgList& argIn)
{

  return 0;
}

// DataIO_CIFdata::ReadData()
int DataIO_CIFdata::ReadData(FileName const& fname, DataSetList& dsl, std::string const& dsname)
{
  CIFfile infile;
  if (infile.Read(fname, debug_)) {
    mprinterr("Error: Could not open CIF file %s\n", fname.full());
    return 1;
  }
  enum ColTypes { NAME=0, TYPE, CHARGE, X, Y, Z, NTYPES };
  static const char* ColKeys[] = { "atom_id", "type_symbol", "charge",
                                   "model_Cartn_x", "model_Cartn_y", "model_Cartn_z", 0 };
  std::vector<int> Idxs((unsigned int)NTYPES, 0);
  //infile.ListAllData(); // DEBUG
  for (CIFfile::const_iterator it = infile.begin(); it != infile.end(); ++it)
  {
    mprintf("DEBUG: CIF %li : %s\n", it - infile.begin(), it->DataName().c_str());
    CIFfile::DataBlock const& chem_comp_atom = it->GetDataBlock("_chem_comp_atom");
    if (chem_comp_atom.empty()) {
      mprintf("Warning: CIF data %s does not contain '_chem_comp_atom'\n", it->DataName().c_str());
      continue;
    }
    // Get essential columns
    int nerr = 0;
    for (int idx = 0; idx != (int)NTYPES; idx++) {
      Idxs[idx] = chem_comp_atom.ColumnIndex( ColKeys[idx] );
      if (Idxs[idx] == -1) {
        mprinterr("Error: Key '%s' not found in _chem_comp_atom block for %s\n",
                  ColKeys[idx], it->DataName().c_str());
        nerr++;
      }
    }
    if (nerr > 0) continue;
    // Create the topology and coordinates
    DataSet_Coords* crdset = static_cast<DataSet_Coords*>( dsl.AddSet(DataSet::COORDS, MetaData(dsname, it->DataName())) );
    if (crdset == 0) {
      mprinterr("Error: Could not create COORDS set for %s[%s]\n", dsname.c_str(), it->DataName().c_str());
      return 1;
    }
    Topology& topIn = *(crdset->TopPtr());
    Frame frmIn( chem_comp_atom.Ndata() );
    frmIn.ClearAtoms();
    // Read topology
    Residue res(it->DataName(), 1, ' ', "");
    for (CIFfile::DataBlock::data_it line = chem_comp_atom.begin(); line != chem_comp_atom.end(); ++line)
    {
      double XYZ[3];
      XYZ[0] = convertToDouble( (*line)[ Idxs[X] ] );
      XYZ[1] = convertToDouble( (*line)[ Idxs[Y] ] );
      XYZ[2] = convertToDouble( (*line)[ Idxs[Z] ] );
      frmIn.AddXYZ( XYZ );

      char Elt[3];
      Elt[2] = '\0';
      std::string const& eltStr = (*line)[ Idxs[TYPE] ];
      Elt[0] = eltStr[0];
      if (eltStr.size() > 1 && isalpha(eltStr[1]))
        Elt[1] = eltStr[1];
      else
        Elt[1] = '\0';
      Atom atom( (*line)[ Idxs[NAME] ], Elt );
      atom.SetCharge( convertToDouble( (*line)[ Idxs[CHARGE] ] ) );
      topIn.AddTopAtom( atom, res );
      //mprintf("DEBUG:\t\t%8.3f %8.3f %8.3f %4s %2s %f\n", XYZ[0], XYZ[1], XYZ[2], *(atom.Name()), Elt, atom.Charge());
    }
    // Determine connectivity
    CIFfile::DataBlock const& chem_comp_bond = it->GetDataBlock("_chem_comp_bond");
    if (chem_comp_bond.empty()) {
      mprinterr("Error: _chem_comp_bond block missing from CIF data %s\n", it->DataName().c_str());
      return 1;
    }
    // Get bond columns
    int a1col = chem_comp_bond.ColumnIndex("atom_id_1");
    int a2col = chem_comp_bond.ColumnIndex("atom_id_2");
    if (a1col < 0) {
      mprinterr("Error: Missing atom_id_1 column from _chem_comp_bond block in %s\n", it->DataName().c_str());
      return 1;
    }
    if (a2col < 0) {
      mprinterr("Error: Missing atom_id_2 column from _chem_comp_bond block in %s\n", it->DataName().c_str());
      return 1;
    }
    for (CIFfile::DataBlock::data_it line = chem_comp_bond.begin(); line != chem_comp_bond.end(); ++line)
    {
      int idx1 = topIn.FindAtomInResidue( 0, (*line)[a1col] );
      if (idx1 < 0) {
        mprinterr("Error: Atom %s not found in %s\n", (*line)[a1col].c_str(), it->DataName().c_str());
        return 1;
      }
      int idx2 = topIn.FindAtomInResidue( 0, (*line)[a2col] );
      if (idx2 < 0) {
        mprinterr("Error: Atom %s not found in %s\n", (*line)[a2col].c_str(), it->DataName().c_str());
        return 1;
      }
      topIn.AddBond(idx1, idx2);
    }
    topIn.CommonSetup();
    topIn.Summary(); // DEBUG
    crdset->CoordsSetup( topIn, CoordinateInfo() );
    crdset->Allocate(DataSet::SizeArray(1, 1));
    crdset->AddFrame( frmIn );
    // get the InChI string
    CIFfile::DataBlock const& pdbx_chem_comp_descriptor = it->GetDataBlock("_pdbx_chem_comp_descriptor");
    if (pdbx_chem_comp_descriptor.empty())
      mprintf("Warning: No '_pdbx_chem_comp_descriptor' block in %s\n", it->DataName().c_str());
    else {
      int tcol = pdbx_chem_comp_descriptor.ColumnIndex("type");
      if (tcol < 0)
        mprintf("Warning: No 'type' column in '_pdbx_chem_comp_descriptor' block in %s\n", it->DataName().c_str());
      int dcol =  pdbx_chem_comp_descriptor.ColumnIndex("descriptor");
      if (dcol < 0)
        mprintf("Warning: No 'descriptor' column in '_pdbx_chem_comp_descriptor' block in %s\n", it->DataName().c_str());
      if (tcol > -1 && dcol > -1) {
        std::string istr, ikey;
        for (CIFfile::DataBlock::data_it line = pdbx_chem_comp_descriptor.begin();
                                         line != pdbx_chem_comp_descriptor.end(); ++line)
        {
          if ( (*line)[tcol] == "InChIKey") ikey = (*line)[dcol];
          if ( (*line)[tcol] == "InChI"   ) istr = (*line)[dcol];
        }
        Cpptraj::InChI IN(istr, ikey);
        mprintf("DEBUG: InChI str %s, InChI key %s\n", IN.InChI_str().c_str(), IN.InChI_key().c_str());
        if (!IN.empty()) {
          AssociatedData_InChI ad;
          ad.Set_InChI( IN );
          crdset->AssociateData( &ad );
        }
      }
    }
    // DEBUG - bail out 
    if (it - infile.begin() > 3) break; 
  }

  return 0;
}

// DataIO_CIFdata::WriteHelp()
void DataIO_CIFdata::WriteHelp()
{

}

// DataIO_CIFdata::processWriteArgs()
int DataIO_CIFdata::processWriteArgs(ArgList& argIn)
{

  return 0;
}

// DataIO_CIFdata::WriteData()
int DataIO_CIFdata::WriteData(FileName const& fname, DataSetList const& dsl)
{

  return 1;
}
