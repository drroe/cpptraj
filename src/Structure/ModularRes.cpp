#include "ModularRes.h"
#include "../AssociatedData_Connect.h"
#include "../BufferedLine.h"
#include "../CpptrajStdio.h"
#include "../DataIO_AmberFrcmod.h"
#include "../DataIO_Coords.h"
#include "../DataSet_Parameters.h"
#include "../Exec_Graft.h"
#include "../FileName.h"
#include "../StringRoutines.h"
#include "Builder.h"
#include <cstdlib> //getenv

using namespace Cpptraj::Structure;

/** CONSTRUCTOR */
ModularRes::ModularRes() :
  modxnaParm_(0),
  is_3cap_(false),
  is_5cap_(false),
  is_monophosphate_(false)
{}

/** Corresponds to FragmentType */
const char* ModularRes::fragmentStr_[] = {"backbone", "sugar", "base", "unknown"};

/** Expected charge of a 5-capped nucleotide */
const double ModularRes::CHARGE_5CAP_ = -0.320348;

/** Expected charge of a 3-capped nucleotide */
const double ModularRes::CHARGE_3CAP_ = -0.679652;

/** Charge to set 3-capped O3' to; needed to solve for charge of HO3' */
const double ModularRes::CHARGE_O3p_ = -0.4;

static inline void print_list(const char* desc, std::vector<std::string> const& names)
{
  if (names.empty()) return;
  mprintf("\t%s :", desc);
  for (std::vector<std::string>::const_iterator it = names.begin(); it != names.end(); ++it)
    mprintf(" %s", it->c_str());
  mprintf("\n");
  return;
}

/** Set the data directory. Do not fail silently */
int ModularRes::SetDataDir(std::string const& dirIn) {
  return SetDataDir(dirIn, false);
}

int ModularRes::SetDataDir(std::string const& dirIn, bool fail_silently) {
  sourceDir_ = dirIn;
  if (sourceDir_.empty()) {
    // Check if the MODXNA env var is set.
    const char* env = getenv("MODXNA");
    if (env != 0) {
      //mprintf("Info: Using parameter file defined by $MODXNA environment variable.\n");
      sourceDir_.assign(env);
      sourceDir_ += "/dat";
      mprintf("Info: MODXNA dat dir path from MODXNA variable: '%s'\n", sourceDir_.c_str());
    } 
    // Check if AMBERHOME is set.
    if (sourceDir_.empty()) {
      env = getenv("AMBERHOME");
      if (env != 0) {
        sourceDir_.assign(env);
        sourceDir_ += "/dat/modXNA";
      }
      mprintf("Info: MODXNA dat dir path from AMBERHOME variable: '%s'\n", sourceDir_.c_str());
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
      if (!fail_silently)
        mprinterr("Error: Either the MODXNA or AMBERHOME env. variables must be set.\n");
      return 1;
    }
  }
  // Get all files
  File::NameArray allFiles;
  if (File::GetAllFiles(allFiles, sourceDir_)) {
    mprinterr("Error: Could not get files from '%s'\n", sourceDir_.c_str());
    return 1;
  }
  modxnaParm_ = 0;
  // Store them. Assume the base file name is the fragment name.
  for (File::NameArray::const_iterator it = allFiles.begin(); it != allFiles.end(); ++it)
  {
    // Try to determine the fragment type
    FragmentType ftype = UNKNOWN_FRAGMENT;
    // Special case - the frcmod file
    if (it->Base() == "frcmod.modxna") {
      DataIO_AmberFrcmod frcmodIn;
      if (frcmodIn.ReadData( it->Full(), residueDSL_, "MODXNA")) {
        mprinterr("Error: Could not read MODXNA frcmod file: %s\n", it->full());
        return 1;
      }
      DataSet* pdata = frcmodIn.added_back();
      if (pdata == 0) {
        mprinterr("Error: No data loaded from file %s\n", it->full());
        return 1;
      }
      if (pdata->Type() != DataSet::PARAMETERS) {
        mprinterr("Error: Data loaded from file %s was not parameters.\n", it->full());
        return 1;
      }
      modxnaParm_ = static_cast<DataSet_Parameters*>( pdata );
      mprintf("\tLoaded ModXNA parameter set.\n");
    } else {
      std::size_t found = it->Full().find("lib_backbone");
      if (found != std::string::npos)
        ftype = BACKBONE;
      else {
        found = it->Full().find("lib_sugar");
        if (found != std::string::npos)
          ftype = SUGAR;
        else {
          found = it->Full().find("lib_base");
          if (found != std::string::npos)
            ftype = BASE;
        }
      }
      // Get the fragment name
                  found = it->Base().find( it->Ext() );
      std::string fragname;
      if (found != std::string::npos)
        fragname = it->Base().substr(0, found);
      else
        fragname = it->Base();
      mprintf("\t%s (%8s) %s\n", fragname.c_str(), fragmentStr_[ftype], it->full());
      std::pair<NameFileMap::iterator,bool> ret = nameFileMap_.insert( NameFilePair( fragname, it->Full() ) );
      if (!ret.second) {
        mprinterr("Error: Duplicate fragment name detected (%s)\n", fragname.c_str());
        mprinterr("Error: Original file : %s\n", ret.first->second.c_str());
        mprinterr("Error: Duplicate     : %s\n", it->full());
        return 1;
      }
      // Save the name
      if (ftype == BACKBONE)
        backboneNames_.push_back(fragname);
      else if (ftype == SUGAR)
        sugarNames_.push_back(fragname);
      else if (ftype == BASE)
        baseNames_.push_back(fragname);
    }
  }
  mprintf("\tLoaded %zu fragments from directory %s\n", nameFileMap_.size(), sourceDir_.c_str());
  print_list("Backbone", backboneNames_);
  print_list("Sugar   ", sugarNames_);
  print_list("Base    ", baseNames_);
  return 0;
}

/** Read residue to fragment map */
int ModularRes::ReadFragMap(std::string const& fnameIn) {
  std::string fname;
  if (fnameIn.empty()) {
    //mprinterr("Internal Error: ModularRes::ReadFragMap(): Filename is null.\n");
    //return 1;
    const char* env = getenv("CPPTRAJHOME");
    if (env != 0) {
      fname.assign(env);
      fname += "/dat/PdbModxna.dat";
    }

  } else
    fname = fnameIn;
  if (fname.empty()) {
    mprinterr("Error: No PDB-Modxna file available. Ensure CPPTRAJHOME is set.\n");
    return 1;
  }
  mprintf("Info: PDB-Modxna file path from CPPTRAJHOME variable: '%s'\n", fname.c_str());
  BufferedLine infile;
  if (infile.OpenFileRead(fname)) {
    mprinterr("Error: Could not open PDB-Modxna residue-fragment map file %s\n", fname.c_str());
    return 1;
  }

  const char* ptr = infile.Line();
  while (ptr != 0) {
    if (ptr[0] == '%') {
      // Line contains a command
      Sarray tokens = SplitString( std::string(ptr), " \t" );
      std::string cmd = ToLower( tokens[0] );
      if (cmd == "%version") {
        mprintf("\tMODULAR DATA FILE %s VERSION %s\n", fname.c_str(), tokens[1].c_str());
      } else {
        mprintf("Warning: Unrecognized command in file '%s' : %s\n", fname.c_str(), tokens[0].c_str());
      }
    } else if (ptr[0] != '#') {
      mprintf("DEBUG: %s\n", ptr);
      ArgList argline(ptr, " \t");
      if (argline.Nargs() != 4) {
        mprinterr("Error: Malformed PDB-Modxna residue-fragment map line %i, expected 4 args, got %i\n", argline.Nargs());
        mprinterr("Error: %s\n", ptr);
        return 1;
      }
      Sarray frags;
      frags.push_back( argline[1] );
      frags.push_back( argline[2] );
      frags.push_back( argline[3] );
      std::pair<ResFragMap::iterator, bool> ret = resFragMap_.insert( ResFragPair(argline[0], frags) );
      if (!ret.second) {
        mprintf("Warning: Ignoring duplicate entry for %s in %s\n", argline[0].c_str(), fname.c_str());
      }
    }
    ptr = infile.Line();
  }

  return 0;
}

/** Generate a template COORDS set */
DataSet_Coords* ModularRes::GenerateTemplate(std::string const& resname) {
  // Check the map
  ResFragMap::const_iterator it = resFragMap_.find( resname );
  if (it == resFragMap_.end()) {
    mprintf("\tNo PDB residue name fragment map found for %s\n", resname.c_str());
    return 0;
  }
  mprintf("\tPDB residue name fragment map found for %s : %s %s %s\n", 
          resname.c_str(), it->second[0].c_str(), it->second[1].c_str(), it->second[2].c_str());
  
  return RunModXNA(resname, it->second[0], it->second[1], it->second[2]);
}

/** Load a fragment as a COORDS set. */
DataSet_Coords* ModularRes::LoadFragment(std::string const& desc, std::string const& fragName)
{
  // Check if it has already been loaded
  DataSet* ds = fragmentDSL_.FindSetOfGroup(fragName, DataSet::COORDINATES);
  if (ds != 0) {
    mprintf("\tCached fragment: %s\n", ds->legend());
    return static_cast<DataSet_Coords*>( ds );
  }

  // Load from file
  NameFileMap::const_iterator it = nameFileMap_.find( fragName );
  if (it == nameFileMap_.end()) {
    mprinterr("Error: Could not find file for fragment %s in directory %s\n", fragName.c_str(), sourceDir_.c_str());
    return 0;
  }
  std::string const& fname = it->second;
  mprintf("\tLoading %s fragment from %s\n", desc.c_str(), fname.c_str());

  DataIO_Coords infile;
  if (infile.ReadData(fname, fragmentDSL_, fragName)) {
    mprinterr("Error: Failed to load %s fragment from file %s\n", desc.c_str(), fname.c_str());
    return 0;
  }

  ds = infile.added_back();
  if (ds->Group() != DataSet::COORDINATES) {
    mprinterr("Internal Error: Exec_ModXNA::load_fragment(): Set '%s' is not coordinates\n", ds->legend());
    return 0;
  }
  return static_cast<DataSet_Coords*>( ds );
}

/** Copy charge from atom in mol0 to atom in mol1 */
int ModularRes::copy_charge(DataSet_Coords const* M0,
                            const char* aname0,
                            const char* desc0,
                            DataSet_Coords* M1,
                            const char* aname1,
                            const char* desc1)
{
  int m0idx = M0->Top().FindAtomInResidue(0, aname0);
  if (m0idx < 0) {
    mprinterr("Error: Atom %s not found in %s %s\n", aname0, desc0, M0->legend());
    return 1;
  }
  int m1idx = M1->Top().FindAtomInResidue(0, aname1);
  if (m1idx < 0) {
    mprinterr("Error: Atom %s not found in %s %s\n", aname1, desc1, M1->legend());
    return 1;
  }
  mprintf("\tReplacing %s %s charge %f with %s %s charge %f\n",
          desc1, aname1, M1->Top()[m1idx].Charge(),
          desc0, aname0, M0->Top()[m0idx].Charge());
  M1->TopPtr()->SetAtom(m1idx).SetCharge( M0->Top()[m0idx].Charge() );
  return 0;
}

/** Adjust charge of atom by factor */
int ModularRes::adjust_charge(DataSet_Coords* M1,
                              const char* aname1,
                              const char* desc1,
                              double offset)
{
  int m1idx = M1->Top().FindAtomInResidue(0, aname1);
  if (m1idx < 0) {
    mprinterr("Error: Atom %s not found in %s %s\n", aname1, desc1, M1->legend());
    return 1;
  }
  double newq = M1->Top()[m1idx].Charge() + offset;
  mprintf("\tAdjusting %s %s charge by %f from %f to %f\n",
          desc1, aname1, offset, M1->Top()[m1idx].Charge(), newq);
  M1->TopPtr()->SetAtom(m1idx).SetCharge( newq );
  return 0;
}

/** Set charge of atom to given value. */
int ModularRes::set_charge(DataSet_Coords* M1,
                           const char* aname1,
                           const char* desc1,
                           double dval)
{
  int m1idx = M1->Top().FindAtomInResidue(0, aname1);
  if (m1idx < 0) {
    mprinterr("Error: Atom %s not found in %s %s\n", aname1, desc1, M1->legend());
    return 1;
  }
  mprintf("\tAdjusting %s %s charge from %f to %f\n",
          desc1, aname1, M1->Top()[m1idx].Charge(), dval);
  M1->TopPtr()->SetAtom(m1idx).SetCharge( dval );
  return 0;
}

/** \return true if sugar has modifications */
bool ModularRes::check_sugar_modifications(std::string const& sname)
{
  if (sname == "DC2") return false;
  if (sname == "RC3") return false;
  return true;
}

/** \return true if base has modifications */
bool ModularRes::check_base_modifications(std::string const& bname)
{
  if (bname == "DAA") return false;
  if (bname == "DCC") return false;
  if (bname == "DGG") return false;
  if (bname == "DTT") return false;
  if (bname == "RAA") return false;
  if (bname == "RCC") return false;
  if (bname == "RUU") return false;
  if (bname == "RGG") return false;
  return true;
}

/** Copy coords from input COORDS set to COORDS_REF set. */
DataSet_Coords* ModularRes::copy_coords(DataSet_Coords_REF& crdout, DataSet_Coords* crdin)
{
  crdout.SetMeta( crdin->Meta() );
  if (crdout.CoordsSetup( crdin->Top(), crdin->CoordsInfo() )) {
    mprinterr("Internal Error: ModularRes::copycoords(): Could not allocate temp. COORDS for %s.\n", crdin->legend());
    return 0;
  }
  Frame tmpfrm = crdin->AllocateFrame();
  crdin->GetFrame(0, tmpfrm);
  crdout.AddFrame( tmpfrm );
  return static_cast<DataSet_Coords*>( &crdout );
}

/// Add atom(s) to mask string
static inline void addToMask(std::string& maskStr, std::vector<std::string> const& atoms)
{
  if (atoms.empty()) return;
  if (maskStr.empty())
    maskStr.assign("@");
  else
    maskStr += ",";

  for (std::vector<std::string>::const_iterator it = atoms.begin(); it != atoms.end(); ++it)
  {
    if (it != atoms.begin())
      maskStr += ",";
    maskStr += *it;
  }
}

/** Run the modxna procedure to produce a new residue from 3 fragments */
DataSet_Coords* ModularRes::RunModXNA(std::string const& resnameIn,
                                      std::string const& backbone,
                                      std::string const& sugar,
                                      std::string const& base)
{
  // Residue name and output COORDS set
  std::string resname = resnameIn;
  if (resname.empty()) {
    // TODO random name
    mprinterr("Error: No residue name specified.\n");
    return 0;
  }
  DataSet* ds = residueDSL_.AddSet( DataSet::REF_FRAME, MetaData(resnameIn) );
  if (ds == 0) {
    mprinterr("Error: Could not create modular residue named %s\n", resnameIn.c_str());
    return 0;
  }
  DataSet_Coords* Nucleotide = static_cast<DataSet_Coords*>( ds );

  // Load up each fragment
  DataSet_Coords* fragment_bb0 = LoadFragment("backbone", backbone);
  if (fragment_bb0 == 0) return 0;
  //mprintf("\tBackbone fragment: %s\n", fragment_bb->legend());
  DataSet_Coords* fragment_sugar0 = LoadFragment("sugar", sugar);
  if (fragment_sugar0 == 0) return 0;
  DataSet_Coords* fragment_base0 = LoadFragment("base", base);
  if (fragment_base0 == 0) return 0;
  // DEBUG
  fragmentDSL_.List();

  // Create copies since they may be modified.
  DataSet_Coords_REF FBB, FSUGAR, FBASE;
  DataSet_Coords* fragment_bb    = copy_coords(FBB,    fragment_bb0);
  DataSet_Coords* fragment_sugar = copy_coords(FSUGAR, fragment_sugar0);
  DataSet_Coords* fragment_base  = copy_coords(FBASE,  fragment_base0);
  if (fragment_bb == 0 || fragment_sugar == 0 || fragment_base == 0) return 0;

  // Copy O3' charge from backbone to sugar
  const char* bbatom = 0;
  if (is_5cap_)
    // 5' fragment does not have an O3' atom
    bbatom = "O5'";
  else
    bbatom = "O3'";
  copy_charge(fragment_bb, bbatom, "backbone", fragment_sugar, "O3'", "sugar");
  // Copy base C1' and H1' charges to sugar
  copy_charge(fragment_base, "C1'", "base", fragment_sugar, "C1'", "sugar");
  copy_charge(fragment_base, "H1'", "base", fragment_sugar, "H1'", "sugar");

  // Check for fragment modifications
  bool sugar_has_modifications = check_sugar_modifications( fragment_sugar->Meta().Name() );
  bool base_has_modifications = check_base_modifications( fragment_base->Meta().Name() );
  bool has_modifications = (sugar_has_modifications || base_has_modifications);
  mprintf("\tSugar modified= %i, base modified= %i, has modifications= %i\n",
          (int)sugar_has_modifications,
          (int)base_has_modifications,
          (int)has_modifications);
  // Sugar/base charge corrections
  if (has_modifications) {
    if (base_has_modifications) {
      mprintf("\tApplying chi corrections to sugar.\n");
      adjust_charge(fragment_sugar, "C1'", "sugar", -0.4000);
      adjust_charge(fragment_sugar, "H1'", "sugar",  0.2000);
      mprintf("\tApplying chi corrections to base.\n");
      ModXNA_Info::Sarray HEAD01BASE = fragment_base->Top().Modxna().AtomNames(ModXNA_Info::HEAD);
      adjust_charge(fragment_base, HEAD01BASE.front().c_str(), "base", 0.2000);
    }
    if (sugar_has_modifications) {
      mprintf("\tApplying JCC to sugar.\n");
      adjust_charge(fragment_sugar, "C3'",  "sugar", -0.1750);
      adjust_charge(fragment_sugar, "H3'",  "sugar",  0.1750);
      adjust_charge(fragment_sugar, "C5'",  "sugar", -0.2000);
      adjust_charge(fragment_sugar, "H5'",  "sugar",  0.100);
      adjust_charge(fragment_sugar, "H5''", "sugar",  0.100);
    }
  }

  // If 3-capping fix the atom type of O3' and the name of the H bound to O3'.
  if (is_3cap_) {
    // Get the name of the H bonded to sugar O3'
    int o3_idx = fragment_sugar->Top().FindAtomInResidue(0, "O3'");
    if (o3_idx < 0) {
      mprinterr("Error: No O3' atom found in sugar %s\n", fragment_sugar->legend());
      return 0;
    } else {
      Atom& sugar_O3 = fragment_sugar->TopPtr()->SetAtom(o3_idx);
      int h_idx = -1;
      for (Atom::bond_iterator bat = sugar_O3.bondbegin(); bat != sugar_O3.bondend(); ++bat)
      {
        if (fragment_sugar->Top()[*bat].Element() == Atom::HYDROGEN) {
          if (h_idx != -1) {
            mprinterr("Error: More than 1 hydrogen bonded to sugar O3'.\n");
            return 0;
            h_idx = -1;
          } else {
            h_idx = *bat;
          }
        }
      } // END loop over bonded atoms
      if (h_idx > -1) {
        Atom& sugar_H = fragment_sugar->TopPtr()->SetAtom(h_idx);
        mprintf("\t3CAP: O3' atom name %s, H atom name %s, H atom num %i, H atom type %s\n",
                *(sugar_O3.Name()), *(sugar_H.Name()), h_idx+1, *(sugar_H.Type()));
        if (sugar_H.Type() != "HO") {
          mprintf("Warning: Expected H atom type to be 'HO'. Modifying.\n");
          sugar_H.SetTypeName("HO");
        }
        ModXNA_Info::Sarray TAIL01SUGARSTRIP = fragment_sugar->Top().Modxna().AtomNames(ModXNA_Info::TAILSTRIP);
        if (sugar_H.Name() != TAIL01SUGARSTRIP.front())
          mprintf("Warning: Expected H atom name to be '%s'\n", TAIL01SUGARSTRIP.front().c_str());
        // Change the H atom name in fragment
        sugar_H.SetName("HO3'");
        //fragment_sugar->TopPtr()->ChangeModxna().RenameAtomInMasks(TAIL01SUGARSTRIP.front(), "HO3'");
        // Change the O atom type in fragment
        sugar_O3.SetTypeName("OH");
      }
    } // END O3' found in sugar
  } // END is_3cap

  // Graft base onto the sugar
  std::string sugar_atomsToStrip;
  addToMask(sugar_atomsToStrip, fragment_sugar->Top().Modxna().AtomNames(ModXNA_Info::ANCHORSTRIP));
  addToMask(sugar_atomsToStrip, fragment_sugar->Top().Modxna().AtomNames(ModXNA_Info::HEADSTRIP));
  if (!is_3cap_)
    addToMask(sugar_atomsToStrip, fragment_sugar->Top().Modxna().AtomNames(ModXNA_Info::TAILSTRIP));
  mprintf("\tSugar atoms to strip: %s\n", sugar_atomsToStrip.c_str());
  AtomMask sugarMask;
  sugarMask.SetMaskString( "!(" + sugar_atomsToStrip + ")" );
  fragment_sugar->Top().SetupIntegerMask( sugarMask );
  sugarMask.MaskInfo();

  std::string base_atomsToStrip;
  addToMask(base_atomsToStrip, fragment_base->Top().Modxna().AtomNames(ModXNA_Info::HEADSTRIP));
  mprintf("\tBase atoms to strip: %s\n", base_atomsToStrip.c_str());
  AtomMask baseMask;
  baseMask.SetMaskString( "!(" + base_atomsToStrip + ")" );
  fragment_base->Top().SetupIntegerMask( baseMask );
  baseMask.MaskInfo();

  DataSet_Coords_REF SugarBase;
  SugarBase.SetMeta(MetaData("SugarBase"));
  Exec_Graft Grafter;
  Exec_Graft::Sarray ANCHOR03SUGAR = Exec_Graft::Sarray(1, fragment_sugar->Top().Modxna().AtomMaskString(ModXNA_Info::ANCHOR));
  Exec_Graft::Sarray HEAD01BASE = Exec_Graft::Sarray(1, fragment_base->Top().Modxna().AtomMaskString(ModXNA_Info::HEAD));
  int err = Grafter.Graft(&SugarBase, true,
                fragment_sugar, 0, sugarMask, ANCHOR03SUGAR,
                fragment_base,  0, baseMask,  HEAD01BASE,
                AtomMask(), AtomMask(),
                true, -0.01191,
                true, -0.10489);
  if (err != 0) {
    mprinterr("Error: Graft of sugar and base failed.\n");
    return 0;
  }

  // Graft SugarBase onto backbone
  std::string bb_atomsToStrip;
  bool has_bbcharge = false;
  static const double bbcharge = -0.8832;
  if (!is_5cap_) {
    has_bbcharge = true;
    addToMask(bb_atomsToStrip, fragment_bb->Top().Modxna().AtomNames(ModXNA_Info::HEADSTRIP));
  }

  if (is_5cap_) {
    int sugar_o3p_idx = fragment_sugar->Top().FindAtomInResidue(0, "O3'");
    if (sugar_o3p_idx > 0) {
      // Special case: is_5cap active and sugar has O3' atom. To avoid having
      //               two O3' atoms, rename the one that belongs to the
      //               backbone fragment.
      int o3p_idx = fragment_bb->Top().FindAtomInResidue(0, "O3'");
      if (o3p_idx > -1) {
        mprintf("Info: 5CAP active and sugar has O3' atom.\n"
                "Info: Renaming backbone O3' to avoid clash with sugar O3'.\n");
        fragment_bb->TopPtr()->SetAtom(o3p_idx).SetName("OP3");
      }
    }
  }
  addToMask(bb_atomsToStrip, fragment_bb->Top().Modxna().AtomNames(ModXNA_Info::TAILSTRIP));
  mprintf("\tBackbone atoms to strip: %s\n", bb_atomsToStrip.c_str());
  AtomMask bbMask;
  bbMask.SetMaskString("!(" + bb_atomsToStrip + ")");
  fragment_bb->Top().SetupIntegerMask( bbMask );
  bbMask.MaskInfo();

  //Nucleotide.SetMeta(MetaData("Nucleotide"));
  Exec_Graft::Sarray TAIL01BACKBONE = Exec_Graft::Sarray(1, fragment_bb->Top().Modxna().AtomMaskString(ModXNA_Info::TAIL));
  Exec_Graft::Sarray HEAD01SUGAR = Exec_Graft::Sarray(1, fragment_sugar->Top().Modxna().AtomMaskString(ModXNA_Info::HEAD));
  err = Grafter.Graft(Nucleotide, true,
            fragment_bb, 0, bbMask, TAIL01BACKBONE,
            &SugarBase,  0, AtomMask(0,SugarBase.Top().Natom()), HEAD01SUGAR,
            AtomMask(), AtomMask(),
            has_bbcharge, bbcharge, false, 0);
  if (err != 0) {
    mprinterr("Error: Graft of backbone and sugar+base failed.\n");
    return 0;
  }

  // Combine residues
  if (Nucleotide->TopPtr()->MergeResidues(0, 2)) {
    mprinterr("Error: Could not combine fragments into single residue.\n");
    return 0;
  }
  // Set the residue name
  Nucleotide->TopPtr()->SetRes(0).SetName( resnameIn );

  // Set connectivity
  int head = -1;
  int tail = -1;
  if (!is_5cap_)
    head = Nucleotide->Top().FindAtomInResidue(0, "P");
  if (!is_3cap_)
    tail = Nucleotide->Top().FindAtomInResidue(0, "O3'");
  if (head > -1) mprintf("\tHead atom# %i\n", head+1);
  if (tail > -1) mprintf("\tTail atom# %i\n", tail+1);
  AssociatedData_Connect connect(head, tail);
  Nucleotide->AssociateData(&connect);

  // If 3capping, modify O3'/HO3' charges
  if (is_3cap_) {
    // Charge on all atoms but O3' and HO3'
    double Q1 = 0.0;
    int o2p_idx = -1;
    int ho2p_idx = -1;
    for (Topology::atom_iterator at = Nucleotide->Top().begin(); at != Nucleotide->Top().end(); ++at)
    {
      if (at->Name() != "O3'" && at->Name() != "HO3'")
        Q1 += at->Charge();
      // Record if O2'/HO2' are present
      if (at->Name() == "O2'")
        o2p_idx = (int)(at - Nucleotide->Top().begin());
      else if (at->Name() == "HO2'")
        ho2p_idx = (int)(at - Nucleotide->Top().begin());
    }
    mprintf("\tCharge on all atoms but O3' and HO3'= %f\n", Q1);
    // Charge on all atoms plus O3'
    double Q2 = Q1 + CHARGE_O3p_;
    // What does charge on HO3' need to be to get target total 3cap charge
    double Q3 = CHARGE_3CAP_ - Q2;
    mprintf("DEBUG: Q2= %f  Q3= %f\n", Q2, Q3);
    set_charge(Nucleotide, "HO3'", "nucleotide", Q3);
    set_charge(Nucleotide, "O3'", "nucleotide", CHARGE_O3p_); 

    if (o2p_idx > -1 && ho2p_idx > -1) {
      // Equivalence the charges on O3'/HO3' and O2'/HO2'
      // Average O2'/O3' charge
      double QO23 = (Nucleotide->Top()[o2p_idx].Charge() + CHARGE_O3p_) / 2.0;
      // Average HO2'/HO3' charge
      double QH23 = (Nucleotide->Top()[ho2p_idx].Charge() + Q3) / 2.0;
      // Set the new equivalenced charges
      set_charge(Nucleotide, "O2'",  "nucleotide", QO23);
      set_charge(Nucleotide, "O3'",  "nucleotide", QO23);
      set_charge(Nucleotide, "HO2'", "nucleotide", QH23);
      set_charge(Nucleotide, "HO3'", "nucleotide", QH23);
    }
  } // END is_3cap_

  if (is_monophosphate_) {
    Topology const& Ntop = Nucleotide->Top();
    // Remove methyl. Add hydrogens.
    //int p_idx = Ntop.FindAtomInResidue(0, "P");
    //int op2_idx = Ntop.FindAtomInResidue(0, "OP2");
    int op3_idx = Ntop.FindAtomInResidue(0, "OP3");
    if (op3_idx < 0) {
      mprinterr("Error: OP3 index not found in nucleotide.\n");
      return 0;
    }
    int c3_idx = -1;
    for (Atom::bond_iterator bat = Ntop[op3_idx].bondbegin(); bat != Ntop[op3_idx].bondend(); ++bat) {
      if (Ntop[*bat].Element() == Atom::CARBON) {
        c3_idx = *bat;
        break;
      }
    }
    if (c3_idx > -1) {
      std::string atomsToRemove("@" + Ntop[c3_idx].Name().Truncated());
      for (Atom::bond_iterator bat = Ntop[c3_idx].bondbegin(); bat != Ntop[c3_idx].bondend(); ++bat) {
        if (*bat != op3_idx)
          atomsToRemove += ("," + Ntop[*bat].Name().Truncated());
      }
      mprintf("DEBUG: mono: atoms to remove: %s\n", atomsToRemove.c_str());
      AtomMask mask;
      mask.SetMaskString(atomsToRemove);
      mask.InvertMaskExpression();
      Ntop.SetupIntegerMask( mask );
      //if (!mask.None()) {
        // Strip unneeded atoms
        Frame oldFrame = Nucleotide->AllocateFrame();
        Nucleotide->GetFrame(0, oldFrame);
        Topology* newParm = Ntop.modifyStateByMask( mask );
        newParm->Summary();
        Frame newFrame;
        newFrame.SetupFrameV(newParm->Atoms(), Nucleotide->CoordsInfo());
        newFrame.SetFrame(oldFrame, mask);
        // Set up the builder
        Cpptraj::Structure::Builder::Barray hasPosition(newParm->Natom(), true);
        Cpptraj::Structure::Builder structureBuilder;
        structureBuilder.SetDebug( 2 );
        // Add the hydrogens
        int hop2_idx = newParm->Natom();
        newParm->AddTopAtom( Atom("HOP2", "H"), newParm->Res(0) );
        int hop3_idx = newParm->Natom();
        newParm->AddTopAtom( Atom("HOP3", "H"), newParm->Res(0) );
        int op2_idx = newParm->FindAtomInResidue(0, "OP2");
            op3_idx = newParm->FindAtomInResidue(0, "OP3");
        newParm->AddBond( op2_idx, hop2_idx );
        newParm->AddBond( op3_idx, hop3_idx );
        Vec3 XYZ(0.0);
        newFrame.AddVec3( XYZ );
        newFrame.AddVec3( XYZ );
        hasPosition.push_back( false );
        hasPosition.push_back( false );
        // generate internals 
        if (structureBuilder.GenerateInternals(newFrame, *newParm, hasPosition)) {
          mprinterr("Error: Generate internals for nucleotide failed.\n");
          delete newParm;
          return 0;
        }
        // build from internals
        if (structureBuilder.BuildFromInternals(newFrame, *newParm, hasPosition)) {
          mprinterr("Error: Build of nucleotide failed.\n");
          delete newParm;
          return 0;
        }
        // Update DataSet
        Nucleotide->CoordsSetup( *newParm, Nucleotide->CoordsInfo() );
        Nucleotide->AddFrame( newFrame ); // FIXME only works because REF_FRAME
        delete newParm; // DEBUG
      //}
    }
  } // END is_monophosphate_

  return Nucleotide;
}

/** Move constructed residue sets to an external DSL */
int ModularRes::MoveResSetsToDSL(DataSetList& masterDSL)
{
  int nerr = 0;
  std::vector<DataSet*> toDelete;
  toDelete.reserve(residueDSL_.size());
  for (DataSetList::const_iterator ds = residueDSL_.begin(); ds != residueDSL_.end(); ++ds)
  {
    mprintf("\tMoving set '%s' to master list.\n", (*ds)->legend());
    if (masterDSL.AddSet( *ds )) {
      mprinterr("Error: Set %s already exists in master data set list.\n", (*ds)->legend());
      nerr++;
    } else {
      toDelete.push_back( *ds );
    }
  }
  // Pop those sets to avoid double free
  for (std::vector<DataSet*>::const_iterator ds = toDelete.begin(); ds != toDelete.end(); ++ds)
    residueDSL_.PopSet( *ds );
  return nerr;
}
