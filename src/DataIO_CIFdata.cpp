#include "DataIO_CIFdata.h"
#include "CIFfile.h"
#include "CpptrajStdio.h"

/// CONSTRUCTOR
DataIO_CIFdata::DataIO_CIFdata()
{

}

// DataIO_CIFdata::ID_DataFormat()
bool DataIO_CIFdata::ID_DataFormat(CpptrajFile& infile)
{

  return false;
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
  infile.ListAllData();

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
