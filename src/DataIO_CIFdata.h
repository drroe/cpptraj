#ifndef INC_DATAIO_CIFDATA_H
#define INC_DATAIO_CIFDATA_H
#include "DataIO.h"
/// <Enter description of DataIO_CIFdata here>
class DataIO_CIFdata : public DataIO {
  public:
    DataIO_CIFdata();
    static void ReadHelp();
    static void WriteHelp();
    static BaseIOtype* Alloc() { return (BaseIOtype*)new DataIO_CIFdata(); }
    int processReadArgs(ArgList&);
    int ReadData(FileName const&, DataSetList&, std::string const&);
    int processWriteArgs(ArgList&);
    int WriteData(FileName const&, DataSetList const&);
    bool ID_DataFormat(CpptrajFile&);
};
#endif
