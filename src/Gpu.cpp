#include "Gpu.h"
#ifdef CUDA
# include <cuda_runtime_api.h>
#endif

static unsigned int cpptraj_gpu_major_ = 0;

void CpptrajGpu::SetComputeVersion(int major) {
  if (major > -1)
    cpptraj_gpu_major_ = major;
}

unsigned int CpptrajGpu::MaxBlockDim_2D() {
  if (cpptraj_gpu_major_ < 4)
    return 16;
  else
    return 32;
}

unsigned int CpptrajGpu::GetDeviceMemory() {
# ifdef CUDA
  int device;
  if ( cudaGetDevice( &device ) == cudaSuccess ) {
    cudaDeviceProp deviceProp;
    if ( cudaGetDeviceProperties( &deviceProp, device ) == cudaSuccess ) {
      return deviceProp.totalGlobalMem;
    }
  }
# endif
  return 0;
}
