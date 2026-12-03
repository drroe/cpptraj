#include "wrapper_2drms.cuh"
#include "cuda_rmsd_kabsch.cuh"
#include "../CpptrajStdio.h"
#include "../Gpu.h"
#include "../StringRoutines.h"

#define CHECK_CUDA(call)                                                       \
    do {                                                                       \
        cudaError_t err = call;                                                \
        if (err != cudaSuccess) {                                              \
            mprinterr("CUDA Error at %s:%d - %s\n", __FILE__, __LINE__,  \
                    cudaGetErrorString(err));                                  \
            exit(EXIT_FAILURE);                                                \
        }                                                                      \
    } while (0)

/** Kernel responsible for launching all rms calculations between all frames. */
__global__ void compute_2d_rmsd_kernel_UT(const float* __restrict__ coords,
//                                        const float* __restrict__ G_norms,
                                          float* __restrict__ rmsd_matrix,
                                          int n_frames,
                                          int n_atoms)
{
  int col = blockIdx.x * blockDim.x + threadIdx.x; //j
  int row = blockIdx.y * blockDim.y + threadIdx.y; //i

  if (row >= n_frames || col >= n_frames || row >= col) return;

  // row < col (i < j)
  //if (i == j) {
      //rmsd_matrix[i * n_frames + j] = 0.0f;
      //return;
  //}

  const float* frame_i = coords + (size_t)row * n_atoms * 3;
  const float* frame_j = coords + (size_t)col * n_atoms * 3;

  float val = cuda_rmsd_kabsch<float>(frame_i, frame_j, n_atoms);//, G_norms[i], G_norms[j], n_atoms);

  //rmsd_matrix[i * n_frames + j] = val;
  //rmsd_matrix[j * n_frames + i] = val; // Equiv. to itgt*nframes + iref
  size_t i = static_cast<size_t>( row );
  size_t j = static_cast<size_t>( col );
  size_t nX = static_cast<size_t>( n_frames );
  size_t i1 = i + 1UL;
  size_t idx = (( (nX * i) - ((i1 * i) / 2UL) ) + j - i1);
  rmsd_matrix[idx] = val;
}

/** Kernel responsible for launching all rms calculations between all frames. */
__global__ void compute_2d_mw_rmsd_kernel_UT(const float* __restrict__ coords,
                                             const float* __restrict__ masses,
                                             float* __restrict__ rmsd_matrix,
                                             int n_frames,
                                             int n_atoms)
{
  int col = blockIdx.x * blockDim.x + threadIdx.x; //j
  int row = blockIdx.y * blockDim.y + threadIdx.y; //i

  if (row >= n_frames || col >= n_frames || row >= col) return;

  // row < col (i < j)

  const float* frame_i = coords + (size_t)row * n_atoms * 3;
  const float* frame_j = coords + (size_t)col * n_atoms * 3;

  float val = cuda_mw_rmsd_kabsch<float>(frame_i, frame_j, masses, n_atoms);

  size_t i = static_cast<size_t>( row );
  size_t j = static_cast<size_t>( col );
  size_t nX = static_cast<size_t>( n_frames );
  size_t i1 = i + 1UL;
  size_t idx = (( (nX * i) - ((i1 * i) / 2UL) ) + j - i1);
  rmsd_matrix[idx] = val;
}

/** Kernel function responsible for centering the coordinates on the origin */
__global__ void center_frames_kernel(float* __restrict__ coords,
//                                     float* __restrict__ G_norms,
                                     int n_frames,
                                     int n_atoms)
{
  int ifrm = blockIdx.x * blockDim.x + threadIdx.x;
  if (ifrm >= n_frames) return;

  float cx = 0.0f;
  float cy = 0.0f;
  float cz = 0.0f;
  int base = ifrm * n_atoms * 3;

  // 1. Compute centroid
  for (int a = 0; a < n_atoms; ++a) {
      cx += coords[base + a * 3    ];
      cy += coords[base + a * 3 + 1];
      cz += coords[base + a * 3 + 2];
  }
  float inv_n = 1.0f / static_cast<float>(n_atoms);
  cx *= inv_n;
  cy *= inv_n;
  cz *= inv_n;

  // 2. Shift coordinates and compute inner product G = sum(x^2 + y^2 + z^2)
//  float g = 0.0f;
  for (int a = 0; a < n_atoms; ++a) {
      float x = coords[base + a * 3    ] - cx;
      float y = coords[base + a * 3 + 1] - cy;
      float z = coords[base + a * 3 + 2] - cz;

      coords[base + a * 3    ] = x;
      coords[base + a * 3 + 1] = y;
      coords[base + a * 3 + 2] = z;

      //g += x * x + y * y + z * z;
  }
  //G_norms[f] = g;
}

/** Kernel function responsible for centering the coordinates on the origin, mass-weighted */
__global__ void mw_center_frames_kernel(float* __restrict__ coords,
                                        float* __restrict__ masses,
                                        int n_frames,
                                        int n_atoms)
{
  int ifrm = blockIdx.x * blockDim.x + threadIdx.x;
  if (ifrm >= n_frames) return;

  float cx = 0.0f;
  float cy = 0.0f;
  float cz = 0.0f;
  float total_mass = 0.0f;
  int base = ifrm * n_atoms * 3;

  // 1. Compute centroid
  for (int a = 0; a < n_atoms; ++a) {
      float mass = masses[a];
      total_mass += mass;
      cx += coords[base + a * 3    ]*mass;
      cy += coords[base + a * 3 + 1]*mass;
      cz += coords[base + a * 3 + 2]*mass;
  }
  float inv_n = 1.0f / total_mass;
  cx *= inv_n;
  cy *= inv_n;
  cz *= inv_n;

  // 2. Shift coordinates 
  for (int a = 0; a < n_atoms; ++a) {
      float x = coords[base + a * 3    ] - cx;
      float y = coords[base + a * 3 + 1] - cy;
      float z = coords[base + a * 3 + 2] - cz;

      coords[base + a * 3    ] = x;
      coords[base + a * 3 + 1] = y;
      coords[base + a * 3 + 2] = z;
  }
}

// -----------------------------------------------------------------------------
Cuda2dRmsWorkspace::Cuda2dRmsWorkspace() :
  d_coords_(0),
  d_mass_(0),
  d_rmsd_matrix_(0),
  coords_bytes_(0),
  matrix_bytes_(0),
  n_frames_(0),
  n_atoms_(0)
{}

Cuda2dRmsWorkspace::~Cuda2dRmsWorkspace() {
  if (d_coords_ != 0) cudaFree(d_coords_);
  if (d_rmsd_matrix_ != 0) cudaFree(d_rmsd_matrix_);
  if (d_mass_ != 0) cudaFree(d_mass_);
}

void Cuda2dRmsWorkspace::Free() {
  if (d_coords_ != 0) {
    cudaFree(d_coords_);
    d_coords_ = 0;
  }
  if (d_rmsd_matrix_ != 0) {
   cudaFree(d_rmsd_matrix_);
   d_rmsd_matrix_ = 0;
  }
  if (d_mass_ != 0) {
    cudaFree(d_mass_);
    d_mass_ = 0;
  }
}

int Cuda2dRmsWorkspace::Allocate2dRmsWorkspace(int n_framesIn, int n_atomsIn, bool fullMatrixIn) {
  Free();

  n_frames_ = n_framesIn;
  n_atoms_ = n_atomsIn;
  coords_bytes_ = static_cast<size_t>(n_frames_) * n_atoms_ * 3 * sizeof(float);
  fullMatrix_ = fullMatrixIn;
  if (fullMatrix_)
    matrix_bytes_ = static_cast<size_t>(n_frames_) * n_frames_ * sizeof(float);
  else {
    size_t elSize = ((size_t)n_frames_ * ((size_t)n_frames_ - 1UL) / 2UL);
    matrix_bytes_ = elSize * sizeof(float);
  }
  mprintf("\tMemory required by 2drms coords on device: %s\n", ByteString(coords_bytes_, BYTE_DECIMAL).c_str());
  mprintf("\tMemory required by 2drms matrix on device: %s\n", ByteString(matrix_bytes_, BYTE_DECIMAL).c_str());
  // Check
  size_t availableMem = CpptrajGpu::GetDeviceMemory();
  if (coords_bytes_ + matrix_bytes_ > availableMem) {
    mprinterr("Error: Required memory > available memory (%s)\n", ByteString(availableMem, BYTE_DECIMAL).c_str());
    return 1;
  }

  if (cudaMalloc(&d_coords_, coords_bytes_) != cudaSuccess) {
    mprinterr("Error: Could not allocate space for coordinates on device for 2d rms calc.\n");
    return 1;
  }
  if (cudaMalloc(&d_rmsd_matrix_, matrix_bytes_) != cudaSuccess) {
    mprinterr("Error: Could not allocate space for RMSD matrix on device for 2d rms calc.\n");
    return 1;
  }

  return 0;
}

int Cuda2dRmsWorkspace::AllocateMass(const double* massPtr) {
  if (massPtr == 0) {
    mprinterr("Internal Error: Cuda2dRmsWorkspace::AllocateMass(): Mass pointer is null.\n");
    return 1;
  }
  if (d_mass_ != 0) {
    cudaFree(d_mass_);
    d_mass_ = 0;
  }
  size_t mass_bytes = static_cast<size_t>(n_atoms_) * sizeof(float);
  mprintf("\tMemory required by 2drms masses on device: %s\n", ByteString(mass_bytes, BYTE_DECIMAL).c_str());
  if (cudaMalloc(&d_mass_, mass_bytes) != cudaSuccess) {
    mprinterr("Error: Could not allocate space for masses for 2d rms calc.\n");
    return 1;
  }
  float* Masses = new float[n_atoms_];
  for (int iat = 0; iat != n_atoms_; iat++)
    Masses[iat] = (float)massPtr[iat];
  if (cudaMemcpy(d_mass_, Masses, mass_bytes, cudaMemcpyHostToDevice) != cudaSuccess) {
    mprinterr("Error: Copy of mass to device failed for 2drms.\n");
    delete Masses;
    return 1;
  }
  delete Masses;
  return 0;
}

int Cuda2dRmsWorkspace::CopyCoords(float const* coordsIn) {
  if (cudaMemcpy(d_coords_, coordsIn, coords_bytes_, cudaMemcpyHostToDevice) != cudaSuccess) {
    mprinterr("Error: Copy of coords to device failed for 2drms.\n");
    return 1;
  }
  return 0;
}

int Cuda2dRmsWorkspace::GetRmsMatrix(float* rmsd_matrixOut) {
  if (cudaMemcpy(rmsd_matrixOut, d_rmsd_matrix_, matrix_bytes_, cudaMemcpyDeviceToHost) != cudaSuccess) {
    mprinterr("Error: Copy of RMS matrix from device failed for 2drms.\n");
    return 1;
  }
  return 0;
}

// -----------------------------------------------------------------------------

/** Wrapper function responsible for allocating memory and launching the kernels
  * for 2d RMS (upper triangle, single set of coords.
  */
int cuda_2d_rmsd_UT(float const* coordsIn,
                    float *rmsd_matrixOut,
                    Cuda2dRmsWorkspace& WS)
{
  if (!WS.IsAllocated()) {
    mprinterr("Internal Error: 2drms workspace is not allocated.\n");
    return 1;
  }

  if (WS.CopyCoords(coordsIn)) return 1;

  // 1. Pre-center all frames
  int threads_1d = 256;
  int blocks_1d = (WS.N_frames() + threads_1d - 1) / threads_1d;
////  center_frames_kernel<<<blocks_1d, threads_1d>>>(d_coords, d_G_norms, n_frames, n_atoms);
//  center_frames_kernel<<<blocks_1d, threads_1d>>>(WS.D_Coords(), WS.N_frames(), WS.N_atoms());
//  CHECK_CUDA(cudaGetLastError());

  // 2. Compute pairwise RMSD
  dim3 threads_2d(16, 16);
  dim3 blocks_2d((WS.N_frames() + threads_2d.x - 1) / threads_2d.x,
                 (WS.N_frames() + threads_2d.y - 1) / threads_2d.y);
//  //compute_2d_rmsd_kernel<<<blocks_2d, threads_2d>>>(d_coords, d_G_norms, d_rmsd_matrix, n_frames, n_atoms);
//  compute_2d_rmsd_kernel_UT<<<blocks_2d, threads_2d>>>(WS.D_Coords(), WS.D_Rmsd_Matrix(), WS.N_frames(), WS.N_atoms());
//  CHECK_CUDA(cudaGetLastError());

  if (WS.HasMass()) {
    mw_center_frames_kernel<<<blocks_1d, threads_1d>>>(WS.D_Coords(), WS.D_Mass(), WS.N_frames(), WS.N_atoms());
    CHECK_CUDA(cudaGetLastError());
    compute_2d_mw_rmsd_kernel_UT<<<blocks_2d, threads_2d>>>(WS.D_Coords(), WS.D_Mass(), WS.D_Rmsd_Matrix(), WS.N_frames(), WS.N_atoms());
    CHECK_CUDA(cudaGetLastError());
  } else {
    center_frames_kernel<<<blocks_1d, threads_1d>>>(WS.D_Coords(), WS.N_frames(), WS.N_atoms());
    CHECK_CUDA(cudaGetLastError());
    compute_2d_rmsd_kernel_UT<<<blocks_2d, threads_2d>>>(WS.D_Coords(), WS.D_Rmsd_Matrix(), WS.N_frames(), WS.N_atoms());
    CHECK_CUDA(cudaGetLastError());
  }

  CHECK_CUDA(cudaDeviceSynchronize());

  if (WS.GetRmsMatrix(rmsd_matrixOut)) return 1;

  return 0;
}
