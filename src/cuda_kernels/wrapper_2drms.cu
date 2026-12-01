#include "../CpptrajStdio.h"
#include "cuda_rmsd_kabsch.cuh"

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
__global__ void compute_2d_rmsd_kernel(const float* __restrict__ coords,
//                                       const float* __restrict__ G_norms,
                                       float* __restrict__ rmsd_matrix,
                                       int n_frames,
                                       int n_atoms) {
    int j = blockIdx.x * blockDim.x + threadIdx.x;
    int i = blockIdx.y * blockDim.y + threadIdx.y;

    if (i >= n_frames || j >= n_frames || i > j) return;

    if (i == j) {
        rmsd_matrix[i * n_frames + j] = 0.0f;
        return;
    }

    const float* frame_i = coords + i * n_atoms * 3;
    const float* frame_j = coords + j * n_atoms * 3;

    float val = cuda_rmsd_kabsch<float>(frame_i, frame_j, n_atoms);//, G_norms[i], G_norms[j], n_atoms);

    rmsd_matrix[i * n_frames + j] = val;
    rmsd_matrix[j * n_frames + i] = val;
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

/** Wrapper function responsible for allocating memory and launching the kernels. */
void cuda_2d_rmsd(float const* coordsIn,
                  float *rmsd_matrixOut,
                  int n_frames,
                  int n_atoms)
{
  size_t coords_bytes = static_cast<size_t>(n_frames) * n_atoms * 3 * sizeof(float);
//  size_t norms_bytes = static_cast<size_t>(n_frames) * sizeof(float);
  size_t matrix_bytes = static_cast<size_t>(n_frames) * n_frames * sizeof(float);

  float *d_coords = nullptr;
//  float *d_G_norms = nullptr;
  float *d_rmsd_matrix = nullptr;
  CHECK_CUDA(cudaMalloc(&d_coords, coords_bytes));
//  CHECK_CUDA(cudaMalloc(&d_G_norms, norms_bytes));
  CHECK_CUDA(cudaMalloc(&d_rmsd_matrix, matrix_bytes));

  CHECK_CUDA(cudaMemcpy(d_coords, coordsIn, coords_bytes, cudaMemcpyHostToDevice));

  // 1. Pre-center all frames
  int threads_1d = 256;
  int blocks_1d = (n_frames + threads_1d - 1) / threads_1d;
//  center_frames_kernel<<<blocks_1d, threads_1d>>>(d_coords, d_G_norms, n_frames, n_atoms);
  center_frames_kernel<<<blocks_1d, threads_1d>>>(d_coords, n_frames, n_atoms);
  CHECK_CUDA(cudaGetLastError());

  // 2. Compute pairwise RMSD
  dim3 threads_2d(16, 16);
  dim3 blocks_2d((n_frames + threads_2d.x - 1) / threads_2d.x,
                 (n_frames + threads_2d.y - 1) / threads_2d.y);
  //compute_2d_rmsd_kernel<<<blocks_2d, threads_2d>>>(d_coords, d_G_norms, d_rmsd_matrix, n_frames, n_atoms);
  compute_2d_rmsd_kernel<<<blocks_2d, threads_2d>>>(d_coords, d_rmsd_matrix, n_frames, n_atoms);
  CHECK_CUDA(cudaGetLastError());

  CHECK_CUDA(cudaDeviceSynchronize());

  //h_rmsd_matrix.resize(static_cast<size_t>(n_frames) * n_frames);
  CHECK_CUDA(cudaMemcpy(rmsd_matrixOut, d_rmsd_matrix, matrix_bytes, cudaMemcpyDeviceToHost));

  cudaFree(d_coords);
//  cudaFree(d_G_norms);
  cudaFree(d_rmsd_matrix);
}
