#ifndef INC_CUDA_WRAPPER_2DRMS_CUH
#define INC_CUDA_WRAPPER_2DRMS_CUH
#include <cstddef> // size_t
/// Workspace for CUDA 2d rms calc
class Cuda2dRmsWorkspace {
  public:
    /// CONSTRUCTOR - 
    Cuda2dRmsWorkspace();
    /// DESTRUCTOR
    ~Cuda2dRmsWorkspace();
    /// Allocate device memory (coords, matrix) for # frames, # atoms, full matrix?
    int Allocate2dRmsWorkspace(int, int, bool);
    /// Allocate device memory for masses and copy to device
    int AllocateMass(const double*);
    /// Free all device memory
    void Free();
    /// Copy coordinates to device
    int CopyCoords(float const*);
    /// Copy rms matrix from device
    int GetRmsMatrix(float*);

    float* D_Coords() { return d_coords_; }
    float* D_Mass() { return d_mass_; }
    float* D_Rmsd_Matrix() { return d_rmsd_matrix_; }
    int N_atoms() const { return n_atoms_; }
    int N_frames() const { return n_frames_; }
    bool IsAllocated() const { return (d_coords_ != 0 && d_rmsd_matrix_ != 0); }
    bool HasMass() const { return (d_mass_ != 0); }
  private:
    float* d_coords_;      ///< Hold coordinates of all frames on device (input).
    float* d_mass_;        ///< Hold mass of all atoms on device (input)
    float* d_rmsd_matrix_; ///< Hold calculated RMSD values on device (output).
    size_t coords_bytes_;  ///< Number of bytes taken up by all coordinates on device.
    size_t matrix_bytes_;  ///< Number of bytes taken up by the RMSD matrix on device.
    int n_atoms_;          ///< Number of atoms in a frame
    int n_frames_;         ///< Number of frames
    bool fullMatrix_;      ///< If true allocate space for full RMS matrix, otherwise only upper triangle
};
/// 2D rms calculation, upper triangle matrix
int cuda_2d_rmsd_UT(float const*, float*, Cuda2dRmsWorkspace&);
#endif
