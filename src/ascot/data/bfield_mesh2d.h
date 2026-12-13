/**
 * @file bfield_mesh2d.h
 * Axisymmetric tokamak magnetic field interpolated on a triangle mesh.
 *
 * Poloidal flux and magnetic field are tabulated at the mesh vertices and
 * interpolated linearly within each triangle. The poloidal component of
 * the evaluated magnetic field includes the contribution from the gradient of
 * the poloidal flux.
 */
#ifndef BFIELD_MESH2D_H
#define BFIELD_MESH2D_H
#include "bfield.h"
#include "defines.h"
#include "parallel.h"

/**
 * Initialize the 2D mesh-interpolated tokamak magnetic field data.
 *
 * Assigns the fields in the struct with the provided values, and allocates
 * and builds the triangle mesh (vertices, triangle indices and neighbours).
 *
 * @param bfield The struct to initialize.
 * @param nr Number of R grid points in the data.
 * @param nz Number of z grid points in the data.
 * @param rlim Limits of the uniform R abscissa [m].
 * @param zlim Limits of the uniform z abscissa [m].
 * @param axisrz Magnetic axis (R, z) coordinates [m].
 * @param psilimits Poloidal flux at axis and separatrix [Wb/rad].
 * @param psi Tabulated values of poloidal flux [Wb/rad].
 *        Layout: (Ri, zj) = [i*nz + j] (C order).
 * @param br Tabulated values of R component of B [T].
 *        Layout: (Ri, zj) = [i*nz + j] (C order).
 * @param bz Tabulated values of z component of B [T].
 *        Layout: (Ri, zj) = [i*nz + j] (C order).
 * @param bphi Tabulated values of phi component of B [T].
 *        Layout: (Ri, zj) = [i*nz + j] (C order).
 *
 * @return Zero if the initialization succeeded.
 */
int BfieldMesh2D_init(
    BfieldMesh2D *bfield, size_t nr, size_t nz, real rlim[2], real zlim[2],
    real axisrz[2], real psilimits[2], real psi[nr * nz], real br[nr * nz],
    real bz[nr * nz], real bphi[nr * nz]);

/**
 * Free allocated resources
 *
 * The vertex, index and neighbour arrays are freed.
 * The BAH struct is also freed.
 * 
 * @param bfield The struct whose fields are deallocated.
 */
void BfieldMesh2D_free(BfieldMesh2D *bfield);

/**
 * Offload data to the accelerator.
 *
 * @param bfield The struct to offload.
 */
void BfieldMesh2D_offload(BfieldMesh2D *bfield);

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate poloidal flux.
 *
 * @param psi Evaluated poloidal flux [Wb/rad].
 * @param r R coordinate of the query point [m].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 * @param mesh_hint Optional triangle where the query point search starts.
 *        Updated if the evaluation succeeded.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldMesh2D_eval_psi(
    real psi[1], real r, real z, BfieldMesh2D *bfield, mesh_index_t *mesh_hint);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate poloidal flux and its derivatives.
 *
 * @param psi_dpsi Evaluated poloidal flux and it's derivatives [Wb/rad].
 *        Layout: [psi, dpsi/dr, dpsi/dphi, dpsi/dz].
 * @param r R coordinate of the query point [m].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 * @param mesh_hint Optional triangle where the query point search starts.
 *        Updated if the evaluation succeeded.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldMesh2D_eval_psi_dpsi(
    real psi_dpsi[4], real r, real z, BfieldMesh2D *bfield,
    mesh_index_t *mesh_hint);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate magnetic field vector.
 *
 * @param b Evaluated magnetic field vector [T].
 *        Layout: [br, bphi, bz].
 * @param r R coordinate of the query point [m].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 * @param mesh_hint Optional triangle where the query point search starts.
 *        Updated if the evaluation succeeded.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldMesh2D_eval_b(
    real b[3], real r, real z, BfieldMesh2D *bfield, mesh_index_t *mesh_hint);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate magnetic field vector and its derivatives.
 *
 * @param b_db Evaluated magnetic field vector and its derivatives [T].
 *        Layout: [br, bphi, bz, dbr/dr, dbr/dphi, dbr/dz, dbphi/dr,
 *        dbphi/dphi, dbphi/dz, dbz/dr, dbz/dphi, dbz/dz].
 * @param r R coordinate of the query point [m].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 * @param mesh_hint Optional triangle where the query point search starts.
 *        Updated if the evaluation succeeded.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldMesh2D_eval_b_db(
    real b_db[12], real r, real z, BfieldMesh2D *bfield,
    mesh_index_t *mesh_hint);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate the magnetic axis (R, z) coordinates.
 *
 * Returns the position stored in the struct.
 *
 * @param rz Evaluated axis coordinates [m].
 * @param bfield The magnetic field data.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldMesh2D_eval_axisrz(real rz[2], BfieldMesh2D *bfield);
DECLARE_TARGET_END
#endif
