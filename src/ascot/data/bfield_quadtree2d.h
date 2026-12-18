/**
 * @file bfield_quadtree2d.h
 * Axisymmetric tokamak magnetic field stored in an adaptive spline tree.
 *
 * The tree stores psi - psi_axis, F = R*Bphi, and the residual B_R and B_z.
 */
#ifndef BFIELD_QUADTREE2D_H
#define BFIELD_QUADTREE2D_H
#include "bfield.h"
#include "defines.h"
#include "parallel.h"

/**
 * Initialize the adaptive spline-tree tokamak magnetic field data.
 *
 * Assigns the fields in the struct. The tree data is not copied.
 *
 * @param bfield The struct to initialize.
 * @param nx0 Coarse cells in R.
 * @param ny0 Coarse cells in z.
 * @param nfield Fields stored at each point.
 * @param n1 Number of level-1 patches.
 * @param n2 Number of level-2 patches.
 * @param rlim Box limits in R [m].
 * @param zlim Box limits in z [m].
 * @param axisrz Magnetic axis (R, z) coordinates [m].
 * @param psilimits Poloidal flux at axis and separatrix [Wb/rad].
 * @param root Level-1 patch of each coarse cell, or -1 [nx0][ny0].
 * @param tab1 Level-2 patch of each level-1 cell, or -1 [n1][64].
 * @param c0 Coarse grid data [nx0+1][ny0+1][nfield][4].
 * @param cn Patch data [n1+n2][9][9][nfield][4].
 *
 * @return Zero if the initialization succeeded.
 */
int BfieldQuadtree2D_init(
    BfieldQuadtree2D *bfield, size_t nx0, size_t ny0, size_t nfield, size_t n1,
    size_t n2, double rlim[2], double zlim[2], real axisrz[2],
    real psilimits[2], int *root, int *tab1, double *c0, double *cn);

/**
 * Free allocated resources.
 *
 * This is a no-op since the tree data is owned by the caller of
 * BfieldQuadtree2D_init.
 *
 * @param bfield The struct whose fields are deallocated.
 */
void BfieldQuadtree2D_free(BfieldQuadtree2D *bfield);

/**
 * Offload data to the accelerator.
 *
 * @param bfield The struct to offload.
 */
void BfieldQuadtree2D_offload(BfieldQuadtree2D *bfield);

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate poloidal flux.
 *
 * @param psi Evaluated poloidal flux [Wb/rad].
 * @param r R coordinate of the query point [m].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldQuadtree2D_eval_psi(
    real psi[1], real r, real z, BfieldQuadtree2D *bfield);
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
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldQuadtree2D_eval_psi_dpsi(
    real psi_dpsi[4], real r, real z, BfieldQuadtree2D *bfield);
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
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldQuadtree2D_eval_b(
    real b[3], real r, real z, BfieldQuadtree2D *bfield);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate magnetic field vector and its derivatives.
 *
 * @param b_db Evaluated magnetic field vector and its derivatives [T].
 *        Layout: [br, bphi, bz, dbr/dr, dbr/dphi, dbrdz, dbphi/dr, dbphi/dphi,
 *        dbphi/dz, dbz/dr, dbz/dphi, dbz/dz].
 * @param r R coordinate of the query point [m].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldQuadtree2D_eval_b_db(
    real b_db[12], real r, real z, BfieldQuadtree2D *bfield);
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
err_t BfieldQuadtree2D_eval_axisrz(real rz[2], BfieldQuadtree2D *bfield);
DECLARE_TARGET_END
#endif
