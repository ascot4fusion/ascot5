/**
 * @file bfield_stellarator.h
 * Spline-interpolated stellarator magnetic field implementation.
 *
 * Both poloidal flux and magnetic field is evaluated by interpolating
 * uniform 3D tables in which the data is provided. In contrast to tokamak
 * fields, the poloidal component of the evaluated magnetic field comes
 * exclusively from the tabulated data, with no contribution from the poloidal
 * flux.
 *
 * The magnetic axis location may change along the torus, and for this the
 * location of the axis is tabulated and linearly interpolated as a function of
 * the toroidal angle.
 */
#ifndef BFIELD_STELLARATOR_H
#define BFIELD_STELLARATOR_H

#include "bfield.h"
#include "defines.h"
#include "parallel.h"

/**
 * Initialize the 3D spline-interpolated tokamak magnetic field data.
 *
 * Assigns the fields in the struct with the provided values, and initializes
 * and allocates the spline-interpolants.
 *
 * @param bfield The struct to initialize.
 * @param pnr Number of R grid points in ``psi``.
 * @param pnz Number of z grid points in ``psi``.
 * @param pnphi Number of phi grid points in ``psi``.
 * @param bnr Number of R grid points in ``br``, ``bz``, and ``bphi``.
 * @param bnz Number of z grid points in ``br``, ``bz``, and ``bphi``.
 * @param bnphi Number of phi grid points in ``br``, ``bz``, and ``bphi``.´
 * @param naxis Number of grid points in ``axisr`` and ``axisz``.
 * @param prlim Limits of the uniform R abscissa in ``psi`` [m].
 * @param pzlim Limits of the uniform z abscissa in ``psi`` [m].
 * @param pphilim Limits of the uniform phi abscissa in ``psi`` [rad].
 * @param brlim Limits of the uniform R abscissa in ``br``, ``bz``,
 *        and ``bphi`` [m].
 * @param bzlim Limits of the uniform z abscissa in ``br``, ``bz``,
 *        and ``bphi`` [m].
 * @param bphilim Limits of the uniform phi abscissa in ``br``, ``bz``,
 *        and ``bphi`` [rad].
 * @param axislim Limits of the uniform phi abscissa in ``axisr`` and
 *        ``axisz`` [m].
 * @param axisr Tabulated magnetic axis R coordinates [m].
 * @param axisz Tabulated magnetic axis z coordinates [m].
 * @param psilimits Poloidal flux at axis and separatrix [Wb/rad].
 * @param psi Tabulated values of poloidal flux [Wb/rad].
 *        Layout: (Ri, phij, zk) = [i*nz*nphi + j*nz + k] (C order).
 * @param br Tabulated values of R component of B [T].
 *        Layout: (Ri, phij, zk) = [i*nz*nphi + j*nz + k] (C order).
 * @param bz Tabulated values of z component of B [T].
 *        Layout: (Ri, phij, zk) = [i*nz*nphi + j*nz + k] (C order).
 * @param bphi Tabulated values of phi component of B [T].
 *        Layout: (Ri, phij, zk) = [i*nz*nphi + j*nz + k] (C order).
 *
 * @return Zero if the initialization succeeded.
 */
int BfieldStellarator_init(
    BfieldStellarator *bfield, size_t pnr, size_t pnz, size_t pnphi, size_t bnr,
    size_t bnz, size_t bnphi, size_t naxis, real prlim[2], real pzlim[2],
    real pphilim[2], real brlim[2], real bzlim[2], real bphilim[2],
    real axislim[2], real axisr[naxis], real axisz[naxis], real psilimits[2],
    real psi[pnr * pnz * pnphi], real br[bnr * bnz * bnphi],
    real bz[bnr * bnz * bnphi], real bphi[bnr * bnz * bnphi]);

/**
 * @brief Free allocated resources
 *
 * Spline and linear interpolants are freed.
 *
 * @param bfield The struct whose fields are deallocated.
 */
void BfieldStellarator_free(BfieldStellarator *bfield);

/**
 * @brief Offload data to the accelerator.
 *
 * @param bfield The struct to offload.
 */
void BfieldStellarator_offload(BfieldStellarator *bfield);

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate poloidal flux.
 *
 * @param psi Evaluated poloidal flux [Wb/rad].
 * @param r R coordinate of the query point [m].
 * @param phi phi coordinate of the query point [rad].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldStellarator_eval_psi(
    real psi[1], real r, real phi, real z, BfieldStellarator *bfield);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate poloidal flux and its derivatives.
 *
 * @param psi_dpsi Evaluated poloidal flux and it's derivatives [Wb/rad].
 *        Layout: [psi, dpsi/dr, dpsi/dphi, dpsi/dz].
 * @param r R coordinate of the query point [m].
 * @param phi phi coordinate of the query point [rad].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldStellarator_eval_psi_dpsi(
    real psi_dpsi[4], real r, real phi, real z, BfieldStellarator *bfield);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate magnetic field vector.
 *
 * @param b Evaluated magnetic field vector [T].
 *        Layout: [br, bphi, bz].
 * @param r R coordinate of the query point [m].
 * @param phi phi coordinate of the query point [rad].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldStellarator_eval_b(
    real b[3], real r, real phi, real z, BfieldStellarator *bfield);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate magnetic field vector and its derivatives.
 *
 * @param b_db Evaluated magnetic field vector and its derivatives [T].
 *        Layout: [br, bphi, bz, dbr/dr, dbr/dphi, dbr/dz, dbphi/dr, dbphi/dphi,
 *        dbphi/dz, dbz/dr, dbz/dphi, dbz/dz].
 * @param r R coordinate of the query point [m].
 * @param phi phi coordinate of the query point [rad].
 * @param z z coordinate of the query point [m].
 * @param bfield The magnetic field data.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldStellarator_eval_b_db(
    real b_db[12], real r, real phi, real z, BfieldStellarator *bfield);
DECLARE_TARGET_END

GPU_DECLARE_TARGET_SIMD_UNIFORM(bfield)
/**
 * Evaluate the magnetic axis (R, z) coordinates.
 *
 * Uses linear interpolation to find the axis location from tabulated values at
 * the given toroidal position.
 *
 * @param rz Evaluated axis coordinates [m].
 * @param phi phi coordinate of the query point [rad].
 * @param bfield The magnetic field data.
 *
 * @return Zero if the evaluation succeeded.
 */
err_t BfieldStellarator_eval_axisrz(
    real rz[2], real phi, BfieldStellarator *bfield);
DECLARE_TARGET_END
#endif
