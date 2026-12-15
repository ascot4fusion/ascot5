/**
 * @file ascot.h
 * Ascot functions and structures for external use.
 *
 * Ascot is a high-performance orbit-following code for fusion plasma physics
 * and engineering. In addition to marker tracing, it provides tools to
 * interpolate and process input data used in the simulation. The code can also
 * calculate fusion or NBI source, and magnetic field based on the coil
 * geometry.
 *
 * All performance sensitive components are implemented within. The code uses
 * OpenMP for parallelization on CPUs and OpenMP/OpenACC for GPU
 * parallelization. For CPUs, markers are parallelized both using threads and
 * vector operations.
 *
 * MPI level parallelization is left to the user of this library.
 */
#ifndef ASCOT_H
#define ASCOT_H

#include "datatypes.h"
#include "defines.h"
#include <signal.h>
#include <stdatomic.h>
#include <stddef.h>
#include <stdint.h>

/**
 * Global flag that indicates that the simulation should be stopped.
 */
extern volatile sig_atomic_t stop_flag;

/**
 * Setup signal handlers for SIGINT and SIGTERM.
 *
 * This initializes signal handlers so that the simulation can be stopped by
 * SLURM or user. This function should be called once when the library is
 * initialized.
 */
void ascot_setup_signal_handlers(void);

/**
 * Trace markers and solve the test particle Fokker-Planck equation.
 *
 * @param sim Simulation data with necessary inputs and diagnostics present.
 * @param nmrk Number of markers to be simulated.
 * @param mrk Markers to be simulated.
 *
 * @return 0 on success.
 */
int ascot_solve_distribution(Simulation *sim, size_t nmrk, State mrk[nmrk]);

/**
 * Calculate fusion source from two arbitrary ion distributions.
 *
 * Inputs and outputs are expected to have same (R, phi, z) or (rho, theta, phi)
 * dimensions.
 *
 * @param sim Simulation data with bfield and plasma inputs.
 * @param source Fusion source data that specifies the reactions and the
 *        reactants.
 * @param nsample Number of Monte Carlo samples to be used per one spatial cell.
 * @param time Time instant when the inputs are interpolated [s].
 * @param product1 Output distribution for the first output species.
 * @param product2 Output distribution for the second output species.
 *
 * @return 0 on success.
 */
int ascot_solve_fusion(
    Simulation *sim, FusionSource *source, size_t nsample, real time,
    DiagHist *product1, DiagHist *product2);

/**
 * Simulate NBI injection and calculate shinethrough and birth profile of NBI
 * ions.
 *
 * This function initializes neutrals at beamlet positions and traces them until
 * they have ionized or hit the wall.
 *
 * It is not necessary to have bfield to extend all the way to the beamlet as
 * the markers are assumed to remain neutrals on ballistic trajectories before
 * they enter the magnetic field data regime for the first time.
 *
 * Several injectors can be modelled simultaneously while keeping in mind that
 * the output does not contain any information on which injector a marker
 * originated.
 *
 * @param sim Simulation data.
 * @param ninj Number of injectors.
 * @param injectors Neutral beam injector(s).
 * @param time_step Time step [s].
 * @param max_dist Maximum distance from beamlet to follow markers before they
 *        are aborted [m].
 * @param tlim Time interval over which the markers are injected.
 *        The marker initial time (at the point of injection) is sampled from
 *        this interval.
 * @param nmrk Number of markers to inject in total.
 * @param mrk Array where generated markers are stored.
 *        Contains all injected markers, not just those that end up ionized.
 *
 * @return 0 on success.
 */
int ascot_solve_nbi(
    Simulation *sim, size_t ninj, Nbi injectors[ninj], real time_step,
    real max_dist, real tlim[2], size_t nmrk, State mrk[nmrk]);

/**
 * Evaluate magnetic field due to a coil at given points.
 *
 * The magnetic field is evaluated using Biot-Savart law. The coil geometry is
 * not assumed to be closed: the first and last points must coincide if the coil
 * is to be closed.
 *
 * @param npnt Number of query points.
 * @param ncoil Number of points in coil geometry.
 * @param coilxyz Coil geometry in (x, y, z) coordinates [m].
 * @param xyz Query point (x, y, z) coordinates [m].
 * @param bxyz Evaluated magnetic field x, y, and z-components [T].
 */
void ascot_solve_field(
    size_t npnt, size_t ncoil, real coilxyz[3][ncoil], real xyz[3][npnt],
    real bxyz[3][npnt]);

/**
 * Interpolate input quantities at the given coordinates.
 *
 * @param bfield Magnetic field data.
 * @param efield Electric field data.
 * @param plasma Plasma data.
 * @param neutral Neutral data.
 * @param boozer Boozer data.
 * @param mhd MHD data.
 * @param npnt Number of evaluation points.
 * @param modenumber Evaluate mhd perturbation only for this mode.
 *        If modenumber < 0, evaluate all modes.
 * @param r R coordinates where the inputs are interpolated [m].
 * @param phi phi coordinates where the inputs are interpolated [rad].
 * @param z z coordinates where the inputs are interpolated [m].
 * @param t time coordinates where the inputs are interpolated [s].
 * @param b Magnetic field vector (Br, Bphi, Bz) [T].
 * @param bjac Magnetic field Jacobian (dBr/dr, dBr/dphi, dBr/dz, dBphi/dr,
 *        dBphi/dphi, dBphi/dz, dBz/dr, dBz/dphi, dBz/dz) [T/m].
 * @param psi Poloidal flux and its derivatives (psi, dpsi/dr, dpsi/dphi,
 *        dpsi/dz) [Wb/rad, Wb/rad m].
 * @param rho Square root of the normalized poloidal flux and its
 *        derivative (rho, drho/dpsi) [1, rad/Wb].
 * @param E Electric field vector (Er, Ephi, Ez) [V/m].
 * @param n Density of plasma species (ne, ni1, ni2, ...) [m^-3].
 * @param T Temperature of plasma species (Te, Ti) [eV].
 * @param n0 Density of neutral species (n1, n2, ...) [m^-3].
 * @param T0 Temperature of neutral species (T1, T2, ...) [eV].
 * @param theta Poloidal Boozer coordinate and its derivatives (theta,
 *        dtheta/dr, dtheta/dphi, dtheta/dz) [rad, rad/m].
 * @param zeta output array [rad].
 * @param alpha Magnetic perturbation eigenfunction and its derivatives
 *        (Phi, dPhi/dr, dPhi/dphi, dPhi/dz) [1]
 * @param Phi Electric perturbation eigenfunction and its derivatives
 *        (Phi, dPhi/dr, dPhi/dphi, dPhi/dz) [1].
 * @param mhd_b Magnetic field perturbation components due to MHD
 *        (Br, Bphi, Bz) [T].
 * @param mhd_e Electric field perturbation components due to MHD
 *        (Er, Ephi, Ez) [V/m].
 * @param mhd_phi Electric field perturbation potential [V/m].
 */
void ascot_interpolate(
    Bfield *bfield, Efield *efield, Plasma *plasma, Neutral *neutral,
    Boozer *boozer, Mhd *mhd,
    size_t npnt, int modenumber, real r[npnt], real phi[npnt], real z[npnt],
    real t[npnt], real b[3][npnt], real bjac[9][npnt], real psi[4][npnt],
    real rho[2][npnt], real E[3][npnt], real n[][npnt], real T[2][npnt],
    real n0[][npnt], real T0[][npnt], real theta[4][npnt], real zeta[4][npnt],
    real alpha[5][npnt], real Phi[5][npnt], real mhd_b[3][npnt],
    real mhd_e[3][npnt], real mhd_phi[][npnt]);

/**
 * Evaluate collision coefficients and associated quantities.
 *
 * @param nspecies Number of plasma species.
 * @param npnt Number of evaluation points in velocity.
 * @param qa Test particle charge state.
 * @param ma Test particle mass [kg].
 * @param qb Plasma species charge states.
 * @param mb Plasma species masses [kg].
 * @param nb Plasma species densities [m^-3].
 * @param Tb Plasma species temperatures [J].
 * @param va Test particle velocity [m/s].
 * @param clog Coulomb logarithm [1].
 * @param mu0 Special function mu0 [1].
 * @param dmu0 Derivative of the special function mu0 [1].
 * @param mu1 Special function mu1 [1].
 * @param F Drag coefficient F [m/s].
 * @param Dpara Parallel diffusion coefficient [m^2/s].
 * @param Dperp Perpendicular diffusion coefficient [m^2/s].
 * @param K Drag coefficient K [m/s].
 * @param nu Pitch collision frequency [1/s].
 * @param Q Drag coefficient Q [m/s].
 * @param dQ Derivative of the drag coefficient Q [m/s].
 * @param dDpara Derivative of the parallel diffusion coefficient [m^2/s].
 */
void ascot_eval_collcoefs(
    size_t nspecies, size_t npnt, int qa, real ma, int qb[nspecies],
    real mb[nspecies], real nb[nspecies], real Tb[nspecies], real va[npnt],
    real clog[nspecies][npnt], real mu0[nspecies][npnt],
    real dmu0[nspecies][npnt], real mu1[nspecies][npnt], real F[nspecies][npnt],
    real Dpara[nspecies][npnt], real Dperp[nspecies][npnt],
    real K[nspecies][npnt], real nu[nspecies][npnt], real Q[nspecies][npnt],
    real dQ[nspecies][npnt], real dDpara[nspecies][npnt]);

/**
 * Evaluate physlib.h formulas excluding the collision coefficients.
 */
void ascot_eval_physlib(const real in[24], real out[30]);

/**
 * Return size of the ``real`` type.
 *
 * This can be used to determine if the code was compiled in single or double
 * precision.
 */
size_t ascot_sizeof_real(void);

/**
 * Map (rho, theta, phi) to (R, z) coordinates using Newton method.
 *
 * Due to padding, rho might not be exactly zero on the axis so we
 * return the axis position for small values of queried rho
 *
 * @param bfield Magnetic field data.
 * @param npnt Number of query points.
 * @param maxiter Maximum number of iterations in Newton algorithm before abort.
 * @param tol Maximum difference between two consecutive iterations before the
 *        value is accepted.
 * @param t Time instant when the inputs are interpolated [s].
 * @param rho Queried normalized poloidal flux [1].
 * @param theta Queried poloidal angle [rad].
 * @param phi Queried toroidal angle [rad].
 * @param rz Output array for (R, z) coordinates [m].
 * @param status Output array for status code (0: success, 1: used axis location
 *        because rho < rho_axis, 2: failed to evaluate axis, 3: failed to
 *        evaluate psi, 4: failed to evaluate psi, failed because of too many
 *        iterations).
 */
void ascot_map_rhotheta_to_rz(
    Bfield *bfield, size_t npnt, size_t maxiter, real tol, real t,
    real rho[npnt], real theta[npnt], real phi[npnt], real rz[2][npnt],
    uint8_t status[npnt]);

/**
 * Find psi on axis using the gradient descent method.
 *
 * @param bfield Magnetic field data.
 * @param maxiter Maximum number of iterations before failure.
 * @param ascend if true the algorithm instead ascends to find psi0 (> psi1)
 * @param step The step size [m].
 * @param tol Tolerance for accepted solution [m]. The solution is accepted if
 *        the distance between this and the previous iteration is below this
 *        value.
 * @param psi Value of psi on axis on success [Wb/rad].
 * @param rz Initial (R,z) position and also where the found axis location is
 *        stored [m].
 */
void ascot_find_psi_on_axis_2d(
    Bfield *bfield, size_t maxiter, size_t ascend, real step, real tol,
    real psi[1], real rz[2]);

/**
 * Find one psi minimum using the gradient descent method for 3D field
 * inside a sector (phimin < phi < phimax).
 *
 * Cannot find the global minimum if it is not inside the given sector.
 *
 * @param bfield Magnetic field data.
 * @param psi Value of psi on axis if this function did not fail.
 * @param rzphi Initial (R,z,phi) position where also the result is stored.
 * @param step The step size.
 * @param tol The current position is accepted if the distance (in meters)
 *        between this and the previous point is below this value.
 * @param maxiter Maximum number of iterations before failure.
 * @param ascent If true the algorithm instead ascends to find psi0 (> psi1).
 * @param phimin Lower limit for toroidal angle.
 * @param phimax Upper limit for toroidal angle.
 */
void ascot_find_psi_on_axis_3d(
    Bfield *bfield, size_t maxiter, int ascent, real phimin, real phimax,
    real step, real tol, real psi[1], real rzphi[3]);

/**
 * Return value of the end condition.
 *
 * @param name Name of the end condition.
 *        Note that this is not the name of the ENUM but the more user-friendly
 *        name used in a5py.
 */
int get_endcond(const char *name);

#endif
