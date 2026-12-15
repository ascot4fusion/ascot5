/**
 * Miscellaneous tools.
 */
#include "ascot.h"
#include "data/bfield.h"
#include "defines.h"
#include "parallel.h"
#include <math.h>

typedef enum
{
    SUCCESS,
    EXTRAPOLATED,
    FAILED_AXIS,
    FAILED_PSI,
    FAILED_DRHO,
    FAILED_ITER
} map_rhotheta_to_rz_status;

size_t ascot_sizeof_real(void) { return sizeof(real); }

void ascot_map_rhotheta_to_rz(
    Bfield *bfield, size_t npnt, size_t maxiter, real tol, real t,
    real rho[npnt], real theta[npnt], real phi[npnt], real rz[2][npnt],
    uint8_t status[npnt])
{
    (void)t;
    #pragma omp parallel for
    for (size_t j = 0; j < npnt; j++)
    {
        real axisrz[2], psi_dpsi[4], rho_drho[4];
        // TODO: calculate using acceleration structure
        mesh_index_t mesh_hint = 0;
        if (Bfield_eval_axis_rz(axisrz, bfield, phi[j]))
        {
            status[j] = FAILED_AXIS;
            continue;
        }
        if (Bfield_eval_psi_dpsi(
                psi_dpsi, axisrz[0], phi[j], axisrz[1], t, bfield, &mesh_hint))
        {
            status[j] = FAILED_PSI;
            continue;
        }
        if (Bfield_eval_rho_drho(rho_drho, psi_dpsi, bfield))
        {
            status[j] = FAILED_PSI;
            continue;
        }
        if (rho_drho[0] > rho[j])
        {
            rz[0][j] = axisrz[0];
            rz[1][j] = axisrz[1];
            status[j] = EXTRAPOLATED;
            continue;
        }

        real a = 0.0, b = 5.0;
        real costh = cos(theta[j]);
        real sinth = sin(theta[j]);
        size_t iter;
        for (iter = 0; iter < maxiter; iter++)
        {
            real c = 0.5 * (a + b);
            real rj = axisrz[0] + c * costh;
            real zj = axisrz[1] + c * sinth;
            if (rj < 0)
            {
                b = c;
                continue;
            }
            if (Bfield_eval_psi_dpsi(
                    psi_dpsi, rj, phi[j], zj, t, bfield, &mesh_hint))
            {
                b = c;
                continue;
            }
            if (Bfield_eval_rho_drho(rho_drho, psi_dpsi, bfield))
            {
                b = c;
                continue;
            }
            if (fabs(rho[j] - rho_drho[0]) < tol)
            {
                rz[0][j] = rj;
                rz[1][j] = zj;
                status[j] = SUCCESS;
                break;
            }
            if (rho[j] < rho_drho[0])
            {
                b = c;
            }
            else
            {
                a = c;
            }
        }
        if (iter == maxiter)
        {
            status[j] = FAILED_ITER;
        }
    }
}

void ascot_find_psi_on_axis_2d(
    Bfield *bfield, size_t maxiter, size_t ascend, real step, real tol,
    real psi[1], real rz[2])
{

    if (ascend)
        step = -1 * step;

    real phi = 0.0, time = 0.0;
    real psidpsi[4], nextrz[2];
    // TODO: calculate using acceleration structure
    mesh_index_t mesh_hint = 0;
    Bfield_eval_psi_dpsi(psidpsi, rz[0], phi, rz[1], time, bfield, &mesh_hint);

    size_t iter = 0;
    while (1)
    {
        if (Bfield_eval_psi_dpsi(
                psidpsi, rz[0], phi, rz[1], time, bfield, &mesh_hint))
        {
            break;
        }
        nextrz[0] = rz[0] - step * psidpsi[1];
        nextrz[1] = rz[1] - step * psidpsi[3];

        // Check convergence
        if (sqrt(
                (nextrz[0] - rz[0]) * (nextrz[0] - rz[0]) +
                (nextrz[1] - rz[1]) * (nextrz[1] - rz[1])) < tol)
        {
            psi[0] = psidpsi[0];
            rz[0] = nextrz[0];
            rz[1] = nextrz[1];

            // Add a bit of padding
            Bfield_eval_psi_dpsi(
                psidpsi, rz[0], phi, rz[1], time, bfield, &mesh_hint);
            psi[0] = psi[0] + (tol * psidpsi[1] + tol * psidpsi[3]);
            break;
        }

        rz[0] = nextrz[0];
        rz[1] = nextrz[1];
        iter++;

        if (iter == maxiter)
        {
            break;
        }
    }
}

void ascot_find_psi_on_axis_3d(
    Bfield *bfield, size_t maxiter, int ascent, real phimin, real phimax,
    real step, real tol, real psi[1], real rzphi[3])
{

    if (ascent)
    {
        step = -1 * step;
    }

    double time = 0.0;
    real psidpsi[4], nextrzphi[3];
    // TODO: calculate using acceleration structure
    mesh_index_t mesh_hint = 0;
    Bfield_eval_psi_dpsi(
        psidpsi, rzphi[0], rzphi[2], rzphi[1], time, bfield, &mesh_hint);

    size_t iter = 0;
    while (1)
    {
        if (Bfield_eval_psi_dpsi(
                psidpsi, rzphi[0], rzphi[2], rzphi[1], time, bfield,
                &mesh_hint))
        {
            break;
        }
        nextrzphi[0] = rzphi[0] - step * psidpsi[1];            // R
        nextrzphi[1] = rzphi[1] - step * psidpsi[3];            // z
        nextrzphi[2] = rzphi[2] - step / rzphi[0] * psidpsi[2]; // phi

        /* Check that phi remained inside the sector. If not, use the value on
           the sector boundary. */
        if (nextrzphi[2] > phimax)
        {
            nextrzphi[2] = phimax;
        }
        if (nextrzphi[2] < phimin)
        {
            nextrzphi[2] = phimin;
        }

        /* Check convergence (phi difference must be multiplied by R to get
        the arc length which has dimensions of L) */
        if (sqrt(
                (nextrzphi[0] - rzphi[0]) * (nextrzphi[0] - rzphi[0]) +
                (nextrzphi[1] - rzphi[1]) * (nextrzphi[1] - rzphi[1]) +
                rzphi[0] * (nextrzphi[2] - rzphi[2]) * rzphi[0] *
                    (nextrzphi[2] - rzphi[2])) < tol)
        {
            psi[0] = psidpsi[0];
            rzphi[0] = nextrzphi[0];
            rzphi[1] = nextrzphi[1];
            rzphi[2] = nextrzphi[2];

            // Add a bit of padding
            Bfield_eval_psi_dpsi(
                psidpsi, rzphi[0], rzphi[2], rzphi[1], time, bfield,
                &mesh_hint);
            psi[0] = psi[0] +
                     (tol * (psidpsi[1] + psidpsi[2] / rzphi[0] + psidpsi[3]));
            break;
        }

        rzphi[0] = nextrzphi[0];
        rzphi[1] = nextrzphi[1];
        rzphi[2] = nextrzphi[2];
        iter++;

        if (iter == maxiter)
        {
            break;
        }
    }
}
