/**
 * Implements "wall_contour2d.h".
 */
#include "wall_contour2d.h"
#include "defines.h"
#include "wall.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>

int WallContour2D_init(
    WallContour2D *wall, size_t n, real r[n], real z[n], int flag[n])
{
    wall->n = n;
    wall->flag = (int *)malloc(n * sizeof(int));
    wall->r = (real *)malloc(n * sizeof(real));
    wall->z = (real *)malloc(n * sizeof(real));
    real rmin = r[0], rmax = r[0];
    real zmin = z[0], zmax = z[0];
    for (size_t i = 0; i < n; i++)
    {
        rmin = fmin(rmin, r[i]);
        rmax = fmax(rmax, r[i]);
        zmin = fmin(zmin, z[i]);
        zmax = fmax(zmax, z[i]);
        wall->r[i] = r[i];
        wall->z[i] = z[i];
        wall->flag[i] = flag[i];
    }
    return 0;
}

void WallContour2D_free(WallContour2D *wall)
{
    free(wall->r);
    free(wall->z);
    free(wall->flag);
}

void WallContour2D_offload(WallContour2D *wall)
{
    (void)wall;
    GPU_MAP_TO_DEVICE(
        wall->r [0:wall->n], wall->z [0:wall->n], wall->flag [0:wall->n])
}

size_t WallContour2D_eval_intersection(
    real rpz[3], real r1, real phi1, real z1, real r2, real phi2, real z2, WallContour2D *wall)
{
    const real eps = 1e-12;

    rpz[0] = 1.0;
    rpz[1] = 0.0;
    rpz[2] = 0.0;

    // Cartesian line endpoints
    real x1 = r1 * cos(phi1);
    real y1 = r1 * sin(phi1);
    real x2 = r2 * cos(phi2);
    real y2 = r2 * sin(phi2);

    real dx = x2 - x1;
    real dy = y2 - y1;
    real dz = z2 - z1;

    size_t element = 0;
    real closest_t = 2.0;
    for (size_t i = 0; i < wall->n - 1; i++)
    {
        real ra = wall->r[i];
        real za = wall->z[i];
        real rb = wall->r[i+1];
        real zb = wall->z[i+1];

        real A = 0.0, B = 0.0, C = 0.0;
        real roots[2];
        int nroots = 0;
        int solve_quadratic = 1;
        int coplanar = 0;

        if (za != zb) {
            real k = (rb - ra) / (zb - za);
            real R0 = ra + k * (z1 - za);
            real kz = k * dz;

            A = dx*dx + dy*dy - kz*kz;
            B = 2.0 * (x1*dx + y1*dy - R0*kz);
            C = x1*x1 + y1*y1 - R0*R0;
        }
        else if (dz != 0.0) {
            roots[nroots++] = (za - z1) / dz;
            solve_quadratic = 0;
        }
        else {
            if (fabs(z1 - za) > eps)
                continue;

            coplanar = 1;
            real rmin = fmin(ra, rb);
            real rmax = fmax(ra, rb);
            real rstart = hypot(x1, y1);
            if (rstart >= rmin - eps && rstart <= rmax + eps) {
                roots[nroots++] = 0.0;
                solve_quadratic = 0;
            }

            // From outside the annulus, first enter through the nearer boundary.
            real radius = rstart < rmin ? rmin : rmax;
            A = dx*dx + dy*dy;
            B = 2.0 * (x1*dx + y1*dy);
            C = (rstart - radius) * (rstart + radius);
        }

        if (solve_quadratic && (coplanar ? A == 0.0 : fabs(A) < eps)) {
            if (fabs(B) >= eps)
                roots[nroots++] = -C / B;
        }
        else if (solve_quadratic) {
            real D = B*B - 4.0*A*C;

            if (D >= -eps) {
                D = fmax(D, 0.0);

                real sqrtD = sqrt(D);

                if (coplanar ? sqrtD == 0.0 : sqrtD < eps) {
                    roots[nroots++] = -B / (2.0*A);
                }
                else {
                    real q = -0.5 * (B + copysign(sqrtD, B));

                    roots[nroots++] = q / A;
                    roots[nroots++] = C / q;
                }
            }
        }

        int count = 0;
        real element_t = 2.0;

        for (int j = 0; j < nroots; j++) {
            real t = roots[j];

            if (t < -eps || t > 1.0 + eps)
                continue;

            real x = x1 + t*dx;
            real y = y1 + t*dy;
            real z = z1 + t*dz;

            if (z < fmin(za, zb) - eps ||
                z > fmax(za, zb) + eps)
                continue;
            real r = hypot(x, y);
            if (za == zb &&
                (r < fmin(ra, rb) - eps || r > fmax(ra, rb) + eps))
                continue;

            element_t = fmin(element_t, t);
            count++;
        }

        if (count > 0 && (count == 1 || coplanar) &&
            element_t < closest_t) {
            real x = x1 + element_t*dx;
            real y = y1 + element_t*dy;
            closest_t = element_t;
            rpz[0] = hypot(x, y);
            rpz[1] = atan2(y, x);
            rpz[2] = z1 + element_t*dz;
            element = i + 1;
        }
    }

    return element;
}
