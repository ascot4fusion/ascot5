/**
 * Implements "bfield_mesh2d.h".
 */
#include "bfield_mesh2d.h"
#include "bfield.h"
#include "defines.h"
#include "utils/interp.h"
#include "utils/mathlib.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

 #include <stdbool.h> 

int BfieldMesh2D_init(
    BfieldMesh2D *bfield, size_t nr, size_t nz, real rlim[2], real zlim[2],
    real axisrz[2], real psilimits[2], real psi[nr * nz], real br[nr * nz],
    real bz[nr * nz], real bphi[nr * nz])
{
    int err = 0;
    bfield->axisrz[0] = axisrz[0];
    bfield->axisrz[1] = axisrz[1];
    bfield->psilimits[0] = psilimits[0];
    bfield->psilimits[1] = psilimits[1];

    err += Spline2D_init(
        &bfield->psi, nr, nz, NATURALBC, NATURALBC, rlim, zlim, psi);
    err += Spline2D_init(
        &bfield->br, nr, nz, NATURALBC, NATURALBC, rlim, zlim, br);
    err += Spline2D_init(
        &bfield->bz, nr, nz, NATURALBC, NATURALBC, rlim, zlim, bz);
    err += Spline2D_init(
        &bfield->bphi, nr, nz, NATURALBC, NATURALBC, rlim, zlim, bphi);
    
    bfield->vertex_count = nr * nz;
    bfield->vertices = xmalloc(&err, bfield->vertex_count * sizeof(Vertex2D));
    for (size_t r = 0; r < nr; r++) {
        for (size_t z = 0; z < nz; z++) {
            real tr = (real)r / (nr - 1);
            real tz = (real)z / (nz - 1);
            size_t i = r * nz + z;
            bfield->vertices[i].r = rlim[0] * (1 - tr) + rlim[1] * tr;
            bfield->vertices[i].z = zlim[0] * (1 - tz) + zlim[1] * tz;
            bfield->vertices[i].psi = psi[i];
            bfield->vertices[i].br = br[i];
            bfield->vertices[i].bz = bz[i];
            bfield->vertices[i].bphi = bphi[i];
        }
    }

    bfield->triangle_count = 2 * (nr - 1) * (nz - 1);
    bfield->indices = xmalloc(&err, 3 * bfield->triangle_count * sizeof(unsigned int));
    for (size_t r = 0; r < nr - 1; r++) {
        for (size_t z = 0; z < nz - 1; z++) {
            size_t i = r * (nz - 1) + z;
            // NOTE: the winding might matter so maybe swap around to test?
            
            /**  Triangle configuration:
             *   |---|---|---|
             *   |U /|U /|U /|
             *   | / | / | / | ...
             *   |/ L|/ L|/ L|
             *   |^^^|^^^|^^^|
             *   |U /|U /|U /|
             *   | / | / | / |
             *   |/ L|/ L|/ L|
             *   |^^^|^^^|^^^|
             *          .       .
             *          .        .
             *          .         .
             */

            // Upper triangle
            bfield->indices[6 * i + 0] = r * nz + z;
            bfield->indices[6 * i + 1] = (r + 1) * nz + z;
            bfield->indices[6 * i + 2] = r * nz + (z + 1);

            // Lower triangle
            bfield->indices[6 * i + 3] = (r + 1) * nz + z;
            bfield->indices[6 * i + 4] = (r + 1) * nz + (z + 1);
            bfield->indices[6 * i + 5] = r * nz + (z + 1);
        }
    }

    return err;
}

void BfieldMesh2D_free(BfieldMesh2D *bfield)
{
    free(bfield->psi.c);
    free(bfield->br.c);
    free(bfield->bphi.c);
    free(bfield->bz.c);

    free(bfield->vertices);
    free(bfield->indices);
}

void BfieldMesh2D_offload(BfieldMesh2D *bfield)
{
    (void)bfield;
    GPU_MAP_TO_DEVICE(
        bfield->vertex_count, bfield->triangle_count,
        bfield->vertices[0:bfield->vertex_count], bfield->indices[0:bfield->triangle_count * 3],
        bfield->psi, bfield->br, bfield->bphi, bfield->bz,
        bfield->psi.c [0:bfield->psi.nx * bfield->psi.ny * NSIZE_COMP2D],
        bfield->br.c [0:bfield->br.nx * bfield->br.ny * NSIZE_COMP2D],
        bfield->bphi.c [0:bfield->bphi.nx * bfield->bphi.ny * NSIZE_COMP2D],
        bfield->bz.c [0:bfield->bz.nx * bfield->bz.ny * NSIZE_COMP2D])
}

//  Barycentric Coordinate Point-in-Triangle Test.
bool point_triangle_intersects(real r, real z, const Vertex2D* v1, const Vertex2D* v2, const Vertex2D* v3, real barycentric[3])
{
    // Maybe save det on the triangle as it is being re calculated constantlly?
    real det = (v2->z - v3->z) * (v1->r - v3->r) + (v3->r - v2->r) * (v1->z - v3->z);
    real inv_det = 1.0 / det;

    // Degenerate triangle
    if (fabs(det) < 1e-14) {
        return false;
    }

    barycentric[0] = ((v2->z - v3->z) * (r - v3->r) + (v3->r - v2->r) * (z - v3->z)) * inv_det;
    barycentric[1] = ((v3->z - v1->z) * (r - v3->r) + (v1->r - v3->r) * (z - v3->z)) * inv_det;
    barycentric[2] = 1.0 - barycentric[0] - barycentric[1];

    const real eps = 1e-12;

    return barycentric[0] >= -eps
        && barycentric[1] >= -eps
        && barycentric[2] >= -eps;
}

/*
Derivatives: 
dBx/dr = ((v1->bx - v3->bx) * (v2->z - v3->z) + (v2->bx - v3->bx) * (v3->z - v1->z)) * inv_det;
dBx/dz = ((v1->bx - v3->bx) * (v3->r - v2->r) + (v2->bx - v3->bx) * (v1->r - v3->r)) * inv_det;
*/

int point_mesh_intersection(real r, real z, const BfieldMesh2D *bfield, real barycentric[3])
{
    for (unsigned int i = 0; i < bfield->triangle_count; i++) {
        const Vertex2D* v1 = &bfield->vertices[bfield->indices[3 * i + 0]];
        const Vertex2D* v2 = &bfield->vertices[bfield->indices[3 * i + 1]];
        const Vertex2D* v3 = &bfield->vertices[bfield->indices[3 * i + 2]];
        if (!point_triangle_intersects(r, z, v1, v2, v3, barycentric))
            continue;
        
        return i;
    }

    // No triangle found!
    return -1;
}

err_t BfieldMesh2D_eval_psi(
    real psi[1], real r, real z, BfieldMesh2D *bfield)
{
    real barycentric[3];
    int id = point_mesh_intersection(r, z, bfield, barycentric); 
    if (id == -1)
        return ERR_INTERPOLATED_OUTSIDE_RANGE;

    const Vertex2D* v1 = &bfield->vertices[bfield->indices[3 * id + 0]];
    const Vertex2D* v2 = &bfield->vertices[bfield->indices[3 * id + 1]];
    const Vertex2D* v3 = &bfield->vertices[bfield->indices[3 * id + 2]];

    psi[0] = barycentric[0] * v1->psi  + barycentric[1] * v2->psi   + barycentric[2] * v3->psi;

    return 0;
}

err_t BfieldMesh2D_eval_psi_dpsi(
    real psi_dpsi[4], real r, real z, BfieldMesh2D *bfield)
{
    real barycentric[3];
    int id = point_mesh_intersection(r, z, bfield, barycentric); 
    if (id == -1)
        return ERR_INTERPOLATED_OUTSIDE_RANGE;

    const Vertex2D* v1 = &bfield->vertices[bfield->indices[3 * id + 0]];
    const Vertex2D* v2 = &bfield->vertices[bfield->indices[3 * id + 1]];
    const Vertex2D* v3 = &bfield->vertices[bfield->indices[3 * id + 2]];

    psi_dpsi[0] = barycentric[0] * v1->psi   + barycentric[1] * v2->psi   + barycentric[2] * v3->psi;

    real det = (v2->z - v3->z) * (v1->r - v3->r) + (v3->r - v2->r) * (v1->z - v3->z);
    real inv_det = 1.0 / det;

    // Derivatives of psi
    real dpsi_dr = ((v1->psi - v3->psi) * (v2->z - v3->z) + (v2->psi - v3->psi) * (v3->z - v1->z)) * inv_det;
    real dpsi_dz = ((v1->psi - v3->psi) * (v3->r - v2->r) + (v2->psi - v3->psi) * (v1->r - v3->r)) * inv_det;

    psi_dpsi[1] = dpsi_dr;
    psi_dpsi[2] = 0;
    psi_dpsi[3] = dpsi_dz;

    return 0;
}

// 2.5 hrs
err_t BfieldMesh2D_eval_b(real b[3], real r, real z, BfieldMesh2D *bfield)
{
    real barycentric[3];
    int id = point_mesh_intersection(r, z, bfield, barycentric); 
    if (id == -1)
        return ERR_INTERPOLATED_OUTSIDE_RANGE;

    const Vertex2D* v1 = &bfield->vertices[bfield->indices[3 * id + 0]];
    const Vertex2D* v2 = &bfield->vertices[bfield->indices[3 * id + 1]];
    const Vertex2D* v3 = &bfield->vertices[bfield->indices[3 * id + 2]];

    b[0] = barycentric[0] * v1->br   + barycentric[1] * v2->br   + barycentric[2] * v3->br;
    b[1] = barycentric[0] * v1->bphi + barycentric[1] * v2->bphi + barycentric[2] * v3->bphi;
    b[2] = barycentric[0] * v1->bz   + barycentric[1] * v2->bz   + barycentric[2] * v3->bz;

    // Triangle determinant
    real det = (v2->z - v3->z) * (v1->r - v3->r) + (v3->r - v2->r) * (v1->z - v3->z);
    real inv_det = 1.0 / det;

    // Derivatives of psi
    real dpsi_dr = ((v1->psi - v3->psi) * (v2->z - v3->z) + (v2->psi - v3->psi) * (v3->z - v1->z)) * inv_det;
    real dpsi_dz = ((v1->psi - v3->psi) * (v3->r - v2->r) + (v2->psi - v3->psi) * (v1->r - v3->r)) * inv_det;

    // Poloidal magnetic field correction
    b[0] -= dpsi_dz / r;
    b[2] += dpsi_dr / r;

    return 0;
}

err_t BfieldMesh2D_eval_b_db(
    real b_db[12], real r, real z, BfieldMesh2D *bfield)
{
    real barycentric[3];
    int id = point_mesh_intersection(r, z, bfield, barycentric); 
    if (id == -1)
        return ERR_INTERPOLATED_OUTSIDE_RANGE;

    const Vertex2D* v1 = &bfield->vertices[bfield->indices[3 * id + 0]];
    const Vertex2D* v2 = &bfield->vertices[bfield->indices[3 * id + 1]];
    const Vertex2D* v3 = &bfield->vertices[bfield->indices[3 * id + 2]];

    b_db[0] = barycentric[0] * v1->br   + barycentric[1] * v2->br   + barycentric[2] * v3->br;
    b_db[1] = barycentric[0] * v1->bphi + barycentric[1] * v2->bphi + barycentric[2] * v3->bphi;
    b_db[2] = barycentric[0] * v1->bz   + barycentric[1] * v2->bz   + barycentric[2] * v3->bz;

    real det = (v2->z - v3->z) * (v1->r - v3->r) + (v3->r - v2->r) * (v1->z - v3->z);
    real inv_det = 1.0 / det;

    // Derivatives of br
    real dbr_dr = ((v1->br - v3->br) * (v2->z - v3->z) + (v2->br - v3->br) * (v3->z - v1->z)) * inv_det;
    real dbr_dz = ((v1->br - v3->br) * (v3->r - v2->r) + (v2->br - v3->br) * (v1->r - v3->r)) * inv_det;

    // Derivatives of bphi
    real dbphi_dr = ((v1->bphi - v3->bphi) * (v2->z - v3->z) + (v2->bphi - v3->bphi) * (v3->z - v1->z)) * inv_det;
    real dbphi_dz = ((v1->bphi - v3->bphi) * (v3->r - v2->r) + (v2->bphi - v3->bphi) * (v1->r - v3->r)) * inv_det;

    // Derivatives of bz
    real dbz_dr = ((v1->bz - v3->bz) * (v2->z - v3->z) + (v2->bz - v3->bz) * (v3->z - v1->z)) * inv_det;
    real dbz_dz = ((v1->bz - v3->bz) * (v3->r - v2->r) + (v2->bz - v3->bz) * (v1->r - v3->r)) * inv_det;

    // Derivatives of psi
    real dpsi_dr = ((v1->psi - v3->psi) * (v2->z - v3->z) + (v2->psi - v3->psi) * (v3->z - v1->z)) * inv_det;
    real dpsi_dz = ((v1->psi - v3->psi) * (v3->r - v2->r) + (v2->psi - v3->psi) * (v1->r - v3->r)) * inv_det;

    b_db[0] -= dpsi_dz / r;
    b_db[3] = dbr_dr + dpsi_dz / (r * r);
    b_db[5] = dbr_dz;
    b_db[2] += dpsi_dr / r;
    b_db[9] = dbz_dr - dpsi_dr / (r * r);
    b_db[11] = dbz_dz;

    b_db[6] = dbphi_dr;
    b_db[8] = dbphi_dz;

    b_db[4] = 0;
    b_db[7] = 0;
    b_db[10] = 0;

    return 0;
}

err_t BfieldMesh2D_eval_axisrz(real rz[2], BfieldMesh2D *bfield)
{
    rz[0] = bfield->axisrz[0];
    rz[1] = bfield->axisrz[1];
    return 0;
}
