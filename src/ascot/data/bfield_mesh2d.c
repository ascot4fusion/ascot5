/**
 * Implements "bfield_mesh2d.h".
 */
#include "bfield_mesh2d.h"
#include "bfield.h"
#include "bfield_data.h"
#include "defines.h"
#include "utils/bah.h"
#include "utils/interp.h"
#include "utils/mathlib.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <stdbool.h>

#define ALLOC_ERR_CHECK                                                        \
    if (err)                                                                   \
    {                                                                          \
        BfieldMesh2D_free(bfield);                                             \
        return err;                                                            \
    }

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

    // free(NULL) is a no-op if allocation fails
    bfield->vertices = NULL;
    bfield->indices = NULL;
    bfield->neighbors = NULL;
    bfield->bah.nodes = NULL;
    bfield->bah.triangles_ids = NULL;

    bfield->vertex_count = nr * nz;
    bfield->vertices = xmalloc(&err, bfield->vertex_count * sizeof(Vertex2D));
    ALLOC_ERR_CHECK

    for (size_t r = 0; r < nr; r++)
    {
        for (size_t z = 0; z < nz; z++)
        {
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

    // TODO: delete when we get the mesh from somewhere else
    bfield->triangle_count = 2 * (nr - 1) * (nz - 1);
    bfield->indices =
        xmalloc(&err, 3 * bfield->triangle_count * sizeof(mesh_index_t));
    ALLOC_ERR_CHECK
    for (size_t r = 0; r < nr - 1; r++)
    {
        for (size_t z = 0; z < nz - 1; z++)
        {
            size_t i = r * (nz - 1) + z;
            // Both triangles are counter-clockwise in (R, z)
            // as required by walk_step.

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

    // BAH creation
    AABS *aabss = xmalloc(&err, bfield->triangle_count * sizeof(AABS));
    if (err)
    {
        BfieldMesh2D_free(bfield);
        return err;
    }
    real *centers = xmalloc(&err, 2 * bfield->triangle_count * sizeof(real));
    if (err)
    {
        free(aabss);
        BfieldMesh2D_free(bfield);
        return err;
    }

    for (mesh_index_t i = 0; i < bfield->triangle_count; i++) {
        aabss[i] = DEFAULT_AABS;

        const Vertex2D *v1 = &bfield->vertices[bfield->indices[3 * i + 0]];
        const Vertex2D *v2 = &bfield->vertices[bfield->indices[3 * i + 1]];
        const Vertex2D *v3 = &bfield->vertices[bfield->indices[3 * i + 2]];

        aabss[i].max_r = fmax(aabss[i].max_r, v1->r);
        aabss[i].max_r = fmax(aabss[i].max_r, v2->r);
        aabss[i].max_r = fmax(aabss[i].max_r, v3->r);

        aabss[i].min_r = fmin(aabss[i].min_r, v1->r);
        aabss[i].min_r = fmin(aabss[i].min_r, v2->r);
        aabss[i].min_r = fmin(aabss[i].min_r, v3->r);

        aabss[i].max_z = fmax(aabss[i].max_z, v1->z);
        aabss[i].max_z = fmax(aabss[i].max_z, v2->z);
        aabss[i].max_z = fmax(aabss[i].max_z, v3->z);

        aabss[i].min_z = fmin(aabss[i].min_z, v1->z);
        aabss[i].min_z = fmin(aabss[i].min_z, v2->z);
        aabss[i].min_z = fmin(aabss[i].min_z, v3->z);

        centers[2 * i + 0] = (v1->r + v2->r + v3->r) / 3.0;
        centers[2 * i + 1] = (v1->z + v2->z + v3->z) / 3.0;
    }

    err = bah_create(&bfield->bah, bfield->triangle_count, aabss, centers);
    free(aabss);
    free(centers);
    
    ALLOC_ERR_CHECK;

    /* neighbors[3 * t + k] is the triangle across the edge opposite vertex k
     * of triangle t, or MESH_INDEX_NONE on the boundary. With
     * A = (r, z), B = (r+1, z), C = (r, z+1), D = (r+1, z+1):
     *   U = [A, B, C]: opp. A -> L same cell,    opp. B -> L of (r-1, z),
     *                  opp. C -> L of (r, z-1)
     *   L = [B, D, C]: opp. B -> U of (r, z+1),  opp. D -> U same cell,
     *                  opp. C -> U of (r+1, z)
     */
    bfield->neighbors =
        xmalloc(&err, 3 * bfield->triangle_count * sizeof(mesh_index_t));
    ALLOC_ERR_CHECK
    for (size_t r = 0; r < nr - 1; r++)
    {
        for (size_t z = 0; z < nz - 1; z++)
        {
            const size_t i = r * (nz - 1) + z;
            const mesh_index_t upper = 2 * i;
            const mesh_index_t lower = 2 * i + 1;

            // Upper triangle
            bfield->neighbors[6 * i + 0] = lower;
            bfield->neighbors[6 * i + 1] =
                r > 0 ? 2 * ((r - 1) * (nz - 1) + z) + 1 : MESH_INDEX_NONE;
            bfield->neighbors[6 * i + 2] =
                z > 0 ? 2 * (r * (nz - 1) + (z - 1)) + 1 : MESH_INDEX_NONE;

            // Lower triangle
            bfield->neighbors[6 * i + 3] =
                z + 1 < nz - 1 ? 2 * (r * (nz - 1) + (z + 1)) : MESH_INDEX_NONE;
            bfield->neighbors[6 * i + 4] = upper;
            bfield->neighbors[6 * i + 5] =
                r + 1 < nr - 1 ? 2 * ((r + 1) * (nz - 1) + z) : MESH_INDEX_NONE;
        }
    }

    return err;
}

void BfieldMesh2D_free(BfieldMesh2D *bfield)
{
    free(bfield->vertices);
    free(bfield->indices);
    free(bfield->neighbors);

    bah_free(&bfield->bah);
}

void BfieldMesh2D_offload(BfieldMesh2D *bfield)
{
    (void)bfield;
    GPU_MAP_TO_DEVICE(
        bfield->vertices [0:bfield->vertex_count],
        bfield->indices [0:3 * bfield->triangle_count],
        bfield->neighbors [0:3 * bfield->triangle_count])
}

static mesh_index_t point_mesh_intersection(
    real r, real z, const BfieldMesh2D *bfield, real barycentric[3])
{
    return bah_intersect(r, z, &bfield->bah, bfield->vertices, bfield->indices, barycentric);
}

/* Returns the neighbor slot to cross, or -1 if target is inside or within
 * a tolerance. The neighbor is chosen to be one that maximizes the signed
 * distance to the shared edge. */
static int walk_step(
    const BfieldMesh2D *mesh, const mesh_index_t cur, const real target[2])
{
    int best = -1;
    // Starting from the tolerance instead of zero prevents round-off from
    // placing a point on a shared edge outside of both triangles, which would
    // make the walk bounce between the two forever.
    real max_d = 1e-12;
    for (int i = 0; i < 3; i++)
    {
        const Vertex2D *a = &mesh->vertices[mesh->indices[3 * cur + i]];
        const Vertex2D *b =
            &mesh->vertices[mesh->indices[3 * cur + (i + 1) % 3]];

        const real ax = a->r, ay = a->z;
        const real bx = b->r, by = b->z;
        // outward for counter-clockwise
        // TODO: precompute normalized constant, check a few commits back
        const real nx = by - ay, ny = -(bx - ax);
        const real d =
            (nx * (target[0] - ax) + ny * (target[1] - ay)) / hypot(nx, ny);
        if (d > max_d)
        {
            max_d = d;
            best = (i + 2) % 3;
        }
    }
    return best;
}

/** Walks from triangle cur towards target. Returns the triangle containing
 * target, or `MESH_INDEX_NONE` if target is outside the mesh. */
static mesh_index_t
walk(const BfieldMesh2D *mesh, mesh_index_t cur, const real target[2])
{
    // A walk that visits more triangles than there are in the mesh is cycling.
    for (size_t i = 0; i < mesh->triangle_count; i++)
    {
        const int next = walk_step(mesh, cur, target);
        if (next == -1)
        {
            return cur;
        }
        const mesh_index_t next_idx = mesh->neighbors[3 * cur + next];
        if (next_idx == MESH_INDEX_NONE)
        {
            return MESH_INDEX_NONE;
        }
        cur = next_idx;
    }
    real berycentric[3];
    return bah_intersect(target[0], target[1], &mesh->bah, mesh->vertices, mesh->indices, berycentric);
}

/** Finds the triangle containing (r, z) and the barycentric coordinates of the
 * point in it. Returns MESH_INDEX_NONE if the point is outside the mesh.
 *
 * The search starts from the triangle in mesh_hint, which is then updated to
 * the triangle that was found. The hint is left as is if the point is outside
 * the mesh. If mesh_hint is NULL or not a valid triangle, the search starts
 * from the first triangle. */
static mesh_index_t locate(
    real r, real z, const BfieldMesh2D *bfield, mesh_index_t *mesh_hint,
    real barycentric[3])
{       
    const real target[2] = {r, z};
    mesh_index_t start = 0;
    if (mesh_hint != NULL && *mesh_hint < bfield->triangle_count)
        start = *mesh_hint;
    else {   
        mesh_index_t id = bah_intersect(r, z, &bfield->bah, bfield->vertices, bfield->indices, barycentric);
        if (id == MESH_INDEX_NONE)
            return MESH_INDEX_NONE;
        if (mesh_hint != NULL)
            *mesh_hint = id;
        return id;
    }

    const mesh_index_t id = walk(bfield, start, target);
    if (id == MESH_INDEX_NONE)
        return MESH_INDEX_NONE;
    if (mesh_hint != NULL)
        *mesh_hint = id;

    get_barycentric(
        r, z, &bfield->vertices[bfield->indices[3 * id + 0]],
        &bfield->vertices[bfield->indices[3 * id + 1]],
        &bfield->vertices[bfield->indices[3 * id + 2]], barycentric);
    return id;
}

/*
 * Derivatives:
 * dBx/dr = ((v1->bx - v3->bx) * (v2->z - v3->z)
 *           + (v2->bx - v3->bx) * (v3->z - v1->z)) * inv_det;
 * dBx/dz = ((v1->bx - v3->bx) * (v3->r - v2->r)
 *           + (v2->bx - v3->bx) * (v1->r - v3->r)) * inv_det;
 */

err_t BfieldMesh2D_eval_psi(
    real psi[1], real r, real z, BfieldMesh2D *bfield, mesh_index_t *mesh_hint)
{
    real barycentric[3];
    const mesh_index_t id = locate(r, z, bfield, mesh_hint, barycentric);
    if (id == MESH_INDEX_NONE)
        return ERR_INTERPOLATED_OUTSIDE_RANGE;

    const Vertex2D *v1 = &bfield->vertices[bfield->indices[3 * id + 0]];
    const Vertex2D *v2 = &bfield->vertices[bfield->indices[3 * id + 1]];
    const Vertex2D *v3 = &bfield->vertices[bfield->indices[3 * id + 2]];

    psi[0] = barycentric[0] * v1->psi + barycentric[1] * v2->psi +
             barycentric[2] * v3->psi;

    return 0;
}

err_t BfieldMesh2D_eval_psi_dpsi(
    real psi_dpsi[4], real r, real z, BfieldMesh2D *bfield,
    mesh_index_t *mesh_hint)
{
    real barycentric[3];
    const mesh_index_t id = locate(r, z, bfield, mesh_hint, barycentric);
    if (id == MESH_INDEX_NONE)
        return ERR_INTERPOLATED_OUTSIDE_RANGE;

    const Vertex2D *v1 = &bfield->vertices[bfield->indices[3 * id + 0]];
    const Vertex2D *v2 = &bfield->vertices[bfield->indices[3 * id + 1]];
    const Vertex2D *v3 = &bfield->vertices[bfield->indices[3 * id + 2]];

    psi_dpsi[0] = barycentric[0] * v1->psi + barycentric[1] * v2->psi +
                  barycentric[2] * v3->psi;

    // Triangle determinant
    real det =
        (v2->z - v3->z) * (v1->r - v3->r) + (v3->r - v2->r) * (v1->z - v3->z);
    real inv_det = 1.0 / det;

    // Derivatives of psi
    real dpsi_dr = ((v1->psi - v3->psi) * (v2->z - v3->z) +
                    (v2->psi - v3->psi) * (v3->z - v1->z)) *
                   inv_det;
    real dpsi_dz = ((v1->psi - v3->psi) * (v3->r - v2->r) +
                    (v2->psi - v3->psi) * (v1->r - v3->r)) *
                   inv_det;

    psi_dpsi[1] = dpsi_dr;
    psi_dpsi[2] = 0;
    psi_dpsi[3] = dpsi_dz;

    return 0;
}

err_t BfieldMesh2D_eval_b(
    real b[3], real r, real z, BfieldMesh2D *bfield, mesh_index_t *mesh_hint)
{
    real barycentric[3];
    const mesh_index_t id = locate(r, z, bfield, mesh_hint, barycentric);
    if (id == MESH_INDEX_NONE)
        return ERR_INTERPOLATED_OUTSIDE_RANGE;

    const Vertex2D *v1 = &bfield->vertices[bfield->indices[3 * id + 0]];
    const Vertex2D *v2 = &bfield->vertices[bfield->indices[3 * id + 1]];
    const Vertex2D *v3 = &bfield->vertices[bfield->indices[3 * id + 2]];

    b[0] = barycentric[0] * v1->br + barycentric[1] * v2->br +
           barycentric[2] * v3->br;
    b[1] = barycentric[0] * v1->bphi + barycentric[1] * v2->bphi +
           barycentric[2] * v3->bphi;
    b[2] = barycentric[0] * v1->bz + barycentric[1] * v2->bz +
           barycentric[2] * v3->bz;

    // Triangle determinant
    real det =
        (v2->z - v3->z) * (v1->r - v3->r) + (v3->r - v2->r) * (v1->z - v3->z);
    real inv_det = 1.0 / det;

    // Derivatives of psi
    real dpsi_dr = ((v1->psi - v3->psi) * (v2->z - v3->z) +
                    (v2->psi - v3->psi) * (v3->z - v1->z)) *
                   inv_det;
    real dpsi_dz = ((v1->psi - v3->psi) * (v3->r - v2->r) +
                    (v2->psi - v3->psi) * (v1->r - v3->r)) *
                   inv_det;

    // Poloidal magnetic field correction
    b[0] -= dpsi_dz / r;
    b[2] += dpsi_dr / r;

    return 0;
}

err_t BfieldMesh2D_eval_b_db(
    real b_db[12], real r, real z, BfieldMesh2D *bfield,
    mesh_index_t *mesh_hint)
{
    real barycentric[3];
    const mesh_index_t id = locate(r, z, bfield, mesh_hint, barycentric);
    if (id == MESH_INDEX_NONE)
        return ERR_INTERPOLATED_OUTSIDE_RANGE;

    const Vertex2D *v1 = &bfield->vertices[bfield->indices[3 * id + 0]];
    const Vertex2D *v2 = &bfield->vertices[bfield->indices[3 * id + 1]];
    const Vertex2D *v3 = &bfield->vertices[bfield->indices[3 * id + 2]];

    b_db[0] = barycentric[0] * v1->br + barycentric[1] * v2->br +
              barycentric[2] * v3->br;
    b_db[1] = barycentric[0] * v1->bphi + barycentric[1] * v2->bphi +
              barycentric[2] * v3->bphi;
    b_db[2] = barycentric[0] * v1->bz + barycentric[1] * v2->bz +
              barycentric[2] * v3->bz;

    real det =
        (v2->z - v3->z) * (v1->r - v3->r) + (v3->r - v2->r) * (v1->z - v3->z);
    real inv_det = 1.0 / det;

    // Derivatives of br
    real dbr_dr = ((v1->br - v3->br) * (v2->z - v3->z) +
                   (v2->br - v3->br) * (v3->z - v1->z)) *
                  inv_det;
    real dbr_dz = ((v1->br - v3->br) * (v3->r - v2->r) +
                   (v2->br - v3->br) * (v1->r - v3->r)) *
                  inv_det;

    // Derivatives of bphi
    real dbphi_dr = ((v1->bphi - v3->bphi) * (v2->z - v3->z) +
                     (v2->bphi - v3->bphi) * (v3->z - v1->z)) *
                    inv_det;
    real dbphi_dz = ((v1->bphi - v3->bphi) * (v3->r - v2->r) +
                     (v2->bphi - v3->bphi) * (v1->r - v3->r)) *
                    inv_det;

    // Derivatives of bz
    real dbz_dr = ((v1->bz - v3->bz) * (v2->z - v3->z) +
                   (v2->bz - v3->bz) * (v3->z - v1->z)) *
                  inv_det;
    real dbz_dz = ((v1->bz - v3->bz) * (v3->r - v2->r) +
                   (v2->bz - v3->bz) * (v1->r - v3->r)) *
                  inv_det;

    // Derivatives of psi
    real dpsi_dr = ((v1->psi - v3->psi) * (v2->z - v3->z) +
                    (v2->psi - v3->psi) * (v3->z - v1->z)) *
                   inv_det;
    real dpsi_dz = ((v1->psi - v3->psi) * (v3->r - v2->r) +
                    (v2->psi - v3->psi) * (v1->r - v3->r)) *
                   inv_det;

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
