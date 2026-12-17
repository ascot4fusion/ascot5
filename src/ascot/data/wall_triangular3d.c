/**
 * Implements "wall_triangular3d.c".
 */
#include "wall_triangular3d.h"
#include "defines.h"
#include "utils/list.h"
#include "utils/mathlib.h"
#include "utils/octree.h"
#include "wall.h"
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

/**
 * Construct wall octree recursively.
 *
 * Helper method used during the initialization.
 *
 * @param wall The wall data.
 *
 * @return Zero if the initialization succeeded.
 */
int WallTriangular3D_init_octree(WallTriangular3D *wall);

int WallTriangular3D_init(
    WallTriangular3D *wall, size_t n, int octree_depth, float vertices[n*9], int flag[n])
{
    int err = 0;
    wall->n = n;
    wall->vertices = (float *)malloc(9 * n * sizeof(float));
    float xmin = vertices[0], xmax = vertices[0];
    float ymin = vertices[1], ymax = vertices[1];
    float zmin = vertices[2], zmax = vertices[2];
    for (size_t i = 0; i < n; i++)
    {
        for (size_t j = 0; j < 3; j++)
        {
            wall->vertices[i * 9 + j * 3 + 0] = vertices[i * 9 + j * 3 + 0];
            wall->vertices[i * 9 + j * 3 + 1] = vertices[i * 9 + j * 3 + 1];
            wall->vertices[i * 9 + j * 3 + 2] = vertices[i * 9 + j * 3 + 2];

            /* Find min & max values of the volume occupied by the wall */
            xmin = fmin(xmin, vertices[i * 9 + j * 3 + 0]);
            xmax = fmax(xmax, vertices[i * 9 + j * 3 + 0]);
            ymin = fmin(ymin, vertices[i * 9 + j * 3 + 1]);
            ymax = fmax(ymax, vertices[i * 9 + j * 3 + 1]);
            zmin = fmin(zmin, vertices[i * 9 + j * 3 + 2]);
            zmax = fmax(zmax, vertices[i * 9 + j * 3 + 2]);
        }
    }

    /* Add a little bit of padding so we don't need to worry about triangles
       clipping the edges */
    wall->xmin = xmin - 0.1;
    wall->xmax = xmax + 0.1;
    wall->ymin = ymin - 0.1;
    wall->ymax = ymax + 0.1;
    wall->zmin = zmin - 0.1;
    wall->zmax = zmax + 0.1;

    /* Depth of the octree in which the triangles are sorted */
    wall->depth = octree_depth;

    err = WallTriangular3D_init_octree(wall);
    wall->flag = (int *)malloc(n * sizeof(int));
    memcpy(wall->flag, flag, wall->n * sizeof(int));

    return err;
}

void WallTriangular3D_free(WallTriangular3D *wall)
{
    free(wall->tree_array);
    free(wall->vertices);
    free(wall->flag);
}

void WallTriangular3D_offload(WallTriangular3D *wall)
{
    SUPPRESS_UNUSED_WARNING(wall);
    GPU_MAP_TO_DEVICE(
        wall->flag [0:wall->n], wall->vertices [0:wall->n * 9],
        wall->tree_array [0:wall->n_tree_array])
}

size_t WallTriangular3D_eval_intersection(
    real rpz[3], real r1, real phi1, real z1, real r2, real phi2, real z2,
    WallTriangular3D *wall)
{
    rpz[0] = 1.0;
    rpz[1] = 0.0;
    rpz[2] = 0.0;

    real rpz1[3], rpz2[3];
    rpz1[0] = r1;
    rpz1[1] = phi1;
    rpz1[2] = z1;
    rpz2[0] = r2;
    rpz2[1] = phi2;
    rpz2[2] = z2;

    real q1[3], q2[3];
    math_rpz2xyz(rpz1, q1);
    math_rpz2xyz(rpz2, q2);

    size_t ngrid = (size_t)1 << (wall->depth - 1);
    ptrdiff_t ix1 = (int)floor(
        ngrid*(q1[0] - wall->xmin) / (wall->xmax - wall->xmin));
    ptrdiff_t iy1 = (int)floor(
        ngrid*(q1[1] - wall->ymin) / (wall->ymax - wall->ymin));
    ptrdiff_t iz1 = (int)floor(
        ngrid*(q1[2] - wall->zmin) / (wall->zmax - wall->zmin));

    ptrdiff_t ix2 = (int)floor(
        ngrid*(q2[0] - wall->xmin) / (wall->xmax - wall->xmin));
    ptrdiff_t iy2 = (int)floor(
        ngrid*(q2[1] - wall->ymin) / (wall->ymax - wall->ymin));
    ptrdiff_t iz2 = (int)floor(
        ngrid*(q2[2] - wall->zmin) / (wall->zmax - wall->zmin));

    ptrdiff_t sx = (ix2 > ix1) - (ix2 < ix1);
    ptrdiff_t sy = (iy2 > iy1) - (iy2 < iy1);
    ptrdiff_t sz = (iz2 > iz1) - (iz2 < iz1);

    size_t element = 0;
    real closest_w = 2.0;
    for (size_t i1 = 0; i1 <= (size_t)llabs(ix2 - ix1); i1++) {
        for (size_t i2 = 0; i2 <= (size_t)llabs(iy2 - iy1); i2++) {
            for (size_t i3 = 0; i3 <= (size_t)llabs(iz2 - iz1); i3++) {
                ptrdiff_t ix = ix1 + (ptrdiff_t)i1 * sx;
                ptrdiff_t iy = iy1 + (ptrdiff_t)i2 * sy;
                ptrdiff_t iz = iz1 + (ptrdiff_t)i3 * sz;

                if (ix >= 0 && ix < (ptrdiff_t)ngrid &&
                    iy >= 0 && iy < (ptrdiff_t)ngrid &&
                    iz >= 0 && iz < (ptrdiff_t)ngrid) {

                    size_t ilist = wall->tree_array
                                       [ix * ngrid * ngrid +
                                        iy * ngrid + iz];

                    for (size_t l = 0; l < wall->tree_array[ilist]; l++)
                    {
                        size_t itri = wall->tree_array[ilist + l + 1];
                        real w = Octree_tri_collision(
                            q1, q2, &wall->vertices[9 * itri],
                            &wall->vertices[9 * itri + 3],
                            &wall->vertices[9 * itri + 6]);
                        int new_hit = w >= 0 && w < closest_w;
                        closest_w = new_hit ? w : closest_w;
                        element = new_hit ? itri + 1 : element;
                        if (new_hit) {
                            real x = q1[0] + w * (q2[0] - q1[0]);
                            real y = q1[1] + w * (q2[1] - q1[1]);
                            rpz[0] = hypot(x, y);
                            rpz[1] = atan2(y, x);
                            rpz[2] = q1[2] + w * (q2[2] - q1[2]);
                        }
                    }
                }
            }
        }
    }
    return element;
}

int WallTriangular3D_init_octree(WallTriangular3D *wall)
{
    size_t ngrid = (size_t)1 << (wall->depth - 1);

    real dx = (wall->xmax - wall->xmin) / ngrid;
    real dy = (wall->ymax - wall->ymin) / ngrid;
    real dz = (wall->zmax - wall->zmin) / ngrid;

    /* Construct the octree and store triangles there */
    Octree *tree;
    Octree_create(
        &tree, wall->xmin, wall->xmax, wall->ymin, wall->ymax, wall->zmin,
        wall->zmax, wall->depth);
    for (size_t i = 0; i < wall->n; i++)
    {
        float t1[3], t2[3], t3[3];
        t1[0] = wall->vertices[i * 9];
        t1[1] = wall->vertices[i * 9 + 1];
        t1[2] = wall->vertices[i * 9 + 2];
        t2[0] = wall->vertices[i * 9 + 3];
        t2[1] = wall->vertices[i * 9 + 4];
        t2[2] = wall->vertices[i * 9 + 5];
        t3[0] = wall->vertices[i * 9 + 6];
        t3[1] = wall->vertices[i * 9 + 7];
        t3[2] = wall->vertices[i * 9 + 8];
        Octree_add(tree, t1, t2, t3, i);
    }

    /* Create lists for triangles in each grid square and fill the lists
       by querying the octree in each grid point */
    size_t ncell = ngrid * ngrid * ngrid;
    ListInt **tri_list =
        (ListInt **)malloc(ncell * sizeof(ListInt *));
    for (size_t ix = 0; ix < ngrid; ix++)
    {
        for (size_t iy = 0; iy < ngrid; iy++)
        {
            for (size_t iz = 0; iz < ngrid; iz++)
            {
                real p[3];
                p[0] = wall->xmin + ix * dx + 0.5 * dx;
                p[1] = wall->ymin + iy * dy + 0.5 * dy;
                p[2] = wall->zmin + iz * dz + 0.5 * dz;

                int cell_index =
                    ix * ngrid * ngrid + iy * ngrid + iz;
                tri_list[cell_index] = Octree_get(tree, p);
            }
        }
    }

    /* construct an array from the triangle lists */
    size_t list_size = 0;
    for (size_t i = 0; i < ncell; i++)
    {
        list_size += list_int_size(tri_list[i]);
    }
    wall->tree_array =
        (size_t *)malloc((2 * ncell + list_size) * sizeof(size_t));
    wall->n_tree_array = 2 * ncell + list_size;

    size_t next_empty_list = ncell;
    for (size_t i = 0; i < ncell; i++)
    {
        /* First ncell elements store the position where the actual cell data
         * begins in tree_array */
        wall->tree_array[i] = next_empty_list;

        /* The first data point in the actual cell data is the number of
         * triangles in this cell */
        wall->tree_array[next_empty_list] = list_int_size(tri_list[i]);

        /* Store triangle IDs that are located in this cell */
        for (size_t j = 0; j < wall->tree_array[next_empty_list]; j++)
        {
            wall->tree_array[next_empty_list + j + 1] =
                list_int_get(tri_list[i], j);
        }
        next_empty_list += wall->tree_array[next_empty_list] + 1;
    }
    free(tri_list);
    Octree_free(&tree);

    return 0;
}
