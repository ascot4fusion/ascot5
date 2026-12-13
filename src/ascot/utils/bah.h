#ifndef BAH_H
#define BAH_H

#include "defines.h"
#include "bah_data.h"

#include <float.h>
#include <stdbool.h>

#define MAX_DEPTH_BAH ((mesh_index_t)(32))

void get_barycentric(
    real r, real z, const Vertex2D *v1, const Vertex2D *v2, const Vertex2D *v3,
    real barycentric[3]);

//  Barycentric Coordinate Point-in-Triangle Test.
bool point_triangle_intersects(
    real r, real z, const Vertex2D *v1, const Vertex2D *v2, const Vertex2D *v3,
    real barycentric[3]);

int bah_create(
    BAH *bah, mesh_index_t triangle_count, const AABS *aabss,
    const real *centers);
void bah_free(BAH *bah);
int bah_intersect(
    real r, real z, const BAH *bah, const Vertex2D *vertices,
    const mesh_index_t *indices, real barycentric[3]);

#endif