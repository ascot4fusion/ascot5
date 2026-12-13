#ifndef BAH_H
#define BAH_H

#include "bah_data.h"
#include "defines.h"

#include <float.h>
#include <stdbool.h>

#define MAX_DEPTH_BAH ((int)(32))

/**
 * Get barycentric coordinates of a triangle
 *
 * @param r R coordinate of the query point [m].
 * @param z z coordinate of the query point [m].
 * @param v1 First point of the triangle
 * @param v2 Seccond point of the triangle
 * @param v3 Third point of the triangle
 * @param barycentric Output array of barycentric coordinates
 */
void get_barycentric(
    real r, real z, const Vertex2D *v1, const Vertex2D *v2, const Vertex2D *v3,
    real barycentric[3]);

/**
 * Barycentric Coordinate Point-in-Triangle Test.
 *
 * @param r R coordinate of the query point [m].
 * @param z z coordinate of the query point [m].
 * @param v1 First point of the triangle
 * @param v2 Seccond point of the triangle
 * @param v3 Third point of the triangle
 * @param barycentric Output array of barycentric coordinates
 *
 * @return True if the point lies inside or on the boundary of the triangle
 */
bool point_triangle_intersects(
    real r, real z, const Vertex2D *v1, const Vertex2D *v2, const Vertex2D *v3,
    real barycentric[3]);

/**
 * Create a Bounding Volume Hierarchy (BAH) from triangle AABBs and centers.
 *
 * @param bah Output BAH structure to initialize.
 * @param triangle_count Number of triangles in the mesh.
 * @param aabss Array of axis-aligned bounding boxes, one per triangle.
 * @param centers Array of triangle centers, stored as consecutive (r, z)
 *        coordinate pairs.
 *
 * @return Zero if the creation succeeded.
 */
int bah_create(
    BAH *bah, mesh_index_t triangle_count, const AABS *aabss,
    const real *centers);

/**
 * Free allocated resources
 *
 * The node and triangle_ids arrays are freed.
 *
 * @param bah The struct whose fields are deallocated.
 */
void bah_free(BAH *bah);

/**
 * Find the triangle intersected by a query point using the BAH.
 *
 * @param r R coordinate of the query point [m].
 * @param z Z coordinate of the query point [m].
 * @param bah BAH acceleration structure used for spatial traversal.
 * @param vertices Array of mesh vertices.
 * @param indices Array of triangle vertex indices.
 *
 * @return Index of the intersected triangle, or -1 if no triangle contains the
 *         query point.
 */
int bah_intersection(
    real r, real z, const BAH *bah, const Vertex2D *vertices,
    const mesh_index_t *indices);

#endif