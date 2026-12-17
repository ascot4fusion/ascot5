/**
 * @file wall_contour2d.h
 * Header file for wall_2d.c
 */
#ifndef WALL_CONTOUR2D_H
#define WALL_CONTOUR2D_H
#include "defines.h"
#include "parallel.h"
#include "wall.h"

/**
 * Initialize 2D contour wall model.
 *
 * @param wall The struct to initialize.
 * @param n Number of vertices in the wall mesh.
 * @param r R coordinates for the wall polygon vertices.
 * @param z z coordinates for the wall polygon vertices.
 * @param flag Integer label for grouping wall elements together.
 *
 * @return Zero if the initialization succeeded.
 */
int WallContour2D_init(
    WallContour2D *wall, size_t n, real r[n], real z[n], int flag[n]);

/**
 * Free allocated resources.
 *
 * @param wall The struct whose fields are deallocated.
 */
void WallContour2D_free(WallContour2D *wall);

/**
 * Offload data to the accelerator.
 *
 * @param wall The struct to offload.
 */
void WallContour2D_offload(WallContour2D *wall);

GPU_DECLARE_TARGET_SIMD_UNIFORM(wall)
/**
 * Check intersection between a straight Cartesian segment and all wall
 * elements.
 *
 * Consecutive contour points define the elements; the contour is not implicitly
 * closed.
 *
 * In case of multiple intersections with different elements, the closest one
 * to the start point is returned. An element with two distinct intersections
 * along the segment is treated as a miss. If the segment lies on an element,
 * its closest point on that element is returned.
 *
 * @param rpz Array to store the intersection point in R, phi, z coordinates
 *        [m, rad, m].
 * @param r1 Start point R coordinate [m].
 * @param phi1 Start point phi coordinate [rad].
 * @param z1 Start point z coordinate [m].
 * @param r2 End point R coordinate [m].
 * @param phi2 End point phi coordinate [rad].
 * @param z2 End point z coordinate [m].
 * @param wall The wall data.
 *
 * @return Wall element index (1-based), or 0 if no intersection. If there is no
 *         intersection, rpz is set to (1 m, 0 rad, 0 m).
 */
size_t WallContour2D_eval_intersection(
    real rpz[3], real r1, real phi1, real z1, real r2, real phi2, real z2, WallContour2D *wall);
DECLARE_TARGET_END

#endif
