/**
 * @file bah_data.h
 * Bounding area hierarchy data structures.
 */
#ifndef BAH_DATA_H
#define BAH_DATA_H

#include "defines.h"

/**
 * Mesh vertex: its position and the field values tabulated at it.
 */
typedef struct
{
    real r, z;   /**< Vertex (R, z) coordinates [m].                       */
    real psi;    /**< Poloidal flux [Wb/rad].                              */
    real br, bz; /**< R and z components of B [T].                         */
    real bphi;   /**< phi component of B [T].                              */
} Vertex2D;

/**
 * Estimate gradiant of field values tabulated at the vertex point.
 */
typedef struct
{
    real psi[2];       /**< Poloidal flux [Wb/rad].                              */
    real br[2], bz[2]; /**< R and z components of B [T].                         */
    real bphi[2];      /**< phi component of B [T].                              */
} Vertex2DGradiant;

/**
 * Axis aligned bounding square
 */
typedef struct
{
    real min_r, min_z;
    real max_r, max_z;
} AABS;

/** Index type for mesh vertices and triangles. */
typedef unsigned int mesh_index_t;

/** Index type for BAH node indices. */
typedef unsigned int bah_node_index_t;

/** Marks a missing index, e.g. no neighbour across a boundary edge. */
#define MESH_INDEX_NONE ((mesh_index_t)(-1))

/** Default AABS that represents an empty AABS */
#define DEFAULT_AABS ((AABS){FLT_MAX, FLT_MAX, -FLT_MAX, -FLT_MAX})

/**
 * Node of an BAH tree
 */
typedef struct
{
    AABS aabs;
    bah_node_index_t index; // EITHER childA index or triangle_index depending
                            // on if triangle_count == 0
    mesh_index_t triangle_count;
} BAH_Node;

/**
 * Bounding Area Hierarchy: used for accelerating triangle point intersections
 */
typedef struct
{
    BAH_Node *nodes;
    mesh_index_t *triangles_ids;
    bah_node_index_t node_count;
    mesh_index_t triangle_count;
} BAH;

#endif