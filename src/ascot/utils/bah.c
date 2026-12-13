/**
 * Implements "bah.h".
 */

#include "bah.h"
#include <stdbool.h>
#include <math.h>

/**
 * The partition point the BAH creation algorithm will use
 */
typedef struct
{
    int axis;
    real position;
} Partition;

void grow_aabs(AABS *aabs1, const AABS *aabs2)
{
    aabs1->max_r = fmax(aabs1->max_r, aabs2->max_r);
    aabs1->max_z = fmax(aabs1->max_z, aabs2->max_z);
    aabs1->min_r = fmin(aabs1->min_r, aabs2->min_r);
    aabs1->min_z = fmin(aabs1->min_z, aabs2->min_z);
}

bool aabs_intersection(const AABS *aabs, real r, real z)
{
    return aabs->min_r <= r && aabs->max_r >= r && aabs->min_z <= z &&
           aabs->max_z >= z;
}

void get_barycentric(
    real r, real z, const Vertex2D *v1, const Vertex2D *v2, const Vertex2D *v3,
    real barycentric[3])
{
    // Maybe save det on the triangle as it is being re calculated constantlly?
    real det =
        (v2->z - v3->z) * (v1->r - v3->r) + (v3->r - v2->r) * (v1->z - v3->z);
    real inv_det = 1.0 / det;

    // Degenerate triangle
    if (fabs(det) < 1e-14)
    {
        // TODO: this is not entirely correct if the triangle is very thin
        // and the bfield values at the different ends differ.
        barycentric[0] = 1.0 / 3.0;
        barycentric[1] = 1.0 / 3.0;
        barycentric[2] = 1.0 / 3.0;
        return;
    }

    barycentric[0] =
        ((v2->z - v3->z) * (r - v3->r) + (v3->r - v2->r) * (z - v3->z)) *
        inv_det;
    barycentric[1] =
        ((v3->z - v1->z) * (r - v3->r) + (v1->r - v3->r) * (z - v3->z)) *
        inv_det;
    barycentric[2] = 1.0 - barycentric[0] - barycentric[1];
}

bool point_triangle_intersects(
    real r, real z, const Vertex2D *v1, const Vertex2D *v2, const Vertex2D *v3,
    real barycentric[3])
{
    get_barycentric(r, z, v1, v2, v3, barycentric);
    const real eps = 1e-12;
    return barycentric[0] >= -eps && barycentric[1] >= -eps &&
           barycentric[2] >= -eps;
}

/**
 * Split using the largest axis
 * Usually performs poorly compared to other methods but is very fast to create
 */
Partition spatial_median_split(
    bah_node_index_t node_idx, const BAH *bah, const real *centers)
{
    // split based on the aabs spanning the centers
    AABS aabb = DEFAULT_AABS;
    bah_node_index_t start = bah->nodes[node_idx].index;
    bah_node_index_t count = bah->nodes[node_idx].triangle_count;

    for (bah_node_index_t i = 0; i < count; i++)
    {
        bah_node_index_t idx = bah->triangles_ids[start + i];
        aabb.max_r = fmax(aabb.max_r, centers[2 * idx + 0]);
        aabb.max_z = fmax(aabb.max_z, centers[2 * idx + 1]);
        aabb.min_r = fmin(aabb.min_r, centers[2 * idx + 0]);
        aabb.min_z = fmin(aabb.min_z, centers[2 * idx + 1]);
    }

    real size_r = aabb.max_r - aabb.min_r;
    real size_z = aabb.max_z - aabb.min_z;

    real center;

    int splitAxis;
    if (size_r >= size_z)
    {
        splitAxis = 0;
        center = (aabb.min_r + aabb.max_r) * 0.5;
    }
    else
    {
        splitAxis = 1;
        center = (aabb.min_z + aabb.max_z) * 0.5;
    }

    return (Partition){splitAxis, center};
}

/**
 * Split the current node in to children if possible and beneficial
 */
void split(
    BAH *bah, bah_node_index_t node_idx, int depth, const AABS *aabbs,
    const real *centers)
{
	size_t max_nodes = 2 * bah->triangle_count - 1;
    if (bah->node_count + 2 > max_nodes || depth >= MAX_DEPTH_BAH ||
        bah->nodes[node_idx].triangle_count <= 4)
        return;

    Partition partition = spatial_median_split(node_idx, bah, centers);

    mesh_index_t triangle_index = bah->nodes[node_idx].index;
    mesh_index_t triangle_count = bah->nodes[node_idx].triangle_count;

    bah_node_index_t child_A = bah->node_count;
    bah_node_index_t child_B = bah->node_count + 1;

    bah->node_count += 2;

    bah->nodes[child_A].aabs = DEFAULT_AABS;
    bah->nodes[child_B].aabs = DEFAULT_AABS;
    bah->nodes[child_A].index = triangle_index;
    bah->nodes[child_B].index = triangle_index;
    bah->nodes[child_A].triangle_count = 0;
    bah->nodes[child_B].triangle_count = 0;

    for (mesh_index_t i = 0; i < triangle_count; i++)
    {
        mesh_index_t t = bah->triangles_ids[i + triangle_index];
        bool in_A = centers[2 * t + partition.axis] <= partition.position;
        BAH_Node *child = in_A ? &bah->nodes[child_A] : &bah->nodes[child_B];
        child->triangle_count++;
        grow_aabs(&child->aabs, &aabbs[t]);

        // Order the triangles to match up with split
        if (in_A)
        {
            // We know that swap is not in A, because it is at is end
            // This means that it has to be in B or is not yet decided
            // So it's safe to swap it
            // It also MUST be valid index because otherwise child_A
            // would have contained an invalid amount of objects
            bah_node_index_t swap = child->index + child->triangle_count - 1;
            // Put the new object in swap's place
            // NOTE: can be: swap == i + triangle_index, but this doesn't cause problems
            mesh_index_t tmp = bah->triangles_ids[i + triangle_index];
            bah->triangles_ids[i + triangle_index] = bah->triangles_ids[swap];
            bah->triangles_ids[swap] = tmp;

            bah->nodes[child_B].index++;
        }
    }

    if (bah->nodes[child_A].triangle_count == 0 ||
        bah->nodes[child_B].triangle_count == 0)
    {
        // Couldn't improve so stop
        bah->node_count -= 2;
        return;
    }

    // Has children so remove any triangle it has
    bah->nodes[node_idx].triangle_count = 0;
    // Set index to point to child
    bah->nodes[node_idx].index = child_A;

    split(bah, child_A, depth + 1, aabbs, centers);
    split(bah, child_B, depth + 1, aabbs, centers);
}

#define ALLOC_ERR_CHECK                                                        \
    if (err)                                                                   \
    {                                                                          \
        return err;                                                            \
    }

int bah_create(
    BAH *bah, mesh_index_t triangle_count, const AABS *aabss,
    const real *centers)
{
	if (triangle_count == 0)
		return 0;

    int err = 0;
	
	bah->triangles_ids = NULL;
	bah->nodes = NULL;

    bah->triangle_count = triangle_count;
    bah->triangles_ids = xmalloc(&err, triangle_count * sizeof(mesh_index_t));
	ALLOC_ERR_CHECK 
    for (mesh_index_t i = 0; i < triangle_count; i++)
    {
        bah->triangles_ids[i] = i;
    }

	size_t max_nodes = 2 * triangle_count - 1;
    bah->nodes = xmalloc(&err, max_nodes * sizeof(BAH_Node));
	ALLOC_ERR_CHECK

    // Create root and add every object to it
    bah->node_count = 1;
    bah->nodes[0].index = 0;
    bah->nodes[0].triangle_count = triangle_count;

    AABS *aabs_root = &bah->nodes[0].aabs;
	*aabs_root = DEFAULT_AABS;

    // Add to aabb
    for (bah_node_index_t i = 0; i < triangle_count; i++)
    {
        const AABS *aabs = &aabss[i];
        grow_aabs(aabs_root, aabs);
    }

    split(bah, 0, 0, aabss, centers);

	return 0;
}

void bah_free(BAH *bah)
{
    free(bah->nodes);
    free(bah->triangles_ids);
}

int bah_intersection(
    real r, real z, const BAH *bah, const Vertex2D *vertices,
    const mesh_index_t *indices)
{
    mesh_index_t stack_count = 1;
    mesh_index_t node_stack[MAX_DEPTH_BAH + 1];
    node_stack[0] = 0; // put root in stack

    // Root needs to be checked first
    if (!aabs_intersection(&bah->nodes[0].aabs, r, z))
        return MESH_INDEX_NONE;

    while (stack_count > 0)
    {
        mesh_index_t stack_idx = stack_count - 1;
        stack_count--;
        mesh_index_t node_idx = node_stack[stack_idx];
        const BAH_Node *node = &bah->nodes[node_idx];
        if (aabs_intersection(&node->aabs, r, z))
        {
            // Leaf node because it's triangle count is non zero so finally
            // check triangles
            if (node->triangle_count != 0)
            {
                for (mesh_index_t i = 0; i < node->triangle_count; i++)
                {
                    // index in this case is triangle index
                    mesh_index_t t = bah->triangles_ids[i + node->index];
                    
					const Vertex2D *v1 = &vertices[indices[3 * t + 0]];
					const Vertex2D *v2 = &vertices[indices[3 * t + 1]];
					const Vertex2D *v3 = &vertices[indices[3 * t + 2]];
					real barycentric[3];
					if (point_triangle_intersects(r, z, v1, v2, v3, barycentric))
                        return t;
                }
            }
            else
            {
                bah_node_index_t child_index_A = node->index;
                bah_node_index_t child_index_B = node->index + 1;

                node_stack[stack_count++] = child_index_B;
                node_stack[stack_count++] = child_index_A;
            }
        }
    }

    return MESH_INDEX_NONE;
}