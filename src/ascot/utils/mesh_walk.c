#include "defines.h"
#include <stdint.h>
#include <math.h>

// TODO: placeholder until the real mesh is done
typedef struct {
    real verts[3][2];
    size_t neighbors[3];
} Triangle;

void init_incenter(real incenter[2], const real verts[3][2]) {
    const real ax = verts[0][0];
    const real ay = verts[0][1];
    const real bx = verts[1][0];
    const real by = verts[1][1];
    const real cx = verts[2][0];
    const real cy = verts[2][1];

    const real a = hypot(cx - bx, cy - by);
    const real b = hypot(ax - cx, ay - cy);
    const real c = hypot(bx - ax, by - ay);
    
    incenter[0] = (a * ax + b * bx + c * cx) / (a + b + c);
    incenter[1] = (a * ay + b * by + c * cy) / (a + b + c);
}

/* Returns the neighbour slot to cross, or -1 if target is inside (or on an edge). */
static int walk_step(const Triangle *t, const real target[2]) {
    int best = -1;
    real max_d = 0;
    for (int i = 0; i < 3; i++) {
        const real ax = t->verts[i][0], ay = t->verts[i][1];
        const real bx = t->verts[(i + 1) % 3][0], by = t->verts[(i + 1) % 3][1];
        const real nx = by - ay, ny = -(bx - ax); // outward for counter-clockwise
        const real d = (nx * (target[0] - ax) + ny * (target[1] - ay)) / hypot(nx, ny);
        if (d > max_d) {
            max_d = d;
            best = (i + 2) % 3;
        }
    }
    return best;
}

// TODO: this always terminates in 2d, in 3d there can be pathological cases in non-delaunay triangulations
size_t step(const Triangle tris[], size_t cur, const real target[2]) {
    // real incenter[2];
    // init_incenter(incenter, tris[cur].verts);

    // const real dx = target[0] - incenter[0];
    // const real dy = target[1] - incenter[1];

    real max_d = -INFINITY;
    size_t max_idx = 0;

    for (size_t i = 0; i < 3; i++) {
        const real ax = tris[cur].verts[i][0];
        const real ay = tris[cur].verts[i][1];
        const real bx = tris[cur].verts[(i + 1) % 3][0];
        const real by = tris[cur].verts[(i + 1) % 3][1];

        // TODO: potentially precompute all normals and store them
        real nx = - (by - ay);
        real ny = (bx - ax);
        const real nlen = hypot(nx, ny);
        nx = nx / nlen;
        ny = ny / nlen;

        // const real d = nx * dx + ny * dy;
        const real d = nx * (target[0] - ax) + ny * (target[1] - ay);
        if (d > max_d) {
            max_d = d;
            max_idx = tris[cur].neighbors[(i + 2) % 3];
        }
    }

    if (max_d <= 0) {
        return SIZE_MAX;
    } else {
        return max_idx;
    }
}

size_t walk(const Triangle tris[], size_t cur, const real target[2]) {
    while (1) {
        const int next = walk_step(&tris[cur], target);
        if (next == -1) {
            return cur;
        }
        const size_t next_idx = tris[cur].neighbors[next];
        if (next_idx == SIZE_MAX) {
            return SIZE_MAX;
        }
        cur = next_idx;
    }
}

/*
size_t walk(const Triangle tris[], size_t cur, const real target[2]) {
    size_t next = 0;
    // TODO: limit and fallback for 3d
    while ((next = step(tris, cur, target)) != SIZE_MAX) {
        cur = next;
    }
    return cur;
}*/
