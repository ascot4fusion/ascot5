#ifndef clough_tocher
#define clough_tocher

#include "defines.h"
#include "bfield_data.h"

int ct_create(BfieldMesh2D *bfield);

void ct_free(BfieldMesh2D *bfield);

void ct_eval(
    const BfieldMesh2D *bfield,
    mesh_index_t triangle,
    const real barycentric[3],
    real *psi,
    real *br,
    real *bz,
    real *bphi);

#endif