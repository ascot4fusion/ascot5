/**
 * Implements "bfield_quadtree2d.h".
 */
#include "bfield_quadtree2d.h"
#include "bfield.h"
#include "defines.h"
#include "utils/interp.h"

int BfieldQuadtree2D_init(
    BfieldQuadtree2D *bfield, size_t nx0, size_t ny0, size_t nfield, size_t n1,
    size_t n2, double rlim[2], double zlim[2], real axisrz[2],
    real psilimits[2], int *root, int *tab1, double *c0, double *cn)
{
    bfield->axisrz[0] = axisrz[0];
    bfield->axisrz[1] = axisrz[1];
    bfield->psilimits[0] = psilimits[0];
    bfield->psilimits[1] = psilimits[1];

    BQuadtree2D_init(
        &bfield->tree, nx0, ny0, nfield, n1, n2, rlim, zlim, root, tab1, c0,
        cn);
    return 0;
}

void BfieldQuadtree2D_free(BfieldQuadtree2D *bfield)
{
    /* The data is owned by the caller of BfieldQuadtree2D_init. */
    (void)bfield;
}

void BfieldQuadtree2D_offload(BfieldQuadtree2D *bfield)
{
    (void)bfield;
    GPU_MAP_TO_DEVICE(
        bfield->tree, bfield->tree.root [0:bfield->tree.nx0 * bfield->tree.ny0],
        bfield->tree.tab1 [0:bfield->tree.n1 * 64],
        bfield->tree.c0 [0:(bfield->tree.nx0 + 1) * (bfield->tree.ny0 + 1) *
                           bfield->tree.nfield * NSIZE_COMP2D],
        bfield->tree.cn [0:(bfield->tree.n1 + bfield->tree.n2) * 9 * 9 *
                           bfield->tree.nfield * NSIZE_COMP2D])
}

err_t BfieldQuadtree2D_eval_psi(
    real psi[1], real r, real z, BfieldQuadtree2D *bfield)
{
    err_t err = 0;
    real f[1];
    int interperr = BQuadtree2D_eval_f(f, &bfield->tree, 1, r, z);
    psi[0] = f[0] + bfield->psilimits[0];

    err = ERROR_CHECK(
        err, interperr, ERR_INTERPOLATED_OUTSIDE_RANGE,
        DATA_BFIELD_QUADTREE2D_C);
    return err;
}

err_t BfieldQuadtree2D_eval_psi_dpsi(
    real psi_dpsi[4], real r, real z, BfieldQuadtree2D *bfield)
{
    err_t err = 0;
    real f_df[6];
    int interperr = BQuadtree2D_eval_f_ddf(f_df, &bfield->tree, 1, r, z);
    psi_dpsi[0] = f_df[0] + bfield->psilimits[0];
    psi_dpsi[1] = f_df[1];
    psi_dpsi[2] = 0;
    psi_dpsi[3] = f_df[2];

    err = ERROR_CHECK(
        err, interperr, ERR_INTERPOLATED_OUTSIDE_RANGE,
        DATA_BFIELD_QUADTREE2D_C);
    return err;
}

err_t BfieldQuadtree2D_eval_b(
    real b[3], real r, real z, BfieldQuadtree2D *bfield)
{
    err_t err = 0;
    real f_df[24];
    int interperr =
        BQuadtree2D_eval_f_ddf(f_df, &bfield->tree, bfield->tree.nfield, r, z);

    /* Fields: psi, F = R*Bphi, and optionally residual B_R, B_z */
    int dbrz = bfield->tree.nfield == 4;
    real *psi_dpsi = &f_df[0], *f = &f_df[6];
    b[0] = -psi_dpsi[2] / r + (dbrz ? f_df[12] : 0);
    b[1] = f[0] / r;
    b[2] = psi_dpsi[1] / r + (dbrz ? f_df[18] : 0);

    err = ERROR_CHECK(
        err, interperr, ERR_INTERPOLATED_OUTSIDE_RANGE,
        DATA_BFIELD_QUADTREE2D_C);
    return err;
}

err_t BfieldQuadtree2D_eval_b_db(
    real b_db[12], real r, real z, BfieldQuadtree2D *bfield)
{
    err_t err = 0;
    real f_df[24];
    int interperr =
        BQuadtree2D_eval_f_ddf(f_df, &bfield->tree, bfield->tree.nfield, r, z);

    /* Fields: psi, F = R*Bphi, and optionally residual B_R, B_z */
    int dbrz = bfield->tree.nfield == 4;
    real *psi_dpsi = &f_df[0], *f = &f_df[6];
    b_db[0] = -psi_dpsi[2] / r + (dbrz ? f_df[12] : 0);
    b_db[3] = psi_dpsi[2] / (r * r) - psi_dpsi[5] / r + (dbrz ? f_df[13] : 0);
    b_db[4] = 0;
    b_db[5] = -psi_dpsi[4] / r + (dbrz ? f_df[14] : 0);

    b_db[1] = f[0] / r;
    b_db[6] = f[1] / r - f[0] / (r * r);
    b_db[7] = 0;
    b_db[8] = f[2] / r;

    b_db[2] = psi_dpsi[1] / r + (dbrz ? f_df[18] : 0);
    b_db[9] = -psi_dpsi[1] / (r * r) + psi_dpsi[3] / r + (dbrz ? f_df[19] : 0);
    b_db[10] = 0;
    b_db[11] = psi_dpsi[5] / r + (dbrz ? f_df[20] : 0);

    err = ERROR_CHECK(
        err, interperr, ERR_INTERPOLATED_OUTSIDE_RANGE,
        DATA_BFIELD_QUADTREE2D_C);
    return err;
}

err_t BfieldQuadtree2D_eval_axisrz(real rz[2], BfieldQuadtree2D *bfield)
{
    rz[0] = bfield->axisrz[0];
    rz[1] = bfield->axisrz[1];
    return 0;
}
