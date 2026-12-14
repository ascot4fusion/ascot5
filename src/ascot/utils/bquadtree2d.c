/**
 * Adaptive 2D compact-spline tree (see "interp.h").
 */
#include "defines.h"
#include "interp.h"

void BQuadtree2D_init(
    BQuadtree2D *tree, size_t nx0, size_t ny0, size_t nfield, size_t n1,
    size_t n2, double xlim[2], double ylim[2], int *root, int *tab1, double *c0,
    double *cn)
{
    tree->nx0 = nx0;
    tree->ny0 = ny0;
    tree->nfield = nfield;
    tree->n1 = n1;
    tree->n2 = n2;
    tree->xlim[0] = xlim[0];
    tree->xlim[1] = xlim[1];
    tree->ylim[0] = ylim[0];
    tree->ylim[1] = ylim[1];
    tree->dx = (xlim[1] - xlim[0]) / nx0;
    tree->dy = (ylim[1] - ylim[0]) / ny0;
    tree->root = root;
    tree->tab1 = tab1;
    tree->c0 = c0;
    tree->cn = cn;
}

/**
 * Find the leaf cell containing the query point.
 *
 * Patches split a cell into 8 x 8 cells, so the cell within a patch is found
 * with interp_cell on a grid of 9 points over the parent cell.
 *
 * @param xstep Offset between the cell corners in x.
 * @param h Cell size (x, y).
 * @param t Normalized coordinates within the cell (x, y).
 * @param tree The tree.
 * @param x Query point x coordinate.
 * @param y Query point y coordinate.
 *
 * @return Pointer to the data of the cell corner with the smallest x and y.
 */
DECLARE_TARGET
static double *find_cell(
    size_t *xstep, real h[2], real t[2], BQuadtree2D *tree, real x, real y)
{
    size_t ystep = tree->nfield * NSIZE_COMP2D;

    real tx0, ty0, tx1, ty1, tx2, ty2;
    size_t i0 =
        interp_cell(&tx0, x, tree->xlim[0], tree->dx, tree->nx0 + 1, NATURALBC);
    size_t j0 =
        interp_cell(&ty0, y, tree->ylim[0], tree->dy, tree->ny0 + 1, NATURALBC);
    size_t i1 = interp_cell(&tx1, tx0, 0.0, 1.0 / 8, 9, NATURALBC);
    size_t j1 = interp_cell(&ty1, ty0, 0.0, 1.0 / 8, 9, NATURALBC);
    size_t i2 = interp_cell(&tx2, tx1, 0.0, 1.0 / 8, 9, NATURALBC);
    size_t j2 = interp_cell(&ty2, ty1, 0.0, 1.0 / 8, 9, NATURALBC);

    int p1 = tree->root[i0 * tree->ny0 + j0];
    int p2 = p1 < 0 ? -1 : tree->tab1[(size_t)p1 * 64 + i1 * 8 + j1];

    *xstep = p1 < 0 ? (tree->ny0 + 1) * ystep : 9 * ystep;
    h[0] = p1 < 0 ? tree->dx : (p2 < 0 ? tree->dx / 8 : tree->dx / 64);
    h[1] = p1 < 0 ? tree->dy : (p2 < 0 ? tree->dy / 8 : tree->dy / 64);
    t[0] = p1 < 0 ? tx0 : (p2 < 0 ? tx1 : tx2);
    t[1] = p1 < 0 ? ty0 : (p2 < 0 ? ty1 : ty2);
    return p1 < 0   ? tree->c0 + (i0 * (tree->ny0 + 1) + j0) * ystep
           : p2 < 0 ? tree->cn + (((size_t)p1 * 9 + i1) * 9 + j1) * ystep
                    : tree->cn + (((size_t)p2 * 9 + i2) * 9 + j2) * ystep;
}
DECLARE_TARGET_END

int BQuadtree2D_eval_f(
    real *f, BQuadtree2D *tree, size_t nfield, real x, real y)
{
    int err = !(x >= tree->xlim[0] && x <= tree->xlim[1]) ||
              !(y >= tree->ylim[0] && y <= tree->ylim[1]);

    /* Cell data and normalized coordinates inside the cell */
    size_t xstep, ystep = tree->nfield * NSIZE_COMP2D;
    real h[2], t[2];
    double *c = find_cell(&xstep, h, t, tree, x, y);

    /* Helper variables */
    double dx = t[0], dy = t[1];
    double dx3 = dx * (dx * dx - 1.0), dy3 = dy * (dy * dy - 1.0);
    double dxi = 1.0 - dx, dyi = 1.0 - dy;
    double dxi3 = dxi * (dxi * dxi - 1.0), dyi3 = dyi * (dyi * dyi - 1.0);
    double xg2 = h[0] * h[0], yg2 = h[1] * h[1];

    for (size_t k = 0; k < nfield; k++)
    {
        size_t n = k * NSIZE_COMP2D;

        double c000 = c[n + 0];
        double c001 = c[n + 1];
        double c002 = c[n + 2];
        double c003 = c[n + 3];

        double c010 = c[n + xstep + 0];
        double c011 = c[n + xstep + 1];
        double c012 = c[n + xstep + 2];
        double c013 = c[n + xstep + 3];

        double c100 = c[n + ystep + 0];
        double c101 = c[n + ystep + 1];
        double c102 = c[n + ystep + 2];
        double c103 = c[n + ystep + 3];

        double c110 = c[n + ystep + xstep + 0];
        double c111 = c[n + ystep + xstep + 1];
        double c112 = c[n + ystep + xstep + 2];
        double c113 = c[n + ystep + xstep + 3];

        f[k] =
            (dxi * (dyi * c000 + dy * c100) + dx * (dyi * c010 + dy * c110)) +
            (xg2 / 6) * (dxi3 * (dyi * c001 + dy * c101) +
                         dx3 * (dyi * c011 + dy * c111)) +
            (yg2 / 6) * (dxi * (dyi3 * c002 + dy3 * c102) +
                         dx * (dyi3 * c012 + dy3 * c112)) +
            (xg2 * yg2 / 36) * (dxi3 * (dyi3 * c003 + dy3 * c103) +
                                dx3 * (dyi3 * c013 + dy3 * c113));
    }
    return err;
}

int BQuadtree2D_eval_f_ddf(
    real *f_df, BQuadtree2D *tree, size_t nfield, real x, real y)
{
    int err = !(x >= tree->xlim[0] && x <= tree->xlim[1]) ||
              !(y >= tree->ylim[0] && y <= tree->ylim[1]);

    /* Cell data and normalized coordinates inside the cell */
    size_t xstep, ystep = tree->nfield * NSIZE_COMP2D;
    real h[2], t[2];
    double *c = find_cell(&xstep, h, t, tree, x, y);

    /* Helper variables */
    x = t[0];
    y = t[1];
    double dx3 = x * (x * x - 1.0), dy3 = y * (y * y - 1.0);
    double dxi = 1.0 - x, dyi = 1.0 - y;
    double dxi3 = dxi * (dxi * dxi - 1.0), dyi3 = dyi * (dyi * dyi - 1.0);
    double dx = h[0], dy = h[1];
    double dx2 = dx * dx, dy2 = dy * dy;
    double dx3dx = 3 * x * x - 1, dy3dy = 3 * y * y - 1;
    double dxi3dx = -3 * dxi * dxi + 1, dyi3dy = -3 * dyi * dyi + 1;
    double xgi = 1.0 / dx, ygi = 1.0 / dy;

    for (size_t k = 0; k < nfield; k++)
    {
        size_t n = k * NSIZE_COMP2D;
        real *fk = f_df + k * 6;

        double c000 = c[n + 0];
        double c001 = c[n + 1];
        double c002 = c[n + 2];
        double c003 = c[n + 3];

        double c010 = c[n + xstep + 0];
        double c011 = c[n + xstep + 1];
        double c012 = c[n + xstep + 2];
        double c013 = c[n + xstep + 3];

        double c100 = c[n + ystep + 0];
        double c101 = c[n + ystep + 1];
        double c102 = c[n + ystep + 2];
        double c103 = c[n + ystep + 3];

        double c110 = c[n + ystep + xstep + 0];
        double c111 = c[n + ystep + xstep + 1];
        double c112 = c[n + ystep + xstep + 2];
        double c113 = c[n + ystep + xstep + 3];

        fk[0] = (dxi * (dyi * c000 + y * c100) + x * (dyi * c010 + y * c110)) +
                (dx2 / 6) * (dxi3 * (dyi * c001 + y * c101) +
                             dx3 * (dyi * c011 + y * c111)) +
                (dy2 / 6) * (dxi * (dyi3 * c002 + dy3 * c102) +
                             x * (dyi3 * c012 + dy3 * c112)) +
                (dx2 * dy2 / 36) * (dxi3 * (dyi3 * c003 + dy3 * c103) +
                                    dx3 * (dyi3 * c013 + dy3 * c113));

        fk[1] = xgi * (-(dyi * c000 + y * c100) + (dyi * c010 + y * c110)) +
                (dx / 6) * (dxi3dx * (dyi * c001 + y * c101) +
                            dx3dx * (dyi * c011 + y * c111)) +
                (xgi * dy2 / 6) *
                    (-(dyi3 * c002 + dy3 * c102) + (dyi3 * c012 + dy3 * c112)) +
                (dx * dy2 / 36) * (dxi3dx * (dyi3 * c003 + dy3 * c103) +
                                   dx3dx * (dyi3 * c013 + dy3 * c113));

        fk[2] =
            ygi * (dxi * (-c000 + c100) + x * (-c010 + c110)) +
            (dx2 * ygi / 6) * (dxi3 * (-c001 + c101) + dx3 * (-c011 + c111)) +
            (dy / 6) * (dxi * (dyi3dy * c002 + dy3dy * c102) +
                        x * (dyi3dy * c012 + dy3dy * c112)) +
            (dx2 * dy / 36) * (dxi3 * (dyi3dy * c003 + dy3dy * c103) +
                               dx3 * (dyi3dy * c013 + dy3dy * c113));

        fk[3] = (dxi * (dyi * c001 + y * c101) + x * (dyi * c011 + y * c111)) +
                (dy2 / 6) * (dxi * (dyi3 * c003 + dy3 * c103) +
                             x * (dyi3 * c013 + dy3 * c113));

        fk[4] = (dxi * (dyi * c002 + y * c102) + x * (dyi * c012 + y * c112)) +
                dx2 / 6 *
                    (dxi3 * (dyi * c003 + y * c103) +
                     dx3 * (dyi * c013 + y * c113));

        fk[5] = xgi * ygi * (c000 - c100 - c010 + c110) +
                (dx / 6 * ygi) *
                    (dxi3dx * (-c001 + c101) + dx3dx * (-c011 + c111)) +
                (xgi / 6 * dy) * (-(dyi3dy * c002 + dy3dy * c102) +
                                  (dyi3dy * c012 + dy3dy * c112)) +
                (dx * dy / 36) * (dxi3dx * (dyi3dy * c003 + dy3dy * c103) +
                                  dx3dx * (dyi3dy * c013 + dy3dy * c113));
    }
    return err;
}
