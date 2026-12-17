#include "clough_tocher.h"
#include "bah.h"
#include "mathlib.h"
#include <math.h>


// Implementation taken from https://github.com/scipy/scipy/blob/af57b4eae68f75d06d4d1eb7287b29101374ccfa/scipy/interpolate/_interpnd.pyx#L841
// !IMPORTANT!: if implementation is kept as is the copyright notice (maybe?) needs to be added somewhere.

static int ct_vertex_gradients(const BfieldMesh2D *bfield, int field)
{
    const size_t nv = bfield->vertex_count;

    real *m00 = calloc(nv, sizeof(real));
    real *m01 = calloc(nv, sizeof(real));
    real *m11 = calloc(nv, sizeof(real));
    real *rhs0 = calloc(nv, sizeof(real));
    real *rhs1 = calloc(nv, sizeof(real));

    if (!m00 || !m01 || !m11 || !rhs0 || !rhs1)
    {
        free(m00);
        free(m01);
        free(m11);
        free(rhs0);
        free(rhs1);
        return 1;
    }

    for (size_t t = 0; t < bfield->triangle_count; ++t)
    {
        mesh_index_t ids[3] = {
            bfield->indices[3 * t], bfield->indices[3 * t + 1],
            bfield->indices[3 * t + 2]};

        for (int k = 0; k < 3; ++k)
        {
            const Vertex2D *v = &bfield->vertices[ids[k]];

            const real f0 = field == 0   ? v->psi
                            : field == 1 ? v->br
                            : field == 2 ? v->bz
                                         : v->bphi;

            for (int j = 0; j < 3; ++j)
            {
                if (j == k)
                    continue;

                const Vertex2D *w = &bfield->vertices[ids[j]];

                const real dx = w->r - v->r;
                const real dy = w->z - v->z;

                const real f1 = field == 0   ? w->psi
                                : field == 1 ? w->br
                                : field == 2 ? w->bz
                                             : w->bphi;

                const real df = f1 - f0;
                const real weight = 1.0 / (dx * dx + dy * dy);

                const size_t i = ids[k];

                m00[i] += weight * dx * dx;
                m01[i] += weight * dx * dy;
                m11[i] += weight * dy * dy;

                rhs0[i] += weight * dx * df;
                rhs1[i] += weight * dy * df;
            }
        }
    }

    for (size_t i = 0; i < nv; ++i)
    {
        const real det = m00[i] * m11[i] - m01[i] * m01[i];

        Vertex2DGradiant *gv = &bfield->vertex_gradients[i];
        real *df = field == 0   ? gv->psi
                   : field == 1 ? gv->br
                   : field == 2 ? gv->bz
                                : gv->bphi;
        if (fabs(det) < 1e-20)
        {
            df[0] = 0.0;
            df[1] = 0.0;
            continue;
        }

        df[0] = (m11[i] * rhs0[i] - m01[i] * rhs1[i]) / det;
        df[1] = (m00[i] * rhs1[i] - m01[i] * rhs0[i]) / det;
    }

    free(m00);
    free(m01);
    free(m11);
    free(rhs0);
    free(rhs1);

    return 0;
}

void Pijk(const real D[3][2], int i, int j, int k, real n, real output[2])
{
    for (int c = 0; c < 2; c++)
        output[c] = (j * D[0][c] + i * D[1][c] + k * D[2][c]) / n;
}

int ct_create(BfieldMesh2D *bfield)
{
    int err;
    for (int field = 0; field < 4; ++field)
    {
        err = ct_vertex_gradients(bfield, field);
        if (err)
            return err;
    }
}

void ct_free(BfieldMesh2D *bfield) {}

// TODO: maybe change these function names and the file they are in?
real ct_eval_f(
    const BfieldMesh2D *bfield, mesh_index_t triangle,
    const real barycentric[3], const real f[3], const real df[6])
{
    const Vertex2D *v0 = &bfield->vertices[bfield->indices[3 * triangle + 0]];
    const Vertex2D *v1 = &bfield->vertices[bfield->indices[3 * triangle + 1]];
    const Vertex2D *v2 = &bfield->vertices[bfield->indices[3 * triangle + 2]];

    real c3000, c0300, c0030, c0003, c2100, c2010, c2001, c0210, c0201, c0021,
        c1200, c1020, c1002, c0120, c0102, c0012, c1101, c1011, c0111;
    real f1, f2, f3, df12, df13, df21, df23, df31, df32;
    real g[3];
    real e12x, e12y, e23x, e23y, e31x, e31y;
    real w;
    real minval;
    real b1, b2, b3, b4;
    int k, itri;
    real c[3];
    real y[2];

    // XXX: optimize + refactor this!

    e12x =
        (+bfield->vertices[bfield->indices[3 * triangle + 1]].r -
         bfield->vertices[bfield->indices[3 * triangle + 0]].r);
    e12y =
        (+bfield->vertices[bfield->indices[3 * triangle + 1]].z -
         bfield->vertices[bfield->indices[3 * triangle + 0]].z);

    e23x =
        (+bfield->vertices[bfield->indices[3 * triangle + 2]].r -
         bfield->vertices[bfield->indices[3 * triangle + 1]].r);
    e23y =
        (+bfield->vertices[bfield->indices[3 * triangle + 2]].z -
         bfield->vertices[bfield->indices[3 * triangle + 1]].z);

    e31x =
        (+bfield->vertices[bfield->indices[3 * triangle + 0]].r -
         bfield->vertices[bfield->indices[3 * triangle + 2]].r);
    e31y =
        (+bfield->vertices[bfield->indices[3 * triangle + 0]].z -
         bfield->vertices[bfield->indices[3 * triangle + 2]].z);

    f1 = f[0];
    f2 = f[1];
    f3 = f[2];

    df12 = +(df[2 * 0 + 0] * e12x + df[2 * 0 + 1] * e12y);
    df21 = -(df[2 * 1 + 0] * e12x + df[2 * 1 + 1] * e12y);
    df23 = +(df[2 * 1 + 0] * e23x + df[2 * 1 + 1] * e23y);
    df32 = -(df[2 * 2 + 0] * e23x + df[2 * 2 + 1] * e23y);
    df31 = +(df[2 * 2 + 0] * e31x + df[2 * 2 + 1] * e31y);
    df13 = -(df[2 * 0 + 0] * e31x + df[2 * 0 + 1] * e31y);

    c3000 = f1;
    c2100 = (df12 + 3 * c3000) / 3;
    c2010 = (df13 + 3 * c3000) / 3;
    c0300 = f2;
    c1200 = (df21 + 3 * c0300) / 3;
    c0210 = (df23 + 3 * c0300) / 3;
    c0030 = f3;
    c1020 = (df31 + 3 * c0030) / 3;
    c0120 = (df32 + 3 * c0030) / 3;

    c2001 = (c2100 + c2010 + c3000) / 3;
    c0201 = (c1200 + c0300 + c0210) / 3;
    c0021 = (c1020 + c0120 + c0030) / 3;

    /*
     * Now, we need to impose the condition that the gradient of the spline
     * to some direction `w` is a linear function along the edge.
     *
     * As long as two neighbouring triangles agree on the choice of the
     * direction `w`, this ensures global C1 differentiability.
     * Otherwise, the choice of the direction is arbitrary (except that
     * it should not point along the edge, of course).
     *
     * In [CT]_, it is suggested to pick `w` as the normal of the edge.
     * This choice is given by the formulas
     *
     *    w_12 = E_24 + g[0] * E_23
     *    w_23 = E_34 + g[1] * E_31
     *    w_31 = E_14 + g[2] * E_12
     *
     *    g[0] = -(e24x*e23x + e24y*e23y) / (e23x_2 + e23y_2)
     *    g[1] = -(e34x*e31x + e34y*e31y) / (e31x_2 + e31y_2)
     *    g[2] = -(e14x*e12x + e14y*e12y) / (e12x_2 + e12y_2)
     *
     * However, this choice gives an interpolant that is *not*
     * invariant under affine transforms. This has some bad
     * consequences: for a very narrow triangle, the spline can
     * develops huge oscillations. For instance, with the input data
     *
     *     [(0, 0), (0, 1), (eps, eps)],   eps = 0.01
     *     F  = [0, 0, 1]
     *     dF = [(0,0), (0,0), (0,0)]
     *
     * one observes that as eps -> 0, the absolute maximum value of the
     * interpolant approaches infinity.
     *
     * So below, we aim to pick affine invariant `g[k]`.
     * We choose
     *
     *     w = V_4' - V_4
     *
     * where V_4 is the centroid of the current triangle, and V_4' the
     * centroid of the neighbour. Since this quantity transforms similarly
     * as the gradient under affine transforms, the resulting interpolant
     * is affine-invariant. Moreover, two neighbouring triangles clearly
     * always agree on the choice of `w` (sign is unimportant), and so
     * this choice also makes the interpolant C1.
     *
     * The drawback here is a performance penalty, since we need to
     * peek into neighbouring triangles.
     */

    for (int k = 0; k < 3; k++)
    {
        itri = bfield->neighbors[3 * triangle + k];

        if (itri == -1)
        {
            // No neighbour.
            // Compute derivative to the centroid direction (e_12 + e_13)/2.
            g[k] = -1. / 2;
            continue;
        }

        // Centroid of the neighbour, in our local barycentric coordinates

        y[0] = (+bfield->vertices[2 * bfield->indices[3 * itri + 0]].r +
                bfield->vertices[2 * bfield->indices[3 * itri + 1]].r +
                bfield->vertices[2 * bfield->indices[3 * itri + 2]].r) /
               3;

        y[1] = (+bfield->vertices[2 * bfield->indices[3 * itri + 0]].z +
                bfield->vertices[2 * bfield->indices[3 * itri + 1]].z +
                bfield->vertices[2 * bfield->indices[3 * itri + 2]].z) /
               3;

        get_barycentric(y[0], y[1], v0, v1, v2, c);

        // Rewrite V_4'-V_4 = const*[(V_4-V_2) + g_i*(V_3 - V_2)]

        // Now, observe that the results can be written *in terms of
        // barycentric coordinates*. Barycentric coordinates stay
        // invariant under affine transformations, so we can directly
        // conclude that the choice below is affine-invariant.

        if (k == 0)
            g[k] = (2 * c[2] + c[1] - 1) / (2 - 3 * c[2] - 3 * c[1]);
        else if (k == 1)
            g[k] = (2 * c[0] + c[2] - 1) / (2 - 3 * c[0] - 3 * c[2]);
        else if (k == 2)
            g[k] = (2 * c[1] + c[0] - 1) / (2 - 3 * c[1] - 3 * c[0]);
    }

    c0111 = (g[0] * (-c0300 + 3 * c0210 - 3 * c0120 + c0030) +
             (-c0300 + 2 * c0210 - c0120 + c0021 + c0201)) /
            2;
    c1011 = (g[1] * (-c0030 + 3 * c1020 - 3 * c2010 + c3000) +
             (-c0030 + 2 * c1020 - c2010 + c2001 + c0021)) /
            2;
    c1101 = (g[2] * (-c3000 + 3 * c2100 - 3 * c1200 + c0300) +
             (-c3000 + 2 * c2100 - c1200 + c2001 + c0201)) /
            2;

    c1002 = (c1101 + c1011 + c2001) / 3;
    c0102 = (c1101 + c0111 + c0201) / 3;
    c0012 = (c1011 + c0111 + c0021) / 3;

    c0003 = (c1002 + c0102 + c0012) / 3;

    // extended barycentric coordinates
    minval = barycentric[0];
    for (k = 0; k < 3; k++)
    {
        if (barycentric[k] < minval)
            minval = barycentric[k];
    }

    b1 = barycentric[0] - minval;
    b2 = barycentric[1] - minval;
    b3 = barycentric[2] - minval;
    b4 = 3 * minval;

    real b1_3 = b1 * b1 * b1;
    real b1_2 = b1 * b1;
    real b2_3 = b2 * b2 * b2;
    real b2_2 = b2 * b2;
    real b3_3 = b3 * b3 * b3;
    real b3_2 = b3 * b3;
    real b4_3 = b4 * b4 * b4;
    real b4_2 = b4 * b4;
    // evaluate the polynomial -- the stupid and ugly way to do it,
    // one of the 4 coordinates is in fact zero
    w =
        (b1_3 * c3000 + 3 * b1_2 * b2 * c2100 + 3 * b1_2 * b3 * c2010 +
         3 * b1_2 * b4 * c2001 + 3 * b1 * b2_2 * c1200 +
         6 * b1 * b2 * b4 * c1101 + 3 * b1 * b3_2 * c1020 +
         6 * b1 * b3 * b4 * c1011 + 3 * b1 * b4_2 * c1002 + b2_3 * c0300 +
         3 * b2_2 * b3 * c0210 + 3 * b2_2 * b4 * c0201 + 3 * b2 * b3_2 * c0120 +
         6 * b2 * b3 * b4 * c0111 + 3 * b2 * b4_2 * c0102 + b3_3 * c0030 +
         3 * b3_2 * b4 * c0021 + 3 * b3 * b4_2 * c0012 + b4_3 * c0003);

    // TODO implement partial derivatives!
    return w;
}

void ct_eval(
    const BfieldMesh2D *bfield, mesh_index_t triangle,
    const real barycentric[3], real *psi, real *br, real *bz, real *bphi)
{
    const Vertex2D *v[3] = {
        &bfield->vertices[bfield->indices[3 * triangle + 0]],
        &bfield->vertices[bfield->indices[3 * triangle + 1]],
        &bfield->vertices[bfield->indices[3 * triangle + 2]],
    };
    const Vertex2DGradiant *gv[3] = {
        &bfield->vertex_gradients[bfield->indices[3 * triangle + 0]],
        &bfield->vertex_gradients[bfield->indices[3 * triangle + 1]],
        &bfield->vertex_gradients[bfield->indices[3 * triangle + 2]],
    };

    real f[3];
    real df[6];

    if (psi)
    {
        for (int i = 0; i < 3; i++)
        {
            f[0] = v[i]->psi;
            for (int j = 0; j < 2; j++)
                df[2 * i + j] = gv[i]->psi[j];
            *psi = ct_eval_f(bfield, triangle, barycentric, f, df);
        }
    }
    if (br)
    {
        for (int i = 0; i < 3; i++)
        {
            f[0] = v[i]->br;
            for (int j = 0; j < 2; j++)
                df[2 * i + j] = gv[i]->br[j];
            *br = ct_eval_f(bfield, triangle, barycentric, f, df);
        }
    }
    if (bz)
    {
        for (int i = 0; i < 3; i++)
        {
            f[0] = v[i]->bz;
            for (int j = 0; j < 2; j++)
                df[2 * i + j] = gv[i]->bz[j];
            *bz = ct_eval_f(bfield, triangle, barycentric, f, df);
        }
    }
    if (bphi)
    {
        for (int i = 0; i < 3; i++)
        {
            f[0] = v[i]->bphi;
            for (int j = 0; j < 2; j++)
                df[2 * i + j] = gv[i]->bphi[j];
            *bphi = ct_eval_f(bfield, triangle, barycentric, f, df);
        }
    }
}