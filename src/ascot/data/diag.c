/**
 * Implements "diag.h".
 */
#include "diag.h"
#include "bfield.h"
#include "datatypes.h"
#include "defines.h"
#include "diag_hist.h"
#include "diag_orbit.h"
#include "diag_moment.h"
#include "marker.h"

void Diag_offload(Diagnostics *diag)
{
    for (size_t i = 0; i < diag->nhist; i++)
        DiagHist_offload(diag->hist[i]);
    if (diag->orbit != NULL)
        DiagOrbit_offload(diag->orbit);
    if (diag->moment != NULL)
        DiagMoment_offload(diag->moment);
}

void Diag_onload(Diagnostics *diag)
{
    for (size_t i = 0; i < diag->nhist; i++)
        DiagHist_onload(diag->hist[i]);
    if (diag->orbit != NULL)
        DiagOrbit_onload(diag->orbit);
    if (diag->moment != NULL)
        DiagMoment_onload(diag->moment);
}

void Diag_update_go(
    Diagnostics *diag, Bfield *bfield, MarkerGyroOrbit *mrk_f,
    MarkerGyroOrbit *mrk_i, Plasma *plasma)
{
    for (size_t i = 0; i < diag->nhist; i++)
        DiagHist_update_go(diag->hist[i], bfield, mrk_f, mrk_i);
    if (diag->orbit != NULL)
        DiagOrbit_update_go(diag->orbit, bfield, mrk_f, mrk_i);
    if (diag->moment != NULL)
        DiagMoment_update_go(diag->moment, bfield, mrk_f, mrk_i, plasma);
}

void Diag_update_gc(
    Diagnostics *diag, Bfield *bfield, MarkerGuidingCenter *mrk_f,
    MarkerGuidingCenter *mrk_i, Plasma *plasma)
{
    for (size_t i = 0; i < diag->nhist; i++)
        DiagHist_update_gc(diag->hist[i], bfield, mrk_f, mrk_i);
    if (diag->orbit != NULL)
        DiagOrbit_update_gc(diag->orbit, bfield, mrk_f, mrk_i);
    if (diag->moment != NULL)
        DiagMoment_update_gc(diag->moment, bfield, mrk_f, mrk_i, plasma);
}

void Diag_update_fl(
    Diagnostics *diag, Bfield *bfield, MarkerFieldLine *mrk_f,
    MarkerFieldLine *mrk_i)
{
    if (diag->orbit != NULL)
        DiagOrbit_update_fl(diag->orbit, bfield, mrk_f, mrk_i);
}
