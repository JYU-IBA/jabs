/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef JABS_DES_H
#define JABS_DES_H
#include "sample.h"
#include "ion.h"
#include "stop.h"
#include "simulation.h"
#include "screening.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    depth d; /* Depth */
    double E; /* Energy */
    double S; /* Straggling */
    double K3; /* Third cumulant of energy (skewed straggling) */
    ion_ms ms; /* Multiple scattering state */
    double flux; /* Fraction of incident beam remaining */
} des; /* DES = Depth, Energy, Straggling */

typedef struct {
    des *t; /* array, n elements. E decreasing, d either increases (ion going deeper) or decreases. S can do whatever S does. */
    int depth_increases; /* TRUE if d increases (going deeper) */
    size_t n;
    size_t n_ranges;
    size_t *depth_interval_index; /* table, size same as number of sample ranges (as given in des_table_compute()). Array stores location i of t[i].d.x == sample->range[i_range].x  */
} des_table; /* Depth, energy, straggling table */

int des_table_realloc(des_table *dt, size_t n);
void des_table_free(des_table *dt);
des_table *des_table_compute(const jabs_stop *stop, const jabs_stop *stragg, const sim_calc_params *scp, const sample *sample, const ion *incident, depth depth_start, double emin, double beam_loss_angle_min, const screening_model *screening); /* If beam_loss_angle_min > 0, beam is attenuated by scattering to angles above it (dual scattering), screening has a model for each sample isotope */
double des_total_cross_section(const screening_model *m, const jibal_isotope *incident, const jibal_isotope *target, double theta_min, double E); /* Screened cross section (model m), integrated over lab scattering angles above theta_min (in CM, both kinematic branches when m1 > m2) */
size_t des_table_size(const des_table *dt);
des *des_table_element(const des_table *dt, size_t i);
void des_table_rebuild_index(des_table *dt); /* called by des_table_compute() after setting values to table and before any other function can be used */
void des_table_print(FILE *f, const des_table *dt);
depth des_table_find_depth(const des_table *dt, size_t *i_des, depth depth_prev, ion *incident); /* Returns depth at given incident->E, or the next layer boundary, starting search from i_des in DES table. Updates i_des, incident->E and ->S. */
inline const des *des_table_min_energy_bin(const des_table *dt) {return &(dt->t[dt->n - 1]);}
void des_set_ion(const des *des, ion *ion);
depth des_next_range(const des_table *dt, ion *incident, depth d); /* Returns the next depth of next range (w.r.t. ion direction of travel, deeper or closer to surface) and sets ion energy and straggling */
#ifdef __cplusplus
}
#endif
#endif // JABS_DES_H
