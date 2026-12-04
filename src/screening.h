/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef JABS_SCREENING_H
#define JABS_SCREENING_H

#include <gsl/gsl_spline2d.h>
#include <jibal_masses.h>
#include "scatint.h"
#include "reaction.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Screening factor f = sigma / sigma_Rutherford of a numerically solved potential (scattering integral, see scatint.h) as a function of reduced energy
 * E_rel = E_cm / c (c from scatint_energy_scale()) and CM scattering angle theta_cm. The factor is the same in CM and lab and for RBS and ERD (same pair and E_cm),
 * so one table works for any angle, energy and reaction of the pair. For potentials with a universal shape (Universal, Thomas-Fermi) the table does not depend on Z1 and Z2.
 *
 * Table is bicubic in ln f with variables u = ln(E_rel sin(theta_cm / 2)) (screening depends mostly on this) and w = ln(tan(theta_cm / 4)).
 * The w grid continues past theta_cm = 180 deg (w = 0) with mirrored values (f is symmetric about 180 deg), so there is no boundary near 180 deg.
 * Outside the table: f -> f_inf as f_inf - (f_inf - f) exp(-u) at large u (f_inf = phi(0)^2, unscreened limit, not exactly one if screening function phi(0) != 1), ln f is extrapolated linearly at small u, theta_cm is clamped at small angles.
 * Table points with E_rel above SCREENING_TABLE_E_REL_MAX are calculated at the same u, but a larger angle (unphysical region, smooth continuation). */

#define SCREENING_TABLE_U_MIN (-10.0)
#define SCREENING_TABLE_U_MAX (10.0)
#define SCREENING_TABLE_NU (81)
#define SCREENING_TABLE_THETA_MIN (0.001 * C_DEG)
#define SCREENING_TABLE_THETA_MAX (179.5 * C_DEG) /* Numerical derivative fails at 180 deg, f is flat there */
#define SCREENING_TABLE_NW (31) /* Including SCREENING_TABLE_NW_MIRROR points past 180 deg */
#define SCREENING_TABLE_NW_MIRROR (3)
#define SCREENING_TABLE_E_REL_MAX (1.0e5)
#define SCREENING_TABLE_FAIL_FRACTION_MAX (0.01) /* Failed points are interpolated from neighbors, more than this fraction is an error */

typedef struct screening_table {
    potential_type pt;
    int Z1; /* Zero for universal potentials */
    int Z2;
    size_t nu;
    size_t nw;
    double *u;
    double *w;
    double *z; /* ln f, z[i_w * nu + i_u] */
    gsl_spline2d *spline;
    double f_inf; /* Limit of f at high energy */
} screening_table;

typedef struct screening_model { /* Screening correction of a cross section model for one pair */
    jabs_reaction_cs cs;
    int Z1;
    int Z2;
    const screening_table *t; /* Not NULL if cs is calculated with a screening table */
    double E_rel_factor; /* E_rel = E_cm * E_rel_factor (for screening tables) */
} screening_model;

potential_type screening_potential(jabs_reaction_cs cs); /* Potential for cross section model cs, if it is calculated with a screening table, otherwise POTENTIAL_NONE (e.g. analytical Andersen) */
const screening_table *screening_table_get(potential_type pt, const jibal_isotope *incident, const jibal_isotope *target); /* Table from cache, calculated on first use. Thread safe. NULL on failure. */
double screening_table_eval(const screening_table *t, double E_rel, double theta_cm); /* Thread safe */
int screening_model_init(screening_model *m, jabs_reaction_cs cs, const jibal_isotope *incident, const jibal_isotope *target); /* Gets screening table if needed. Returns EXIT_FAILURE if table could not be calculated. */
double screening_model_factor(const screening_model *m, double E_cm, double theta_cm); /* Screening factor (cross section relative to Rutherford), zero for JABS_CS_NONE */
double screening_model_cross_section_rbs(const screening_model *m, const jibal_isotope *incident, const jibal_isotope *target, double theta, double E); /* Lab cross section of RBS (solution with '+') with lab angle theta and incident energy E */
double screening_model_cross_section_erd(const screening_model *m, const jibal_isotope *incident, const jibal_isotope *target, double phi, double E); /* Lab cross section of ERD with recoil angle phi (lab) and incident energy E */
void screening_tables_free(void); /* Frees cached tables, don't call while tables are used */

#ifdef __cplusplus
}
#endif
#endif // JABS_SCREENING_H
