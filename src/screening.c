/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#include <stdlib.h>
#include <assert.h>
#include <math.h>
#include <jibal_units.h>
#include <jibal_phys.h>
#include "jabs_debug.h"
#include "generic.h"
#include "message.h"
#include "nlh.h"
#include <jibal_cross_section.h>
#include <jibal_kin.h>
#include "screening.h"

static screening_table **screening_tables = NULL; /* Cache */
static size_t n_screening_tables = 0;

potential_type screening_potential(jabs_reaction_cs cs) {
    switch(cs) {
        case JABS_CS_UNIVERSAL:
            return POTENTIAL_UNIVERSAL;
        case JABS_CS_THOMASFERMI:
            return POTENTIAL_TF_SOMMERFELD;
        case JABS_CS_NLH:
            return POTENTIAL_NLH;
        default:
            return POTENTIAL_NONE;
    }
}

static double screening_table_theta(double w) { /* CM angle of grid point w, mirrored past 180 deg */
    double theta = 4.0 * atan(exp(w));
    if(theta > C_PI) {
        theta = C_2PI - theta;
    }
    if(theta > SCREENING_TABLE_THETA_MAX) {
        theta = SCREENING_TABLE_THETA_MAX;
    }
    return theta;
}

static double screening_table_point(scatint_params *p, double u, double w) { /* ln f at grid point, NAN on failure */
    double theta = screening_table_theta(w);
    double sh = sin(theta / 2.0);
    if(u - log(sh) > log(SCREENING_TABLE_E_REL_MAX)) { /* Unphysically high energy, same u at a larger angle */
        sh = exp(u - log(SCREENING_TABLE_E_REL_MAX));
        theta = 2.0 * asin(sh);
    }
    const double f = scatint_screening_cm(p, exp(u) / sh, theta);
    if(f <= 0.0 || !isfinite(f)) {
        return NAN;
    }
    return log(f);
}

static void screening_table_free(screening_table *t) {
    if(!t) {
        return;
    }
    gsl_spline2d_free(t->spline);
    free(t->u);
    free(t->w);
    free(t->z);
    free(t);
}

static screening_table *screening_table_new(potential_type pt, const jibal_isotope *incident, const jibal_isotope *target) {
    if(pt == POTENTIAL_NLH && (incident->Z > NLH_MAX_Z || target->Z > NLH_MAX_Z)) {
        jabs_message(MSG_ERROR, "NLH cross section requested for Z1 = %i, Z2 = %i, but Z is limited to %i.\n", incident->Z, target->Z, NLH_MAX_Z);
        return NULL;
    }
    screening_table *t = calloc(1, sizeof(screening_table));
    if(!t) {
        return NULL;
    }
    t->pt = pt;
    if(!scatint_potential_is_universal(pt)) {
        t->Z1 = incident->Z;
        t->Z2 = target->Z;
    }
    t->nu = SCREENING_TABLE_NU;
    t->nw = SCREENING_TABLE_NW;
    t->u = malloc(t->nu * sizeof(double));
    t->w = malloc(t->nw * sizeof(double));
    t->z = malloc(t->nu * t->nw * sizeof(double));
    t->spline = gsl_spline2d_alloc(gsl_interp2d_bicubic, t->nu, t->nw);
    if(!t->u || !t->w || !t->z || !t->spline) {
        screening_table_free(t);
        return NULL;
    }
    for(size_t i = 0; i < t->nu; i++) {
        t->u[i] = SCREENING_TABLE_U_MIN + (SCREENING_TABLE_U_MAX - SCREENING_TABLE_U_MIN) * i / (t->nu - 1.0);
    }
    const double w_min = log(tan(SCREENING_TABLE_THETA_MIN / 4.0));
    const double w_step = (0.0 - w_min) / (t->nw - 1.0 - SCREENING_TABLE_NW_MIRROR); /* w = 0 (180 deg) is a grid point, SCREENING_TABLE_NW_MIRROR points past it */
    for(size_t j = 0; j < t->nw; j++) {
        t->w[j] = w_min + w_step * j;
    }
    const double t_start = jabs_clock();
    int error = FALSE;
#pragma omp parallel
    {
        scatint_params *p = scatint_init(REACTION_RBS, pt, incident, target);
        if(!p) {
#pragma omp atomic write
            error = TRUE;
        }
#pragma omp single
        {
            t->f_inf = p ? pow2(p->potential(p, 0.0)) : 1.0;
        }
#pragma omp for schedule(dynamic)
        for(size_t k = 0; k < t->nu * t->nw; k++) {
            t->z[k] = p ? screening_table_point(p, t->u[k % t->nu], t->w[k / t->nu]) : NAN;
        }
        scatint_params_free(p);
    }
    if(error) {
        jabs_message(MSG_ERROR, "Could not initialize scattering integral solver for screening table.\n");
        screening_table_free(t);
        return NULL;
    }
    size_t n_fail = 0;
    for(size_t j = 0; j < t->nw; j++) { /* Failed points are interpolated (linearly in u) from neighbors in the same column */
        double *z = t->z + j * t->nu;
        for(size_t i = 0; i < t->nu; i++) {
            if(!isnan(z[i])) {
                continue;
            }
            n_fail++;
            size_t lo = i, hi = i;
            while(lo > 0 && isnan(z[lo])) {
                lo--;
            }
            while(hi < t->nu - 1 && isnan(z[hi])) {
                hi++;
            }
            if(isnan(z[lo]) && isnan(z[hi])) {
                continue; /* Whole column failed, handled below */
            } else if(isnan(z[lo])) {
                z[i] = z[hi];
            } else if(isnan(z[hi])) {
                z[i] = z[lo];
            } else {
                z[i] = z[lo] + (z[hi] - z[lo]) * (t->u[i] - t->u[lo]) / (t->u[hi] - t->u[lo]);
            }
        }
    }
    for(size_t k = 0; k < t->nu * t->nw; k++) {
        if(isnan(t->z[k])) {
            n_fail = t->nu * t->nw;
            break;
        }
    }
    if(n_fail > SCREENING_TABLE_FAIL_FRACTION_MAX * t->nu * t->nw) {
        jabs_message(MSG_ERROR, "Screening table (%s potential, Z1 = %i, Z2 = %i) could not be calculated, %zu of %zu points failed.\n", scatint_potential_name(pt), incident->Z, target->Z, n_fail, t->nu * t->nw);
        screening_table_free(t);
        return NULL;
    }
    if(gsl_spline2d_init(t->spline, t->u, t->w, t->z, t->nu, t->nw)) {
        screening_table_free(t);
        return NULL;
    }
    jabs_message(MSG_VERBOSE, "Screening table (%s potential, Z1 = %i, Z2 = %i) calculated in %.2lf s, %zu of %zu points interpolated.\n", scatint_potential_name(pt), t->Z1, t->Z2, jabs_clock() - t_start, n_fail, t->nu * t->nw);
    return t;
}

const screening_table *screening_table_get(potential_type pt, const jibal_isotope *incident, const jibal_isotope *target) {
    if(pt == POTENTIAL_NONE || pt == POTENTIAL_TEST || !incident || !target) {
        return NULL;
    }
    const int universal = scatint_potential_is_universal(pt);
    const int Z1 = universal ? 0 : incident->Z;
    const int Z2 = universal ? 0 : target->Z;
    const screening_table *t = NULL;
#pragma omp critical(screening_tables)
    {
        for(size_t i = 0; i < n_screening_tables; i++) {
            const screening_table *t_i = screening_tables[i];
            if(t_i->pt == pt && ((t_i->Z1 == Z1 && t_i->Z2 == Z2) || (pt == POTENTIAL_NLH && t_i->Z1 == Z2 && t_i->Z2 == Z1))) { /* NLH potentials are symmetric */
                t = t_i;
                break;
            }
        }
        if(!t) {
            screening_table *t_new = screening_table_new(pt, incident, target);
            screening_table **tables = t_new ? realloc(screening_tables, (n_screening_tables + 1) * sizeof(screening_table *)) : NULL;
            if(tables) {
                screening_tables = tables;
                screening_tables[n_screening_tables] = t_new;
                n_screening_tables++;
                t = t_new;
            } else {
                screening_table_free(t_new);
            }
        }
    }
    return t;
}

double screening_table_eval(const screening_table *t, double E_rel, double theta_cm) {
    assert(t && t->spline);
    assert(!isnan(E_rel) && !isnan(theta_cm));
    if(E_rel <= 0.0 || theta_cm <= 0.0) {
        return 0.0;
    }
    if(theta_cm > C_PI) {
        theta_cm = C_PI;
    }
    const double u = log(E_rel * sin(theta_cm / 2.0));
    double w = log(tan(theta_cm / 4.0));
    if(w < t->w[0]) { /* Very small angle, screening depends on u */
        w = t->w[0];
    }
    const double u_min = t->u[0];
    const double u_max = t->u[t->nu - 1];
    if(u > u_max) { /* Screening decreases as 1 / E_rel */
        const double f = exp(gsl_spline2d_eval(t->spline, u_max, w, NULL, NULL));
        return t->f_inf - (t->f_inf - f) * exp(u_max - u);
    }
    if(u < u_min) {
        const double z = gsl_spline2d_eval(t->spline, u_min, w, NULL, NULL);
        const double dz = gsl_spline2d_eval_deriv_x(t->spline, u_min, w, NULL, NULL);
        return exp(z + dz * (u - u_min));
    }
    return exp(gsl_spline2d_eval(t->spline, u, w, NULL, NULL));
}

int screening_model_init(screening_model *m, jabs_reaction_cs cs, const jibal_isotope *incident, const jibal_isotope *target) {
    assert(m && incident && target);
    assert(cs != JABS_CS_AUTO); /* Must be resolved by the caller (sim_cs(), sim_cs_ds()) */
    m->cs = cs;
    m->Z1 = incident->Z;
    m->Z2 = target->Z;
    m->t = NULL;
    m->E_rel_factor = 0.0;
    const potential_type pt = screening_potential(cs);
    if(pt == POTENTIAL_NONE) {
        return EXIT_SUCCESS;
    }
    m->t = screening_table_get(pt, incident, target);
    if(!m->t) {
        return EXIT_FAILURE;
    }
    m->E_rel_factor = 1.0 / scatint_energy_scale(pt, incident->Z, target->Z);
    return EXIT_SUCCESS;
}

double screening_model_factor(const screening_model *m, double E_cm, double theta_cm) {
    assert(m);
    if(m->t) {
        return screening_table_eval(m->t, E_cm * m->E_rel_factor, theta_cm);
    }
    switch(m->cs) {
        case JABS_CS_RUTHERFORD:
            return 1.0;
        case JABS_CS_ANDERSEN:
            return jibal_andersen_correction(m->Z1, m->Z2, E_cm, theta_cm);
        case JABS_CS_LECUYER:
            return 1.0 - 48.73 * C_EV * m->Z1 * pow(m->Z2, 4.0 / 3.0) / E_cm; /* Same as sim_reaction_lecuyer() */
        default:
            return 0.0;
    }
}

double screening_model_cross_section_rbs(const screening_model *m, const jibal_isotope *incident, const jibal_isotope *target, double theta, double E) {
    const double x = incident->mass / target->mass * sin(theta);
    if(x > 1.0 || (incident->mass >= target->mass && theta >= asin(target->mass / incident->mass))) { /* Scattering not possible */
        return 0.0;
    }
    const double theta_cm = theta + asin(x);
    const double E_cm = E * target->mass / (incident->mass + target->mass);
    return jibal_cross_section_rbs(incident, target, theta, E, JIBAL_CS_RUTHERFORD) * screening_model_factor(m, E_cm, theta_cm);
}

double screening_model_cross_section_erd(const screening_model *m, const jibal_isotope *incident, const jibal_isotope *target, double phi, double E) {
    if(phi < 0.0 || phi >= C_PI_2) {
        return 0.0;
    }
    const double E_cm = E * target->mass / (incident->mass + target->mass);
    return jibal_cross_section_erd(incident, target, phi, E, JIBAL_CS_RUTHERFORD) * screening_model_factor(m, E_cm, C_PI - 2.0 * phi);
}

void screening_tables_free(void) {
    for(size_t i = 0; i < n_screening_tables; i++) {
        screening_table_free(screening_tables[i]);
    }
    free(screening_tables);
    screening_tables = NULL;
    n_screening_tables = 0;
}
