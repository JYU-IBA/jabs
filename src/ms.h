/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef JABS_MS_H
#define JABS_MS_H

/* Small angle multiple scattering (MS).
 *
 * Angular spread is calculated using the tabulated universal projected angular distributions of
 * G. Amsel, G. Battistig, A. L'Hoir, Nucl. Instr. and Meth. B 201 (2003) 325 (Tables 1 and 3, TF and LJ potentials).
 * Thick multielemental targets are handled with the "transformation method" of
 * E. Szilagyi, F. Paszti, G. Amsel, Nucl. Instr. and Meth. B 100 (1995) 103, Section 4.4.1.
 * Energy spread is obtained from correlated angular and lateral (chord angle) spread, Amsel et al. Section 4.3 and 8.1.
 *
 * The shape of MS distributions is approximated by Pearson VII (Student's t) distributions, shape parameter is
 * determined from the peak height and HWHM product (M*w) given by Amsel et al. The Pearson VII distributions are
 * represented as scale mixtures of Gaussians (ms_mix), which allows convolution with Gaussian straggling. */

#include <jibal_option.h>
#include "ion.h"

#ifdef __cplusplus
extern "C" {
#endif

#define MS_MIX_N 10 /* Number of Gaussian components in scale mixture */

typedef enum ms_model_type {
    MS_MODEL_NONE = 0,
    MS_MODEL_AMSEL_TF = 1,
    MS_MODEL_AMSEL_LJ = 2,
    MS_MODEL_UNIVERSAL = 3 /* Tables for the universal potential (ms_table.c), same method */
} ms_model_type;

static const jibal_option ms_model_option[] = {
        {JIBAL_OPTION_STR_NONE, MS_MODEL_NONE},
        {"TF", MS_MODEL_AMSEL_TF},
        {"LJ", MS_MODEL_AMSEL_LJ},
        {"Universal", MS_MODEL_UNIVERSAL},
        {NULL, 0}
};

typedef enum ms_screening_type { /* Screening length a of Amsel et al. Eq. (7), a = 0.8853 a0 / sqrt(Z1b^(2/3) + Z2^(2/3)), Z1b is the number of electrons bound to the ion (Z1* of Amsel et al.) */
    MS_SCREENING_AUTO = 3, /* BARE for H and He, ZBL for heavier ions (Amsel et al. Section 2.2.2) */
    MS_SCREENING_BARE = 0, /* Z1b = 0, fully stripped ion */
    MS_SCREENING_ZBL = 1, /* Z1b = Z1 * (1 - q), q is the degree of ionization in ZBL (Ziegler, Biersack, Littmark 1985), which Amsel et al. refer to for partially stripped ions */
    MS_SCREENING_NEUTRAL = 2 /* Z1b = Z1, neutral atoms (the usual universal screening length) */
} ms_screening_type;

static const jibal_option ms_screening_option[] = {
        {"auto", MS_SCREENING_AUTO},
        {"bare", MS_SCREENING_BARE},
        {"ZBL", MS_SCREENING_ZBL},
        {"neutral", MS_SCREENING_NEUTRAL},
        {NULL, 0}
};

typedef struct ms_mix {
    double w[MS_MIX_N]; /* Weights, sum is one */
    double v[MS_MIX_N]; /* Variances, increasing */
    double m[MS_MIX_N]; /* Means (second order terms, otherwise zero) */
    double k3[MS_MIX_N]; /* Third cumulants (second order terms, otherwise zero) */
    double k4[MS_MIX_N]; /* Fourth cumulants (second order terms, otherwise zero) */
} ms_mix;

typedef struct ms_quadratic { /* Cumulants of g.x + x.A.x for a unit Gaussian path (angular variance one in each direction), see ms_quadratic_calculate() */
    double G; /* Variance of the linear part, g.g */
    double M1; /* Mean, tr(A) */
    double V2; /* Variance of the quadratic part, 2 tr(A^2) */
    double K2; /* Third cumulant, terms of second order in the angular variance, 6 g.A.g */
    double K3; /* Third cumulant, terms of third order, 8 tr(A^3) */
    double L4; /* Fourth cumulant, terms of third order in the angular variance, 48 g.A^2.g */
    double Q4; /* Fourth cumulant, terms of fourth order, 48 tr(A^4) */
} ms_quadratic;

#define MS_SHAPE_NODES 5 /* Gaussians representing a component with second order terms, see ms_shape_nodes() */

typedef struct ms_shape { /* X = g z + a (z^2 - 1) + sigma w, z and w unit Gaussians */
    double g, a, sigma;
} ms_shape;

typedef struct ms_table_point {
    double log_tau; /* ln of reduced thickness */
    double log_w; /* ln of reduced HWHM */
    double m_w; /* Characteristic exponent of HWHM, w ~ tau^(1/m_w) */
    double C_b; /* Ratio of HWHMs of angular and chord angle distributions */
    double m_b; /* Exponent for linear combination of angular and chord angle distributions */
    double nu; /* Shape (Student's t degrees of freedom, also "m" of Szilagyi et al. Eq. (41)) */
} ms_table_point;

typedef struct ms_model {
    ms_model_type type;
    ms_screening_type screening;
    size_t n;
    ms_table_point *t;
    size_t n_nu;
    double log_nu_min;
    double log_nu_step;
    ms_mix *unit; /* Table of n_nu scale mixtures with unit HWHM */
} ms_model;

ms_model *ms_model_new(ms_model_type type, ms_screening_type screening);
void ms_model_free(ms_model *ms);
const char *ms_model_name(ms_model_type type);
const char *ms_screening_name(ms_screening_type screening);
double ms_bound_electrons(int Z1, double em); /* Mean number of electrons bound to the ion in matter, em is energy divided by mass */
double ms_screening_length(ms_model_type type, ms_screening_type screening, int Z1, int Z2, double em); /* Amsel et al. Eq. (7), universal: 0.8854 a0 / (Z1b^0.23 + Z2^0.23) */
double ms_scaling_factor(int Z1, int Z2, double a, double E); /* mu, Amsel et al. Eq. (22), reduced angle is mu times lab angle */
double ms_w_reduced(const ms_model *ms, double tau); /* Reduced HWHM of projected angular distribution at reduced thickness tau */
double ms_tau(const ms_model *ms, double w_reduced); /* Inverse of ms_w_reduced() */
void ms_table_params(const ms_model *ms, double tau, double *C_b, double *m_b, double *nu);
void ms_step_element(const ms_model *ms, ion_ms *s, int Z1, int Z2, double c, double E, double em, double h); /* Updates angular spread after path length h (at/m2) in element Z2 with concentration c */
double ms_tau_star(const ms_model *ms, const ion_ms *s); /* Equivalent reduced thickness for determining shape (Szilagyi et al. Eq. (53)) */
double ms_sz(double k, double m); /* HWHM scaling factor of alpha + k * beta, compared to alpha (Amsel et al. Eq. (72)) */
double ms_leg_hwhm(const ms_model *ms, const ion_ms *s, const double a[2], const double b[2], double *nu); /* HWHM of energy spread a * alpha + b * beta in two orthogonal directions, shape returned in nu */
void ms_mix_t(const ms_model *ms, double hwhm, double nu, ms_mix *out); /* Student's t (Pearson VII) distribution with given HWHM as scale mixture */
void ms_mix_convolve(const ms_mix *a, const ms_mix *b, ms_mix *out); /* Cumulants of the pairs are summed, moments (up to the fourth) of the merged components are exact */
void ms_quadratic_calculate(const double g_a[2], const double g_b[2], const double p[2], double c_path, const double H[2][2], ms_quadratic *q); /* Energy to second order in the angles of one leg, see ms.c */
void ms_mix_quadratic_add(ms_mix *m, const ms_quadratic *q); /* Adds the second order terms to each component, with the angular variance of the component */
void ms_shape_fit(ms_shape *shape, double variance, double k3, double k4); /* The Gaussians of ms_shape_nodes() get the variance and k3 exactly, k4 as closely as the family allows */
void ms_shape_nodes(const ms_shape *shape, double mu[MS_SHAPE_NODES], double sigma[MS_SHAPE_NODES], double w[MS_SHAPE_NODES]); /* Gaussians (means, widths, weights) with the mean and variance of the shape */
void ms_mix_zero(ms_mix *m);
double ms_mix_hwhm(const ms_mix *m);
#ifdef __cplusplus
}
#endif
#endif // JABS_MS_H
