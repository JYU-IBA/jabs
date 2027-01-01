/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2027 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

/* Generator of the multiple scattering tables of ms.c (columns as in Amsel et al. NIMB 201 (2003) 325, Table 1): w, M*w,
 * m_w, C_b, m_b at tau = 2^(i - 10). Small angle transport in reduced units (Sigmund and Winterbon): the projected angular
 * distribution after reduced thickness tau has the characteristic function exp(-tau Psi(k)), Psi(k) = int [1 - J0(k x)]
 * f(x) / x^2 dx, where x = t^(1/2) is the reduced lab angle and f(t^(1/2)) the reduced cross section of Lindhard. The
 * chord angle (lateral displacement / depth) has exp(-tau int_0^1 Psi(k v) dv). C_b = w / w_b and m_b solves
 * C_b = (1 + m_b)^(1/m_b) (as in the tables of Amsel et al.).
 *
 * Usage: ms_table TF|universal */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_math.h>

#define N_K 1500
#define K_LOG_MIN (-12.0)
#define K_LOG_MAX (30.0)
#define N_TAU 23
#define TAU_N_MIN (-10)

typedef enum {
    POT_TF,
    POT_UNIVERSAL
} pot_type;

static const double univ_c[4] = {0.1818, 0.5099, 0.2802, 0.02817}; /* Universal screening function (ZBL) */
static const double univ_d[4] = {3.2, 0.9423, 0.4028, 0.2016};

static double f_tf(double x) { /* Lindhard, Nielsen, Scharff (1968), m = 1/3, lambda = 1.309, q = 2/3 */
    const double lambda = 1.309, m = 1.0 / 3.0, q = 2.0 / 3.0;
    return lambda * pow(x, 1.0 - 2.0 * m) * pow(1.0 + pow(2.0 * lambda * pow(x, 2.0 - 2.0 * m), q), -1.0 / q);
}

static double x_univ(double beta) { /* Reduced angle t^(1/2) at reduced impact parameter b/a, impulse approximation */
    double x = 0.0;
    for(int i = 0; i < 4; i++) {
        double z = univ_d[i] * beta;
        if(z < 700.0) {
            x += univ_c[i] * univ_d[i] * gsl_sf_bessel_K1_scaled(z) * exp(-z);
        }
    }
    return x / 2.0;
}

static double psi_integrand(pot_type pot, double k, double lv, double *z) { /* Integrand in d(ln v): v = x (TF) or v = b/a (universal) */
    double v = exp(lv);
    double x = (pot == POT_TF) ? v : x_univ(v);
    double weight = (pot == POT_TF) ? f_tf(v) / v : 2.0 * v * v; /* f(x) / x^2 dx or 2 beta d(beta) */
    *z = k * x;
    double g;
    if(*z < 1e-4) {
        g = *z * *z / 4.0;
    } else if(*z > 1e4) {
        g = 1.0; /* J0 averages out */
    } else {
        g = 1.0 - gsl_sf_bessel_J0(*z);
    }
    return g * weight;
}

static double psi_calc(pot_type pot, double k) { /* Psi(k), trapezoidal rule in ln v with steps short compared to the oscillation of J0 */
    double lv, lv_max;
    if(pot == POT_TF) {
        lv = log(1e-10 / k);
        lv_max = log(1e14 / k);
    } else {
        lv = log(1e-14);
        lv_max = log(400.0);
    }
    double z;
    double y = psi_integrand(pot, k, lv, &z);
    double sum = 0.0;
    while(lv < lv_max) {
        double h = GSL_MIN(0.01, 0.1 / GSL_MAX(z, 1.0));
        if(z > 1e4) {
            h = 0.01;
        }
        double z2;
        double y2 = psi_integrand(pot, k, lv + h, &z2);
        sum += 0.5 * (y + y2) * h;
        lv += h;
        y = y2;
        z = z2;
    }
    return sum;
}

typedef struct {
    double lk[N_K]; /* ln k */
    double lpsi[N_K]; /* ln Psi(k) */
    double lphi[N_K]; /* ln of int_0^1 Psi(k v) dv = (1/k) int_0^k Psi(s) ds */
} psi_table;

static double table_interp(const psi_table *t, const double *y, double k) { /* Linear in log-log, power law extrapolation */
    double lk = log(k);
    double step = t->lk[1] - t->lk[0];
    double u = (lk - t->lk[0]) / step;
    int i = (int)floor(u);
    if(i < 0) {
        i = 0;
    } else if(i > N_K - 2) {
        i = N_K - 2;
    }
    double frac = u - i;
    return exp(y[i] + frac * (y[i + 1] - y[i]));
}

static double pdf0(const psi_table *t, const double *y, double tau, double alpha) { /* (1/pi) int_0^inf cos(k alpha) exp(-tau Y(k)) dk */
    const double h = 2e-3;
    double sum = 0.0;
    for(double lk = t->lk[0]; lk < t->lk[N_K - 1] + 20.0; lk += h) {
        double k = exp(lk);
        double e = tau * table_interp(t, y, k);
        if(e > 60.0) {
            break;
        }
        sum += cos(k * alpha) * exp(-e) * k * h;
    }
    return sum / M_PI;
}

static double hwhm(const psi_table *t, const double *y, double tau, double *peak) {
    double p0 = pdf0(t, y, tau, 0.0);
    double lo = 0.0, hi = 1e-12;
    while(pdf0(t, y, tau, hi) > p0 / 2.0) {
        lo = hi;
        hi *= 2.0;
    }
    for(int i = 0; i < 60; i++) {
        double mid = (lo + hi) / 2.0;
        if(pdf0(t, y, tau, mid) > p0 / 2.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    if(peak) {
        *peak = p0;
    }
    return (lo + hi) / 2.0;
}

static double m_b_solve(double C_b) { /* C_b = (1 + m)^(1/m), decreasing in m from e (m -> 0) to 1 */
    double lo = 1e-3, hi = 20.0;
    for(int i = 0; i < 100; i++) {
        double mid = (lo + hi) / 2.0;
        if(pow(1.0 + mid, 1.0 / mid) > C_b) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return (lo + hi) / 2.0;
}

int main(int argc, char **argv) {
    if(argc < 2) {
        fprintf(stderr, "Usage: ms_table TF|universal\n");
        return EXIT_FAILURE;
    }
    pot_type pot;
    if(strcmp(argv[1], "TF") == 0) {
        pot = POT_TF;
    } else if(strcmp(argv[1], "universal") == 0) {
        pot = POT_UNIVERSAL;
    } else {
        fprintf(stderr, "Unknown potential %s\n", argv[1]);
        return EXIT_FAILURE;
    }
    psi_table *t = malloc(sizeof(psi_table));
    double step = (K_LOG_MAX - K_LOG_MIN) * M_LN10 / (N_K - 1);
    for(int i = 0; i < N_K; i++) {
        t->lk[i] = K_LOG_MIN * M_LN10 + i * step;
    }
#pragma omp parallel for schedule(dynamic)
    for(int i = 0; i < N_K; i++) {
        t->lpsi[i] = log(psi_calc(pot, exp(t->lk[i])));
    }
    /* int_0^k Psi(s) ds: power law below the first point, trapezoidal in ln s above */
    double p = (t->lpsi[1] - t->lpsi[0]) / step;
    double k0 = exp(t->lk[0]);
    double cum = exp(t->lpsi[0]) * k0 / (p + 1.0);
    t->lphi[0] = log(cum / k0);
    for(int i = 1; i < N_K; i++) {
        double ka = exp(t->lk[i - 1]), kb = exp(t->lk[i]);
        cum += 0.5 * (exp(t->lpsi[i - 1]) * ka + exp(t->lpsi[i]) * kb) * step;
        t->lphi[i] = log(cum / kb);
    }
    printf("/* %s: w, M*w, m_w, C_b, m_b at tau = 2^(i - 10) */\n", argv[1]);
    for(int i = 0; i < N_TAU; i++) {
        double tau = pow(2.0, TAU_N_MIN + i);
        double M;
        double w = hwhm(t, t->lpsi, tau, &M);
        const double d = 0.02;
        double w_p = hwhm(t, t->lpsi, tau * exp(d), NULL);
        double w_m = hwhm(t, t->lpsi, tau * exp(-d), NULL);
        double m_w = 2.0 * d / (log(w_p) - log(w_m));
        double w_b = hwhm(t, t->lphi, tau, NULL);
        double C_b = w / w_b;
        printf("        {%.3e, %.3f, %.3f, %.3f, %.3f},\n", w, M * w, m_w, C_b, m_b_solve(C_b));
        fflush(stdout);
    }
    free(t);
    return EXIT_SUCCESS;
}
