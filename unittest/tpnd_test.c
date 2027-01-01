/*
    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Two-piece normal distribution: its moments, and a brick convoluted with it.
 */

#include <stdio.h>
#include <math.h>
#include <gsl/gsl_sf_erf.h>
#include <jibal_units.h>
#include "tpnd.h"
#include "brick.h"
#include "histogram.h"
#include "calibration.h"

static int fails = 0;

#define CHECK(cond) do { if(!(cond)) { fprintf(stderr, "%s:%i: check failed: %s\n", __FILE__, __LINE__, #cond); fails++; } } while(0)

static void moments(const double *x, const double *y, size_t n, double *norm, double *mean, double *var, double *k3) {
    double s = 0.0, m = 0.0, v = 0.0, k = 0.0;
    for(size_t i = 0; i < n; i++) {
        s += y[i];
        m += x[i] * y[i];
    }
    m /= s;
    for(size_t i = 0; i < n; i++) {
        double d = x[i] - m;
        v += d * d * y[i];
        k += d * d * d * y[i];
    }
    *norm = s;
    *mean = m;
    *var = v / s;
    *k3 = k / s;
}

int main(void) {
    /* Moments of the distribution, numerically; skewness above TPND_SKEWNESS_MAX is reduced to it */
    const double skews[] = {0.0, 0.3, -0.6, 0.9, -1.5};
    for(size_t i = 0; i < sizeof(skews) / sizeof(skews[0]); i++) {
        const double var = 4.0, k3 = skews[i] * pow(var, 1.5);
        tpnd t;
        tpnd_set(&t, var, k3);
        enum {N = 200001};
        static double x[N], y[N];
        const double L = 14.0 * tpnd_sigma_max(&t), dx = 2.0 * L / (N - 1);
        for(size_t j = 0; j < N; j++) {
            x[j] = -L + dx * j;
            y[j] = tpnd_pdf(&t, x[j]) * dx;
        }
        double norm, mean, v, k;
        moments(x, y, N, &norm, &mean, &v, &k);
        double k3_expected = fabs(skews[i]) > TPND_SKEWNESS_MAX ? copysign(TPND_SKEWNESS_MAX, skews[i]) * pow(var, 1.5) : k3;
        fprintf(stderr, "skewness %5.2f: norm %.8f mean %+.2e variance %.6f third cumulant %+.6f (%+.6f)\n", skews[i], norm, mean, v, k, k3_expected);
        CHECK(fabs(norm - 1.0) < 1e-8);
        CHECK(fabs(mean) < 1e-6);
        CHECK(fabs(v - var) < 1e-6);
        CHECK(fabs(k - k3_expected) < 1e-5);
        CHECK(fabs(tpnd_cdf(&t, -L, gsl_sf_erf_Q)) < 1e-12 && fabs(tpnd_cdf(&t, L, gsl_sf_erf_Q) - 1.0) < 1e-12);
        double cdf = 0.0; /* The cumulative distribution is the integral of the density */
        for(size_t j = 0; j < N / 2; j++) {
            cdf += y[j];
        }
        CHECK(fabs(cdf - tpnd_cdf(&t, x[N / 2] - 0.5 * dx, gsl_sf_erf_Q)) < 1e-6);
    }

    /* A brick of 10 keV convoluted with a constant skewed width: variance 100/12 keV^2 + S^2, third cumulant K3 */
    const size_t n_ch = 4000;
    calibration *c = calibration_init_linear();
    calibration_set_param(c, CALIBRATION_PARAM_OFFSET, 980.0 * C_KEV);
    calibration_set_param(c, CALIBRATION_PARAM_SLOPE, 0.01 * C_KEV);
    const double widths[2][2] = {{2.0, 2.0}, {1.5, 2.5}}; /* keV, at the low and high edges */
    for(int iw = 0; iw < 2; iw++) {
        jabs_histogram *h = jabs_histogram_alloc(n_ch);
        for(size_t j = 0; j <= n_ch; j++) {
            h->range[j] = 980.0 * C_KEV + 0.01 * C_KEV * j;
        }
        brick b[2] = {{0}, {0}};
        b[0].valid = b[1].valid = 1;
        b[0].E = 1010.0 * C_KEV;
        b[1].E = 1000.0 * C_KEV;
        b[0].S_sum = widths[iw][1] * C_KEV;
        b[1].S_sum = widths[iw][0] * C_KEV;
        const double skew = -0.7;
        b[0].K3 = skew * pow(b[0].S_sum, 3.0);
        b[1].K3 = skew * pow(b[1].S_sum, 3.0);
        b[1].Q = 1.0;
        bricks_convolute(h, c, b, 1, 1.0, 10.0, 0.0, 1);
        static double x[4000];
        for(size_t j = 0; j < n_ch; j++) {
            x[j] = 0.5 * (h->range[j] + h->range[j + 1]);
        }
        double norm, mean, v, k;
        moments(x, h->bin, n_ch, &norm, &mean, &v, &k);
        /* Expected for variance and third cumulant linear across the brick */
        const double S2_l = pow(b[1].S_sum, 2.0), S2_h = pow(b[0].S_sum, 2.0), dE = 10.0 * C_KEV;
        const double mean_e = 1005.0 * C_KEV;
        double var_e = dE * dE / 12.0 + 0.5 * (S2_l + S2_h);
        double k3_e = 0.5 * (b[0].K3 + b[1].K3) + 3.0 * (S2_h - S2_l) * dE / 12.0; /* cov(e, S^2(e)) term */
        fprintf(stderr, "brick, widths %g and %g keV: norm %.6f mean %.4f keV (%.4f) sd %.4f keV (%.4f) third cumulant %.4f keV^3 (%.4f)\n", widths[iw][0], widths[iw][1],
                norm, mean / C_KEV, mean_e / C_KEV, sqrt(v) / C_KEV, sqrt(var_e) / C_KEV, k / pow(C_KEV, 3), k3_e / pow(C_KEV, 3));
        CHECK(fabs(norm - 1.0) < 1e-4);
        CHECK(fabs(mean - mean_e) < 0.01 * C_KEV);
        CHECK(fabs(sqrt(v) - sqrt(var_e)) < 0.005 * C_KEV);
        CHECK(fabs(k - k3_e) < 0.02 * fabs(k3_e));
        jabs_histogram_free(h);
    }
    calibration_free(c);
    if(fails) {
        fprintf(stderr, "%i checks failed\n", fails);
        return 1;
    }
    return 0;
}
