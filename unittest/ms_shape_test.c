/*
    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2027 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Shape of second order multiple scattering components: the Gaussians of ms_shape_nodes() for the parameters of
    ms_shape_fit() have the asked variance and third cumulant, and the fourth cumulant when the family reaches it.
 */

#include "unittest.h"
#include "ms.h"

static void nodes_cumulants(const ms_shape *s, double *k1, double *k2, double *k3, double *k4) {
    double mu[MS_SHAPE_NODES], sg[MS_SHAPE_NODES], w[MS_SHAPE_NODES];
    ms_shape_nodes(s, mu, sg, w);
    double m1 = 0.0, m2 = 0.0, m3 = 0.0, m4 = 0.0, wsum = 0.0;
    for(int j = 0; j < MS_SHAPE_NODES; j++) { /* Raw moments of N(mu, sg^2) */
        double m = mu[j], v = sg[j] * sg[j];
        wsum += w[j];
        m1 += w[j] * m;
        m2 += w[j] * (m * m + v);
        m3 += w[j] * (m * m * m + 3.0 * m * v);
        m4 += w[j] * (pow(m, 4.0) + 6.0 * m * m * v + 3.0 * v * v);
    }
    CHECK_NEAR(wsum, 1.0, 1e-12);
    *k1 = m1;
    *k2 = m2 - m1 * m1;
    *k3 = m3 - 3.0 * m1 * m2 + 2.0 * pow(m1, 3.0);
    *k4 = m4 - 4.0 * m1 * m3 + 6.0 * m1 * m1 * m2 - 3.0 * pow(m1, 4.0) - 3.0 * *k2 * *k2;
}

static double k4_fitted(double variance, double k3, double k4) {
    ms_shape s;
    ms_shape_fit(&s, variance, k3, k4);
    double k1, k2, k3_n, k4_n;
    nodes_cumulants(&s, &k1, &k2, &k3_n, &k4_n);
    return k4_n;
}

static void check_fit(double variance, double k3, double k4) {
    const double k4_lo = k4_fitted(variance, k3, -1e9 * variance * variance);
    const double k4_hi = k4_fitted(variance, k3, 1e9 * variance * variance);
    const double k4_expected = k4 < k4_lo ? k4_lo : (k4 > k4_hi ? k4_hi : k4);
    ms_shape s;
    ms_shape_fit(&s, variance, k3, k4);
    double k1, k2, k3_n, k4_n;
    nodes_cumulants(&s, &k1, &k2, &k3_n, &k4_n);
    CHECK_NEAR(k1, 0.0, 1e-12 * sqrt(variance));
    CHECK_NEAR(k2, variance, 1e-9 * variance);
    CHECK_NEAR(k3_n, k3, 1e-9 * pow(variance, 1.5));
    CHECK_NEAR(k4_n, k4_expected, 1e-6 * variance * variance);
    CHECK(k4_lo < k4_hi);
}

int main(void) {
    { /* Symmetric: one Gaussian */
        ms_shape s;
        ms_shape_fit(&s, 4.0, 0.0, 0.0);
        double k1, k2, k3, k4;
        nodes_cumulants(&s, &k1, &k2, &k3, &k4);
        CHECK_NEAR(k2, 4.0, 1e-12);
        CHECK_NEAR(k3, 0.0, 1e-12);
        CHECK_NEAR(k4, 0.0, 1e-12);
    }
    for(int sgn = -1; sgn <= 1; sgn += 2) {
        check_fit(4.0, sgn * 4.0, 0.0); /* Skewness 0.5, fourth cumulant below the family */
        check_fit(4.0, sgn * 4.0, 7.0); /* Inside */
        check_fit(4.0, sgn * 4.0, 100.0); /* Above */
        check_fit(1e-6, sgn * 1.2e-9, 2e-12); /* Skewness 1.2, small values */
    }
    { /* Skewness above the largest of the family: reduced, variance exact */
        ms_shape s;
        ms_shape_fit(&s, 1.0, 10.0, 0.0);
        double k1, k2, k3, k4;
        nodes_cumulants(&s, &k1, &k2, &k3, &k4);
        CHECK_NEAR(k2, 1.0, 1e-9);
        CHECK(k3 > 1.5 && k3 < 10.0);
    }
    return unittest_result();
}
