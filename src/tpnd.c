/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#include <math.h>
#include "tpnd.h"

#define TPND_C (0.79788456080286535588) /* sqrt(2/pi) */
#define TPND_A (1.0 - 2.0 / M_PI)
#define TPND_B (6.0 / M_PI - 2.0)
#define TPND_SQRT_2PI (2.50662827463100050242)

static double tpnd_k3(double d, double variance) { /* Third cumulant with d = s_right - s_left, monotonic up to d_max */
    return TPND_C * d * (variance + TPND_B * d * d);
}

void tpnd_set(tpnd *t, double variance, double k3) {
    /* variance = A d^2 + s_left s_right, k3 = C d (variance + B d^2), mode = mean - C d */
    const double d_max = sqrt(variance / TPND_A); /* s_left or s_right is zero */
    const double k3_max = TPND_SKEWNESS_MAX * variance * sqrt(variance);
    const double k3_abs = fmin(fabs(k3), k3_max);
    double lo = 0.0, hi = d_max;
    for(int i = 0; i < 60; i++) {
        double mid = 0.5 * (lo + hi);
        if(tpnd_k3(mid, variance) < k3_abs) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    double d = 0.5 * (lo + hi);
    double p = fmax(variance - TPND_A * d * d, 0.0); /* s_left s_right */
    double s_small = 0.5 * (sqrt(d * d + 4.0 * p) - d);
    double s_large = s_small + d;
    if(k3 >= 0.0) {
        t->s_left = s_small;
        t->s_right = s_large;
        t->mode = -TPND_C * d;
    } else {
        t->s_left = s_large;
        t->s_right = s_small;
        t->mode = TPND_C * d;
    }
}

double tpnd_cdf(const tpnd *t, double x, double (*erf_Q)(double)) {
    const double z = x - t->mode, s_sum = t->s_left + t->s_right;
    if(z < 0.0) {
        return 2.0 * t->s_left / s_sum * erf_Q(-z / t->s_left);
    }
    return (t->s_left + t->s_right * (1.0 - 2.0 * erf_Q(z / t->s_right))) / s_sum;
}

double tpnd_pdf(const tpnd *t, double x) {
    const double z = x - t->mode, s = z < 0.0 ? t->s_left : t->s_right;
    return 2.0 / (TPND_SQRT_2PI * (t->s_left + t->s_right)) * exp(-0.5 * z * z / (s * s));
}

double tpnd_sigma_max(const tpnd *t) {
    return fmax(t->s_left, t->s_right);
}
