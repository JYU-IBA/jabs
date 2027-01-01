/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef JABS_TPND_H
#define JABS_TPND_H

/* Two-piece normal distribution (TPND): half-Gaussians of widths s_left and s_right joined at the mode. Here it has a
 * given mean (zero), variance and third cumulant; its skewness is at most about 0.995 (in magnitude), larger values are
 * reduced to TPND_SKEWNESS_MAX. */

#ifdef __cplusplus
extern "C" {
#endif

#define TPND_SKEWNESS_MAX (0.99)

typedef struct tpnd {
    double mode; /* Mode relative to the mean */
    double s_left, s_right; /* Widths (sigma) below and above the mode */
} tpnd;

void tpnd_set(tpnd *t, double variance, double k3); /* TPND with mean zero, the given variance (> 0) and third cumulant */
double tpnd_cdf(const tpnd *t, double x, double (*erf_Q)(double)); /* Cumulative distribution at x, erf_Q(x) = 1 - Phi(x) */
double tpnd_pdf(const tpnd *t, double x);
double tpnd_sigma_max(const tpnd *t); /* The larger width */

#ifdef __cplusplus
}
#endif
#endif // JABS_TPND_H
