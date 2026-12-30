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
#include <math.h>
#include <jibal_units.h>
#include "message.h"
#include "tail.h"

int tail_params_active(const tail_params *p) {
    if(!p)
        return FALSE;
    return (p->fraction > 0.0 && p->length > 0.0) || p->flat > 0.0;
}

int tail_params_sanity_check(const tail_params *p) {
    if(p->fraction < 0.0 || p->flat < 0.0) {
        jabs_message(MSG_ERROR, "Tail fraction (%g) and flat tail (%g / keV) can not be negative.\n", p->fraction, p->flat * C_KEV);
        return EXIT_FAILURE;
    }
    if(p->length < 0.0 || (p->fraction > 0.0 && p->length == 0.0)) {
        jabs_message(MSG_ERROR, "Tail length (%g keV) must be positive when the tail fraction is non-zero.\n", p->length / C_KEV);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

static void tail_apply_exp(const jabs_histogram *h, double *t, double fraction, double length) {
    if(fraction <= 0.0 || length <= 0.0)
        return;
    const double x_max = TAIL_EXP_CUTOFF * length;
    for(size_t i = 0; i < h->n; i++) {
        const double c = h->bin[i];
        if(c == 0.0)
            continue;
        const double E = 0.5 * (h->range[i] + h->range[i + 1]); /* Source at bin center */
        for(size_t j = i + 1; j-- > 0;) {
            double x_lo = E - h->range[j + 1]; /* Distance (energy) below the source, nearer edge of bin j */
            const double x_hi = E - h->range[j];
            if(x_lo < 0.0)
                x_lo = 0.0;
            if(x_hi <= x_lo)
                continue;
            if(x_lo > x_max)
                break;
            t[j] += c * fraction * (exp(-x_lo / length) - exp(-x_hi / length));
        }
    }
}

static void tail_apply_flat(const jabs_histogram *h, double *t, double flat_per_energy) {
    if(flat_per_energy <= 0.0)
        return;
    double above = 0.0; /* Sum of counts of bins above bin j */
    for(size_t j = h->n; j-- > 0;) {
        const double c = h->bin[j];
        const double E = 0.5 * (h->range[j] + h->range[j + 1]);
        t[j] += flat_per_energy * (above * (h->range[j + 1] - h->range[j]) + c * (E - h->range[j]));
        above += c;
    }
}

int tail_apply(jabs_histogram *h, const tail_params *p) {
    if(!h || !tail_params_active(p))
        return EXIT_SUCCESS;
    double *t = calloc(h->n, sizeof(double));
    if(!t)
        return EXIT_FAILURE;
    tail_apply_exp(h, t, p->fraction, p->length);
    tail_apply_flat(h, t, p->flat);
    for(size_t i = 0; i < h->n; i++) {
        h->bin[i] += t[i];
    }
    free(t);
    return EXIT_SUCCESS;
}
