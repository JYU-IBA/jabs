/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef JABS_TAIL_H
#define JABS_TAIL_H

#include "histogram.h"

#ifdef __cplusplus
extern "C" {
#endif

#define TAIL_EXP_CUTOFF (30.0) /* Exponential tails are calculated up to this many decay lengths below the source */

typedef struct {
    double fraction; /* Fraction of counts (relative to the counts of the source bin) in the exponential tail */
    double length; /* Decay length (energy) of the exponential tail */
    double flat; /* Flat tail (plateau) from the source down to zero energy, fraction of counts per keV */
} tail_params;

int tail_params_active(const tail_params *p); /* Returns TRUE if tail would change the spectrum */
int tail_params_sanity_check(const tail_params *p);
int tail_apply(jabs_histogram *h, const tail_params *p); /* Adds low energy tail of every bin to h. Range of h must be energy (increasing). Counts are not conserved, tail is added. */

#ifdef __cplusplus
}
#endif
#endif // JABS_TAIL_H
