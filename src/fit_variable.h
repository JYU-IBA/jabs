/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_FIT_VARIABLE_H
#define JABS_FIT_VARIABLE_H
#include <stdlib.h>
#ifdef __cplusplus
extern "C" {
#endif

typedef enum fit_variable_type {
    FIT_VARIABLE_NONE = 0,
    FIT_VARIABLE_GENERIC = 1,
    FIT_VARIABLE_BEAM = 2,
    FIT_VARIABLE_GEOMETRY = 3,
    FIT_VARIABLE_DETECTOR = 4,
    FIT_VARIABLE_SAMPLE = 5
} fit_variable_type;

typedef struct fit_variable {
    fit_variable_type type;
    double *value; /* Pointer to a value. This is not allocated or free'd by fitting related methods. */
    double value_orig;
    double value_final;
    double err; /* Error estimate of fit will be stored here. */
    double dvalue_dx; /* Change of value per change of the (scaled) fit parameter, changes when values are rescaled (renormalization) */
    double min, max; /* Limits, -/+ infinity if none */
    double scale0; /* Scale if the initial value is smaller, e.g. zero */
    double scale; /* value = value_orig + x * scale, scale = max(|value_orig|, scale0) */
    int at_limit; /* Fitted value is at a limit (no error estimate) */
    int degenerate_at_limit; /* Zero derivative at the limit (widths: roughness, resolution), fit approaches the limit but does not stop there */
    double err_rel; /* Relative error */
    double sigmas; /* Change, relative to error */
    char *name;
    const char *unit;
    double unit_factor;
    int active; /* Set to FALSE by default, if this variable is to be used it should be set to TRUE */
    size_t i_v; /* Index in fit */
    size_t i_det; /* For detector parameters, [0,sim->n_det). Set to sim->n_det or higher to mean all workspaces. */
} fit_variable;
#ifdef __cplusplus
}
#endif
#endif // JABS_FIT_VARIABLE_H
