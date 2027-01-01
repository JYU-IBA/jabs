/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Units and dimensions. Angle is a base dimension, so angles, solid angles
    and plain numbers can be told apart.
 */

#ifndef JABS_SCRIPT_UNITS_H
#define JABS_SCRIPT_UNITS_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    SCRIPT_DIM_LENGTH = 0,
    SCRIPT_DIM_MASS = 1,
    SCRIPT_DIM_TIME = 2,
    SCRIPT_DIM_CURRENT = 3,
    SCRIPT_DIM_TEMPERATURE = 4,
    SCRIPT_DIM_AMOUNT = 5,
    SCRIPT_DIM_ANGLE = 6,
    SCRIPT_DIM_N = 7
} script_dim_index;

typedef struct script_dim {
    signed char e[SCRIPT_DIM_N];
} script_dim;

typedef struct script_quantity {
    double value;
    script_dim dim;
} script_quantity;

/* Commonly needed dimensions.                L   M   T   I   K  mol rad */
#define SCRIPT_DIM_INIT_NONE                {{ 0,  0,  0,  0,  0,  0,  0}}
#define SCRIPT_DIM_INIT_ENERGY              {{ 2,  1, -2,  0,  0,  0,  0}}
#define SCRIPT_DIM_INIT_ANGLE               {{ 0,  0,  0,  0,  0,  0,  1}}
#define SCRIPT_DIM_INIT_SOLID_ANGLE         {{ 0,  0,  0,  0,  0,  0,  2}}
#define SCRIPT_DIM_INIT_LENGTH              {{ 1,  0,  0,  0,  0,  0,  0}}
#define SCRIPT_DIM_INIT_TIME                {{ 0,  0,  1,  0,  0,  0,  0}}
#define SCRIPT_DIM_INIT_MASS                {{ 0,  1,  0,  0,  0,  0,  0}}
#define SCRIPT_DIM_INIT_CHARGE              {{ 0,  0,  1,  1,  0,  0,  0}}
#define SCRIPT_DIM_INIT_AREAL_DENSITY       {{-2,  0,  0,  0,  0,  0,  0}}
#define SCRIPT_DIM_INIT_DENSITY             {{-3,  1,  0,  0,  0,  0,  0}}
#define SCRIPT_DIM_INIT_NUMBER_DENSITY      {{-3,  0,  0,  0,  0,  0,  0}}

extern const script_dim script_dim_none;
extern const script_dim script_dim_energy;
extern const script_dim script_dim_angle;
extern const script_dim script_dim_solid_angle;
extern const script_dim script_dim_length;
extern const script_dim script_dim_time;
extern const script_dim script_dim_mass;
extern const script_dim script_dim_charge;
extern const script_dim script_dim_areal_density;
extern const script_dim script_dim_density;
extern const script_dim script_dim_number_density;

int script_dim_equal(script_dim a, script_dim b);
int script_dim_is_none(script_dim d);
script_dim script_dim_mul(script_dim a, script_dim b);
script_dim script_dim_div(script_dim a, script_dim b);
int script_dim_product(script_dim a, script_dim b, int sign, script_dim *out); /* Checked a*b or a/b (sign -1), -1 if out of range */
int script_dim_pow(script_dim a, int n, script_dim *out);
const char *script_dim_name(script_dim d); /* NULL if unnamed */
void script_dim_to_string(script_dim d, char *buf, size_t n);

int script_unit_lookup(const char *name, size_t len, script_quantity *out); /* e.g. "keV" */
size_t script_unit_parse_expr(const char *s, script_quantity *out); /* Longest valid prefix, e.g. "keV/ns". Returns length. */
size_t script_unit_parse_scaled(const char *s, script_quantity *out, int *e10); /* Same, value of the unit is out->value * 10^e10 */
const char *script_quantity_parse_error_string(int error);
int script_quantity_parse(const char *s, script_quantity *out); /* "2 MeV", "5 m/m", "1/cm2", "3" */
size_t script_number_scan(const char *s, double *out); /* No sign, hex or inf. Returns length. */
size_t script_number_scan_e10(const char *s, int e10, double *out); /* Number times 10^e10, rounded once */
const char *script_unit_preferred(script_dim d, double *factor);
void script_quantity_format(script_quantity q, char *buf, size_t n);
void script_quantity_format_pm(script_quantity q, double dq, char *buf, size_t n); /* E.g. "32.62 +/- 0.24 tfu", uncertainty with two significant digits */
int script_quantity_in_unit(script_quantity q, const char *unit, double *out);
int script_quantity_format_pm_in(script_quantity q, double dq, const char *unit, char *buf, size_t n); /* In a given unit, also "%". -1: invalid unit, -2: wrong dimension */
void script_quantity_format_exact(script_quantity q, char *buf, size_t n); /* Parses back to the same value, e.g. "3.2e-13kg*m^2*s^-2" */

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_UNITS_H
