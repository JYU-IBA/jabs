/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include "units.h"

const script_dim script_dim_none = SCRIPT_DIM_INIT_NONE;
const script_dim script_dim_energy = SCRIPT_DIM_INIT_ENERGY;
const script_dim script_dim_angle = SCRIPT_DIM_INIT_ANGLE;
const script_dim script_dim_solid_angle = SCRIPT_DIM_INIT_SOLID_ANGLE;
const script_dim script_dim_length = SCRIPT_DIM_INIT_LENGTH;
const script_dim script_dim_time = SCRIPT_DIM_INIT_TIME;
const script_dim script_dim_mass = SCRIPT_DIM_INIT_MASS;
const script_dim script_dim_charge = SCRIPT_DIM_INIT_CHARGE;
const script_dim script_dim_areal_density = SCRIPT_DIM_INIT_AREAL_DENSITY;
const script_dim script_dim_density = SCRIPT_DIM_INIT_DENSITY;
const script_dim script_dim_number_density = SCRIPT_DIM_INIT_NUMBER_DENSITY;

#define UNIT_PI 3.14159265358979323846
#define UNIT_E 1.602176634e-19 /* Elementary charge, C */
#define UNIT_U 1.66053906660e-27 /* Atomic mass unit, kg */

typedef struct {
    const char *name;
    double factor;
    int e10; /* Powers of ten are kept apart, so that e.g. g/cm3 is exactly 1000 */
    script_dim dim;
    int prefixable;
} unit_def;

/*                                                  L   M   T   I   K  mol rad */
static const unit_def units[] = {
    {"m",         1.0,                 0, {{ 1,  0,  0,  0,  0,  0,  0}}, 1},
    {"g",         1.0,                -3, {{ 0,  1,  0,  0,  0,  0,  0}}, 1},
    {"s",         1.0,                 0, {{ 0,  0,  1,  0,  0,  0,  0}}, 1},
    {"A",         1.0,                 0, {{ 0,  0,  0,  1,  0,  0,  0}}, 1},
    {"K",         1.0,                 0, {{ 0,  0,  0,  0,  1,  0,  0}}, 1},
    {"mol",       1.0,                 0, {{ 0,  0,  0,  0,  0,  1,  0}}, 1},
    {"rad",       1.0,                 0, {{ 0,  0,  0,  0,  0,  0,  1}}, 1},
    {"sr",        1.0,                 0, {{ 0,  0,  0,  0,  0,  0,  2}}, 1},
    {"deg",       UNIT_PI / 180.0,     0, {{ 0,  0,  0,  0,  0,  0,  1}}, 0},
    {"Hz",        1.0,                 0, {{ 0,  0, -1,  0,  0,  0,  0}}, 1},
    {"N",         1.0,                 0, {{ 1,  1, -2,  0,  0,  0,  0}}, 1},
    {"J",         1.0,                 0, {{ 2,  1, -2,  0,  0,  0,  0}}, 1},
    {"W",         1.0,                 0, {{ 2,  1, -3,  0,  0,  0,  0}}, 1},
    {"eV",        UNIT_E,              0, {{ 2,  1, -2,  0,  0,  0,  0}}, 1},
    {"C",         1.0,                 0, {{ 0,  0,  1,  1,  0,  0,  0}}, 1},
    {"e",         UNIT_E,              0, {{ 0,  0,  1,  1,  0,  0,  0}}, 0},
    {"V",         1.0,                 0, {{ 2,  1, -3, -1,  0,  0,  0}}, 1},
    {"T",         1.0,                 0, {{ 0,  1, -2, -1,  0,  0,  0}}, 0},
    {"G",         1.0,                -4, {{ 0,  1, -2, -1,  0,  0,  0}}, 0},
    {"u",         UNIT_U,              0, {{ 0,  1,  0,  0,  0,  0,  0}}, 0},
    {"amu",       UNIT_U,              0, {{ 0,  1,  0,  0,  0,  0,  0}}, 0},
    {"Da",        UNIT_U,              0, {{ 0,  1,  0,  0,  0,  0,  0}}, 1},
    {"min",       60.0,                0, {{ 0,  0,  1,  0,  0,  0,  0}}, 0},
    {"Ang",       1.0,               -10, {{ 1,  0,  0,  0,  0,  0,  0}}, 0},
    {"\xC3\x85",  1.0,               -10, {{ 1,  0,  0,  0,  0,  0,  0}}, 0}, /* Å */
    {"b",         1.0,               -28, {{ 2,  0,  0,  0,  0,  0,  0}}, 1},
    {"barn",      1.0,               -28, {{ 2,  0,  0,  0,  0,  0,  0}}, 1},
    {"tfu",       1.0,                19, {{-2,  0,  0,  0,  0,  0,  0}}, 0}, /* 1e15 at./cm2 */
    {"at",        1.0,                 0, {{ 0,  0,  0,  0,  0,  0,  0}}, 0},
    {"atom",      1.0,                 0, {{ 0,  0,  0,  0,  0,  0,  0}}, 0},
    {"atoms",     1.0,                 0, {{ 0,  0,  0,  0,  0,  0,  0}}, 0},
    {NULL, 0.0, 0, SCRIPT_DIM_INIT_NONE, 0}
};

typedef struct {
    const char *name;
    int e10;
} unit_prefix;

static const unit_prefix prefixes[] = {
    {"da", 1}, /* Must be tested first */
    {"Y", 24}, {"Z", 21}, {"E", 18}, {"P", 15}, {"T", 12}, {"G", 9}, {"M", 6}, {"k", 3}, {"h", 2},
    {"d", -1}, {"c", -2}, {"m", -3}, {"u", -6}, {"\xC2\xB5", -6}, {"n", -9}, {"p", -12}, {"f", -15},
    {"a", -18}, {"z", -21}, {"y", -24},
    {NULL, 0}
};

typedef struct {
    double m;
    int e10;
    script_dim dim;
} unit_factor;

static double pow10_exact(int e) { /* Correctly rounded */
    char buf[16];
    snprintf(buf, sizeof(buf), "1e%d", e);
    return strtod(buf, NULL);
}

typedef struct {
    script_dim dim;
    const char *name;
    const char *unit; /* Preferred unit for display, can be NULL */
    double factor;
} dim_info;

static const dim_info dims[] = {
    {SCRIPT_DIM_INIT_NONE,           "dimensionless",       NULL,     1.0},
    {SCRIPT_DIM_INIT_ENERGY,         "energy",              "keV",    1e3 * UNIT_E},
    {SCRIPT_DIM_INIT_ANGLE,          "angle",               "deg",    UNIT_PI / 180.0},
    {SCRIPT_DIM_INIT_SOLID_ANGLE,    "solid angle",         "msr",    1e-3},
    {SCRIPT_DIM_INIT_LENGTH,         "length",              "mm",     1e-3},
    {SCRIPT_DIM_INIT_TIME,           "time",                "ns",     1e-9},
    {SCRIPT_DIM_INIT_MASS,           "mass",                "u",      UNIT_U},
    {SCRIPT_DIM_INIT_CHARGE,         "charge",              "uC",     1e-6},
    {SCRIPT_DIM_INIT_AREAL_DENSITY,  "areal density",       "tfu",    1e19},
    {SCRIPT_DIM_INIT_DENSITY,        "density",             "g/cm3",  1e3},
    {SCRIPT_DIM_INIT_NUMBER_DENSITY, "number density",      "at/cm3", 1e6},
    {{{ 0,  0,  0,  1,  0,  0,  0}}, "current",             "nA",     1e-9},
    {{{ 0,  0,  0,  0,  1,  0,  0}}, "temperature",         "K",      1.0},
    {{{ 2,  0,  0,  0,  0,  0,  0}}, "area",                NULL,     1.0},
    {{{ 3,  0,  0,  0,  0,  0,  0}}, "volume",              NULL,     1.0},
    {{{ 0,  0, -1,  0,  0,  0,  0}}, "frequency",           NULL,     1.0},
    {{{ 1,  0, -1,  0,  0,  0,  0}}, "velocity",            NULL,     1.0},
    {{{ 2,  1, -3, -1,  0,  0,  0}}, "voltage",             "V",      1.0},
    {{{ 0,  1, -2, -1,  0,  0,  0}}, "magnetic field",      "T",      1.0},
    {{{ 2,  1, -2,  0,  0,  0, -1}}, "energy per angle",    NULL,     1.0},
    {{{ 4,  1, -2,  0,  0,  0,  0}}, "stopping cross section", "eV/tfu", UNIT_E / 1e19},
    {{{ 1,  1, -2,  0,  0,  0,  0}}, "force",               NULL,     1.0},
    {{{ 2,  0,  0,  0,  0,  0, -2}}, "differential cross section", "mb/sr", 1e-31},
    {{{-2, -1,  2,  0,  0,  0,  0}}, "inverse energy",      "keV^-1", 1.0 / (1e3 * UNIT_E)},
    {{{ 4,  2, -4,  0,  0,  0,  0}}, "energy squared",      "keV^2",  (1e3 * UNIT_E) * (1e3 * UNIT_E)}, /* Covariances */
    {{{-4,  0,  0,  0,  0,  0,  0}}, "areal density squared", "tfu^2", 1e38},
    {SCRIPT_DIM_INIT_NONE, NULL, NULL, 0.0}
};

static const char *base_names[SCRIPT_DIM_N] = {"m", "kg", "s", "A", "K", "mol", "rad"};

int script_dim_equal(script_dim a, script_dim b) {
    for(int i = 0; i < SCRIPT_DIM_N; i++) {
        if(a.e[i] != b.e[i]) {
            return 0;
        }
    }
    return 1;
}

int script_dim_is_none(script_dim d) {
    return script_dim_equal(d, script_dim_none);
}

script_dim script_dim_mul(script_dim a, script_dim b) {
    script_dim out;
    for(int i = 0; i < SCRIPT_DIM_N; i++) {
        out.e[i] = (signed char)(a.e[i] + b.e[i]);
    }
    return out;
}

int script_dim_product(script_dim a, script_dim b, int sign, script_dim *out) { /* a*b (sign 1) or a/b (sign -1), -1 if an exponent is over 100 (as in script_dim_pow()) */
    for(int i = 0; i < SCRIPT_DIM_N; i++) {
        int e = a.e[i] + sign * b.e[i];
        if(e > 100 || e < -100) {
            return -1;
        }
        out->e[i] = (signed char)e;
    }
    return 0;
}

script_dim script_dim_div(script_dim a, script_dim b) {
    script_dim out;
    for(int i = 0; i < SCRIPT_DIM_N; i++) {
        out.e[i] = (signed char)(a.e[i] - b.e[i]);
    }
    return out;
}

int script_dim_pow(script_dim a, int n, script_dim *out) {
    for(int i = 0; i < SCRIPT_DIM_N; i++) {
        int e = a.e[i] * n;
        if(e > 100 || e < -100) {
            return -1;
        }
        out->e[i] = (signed char)e;
    }
    return 0;
}

static const dim_info *dim_info_find(script_dim d) {
    for(const dim_info *di = dims; di->name; di++) {
        if(script_dim_equal(d, di->dim)) {
            return di;
        }
    }
    return NULL;
}

const char *script_dim_name(script_dim d) {
    const dim_info *di = dim_info_find(d);
    return di ? di->name : NULL;
}

static void dim_to_si_string(script_dim d, char *buf, size_t n) {
    size_t pos = 0;
    buf[0] = '\0';
    for(int i = 0; i < SCRIPT_DIM_N && pos < n; i++) {
        if(d.e[i] == 0) {
            continue;
        }
        int w;
        if(d.e[i] == 1) {
            w = snprintf(buf + pos, n - pos, "%s%s", pos ? " " : "", base_names[i]);
        } else {
            w = snprintf(buf + pos, n - pos, "%s%s^%i", pos ? " " : "", base_names[i], d.e[i]);
        }
        if(w < 0) {
            return;
        }
        pos += (size_t)w;
    }
}

void script_dim_to_string(script_dim d, char *buf, size_t n) {
    if(!buf || n == 0) {
        return;
    }
    const char *name = script_dim_name(d);
    if(name) {
        snprintf(buf, n, "%s", name);
        return;
    }
    dim_to_si_string(d, buf, n);
}

static int is_unit_char_start(const unsigned char *s) {
    if(isalpha(*s)) {
        return 1;
    }
    if(s[0] == 0xC2 && s[1] == 0xB5) { /* µ */
        return 2;
    }
    if(s[0] == 0xC3 && s[1] == 0x85) { /* Å */
        return 2;
    }
    return 0;
}

#define UNIT_BUCKETS 128 /* Power of two */
#define UNITS_MAX 256

static unsigned int unit_hash(const char *name, size_t len) { /* FNV-1a */
    unsigned int h = 2166136261u;
    for(size_t i = 0; i < len; i++) {
        h = (h ^ (unsigned char)name[i]) * 16777619u;
    }
    return h;
}

static const unit_def *unit_find_exact(const char *name, size_t len) {
    static short head[UNIT_BUCKETS]; /* Index + 1 of the first unit in a bucket, 0: none */
    static short next[UNITS_MAX];
    static unsigned int hashes[UNITS_MAX];
    static size_t lens[UNITS_MAX];
    static int ready = 0;
    if(!ready) { /* Once, the table is constant */
        for(int i = 0; units[i].name && i < UNITS_MAX; i++) {
            lens[i] = strlen(units[i].name);
            hashes[i] = unit_hash(units[i].name, lens[i]);
            unsigned int b = hashes[i] & (UNIT_BUCKETS - 1);
            if(!head[b]) { /* Earlier units first, as in a linear search */
                head[b] = (short)(i + 1);
            } else {
                int j = head[b] - 1;
                while(next[j]) {
                    j = next[j] - 1;
                }
                next[j] = (short)(i + 1);
            }
        }
        ready = 1;
    }
    unsigned int h = unit_hash(name, len);
    for(int k = head[h & (UNIT_BUCKETS - 1)]; k; k = next[k - 1]) {
        const unit_def *u = &units[k - 1];
        if(hashes[k - 1] == h && lens[k - 1] == len && memcmp(u->name, name, len) == 0) {
            return u;
        }
    }
    return NULL;
}

static int unit_lookup(const char *name, size_t len, unit_factor *out) {
    if(!name || len == 0) {
        return -1;
    }
    const unit_def *u = unit_find_exact(name, len);
    if(u) {
        *out = (unit_factor) {u->factor, u->e10, u->dim};
        return 0;
    }
    for(const unit_prefix *p = prefixes; p->name; p++) {
        size_t pl = strlen(p->name);
        if(len <= pl || strncmp(name, p->name, pl) != 0) {
            continue;
        }
        u = unit_find_exact(name + pl, len - pl);
        if(u && u->prefixable) {
            *out = (unit_factor) {u->factor, u->e10 + p->e10, u->dim};
            return 0;
        }
    }
    return -1;
}

int script_unit_lookup(const char *name, size_t len, script_quantity *out) {
    unit_factor f;
    if(unit_lookup(name, len, &f)) {
        return -1;
    }
    out->value = f.m * pow10_exact(f.e10);
    out->dim = f.dim;
    return 0;
}

static size_t unit_factor_parse(const char *s, unit_factor *out) { /* "cm2", "cm^-2" */
    const unsigned char *p = (const unsigned char *)s;
    size_t len = 0;
    int l;
    while((l = is_unit_char_start(p + len)) != 0) {
        len += (size_t)l;
    }
    if(len == 0) {
        return 0;
    }
    unit_factor q;
    if(unit_lookup(s, len, &q)) {
        return 0;
    }
    size_t consumed = len;
    int exponent = 1;
    if(s[consumed] == '^') {
        size_t i = consumed + 1;
        int sign = 1;
        if(s[i] == '-' || s[i] == '+') {
            sign = (s[i] == '-') ? -1 : 1;
            i++;
        }
        if(isdigit((unsigned char)s[i])) {
            exponent = 0;
            while(isdigit((unsigned char)s[i])) {
                exponent = exponent * 10 + (s[i] - '0');
                if(exponent > 99) {
                    return 0;
                }
                i++;
            }
            exponent *= sign;
            consumed = i;
        }
    } else if(isdigit((unsigned char)s[consumed])) {
        size_t i = consumed;
        exponent = 0;
        while(isdigit((unsigned char)s[i])) {
            exponent = exponent * 10 + (s[i] - '0');
            if(exponent > 99) {
                return 0;
            }
            i++;
        }
        if(isalpha((unsigned char)s[i]) || s[i] == '_') {
            return 0;
        }
        consumed = i;
    }
    if(isalnum((unsigned char)s[consumed]) || s[consumed] == '_') {
        return 0;
    }
    if(script_dim_pow(q.dim, exponent, &out->dim)) {
        return 0;
    }
    out->m = (exponent == 1) ? q.m : pow(q.m, exponent);
    out->e10 = q.e10 * exponent;
    return consumed;
}

size_t script_unit_parse_expr(const char *s, script_quantity *out) {
    int e10;
    size_t n = script_unit_parse_scaled(s, out, &e10);
    if(n) {
        out->value *= pow10_exact(e10);
    }
    return n;
}

size_t script_unit_parse_scaled(const char *s, script_quantity *out, int *e10) {
    if(!s || !out || !e10) {
        return 0;
    }
    unit_factor acc;
    size_t pos = unit_factor_parse(s, &acc);
    if(pos == 0) {
        return 0;
    }
    while(s[pos] == '/' || s[pos] == '*') {
        unit_factor f;
        size_t n = unit_factor_parse(s + pos + 1, &f);
        if(n == 0) {
            break;
        }
        if(s[pos] == '/') {
            acc.m /= f.m;
            acc.e10 -= f.e10;
            acc.dim = script_dim_div(acc.dim, f.dim);
        } else {
            acc.m *= f.m;
            acc.e10 += f.e10;
            acc.dim = script_dim_mul(acc.dim, f.dim);
        }
        pos += n + 1;
    }
    out->value = acc.m;
    *e10 = acc.e10;
    out->dim = acc.dim;
    return pos;
}

size_t script_number_scan(const char *s, double *out) {
    return script_number_scan_e10(s, 0, out);
}

size_t script_number_scan_e10(const char *s, int e10, double *out) {
    size_t i = 0;
    int digits = 0;
    while(isdigit((unsigned char)s[i])) {
        i++;
        digits++;
    }
    if(s[i] == '.') {
        i++;
        while(isdigit((unsigned char)s[i])) {
            i++;
            digits++;
        }
    }
    if(!digits) {
        return 0;
    }
    size_t mantissa = i;
    long exponent = 0;
    if(s[i] == 'e' || s[i] == 'E') {
        size_t j = i + 1;
        if(s[j] == '+' || s[j] == '-') {
            j++;
        }
        if(isdigit((unsigned char)s[j])) {
            exponent = strtol(s + i + 1, NULL, 10);
            while(isdigit((unsigned char)s[j])) {
                j++;
            }
            i = j;
        }
    }
    if(out && e10 == 0) {
        char *end;
        double d = strtod(s, &end);
        if(end == s + i) {
            *out = d;
            return i;
        }
    }
    if(out) {
        char buf[96];
        if(mantissa >= 64) {
            return 0;
        }
        memcpy(buf, s, mantissa);
        snprintf(buf + mantissa, sizeof(buf) - mantissa, "e%ld", exponent + e10); /* One rounding, e.g. 2.5MeV == 2500keV */
        *out = strtod(buf, NULL);
    }
    return i;
}

const char *script_quantity_parse_error_string(int error) {
    switch(error) {
        case 0:
            return "success";
        case -1:
            return "not a number";
        case -2:
            return "unknown unit";
        case -3:
            return "unexpected characters after value";
        default:
            break;
    }
    return "unknown error";
}

int script_quantity_parse(const char *s, script_quantity *out) {
    if(!s || !out) {
        return -1;
    }
    while(isspace((unsigned char)*s)) {
        s++;
    }
    double sign = 1.0;
    if(*s == '-' || *s == '+') {
        sign = (*s == '-') ? -1.0 : 1.0;
        s++;
    }
    const char *num = s;
    double value;
    size_t n = script_number_scan(s, &value);
    if(n == 0) {
        return -1;
    }
    s += n;
    script_quantity q = {.value = sign * value, .dim = script_dim_none};
    while(isspace((unsigned char)*s)) {
        s++;
    }
    if(*s) {
        int invert = 0;
        if(*s == '/') { /* e.g. "1/cm2" */
            invert = 1;
            s++;
        }
        script_quantity u;
        int e10;
        n = script_unit_parse_scaled(s, &u, &e10);
        if(n == 0) {
            return (invert || is_unit_char_start((const unsigned char *)s)) ? -2 : -3;
        }
        s += n;
        script_number_scan_e10(num, invert ? -e10 : e10, &value);
        if(invert) {
            q.value = sign * value / u.value;
            q.dim = script_dim_div(q.dim, u.dim);
        } else {
            q.value = sign * value * u.value;
            q.dim = u.dim;
        }
        while(isspace((unsigned char)*s)) {
            s++;
        }
        if(*s) {
            return is_unit_char_start((const unsigned char *)s) ? -2 : -3;
        }
    }
    *out = q;
    return 0;
}

const char *script_unit_preferred(script_dim d, double *factor) {
    const dim_info *di = dim_info_find(d);
    if(!di || !di->unit) {
        return NULL;
    }
    if(factor) {
        *factor = di->factor;
    }
    return di->unit;
}

static void format_pm(double v, double d, const char *unit, char *buf, size_t n) {
    const char *sp = unit ? " " : "";
    unit = unit ? unit : "";
    d = fabs(d);
    if(!(d > 0.0) || !isfinite(d) || !isfinite(v)) {
        snprintf(buf, n, "%g +/- %g%s%s", v, d, sp, unit);
        return;
    }
    double ref = fabs(v) > d ? fabs(v) : d;
    int e10 = (int)floor(log10(ref));
    if(e10 > 5 || e10 < -3) { /* Common exponent, e.g. (2.0661 +/- 0.0063)e13 */
        v /= pow(10.0, e10);
        d /= pow(10.0, e10);
    } else {
        e10 = 0;
    }
    int dec = 1 - (int)floor(log10(d)); /* Two significant digits in the uncertainty */
    if(dec < 0) {
        double r = pow(10.0, -dec);
        v = round(v / r) * r;
        d = round(d / r) * r;
        dec = 0;
    }
    if(e10) {
        snprintf(buf, n, "(%.*f +/- %.*f)e%d%s%s", dec, v, dec, d, e10, sp, unit);
    } else {
        snprintf(buf, n, "%.*f +/- %.*f%s%s", dec, v, dec, d, sp, unit);
    }
}

void script_quantity_format_pm(script_quantity q, double dq, char *buf, size_t n) {
    double factor = 1.0;
    const char *unit = script_unit_preferred(q.dim, &factor);
    char si[64] = "";
    if(!unit && !script_dim_is_none(q.dim)) {
        dim_to_si_string(q.dim, si, sizeof(si));
        unit = si;
        factor = 1.0;
    }
    format_pm(q.value / factor, dq / factor, unit, buf, n);
}

int script_quantity_format_pm_in(script_quantity q, double dq, const char *unit, char *buf, size_t n) {
    while(isspace((unsigned char)*unit)) {
        unit++;
    }
    if(strcmp(unit, "%") == 0) {
        if(!script_dim_is_none(q.dim)) {
            return -2;
        }
        format_pm(100.0 * q.value, 100.0 * dq, "%", buf, n);
        return 0;
    }
    double v, d;
    script_quantity dq_q = {.value = dq, .dim = q.dim};
    int r = script_quantity_in_unit(q, unit, &v);
    if(r || script_quantity_in_unit(dq_q, unit, &d)) {
        return r ? r : -1;
    }
    format_pm(v, d, *unit ? unit : NULL, buf, n);
    return 0;
}

void script_quantity_format(script_quantity q, char *buf, size_t n) {
    if(!buf || n == 0) {
        return;
    }
    if(script_dim_is_none(q.dim)) {
        snprintf(buf, n, "%g", q.value);
        return;
    }
    double factor;
    const char *unit = script_unit_preferred(q.dim, &factor);
    if(unit) {
        snprintf(buf, n, "%g %s", q.value / factor, unit);
        return;
    }
    char dimstr[64];
    dim_to_si_string(q.dim, dimstr, sizeof(dimstr));
    snprintf(buf, n, "%g %s", q.value, dimstr);
}

int script_quantity_in_unit(script_quantity q, const char *unit, double *out) {
    if(!unit || !out) {
        return -1;
    }
    while(isspace((unsigned char)*unit)) {
        unit++;
    }
    script_quantity u;
    int e10 = 0;
    if(*unit == '\0') { /* Empty unit means dimensionless */
        u.value = 1.0;
        u.dim = script_dim_none;
    } else {
        size_t n = script_unit_parse_scaled(unit, &u, &e10);
        if(n == 0 || unit[n] != '\0') {
            return -1;
        }
    }
    if(!script_dim_equal(q.dim, u.dim)) {
        return -2;
    }
    *out = q.value / u.value;
    *out = e10 >= 0 ? *out / pow10_exact(e10) : *out * pow10_exact(-e10); /* Exact powers of ten (up to 1e22) */
    return 0;
}

void script_quantity_format_exact(script_quantity q, char *buf, size_t n) {
    int len = snprintf(buf, n, "%.17g", q.value);
    int first = 1;
    for(int i = 0; i < SCRIPT_DIM_N && len >= 0 && (size_t)len < n; i++) {
        if(q.dim.e[i] == 0) {
            continue;
        }
        len += snprintf(buf + len, n - (size_t)len, "%s%s", first ? "" : "*", base_names[i]);
        if(q.dim.e[i] != 1 && (size_t)len < n) {
            len += snprintf(buf + len, n - (size_t)len, "^%i", q.dim.e[i]);
        }
        first = 0;
    }
}
