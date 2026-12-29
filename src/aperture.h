/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_APERTURE_H
#define JABS_APERTURE_H

#include <jibal.h>
#include "script_argdef.h"
struct script_interp;

#ifdef __cplusplus
extern "C" {
#endif
typedef enum {
    APERTURE_NONE = 0,
    APERTURE_CIRCLE = 1,
    APERTURE_SQUARE = 2,
    APERTURE_ELLIPSE = 3,
    APERTURE_RECTANGLE = 4
} aperture_type;

static const jibal_option aperture_option[] = {
        {JIBAL_OPTION_STR_NONE, APERTURE_NONE},
        {"circle", APERTURE_CIRCLE},
        {"square", APERTURE_SQUARE},
        {"ellipse", APERTURE_ELLIPSE},
        {"rectangle", APERTURE_RECTANGLE},
        {NULL, 0}
};

typedef struct aperture {
    aperture_type type;
    double width;
    double height;
} aperture;

const char *aperture_name(const aperture *a);
aperture *aperture_default(void);
aperture *aperture_clone(const aperture *a_orig);
void aperture_free(aperture *a);
double aperture_width_shape_product(const aperture *a, char direction);
extern const script_argdef aperture_spec[]; /* E.g. "circle diameter 5mm" */
aperture *aperture_set_from_argvals(aperture *a, const script_argval *v, size_t n); /* Values bound to aperture_spec, a can be NULL */
aperture *aperture_from_string(const jibal *jibal, const char *str);
char *aperture_to_string(const aperture *a);
#ifdef __cplusplus
}
#endif
#endif // JABS_APERTURE_H
