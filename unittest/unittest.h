/*
    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2027 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Checks of the unit tests: each test program includes this once and returns unittest_result() from main().
 */
#ifndef JABS_UNITTEST_H
#define JABS_UNITTEST_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int unittest_pass = 0;
static int unittest_fail = 0;

#define CHECK(cond) do { if(cond) { unittest_pass++; } else { unittest_fail++; fprintf(stderr, "%s:%i: CHECK failed: %s\n", __FILE__, __LINE__, #cond); } } while(0)
#define CHECK_NEAR(a, b, tol) do { double _a = (a), _b = (b); if(fabs(_a - _b) <= (tol)) { unittest_pass++; } else { unittest_fail++; fprintf(stderr, "%s:%i: CHECK_NEAR failed: %s = %.15g, expected %.15g\n", __FILE__, __LINE__, #a, _a, _b); } } while(0)
#define CHECK_CLOSE(a, b) do { double _a = (a), _b = (b); if(fabs(_a - _b) <= 1e-9 * fabs(_b) + 1e-300) { unittest_pass++; } else { unittest_fail++; fprintf(stderr, "%s:%i: CHECK_CLOSE failed: %s = %.15g, expected %.15g\n", __FILE__, __LINE__, #a, _a, _b); } } while(0)
#define CHECK_STR(a, b) do { const char *_a = (a), *_b = (b); if(_a && _b && strcmp(_a, _b) == 0) { unittest_pass++; } else { unittest_fail++; fprintf(stderr, "%s:%i: CHECK_STR failed: %s = \"%s\", expected \"%s\"\n", __FILE__, __LINE__, #a, _a ? _a : "(null)", _b ? _b : "(null)"); } } while(0)

static inline int unittest_result(void) {
    fprintf(stderr, "%i checks passed, %i failed.\n", unittest_pass, unittest_fail);
    return unittest_fail ? EXIT_FAILURE : EXIT_SUCCESS;
}

#endif // JABS_UNITTEST_H
