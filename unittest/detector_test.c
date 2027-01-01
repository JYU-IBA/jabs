/*
    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Detector checks: resolution, resolution slope and calibrations, also those of an element.
 */

#include <stdio.h>
#include <stdlib.h>
#include <jibal.h>
#include "detector.h"
#include "calibration.h"
#include "defaults.h"

static int fails = 0;

#define CHECK(cond) do { if(!(cond)) { fprintf(stderr, "%s:%i: check failed: %s\n", __FILE__, __LINE__, #cond); fails++; } } while(0)

int main(void) {
    const size_t n = 1000;
    jibal_config jc = {0};
    jc.Z_max = 92;
    detector *det = detector_default(NULL);
    CHECK(det != NULL);
    CHECK(detector_sanity_check(det) == 0);
    CHECK(detector_calibrations_check(det, n) == 0);

    calibration *c = det->calibration;
    const double reso = c->resolution;
    calibration_set_param(c, CALIBRATION_PARAM_RESOLUTION, 0.0);
    CHECK(detector_sanity_check(det) != 0);
    calibration_set_param(c, CALIBRATION_PARAM_RESOLUTION, reso);
    calibration_set_param(c, CALIBRATION_PARAM_RESOLUTION_SLOPE, -1.0 * C_KEV);
    CHECK(detector_sanity_check(det) != 0);
    calibration_set_param(c, CALIBRATION_PARAM_RESOLUTION_SLOPE, 0.0);
    CHECK(detector_sanity_check(det) == 0);

    calibration *cZ = calibration_init_linear(); /* Of hydrogen */
    calibration_copy_params(cZ, det->calibration);
    CHECK(detector_set_calibration_Z(&jc, det, cZ, 1) == 0);
    CHECK(detector_sanity_check(det) == 0);
    CHECK(detector_calibrations_check(det, n) == 0);
    calibration_set_param(cZ, CALIBRATION_PARAM_RESOLUTION, 0.0);
    CHECK(detector_sanity_check(det) != 0);
    calibration_set_param(cZ, CALIBRATION_PARAM_RESOLUTION, reso);
    calibration_set_param(cZ, CALIBRATION_PARAM_RESOLUTION_SLOPE, -1.0 * C_KEV);
    CHECK(detector_sanity_check(det) != 0);
    calibration_set_param(cZ, CALIBRATION_PARAM_RESOLUTION_SLOPE, 0.0);
    calibration_set_param(cZ, CALIBRATION_PARAM_SLOPE, -1.0 * C_KEV);
    CHECK(detector_sanity_check(det) == 0);
    CHECK(detector_calibrations_check(det, n) != 0);
    calibration_set_param(cZ, CALIBRATION_PARAM_SLOPE, 1.0 * C_KEV);
    CHECK(detector_calibrations_check(det, n) == 0);

    det->type = DETECTOR_TOF;
    det->length = 0.5 * C_MM;
    CHECK(detector_sanity_check(det) != 0);
    det->length = 500.0 * C_MM;
    CHECK(detector_sanity_check(det) == 0);

    detector_free(det);
    fprintf(stderr, "%i failures.\n", fails);
    return fails ? EXIT_FAILURE : EXIT_SUCCESS;
}
