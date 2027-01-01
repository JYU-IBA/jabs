#define _GNU_SOURCE /* asprintf on Linux */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include <jibal_config.h>

#include "jabs_debug.h"
#include "generic.h"
#include "defaults.h"
#include "detector.h"
#include "message.h"
#include "rotate.h"
#include "win_compat.h"

extern inline double detector_calibrated(const detector *det, int Z, size_t ch);

calibration *detector_get_calibration(const detector *det, int Z) {
    assert(det != NULL && Z >= JIBAL_ANY_Z);
    if(Z == JIBAL_ANY_Z || Z > det->cal_Z_max) {
        DEBUGVERBOSEMSG("Z = %i is either any Z (-1) or larger than %i. Returning default calibration (%p)", Z, det->cal_Z_max, (void *)det->calibration);
        return det->calibration;
    } else if(det->calibration_Z[Z]) {
        DEBUGVERBOSEMSG("There is a Z-specific calibration (%p)", (void *)det->calibration_Z[Z]);
        return det->calibration_Z[Z];
    } else {
        DEBUGVERBOSEMSG("There is a table of Z-specific calibrations, but nothing in there for Z = %i. Returning default calibration (%p)", Z, (void *)det->calibration);
        return det->calibration; /* Fallback */
    }
}

int detector_set_calibration_Z(const jibal_config *jibal_config, detector *det, calibration *cal, int Z) {
    if(!det || !cal)
        return EXIT_FAILURE;
    if(Z == JIBAL_ANY_Z) {
        calibration_free(det->calibration);
        det->calibration = cal;
        return EXIT_SUCCESS;
    }
    if(Z < 1) {
        return EXIT_FAILURE;
    }
    if(Z > jibal_config->Z_max) { /* This is not strictly necessary, but makes things easier later on. */
        return EXIT_FAILURE;
    }
    if(Z > det->cal_Z_max) {
        if(detector_calibration_Z_allocate(det, Z)) {
            return EXIT_FAILURE;
        }
    }
    calibration_free(det->calibration_Z[Z]);
    det->calibration_Z[Z] = cal;
    DEBUGMSG("Calibration initialized (Z = %i) with this: %p.", Z, (void *)cal);
    return EXIT_SUCCESS;
}

int detector_calibration_Z_allocate(detector *det, int Z_max) {
    calibration **calib_old = det->calibration_Z;
    assert(det->cal_Z_max > 0 || det->calibration_Z  == NULL);
    det->calibration_Z = realloc(calib_old, sizeof(calibration *) * (Z_max + 1));
    if(!det->calibration_Z) {
        DEBUGSTR("Allocation failure for det->calibration_Z.");
        return -1;
    }
    for(int i = (int) det->cal_Z_max + 1; i <= Z_max; i++) { /* Growth, initialize to NULL */
        det->calibration_Z[i] = NULL;
    }
    det->cal_Z_max = Z_max;
    DEBUGMSG("More space allocated for detector = %p calibrations. Z_max = %i.", (void *) det, det->cal_Z_max);
    return 0;
}

const char *detector_type_name(const detector *det) {
    return detector_option[det->type].s;
}

int detector_calibrations_check(const detector *det, size_t n_channels) {
    for(int Z = JIBAL_ANY_Z; Z <= (int)det->cal_Z_max; Z++) {
        const calibration *c = detector_get_calibration(det, Z);
        if(!c || (Z != JIBAL_ANY_Z && c == det->calibration)) {
            continue;
        }
        if(calibration_is_monotonically_increasing(c, n_channels) == FALSE) {
            char which[32] = "";
            if(Z != JIBAL_ANY_Z) {
                snprintf(which, sizeof(which), " of Z = %i", Z);
            }
            jabs_message(MSG_ERROR, "Detector calibration%s does not increase monotonically over %zu channels (slope %g keV/ch).\n", which, n_channels, calibration_get_param(c, CALIBRATION_PARAM_SLOPE) / C_KEV);
            return -1;
        }
    }
    return 0;
}

int detector_sanity_check(const detector *det) {
    if(!det) {
        jabs_message(MSG_ERROR, "No detector!\n");
        return -1;
    }
    for(int Z = JIBAL_ANY_Z; Z <= (int)det->cal_Z_max; Z++) {
        const calibration *c = detector_get_calibration(det, Z);
        if(!c || (Z != JIBAL_ANY_Z && c == det->calibration)) {
            continue;
        }
        char which[32] = "";
        if(Z != JIBAL_ANY_Z) {
            snprintf(which, sizeof(which), " of Z = %i", Z);
        }
        const double unit = detector_param_unit_factor(det);
        if(!isfinite(c->resolution) || c->resolution <= 0.0) {
            jabs_message(MSG_ERROR, "Detector resolution%s (%g%s) must be positive.\n", which, c->resolution / unit, detector_param_unit(det));
            return -1;
        }
        if(!isfinite(c->resolution_slope) || c->resolution_slope < 0.0) {
            jabs_message(MSG_ERROR, "Detector resolution slope%s (%g%s) can not be negative.\n", which, c->resolution_slope / unit, detector_param_unit(det));
            return -1;
        }
    }
    if(det->pileup_rise < 0.0 || det->pileup_flat < 0.0 || det->pileup_shaping < 0.0 || det->pileup_conversion_delay < 0.0 || det->pileup_pair_resolution < 0.0 || det->live_time < 0.0 || det->real_time < 0.0) {
        jabs_message(MSG_ERROR, "Pile-up times (rise %g s, flat top %g s, shaping %g s, conversion delay %g s, pair resolution %g s), live time (%g s) and real time (%g s) can not be negative.\n", det->pileup_rise, det->pileup_flat, det->pileup_shaping, det->pileup_conversion_delay, det->pileup_pair_resolution, det->live_time, det->real_time);
        return -1;
    }
    if(det->real_time > 0.0 && det->live_time > det->real_time) {
        jabs_message(MSG_ERROR, "Live time (%g s) is longer than real time (%g s).\n", det->live_time, det->real_time);
        return -1;
    }
    if(tail_params_sanity_check(&det->tail)) {
        return -1;
    }
    if(det->pileup_order < 1 || det->pileup_order > PILEUP_GAUSSIAN_ORDER_MAX) {
        jabs_message(MSG_ERROR, "Pile-up pulse shape order (%zu) must be from 1 to %i.\n", det->pileup_order, PILEUP_GAUSSIAN_ORDER_MAX);
        return -1;
    }
    if(det->type == DETECTOR_TOF && det->length < 1 * C_MM) {
        jabs_message(MSG_ERROR, "ToF length (%g mm) must be at least 1 mm.\n", det->length/C_MM);
        return -1;
    }
    return 0;
}

detector *detector_default(detector *det) {
    if(!det) {
        det = malloc(sizeof(detector));
    } else {
        calibration_free(det->calibration);
    }
    det->name = NULL; /* When added, default name is given */
    det->type = DETECTOR_ENERGY;
    det->theta = DETECTOR_THETA_DEFAULT;
    det->phi = DETECTOR_PHI_DEFAULT;
    det->solid = DETECTOR_SOLID_DEFAULT;
    det->aperture = NULL;
    det->distance = DETECTOR_DISTANCE_DEFAULT;
    det->length = DETECTOR_LENGTH_DEFAULT;
    det->column = 1; /* This implies default file format has channel numbers. Values are in the second column (number 1). */
    det->channels = CHANNELS_MAX_DEFAULT;
    det->compress = 1;
    det->foil = NULL;
    det->foil_sm = NULL;
    det->calibration = calibration_init_linear();
    det->cal_Z_max = -1;
    det->calibration_Z = NULL;
    det->pileup_shaper = PILEUP_SHAPER_NONE;
    det->pileup_rise = 0.0;
    det->pileup_flat = 0.0;
    det->pileup_shaping = 0.0;
    det->pileup_order = PILEUP_GAUSSIAN_ORDER_DEFAULT;
    det->pileup_tail = PILEUP_TAIL_FIRST;
    det->pileup_conversion_delay = 0.0;
    det->pileup_pair_resolution = 0.0;
    det->pileup_reject = TRUE;
    det->tail.fraction = 0.0;
    det->tail.length = 0.0;
    det->tail.flat = 0.0;
    det->live_time = 0.0;
    det->real_time = 0.0;
    calibration_set_param(det->calibration, CALIBRATION_PARAM_SLOPE, ENERGY_SLOPE_DEFAULT);
    calibration_set_param(det->calibration, CALIBRATION_PARAM_RESOLUTION, DETECTOR_RESOLUTION_DEFAULT);
    calibration_set_param(det->calibration, CALIBRATION_PARAM_RESOLUTION_SLOPE, 0.0);
    return det;
}

void detector_free(detector *det) {
    if(!det)
        return;
    sample_model_free(det->foil_sm);
    sample_free(det->foil);
    aperture_free(det->aperture);
    detector_calibrations_free(det);
    free(det->name);
    free(det);
}

void detector_calibrations_free(detector *det) {
    if(det->calibration_Z) {
        for(int Z = 0;  Z <= det->cal_Z_max; Z++) {
            if(det->calibration_Z[Z] != det->calibration) {
                calibration_free(det->calibration_Z[Z]);
            }
        }
        free(det->calibration_Z);
        det->calibration_Z = NULL;
    }
    calibration_free(det->calibration);
    det->calibration = NULL;
    det->cal_Z_max = -1;
}

int detector_print(const jibal *jibal, const detector *det) {
    if(!det) {
        DEBUGSTR("Tried to print detector that does not exist.\n");
        return EXIT_FAILURE;
    }
    jabs_message(MSG_INFO, "name = %s\n", det->name);
    jabs_message(MSG_INFO, "type = %s\n", detector_type_name(det));
    char *calib_str = calibration_to_string(det->calibration);
    jabs_message(MSG_INFO, "calibration = %s\n", calib_str);
    free(calib_str);
    char *reso_str = detector_resolution_to_string(det, JIBAL_ANY_Z);
    jabs_message(MSG_INFO, "resolution = %s\n", reso_str);
    free(reso_str);

    for(int Z = 0; Z <= (int)det->cal_Z_max; Z++) {
        const calibration *c = detector_get_calibration(det, Z);
        if(det->calibration == c || !c) /* Z calibration is same as default (fallback) or NULL (shouldn't happen) */
            continue;
        const char *elem_name = jibal_element_name(jibal->elements, Z);
        char *Z_calib_str = calibration_to_string(c);
        jabs_message(MSG_INFO, "calibration(%s) = %s\n", elem_name, Z_calib_str);
        free(Z_calib_str);
        char *Z_reso_str = detector_resolution_to_string(det, Z);
        jabs_message(MSG_INFO, "resolution(%s) = %s\n", elem_name, Z_reso_str);
        free(Z_reso_str);
    }
    if(det->type == DETECTOR_TOF) {
        jabs_message(MSG_INFO, "length = %g mm\n", det->length/C_MM);
    }
    jabs_message(MSG_INFO, "theta = %g deg\n", det->theta/C_DEG);
    jabs_message(MSG_INFO, "phi = %g deg\n", det->phi/C_DEG);
#if 0
    jabs_message(MSG_INFO, "angle from horizontal = %.3lf deg\n", detector_angle(det, 'x')/C_DEG);
    jabs_message(MSG_INFO, "angle from vertical = %.3lf deg\n", detector_angle(det, 'y')/C_DEG);
#endif

    jabs_message(MSG_INFO, "distance = %g mm\n", det->distance/C_MM);
    jabs_message(MSG_INFO, "solid = %g msr\n", det->solid/C_MSR);
    if(det->aperture) {
        char *s = aperture_to_string(det->aperture);
        jabs_message(MSG_INFO, "aperture = %s\n", s);
        free(s);
    }
    if(det->distance > 1.0*C_MM && det->aperture) {
        jabs_message(MSG_INFO, "solid angle (calculated) = %.4lf msr\n", detector_solid_angle_calc(det)/C_MSR);
    }
    jabs_message(MSG_INFO, "column = %zu\n", det->column);
    jabs_message(MSG_INFO, "channels = %zu\n", det->channels);
    if(det->foil) {
        char *foil_str = sample_model_to_string(det->foil_sm);
        if(foil_str) {
            jabs_message(MSG_INFO, "foil = %s\n", foil_str);
            free(foil_str);
        }
    }
    if(det->live_time > 0.0) {
        jabs_message(MSG_INFO, "live_time = %g s\n", det->live_time);
    }
    if(det->real_time > 0.0) {
        jabs_message(MSG_INFO, "real_time = %g s (dead time %.3lf %%)\n", det->real_time, 100.0 * (1.0 - det->live_time / det->real_time));
    }
    if(tail_params_active(&det->tail)) {
        jabs_message(MSG_INFO, "tail_fraction = %g\n", det->tail.fraction);
        jabs_message(MSG_INFO, "tail_length = %g keV\n", det->tail.length / C_KEV);
        jabs_message(MSG_INFO, "tail_flat = %g / keV\n", det->tail.flat * C_KEV);
        jabs_message(MSG_INFO, "tail counts are added to the simulated spectrum (not taken from the peaks)\n");
    }
    if(det->pileup_shaper != PILEUP_SHAPER_NONE) {
        jabs_message(MSG_INFO, "pileup_shaper = %s\n", jibal_option_get_string(pileup_shaper_option, det->pileup_shaper));
        if(det->pileup_shaper == PILEUP_SHAPER_TRAPEZOID) {
            jabs_message(MSG_INFO, "pileup_rise = %g us\n", det->pileup_rise / C_US);
            jabs_message(MSG_INFO, "pileup_flat = %g us\n", det->pileup_flat / C_US);
        } else if(det->pileup_shaper == PILEUP_SHAPER_GAUSSIAN) {
            jabs_message(MSG_INFO, "pileup_shaping = %g us (peaking time %g us)\n", det->pileup_shaping / C_US, PILEUP_GAUSSIAN_PEAKING_FACTOR * det->pileup_shaping / C_US);
            jabs_message(MSG_INFO, "pileup_order = %zu (CR-RC^%zu)\n", det->pileup_order, det->pileup_order);
            jabs_message(MSG_INFO, "pileup_conversion_delay = %g us\n", det->pileup_conversion_delay / C_US);
        }
        jabs_message(MSG_INFO, "pileup_tail = %s\n", jibal_option_get_string(pileup_tail_option, det->pileup_tail));
        jabs_message(MSG_INFO, "pileup_pair_resolution = %g us\n", det->pileup_pair_resolution / C_US);
        jabs_message(MSG_INFO, "pileup_reject = %s%s\n", det->pileup_reject ? "true" : "false", (det->pileup_reject && det->pileup_pair_resolution > 0.0) ? "" : " (no pile-up rejection)");
        if(!detector_pileup(det)) {
            jabs_message(MSG_INFO, "pile-up is not simulated (live_time and shaper times must be non-zero)\n");
        }
    }
    return EXIT_SUCCESS;
}

enum {
    DET_ARG_COLUMN = 300,
    DET_ARG_CHANNELS,
    DET_ARG_COMPRESS,
    DET_ARG_DISTANCE,
    DET_ARG_TYPE,
    DET_ARG_SLOPE,
    DET_ARG_OFFSET,
    DET_ARG_RESOLUTION,
    DET_ARG_RSLOPE,
    DET_ARG_SOLID,
    DET_ARG_THETA,
    DET_ARG_LENGTH,
    DET_ARG_BETA,
    DET_ARG_PHI,
    DET_ARG_NAME,
    DET_ARG_LIVE_TIME,
    DET_ARG_REAL_TIME,
    DET_ARG_PILEUP_SHAPER,
    DET_ARG_PILEUP_RISE,
    DET_ARG_PILEUP_SHAPING,
    DET_ARG_PILEUP_FLAT,
    DET_ARG_PILEUP_ORDER,
    DET_ARG_PILEUP_CONVERSION_DELAY,
    DET_ARG_PILEUP_TAIL,
    DET_ARG_PILEUP_PAIR_RESOLUTION,
    DET_ARG_PILEUP_REJECT,
    DET_ARG_TAIL_FRACTION,
    DET_ARG_TAIL_LENGTH,
    DET_ARG_TAIL_FLAT,
    DET_KEY_APERTURE,
    DET_KEY_FOIL,
    DET_KEY_CALIBRATION,
    DET_ARG_CALIB_Z,
    DET_KEY_CALIB_LINEAR,
    DET_ARG_CALIB_POLY_N,
    DET_ARG_CALIB_POLY_P,
    DET_ARG_CALIB_SLOPE,
    DET_ARG_CALIB_OFFSET,
    DET_ARG_CALIB_RESOLUTION,
    DET_ARG_CALIB_RSLOPE
};

#define DET_VALUE(name, t, i, u) static const script_argdef name[] = {{.type = t, .id = i, .unit = u}, {0}}
#define DET_OPTION(name, i, o) static const script_argdef name[] = {{.type = SCRIPT_ARGT_OPTION, .id = i, .options = o}, {0}}

DET_VALUE(det_column_args, SCRIPT_ARGT_SIZE, DET_ARG_COLUMN, 0);
DET_VALUE(det_channels_args, SCRIPT_ARGT_SIZE, DET_ARG_CHANNELS, 0);
DET_VALUE(det_compress_args, SCRIPT_ARGT_SIZE, DET_ARG_COMPRESS, 0);
DET_VALUE(det_distance_args, SCRIPT_ARGT_QUANTITY, DET_ARG_DISTANCE, JIBAL_UNIT_TYPE_DISTANCE);
DET_OPTION(det_type_args, DET_ARG_TYPE, detector_option);
DET_VALUE(det_slope_args, SCRIPT_ARGT_QUANTITY, DET_ARG_SLOPE, JIBAL_UNIT_TYPE_ENERGY);
DET_VALUE(det_offset_args, SCRIPT_ARGT_QUANTITY, DET_ARG_OFFSET, JIBAL_UNIT_TYPE_ENERGY);
DET_VALUE(det_resolution_args, SCRIPT_ARGT_QUANTITY, DET_ARG_RESOLUTION, 'r');
DET_VALUE(det_rslope_args, SCRIPT_ARGT_QUANTITY, DET_ARG_RSLOPE, JIBAL_UNIT_TYPE_ENERGY);
DET_VALUE(det_solid_args, SCRIPT_ARGT_QUANTITY, DET_ARG_SOLID, JIBAL_UNIT_TYPE_SOLID_ANGLE);
DET_VALUE(det_theta_args, SCRIPT_ARGT_QUANTITY, DET_ARG_THETA, JIBAL_UNIT_TYPE_ANGLE);
DET_VALUE(det_length_args, SCRIPT_ARGT_QUANTITY, DET_ARG_LENGTH, JIBAL_UNIT_TYPE_DISTANCE);
DET_VALUE(det_beta_args, SCRIPT_ARGT_QUANTITY, DET_ARG_BETA, JIBAL_UNIT_TYPE_ANGLE);
DET_VALUE(det_phi_args, SCRIPT_ARGT_QUANTITY, DET_ARG_PHI, JIBAL_UNIT_TYPE_ANGLE);
DET_VALUE(det_name_args, SCRIPT_ARGT_STRING, DET_ARG_NAME, 0);
DET_VALUE(det_live_time_args, SCRIPT_ARGT_QUANTITY, DET_ARG_LIVE_TIME, JIBAL_UNIT_TYPE_TIME);
DET_VALUE(det_real_time_args, SCRIPT_ARGT_QUANTITY, DET_ARG_REAL_TIME, JIBAL_UNIT_TYPE_TIME);
DET_OPTION(det_pileup_shaper_args, DET_ARG_PILEUP_SHAPER, pileup_shaper_option);
DET_VALUE(det_pileup_rise_args, SCRIPT_ARGT_QUANTITY, DET_ARG_PILEUP_RISE, JIBAL_UNIT_TYPE_TIME);
DET_VALUE(det_pileup_shaping_args, SCRIPT_ARGT_QUANTITY, DET_ARG_PILEUP_SHAPING, JIBAL_UNIT_TYPE_TIME);
DET_VALUE(det_pileup_flat_args, SCRIPT_ARGT_QUANTITY, DET_ARG_PILEUP_FLAT, JIBAL_UNIT_TYPE_TIME);
DET_VALUE(det_pileup_order_args, SCRIPT_ARGT_SIZE, DET_ARG_PILEUP_ORDER, 0);
DET_VALUE(det_pileup_conversion_delay_args, SCRIPT_ARGT_QUANTITY, DET_ARG_PILEUP_CONVERSION_DELAY, JIBAL_UNIT_TYPE_TIME);
DET_OPTION(det_pileup_tail_args, DET_ARG_PILEUP_TAIL, pileup_tail_option);
DET_VALUE(det_pileup_pair_resolution_args, SCRIPT_ARGT_QUANTITY, DET_ARG_PILEUP_PAIR_RESOLUTION, JIBAL_UNIT_TYPE_TIME);
DET_VALUE(det_pileup_reject_args, SCRIPT_ARGT_BOOL, DET_ARG_PILEUP_REJECT, 0);
DET_VALUE(det_tail_fraction_args, SCRIPT_ARGT_QUANTITY, DET_ARG_TAIL_FRACTION, '*');
DET_VALUE(det_tail_length_args, SCRIPT_ARGT_QUANTITY, DET_ARG_TAIL_LENGTH, JIBAL_UNIT_TYPE_ENERGY);
DET_VALUE(det_tail_flat_args, SCRIPT_ARGT_QUANTITY, DET_ARG_TAIL_FLAT, 'k');

DET_VALUE(calib_slope_args, SCRIPT_ARGT_QUANTITY, DET_ARG_CALIB_SLOPE, JIBAL_UNIT_TYPE_ENERGY);
DET_VALUE(calib_offset_args, SCRIPT_ARGT_QUANTITY, DET_ARG_CALIB_OFFSET, JIBAL_UNIT_TYPE_ENERGY);
DET_VALUE(calib_resolution_args, SCRIPT_ARGT_QUANTITY, DET_ARG_CALIB_RESOLUTION, 'r');
DET_VALUE(calib_rslope_args, SCRIPT_ARGT_QUANTITY, DET_ARG_CALIB_RSLOPE, JIBAL_UNIT_TYPE_ENERGY);

static const script_argdef calib_poly_args[] = {
        {.type = SCRIPT_ARGT_SIZE, .id = DET_ARG_CALIB_POLY_N, .name = "degree"},
        {.type = SCRIPT_ARGT_QUANTITY, .id = DET_ARG_CALIB_POLY_P, .name = "coefficient", .unit = JIBAL_UNIT_TYPE_ENERGY, .flags = SCRIPT_ARG_REPEAT},
        {0}
};

static const script_keydef calib_keys[] = {
        {.key = "linear", .id = DET_KEY_CALIB_LINEAR, .help = "Linear calibration (default)"},
        {.key = "poly", .args = calib_poly_args, .help = "Polynomial calibration of degree n with n + 1 coefficients, constant term first"},
        {.key = "slope", .args = calib_slope_args, .help = "Slope of a linear calibration"},
        {.key = "offset", .args = calib_offset_args, .help = "Offset of a linear calibration"},
        {.key = "resolution", .args = calib_resolution_args, .help = "Resolution (FWHM)"},
        {.key = "rslope", .args = calib_rslope_args, .help = "Resolution slope"},
        {0}
};

static const script_argdef det_calibration_args[] = {
        {.type = SCRIPT_ARGT_ELEMENT, .id = DET_ARG_CALIB_Z, .name = "element", .flags = SCRIPT_ARG_OPTIONAL},
        {.type = SCRIPT_ARGT_KEYED, .name = "calibration property", .flags = SCRIPT_ARG_PREFIX, .keys = calib_keys},
        {0}
};

const script_keydef detector_keys[] = {
        {.key = "aperture", .id = DET_KEY_APERTURE, .args = aperture_spec, .help = "Detector aperture"},
        {.key = "beta", .args = det_beta_args, .help = "Exit angle (angle of ion in sample), set manually"},
        {.key = "calibration", .id = DET_KEY_CALIBRATION, .args = det_calibration_args, .help = "Calibration, optionally for an element"},
        {.key = "channels", .args = det_channels_args, .help = "Number of channels"},
        {.key = "column", .args = det_column_args, .help = "Column number (for data input)"},
        {.key = "compress", .args = det_compress_args, .help = "Compress (summing of channels)"},
        {.key = "distance", .args = det_distance_args, .help = "Distance from target"},
        {.key = "foil", .id = DET_KEY_FOIL, .args = sample_spec, .help = "Detector foil"},
        {.key = "length", .args = det_length_args, .help = "Length (for ToF)"},
        {.key = "live_time", .args = det_live_time_args, .help = "Live time. Pile-up is simulated if this is set."},
        {.key = "name", .args = det_name_args, .help = "Name"},
        {.key = "offset", .args = det_offset_args, .help = "Calibration offset"},
        {.key = "phi", .args = det_phi_args, .help = "Azimuth angle, 0 = IBM, 90 deg = Cornell"},
        {.key = "pileup_conversion_delay", .args = det_pileup_conversion_delay_args, .help = "Time from first maximum of pulse to start of conversion (Gaussian shaper)"},
        {.key = "pileup_flat", .args = det_pileup_flat_args, .help = "Flat top of trapezoidal shaper"},
        {.key = "pileup_order", .args = det_pileup_order_args, .help = "Order n of CR-RC^n pulse shape of Gaussian shaper, default 7"},
        {.key = "pileup_pair_resolution", .args = det_pileup_pair_resolution_args, .help = "Pair resolution time of pile-up rejector or trigger filter, zero = not known"},
        {.key = "pileup_reject", .args = det_pileup_reject_args, .help = "Pile-up rejection, pairs resolved by pile-up inspection are rejected"},
        {.key = "pileup_rise", .args = det_pileup_rise_args, .help = "Rise time of trapezoidal shaper"},
        {.key = "pileup_shaper", .args = det_pileup_shaper_args, .help = "Pulse shaper for pile-up calculation"},
        {.key = "pileup_shaping", .args = det_pileup_shaping_args, .help = "Shaping time of Gaussian shaper, peaking time is 2.2 times this"},
        {.key = "pileup_tail", .args = det_pileup_tail_args, .help = "Recording of pulse pairs: sum, first (default) or both"},
        {.key = "real_time", .args = det_real_time_args, .help = "Real time (pile-up count rate, spectrum is scaled by live time / real time)"},
        {.key = "resolution", .args = det_resolution_args, .help = "Resolution (FWHM)"},
        {.key = "rslope", .args = det_rslope_args, .help = "Resolution slope"},
        {.key = "slope", .args = det_slope_args, .help = "Calibration slope"},
        {.key = "solid", .args = det_solid_args, .help = "Solid angle"},
        {.key = "tail_flat", .args = det_tail_flat_args, .help = "Flat low energy tail, fraction of counts per keV"},
        {.key = "tail_fraction", .args = det_tail_fraction_args, .help = "Fraction of counts in exponential low energy tail"},
        {.key = "tail_length", .args = det_tail_length_args, .help = "Decay length (energy) of exponential low energy tail"},
        {.key = "theta", .args = det_theta_args, .help = "Scattering angle"},
        {.key = "type", .args = det_type_args, .help = "Type"},
        {0}
};

static int calib_param_value(const detector *det, int param, const script_argval *v, double *out) {
    script_quantity q = script_argval_quantity(v);
    script_dim expected = detector_param_dim(det, param);
    if(!script_dim_is_none(q.dim) && !script_dim_equal(q.dim, expected)) {
        char d_exp[64], d_got[64];
        script_dim_to_string(expected, d_exp, sizeof(d_exp));
        script_dim_to_string(q.dim, d_got, sizeof(d_got));
        int hint = (param == CALIBRATION_PARAM_RESOLUTION && script_dim_equal(q.dim, script_dim_time));
        jabs_message(MSG_ERROR, "Detector \"%s\" (type %s) needs %s, got %s.%s\n", det->name ? det->name : "", jibal_option_get_string(detector_option, det->type),
                     d_exp, d_got, hint ? " Set the detector type first (\"set detector type tof\")." : "");
        return -1;
    }
    *out = q.value;
    return 0;
}

static int calib_param_id(int id) {
    switch(id) {
        case DET_ARG_SLOPE:
        case DET_ARG_CALIB_SLOPE:
            return CALIBRATION_PARAM_SLOPE;
        case DET_ARG_OFFSET:
        case DET_ARG_CALIB_OFFSET:
            return CALIBRATION_PARAM_OFFSET;
        case DET_ARG_RESOLUTION:
        case DET_ARG_CALIB_RESOLUTION:
            return CALIBRATION_PARAM_RESOLUTION;
        default:
            break;
    }
    return CALIBRATION_PARAM_RESOLUTION_SLOPE;
}

static int detector_set_poly(const jibal *jibal, detector *det, int Z, const script_argval *v, size_t n_coeffs) {
    size_t n = script_argval_size(v);
    if(n == 0) {
        jabs_message(MSG_ERROR, "Calibration should be a zero degree polynomial? Just no.\n");
        return -1;
    }
    if(n_coeffs != n + 1) {
        jabs_message(MSG_ERROR, "A polynomial of degree %zu needs %zu coefficients, got %zu.\n", n, n + 1, n_coeffs);
        return -1;
    }
    calibration *c = calibration_init_poly(n);
    calibration_copy_params(c, detector_get_calibration(det, Z)); /* This, de facto, only copies resolution from old calibration, since the rest are overwritten very soon. */
    for(size_t i = 0; i <= n; i++) {
        if(calib_param_value(det, CALIBRATION_PARAM_OFFSET, &v[i + 1], calibration_get_param_ref(c, (int)i))) {
            calibration_free(c);
            return -1;
        }
    }
    calibration_params_poly *params = (calibration_params_poly *) c->params;
    for(size_t i = n; i > 0; i--) { /* Reduce the degree of polynomial to match reality */
        if(calibration_get_param(c, (int)i) == 0.0) {
            params->n--;
        } else {
            break;
        }
    }
    if(params->n == 0) {
        jabs_message(MSG_ERROR, "Calibration should be a zero degree polynomial? Just no.\n");
        calibration_free(c);
        return -1;
    }
    return detector_set_calibration_Z(jibal->config, det, c, Z);
}

int detector_set_from_argvals(const jibal *jibal, detector *det, script_argval *v, size_t n) {
    int Z = JIBAL_ANY_Z;
    for(size_t i = 0; i < n; i++) {
        script_argval *a = &v[i];
        double *value = NULL;
        size_t *value_size = NULL;
        switch(a->id) {
            case 0:
                break;
            case DET_KEY_APERTURE:
                det->aperture = aperture_set_from_argvals(det->aperture, a + 1, a->n_children);
                if(!det->aperture) {
                    return -1;
                }
                i += a->n_children;
                break;
            case DET_KEY_FOIL: {
                sample_model *sm = sample_model_from_argvals(jibal, a + 1, a->n_children);
                if(!sm) {
                    return -1;
                }
                sample_model_free(det->foil_sm);
                det->foil_sm = sm;
                detector_update_foil(det);
                i += a->n_children;
                break;
            }
            case DET_KEY_CALIBRATION:
                Z = JIBAL_ANY_Z;
                break;
            case DET_ARG_CALIB_Z:
                Z = script_argval_int(a);
                break;
            case DET_KEY_CALIB_LINEAR: {
                calibration *c = calibration_init_linear();
                calibration_copy_params(c, detector_get_calibration(det, Z)); /* Copy parameters from old calibration, as much as possible */
                if(detector_set_calibration_Z(jibal->config, det, c, Z)) {
                    jabs_message(MSG_ERROR, "Could not set linear calibration (element = %s).\n", jibal_element_name(jibal->elements, Z));
                    return -1;
                }
                break;
            }
            case DET_ARG_CALIB_POLY_N: {
                size_t n_coeffs = 0;
                while(i + 1 + n_coeffs < n && v[i + 1 + n_coeffs].id == DET_ARG_CALIB_POLY_P) {
                    n_coeffs++;
                }
                if(detector_set_poly(jibal, det, Z, a, n_coeffs)) {
                    return -1;
                }
                i += n_coeffs;
                break;
            }
            case DET_ARG_CALIB_SLOPE:
            case DET_ARG_CALIB_OFFSET:
            case DET_ARG_CALIB_RESOLUTION:
            case DET_ARG_CALIB_RSLOPE: {
                calibration *c = detector_get_calibration(det, Z);
                if(c && Z != JIBAL_ANY_Z && c == det->calibration) { /* No calibration of the element yet: a copy, not the default one */
                    c = calibration_clone(det->calibration);
                    if(!c || detector_set_calibration_Z(jibal->config, det, c, Z)) {
                        calibration_free(c);
                        jabs_message(MSG_ERROR, "Could not set calibration (element = %s).\n", jibal_element_name(jibal->elements, Z));
                        return -1;
                    }
                }
                double x;
                int param = calib_param_id(a->id);
                if(!c) {
                    jabs_message(MSG_ERROR, "No calibration set for element = %s\n", jibal_element_name(jibal->elements, Z));
                    return -1;
                }
                if(calib_param_value(det, param, a, &x) || calibration_set_param(c, param, x)) {
                    jabs_message(MSG_ERROR, "Can not set calibration parameter.\n");
                    return -1;
                }
                break;
            }
            case DET_ARG_SLOPE:
            case DET_ARG_OFFSET:
            case DET_ARG_RESOLUTION:
            case DET_ARG_RSLOPE: {
                int param = calib_param_id(a->id);
                value = calibration_get_param_ref(det->calibration, param);
                if(!value || calib_param_value(det, param, a, value)) {
                    return -1;
                }
                value = NULL;
                break;
            }
            case DET_ARG_TYPE:
                det->type = script_argval_int(a);
                break;
            case DET_ARG_NAME:
                if(detector_set_name(det, script_argval_string(a))) {
                    jabs_message(MSG_ERROR, "Could not set name \"%s\". Please note some names are forbidden because they could be confused with detector numbers and commands.\n", script_argval_string(a));
                    return -1;
                }
                break;
            case DET_ARG_PILEUP_SHAPER:
                det->pileup_shaper = script_argval_int(a);
                break;
            case DET_ARG_PILEUP_TAIL:
                det->pileup_tail = script_argval_int(a);
                break;
            case DET_ARG_PILEUP_REJECT:
                det->pileup_reject = script_argval_int(a);
                break;
            case DET_ARG_COLUMN: value_size = &det->column; break;
            case DET_ARG_CHANNELS: value_size = &det->channels; break;
            case DET_ARG_COMPRESS: value_size = &det->compress; break;
            case DET_ARG_PILEUP_ORDER: value_size = &det->pileup_order; break;
            case DET_ARG_DISTANCE: value = &det->distance; break;
            case DET_ARG_SOLID: value = &det->solid; break;
            case DET_ARG_THETA: value = &det->theta; break;
            case DET_ARG_LENGTH: value = &det->length; break;
            case DET_ARG_BETA: value = &det->beta; break;
            case DET_ARG_PHI: value = &det->phi; break;
            case DET_ARG_LIVE_TIME: value = &det->live_time; break;
            case DET_ARG_REAL_TIME: value = &det->real_time; break;
            case DET_ARG_PILEUP_RISE: value = &det->pileup_rise; break;
            case DET_ARG_PILEUP_SHAPING: value = &det->pileup_shaping; break;
            case DET_ARG_PILEUP_FLAT: value = &det->pileup_flat; break;
            case DET_ARG_PILEUP_CONVERSION_DELAY: value = &det->pileup_conversion_delay; break;
            case DET_ARG_PILEUP_PAIR_RESOLUTION: value = &det->pileup_pair_resolution; break;
            case DET_ARG_TAIL_FRACTION: value = &det->tail.fraction; break;
            case DET_ARG_TAIL_LENGTH: value = &det->tail.length; break;
            case DET_ARG_TAIL_FLAT:
                det->tail.flat = script_dim_is_none(a->q.dim) ? a->q.value / C_KEV : a->q.value; /* Stored per J */
                break;
            default:
                jabs_message(MSG_ERROR, "Internal error: unhandled detector argument %i.\n", a->id);
                return -1;
        }
        if(value) {
            *value = script_argval_double(a);
        } else if(value_size) {
            *value_size = script_argval_size(a);
        }
    }
    return 0;
}

int detector_update_foil(detector *det) {
    if(!det || !det->foil_sm) {
        return 0;
    }
    det->foil = sample_from_sample_model(det->foil_sm);
    return 0;
}

double detector_angle(const detector *det, const char direction) { /* Gives detector angle (to an axis, see angle_tilt()) */
    double angle = C_PI - angle_tilt(det->theta, det->phi, direction); /* The pi is here because our detector angles are defined oddly */
    angle = fmod(angle, C_2PI);
    if(angle > C_PI)
        angle -= C_2PI;
    return angle;
}

double detector_solid_angle_calc(const detector *det) {
    if(det->distance < 1.0*C_MM)
        return 0.0;
    if(!det->aperture)
        return 0.0;
    if(det->aperture->type == APERTURE_CIRCLE) {
        return 2.0*C_PI*(1.0 - 1.0/(sqrt(pow2(det->aperture->width/2.0/det->distance)+1.0)));
    }
    if(det->aperture->type == APERTURE_RECTANGLE || det->aperture->type == APERTURE_SQUARE) {
        double alpha = det->aperture->width / det->distance / 2.0;
        double beta = det->aperture->height / det->distance / 2.0;
        return 4.0 * atan(alpha * beta / sqrt(1 + pow2(alpha) + pow2(beta)));
    }
    /* TODO: ellipse */
    return 0.0;
}

double detector_resolution(const detector *det, const jibal_isotope *isotope, double E) { /* Returns variance! */
    calibration *c = detector_get_calibration(det, isotope->Z);
    if(!c) {
        return 0.0;
    }
    switch(det->type) {
        case DETECTOR_NONE:
            return 0.0;
        case DETECTOR_ENERGY:
            return c->resolution_variance + c->resolution_slope * E;
        case DETECTOR_TOF:
            return c->resolution_variance * pow3(2*E)/(pow2(det->length)*isotope->mass);
        case DETECTOR_ELECTROSTATIC:
            return c->resolution_variance  * pow2(E);
    }
    return 0.0; /* Never reached */
}

char *detector_resolution_to_string(const detector *det, int Z) {
    const calibration *c = detector_get_calibration(det, Z);
    double resolution = calibration_get_param(c, CALIBRATION_PARAM_RESOLUTION);
    char *out = NULL;
    if(asprintf(&out, "%.4g%s", resolution/detector_param_unit_factor(det), detector_param_unit(det)) < 0) {
        return NULL;
    }
    double resolution_slope = calibration_get_param(c, CALIBRATION_PARAM_RESOLUTION_SLOPE);
    if(resolution_slope > 0.0) {
        if(asprintf_append(&out, " rslope %.4g%s", resolution_slope/detector_param_unit_factor(det), detector_param_unit(det)) < 0) {
            return NULL;
        }
    }
    return out;
}

void detector_update(detector *det) {
    if(!det) {
        return;
    }
    det->calibration->resolution_variance = pow2(det->calibration->resolution/C_FWHM);
    DEBUGMSG("Updating detector, resolution = %g keV FWHM, variance = %g, slope = %g keV", det->calibration->resolution/C_KEV, det->calibration->resolution_variance, det->calibration->resolution_slope);
    for(int Z = 0; Z  <= (int)det->cal_Z_max; Z++) {
        calibration *c = det->calibration_Z[Z];
        if(!c || c == det->calibration) {
            continue;
        }
        c->resolution_variance = pow2(c->resolution/C_FWHM);
        DEBUGMSG("Updating detector, Z = %i, resolution = %g keV FWHM, variance = %g", Z, det->calibration->resolution/C_KEV, det->calibration->resolution_variance);
    }

}

script_dim detector_param_dim(const detector *det, int param) {
    if(param != CALIBRATION_PARAM_RESOLUTION) {
        return script_dim_energy;
    }
    switch(det->type) {
        case DETECTOR_TOF:
            return script_dim_time;
        case DETECTOR_ELECTROSTATIC:
            return script_dim_none; /* Relative */
        default:
            return script_dim_energy;
    }
}

const char *detector_param_unit(const detector *det) { /* Units to match detector type (at the moment for resolution). Match these with detector_param_unit_factor() */
    switch(det->type) {
        case DETECTOR_TOF:
            return "ns";
        case DETECTOR_ENERGY:
            return "keV";
        default:
            return "";
    }
}

double detector_param_unit_factor(const detector *det) {
    switch(det->type) {
        case DETECTOR_TOF:
            return C_NS;
        case DETECTOR_ENERGY:
            return C_KEV;
        default:
            return 1.0;
    }
}

void detector_pileup_params(const detector *det, pileup_params *p) {
    p->shaper = det->pileup_shaper;
    p->rate = 0.0;
    p->rise = det->pileup_rise;
    p->flat = det->pileup_flat;
    p->shaping = det->pileup_shaping;
    p->order = det->pileup_order;
    p->tail = det->pileup_tail;
    p->conversion_delay = det->pileup_conversion_delay;
    p->pair_resolution = det->pileup_pair_resolution;
    p->reject = det->pileup_reject;
}

int detector_pileup(const detector *det) {
    pileup_params p;
    detector_pileup_params(det, &p);
    return det->live_time > 0.0 && pileup_merge_time(&p) > 0.0;
}

int detector_set_name(detector *det, const char *name) {
    if(!name) {
        return EXIT_FAILURE;
    }
    if(isdigit(*name)) {
        return EXIT_FAILURE;
    }
    static const char *keywords[] = {"first", "last", "unnamed", "none",
                                     "aperture", "beta", "calibration", "channels",
                                     "column", "compress", "distance", "foil", "length",
                                     "name", "offset", "phi", "resolution", "slope",
                                     "solid", "theta", "type", "live_time", "real_time", "pileup_shaper", "pileup_rise",
                                     "pileup_flat", "pileup_shaping", "pileup_order", "pileup_tail",
                                     "pileup_conversion_delay", "pileup_pair_resolution", "pileup_reject",
                                     "tail_fraction", "tail_length", "tail_flat", 0}; /* Not allowed names */


    for(const char **k = keywords; *k != 0; k++) {
        if(strcmp(*k, name) == 0) {
            return EXIT_FAILURE;
        }
    }
    free(det->name);
    det->name = strdup(name);
    if(!det->name) {
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

const char *detector_name(const detector *det) {
    if(det){
        if(det->name) {
            return det->name;
        } else {
            return "unnamed";
        }
    }
    return "none";
}

detector *detector_clone(const detector *det_orig) {
    detector *det = malloc(sizeof(detector));
    *det = *det_orig;
    det->name = strdup_non_null(det_orig->name);
    det->calibration = calibration_clone(det_orig->calibration);
    if(det->calibration_Z) {
        det->calibration_Z = NULL;
        det->cal_Z_max = -1;
        if(detector_calibration_Z_allocate(det, det_orig->cal_Z_max)) {
            return NULL;
        }
        for(int Z = 0;  Z <= det->cal_Z_max; Z++) {
            if(det_orig->calibration_Z[Z] == det_orig->calibration) {
                det->calibration_Z[Z] = det->calibration;
            } else {
                det->calibration_Z[Z] = calibration_clone(det_orig->calibration_Z[Z]);
            }
        }
    }
    det->aperture = aperture_clone(det_orig->aperture);
    det->foil_sm = sample_model_clone(det->foil_sm);
    detector_update_foil(det);
    //detector_update(det);
    return det;
}
