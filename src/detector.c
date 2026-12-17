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

int detector_sanity_check(const detector *det, size_t n_channels) {
    if(!det) {
        jabs_message(MSG_ERROR, "No detector!\n");
        return -1;
    }
    if(!isfinite(det->calibration->resolution) || det->calibration->resolution <= 0.0) {
        jabs_message(MSG_ERROR, "Warning: detector resolution (%g) is negative or not finite.\n", det->calibration->resolution);
        return -1;
    }
    if(det->calibration->resolution_slope < 0.0) {
        jabs_message(MSG_ERROR, "Resolution slope is negative (%g), usually it should be positive\n", det->calibration->resolution_slope);
        return -1;
    }
    if(calibration_is_monotonically_increasing(det->calibration, n_channels) == FALSE) {
        jabs_message(MSG_ERROR, "Warning: detector default calibration is not monotonically increasing! (is slope, %g keV/ch, negative? are %zu channels too much?)\n", calibration_get_param(det->calibration, CALIBRATION_PARAM_SLOPE) / C_KEV, n_channels);
        return -1;
    }
    for(int Z = 0; Z <= (int)det->cal_Z_max; Z++) {
        const calibration *c = detector_get_calibration(det, Z);
        if(det->calibration == c || !c) /* Z calibration is same as default (fallback) or NULL (shouldn't happen) */
            continue;
        if(calibration_is_monotonically_increasing(det->calibration, det->channels) == FALSE) {
            jabs_message(MSG_ERROR, "Warning: detector calibration for Z = %i is not monotonically increasing!\n", Z);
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
        jabs_message(MSG_ERROR, "Warning: ToF length is small (%g mm)\n", det->length/C_MM);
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
        jabs_message(MSG_INFO, "tail_flat = %g / keV\n", det->tail.flat);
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

int detector_aperture_set_from_argv(const jibal *jibal, detector *det, int *argc, char * const **argv) {
    det->aperture = aperture_set_from_argv(jibal, det->aperture, argc, argv);
    if(!det->aperture) {
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

int detector_foil_set_from_argv(const jibal *jibal, detector *det, int *argc, char * const **argv) {
    sample_model *sm = sample_model_from_argv(jibal, argc, argv);
    if(sm) {
        free(det->foil_sm);
        det->foil_sm = sm;
        detector_update_foil(det);
    } else {
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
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
