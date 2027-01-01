/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_DETECTOR_H
#define JABS_DETECTOR_H
#include <ctype.h>
#include <jibal_masses.h>
#include "sample.h"
#include "aperture.h"
#include "calibration.h"
#include "pileup.h"
#include "tail.h"
struct script_interp;
#include "script/units.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    DETECTOR_NONE = 0,
    DETECTOR_ENERGY = 1,
    DETECTOR_TOF = 2,
    DETECTOR_ELECTROSTATIC = 3
} detector_type;

static const jibal_option detector_option[] = {
        {JIBAL_OPTION_STR_NONE, DETECTOR_NONE},
        {"energy",              DETECTOR_ENERGY},
        {"tof",                 DETECTOR_TOF},
        {"electrostatic",       DETECTOR_ELECTROSTATIC},
        {NULL,                  0}
};

typedef struct detector {
    char *name;
    detector_type type;
    struct calibration *calibration;
    struct calibration **calibration_Z; /* Array of calibrations for a given Z. calibration_Z[i] NULL means use default calibration for Z == i. Array is dynamically allocated (number of elements: cal_Z_max + 1) as and when required, so this should be NULL when cal_Z_max == 0. */
    int cal_Z_max;
    double length; /* For ToF */
    double theta; /* Polar angle [0, pi], usually the same as scattering angle (when DS is disabled) */
    double phi; /* Azimuthal angle [0, 2pi] */
    double beta; /* Exit angle, used only if beta calculation is manual (doesn't work with dual scattering or geometric straggling calculation) */
    double solid;
    aperture *aperture;
    double distance;
    size_t column;
    size_t channels;
    size_t compress;
    sample_model *foil_sm;
    sample *foil;
    pileup_shaper pileup_shaper; /* Pile-up is simulated if this is not none and live_time is non-zero, see pileup.h */
    double pileup_rise; /* Rise time of the trapezoidal shaper */
    double pileup_flat; /* Flat top of the trapezoidal shaper, pulse amplitude is sampled at the end of the flat top */
    double pileup_shaping; /* Shaping time of the Gaussian shaper */
    size_t pileup_order; /* Pulse shape of the Gaussian shaper is CR-RC^n with this n */
    pileup_tail pileup_tail; /* Recording of the second pulse of a pair (tail pile-up), see pileup.h */
    double pileup_conversion_delay; /* Gaussian: conversion starts this long after the first maximum of a pulse */
    double pileup_pair_resolution; /* Pulses closer than this are not resolved (pile-up rejector or trigger filter), zero if not known */
    int pileup_reject; /* Pile-up rejection: pairs resolved by pile-up inspection (pileup_pair_resolution > 0) are rejected */
    double live_time; /* Time the system is not dead (dead time includes decay of the signal and conversion), pile-up is simulated if this is non-zero */
    tail_params tail; /* Low energy tail (e.g. incomplete charge collection, slit scattering), added to simulated spectra, see tail.h */
    double real_time; /* Count rate (for pile-up) is the number of counts in the simulated spectrum divided by real time, simulated spectrum is scaled by live time / real time. Zero: simulated spectrum corresponds to live time. */
} detector;

calibration *detector_get_calibration(const detector *det, int Z); /* Returns Z specific calibration (if it exists) det->calibration otherwise. */
inline double detector_calibrated(const detector *det, int Z, size_t ch) {return calibration_eval(detector_get_calibration(det, Z), ch*det->compress);}
int detector_set_calibration_Z(const jibal_config *jibal_config, detector *det, calibration *cal, int Z); /* Sets Z specific calibration, (re)allocates space for det->calibration_Z if required. */
int detector_calibration_Z_allocate(detector *det, int Z_max);
const char *detector_type_name(const detector *det);
int detector_sanity_check(const detector *det); /* Resolution, pile-up and ToF parameters */
int detector_calibrations_check(const detector *det, size_t n_channels); /* Calibrations increase monotonically */
detector *detector_default(detector *det); /* if det is NULL, this returns pointer to a newly allocated det */
void detector_free(detector *det);
void detector_calibrations_free(detector *det);
int detector_print(const jibal *jibal, const detector *det);
extern const script_keydef detector_keys[]; /* E.g. "theta 160deg calibration slope 2keV offset 10keV" */
int detector_set_from_argvals(const jibal *jibal, detector *det, script_argval *v, size_t n); /* Values bound to detector_keys */
int detector_update_foil(detector *det);
double detector_angle(const detector *det, char direction);
double detector_solid_angle_calc(const detector *det);
double detector_resolution(const detector *det, const jibal_isotope *isotope, double E); /* Isotope is used for Z (Z specific resolution) and for mass (ToF detector) */
char *detector_resolution_to_string(const detector *det, int Z);
void detector_update(detector *det);
script_dim detector_param_dim(const detector *det, int param); /* Dimension of a calibration parameter (CALIBRATION_PARAM_...) */
const char *detector_param_unit(const detector *det); /* return a suitable unit based on detector type, e.g. "keV" when type == DETECTOR_ENERGY. TODO: use this wisely (we can simulate energy spectra with a ToF detector!) */
double detector_param_unit_factor(const detector *det);
int detector_pileup(const detector *det); /* TRUE if pile-up is simulated */
void detector_pileup_params(const detector *det, pileup_params *p); /* Sets parameters except rate */
int detector_set_name(detector *det, const char *name);
const char *detector_name(const detector *det);
detector *detector_clone(const detector *det_orig);
#ifdef __cplusplus
}
#endif
#endif //JABS_DETECTOR_H
