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
#include <stddef.h>
#include <math.h>
#include "generic.h"
#include "message.h"
#include "simulation.h"
#include "fit.h"
#include "detector.h"
#include "calibration.h"
#include "reaction.h"
#include "script_props.h"
#include "table.h"

#define SET_ERR(...) snprintf(err, SCRIPT_ERR_LEN, __VA_ARGS__)

static int get_ion(script_session *s, size_t i, script_value *out, char *err) {
    (void) i;
    const jibal_isotope *iso = s->fit->sim->beam_isotope;
    if(!iso) {
        SET_ERR("ion has not been set");
        return -1;
    }
    *out = script_value_string(iso->name);
    return 0;
}

static int get_n_det(script_session *s, size_t i, script_value *out, char *err) {
    (void) i;
    (void) err;
    *out = script_value_dimensionless((double)s->fit->sim->n_det);
    return 0;
}

static int get_calib_param(script_session *s, size_t i, int param, script_value *out, char *err) {
    detector *det = sim_det(s->fit->sim, i);
    double *p = det ? calibration_get_param_ref(det->calibration, param) : NULL;
    if(!p) {
        SET_ERR("calibration parameter is not available");
        return -1;
    }
    *out = script_value_number(*p, detector_param_dim(det, param));
    return 0;
}

static int get_slope(script_session *s, size_t i, script_value *out, char *err) {
    return get_calib_param(s, i, CALIBRATION_PARAM_SLOPE, out, err);
}

static int get_offset(script_session *s, size_t i, script_value *out, char *err) {
    return get_calib_param(s, i, CALIBRATION_PARAM_OFFSET, out, err);
}

static int get_resolution(script_session *s, size_t i, script_value *out, char *err) {
    return get_calib_param(s, i, CALIBRATION_PARAM_RESOLUTION, out, err);
}

static int get_rslope(script_session *s, size_t i, script_value *out, char *err) {
    return get_calib_param(s, i, CALIBRATION_PARAM_RESOLUTION_SLOPE, out, err);
}

static const jibal_option table_style_option[] = {
        {"pipes", JABS_TABLE_FORMAT_TEXT},
        {"spaces", JABS_TABLE_FORMAT_PLAIN},
        {NULL, 0}
};

#define SIM(t, n, u, ut, f, o, h) {"sim", n, n, t, u, ut, SCRIPT_PROP_BASE_SIM, offsetof(simulation, f), o, 0, NULL, h}
#define PAR(t, n, u, ut, f, o, h) {"sim", n, n, t, u, ut, SCRIPT_PROP_BASE_PARAMS, offsetof(sim_calc_params, f), o, 0, NULL, h}
#define FIT(t, n, legacy, f, h) {"fit", n, legacy, t, NULL, 0, SCRIPT_PROP_BASE_FIT, offsetof(fit_data, f), NULL, 0, NULL, h}
#define STAT(t, n, f, h) {"fit", n, NULL, t, NULL, 0, SCRIPT_PROP_BASE_FIT_STATS, offsetof(fit_stats, f), NULL, 1, NULL, h}
#define DET(t, n, u, ut, f, o, h) {"det", n, NULL, t, u, ut, SCRIPT_PROP_BASE_DET, offsetof(detector, f), o, 0, NULL, h}
#define GET(ns, base, n, fn, h) {ns, n, NULL, JIBAL_CONFIG_VAR_NONE, NULL, 0, base, 0, NULL, 1, fn, h}

const script_prop script_props[] = {
    SIM(JIBAL_CONFIG_VAR_DOUBLE, "fluence", NULL, 0, fluence, NULL, "Number of ions (total dose)"),
    SIM(JIBAL_CONFIG_VAR_UNIT, "energy", "keV", JIBAL_UNIT_TYPE_ENERGY, beam_E, NULL, "Beam energy"),
    SIM(JIBAL_CONFIG_VAR_UNIT, "energy_broad", "keV", JIBAL_UNIT_TYPE_ENERGY, beam_E_broad, NULL, "Beam energy broadening (FWHM)"),
    SIM(JIBAL_CONFIG_VAR_UNIT, "emin", "keV", JIBAL_UNIT_TYPE_ENERGY, emin, NULL, "Energy cutoff (minimum)"),
    SIM(JIBAL_CONFIG_VAR_UNIT, "alpha", "deg", JIBAL_UNIT_TYPE_ANGLE, sample_theta, NULL, "Sample tilt angle"),
    SIM(JIBAL_CONFIG_VAR_UNIT, "phi", "deg", JIBAL_UNIT_TYPE_ANGLE, sample_phi, NULL, "Sample phi"),
    SIM(JIBAL_CONFIG_VAR_BOOL, "erd", NULL, 0, erd, NULL, "Add ERD reactions by default (forward angles only)"),
    SIM(JIBAL_CONFIG_VAR_BOOL, "rbs", NULL, 0, rbs, NULL, "Add RBS reactions by default"),
    FIT(JIBAL_CONFIG_VAR_SIZE, "maxiter", "maxiter", n_iters_max, "Maximum number of iterations in the fit"),
    FIT(JIBAL_CONFIG_VAR_DOUBLE, "xtolerance", "xtolerance", xtol, "Fit convergence parameter tolerance (xtol in gsl_multifit_nlinear)"),
    FIT(JIBAL_CONFIG_VAR_DOUBLE, "chisq_tolerance", "chisq_tolerance", chisq_tol, "Fit convergence chi squared tolerance"),
    FIT(JIBAL_CONFIG_VAR_DOUBLE, "chisq_fast_tolerance", "chisq_fast_tolerance", chisq_fast_tol, "Fit convergence chi squared tolerance in fast mode"),
    FIT(JIBAL_CONFIG_VAR_BOOL, "cl", "cl", cl, "Calculate confidence limits (BETA)"),
    PAR(JIBAL_CONFIG_VAR_SIZE, "n_bricks_max", NULL, 0, n_bricks_max, NULL, "Maximum number of bricks in the simulation"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "ds", NULL, 0, ds, NULL, "Dual scattering mode"),
    PAR(JIBAL_CONFIG_VAR_INT, "ds_steps_azi", NULL, 0, ds_steps_azi, NULL, "Dual scattering azimuthal steps (0 = default)"),
    PAR(JIBAL_CONFIG_VAR_INT, "ds_steps_polar", NULL, 0, ds_steps_polar, NULL, "Dual scattering polar steps (0 = default)"),
    PAR(JIBAL_CONFIG_VAR_INT, "ds_steps_polar_substeps", NULL, 0, ds_steps_polar_substeps, NULL, "Dual scattering polar substeps (0 = default)"),
    PAR(JIBAL_CONFIG_VAR_OPTION, "ds_small_angles", NULL, 0, ds_small_angles, ds_small_angles_option, "Dual scattering also includes trajectories with one small scattering angle, if path length differs enough (Barradas, NIMB 225 (2004) 318): true, false or auto (default, same results as true, trajectories are calculated only when the path length criterion can be met in the geometry)"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "ds_small_angle_max", "deg", JIBAL_UNIT_TYPE_ANGLE, ds_small_angle_max, NULL, "Dual scattering angles below this are small, trajectories with both angles at least this are always included"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "ds_small_angle_min", "deg", JIBAL_UNIT_TYPE_ANGLE, ds_small_angle_min, NULL, "Dual scattering minimum scattering angle (when ds_small_angles is not false)"),
    PAR(JIBAL_CONFIG_VAR_INT, "ds_small_angle_steps", NULL, 0, ds_small_angle_steps, NULL, "Dual scattering polar steps for small angles (0 = default)"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "ds_path_cutoff", NULL, 0, ds_path_cutoff, NULL, "Dual scattering path length ratio cutoff for trajectories with one small scattering angle"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "ds_beam_loss", NULL, 0, ds_beam_loss, NULL, "Incident beam is attenuated by dual scattering"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "ds_lateral_spread", NULL, 0, ds_lateral_spread, NULL, "Lateral spread (multiple scattering) of ions between first and second scattering in dual scattering"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "ds_grazing_angle", "deg", JIBAL_UNIT_TYPE_ANGLE, ds_grazing_angle, NULL, "Dual scattering trajectories closer than this angle to the sample surface are not calculated"),
    PAR(JIBAL_CONFIG_VAR_OPTION, "ds_reaction_spectra", NULL, 0, ds_reaction_spectra, ds_reaction_spectra_option, "Dual scattering in reaction spectra: included, separate or none. Sum of dual scattering is always output when ds is true."),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "ds_skip_fraction", NULL, 0, ds_skip_fraction, NULL, "Dual scattering trajectories with smallest weights, accounting for this fraction of total weight, are not calculated"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "ds_accurate", NULL, 0, ds_accurate, NULL, "Dual scattering trajectories are calculated with the same calculation parameters as single scattering (slow)"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "rk4", NULL, 0, rk4, NULL, "RK4 in stopping calculation"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "nuclear_stopping", NULL, 0, nuclear_stopping, NULL, "Nuclear stopping is included in stopping (universal ZBL nuclear stopping)"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "brick_width_sigmas", NULL, 0, brick_width_sigmas, NULL, "Target brick width as a number of standard deviations (resolution)"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "brick_yield_max_variation", NULL, 0, brick_yield_max_variation, NULL, "Bricks are shortened until yield (cross section times concentration) varies at most this much (relative) across a brick (0 = no limit)"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "brick_exit_threshold", NULL, 0, brick_exit_threshold, NULL, "Bricks where reaction products start or stop exiting the sample (or detector foil) are counted partially, fraction estimated from excess range of products"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "sigmas_cutoff", NULL, 0, sigmas_cutoff, NULL, "Gaussian convolution cutoff (+/- number of standard deviations)"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "incident_stop_step", "keV", JIBAL_UNIT_TYPE_ENERGY, incident_stop_params.step, NULL, "Incident ion stop step (0 = auto)"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "incident_stop_step_sigmas", NULL, 0, incident_stop_params.sigmas, NULL, "Incident ion stop step straggling sigmas"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "incident_stop_step_min", "keV", JIBAL_UNIT_TYPE_ENERGY, incident_stop_params.min, NULL, "Incident ion stop step minimum"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "incident_stop_step_max", "keV", JIBAL_UNIT_TYPE_ENERGY, incident_stop_params.max, NULL, "Incident ion stop step maximum"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "incident_stop_step_max_rel", NULL, 0, incident_stop_params.max_rel, NULL, "Incident ion stop step maximum relative to energy (0 = no limit)"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "exiting_stop_step", "keV", JIBAL_UNIT_TYPE_ENERGY, exiting_stop_params.step, NULL, "Exiting ion stop step (0 = auto)"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "exiting_stop_step_sigmas", NULL, 0, exiting_stop_params.sigmas, NULL, "Exiting ion stop step straggling sigmas"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "exiting_stop_step_min", "keV", JIBAL_UNIT_TYPE_ENERGY, exiting_stop_params.min, NULL, "Exiting ion stop step minimum"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "exiting_stop_step_max", "keV", JIBAL_UNIT_TYPE_ENERGY, exiting_stop_params.max, NULL, "Exiting ion stop step maximum"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "exiting_stop_step_max_rel", NULL, 0, exiting_stop_params.max_rel, NULL, "Exiting ion stop step maximum relative to energy (0 = no limit)"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "exiting_stop_accuracy", "eV", JIBAL_UNIT_TYPE_ENERGY, exiting_stop_accuracy, NULL, "Exiting ion adaptive (Dormand-Prince) stop steps, energy error tolerance per step (0 = fixed RK4 steps). Steps are also limited by exiting_stop_step_max and exiting_stop_step_max_rel, which usually determine the accuracy."),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "ds_incident_stop_step_factor", NULL, 0, ds_incident_stop_step_factor, NULL, "Dual scattering stopping step factor"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "mean_conc_and_energy", NULL, 0, mean_conc_and_energy, NULL, "Calculate concentration and energy at mean brick width (fast but inaccurate)"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "geostragg", NULL, 0, geostragg, NULL, "Geometric straggling"),
    PAR(JIBAL_CONFIG_VAR_OPTION, "ms", NULL, 0, ms, ms_model_option, "Small angle multiple scattering model (none, TF or LJ)"),
    PAR(JIBAL_CONFIG_VAR_OPTION, "ms_screening", NULL, 0, ms_screening, ms_screening_option, "Screening length in multiple scattering, bare (fully stripped ion) or ZBL (includes electrons bound to the ion)"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "beta_manual", NULL, 0, beta_manual, NULL, "Manual exit angle calculation override"),
    PAR(JIBAL_CONFIG_VAR_SIZE, "cs_n_stragg_steps", NULL, 0, cs_n_stragg_steps, NULL, "Number of straggling steps in cross section calculation (0 = adaptive integration of straggling weighted cross sections)"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "gaussian_accurate", NULL, 0, gaussian_accurate, NULL, "Accurate shape of Gaussians"),
    PAR(JIBAL_CONFIG_VAR_SIZE, "int_cs_max_intervals", NULL, 0, int_cs_max_intervals, NULL, "Maximum number of intervals in used by adaptive integration of cross sections"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "int_cs_accuracy", NULL, 0, int_cs_accuracy, NULL, "Accuracy of adaptive integration of cross sections"),
    PAR(JIBAL_CONFIG_VAR_SIZE, "int_cs_stragg_max_intervals", NULL, 0, int_cs_stragg_max_intervals, NULL, "Maximum number of intervals in used by adaptive integration of cross sections (straggling)"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "int_cs_stragg_accuracy", NULL, 0, int_cs_stragg_accuracy, NULL, "Accuracy of adaptive integration of cross sections (straggling)"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "cs_adaptive", NULL, 0, cs_adaptive, NULL, "Adaptive integration of cross sections"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "cs_energy_step_max", "keV", JIBAL_UNIT_TYPE_ENERGY, cs_energy_step_max, NULL, "Maximum energy step in cross section calculation"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "cs_depth_step_max", "tfu", JIBAL_UNIT_TYPE_LAYER_THICKNESS, cs_depth_step_max, NULL, "Maximum depth step in cross section calculation"),
    PAR(JIBAL_CONFIG_VAR_DOUBLE, "cs_stragg_step_sigmas", NULL, 0, cs_stragg_step_sigmas, NULL, "Maximum step (in straggling standard deviations) in cross section calculation"),
    PAR(JIBAL_CONFIG_VAR_UNIT, "reaction_file_angle_tolerance", "deg", JIBAL_UNIT_TYPE_ANGLE, reaction_file_angle_tolerance, NULL, "Reaction file (R33) angle tolerance"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "bricks_skip_zero_conc_ranges", NULL, 0, bricks_skip_zero_conc_ranges, NULL, "Brick calculation skips ranges with zero concentration"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "screening_tables", NULL, 0, screening_tables, NULL, "Compute screening tables"),
    PAR(JIBAL_CONFIG_VAR_BOOL, "mean_energy_after_reaction_accurate", NULL, 0, mean_energy_after_reaction_accurate, NULL, "Calculate mean energy after reaction with for all reactions, not just for R33 reactions."),
    PAR(JIBAL_CONFIG_VAR_BOOL, "bricks_save", NULL, 0, bricks_save, NULL, "Save bricks (text file)"),
    SIM(JIBAL_CONFIG_VAR_OPTION, "cs_rbs", NULL, 0, cs_rbs, jabs_cs_types, "Default model for RBS cross section"),
    SIM(JIBAL_CONFIG_VAR_OPTION, "cs_erd", NULL, 0, cs_erd, jabs_cs_types, "Default model for ERD cross section"),
    SIM(JIBAL_CONFIG_VAR_OPTION, "cs_ds", NULL, 0, cs_ds, jabs_cs_types, "Model for scatterings of dual scattering that are not reactions (auto: same as cs_rbs, none: no dual scattering)"),
    {NULL, "table_style", "table_style", JIBAL_CONFIG_VAR_OPTION, NULL, 0, SCRIPT_PROP_BASE_SESSION, offsetof(script_session, table_style), table_style_option, 0, NULL, "Tables in files other than .csv and .tsv (e.g. save sample): pipes (columns separated by |) or spaces"},
    {NULL, "strict", "strict", JIBAL_CONFIG_VAR_BOOL, NULL, 0, SCRIPT_PROP_BASE_SESSION, offsetof(script_session, strict), NULL, 0, NULL, "Namespace members (e.g. sim.energy) are read-only"},
    GET("sim", SCRIPT_PROP_BASE_SIM, "ion", get_ion, "Incident ion (isotope)"),
    GET("sim", SCRIPT_PROP_BASE_SIM, "n_det", get_n_det, "Number of detectors"),
    STAT(JIBAL_CONFIG_VAR_DOUBLE, "chisq", chisq, "Chi squared of the last fit iteration"),
    STAT(JIBAL_CONFIG_VAR_DOUBLE, "chisq_dof", chisq_dof, "Reduced chi squared of the last fit iteration"),
    STAT(JIBAL_CONFIG_VAR_SIZE, "iter", iter, "Number of fit iterations"),
    STAT(JIBAL_CONFIG_VAR_SIZE, "n_evals", n_evals, "Number of function evaluations in the fit"),
    STAT(JIBAL_CONFIG_VAR_INT, "error", error, "Fit error (non-zero if the fit failed)"),
    DET(JIBAL_CONFIG_VAR_UNIT,   "theta",    "deg", JIBAL_UNIT_TYPE_ANGLE,       theta,    NULL, "Detector (scattering) angle"),
    DET(JIBAL_CONFIG_VAR_UNIT,   "phi",      "deg", JIBAL_UNIT_TYPE_ANGLE,       phi,      NULL, "Detector azimuth angle"),
    DET(JIBAL_CONFIG_VAR_UNIT,   "beta",     "deg", JIBAL_UNIT_TYPE_ANGLE,       beta,     NULL, "Exit angle (manual)"),
    DET(JIBAL_CONFIG_VAR_UNIT,   "solid",    "msr", JIBAL_UNIT_TYPE_SOLID_ANGLE, solid,    NULL, "Solid angle"),
    DET(JIBAL_CONFIG_VAR_UNIT,   "distance", "mm",  JIBAL_UNIT_TYPE_DISTANCE,    distance, NULL, "Distance from target"),
    DET(JIBAL_CONFIG_VAR_UNIT,   "length",   "mm",  JIBAL_UNIT_TYPE_DISTANCE,    length,   NULL, "Length (ToF)"),
    DET(JIBAL_CONFIG_VAR_SIZE,   "channels", NULL,  0,                           channels, NULL, "Number of channels"),
    DET(JIBAL_CONFIG_VAR_SIZE,   "column",   NULL,  0,                           column,   NULL, "Column number in data file"),
    DET(JIBAL_CONFIG_VAR_SIZE,   "compress", NULL,  0,                           compress, NULL, "Channels summed together"),
    DET(JIBAL_CONFIG_VAR_OPTION, "type",     NULL,  0,                           type,     detector_option, "Detector type"),
    {"det", "name", NULL, JIBAL_CONFIG_VAR_STRING, NULL, 0, SCRIPT_PROP_BASE_DET, offsetof(detector, name), NULL, 1, NULL, "Detector name"},
    GET("det", SCRIPT_PROP_BASE_DET, "slope", get_slope, "Calibration slope"),
    GET("det", SCRIPT_PROP_BASE_DET, "offset", get_offset, "Calibration offset"),
    GET("det", SCRIPT_PROP_BASE_DET, "resolution", get_resolution, "Resolution (FWHM)"),
    GET("det", SCRIPT_PROP_BASE_DET, "rslope", get_rslope, "Resolution slope"),
    {NULL, NULL, NULL, JIBAL_CONFIG_VAR_NONE, NULL, 0, 0, 0, NULL, 0, NULL, NULL}
};

static void *prop_base(script_session *s, const script_prop *p, size_t i, char *err) {
    simulation *sim = s->fit ? s->fit->sim : NULL;
    switch(p->base) {
        case SCRIPT_PROP_BASE_SESSION:
            return s;
        case SCRIPT_PROP_BASE_SIM:
            return sim;
        case SCRIPT_PROP_BASE_PARAMS:
            return sim ? sim->params : NULL;
        case SCRIPT_PROP_BASE_FIT:
            return s->fit;
        case SCRIPT_PROP_BASE_FIT_STATS:
            return s->fit ? &s->fit->stats : NULL;
        case SCRIPT_PROP_BASE_DET: {
            detector *det = sim ? sim_det(sim, i) : NULL;
            if(!det && err) {
                SET_ERR("detector %zu does not exist (there %s %zu)", i + 1, sim && sim->n_det == 1 ? "is" : "are", sim ? sim->n_det : 0);
            }
            return det;
        }
    }
    return NULL;
}

int script_ns_is_root(const char *name) {
    for(const script_prop *p = script_props; p->name; p++) {
        if(p->ns && strcmp(p->ns, name) == 0) {
            return 1;
        }
    }
    return 0;
}

static const script_prop *prop_find(const char *ns, const char *name) {
    for(const script_prop *p = script_props; p->name; p++) {
        if(p->ns && strcmp(p->ns, ns) == 0 && strcmp(p->name, name) == 0) {
            return p;
        }
    }
    return NULL;
}

static int det_index(script_session *s, const script_value *v, size_t *i, char *err) {
    simulation *sim = s->fit->sim;
    if(v->type == SCRIPT_VALUE_STRING) {
        for(size_t j = 0; j < sim->n_det; j++) {
            if(sim->det[j]->name && strcmp(sim->det[j]->name, v->str) == 0) {
                *i = j;
                return 0;
            }
        }
    }
    double d;
    if(script_value_to_number(v, &d, NULL) || d != floor(d) || d < 1.0 || d > (double)sim->n_det) {
        char *str = script_value_to_string(v);
        SET_ERR("no detector %s (detectors are numbered 1 to %zu)", str, sim->n_det);
        free(str);
        return -1;
    }
    *i = (size_t)d - 1;
    return 0;
}

static const script_prop *ns_resolve(script_session *s, const script_path_segment *path, size_t n, size_t *i, char *err) {
    if(n != 2) {
        SET_ERR(n < 2 ? "\"%s\" needs a member, e.g. %s.%s" : "\"%s\" members have no members", path[0].name, path[0].name,
                strcmp(path[0].name, "det") == 0 ? "theta" : "energy");
        return NULL;
    }
    int indexed = strcmp(path[0].name, "det") == 0;
    if(indexed && !path[0].has_index) {
        SET_ERR("detector number is needed, e.g. det[1].%s", path[1].name);
        return NULL;
    }
    if(!indexed && path[0].has_index) {
        SET_ERR("\"%s\" can not be indexed", path[0].name);
        return NULL;
    }
    if(path[1].has_index) {
        SET_ERR("\"%s.%s\" can not be indexed", path[0].name, path[1].name);
        return NULL;
    }
    const script_prop *p = prop_find(path[0].name, path[1].name);
    if(!p) {
        SET_ERR("\"%s\" has no member \"%s\" (see \"show members\")", path[0].name, path[1].name);
        return NULL;
    }
    *i = 0;
    if(indexed && det_index(s, &path[0].index, i, err)) {
        return NULL;
    }
    return p;
}

int script_prop_get(script_session *s, const script_prop *p, size_t i, script_value *out, char *err) {
    if(p->get) {
        return p->get(s, i, out, err);
    }
    char *base = prop_base(s, p, i, err);
    if(!base) {
        return -1;
    }
    void *var = base + p->offset;
    switch(p->type) {
        case JIBAL_CONFIG_VAR_UNIT:
            *out = script_value_number(*(double *)var, script_dim_from_jibal_unit_type(p->unit_type, NULL));
            return 0;
        case JIBAL_CONFIG_VAR_DOUBLE:
            *out = script_value_dimensionless(*(double *)var);
            return 0;
        case JIBAL_CONFIG_VAR_BOOL:
        case JIBAL_CONFIG_VAR_INT:
            *out = script_value_dimensionless(*(int *)var);
            return 0;
        case JIBAL_CONFIG_VAR_SIZE:
            *out = script_value_dimensionless((double)*(size_t *)var);
            return 0;
        case JIBAL_CONFIG_VAR_OPTION: {
            const char *str = "";
            for(const jibal_option *o = p->options; o && o->s; o++) { /* By value, jibal_option_get_string() assumes value == index */
                if(o->val == *(int *)var) {
                    str = o->s;
                    break;
                }
            }
            *out = script_value_string(str);
            return 0;
        }
        case JIBAL_CONFIG_VAR_STRING:
        case JIBAL_CONFIG_VAR_PATH:
            *out = script_value_string(*(char **)var ? *(char **)var : "");
            return 0;
        default:
            break;
    }
    SET_ERR("unsupported type");
    return -1;
}

int script_ns_get(script_session *s, const script_path_segment *path, size_t n, script_value *out, char *err) {
    size_t i;
    const script_prop *p = ns_resolve(s, path, n, &i, err);
    if(!p) {
        return -1;
    }
    return script_prop_get(s, p, i, out, err);
}

static int to_int(const script_value *v, double min, double max, double *out, char *err) {
    if(script_value_to_number(v, out, err)) {
        return -1;
    }
    if(*out != floor(*out) || *out < min || *out > max) {
        SET_ERR("expected an integer between %g and %g", min, max);
        return -1;
    }
    return 0;
}

int script_ns_set(script_session *s, const script_path_segment *path, size_t n, const script_value *v, char *err) {
    size_t i;
    const script_prop *p = ns_resolve(s, path, n, &i, err);
    if(!p) {
        return -1;
    }
    if(s->strict && !(p->readonly || p->get)) {
        SET_ERR("%s.%s is read-only in strict mode (\"set strict false\" allows writing)", p->ns, p->name);
        return -1;
    }
    return script_prop_set(s, p, i, v, TRUE, err);
}

int script_prop_set(script_session *s, const script_prop *p, size_t i, const script_value *v, int sanity_check, char *err) {
    const char *ns = p->ns ? p->ns : "";
    const char *name = p->ns ? p->name : p->legacy;
    if(p->readonly || p->get) {
        SET_ERR("%s%s%s is read-only", ns, *ns ? "." : "", name);
        return -1;
    }
    char *base = prop_base(s, p, i, err);
    if(!base) {
        return -1;
    }
    void *var = base + p->offset;
    double d;
    switch(p->type) {
        case JIBAL_CONFIG_VAR_UNIT: {
            script_quantity q;
            if(script_value_to_quantity(v, &q, err)) {
                return -1;
            }
            int any;
            script_dim dim = script_dim_from_jibal_unit_type(p->unit_type, &any);
            if(!any && !script_dim_equal(q.dim, dim)) {
                char d_exp[64], d_got[64];
                script_dim_to_string(dim, d_exp, sizeof(d_exp));
                script_dim_to_string(q.dim, d_got, sizeof(d_got));
                SET_ERR("%s%s%s needs %s, got %s", ns, *ns ? "." : "", name, d_exp, d_got);
                return -1;
            }
            if(sanity_check && jabs_unit_sanity_check(q.value, p->unit_type) < 0) {
                SET_ERR("value rejected");
                return -1;
            }
            *(double *)var = q.value;
            return 0;
        }
        case JIBAL_CONFIG_VAR_DOUBLE:
            if(script_value_to_number(v, &d, err)) {
                return -1;
            }
            *(double *)var = d;
            return 0;
        case JIBAL_CONFIG_VAR_BOOL: {
            int t;
            if(v->type == SCRIPT_VALUE_STRING && (strcmp(v->str, "true") == 0 || strcmp(v->str, "false") == 0)) {
                t = (strcmp(v->str, "true") == 0);
            } else if(script_value_truth(v, &t, err)) {
                return -1;
            }
            *(int *)var = t;
            return 0;
        }
        case JIBAL_CONFIG_VAR_INT:
            if(to_int(v, -2147483647.0, 2147483647.0, &d, err)) {
                return -1;
            }
            *(int *)var = (int)d;
            return 0;
        case JIBAL_CONFIG_VAR_SIZE:
            if(to_int(v, 0.0, 1e15, &d, err)) {
                return -1;
            }
            *(size_t *)var = (size_t)d;
            return 0;
        case JIBAL_CONFIG_VAR_OPTION: {
            char *str = script_value_to_string(v);
            int found = 0, value = 0;
            for(const jibal_option *o = p->options; o->s; o++) {
                if(strcmp(o->s, str) == 0) {
                    found = 1;
                    value = o->val;
                    break;
                }
                if(strncmp(o->s, str, strlen(str)) == 0) {
                    found++;
                    value = o->val;
                }
            }
            if(found != 1) {
                SET_ERR("\"%s\" is %s option for %s%s%s", str, found ? "an ambiguous" : "not a valid", ns, *ns ? "." : "", name);
                free(str);
                return -1;
            }
            free(str);
            *(int *)var = value;
            return 0;
        }
        default:
            break;
    }
    SET_ERR("%s%s%s can not be set", ns, *ns ? "." : "", name);
    return -1;
}

void script_ns_print_members(script_session *s) {
    jabs_table *t = jabs_table_new(0);
    jabs_table_column(t, "name", NULL, JABS_ALIGN_LEFT);
    jabs_table_column(t, "value", NULL, JABS_ALIGN_LEFT);
    jabs_table_column(t, "description", NULL, JABS_ALIGN_LEFT);
    for(const script_prop *p = script_props; p->name; p++) {
        if(!p->ns) {
            continue;
        }
        size_t n = (p->base == SCRIPT_PROP_BASE_DET) ? s->fit->sim->n_det : 1;
        for(size_t i = 0; i < n; i++) {
            if(p->base == SCRIPT_PROP_BASE_DET) {
                jabs_table_cell(t, "%s[%zu].%s", p->ns, i + 1, p->name);
            } else {
                jabs_table_cell(t, "%s.%s", p->ns, p->name);
            }
            script_value v;
            char err[SCRIPT_ERR_LEN];
            char *str = NULL;
            if(script_prop_get(s, p, i, &v, err) == 0) {
                str = script_value_to_string(&v);
                script_value_free(&v);
            }
            jabs_table_cell(t, "%s", str ? str : "(not available)");
            jabs_table_cell(t, "%s%s", p->help ? p->help : "", (p->readonly || p->get) ? " (read-only)" : "");
            free(str);
        }
    }
    jabs_table_print(t, MSG_INFO, NULL);
    jabs_table_free(t);
}
