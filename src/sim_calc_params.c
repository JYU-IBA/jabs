/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#include <gsl/gsl_minmax.h>
#include "jabs_debug.h"
#include "defaults.h"
#include "message.h"
#include "sim_calc_params.h"

sim_calc_params *sim_calc_params_defaults(sim_calc_params *p) {
    if(!p) {
        p = malloc(sizeof(sim_calc_params));
        p->cs_stragg_pd = NULL; /* Will be allocated by sim_calc_params_update() */
    }
    p->incident_stop_params.step = INCIDENT_STOP_STEP_DEFAULT;
    p->incident_stop_params.sigmas = INCIDENT_STOP_STEP_SIGMAS_DEFAULT;
    p->incident_stop_params.min = INCIDENT_STOP_STEP_MIN_DEFAULT;
    p->incident_stop_params.max = INCIDENT_STOP_STEP_MAX_DEFAULT;
    p->incident_stop_params.max_rel = INCIDENT_STOP_STEP_MAX_REL_DEFAULT;
    p->exiting_stop_params.step = EXITING_STOP_STEP_DEFAULT;
    p->exiting_stop_params.sigmas = EXITING_STOP_STEP_SIGMAS_DEFAULT;
    p->exiting_stop_params.min = EXITING_STOP_STEP_MIN_DEFAULT;
    p->exiting_stop_params.max = EXITING_STOP_STEP_MAX_DEFAULT;
    p->exiting_stop_params.max_rel = EXITING_STOP_STEP_MAX_REL_DEFAULT;
    p->exiting_stop_accuracy = EXITING_STOP_ACCURACY_DEFAULT;
    p->brick_width_sigmas = BRICK_WIDTH_SIGMAS_DEFAULT;
    p->brick_yield_max_variation = BRICK_YIELD_MAX_VARIATION_DEFAULT;
    p->brick_exit_threshold = TRUE;
    p->n_bricks_max = 0; /* automatic */
    p->geostragg = FALSE;
    p->beta_manual  = FALSE;
    p->ds = FALSE;
    p->ds_steps_azi = 0;
    p->ds_steps_polar = 0;
    p->ds_steps_polar_substeps = 0;
    p->ds_small_angles = DS_SMALL_ANGLES_AUTO;
    p->ds_small_angle_min = DUAL_SCATTER_SMALL_ANGLE_MIN_DEFAULT;
    p->ds_small_angle_max = DUAL_SCATTER_SMALL_ANGLE_MAX_DEFAULT;
    p->ds_small_angle_steps = 0;
    p->ds_path_cutoff = DUAL_SCATTER_PATH_CUTOFF_DEFAULT;
    p->ds_beam_loss = TRUE;
    p->ds_lateral_spread = TRUE;
    p->ds_grazing_angle = DUAL_SCATTER_GRAZING_ANGLE_DEFAULT;
    p->ds_skip_fraction = DUAL_SCATTER_SKIP_FRACTION_DEFAULT;
    p->ds_accurate = FALSE;
    p->ds_reaction_spectra = DS_REACTION_SPECTRA_INCLUDED;
    p->ms = MS_MODEL_NONE;
    p->ms_screening = MS_SCREENING_AUTO;
    p->stragg_shape = STRAGG_SHAPE_GAUSSIAN;
    p->rk4 = TRUE;
    p->nuclear_stopping = TRUE;
    p->mean_conc_and_energy = FALSE;
    p->cs_n_stragg_steps = CS_STRAGG_STEPS;
    p->rough_layer_multiplier = 1.0;
    p->sigmas_cutoff = SIGMAS_CUTOFF;
    p->gaussian_accurate = FALSE;
    p->int_cs_max_intervals = CS_CONC_MAX_INTEGRATION_INTERVALS;
    p->int_cs_accuracy = CS_CONC_INTEGRATION_ACCURACY;
    p->int_cs_stragg_max_intervals = CS_STRAGG_MAX_INTEGRATION_INTERVALS;
    p->int_cs_stragg_accuracy = CS_STRAGG_INTEGRATION_ACCURACY;
    p->cs_adaptive = FALSE;
    p->cs_energy_step_max = CS_ENERGY_STEP_MAX_DEFAULT;
    p->cs_depth_step_max = CS_DEPTH_STEP_MAX_DEFAULT;
    p->cs_stragg_step_sigmas = CS_STRAGG_STEP_FUDGE_FACTOR_DEFAULT;
    p->ds_incident_stop_step_factor = DUAL_SCATTER_INCIDENT_STOP_STEP_FACTOR_DEFAULT;
    p->reaction_file_angle_tolerance = REACTION_FILE_ANGLE_TOLERANCE_DEFAULT;
    p->bricks_skip_zero_conc_ranges = FALSE;
    p->screening_tables = FALSE;
    p->bricks_save = FALSE;
    p->mean_energy_after_reaction_accurate = FALSE;
    DEBUGSTR("New calc params created.");
    return p;
}

sim_calc_params *sim_calc_params_defaults_fast(sim_calc_params *p) {
    sim_calc_params_defaults(p);
    p->mean_conc_and_energy = TRUE;
    p->cs_n_stragg_steps = 0; /* Not used if mean_conc_and_energy == TRUE */
    p->geostragg = FALSE;
    p->rough_layer_multiplier = 0.5;
    p->sigmas_cutoff = SIGMAS_FAST_CUTOFF;
    /* RK4 with long steps is both faster and much more accurate than first-order stepping with short steps */
    p->incident_stop_params.min *= 4.0;
    p->incident_stop_params.sigmas *= 2.5;
    p->incident_stop_params.max *= 2.0;
    p->exiting_stop_params.min *= 2.5;
    p->exiting_stop_params.sigmas *= 2.5;
    p->exiting_stop_params.max *= 2.0;
    p->incident_stop_params.max_rel *= 2.0;
    p->exiting_stop_params.max_rel *= 2.0;
    p->bricks_skip_zero_conc_ranges = TRUE;
    return p;
}

sim_calc_params *sim_calc_params_defaults_accurate(sim_calc_params *p) {
    sim_calc_params_defaults(p);
    p->cs_n_stragg_steps = 0; /* Automatic (adaptive) */
    p->sigmas_cutoff += 1.0;
    p->gaussian_accurate = TRUE;
    p->cs_adaptive = TRUE;
    p->incident_stop_params.min *= 0.5;
    p->exiting_stop_params.min *= 0.5;
    p->exiting_stop_params.sigmas *= 0.5;
    p->incident_stop_params.max_rel *= 0.5;
    p->exiting_stop_params.max_rel *= 0.5;
    p->exiting_stop_accuracy = EXITING_STOP_ACCURACY_ACCURATE; /* Adaptive (Dormand-Prince) steps. Accuracy is mostly determined by max_rel above, see sim_calc_params.h. */
    p->brick_width_sigmas *= 0.25;
    p->brick_yield_max_variation *= 0.5;
    p->mean_energy_after_reaction_accurate = TRUE;
    return p;
}

sim_calc_params *sim_calc_params_defaults_brisk(sim_calc_params *p) {
    sim_calc_params_defaults(p);
    p->cs_n_stragg_steps -= 2;
    p->sigmas_cutoff -= 1.0;
    p->incident_stop_params.min *= 2.0;
    p->exiting_stop_params.sigmas *= 1.5;
    p->cs_energy_step_max *= 1.5;
    p->cs_depth_step_max *= 1.5;
    p->cs_stragg_step_sigmas = 1.25;
    p->bricks_skip_zero_conc_ranges = TRUE;
    return p;
}

sim_calc_params *sim_calc_params_defaults_improved(sim_calc_params *p) {
    sim_calc_params_defaults(p);
    p->cs_n_stragg_steps += 4;
    p->sigmas_cutoff += 0.5;
    p->gaussian_accurate = TRUE;
    p->exiting_stop_params.min *= 0.75;
    p->exiting_stop_params.sigmas *= 0.75;
    p->incident_stop_params.max_rel *= 0.75;
    p->exiting_stop_params.max_rel *= 0.75;
    p->cs_energy_step_max *= 0.75;
    p->cs_depth_step_max *= 0.75;
    p->cs_stragg_step_sigmas = 0.75;
    p->brick_width_sigmas *= 0.5;
    return p;
}

void sim_calc_params_free(sim_calc_params *p) {
    if(!p)
        return;
    prob_dist_free(p->cs_stragg_pd);
    free(p);
}

void sim_calc_params_copy(const sim_calc_params *p_src, sim_calc_params *p_dst) {
    prob_dist_free(p_dst->cs_stragg_pd);
    *p_dst = *p_src;
    p_dst->cs_stragg_pd = NULL;
}

void sim_calc_params_update(sim_calc_params *p) {
    prob_dist_free(p->cs_stragg_pd);
    if(p->mean_conc_and_energy) {
        p->cs_n_stragg_steps = 0;
    }
    p->cs_stragg_pd = prob_dist_gaussian(p->cs_n_stragg_steps);

    if(p->ds) {
        if(p->ds_steps_azi == 0) {
            p->ds_steps_azi = DUAL_SCATTER_AZI_STEPS_DEFAULT;
        }
        if(p->ds_steps_polar == 0) {
            p->ds_steps_polar = DUAL_SCATTER_POLAR_STEPS_DEFAULT;
        }
        if(p->ds_steps_polar_substeps == 0) {
            p->ds_steps_polar_substeps = DUAL_SCATTER_POLAR_SUBSTEPS_DEFAULT;
        }
        if(p->ds_small_angle_steps == 0) {
            p->ds_small_angle_steps = DUAL_SCATTER_SMALL_ANGLE_STEPS_DEFAULT;
        }
    }
}

void sim_calc_params_ds(sim_calc_params *p, int ds) {
    if(ds) {
        p->ds = TRUE;
    }
}

void sim_calc_params_ds_trajectories(sim_calc_params *p) {
    if(p->ds_accurate) {
        return;
    }
    /* Changes are relative to the current (user) settings. Dual scattering spectra are smooth, so straggling weighting of cross sections, geometric straggling and
     * accurate gaussians are not needed and exiting ion steps can be longer. Incident ion steps are not changed, since they determine the depth resolution of the
     * first scattering. Stopping (RK4, nuclear stopping) is not changed either, it is set when the workspace is initialized. */
    p->mean_conc_and_energy = TRUE;
    p->cs_n_stragg_steps = 0;
    p->cs_adaptive = FALSE;
    p->mean_energy_after_reaction_accurate = FALSE;
    p->geostragg = FALSE;
    p->gaussian_accurate = FALSE;
    p->rough_layer_multiplier *= 0.5;
    p->sigmas_cutoff = GSL_MIN_DBL(p->sigmas_cutoff, SIGMAS_FAST_CUTOFF);
    p->exiting_stop_params.min *= DUAL_SCATTER_EXITING_STEP_MULTIPLIER;
    p->exiting_stop_params.sigmas *= DUAL_SCATTER_STEP_SIGMAS_MULTIPLIER;
    p->exiting_stop_params.max *= DUAL_SCATTER_EXITING_STEP_MULTIPLIER;
    p->brick_yield_max_variation = 0.0; /* Bricks are not shortened due to yield variation */
    p->bricks_skip_zero_conc_ranges = TRUE;
}

void sim_calc_params_print(const sim_calc_params *params, jabs_msg_level msg_level) {
    if(!params)
        return;
    jabs_message(msg_level, "step for incident ions = %.3lf keV (0 = auto)\n", params->incident_stop_params.step / C_KEV);
    if(params->incident_stop_params.step == 0.0) {
        jabs_message(msg_level, "step for incident ions = %g times straggling sigma\n", params->incident_stop_params.sigmas);
        jabs_message(msg_level, "minimum step for incident ions = %.3lf keV\n", params->incident_stop_params.min / C_KEV);
        jabs_message(msg_level, "maximum step for incident ions = %.3lf keV\n", params->incident_stop_params.max / C_KEV);
        jabs_message(msg_level, "maximum step for incident ions relative to energy = %g (0 = no limit)\n", params->incident_stop_params.max_rel);
    }
    jabs_message(msg_level, "step for exiting ions = %.3lf keV (0 = auto)\n", params->exiting_stop_params.step / C_KEV);
    if(params->exiting_stop_params.step == 0.0) {
        jabs_message(msg_level, "step for exiting ions = %g times straggling sigma\n", params->exiting_stop_params.sigmas);
        jabs_message(msg_level, "minimum step for exiting ions = %.3lf keV\n", params->exiting_stop_params.min / C_KEV);
        jabs_message(msg_level, "maximum step for exiting ions = %.3lf keV\n", params->exiting_stop_params.max / C_KEV);
        jabs_message(msg_level, "maximum step for exiting ions relative to energy = %g (0 = no limit)\n", params->exiting_stop_params.max_rel);
    }
    jabs_message(msg_level, "accuracy of adaptive steps for exiting ions = %.3lf eV (0 = fixed steps)\n", params->exiting_stop_accuracy / C_EV);
    jabs_message(msg_level, "stopping RK4 = %s\n", params->rk4?"true":"false");
    jabs_message(msg_level, "nuclear stopping = %s\n", params->nuclear_stopping?"true":"false");
    if(params->n_bricks_max) {
        jabs_message(msg_level, "maximum number of bricks = %zu\n", params->n_bricks_max);
    }
    jabs_message(msg_level, "geometric broadening = %s\n", params->geostragg?"true":"false");
    jabs_message(msg_level, "multiple scattering = %s\n", ms_model_name(params->ms));
    jabs_message(msg_level, "multiple scattering screening length = %s\n", ms_screening_name(params->ms_screening));
    jabs_message(msg_level, "straggling shape = %s\n", jibal_option_get_string(stragg_shape_option, params->stragg_shape));
    jabs_message(msg_level, "brick width = %g times detector and straggling sum sigma\n", params->brick_width_sigmas);
    jabs_message(msg_level, "maximum relative variation of yield (cross section times concentration) across a brick = %g (0 = no limit)\n", params->brick_yield_max_variation);
    jabs_message(msg_level, "bricks where reaction products start or stop exiting the sample are counted partially = %s\n", params->brick_exit_threshold ? "true" : "false");
    jabs_message(msg_level, "cross section of brick determined using mean concentration and energy = %s\n", params->mean_conc_and_energy?"true":"false");
    if(!params->mean_conc_and_energy) {
        if(params->cs_adaptive) {
            jabs_message(msg_level, "cross section integration accuracy = %g\n", params->int_cs_accuracy);
        } else {
            jabs_message(msg_level, "cross section evaluation step = %g times straggling sigma\n", params->cs_stragg_step_sigmas);
            jabs_message(msg_level, "maximum energy step for cross section evaluation = %g keV\n", params->cs_energy_step_max / C_KEV);
            jabs_message(msg_level, "maximum depth step for cross section evaluation = %g tfu\n", params->cs_depth_step_max / C_TFU);
        }
        if(params->cs_n_stragg_steps == 0) {
            jabs_message(msg_level, "straggling weighting integration accuracy = %g\n", params->int_cs_stragg_accuracy);
        } else {
            jabs_message(msg_level, "straggling substeps = %zu\n", params->cs_n_stragg_steps);
        }
    }
    jabs_message(msg_level, "reaction file (R33) angle tolerance = %g deg\n", params->reaction_file_angle_tolerance / C_DEG);
    jabs_message(msg_level, "dual scattering = %s\n", params->ds ? "true" : "false");
    if(params->ds) {
        jabs_message(msg_level, "dual scattering polar steps = %i\n", params->ds_steps_polar);
        jabs_message(msg_level, "dual scattering polar substeps = %i\n", params->ds_steps_polar_substeps);
        jabs_message(msg_level, "dual scattering azimuthal steps = %i\n", params->ds_steps_azi);
        jabs_message(msg_level, "dual scattering beam loss = %s\n", params->ds_beam_loss ? "true" : "false");
        jabs_message(msg_level, "dual scattering lateral spread = %s\n", params->ds_lateral_spread ? "true" : "false");
        jabs_message(msg_level, "dual scattering grazing angle (minimum angle to surface) = %g deg\n", params->ds_grazing_angle / C_DEG);
        jabs_message(msg_level, "dual scattering skipped fraction of trajectories (smallest weights) = %g\n", params->ds_skip_fraction);
        jabs_message(msg_level, "dual scattering accurate (same parameters as single scattering) = %s\n", params->ds_accurate ? "true" : "false");
        jabs_message(msg_level, "dual scattering in reaction spectra = %s\n", jibal_option_get_string(ds_reaction_spectra_option, params->ds_reaction_spectra));
        jabs_message(msg_level, "dual scattering small angle maximum (both angles at least this are always included) = %g deg\n", params->ds_small_angle_max / C_DEG);
        jabs_message(msg_level, "dual scattering small angles = %s\n", jibal_option_get_string(ds_small_angles_option, params->ds_small_angles));
        if(params->ds_small_angles != DS_SMALL_ANGLES_FALSE) {
            jabs_message(msg_level, "dual scattering small angle minimum = %g deg\n", params->ds_small_angle_min / C_DEG);
            jabs_message(msg_level, "dual scattering small angle polar steps = %i\n", params->ds_small_angle_steps);
            jabs_message(msg_level, "dual scattering path length cutoff = %g\n", params->ds_path_cutoff);
        }
    }
}
