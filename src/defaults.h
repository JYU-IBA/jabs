/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef JABS_DEFAULTS_H
#define JABS_DEFAULTS_H

#include <jibal_units.h>

#ifdef __cplusplus
extern "C" {
#endif

#define COPYRIGHT_STRING "\n    This program is free software; you can redistribute it and/or modify \n    it under the terms of the GNU General Public License as published by\n    the Free Software Foundation; either version 2 of the License, or\n    (at your option) any later version.\n\n    See LICENSE.txt for the full license.\n\n"

#define SCRIPT_FILES_NESTED_MAX 8 /* How deep (number of levels) scripts can be nested, i.e. script file loads a script file loads a script file... */
#define SCRIPT_COMMANDS_NESTED_MAX 8 /* How deep (number of levels) script commands can be nested, i.e. script command has a subcommand, which has a subcommand... */
#define SCRIPT_COMMAND_MERGE_SORT_ARRAY_SIZE 16 /* Commands are sorted alphabetically using a merge sort, the algorithm uses a "Bottom-up" approach with a small fixed size array (can sort up to 2^SCRIPT_COMMAND_MERGE_SORT_ARRAY_SIZE elements) */
#define PROMPT "jabs> "

#define CHANNELS_ABSOLUTE_MIN 256
#define CHANNELS_MAX_DEFAULT 16384
#define CHANNELS_ABSOLUTE_MAX 131072

/* Defaults for new simulations */
#define ENERGY_DEFAULT (2.0*C_MEV)
#define ALPHA_DEFAULT (0.0*C_DEG)
#define DETECTOR_THETA_DEFAULT (165.0*C_DEG)
#define DETECTOR_PHI_DEFAULT (0.0 * C_DEG) /* IBM geometry */
#define DETECTOR_RESOLUTION_DEFAULT (15.0*C_KEV) /* FWHM */
#define DETECTOR_SOLID_DEFAULT (10.0 * C_MSR)
#define DETECTOR_DISTANCE_DEFAULT (100.0 * C_MM)
#define DETECTOR_LENGTH_DEFAULT (1000.0 * C_MM)
#define FLUENCE_DEFAULT (1.0e14)
#define E_MIN_DEFAULT (50.0*C_KEV)
#define ENERGY_SLOPE_DEFAULT (1.0*C_KEV)
#define DES_TABLE_INITIAL_ALLOC (1024)
#define DES_TABLE_MAX_SIZE (256 * DES_TABLE_INITIAL_ALLOC)
#define ENERGY_DERIVATIVE_MIN (0.1) /* dE(detected)/dE(incident) is forced to be higher or equal to this. */
#define ENERGY_DERIVATIVE_MAX (10.0)
#define BRICK_YIELD_MAX_VARIATION_DEFAULT (0.2) /* Bricks are shortened until yield (effective cross section times concentration) varies at most this much (relative to mean) across a brick. Zero: no limit. */
#define BRICK_YIELD_SAMPLES (5) /* Number of yield evaluations across a brick, when brick_yield_max_variation is used */
#define BRICK_YIELD_REFINE_MAX (16.0) /* Bricks are shortened at most by this factor due to yield variation */
#define BRICK_YIELD_STRAGG_MIN (1.0 * C_EV) /* Energy spread (standard deviation) of incident ions below which cross section is not averaged over the energy distribution when determining yield variation */
#define BRICK_WIDTH_SIGMAS_DEFAULT (2.0) /* Attempt to make bricks width energy difference equal to this many times the detector resolution and straggling sigmas combined (in quadrature (variances)) */
#define INCIDENT_STOP_STEP_DEFAULT (0.0*C_KEV) /* Zero is automatic */
#define INCIDENT_STOP_STEP_SIGMAS_DEFAULT (1.0)
#define INCIDENT_STOP_STEP_MIN_DEFAULT (0.5 * C_KEV) /* Default minimum stopping step. */
#define INCIDENT_STOP_STEP_MAX_DEFAULT (50.0 * C_KEV) /* Default maximum stopping step.  */
#define INCIDENT_STOP_STEP_MAX_REL_DEFAULT (0.1) /* Default maximum stopping step relative to energy */
#define EXITING_STOP_STEP_DEFAULT (0.0*C_KEV) /* Zero is automatic */
#define EXITING_STOP_STEP_SIGMAS_DEFAULT (5.0)
#define EXITING_STOP_STEP_MIN_DEFAULT (20.0 * C_KEV) /* Default minimum stopping step. */
#define EXITING_STOP_STEP_MAX_DEFAULT (250.0 * C_KEV) /* Default maximum stopping step.  */
#define EXITING_STOP_STEP_MAX_REL_DEFAULT (0.1) /* Default maximum stopping step relative to energy */
#define EXITING_STOP_ACCURACY_DEFAULT (0.0 * C_EV) /* Energy error tolerance per adaptive step of exiting ions, zero for fixed steps */
#define EXITING_STOP_ACCURACY_ACCURATE (1.0 * C_EV) /* Energy error tolerance per adaptive step of exiting ions in the accurate preset */
#define EXITING_STOP_STRAGG_ACCURACY (1e-3) /* Relative straggling (variance) error tolerance per adaptive step of exiting ions */
#define STOP_STEP_DEPTH_FALLBACK (100.0 * C_TFU) /* If stop step can't be determined using stopping reliable, do a maximum of this */
#define STOP_STEP_MINIMUM_STOPPING (0.1 * C_EV_TFU) /* Stopping below this is suspicious */
#define STOP_STEP_ABSOLUTE_MINIMUM_STEP (1.0 * C_TFU) /* In some cases smaller steps are taken, such as when approaching layer boundaries, but otherwise this should be smallest sanity check step. */
#define STOP_K3_R_NEGLIGIBLE (20.0) /* Skewed straggling: mean T_max / variance of electronic energy loss above which the cutoff of free-electron collisions (< 3e-9 T_max) is neglected */
#define STOP_RANGE_TABLE_DLNE (0.01) /* Spacing of nodes in ln(E) of range tables of exiting ions (see stop_range_table_make()) */
#define STOP_LAST_STEP_REMAINDER (0.01) /* Exiting ion is not considered stopped after the last step (to emin) if energy above emin is still larger than this fraction of the step */
#define BRICKS_DEFAULT (1000)
#define BRICKS_MAX (10000)
#define SIMULATE_WARNING_LIMIT 10 /* Allowed number of non-critical warnings for each run of simulate() */
/* Other constants */
#define E_MIN (10.0 * C_KEV) /* Absolute minimum for everything */
#define E_MAX (1000.0*C_MEV) /* Absolute maximum for everything */
#define DEPTH_TOLERANCE (1.0e-6 * C_TFU)
#define ROUGH_TOLERANCE (0.1 * C_TFU) /* Roughness below this is equivalent to none */
#define CONC_TOLERANCE (1.0e-7)
#define GAMMA_ROUGHNESS_STEPS 21
#define GAMMA_ROUGHNESS_SIGMAS (4.0)
#define ROUGHNESS_SUBSPECTRA_MAXIMUM 99
#define CS_STRAGG_STEPS 7 /* Number of steps used when weighting cross section by straggling. Odd numbers preferred. */
#define DUAL_SCATTER_POLAR_STEPS_DEFAULT 21
#define DUAL_SCATTER_POLAR_SUBSTEPS_DEFAULT 9
#define DUAL_SCATTER_AZI_STEPS_DEFAULT 15
#define DUAL_SCATTER_INCIDENT_STOP_STEP_FACTOR_DEFAULT (1.0)
#define DUAL_SCATTER_GRAZING_ANGLE_DEFAULT (0.06 * C_DEG) /* Dual scattering trajectories (between first and second scattering) closer than this angle to the sample surface are not calculated */
#define DUAL_SCATTER_PROGRESS_INTERVAL (1.0) /* Seconds between progress updates of dual scattering (in terminal) */
#define DUAL_SCATTER_SKIP_FRACTION_DEFAULT (0.0) /* Dual scattering trajectories with smallest weights, accounting for this fraction of total weight at each depth, are not calculated (Barradas, NIMB 225 (2004) 318) */
#define DUAL_SCATTER_GRAZING_ANGLE_MIN (0.01 * C_DEG) /* Lower limit for the grazing angle, paths parallel to the surface can not be calculated */
#define DUAL_SCATTER_SAMPLE_ALPHA_POLAR (0.7548776662466927) /* Additive recurrence constants (R2 sequence) for offsets of polar and azimuthal sample points */
#define DUAL_SCATTER_SAMPLE_ALPHA_AZI (0.5698402909980532)
#define DUAL_SCATTER_SAMPLE_SHIFT_POLAR (0.6180339887498949) /* Shifts of the sample point sequences between consecutive polar angle bins (golden ratio and silver ratio conjugates) */
#define DUAL_SCATTER_SAMPLE_SHIFT_AZI (0.4142135623730950)
#define DUAL_SCATTER_EXITING_STEP_MULTIPLIER (1.5) /* Minimum and maximum exiting ion step in dual scattering trajectories, relative to single scattering */
#define DUAL_SCATTER_STEP_SIGMAS_MULTIPLIER (1.5) /* Exiting ion steps (in straggling sigmas) in dual scattering trajectories, relative to single scattering */
#define DUAL_SCATTER_SMALL_ANGLE_MAX_DEFAULT (20.0 * C_DEG) /* Trajectories with both scattering angles at least this are always considered dual scattering, smaller angles are small (Barradas, NIMB 225 (2004) 318) */
#define DUAL_SCATTER_SMALL_ANGLE_MIN_DEFAULT (2.0 * C_DEG) /* Smallest scattering angle considered when small angles are enabled (Barradas, NIMB 225 (2004) 318) */
#define DUAL_SCATTER_SMALL_ANGLE_MIN_LIMIT (0.1 * C_DEG) /* Smaller angles from IDF files are replaced by this */
#define DUAL_SCATTER_SMALL_ANGLE_STEPS_DEFAULT 10 /* Number of (logarithmic) polar steps between small angle minimum and maximum */
#define DES_BEAM_LOSS_ANGLE_STEPS 48 /* Integration steps of total dual scattering cross section, logarithmic in angle */
#define DUAL_SCATTER_PATH_CUTOFF_DEFAULT (1.5) /* Trajectories with one small scattering angle must have path length differing from the corresponding single scattering trajectory by this factor */
#define MS_HWHM_MAX_FRACTION (0.5) /* Multiple scattering theory fails at large energy losses. HWHM of multiple scattering energy spread is limited to this fraction of detected energy. */
#define MS_SIGMA_MAX_FRACTION (1.0) /* Standard deviation of each component of multiple scattering energy spread mixture is limited to this fraction of detected energy */
#define BRICK_MS_COMPONENT_CUTOFF (1.0e-6) /* Components of multiple scattering mixture are convoluted to a range where weight times gaussian is above this */
#define BRICK_MS_HWHM_CHANGE_PER_SIGMA (0.25) /* Bricks are shortened until relative change of multiple scattering HWHM across a brick is at most this times brick_width_sigmas */
#define BRICK_MS_REFINE_MAX (16.0) /* Bricks are shortened at most by this factor due to change of multiple scattering energy spread, the first brick is always shortened by this factor */
#define BRICK_SPLIT_SIGMA_STEP (0.25) /* Bricks narrow compared to the change in energy spread are split into sub-bricks (for convolution only) so that the relative change in sigma between sub-bricks is at most this */
#define BRICK_SPLIT_MAX (8) /* Maximum number of sub-bricks in convolution */
#define BRICK_DEGENERATE_WIDTH (1.0e-3) /* Bricks narrower (in energy) than this times sigma are convoluted as gaussians */
#define FIT_ITERS_MAX 100
#define FIT_XTOL (1e-7)
#define FIT_FAST_XTOL_MULTIPLIER (1.0)
#define FIT_CHISQ_TOL (1e-6) /* Relative change in chi squared to stop fitting */
#define FIT_FAST_CHISQ_TOL (1e-4)  /* Relative change in chi squared to stop fitting (fast fitting phase). This can be quite large, as turning on better physics changes the chisq. */
#define SIGMAS_CUTOFF (5.0)
#define SIGMAS_FAST_CUTOFF (3.5)
#define CS_CONC_MAX_INTEGRATION_INTERVALS 100
#define CS_CONC_INTEGRATION_ACCURACY (1e-5)
#define CS_STRAGG_MAX_INTEGRATION_INTERVALS 100
#define CS_STRAGG_INTEGRATION_ACCURACY (1e-5)
#define CS_ENERGY_STEP_MAX_DEFAULT (10.0 * C_KEV)
#define CS_DEPTH_STEP_MAX_DEFAULT (100.0 * C_TFU)
#define CS_STRAGG_STEP_FUDGE_FACTOR_DEFAULT (2.0)
#define SCREENING_TABLE_SIZE (101)
#define REACTION_FILE_ANGLE_TOLERANCE_DEFAULT (1.0 * C_DEG)
#ifdef __cplusplus
}
#endif
#endif // JABS_DEFAULTS_H
