/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#include <string.h>
#include <assert.h>
#include "jabs_debug.h"
#include "defaults.h"
#include "generic.h"
#include "message.h"
#include "simulation_workspace.h"
#include "spectrum.h"
#include "pileup.h"


void sim_workspace_init_reactions(sim_workspace *ws) {
    const simulation *sim = ws->sim;
    ws->reactions = calloc(sim->n_reactions, sizeof (sim_reaction *));
    for(size_t i_reaction = 0; i_reaction < sim->n_reactions; i_reaction++) {
        ws->reactions[i_reaction] = sim_reaction_init(sim->sample, ws->det, sim->reactions[i_reaction], ws->n_channels, ws->n_bricks, ws->params->ds);
        ws->n_reactions++;
    }
}

void sim_workspace_calculate_number_of_bricks(sim_workspace *ws) {
    size_t n_bricks = 0;
    const detector *det = ws->det;
    const simulation *sim = ws->sim;
    if(ws->params->n_bricks_max) {
        n_bricks = ws->params->n_bricks_max;
    } else {
        if(det->type == DETECTOR_ENERGY) {
            double E_min = GSL_MAX_DBL(ws->params->incident_stop_params.min, ws->params->brick_width_sigmas * sqrt(detector_resolution(ws->det, sim->beam_isotope, sim->beam_E))); /* Trying to guesstimate a lower limit for incident ion energy steps */
            n_bricks = (int) ceil(sim->beam_E / E_min) + ws->sample->n_ranges;
            if(ws->params->incident_stop_params.step > 0.0) { /* Fixed incident steps => see if we get a bigger number */
                size_t n_bricks_incident_steps = (int) ceil(sim->beam_E / ws->params->incident_stop_params.step) + ws->sample->n_ranges;
                n_bricks = (n_bricks > n_bricks_incident_steps) ? n_bricks : n_bricks_incident_steps;
            }
        } else { /* TODO: maybe something more clever is needed here :) */
            n_bricks = BRICKS_DEFAULT;
        }
        if(n_bricks > BRICKS_MAX) {
            n_bricks = BRICKS_MAX;
            jabs_message(MSG_WARNING,  "Number of bricks limited to %zu.\n", n_bricks);
        }
    }
    ws->n_bricks = n_bricks;
    DEBUGMSG("Number of bricks in workspace: %zu", n_bricks);
}

screening_model *sim_workspace_screening_incident_new(const sim_workspace *ws) { /* Model is cs_ds (sim_cs_ds()) */
    const simulation *sim = ws->sim;
    const sample *sample = ws->sample;
    const jabs_reaction_cs cs = sim_cs_ds(sim);
    screening_model *models = calloc(sample->n_isotopes, sizeof(screening_model));
    if(!models) {
        return NULL;
    }
    for(size_t i = 0; i < sample->n_isotopes; i++) {
        const jibal_isotope *target = sample->isotopes[i];
        if(screening_model_init(&models[i], cs, sim->beam_isotope, target)) {
            jabs_message(MSG_ERROR, "Could not initialize %s cross section for %s scattering from %s.\n", jabs_reaction_cs_to_string(cs), sim->beam_isotope->name, target->name);
            free(models);
            return NULL;
        }
    }
    return models;
}

int sim_workspace_ds_recoils_init(sim_workspace *ws) {
    const sample *sample = ws->sample;
    const jabs_reaction_cs cs = sim_cs_ds(ws->sim);
    ws->ds_recoils = NULL;
    ws->n_ds_recoils = 0;
    size_t n_erd = 0;
    for(size_t i = 0; i < ws->n_reactions; i++) {
        if(ws->reactions[i]->r->type == REACTION_ERD) {
            n_erd++;
        }
    }
    if(n_erd == 0) {
        return EXIT_SUCCESS;
    }
    ws->ds_recoils = calloc(n_erd, sizeof(ds_recoil));
    if(!ws->ds_recoils) {
        return EXIT_FAILURE;
    }
    for(size_t i = 0; i < ws->n_reactions; i++) {
        const sim_reaction *sim_erd = ws->reactions[i];
        if(sim_erd->r->type != REACTION_ERD) {
            continue;
        }
        assert(sim_erd->r->product && sim_erd->r->nucl_stop && sim_erd->r->ion_gsto); /* Borrowed by the scatterings of the recoil */
        ds_recoil *dr = &ws->ds_recoils[ws->n_ds_recoils++];
        dr->i_erd = i;
        const jibal_isotope *recoil = sim_erd->r->product;
        dr->r = calloc(2 * sample->n_isotopes, sizeof(reaction *));
        dr->sim_r = calloc(2 * sample->n_isotopes, sizeof(sim_reaction *));
        if(!dr->r || !dr->sim_r) {
            return EXIT_FAILURE;
        }
        for(size_t i_isotope = 0; i_isotope < sample->n_isotopes; i_isotope++) {
            const jibal_isotope *target = sample->isotopes[i_isotope];
            for(int alt = 0; alt <= (recoil->mass > target->mass); alt++) { /* Alternative solution exists only if m1 > m2 */
                reaction *r = reaction_make(recoil, target, alt ? REACTION_RBS_ALT : REACTION_RBS, cs);
                if(!r) {
                    return EXIT_FAILURE;
                }
                r->nucl_stop = sim_erd->r->nucl_stop; /* Borrowed, set to NULL before freeing */
                r->ion_gsto = sim_erd->r->ion_gsto;
                dr->r[dr->n] = r;
                dr->sim_r[dr->n] = sim_reaction_init(sample, ws->det, r, ws->n_channels, ws->n_bricks, TRUE);
                if(!dr->sim_r[dr->n]) {
                    dr->n++;
                    return EXIT_FAILURE;
                }
                dr->n++;
            }
        }
    }
    return EXIT_SUCCESS;
}

void sim_workspace_ds_recoils_free(sim_workspace *ws) {
    for(size_t i = 0; i < ws->n_ds_recoils; i++) {
        ds_recoil *dr = &ws->ds_recoils[i];
        for(size_t j = 0; j < dr->n; j++) {
            sim_reaction_free(dr->sim_r[j]);
            if(dr->r[j]) {
                dr->r[j]->nucl_stop = NULL;
                dr->r[j]->ion_gsto = NULL;
            }
            reaction_free(dr->r[j]);
        }
        free(dr->r);
        free(dr->sim_r);
    }
    free(ws->ds_recoils);
    ws->ds_recoils = NULL;
    ws->n_ds_recoils = 0;
}

sim_workspace *sim_workspace_init(const jibal *jibal, const simulation *sim, const detector *det) {
    if(!jibal || !sim || !det) {
        jabs_message(MSG_ERROR,  "No JIBAL, sim or det. Guru thinks: %p, %p %p.\n", jibal, sim, det);
        return NULL;
    }
    if(!sim->sample) {
        jabs_message(MSG_ERROR,  "No sample has been set. Will not initialize workspace.\n");
        return NULL;
    }
    sim_workspace *ws = calloc(1, sizeof(sim_workspace));
    ws->jibal = jibal;
    ws->sim = sim;
    ws->emin = sim->emin;
    ws->fluence = sim->fluence;
    ws->det = det;
    ws->sample = sim->sample;
    ws->params = sim_calc_params_defaults(NULL);
    sim_calc_params_copy(sim->params,  ws->params);
    sim_calc_params_update(ws->params);
    ws->gsto = jibal->gsto;
    ws->isotopes = jibal->isotopes;
    ws->n_reactions = 0; /* Will be incremented later */

    if(sim->params->beta_manual && sim->params->ds) {
        jabs_message(MSG_WARNING,  "Manual exit angle is enabled in addition to dual scattering. This is an unsupported combination. Manual exit angle calculation will be disabled.\n");
        ws->params->beta_manual  = FALSE;
    }

    if(sim->params->beta_manual && sim->params->geostragg) {
        jabs_message(MSG_WARNING,  "Manual exit angle is enabled in addition to geometric scattering. This is an unsupported combination. Geometric straggling calculation will be disabled.\n");
        ws->params->geostragg = FALSE;
    }
    ws->ion = sim->ion; /* Shallow copy, but that is ok */
    ws->ion.E = sim->beam_E;
    ws->ion.S = pow2(sim->beam_E_broad / C_FWHM);

    if(detector_sanity_check(det)) {
        jabs_message(MSG_ERROR, "Detector \"%s\" failed sanity check!\n", det->name);
        free(ws);
        return NULL;
    }

    sim_workspace_recalculate_n_channels(ws, ws->sim);

    if(ws->n_channels == 0) {
        jabs_message(MSG_ERROR,  "Number of channels in workspace is zero. Aborting initialization.\n");
        free(ws);
        return NULL;
    }

    if(detector_calibrations_check(det, ws->n_channels)) {
        jabs_message(MSG_ERROR, "Detector \"%s\" failed sanity check!\n", det->name);
        free(ws);
        return NULL;
    }

    const size_t n_channels_sum = detector_pileup(det) ? GSL_MIN(2 * ws->n_channels, CHANNELS_ABSOLUTE_MAX) : ws->n_channels; /* Pile-up extends to twice the highest amplitude */
    ws->histo_sum = jabs_histogram_alloc(n_channels_sum);
    if(!ws->histo_sum) {
        return NULL;
    }
    calibration_apply_to_histogram(ws->det->calibration, ws->histo_sum); /* Calibration (assuming default calibration) can be set now. */
    jabs_histogram_reset(ws->histo_sum); /* This is not necessary, since contents should be set after simulation is over (successfully). */
    if(detector_pileup(det)) {
        ws->histo_pileup = jabs_histogram_alloc(n_channels_sum);
        if(!ws->histo_pileup) {
            return NULL;
        }
        calibration_apply_to_histogram(ws->det->calibration, ws->histo_pileup);
        jabs_histogram_reset(ws->histo_pileup);
    } else {
        ws->histo_pileup = NULL;
    }
    if(ws->params->ds) {
        ws->histo_ds = jabs_histogram_alloc(ws->n_channels);
        if(!ws->histo_ds) {
            return NULL;
        }
        calibration_apply_to_histogram(ws->det->calibration, ws->histo_ds);
        jabs_histogram_reset(ws->histo_ds);
    } else {
        ws->histo_ds = NULL;
    }
    ws->ds_running = FALSE;
    ws->progress = FALSE;
    ws->ds_parallel = FALSE;

    sim_workspace_calculate_number_of_bricks(ws);
    sim_workspace_init_reactions(ws);
    if(ws->params->ds) {
        ws->screening_incident = sim_workspace_screening_incident_new(ws);
        if(!ws->screening_incident || sim_workspace_ds_recoils_init(ws)) {
            sim_workspace_free(ws);
            return NULL;
        }
    }

    if(ws->params->cs_adaptive) { /* Actually integrate, allocate workspace for this */
        DEBUGMSG("cs_n_steps = 0, allocating integration workspace w_int_cs with %zu max intervals.", ws->params->int_cs_max_intervals);
        ws->w_int_cs = gsl_integration_workspace_alloc(ws->params->int_cs_max_intervals);
    } else {
        ws->w_int_cs = NULL;
    }
    if(ws->params->cs_n_stragg_steps == 0) {
        DEBUGMSG("cs_n_stragg_steps = 0, allocating integration workspace w_int_cs_stragg with %zu max intervals.", ws->params->int_cs_stragg_max_intervals);
        ws->w_int_cs_stragg = gsl_integration_workspace_alloc(ws->params->int_cs_stragg_max_intervals);
    } else {
        ws->w_int_cs_stragg = NULL;
    }
    ws->stop.type = ws->params->nuclear_stopping ? GSTO_STO_TOT : GSTO_STO_ELE;
    ws->stop.gsto = jibal->gsto;
    ws->stop.rk4 = ws->params->rk4;
    ws->stop.accuracy = ws->params->exiting_stop_accuracy;
    ws->stop.stragg_accuracy = EXITING_STOP_STRAGG_ACCURACY;
    ws->stop.skew = (ws->params->stragg_shape == STRAGG_SHAPE_TPND);
    ws->stop.emin = ws->emin;
    ws->ms = NULL;
    ws->ms_spread = (ws->params->ms != MS_MODEL_NONE);
    if(ws->ms_spread || (ws->params->ds && ws->params->ds_lateral_spread)) {
        ws->ms = ms_model_new(ws->ms_spread ? ws->params->ms : MS_MODEL_AMSEL_TF, ws->params->ms_screening); /* Lateral spread in dual scattering also requires a model */
        if(!ws->ms) {
            jabs_message(MSG_ERROR, "Could not initialize multiple scattering model.\n");
            sim_workspace_free(ws);
            return NULL;
        }
    }
    ws->stop.ms = ws->ms_spread ? ws->ms : NULL; /* Dual scattering may enable this temporarily for lateral spread */
    ws->stop.range_tables = stop_range_tables_new();
    ws->stragg = ws->stop; /* Copy */
    ws->stragg.type = GSTO_STO_STRAGG;
    return ws;
}

void sim_workspace_free(sim_workspace *ws) {
    if(!ws)
        return;
    sim_calc_params_free(ws->params);
    for(size_t i = 0; i < ws->n_reactions; i++) {
        sim_reaction_free(ws->reactions[i]);
    }
    free(ws->reactions);
    free(ws->screening_incident);
    sim_workspace_ds_recoils_free(ws);
    gsl_integration_workspace_free(ws->w_int_cs);
    gsl_integration_workspace_free(ws->w_int_cs_stragg);
    jabs_histogram_free(ws->histo_sum);
    jabs_histogram_free(ws->histo_ds);
    jabs_histogram_free(ws->histo_pileup);
    ms_model_free(ws->ms);
    stop_range_tables_free(ws->stop.range_tables);
    free(ws);
}

void sim_workspace_recalculate_n_channels(sim_workspace *ws, const simulation *sim) { /* TODO: assumes calibration function is increasing */
    size_t n_max = CHANNELS_ABSOLUTE_MIN; /* Always simulate at least CHANNELS_ABSOLUTE_MIN channels */
    for(size_t i_reaction = 0; i_reaction < sim->n_reactions; i_reaction++) {
        const reaction *r = sim->reactions[i_reaction];
        if(!reaction_is_possible(r, ws->params, ws->det->theta)) {
            DEBUGMSG("Reaction %zu (target %s, type %s) is not possible when theta = %g deg. Skipping.", i_reaction + 1, r->target->name,
                    reaction_type_to_string(r->type), ws->det->theta / C_DEG);
            continue;
        }
        double E = reaction_product_energy(r, ws->det->theta, sim->beam_E + ws->params->sigmas_cutoff * sim->beam_E_broad / C_FWHM); /* Highest energy we could possibly reach, maybe */
        double E_safer = E + ws->params->sigmas_cutoff * sqrt(detector_resolution(ws->det, r->product, E)); /* Add resolution sigma to max energy */
        E_safer *= 1.1; /* and 10% for good measure! */
        const calibration *cal = detector_get_calibration(ws->det, r->product->Z);
        double E_old = calibration_eval(cal, n_max - 1);
        while(n_max < CHANNELS_ABSOLUTE_MAX) {
            double E_det = calibration_eval(cal, n_max);
            if(E_det < E_old) {
                DEBUGMSG("Monotonicity fail at %zu, %g keV < %g keV\n", n_max, E_det / C_KEV, E_old / C_KEV); /* This monotonicity check does not guarantee the monotonicity of all calibrations every time, so further checks are necessary */
                jabs_message(MSG_ERROR, "Could not determine number of channels required in simulation while processing reaction %zu, since calibrations must be monotonous, but channel %zu gives %.14g keV, which is less than %.14g keV on the previous channel.\n", i_reaction + 1, n_max, E_det / C_KEV, E_old / C_KEV);
                char *cal_str = calibration_to_string(cal);
                jabs_message(MSG_ERROR, "The offending calibration is currently \"%s\"\n", cal_str);
                free(cal_str);
                ws->n_channels = 0;
                return;
            }
            if(E_det > E_safer) {
                break;
            }
            E_old = E_det;
            n_max++;
        } /* Increase number of channels until we hit goal energy. */
        DEBUGMSG("Reaction %zu: %s, max E = %g keV -> %g keV after resolution and safety factor have been added, current n_max %zu (channels)",
                 i_reaction + 1, r->name, E / C_KEV, E_safer / C_KEV, n_max);
    }
    if(n_max >= CHANNELS_ABSOLUTE_MAX) {
        DEBUGMSG("Number of channels in workspace would exceed the built-in limit %i!\n", CHANNELS_ABSOLUTE_MAX);
        n_max = 0;
    }
    ws->n_channels = n_max;
    DEBUGMSG("Number of channels in workspace set to %zu", ws->n_channels);
}

void sim_workspace_calculate_sum_spectra(sim_workspace *ws) {
    const int tail = ws->det->type == DETECTOR_ENERGY && tail_params_active(&ws->det->tail); /* Tail is in energy, applied to spectra of reactions (and their dual scattering) before summing */
    for(size_t j = 0; j < ws->n_reactions; j++) {
        sim_reaction *sim_r = ws->reactions[j];
        if(sim_r->n_convolution_calls == 0 || !sim_r->histo) {
            continue;
        }
        if(tail) {
            tail_apply(sim_r->histo, &ws->det->tail);
            tail_apply(sim_r->histo_ds, &ws->det->tail);
        }
        size_t n = GSL_MIN(ws->histo_sum->n, sim_r->histo->n);
        for(size_t i = 0; i < n; i++) {
            ws->histo_sum->bin[i] += sim_r->histo->bin[i];
        }
        if(sim_r->histo_ds && ws->histo_ds) {
            n = GSL_MIN(ws->histo_ds->n, sim_r->histo_ds->n);
            for(size_t i = 0; i < n; i++) {
                ws->histo_ds->bin[i] += sim_r->histo_ds->bin[i];
                ws->histo_sum->bin[i] += sim_r->histo_ds->bin[i];
            }
        }
    }
}

int sim_workspace_calculate_pileup(sim_workspace *ws) {
    if(!ws->histo_pileup) {
        return EXIT_SUCCESS;
    }
    const detector *det = ws->det;
    double N = 0.0;
    for(size_t i = 0; i < ws->histo_sum->n; i++) {
        N += ws->histo_sum->bin[i];
    }
    pileup_params p;
    detector_pileup_params(det, &p);
    const double real_time = det->real_time > 0.0 ? det->real_time : det->live_time; /* Without real time simulated spectrum corresponds to live time */
    const double live_fraction = det->live_time / real_time;
    p.rate = N / real_time;
    pileup_result result;
    jabs_histogram_reset(ws->histo_pileup);
    if(pileup_calculate(ws->histo_sum, ws->histo_pileup, &p, &result)) {
        jabs_message(MSG_ERROR, "Pile-up calculation failed.\n");
        return EXIT_FAILURE;
    }
    jabs_histogram_scale(ws->histo_pileup, live_fraction); /* Leading pulses arrive in live time */
    jabs_histogram_scale(ws->histo_sum, live_fraction * result.scale);
    if(ws->histo_ds) {
        jabs_histogram_scale(ws->histo_ds, live_fraction * result.scale);
    }
    sim_workspace_histograms_scale(ws, live_fraction * result.scale);
    for(size_t i = 0; i < ws->histo_sum->n; i++) {
        ws->histo_sum->bin[i] += ws->histo_pileup->bin[i];
    }
    jabs_message(ws->progress ? MSG_INFO : MSG_VERBOSE, "Pile-up: count rate %.4g 1/s, pile-up events %.3lf %% of recorded events, unpiled pulses scaled by %.5lf.\n", p.rate, 100.0 * result.fraction, result.scale);
    return EXIT_SUCCESS;
}

void sim_workspace_histograms_reset(sim_workspace *ws) {
    jabs_histogram_reset(ws->histo_sum);
    if(ws->histo_ds) {
        jabs_histogram_reset(ws->histo_ds);
    }
    if(ws->histo_pileup) {
        jabs_histogram_reset(ws->histo_pileup);
    }
    for(size_t i = 0; i < ws->n_reactions; i++) {
        sim_reaction *r = ws->reactions[i];
        if(!r)
            continue;
        jabs_histogram_reset(r->histo);
        if(r->histo_ds) {
            jabs_histogram_reset(r->histo_ds);
        }
    }
}

size_t sim_workspace_histograms_calculate(sim_workspace *ws) {
    return sim_workspace_histograms_calculate_reactions(ws, ws->reactions, ws->n_reactions);
}

size_t sim_workspace_histograms_calculate_reactions(sim_workspace *ws, sim_reaction **reactions, size_t n_reactions) {
    size_t n_meaningful = 0;
    for(size_t i = 0; i < n_reactions; i++) {
        sim_reaction *r = reactions[i];
        if(!r)
            continue;
        assert(r->last_brick < r->n_bricks);
        if(r->last_brick == 0) {
            continue;
        }
        bricks_calculate_sigma(ws->det, r->p.isotope, r->bricks, r->last_brick);
        const calibration *c = detector_get_calibration(ws->det, r->p.Z);
#ifdef DEBUG_BRICK_OUTPUT
        fprintf(stdout, "BRICK #Reaction %zu: %s, last brick %zu\n", i + 1, r->r->name, r->last_brick);
#endif
        double scale = ws->fluence * ws->det->solid * r->r->yield;
        jabs_histogram *h = (ws->ds_running && r->histo_ds) ? r->histo_ds : r->histo; /* Dual scattering trajectories have their own histograms */
        bricks_convolute(h, c, r->bricks, r->last_brick, scale, ws->params->sigmas_cutoff, ws->emin, ws->params->gaussian_accurate);
#ifdef DEBUG_BRICK_OUTPUT
        fprintf(stdout, "BRICK \nBRICK \n");
#endif
        r->n_convolution_calls++;
        n_meaningful++;
    }
    return n_meaningful;
}

void sim_workspace_histograms_scale(sim_workspace *ws, double scale) {
    for(size_t i = 0; i < ws->n_reactions; i++) {
        sim_reaction *r = ws->reactions[i];
        if(!r || !r->histo)
            continue;
        jabs_histogram_scale(r->histo, scale);
        if(r->histo_ds) {
            jabs_histogram_scale(r->histo_ds, scale);
        }
    }
}


int sim_workspace_print_spectra(const result_spectra *spectra, const char *filename, int cl) {
    char sep = ' ';
    if(!spectra || spectra->n_spectra == 0) {
        jabs_message(MSG_ERROR, "No spectra!\n");
        return EXIT_FAILURE;
    }
    jabs_histogram *h_sum = result_spectra_simulated_histo(spectra);
    jabs_histogram *h_exp = result_spectra_experimental_histo(spectra);
    if(!h_sum) {
        jabs_message(MSG_ERROR, "No simulated spectrum!\n");
        return EXIT_FAILURE;
    }
    FILE *f = fopen_file_or_stream(filename, "w");
    if(!f) {
        jabs_message(MSG_ERROR, "Could not open file \"%s\" for writing.\n", filename);
        return EXIT_FAILURE;
    }
    if(filename) {
        if(strncmp(jabs_file_extension_const(filename), ".csv", 4) == 0) { /* For CSV: print header line */
            sep = ','; /* and set the separator! */
            fprintf(f, "\"Channel\",\"Energy (keV)\"");
            for(size_t i_spectrum = 0; i_spectrum < spectra->n_spectra; i_spectrum++) {
                if(!cl && (i_spectrum == RESULT_SPECTRA_UNCERTAINTY_NEGATIVE || i_spectrum == RESULT_SPECTRA_UNCERTAINTY_POSITIVE)) { /* Don't output confidence limits if cl is false */
                    continue;
                }
                fprintf(f, ",\"%s\"", spectra->s[i_spectrum].name);
            }
            fprintf(f, "\n");
        }
    }
    size_t n_ch;
    double *range;
    if(h_exp && h_exp->n > h_sum->n) { /* Energy for output is taken from experimental spectrum if it exists and extends to higher energy than simulated spectrum */
        range = h_exp->range;
        n_ch = h_exp->n;
    } else {
        range = h_sum->range;
        n_ch = h_sum->n;
    }
    for(size_t ch = 0; ch < n_ch; ch++) {
        fprintf(f, "%zu%c%.3lf", ch, sep, range[ch] / C_KEV); /* Channel, energy. TODO: Z-specific calibration can have different energy (e.g. for a particular reaction). */
        for(size_t j = 0; j < spectra->n_spectra; j++) {
            if(!cl && (j == RESULT_SPECTRA_UNCERTAINTY_NEGATIVE || j == RESULT_SPECTRA_UNCERTAINTY_POSITIVE)) { /* Don't output confidence limits if cl is false */
                continue;
            }
            jabs_histogram *h = spectra->s[j].histo;
            if(!h || ch >= h->n) {
                fprintf(f, "%c0", sep);
            } else {
                fprintf(f, "%c%.8g", sep, h->bin[ch]);
            }
        }
        fprintf(f, "\n");
    }
    fclose_file_or_stream(f);
    return EXIT_SUCCESS;
}

int sim_workspace_print_bricks(const sim_workspace *ws, const char *filename) {
    double psr = ws->fluence * ws->det->solid;
    FILE *f = fopen_file_or_stream(filename, "w");
    if(!f) {
        return EXIT_FAILURE;
    }
    fprintf(f, "#This is a bricks file containing up to %zu reactions.\n", ws->n_reactions);
    fprintf(f, "#Each brick is convoluted with a gaussian to make an energy spectrum.\n");
    fprintf(f, "#In case of roughness, this represents the bricks of the last simulated roughness subspectrum.\n");
    fprintf(f, "#Turn roughness and DS off if you want to understand the contents of this file.\n");
    fprintf(f, "#Each brick has two edges, the high energy edge and the low energy edge.\n");
    fprintf(f, "#v indicates validity of the brick, if this is zero, brick (edge) is ignored\n");
    fprintf(f, "#\"depth\" is the depth of the low energy edge in tfu (1e15 at./cm2), thick is thickness of the brick (difference in depth to high energy edge) in the same units.\n");
    fprintf(f, "#\"E_0\" and \"S_0(el)\" are the energy and electronic energy loss straggling in keVs FWHM of the incident ion at the particular depth (low energy edge).\n");
    fprintf(f, "#\"E_r\" and \"S_r(el)\" are the same, but for the reaction product at the particular depth. For elastic scattering E_r = K * E_0.\n");
    fprintf(f, "#\"E_s\" and \"S_s(el)\" are the same, but for the reaction product at the surface (before detector foil)\n");
    fprintf(f, "#\"E(det)\" and \"S(el)\" are the same, but for the reaction product at the detector (after detector foil, if one is set).\n");
    fprintf(f, "#\"S(geo)\" is the broadening due to finite beam spot and detector size (keV FWHM) at the surface if calculated, zero otherwise.\n");
    fprintf(f, "#\"S(det)\" is the broadening due to detector resolution.\n");
    fprintf(f, "#\"S(sum)\" is the sum of all broadening (electronic, geometric and detector resolution) in keV FWHM. This is the actual broadening used for convolution.\n");
    fprintf(f, "#When convoluting, JaBS convolutes a the brick (a box from low energy to high energy edge with area of Q counts) by a gaussian with varying sigma (different S(sum) for either edge)\n");
    fprintf(f, "#\"sigma * conc\" is the concentration of the target isotope multiplied by the (straggling weighted) cross section, in mb/sr. This is representative of the entire brick.\n");
    fprintf(f, "#\"Q\" is the number of counts in the brick. It is the sigma*conc product multiplied by effective thickness of the brick (thick/cos(a)), number of incident particles and solid angle.\n");
    fprintf(f, "#dE(det) is the change of E(det) in the brick, i.e. width of brick in energy");
    fprintf(f, "#\"dE(det)/dE_0\" is the (estimate of) derivative dE(det)/dE_0. This is used to figure out the length of energy steps (incident energy, E_0) to take to get comfortable brick spacing.\n");
    fprintf(f, "#depth_reso = (thick/dE(det)) * S(sum), in FWHM tfu, i.e. estimate of depth resolution\n");
    fprintf(f, "#Thanks for reading! If you have any questions, please email Jaakko...\n\n");
    for(size_t i = 0; i < ws->n_reactions; i++) {
        const sim_reaction *r = ws->reactions[i];
        fprintf(f, "#Reaction %zu, %zu bricks.\n", i + 1, r->last_brick);
        fprintf(f, "#Reaction incident E = [%g keV, %g keV], product = [%g keV, %g keV]\n",
                r->emin_incident / C_KEV, r->emax_incident / C_KEV, r->emin_product / C_KEV, r->emax_product / C_KEV);
        if(r->last_brick == 0) {
            continue;
        }
        sim_reaction_print_bricks(f, r, psr);
        fprintf(f, "\n\n");
    }
    fclose_file_or_stream(f);
    return EXIT_SUCCESS;
}
