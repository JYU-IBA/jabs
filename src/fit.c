/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Some parts of this source file under different license, see below!

 */

/*
 * This file is based partially based around the GSL examples for nonlinear least-squares fitting. See e.g.
 * https://www.gnu.org/software/gsl/doc/html/nls.html . Please note that GSL (https://www.gnu.org/software/gsl/) is
 * is distributed under the terms of the GNU General Public License (GPL).
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <stdio.h>
#include "win_compat.h"
#include <string.h>
#include <assert.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_blas.h>

#include "jabs_debug.h"
#include "defaults.h"
#include "generic.h"
#include "jabs.h"
#include "spectrum.h"
#include "message.h"
#include "gsl_inline.h"
#include "histogram.h"
#include "fit.h"
#include "table.h"
#include "lm.h"
#include <gsl/gsl_multifit_nlinear.h> /* gsl_multifit_nlinear_covar() */
#ifdef _OPENMP
#include <omp.h>
#endif


int fit_detector(const jibal *jibal, const fit_data_det *fdd, const simulation *sim, result_spectra *spectra, gsl_vector *f) {
    detector *det = sim_det(sim, fdd->i_det);
    if(!det) {
        jabs_message(MSG_ERROR, "No detector set.\n");
        return EXIT_FAILURE;
    }
    /* Detector must be up to date (detector_update()) before this is called. This can be called in parallel (OpenMP), so shared data must not be modified here. */
    sim_workspace *ws = sim_workspace_init(jibal, sim, det);
    if(!ws) {
        jabs_message(MSG_ERROR, "Could not initialize workspace of detector %s.\n", det->name);
        return EXIT_FAILURE;
    }
    if(simulate_with_ds(ws)) {
        jabs_message(MSG_ERROR, "Simulation of detector %s spectrum failed!\n", det->name);
        return EXIT_FAILURE;
    }
    fit_data_det_residual_vector_set(fdd, ws->histo_sum, f);
#if 0
    if(iter_call == 1) { /* TODO: give spectra (and f_iter) as pointers, set these if pointer given */
        gsl_vector_memcpy(fdd->f_iter, f); /* Copy residual vector, this can be used on later calls if fdd is not active */
    }
#endif
    if(spectra) {
        result_spectra_free(spectra);
        fit_data_spectra_copy_to_spectra_from_ws(spectra, det, fdd->exp, ws);
    }
    sim_workspace_free(ws);
    return EXIT_SUCCESS;
}

void fit_deriv_prepare_jspaces(const gsl_vector *x, fit_data *fit) {
    jacobian_space *space = fit->jspace;
    for(size_t j = 0; j < fit->fit_params->n_active; j++) { /* Make copies of sim (shallow) with deep copies of detector and sample. This way we can parallelize. */
        jacobian_space *spc = &space[j];
        spc->n_spectra_calculated = 0;
        fit_variable *var = spc->var;
        double xj = gsl_vector_get(x, j);
        double delta = fit->h_df * GSL_MAX_DBL(fabs(fit_variable_value_from_x(var, xj)) / var->scale, 1.0);
        if(fit->h_x && fit->h_x[j] > 0.0) {
            delta = fit->h_x[j];
        }
        if(fit->df_backward) {
            delta = -delta;
        }
        double value = var->value_orig + (xj + delta) * var->scale; /* Not clamped */
        if(value > var->max || value < var->min) { /* Other direction at a limit */
            delta = -delta;
        }
        spc->delta_inv = 1.0/delta;
        *(var->value) = fit_variable_value_from_x(var, xj + delta); /* Perturb */
        spc->sim = *fit->sim; /* Shallow copy! */
        switch(var->type) { /* Deepen the copy based on the variable */
            case FIT_VARIABLE_SAMPLE:
                spc->sim.sample = sample_from_sample_model(fit->sm);
                break;
            case FIT_VARIABLE_DETECTOR:
                spc->sim.det = spc->det;
                spc->sim.det[var->i_det] = detector_clone(fit->sim->det[var->i_det]);
                detector_update(spc->sim.det[var->i_det]); /* Here, not in parallel code (fit_detector()) */
                break;
            default:
                break;
        }
        *(var->value) = fit_variable_value_from_x(var, xj); /* Unperturb */
    }
}

void fit_deriv_cleanup_jspaces(fit_data *fit) {
    jacobian_space *space = fit->jspace;
    for(size_t j = 0; j <  fit->fit_params->n_active; j++) {
        jacobian_space *spc = &space[j];
        fit_variable *var = spc->var;
        fit->stats.n_spectra_iter += spc->n_spectra_calculated;
        switch(var->type) {
            case FIT_VARIABLE_SAMPLE:
                sample_free(spc->sim.sample);
                break;
            case FIT_VARIABLE_DETECTOR:
                detector_free(spc->sim.det[var->i_det]);
                break;
            default:
                break;
        }
    }
}

int fit_deriv_function(const gsl_vector *x, void *params, gsl_matrix *J) {
    fit_data *fit = (fit_data *) params; /* Simulation (sample, detectors) must be at x: fit_function() was called last at x */

    gsl_matrix_set_zero(J); /* We might only set parts of the Jacobian, the rest of the elements of the matrix should be zero. */

    fit_deriv_prepare_jspaces(x, fit);

    double start = jabs_clock();
    volatile int error = FALSE;
    const int n = (int) fit->fit_params->n_active;
    int n_done = 0; /* Columns of Jacobian calculated, for progress */
    const char *phase_str = fit_phase_to_str(fit->stats.phase);
    const size_t iter = fit->stats.iter;
    jabs_progress(0.0, "Fit (%s phase), iteration %zu: derivatives 0/%i", phase_str, iter, n);
    int j;
#pragma omp parallel default(none) shared(fit, J, error, n, n_done, phase_str, iter)
#pragma omp for schedule(dynamic)
    for(j = 0; j < n; j++) {
        //fprintf(stderr, "Thread id %i got %zu.\n", omp_get_thread_num(), j);
        if(error || jabs_abort_requested()) { /* An OpenMP loop can not be broken, but remaining columns are skipped */
            error = TRUE;
            continue;
        }
        jacobian_space *spc = &fit->jspace[j];
        fit_variable *var = spc->var;
        size_t i_start, i_stop;
        if(var->type == FIT_VARIABLE_DETECTOR) {
            i_start = var->i_det;
            i_stop = var->i_det;
        } else { /* All detectors */
            i_start = 0;
            i_stop = fit->sim->n_det - 1;
        }
        DEBUGMSG("Variable %s (i_v = %zu, j = %i) Jacobian. i_det = [%zu, %zu]", var->name, var->i_v, j, i_start, i_stop);
        for(size_t i_det = i_start; i_det <= i_stop; i_det++) {
            fit_data_det *fdd = &fit->fdd[i_det];
            gsl_vector_view v = gsl_vector_subvector(spc->f_param, fdd->f_offset, fdd->n_ch); /* The ROIs of this detector are a subvector of f_param (all channels in fit) */
            DEBUGMSG("Detector %zu (FDD %p), %zu ranges, offset: %zu, len: %zu", i_det, (void *) fdd, fdd->n_ranges, fdd->f_offset, fdd->n_ch);
            if(fdd->n_ranges == 0) {
                continue;
            }
            if(fit_detector(fit->jibal, fdd, &spc->sim, NULL, &v.vector)) {
                error = TRUE;
                break;
            }
            spc->n_spectra_calculated++;
            for(size_t i = 0; i < fdd->n_ch; i++) {
                double fnext = jabs_gsl_vector_get(&v.vector, i);
                double fi = jabs_gsl_vector_get(fit->f_iter, fdd->f_offset + i);
                jabs_gsl_matrix_set(J, i + fdd->f_offset, j, (fnext - fi) * spc->delta_inv);
            }
        }
#pragma omp critical(jabs_fit_progress)
        { /* Columns finish in parallel threads, progress is reported one at a time */
            n_done++;
            jabs_progress((1.0 * n_done) / n, "Fit (%s phase), iteration %zu: derivatives %i/%i", phase_str, iter, n_done, n);
        }
        if(error) {
            continue;
        }
    }
    jabs_progress_done();
    fit_deriv_cleanup_jspaces(fit);
    double end = jabs_clock();
    fit->stats.cputime_iter += (end - start);
    if(jabs_abort_requested()) {
        fit->stats.error = FIT_ERROR_ABORTED;
    } else if(error) {
        fit->stats.error = FIT_ERROR_SIMULATION;
    }
    return error ? GSL_FAILURE : GSL_SUCCESS;
}

int fit_function(const gsl_vector *x, void *params, gsl_vector *f) {
    fit_data *fit = (fit_data *) params;
    fit->stats.iter_call++;
    if(fit_parameters_set_from_vector(fit, x)) { /* This also sets some helper numbers and arrays */
        return GSL_FAILURE;
    }
    DEBUGMSG("Fit iteration %zu call %zu. Size of vector x: %zu, f: %zu. %zu active fit parameters.",
             fit->stats.iter, fit->stats.iter_call, x->size, f->size, fit->fit_params->n_active);

    if(jabs_abort_requested()) {
        fit->stats.error = FIT_ERROR_ABORTED;
        return GSL_FAILURE;
    }
    if(sim_sanity_check(fit->sim) == GSL_FAILURE) {
        fit->stats.error = FIT_ERROR_SANITY;
        return GSL_FAILURE;
    }
    sample_free(fit->sim->sample); /* TODO: this is only necessary on first call of iter and when sample specific parameters are active */
    fit->sim->sample = sample_from_sample_model(fit->sm);
    if(!fit->sim->sample) {
        fit->stats.error = FIT_ERROR_SANITY;
        return GSL_FAILURE;
    }
    for(size_t i_det = 0; i_det < fit->sim->n_det; i_det++) { /* Before simulations, which can be parallel. Jacobian (fit_deriv_function()) is always computed after this. */
        detector_update(fit->sim->det[i_det]);
    }
    double start = jabs_clock();
    volatile int error = FALSE;
    jabs_progress(-1.0, "Fit (%s phase), iteration %zu: simulating", fit_phase_to_str(fit->stats.phase), fit->stats.iter);
    if(fit->sim->n_det == 1) { /* Skip OpenMP if only one workspace */
        fit_data_det *fdd = &fit->fdd[0];
        error = fit_detector(fit->jibal, fdd, fit->sim, &fit->spectra[fdd->i_det], f); /* Spectra of every evaluation, the last one is the accepted point when the fit callback is called */
    } else {
        int i;
        const int n = (int) fit->sim->n_det;
#pragma omp parallel default(none) shared(fit, error, f, n)
#pragma omp for
        for(i = 0; i < n; i++) {
#ifdef _OPENMP
            DEBUGMSG("Thread id %i got %i.", omp_get_thread_num(), i);
#endif
            fit_data_det *fdd = &fit->fdd[i];
            if(fdd->n_ranges == 0) { /* This will NOT simulate those detectors that don't participate in fit! */
                continue;
            }
            gsl_vector_view f_det = gsl_vector_subvector(f, fdd->f_offset, fdd->n_ch);
            if(fit_detector(fit->jibal, fdd, fit->sim, &fit->spectra[fdd->i_det], &f_det.vector)) {
                error = TRUE;
            }
        }
    }
    jabs_progress_done();
    double end = jabs_clock();
    DEBUGMSG("Fit iteration %zu call %zu simulation done.", fit->stats.iter, fit->stats.iter_call);
    if(error) {
        jabs_message(MSG_ERROR, "Error in simulating (during fit).\n");
        fit->stats.error = FIT_ERROR_SIMULATION;
        return GSL_FAILURE;
    }
    fit->stats.cputime_iter += (end - start);
    fit->stats.n_evals_iter++;
    fit->stats.n_spectra_iter += fit->sim->n_det;
    DEBUGSTR("Successful fit function call.");
    return GSL_SUCCESS;
}

int fit_sanity_check(const fit_data *fit) {
    if(sample_model_sanity_check(fit->sm)) {
        return GSL_FAILURE;
    }
    if(sim_sanity_check(fit->sim)) {
        return GSL_FAILURE;
    }
    return GSL_SUCCESS;
}

int fit_parameters_set_from_vector(fit_data *fit, const gsl_vector *x) {
    DEBUGMSG("Fit iteration has %zu active parameters from a total of %zu possible.", fit->fit_params->n_active, fit->fit_params->n)
    for(size_t i = 0; i < fit->fit_params->n; i++) {
        fit_variable *var = &fit->fit_params->vars[i];
        if(!var->active) {
            continue;
        }
        *(var->value) = fit_variable_value_from_x(var, gsl_vector_get(x, var->i_v));
        if(!isfinite(*(var->value))) {
            DEBUGMSG("Fit iteration %zu, call %zu, fit variable %zu (%s) is not finite.", fit->stats.iter, fit->stats.iter_call, var->i_v, var->name);
            fit->stats.error = FIT_ERROR_SANITY;
            return GSL_FAILURE;
        }
    }
    return GSL_SUCCESS;
}

void fit_iter_stats_update(fit_data *fit, const lm_info *info) {
    fit->stats.rcond = info->rcond;
    fit->stats.chisq = info->chisq;
    fit->stats.norm = sqrt(info->chisq);
    fit->stats.chisq_dof = fit->stats.chisq / fit->dof;
    fit->stats.n_evals += fit->stats.n_evals_iter;
    fit->stats.n_spectra += fit->stats.n_spectra_iter;
    fit->stats.cputime_cumul += fit->stats.cputime_iter;
}

static jabs_table *fit_iter_stats_table(void) {
    jabs_table *t = jabs_table_new(0);
    jabs_table_column(t, "iter", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column_width(t, 4);
    jabs_table_column(t, "cond(J)", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column_width(t, 9);
    jabs_table_column(t, "|f(x)|", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column_width(t, 13);
    jabs_table_column(t, "chisq/dof", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column_width(t, 12);
    jabs_table_column(t, "evals", "cumul.", JABS_ALIGN_RIGHT);
    jabs_table_column_width(t, 7);
    jabs_table_column(t, "spectra", "cumul.", JABS_ALIGN_RIGHT);
    jabs_table_column_width(t, 7);
    jabs_table_column(t, "time cumul", "s", JABS_ALIGN_RIGHT);
    jabs_table_column_width(t, 10);
    jabs_table_column(t, "time/spectrum", "ms", JABS_ALIGN_RIGHT);
    return t;
}

void fit_iter_stats_print(const fit_stats *stats, jabs_table *t) {
    jabs_table_cell(t, "%zu", stats->iter);
    jabs_table_cell(t, "%.2e", 1.0 / stats->rcond);
    jabs_table_cell(t, "%.7e", stats->norm);
    jabs_table_cell(t, "%.7lf", stats->chisq_dof);
    jabs_table_cell(t, "%zu", stats->n_evals);
    jabs_table_cell(t, "%zu", stats->n_spectra);
    jabs_table_cell(t, "%.3lf", stats->cputime_cumul);
    jabs_table_cell(t, "%.1lf", 1000.0 * stats->cputime_iter / stats->n_spectra_iter);
    jabs_table_print_rows(t, MSG_INFO, NULL);
}

void fit_stats_print(const fit_stats *stats, jabs_msg_level msg_level) {
    if(stats->chisq_dof > 0.0) {
        jabs_message(msg_level, "Final chisq/dof = %.7lf\n", stats->chisq_dof);
    }
}

int fit_data_fit_range_add(fit_data *fit_data, const roi *range) { /* Makes a deep copy */
    if(range->low == 0 && range->high == 0) {
        return EXIT_FAILURE;
    }
    if(range->high < range->low) {
        return EXIT_FAILURE;
    }
    fit_data->n_fit_ranges++;
    fit_data->fit_ranges = realloc(fit_data->fit_ranges, fit_data->n_fit_ranges * sizeof(roi));
    if(!fit_data->fit_ranges) {
        fit_data->n_fit_ranges = 0;
        return EXIT_FAILURE;
    }
    fit_data->fit_ranges[fit_data->n_fit_ranges - 1] = *range;
    qsort(fit_data->fit_ranges, fit_data->n_fit_ranges, sizeof(roi), fit_range_compare); /* Sorting by detector is important for fit residual vector to work */
    return EXIT_SUCCESS;
}

void fit_data_fit_ranges_free(fit_data *fit_data) {
    if(!fit_data)
        return;
    free(fit_data->fit_ranges);
    fit_data->fit_ranges = NULL;
    fit_data->n_fit_ranges = 0;
}

void fit_data_det_residual_vector_set(const fit_data_det *fdd, const jabs_histogram *histo_sum, gsl_vector *f) { /* Sets residual vector (f) based on histo_sum */
    size_t i_vec = 0;
    if(fdd->n_ranges == 0) {
        fprintf(stderr, "No ranges!\n");
    }
    for(size_t i_range = 0; i_range < fdd->n_ranges; i_range++) {
        const roi *range = &fdd->ranges[i_range];
        for(size_t i = range->low; i <= range->high; i++) {
            if(i >= histo_sum->n) { /* Outside range of simulated spectrum (simulated is zero) */
                jabs_gsl_vector_set(f, i_vec, fdd->exp->bin[i]);
            } else {
                jabs_gsl_vector_set(f, i_vec, fdd->exp->bin[i] - histo_sum->bin[i]);
            }
            i_vec++;
        }
    }
    DEBUGMSG("Set %zu elements of vector from %zu ranges.", i_vec, fdd->n_ranges);
}
fit_data *fit_data_new(const jibal *jibal, simulation *sim) {
    fit_data *fit = calloc(1, sizeof(fit_data));
    fit->jibal = jibal;
    fit->sim = sim;
    fit_data_exp_alloc(fit);
    fit_data_defaults(fit);
    return fit;
}

void fit_data_defaults(fit_data *f) {
    f->n_iters_max = FIT_ITERS_MAX;
    f->xtol = FIT_XTOL;
    f->chisq_tol = FIT_CHISQ_TOL;
    f->chisq_fast_tol = FIT_FAST_CHISQ_TOL;
    f->phase_start = FIT_PHASE_SLOW;
    f->phase_stop = FIT_PHASE_SLOW;
    f->cl = FALSE;
}

int fit_data_jspace_init(fit_data *fit, size_t n_channels_in_fit) {
    if(!fit || !fit->fit_params || !fit->fit_params->n_active) {
        return EXIT_FAILURE;
    }
    fit->jspace =  calloc(fit->fit_params->n_active, sizeof(jacobian_space)); /* Space for each parameter for Jacobian calculation */
    for(size_t j = 0; j < fit->fit_params->n_active; j++) {
        jacobian_space *spc = &fit->jspace[j];
        spc->var = fit_params_find_active(fit->fit_params, j);
        assert(spc->var);
        if(spc->var->type == FIT_VARIABLE_DETECTOR) {
            spc->det = calloc(fit->sim->n_det, sizeof(detector *)); /* Array for detector pointers. This overrides array in sim, so it needs to be an array, although we only use one element of it. */
        } else {
            spc->det = NULL;
        }
        spc->f_param = gsl_vector_alloc(n_channels_in_fit); /* Residuals for this parameter */
    }
    return EXIT_SUCCESS;
}

void fit_data_jspace_free(fit_data *fit) {
    if(!fit) {
        return;
    }
    for(size_t j = 0; j < fit->fit_params->n_active; j++) {
        jacobian_space *spc = &fit->jspace[j];
        free(spc->det);
        gsl_vector_free(spc->f_param);
    }
    free(fit->jspace);
    fit->jspace = NULL;
}

void fit_data_free(fit_data *fit) {
    if(!fit)
        return;
    fit_data_reset(fit);
    fit_data_exp_free(fit);
    jabs_histogram_free(fit->ref);
    fit_data_fdd_free(fit);
    for(size_t i = 0; i < fit->n_det_spectra; i++) {
        result_spectra_free(&fit->spectra[i]);
    }
    free(fit->spectra);
    free(fit);
}

void fit_data_reset(fit_data *fit) {
    if(!fit) {
        return;
    }
    fit_data_fit_ranges_free(fit);
    fit_params_free(fit->fit_params);
    fit->fit_params = NULL;
    if(fit->covar) {
        gsl_matrix_free(fit->covar);
        fit->covar = NULL;
    }
    fit_data_spectra_free(fit);
}

void fit_data_exp_reset(fit_data *fit) {
    for(size_t i = 0; i < fit->n_exp; i++) {
        jabs_histogram_free(fit->exp[i]);
        fit->exp[i] = NULL;
    }
}

void fit_data_roi_print(const fit_data *fit, const struct roi *roi) {
    if(!fit) {
        return;
    }
    jabs_histogram *histo_sim = fit_data_histo_sum(fit, roi->i_det);
    jabs_histogram *histo_exp = fit_data_exp(fit, roi->i_det);
    jabs_histogram *histo_ref = fit->ref;
    size_t n_sim = jabs_histogram_channels_in_range(histo_sim, roi->low, roi->high);
    size_t n_exp = jabs_histogram_channels_in_range(histo_exp, roi->low, roi->high);
    size_t n_ref = jabs_histogram_channels_in_range(histo_ref, roi->low, roi->high);
    double sim_cts = jabs_histogram_roi(histo_sim, roi->low, roi->high);
    double exp_cts = jabs_histogram_roi(histo_exp, roi->low, roi->high);
    double ref_cts = jabs_histogram_roi(histo_ref, roi->low, roi->high);
    const detector *det = sim_det(fit->sim, roi->i_det);

    jabs_message(MSG_INFO, "          low = %12zu\n", roi->low);
    jabs_message(MSG_INFO, "         high = %12zu\n", roi->high);
    if(det) {
        jabs_message(MSG_INFO, "        E_low = %12.3lf keV (low energy edge of bin)\n", detector_calibrated(det, JIBAL_ANY_Z, roi->low) / C_KEV);
        jabs_message(MSG_INFO, "       E_high = %12.3lf keV (high energy edge of bin)\n", detector_calibrated(det, JIBAL_ANY_Z, roi->high + 1) / C_KEV);
    }
    if(histo_sim) {
        jabs_message(MSG_INFO, "        n_sim = %12zu (number of channels)\n", n_sim);
        jabs_message(MSG_INFO, "          sim = %12.8g (number of counts)\n", sim_cts);
    }
    if(histo_exp) {
        jabs_message(MSG_INFO, "        n_exp = %12zu (number of channels)\n", n_exp);
        jabs_message(MSG_INFO, "          exp = %12.8g (number of counts)\n", exp_cts);
        jabs_message(MSG_INFO, "    sqrt(exp) = %12.5lf\n", sqrt(exp_cts));
    }
    if(histo_ref) {
        jabs_message(MSG_INFO, "        n_ref = %12zu (number of channels)\n", n_ref);
        jabs_message(MSG_INFO, "          ref = %12.8g (number of counts)\n", ref_cts);
        jabs_message(MSG_INFO, "    sqrt(ref) = %12.5lf\n", sqrt(ref_cts));
    }
    if(histo_sim && histo_exp && sim_cts > 0 && exp_cts > 0) {
        jabs_message(MSG_INFO, "      exp-sim = %12.8g\n", exp_cts - sim_cts);
        jabs_message(MSG_INFO, "      sim/exp = %12.5lf\n", sim_cts / exp_cts);
        jabs_message(MSG_INFO, "      exp/sim = %12.5lf\n", exp_cts / sim_cts);
        jabs_message(MSG_INFO, "  1/sqrt(exp) = %12.5lf%%\n", 100.0 / sqrt(exp_cts));
        jabs_message(MSG_INFO, "(exp-sim)/exp = %12.5lf%%\n", 100.0 * (exp_cts - sim_cts) / exp_cts);
    }
    if(histo_sim && histo_ref && sim_cts > 0 && ref_cts > 0) {
        jabs_message(MSG_INFO, "      ref-sim = %12g\n", ref_cts - sim_cts);
        jabs_message(MSG_INFO, "      sim/ref = %12.5lf\n", sim_cts / ref_cts);
        jabs_message(MSG_INFO, "      ref/sim = %12.5lf\n", ref_cts / sim_cts);
        jabs_message(MSG_INFO, "  1/sqrt(ref) = %12.5lf%%\n", 100.0 / sqrt(ref_cts));
        jabs_message(MSG_INFO, "(ref-sim)/ref = %12.5lf%%\n", 100.0 * (ref_cts - sim_cts) / ref_cts);
    }
}

jabs_histogram *fit_data_exp(const fit_data *fit, size_t i_det) {
    if(!fit || !fit->exp)
        return NULL;
    if(i_det >= fit->sim->n_det)
        return NULL;
    assert(fit->n_exp == fit->sim->n_det);
    return fit->exp[i_det];
}

fit_params *fit_params_all(fit_data *fit) {
    simulation *sim = fit->sim;
    sample_model *sm = fit->sm;
    if(!sim)
        return NULL;
    size_t param_name_max_len = 256; /* Laziness. We use a fixed size temporary string. snprintf is used, so no overflows should occur, but very long names may be truncated. */
    char *param_name = malloc(sizeof(char) * param_name_max_len);
    fit_params *params = fit_params_new();
    fit_variable *v;
    v = fit_params_add_parameter(params, FIT_VARIABLE_BEAM, &sim->fluence, "fluence", "", 1.0, 0); /* This must be the first parameter always, as there is a speedup in the fit routine */
    fit_variable_set_limits(v, 0.0, INFINITY);
    v = fit_params_add_parameter(params, FIT_VARIABLE_GEOMETRY, &sim->sample_theta, "alpha", "deg", C_DEG, 0);
    fit_variable_set_limits(v, -90.0 * C_DEG, 90.0 * C_DEG);
    v = fit_params_add_parameter(params, FIT_VARIABLE_BEAM, &sim->beam_E, "energy", "keV", C_KEV, 0);
    fit_variable_set_limits(v, 0.0, INFINITY);

    if(sm) {
        for(size_t i_range = 0; i_range < sm->n_ranges; i_range++) {
            sample_range *r = &(sm->ranges[i_range]);
            size_t range_index = i_range + 1; /* Human readable indexing */
            if(r->x < 0.0) { /* Don't fit anything if thickness is zero (negative shouldn't be possible) */
                continue;
            }
            if(r->rough.model != ROUGHNESS_FILE) { /* Layer thickness is not a parameter with arbitrary roughness from a file */
                snprintf(param_name, param_name_max_len, "thick%zu", range_index);
                v = fit_params_add_parameter(params, FIT_VARIABLE_SAMPLE, &(r->x), param_name, "tfu", C_TFU, 0);
                fit_variable_set_limits(v, 0.0, INFINITY);
            }

            snprintf(param_name, param_name_max_len, "yield%zu", range_index);
            v = fit_params_add_parameter(params, FIT_VARIABLE_SAMPLE, &(r->yield), param_name, "", 1.0, 0);
            fit_variable_set_limits(v, 0.0, INFINITY);

            snprintf(param_name, param_name_max_len, "yield_slope%zu", range_index); /* Per tfu */
            v = fit_params_add_parameter(params, FIT_VARIABLE_SAMPLE, &(r->yield_slope), param_name, "", 1.0, 0);
            fit_variable_set_scale(v, FIT_YIELD_SLOPE_SCALE);

            if(i_range == sm->n_ranges - 1) { /* Last range, add channeling "aliases" (=yield corrections) */
                snprintf(param_name, param_name_max_len, "channeling");
                v = fit_params_add_parameter(params, FIT_VARIABLE_SAMPLE, &(r->yield), param_name, "", 1.0, 0);
                fit_variable_set_limits(v, 0.0, INFINITY);

                snprintf(param_name, param_name_max_len, "channeling_slope");
                v = fit_params_add_parameter(params, FIT_VARIABLE_SAMPLE, &(r->yield_slope), param_name, "", 1.0, 0);
                fit_variable_set_scale(v, FIT_YIELD_SLOPE_SCALE);
            }

            snprintf(param_name, param_name_max_len, "bragg%zu", range_index);
            v = fit_params_add_parameter(params, FIT_VARIABLE_SAMPLE, &(r->bragg), param_name, "", 1.0, 0);
            fit_variable_set_limits(v, 0.0, INFINITY);

            snprintf(param_name, param_name_max_len, "stragg%zu", range_index);
            v = fit_params_add_parameter(params, FIT_VARIABLE_SAMPLE, &(r->stragg), param_name, "", 1.0, 0);
            fit_variable_set_limits(v, 0.0, INFINITY);

            if(r->rough.model == ROUGHNESS_GAMMA && r->rough.x > 0.0) {
                snprintf(param_name, param_name_max_len, "rough%zu", range_index);
                v = fit_params_add_parameter(params, FIT_VARIABLE_SAMPLE, &(r->rough.x), param_name, "tfu", C_TFU, 0);
                fit_variable_set_limits(v, 0.0, INFINITY);
                v->degenerate_at_limit = TRUE;
            }
            for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
                if(*sample_model_conc_bin(sm, i_range, i_mat) < CONC_TOLERANCE) /* Don't add fit variables for negative, zero or very low concentrations. */
                    continue;
                snprintf(param_name, param_name_max_len, "conc%zu_%s", range_index, sm->materials[i_mat]->name);
                v = fit_params_add_parameter(params, FIT_VARIABLE_SAMPLE, sample_model_conc_bin(sm, i_range, i_mat), param_name, "%", C_PERCENT, 0);
                fit_variable_set_limits(v, 0.0, INFINITY); /* Not normalized during the fit */
            }
        }
    }

    for(size_t i_det = 0; i_det < sim->n_det; i_det++) {
        detector *det = sim_det(sim, i_det);
        char *det_name = NULL;
        if(asprintf(&det_name, "det%zu_", i_det + 1) < 0) {
            return NULL;
        }
        snprintf(param_name, param_name_max_len, "%ssolid", det_name);
        v = fit_params_add_parameter(params, FIT_VARIABLE_DETECTOR, &det->solid, param_name, "msr", C_MSR, i_det);
        fit_variable_set_limits(v, 0.0, INFINITY);

        snprintf(param_name, param_name_max_len, "%stheta", det_name);
        v = fit_params_add_parameter(params, FIT_VARIABLE_DETECTOR, &det->theta, param_name, "deg", C_DEG, i_det);
        fit_variable_set_limits(v, 0.0, 180.0 * C_DEG);

        snprintf(param_name, param_name_max_len, "%sphi", det_name);
        fit_params_add_parameter(params, FIT_VARIABLE_DETECTOR, &det->phi, param_name, "deg", C_DEG, i_det);

        if(detector_pileup(det)) { /* Pile-up level is proportional to count rate, i.e. inversely proportional to live time */
            snprintf(param_name, param_name_max_len, "%slive_time", det_name);
            v = fit_params_add_parameter(params, FIT_VARIABLE_DETECTOR, &det->live_time, param_name, "s", 1.0, i_det);
            fit_variable_set_limits(v, 0.0, INFINITY);
        }

        if(det->tail.fraction > 0.0) {
            snprintf(param_name, param_name_max_len, "%stail_fraction", det_name);
            v = fit_params_add_parameter(params, FIT_VARIABLE_DETECTOR, &det->tail.fraction, param_name, "", 1.0, i_det);
            fit_variable_set_limits(v, 0.0, 1.0);
            snprintf(param_name, param_name_max_len, "%stail_length", det_name);
            v = fit_params_add_parameter(params, FIT_VARIABLE_DETECTOR, &det->tail.length, param_name, "keV", C_KEV, i_det);
            fit_variable_set_limits(v, FIT_POSITIVE_MIN * C_KEV, INFINITY);
        }
        if(det->tail.flat > 0.0) {
            snprintf(param_name, param_name_max_len, "%stail_flat", det_name);
            v = fit_params_add_parameter(params, FIT_VARIABLE_DETECTOR, &det->tail.flat, param_name, "1/keV", 1.0 / C_KEV, i_det);
            fit_variable_set_limits(v, 0.0, INFINITY);
        }

        for(int Z = JIBAL_ANY_Z; Z <= det->cal_Z_max; Z++) {
            calibration *c = detector_get_calibration(det, Z);
            if(Z != JIBAL_ANY_Z && c == det->calibration) /* No Z-specific calibration */
                continue;
            assert(c);
            size_t n = calibration_get_number_of_params(c);
            for(int i = CALIBRATION_PARAM_RESOLUTION_SLOPE; i < (int) n; i++) {
                if(i < 0 && calibration_get_param(c, i) == 0.0) {
                    DEBUGMSG("Fit variable %i omitted, since it is zero.\n", i);
                    continue;
                }
                char *calib_param_name = calibration_param_name(c->type, i);
                snprintf(param_name, param_name_max_len, "%scalib%s%s_%s",
                         det_name,
                         (Z == JIBAL_ANY_Z) ? "" : "_",
                         (Z == JIBAL_ANY_Z) ? "" : jibal_element_name(fit->jibal->elements, Z),
                         calib_param_name);
                free(calib_param_name);
                int reso = (i == CALIBRATION_PARAM_RESOLUTION); /* Unit depends on the detector type, e.g. time for ToF */
                v = fit_params_add_parameter(params, FIT_VARIABLE_DETECTOR, calibration_get_param_ref(c, i), param_name, reso ? detector_param_unit(det) : "keV", reso ? detector_param_unit_factor(det) : C_KEV, i_det);
                if(reso) { /* Zero resolution can not be simulated */
                    fit_variable_set_limits(v, FIT_POSITIVE_MIN * detector_param_unit_factor(det), INFINITY);
                    v->degenerate_at_limit = TRUE;
                }
            }
        }
        free(det_name);
    }
    free(param_name);
    return params;
}

int fit_data_fdd_init(fit_data *fit) {
    if(!fit) {
        return EXIT_FAILURE;
    }
    if(fit->fdd) {
        free(fit->fdd);
    }
    fit->fdd = calloc(fit->sim->n_det, sizeof(fit_data_det));

    for(size_t i_roi = 0; i_roi < fit->n_fit_ranges; i_roi++) { /* Loop over rois, fdds, count rois and n of channels */
        const roi *roi = &fit->fit_ranges[i_roi];
        for(size_t i_det = 0; i_det < fit->sim->n_det; i_det++) {
            fit_data_det *fdd = &fit->fdd[i_det];
            if(i_det != roi->i_det) { /* This ROI is not for this fdd */
                continue;
            }
            fdd->n_ranges++;
            fdd->n_ch += (roi->high - roi->low + 1);
        }
    }

    for(size_t i_det = 0; i_det < fit->sim->n_det; i_det++) {
        fit_data_det *fdd = &fit->fdd[i_det];
        fdd->exp = fit_data_exp(fit, i_det);
        fdd->i_det = i_det;
        fdd->det = sim_det(fit->sim, i_det);
        fdd->f_iter = gsl_vector_alloc(fdd->n_ch);
        fdd->ranges = calloc(fdd->n_ranges, sizeof(roi));
        if(fdd->n_ranges == 0) {
            DEBUGMSG("Detector %zu no ranges, length: %zu", i_det + 1, fdd->n_ch);
        }
        size_t i = 0; /* Index of fdd roi */
        size_t i_vec = 0; /* fit residual vector index at beginning of roi */
        for(size_t i_roi = 0; i_roi < fit->n_fit_ranges; i_roi++) {
            const roi *roi = &fit->fit_ranges[i_roi];
            size_t l = (roi->high - roi->low + 1);
            if(i_det != roi->i_det) {
                i_vec += l;
                continue;
            }
            if(i == 0) {
                fdd->f_offset = i_vec;
                DEBUGMSG("FDD %zu, %zu ROIs, First ROI is %zu/%zu of all, subvector offset %zu, length %zu)", i_det, fdd->n_ranges, i_roi, fit->n_fit_ranges, fdd->f_offset, fdd->n_ch);
            }
            fdd->ranges[i] = *roi;
            i++;
            i_vec += l;
        }
    }
    return EXIT_SUCCESS;
}

void fit_data_fdd_free(fit_data *fit) {
    if(!fit || !fit->fdd) {
        return;
    }
    for(size_t i_fdd = 0; i_fdd < fit->sim->n_det; i_fdd++) {
        fit_data_det *fdd = &fit->fdd[i_fdd];
        if(!fdd) {
            continue;
        }
        gsl_vector_free(fdd->f_iter);
        free(fdd->ranges);
    }
    free(fit->fdd);
    fit->fdd = NULL;
}

void fit_data_exp_alloc(fit_data *fit) {
    if(!fit) {
        return;
    }
    size_t n_alloc = fit->sim->n_det;
    if(fit->n_exp == 0) { /* This could be handled by realloc too, but this is an easy way to get null pointers as contents. */
        fit->exp = calloc(n_alloc, sizeof(jabs_histogram *));
    } else {
        fit->exp = realloc(fit->exp, sizeof(jabs_histogram *) * n_alloc);
        for(size_t i = fit->n_exp; i < n_alloc; i++) { /* Reset newly allocated space */
            fit->exp[i] = NULL;
        }
    }
    fit->n_exp = n_alloc;
}

void fit_data_exp_free(fit_data *fit) {
    if(!fit->exp)
        return;
    fit_data_exp_reset(fit);
    free(fit->exp);
    fit->exp = NULL;
    fit->n_exp = 0;
}

int fit_data_load_exp(fit_data *fit, size_t i_det, const char *filename) {
    jabs_histogram *h = spectrum_read_detector(filename, sim_det(fit->sim, i_det));
    if(!h) {
        jabs_message(MSG_ERROR, "Reading spectrum from file \"%s\" was not successful.\n", filename);
        return EXIT_FAILURE;
    }
    if(fit->exp[i_det]) {
        jabs_histogram_free(fit->exp[i_det]);
    }
    fit->exp[i_det] = h;
    return EXIT_SUCCESS;
}

int fit_data_set_sample_model(fit_data *fit, sample_model *sm_new) {
    int sanity = sample_model_sanity_check(sm_new);
    if(sanity) {
        return sanity;
    }
    sample_model_free(fit->sm);
    fit->sm = sm_new;
    if(fit->sim->n_reactions > 0) {
        jabs_message(MSG_WARNING, "Reactions were reset automatically, since the sample was changed.\n");
        sim_reactions_free(fit->sim);
    }
    return EXIT_SUCCESS;
}

jabs_histogram *fit_data_histo_sum(const fit_data *fit, size_t i_det) {
    if(!fit)
        return NULL;
    if(i_det >= fit->n_det_spectra)
        return NULL;
    if(RESULT_SPECTRA_SIMULATED > fit->spectra[i_det].n_spectra)
        return NULL;
    return result_spectra_simulated_histo(&fit->spectra[i_det]);
}

void fit_data_spectra_copy_to_spectra_from_ws(result_spectra *spectra, const detector *det, const jabs_histogram *exp, const sim_workspace *ws) {
    const ds_reaction_spectra_type ds_rs = ws->params->ds_reaction_spectra;
    const int ds = (ws->histo_ds != NULL);
    const int ds_separate = ds && ds_rs == DS_REACTION_SPECTRA_SEPARATE;
    const int pileup = (ws->histo_pileup != NULL);
    spectra->n_spectra = RESULT_SPECTRA_N_FIXED + ws->n_reactions * (ds_separate ? 2 : 1) + (ds ? 1 : 0) + (pileup ? 1 : 0); /* Simulated, experimental, confidence limits (2) + reaction spectra (+ dual scattering of each reaction) + dual scattering sum + pile-up */
    spectra->s = calloc(spectra->n_spectra, sizeof(result_spectrum));
    result_spectrum_set(&spectra->s[RESULT_SPECTRA_SIMULATED], ws->histo_sum, "Simulated", NULL, REACTION_NONE);
    result_spectrum_set(&spectra->s[RESULT_SPECTRA_EXPERIMENTAL], exp, "Experimental", NULL, REACTION_NONE);
    calibration_apply_to_histogram(det->calibration, result_spectra_experimental_histo(spectra));
    DEBUGMSG("Copying %zu spectra (%zu reactions) from ws to spectra structure.", spectra->n_spectra, ws->n_reactions);
    size_t i_spectrum = RESULT_SPECTRA_N_FIXED;
    for(size_t i = 0; i < ws->n_reactions; i++) {
        const sim_reaction *sim_r = ws->reactions[i];
        const reaction *r = sim_r->r;
        result_spectrum *s = &spectra->s[i_spectrum++];
        s->histo = jabs_histogram_clone(sim_r->histo);
        if(ds && ds_rs == DS_REACTION_SPECTRA_INCLUDED && sim_r->histo_ds) {
            for(size_t j = 0; j < s->histo->n && j < sim_r->histo_ds->n; j++) {
                s->histo->bin[j] += sim_r->histo_ds->bin[j];
            }
        }
        if(asprintf(&s->name, "%s (%s)", r->target->name, reaction_type_to_string(r->type)) < 0) {
            s->name = NULL;
        }
        s->target_isotope = r->target;
        s->type = r->type;
    }
    for(size_t i = 0; ds_separate && i < ws->n_reactions; i++) { /* Dual scattering of each reaction, after all reaction spectra */
        const sim_reaction *sim_r = ws->reactions[i];
        const reaction *r = sim_r->r;
        result_spectrum *s = &spectra->s[i_spectrum++];
        s->histo = sim_r->histo_ds ? jabs_histogram_clone(sim_r->histo_ds) : NULL;
        if(asprintf(&s->name, "%s (%s, DS)", r->target->name, reaction_type_to_string(r->type)) < 0) {
            s->name = NULL;
        }
        s->target_isotope = r->target;
        s->type = r->type;
        s->ds = TRUE;
    }
    if(ds) { /* Sum of dual scattering */
        result_spectrum *s = &spectra->s[i_spectrum++];
        result_spectrum_set(s, ws->histo_ds, "Dual scattering", NULL, REACTION_NONE);
        s->ds = TRUE;
    }
    if(pileup) { /* Pile-up is the last spectrum */
        result_spectrum_set(&spectra->s[i_spectrum], ws->histo_pileup, "Pile-up", NULL, REACTION_NONE);
    }
}

int fit_data_spectra_alloc(fit_data *fit) {
    fit_data_spectra_free(fit);
    fit->spectra = calloc(fit->sim->n_det, sizeof(result_spectra));
    if(!fit->spectra) {
        fit->n_det_spectra = 0;
        return EXIT_FAILURE;
    }
    fit->n_det_spectra = fit->sim->n_det;
    return EXIT_SUCCESS;
}

void fit_data_spectra_free(fit_data *fit) {
    if(!fit) {
        return;
    }
    for(size_t i = 0; i < fit->n_det_spectra; i++) {
        result_spectra_free(&fit->spectra[i]);
    }
    free(fit->spectra);
    fit->spectra = NULL;
    fit->n_det_spectra = 0;
}

int fit_data_add_det(fit_data *fit, detector *det) {
    if(!fit || !det)
        return EXIT_FAILURE;
    if(sim_det_add(fit->sim, det)) {
        return EXIT_FAILURE;
    }
    fit_data_exp_alloc(fit); /* Number of detectors in sim changed, let these guys know it too */
    return EXIT_SUCCESS;
}

fit_data_det *fit_data_fdd(const fit_data *fit, size_t i_det) {
    if(!fit|| !fit->fdd)
        return NULL;
    if(i_det >= fit->sim->n_det)
        return NULL;
    return &fit->fdd[i_det];
}


size_t fit_data_ranges_calculate_number_of_channels(const fit_data *fit) {
    size_t sum = 0;
    for(size_t i = 0; i < fit->n_fit_ranges; i++) {
        roi *r = &fit->fit_ranges[i];
        detector *det = sim_det(fit->sim, r->i_det);
        if(!det) {
            continue;
        }
        if(r->high >= det->channels) { /* Limited by detector. TODO: ideally ROIs should not be outside detector channels.. */
            sum += (det->channels - r->low);
        } else {
            sum += (r->high - r->low) + 1;
        }
    }
    return sum;
}

fit_stats fit_stats_init(void) {
    fit_stats s;
    s.n_evals = 0;
    s.n_evals_iter = 0;
    s.n_spectra = 0;
    s.n_spectra_iter = 0;
    s.cputime_cumul = 0.0;
    s.cputime_iter = 0.0;
    s.chisq0 = 0.0;
    s.chisq = 0.0;
    s.chisq_dof = 0.0;
    s.rcond = 0.0;
    s.iter = 0;
    s.iter_call = 0;
    s.error = FIT_ERROR_NONE;
    return s;
}

void fit_data_print(const fit_data *fit, jabs_msg_level msg_level) {
    if(!fit) {
        return;
    }
    if(fit->n_fit_ranges == 0) {
        jabs_message(MSG_ERROR, "No fit ranges.\n");
        return;
    }
    jabs_table *t = jabs_table_new(0);
    jabs_table_column(t, "range", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "detector", NULL, JABS_ALIGN_LEFT);
    jabs_table_column(t, "low ch", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "high ch", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "exp counts", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "sim counts", NULL, JABS_ALIGN_RIGHT);
    for(size_t i = 0; i < fit->n_fit_ranges; i++) {
        roi *range = &fit->fit_ranges[i];
        double exp = jabs_histogram_roi(fit_data_exp(fit, range->i_det), range->low, range->high);
        double sim = jabs_histogram_roi(fit_data_histo_sum(fit, range->i_det), range->low, range->high);
        jabs_table_cell(t, "%zu", i + 1);
        jabs_table_cell(t, "%s", detector_name(sim_det(fit->sim, range->i_det)));
        jabs_table_cell(t, "%zu", range->low);
        jabs_table_cell(t, "%zu", range->high);
        jabs_table_cell(t, "%g", exp);
        jabs_table_cell(t, "%g", sim);
    }
    jabs_table_print(t, msg_level, NULL);
    jabs_table_free(t);

    jabs_message(msg_level, "\nFit %zu ranges with %zu channels total.\n", fit->n_fit_ranges, fit_data_ranges_calculate_number_of_channels(fit));
}

static int print_jacobian(const gsl_matrix *J, const char *filename) {
    FILE *f = fopen_file_or_stream(filename, "w");
    if(!f) {
        return EXIT_FAILURE;
    }
    for(size_t i = 0; i < J->size1; i++) {
        for(size_t j = 0; j < J->size2; j++) {
            fprintf(f, " %12e", gsl_matrix_get(J, i, j));
        }
        fprintf(f, "\n");
    }
    fclose_file_or_stream(f);
    return EXIT_SUCCESS;
}

typedef struct fit_lm_context { /* Callbacks of lm_solve() */
    fit_data *fit;
    lm_workspace *w;
    jabs_table *t;
    gsl_vector *x_eval; /* Point of the last call to fit_function() */
    int eval_error; /* Error of the last trial point that could not be evaluated */
} fit_lm_context;

static lm_eval_status fit_lm_f(const gsl_vector *x, gsl_vector *f, void *data) {
    fit_lm_context *ctx = data;
    fit_data *fit = ctx->fit;
    gsl_vector_memcpy(ctx->x_eval, x);
    if(fit_function(x, fit, f) == GSL_SUCCESS) {
        return LM_EVAL_OK;
    }
    if(fit->stats.error == FIT_ERROR_ABORTED || jabs_abort_requested()) {
        fit->stats.error = FIT_ERROR_ABORTED;
        return LM_EVAL_FATAL;
    }
    ctx->eval_error = fit->stats.error ? fit->stats.error : FIT_ERROR_SIMULATION;
    fit->stats.error = FIT_ERROR_NONE; /* Trial step is rejected, fit continues */
    return LM_EVAL_FAILED;
}

static int fit_deriv_central(const gsl_vector *x, fit_data *fit, gsl_matrix *J) { /* Central differences do not use f(x), which may be off (simulated spectra have small jumps), and halve the effect of a jump on one side */
    gsl_matrix *J_back = gsl_matrix_alloc(J->size1, J->size2);
    if(!J_back) {
        return GSL_FAILURE;
    }
    int status = fit_deriv_function(x, fit, J);
    if(status == GSL_SUCCESS) {
        fit->df_backward = TRUE;
        status = fit_deriv_function(x, fit, J_back);
        fit->df_backward = FALSE;
    }
    if(status == GSL_SUCCESS) {
        gsl_matrix_add(J, J_back);
        gsl_matrix_scale(J, 0.5);
    }
    gsl_matrix_free(J_back);
    return status;
}

static void fit_covariance_free_variables(const fit_params *params, const gsl_matrix *J, gsl_matrix *covar) { /* Covariance of variables that are not at a limit, zero for others */
    gsl_matrix_set_zero(covar);
    size_t n_free = 0;
    size_t *free_index = calloc(params->n_active, sizeof(size_t));
    if(!free_index) {
        return;
    }
    for(size_t i = 0; i < params->n; i++) {
        const fit_variable *var = &params->vars[i];
        if(var->active && !var->at_limit) {
            free_index[n_free++] = var->i_v;
        }
    }
    if(n_free) {
        gsl_matrix *J_free = gsl_matrix_alloc(J->size1, n_free);
        gsl_matrix *c_free = gsl_matrix_alloc(n_free, n_free);
        for(size_t k = 0; k < n_free; k++) {
            gsl_vector_const_view col = gsl_matrix_const_column(J, free_index[k]);
            gsl_matrix_set_col(J_free, k, &col.vector);
        }
        gsl_multifit_nlinear_covar(J_free, 0.0, c_free);
        for(size_t k = 0; k < n_free; k++) {
            for(size_t l = 0; l < n_free; l++) {
                gsl_matrix_set(covar, free_index[k], free_index[l], gsl_matrix_get(c_free, k, l));
            }
        }
        gsl_matrix_free(J_free);
        gsl_matrix_free(c_free);
    }
    free(free_index);
}

static int fit_jacobian_central_weighted(fit_data *fit, const gsl_vector *x, const double *weights, gsl_matrix *J) {
    int status = fit_deriv_central(x, fit, J);
    fit->stats.n_spectra += fit->stats.n_spectra_iter;
    fit->stats.cputime_cumul += fit->stats.cputime_iter;
    fit->stats.n_spectra_iter = 0;
    fit->stats.cputime_iter = 0.0;
    for(size_t i = 0; i < J->size1; i++) {
        gsl_vector_view row = gsl_matrix_row(J, i);
        gsl_vector_scale(&row.vector, weights[i] > 0.0 ? sqrt(weights[i]) : 0.0);
    }
    return status;
}

static gsl_matrix *fit_jacobian_for_covariance(fit_data *fit, const gsl_vector *x, const double *weights, double chisq_dof) { /* Weighted Jacobian with central differences at the result, difference steps a fraction of the uncertainties. NULL on failure. Variables at a limit must be set. */
    const fit_params *params = fit->fit_params;
    const size_t p = x->size;
    gsl_matrix *J = gsl_matrix_alloc(fit->f_iter->size, p);
    double *h = calloc(p, sizeof(double)); /* Zero: default step */
    if(!J || !h) {
        gsl_matrix_free(J);
        free(h);
        return NULL;
    }
    const double c = GSL_MAX_DBL(1.0, sqrt(chisq_dof));
    int status = GSL_SUCCESS;
    for(int i_jac = 0; i_jac < FIT_COV_JACOBIANS; i_jac++) {
        fit->h_x = h;
        status = fit_jacobian_central_weighted(fit, x, weights, J);
        fit->h_x = NULL;
        if(status != GSL_SUCCESS || i_jac == FIT_COV_JACOBIANS - 1) {
            break;
        }
        fit_covariance_free_variables(params, J, fit->covar);
        int again = FALSE;
        for(size_t i = 0; i < params->n; i++) {
            const fit_variable *var = &params->vars[i];
            if(!var->active || var->at_limit) {
                continue;
            }
            const size_t k = var->i_v;
            const double xk = gsl_vector_get(x, k);
            const double room = GSL_MIN_DBL(fit_variable_x_from_value(var, var->max) - xk, xk - fit_variable_x_from_value(var, var->min)); /* Both sides within limits */
            const double h_default = fit->h_df * GSL_MAX_DBL(fabs(fit_variable_value_from_x(var, xk)) / var->scale, 1.0);
            const double h_new = GSL_MAX_DBL(GSL_MIN_DBL(FIT_COV_STEP * c * sqrt(gsl_matrix_get(fit->covar, k, k)), 0.5 * room), h_default);
            const double h_old = h[k] > 0.0 ? h[k] : h_default;
            if(h_new > 2.0 * h_old || h_new < 0.5 * h_old) { /* Uncertainty does not match the step it was calculated with */
                again = TRUE;
            }
            h[k] = h_new;
        }
        if(!again) {
            break;
        }
        jabs_message(MSG_VERBOSE, "Jacobian for uncertainties is calculated again with difference steps of %g times the uncertainties.\n", FIT_COV_STEP);
    }
    free(h);
    if(status != GSL_SUCCESS) {
        fit->stats.error = FIT_ERROR_NONE; /* Fit itself was successful */
        jabs_message(MSG_WARNING, "Jacobian with central differences for uncertainties could not be calculated, Jacobian of the last iteration is used.\n");
        gsl_matrix_free(J);
        return NULL;
    }
    return J;
}

static lm_eval_status fit_lm_df(const gsl_vector *x, gsl_matrix *J, int careful, void *data) {
    fit_lm_context *ctx = data;
    int ok = TRUE;
    if(careful) {
        jabs_message(MSG_VERBOSE, "Steps were rejected, Jacobian is calculated again with central differences.\n");
    }
    if(careful && !gsl_vector_equal(x, ctx->x_eval)) { /* Last evaluation was a rejected trial step, simulation must be at x */
        gsl_vector *f = gsl_vector_alloc(ctx->fit->f_iter->size);
        gsl_vector_memcpy(ctx->x_eval, x);
        ok = f && fit_function(x, ctx->fit, f) == GSL_SUCCESS;
        gsl_vector_free(f);
    }
    if(ok && careful) {
        ok = (fit_deriv_central(x, ctx->fit, J) == GSL_SUCCESS);
    } else if(ok) {
        ok = (fit_deriv_function(x, ctx->fit, J) == GSL_SUCCESS);
    }
    if(ok) {
        return LM_EVAL_OK;
    }
    return ctx->fit->stats.error == FIT_ERROR_ABORTED ? LM_EVAL_FATAL : LM_EVAL_FAILED;
}

static void fit_lm_accept(const gsl_vector *x, const gsl_vector *f, void *data) {
    (void) x;
    fit_lm_context *ctx = data;
    gsl_vector_memcpy(ctx->fit->f_iter, f); /* Baseline of the Jacobian */
}

static int fit_lm_iter(const lm_info *info, void *data) {
    fit_lm_context *ctx = data;
    fit_data *fit = ctx->fit;
    fit->stats.iter = info->iter;
    fit_iter_stats_update(fit, info);
    fit_iter_stats_print(&fit->stats, ctx->t);
    fit->stats.cputime_iter = 0.0;
    fit->stats.n_evals_iter = 0;
    fit->stats.n_spectra_iter = 0;
#ifdef DEBUG
    if(fit->stats.phase > FIT_PHASE_FAST) {
        char *jacobian_filename;
        asprintf(&jacobian_filename, "jacobian_iter%zu.dat", fit->stats.iter);
        if(jacobian_filename) {
            print_jacobian(lm_jacobian(ctx->w), jacobian_filename);
            free(jacobian_filename);
        }
    }
#endif
    if(fit->fit_iter_callback && fit->fit_iter_callback(fit->stats)) {
        return 1;
    }
    if(jabs_abort_requested()) {
        return 1;
    }
    fit->stats.iter = info->iter + 1; /* Progress messages of the next iteration */
    fit->stats.iter_call = 0;
    return 0;
}

static int fit_error_from_lm(lm_status status, const fit_lm_context *ctx) {
    switch(status) {
        case LM_SUCCESS_DELTA:
            return FIT_SUCCESS_DELTA;
        case LM_SUCCESS_CHISQ:
            return FIT_SUCCESS_CHISQ;
        case LM_SUCCESS_MINIMUM:
            return FIT_SUCCESS_MINIMUM;
        case LM_SUCCESS_STALLED:
            return FIT_SUCCESS_STALLED;
        case LM_SUCCESS_ROUGH:
            return FIT_SUCCESS_ROUGH;
        case LM_ERROR_MAXITER:
            return FIT_ERROR_MAXITER;
        case LM_ERROR_NO_PROGRESS:
            return FIT_ERROR_NO_PROGRESS;
        case LM_ERROR_EVAL:
            return FIT_ERROR_EVAL;
        case LM_ERROR_INIT:
            return ctx->eval_error ? ctx->eval_error : FIT_ERROR_INIT;
        case LM_ERROR_JACOBIAN:
            return ctx->fit->stats.error ? ctx->fit->stats.error : FIT_ERROR_SIMULATION;
        case LM_ERROR_ABORTED:
            return FIT_ERROR_ABORTED;
        case LM_ERROR_FATAL:
            return ctx->fit->stats.error ? ctx->fit->stats.error : FIT_ERROR_GENERIC;
        case LM_ERROR_ALLOC:
            return FIT_ERROR_GENERIC;
    }
    return FIT_ERROR_GENERIC;
}

void fit_report_results(const fit_data *fit, const lm_workspace *w) {
    const lm_info *info = lm_get_info(w);
    jabs_message(MSG_INFO, "summary from method 'Levenberg-Marquardt'\n");
    jabs_message(MSG_INFO, "number of iterations: %zu\n", info->iter);
    jabs_message(MSG_INFO, "function evaluations: %zu\n", fit->stats.n_evals);
    jabs_message(MSG_INFO, "Jacobian evaluations: %zu\n", info->n_jacobians);
    jabs_message(MSG_INFO, "number of spectra simulated: %zu\n", fit->stats.n_spectra);
    jabs_message(MSG_INFO, "reason for stopping: %s\n", fit_error_str(fit->stats.error));
    jabs_message(MSG_INFO, "initial |f(x)| = %f\n", sqrt(fit->stats.chisq0));
    jabs_message(MSG_INFO, "final   |f(x)| = %f\n", sqrt(fit->stats.chisq));
}


int fit_variable_conc(const sample_model *sm, const fit_variable *var, size_t *i_range, size_t *i_mat) {
    for(size_t i = 0; sm && i < sm->n_ranges; i++) {
        for(size_t j = 0; j < sm->n_materials; j++) {
            if(sample_model_conc_bin(sm, i, j) == var->value) {
                *i_range = i;
                *i_mat = j;
                return TRUE;
            }
        }
    }
    return FALSE;
}

static double range_conc_sum(const sample_model *sm, size_t i_range) {
    double sum = 0.0;
    for(size_t j = 0; j < sm->n_materials; j++) {
        sum += *sample_model_conc_bin(sm, i_range, j);
    }
    return sum;
}

double fit_variable_value(const fit_data *fit, const fit_variable *var) {
    size_t i_range, i_mat;
    if(fit_variable_conc(fit->sm, var, &i_range, &i_mat)) {
        double sum = range_conc_sum(fit->sm, i_range);
        return sum > 0.0 ? *var->value / sum : 0.0;
    }
    return *var->value;
}

static void fit_variable_gradient(const fit_data *fit, const fit_params *params, const fit_variable *var, gsl_vector *g) { /* Derivatives of value with respect to active fit parameters */
    gsl_vector_set_zero(g);
    size_t i_range, i_mat;
    if(!fit_variable_conc(fit->sm, var, &i_range, &i_mat)) {
        gsl_vector_set(g, var->i_v, var->dvalue_dx);
        return;
    }
    double sum = range_conc_sum(fit->sm, i_range); /* c = w / sum */
    for(size_t k = 0; k < params->n; k++) {
        const fit_variable *v = &params->vars[k];
        size_t r, m;
        if(!v->active || !fit_variable_conc(fit->sm, v, &r, &m) || r != i_range) {
            continue;
        }
        double dc_dw = ((m == i_mat ? sum : 0.0) - *var->value) / (sum * sum);
        gsl_vector_set(g, v->i_v, gsl_vector_get(g, v->i_v) + dc_dw * v->dvalue_dx);
    }
}

gsl_matrix *fit_covariance_matrix(const fit_data *fit, const fit_params *params) {
    if(!fit->covar || !params || params->n_active != fit->covar->size1) {
        return NULL;
    }
    size_t n = params->n_active;
    gsl_matrix *G = gsl_matrix_alloc(n, n);
    gsl_vector *g = gsl_vector_alloc(n);
    for(size_t i = 0; i < params->n; i++) {
        const fit_variable *var = &params->vars[i];
        if(!var->active) {
            continue;
        }
        fit_variable_gradient(fit, params, var, g);
        gsl_matrix_set_row(G, var->i_v, g);
    }
    gsl_matrix *GC = gsl_matrix_alloc(n, n);
    gsl_matrix *cov = gsl_matrix_alloc(n, n);
    gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, G, fit->covar, 0.0, GC);
    gsl_blas_dgemm(CblasNoTrans, CblasTrans, GSL_MAX_DBL(1.0, fit->stats.chisq_dof), GC, G, 0.0, cov); /* Scaled like errors */
    gsl_matrix_free(G);
    gsl_matrix_free(GC);
    gsl_vector_free(g);
    return cov;
}

fit_params *fit_params_last(fit_data *fit, const char **changed) {
    *changed = NULL;
    const fit_params *last = fit->fit_params;
    if(!last || last->n_active == 0 || !fit->covar || fit->stats.error < 0) {
        return NULL;
    }
    fit_params *p = fit_params_all(fit);
    if(!p) {
        return NULL;
    }
    size_t n_found = 0;
    for(size_t i = 0; i < last->n; i++) {
        const fit_variable *v_last = &last->vars[i];
        if(!v_last->active) {
            continue;
        }
        fit_variable *v = NULL;
        for(size_t j = 0; j < p->n; j++) {
            if(strcmp(p->vars[j].name, v_last->name) == 0) {
                v = &p->vars[j];
                break;
            }
        }
        if(!v || *v->value != v_last->value_final) {
            *changed = v_last->name;
            fit_params_free(p);
            return NULL;
        }
        double *value = v->value;
        char *name = v->name;
        *v = *v_last;
        v->value = value;
        v->name = name;
        n_found++;
    }
    p->n_active = n_found;
    return p;
}

void fit_errors_update(fit_data *fit) {
    gsl_matrix *cov = fit_covariance_matrix(fit, fit->fit_params);
    if(!cov) {
        return;
    }
    for(size_t i = 0; i < fit->fit_params->n; i++) {
        fit_variable *var = &fit->fit_params->vars[i];
        if(!var->active) {
            continue;
        }
        var->err = sqrt(gsl_matrix_get(cov, var->i_v, var->i_v));
        var->err_rel = var->value_final != 0.0 ? fabs(var->err / var->value_final) : 0.0;
    }
    gsl_matrix_free(cov);
}

static void fit_correlation_warn(const gsl_matrix *covar, const fit_params *params) { /* Variables that can not be determined separately */
    if(!covar) {
        return;
    }
    for(size_t i = 0; i < params->n; i++) {
        const fit_variable *a = &params->vars[i];
        if(!a->active || a->at_limit) {
            continue;
        }
        for(size_t j = i + 1; j < params->n; j++) {
            const fit_variable *b = &params->vars[j];
            if(!b->active || b->at_limit) {
                continue;
            }
            double c = gsl_matrix_get(covar, a->i_v, b->i_v) / sqrt(gsl_matrix_get(covar, a->i_v, a->i_v) * gsl_matrix_get(covar, b->i_v, b->i_v));
            if(fabs(c) > FIT_CORRELATION_WARNING) {
                jabs_message(MSG_WARNING, "Fit variables %s and %s are fully correlated (%.5f), they can not be determined separately and their uncertainties are not meaningful.\n", a->name, b->name, c);
            }
        }
    }
}

void fit_correlation_print(const gsl_matrix *covar, jabs_msg_level msg_level) {
    if(!covar) {
        return;
    }
    jabs_message(msg_level, "\nCorrelation coefficients (sigma_ij/sqrt(sigma_ii*sigma_jj)) matrix:\n");
    jabs_table *t = jabs_table_new(0);
    jabs_table_column(t, "", NULL, JABS_ALIGN_RIGHT);
    for(size_t i = 0; i < covar->size1; i++) {
        char *h = NULL;
        if(asprintf(&h, "%zu", i + 1) < 0) {
            h = NULL;
        }
        jabs_table_column(t, h, NULL, JABS_ALIGN_RIGHT);
        free(h);
    }
    for(size_t i = 0; i < covar->size1; i++) {
        jabs_table_cell(t, "%zu", i + 1);
        for(size_t j = 0; j < covar->size2; j++) {
            if(j <= i) {
                jabs_table_cell(t, "%.3f", gsl_matrix_get(covar, i, j) / sqrt(gsl_matrix_get(covar, i, i) * gsl_matrix_get(covar, j, j)));
            } else {
                jabs_table_cell(t, "%s", "");
            }
        }
    }
    jabs_table_print(t, msg_level, NULL);
    jabs_table_free(t);
}

int fit_uncertainty_spectra(const fit_data *fit, const gsl_matrix *J, const gsl_matrix *covar, const gsl_vector *f, const gsl_vector *w, const char *filename) {
    FILE *f_errvec = NULL;
    if(filename) {
        f_errvec = fopen(filename, "w");
        if(!f_errvec) {
            return EXIT_FAILURE;
        }
    }
    gsl_matrix *JC = gsl_matrix_alloc(J->size1, covar->size2); /* Product of J*C */
    gsl_matrix *JCJT = gsl_matrix_alloc(J->size1, J->size1); /* Product J*C*JT */
    gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, J, covar, 0.0, JC); /* TODO: we can probably optimize these matrix multiplications, since eventually we are only interested about the diagonal */
    gsl_blas_dgemm(CblasNoTrans, CblasTrans, 1.0, JC, J, 0.0, JCJT);
    gsl_vector_view err_vec = gsl_matrix_diagonal(JCJT);
    double c = GSL_MAX_DBL(1, sqrt(fit->stats.chisq_dof));
    double c2 = c * c;
    size_t i_vec = 0;
    jabs_histogram **h_minus = calloc(fit->n_det_spectra, sizeof(jabs_histogram *));
    jabs_histogram **h_plus = calloc(fit->n_det_spectra, sizeof(jabs_histogram *));
    for(size_t i_det = 0; i_det < fit->n_det_spectra; i_det++) {
        for(size_t i_roi = 0; i_roi < fit->n_fit_ranges; i_roi++) {
            const roi *roi = &fit->fit_ranges[i_roi];
            const result_spectra *s = &(fit->spectra[i_det]);
            const jabs_histogram *sim = result_spectra_simulated_histo(s);
            if(!sim) {
                continue;
            }
            if(roi->i_det == i_det) {
                h_minus[i_det] = jabs_histogram_alloc(sim->n);
                h_plus[i_det] = jabs_histogram_alloc(sim->n);
                DEBUGMSG("Allocated uncertainty histograms for detector %zu/%zu, they have %zu channels. Pointers %p and %p.", i_det, fit->n_det_spectra, sim->n, (void *)h_minus[i_det], (void *)h_plus[i_det]);
                break; /* Only once per detector */
            }
        }
    }
    for(size_t i_roi = 0; i_roi < fit->n_fit_ranges; i_roi++) {
        const roi *roi = &fit->fit_ranges[i_roi];
        const result_spectra *s = &(fit->spectra[roi->i_det]);
        const jabs_histogram *sim = result_spectra_simulated_histo(s);
        const jabs_histogram *exp = result_spectra_experimental_histo(s);
        const jabs_histogram *h_uncertainty_low = h_minus[roi->i_det];
        const jabs_histogram *h_uncertainty_high = h_plus[roi->i_det];
        for(size_t ch = roi->low; ch <= roi->high; ch++) {
            double sim_counts = sim ? jabs_histogram_get(sim, ch) : 0.0;
            double exp_counts = exp ? jabs_histogram_get(exp, ch) : 0.0;

            double weight = gsl_vector_get(w, i_vec); /* Fit weight (1/variance, i.e. 1 / N_exp in bin) */
            double err = gsl_vector_get(&err_vec.vector, i_vec); /* Diagonal of J_w * C * J_w^T. J_w = sqrt(W) * J is the weighted Jacobian (GSL), so this is weight * Var(model), i.e. variance of the fit in units of measurement variance. */
            double var_fit = err * c2 / weight; /* Variance of the fitted model in this bin (counts^2), parameter errors propagated. Scaled like parameter errors (see fit_parameters_update()). */
            double var_meas = 1.0 / weight; /* Measurement variance in this bin (counts^2) */
            double error_fit_final = 1.96 * sqrt(var_fit); /* 1.96 sigma, standard error of the fit, 95 % CL */
            double error_prediction_final = 1.96 * sqrt(var_fit + var_meas); /*  1.96 sigma, "asymptotic standard prediction error", "reflects the standard error of the fit as well as the measurement error.", 95 % CL */
            double error_positive = sim_counts + error_prediction_final;
            double error_negative = sim_counts - error_prediction_final;
            if(error_negative < 0.0) {
                error_negative = 0.0;
            }
            if(sim && ch < sim->n) {
                h_uncertainty_high->bin[ch] = error_positive;
                h_uncertainty_low->bin[ch] = error_negative;
            }
            if(f_errvec) {
                double residuals_weighted = gsl_vector_get(f, i_vec);  /* Residuals (with weights sqrt(W)) */
                double residuals_unweighted = exp_counts - sim_counts;
                fprintf(f_errvec, "%3zu %3zu %4zu %12g %12g %12g %12g %12g %12g %12g %12g %12g %12g\n",
                        i_vec, i_roi, ch,
                        sim_counts, exp_counts,
                        residuals_unweighted, residuals_weighted,
                        weight,
                        err, error_fit_final,
                        error_prediction_final,
                        error_negative, error_positive);
            }
            i_vec++;
        }
    }
    if(f_errvec) {
        fclose(f_errvec);
    }
    gsl_matrix_free(JCJT);
    gsl_matrix_free(JC);
    for(size_t i_det = 0; i_det < fit->n_det_spectra; i_det++) {
        result_spectra *spectra = &fit->spectra[i_det];
        const detector *det = sim_det(fit->sim, i_det);
        if(h_minus[i_det]) {
            calibration_apply_to_histogram(det->calibration, h_minus[i_det]);
            result_spectrum_set(&spectra->s[RESULT_SPECTRA_UNCERTAINTY_NEGATIVE], h_minus[i_det], "Confidence limit (-)", NULL, REACTION_NONE);
            jabs_histogram_free(h_minus[i_det]);
        }
        if(h_plus[i_det]) {
            calibration_apply_to_histogram(det->calibration, h_plus[i_det]);
            result_spectrum_set(&spectra->s[RESULT_SPECTRA_UNCERTAINTY_POSITIVE], h_plus[i_det], "Confidence limit (+)", NULL, REACTION_NONE);
            jabs_histogram_free(h_plus[i_det]);
        }
    }
    free(h_minus);
    free(h_plus);
    return EXIT_SUCCESS;
}

int fit_do(fit_data *fit) {
    fit_params *fit_params = fit->fit_params;
    if(!fit_params || fit_params->n_active == 0) {
        jabs_message(MSG_ERROR, "No parameters to fit.\n");
        return EXIT_FAILURE;
    }
    if(!fit->exp) {
        jabs_message(MSG_ERROR, "No experimental spectrum to fit.\n");
        return EXIT_FAILURE;
    }
    if(!fit->n_fit_ranges) {
        jabs_message(MSG_ERROR, "No fit range(s) given, can not fit.\n");
        return EXIT_FAILURE;
    }
    for(size_t i_range = 0; i_range < fit->n_fit_ranges; i_range++) {
        roi *range = &fit->fit_ranges[i_range];
        assert(range);
        detector *det = sim_det(fit->sim, range->i_det);
        jabs_histogram *exp = fit_data_exp(fit, range->i_det);
        if(!det) {
            jabs_message(MSG_ERROR, "Detector %zu (fit range %zu) does not exist.\n", range->i_det + 1, i_range + 1);
            return EXIT_FAILURE;
        }
        if(!exp) {
            jabs_message(MSG_ERROR, "Experimental spectrum for detector %zu (fit range %zu) does not exist.\n", range->i_det + 1, i_range + 1);
            return EXIT_FAILURE;
        }
    }
    const size_t n = fit_data_ranges_calculate_number_of_channels(fit);
    const size_t p = fit_params->n_active;
    if(n < p) {
        jabs_message(MSG_ERROR, "Not enough data (%zu points) for given number of free parameters (%zu)\n", n, p);
        return -1;
    }
    fit->dof = n - p;
    fit->h_df = sqrt(GSL_DBL_EPSILON) * 10.0;
    jabs_message(MSG_INFO, "%zu channels and %zu parameters in fit, %zu degrees of %s\n", n, p, fit->dof, fit->dof < 10000 ? "freedom.":"FREEDOOOOM!!!");
    if(fit_data_jspace_init(fit, n)) {
        jabs_message(MSG_ERROR, "Could not initialize Jacobian evaluation workspace for %zu parameters.\n", fit->fit_params->n_active);
    }
    double *weights = calloc(n, sizeof(double));
    if(!weights)
        return 1;
    size_t i_w = 0;
    for(size_t i_range = 0; i_range < fit->n_fit_ranges; i_range++) {
        roi *range = &fit->fit_ranges[i_range];
        assert(range);
        jabs_histogram *exp = fit_data_exp(fit, range->i_det);
        for(size_t i = range->low; i <= range->high && i < exp->n; i++) {
            if(exp->bin[i] > 4.0) {
                weights[i_w] = 1.0 / (exp->bin[i]); /* Weight is 1/sigma^2 */
            } else {
                weights[i_w] = 1.0 / 4.0; /* sigma = 2 for N_exp <= 4 is the approximation used by SIMNRA */
            }
            i_w++;
        }
    }
#ifdef DEBUG
    fprintf(stderr, "Set %zu weights.\n", i_w);
#endif
    if(fit_data_fdd_init(fit)) {
        return EXIT_FAILURE;
    }
    assert(i_w == n);
    fit->f_iter = gsl_vector_alloc(n);
    fit->covar = gsl_matrix_alloc(fit_params->n_active, fit_params->n_active);
    gsl_vector *x = gsl_vector_alloc(fit_params->n_active);

    double *x_lo = calloc(p, sizeof(double));
    double *x_hi = calloc(p, sizeof(double));
    double *x_offset = calloc(p, sizeof(double));
    int *approach_only = calloc(p, sizeof(int));
    for(size_t i = 0; i < fit_params->n; i++) { /* Update all (including inactives) */
        fit_variable *var = &(fit_params->vars[i]);
        if(var->active && (*(var->value) < var->min || *(var->value) > var->max)) {
            jabs_message(MSG_WARNING, "Initial value of %s (%g %s) is outside its limits (%g %s to %g %s), fit starts from the limit.\n", var->name,
                         *(var->value) / var->unit_factor, var->unit, var->min / var->unit_factor, var->unit, var->max / var->unit_factor, var->unit);
            *(var->value) = GSL_MIN_DBL(GSL_MAX_DBL(*(var->value), var->min), var->max);
        }
        fit_variable_init(var);
        if(var->active && x_lo && x_hi && x_offset && approach_only) {
            x_lo[var->i_v] = fit_variable_x_from_value(var, var->min);
            x_hi[var->i_v] = fit_variable_x_from_value(var, var->max);
            x_offset[var->i_v] = var->value_orig / var->scale;
            approach_only[var->i_v] = var->degenerate_at_limit;
        }
    }

    gsl_vector_view wts = gsl_vector_view_array(weights, i_w);
    fit_lm_context ctx = {.fit = fit, .x_eval = gsl_vector_alloc(p)};
    lm_problem prob = {.n = n, .p = p, .f = fit_lm_f, .df = fit_lm_df, .accept = fit_lm_accept, .iter = fit_lm_iter, .weights = weights, .lo = x_lo, .hi = x_hi, .approach_only = approach_only, .data = &ctx};
    lm_workspace *w = lm_alloc(&prob);
    ctx.w = w;
    if(!w || !ctx.x_eval || !x_lo || !x_hi || !x_offset || !approach_only) {
        jabs_message(MSG_ERROR, "Could not allocate fit workspace.\n");
        fit->stats.error = FIT_ERROR_GENERIC;
    }
    sim_calc_params p_orig = *fit->sim->params; /* Store original values (will be used in final stage of fitting) */
    for(int phase = fit->phase_start; w && phase <= fit->phase_stop; phase++) { /* Phase 1 is "fast", phase 2 normal. */
        assert(phase >= FIT_PHASE_FAST && phase <= FIT_PHASE_SLOW);
        double xtol = fit->xtol;
        double chisq_tol = fit->chisq_tol;
        /* initialize solver with starting point and weights */
        fit->stats = fit_stats_init();
        fit->stats.phase = phase;
        if(fit->fit_iter_callback) { /* First call to callback quickly (before most initialization) */
            if(fit->fit_iter_callback(fit->stats)) {
                fit->stats.error = FIT_ERROR_ABORTED;
                break;
            }
        }
        if(phase == FIT_PHASE_FAST) {
            sim_calc_params_defaults_fast(fit->sim->params); /* Set current parameters to be faster in phase 1. */
            xtol *= FIT_FAST_XTOL_MULTIPLIER;
            chisq_tol = fit->chisq_fast_tol;
        } else {
            sim_calc_params_copy(&p_orig, fit->sim->params);
        }
        sim_calc_params_update(fit->sim->params);
        for(size_t i = 0; i < fit_params->n; i++) { /* Set active variables to vector */
            fit_variable *var = &(fit_params->vars[i]);
            if(var->active) {
                gsl_vector_set(x, var->i_v, fit_variable_x_from_value(var, *(var->value))); /* Zero at the start, next phase starts where previous ends */
            }
        }
        jabs_message(MSG_INFO, "\nInitializing fit phase \"%s\". Xtol = %e, chisq_tol %e\n", fit_phase_to_str(phase), xtol, chisq_tol);
        jabs_message(MSG_VERBOSE, "Simulation parameters for this phase:\n");
        sim_calc_params_print(fit->sim->params, MSG_VERBOSE);
        lm_params lmp = lm_params_default();
        lmp.maxiter = fit->n_iters_max;
        lmp.xtol = xtol;
        lmp.chisq_tol = chisq_tol;
        lmp.x_offset = x_offset;
        ctx.eval_error = FIT_ERROR_NONE;
        ctx.t = fit_iter_stats_table();
        jabs_table_print_header(ctx.t, MSG_INFO, NULL);
        lm_status lm_s = lm_solve(w, &lmp, x);
        jabs_table_free(ctx.t);
        ctx.t = NULL;
        fit->stats.chisq0 = lm_get_info(w)->chisq0;
        fit->stats.iter = lm_get_info(w)->iter;
        fit->stats.n_evals += fit->stats.n_evals_iter; /* Rejected trials after the last accepted step */
        fit->stats.n_spectra += fit->stats.n_spectra_iter;
        fit->stats.cputime_cumul += fit->stats.cputime_iter;
        fit->stats.n_evals_iter = fit->stats.n_spectra_iter = 0;
        fit->stats.cputime_iter = 0.0;
        fit->stats.error = fit_error_from_lm(lm_s, &ctx);
        if(fit->stats.error < 0) {
            jabs_message(MSG_ERROR, "Fit aborted in phase \"%s\", reason: %s.\n", fit_phase_to_str(phase), fit_error_str(fit->stats.error));
            break;
        }
        if(fit->stats.error == FIT_SUCCESS_ROUGH) {
            jabs_message(MSG_VERBOSE, "Chi squared increases by %g also for vanishingly small steps (simulated spectra are not smooth).\n", lm_get_info(w)->chisq_jump);
        }
        if(fit->stats.error == FIT_SUCCESS_STALLED) {
            jabs_message(MSG_WARNING, "Fit phase \"%s\" stopped at the best point found: %s. Result may not be the exact minimum.\n", fit_phase_to_str(phase), fit_error_str(fit->stats.error));
        }
        if(!gsl_vector_equal(x, ctx.x_eval)) { /* Last evaluation was a rejected trial: spectra, sample and detectors of the result */
            gsl_vector *f_final = gsl_vector_alloc(n);
            if(fit_function(x, fit, f_final) != GSL_SUCCESS) {
                fit->stats.error = fit->stats.error ? fit->stats.error : FIT_ERROR_SIMULATION;
            }
            gsl_vector_free(f_final);
            if(fit->stats.error < 0) {
                break;
            }
        }
        jabs_message(MSG_IMPORTANT, "Phase \"%s\" finished. Time used for actual simulation so far: %.3lf s.\n", fit_phase_to_str(phase), fit->stats.cputime_cumul);
        fit_report_results(fit, w);
    }
    if(fit->fit_iter_callback) { /* Fit phases are over (final calculations may follow), callback gets phase FIT_PHASE_NONE */
        fit_stats stats_done = fit->stats;
        stats_done.phase = FIT_PHASE_NONE;
        fit->fit_iter_callback(stats_done);
    }

    gsl_matrix *J_cov = NULL;
    if(fit->stats.error < 0) { /* Revert changes on error */
        for(size_t i = 0; i < fit_params->n; i++) {
            fit_variable *var = &(fit_params->vars[i]);
            *(var->value) = var->value_orig;
        }
    } else { /* Do final calculations when fit was successful */
        const gsl_vector *f = lm_residual(w); /* Weighted */
        for(size_t i = 0; i < fit_params->n; i++) {
            fit_variable *var = &(fit_params->vars[i]);
            var->at_limit = var->active && lm_at_limit(w, var->i_v);
        }
        gsl_blas_ddot(f, f, &fit->stats.chisq);
        fit->stats.chisq_dof = fit->stats.chisq / fit->dof;
        J_cov = fit_jacobian_for_covariance(fit, x, weights, fit->stats.chisq_dof);
        const gsl_matrix *J = J_cov ? J_cov : lm_jacobian(w); /* Weighted */
        fit_covariance_free_variables(fit_params, J, fit->covar);

        fit_parameters_update(fit_params, x, fit->covar, fit->stats.chisq_dof);
        if(sample_model_renormalize(fit->sm)) {
            jabs_message(MSG_WARNING, "Could not renormalize concentrations of sample model after the fit.\n");
        }
        fit_parameters_update_changed(fit_params); /* sample_model_renormalize() can and will change concentration values */
        fit_errors_update(fit); /* Errors of normalized concentrations depend on the other concentrations of the layer */
        fit_params_print_final(fit_params);
        gsl_matrix *cov = fit_covariance_matrix(fit, fit_params);
        fit_correlation_print(cov, MSG_VERBOSE);
        fit_correlation_warn(cov, fit_params);
        gsl_matrix_free(cov);
        fit_data_print(fit, MSG_VERBOSE);
        if(fit->cl) { /* Calculate confidence limits */
#ifdef DEBUG
            const char *f_uncertainty = "errors.dat";
#else
            const char *f_uncertainty = NULL;
#endif
            fit_uncertainty_spectra(fit, J, fit->covar, f, &wts.vector, f_uncertainty);
        }
    }
    if(J_cov) {
        gsl_matrix_free(J_cov);
    }
    lm_free(w);
    free(x_lo);
    free(x_hi);
    free(x_offset);
    free(approach_only);
    gsl_vector_free(ctx.x_eval);
    gsl_vector_free(fit->f_iter);
    gsl_vector_free(x);
    free(weights);
    fit_data_jspace_free(fit);
    return fit->stats.error;
}

int fit_set_roi_from_string(roi *r, const char *str) {
    const char *str_orig = str;
    if(!str)
        return EXIT_FAILURE;
    if(*str != '[') { /* Silent failure, intentionally, since this can signal end of valid roi range arguments. */
#ifdef DEBUG
        fprintf(stderr, "fit_set_roi_from_string() fails silently.\n");
#endif
        return EXIT_FAILURE;
    }
    str++; /* Skipping '[' */
    char *end;
    r->low = strtoull(str, &end, 10);
    str = end;
    if(*str != ':') {
        jabs_message(MSG_ERROR, "Can not parse range from \"%s\". Is ':' missing?\n", str_orig);
        return EXIT_FAILURE;
    }
    str++; /* Skipping ':' */
    r->high = strtoull(str, &end, 10);
    str = end;
    if(*str != ']') {
        jabs_message(MSG_ERROR, "Can not parse range from \"%s\". Is ']' missing near \"%s\"?\n", str_orig, str);
        return EXIT_FAILURE;
    }
    str++;
    if(*str != '\0') {
        jabs_message(MSG_ERROR, "Unexpected input when parsing a range, \"%s\" at end of \"%s\"\n", str, str_orig);
        return EXIT_FAILURE;
    }
    if(r->low > r->high) {
        jabs_message(MSG_ERROR, "Range from %zu to %zu is not valid, because %zu > %zu!\n", r->low, r->high, r->low, r->high);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

double fit_emin(fit_data *fit, size_t i_det) {
    double emin = fit->sim->beam_E;
    for(size_t i_range = 0; i_range < fit->n_fit_ranges; i_range++) {
        const roi *r = &(fit->fit_ranges[i_range]);
        if(r->i_det != i_det)
            continue;
        const detector *det = sim_det(fit->sim, i_det);
        for(int Z = JIBAL_ANY_Z; Z <= det->cal_Z_max; Z++) {
            double E = detector_calibrated(det, Z, r->low); /* TODO: assumes calibration is increasing monotonously. Is it guaranteed in all cases? */
            E -= 3.0 * det->calibration->resolution; /* TODO: bad approximation. */
            E *= 0.95;
            E -= 10.0 * C_KEV;
            if(E < emin) {
                emin = E;
            }
        }
    }
    return emin;
}

const char *fit_error_str(int error) {
    switch(error) {
        case FIT_SUCCESS_ROUGH:
            return "minimum within the accuracy of the simulation (chi squared increases also for vanishingly small steps)";
        case FIT_SUCCESS_STALLED:
            return "no step reduces chi squared although a reduction is predicted (simulation is not smooth enough at this point?)";
        case FIT_SUCCESS_MINIMUM:
            return "minimum found (no further reduction of chi squared possible)";
        case FIT_SUCCESS_CHISQ:
            return "chi squared change below tolerance";
        case FIT_SUCCESS_DELTA:
            return "step size below tolerance";
        case FIT_ERROR_NONE:
            return "success";
        case FIT_ERROR_GENERIC:
            return "generic error";
        case FIT_ERROR_MAXITER:
            return "maximum number of iterations reached";
        case FIT_ERROR_NO_PROGRESS:
            return "not converging (steps were rejected although chi squared should decrease)";
        case FIT_ERROR_EVAL:
            return "simulation failed at all trial points (steps rejected)";
        case FIT_ERROR_SANITY:
            return "simulation failed sanity check";
        case FIT_ERROR_WORKSPACE_INITIALIZATION:
            return "simulation workspace could not be initialized";
        case FIT_ERROR_IMPOSSIBLE:
            return "an impossible thing has happened";
        case FIT_ERROR_ABORTED:
            return "user requested abort";
        case FIT_ERROR_INIT:
            return "error during initialization";
        case FIT_ERROR_SIMULATION:
            return "simulation failed";
        default:
            return "unknown";
    }
}

int fit_range_compare(const void *a, const void *b) {
    const roi *r_a = (const roi *) a;
    const roi *r_b = (const roi *) b;
    if(r_a->i_det < r_b->i_det) { /* i_det is size_t (unsigned) so we have to make this complicated */
        return -1;
    } else if(r_a->i_det > r_b->i_det){
        return 1;
    };
   /* Same detector, compare by low channel */
   if(r_a->low < r_b->low) {
       return -1;
   } else if(r_a->low > r_b->low) {
       return  1;
   }
   /* Same low channel, compare by high channel */
    if(r_a->high < r_b->high) {
        return -1;
    } else if(r_a->high > r_b->high) {
        return  1;
    }
   return 0; /* Ok, they are the same */
}

const char *fit_phase_to_str(const fit_phase phase) {
    switch(phase) {
        case FIT_PHASE_NONE:
            return "none";
        case FIT_PHASE_SLOW:
            return "slow";
        case FIT_PHASE_FAST:
            return "fast";
    }
    return "unknown";
}
