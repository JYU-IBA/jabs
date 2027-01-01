/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include <jibal_units.h>
#include <jibal_kin.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_cdf.h>

#include "jabs_debug.h"
#include "geostragg.h"
#include "roughness.h"
#include "jabs.h"
#include "defaults.h"
#include "message.h"
#include "generic.h"
#include "stop.h"
#include "win_compat.h"
#ifdef _OPENMP
#include <omp.h>
#endif

double cross_section_straggling_fixed(const sim_reaction *sim_r, const prob_dist *pd, double E, double S, int emult) {
    const double std_dev = sqrt(S);
    double cs_sum = 0.0;
    for(size_t i = 0; i < pd->n; i++) {
        prob_point *pp = &(pd->points[i]);
        double E_stragg = E + pp->x * std_dev;
        double cs = pp->p * sim_r->cross_section(sim_r, E_stragg);
        if(emult) {
            cs *= reaction_product_energy(sim_r->r, sim_r->theta, E_stragg);
        }
        cs_sum += cs;
        DEBUGVERBOSEMSG("%zu %10g %10g %10g %10g", i, pp->x, E_stragg/C_KEV, pp->p, cs/C_MB_SR);
    }
#ifdef DEBUG_VERBOSE
    double unweighted = sim_r->cross_section(sim_r, E);
    double diff = (cs_sum - unweighted)/unweighted;
    DEBUGVERBOSEMSG("Got cs %.7lf mb/sr (unweighted by straggling %.7lf mb/sr) diff %.7lf%%.", cs_sum/C_MB_SR, unweighted/C_MB_SR, 100.0*diff);
#endif
    return cs_sum;
}


double cross_section_straggling(const sim_reaction *sim_r, gsl_integration_workspace *w, double accuracy, const prob_dist *pd, double E, double S, int emult) {
    if(w) {
        return cross_section_straggling_adaptive(sim_r, w, accuracy, E, S, emult);
    }
    if(pd) {
        return cross_section_straggling_fixed(sim_r, pd, E, S, emult);
    }
    double fallback = sim_r->cross_section(sim_r, E); /* Fallback, no weights applied */
    if(emult) {
        return fallback * reaction_product_energy(sim_r->r, sim_r->theta, E);
    } else {
        return fallback;
    }
}


struct cs_stragg_int_params {
    const sim_reaction *sim_r;
    double sigma;
    double E_mean;
};

double cs_stragg_function(double x, void *params) {
    struct cs_stragg_int_params *p = (struct cs_stragg_int_params *) params;
    double a = (x - p->E_mean) / p->sigma;
    double result = exp(-0.5 * a * a) * p->sim_r->cross_section(p->sim_r, x); /* Gaussian (not normalized!) times cross section */
    DEBUGVERBOSEMSG("cs_stragg_function(), E = %g keV, S = %g keV FWHM, E_mean = %g keV, a = %g. Result %g mb/sr.", x/C_KEV, p->sigma*C_FWHM/C_KEV, p->E_mean/C_KEV, a, (0.398942280401432703/p->sigma) * result/C_MB_SR );
    return result;
}

double cs_stragg_e_function(double x, void *params) { /* Weighted with reaction product energy, used to calculate mean reaction product energy */
    struct cs_stragg_int_params *p = (struct cs_stragg_int_params *) params;
    double a = (x - p->E_mean) / p->sigma;
    double result = exp(-0.5 * a * a) * p->sim_r->cross_section(p->sim_r, x) * reaction_product_energy(p->sim_r->r, p->sim_r->theta, x); /* Gaussian (not normalized!) times cross section and energy of the reaction product */
    DEBUGVERBOSEMSG("cs_stragg_e_function(), E = %g keV, S = %g keV FWHM, E_mean = %g keV, a = %g. Result %g keV mb/sr.", x/C_KEV, p->sigma*C_FWHM/C_KEV, p->E_mean/C_KEV, a, (0.398942280401432703/p->sigma) * result/C_MB_SR/C_KEV );
    return result;
}

struct cs_int_params {
    const depth *d_before;
    const depth *d_after;
    double E_front;
    double S_front;
    const sample *sample;
    const sim_reaction *sim_r;
    double stop_slope;
    double stragg_slope;
    const prob_dist *cs_stragg_pd;
    gsl_integration_workspace *w;
    double stragg_int_accuracy;
    depth d; /* changes between calls */
};


double cross_section_straggling_adaptive( const sim_reaction *sim_r, gsl_integration_workspace *w, double accuracy, double E, double S, int emult) { /* Uses real numerical integration */
    struct cs_stragg_int_params params;
    params.sigma = sqrt(S);
    params.E_mean = E;
    params.sim_r = sim_r;
    gsl_function F;

    F.params = &params;
    const double sigmas = 3.0; /* Integration limits +/- number of standard deviations. */
    double E_low = E - sigmas * params.sigma;
    if(E_low < 1.0*C_KEV)
        E_low = 1.0*C_KEV;
    double E_high = E + sigmas * params.sigma;
    double result, error;
#ifdef SINGULARITIES
    gsl_integration_qags(&F, E_low, E_high, 0, accuracy, w->limit,w, &result, &error);
#else
    if(emult) { /* Advanced, compute E weighed sigma */
        F.function = &cs_stragg_e_function; /* Different integrand */
        gsl_integration_qag(&F, E_low, E_high, 1e-6 * C_MB_SR * C_KEV, accuracy, w->limit, GSL_INTEG_GAUSS15, w, &result, &error);
    } else { /* Default, compute sigma */
        F.function = &cs_stragg_function;
        gsl_integration_qag(&F, E_low, E_high, 1e-6 * C_MB_SR, accuracy, w->limit, GSL_INTEG_GAUSS15, w, &result, &error); /* For some reason 0 as epsabs doesn't work anymore so a very small number is used instead */
    }
#endif
    static const double inv_sqrt_2pi = 0.398942280401432703;
#if 0
    const double scaling = 1/(1.0-2.0*gsl_cdf_ugaussian_P(-1.0 * sigmas)); /* This accounts for the truncation of the gaussian. If sigmas is constant, so is this, so no need to recompute. */
    DEBUGMSG("Got cross_section_straggling_adaptive scaling %.12e", scaling);
#else
    const double scaling = 1.002707104694; /* For sigmas = 3.0 */
#endif
    result *= (inv_sqrt_2pi / params.sigma) * scaling;
    DEBUGVERBOSEMSG("Integrated from %g keV to %g keV in %zu steps (limit %zu), got (%g +- %g) mb/sr", E_low/C_KEV, E_high/C_KEV, w->size, w->limit, result/C_MB_SR, error/C_MB_SR);
    return result;
}

double resonance_effect_mean_energy(const sim_reaction *sim_r, gsl_integration_workspace *w, double accuracy, const prob_dist *pd, double E, double S) { /* Does not take concentration gradients into account */
    double sigma_e = cross_section_straggling(sim_r, w, accuracy, pd, E, S, TRUE);
    double sigma = cross_section_straggling(sim_r, w, accuracy, pd, E, S, FALSE);
    if(sigma < 1e-6 * C_MB_SR) { /* If cross section is zero, prevent division by zero */
        return reaction_product_energy(sim_r->r, sim_r->theta, E);
    }
    double mean_energy = sigma_e/sigma;
    return mean_energy;
}

double cs_function(double x, void * params) {
    struct cs_int_params *p = (struct cs_int_params *) params;
    p->d.x = p->d_before->x + p->stop_slope * (x - p->E_front); /* Depth assuming constant stopping inside brick */
    double c = get_conc(p->sample, p->d, p->sim_r->i_isotope);
    double S = p->S_front + p->stragg_slope * (x - p->E_front);
    double sigma = cross_section_straggling(p->sim_r, p->w, p->stragg_int_accuracy, p->cs_stragg_pd, x, S, FALSE);
    DEBUGVERBOSEMSG("Depth %g tfu, energy %g keV, stragg %g keV, sigma %g mb/sr, c %g %%", p->d.x/C_TFU, x/C_KEV, C_FWHM * sqrt(S)/C_KEV, sigma/C_MB_SR, c/C_PERCENT);
    return c*sigma;
}

double cross_section_concentration_product_adaptive(const sim_workspace *ws, const sample *sample, const sim_reaction *sim_r, double E_front, double E_back, const depth *d_before, const depth *d_after,
                                                    double S_front, double S_back) {
    double result, error;
    struct cs_int_params params;
    params.sim_r = sim_r;
    params.d_before = d_before;
    params.d_after = d_after;
    params.E_front = E_front;
    params.stop_slope = (d_after->x - d_before->x)/(E_back - E_front);
    params.S_front = S_front;
    params.d.i = d_after->i;
    params.sample = sample;
    params.w = ws->w_int_cs_stragg; /* Can be NULL */
    params.cs_stragg_pd = ws->params->cs_stragg_pd; /* Can be NULL */
    params.stragg_slope = (S_back-S_front)/(E_back-E_front);
    params.stragg_int_accuracy = 1e-8;
    gsl_function F;
    F.function = &cs_function;
    F.params = &params;
    gsl_set_error_handler_off();
#ifdef SINGULARITIES
    gsl_integration_qags(&F, E_back, E_front, 0, ws->params->int_cs_accuracy, ws->w_int_cs->limit,
                          ws->w_int_cs, &result, &error);
#else
    gsl_integration_qag(&F, E_back, E_front, 0, ws->params->int_cs_accuracy, ws->w_int_cs->limit, GSL_INTEG_GAUSS15,
                          ws->w_int_cs, &result, &error);
#endif
    double final = result/(E_front - E_back);
    DEBUGVERBOSEMSG("E from %g keV to %g keV, diff %g keV", E_front/C_KEV, E_back/C_KEV, (E_front - E_back) / C_KEV);
    DEBUGVERBOSEMSG("stop avg %g eV/tfu", params.stop_slope/(C_EV/C_TFU));
    DEBUGVERBOSEMSG("integration result          = % 18g", result);
    DEBUGVERBOSEMSG("integration estimated error = % 18g", error);
    DEBUGVERBOSEMSG("integration intervals       = %zu", ws->w_int_cs->size);
    DEBUGVERBOSEMSG("final result                = %g mb/sr", final/C_MB_SR);
    return final;
}

double cross_section_concentration_product_stepping(const sim_workspace *ws, const sample *sample, const sim_reaction *sim_r, double E_front, double E_back, const depth *d_before, const depth *d_after, double S_front, double S_back) {
    const double E_step_max = ws->params->cs_energy_step_max;
    const double depth_step_max = ws->params->cs_depth_step_max;
    const double S_avg_FWHM = ws->params->cs_stragg_step_sigmas * sqrt((S_front + S_back) / 2.0);
    const double E_step_nominal = -1.0 * (S_avg_FWHM > 0.0 ? GSL_MIN_DBL(E_step_max, S_avg_FWHM) : E_step_max); /* Actual step is negative. No straggling (surface of a thin layer): no limit from it, step would be zero. */
    const double d_diff = fabs(d_after->x - d_before->x); /* Since depth_step_max is (typically) always absolute number, we should use absolute value here to determine number of steps. */
    assert(d_diff > 0);
    assert(E_step_nominal < 0.0);
    double sigma;
    double c; /* Concentration (but only if constant!) */
    if(sample->no_conc_gradients) {
        c = *sample_conc_bin(sample, d_before->i, sim_r->i_isotope); /* Concentration weighting was not done inside the loop */
        if(c < CONC_TOLERANCE) {
            return 0.0;
        }
    }
    depth d = *d_before;
    double E_diff = E_back - E_front;
    size_t n_steps = ceil(GSL_MAX_DBL(E_diff/E_step_nominal, d_diff/depth_step_max)); /* Choose the bigger of two evils. Should not be possible to take zero steps since d_diff should always be greater than zero. */
    const double frac = 1.0/(1.0*(n_steps+1));
    const double x_step = (d_after->x - d_before->x) * frac;
    const double E_step = (E_back - E_front) * frac;
    const double S_step = (S_back - S_front) * frac;

#ifdef JABS_DEBUG_CS
    fprintf(stderr, "E_step_nominal = %g keV, n_steps = %zu, S_avg %g keV, E = %g ... %g keV, actual E_step = %g keV\n", E_step_nominal / C_KEV, n_steps, S_avg_FWHM / C_KEV, E_front / C_KEV, E_back / C_KEV, E_step / C_KEV);
#endif
    double sum = 0.0;
    for(size_t i = 1; i <= n_steps; i++) { /* Compute cross section and concentration product in several "sub-steps" */
        double E = E_front + E_step * i;
        double S = S_front + S_step * i;
        d.x = d_before->x + x_step * i;
        double sigma_partial = cross_section_straggling(sim_r, ws->w_int_cs_stragg, ws->params->int_cs_stragg_accuracy, ws->params->cs_stragg_pd, E, S, FALSE);
        if(!sample->no_conc_gradients) { /* We have concentration gradient */
            double c = get_conc(sample, d, sim_r->i_isotope);
            sigma_partial *= c;
        }
        sum += sigma_partial;
#ifdef JABS_DEBUG_CS
        fprintf(stderr, "i = %zu, E = %g keV, S = %g keV, (E_front = %g keV, E_back = %g keV), sigma = %g mb/sr\n", i, E/C_KEV, C_FWHM * sqrt(S)/C_KEV, E_front/C_KEV, E_back/C_KEV, sigma_partial / C_MB_SR);
#endif
    }
    sigma = sum / n_steps;
    if(sample->no_conc_gradients) {
        sigma *= c; /* Concentration weighting was not done inside the loop */
    }
    return sigma;
}


double cross_section_concentration_product(const sim_workspace *ws, const sample *sample, const sim_reaction *sim_r, double E_front, double E_back, const depth *d_before, const depth *d_after, double S_front, double S_back) {
    double sigmaconc;
    if(ws->params->mean_conc_and_energy) {
        double c;
        if(sample->no_conc_gradients) {
            c = *sample_conc_bin(sample, d_before->i, sim_r->i_isotope);
        } else {
            depth d;
            d.i = d_before->i;
            d.x = (d_before->x + d_after->x) / 2.0;
            c = get_conc(sample, d, sim_r->i_isotope);
        }
        if(c < CONC_TOLERANCE) {
            return 0.0;
        }
        sigmaconc = sim_r->cross_section(sim_r, (E_front + E_back)/2.0) * c;
    } else if(ws->params->cs_adaptive) {
        sigmaconc = cross_section_concentration_product_adaptive(ws, sample, sim_r, E_front, E_back, d_before, d_after, S_front, S_back);
    } else {
        sigmaconc = cross_section_concentration_product_stepping(ws, sample, sim_r, E_front, E_back, d_before, d_after, S_front, S_back);
    }
    if(sample->ranges[d_before->i].yield != 1.0 || sample->ranges[d_before->i].yield_slope != 0) {
        double depth = (d_before->x + d_after->x) / 2.0 - sample->ranges[d_before->i].x; /* How deep are we (on average), for yield slope calculation */
        double yield = sample->ranges[d_before->i].yield + sample->ranges[d_before->i].yield_slope * (depth / C_TFU);
        yield = GSL_MAX_DBL(yield, 0.0); /* Don't allow negative yields */
        sigmaconc *= yield;
    }
    return sigmaconc;
}

static void ms_direction(double theta, double phi, double d[3]) { /* Unit vector in sample coordinates, z is perpendicular to surface (into the sample) */
    d[0] = sin(theta) * cos(phi);
    d[1] = sin(theta) * sin(phi);
    d[2] = cos(theta);
}

static double ms_dot(const double a[3], const double b[3]) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void ms_basis(const double d[3], const double d_other[3], double e[2][3]) { /* Two unit vectors perpendicular to d. First one is in the plane of d and surface normal (or d_other if d is perpendicular to surface). */
    const double z[3] = {0.0, 0.0, 1.0};
    const double *refs[] = {z, d_other};
    double norm = 0.0;
    for(int i_ref = 0; i_ref < 2 && norm < 1e-9; i_ref++) {
        const double *ref = refs[i_ref];
        double dot = ms_dot(ref, d);
        for(int i = 0; i < 3; i++) {
            e[0][i] = ref[i] - dot * d[i];
        }
        norm = sqrt(ms_dot(e[0], e[0]));
    }
    if(norm < 1e-9) { /* Any perpendicular vector will do */
        e[0][0] = -d[1];
        e[0][1] = d[0];
        e[0][2] = 0.0;
        norm = sqrt(ms_dot(e[0], e[0]));
        if(norm < 1e-9) {
            e[0][0] = 1.0;
            e[0][1] = 0.0;
            norm = 1.0;
        }
    }
    for(int i = 0; i < 3; i++) {
        e[0][i] /= norm;
    }
    e[1][0] = d[1] * e[0][2] - d[2] * e[0][1]; /* e_y = d x e_x */
    e[1][1] = d[2] * e[0][0] - d[0] * e[0][2];
    e[1][2] = d[0] * e[0][1] - d[1] * e[0][0];
}

static void ms_kinematic_hessian(const sim_reaction *sim_r, const double d[3], const double e[2][3], const double d_other[3], double E_0, double C, double H[2][2]) { /* Second derivatives of detected energy C * E_r(theta) with respect to angles turning d towards e[0] and e[1], theta is the angle between d and d_other */
    const double h = 1e-3;
    double E[3][3];
    for(int i = 0; i < 3; i++) {
        for(int j = 0; j < 3; j++) {
            double dd[3], norm = 0.0;
            for(int c = 0; c < 3; c++) {
                dd[c] = d[c] + (i - 1) * h * e[0][c] + (j - 1) * h * e[1][c];
                norm += dd[c] * dd[c];
            }
            double cos_theta = ms_dot(dd, d_other) / sqrt(norm);
            E[i][j] = C * reaction_product_energy(sim_r->r, acos(GSL_MAX_DBL(-1.0, GSL_MIN_DBL(1.0, cos_theta))), E_0);
        }
    }
    H[0][0] = (E[2][1] - 2.0 * E[1][1] + E[0][1]) / (h * h);
    H[1][1] = (E[1][2] - 2.0 * E[1][1] + E[1][0]) / (h * h);
    H[0][1] = H[1][0] = (E[2][2] - E[2][0] - E[0][2] + E[0][0]) / (4.0 * h * h);
}

void simulate_reaction_ms(const sim_workspace *ws, const sim_reaction *sim_r, const ion *incident, double P_foil, brick *b) {
    /* Energy spread due to small angle multiple scattering on the incoming and outgoing paths, see ms.h.
     * On each path the detected energy changes by a * alpha + b * beta, where alpha is the angular deviation at the end
     * (incoming path) or beginning (outgoing path) and beta is the chord angle. Both are projected to two orthogonal directions. */
    const ion *p = &sim_r->p; /* Reaction product at sample surface */
    b->ms_hwhm = 0.0;
    ms_mix_zero(&b->ms);
    if(!b->valid) {
        return;
    }
    const double E_0 = b->E_0;
    const double dE = 0.001 * E_0;
    const double dtheta = 0.01 * C_DEG;
    const double C_out = p->ms.P * P_foil; /* Propagation of energy change from just after reaction to detector */
    const double dEr_dE0 = (reaction_product_energy(sim_r->r, sim_r->theta, E_0 + dE) - reaction_product_energy(sim_r->r, sim_r->theta, E_0 - dE)) / (2.0 * dE);
    const double dEr_dtheta = (reaction_product_energy(sim_r->r, sim_r->theta + dtheta, E_0) - reaction_product_energy(sim_r->r, sim_r->theta - dtheta, E_0)) / (2.0 * dtheta);
    double d_in[3], d_out[3];
    ms_direction(incident->theta, incident->phi, d_in);
    ms_direction(p->theta, p->phi, d_out);
    double cos_theta = ms_dot(d_in, d_out);
    double sin_theta = sqrt(GSL_MAX_DBL(1.0 - cos_theta * cos_theta, 1e-12));
    double e_in[2][3], e_out[2][3];
    ms_basis(d_in, d_out, e_in);
    ms_basis(d_out, d_in, e_out);
    double a_in[2], b_in[2], a_out[2], b_out[2];
    for(int i = 0; i < 2; i++) {
        double dtheta_dalpha = -ms_dot(e_in[i], d_out) / sin_theta;
        a_in[i] = C_out * dEr_dtheta * dtheta_dalpha;
        double f = -e_in[i][2] / d_in[2]; /* Relative change of path length to reach depth per unit chord angle */
        b_in[i] = -C_out * dEr_dE0 * incident->ms.I * f;
        dtheta_dalpha = -ms_dot(e_out[i], d_in) / sin_theta;
        a_out[i] = C_out * dEr_dtheta * dtheta_dalpha;
        f = -e_out[i][2] / d_out[2];
        b_out[i] = -P_foil * p->ms.I * f;
    }
    double nu_in, nu_out;
    double hwhm_in = ms_leg_hwhm(ws->ms, &incident->ms, a_in, b_in, &nu_in);
    double hwhm_out = ms_leg_hwhm(ws->ms, &p->ms, a_out, b_out, &nu_out);
    if(hwhm_in <= 0.0 && hwhm_out <= 0.0) {
        return;
    }
    ms_mix m_in, m_out;
    ms_mix_t(ws->ms, hwhm_in, nu_in, &m_in);
    ms_mix_t(ws->ms, hwhm_out, nu_out, &m_out);
    if(ws->params->stragg_shape == STRAGG_SHAPE_TPND) { /* Second order terms: path lengthening and curvature of kinematics, see ms_quadratic_calculate() */
        double p_in[2], p_out[2], H_in[2][2], H_out[2][2];
        for(int i = 0; i < 2; i++) {
            p_in[i] = e_in[i][2] / d_in[2];
            p_out[i] = e_out[i][2] / d_out[2];
        }
        ms_kinematic_hessian(sim_r, d_in, e_in, d_out, E_0, C_out, H_in);
        ms_kinematic_hessian(sim_r, d_out, e_out, d_in, E_0, C_out, H_out);
        ms_quadratic q;
        ms_quadratic_calculate(a_in, b_in, p_in, -C_out * dEr_dE0 * incident->ms.I, H_in, &q);
        ms_mix_quadratic_add(&m_in, &q);
        ms_quadratic_calculate(a_out, b_out, p_out, -P_foil * p->ms.I, H_out, &q);
        ms_mix_quadratic_add(&m_out, &q);
    }
    ms_mix_convolve(&m_in, &m_out, &b->ms);
    b->ms_hwhm = sqrt(hwhm_in * hwhm_in + hwhm_out * hwhm_out); /* Approximate, for reporting purposes. Distribution is in b->ms. */
    double hwhm_max = MS_HWHM_MAX_FRACTION * b->E;
    double scale = 1.0;
    if(b->ms_hwhm > hwhm_max) { /* Theory is not valid, spread would be unphysically large. */
        scale = pow2(hwhm_max / b->ms_hwhm);
        b->ms_hwhm = hwhm_max;
    }
    const double v_max = pow2(MS_SIGMA_MAX_FRACTION * b->E);
    for(int k = 0; k < MS_MIX_N; k++) {
        double v = b->ms.v[k] * scale;
        double f = (v > v_max) ? v_max / v : 1.0;
        b->ms.v[k] = v * f;
        b->ms.m[k] *= scale * f;
        b->ms.k3[k] *= pow(scale * f, 1.5);
        b->ms.k4[k] *= pow2(scale * f);
    }
    DEBUGVERBOSEMSG("MS at depth %g tfu: in w = %g deg, I = %g keV, a = (%g, %g) keV/deg, b = (%g, %g) keV/deg, %g keV FWHM (nu %g). Out w = %g deg, I = %g keV, a = (%g, %g) keV/deg, b = (%g, %g) keV/deg, %g keV FWHM (nu %g).",
                    b->d.x / C_TFU,
                    incident->ms.w / C_DEG, incident->ms.I / C_KEV, a_in[0] * C_DEG / C_KEV, a_in[1] * C_DEG / C_KEV, b_in[0] * C_DEG / C_KEV, b_in[1] * C_DEG / C_KEV, 2.0 * hwhm_in / C_KEV, nu_in,
                    p->ms.w / C_DEG, p->ms.I / C_KEV, a_out[0] * C_DEG / C_KEV, a_out[1] * C_DEG / C_KEV, b_out[0] * C_DEG / C_KEV, b_out[1] * C_DEG / C_KEV, 2.0 * hwhm_out / C_KEV, nu_out);
}

static double ds_exit_path_length(const ion *p, const sample *sample, double x) { /* Path length of reaction product from depth x to exit */
    if(p->inverse_cosine_theta < 0.0) {
        return -1.0 * x * p->inverse_cosine_theta;
    }
    return (sample->thickness - x) * p->inverse_cosine_theta;
}

int ds_trajectory_accept(const ds_trajectory *t, const ion *incident, const sim_reaction *sim_r, const sample *sample, double x2) { /* Path length criterion (Barradas, NIMB 225 (2004) 318) for dual scattering trajectories with one small scattering angle. Returns TRUE if trajectory (second scattering at depth x2) should be included. */
    if(!t->active) {
        return TRUE;
    }
    int second_small = (sim_r->theta < t->angle_min);
    if(!t->first_small && !second_small) {
        return TRUE;
    }
    if(t->first_small && second_small) {
        return FALSE;
    }
    double l_out = ds_exit_path_length(&sim_r->p, sample, x2);
    double l_ds = t->l1 + fabs(x2 - t->x1) * fabs(incident->inverse_cosine_theta) + l_out;
    double l_ss;
    if(t->first_small) { /* Corresponding single scattering trajectory scatters at x2 */
        l_ss = x2 * t->inverse_cosine_in + l_out;
    } else { /* Corresponding single scattering trajectory scatters at x1 */
        l_ss = t->l1 + ds_exit_path_length(&sim_r->p, sample, t->x1);
    }
    return (l_ds > t->path_cutoff * l_ss || l_ds * t->path_cutoff < l_ss);
}

double ds_lateral_conc(const sim_workspace *ws, const sample *sample, size_t i_isotope, const ion *incident, double x) { /* Concentration at depth x averaged over depth distribution caused by lateral spread of ions after first scattering at ws->ds_traj.x1 (Barradas, NIMB 225 (2004) 318) */
    static const double gh_x[3] = {-1.7320508075688772, 0.0, 1.7320508075688772}; /* Gauss-Hermite (probabilists'), three points */
    static const double gh_w[3] = {1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0};
    double l = fabs(x - ws->ds_traj.x1) * fabs(incident->inverse_cosine_theta); /* Path length after first scattering */
    double sin_theta = sqrt(GSL_MAX_DBL(1.0 - pow2(incident->cosine_theta), 0.0));
    double C_b, nu;
    ms_table_params(ws->ms, ms_tau_star(ws->ms, &incident->ms), &C_b, NULL, &nu);
    double hwhm = l * incident->ms.w / C_b * sin_theta; /* Depth component of lateral displacement, chord angle times path length */
    if(hwhm < DEPTH_TOLERANCE) {
        return get_conc(sample, depth_seek(sample, x), i_isotope);
    }
    ms_mix m;
    ms_mix_t(ws->ms, hwhm, nu, &m);
    double sum = 0.0;
    for(int k = 0; k < MS_MIX_N; k++) {
        if(m.w[k] <= 0.0) {
            continue;
        }
        double sigma = sqrt(m.v[k]);
        for(int j = 0; j < 3; j++) {
            double x_j = x + sigma * gh_x[j];
            if(x_j < 0.0 || x_j > sample->thickness) { /* Outside of sample */
                continue;
            }
            sum += m.w[k] * gh_w[j] * get_conc(sample, depth_seek(sample, x_j), i_isotope);
        }
    }
    return sum;
}

static double brick_step_yield_limited(const sim_workspace *ws, const des_table *dt, const sample *sample, const sim_reaction *sim_r, const ion *incident, depth d_front, size_t i_des, double E_change) {
    /* Shortens the incident ion energy step E_change (negative) of the next brick until the yield per unit thickness, i.e. effective cross section (cross section
     * averaged over the energy distribution of incident ions, see cross_section_straggling() and Barradas et al. NIMB 247 (2006) 381) times concentration, varies
     * at most brick_yield_max_variation (relative to mean) across the brick. Counts of a brick are distributed evenly between its edge energies, so yield that
     * varies strongly inside a brick (e.g. near a resonance close to the surface or due to concentration gradients) would shift and distort the spectrum. Brick
     * starts at d_front, incident ion energy and energy spread at sample points are found from the DES table starting from index i_des. The step is shortened at
     * most by BRICK_YIELD_REFINE_MAX. */
    const double max_variation = ws->params->brick_yield_max_variation;
    const double E_change_min = E_change / BRICK_YIELD_REFINE_MAX;
    while(fabs(E_change) > fabs(E_change_min) * 1.001) {
        double y_min = 0.0, y_max = 0.0, y_sum = 0.0;
        for(int k = 0; k < BRICK_YIELD_SAMPLES; k++) {
            ion ion_k = *incident;
            depth d_k = d_front;
            if(k > 0) {
                ion_k.E += E_change * k / (BRICK_YIELD_SAMPLES - 1.0);
                size_t i_des_k = i_des;
                d_k = des_table_find_depth(dt, &i_des_k, d_front, &ion_k);
            }
            double y;
            if(ion_k.S > pow2(BRICK_YIELD_STRAGG_MIN)) {
                y = cross_section_straggling(sim_r, ws->w_int_cs_stragg, ws->params->int_cs_stragg_accuracy, ws->params->cs_stragg_pd, ion_k.E, ion_k.S, FALSE);
            } else { /* No energy spread (e.g. at the surface) */
                y = sim_r->cross_section(sim_r, ion_k.E);
            }
            if(!sample->no_conc_gradients) {
                y *= get_conc(sample, d_k, sim_r->i_isotope);
            }
            y_min = (k == 0) ? y : GSL_MIN_DBL(y_min, y);
            y_max = (k == 0) ? y : GSL_MAX_DBL(y_max, y);
            y_sum += y;
        }
        if(y_sum <= 0.0 || (y_max - y_min) <= max_variation * y_sum / BRICK_YIELD_SAMPLES) {
            break;
        }
        E_change /= 2.0;
    }
    return E_change;
}

static double brick_step_ms_limited(const sim_workspace *ws, const brick *b_prev, const brick *b, double E_change) {
    /* Shortens the incident ion energy step E_change (negative) of the next brick until the HWHM of multiple scattering energy spread changes at most
     * brick_width_sigmas times BRICK_MS_HWHM_CHANGE_PER_SIGMA (relative) across the brick, extrapolating the change across the previous brick. Widths of the
     * components of the MS mixture are interpolated linearly in variance across a brick (see bricks_convolute()), but near the surface the HWHM grows
     * approximately linearly with depth, from zero. The first brick starts from zero and it is shortened by BRICK_MS_REFINE_MAX, after this the bricks grow
     * approximately geometrically until the step based on resolution is reached. The step is shortened at most by BRICK_MS_REFINE_MAX. */
    const double E_change_min = E_change / BRICK_MS_REFINE_MAX;
    if(!b_prev) {
        return E_change_min;
    }
    if(b->ms_hwhm <= 0.0 || b_prev->E_0 <= b->E_0) {
        return E_change;
    }
    const double dhwhm_dE = fabs(b->ms_hwhm - b_prev->ms_hwhm) / (b_prev->E_0 - b->E_0);
    if(dhwhm_dE <= 0.0) {
        return E_change;
    }
    const double E_change_ms = -ws->params->brick_width_sigmas * BRICK_MS_HWHM_CHANGE_PER_SIGMA * b->ms_hwhm / dhwhm_dE;
    return GSL_MAX_DBL(E_change, GSL_MIN_DBL(E_change_ms, E_change_min));
}

static double brick_product_residual_range(const jabs_stop *stop, const ion *p, const sample *material, depth d, double emin) {
    /* Path length the reaction product (energy p->E) could still go in material at depth d before its energy drops to emin. Simpson's rule for integral of 1/S. */
    if(p->E <= emin) {
        return 0.0;
    }
    const double E_mid = (p->E + emin) / 2.0;
    const double S_low = stop_sample(stop, p, material, d, emin), S_mid = stop_sample(stop, p, material, d, E_mid), S_high = stop_sample(stop, p, material, d, p->E);
    if(S_low <= 0.0 || S_mid <= 0.0 || S_high <= 0.0) {
        return 0.0;
    }
    return (p->E - emin) / 6.0 * (1.0 / S_low + 4.0 / S_mid + 1.0 / S_high);
}

int simulate_reaction(const ion *incident, const depth depth_start, sim_workspace *ws, const sample *sample, const des_table *dt, const geostragg_vars *g, sim_reaction *sim_r) {
    ion ion1 = *incident; /* Shallow copy */
    ion_ms_reset(&ion1.ms);
    jabs_stop stop_exit = ws->stop; /* Multiple scattering on exit path is only needed for energy spread */
    if(!ws->ms_spread) {
        stop_exit.ms = NULL;
    }
    if(simulate_init_reaction(sim_r, sample, ws->params, g, ws->emin, ion1.ion_gsto->emin, ion1.E + ws->params->sigmas_cutoff * sqrt(ion1.S))) {
        return EXIT_FAILURE;
    }
    if(sim_r->stop) {
        sim_r->last_brick = 0;
        return EXIT_SUCCESS;
    }
    depth d_before, d_after = depth_start;
    size_t i_des = 0;
    brick *b = NULL, *b_prev = NULL;
    int skipped, last = FALSE;
#ifdef DEBUG_VERBOSE
    int crossed;
#endif
    sim_r->last_brick = 0;
    const des *des_min = des_table_min_energy_bin(dt);
    int product_and_incident_go_in_different_directions = (incident->inverse_cosine_theta * sim_r->p.inverse_cosine_theta < 0.0); /* false when transmission, true usually. */
    /* When the above is true, we can safely assume that once reaction product energy goes below some energy, we can stop calculating. */
    size_t i_brick = 0;
    for(i_brick = 0; i_brick < sim_r->n_bricks; i_brick++) {
        assert(ion1.S >= 0.0);
        skipped = FALSE;
#ifdef DEBUG_VERBOSE
        crossed = FALSE;
#endif
        if(i_brick > 0 && i_brick + 1 == sim_r->n_bricks && !ws->params->n_bricks_max && sim_r->n_bricks < BRICKS_MAX) { /* Running out of bricks, get more (unless user has set the maximum) */
            size_t n_bricks = GSL_MIN(2 * sim_r->n_bricks, BRICKS_MAX);
            brick *bricks = realloc(sim_r->bricks, n_bricks * sizeof(brick));
            if(bricks) {
                memset(bricks + sim_r->n_bricks, 0, (n_bricks - sim_r->n_bricks) * sizeof(brick));
                sim_r->bricks = bricks;
                sim_r->n_bricks = n_bricks;
                b = &sim_r->bricks[i_brick - 1]; /* Pointers to bricks must be updated */
                DEBUGMSG("Number of bricks increased to %zu.", n_bricks);
            }
        }
        b_prev = b;
        b = &sim_r->bricks[i_brick];
        b->valid = TRUE; /* Will be invalidated if necessary */
        b->S_geo_x = 0.0;
        b->S_geo_y = 0.0;
        d_before = d_after;
        DEBUGVERBOSEMSG("E = %g keV (incident), i_brick = %zu", ion1.E / C_KEV, i_brick);
        if(ion1.E < des_min->E) {
            DEBUGMSG("E = %g keV (incident) is below %g keV. Changing energy.", ion1.E / C_KEV, des_min->E / C_KEV);
            des_set_ion(des_min, &ion1);
            d_after = des_min->d; /* des_table_find_depth() might change the depth */
        }
        if(i_brick != 0) {
            d_after = des_table_find_depth(dt, &i_des, d_before, &ion1); /* Does this handle E below min? */
        }
        if(ion1.E <= des_min->E) {
            DEBUGMSG("This will be the last brick due to incident energy hitting DES minimum %g keV. d_after = %g tfu.", des_min->E / C_KEV, d_after.x / C_TFU);
            last = TRUE;
        }
        if(i_brick == 0 || d_after.i != d_before.i) { /* There was a layer (depth range) crossing. If step() took this into account when making DES table the only issue is the .i index. depth (.x) is not changed. */
            if(ws->params->bricks_skip_zero_conc_ranges) {
                double conc_start = *sample_conc_bin(sample, d_after.i, sim_r->i_isotope);
                double conc_stop = *sample_conc_bin(sample, d_after.i + 1, sim_r->i_isotope);
                DEBUGVERBOSEMSG("Brick %zu crosses into range %zu, d_before = %g tfu.", i_brick, d_after.i, d_before.x / C_TFU);
                DEBUGVERBOSEMSG("Concentration varies between %g%% and %g%%", conc_start * 100.0, conc_stop * 100.0);
                if(conc_start < CONC_TOLERANCE && conc_stop < CONC_TOLERANCE) { /* This isotope concentration is zero in this layer, skip to next one */
                    d_after = des_next_range(dt, &ion1, d_after);
                    skipped = TRUE;
                    DEBUGMSG("Skipped to %g.", d_after.x / C_TFU);
                }
            }
            d_before.i = d_after.i;
#ifdef DEBUG_VERBOSE
            crossed = TRUE;
#endif
        }
        assert(ion1.S >= 0.0);
        b->d = d_after;
        b->E_0 = ion1.E;
        b->S_0 = ion1.S;
        sim_reaction_product_energy_and_straggling(sim_r, &ion1); /* sets sim_r->p */
        double sigma_conc = 0.0;
        if(b_prev && depth_diff(d_before, d_after) != 0.0) { /* Zero thickness brick: nothing */
            if(ws->ds_traj.lateral) { /* Mean cross section and concentration averaged over lateral spread */
                sigma_conc = sim_r->cross_section(sim_r, (b_prev->E_0 + b->E_0) / 2.0) * ds_lateral_conc(ws, sample, sim_r->i_isotope, &ion1, (d_before.x + d_after.x) / 2.0);
            } else {
                sigma_conc = cross_section_concentration_product(ws, sample, sim_r, b_prev->E_0, b->E_0, &d_before, &d_after, b_prev->S_0, b->S_0);
            }
        }
        if(b_prev) {
            if(sim_r->r->type == REACTION_FILE || ws->params->mean_energy_after_reaction_accurate)  {
                sim_r->p.E = resonance_effect_mean_energy(sim_r, ws->w_int_cs_stragg, ws->params->int_cs_stragg_accuracy, ws->params->cs_stragg_pd, b->E_0, b->S_0);
                DEBUGMSG("Computed mean energy after reaction with resonance_effect_mean_energy(), got %g keV", sim_r->p.E/C_KEV);
            }
        }


        assert(sim_r->p.S >= 0.0);
        b->E_r = sim_r->p.E;
        b->S_r = sim_r->p.S;

        double remaining;
        const double emin_exit = GSL_MAX_DBL(stop_exit.emin, sim_r->p.ion_gsto->emin); /* Same as in stop_sample_exit() */
        b->excess = 0.0;
        if(stop_sample_exit_remaining(&stop_exit, &ws->stragg, &ws->params->exiting_stop_params, &sim_r->p, d_after, sample, &remaining) != 0) {
            b->valid = FALSE; /* Discards brick, but see below for bricks where reaction products start or stop exiting the sample */
            b->excess = -remaining;
            DEBUGMSG("Stop before exit, energy of reaction product after reaction %g keV.", b->E_r / C_KEV);
            if(product_and_incident_go_in_different_directions) { /* Lowering incident energy will lower reaction product energy */
                DEBUGSTR("We can stop calculation, because lowering incident energy will also lower reaction product energy. This will be the last brick.");
                last = TRUE;
            }
        }
        b->E_s = sim_r->p.E;
        b->S_s = sim_r->p.S;
        if(ws->params->geostragg && b->valid) { /* Geometric straggling is not needed for discarded bricks */
            b->S_geo_x = geostragg(&ws->stop, &ws->stragg, &ws->params->exiting_stop_params, sample, sim_r, &(g->x), d_after, b->E_0);
            b->S_geo_y = geostragg(&ws->stop, &ws->stragg, &ws->params->exiting_stop_params, sample, sim_r, &(g->y), d_after, b->E_0);
        }

        double E_deriv;
        double P_foil = 1.0; /* Propagation factor of energy differences through detector foil */

        if(ws->det->foil) { /* Energy loss in detector foil */
            depth d_foil = {.i = 0, .x = 0.0};
            ion ion_foil = *&sim_r->p;
            ion_set_angle(&ion_foil, 0.0, 0.0); /* Foils are not tilted. We use a temporary copy of "p" to do this step. */
            if(b->valid && stop_sample_exit_remaining(&stop_exit, &ws->stragg, &ws->params->exiting_stop_params, &ion_foil, d_foil, ws->det->foil, &remaining)) {
                b->valid = FALSE; /* Discards brick, but see below */
                b->excess = -remaining;
                DEBUGMSG("Stop in detector foil. Energy after reaction was %g keV.", b->E_r / C_KEV);
                if(product_and_incident_go_in_different_directions) { /* Lowering incident energy will lower reaction product energy */
                    DEBUGSTR("We can stop calculation, because lowering incident energy will also lower reaction product energy. This will be the last brick.");
                    last = TRUE;
                }
            }
            b->E = ion_foil.E;
            b->S = ion_foil.S;
            b->K3 = ion_foil.K3;
            if(b->valid) {
                b->excess = brick_product_residual_range(&stop_exit, &ion_foil, ws->det->foil, depth_seek(ws->det->foil, ws->det->foil->thickness), emin_exit);
            }
            if(sim_r->p.ms.P > 0.0) {
                P_foil = ion_foil.ms.P / sim_r->p.ms.P;
            }
        } else {
            b->E = sim_r->p.E;
            b->S = sim_r->p.S;
            b->K3 = sim_r->p.K3;
            if(b->valid) {
                b->excess = brick_product_residual_range(&stop_exit, &sim_r->p, sample, depth_seek(sample, sim_r->p.inverse_cosine_theta > 0.0 ? sample->thickness : 0.0), emin_exit);
            }
        }
        double exit_fraction = 1.0; /* Fraction of brick (thickness) where reaction products exit the sample and detector foil */
        if(ws->params->brick_exit_threshold && b_prev && !skipped && b->valid != b_prev->valid) {
            /* Reaction products from one end of the brick exit, from the other end they stop (in the sample or detector foil). The excess range of products (residual
             * range at detection or minus the path still remaining when they stop) changes approximately linearly with depth, so the fraction of the brick where
             * products exit is estimated by linear interpolation. The brick is valid, its yield is scaled by this fraction. Products just exiting have energy close
             * to the stopping limit, which is also approximately the energy of the stopped products at the other end, so energy range of the brick is correct. */
            const brick *b_valid = b->valid ? b : b_prev;
            const brick *b_invalid = b->valid ? b_prev : b;
            if(b_valid->excess > 0.0 && b_invalid->excess < 0.0) {
                exit_fraction = b_valid->excess / (b_valid->excess - b_invalid->excess);
            } else {
                exit_fraction = 0.0;
            }
            if(b->valid) { /* Previous brick is not used for anything else, energy spread at the stopped end is replaced */
                b_prev->S = b->S;
                b_prev->K3 = b->K3;
            } else {
                b->S = b_prev->S;
                b->K3 = b_prev->K3;
                b->valid = TRUE;
            }
            DEBUGMSG("Brick %zu, reaction products %s exiting the sample. Excess range %g tfu and %g tfu, fraction %g.", i_brick, b_prev->valid ? "stop" : "start", b_valid->excess / C_TFU, b_invalid->excess / C_TFU, exit_fraction);
        }
        if(ws->ms_spread) {
            simulate_reaction_ms(ws, sim_r, &ion1, P_foil, b);
        } else {
            b->ms_hwhm = 0.0;
        }

        if(b_prev) {
            double d_diff = depth_diff(d_before, d_after);
            if(d_diff == 0) { /* Zero thickness brick, so no energy change either */
                b->dE = 0.0;
                b->thick = 0.0;
                E_deriv = 10.0; /* Can't calculate derivative, so we assume it is large */
                b->effective_stopping = 1e12; /* Can't calculate due to zero thickness, so assume it's large */
                DEBUGVERBOSEMSG("Zero thickness brick, setting derivative to %g.", E_deriv);
                sigma_conc = 0.0;
            } else {
                b->thick = d_diff;
                b->dE = b_prev->E - b->E;
                if(b_prev->E_0 == b->E_0) { /* Layer too thin to change incident energy */
                    E_deriv = 10.0; /* As for zero thickness */
                } else {
                    assert(b_prev->E_0 > b->E_0);
                    double E0_diff = b_prev->E_0 - b->E_0;
                    E_deriv = fabs(b->dE / E0_diff); /* how many keVs does the reaction product energy change for each keV of incident ion1 energy change */
                    assert(E_deriv > 0.0 || (b->excess < 0.0 && b_prev->excess < 0.0)); /* Energy of products that stop is emin (see stop_sample_exit_remaining()), derivative is zero if they stop in both bricks */
                }
            }
            b->effective_stopping = b->dE / b->thick; /* Effective stopping from detector point-of-view, reciprocal is used in depth resolution calculation */
        } else { /* First brick */
            sigma_conc = 0.0;
            b->dE = 0.0;
            b->thick = 0.0;
            double stop_incident = stop_sample(&ws->stop, &ion1, sample, d_after, b->E_0) * ion1.inverse_cosine_theta;
            double stop_exiting = stop_sample(&ws->stop, &sim_r->p, sample, d_after, b->E_r) * sim_r->p.inverse_cosine_theta;
            double K = reaction_product_energy(sim_r->r, sim_r->theta, b->E_0) / b->E_0;
            b->effective_stopping = K * stop_incident - stop_exiting;
            DEBUGVERBOSEMSG("Calculating E_deriv = (%g * (%g eV/tfu) - (%g eV/tfu)) / (%g eV/tfu)", K, stop_incident / C_EV_TFU, stop_exiting / C_EV_TFU, stop_incident / C_EV_TFU);
            if(stop_incident < 0.001  * C_EV_TFU) {
                E_deriv = 10.0; /* Reasonable default if there is no stopping? */
            } else {
                E_deriv = fabs(b->effective_stopping / (stop_incident));
            }
        }
        DEBUGVERBOSEMSG("E_deriv before imposing min/max clamping was %g.", E_deriv);
        E_deriv = GSL_MAX_DBL(E_deriv, ENERGY_DERIVATIVE_MIN);
        E_deriv = GSL_MIN_DBL(E_deriv, ENERGY_DERIVATIVE_MAX);
        b->deriv = E_deriv;
        b->sc = sigma_conc;
        b->Q = ion1.inverse_cosine_theta * sigma_conc * b->thick * ion1.flux * exit_fraction;
        if(b->Q != 0.0 && !ds_trajectory_accept(&ws->ds_traj, &ion1, sim_r, sample, d_after.x)) {
            b->Q = 0.0;
        }
        DEBUGVERBOSEMSG("%s %s %3zu %3zu:%10.3lf %3zu:%10.3lf %3zu %10.3lf %10.3lf %10.3lf %10.3lf %10.3lf %10.3lf %10.3lf %10.3lf %10.3lf %10.3lf %10.3lf %10.3e %8.3lf %2i",
                sim_r->r->target->name, reaction_type_to_string(sim_r->r->type), i_brick,
                d_before.i, d_before.x / C_TFU,
                d_after.i, d_after.x / C_TFU,
                i_des,
                b->E_0 / C_KEV, sqrt(b->S_0) / C_KEV,
                b->E_r / C_KEV, sqrt(b->S_r) / C_KEV,
                b->E_s / C_KEV, sqrt(b->S_s) / C_KEV,
                b->E / C_KEV, sqrt(b->S) / C_KEV,
                E_deriv, get_conc(sample, d_after, sim_r->i_isotope) * 100.0, sigma_conc / C_MB_SR, b->Q, b->deriv,
                skipped
                );
        assert(!isnan(ion1.E));
        if(ion1.E <  sim_r->emin_incident - 3.0 * sqrt(ion1.S)) {
            DEBUGMSG("E = %g keV sufficiently below reaction emin_incident %g keV, considering straggling %g keV FWHM.", ion1.E / C_KEV, sim_r->emin_incident / C_KEV, C_FWHM * sqrt(ion1.S) / C_KEV);
            break;
        }
        if(ion1.inverse_cosine_theta > 0.0 && d_after.x >= sim_r->max_depth) {
            DEBUGMSG("Max depth of %g tfu reached (d_after.x is %g).", sim_r->max_depth / C_TFU,  d_after.x / C_TFU);
            break;
        }
        if(ion1.inverse_cosine_theta < 0.0 && d_after.x < DEPTH_TOLERANCE) {
            DEBUGMSG("Surface reached, d_after.x = %g tfu.", d_after.x);
            break;
        }
        if(last) {
            DEBUGMSG("Last brick (earlier decision, because des_min = %g keV or because reaction product stopped in the sample or detector foil).", des_min->E / C_KEV);
            break;
        }
        if(!skipped) {
            double S_sigma = sqrt(detector_resolution(ws->det, sim_r->p.isotope, b->E) + b->S);
            assert(S_sigma > 0.0);
            double E_change = -ws->params->brick_width_sigmas * S_sigma / E_deriv;
            assert(E_change < 0.0);
            if(ws->params->brick_yield_max_variation > 0.0) {
                E_change = brick_step_yield_limited(ws, dt, sample, sim_r, &ion1, d_after, i_des, E_change);
            }
            if(ws->ms_spread) {
                E_change = brick_step_ms_limited(ws, b_prev, b, E_change);
            }
            ion1.E += E_change;
        }
    }
    if(i_brick == sim_r->n_bricks) {
        DEBUGMSG("Maybe not enough bricks (%zu)!", sim_r->n_bricks);
        sim_r->last_brick = i_brick - 1; /* For loop adds +1 if it runs through completely */
    } else {
        sim_r->last_brick = i_brick; /* There was a break before the for loop completed */
    }
    return EXIT_SUCCESS;
}

int simulate(const ion *incident, const depth depth_start, sim_workspace *ws, const sample *sample) {
    return simulate_reactions(incident, depth_start, ws, sample, ws->reactions, ws->n_reactions);
}

int simulate_reactions(const ion *incident, const depth depth_start, sim_workspace *ws, const sample *sample, sim_reaction **reactions, size_t n_reactions) {
    DEBUGMSG("Starting simulate(ion = %s (E = %.3lf keV, S = %.3lf keV, angles = %.3lf deg, %.3lf deg in sample), depth_start = %g tfu (i = %zu), ...)",
            incident->isotope->name, incident->E / C_KEV, C_FWHM * sqrt(incident->S) / C_KEV, incident->theta / C_DEG, incident->phi / C_DEG,
            depth_start.x / C_TFU, depth_start.i);
    geostragg_vars g = geostragg_vars_calculate(incident, ws->sim->sample_theta, ws->sim->sample_phi,
                                                ws->det, ws->sim->beam_aperture,
                                                ws->params->geostragg, ws->params->beta_manual);
    des_table *dt = des_table_compute(&ws->stop, &ws->stragg, ws->params, sample, incident, depth_start, ws->emin, ws->ds_beam_loss_angle, ws->screening_incident); /* Depth, energy and straggling of incident ion */
    if(!dt) {
        jabs_message(MSG_ERROR, "DES table computation failed.\n");
        return -1;
    }
#ifdef DEBUG
    des_table_print(stderr, dt);
#endif
    int error = FALSE;
    for(size_t i_reaction = 0; i_reaction < n_reactions; i_reaction++) {
        sim_reaction *sim_r = reactions[i_reaction];
        DEBUGMSG("Simulating reaction i_reaction = %zu type %s target %s (i_isotope = %zu, i_jibal = %zu) product %s (i_jibal = %zu)",
                i_reaction, reaction_type_to_string(sim_r->r->type),
                sim_r->r->target->name, sim_r->i_isotope, sim_r->r->target->i,
                sim_r->r->product->name, sim_r->r->product->i);
        if(simulate_reaction(incident, depth_start, ws, sample, dt, &g, sim_r)) {
            jabs_message(MSG_ERROR, "Simulating reaction %zu (%s) failed.\n", i_reaction + 1, reaction_name(sim_r->r));
            DEBUGMSG("Simulating reaction i_reaction = %zu failed.", i_reaction);
            error = TRUE;
            break;
        }
        DEBUGMSG("Finished. sim_r->last_brick = %zu (%zu/%zu). depth = %g tfu", sim_r->last_brick, sim_r->last_brick + 1, sim_r->n_bricks, sim_r->bricks[sim_r->last_brick].d.x / C_TFU);
        if(sim_r->last_brick + 1 == sim_r->n_bricks) {
            jabs_message(MSG_WARNING, "Reaction %s may have produced incomplete results. Use set bricks_n to increase number of bricks from current setting (%zu)", reaction_name(sim_r->r), sim_r->n_bricks);
        }
    }
    des_table_free(dt);
    if(error) {
        return -1;
    }
    size_t n_meaningful = sim_workspace_histograms_calculate_reactions(ws, reactions, n_reactions);
    DEBUGMSG("Finished simulate(), %zu out of %zu reactions managed to actually produce something.", n_meaningful, n_reactions);
    return (int)n_meaningful;
}

int simulate_init_reaction(sim_reaction *sim_r, const sample *sample, const sim_calc_params *params, const geostragg_vars *g, double emin, double emin_incident, double emax_incident) {
    assert(sim_r);
    sim_r->last_brick = 0;
    sim_r->stop = FALSE;
    ion_set_angle(&sim_r->p, g->theta_product, g->phi_product);
    if(sim_reaction_recalculate_internal_variables(sim_r, params, g->scatter_theta, emin, emin_incident, emax_incident)) {
        jabs_message(MSG_ERROR, "Recalculating internal variables of reaction failed.\n");
        return EXIT_FAILURE;
    }
    if(sim_r->stop) {
        sim_r->max_depth = 0.0;
        return EXIT_SUCCESS;
    }
    sim_r->max_depth = sample_isotope_max_depth(sample, sim_r->i_isotope);
    sim_reaction_reset_bricks(sim_r);
    if(sim_r->i_isotope >= sample->n_isotopes) { /* No target isotope for reaction. */
        DEBUGMSG("No target isotope (%zu) for reaction", sim_r->i_isotope);
        sim_r->stop = TRUE;
    }
    DEBUGMSG("Simulation reaction %s initialized. Max depth %g tfu. i_isotope=%zu, stop = %i.",
            reaction_name(sim_r->r), sim_r->max_depth / C_TFU, sim_r->i_isotope, sim_r->stop);
    return EXIT_SUCCESS;
}

int assign_stopping_Z2(jibal_gsto *gsto, const simulation *sim, int Z2) { /* Assigns stopping and straggling (GSTO) for given Z2. Goes through all possible Z1s (beam and reaction products). */
    int fail = FALSE;
    int Z1 = sim->beam_isotope->Z;
    DEBUGMSG("Assigning stopping in Z2 = %i.", Z2);
    if(assign_stopping_Z1_Z2(gsto, Z1, Z2)) {
        jabs_message(MSG_ERROR, "Can not assign stopping or straggling (beam Z1 = %i). Z2 = %i.\n", Z1, Z2);
        fail = TRUE;
    }
    for(size_t i_reaction = 0; i_reaction < sim->n_reactions; i_reaction++) {
        const reaction *r = sim->reactions[i_reaction];
        if(!r)
            continue;
        if(r->product->Z == Z1) {/* Z1 repeats, skip */
            continue;
        }
        Z1 = r->product->Z;
        if(assign_stopping_Z1_Z2(gsto, Z1, Z2)) {
            jabs_message(MSG_ERROR, "Can not assign stopping or straggling for reaction product. Reaction: %s.\n", reaction_name(r));
            fail = TRUE;
        }
    }
    return fail;
}

int assign_stopping_Z1_Z2(jibal_gsto *gsto, int Z1, int Z2) {
    if(Z1 < 1 || Z2 < 1) { /* Not a proper ion, stopping can't be assigned */
        DEBUGMSG("Assigning stopping Z1 = %i, Z2 = %i is a potential issue.", Z1, Z2);
        if(Z1 != 0) { /* Neutrons are a possible legitimate reaction product, don't warn */
            jabs_message(MSG_WARNING, "Assigning stopping for Z1 = %i in Z2 = %i is not possible.\n", Z1, Z2);
        }
        return EXIT_SUCCESS; /* Skips, doesn't fail */
    }
    if(!jibal_gsto_auto_assign(gsto, Z1, Z2)) {
        jabs_message(MSG_ERROR, "Assigning stopping for Z1 = %i in Z2 = %i fails.\n", Z1, Z2);
        return EXIT_FAILURE;
    }
    if(!jibal_gsto_get_assigned_file(gsto, GSTO_STO_ELE, Z1, Z2)) {
        jabs_message(MSG_ERROR, "No electronic stopping assigned for Z1 = %i in Z2 = %i.\n", Z1, Z2);
        return EXIT_FAILURE;
    }
    if(!jibal_gsto_get_assigned_file(gsto, GSTO_STO_STRAGG, Z1, Z2)) {
        jabs_message(MSG_ERROR, "No energy loss straggling assigned for Z1 = %i in Z2 = %i.\n", Z1, Z2);
        return EXIT_FAILURE;
    }
    DEBUGMSG("Assigning stopping Z1 = %i, Z2 = %i was a great success.", Z1, Z2);
    return EXIT_SUCCESS;
}

int assign_stopping(jibal_gsto *gsto, const simulation *sim) {
    /* TODO: simplify this by finding all possible Z1, Z2 combinations, considering target elements, beam and reactions before attempting to assign stopping/straggling (GSTO) */
    sample *sample = sim->sample;
    if(!sample) {
        jabs_message(MSG_ERROR, "Could not assign stopping, because sample is not set!\n");
        return 1;
    }
    int Z2 = -1;
    int fail = FALSE; /* We don't return immediately on failure since the user might want to know ALL failures at one go. */
    for(size_t i = 0; i < sample->n_isotopes; i++) {
        if(Z2 == sample->isotopes[i]->Z) {/* Z2 repeats, skip */
            continue;
        }
        Z2 = sample->isotopes[i]->Z;
        if(assign_stopping_Z2(gsto, sim, Z2)) {
            fail = TRUE;
        }
    }
    for(size_t i_det = 0; i_det < sim->n_det; i_det++) {
        const detector *det = sim->det[i_det];
        if(!det || !det->foil)
            continue;
        for(size_t i = 0; i < det->foil->n_isotopes; i++) {
            if(Z2 == det->foil->isotopes[i]->Z) {/* Z2 repeats, skip */
                continue;
            }
            Z2 = det->foil->isotopes[i]->Z;
            if(assign_stopping_Z2(gsto, sim, Z2)) {
                fail = TRUE;
            }
        }
    }
    return fail ? EXIT_FAILURE : EXIT_SUCCESS;
}

static size_t roughness_subspectra(const sample_range *r, double rough_layer_multiplier) { /* Number of subspectra for gamma roughness, zero if layer is not rough (gamma) */
    if(r->rough.model != ROUGHNESS_GAMMA) {
        return 0;
    }
    size_t n = (size_t)(r->rough.n * rough_layer_multiplier);
    if(n > ROUGHNESS_SUBSPECTRA_MAXIMUM) { /* Artificial limit to n */
        n = ROUGHNESS_SUBSPECTRA_MAXIMUM;
    }
    return n;
}

int simulate_with_roughness(sim_workspace *ws) {
    /* Note that ws->sample must not be modified here. It can be shared by several workspaces simulated in parallel (e.g. Jacobian of fit). */
    int status = 0;
    const double fluence_original = ws->fluence;
    const double rough_layer_multiplier = ws->params->rough_layer_multiplier;
    size_t n_rl = 0; /* Number of rough layers */
    for(size_t i = 0; i < ws->sample->n_ranges; i++) {
        const sample_range *r = &(ws->sample->ranges[i]);
        if(r->rough.model == ROUGHNESS_FILE || roughness_subspectra(r, rough_layer_multiplier) > 0) {
            n_rl++;
        }
    }
    DEBUGMSG("%zu rough layers", n_rl);
    if(!n_rl) {
        ion_set_angle(&ws->ion, 0.0 * C_DEG, 0.0);
        ion_rotate(&ws->ion, ws->sim->sample_theta, ws->sim->sample_phi);
        return simulate(&ws->ion, depth_seek(ws->sample, 0.0 * C_TFU), ws, ws->sample);
    }
    struct sample *sample_rough = sample_copy(ws->sample);
    size_t i_rl = 0;
    thick_prob_dist **tpds = calloc(n_rl, sizeof(thick_prob_dist *));
    if(!tpds) {
        return -1;
    }
    for(size_t i = 0; i < ws->sample->n_ranges; i++) {
        const sample_range *r = &(ws->sample->ranges[i]);
        const size_t n_sub = roughness_subspectra(r, rough_layer_multiplier);
        if(r->rough.model != ROUGHNESS_FILE && n_sub == 0) {
            continue;
        }
        tpds[i_rl] = NULL;
        if(r->rough.model == ROUGHNESS_GAMMA) {
            DEBUGMSG("Range %zu is rough (gamma), amount %g tfu, n = %zu spectra", i, ws->sample->ranges[i].rough.x/C_TFU, n_sub);
            tpds[i_rl] = thickness_probability_table_gamma(r->x, r->rough.x, n_sub);
        } else if(r->rough.model == ROUGHNESS_FILE) {
            DEBUGMSG("Range %zu is rough (FILE), filename = \"%s\"", i, r->rough.file->filename);
            tpds[i_rl] = thickness_probability_table_copy(r->rough.file->tpd);
        }
        if(tpds[i_rl]) {
            tpds[i_rl]->i_range = i;
            DEBUGMSG("TPD (i_range %zu) for depth %zu (%.3lf tfu nominal), roughness %.3lf tfu:", tpds[i_rl]->i_range, i, ws->sample->ranges[i].x/C_TFU, ws->sample->ranges[i].rough.x/C_TFU);
#ifdef DEBUG_VERBOSE
            thickness_probability_table_print(stderr, tpds[i_rl]);
#endif
            i_rl++;
        }
    }
    size_t iter_total = 1;
    for(i_rl = 0; i_rl < n_rl; i_rl++) { /* Calculate cumulative product (number of subspectra) */
        thick_prob_dist *tpd = tpds[i_rl];
        if(!tpd) {
            continue;
        }
        tpd->modulo = iter_total;
        iter_total *= tpd->n;
        DEBUGMSG("TPD %zu/%zu, modulo %zu, total %zu (cumulating)\n", i_rl, n_rl, tpd->modulo, iter_total)
    }
    for(size_t i_iter = 0; i_iter < iter_total; i_iter++) {
        DEBUGMSG("Roughness step %zu/%zu.", i_iter+1, iter_total);
        double p = 1.0;
        for(size_t i_range = 0; i_range < ws->sample->n_ranges; i_range++) { /* Reset ranges for every iter */
            sample_rough->ranges[i_range].x = ws->sample->ranges[i_range].x;
        }
        for(i_rl = 0; i_rl < n_rl; i_rl++) {
            thick_prob_dist *tpd = tpds[i_rl]; /* One particular thickness probability distribution ("i"th one) */
            if(!tpd) {
                continue;
            }
            size_t j = (i_iter / tpd->modulo) % tpd->n; /* "j"th roughness element */
            thick_prob *pj = &tpds[i_rl]->p[j]; /* ..is this one */
            p *= pj->prob; /* Probability is multiplied by the "i"th roughness, element "j" to get the subspectra weight */
            double x_diff = pj->x - ws->sample->ranges[tpd->i_range].x; /* Amount to change thickness of this and all subsequent layers */
            DEBUGMSG("Modifying ranges from %zu to %zu by %g tfu.", tpd->i_range, ws->sample->n_ranges, x_diff/C_TFU);
            for(size_t i_range = tpd->i_range; i_range < ws->sample->n_ranges; i_range++) {
                sample_rough->ranges[i_range].x += x_diff;
            }
        }
#ifdef DEBUG
        jabs_message(MSG_DEBUG, "Roughness subspectrum %zu / %zu", i_iter, iter_total);
        sample_print(sample_rough, FALSE, MSG_DEBUG);
#endif
        ws->fluence = p * fluence_original;
        ion_set_angle(&ws->ion, 0.0, 0.0);
        ion_rotate(&ws->ion, ws->sim->sample_theta, ws->sim->sample_phi);
        sample_thickness_recalculate(sample_rough);
        if(jabs_abort_requested()) {
            status = -1;
            break;
        }
        status = simulate(&ws->ion, depth_seek(ws->sample, 0.0), ws, sample_rough);
        if(status < 0) {
            break;
        }
    }
    for(size_t i = 0; i < n_rl; i++) {
        thickness_probability_table_free(tpds[i]);
    }
    sample_free(sample_rough);
    free(tpds);
    ws->fluence = fluence_original;
    return status;
}

static int ds_weight_compare(const void *a, const void *b) {
    const ds_weight *wa = *(const ds_weight * const *)a;
    const ds_weight *wb = *(const ds_weight * const *)b;
    return (wa->fluence > wb->fluence) - (wa->fluence < wb->fluence);
}

void ds_weights_skip_smallest(ds_weight *weights, size_t n, double fraction) { /* Marks to be skipped the trajectories with the smallest weights, which together account for at most given fraction of total weight */
    if(fraction <= 0.0 || n == 0) {
        return;
    }
    ds_weight **sorted = malloc(n * sizeof(ds_weight *));
    if(!sorted) {
        return;
    }
    size_t n_sorted = 0;
    double sum = 0.0;
    for(size_t i = 0; i < n; i++) {
        if(!weights[i].skip) {
            sorted[n_sorted++] = &weights[i];
            sum += weights[i].fluence;
        }
    }
    qsort(sorted, n_sorted, sizeof(ds_weight *), ds_weight_compare);
    double cumul = 0.0;
    for(size_t i = 0; i < n_sorted; i++) {
        cumul += sorted[i]->fluence;
        if(cumul > fraction * sum) {
            break;
        }
        sorted[i]->skip = TRUE;
    }
    free(sorted);
}

double ds_sample_offset(size_t i, int i_bin, double alpha, double shift) { /* Low-discrepancy (additive recurrence, R2 sequence) offset in [0, 1) for sample points of dual scattering, varies with depth step i. Sequence of each polar angle bin i_bin is shifted by a different amount, so sample points of different bins are not correlated. */
    double x = 0.5 + alpha * i + shift * i_bin;
    return x - floor(x);
}

static int ds_small_angle_possible(double g, double a, double cutoff, double angle_max) { /* Can a trajectory with one small scattering angle (below angle_max) meet the path length criterion (see ds_trajectory_accept())?
    * The small scattering changes the angle of one leg to the surface from g to g' in [g - angle_max, g + angle_max]. Supremum and infimum of the ratio of
    * path lengths (dual / single scattering) are (a + 1 / sin(g')) / (a + 1 / sin(g)), where a is the inverse sine of the angle of the other leg to the surface (reflection) or zero
    * (transmission). If g' can be zero or negative (leg parallel to surface or reversed), the ratio is unbounded. */
    if(g <= angle_max) {
        return TRUE;
    }
    const double r_max = (a + 1.0 / sin(g - angle_max)) / (a + 1.0 / sin(g));
    const double r_min = (a + 1.0 / sin(GSL_MIN_DBL(g + angle_max, C_PI_2))) / (a + 1.0 / sin(g));
    return (r_max > cutoff || r_min * cutoff < 1.0);
}

static int ds_offset_index(int i_polar, int n_small, int n_large, int n_small_steps) { /* Index of sample point sequence of a polar angle bin (see ds_sample_offset()): large angle bins first, then small angle bins and cone, so sample points of large angle bins do not depend on small angle settings */
    if(i_polar < n_small) {
        return n_large + i_polar;
    }
    if(i_polar < n_small + n_large) {
        return i_polar - n_small;
    }
    return n_large + n_small_steps + (i_polar - n_small - n_large);
}

typedef struct ds_trajectory_index { /* First scattering of a dual scattering trajectory: polar angle bin, target isotope and azimuthal step */
    int i_polar;
    size_t i_isotope;
    int i_azi;
    int recoil; /* -1: incident beam scatters first. Otherwise recoil-first trajectory, index of ws->ds_recoils (i_isotope is then the target isotope of the ERD reaction). */
} ds_trajectory_index;

static sim_workspace *ds_workspace_clone(const sim_workspace *ws) { /* Workspace for dual scattering trajectories calculated in another thread, in the same state as ws (see simulate_with_ds()) */
    sim_workspace *ws_t = sim_workspace_init(ws->jibal, ws->sim, ws->det);
    if(!ws_t) {
        return NULL;
    }
    if(ws_t->n_reactions != ws->n_reactions || ws_t->n_bricks != ws->n_bricks) {
        sim_workspace_free(ws_t);
        return NULL;
    }
    sim_calc_params_free(ws_t->params);
    ws_t->params = sim_calc_params_defaults(NULL);
    sim_calc_params_copy(ws->params, ws_t->params);
    sim_calc_params_update(ws_t->params);
    ws_t->ds_traj = ws->ds_traj;
    ws_t->ms_spread = ws->ms_spread;
    ws_t->ds_running = ws->ds_running;
    ws_t->stop.ms = ws->stop.ms ? ws_t->ms : NULL;
    ws_t->stragg.ms = ws->stragg.ms ? ws_t->ms : NULL;
    return ws_t;
}

static void ds_workspaces_free(sim_workspace **wss, int n_threads) { /* Frees workspaces of other threads, wss[0] is the original workspace */
    if(!wss) {
        return;
    }
    for(int i = 1; i < n_threads; i++) {
        sim_workspace_free(wss[i]);
    }
    free(wss);
}

static void ds_histogram_add(jabs_histogram *h, const jabs_histogram *h_add) {
    if(!h || !h_add) {
        return;
    }
    for(size_t j = 0; j < h->n && j < h_add->n; j++) {
        h->bin[j] += h_add->bin[j];
    }
}

static void ds_workspaces_sum(sim_workspace **wss, int n_threads) { /* Adds dual scattering spectra of other threads to the original workspace, in a fixed order. Then spectra of recoil-first trajectories are added to the ERD reactions. */
    sim_workspace *ws = wss[0];
    for(int i = 1; i < n_threads; i++) {
        for(size_t i_recoil = 0; i_recoil < ws->n_ds_recoils && i_recoil < wss[i]->n_ds_recoils; i_recoil++) {
            const ds_recoil *dr = &ws->ds_recoils[i_recoil], *dr_t = &wss[i]->ds_recoils[i_recoil];
            for(size_t j = 0; j < dr->n && j < dr_t->n; j++) {
                ds_histogram_add(dr->sim_r[j]->histo_ds, dr_t->sim_r[j]->histo_ds);
            }
        }
        for(size_t i_reaction = 0; i_reaction < ws->n_reactions; i_reaction++) {
            jabs_histogram *h = ws->reactions[i_reaction]->histo_ds;
            const jabs_histogram *h_t = wss[i]->reactions[i_reaction]->histo_ds;
            if(!h || !h_t) {
                continue;
            }
            for(size_t j = 0; j < h->n && j < h_t->n; j++) {
                h->bin[j] += h_t->bin[j];
            }
        }
    }
    for(size_t i_recoil = 0; i_recoil < ws->n_ds_recoils; i_recoil++) {
        const ds_recoil *dr = &ws->ds_recoils[i_recoil];
        sim_reaction *sim_erd = ws->reactions[dr->i_erd];
        for(size_t j = 0; j < dr->n; j++) {
            ds_histogram_add(sim_erd->histo_ds, dr->sim_r[j]->histo_ds);
            sim_erd->n_convolution_calls += dr->sim_r[j]->n_convolution_calls;
        }
    }
}

int simulate_with_ds(sim_workspace *ws) {
    if(!ws) {
        jabs_message(MSG_ERROR, "Congratulations, you've found a bug in %s:%i.\n", __FILE__, __LINE__);
        return EXIT_FAILURE;
    }
    const double fluence = ws->fluence;
    const int ds = ws->params->ds && sim_cs_ds(ws->sim) != JABS_CS_NONE; /* cs_ds none disables dual scattering */
    if(ds && ws->params->ds_beam_loss) { /* Single scattering with incident beam attenuated by dual scattering. Small angles are not included, since most of those trajectories are rejected by the path length criterion, i.e. they are still single scattering. */
        ws->ds_beam_loss_angle = ws->params->ds_small_angle_max;
    }
    int status = simulate_with_roughness(ws);
    ws->ds_beam_loss_angle = 0.0;
    if(status < 0) {
        return EXIT_FAILURE;
    }
    if(!ds) { /* Dual scattering spectra (if allocated) remain zero */
        sim_workspace_calculate_sum_spectra(ws);
        return sim_workspace_calculate_pileup(ws);
    }
    ion_set_angle(&ws->ion, 0.0, 0.0);
    ion_rotate(&ws->ion, ws->sim->sample_theta, ws->sim->sample_phi);
    ion ion1 = ws->ion;
    depth d_before = depth_seek(ws->sample, 0.0);
    int ds_steps_polar = ws->params->ds_steps_polar;
    int ds_steps_polar_substeps = ws->params->ds_steps_polar_substeps;
    int ds_steps_azi = ws->params->ds_steps_azi;
    const int ds_steps_small = ws->params->ds_small_angles != DS_SMALL_ANGLES_FALSE ? ws->params->ds_small_angle_steps : 0;
    const double ds_small_angle_min = ws->params->ds_small_angle_min;
    const double ds_angle_max = ws->params->ds_small_angle_max; /* Scattering angles below this are small */
    const double ds_path_cutoff = ws->params->ds_path_cutoff;
    const int ds_lateral_spread = ws->params->ds_lateral_spread;
    const double inverse_cosine_in = fabs(ion1.inverse_cosine_theta);
    const int n_bins = ds_steps_small + ds_steps_polar;
    const size_t n_isotopes = ws->sample->n_isotopes;
    const size_t n_traj = n_bins * n_isotopes; /* First scattering: polar angle bin and target isotope */
    const size_t n_recoils = ws->n_ds_recoils; /* Recoil-first trajectories: recoil of each ERD reaction, recoil angles from 0 to 90 deg in ds_steps_polar bins */
    const int n_bins_recoil = n_recoils ? ds_steps_polar : 0;
    const double recoil_step = C_PI_2 / ds_steps_polar;
    const size_t n_traj_recoil = n_bins_recoil * n_recoils;
    double *bin_low = malloc(n_bins * sizeof(double));
    double *bin_high = malloc(n_bins * sizeof(double));
    ds_weight *weights = malloc((n_traj + n_traj_recoil) * sizeof(ds_weight));
    ds_weight *weights_recoil = weights + n_traj; /* Recoil-first, weights_recoil[i_polar * n_recoils + i_recoil] */
    if(!bin_low || !bin_high || !weights) {
        free(bin_low);
        free(bin_high);
        free(weights);
        return EXIT_FAILURE;
    }
    for(int i = 0; i < ds_steps_small; i++) { /* Logarithmic steps for small angles */
        bin_low[i] = ds_small_angle_min * pow(ds_angle_max / ds_small_angle_min, (1.0 * i) / ds_steps_small);
        bin_high[i] = ds_small_angle_min * pow(ds_angle_max / ds_small_angle_min, (1.0 * (i + 1)) / ds_steps_small);
    }
    for(int i = 0; i < ds_steps_polar; i++) {
        double step = (C_PI - ds_angle_max) / ds_steps_polar;
        bin_low[ds_steps_small + i] = ds_angle_max + i * step;
        bin_high[ds_steps_small + i] = ds_angle_max + (i + 1) * step;
    }
    /* First scattering directions sample a grid of polar angle bins (relative to incident direction) and azimuthal steps. Only directions with second
     * scattering angle (to the detector) of at least ds_angle_max are calculated from this grid. When small angles are enabled, directions
     * close to the detector direction (small second scattering angle) are sampled separately, logarithmically in second scattering angle and in azimuthal
     * steps around the detector direction ("cone"), since the second scattering cross section is strongly peaked at small angles. */
    const rot_vect v_in = rot_vect_rotate(ws->sim->sample_theta, ws->sim->sample_phi, rot_vect_from_angles(0.0, 0.0)); /* Incident direction in sample coordinate system */
    const rot_vect v_det = detector_direction(ws->sim->sample_theta, ws->sim->sample_phi, ws->det);
    int ds_first_small = FALSE; /* Trajectories with a small first scattering angle can meet the path length criterion */
    int ds_second_small = FALSE; /* Same for small second scattering angle */
    if(ws->params->ds_small_angles != DS_SMALL_ANGLES_FALSE) {
        const double g_in = C_PI_2 - acos(GSL_MIN_DBL(fabs(v_in.z), 1.0)); /* Angles to sample surface */
        const double g_out = C_PI_2 - acos(GSL_MIN_DBL(fabs(v_det.z), 1.0));
        const int reflection = (v_det.z < 0.0); /* Detector on the same side as beam, otherwise exit through the back of the sample (transmission) */
        ds_first_small = ds_small_angle_possible(g_in, reflection ? 1.0 / GSL_MAX_DBL(sin(g_out), 1e-9) : 0.0, ds_path_cutoff, ds_angle_max);
        ds_second_small = ds_small_angle_possible(g_out, reflection ? 1.0 / GSL_MAX_DBL(sin(g_in), 1e-9) : 0.0, ds_path_cutoff, ds_angle_max);
        if(ws->progress) {
            jabs_message(MSG_INFO, "Dual scattering small angles: first scattering %s, second scattering %s (angles to surface %.2lf deg in, %.2lf deg out, path length cutoff %g).\n",
                         ds_first_small ? "yes" : "no", ds_second_small ? "yes" : "no", g_in / C_DEG, g_out / C_DEG, ds_path_cutoff, ds_angle_max);
        }
    }
    const int ds_small_angles = ds_first_small || ds_second_small;
    if(ws->progress && n_recoils) {
        jabs_message(MSG_INFO, "Dual scattering includes recoils scattered towards the detector (recoil first) for %zu ERD reaction%s.\n", n_recoils, n_recoils == 1 ? "" : "s");
    }
    const int n_cone_polar = ds_second_small ? ws->params->ds_small_angle_steps : 0;
    const int n_cone_azi = ds_steps_azi;
    const double cone_log_step = n_cone_polar ? log(ds_angle_max / ds_small_angle_min) / n_cone_polar : 0.0;
    sim_calc_params_ds_trajectories(ws->params); /* This makes DS faster. Changes to ws->params are not reverted, but they don't affect original sim settings */
    const int ds_lateral = ds_lateral_spread && ws->ms;
    if(ds_lateral) {
        ws->params->bricks_skip_zero_conc_ranges = FALSE; /* Ions can spread into layers that do not contain the target isotope */
    }
    sim_calc_params_update(ws->params);
    const jibal_isotope *incident = ws->sim->beam_isotope;
    int last = FALSE;
    jabs_message(MSG_VERBOSE, "Dual scattering simulation starts.\n\n");
    double emin = ws->emin;
    ws->ds_traj.angle_min = ds_angle_max;
    ws->ds_traj.path_cutoff = ds_path_cutoff;
    ws->ds_traj.inverse_cosine_in = inverse_cosine_in;
    const ms_model *stop_ms_orig = ws->stop.ms;
    if(ds_lateral) { /* Angular spread is needed along second leg */
        ws->stop.ms = ws->ms;
        ws->stragg.ms = ws->ms;
    }
    const int ms_spread_orig = ws->ms_spread;
    ws->ms_spread = FALSE; /* Energy spread due to multiple scattering is not calculated for dual scattering trajectories (straggling is) */
    ws->ds_running = TRUE; /* Spectra from here on are convoluted into dual scattering histograms */
    for(size_t i_recoil = 0; i_recoil < ws->n_ds_recoils; i_recoil++) { /* Recoil-first spectra are collected here first, then added to ERD reactions (ds_workspaces_sum()) */
        const ds_recoil *dr = &ws->ds_recoils[i_recoil];
        for(size_t j = 0; j < dr->n; j++) {
            jabs_histogram_reset(dr->sim_r[j]->histo_ds);
        }
    }
    const double grazing_inverse_cosine_max = 1.0 / sin(GSL_MAX_DBL(ws->params->ds_grazing_angle, DUAL_SCATTER_GRAZING_ANGLE_MIN));
    int progress_shown = FALSE;
    const double t_start = jabs_clock();
    double t_progress = t_start;
    const double E_start = ion1.E;
    size_t n_trajectories = 0;
    int n_threads = 1;
#ifdef _OPENMP
    if(ws->ds_parallel) {
        n_threads = omp_get_max_threads();
    }
#endif
    sim_workspace **wss = calloc(n_threads, sizeof(sim_workspace *)); /* Workspace of each thread, wss[0] is ws */
    ds_trajectory_index *trajs = malloc((n_isotopes * (n_bins * ds_steps_azi + n_cone_polar * n_cone_azi) + n_recoils * (n_bins_recoil * ds_steps_azi + n_cone_polar * n_cone_azi)) * sizeof(ds_trajectory_index)); /* Trajectories of one depth step */
    if(!wss || !trajs) {
        free(wss);
        free(trajs);
        free(bin_low);
        free(bin_high);
        free(weights);
        return EXIT_FAILURE;
    }
    wss[0] = ws;
    for(int i = 1; i < n_threads; i++) {
        wss[i] = ds_workspace_clone(ws);
        if(!wss[i]) {
            jabs_message(MSG_WARNING, "Could not make workspaces for parallel dual scattering, using %i thread%s.\n", i, i == 1 ? "" : "s");
            n_threads = i;
            break;
        }
    }
    if(n_threads > 1) {
        jabs_message(MSG_VERBOSE, "Dual scattering trajectories are calculated in %i threads.\n", n_threads);
    }
    for(size_t i_depth = 0; ; i_depth++) {
        if(last) {
            break;
        }
        if(jabs_abort_requested()) {
            status = -1;
            break;
        }
        double E_front = ion1.E;
        if(E_front <= emin)
            break;
        double E_step = ws->params->ds_incident_stop_step_factor * stop_step_calc(&ws->params->incident_stop_params, &ion1);
        if(E_front - E_step <= emin) { /* Fix last step to be "just enough" */
            last = TRUE;
            E_step = E_front - emin;
            if(E_step < emin * 0.2) { /* The step would be really small, let's not take it */
                break;
            }
        }
        depth d_after = stop_step(&ws->stop, &ws->stragg, &ion1, ws->sample, d_before, E_step);
        double thick_step = depth_diff(d_before, d_after);
        const depth d_halfdepth = {.x = (d_before.x + d_after.x) /
                                        2.0, .i = d_after.i}; /* Stop step performs all calculations in a single range (the one in output!). That is why d_after.i instead of d_before.i */
        double E_back = ion1.E;
        const double E_mean = (E_front + E_back) / 2.0;

        jabs_message(MSG_VERBOSE, "\rDS depth from %9.3lf to %9.3lf tfu, E from %6.1lf to %6.1lf keV.", d_before.x / C_TFU, d_after.x / C_TFU, E_front / C_KEV,
                     E_back / C_KEV);
        int n_running = 0; /* How many reactions are still producing data, largest number of all simulations for this depth step. */
        for(int i_polar = 0; i_polar < n_bins; i_polar++) { /* Weights (fraction of incident ions scattered) of all first scattering possibilities */
            const double ds_polar_low = bin_low[i_polar];
            const double ds_polar_step = bin_high[i_polar] - ds_polar_low;
            const double ds_polar = ds_polar_low + ds_polar_step * ds_sample_offset(i_depth, ds_offset_index(i_polar, ds_steps_small, ds_steps_polar, ws->params->ds_small_angle_steps), DUAL_SCATTER_SAMPLE_ALPHA_POLAR, DUAL_SCATTER_SAMPLE_SHIFT_POLAR); /* Position of sample point inside polar angle bin */
            for(size_t i = 0; i < n_isotopes; i++) {
                ds_weight *dw = &weights[i_polar * n_isotopes + i];
                dw->fluence = 0.0;
                dw->skip = TRUE;
                double c = get_conc(ws->sample, d_halfdepth, i);
                if(c < ABUNDANCE_THRESHOLD) {
                    continue;
                }
                if(i_polar < ds_steps_small && !ds_first_small) { /* Small first scattering angle, path length criterion can not be met. Bins are kept, so sample points of other bins do not change. */
                    continue;
                }
                const jibal_isotope *target = ws->sample->isotopes[i];
                const double theta_max = incident->mass >= target->mass ? asin(target->mass / incident->mass) : C_PI; /* Maximum scattering angle */
                if(ds_polar > theta_max) { /* Scattering not possible */
                    continue;
                }
                double cs = 0.0;
                for(int polar_substep = 0; polar_substep < ds_steps_polar_substeps; polar_substep++) {
                    double ds_polar_sub = ds_polar_low + ds_polar_step * (polar_substep + 0.5) / (ds_steps_polar_substeps * 1.0);
                    if(ds_polar_sub >= theta_max) { /* Substeps of the bin above maximum scattering angle do not contribute (cross section is not defined there) */
                        continue;
                    }
                    cs += screening_model_cross_section_rbs(&ws->screening_incident[i], incident, target, ds_polar_sub, E_mean) * sin(ds_polar_sub) / (ds_steps_polar_substeps * 1.0);
                }
                dw->fluence = c * cs * thick_step * ion1.inverse_cosine_theta * (2.0 * C_PI) * ds_polar_step; /* Fraction of incident ions scattered into this polar angle bin */
                dw->skip = FALSE;
            }
        }
        ds_weights_skip_smallest(weights, n_traj, ws->params->ds_skip_fraction);
        for(int i_polar = 0; i_polar < n_bins_recoil; i_polar++) { /* Weights of recoil-first trajectories, cross section of the ERD reaction */
            for(size_t i_recoil = 0; i_recoil < n_recoils; i_recoil++) {
                ds_weight *dw = &weights_recoil[i_polar * n_recoils + i_recoil];
                dw->fluence = 0.0;
                dw->skip = TRUE;
                const sim_reaction *sim_erd = ws->reactions[ws->ds_recoils[i_recoil].i_erd];
                const double c = get_conc(ws->sample, d_halfdepth, sim_erd->i_isotope);
                if(c < ABUNDANCE_THRESHOLD || E_mean < sim_erd->r->E_min || E_mean > sim_erd->r->E_max) {
                    continue;
                }
                double cs = 0.0;
                for(int polar_substep = 0; polar_substep < ds_steps_polar_substeps; polar_substep++) {
                    const double phi_sub = recoil_step * (i_polar + (polar_substep + 0.5) / (ds_steps_polar_substeps * 1.0));
                    cs += screening_model_cross_section_erd(&sim_erd->screening, incident, sim_erd->r->target, phi_sub, E_mean) * sin(phi_sub) / (ds_steps_polar_substeps * 1.0);
                }
                dw->fluence = c * cs * thick_step * ion1.inverse_cosine_theta * (2.0 * C_PI) * recoil_step; /* Fraction of incident ions producing recoils into this polar angle bin */
                dw->skip = (dw->fluence <= 0.0);
            }
        }
        ds_weights_skip_smallest(weights_recoil, n_traj_recoil, ws->params->ds_skip_fraction);
        int n_traj_step = 0;
        for(int i_polar = 0; i_polar < n_bins; i_polar++) {
            for(size_t i = 0; i < n_isotopes; i++) {
                if(weights[i_polar * n_isotopes + i].skip) {
                    continue;
                }
                for(int i_azi = 0; i_azi < ds_steps_azi; i_azi++) {
                    trajs[n_traj_step++] = (ds_trajectory_index) {.i_polar = i_polar, .i_isotope = i, .i_azi = i_azi, .recoil = -1};
                }
            }
        }
        for(size_t i = 0; i < n_isotopes; i++) {
            if(get_conc(ws->sample, d_halfdepth, i) < ABUNDANCE_THRESHOLD) {
                continue;
            }
            for(int i_cone = 0; i_cone < n_cone_polar; i_cone++) {
                for(int i_azi = 0; i_azi < n_cone_azi; i_azi++) {
                    trajs[n_traj_step++] = (ds_trajectory_index) {.i_polar = n_bins + i_cone, .i_isotope = i, .i_azi = i_azi, .recoil = -1};
                }
            }
        }
        for(size_t i_recoil = 0; i_recoil < n_recoils; i_recoil++) { /* Recoil-first trajectories, grid of recoil angles and cone around detector direction */
            const size_t i_target = ws->reactions[ws->ds_recoils[i_recoil].i_erd]->i_isotope;
            for(int i_polar = 0; i_polar < n_bins_recoil; i_polar++) {
                if(weights_recoil[i_polar * n_recoils + i_recoil].skip) {
                    continue;
                }
                for(int i_azi = 0; i_azi < ds_steps_azi; i_azi++) {
                    trajs[n_traj_step++] = (ds_trajectory_index) {.i_polar = i_polar, .i_isotope = i_target, .i_azi = i_azi, .recoil = (int)i_recoil};
                }
            }
            if(i_target >= n_isotopes || get_conc(ws->sample, d_halfdepth, i_target) < ABUNDANCE_THRESHOLD) {
                continue;
            }
            for(int i_cone = 0; i_cone < n_cone_polar; i_cone++) {
                for(int i_azi = 0; i_azi < n_cone_azi; i_azi++) {
                    trajs[n_traj_step++] = (ds_trajectory_index) {.i_polar = n_bins_recoil + i_cone, .i_isotope = i_target, .i_azi = i_azi, .recoil = (int)i_recoil};
                }
            }
        }
        int error = FALSE;
        size_t n_traj_done = 0;
        /* Trajectories are distributed to threads in a fixed way (round-robin), so results do not depend on timing. Each thread has its own workspace and spectra. */
#pragma omp parallel for num_threads(n_threads) schedule(static, 1) reduction(max:n_running) reduction(+:n_traj_done) if(n_threads > 1)
        for(int k = 0; k < n_traj_step; k++) {
#ifdef _OPENMP
            sim_workspace *ws_t = wss[omp_get_thread_num()];
#else
            sim_workspace *ws_t = ws;
#endif
            const ds_trajectory_index *ti = &trajs[k];
            assert(ti->i_isotope < n_isotopes);
            assert(ti->recoil < (int)n_recoils);
            const int recoil = (ti->recoil >= 0);
            const int offset_index = recoil ? ds_steps_polar + 2 * ws->params->ds_small_angle_steps + ti->i_polar : ds_offset_index(ti->i_polar, ds_steps_small, ds_steps_polar, ws->params->ds_small_angle_steps); /* Recoil-first bins have sequences of their own */
            const double polar_offset = ds_sample_offset(i_depth, offset_index, DUAL_SCATTER_SAMPLE_ALPHA_POLAR, DUAL_SCATTER_SAMPLE_SHIFT_POLAR); /* Position of sample point inside polar angle bin */
            const double azi_offset = ds_sample_offset(i_depth, offset_index, DUAL_SCATTER_SAMPLE_ALPHA_AZI, DUAL_SCATTER_SAMPLE_SHIFT_AZI); /* Offset of azimuthal angles (in steps) */
            const jibal_isotope *target = ws->sample->isotopes[ti->i_isotope];
            const int cone = (ti->i_polar >= (recoil ? n_bins_recoil : n_bins));
            double ds_polar; /* First scattering angle (recoil angle for recoil-first trajectories) */
            double weight; /* Fraction of incident ions scattered into this direction (solid angle element) */
            rot_vect v2; /* Direction after first scattering */
            if(recoil) {
                const sim_reaction *sim_erd = ws->reactions[ws->ds_recoils[ti->recoil].i_erd];
                if(cone) {
                    const double theta2 = ds_small_angle_min * exp(cone_log_step * ((ti->i_polar - n_bins_recoil) + polar_offset));
                    const double phi2 = C_2PI * (ti->i_azi + azi_offset) / (n_cone_azi * 1.0);
                    v2 = rot_vect_deflect(v_det, theta2, phi2);
                    ds_polar = rot_vect_angle(v_in, v2);
                    if(ds_polar >= C_PI_2 || E_mean < sim_erd->r->E_min || E_mean > sim_erd->r->E_max) { /* Recoil not possible */
                        continue;
                    }
                    const double c = get_conc(ws->sample, d_halfdepth, ti->i_isotope);
                    const double cs = screening_model_cross_section_erd(&sim_erd->screening, incident, target, ds_polar, E_mean);
                    weight = c * cs * thick_step * inverse_cosine_in * sin(theta2) * theta2 * cone_log_step * C_2PI / (n_cone_azi * 1.0);
                } else {
                    ds_polar = recoil_step * (ti->i_polar + polar_offset);
                    const double ds_azi = C_2PI * (ti->i_azi + azi_offset) / (ds_steps_azi * 1.0);
                    v2 = rot_vect_deflect(v_in, ds_polar, ds_azi);
                    weight = weights_recoil[ti->i_polar * n_recoils + ti->recoil].fluence / (1.0 * ds_steps_azi);
                }
            } else if(cone) { /* Second scattering angle (to detector) and azimuth around detector direction are sampled */
                const double theta2 = ds_small_angle_min * exp(cone_log_step * ((ti->i_polar - n_bins) + polar_offset));
                const double phi2 = C_2PI * (ti->i_azi + azi_offset) / (n_cone_azi * 1.0);
                v2 = rot_vect_deflect(v_det, theta2, phi2);
                ds_polar = rot_vect_angle(v_in, v2);
                const double theta_max = incident->mass >= target->mass ? asin(target->mass / incident->mass) : C_PI;
                if(ds_polar < ds_angle_max || ds_polar >= theta_max) { /* Both angles small (rejected by path length criterion) or scattering not possible */
                    continue;
                }
                const double c = get_conc(ws->sample, d_halfdepth, ti->i_isotope);
                const double cs = screening_model_cross_section_rbs(&ws->screening_incident[ti->i_isotope], incident, target, ds_polar, E_mean);
                weight = c * cs * thick_step * inverse_cosine_in * sin(theta2) * theta2 * cone_log_step * C_2PI / (n_cone_azi * 1.0); /* Solid angle sin(theta2) dtheta2 dphi2, theta2 uniform in log */
            } else {
                const double ds_polar_low = bin_low[ti->i_polar];
                const double ds_polar_step = bin_high[ti->i_polar] - ds_polar_low;
                ds_polar = ds_polar_low + ds_polar_step * polar_offset;
                const double ds_azi = C_2PI * (ti->i_azi + azi_offset) / (ds_steps_azi * 1.0);
                v2 = rot_vect_deflect(v_in, ds_polar, ds_azi);
                weight = weights[ti->i_polar * n_isotopes + ti->i_isotope].fluence / (1.0 * ds_steps_azi);
            }
            ion ion2 = ion1;
            double K;
            if(recoil) { /* Recoil continues instead of the incident ion */
                const sim_reaction *sim_erd = ws->reactions[ws->ds_recoils[ti->recoil].i_erd];
                ion_set_isotope(&ion2, sim_erd->p.isotope);
                ion2.nucl_stop = sim_erd->p.nucl_stop;
                ion2.ion_gsto = sim_erd->p.ion_gsto;
                K = jibal_kin_erd(incident->mass, target->mass, ds_polar);
            } else {
                K = jibal_kin_rbs(incident->mass, target->mass, ds_polar, '+');
            }
            assert(K >= 0.0 && K <= 1.0);
            ion2.E *= K;
            ion2.S *= pow2(K);
            ion2.K3 *= K * K * K;
            if(ion2.E <= emin) { /* Ions are not transported below emin (e.g. recoils close to 90 deg) */
                continue;
            }
            double theta_v2, phi_v2;
            rot_vect_to_angles(v2, &theta_v2, &phi_v2);
            ion_set_angle(&ion2, theta_v2, phi_v2);
            if(fabs(ion2.inverse_cosine_theta) > grazing_inverse_cosine_max) { /* Path (nearly) parallel to surface */
                continue;
            }
            ws_t->fluence = weight * fluence;
            ws_t->ds_traj.x1 = d_halfdepth.x;
            ws_t->ds_traj.l1 = d_halfdepth.x * inverse_cosine_in;
            ws_t->ds_traj.first_small = !recoil && (ds_polar < ds_angle_max); /* Recoil-first trajectories have no corresponding single scattering with a small first angle */
            ws_t->ds_traj.active = ds_small_angles;
            ws_t->ds_traj.lateral = ds_lateral;
            double scatangle = scattering_angle(&ion2, ws->sim->sample_theta, ws->sim->sample_phi, ws->det);
            if(d_before.x == 0.0) {
                DEBUGMSG("DS polar %.3lf, scatter %.3lf, cone %i", ds_polar/C_DEG, scatangle/C_DEG, cone);
            }
            if(cone || scatangle > ds_angle_max * (1.0 - 1e-6)) { /* Directions close to detector direction are calculated only in the cone */
                int n_ok;
                if(recoil) {
                    const ds_recoil *dr = &ws_t->ds_recoils[ti->recoil];
                    n_ok = simulate_reactions(&ion2, d_halfdepth, ws_t, ws->sample, dr->sim_r, dr->n);
                } else {
                    n_ok = simulate(&ion2, d_halfdepth, ws_t, ws->sample);
                }
                n_traj_done++;
                if(n_ok < 0) {
#pragma omp atomic write
                    error = TRUE;
                    continue;
                }
                if(n_ok > n_running) {
                    n_running = n_ok;
                }
            }
        }
        n_trajectories += n_traj_done;
        for(int i = 0; i < n_threads; i++) {
            wss[i]->ds_traj.active = FALSE;
            wss[i]->ds_traj.lateral = FALSE;
        }
        if(error) {
            ws->stop.ms = stop_ms_orig;
            ws->stragg.ms = stop_ms_orig;
            ws->ms_spread = ms_spread_orig;
            ws->ds_running = FALSE;
            ds_workspaces_free(wss, n_threads);
            free(trajs);
            free(bin_low);
            free(bin_high);
            free(weights);
            return EXIT_FAILURE;
        }
        ws->ds_traj.active = FALSE;
        const double t_now = jabs_clock();
        if(ws->progress && t_now - t_progress >= DUAL_SCATTER_PROGRESS_INTERVAL) {
            t_progress = t_now;
            double fraction = (E_start - E_back) / (E_start - emin);
            fraction = GSL_MIN_DBL(GSL_MAX_DBL(fraction, 0.0), 1.0);
            jabs_progress(fraction, "Dual scattering: E = %.1lf keV, depth %.0lf tfu", E_back / C_KEV, d_after.x / C_TFU);
            progress_shown = TRUE;
        }
        if(ws->sample->ranges[ws->sample->n_ranges - 1].x - d_after.x < 0.01 * C_TFU)
            break;
        d_before = d_after;
        jabs_message(MSG_VERBOSE, " %3i reactions ok.", n_running);
        if(n_running == 0) {
            break;
        }
    }
    ds_workspaces_sum(wss, n_threads);
    ds_workspaces_free(wss, n_threads);
    free(trajs);
    free(bin_low);
    free(bin_high);
    free(weights);
    ws->fluence = fluence;
    ws->stop.ms = stop_ms_orig;
    ws->stragg.ms = stop_ms_orig;
    ws->ms_spread = ms_spread_orig;
    ws->ds_running = FALSE;
    if(progress_shown) {
        jabs_progress_done();
    }
    if(ws->progress) {
        jabs_message(MSG_INFO, "Dual scattering: %zu trajectories in %.1lf s.\n", n_trajectories, jabs_clock() - t_start);
    }
    if(status < 0) {
        jabs_message(MSG_ERROR, "Dual scattering simulation aborted.\n");
        return EXIT_FAILURE;
    }
    jabs_message(MSG_VERBOSE, "\nDual scattering simulation complete.\n");
    sim_workspace_calculate_sum_spectra(ws);
    return sim_workspace_calculate_pileup(ws);
}
