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
#include <math.h>
#include <jibal_kin.h>
#include <ctype.h>
#include "reaction.h"
#include "screening.h"
#include "simulation.h"
#include "fit.h"
#include "detector.h"
#include "script_props.h"
#include "script_functions.h"

#define SET_ERR(...) snprintf(err, SCRIPT_ERR_LEN, __VA_ARGS__)

/* mass("28Si"), mass("Si"), Z("Si"), kin_rbs(), kin_erd(), kin_nra() */

static const jibal *host_jibal(script_interp *in) {
    const script_session *s = script_interp_host_ctx(in);
    return s ? s->jibal : NULL;
}

static int isotope_or_element(script_interp *in, const script_value *v, const jibal_isotope **isotope, const jibal_element **element, char *err) { /* One of them is set */
    const jibal *jibal = host_jibal(in);
    *isotope = NULL;
    *element = NULL;
    if(v->type != SCRIPT_VALUE_STRING) {
        SET_ERR("expected an isotope or an element (e.g. \"28Si\" or \"Si\")");
        return -1;
    }
    if(!jibal) {
        SET_ERR("isotope data is not available");
        return -1;
    }
    *isotope = jibal_isotope_find(jibal->isotopes, script_value_str(v), 0, 0);
    if(!*isotope) {
        *element = jibal_element_find(jibal->elements, script_value_str(v));
    }
    if(!*isotope && !*element) {
        SET_ERR("\"%s\" is not an isotope or an element", script_value_str(v));
        return -1;
    }
    return 0;
}

static int arg_isotope(script_interp *in, const script_value *v, const jibal_isotope **isotope, char *err) {
    const jibal_element *element;
    if(isotope_or_element(in, v, isotope, &element, err)) {
        return -1;
    }
    if(!*isotope) {
        const jibal_isotope *common = NULL;
        for(size_t i = 0; i < element->n_isotopes; i++) {
            if(!common || element->isotopes[i]->abundance > common->abundance) {
                common = element->isotopes[i];
            }
        }
        SET_ERR("\"%s\" is an element, an isotope is needed (e.g. \"%s\")", script_value_str(v), common ? common->name : "28Si");
        return -1;
    }
    return 0;
}

static int arg_mass(script_interp *in, const script_value *v, double *m, char *err) { /* Isotope, element (average mass) or a mass */
    if(v->type == SCRIPT_VALUE_STRING) {
        const jibal_isotope *isotope;
        const jibal_element *element;
        if(isotope_or_element(in, v, &isotope, &element, err)) {
            return -1;
        }
        *m = isotope ? isotope->mass : element->avg_mass;
        return 0;
    }
    script_quantity q;
    if(script_value_to_quantity(v, &q, err)) {
        return -1;
    }
    if(!script_dim_equal(q.dim, script_dim_mass) || !(q.value > 0.0)) {
        SET_ERR("expected an isotope, an element or a positive mass (e.g. \"4He\" or 4.0026u)");
        return -1;
    }
    *m = q.value;
    return 0;
}

static int arg_dim(const script_value *v, script_dim dim, const char *what, double *out, char *err) {
    script_quantity q;
    if(script_value_to_quantity(v, &q, err)) {
        return -1;
    }
    if(!script_dim_equal(q.dim, dim)) {
        SET_ERR("expected %s (e.g. %s)", what, script_dim_equal(dim, script_dim_angle) ? "165deg" : "2MeV");
        return -1;
    }
    *out = q.value;
    return 0;
}

static int fn_mass(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)n;
    double m;
    if(a[0].type != SCRIPT_VALUE_STRING) {
        SET_ERR("expected an isotope or an element (e.g. \"28Si\" or \"Si\")");
        return -1;
    }
    if(arg_mass(in, &a[0], &m, err)) {
        return -1;
    }
    *out = script_value_number(m, script_dim_mass);
    return 0;
}

static int fn_Z(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)n;
    const jibal_isotope *isotope;
    const jibal_element *element;
    if(isotope_or_element(in, &a[0], &isotope, &element, err)) {
        return -1;
    }
    *out = script_value_dimensionless(isotope ? isotope->Z : element->Z);
    return 0;
}

static int kin_result(double k, const char *what, script_value *out, char *err) {
    if(!isfinite(k) || k <= 0.0) {
        SET_ERR("%s is not possible at this angle", what);
        return -1;
    }
    *out = script_value_dimensionless(k);
    return 0;
}

static int fn_kin_rbs(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { /* kin_rbs(m1, m2, theta [, "-"]) */
    double m1, m2, theta;
    char sign = '+';
    if(arg_mass(in, &a[0], &m1, err) || arg_mass(in, &a[1], &m2, err) || arg_dim(&a[2], script_dim_angle, "an angle", &theta, err)) {
        return -1;
    }
    if(n > 3) {
        char *s = script_value_to_string(&a[3]);
        int ok = (strcmp(s, "+") == 0 || strcmp(s, "-") == 0);
        sign = s[0];
        free(s);
        if(!ok) {
            SET_ERR("the fourth argument is \"+\" or \"-\" (solution with higher or lower energy)");
            return -1;
        }
    }
    if(sign == '-' && m1 <= m2) {
        SET_ERR("the lower energy solution (\"-\") exists only when the ion is heavier than the target");
        return -1;
    }
    if((m1 > m2 && fabs(sin(theta)) > m2 / m1) || (m1 >= m2 && cos(theta) <= 0.0)) { /* Maximum scattering angle */
        SET_ERR("scattering is not possible at this angle (maximum is %g deg)", m1 > m2 ? asin(m2 / m1) / C_DEG : 90.0);
        return -1;
    }
    return kin_result(jibal_kin_rbs(m1, m2, theta, sign), "scattering", out, err);
}

static int fn_kin_erd(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { /* kin_erd(m1, m2, theta) */
    (void)n;
    double m1, m2, theta;
    if(arg_mass(in, &a[0], &m1, err) || arg_mass(in, &a[1], &m2, err) || arg_dim(&a[2], script_dim_angle, "an angle", &theta, err)) {
        return -1;
    }
    if(fabs(theta) >= C_PI_2) {
        SET_ERR("recoils go forward only (angle below 90 degrees)");
        return -1;
    }
    return kin_result(jibal_kin_erd(m1, m2, theta), "recoiling", out, err);
}

static int fn_kin_nra(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { /* kin_nra(incident, target, product, theta, E [, Q]) */
    const jibal *jibal = host_jibal(in);
    const jibal_isotope *incident, *target, *product;
    double theta, E;
    if(arg_isotope(in, &a[0], &incident, err) || arg_isotope(in, &a[1], &target, err) || arg_isotope(in, &a[2], &product, err) ||
       arg_dim(&a[3], script_dim_angle, "an angle", &theta, err) || arg_dim(&a[4], script_dim_energy, "an energy", &E, err)) {
        return -1;
    }
    int Z4 = incident->Z + target->Z - product->Z;
    int A4 = incident->A + target->A - product->A;
    const jibal_isotope *residual = (Z4 >= 0 && A4 > 0) ? jibal_isotope_find(jibal->isotopes, NULL, Z4, A4) : NULL;
    if(!residual) {
        SET_ERR("there is no residual nucleus with Z = %i and A = %i", Z4, A4);
        return -1;
    }
    reaction r = {.type = REACTION_FILE, .incident = incident, .target = target, .product = product, .residual = residual};
    r.Q = (incident->mass + target->mass - product->mass - residual->mass) * C_C2;
    if(n > 5 && arg_dim(&a[5], script_dim_energy, "an energy (Q value)", &r.Q, err)) {
        return -1;
    }
    if(E + r.Q <= 0.0) {
        SET_ERR("the reaction is not possible at this energy (Q = %g keV)", r.Q / C_KEV);
        return -1;
    }
    double E_out = reaction_product_energy(&r, theta, E);
    if(!isfinite(E_out) || E_out <= 0.0) {
        SET_ERR("%s is not emitted at this angle", product->name);
        return -1;
    }
    *out = script_value_number(E_out, script_dim_energy);
    return 0;
}

static int cs_model(script_interp *in, const script_value *v, reaction_type type, jabs_reaction_cs *cs, char *err) { /* v NULL: default of the simulation */
    const script_session *s = script_interp_host_ctx(in);
    const simulation *sim = s && s->fit ? s->fit->sim : NULL;
    char *name = v ? script_value_to_string(v) : NULL;
    *cs = JABS_CS_AUTO;
    if(name) {
        int found = 0;
        char valid[256] = "";
        for(const jibal_option *o = jabs_cs_types; o->s; o++) {
            if(o->val == JABS_CS_NONE) {
                continue;
            }
            const char *a = name, *b = o->s;
            while(*a && tolower((unsigned char)*a) == tolower((unsigned char)*b)) {
                a++;
                b++;
            }
            if(!*a && !*b) {
                *cs = o->val;
                found = 1;
            }
            snprintf(valid + strlen(valid), sizeof(valid) - strlen(valid), "%s%s", valid[0] ? ", " : "", o->s);
        }
        if(!found) {
            SET_ERR("\"%s\" is not a cross section model (valid: %s)", name, valid);
            free(name);
            return -1;
        }
        free(name);
    }
    if(*cs == JABS_CS_AUTO) {
        if(!sim) {
            SET_ERR("no simulation, give the cross section model");
            return -1;
        }
        *cs = sim_cs(sim, type);
    }
    if(*cs == JABS_CS_NONE) {
        SET_ERR("cross section model is none");
        return -1;
    }
    return 0;
}

static int fn_sigma(script_interp *in, const script_value *a, size_t n, script_value *out, char *err, reaction_type type) { /* sigma_rbs/sigma_erd(m1, m2, theta, E [, model]) */
    const jibal_isotope *incident, *target;
    double theta, E;
    jabs_reaction_cs cs;
    if(arg_isotope(in, &a[0], &incident, err) || arg_isotope(in, &a[1], &target, err) ||
       arg_dim(&a[2], script_dim_angle, "an angle", &theta, err) || arg_dim(&a[3], script_dim_energy, "an energy", &E, err) ||
       cs_model(in, n > 4 ? &a[4] : NULL, type, &cs, err)) {
        return -1;
    }
    if(E <= 0.0) {
        SET_ERR("energy must be positive");
        return -1;
    }
    screening_model m;
    if(screening_model_init(&m, cs, incident, target)) {
        SET_ERR("could not calculate screening for %s and %s", incident->name, target->name);
        return -1;
    }
    double sigma = type == REACTION_ERD ? screening_model_cross_section_erd(&m, incident, target, theta, E) : screening_model_cross_section_rbs(&m, incident, target, theta, E);
    if(!isfinite(sigma) || sigma <= 0.0) {
        SET_ERR("%s is not possible at this angle", type == REACTION_ERD ? "recoiling" : "scattering");
        return -1;
    }
    script_dim dim = {{2, 0, 0, 0, 0, 0, -2}}; /* m^2/sr */
    *out = script_value_number(sigma, dim);
    return 0;
}

static int fn_sigma_rbs(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    return fn_sigma(in, a, n, out, err, REACTION_RBS);
}

static int fn_sigma_erd(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    return fn_sigma(in, a, n, out, err, REACTION_ERD);
}

/* counts(), channel(), energy(): spectra and calibration of a detector */

static int arg_detector(script_interp *in, const script_value *a, size_t n, size_t i_arg, const detector **det, size_t *i_det, char *err) { /* Optional, default first detector */
    script_session *s = script_interp_host_ctx(in);
    if(!s || !s->fit || !s->fit->sim || s->fit->sim->n_det == 0) {
        SET_ERR("no detectors");
        return -1;
    }
    *i_det = 0;
    if(n > i_arg && script_ns_det_index(s, &a[i_arg], i_det, err)) {
        return -1;
    }
    *det = sim_det(s->fit->sim, *i_det);
    return 0;
}

static size_t detector_n_channels(const detector *det) { /* Channels after compression */
    size_t compress = det->compress ? det->compress : 1;
    return (det->channels + compress - 1) / compress;
}

static int channel_of_energy(const detector *det, double E, size_t n_channels, size_t *ch, char *err) { /* Channel containing E, calibration must be monotonous */
    if(n_channels == 0 || E < detector_calibrated(det, JIBAL_ANY_Z, 0) || E >= detector_calibrated(det, JIBAL_ANY_Z, n_channels)) {
        SET_ERR("%g keV is outside of the calibration (channels 0 to %zu, %g keV to %g keV)", E / C_KEV, n_channels ? n_channels - 1 : 0,
                detector_calibrated(det, JIBAL_ANY_Z, 0) / C_KEV, n_channels ? detector_calibrated(det, JIBAL_ANY_Z, n_channels) / C_KEV : 0.0);
        return -1;
    }
    size_t lo = 0, hi = n_channels; /* E(lo) <= E < E(hi) */
    while(hi - lo > 1) {
        size_t mid = lo + (hi - lo) / 2;
        if(detector_calibrated(det, JIBAL_ANY_Z, mid) <= E) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    *ch = lo;
    return 0;
}

static int arg_channel(const detector *det, const script_value *v, size_t n_channels, size_t *ch, int *is_energy, char *err) { /* Channel number or energy (if is_energy is not NULL) */
    script_quantity q;
    if(script_value_to_quantity(v, &q, err)) {
        return -1;
    }
    if(is_energy && script_dim_equal(q.dim, script_dim_energy)) {
        *is_energy = 1;
        return channel_of_energy(det, q.value, n_channels, ch, err);
    }
    if(is_energy) {
        *is_energy = 0;
    }
    if(!script_dim_is_none(q.dim) || q.value < 0.0 || q.value != floor(q.value)) {
        SET_ERR("expected a channel number (an integer from 0)%s", is_energy ? " or an energy" : "");
        return -1;
    }
    *ch = (size_t)q.value;
    return 0;
}

static int fn_counts(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { /* counts(low, high [, "exp"|"sim"|"ref"] [, detector]) */
    const detector *det;
    size_t i_det;
    if(arg_detector(in, a, n, 3, &det, &i_det, err)) {
        return -1;
    }
    script_session *s = script_interp_host_ctx(in);
    char *which = n > 2 ? script_value_to_string(&a[2]) : strdup("exp");
    const jabs_histogram *h = NULL;
    int ok = 1;
    if(strcmp(which, "exp") == 0) {
        h = fit_data_exp(s->fit, i_det);
    } else if(strcmp(which, "sim") == 0) {
        h = fit_data_histo_sum(s->fit, i_det);
    } else if(strcmp(which, "ref") == 0) {
        h = s->fit->ref;
    } else {
        ok = 0;
    }
    if(!ok || !h) {
        if(ok) {
            SET_ERR("no %s spectrum%s", strcmp(which, "exp") == 0 ? "experimental" : (strcmp(which, "sim") == 0 ? "simulated" : "reference"),
                    strcmp(which, "ref") == 0 ? "" : " for this detector");
        } else {
            SET_ERR("spectrum is \"exp\", \"sim\" or \"ref\", not \"%s\"", which);
        }
        free(which);
        return -1;
    }
    free(which);
    size_t low, high;
    int e_low, e_high;
    if(arg_channel(det, &a[0], h->n, &low, &e_low, err) || arg_channel(det, &a[1], h->n, &high, &e_high, err)) {
        return -1;
    }
    if(e_low != e_high) {
        SET_ERR("give both limits as channels or both as energies");
        return -1;
    }
    if(low > high) {
        SET_ERR("low limit (channel %zu) is above high limit (channel %zu)", low, high);
        return -1;
    }
    if(high >= h->n) {
        SET_ERR("channel %zu is beyond the spectrum (channels 0 to %zu)", high, h->n ? h->n - 1 : 0);
        return -1;
    }
    *out = script_value_dimensionless(jabs_histogram_roi(h, low, high));
    return 0;
}

/* spectrum(), spectra(): a spectrum is a list of records {channel, energy, counts} */

enum {F_CHANNEL, F_ENERGY, F_COUNTS, F_NAME, F_REACTION, F_DS, F_DATA,
      F_TYPE, F_INCIDENT, F_TARGET, F_PRODUCT, F_RESIDUAL, F_Q, F_EMIN, F_EMAX, F_CS, F_YIELD, F_FILE, F_THETA};
const char * const script_functions_fields[] = {"channel", "energy", "counts", "name", "reaction", "ds", "data",
                                                "type", "incident", "target", "product", "residual", "Q", "emin", "emax", "cs", "yield", "file", "theta", NULL}; /* In the order above */

static script_value spectrum_data(const jabs_histogram *h, const detector *det) { /* Energies from the histogram, or from the default calibration of det */
    script_shape *shape = script_shape_new();
    script_shape_add(&shape, script_functions_fields[F_CHANNEL]);
    script_shape_add(&shape, script_functions_fields[F_ENERGY]);
    script_shape_add(&shape, script_functions_fields[F_COUNTS]);
    script_value l = script_value_list();
    script_value_data(&l)->items = malloc(sizeof(script_value) * (h->n ? h->n : 1));
    script_value_data(&l)->cap = h->n ? h->n : 1;
    for(size_t i = 0; i < h->n; i++) {
        script_value c = script_value_record_new(shape);
        script_value_record_set(&c, 0, script_value_dimensionless((double)i));
        script_value_record_set(&c, 1, script_value_number(det ? detector_calibrated(det, JIBAL_ANY_Z, i) : h->range[i], script_dim_energy));
        script_value_record_set(&c, 2, script_value_dimensionless(h->bin[i]));
        script_value_list_append(&l, c);
    }
    script_shape_release(shape);
    return l;
}

static char *spectrum_reaction(const result_spectrum *rs) { /* "RBS 197Au" as in commands, "" if not a reaction */
    char *r = NULL;
    if(!rs->target_isotope || rs->type == REACTION_NONE || asprintf(&r, "%s %s", reaction_type_to_string(rs->type), rs->target_isotope->name) < 0) {
        return strdup("");
    }
    return r;
}

static const result_spectrum *reaction_spectrum(const script_session *s, size_t i_det, const char *name, char *err) { /* "RBS 197Au" or number of the reaction */
    const result_spectra *sp = i_det < s->fit->n_det_spectra ? &s->fit->spectra[i_det] : NULL;
    const reaction *r = NULL;
    char *end;
    long k = strtol(name, &end, 10);
    if(*name && !*end) {
        if(k < 1 || (size_t)k > s->fit->sim->n_reactions) {
            SET_ERR("no reaction %li (there are %zu, see \"show reactions\")", k, s->fit->sim->n_reactions);
            return NULL;
        }
        r = s->fit->sim->reactions[k - 1];
    }
    for(size_t i = RESULT_SPECTRA_N_FIXED; sp && i < sp->n_spectra; i++) {
        const result_spectrum *rs = &sp->s[i];
        if(rs->ds || !rs->histo || !rs->target_isotope) {
            continue;
        }
        if(r) {
            if(rs->type == r->type && rs->target_isotope == r->target) {
                return rs;
            }
            continue;
        }
        char *rn = spectrum_reaction(rs);
        int match = (strcmp(rn, name) == 0);
        free(rn);
        if(match) {
            return rs;
        }
    }
    if(!sp || sp->n_spectra <= RESULT_SPECTRA_N_FIXED) {
        SET_ERR("no simulated spectra of reactions for this detector (simulate first)");
        return NULL;
    }
    size_t len = 0;
    char names[SCRIPT_ERR_LEN] = "";
    for(size_t i = RESULT_SPECTRA_N_FIXED; i < sp->n_spectra && len < sizeof(names); i++) {
        if(!sp->s[i].ds && sp->s[i].histo && sp->s[i].target_isotope) {
            char *rn = spectrum_reaction(&sp->s[i]);
            len += (size_t)snprintf(names + len, sizeof(names) - len, "%s\"%s\"", len ? ", " : "", rn);
            free(rn);
        }
    }
    SET_ERR("spectrum is \"exp\", \"sim\", \"ref\" or a reaction (%s) or its number, not \"%s\"", names, name);
    return NULL;
}

static int fn_spectrum(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { /* spectrum(name [, detector]) */
    const detector *det;
    size_t i_det;
    if(arg_detector(in, a, n, 1, &det, &i_det, err)) {
        return -1;
    }
    script_session *s = script_interp_host_ctx(in);
    char *name = script_value_to_string(&a[0]);
    const jabs_histogram *h = NULL;
    int calibrate = 0, r = 0;
    if(strcmp(name, "exp") == 0 || strcmp(name, "ref") == 0) {
        h = strcmp(name, "exp") == 0 ? fit_data_exp(s->fit, i_det) : s->fit->ref;
        calibrate = 1;
        if(!h) {
            SET_ERR("no %s spectrum%s", strcmp(name, "exp") == 0 ? "experimental" : "reference", strcmp(name, "exp") == 0 ? " for this detector" : "");
            r = -1;
        }
    } else if(strcmp(name, "sim") == 0) {
        h = fit_data_histo_sum(s->fit, i_det);
        if(!h) {
            SET_ERR("no simulated spectrum for this detector (simulate first)");
            r = -1;
        }
    } else {
        const result_spectrum *rs = reaction_spectrum(s, i_det, name, err);
        h = rs ? rs->histo : NULL;
        r = rs ? 0 : -1;
    }
    free(name);
    if(!r) {
        *out = spectrum_data(h, calibrate ? det : NULL);
    }
    return r;
}

static void spectra_add(script_value *l, const char *name, const char *reaction, int ds, script_value data) { /* Takes data */
    script_value sp = script_value_record();
    script_value_record_add(&sp, script_functions_fields[F_NAME], script_value_string(name ? name : ""));
    script_value_record_add(&sp, script_functions_fields[F_REACTION], script_value_string(reaction));
    script_value_record_add(&sp, script_functions_fields[F_DS], script_value_dimensionless(ds ? 1.0 : 0.0));
    script_value_record_add(&sp, script_functions_fields[F_DATA], data);
    script_value_list_append(l, sp);
}

static int fn_spectra(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { /* spectra([detector]) */
    const detector *det;
    size_t i_det;
    if(arg_detector(in, a, n, 0, &det, &i_det, err)) {
        return -1;
    }
    script_session *s = script_interp_host_ctx(in);
    *out = script_value_list();
    const jabs_histogram *exp = fit_data_exp(s->fit, i_det);
    if(exp) {
        spectra_add(out, "Experimental", "", 0, spectrum_data(exp, det));
    }
    const result_spectra *sp = i_det < s->fit->n_det_spectra ? &s->fit->spectra[i_det] : NULL;
    for(size_t i = 0; sp && i < sp->n_spectra; i++) {
        const result_spectrum *rs = &sp->s[i];
        if(i == RESULT_SPECTRA_EXPERIMENTAL || i == RESULT_SPECTRA_UNCERTAINTY_NEGATIVE || i == RESULT_SPECTRA_UNCERTAINTY_POSITIVE || !rs->histo) {
            continue;
        }
        char *reaction = spectrum_reaction(rs);
        spectra_add(out, rs->name, reaction, rs->ds, spectrum_data(rs->histo, NULL));
        free(reaction);
    }
    return 0;
}

/* spectrum_set("exp" or "ref", counts [, detector]) */

static int fn_spectrum_set(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    const detector *det;
    size_t i_det;
    if(arg_detector(in, a, n, 2, &det, &i_det, err)) {
        return -1;
    }
    script_session *s = script_interp_host_ctx(in);
    char *which = script_value_to_string(&a[0]);
    int exp = strcmp(which, "exp") == 0, ref = strcmp(which, "ref") == 0;
    if(!exp && !ref) {
        SET_ERR("spectrum is \"exp\" or \"ref\", not \"%s\"", which);
        free(which);
        return -1;
    }
    free(which);
    if(ref && n > 2) {
        SET_ERR("the reference spectrum is not for a detector, give no detector");
        return -1;
    }
    if(a[1].type != SCRIPT_VALUE_LIST || script_value_data(&a[1])->n == 0) {
        SET_ERR("counts must be a list of numbers (one per channel) or of records with field counts (as from spectrum()), not empty");
        return -1;
    }
    const script_list *l = script_value_data(&a[1]);
    size_t compress = exp && det->compress ? det->compress : 1;
    if(exp && l->n > det->channels) {
        SET_ERR("%zu channels, the detector has %zu (set det channels)", l->n, det->channels);
        return -1;
    }
    jabs_histogram *h = jabs_histogram_alloc((l->n + compress - 1) / compress);
    jabs_histogram_reset(h);
    for(size_t i = 0; i < l->n; i++) { /* Compressed as in "load exp" */
        const script_value *v = &l->items[i];
        if(v->type == SCRIPT_VALUE_RECORD) {
            v = script_value_record_field(v, script_functions_fields[F_COUNTS]);
            if(!v) {
                SET_ERR("element %zu is a record without field counts", i + 1);
                jabs_histogram_free(h);
                return -1;
            }
        }
        double y;
        char e[SCRIPT_ERR_LEN];
        if(v->type == SCRIPT_VALUE_LIST || v->type == SCRIPT_VALUE_RECORD || script_value_to_number(v, &y, e)) {
            SET_ERR("element %zu is not a number of counts", i + 1);
            jabs_histogram_free(h);
            return -1;
        }
        h->bin[i / compress] += y;
    }
    if(exp) {
        calibration_apply_to_histogram(detector_get_calibration(det, JIBAL_ANY_Z), h);
        jabs_histogram_free(s->fit->exp[i_det]);
        s->fit->exp[i_det] = h;
    } else {
        jabs_histogram_free(s->fit->ref);
        s->fit->ref = h;
    }
    *out = script_value_dimensionless((double)h->n);
    return 0;
}

/* reactions(): {reaction, name, type, incident, target, product, residual, Q, emin, emax, cs, yield, file [, theta]}, as in "show reactions" */

static const char *isotope_name_or_empty(const jibal_isotope *isotope) {
    return isotope ? isotope->name : "";
}

static int fn_reactions(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)a;
    (void)n;
    (void)err;
    const script_session *s = script_interp_host_ctx(in);
    *out = script_value_list();
    for(size_t i = 0; s && i < s->fit->sim->n_reactions; i++) {
        const reaction *r = s->fit->sim->reactions[i];
        char *spec = NULL, *name = NULL;
        if(!r || asprintf(&spec, "%s %s", reaction_type_to_string(r->type), isotope_name_or_empty(r->target)) < 0) {
            continue;
        }
        if(!r->product || !r->residual || asprintf(&name, "%s(%s,%s)%s", isotope_name_or_empty(r->target), isotope_name_or_empty(r->incident), r->product->name, r->residual->name) < 0) {
            name = NULL; /* Plugin reactions may not know their products */
        }
        script_value v = script_value_record();
        script_value_record_add(&v, script_functions_fields[F_REACTION], script_value_string(spec));
        script_value_record_add(&v, script_functions_fields[F_NAME], script_value_string(name ? name : ""));
        script_value_record_add(&v, script_functions_fields[F_TYPE], script_value_string(reaction_type_to_string(r->type)));
        script_value_record_add(&v, script_functions_fields[F_INCIDENT], script_value_string(isotope_name_or_empty(r->incident)));
        script_value_record_add(&v, script_functions_fields[F_TARGET], script_value_string(isotope_name_or_empty(r->target)));
        script_value_record_add(&v, script_functions_fields[F_PRODUCT], script_value_string(isotope_name_or_empty(r->product)));
        script_value_record_add(&v, script_functions_fields[F_RESIDUAL], script_value_string(isotope_name_or_empty(r->residual)));
        script_value_record_add(&v, script_functions_fields[F_Q], script_value_number(r->Q, script_dim_energy));
        script_value_record_add(&v, script_functions_fields[F_EMIN], script_value_number(r->E_min, script_dim_energy));
        script_value_record_add(&v, script_functions_fields[F_EMAX], script_value_number(r->E_max, script_dim_energy));
        script_value_record_add(&v, script_functions_fields[F_CS], script_value_string(jabs_reaction_cs_to_string(r->cs)));
        script_value_record_add(&v, script_functions_fields[F_YIELD], script_value_dimensionless(r->yield));
        script_value_record_add(&v, script_functions_fields[F_FILE], script_value_string(r->filename ? r->filename : ""));
        if(r->type == REACTION_FILE && r->theta != 0.0) { /* Zero for total cross sections */
            script_value_record_add(&v, script_functions_fields[F_THETA], script_value_number(r->theta, script_dim_angle));
        }
        script_value_list_append(out, v);
        free(spec);
        free(name);
    }
    return 0;
}

static int fn_channel(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { /* channel(E [, detector]) */
    const detector *det;
    size_t i_det, ch;
    double E;
    if(arg_detector(in, a, n, 1, &det, &i_det, err) || arg_dim(&a[0], script_dim_energy, "an energy", &E, err) ||
       channel_of_energy(det, E, detector_n_channels(det), &ch, err)) {
        return -1;
    }
    *out = script_value_dimensionless((double)ch);
    return 0;
}

static int fn_energy(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { /* energy(channel [, detector]) */
    const detector *det;
    size_t i_det, ch;
    if(arg_detector(in, a, n, 1, &det, &i_det, err) || arg_channel(det, &a[0], detector_n_channels(det), &ch, NULL, err)) {
        return -1;
    }
    *out = script_value_number(detector_calibrated(det, JIBAL_ANY_Z, ch), script_dim_energy);
    return 0;
}

void script_functions_register(script_interp *in) {
    script_interp_register_function(in, "mass", 1, 1, fn_mass, "mass(\"isotope\")",
                                    "Mass of an isotope (\"28Si\") or average mass of an element (\"Si\")");
    script_interp_register_function(in, "Z", 1, 1, fn_Z, "Z(\"element\")", "Atomic number of an element or an isotope");
    script_interp_register_function(in, "kin_rbs", 3, 4, fn_kin_rbs, "kin_rbs(m1, m2, theta [, \"-\"])",
                                    "Kinematic factor of elastic scattering of m1 from m2 at angle theta. Masses are isotopes (\"4He\"), elements (\"Si\") or masses (4.0026u). \"-\" is the lower energy solution (ion heavier than target). E.g. 2MeV*kin_rbs(\"4He\", \"197Au\", 165deg)");
    script_interp_register_function(in, "kin_erd", 3, 3, fn_kin_erd, "kin_erd(m1, m2, theta)",
                                    "Kinematic factor of m2 recoiled by m1 to angle theta (below 90 deg). Masses as in kin_rbs");
    script_interp_register_function(in, "sigma_rbs", 4, 5, fn_sigma_rbs, "sigma_rbs(m1, m2, theta, E [, \"model\"])",
                                    "Differential cross section (lab) of elastic scattering of isotope m1 from isotope m2 at angle theta, beam energy E. Model is one of the cross section models (Rutherford, Andersen, LEcuyer, Universal, ThomasFermi, NLH), by default that of \"set cs_rbs\". E.g. sigma_rbs(\"4He\", \"197Au\", 165deg, 2MeV)");
    script_interp_register_function(in, "sigma_erd", 4, 5, fn_sigma_erd, "sigma_erd(m1, m2, theta, E [, \"model\"])",
                                    "Differential cross section (lab) of isotope m2 recoiled by isotope m1 to angle theta (below 90 deg), beam energy E. Model as in sigma_rbs, by default that of \"set cs_erd\"");
    script_interp_register_function(in, "spectrum", 1, 2, fn_spectrum, "spectrum(name [, detector])",
                                    "Spectrum as a list of records {channel, energy, counts}, one per channel. Name is \"exp\", \"sim\", \"ref\" or a reaction (e.g. \"RBS 197Au\", or its number in \"show reactions\"), energies from the calibration of the reaction (product Z) or of the detector. Detector a number or a name (default 1)");
    script_interp_register_function(in, "spectra", 0, 1, fn_spectra, "spectra([detector])",
                                    "All spectra of a detector as a list of records {name, reaction, ds, data}: experimental, simulated, reactions (reaction e.g. \"RBS 197Au\", \"\" if not a reaction), dual scattering (ds true), pile-up. Data is as in spectrum()");
    script_interp_register_function(in, "reactions", 0, 0, fn_reactions, "reactions()",
                                    "Reactions as in \"show reactions\", a list of records {reaction, name, type, incident, target, product, residual, Q, emin, emax, cs, yield, file}. Reaction is e.g. \"RBS 197Au\" (as in spectra() and spectrum()), name e.g. \"197Au(4He,4He)197Au\", isotopes are names (\"\" if not known), Q, emin and emax energies, cs the cross section model, file the R33 file or plugin (\"\" if none). Reactions from R33 files with an angle have also theta. Reactions are sorted by type, then target, adding or removing a reaction can change the numbers of others");
    script_interp_register_function_ex(in, "spectrum_set", 2, 3, fn_spectrum_set, "spectrum_set(\"exp\" or \"ref\", counts [, detector])",
                                       "Sets the experimental spectrum of a detector (default 1) or the reference spectrum, like \"load exp\" and \"load ref\" from a file. Counts is a list, one number per raw channel (starting from channel 0), or records with field counts. Like \"load exp\", channels are compressed when read (\"set det compress\"): spectra from spectrum() are already compressed. The value is the number of channels. E.g. a custom file format: read it with readlines(), split() and number()",
                                       "changes a spectrum", 1);
    script_interp_register_function(in, "counts", 2, 4, fn_counts, "counts(low, high [, \"spectrum\"] [, detector])",
                                    "Number of counts in channels low to high (both included), like the roi command. Limits are channel numbers or energies (e.g. counts(1800keV, 1900keV), converted with the calibration of the detector). Spectrum is \"exp\" (default), \"sim\" or \"ref\", detector a number or a name (default 1). Simulated counts do not change in err()");
    script_interp_register_function(in, "channel", 1, 2, fn_channel, "channel(E [, detector])",
                                    "Channel containing energy E (calibration of the detector, default 1)");
    script_interp_register_function(in, "energy", 1, 2, fn_energy, "energy(channel [, detector])",
                                    "Energy of the low edge of a channel (calibration of the detector, default 1)");
    script_interp_register_function(in, "kin_nra", 5, 6, fn_kin_nra, "kin_nra(incident, target, product, theta, E [, Q])",
                                    "Energy of the product of a nuclear reaction at angle theta, beam energy E. Isotopes, e.g. kin_nra(\"2H\", \"16O\", \"1H\", 150deg, 900keV). The residual follows from conservation of Z and A, Q from masses unless given (e.g. for excited states)");
}
