/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#define _GNU_SOURCE
#include <stdio.h>
#include <assert.h>
#include <string.h>
#include "jabs_debug.h"
#include "generic.h"
#include "defaults.h"
#include "reaction.h"
#include "scatint.h"
#include "message.h"


void reactions_print(reaction * const * reactions, size_t n_reactions) {
    if(!reactions)
        return;
    jabs_message(MSG_INFO, "Reactions (%zu):\n", n_reactions);
    for(size_t i = 0; i < n_reactions; i++) {
        const reaction *r = reactions[i];
        if(!r) {
#ifdef DEBUG
            fprintf(stderr, "Reaction i=%zu (%zu) is NULL\n", i, i + 1);
#endif
            continue;
        }
        jabs_message(MSG_INFO, "%3zu: %s", i + 1, reaction_name(r));
#ifdef DEBUG
        if(r->ion_gsto) {
            jabs_message(MSG_INFO, " Reaction product stopping emin %g keV ", r->ion_gsto->emin / C_KEV); /* This is only valid after sim has been prepared */
        }
#endif
        if(r->E_min > E_MIN || r->E_max < E_MAX) {
            jabs_message(MSG_INFO, ", E = [%.6g MeV, %.6g MeV]", r->E_min / C_MEV, r->E_max / C_MEV);
        }
        if(r->Q != 0.0) {
            jabs_message(MSG_INFO, ", Q = %g MeV", r->Q / C_MEV);
        }
        if(r->yield != 1.0) {
            jabs_message(MSG_INFO, ", yield = %g", r->yield);
        }
        if(r->type == REACTION_FILE) {
            if(r->cs_total) {
                jabs_message(MSG_INFO, ", total cross section (isotropic in CM, any angle),  Data from file \"%s\".\n", r->filename);
            } else {
                jabs_message(MSG_INFO, ", Theta = %g deg,  Data from file \"%s\".\n", r->theta/C_DEG, r->filename);
            }
        }
#ifdef JABS_PLUGINS
        else if(r->type == REACTION_PLUGIN) {
            jabs_message(MSG_INFO, ", Plugin \"%s\" filename \"%s\".\n", r->plugin->name, r->filename);
        }
#endif
        else if(r->type == REACTION_RBS || r->type == REACTION_RBS_ALT || r->type == REACTION_ERD){
            assert(r->Q == 0.0);
            jabs_message(MSG_INFO, ", %s cross sections (built-in).", jabs_reaction_cs_to_string(r->cs));
            jabs_message(MSG_INFO, "\n");
        }
    }
}

const char *reaction_name(const reaction *r) {
    if(!r)
        return "NULL";
    return r->name;
}

const char *reaction_type_to_string(reaction_type type) {
    switch (type) {
        case REACTION_NONE:
            return "NONE";
        case REACTION_RBS:
            return "RBS";
        case REACTION_RBS_ALT:
            return "RBS-";
        case REACTION_ERD:
            return "ERD";
        case REACTION_FILE:
            return "FILE";
        case REACTION_PLUGIN:
            return "PLUGIN";
        default:
            return "???";
    }
}

reaction_type reaction_type_from_string(const char *s) {
    if(!s)
        return REACTION_NONE;
    if(strcmp(s, "RBS") == 0)
        return REACTION_RBS;
    if(strcmp(s, "RBS-") == 0)
        return REACTION_RBS_ALT;
    if(strcmp(s, "ERD") == 0)
        return REACTION_ERD;
    if(strcmp(s, "FILE") == 0)
        return REACTION_FILE;
    if(strcmp(s, "PLUGIN") == 0)
        return REACTION_PLUGIN;
#ifdef DEBUG
    fprintf(stderr, "Reaction type string %s is not valid.\n", s);
#endif
    return REACTION_NONE;
}

reaction *reaction_make(const jibal_isotope *incident, const jibal_isotope *target, reaction_type type, jabs_reaction_cs cs) {
    if(!target || !incident) {
        return NULL;
    }
    reaction *r = calloc(1, sizeof(reaction));
    r->type = type;
    r->cs = cs;
    r->incident = incident;
    r->target = target;
    r->n_cs_table = 0;
    r->E_min = E_MIN;
    r->E_max = E_MAX;
    r->Q = 0.0;
    r->yield = 1.0;
    switch(type) {
        case REACTION_ERD:
            r->product = target;
            r->residual = incident;
            break;
        case REACTION_RBS: /* Falls through */
        case REACTION_RBS_ALT:
            r->product = incident;
            r->residual = target;
            break;
        default: /* Other reaction types leave product and residual as NULL. They should be defined! */
            break;
    }
    reaction_generate_name(r);
    return r;
}

enum {
    REACTION_ARG_FILE = 400,
    REACTION_ARG_TYPE,
    REACTION_ARG_TARGET,
    REACTION_ARG_MAX,
    REACTION_ARG_MIN,
    REACTION_ARG_CS,
    REACTION_ARG_YIELD
};

static const jibal_option reaction_type_option[] = {
        {"RBS", REACTION_RBS},
        {"RBS-", REACTION_RBS_ALT},
        {"ERD", REACTION_ERD},
        {NULL, 0}
};

static const script_argdef reaction_max_args[] = {{.type = SCRIPT_ARGT_QUANTITY, .id = REACTION_ARG_MAX, .name = "maximum energy", .unit = JIBAL_UNIT_TYPE_ENERGY}, {0}};
static const script_argdef reaction_min_args[] = {{.type = SCRIPT_ARGT_QUANTITY, .id = REACTION_ARG_MIN, .name = "minimum energy", .unit = JIBAL_UNIT_TYPE_ENERGY}, {0}};
static const script_argdef reaction_cs_args[] = {{.type = SCRIPT_ARGT_OPTION, .id = REACTION_ARG_CS, .name = "cross section model", .options = jabs_cs_types}, {0}};
static const script_argdef reaction_yield_args[] = {{.type = SCRIPT_ARGT_NUMBER, .id = REACTION_ARG_YIELD, .name = "cross section scaling factor"}, {0}};

const script_keydef reaction_modifier_keys[] = {
        {.key = "max", .args = reaction_max_args, .help = "Maximum energy of the incident ion"},
        {.key = "min", .args = reaction_min_args, .help = "Minimum energy of the incident ion"},
        {.key = "cs", .args = reaction_cs_args, .help = "Cross section model"},
        {.key = "yield", .args = reaction_yield_args, .help = "Cross section scaling factor"},
        {0}
};

#define REACTION_MODIFIERS {.type = SCRIPT_ARGT_KEYED, .name = "reaction option", .flags = SCRIPT_ARG_OPTIONAL, .keys = reaction_modifier_keys}

const script_argdef reaction_modifiers_spec[] = {REACTION_MODIFIERS, {0}};

static const script_argdef reaction_file_spec[] = {
        {.type = SCRIPT_ARGT_KEYWORD, .name = "FILE"},
        {.type = SCRIPT_ARGT_FILE, .id = REACTION_ARG_FILE, .name = "R33 file"},
        REACTION_MODIFIERS,
        {0}
};

static const script_argdef reaction_type_spec[] = {
        {.type = SCRIPT_ARGT_OPTION, .id = REACTION_ARG_TYPE, .name = "reaction type", .options = reaction_type_option},
        {.type = SCRIPT_ARGT_ISOTOPE, .id = REACTION_ARG_TARGET, .name = "target isotope"},
        REACTION_MODIFIERS,
        {0}
};

static const script_argdef * const reaction_alts[] = {reaction_file_spec, reaction_type_spec, NULL};

const script_argdef reaction_spec[] = {{.type = SCRIPT_ARGT_ALT, .name = "reaction", .alts = reaction_alts}, {0}};

const script_argdef reaction_type_target_spec[] = {
        {.type = SCRIPT_ARGT_OPTION, .id = REACTION_ARG_TYPE, .name = "reaction type", .options = reaction_type_option},
        {.type = SCRIPT_ARGT_ISOTOPE, .id = REACTION_ARG_TARGET, .name = "target isotope"},
        {0}
};

const script_argdef reaction_type_optional_spec[] = {{.type = SCRIPT_ARGT_OPTION, .id = REACTION_ARG_TYPE, .name = "reaction type", .flags = SCRIPT_ARG_OPTIONAL, .options = reaction_type_option}, {0}};

reaction_type reaction_type_from_argvals(const script_argval *v, size_t n, const jibal_isotope **target) {
    reaction_type type = REACTION_NONE;
    for(size_t i = 0; i < n; i++) {
        if(v[i].id == REACTION_ARG_TYPE) {
            type = script_argval_int(&v[i]);
        } else if(v[i].id == REACTION_ARG_TARGET && target) {
            *target = script_argval_isotope(&v[i]);
        }
    }
    return type;
}

reaction *reaction_make_from_argvals(const jibal *jibal, const jibal_isotope *incident, const script_argval *v, size_t n) {
    reaction *r = NULL;
    const script_argval *file = NULL;
    const jibal_isotope *target = NULL;
    reaction_type type = reaction_type_from_argvals(v, n, &target);
    for(size_t i = 0; i < n; i++) {
        if(v[i].id == REACTION_ARG_FILE) {
            file = &v[i];
        }
    }
    if(file) {
        const char *filename = script_argval_string(file);
        r33_file *rfile = r33_file_read(filename);
        if(!rfile) {
            jabs_message(MSG_ERROR, "Could not load R33 from file \"%s\".\n", filename);
            return NULL;
        }
        r = r33_file_to_reaction(jibal->isotopes, rfile);
        r33_file_free(rfile);
    } else if(type != REACTION_NONE) {
        r = reaction_make(incident, target, type, JABS_CS_NONE); /* Warning: JABS_CS_NONE used here, something sane must be supplied after this somewhere! */
    }
    if(!r) {
        jabs_message(MSG_ERROR, "Could not make a reaction.\n");
        return NULL;
    }
    if(reaction_modifiers_set(r, v, n)) {
        reaction_free(r);
        return NULL;
    }
    return r;
}

int reaction_modifiers_set(reaction *r, const script_argval *v, size_t n) {
    for(size_t i = 0; i < n; i++) {
        switch(v[i].id) {
            case REACTION_ARG_MAX:
                r->E_max = script_argval_double(&v[i]);
                break;
            case REACTION_ARG_MIN:
                r->E_min = script_argval_double(&v[i]);
                break;
            case REACTION_ARG_CS:
                r->cs = script_argval_int(&v[i]);
                break;
            case REACTION_ARG_YIELD:
                r->yield = script_argval_double(&v[i]);
                break;
            default: /* E.g. type and target */
                break;
        }
    }
    return 0;
}

void reaction_free(reaction *r) {
    if(!r)
        return;
#ifdef JABS_PLUGINS
    jabs_plugin_reaction_free(r->plugin, r->plugin_r);
    jabs_plugin_close(r->plugin);
#endif
    nuclear_stopping_free(r->nucl_stop);
    ion_gsto_free(r->ion_gsto);
    free(r->cs_table);
    free(r->filename);
    free(r->name);
    free(r);
}


int reaction_is_possible(const reaction *r, const sim_calc_params *p, double theta) {
    reaction_type type = r->type;
    const jibal_isotope *incident = r->incident;
    const jibal_isotope *target = r->target;
    if(type == REACTION_RBS || type == REACTION_RBS_ALT) {
        if(incident->mass >= target->mass && theta > asin(target->mass / incident->mass)) {
            DEBUGMSG("RBS with %s is not possible (theta %g deg > %g deg)", target->name, theta/C_DEG, asin(target->mass / incident->mass)/C_DEG);
            return FALSE;
        }
        if(type == REACTION_RBS_ALT) {
            if(incident->mass <= target->mass) {
                DEBUGMSG("RBS(-) with %s is not possible (target must be lighter than incident)", target->name);
                return FALSE;
            }
        }
    } else if(type == REACTION_ERD) {
        if(theta >= C_PI / 2.0) {
            return FALSE;
        }
    } else if(type == REACTION_FILE) {
        if(r->cs_total) { /* Valid at any angle, cross section is zero where the product can not go */
            return TRUE;
        }
        return reaction_theta_within_tolerance(r, p, theta);
    }
    return TRUE;
}

int reaction_theta_within_tolerance(const reaction *r, const sim_calc_params *p, double theta) {
    return (fabs(theta - r->theta) <= p->reaction_file_angle_tolerance);
}

static void reaction_kinematic_coefficients(const reaction *r, double E, double *a13, double *a24);

reaction *r33_file_to_reaction(const jibal_isotope *isotopes, const r33_file *rfile) {
    const jibal_isotope *nuclei[R33_N_NUCLEI];
    if(rfile->n_data < 2) {
        jabs_message(MSG_ERROR, "Not enough data in file (n = %zu).\n", rfile->n_data);
        return NULL;
    }
    for(size_t i = 0; i < R33_N_NUCLEI; i++) {
#ifdef R33_IGNORE_REACTION_STRING
        nuclei[i] = jibal_isotope_find(isotopes, NULL, r33_double_to_int(rfile->zeds[i]), r33_double_to_int(rfile->masses[i]));
#else
        nuclei[i] = jibal_isotope_find(isotopes, rfile->reaction_nuclei[i], 0, 0);
#endif
        if(!nuclei[i]) {
#ifdef R33_IGNORE_REACTION_STRING
            fprintf(stderr, "Could not parse an isotope from Z=%g, mass=%g.", rfile->zeds[i], rfile->masses[i]);
#else
            jabs_message(MSG_ERROR, "Could not parse an isotope from \"%s\".\n", rfile->reaction_nuclei[i]);
#endif
            return NULL;
        }
    }
    if(rfile->composition) {
        jabs_message(MSG_ERROR, "This program does not currently support \"Composition\" in R33 files.\n");
        return NULL;
    }


    reaction *r = calloc(1, sizeof(reaction));
    r->cs = JABS_CS_NONE;
    r->yield = 1.0;
    r->type = REACTION_FILE;
#ifdef R33_IGNORE_REACTION_STRING
    r->incident = nuclei[0];
    r->target = nuclei[1];
#else
    r->incident = nuclei[1];
    r->target = nuclei[0];
#endif
    r->product = nuclei[2];
    r->residual = nuclei[3];
    if(rfile->unit == R33_UNIT_RR && r->incident != r->product) {
        jabs_message(MSG_ERROR, "R33 file is in units of ratio to Rutherford, but reaction product (%s) is not the same as target (%s). I don't know what to do.\n", r->product->name, r->target->name);
        return NULL;
    }
    r->cs_total = (rfile->unit == R33_UNIT_TOT);
    r->theta = r->cs_total ? 0.0 : rfile->theta * C_DEG; /* Theta of a total cross section is meaningless, it is valid at any angle */
    r->Q = rfile->Qvalues[0] * C_KEV; /* TODO: other values? */
    if(rfile->filename) {
        r->filename = strdup(rfile->filename);
    } else {
        r->filename = NULL;
    }
    /* TODO: copy and convert data (check units etc) */
    r->n_cs_table = rfile->n_data;
    r->cs_table = calloc(r->n_cs_table, sizeof(reaction_point));
    for(size_t i = 0; i < rfile->n_data; i++) {
        reaction_point *rp = &r->cs_table[i];
        rp->E = rfile->data[i][0] * rfile->enfactors[0] * C_KEV; /* TODO: other factors? */
        if(rfile->unit == R33_UNIT_RR) {
            rp->sigma = rfile->data[i][2] * rfile->sigfactors[0] * jibal_cross_section_rbs(r->incident, r->target, r->theta, rp->E, JIBAL_CS_RUTHERFORD);
        } else if (rfile->unit == R33_UNIT_MB){
            rp->sigma = rfile->data[i][2] * rfile->sigfactors[0] * C_MB_SR;
        } else if (rfile->unit == R33_UNIT_TOT) { /* Total cross section (mb), converted to lab differential cross section for each angle by sim_reaction_cross_section_tabulated_total() */
            rp->sigma = rfile->data[i][2] * rfile->sigfactors[0] * C_MB_SR;
        } else {
            rp->sigma = 0.0;
        }
    }
    r->E_min = r->cs_table[0].E;
    r->E_max = r->cs_table[r->n_cs_table - 1].E;
    if(r->cs_total) {
        for(size_t i = 0; i < r->n_cs_table; i++) {
            double a13, a24;
            reaction_kinematic_coefficients(r, r->cs_table[i].E, &a13, &a24);
            if(a13 > a24) {
                jabs_message(MSG_WARNING, "Reaction product has two kinematic solutions at some energies (first at %g keV, maximum angle %g deg), only the higher energy solution is used with total cross section.\n", r->cs_table[i].E / C_KEV, asin(sqrt(a24 / a13)) / C_DEG);
                break;
            }
        }
    }
    r->nucl_stop = NULL; /* Will be handled when reaction is added */
    reaction_generate_name(r);
    return r;
}
int reaction_compare(const void *a, const void *b) {
    const reaction *r_a = *((const reaction **)a);
    const reaction *r_b = *((const reaction **)b);
    if(r_a == NULL)
        return 1; /* TODO: or 1? */
    if(r_b == NULL)
        return -1; /* TODO: or -1? */
    const jibal_isotope *isotope_a = r_a->target;
    const jibal_isotope *isotope_b = r_b->target;
    if(r_a->type < r_b->type)
        return -1;
    if(r_a->type > r_b->type)
        return 1;
    if(isotope_a->Z == isotope_b->Z) { /* Same Z, compare by A */
        return isotope_a->A - isotope_b->A;
    } else {
        return isotope_a->Z - isotope_b->Z;
    }
}

static void reaction_kinematic_coefficients(const reaction *r, double E, double *a13, double *a24) { /* Non-relativistic two-body kinematics, product energy at lab angle theta is (E + Q) * a13 * (cos(theta) +- sqrt(a24/a13 - sin^2(theta)))^2 */
    const double m1 = r->incident->mass;
    const double m2 = r->target->mass;
    const double m3 = r->product->mass;
    const double m4 = r->residual->mass;
    const double E_total = E + r->Q;
    *a13 = ((m1 * m3)/((m1 + m2)*(m3 + m4))) * (E / E_total);
    *a24 = ((m2 * m4)/((m1 + m2)*(m3 + m4))) * (1 + (m1/m2) * r->Q / E_total);
}

double reaction_product_energy(const reaction *r, double theta, double E) { /* Hint: call with E == 1.0 to get kinematic factor. Note that this function does not check if reaction is possible and may return "nan". */
    const double Q = r->Q;
    if(Q == 0.0) {
        switch (r->type) {
            case REACTION_RBS:
                return jibal_kin_rbs(r->incident->mass, r->target->mass, theta, '+') * E;
            case REACTION_RBS_ALT:
                return jibal_kin_rbs(r->incident->mass, r->target->mass, theta, '-') * E;
            case REACTION_ERD:
                return jibal_kin_erd(r->incident->mass, r->target->mass, theta) * E;
            case REACTION_NONE:
                return 0.0;
            case REACTION_PLUGIN: /* Should we do something here? */
                break;
            case REACTION_FILE: /* General case for NRA below */
            break;
        }
    }
    double a13, a24;
    reaction_kinematic_coefficients(r, E, &a13, &a24);
    if(a13 > a24) {
        const double theta_max = asin(sqrt(a24/a13));
        if(theta > theta_max) {
            return 0.0;
        }
    }
    const double E_out = (E + Q) * a13 * pow2(cos(theta) + sqrt(a24/a13 - pow2(sin(theta)))); /* Solution with '-' is ignored. */
    return E_out;
}

double reaction_lab_to_cm_solid_angle_ratio(const reaction *r, double theta, double E) {
    double a13, a24;
    reaction_kinematic_coefficients(r, E, &a13, &a24);
    if(a24 <= 0.0) { /* Below threshold */
        return 0.0;
    }
    const double gamma = sqrt(a13 / a24); /* Velocity of CM divided by velocity of product in CM (m1/m2 in elastic scattering) */
    const double x = gamma * sin(theta);
    if(x > 1.0 || (gamma > 1.0 && theta > C_PI_2)) { /* Above maximum angle of product */
        return 0.0;
    }
    const double theta_cm = theta + asin(x);
    return sigma_lab_to_cm(theta_cm, gamma);
}

const char *jabs_reaction_cs_to_string(jabs_reaction_cs cs) {
    return jabs_cs_types[cs].s;
}

int reaction_generate_name(reaction *r) {
    if(r->name) {
        free(r->name);
        r->name = NULL;
    }
    if(r->product == NULL || r->residual == NULL) {
        DEBUGSTR("Could not generate reaction name because product or residual are undefined (this is ok if reaction is from a plugin).");
        r->name = NULL;
        return 0;
    }
    int len = asprintf(&(r->name), "%-4s %s(%s,%s)%s", reaction_type_to_string(r->type), r->target->name, r->incident->name, r->product->name, r->residual->name);
    if(len < 0) {
        DEBUGSTR("Could not generate reaction name.");
        r->name = NULL;
    }
    return len;
}

jabs_reaction_cs jabs_reaction_cs_from_jibal_cs(jibal_cross_section_type jcs) {
    switch(jcs) {
        case JIBAL_CS_NONE:
            return JABS_CS_NONE;
        case JIBAL_CS_RUTHERFORD:
            return JABS_CS_RUTHERFORD;
        case JIBAL_CS_ANDERSEN:
            return JABS_CS_ANDERSEN;
        default:
#ifdef DEBUG
            fprintf(stderr, "Unknown JIBAL cs type: %i\n", jcs);
#endif
            return JABS_CS_NONE;
    }
}
