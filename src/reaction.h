/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef JABS_REACTION_H
#define JABS_REACTION_H

#include <jibal_masses.h>
#include <jibal.h>
#include <jibal_cross_section.h>
#include <jibal_kin.h>
#include <jibal_r33.h>
#include "ion.h"
#include "plugin.h"
#include "sim_calc_params.h"
#include "script_argdef.h"
struct script_interp;


#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    REACTION_NONE = 0,
    REACTION_RBS = 1,
    REACTION_RBS_ALT = 2,
    REACTION_ERD = 3,
    REACTION_FILE = 4,
    REACTION_PLUGIN = 5
} reaction_type;

typedef struct reaction_point {
    double E;
    double sigma;
} reaction_point;

typedef enum jabs_reaction_cs {
    JABS_CS_NONE = 0,
    JABS_CS_AUTO = 1, /* Default: for reactions and cs_rbs/cs_erd the JIBAL default, for cs_ds same as cs_rbs. Resolved when used (sim_cs(), sim_cs_ds()). */
    JABS_CS_RUTHERFORD = 2,
    JABS_CS_ANDERSEN = 3,
    JABS_CS_UNIVERSAL = 4,
    JABS_CS_LECUYER = 5,
    JABS_CS_THOMASFERMI = 6,
    JABS_CS_NLH = 7,
    JABS_CS_TEST = 8,
} jabs_reaction_cs;

static const jibal_option jabs_cs_types[] = {
        {JIBAL_OPTION_STR_NONE, JABS_CS_NONE},
        {"auto", JABS_CS_AUTO},
        {"Rutherford", JABS_CS_RUTHERFORD},
        {"Andersen", JABS_CS_ANDERSEN},
        {"Universal", JABS_CS_UNIVERSAL},
        {"LEcuyer", JABS_CS_LECUYER},
        {"ThomasFermi", JABS_CS_THOMASFERMI},
        {"NLH", JABS_CS_NLH},
#ifdef JABS_CS_TEST
        {"Test", JABS_CS_TEST},
#endif
        {NULL, 0}
};

typedef struct reaction {
    reaction_type type;
    char *name;
    /* Reactions are like this: target(incident,product)residual */
    const jibal_isotope *incident;
    const jibal_isotope *target;
    const jibal_isotope *product;
    const jibal_isotope *residual; /* Typically the "heavy" reaction product (of limited interest) */
    jabs_reaction_cs cs; /* Cross section model to use (e.g. screening corrections) */
    double yield; /* Ad-hoc scaling of cross sections, 1.0 by default */
    char *filename; /* for REACTION_FILE and REACTION_PLUGIN */
#ifdef JABS_PLUGINS
    jabs_plugin *plugin; /* for REACTION_PLUGIN */
    jabs_plugin_reaction *plugin_r; /* for REACTION_PLUGIN */
#endif
    reaction_point *cs_table; /* for REACTION_FILE */
    size_t n_cs_table;
    double theta; /* For REACTION_FILE */
    int cs_total; /* For REACTION_FILE: cs_table is a total cross section (R33 units "tot"), assumed isotropic in CM, valid at any angle (theta is zero) */
    double Q;
    double E_min;
    double E_max;
    nuclear_stopping *nucl_stop; /* Nuclear stopping for reaction product, may be shared. Can be calculated for a reaction, since this is quite universal. */
    jabs_ion_gsto *ion_gsto;
} reaction;


void reactions_print(reaction * const *reactions, size_t n_reactions);
reaction *reaction_make(const jibal_isotope *incident, const jibal_isotope *target, reaction_type type, jabs_reaction_cs cs);
extern const script_argdef reaction_spec[]; /* "<type> <target> [modifiers]" or "FILE <file> [modifiers]" */
extern const script_argdef reaction_modifiers_spec[]; /* E.g. "max 3MeV cs Andersen" */
extern const script_keydef reaction_modifier_keys[];
extern const script_argdef reaction_type_target_spec[]; /* E.g. "RBS 28Si" */
extern const script_argdef reaction_type_optional_spec[]; /* E.g. "ERD" */
reaction *reaction_make_from_argvals(const jibal *jibal, const jibal_isotope *incident, const script_argval *v, size_t n); /* Values bound to reaction_spec */
int reaction_modifiers_set(reaction *r, const script_argval *v, size_t n); /* Values bound to reaction_modifiers_spec, other values are ignored */
reaction_type reaction_type_from_argvals(const script_argval *v, size_t n, const jibal_isotope **target); /* REACTION_NONE if not given, target can be NULL */
const char *reaction_name(const reaction *r);
const char *reaction_type_to_string(reaction_type type);
reaction_type reaction_type_from_string(const char *s);
void reaction_free(reaction *r);
int reaction_is_possible(const reaction *r, const sim_calc_params *p, double theta); /* If this returns FALSE, reaction r is not possible with lab angle theta. If it returns TRUE, it might be. */
int reaction_theta_within_tolerance(const reaction *r, const sim_calc_params *p, double theta);
reaction *r33_file_to_reaction(const jibal_isotope *isotopes, const r33_file *rfile);
int reaction_compare(const void *a, const void *b);
double reaction_product_energy(const reaction *r, double theta, double E); /* Hint: call with E == 1.0 to get kinematic factor */
double reaction_lab_to_cm_solid_angle_ratio(const reaction *r, double theta, double E); /* d(Omega_cm)/d(Omega_lab) of reaction product at lab angle theta (solution with '+', same as reaction_product_energy()), zero if not possible */
const char *jabs_reaction_cs_to_string(jabs_reaction_cs cs);
int reaction_generate_name(reaction *r); /* Used internally, don't call. */
jabs_reaction_cs jabs_reaction_cs_from_jibal_cs(jibal_cross_section_type jcs);
#ifdef __cplusplus
}
#endif
#endif //JABS_REACTION_H
