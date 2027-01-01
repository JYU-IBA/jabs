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
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#ifdef WIN32
#include <direct.h> // getcwd
#else
#include <unistd.h>
#endif
#include <jibal_generic.h>
#include <jibal_defaults.h>
#include <gsl/gsl_version.h>
#include "screening.h"
#include "jabs_debug.h"
#include "message.h"
#include "sample.h"
#include "spectrum.h"
#include "simulation.h"
#include "fit.h"
#include "options.h"
#include "git.h"
#include "jabs.h"
#include "generic.h"
#include "script_session.h"
#include "script_command.h"
#include "script_host.h"
#include "script/parser.h"
#include "script/lexer.h"
#include "script_props.h"
#include "script_args.h"
#include "table.h"
#include "plugin.h"
#include "idf2jbs.h"
#include "simulation2idf.h"

enum { /* Argument ids of commands, see the specs below */
    ARG_DETECTOR = 1,
    ARG_FILE,
    ARG_RANGE,
    ARG_EXP,
    ARG_SUM,
    ARG_TOLERANCE,
    ARG_VALUE,
    ARG_TEXT,
    ARG_NUMBER,
    ARG_ISOTOPE,
    ARG_Z1,
    ARG_Z2,
    ARG_REST
};

static const script_argdef args_file[] = {{.type = SCRIPT_ARGT_FILE, .id = ARG_FILE, .name = "file"}, {0}};
static const script_argdef args_load_script[] = {
        {.type = SCRIPT_ARGT_FILE, .id = ARG_FILE, .name = "file"},
        {.type = SCRIPT_ARGT_REST, .id = ARG_REST, .name = "arguments"},
        {0}
};
static const script_argdef args_detector_file[] = {
        {.type = SCRIPT_ARGT_DETECTOR, .id = ARG_DETECTOR, .name = "detector", .flags = SCRIPT_ARG_OPTIONAL},
        {.type = SCRIPT_ARGT_FILE, .id = ARG_FILE, .name = "file"},
        {0}
};
static const script_argdef args_detector_optional[] = {{.type = SCRIPT_ARGT_DETECTOR, .id = ARG_DETECTOR, .name = "detector", .flags = SCRIPT_ARG_OPTIONAL}, {0}};
static const script_argdef args_ranges[] = {
        {.type = SCRIPT_ARGT_DETECTOR, .id = ARG_DETECTOR, .name = "detector", .flags = SCRIPT_ARG_OPTIONAL},
        {.type = SCRIPT_ARGT_RANGE, .id = ARG_RANGE, .name = "range", .flags = SCRIPT_ARG_REPEAT},
        {0}
};
static const script_argdef args_number[] = {{.type = SCRIPT_ARGT_NUMBER, .id = ARG_VALUE, .name = "value"}, {0}};
static const script_argdef args_reaction_number[] = {{.type = SCRIPT_ARGT_SIZE, .id = ARG_NUMBER, .name = "reaction number"}, {0}};
static const script_argdef args_text[] = {{.type = SCRIPT_ARGT_STRING, .id = ARG_TEXT, .name = "argument"}, {0}};
static const script_argdef args_rest[] = {{.type = SCRIPT_ARGT_REST, .id = ARG_REST, .name = "argument", .flags = SCRIPT_ARG_OPTIONAL}, {0}};

static size_t detector_arg(const script_args *a, int *given) {
    const script_argval *v = script_args_find(a, ARG_DETECTOR);
    if(given) {
        *given = (v != NULL);
    }
    return v ? script_argval_size(v) : 0;
}

static const char *string_arg(const script_args *a, int id) {
    const script_argval *v = script_args_find(a, id);
    return v ? script_argval_string(v) : NULL;
}

static double double_arg(const script_args *a, int id) {
    return script_argval_double(script_args_find(a, id));
}

static size_t values_after(const script_args *a, int id) { /* Index of the first value after id (or 0) */
    for(size_t i = 0; i < a->n; i++) {
        if(a->v[i].id == id) {
            return i + 1;
        }
    }
    return 0;
}

int script_prepare_sim_or_fit(script_session *s) {
    fit_data *fit = s->fit;
    if(!fit->sm) {
        jabs_message(MSG_ERROR, "No sample has been defined!\n");
        return -1;
    }
    if(!fit->sim->beam_isotope) {
        jabs_message(MSG_ERROR, "No ion has been defined!\n");
        return -1;
    }
    if(!fit->sim->det || fit->sim->n_det == 0) {
        jabs_message(MSG_ERROR, "No detector has been defined!\n");
        return -1;
    }
    if(sim_sanity_check(fit->sim)) {
        jabs_message(MSG_ERROR, "Simulation failed sanity check.\n");
        return -1;
    }
    sample_free(fit->sim->sample);
    fit->sim->sample = sample_from_sample_model(fit->sm);
    if(!fit->sim->sample) {
        jabs_message(MSG_ERROR, "Could not make a sample based on model description. This should never happen.\n");
        return -1;
    }
    for(size_t i = 0; i < fit->sim->n_reactions; i++) {
        const reaction *r = fit->sim->reactions[i];
        if(r->incident != fit->sim->beam_isotope) {
            jabs_message(MSG_INFO, "Reaction %i is for an incident %s, but this simulation should be for %s. Try \"reset reactions\".\n", i + 1, r->incident->name, fit->sim->beam_isotope);
            return EXIT_FAILURE;
        }
    }

    if(fit->sim->n_reactions == 0) {
        jabs_message(MSG_WARNING, "No reactions defined. Please be aware there are commands called \"reset reactions\" and \"add reactions\".\n");
        if(fit->sim->rbs) {
            jabs_message(MSG_INFO, "Adding RBS reactions.\n");
            sim_reactions_add_auto(fit->sim, fit->sm, REACTION_RBS, sim_cs(fit->sim, REACTION_RBS), TRUE);
            sim_reactions_add_auto(fit->sim, fit->sm, REACTION_RBS_ALT, sim_cs(fit->sim, REACTION_RBS_ALT), TRUE);
            /* TODO: loop over all detectors and add reactions that are possible (one reaction for all detectors) */
        }
        if(sim_do_we_need_erd(fit->sim)) {
            jabs_message(MSG_INFO, "Adding ERDA reactions.\n");
            sim_reactions_add_auto(fit->sim, fit->sm, REACTION_ERD, sim_cs(fit->sim, REACTION_ERD), TRUE);
        }
    }
    if(fit->sim->n_reactions == 0) {
        jabs_message(MSG_ERROR, "No reactions. Nothing to do.\n");
        return EXIT_FAILURE;
    }
    jabs_message(MSG_INFO, "Sample model:\n");
    sample_model_print(NULL, fit->sm, JABS_TABLE_FORMAT_TEXT, MSG_INFO);
    jabs_message(MSG_VERBOSE, "Simplified sample model for simulation:\n");
    sample_print(fit->sim->sample, TRUE, MSG_VERBOSE);

    if(assign_stopping(fit->jibal->gsto, fit->sim)) {
        jabs_message(MSG_ERROR, "Could not assign stopping or straggling. Failure. Provide more data, check that JIBAL Z2_max is sufficiently large (currently %i) or disable unwanted reactions (e.g. ERD).\n",
                     s->jibal->config->Z_max);
        return -1;
    }
    script_show_stopping(s, NULL);
#ifdef DEBUG
    jibal_gsto_print_files(fit->jibal->gsto, TRUE);
#endif
    jabs_message(MSG_VERBOSE, "Loading stopping data.\n");
    jibal_gsto_load_all(fit->jibal->gsto);
    DEBUGSTR("Updating calculation params before sim/fit");
    sim_calc_params_update(fit->sim->params);
    jabs_message(MSG_VERBOSE, "Simulation parameters:\n");
    sim_print(fit->sim, MSG_VERBOSE);

    if(sim_prepare_ion(&fit->sim->ion, fit->sim, fit->jibal->isotopes, fit->jibal->gsto)) {
        jabs_message(MSG_ERROR, "Preparing incident ion failed. Possibly issue with either nuclear stopping or GSTO stopping.\n");
        return EXIT_FAILURE;
    }
    if(sim_prepare_reactions(fit->sim, fit->jibal->isotopes, fit->jibal->gsto)) {
        return EXIT_FAILURE;
    }
    if(sim_check_energy_limits(fit->sim)) {
        return EXIT_FAILURE;
    }
    reactions_print(fit->sim->reactions, fit->sim->n_reactions);
    fit_data_spectra_alloc(fit);
    s->start = jabs_clock();
    return 0;
}

int script_finish_sim_or_fit(script_session *s) {
    s->end = jabs_clock();
    double time = s->end - s->start;
    if(time > 1.0) {
        jabs_message(MSG_IMPORTANT, "\n...finished! Total time: %.3lf s.\n", time);
    } else {
        jabs_message(MSG_IMPORTANT, "\n...finished! Total time: %.3lf ms.\n", time * 1000.0);
    }
    fit_data_fdd_free(s->fit);
#ifdef CLEAR_GSTO_ASSIGNMENTS_WHEN_FINISHED
    jibal_gsto_assign_clear_all(s->fit->jibal->gsto); /* Is it necessary? No. Here? No. Does it clear old stuff? Yes. */
#endif
    return 0;
}



script_command_status script_simulate(script_session *s, script_args *a) {
    (void) a;
    fit_data *fit = s->fit;
    if(script_prepare_sim_or_fit(s)) {
        return SCRIPT_COMMAND_FAILURE;
    }
    sim_calc_params_print(fit->sim->params, MSG_VERBOSE);
    jabs_message(MSG_IMPORTANT, "Simulation begins...\n");
    for(size_t i_det = 0; i_det < fit->sim->n_det; i_det++) {
        detector *det = fit->sim->det[i_det];
        detector_update(det);
        sim_workspace *ws = sim_workspace_init(s->jibal, fit->sim, det);
        if(!ws) {
            jabs_message(MSG_ERROR, "Could not initialize workspace of detector %s.\n", det->name);
            return SCRIPT_COMMAND_FAILURE;
        }
        ws->progress = TRUE;
        ws->ds_parallel = TRUE;
        if(simulate_with_ds(ws)) {
            jabs_message(MSG_ERROR, "Simulation failed.\n");
            sim_workspace_free(ws);
            return SCRIPT_COMMAND_FAILURE;
        }
        if(fit->sim->params->bricks_save) {
            char *bricks_filename;
            if(asprintf(&bricks_filename, "bricks_%zu.dat", i_det + 1) < 0) {
                jabs_message(MSG_ERROR, "Could not allocate memory for bricks filename.\n");
                sim_workspace_free(ws);
                return SCRIPT_COMMAND_FAILURE;
            }
            jabs_message(MSG_VERBOSE, "Bricks of detector \"%s\" saved to \"%s\".\n", det->name, bricks_filename);
            if(bricks_filename) {
                sim_workspace_print_bricks(ws, bricks_filename);
                free(bricks_filename);
            }
        }
        fit_data_spectra_copy_to_spectra_from_ws(&fit->spectra[i_det], det, s->fit->exp[i_det], ws);
        sim_workspace_free(ws);
    }
    script_finish_sim_or_fit(s);
    return SCRIPT_COMMAND_SUCCESS;
}


static const script_argdef args_fit[] = {{.type = SCRIPT_ARGT_STRING, .id = ARG_TEXT, .name = "fit variables", .complete = SCRIPT_COMPLETE_FIT_VARIABLES}, {0}}; /* E.g. fluence,calib*,thick1 */

script_command_status script_fit(script_session *s, script_args *a) {
    fit_data *fit = s->fit;
    const char *fit_usage = "No active fit variables. See 'show fit variables' for a list of possible fit variables.\n";
    const char *vars = string_arg(a, ARG_TEXT);
    fit_params *p_all = fit_params_all(fit);
    if(fit_params_enable_using_string(p_all, vars)) {
        jabs_message(MSG_ERROR, "Error in adding fit parameters.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(fit_params_update(p_all)) {
        jabs_message(MSG_ERROR, "Error in checking fit parameters.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    fit_params_print(p_all, TRUE, NULL, MSG_VERBOSE);
    fit_params_free(fit->fit_params);
    fit->fit_params = p_all;
    gsl_matrix_free(fit->covar); /* Results of the previous fit */
    fit->covar = NULL;

    if(fit->fit_params->n_active == 0) {
        jabs_message(MSG_ERROR, fit_usage);
        return SCRIPT_COMMAND_FAILURE;
    }

    jabs_message(MSG_INFO, "%zu fit parameters possible, %zu active.\n", fit->fit_params->n, fit->fit_params->n_active);
    if(!fit->exp) { /* TODO: not enough to check this */
        jabs_message(MSG_ERROR, "No experimental spectrum set.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(fit->n_fit_ranges == 0) {
        jabs_message(MSG_ERROR, "No fit range(s) given. Use 'add fit range'.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(script_prepare_sim_or_fit(s)) {
        return SCRIPT_COMMAND_FAILURE;
    }
    for(size_t i = 0; i < fit->fit_params->n; i++) { /* Energy limits are checked before the fit only (see sim_check_energy_limits()) */
        const fit_variable *var = &fit->fit_params->vars[i];
        int changes_limits = (var->value == &fit->sim->beam_E);
        for(size_t i_det = 0; i_det < fit->sim->n_det; i_det++) {
            changes_limits |= (var->value == &fit->sim->det[i_det]->theta);
        }
        if(var->active && changes_limits) {
            jabs_message(MSG_WARNING, "Fit parameter %s changes the energies of the incident ion or reaction products. Stopping and straggling data ranges are checked for initial values only.\n", var->name);
        }
    }
    fit->fit_iter_callback = s->fit_iter_callback;
    if(fit_do(fit) < 0) {
        return SCRIPT_COMMAND_FAILURE;
    }
    jabs_message(MSG_VERBOSE, "\nFinal profile:\n");
    sample_print(fit->sim->sample, FALSE, MSG_VERBOSE);
    jabs_message(MSG_VERBOSE, "\nFinal layer thicknesses:\n");
    sample_print_thicknesses(NULL, fit->sim->sample, MSG_VERBOSE);
    jabs_message(MSG_VERBOSE, "\nFinal sample model:\n");
    sample_model_print(NULL, fit->sm, JABS_TABLE_FORMAT_TEXT, MSG_VERBOSE);
    jabs_message(MSG_INFO, "\n");
    fit_stats_print(&fit->stats, MSG_INFO);
    script_finish_sim_or_fit(s);
    return SCRIPT_COMMAND_SUCCESS;
}


script_command_status script_save_simulation(script_session *s, script_args *a) {
    const char *file = string_arg(a, ARG_FILE);
    if(simulation2idf(s->fit, file, TRUE)) {
        jabs_message(MSG_ERROR, "Could not save simulation to file %s.", file);
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_save_spectra(script_session *s, script_args *a) {
    fit_data *fit = s->fit;
    size_t i_det = detector_arg(a, NULL);
    const char *file = string_arg(a, ARG_FILE);
    if(sim_workspace_print_spectra(&fit->spectra[i_det], file, fit->cl)) {
        jabs_message(MSG_ERROR, "Could not save spectra of detector %zu to file \"%s\"! There should be %zu detector(s).\n", i_det + 1, file, fit->sim->n_det);
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_save_sample(script_session *s, script_args *a) {
    const char *file = string_arg(a, ARG_FILE);
    if(!s->fit->sm) {
        jabs_message(MSG_ERROR, "No sample set.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(sample_model_print(file, s->fit->sm, s->table_style, MSG_INFO)) {
        jabs_message(MSG_ERROR, "Could not write sample to file \"%s\".\n", file);
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_save_calibrations(script_session *s, script_args *a) {
    const char *file = string_arg(a, ARG_FILE);
    FILE *f = fopen_file_or_stream(file, "w");
    if(!f) {
        jabs_message(MSG_ERROR, "Can not open file \"%s\" for writing.\n", file);
        return SCRIPT_COMMAND_FAILURE;
    }
    for(size_t i = 0; i < s->fit->sim->n_det; i++) {
        const detector *det = sim_det(s->fit->sim, i);
        char *calib_str = calibration_to_string(det->calibration);
        char *reso_str = detector_resolution_to_string(det, JIBAL_ANY_Z);
        jabs_message_printf(MSG_INFO, f, "set detector %zu calibration %s resolution %s\n", i + 1, calib_str, reso_str);
        free(calib_str);
        free(reso_str);
    }
    fclose_file_or_stream(f);
    return SCRIPT_COMMAND_SUCCESS;
}

static const script_argdef * const remove_reaction_alts[] = {args_reaction_number, reaction_type_target_spec, NULL};
static const script_argdef args_remove_reaction[] = {{.type = SCRIPT_ARGT_ALT, .name = "reaction", .alts = remove_reaction_alts}, {0}};

script_command_status script_remove_reaction(script_session *s, script_args *a) {
    simulation *sim = s->fit->sim;
    const script_argval *number = script_args_find(a, ARG_NUMBER);
    if(number) {
        size_t i = script_argval_size(number);
        if(i == 0 || i > sim->n_reactions) {
            jabs_message(MSG_ERROR, "Reaction number must be between 1 and %zu (number of reactions).\n", sim->n_reactions);
            return SCRIPT_COMMAND_FAILURE;
        }
        return sim_reactions_remove_reaction(sim, i - 1) ? SCRIPT_COMMAND_FAILURE : SCRIPT_COMMAND_SUCCESS;
    }
    const jibal_isotope *target = NULL;
    reaction_type type = reaction_type_from_argvals(a->v, a->n, &target);
    for(size_t i = 0; i < sim->n_reactions; i++) {
        if(sim->reactions[i]->type == type && sim->reactions[i]->target == target) {
            return sim_reactions_remove_reaction(sim, i) ? SCRIPT_COMMAND_FAILURE : SCRIPT_COMMAND_SUCCESS;
        }
    }
    jabs_message(MSG_ERROR, "No matching reaction found!\n");
    return SCRIPT_COMMAND_FAILURE;
}

script_command_status script_roi(script_session *s, script_args *a) {
    size_t i_det = detector_arg(a, NULL);
    for(size_t i = 0; i < a->n; i++) {
        if(a->v[i].id != ARG_RANGE) {
            continue;
        }
        roi r = {.i_det = i_det};
        script_argval_range(&a->v[i], &r.low, &r.high);
        fit_data_roi_print(s->fit, &r);
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_exit(script_session *s, script_args *a) {
    (void) s;
    (void) a;
    return SCRIPT_COMMAND_EXIT;
}

const script_command *script_command_find(const script_command *commands, const char *cmd_string) {
    if(!cmd_string || *cmd_string == '\0') {
        return NULL;
    }
    int found = 0;
    const script_command *c_found = NULL;
    size_t len = strlen(cmd_string);
    for(const script_command *c = commands; c; c = c->next) {
        if(strncmp(c->name, cmd_string, len) == 0) {
            found++;
            c_found = c;
            if(strlen(c->name) == len) { /* Exact match, can not be ambiguous */
                return c;
            }
        }
    }
    return found == 1 ? c_found : NULL;
}

static script_value prop_value(const script_prop *p, const script_argval *v) { /* Typed value of "set" to a value for script_prop_set() */
    switch(v->type) {
        case SCRIPT_ARGT_OPTION:
        case SCRIPT_ARGT_STRING:
            return script_value_string(script_argval_string(v));
        case SCRIPT_ARGT_QUANTITY: /* Dimension is checked, unitless values are SI */
            return script_value_number(script_argval_double(v), script_dim_from_jibal_unit_type(p->unit_type, NULL));
        default:
            break;
    }
    return script_value_dimensionless(script_argval_double(v));
}

script_command_status script_set_prop(script_session *s, script_args *a) {
    const script_prop *p = a->cmd->prop;
    char err[SCRIPT_ERR_LEN] = "";
    script_value v = prop_value(p, script_args_find(a, ARG_VALUE));
    int r = script_prop_set(s, p, 0, &v, FALSE, err);
    script_value_free(&v);
    if(r) {
        jabs_message(MSG_ERROR, "Could not set %s: %s\n", p->legacy, err);
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

static script_command_status set_bool_prop(script_session *s, const script_prop *p, int value) {
    char err[SCRIPT_ERR_LEN] = "";
    script_value v = script_value_dimensionless(value);
    if(script_prop_set(s, p, 0, &v, FALSE, err)) {
        jabs_message(MSG_ERROR, "Could not set %s: %s\n", p->legacy, err);
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_enable_prop(script_session *s, script_args *a) {
    return set_bool_prop(s, a->cmd->prop, TRUE);
}

script_command_status script_disable_prop(script_session *s, script_args *a) {
    return set_bool_prop(s, a->cmd->prop, FALSE);
}

script_command_status script_show_prop(script_session *s, script_args *a) {
    const script_prop *p = a->cmd->prop;
    script_value v;
    char err[SCRIPT_ERR_LEN] = "";
    if(script_prop_get(s, p, 0, &v, err)) {
        jabs_message(MSG_ERROR, "Can not show %s: %s\n", p->legacy, err);
        return SCRIPT_COMMAND_FAILURE;
    }
    script_quantity u;
    switch(p->type) {
        case JIBAL_CONFIG_VAR_BOOL:
            jabs_message(MSG_INFO, "%s = %s\n", p->legacy, script_value_num(&v) != 0.0 ? "true" : "false");
            break;
        case JIBAL_CONFIG_VAR_INT:
            jabs_message(MSG_INFO, "%s = %i\n", p->legacy, (int)script_value_num(&v));
            break;
        case JIBAL_CONFIG_VAR_SIZE:
            jabs_message(MSG_INFO, "%s = %zu\n", p->legacy, (size_t)script_value_num(&v));
            break;
        case JIBAL_CONFIG_VAR_UNIT:
            if(p->unit && script_unit_parse_expr(p->unit, &u) == strlen(p->unit)) {
                jabs_message(MSG_INFO, "%s = %g %s\n", p->legacy, script_value_num(&v) / u.value, p->unit);
            } else {
                jabs_message(MSG_INFO, "%s = %g\n", p->legacy, script_value_num(&v));
            }
            break;
        case JIBAL_CONFIG_VAR_DOUBLE:
            jabs_message(MSG_INFO, "%s = %g\n", p->legacy, script_value_num(&v));
            break;
        default: {
            char *str = script_value_to_string(&v);
            jabs_message(MSG_INFO, "%s = %s\n", p->legacy, str);
            free(str);
            break;
        }
    }
    script_value_free(&v);
    return SCRIPT_COMMAND_SUCCESS;
}

static const script_argdef args_charge[] = {{.type = SCRIPT_ARGT_QUANTITY, .id = ARG_VALUE, .name = "charge", .unit = JIBAL_UNIT_TYPE_CHARGE}, {0}};

script_command_status script_set_charge(script_session *s, script_args *a) {
    s->fit->sim->fluence = double_arg(a, ARG_VALUE) / C_E;
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_execute_command(script_session *s, const char *cmd) {
    if(!s) {
        jabs_message(MSG_ERROR, "Session has not been initialized.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(!cmd) {
        return SCRIPT_COMMAND_SUCCESS;
    }
    return script_exec_status_to_command_status(script_interp_run_string(s->interp, cmd, strlen(cmd), NULL));
}

const char *script_command_status_to_string(script_command_status status) {
    switch(status) {
        case SCRIPT_COMMAND_NOT_FOUND:
            return "not found";
        case SCRIPT_COMMAND_FAILURE:
            return "failure";
        case SCRIPT_COMMAND_SUCCESS:
            return "success";
        case SCRIPT_COMMAND_EOF:
            return "end-of-file";
        case SCRIPT_COMMAND_EXIT:
            return "exit";
        case SCRIPT_COMMAND_RESET:
            return "reset";
        case SCRIPT_COMMAND_NESTED_ERROR:
            return "error in nested script";
        default:
            break;
    }
    return "unknown";
}

script_command *script_command_new(const char *name, const char *help_text, script_command_fn f, const script_argdef *args) {
    if(!name) {
        return NULL;
    }
    script_command *c = calloc(1, sizeof(script_command));
    if(!c) {
        return NULL;
    }
    c->name = strdup_non_null(name);
    c->help_text = strdup_non_null(help_text);
    c->f = f;
    c->args = args;
    return c;
}

void script_command_free(script_command *c) {
    if(!c) {
        return;
    }
    free(c->args_owned);
    free(c->help_text);
    free(c->name);
    free(c);
}

void script_commands_free(script_command *head) {
    while(head) {
        script_command *next = head->next;
        script_commands_free(head->subcommands);
        script_command_free(head);
        head = next;
    }
}

script_command *script_command_list_find_tail(script_command *head) {
    if(!head)
        return NULL;
    script_command *c = head;
    while(c->next != NULL) {
        c = c->next;
    }
    return c;
}

script_command *script_command_list_merge(script_command *left, script_command *right) {
    script_command *result = NULL;
    script_command *tmp = NULL;

    while(left != NULL && right != NULL) {
        if(strcmp(left->name, right->name) < 0) {
            result = script_command_list_append(result, left);
            tmp = left;
            left = left->next;
            tmp->next = NULL;
        } else {
            result = script_command_list_append(result, right);
            tmp = right;
            right = right->next;
            tmp->next = NULL;
        }
    }
    while(left != NULL) {
        result = script_command_list_append(result, left);
        tmp = left;
        left = left->next;
        tmp->next = NULL;
    }
    while(right != NULL) {
        result = script_command_list_append(result, right);
        tmp = right;
        right = right->next;
        tmp->next = NULL;
    }
    return result;
}

script_command *script_command_list_merge_sort(script_command *head) {
    if(!head)
        return NULL;
    script_command *a[SCRIPT_COMMAND_MERGE_SORT_ARRAY_SIZE];
    memset(a, 0, sizeof(script_command *) * SCRIPT_COMMAND_MERGE_SORT_ARRAY_SIZE);
    script_command *result = head;
    size_t i;
    DEBUGVERBOSEMSG("Sorting command list (head %p = %s)", (void *)head, head->name);
    while(result != NULL) {
        script_command *next = result->next;
        result->next = NULL;

        for(i = 0; (i < SCRIPT_COMMAND_MERGE_SORT_ARRAY_SIZE) && (a[i] != NULL); i++) {
            result = script_command_list_merge(a[i], result);
            a[i] = NULL;
        }
        if(i == SCRIPT_COMMAND_MERGE_SORT_ARRAY_SIZE)
            i--;
        a[i] = result;
        result = next;
    }
    result = NULL;
    for(i = 0; i < SCRIPT_COMMAND_MERGE_SORT_ARRAY_SIZE; i++) {
        result = script_command_list_merge(a[i], result);
    }
    return result;
}

script_command *script_command_list_append(script_command *head, script_command *cmd) {
    if(!head) {
        return cmd;
    } else {
        script_command *tail = script_command_list_find_tail(head);
        tail->next = cmd;
    }
    return head;
}


void script_command_list_add_command(script_command **head, script_command *c_new) {
    if(!c_new) {
        return;
    }
    if(*head == NULL) {
        *head = c_new;
        return;
    }
    script_command_list_find_tail(*head)->next = c_new;
}

static script_command *add(script_command **head, const char *name, const char *help, script_command_fn f, const script_argdef *args) {
    script_command *c = script_command_new(name, help, f, args);
    script_command_list_add_command(head, c);
    return c;
}

typedef enum {
    PROP_COMMANDS_SET,
    PROP_COMMANDS_SHOW,
    PROP_COMMANDS_ENABLE,
    PROP_COMMANDS_DISABLE
} prop_commands_mode;

static script_argtype prop_argtype(const script_prop *p) {
    switch(p->type) {
        case JIBAL_CONFIG_VAR_UNIT: return SCRIPT_ARGT_QUANTITY;
        case JIBAL_CONFIG_VAR_DOUBLE: return SCRIPT_ARGT_NUMBER;
        case JIBAL_CONFIG_VAR_INT: return SCRIPT_ARGT_INT;
        case JIBAL_CONFIG_VAR_SIZE: return SCRIPT_ARGT_SIZE;
        case JIBAL_CONFIG_VAR_BOOL: return SCRIPT_ARGT_BOOL;
        case JIBAL_CONFIG_VAR_OPTION: return SCRIPT_ARGT_OPTION;
        default: break;
    }
    return SCRIPT_ARGT_STRING;
}

static script_command *prop_commands(prop_commands_mode mode) { /* Commands of properties, e.g. "set energy" */
    script_command *head = NULL;
    for(const script_prop *p = script_props; p->name; p++) {
        if(!p->legacy || p->get || p->readonly) {
            continue;
        }
        if((mode == PROP_COMMANDS_ENABLE || mode == PROP_COMMANDS_DISABLE) && p->type != JIBAL_CONFIG_VAR_BOOL) {
            continue;
        }
        char *help = NULL; /* The usage shows the kind of value (<angle>, <true or false>, options) */
        asprintf_append(&help, "%s.", p->help ? p->help : p->legacy);
        static const script_command_fn f[] = {script_set_prop, script_show_prop, script_enable_prop, script_disable_prop};
        script_command *c = add(&head, p->legacy, help, f[mode], NULL);
        free(help);
        c->prop = p;
        if(mode == PROP_COMMANDS_SET) {
            c->args_owned = calloc(2, sizeof(script_argdef));
            c->args_owned[0] = (script_argdef) {.type = prop_argtype(p), .id = ARG_VALUE, .unit = p->unit_type ? p->unit_type : '*', .flags = p->type == JIBAL_CONFIG_VAR_OPTION ? SCRIPT_ARG_PREFIX : 0, .options = p->options};
            c->args = c->args_owned;
        }
    }
    return head;
}

script_command_status script_show_members(script_session *s, script_args *a) {
    (void) a;
    script_ns_print_members(s);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_user(script_session *s, script_args *a) {
    (void) a;
    const char **names;
    size_t n = script_interp_var_names(s->interp, &names);
    for(size_t i = 0; i < n; i++) {
        const script_value *v = script_interp_var_get(s->interp, names[i]);
        char *str = script_value_to_string(v);
        if(v->type == SCRIPT_VALUE_STRING) {
            jabs_message(MSG_INFO, "%s = \"%s\"\n", names[i], str);
        } else {
            jabs_message(MSG_INFO, "%s = %s\n", names[i], str);
        }
        free(str);
    }
    free(names);
    const char **texts;
    int *pure;
    size_t n_func = script_interp_function_list(s->interp, &texts, &pure);
    for(size_t i = 0; i < n_func; i++) {
        jabs_message(MSG_INFO, "%s%s\n", texts[i], pure[i] ? "" : "    (not pure: can not be used in err() or result())");
    }
    free(texts);
    free(pure);
    const char **modules, **files;
    size_t n_modules = script_interp_modules(s->interp, &modules, &files);
    for(size_t i = 0; i < n_modules; i++) {
        jabs_message(MSG_INFO, "import %s    (\"%s\")\n", modules[i], files[i]);
    }
    free(modules);
    free(files);
    if(n == 0 && n_func == 0 && n_modules == 0) {
        jabs_message(MSG_INFO, "No user defined variables, functions or modules.\n");
    }
    return SCRIPT_COMMAND_SUCCESS;
}

static script_command_status set_fit_phases(script_session *s, fit_phase start, fit_phase stop) {
    s->fit->phase_start = start;
    s->fit->phase_stop = stop;
    return SCRIPT_COMMAND_SUCCESS;
}

static script_command_status script_set_fit_double(script_session *s, script_args *a) {
    (void) a;
    return set_fit_phases(s, FIT_PHASE_FAST, FIT_PHASE_SLOW);
}

static script_command_status script_set_fit_fast(script_session *s, script_args *a) {
    (void) a;
    return set_fit_phases(s, FIT_PHASE_FAST, FIT_PHASE_FAST);
}

static script_command_status script_set_fit_slow(script_session *s, script_args *a) {
    (void) a;
    return set_fit_phases(s, FIT_PHASE_SLOW, FIT_PHASE_SLOW);
}

static script_command_status script_set_simulation_defaults(script_session *s, script_args *a) {
    (void) a;
    s->fit->sim->params = sim_calc_params_defaults(s->fit->sim->params);
    return SCRIPT_COMMAND_SUCCESS;
}

static script_command_status script_set_simulation_fast(script_session *s, script_args *a) {
    (void) a;
    s->fit->sim->params = sim_calc_params_defaults_fast(s->fit->sim->params);
    return SCRIPT_COMMAND_SUCCESS;
}

static script_command_status script_set_simulation_accurate(script_session *s, script_args *a) {
    (void) a;
    s->fit->sim->params = sim_calc_params_defaults_accurate(s->fit->sim->params);
    return SCRIPT_COMMAND_SUCCESS;
}

static script_command_status script_set_simulation_brisk(script_session *s, script_args *a) {
    (void) a;
    s->fit->sim->params = sim_calc_params_defaults_brisk(s->fit->sim->params);
    return SCRIPT_COMMAND_SUCCESS;
}

static script_command_status script_set_simulation_improved(script_session *s, script_args *a) {
    (void) a;
    s->fit->sim->params = sim_calc_params_defaults_improved(s->fit->sim->params);
    return SCRIPT_COMMAND_SUCCESS;
}

static const script_argdef args_set_detector[] = {
        {.type = SCRIPT_ARGT_DETECTOR, .id = ARG_DETECTOR, .name = "detector", .flags = SCRIPT_ARG_OPTIONAL},
        {.type = SCRIPT_ARGT_KEYED, .name = "detector property", .flags = SCRIPT_ARG_PREFIX, .keys = detector_keys},
        {0}
};
static const script_argdef args_isotope[] = {{.type = SCRIPT_ARGT_ISOTOPE, .id = ARG_ISOTOPE, .name = "isotope"}, {0}};
static const script_argdef args_verbosity[] = {{.type = SCRIPT_ARGT_SIZE, .id = ARG_VALUE, .name = "verbosity level"}, {0}};
static const script_argdef args_stopping[] = {
        {.type = SCRIPT_ARGT_STRING, .id = ARG_TEXT, .name = "stopping data (GSTO)"},
        {.type = SCRIPT_ARGT_ELEMENT, .id = ARG_Z1, .name = "incident element"},
        {.type = SCRIPT_ARGT_ELEMENT, .id = ARG_Z2, .name = "target element", .flags = SCRIPT_ARG_REPEAT},
        {0}
};
static const script_argdef args_load_reaction[] = {
        {.type = SCRIPT_ARGT_FILE, .id = ARG_FILE, .name = "R33 file"},
        {.type = SCRIPT_ARGT_KEYED, .name = "reaction option", .flags = SCRIPT_ARG_OPTIONAL, .keys = reaction_modifier_keys},
        {0}
};
static const script_argdef args_load_reaction_plugin[] = {
        {.type = SCRIPT_ARGT_FILE, .id = ARG_FILE, .name = "plugin"},
        {.type = SCRIPT_ARGT_ISOTOPE, .id = ARG_ISOTOPE, .name = "target isotope"},
        {.type = SCRIPT_ARGT_REST, .id = ARG_REST, .name = "plugin argument", .flags = SCRIPT_ARG_OPTIONAL},
        {0}
};
static const script_argdef args_load_roughness[] = {
        {.type = SCRIPT_ARGT_SIZE, .id = ARG_NUMBER, .name = "layer"},
        {.type = SCRIPT_ARGT_FILE, .id = ARG_FILE, .name = "file"},
        {0}
};
static const script_argdef args_show_fit_variables[] = {{.type = SCRIPT_ARGT_STRING, .id = ARG_TEXT, .name = "pattern", .flags = SCRIPT_ARG_OPTIONAL}, {0}};
static const script_argdef args_test_reference[] = {
        {.type = SCRIPT_ARGT_DETECTOR, .id = ARG_DETECTOR, .name = "detector", .flags = SCRIPT_ARG_OPTIONAL},
        {.type = SCRIPT_ARGT_RANGE, .id = ARG_RANGE, .name = "range"},
        {.type = SCRIPT_ARGT_NUMBER, .id = ARG_TOLERANCE, .name = "tolerance"},
        {0}
};
static const script_argdef args_test_roi[] = {
        {.type = SCRIPT_ARGT_DETECTOR, .id = ARG_DETECTOR, .name = "detector", .flags = SCRIPT_ARG_OPTIONAL},
        {.type = SCRIPT_ARGT_KEYWORD, .id = ARG_EXP, .name = "exp", .flags = SCRIPT_ARG_OPTIONAL | SCRIPT_ARG_PREFIX},
        {.type = SCRIPT_ARGT_RANGE, .id = ARG_RANGE, .name = "range"},
        {.type = SCRIPT_ARGT_NUMBER, .id = ARG_SUM, .name = "sum"},
        {.type = SCRIPT_ARGT_NUMBER, .id = ARG_TOLERANCE, .name = "tolerance"},
        {0}
};
static const script_argdef * const kinematics_alts[] = {args_reaction_number, reaction_spec, NULL};
static const script_argdef args_kinematics[] = {{.type = SCRIPT_ARGT_ALT, .name = "reaction", .alts = kinematics_alts}, {0}};

script_command *script_commands_create(script_session *s) {
    (void) s;
    script_command *head = NULL;
    script_command *c, *c2;

    c = add(&head, "help", "Help.", script_help, args_rest);
    add(&c->subcommands, "commands", "Print a list of recognized commands with brief description.", script_help_commands, NULL);
    add(&c->subcommands, "version", "Show detailed version information.", script_help_version, NULL);

#ifdef JABS_PLUGINS
    c = add(&head, "identify", "Identify something.", NULL, NULL);
    add(&c->subcommands, "plugin", "Identify plugin.", script_identify_plugin, args_file);
#endif

    script_command *c_set = add(&head, "set", "Set something.", NULL, NULL);
    add(&c_set->subcommands, "aperture", "Set beam aperture.", script_set_aperture, aperture_spec)->examples =
        "set aperture circle diameter 2mm             # Beam aperture\n"
        "set aperture rectangle width 1mm height 3mm\n"
        "set aperture none";
    add(&c_set->subcommands, "charge", "Set charge (fluence).", script_set_charge, args_charge);
    add(&c_set->subcommands, "verbosity", "Set verbosity.", script_set_verbosity, args_verbosity);
    c = add(&c_set->subcommands, "channeling", "Set channeling yield correction (i.e. last layer yield).", NULL, NULL);
    add(&c->subcommands, "yield", "Set channeling yield (constant).", script_set_channeling_yield, args_number);
    add(&c->subcommands, "slope", "Set channeling yield (depth) slope, unit 1/tfu.", script_set_channeling_slope, args_number);
    add(&c_set->subcommands, "detector", "Set detector properties.", script_set_detector, args_set_detector)->examples =
        "set detector theta 165deg phi 0deg solid 5msr     # Geometry, several properties at once\n"
        "set detector resolution 15keV                     # Energy resolution (FWHM)\n"
        "set detector calibration slope 2keV offset 10keV  # Linear calibration: energy per channel, offset\n"
        "set detector calibration H slope 1.9keV           # Separate calibration for hydrogen\n"
        "set detector foil C 1000tfu                       # Foil in front of the detector\n"
        "set detector 2 theta 150deg                       # Detector number 2, see \"add detector\"";
    add(&c_set->subcommands, "ion", "Set incident ion (isotope).", script_set_ion, args_isotope);
    c = add(&c_set->subcommands, "fit", "Set fit related things.", NULL, NULL);
    add(&c->subcommands, "double", "Two-phase fitting.", script_set_fit_double, NULL);
    add(&c->subcommands, "normal", "Normal fitting (same as slow).", script_set_fit_slow, NULL);
    add(&c->subcommands, "slow", "One phase fitting (slow phase only).", script_set_fit_slow, NULL);
    add(&c->subcommands, "fast", "One phase fitting (fast phase only).", script_set_fit_fast, NULL);
    add(&c_set->subcommands, "sample", "Set sample.", script_set_sample, sample_spec)->examples =
        "set sample Au 30tfu Si 20000tfu                           # 30 tfu (1e15 at/cm2) of Au on Si\n"
        "set sample Au 30tfu rough 20tfu SiO2 6500tfu Si 20000tfu  # Rough Au (gamma), sigma 20 tfu\n"
        "set sample Au 300tfu density 19.3g/cm3 Si 20000tfu        # Density: thickness is also shown in nm\n"
        "set sample nosimplify SiO2 6500tfu Si 20000tfu            # Materials are not split to elements\n"
        "t = 30tfu; set sample Au t Si 20000tfu                   # Thickness of Au from a variable";
    c = add(&c_set->subcommands, "simulation", "Set simulation related things.", NULL, NULL);
    add(&c->subcommands, "defaults", "Set default calculation parameters.", script_set_simulation_defaults, NULL);
    add(&c->subcommands, "brisk", "Set slightly faster calculation parameters.", script_set_simulation_brisk, NULL);
    add(&c->subcommands, "fast", "Set fast calculation parameters.", script_set_simulation_fast, NULL);
    add(&c->subcommands, "accurate", "Set the most accurate calculation parameters.", script_set_simulation_accurate, NULL);
    add(&c->subcommands, "improved", "Set more accurate calculation parameters.", script_set_simulation_improved, NULL);
    add(&c_set->subcommands, "stopping", "Set (assign) stopping or straggling.", script_set_stopping, args_stopping)->examples =
        "set stopping srim2013 He Si O  # Stopping file srim2013 for He in Si and O, see \"show stopping\"";
    script_command_list_add_command(&c_set->subcommands, prop_commands(PROP_COMMANDS_SET));

    c = add(&head, "load", "Load something.", NULL, NULL);
    add(&c->subcommands, "experimental", "Load an experimental spectrum.", script_load_experimental, args_detector_file)->examples =
        "load exp \"spectrum.dat\"     # Spectrum of detector 1\n"
        "load exp 2 \"spectrum2.dat\"  # Spectrum of detector 2";
    add(&c->subcommands, "reference", "Load a reference spectrum.", script_load_reference, args_file);
    add(&c->subcommands, "script", "Load (run) a script, arguments after the file are taken with arg() in the script.", script_load_script, args_load_script)->examples =
        "load script \"detector.jbs\"  # Run commands of another script\n"
        "load script \"detector.jbs\" 2 165deg  # Arguments: arg() gives \"2\", then \"165deg\" in the script";
    add(&c->subcommands, "sample", "Load a sample.", script_load_sample, args_file)->examples =
        "load sample \"sample.txt\"  # Sample as a table, see \"save sample\"";
    c2 = add(&c->subcommands, "reaction", "Load a reaction from R33 file.", script_load_reaction, args_load_reaction);
    c2->examples =
        "load reaction \"reaction.r33\"           # Reaction from an R33 file\n"
        "load reaction \"reaction.r33\" max 3MeV  # Used up to 3 MeV";
#ifdef JABS_PLUGINS
    add(&c2->subcommands, "plugin", "Load a reaction from a plugin, a shared library that gives the cross section. Arguments after the target isotope are given to the plugin.", script_load_reaction_plugin, args_load_reaction_plugin);
#else
    (void) c2;
#endif
    add(&c->subcommands, "roughness", "Load layer thickness table (roughness) from a file.", script_load_roughness, args_load_roughness)->examples =
        "load roughness 1 \"roughness.txt\"  # Thickness distribution of layer 1: thickness (tfu), weight";

    c = add(&head, "show", "Show information on things.", NULL, NULL);
    add(&c->subcommands, "aperture", "Show aperture.", script_show_aperture, NULL);
    add(&c->subcommands, "calc_params", "Show calculation parameters.", script_show_calc_params, NULL);
    add(&c->subcommands, "detector", "Show detector.", script_show_detector, args_detector_optional);
    c2 = add(&c->subcommands, "fit", "Show fit results.", script_show_fit, NULL);
    add(&c2->subcommands, "variables", "Show possible fit variables.", script_show_fit_variables, args_show_fit_variables)->examples =
        "show fit variables          # All variables that can be fitted\n"
        "show fit variables *calib*  # Matching a pattern";
    add(&c2->subcommands, "ranges", "Show fit ranges.", script_show_fit_ranges, NULL);
    add(&c2->subcommands, "correlation", "Show fit parameter correlations.", script_show_fit_correlation, NULL);
    add(&c->subcommands, "reaction", "Show reaction.", script_show_reaction, args_reaction_number);
    add(&c->subcommands, "reactions", "Show reactions.", script_show_reactions, NULL);
    c2 = add(&c->subcommands, "sample", "Show sample.", script_show_sample, NULL);
    add(&c2->subcommands, "profile", "Show sample profile.", script_show_sample_profile, NULL);
    add(&c->subcommands, "simulation", "Show simulation.", script_show_simulation, NULL);
    add(&c->subcommands, "members", "Show namespace members (e.g. sim.energy) and their values.", script_show_members, NULL);
    add(&c->subcommands, "user", "Show user defined variables, functions and modules.", script_show_user, NULL);
    add(&c->subcommands, "stopping", "Show stopping (GSTO) assignments.", script_show_stopping, NULL);
    c2 = add(&c->subcommands, "variable", "Show variable.", NULL, NULL);
    script_command_list_add_command(&c2->subcommands, prop_commands(PROP_COMMANDS_SHOW));

    add(&head, "exit", "Exit.", script_exit, NULL);

    c = add(&head, "save", "Save something.", NULL, NULL);
    add(&c->subcommands, "calibrations", "Save detector calibrations.", script_save_calibrations, args_file);
    add(&c->subcommands, "sample", "Save sample.", script_save_sample, args_file);
    add(&c->subcommands, "simulation", "Save simulation.", script_save_simulation, args_file);
    add(&c->subcommands, "spectra", "Save spectra.", script_save_spectra, args_detector_file)->examples =
        "save spectra \"spectra.csv\"    # Spectra of detector 1\n"
        "save spectra 2 \"spectra2.csv\"  # Spectra of detector 2";

    c = add(&head, "test", "Test something.", NULL, NULL);
    add(&c->subcommands, "reference", "Test simulated spectrum against reference spectrum.", script_test_reference, args_test_reference)->examples =
        "test reference [200:1000] 5e-3  # Simulated spectrum in channels 200-1000 matches reference";
    add(&c->subcommands, "roi", "Test if simulated (or experimental) ROI sum is within relative tolerance.", script_test_roi, args_test_roi)->examples =
        "test roi [100:450] 1.92e8 1e-2  # Sum of simulated counts in channels 100-450 is 1.92e8 within 1 %";

    c = add(&head, "add", "Add something.", NULL, NULL);
    c2 = add(&c->subcommands, "detector", "Add a detector.", NULL, NULL);
    add(&c2->subcommands, "default", "Add a detector with default properties.", script_add_detector_default, NULL)->examples =
        "add detector default\n"
        "set detector 2 theta 150deg  # Properties of the new detector";
    c2 = add(&c->subcommands, "fit", "Add something related to fit.", NULL, NULL);
    add(&c2->subcommands, "range", "Add a fit range", script_add_fit_range, args_ranges)->examples =
        "add fit range [200:449] [450:700]  # Channels 200-449 and 450-700\n"
        "add fit range 2 [100:300]          # Channels of detector 2";
    add(&c->subcommands, "reaction", "Add a reaction.", script_add_reaction, reaction_spec)->examples =
        "add reaction RBS 197Au                        # Scattering from 197Au\n"
        "add reaction RBS 16O cs Andersen max 1.769MeV  # Andersen cross section up to 1.769 MeV\n"
        "add reaction ERD 1H                            # Recoils of 1H\n"
        "add reaction FILE \"reaction.r33\"               # Reaction from an R33 file";
    c2 = add(&c->subcommands, "sample", "Add something to the sample.", NULL, NULL);
    add(&c2->subcommands, "layer", "Add layer(s) under the layers of the sample.", script_add_sample_layer, sample_spec)->examples =
        "add sample layer Au 30tfu                # First layer, if there is no sample\n"
        "add sample layer SiO2 2000tfu rough 50tfu  # Under the Au layer, same keys as in \"set sample\"\n"
        "reset sample; do for [i = 1:3] { add sample layer Ni 100tfu Cu 100tfu }  # Ni/Cu multilayer";
    add(&c->subcommands, "reactions", "Add reactions (of some type).", script_add_reactions, reaction_type_optional_spec)->examples =
        "add reactions RBS  # RBS reactions for all isotopes in the sample\n"
        "add reactions ERD  # ERD reactions";

    c = add(&head, "remove", "Remove something.", NULL, NULL);
    add(&c->subcommands, "reaction", "Remove reaction.", script_remove_reaction, args_remove_reaction)->examples =
        "remove reaction 2        # Reaction number 2, see \"show reactions\"\n"
        "remove reaction RBS 16O";

    c = add(&head, "reset", "Reset something (or everything, including user defined variables).", script_reset, NULL);
    c->examples =
        "reset            # Everything, including user defined variables\n"
        "reset reactions  # Only reactions";
    add(&c->subcommands, "detectors", "Reset detectors.", script_reset_detectors, NULL);
    add(&c->subcommands, "experimental", "Reset experimental spectra.", script_reset_experimental, NULL);
    add(&c->subcommands, "reference", "Reset reference spectrum.", script_reset_reference, NULL);
    c2 = add(&c->subcommands, "fit", "Reset fit data.", script_reset_fit, NULL);
    add(&c2->subcommands, "ranges", "Reset fit ranges.", script_reset_fit_ranges, NULL);
    add(&c->subcommands, "reactions", "Reset reactions (and cached screening tables of cross sections).", script_reset_reactions, NULL);
    add(&c->subcommands, "sample", "Reset sample.", script_reset_sample, NULL);
    add(&c->subcommands, "stopping", "Reset stopping assignments.", script_reset_stopping, NULL);

    add(&head, "fit", "Do a fit.", script_fit, args_fit)->examples =
        "fit fluence                 # Fit one variable\n"
        "fit *calib*,fluence,thick1  # Wildcards * and ?, see \"show fit variables\"";

    c = add(&head, "enable", "Set boolean variable to true.", NULL, NULL);
    script_command_list_add_command(&c->subcommands, prop_commands(PROP_COMMANDS_ENABLE));
    c = add(&head, "disable", "Set boolean variable to false.", NULL, NULL);
    script_command_list_add_command(&c->subcommands, prop_commands(PROP_COMMANDS_DISABLE));

    add(&head, "roi", "Show information from a region of interest.", script_roi, args_ranges)->examples =
        "roi [1100:1300]    # Channels 1100-1300 (also 1100 and 1300)\n"
        "roi 2 [100:300]    # Detector 2";
    add(&head, "simulate", "Run a simulation. It needs a sample (\"set sample\"), reactions are added if there are none (\"help reactions\"). \"show simulation\" shows the settings.", script_simulate, NULL);

    c = add(&head, "merge", "Merge something.", NULL, NULL);
    c2 = add(&c->subcommands, "sample", "Merge something sample related.", NULL, NULL);
    add(&c2->subcommands, "elements", "Split materials of the sample to elements and combine the same elements of different layers.", script_merge_sample_elements, NULL)->examples =
        "add sample layer Si 100tfu; add sample layer SiO2 100tfu; merge sample elements  # Si of both layers in one column";
    c = add(&head, "split", "Split something.", NULL, NULL);
    c2 = add(&c->subcommands, "sample", "Split something sample related.", NULL, NULL);
    add(&c2->subcommands, "elements", "Split materials down to their constituent elements.", script_split_sample_elements, NULL);

    add(&head, "cwd", "Display current working directory.", script_cwd, NULL);
    add(&head, "pwd", "Display current working directory.", script_cwd, NULL);
    add(&head, "cd", "Change current working directory.", script_cd, args_file);
    add(&head, "idf2jbs", "Convert IDF file to a JaBS script.", script_idf2jbs, args_file);
    add(&head, "kinematics", "Product energy, channel and cross section of a reaction at each detector, at the beam energy.", script_kinematics, args_kinematics)->examples =
        "kinematics RBS 197Au               # Ion scattered from 197Au\n"
        "kinematics RBS 28Si cs Rutherford  # With Rutherford cross section\n"
        "kinematics ERD 1H                  # 1H recoiled by the ion, forward angles only\n"
        "kinematics RBS- 12C                # Lower energy solution (ion heavier than the target)\n"
        "kinematics FILE \"reaction.r33\"     # Reaction from an R33 file\n"
        "kinematics 1                       # Reaction number 1, see \"show reactions\"";
    (void) args_text;
    return script_commands_sort_all(head);
}

script_command *script_commands_sort_all(script_command *head) {
    if(!head)
        return NULL;
    script_command *stack[SCRIPT_COMMANDS_NESTED_MAX];
    script_command *c;
    head = script_command_list_merge_sort(head);
    stack[0] = head;
    size_t i = 0;
    c = stack[0];
    while(c) {
        if(c->subcommands && i < SCRIPT_COMMANDS_NESTED_MAX) { /* Go deeper, push existing pointer to stack */
            stack[i] = c;
            i++;
            DEBUGVERBOSEMSG("Sorting all commands, level %zu, subcommands of %s", i, c->name);
            c->subcommands = script_command_list_merge_sort(c->subcommands);
            c = c->subcommands;
            continue;
        } else {
            c = c->next; /* Go to next on the same level */
        }
        while(!c) {
            if(i == 0)
                break;
            i--;
            c = stack[i]->next;
        }
    }
    return head;
}


void script_commands_help(char **out, const script_command *commands) {
    size_t len_max = 0;
    for(const script_command *c = commands; c; c = c->next) {
        len_max = JABS_MAX(len_max, strlen(c->name));
    }
    for(const script_command *c = commands; c; c = c->next) {
        asprintf_append(out, " %*s    ", (int)len_max, c->name);
        script_help_wrap(out, len_max + 5, len_max + 5, c->help_text ? c->help_text : "");
    }
}

static void print_tree(const script_command *commands, const char *path) {
    for(const script_command *c = commands; c; c = c->next) {
        char p[256];
        snprintf(p, sizeof(p), "%s%s%s", path, path[0] ? " " : "", c->name);
        if(c->f) {
            char *usage = script_args_usage(c->args);
            jabs_message(MSG_INFO, "%s%s%s\n", p, usage[0] ? " " : "", usage);
            free(usage);
            if(c->help_text) {
                jabs_message(MSG_INFO, "         %s\n", c->help_text);
            }
        }
        print_tree(c->subcommands, p);
    }
}

void script_print_command_tree(const script_command *commands) {
    print_tree(commands, "");
}

script_command_status script_load_script(script_session *s, script_args *a) {
    char **args = malloc(sizeof(char *) * (a->n ? a->n : 1)); /* Not owned */
    size_t n = 0;
    for(size_t i = 0; i < a->n; i++) {
        if(a->v[i].id == ARG_REST && a->v[i].str) {
            args[n++] = a->v[i].str;
        }
    }
    script_exec_status st = script_interp_run_file_args(s->interp, string_arg(a, ARG_FILE), args, n);
    free(args);
    if(st == SCRIPT_EXEC_OK) {
        return SCRIPT_COMMAND_SUCCESS;
    }
    if(st == SCRIPT_EXEC_EXIT) {
        return SCRIPT_COMMAND_EXIT;
    }
    return SCRIPT_COMMAND_NESTED_ERROR;
}

script_command_status script_load_sample(script_session *s, script_args *a) {
    const char *file = string_arg(a, ARG_FILE);
    sample_model *sm = sample_model_from_file(s->fit->jibal, file);
    if(!sm) {
        jabs_message(MSG_INFO, "Sample load from \"%s\" failed.\n", file);
        return SCRIPT_COMMAND_FAILURE;
    }
    if(fit_data_set_sample_model(s->fit, sm)) {
        jabs_message(MSG_WARNING, "Setting sample fails due to sample model sanity check.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_load_experimental(script_session *s, script_args *a) {
    fit_data *fit = s->fit;
    int given;
    size_t i_det = detector_arg(a, &given);
    const char *file = string_arg(a, ARG_FILE);
    if(given) {
        return fit_data_load_exp(fit, i_det, file) ? SCRIPT_COMMAND_FAILURE : SCRIPT_COMMAND_SUCCESS;
    }
    for(i_det = 0; i_det < fit->sim->n_det; i_det++) { /* Load all detectors from same file (with multiple columns). TODO: make a better multicolumn data reader that can do this in one pass. */
        if(fit_data_load_exp(fit, i_det, file)) {
            return SCRIPT_COMMAND_FAILURE;
        }
        const jabs_histogram *h = fit->exp[i_det];
        jabs_message(MSG_VERBOSE, "Detector %zu: experimental spectrum with %zu channels loaded.\n", i_det + 1, h ? h->n : 0);
        calibration_apply_to_histogram(detector_get_calibration(sim_det(fit->sim, i_det), JIBAL_ANY_Z), fit_data_exp(fit, i_det));
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_load_reference(script_session *s, script_args *a) {
    const char *filename = string_arg(a, ARG_FILE);
    jabs_histogram *h = spectrum_read(filename, 0, CHANNELS_MAX_DEFAULT, 1, 1);
    if(!h) {
        jabs_message(MSG_ERROR, "Reading reference spectrum from file \"%s\" was not successful.\n", filename);
        return SCRIPT_COMMAND_FAILURE;
    }
    jabs_message(MSG_VERBOSE, "Reference spectrum from file \"%s\" loaded. %zu channels.\n", filename, h->n);
    jabs_histogram_free(s->fit->ref);
    s->fit->ref = h;
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_load_reaction(script_session *s, script_args *a) {
    const char *filename = string_arg(a, ARG_FILE);
    r33_file *rfile = r33_file_read(filename);
    if(!rfile) {
        jabs_message(MSG_ERROR, "Could not load R33 from file \"%s\".\n", filename);
        return SCRIPT_COMMAND_FAILURE;
    }
    reaction *r = r33_file_to_reaction(s->jibal->isotopes, rfile);
    r33_file_free(rfile);
    if(!r) {
        jabs_message(MSG_ERROR, "Could not convert R33 file to a reaction!\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(r->cs_total) {
        jabs_message(MSG_INFO, "File: %s has a reaction with %s -> %s, product %s, total cross section (assumed isotropic in CM, used at any angle)\n",
                     filename, r->incident->name, r->target->name, r->product->name);
    } else {
        jabs_message(MSG_INFO, "File: %s has a reaction with %s -> %s, product %s, theta %g deg\n",
                     filename, r->incident->name, r->target->name, r->product->name, r->theta / C_DEG);
    }
    if(reaction_modifiers_set(r, a->v, a->n) || sim_reactions_add_reaction(s->fit->sim, r, FALSE)) {
        reaction_free(r);
        jabs_message(MSG_ERROR, "Could not add the reaction.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_load_roughness(script_session *s, script_args *a) {
    sample_model *sm = s->fit->sm;
    if(!sm) {
        jabs_message(MSG_ERROR, "No sample has been set, can't use this command yet.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    size_t n = script_argval_size(script_args_find(a, ARG_NUMBER));
    if(n == 0 || n > sm->n_ranges) {
        jabs_message(MSG_ERROR, "Layer number must be between 1 and %zu (number of ranges in current sample).\n", sm->n_ranges);
        return SCRIPT_COMMAND_FAILURE;
    }
    sample_range *range = &(sm->ranges[n - 1]);
    if(roughness_set_from_file(&range->rough, string_arg(a, ARG_FILE))) {
        jabs_message(MSG_ERROR, "Setting roughness from file failed.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    range->x = thickness_probability_table_areal_density(range->rough.file->tpd); /* Update thickness of layer to correspond the average areal density */
    if(range->rough.file && range->rough.file->tpd) {
        jabs_message(MSG_INFO, "Layer %zu: roughness from file \"%s\", containing %zu data points, loaded.\n", n, range->rough.file->filename, range->rough.file->tpd->n);
        const thick_prob_dist *tpd = range->rough.file->tpd;
        jabs_table *t = jabs_table_new(0);
        jabs_table_column(t, "i", NULL, JABS_ALIGN_RIGHT);
        jabs_table_column(t, "thickness", "tfu", JABS_ALIGN_RIGHT);
        jabs_table_column(t, "weight", "%", JABS_ALIGN_RIGHT);
        for(size_t i = 0; i < tpd->n; i++) {
            jabs_table_cell(t, "%zu", i + 1);
            jabs_table_cell(t, "%.3lf", tpd->p[i].x / C_TFU);
            jabs_table_cell(t, "%.3lf", tpd->p[i].prob * 100.0);
        }
        jabs_table_print(t, MSG_INFO, NULL);
        jabs_table_free(t);
        jabs_message(MSG_INFO, "Average areal density: %g tfu\n", range->x / C_TFU);
    }
    return SCRIPT_COMMAND_SUCCESS;
}

static void reactions_reset(script_session *s) { /* Shared by reset and reset reactions */
    sim_reactions_free(s->fit->sim);
    screening_tables_free(); /* Cached for reactions and cross sections, not in use between commands */
}

script_command_status script_reset_reactions(script_session *s, script_args *a) {
    (void) a;
    reactions_reset(s);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_reset_detectors(script_session *s, script_args *a) {
    (void) a;
    for(size_t i_det = 0; i_det < s->fit->sim->n_det; i_det++) {
        detector_free(sim_det(s->fit->sim, i_det));
    }
    s->fit->sim->n_det = 0;
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_reset_fit(script_session *s, script_args *a) {
    (void) a;
    fit_data_reset(s->fit);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_reset_fit_ranges(script_session *s, script_args *a) {
    (void) a;
    fit_data_fit_ranges_free(s->fit);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_reset_sample(script_session *s, script_args *a) {
    (void) a;
    sample_model_free(s->fit->sm);
    s->fit->sm = NULL;
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_reset_stopping(script_session *s, script_args *a) {
    (void) a;
    jibal_gsto_assign_clear_all(s->fit->jibal->gsto);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_reset_experimental(script_session *s, script_args *a) {
    (void) a;
    fit_data_exp_reset(s->fit);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_reset_reference(script_session *s, script_args *a) {
    (void) a;
    jabs_histogram_free(s->fit->ref);
    s->fit->ref = NULL;
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_reset(script_session *s, script_args *a) { /* a can be NULL */
    (void) a;
    if(!s || !s->fit) {
        return SCRIPT_COMMAND_FAILURE;
    }
    fit_data *fit = s->fit;
    reactions_reset(s);
    fit_data_exp_reset(fit);
    jabs_histogram_free(fit->ref);
    fit->ref = NULL;
    sample_model_free(fit->sm);
    fit->sm = NULL;
    sim_free(fit->sim);
    fit_data_free(s->fit);
    s->fit = fit_data_new(s->jibal, sim_init(s->jibal));
    if(!s->fit) {
        jabs_message(MSG_ERROR, "Reset fails due to an allocation issue. This should not happen.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    jibal_gsto_assign_clear_all(s->jibal->gsto);
    if(s->interp) {
        script_interp_vars_clear(s->interp);
        script_interp_set_args(s->interp, NULL, 0);
        size_t n_files = script_interp_files_close(s->interp);
        if(n_files) {
            jabs_message(MSG_INFO, "Closed %zu open file%s.\n", n_files, n_files == 1 ? "" : "s");
        }
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_sample(script_session *s, script_args *a) {
    (void) a;
    fit_data *fit = s->fit;
    if(!fit->sm) {
        jabs_message(MSG_WARNING, "No sample has been set.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    jabs_message(MSG_INFO, "Sample model (use \"save sample\" to save):\n");
    if(sample_model_print(NULL, fit->sm, JABS_TABLE_FORMAT_TEXT, MSG_INFO)) {
        return SCRIPT_COMMAND_FAILURE;
    }
    if(fit->sm->type == SAMPLE_MODEL_LAYERED) {
        jabs_message(MSG_INFO, "\nLayers:\n");
        sample *sample = sample_from_sample_model(fit->sm);
        sample_print_thicknesses(NULL, sample, MSG_INFO);
        sample_free(sample);
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_sample_profile(script_session *s, script_args *a) {
    (void) a;
    if(!s->fit->sm) {
        jabs_message(MSG_WARNING, "No sample has been set.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    sample *sample = sample_from_sample_model(s->fit->sm);
    sample_print(sample, FALSE, MSG_INFO);
    sample_free(sample);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_simulation(script_session *s, script_args *a) {
    (void) a;
    sim_print(s->fit->sim, MSG_INFO);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_stopping(script_session *s, script_args *a) {
    (void) a;
    jibal_gsto *gsto = s->jibal->gsto;
    int n = 0;
    jabs_message(MSG_INFO, "List of assigned stopping and straggling files:\n");
    for(int Z1 = 1; Z1 <= gsto->Z1_max; Z1++) {
        for(int Z2 = 1; Z2 <= gsto->Z2_max; Z2++) {
            gsto_file_t *file_sto = jibal_gsto_get_assigned_file(gsto, GSTO_STO_ELE, Z1, Z2);
            gsto_file_t *file_stg = jibal_gsto_get_assigned_file(gsto, GSTO_STO_STRAGG, Z1, Z2);
            if(!file_sto && !file_stg) {
                continue; /* Nothing to do, nothing assigned */
            }
            jabs_message(MSG_INFO, "  Z1=%i (%s), Z2=%i (%s): ", Z1, jibal_element_name(gsto->elements, Z1), Z2,
                         jibal_element_name(gsto->elements, Z2));
            if(file_sto) {
                jabs_message(MSG_INFO, "Stopping file %s.", file_sto->name);
                n++;
            }
            if(file_stg) {
                jabs_message(MSG_INFO, "%sStraggling file %s.", file_sto ? " " : "", file_stg->name);
                n++;
            }
            jabs_message(MSG_INFO, "\n");
        }
    }
    jabs_message(MSG_INFO, "Total of %i assignments.\n", n);
    return SCRIPT_COMMAND_SUCCESS;
}


script_command_status script_show_fit(script_session *s, script_args *a) {
    (void) a;
    if(!s->fit->fit_params || s->fit->fit_params->n_active == 0) {
        jabs_message(MSG_INFO, "No fit results to show.\n");
    } else {
        fit_params_print_final(s->fit->fit_params);
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_fit_variables(script_session *s, script_args *a) {
    fit_params *p_all = fit_params_all(s->fit);
    fit_params_print(p_all, FALSE, string_arg(a, ARG_TEXT), MSG_INFO);
    fit_params_free(p_all);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_fit_ranges(script_session *s, script_args *a) {
    (void) a;
    fit_data_print(s->fit, MSG_INFO);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_fit_correlation(script_session *s, script_args *a) {
    (void) a;
    const char *changed;
    fit_params *p = fit_params_last(s->fit, &changed);
    if(!p) {
        if(changed) {
            jabs_message(MSG_ERROR, "Fit variable %s has changed after the last fit.\n", changed);
        } else {
            jabs_message(MSG_ERROR, "No correlation coefficients to show. Maybe do a fit first?\n");
        }
        return SCRIPT_COMMAND_FAILURE;
    }
    gsl_matrix *cov = fit_covariance_matrix(s->fit, p);
    fit_correlation_print(cov, MSG_INFO);
    gsl_matrix_free(cov);
    fit_params_free(p);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_aperture(script_session *s, script_args *a) {
    (void) a;
    char *aperture_str = aperture_to_string(s->fit->sim->beam_aperture);
    jabs_message(MSG_INFO, "aperture %s\n", aperture_str);
    free(aperture_str);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_calc_params(script_session *s, script_args *a) {
    (void) a;
    sim_calc_params_print(s->fit->sim->params, MSG_INFO);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_detector(script_session *s, script_args *a) {
    fit_data *fit = s->fit;
    int given;
    size_t i_det = detector_arg(a, &given);
    if(fit->sim->n_det == 0) {
        jabs_message(MSG_INFO, "No detectors have been defined.\n");
    } else if(given || fit->sim->n_det == 1) { /* Show information on particular detector if a number was given or if we only have one detector. */
        if(detector_print(s->jibal, sim_det(fit->sim, i_det))) {
            jabs_message(MSG_ERROR, "No detectors set or other error.\n");
        }
    } else {
        jabs_table *t = jabs_table_new(0);
        jabs_table_column(t, "#", NULL, JABS_ALIGN_RIGHT);
        jabs_table_column(t, "name", NULL, JABS_ALIGN_LEFT);
        jabs_table_column(t, "col", NULL, JABS_ALIGN_RIGHT);
        jabs_table_column(t, "theta", "deg", JABS_ALIGN_RIGHT);
        jabs_table_column(t, "phi", "deg", JABS_ALIGN_RIGHT);
        jabs_table_column(t, "solid", "msr", JABS_ALIGN_RIGHT);
        jabs_table_column(t, "type", NULL, JABS_ALIGN_LEFT);
        jabs_table_column(t, "resolution", NULL, JABS_ALIGN_RIGHT);
        jabs_table_column(t, "calibration", NULL, JABS_ALIGN_LEFT);
        for(size_t i = 0; i < fit->sim->n_det; i++) {
            detector *det = sim_det(fit->sim, i);
            if(!det) {
                continue;
            }
            char *calib_str = calibration_to_string(det->calibration);
            char *reso_str = detector_resolution_to_string(det, JIBAL_ANY_Z);
            jabs_table_cell(t, "%zu", i + 1);
            jabs_table_cell(t, "%s", det->name ? det->name : "");
            jabs_table_cell(t, "%zu", det->column);
            jabs_table_cell(t, "%.1lf", det->theta / C_DEG);
            jabs_table_cell(t, "%.1lf", det->phi / C_DEG);
            jabs_table_cell(t, "%.3lf", det->solid / C_MSR);
            jabs_table_cell(t, "%s", detector_type_name(det));
            jabs_table_cell(t, "%s", reso_str ? reso_str : "");
            jabs_table_cell(t, "%s", calib_str ? calib_str : "");
            free(calib_str);
            free(reso_str);
        }
        jabs_table_print(t, MSG_INFO, NULL);
        jabs_table_free(t);
        jabs_message(MSG_INFO, "Use 'show detector <number>' to get more information on a particular detector or 'reset detectors' to remove all of them.\n");
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_show_reaction(script_session *s, script_args *a) {
    fit_data *fit = s->fit;
    size_t i_reaction = script_argval_size(script_args_find(a, ARG_NUMBER));
    if(i_reaction == 0 || i_reaction > fit->sim->n_reactions) {
        jabs_message(MSG_ERROR, "Reaction number must be between 1 and %zu (number of reactions).\n", fit->sim->n_reactions);
        return SCRIPT_COMMAND_FAILURE;
    }
    const reaction *r = fit->sim->reactions[i_reaction - 1];
    jabs_message(MSG_INFO, "Reaction %zu:\n", i_reaction);
    jabs_message(MSG_INFO, "Name: %s\n", r->name);
    jabs_message(MSG_INFO, "Type: %s\n", reaction_type_to_string(r->type));
    if(r->filename) {
        jabs_message(MSG_INFO, "Filename: %s\n", r->filename);
    }
    if(r->incident) {
        jabs_message(MSG_INFO, "Incident: %s (Z = %i, A = %i, mass = %g u)\n", r->incident->name, r->incident->Z, r->incident->A, r->incident->mass / C_U);
    }
    if(r->target) {
        jabs_message(MSG_INFO, "Target: %s (Z = %i, A = %i, mass = %g u)\n", r->target->name, r->target->Z, r->target->A, r->target->mass / C_U);
    }
    if(r->product) {
        jabs_message(MSG_INFO, "Product: %s (Z = %i, A = %i, mass = %g u)\n", r->product->name, r->product->Z, r->product->A, r->product->mass / C_U);
    }
    if(r->residual) {
        jabs_message(MSG_INFO, "Residual: %s (Z = %i, A = %i, mass = %g u)\n", r->residual->name, r->residual->Z, r->residual->A, r->residual->mass / C_U);
    }
    jabs_message(MSG_INFO, "Q-value: %g MeV\n", r->Q / C_MEV);
    if(r->incident && r->target && r->product && r->residual) {
        jabs_message(MSG_INFO, "Q-value (from masses): %g MeV\n", (r->incident->mass + r->target->mass - r->product->mass - r->residual->mass) * C_C2 / C_MEV);
    }
    jabs_message(MSG_INFO, "Theta = %g deg (zero for arbitrary, will be calculated based on detector theta)\n", r->theta / C_DEG);
    jabs_message(MSG_INFO, "E_min = %g MeV\n", r->E_min / C_MEV);
    jabs_message(MSG_INFO, "E_max = %g MeV\n", r->E_max / C_MEV);
    jabs_message(MSG_INFO, "Yield correction factor: %g\n", r->yield);
    if(r->type == REACTION_FILE && r->cs_table) {
        jabs_message(MSG_INFO, "Cross section table%s:\n", r->cs_total ? " (total cross section, E_product at 0 deg)" : "");
        jabs_message(MSG_INFO, "           E    E_product              sigma\n");
        jabs_message(MSG_INFO, "         MeV          MeV              %s\n", r->cs_total ? "   mb" : "mb/sr");
        for(size_t i = 0; i < r->n_cs_table; i++) {
            const reaction_point *rp = &r->cs_table[i];
            double E_product = reaction_product_energy(r, r->theta, rp->E);
            jabs_message(MSG_INFO, "%12.6lf %12.6lf %18.6lf\n", rp->E/C_MEV, E_product/C_MEV, rp->sigma/C_MB_SR);
        }
    }
    return SCRIPT_COMMAND_SUCCESS;
}


script_command_status script_show_reactions(script_session *s, script_args *a) {
    (void) a;
    if(s->fit->sim->n_reactions == 0) {
        jabs_message(MSG_INFO, "No reactions.\n");
    }
    reactions_print(s->fit->sim->reactions, s->fit->sim->n_reactions);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_set_ion(script_session *s, script_args *a) {
    const jibal_isotope *isotope = script_argval_isotope(script_args_find(a, ARG_ISOTOPE));
    if(s->fit->sim->beam_isotope != isotope) {
        s->fit->sim->beam_isotope = isotope;
        if(s->fit->sim->n_reactions > 0) {
            jabs_message(MSG_WARNING, "Reactions were reset automatically, since the ion was changed.\n");
            sim_reactions_free(s->fit->sim);
        }
    }
    return SCRIPT_COMMAND_SUCCESS;
}

static script_command_status set_channeling(script_session *s, double value, int slope) {
    sample_model *sm = s->fit->sm;
    if(!sm || sm->n_ranges == 0) {
        jabs_message(MSG_ERROR, "Sample needs to be set first.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(slope) {
        sm->ranges[sm->n_ranges - 1].yield_slope = value;
    } else {
        sm->ranges[sm->n_ranges - 1].yield = value;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_set_channeling_yield(script_session *s, script_args *a) {
    return set_channeling(s, double_arg(a, ARG_VALUE), FALSE);
}

script_command_status script_set_channeling_slope(script_session *s, script_args *a) {
    return set_channeling(s, double_arg(a, ARG_VALUE), TRUE);
}

script_command_status script_set_aperture(script_session *s, script_args *a) {
    simulation *sim = s->fit->sim;
    if(a->n == 0) {
        char *text = NULL;
        script_args_help(&text, a->cmd, "set aperture");
        jabs_message(MSG_INFO, "%s", text);
        free(text);
        return SCRIPT_COMMAND_FAILURE;
    }
    sim->beam_aperture = aperture_set_from_argvals(sim->beam_aperture, a->v, a->n);
    return sim->beam_aperture ? SCRIPT_COMMAND_SUCCESS : SCRIPT_COMMAND_FAILURE;
}

script_command_status script_set_detector(script_session *s, script_args *a) {
    detector *det = sim_det(s->fit->sim, detector_arg(a, NULL));
    if(!det) {
        jabs_message(MSG_ERROR, "No detector(s)\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    size_t start = values_after(a, ARG_DETECTOR);
    if(detector_set_from_argvals(s->jibal, det, a->v + start, a->n - start)) {
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_set_sample(script_session *s, script_args *a) {
    sample_model *sm_new = sample_model_from_argvals(s->fit->jibal, a->v, a->n);
    if(!sm_new) {
        jabs_message(MSG_WARNING, "Setting sample fails.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(fit_data_set_sample_model(s->fit, sm_new)) {
        jabs_message(MSG_WARNING, "Setting sample fails due to sample model sanity check.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(s->fit->sim->n_reactions > 0) {
        jabs_message(MSG_WARNING, "Reactions were reset automatically, since the sample was changed.\n");
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_add_sample_layer(script_session *s, script_args *a) {
    sample_model *sm_layers = sample_model_from_argvals(s->fit->jibal, a->v, a->n);
    if(!sm_layers) {
        jabs_message(MSG_ERROR, "Adding a layer fails.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    sample_model *sm_new = sm_layers;
    if(s->fit->sm) {
        sm_new = sample_model_append(s->fit->sm, sm_layers);
        sample_model_free(sm_layers);
        if(!sm_new) {
            jabs_message(MSG_ERROR, "Layers can be added only to a sample made of layers (not point-by-point).\n");
            return SCRIPT_COMMAND_FAILURE;
        }
    }
    if(fit_data_set_sample_model(s->fit, sm_new)) {
        jabs_message(MSG_ERROR, "Adding a layer fails due to sample model sanity check.\n");
        sample_model_free(sm_new);
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_set_stopping(script_session *s, script_args *a) {
    jibal_gsto *gsto = s->jibal->gsto;
    const char *name = string_arg(a, ARG_TEXT);
    gsto_file_t *file = NULL;
    for(size_t i_file = 0; i_file < gsto->n_files; i_file++) {
        if(strcmp(gsto->files[i_file].name, name) == 0) {
            file = &(gsto->files[i_file]);
            break;
        }
    }
    if(!file) {
        jabs_message(MSG_ERROR, "Error: \"%s\" is not a file recognized by GSTO.\n", name);
        if(gsto->n_files) {
            jabs_message(MSG_INFO, "List of files:");
            for(size_t i_file = 0; i_file < gsto->n_files; i_file++) {
                jabs_message(MSG_INFO, " %s", gsto->files[i_file].name);
            }
            jabs_message(MSG_INFO, "\n");
        } else {
            jabs_message(MSG_INFO, "There are no GSTO files, they should be listed in this file: \"%s\"\n", s->jibal->config->files_file);
        }
        return SCRIPT_COMMAND_FAILURE;
    }
    int Z1 = script_argval_int(script_args_find(a, ARG_Z1));
    for(size_t i = 0; i < a->n; i++) {
        if(a->v[i].id != ARG_Z2) {
            continue;
        }
        int Z2 = script_argval_int(&a->v[i]);
        if(!jibal_gsto_assign(gsto, Z1, Z2, file)) {
            jabs_message(MSG_ERROR, "Could not assign stopping for Z1 = %i in Z2 = %i to file \"%s\".\n", Z1, Z2, file->name);
            return SCRIPT_COMMAND_FAILURE;
        }
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_set_verbosity(script_session *s, script_args *a) {
    (void) s;
    size_t level = script_argval_size(script_args_find(a, ARG_VALUE));
    if(level > MSG_ERROR) {
        jabs_message(MSG_ERROR, "The verbosity level %zu is too high, maximum is %i.\n", level, MSG_ERROR);
        return SCRIPT_COMMAND_FAILURE;
    }
    jabs_message_verbosity = level;
    jabs_message(MSG_INFO, "Verbosity level set to \"%s\".\n", jabs_message_level_str(jabs_message_verbosity));
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_test_reference(script_session *s, script_args *a) {
    const fit_data *fit = s->fit;
    size_t i_det = detector_arg(a, NULL);
    if(!fit->ref) {
        jabs_message(MSG_ERROR, "No reference spectrum loaded. Use 'load reference' to do so.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    const jabs_histogram *sim = fit_data_histo_sum(fit, i_det);
    if(!sim) {
        jabs_message(MSG_ERROR, "No simulation.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    roi r = {.i_det = i_det};
    script_argval_range(script_args_find(a, ARG_RANGE), &r.low, &r.high);
    double tolerance = double_arg(a, ARG_TOLERANCE);
    double error;
    if(jabs_histogram_compare(sim, fit->ref, r.low, r.high, &error)) { /* Failed, test fails */
        jabs_message(MSG_ERROR, "Test of detector %zu from %zu to %zu failed. Is range valid?\n", r.i_det + 1, r.low, r.high);
        return SCRIPT_COMMAND_FAILURE;
    }
    jabs_message(MSG_INFO, "Test of simulated spectrum to reference from %zu to %zu. Error %e.\n", r.low, r.high, error);
    if(error > tolerance) {
        jabs_message(MSG_ERROR, "Test failed.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    jabs_message(MSG_INFO, "Test passed.\n");
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_test_roi(script_session *s, script_args *a) {
    const fit_data *fit = s->fit;
    size_t i_det = detector_arg(a, NULL);
    roi r = {.i_det = i_det};
    script_argval_range(script_args_find(a, ARG_RANGE), &r.low, &r.high);
    double sum_ref = double_arg(a, ARG_SUM), tolerance = double_arg(a, ARG_TOLERANCE);
    jabs_histogram *h = script_args_has(a, ARG_EXP) ? fit_data_exp(fit, i_det) : fit_data_histo_sum(fit, i_det);
    if(!h) {
        jabs_message(MSG_ERROR, "No histogram.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    double sum = jabs_histogram_roi(h, r.low, r.high);
    double rel_err = fabs(1.0 - sum / sum_ref);
    jabs_message(MSG_INFO, "Test of ROI from %zu to %zu. Sum %.10g. Relative error %e.\n", r.low, r.high, sum, rel_err);
    if(rel_err < tolerance) {
        jabs_message(MSG_INFO, "Test passed.\n");
        return SCRIPT_COMMAND_SUCCESS;
    }
    jabs_message(MSG_ERROR, "Test failed.\n");
    return SCRIPT_COMMAND_FAILURE;
}

script_command_status script_split_sample_elements(script_session *s, script_args *a) {
    (void) a;
    sample_model *sm = s->fit->sm;
    s->fit->sm = sample_model_split_elements(sm);
    sample_model_free(sm);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_merge_sample_elements(script_session *s, script_args *a) {
    (void) a;
    if(!s->fit->sm) {
        jabs_message(MSG_ERROR, "No sample.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    sample_model *split = sample_model_split_elements(s->fit->sm);
    sample_model *sm = sample_model_merge_materials(split);
    sample_model_free(split);
    sample_model_free(s->fit->sm);
    s->fit->sm = sm;
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_add_reaction(script_session *s, script_args *a) {
    fit_data *fit = s->fit;
    reaction *r = sim_reaction_make_from_argvals(fit->jibal, fit->sim, a->v, a->n);
    if(!r) {
        jabs_message(MSG_ERROR, "Could not make a reaction based on given description.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    if(sim_reactions_add_reaction(fit->sim, r, FALSE)) {
        return SCRIPT_COMMAND_FAILURE;
    }
    if(!fit->sm) {
        jabs_message(MSG_WARNING, "No sample has been set. Setting sample will reset reactions.\n");
        return SCRIPT_COMMAND_SUCCESS;
    }
    sample *sample = sample_from_sample_model(fit->sm);
    if(!sample_has_isotope(sample, r->target)) {
        jabs_message(MSG_WARNING, "Target isotope %s does not exist in sample. Setting sample will reset reactions.\n", r->target->name);
    }
    sample_free(sample);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_add_reactions(script_session *s, script_args *a) {
    fit_data *fit = s->fit;
    if(!fit->sm) {
        jabs_message(MSG_ERROR, "Cannot add reactions before sample has been set (I need to know which reactions to add!).\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    reaction_type type = reaction_type_from_argvals(a->v, a->n, NULL);
    if(type != REACTION_NONE) {
        sim_reactions_add_auto(fit->sim, fit->sm, type, sim_cs(fit->sim, type), FALSE);
        return SCRIPT_COMMAND_SUCCESS;
    }
    if(fit->sim->rbs) {
        sim_reactions_add_auto(fit->sim, fit->sm, REACTION_RBS, sim_cs(fit->sim, REACTION_RBS), FALSE); /* TODO: loop over all detectors and add reactions that are possible (one reaction for all detectors) */
        sim_reactions_add_auto(fit->sim, fit->sm, REACTION_RBS_ALT, sim_cs(fit->sim, REACTION_RBS_ALT), FALSE);
    }
    if(sim_do_we_need_erd(fit->sim)) {
        sim_reactions_add_auto(fit->sim, fit->sm, REACTION_ERD, sim_cs(fit->sim, REACTION_ERD), FALSE);
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_add_detector_default(script_session *s, script_args *a) {
    (void) a;
    return fit_data_add_det(s->fit, detector_default(NULL)) ? SCRIPT_COMMAND_FAILURE : SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_add_fit_range(script_session *s, script_args *a) {
    size_t i_det = detector_arg(a, NULL);
    for(size_t i = 0; i < a->n; i++) {
        if(a->v[i].id != ARG_RANGE) {
            continue;
        }
        roi r = {.i_det = i_det};
        script_argval_range(&a->v[i], &r.low, &r.high);
        if(fit_data_fit_range_add(s->fit, &r)) {
            jabs_message(MSG_ERROR, "Could not add range [%zu:%zu] for some reason.\n", r.low, r.high);
            return SCRIPT_COMMAND_FAILURE;
        }
    }
    return SCRIPT_COMMAND_SUCCESS;
}

static const script_command *command_path(const script_command *commands, const char * const *words, size_t n, size_t *n_used) { /* E.g. "set detector" */
    const script_command *c = NULL;
    *n_used = 0;
    for(size_t i = 0; i < n && commands; i++) {
        const script_command *found = script_command_find(commands, words[i]);
        if(!found) {
            break;
        }
        c = found;
        commands = c->subcommands;
        (*n_used)++;
    }
    return c;
}

static const struct syntax_section {
    const char *name;
    const char *title;
    const char *text; /* Lines starting with a space are as written, other lines are wrapped */
} syntax_sections[] = {
        {"statements", "Statements, comments and commands",
             "Statements are separated by newlines or \";\". A line ending with \"\\\" continues on the next line. Comments start with \"#\" (outside strings).\n"
             "\n"
             "  set energy 2MeV                  Command and arguments separated by spaces, commands can be short.\n"
             "  set energy (E*1.1)               Arguments can be expressions in parentheses, or variables.\n"
             "  load exp \"data file.dat\"         File names are strings, a variable in parentheses: load exp (f).\n"
             "  print \"E = \", E                  Values separated by spaces, quantities in a suitable unit.\n"
             "\n"
             "Scripts are checked before they run, \"jabs --check script.jbs\" only checks. \"help syntax all\" shows all sections, docs/syntax.md (in the source code) has details.\n"},
        {"variables", "Variables and values",
             "  E = 2 MeV                        Numbers with units are quantities. Units combine (keV/ns).\n"
             "  m = 0xFF                         Hexadecimal integer (255), no unit, at most 2**53 - 1.\n"
             "  t = \"30 tfu\"                     Strings are converted to quantities when needed (t*2 is 60 tfu).\n"
             "  print E/1keV, value(E, \"keV\")    Both give 2000. Dimensions are checked (1 keV + 1 m is an error).\n"
             "  E += 100keV                      E = E + 100keV, also -= *= /= %= and .= (strings and lists).\n"
             "  i++, i--                         Adds or subtracts 1 (integers). In an expression the value is i\n"
             "                                   before the change, as in C: print i++, while(i++ < 3).\n"
             "  undefine E                       Removes a variable (or a function, or a module).\n"
             "  local x = 1, local x, y          Variables of the block (loop, if, function, file) to its end.\n"
             "\n"
             "Local variables hide others with the same name. Functions called in the block do not see them.\n"},
        {"strings", "Strings",
             "  s = \"a\\tb\\n\"                     Double quotes: escapes \\n (newline), \\t, \\r, \\\\ and \\\".\n"
             "  f = 'C:\\data\\a.dat'              Single quotes: as written, '' is a quote ('it''s').\n"
             "  s . \"x\", s[2:3]                  Joins strings, substring (the first character is 1).\n"
             "  s eq \"a\", s ne \"a\"               Compares strings.\n"
             "\n"
             "String functions: strlen substr strstrt words word trim split join sprintf number, see \"help functions\".\n"},
        {"operators", "Operators and constants",
             "  + - * / % **                     Arithmetic, ** is power.\n"
             "  == != < <= > >=                  Comparisons, of quantities with dimensions.\n"
             "  && || !                          Logic, true and false are constants.\n"
             "  c ? a : b                        a if c is true, else b.\n"
             "  .                                Joins strings or lists.\n"
             "  const.pi, const.e, const.c       Physical constants (SI), e.g. value(2MV*const.e, \"MeV\").\n"
             "\n"
             "Bitwise operations are functions (bits_and, bits_or, bits_xor, bits_shift). \"show members\" lists the constants, \"help functions\" the functions.\n"},
        {"lists", "Lists",
             "  th = [150deg, 160deg, 170deg]    Elements are numbers, strings, lists or records. [] is empty.\n"
             "  th[1], th[2:3], th[2:*]          Element (the first is 1) and slices (lists).\n"
             "  th[2] = 165deg                   Changes an element, also nested (r[2][1] = 5).\n"
             "  th = append(th, 175deg)          Adds elements at the end. \".\" joins two lists: th . [175deg].\n"
             "  do for [t in th] { ... }         Loops over the elements, with their units.\n"
             "\n"
             "Lists are values: a copy does not change when the original does. == and != compare lists, other operators are errors. Commands take elements, not lists (set det theta th[1]). List functions: len append range sum mean min max find split join.\n"},
        {"records", "Records",
             "  p = {name: \"Au\", E: 2MeV}        Fields with names, values of any type.\n"
             "  p.E, p.E = 3MeV, p.th[1]         Reads and changes fields. Only existing fields can be assigned.\n"
             "  fields(p)                        A list of the field names.\n"
             "\n"
             "Records are values like lists. == and != compare all fields. Commands take fields, not records (set energy p.E).\n"},
        {"functions", "User functions",
             "  sq(x) = x*x                      An expression, evaluated at each call.\n"
             "  OSi() = sample.layer[2].conc[\"O\"]/sample.layer[2].conc[\"Si\"]\n"
             "  function scan(t1, t2) = {        Statements: commands, flow control, local variables.\n"
             "      do for [th = t1:t2:5] { set det theta th*1deg; simulate }\n"
             "      return fit.chisq             Value of the call. \"return\" alone or the end: no value.\n"
             "  }\n"
             "  scan(150, 170)                   A call as a statement, its value (if any) is not used.\n"
             "  global n                         In a function: n is the global variable.\n"
             "\n"
             "Calls are f(x), with no space before \"(\". Variables assigned in a function are local unless declared global. A name is either a variable or a function, not both. \"show user\" lists the functions.\n"},
        {"flow", "Flow control",
             "  if (x > 1) { ... } else { ... }\n"
             "  while (n < 5) { ...; n++ }\n"
             "  do for [th = 150:170:5] { set det theta th*1deg; simulate }\n"
             "  do for [f in \"a.dat b.dat\"] { load exp (f); fit fluence }\n"
             "  break, continue                  In loops.\n"
             "  eval \"set energy 2MeV\"           Runs a string as a script. In a function it runs in the function:\n"
             "                                   it sees parameters and locals, new variables are locals.\n"
             "  exit, exit error \"message\"       Stops the script, with an error if \"error\" is given.\n"
             "  again:                           A jump target (a name and \":\" on its own line).\n"
             "  jump again                       Continues after the target.\n"
             "\n"
             "Jumps can leave blocks and loops, not enter a block or leave a function.\n"},
        {"modules", "Modules",
             "  import foo                       Runs foo.jbs once (checked first, like load script), its\n"
             "                                   variables and functions are then foo.x and foo.f(x).\n"
             "  import \"dir/foo.jbs\"             Imports a file, also as foo.\n"
             "  foo.file, foo.module             File of the module (full path) and its information (a record).\n"
             "  module {version: \"1.0\"}          Declaration, the first statement of a module file.\n"
             "  private x = 1, private x, y      Variables and functions only for the module, not foo.x elsewhere.\n"
             "  private function f(x) = { ... }  Also private f(x) = ...\n"
             "\n"
             "A module sees only its own variables and functions, and only it changes them. Modules are looked for in the directory of the importing script, the current directory and ~/.jabs/modules (on Windows %APPDATA%\\jabs\\modules). See docs/modules.md.\n"},
        {"scripts", "Script arguments and tests",
             "  load script \"fit.jbs\" a.dat 165deg\n"
             "                                   Runs a script with arguments.\n"
             "  jabs fit.jbs -- a.dat 165deg     The same from the command line.\n"
             "  f = arg()                        Takes the next argument (a string, a number when needed).\n"
             "  th = arg(\"165deg\")               The default, if no arguments are left. nargs(): number left.\n"
             "  assert(n == 3)                   Error \"assertion failed: n == 3\" if the condition is false.\n"
             "  assert(x > 0, \"x is \" . x)       The message is added to the error.\n"
             "\n"
             "Each script has its own arguments. jabs -e 'th = 165deg' fit.jbs runs statements before the scripts.\n"},
        {"files", "Files",
             "  f = fopen(\"out.csv\", \"w\")        Opens a file for writing (\"a\" appends), f is a handle.\n"
             "  fprint(f, th, E)                 Writes like print: values separated by spaces and a newline.\n"
             "  fprintf(f, \"%g,%g\\n\", th, E)     Formatted like sprintf(): no newline unless \"\\n\" is given.\n"
             "  fclose(f)                        Closes the file (also closed by \"reset\" and when JaBS exits).\n"
             "  f = fopen(\"a.gz\", \"wb\")          Binary (\"ab\" appends), fwrite(f, [31, 139]) writes bytes.\n"
             "  l = readlines(\"a.dat\")           Lines of a file, a list of strings. string_bytes(s): bytes of s.\n"
             "\n"
             "File functions can not be used in err() or result().\n"},
        {"values", "Simulation, fit, detectors and sample as values",
             "  sim.energy                       Simulation settings (\"show members\" lists all).\n"
             "  det[1].theta, det[\"name\"].theta  Detectors, by number or name.\n"
             "  fitvar.thick1, fitvar.thick1.err Fit variables (\"show fit variables\"), errors of the last fit.\n"
             "  fit.chisq, fit.vars              Fit results, variables of the last fit (separated by spaces).\n"
             "  fit.covar[a][b], fit.corr[a][b]  Covariance, correlation (a, b: e.g. \"thick1\" or 2 in fit.vars).\n"
             "  sample.layer[1].thickness        Sample: also n_layers, layer[i].conc[\"Si\"], layer[i].areal[\"Si\"].\n"
             "  sample.areal[\"Au\"]               Sum of layers, also for depth profiles.\n"
             "  script.file, script.line         Where the expression is (also script.function).\n"
             "  result(OSi(), \"%\")               Value and uncertainty from the last fit, e.g. \"32.62 +/- 0.24 %\".\n"
             "  err(sample.areal[\"Au\"])          Uncertainty from the last fit.\n"
             "\n"
             "Give err() and result() an expression or a function, not a variable: a variable is a constant. See \"help err\" and \"help result\".\n"},
        {"spectra", "Spectra",
             "  s = spectrum(\"exp\")              A list of records {channel, energy, counts}: \"exp\", \"sim\",\n"
             "                                   \"ref\", a reaction (\"RBS 197Au\") or its number (\"1\").\n"
             "  s = spectrum(\"sim\", 2)           Of detector 2.\n"
             "  do for [c in s] {t += c.counts}  Elements are records.\n"
             "  l = spectra()                    List of {name, reaction, ds, data}, data as from spectrum().\n"
             "  counts(500, 600, \"exp\")          Sum of counts between channels or energies.\n"
             "\n"
             "Energies come from the calibration (of the product, for reaction spectra). See also channel(), energy() and spectrum_set().\n"},
        {NULL, NULL, NULL}
};

static const struct help_topic topics[] = {
            {"help", "Help on commands (help set detector), their keys (help set detector theta), functions (help sin)\nand these topics:\n"},
            {"reactions", "RBS and ERD reactions are added automatically if there are none when a simulation or a fit starts.\nSee \"help add reaction\", \"help add reactions\", \"help show reactions\" and \"help kinematics\".\ndocs/reactions.md (in the source code) has details."},
            {"sample", "The sample is layers (\"set sample\", \"add sample layer\") or a depth profile from a file\n(\"load sample\"), \"show sample\" shows it. docs/sample.md (in the source code) has details."},
            {"functions", NULL}, /* List of functions, also help <function> */
            {"syntax", NULL}, /* Sections in syntax_sections */
            {NULL, NULL}
};

const char *script_help_topic_name(size_t i) {
    return i < sizeof(topics) / sizeof(topics[0]) ? topics[i].name : NULL;
}

static void help_text(char **out, const script_session *s, const char * const *words, size_t n);

static char *sentence_first(const char *text) { /* Not cut at "e.g. 30deg". Caller frees. */
    const char *end = text;
    while((end = strstr(end, ". ")) && !isupper((unsigned char)end[2])) {
        end++;
    }
    return strndup(text, end ? (size_t)(end - text) : strlen(text));
}

static size_t statement_start(const char *text, size_t cursor) { /* After the last newline, ";" or "{" before cursor outside strings */
    size_t line = cursor;
    while(line > 0 && text[line - 1] != '\n') {
        line--;
    }
    size_t start = line;
    char quote = 0;
    for(size_t i = line; i < cursor; i++) {
        if(quote) {
            if(text[i] == '\\' && quote == '"' && i + 1 < cursor) {
                i++;
            } else if(text[i] == quote) {
                quote = 0;
            }
        } else if(text[i] == '"' || text[i] == '\'') {
            quote = text[i];
        } else if(text[i] == ';' || text[i] == '{' || text[i] == '}') {
            start = i + 1;
        } else if(text[i] == '#') {
            break;
        }
    }
    return start;
}

size_t script_help_words_at(const script_session *s, const char *text, size_t len, size_t cursor, char ***words) {
    *words = NULL;
    if(cursor > len) {
        cursor = len;
    }
    size_t a = cursor, b = cursor; /* Word at cursor */
    while(a > 0 && script_is_ident_char(text[a - 1])) {
        a--;
    }
    while(b < len && script_is_ident_char(text[b])) {
        b++;
    }
    size_t n = 0;
    *words = calloc(SCRIPT_HELP_WORDS_MAX, sizeof(char *));
    if(b > a && b < len && text[b] == '(') { /* Call */
        char *name = strndup(text + a, b - a);
        script_function_info *funcs;
        size_t n_funcs = script_interp_functions(s->interp, &funcs);
        for(size_t i = 0; i < n_funcs && !n; i++) {
            if(strcmp(funcs[i].name, name) == 0) {
                (*words)[n++] = name;
            }
        }
        free(funcs);
        if(n) {
            return n;
        }
        free(name);
    }
    if(b > a && script_is_keyword(text + a, b - a)) {
        char *keyword = strndup(text + a, b - a);
        (*words)[n++] = strdup("syntax");
        (*words)[n++] = strdup(script_help_syntax_section_of(keyword));
        free(keyword);
        return n;
    }
    const script_command *list = s->commands;
    size_t i = statement_start(text, a);
    while(i < b && list && n < SCRIPT_HELP_WORDS_MAX) { /* Words of the command up to the one at cursor */
        while(i < b && (text[i] == ' ' || text[i] == '\t')) {
            i++;
        }
        size_t j = i;
        while(j < len && !isspace((unsigned char)text[j])) {
            j++;
        }
        if(j == i) {
            break;
        }
        char *w = strndup(text + i, j - i);
        const script_command *c = script_command_find(list, w);
        free(w);
        if(!c) {
            break;
        }
        (*words)[n++] = strdup(c->name);
        list = c->subcommands;
        i = j;
    }
    if(!n) {
        (*words)[n++] = strdup("help");
    }
    return n;
}

script_command_status script_help(script_session *s, script_args *a) {
    const char *words[SCRIPT_HELP_WORDS_MAX];
    size_t n = 0;
    for(size_t i = 0; i < a->n && n < SCRIPT_HELP_WORDS_MAX; i++) {
        words[n++] = script_argval_string(&a->v[i]);
    }
    char *text = script_help_text(s, words, n);
    jabs_message(MSG_INFO, "%s", text); /* No help on something is not an error, a script goes on */
    free(text);
    return SCRIPT_COMMAND_SUCCESS;
}

char *script_help_brief(const script_session *s, const char *text, size_t len, size_t cursor) {
    char **words;
    size_t n = script_help_words_at(s, text, len, cursor, &words);
    char *out = NULL;
    size_t a = cursor > len ? len : cursor, b = a; /* Word at cursor */
    while(a > 0 && script_is_ident_char(text[a - 1])) {
        a--;
    }
    while(b < len && script_is_ident_char(text[b])) {
        b++;
    }
    const script_command *c = NULL;
    if(strcmp(words[0], "help") != 0 && strcmp(words[0], "syntax") != 0) {
        size_t n_used;
        c = command_path(s->commands, (const char * const *)words, n, &n_used);
        if(!c || n_used != n) {
            c = NULL;
        }
    }
    const script_keydef *k = c && b > a ? script_args_key_find(c->args, text + a, b - a) : NULL;
    if(k && strncmp(c->name, text + a, b - a) != 0) { /* A key of the command, e.g. theta of set detector */
        char *usage = script_args_usage(k->args);
        asprintf_append(&out, "%s%s%s", k->key, usage[0] ? " " : "", usage);
        free(usage);
        if(k->help) {
            asprintf_append(&out, "\n");
            script_help_wrap(&out, 0, 0, k->help);
        }
    } else if(c) {
        char path[256] = "";
        for(size_t i = 0; i < n; i++) {
            snprintf(path + strlen(path), sizeof(path) - strlen(path), "%s%s", i ? " " : "", words[i]);
        }
        char *usage = script_args_usage(c->args);
        asprintf_append(&out, "%s%s", path, usage[0] ? " " : "");
        script_help_wrap(&out, strlen(path) + 1, 4, usage);
        free(usage);
        if(c->help_text) {
            script_help_wrap(&out, 0, 0, c->help_text);
        }
    } else if(n == 1 && strcmp(words[0], "help") != 0 && strcmp(words[0], "syntax") != 0) { /* Function */
        script_function_info *funcs;
        size_t n_funcs = script_interp_functions(s->interp, &funcs);
        for(size_t i = 0; i < n_funcs; i++) {
            if(strcmp(funcs[i].name, words[0]) == 0) {
                char *first = sentence_first(funcs[i].help);
                asprintf_append(&out, "%s\n", funcs[i].usage);
                script_help_wrap(&out, 0, 0, first);
                free(first);
                break;
            }
        }
        free(funcs);
    }
    for(size_t i = 0; i < n; i++) {
        free(words[i]);
    }
    free(words);
    if(out) { /* Without the last newline */
        size_t l = strlen(out);
        while(l && out[l - 1] == '\n') {
            out[--l] = '\0';
        }
    }
    return out;
}

char *script_help_text(const script_session *s, const char * const *words, size_t n) {
    char *out = NULL;
    help_text(&out, s, words, n);
    return out ? out : strdup("");
}

static void syntax_section_help(char **out, const struct syntax_section *sec) {
    asprintf_append(out, "%s:\n", sec->title);
    for(const char *line = sec->text; *line;) {
        size_t len = strcspn(line, "\n");
        if(line[0] == ' ' || len == 0) {
            asprintf_append(out, "%.*s\n", (int)len, line);
        } else {
            char *para = strndup(line, len);
            script_help_wrap(out, 0, 0, para);
            free(para);
        }
        line += len + (line[len] == '\n');
    }
}

static void syntax_help(char **out, const char *section) {
    if(!section) {
        asprintf_append(out, "Syntax of scripts, in sections (e.g. \"help syntax lists\", \"help syntax all\" shows all):\n");
        for(const struct syntax_section *sec = syntax_sections; sec->name; sec++) {
            asprintf_append(out, "  %-12s %s\n", sec->name, sec->title);
        }
        return;
    }
    int all = strcmp(section, "all") == 0;
    for(const struct syntax_section *sec = syntax_sections; sec->name; sec++) {
        if(all || strcmp(sec->name, section) == 0) {
            asprintf_append(out, "%s", all && sec != syntax_sections ? "\n" : "");
            syntax_section_help(out, sec);
            if(!all) {
                return;
            }
        }
    }
    if(!all) {
        asprintf_append(out, "No section \"%s\" in help syntax.\n", section);
        syntax_help(out, NULL);
    }
}

const char *script_help_syntax_section_name(size_t i) {
    return i < sizeof(syntax_sections) / sizeof(syntax_sections[0]) ? syntax_sections[i].name : NULL;
}

const char *script_help_syntax_section_of(const char *keyword) {
    static const struct {
        const char *keyword;
        const char *section;
    } map[] = {{"print", "statements"}, {"undefine", "variables"}, {"local", "variables"}, {"function", "functions"}, {"return", "functions"},
               {"global", "functions"}, {"import", "modules"}, {"module", "modules"}, {"private", "modules"}};
    for(size_t i = 0; i < sizeof(map) / sizeof(map[0]); i++) {
        if(strcmp(map[i].keyword, keyword) == 0) {
            return map[i].section;
        }
    }
    return "flow"; /* if, while, do, for, break, jump, eval, exit, ... */
}

static void help_text(char **out, const script_session *s, const char * const *words, size_t n) {
    const char *topic = n ? words[0] : "help";
    if(strcmp(topic, "syntax") == 0) {
        syntax_help(out, n > 1 ? words[1] : NULL);
        return;
    }
    if(n == 0) {
        asprintf_append(out, "These are possible subcommands of help:\n\n");
        const script_command *c_help = script_command_find(s->commands, "help");
        if(c_help) {
            script_commands_help(out, c_help->subcommands);
        }
        asprintf_append(out, "\n");
    }
    script_function_info *funcs;
    size_t n_funcs = script_interp_functions(s->interp, &funcs);
    if(strcmp(topic, "functions") == 0) {
        size_t w = 0;
        for(size_t i = 0; i < n_funcs; i++) {
            w = GSL_MAX(w, strlen(funcs[i].usage));
        }
        w = GSL_MIN(w, 30);
        asprintf_append(out, "Functions (\"help <function>\" shows one). User functions are defined like f(x) = x*x or\nfunction f(x) = { ... }, see \"help syntax\".\n");
        for(size_t i = 0; i < n_funcs; i++) {
            char *first = sentence_first(funcs[i].help);
            if(strlen(funcs[i].usage) > w) {
                asprintf_append(out, "  %s\n  %-*s  ", funcs[i].usage, (int)w, "");
            } else {
                asprintf_append(out, "  %-*s  ", (int)w, funcs[i].usage);
            }
            script_help_wrap(out, w + 4, w + 4, first);
            free(first);
        }
        free(funcs);
        return;
    }
    size_t topic_len = strcspn(topic, "("); /* help sin() is help sin */
    for(size_t i = 0; n == 1 && i < n_funcs; i++) {
        if(strlen(funcs[i].name) == topic_len && strncmp(funcs[i].name, topic, topic_len) == 0 && strspn(topic + topic_len, "()") == strlen(topic + topic_len)) {
            asprintf_append(out, "%s\n\n", funcs[i].usage);
            char *text = NULL;
            if(asprintf(&text, "%s.", funcs[i].help) >= 0) {
                script_help_wrap(out, 0, 0, text);
                free(text);
            }
            free(funcs);
            return;
        }
    }
    free(funcs);
    for(const struct help_topic *t = topics; t->name != NULL; t++) {
        if(strcmp(t->name, topic) != 0) {
            continue;
        }
        asprintf_append(out, "%s", t->help_text);
        if(strcmp(t->name, "help") == 0) {
            size_t i = 0;
            for(const struct help_topic *t2 = topics; t2->name != NULL; t2++) {
                i++;
                asprintf_append(out, "%18s", t2->name);
                if(i % 4 == 0) {
                    asprintf_append(out, "\n");
                }
            }
            asprintf_append(out, "\n\nErrors in commands show their usage.");
        }
        asprintf_append(out, "\n");
        return;
    }
    size_t n_used;
    const script_command *c = command_path(s->commands, words, n, &n_used);
    const script_keydef *k = c && n_used + 1 == n && c->args ? script_args_key_find(c->args, words[n_used], strlen(words[n_used])) : NULL;
    if(k) { /* A key of the command, e.g. help set detector calibration */
        char path[256] = "";
        const script_command *list = s->commands;
        for(size_t i = 0; i < n_used; i++) {
            const script_command *found = script_command_find(list, words[i]);
            snprintf(path + strlen(path), sizeof(path) - strlen(path), "%s ", found->name);
            list = found->subcommands;
        }
        snprintf(path + strlen(path), sizeof(path) - strlen(path), "%s", k->key);
        char *usage = script_args_usage(k->args);
        asprintf_append(out, "Usage: %s%s", path, usage[0] ? " " : "");
        script_help_wrap(out, 8 + strlen(path), 4, usage);
        free(usage);
        if(k->help) {
            script_help_wrap(out, 0, 0, k->help);
        }
        script_args_keys_help(out, k->args);
        return;
    }
    if(!c || n_used != n) {
        asprintf_append(out, "No help on \"");
        for(size_t i = 0; i < n; i++) {
            asprintf_append(out, "%s%s", i ? " " : "", words[i]);
        }
        asprintf_append(out, "\". \"help\" lists the topics, \"help functions\" the functions.\n");
        return;
    }
    char path[256] = "";
    const script_command *list = s->commands;
    for(size_t i = 0; i < n_used; i++) {
        const script_command *found = script_command_find(list, words[i]);
        snprintf(path + strlen(path), sizeof(path) - strlen(path), "%s%s", i ? " " : "", found->name);
        list = found->subcommands;
    }
    script_args_help(out, c, path);
    return;
}

script_command_status script_help_version(script_session *s, script_args *a) {
    (void) a;
    (void) s;
#ifdef DEBUG
    jabs_message(MSG_INFO, "This is a DEBUG build!\n");
#endif
    if(git_populated()) {
        jabs_message(MSG_INFO, "JaBS version %s (git: %s).\n", jabs_version_simple(), jabs_version());
        jabs_message(MSG_INFO, "This version of JaBS is compiled from a git repository (branch %s%s).\n", git_branch(), git_dirty() ? ", dirty" : "");
        jabs_message(MSG_INFO, "Git commit %s dated %s.\n", git_commit_sha1(), git_commit_date());
    } else {
        jabs_message(MSG_INFO, "JaBS version %s (not from git repository).\n", jabs_version());
    }
#ifdef __DATE__
    jabs_message(MSG_INFO,  "Compiled on %s\n", __DATE__);
#endif
#ifdef __VERSION__
    jabs_message(MSG_INFO,  "Compiled with compiler version: %s\n", __VERSION__);
#endif
#ifdef _MSC_VER
    jabs_message(MSG_INFO, "Compiled with MSVC version %i\n", _MSC_VER);
#endif
#ifdef JABS_PLUGINS
    jabs_message(MSG_INFO,  "Plugin support enabled.\n");
#endif
#ifdef _OPENMP
    jabs_message(MSG_INFO,  "OpenMP: %d\n", _OPENMP);
#endif
    jabs_message(MSG_INFO, "GSL: %s (compile time: %s)\n", gsl_version, GSL_VERSION);
    jabs_message(MSG_INFO, "JIBAL: %s (compile time: %s)\n", jibal_version(), JIBAL_VERSION);
    jabs_message(MSG_INFO, "libxml2 compile time: %s\n", LIBXML_DOTTED_VERSION);
    LIBXML_TEST_VERSION
    return SCRIPT_COMMAND_SUCCESS;
}


script_command_status script_help_commands(script_session *s, script_args *a) {
    (void) a;
    jabs_message(MSG_INFO, "The following commands are available:\n");
    script_print_command_tree(s->commands);
    return SCRIPT_COMMAND_SUCCESS;
}

#ifdef JABS_PLUGINS
script_command_status script_identify_plugin(script_session *s, script_args *a) {
    (void) s;
    const char *file = string_arg(a, ARG_FILE);
    jabs_plugin *plugin = jabs_plugin_open(file);
    if(!plugin) {
        jabs_message(MSG_ERROR, "Plugin %s not found or could not be opened.\n", file);
        return SCRIPT_COMMAND_FAILURE;
    }
    jabs_message(MSG_INFO, "Plugin identifies as \"%s\" version \"%s\", type of plugin is %s.\n", plugin->name, plugin->version, jabs_plugin_type_string(plugin->type));
    jabs_plugin_close(plugin);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_load_reaction_plugin(script_session *s, script_args *a) {
    fit_data *fit = s->fit;
    const jibal_isotope *target = script_argval_isotope(script_args_find(a, ARG_ISOTOPE));
    const char *filename = string_arg(a, ARG_FILE);
    jabs_plugin *plugin = jabs_plugin_open(filename);
    if(!plugin) {
        jabs_message(MSG_ERROR, "Could not load plugin from file \"%s\".\n", filename);
        return SCRIPT_COMMAND_FAILURE;
    }
    reaction *r = reaction_make(fit->sim->beam_isotope, target, REACTION_PLUGIN, JABS_CS_NONE);
    if(!r) {
        jabs_message(MSG_ERROR, "Could not make a new reaction.\n");
        jabs_plugin_close(plugin);
        return SCRIPT_COMMAND_FAILURE;
    }
    r->plugin = plugin;
    char **argv = calloc(a->n + 1, sizeof(char *)); /* Plugins take argument vectors */
    int argc = 0;
    for(size_t i = 0; i < a->n; i++) {
        if(a->v[i].id == ARG_REST) {
            argv[argc++] = (char *)script_argval_string(&a->v[i]);
        }
    }
    char **argv_plugin = argv;
    jabs_plugin_reaction *pr = jabs_plugin_reaction_init(plugin, s->jibal->isotopes, fit->sim->beam_isotope, target, &argc, (char *const **)&argv_plugin);
    free(argv);
    if(!pr) {
        jabs_message(MSG_ERROR, "Plugin failed to initialize.\n");
        reaction_free(r);
        return SCRIPT_COMMAND_FAILURE;
    }
    r->plugin_r = pr;
    r->product = pr->product;
    r->residual = pr->product_heavy;
    r->E_min = pr->E_min;
    r->E_max = pr->E_max;
    r->filename = strdup(plugin->filename);
    r->Q = pr->Q;
    r->yield = pr->yield;
    reaction_generate_name(r);
    sim_reactions_add_reaction(fit->sim, r, FALSE);
    return SCRIPT_COMMAND_SUCCESS;
}
#endif

script_command_status script_cwd(script_session *s, script_args *a) {
    (void) s;
    (void) a;
    char *cwd = getcwd(NULL, 0);
    jabs_message(MSG_INFO, "%s\n", cwd);
    free(cwd);
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_cd(script_session *s, script_args *a) {
    (void) s;
    const char *dir = string_arg(a, ARG_FILE);
    if(chdir(dir)) {
        jabs_message(MSG_ERROR, "Could not change directory to \"%s\"\n", dir);
        return SCRIPT_COMMAND_FAILURE;
    }
    return SCRIPT_COMMAND_SUCCESS;
}

script_command_status script_idf2jbs(script_session *s, script_args *a) {
    (void) s;
    char *filename_out = NULL;
    idf_error idferr = idf_parse(string_arg(a, ARG_FILE), &filename_out);
    if(idferr == IDF2JBS_SUCCESS) {
        jabs_message(MSG_INFO, "Success. Wrote script to file \"%s\"\n", filename_out);
    } else {
        jabs_message(MSG_ERROR, "IDF2JBS failed with error code %i (%s).\n", idferr, idf_error_code_to_str(idferr));
    }
    free(filename_out);
    return idferr == IDF2JBS_SUCCESS ? SCRIPT_COMMAND_SUCCESS : SCRIPT_COMMAND_FAILURE;
}

script_command_status script_kinematics(script_session *s, script_args *a) {
    fit_data *fit = s->fit;
    const simulation *sim = s->fit->sim;
    if(sim->n_det == 0) {
        jabs_message(MSG_ERROR, "No detectors defined.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    reaction *r;
    int reaction_allocated = FALSE;
    const script_argval *number = script_args_find(a, ARG_NUMBER);
    if(number) {
        size_t i_reaction = script_argval_size(number);
        if(i_reaction == 0 || i_reaction > sim->n_reactions) {
            jabs_message(MSG_ERROR, "Reaction number must be between 1 and %zu (number of reactions).\n", sim->n_reactions);
            return SCRIPT_COMMAND_FAILURE;
        }
        r = sim->reactions[i_reaction - 1];
    } else {
        r = sim_reaction_make_from_argvals(fit->jibal, fit->sim, a->v, a->n);
        reaction_allocated = TRUE;
    }
    if(!r) {
        jabs_message(MSG_ERROR, "Reaction could not be initialized.\n");
        return SCRIPT_COMMAND_FAILURE;
    }
    jabs_table *t = jabs_table_new(0);
    jabs_table_column(t, "detector", NULL, JABS_ALIGN_LEFT);
    jabs_table_column(t, "theta", "deg", JABS_ALIGN_RIGHT);
    jabs_table_column(t, "product", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "energy", "keV", JABS_ALIGN_RIGHT);
    jabs_table_column(t, "channel", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "cross section", "mb/sr", JABS_ALIGN_RIGHT);
    for(size_t i_det = 0; i_det < sim->n_det; i_det++) {
        const detector *det = sim->det[i_det];
        if(reaction_is_possible(r, sim->params, det->theta)) {
            sim_reaction *sim_r = calloc(1, sizeof(sim_reaction)); /* We skip initializing the complete reaction, just use parts of it */
            sim_r->r = r;
            sim_reaction_set_cross_section_by_type(sim_r);
            sim_reaction_init_screening(sim_r);
            sim_r->emax_incident = sim->beam_E;
            if(sim_reaction_recalculate_internal_variables(sim_r, sim->params, det->theta, sim->emin, sim->beam_E, sim->beam_E)) {
                jabs_message(MSG_ERROR, "Could not recalculate internal variables for reaction \"%s\".\n", r->name);
                if(reaction_allocated) {
                    reaction_free(r);
                }
                sim_reaction_free(sim_r);
                jabs_table_free(t);
                return SCRIPT_COMMAND_FAILURE;
            }
            sim_reaction_recalculate_screening_table(sim_r); /* Not needed with screening tables (e.g. Universal), which are used at any angle and energy */
            double E = reaction_product_energy(r, det->theta, sim->beam_E);
            const jibal_isotope *product = r->product;
            if(!product) {
                sim_reaction_free(sim_r);
                continue;
            }
            const calibration *cal = detector_get_calibration(det, product->Z);
            int in_range = det->channels > 0 && E >= calibration_eval(cal, 0) && E < calibration_eval(cal, det->channels); /* Calibration is monotonous in these channels */
            size_t ch = in_range ? calibration_inverse(cal, E, det->channels) : 0;
            double sigma = sim_r->cross_section ? sim_r->cross_section(sim_r, sim->beam_E) : 0.0;
            jabs_table_cell(t, "%s", detector_name(det));
            jabs_table_cell(t, "%g", det->theta / C_DEG);
            jabs_table_cell(t, "%s", product->name);
            jabs_table_cell(t, "%g", E / C_KEV);
            if(in_range) {
                jabs_table_cell(t, "%zu", ch);
            } else {
                jabs_table_cell(t, "-");
            }
            jabs_table_cell(t, "%g", sigma / C_MB_SR);
            sim_reaction_free(sim_r);
        } else {
            jabs_table_cell(t, "%s", detector_name(det));
            jabs_table_cell(t, "%g", det->theta / C_DEG);
            jabs_table_cell_span(t, "reaction is not possible at this angle");
        }
    }

    jabs_table_print(t, MSG_INFO, NULL);
    jabs_table_free(t);
    if(reaction_allocated) {
        reaction_free(r);
    }
    return SCRIPT_COMMAND_SUCCESS;
}
