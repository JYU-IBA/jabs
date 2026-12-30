#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_math.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include <stdint.h>
#include "jabs_debug.h"
#include "defaults.h"
#include "message.h"
#include "generic.h"
#include "fit_params.h"
#include "table.h"
#include "jibal_generic.h"


fit_params *fit_params_new(void) {
    fit_params *p = malloc(sizeof(fit_params));
    p->n = 0;
    p->n_active = 0;
    p->vars = NULL;
    return p;
}

void fit_params_free(fit_params *p) {
    if(!p)
        return;
    for(size_t i = 0; i < p->n; i++) {
        free(p->vars[i].name); /* This should be fit_variable_free(), but then p->vars should probably be an array of pointers, too). */
    }
    free(p->vars);
    free(p);
}

int fit_params_update(fit_params *p) {
    if(!p)
        return EXIT_FAILURE;
    p->n_active = 0;
    for(size_t i = 0; i < p->n; i++) { /* Count number of active variables and assign index numbers */
        fit_variable *var = &p->vars[i];
        if(var->active) {
            for(size_t j = 0; j < i; j++) { /* Check if this *active* variable is a duplicate (earlier active variable has the same value) */
                if(!p->vars[j].active)
                    continue;
                if(var->value == p->vars[j].value) {
                    jabs_message(MSG_ERROR, "Fit parameters %s and %s can not be used simultaneously, as they are actually the same variable.\n", var->name, p->vars[j].name);
                    return EXIT_FAILURE;
                }
            }
            var->i_v = p->n_active;
            p->n_active++;
        } else {
            var->i_v = p->n; /* Intentionally invalid index */
        }
    }
    return EXIT_SUCCESS;
}

fit_variable *fit_params_add_parameter(fit_params *p, fit_variable_type type, double *value, const char *name, const char *unit, double unit_factor, size_t i_det) {
    if(!value || !name) {
        DEBUGMSG("Didn't add a fit parameter since a NULL pointer was passed. Value = %p, name = %p (%s).", (void *)value, (void *)name, name);
        return NULL;
    }
    for(size_t i = 0; i < p->n; i++) {
        if(p->vars[i].value == value) {
            DEBUGMSG("Fit parameter %s that points to value %p already exists. This is intentional, but beware.", name, (void *)value);
        }
    }
    p->n++;
    p->vars = realloc(p->vars, sizeof(fit_variable) * p->n);
    fit_variable *var = &(p->vars[p->n - 1]);
    var->type = type;
    var->value = value;
    var->value_orig = 0.0;
    var->value_final = 0.0;
    var->err = 0.0;
    var->dvalue_dx = 0.0;
    var->err_rel = 0.0;
    var->sigmas = 0.0;
    var->min = -INFINITY;
    var->max = INFINITY;
    var->scale0 = unit_factor;
    var->scale = 1.0;
    var->at_limit = FALSE;
    var->degenerate_at_limit = FALSE;
    var->name = strdup_non_null(name);
    var->unit = unit;
    var->unit_factor = unit_factor;
    var->active = FALSE;
    var->i_v = SIZE_MAX;
    if(type == FIT_VARIABLE_DETECTOR) {
        var->i_det = i_det;
    } else {
        var->i_det = SIZE_MAX;
    }
    DEBUGMSG("Fit parameter %s added successfully (total %zu).", var->name, p->n);
    return var;
}

void fit_variable_set_limits(fit_variable *var, double min, double max) {
    if(var) {
        var->min = min;
        var->max = max;
    }
}

void fit_variable_set_scale(fit_variable *var, double scale0) {
    if(var) {
        var->scale0 = scale0;
    }
}

void fit_variable_init(fit_variable *var) { /* Start of fit: value_orig, scale */
    var->err = 0.0;
    var->at_limit = FALSE;
    var->value_orig = *(var->value);
    var->scale = GSL_MAX_DBL(fabs(var->value_orig), var->scale0);
    if(!(var->scale > 0.0) || !isfinite(var->scale)) {
        var->scale = 1.0;
    }
}

double fit_variable_value_from_x(const fit_variable *var, double x) { /* Rounding must not cross a limit */
    return GSL_MIN_DBL(GSL_MAX_DBL(var->value_orig + x * var->scale, var->min), var->max);
}

double fit_variable_x_from_value(const fit_variable *var, double value) {
    return (value - var->value_orig) / var->scale;
}

void fit_params_print(const fit_params *params, int active, const char *pattern, jabs_msg_level msg_level) { /* Prints current values of all possible fit variables matching pattern. Pattern can be NULL too. */
    if(!params)
        return;
    const char *whatkind = active ? "active" : "possible";
    if(params->n) {
        if(pattern) {
            jabs_message(msg_level, "All %s fit variables matching pattern \"%s\":\n", whatkind, pattern);
        } else {
            jabs_message(msg_level, "All %s fit variables (use 'show fit variables <pattern>' to see variables matching pattern, wildcards are '*' and '?'):\n", whatkind);
        }
    } else {
        jabs_message(msg_level, "No %s fit variables.\n", whatkind);
    }
    for(size_t i = 0; i < params->n; i++) {
        const fit_variable *var = &params->vars[i];
        if(active && !var->active)
            continue;
        if(pattern && !is_match(var->name, pattern))
            continue;
        jabs_message(msg_level, "%s %24s = %g %s\n", var->active && !active ? "X" : "  ", var->name, *(var->value) / var->unit_factor, var->unit);
        DEBUGMSG("This one is %p, raw value %.12g, i_v = %zu", (void *)var->value, *var->value, var->i_v);
    }
}

void fit_params_print_final(const fit_params *params) { /* Prints final values of active fit variables. */
    if(!params)
        return;
    if(params->n_active) {
        jabs_message(MSG_INFO, "Final fit variables (%zu/%zu):\n", params->n_active, params->n);
    } else {
        jabs_message(MSG_INFO, "No fitted variables of total %zu.\n", params->n);
        return;
    }
    jabs_table *t = jabs_table_new(0);
    jabs_table_column(t, "i", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "variable", NULL, JABS_ALIGN_LEFT);
    jabs_table_column(t, "unit", NULL, JABS_ALIGN_LEFT);
    jabs_table_column(t, "value", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "error", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "rel %", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "orig. value", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "multipl.", NULL, JABS_ALIGN_RIGHT);
    jabs_table_column(t, "sigmas", NULL, JABS_ALIGN_RIGHT);
    for(size_t i = 0; i < params->n; i++) {
        const fit_variable *var = &params->vars[i];
        if(!var->active)
            continue;
        jabs_table_cell(t, "%zu", var->i_v + 1);
        jabs_table_cell(t, "%s", var->name);
        jabs_table_cell(t, "%s", var->unit);
        jabs_table_cell(t, "%.6g", var->value_final / var->unit_factor);
        if(var->at_limit) {
            jabs_table_cell(t, "at limit");
            jabs_table_cell(t, "");
        } else {
            jabs_table_cell(t, "%.3g", var->err / var->unit_factor);
            if(var->err_rel > 10.0) { /* E.g. value near zero */
                jabs_table_cell(t, ">1000");
            } else {
                jabs_table_cell(t, "%.1lf", 100.0 * var->err_rel);
            }
        }
        jabs_table_cell(t, "%.6g", var->value_orig / var->unit_factor);
        if(var->value_orig != 0.0) {
            jabs_table_cell(t, "%.4lf", var->value_final / var->value_orig);
        } else {
            jabs_table_cell(t, "");
        }
        if(var->at_limit) {
            jabs_table_cell(t, "");
        } else {
            jabs_table_cell(t, "%.1lf", var->sigmas);
        }
    }
    jabs_table_print(t, MSG_INFO, NULL);
    jabs_table_free(t);
}

size_t fit_params_enable(fit_params *params, const char *s, int enable) {
    size_t n_match = 0;
    for(size_t i = 0; i < params->n; i++) {
        fit_variable *var = &params->vars[i];
        if(is_match(var->name, s)) {
            var->active = enable;
            n_match++;
        }
    }
    return n_match;
}


void fit_parameters_update(const fit_params *fit_params, const gsl_vector *x, const gsl_matrix *covar, double chisq_dof) {
    double c = GSL_MAX_DBL(1, sqrt(chisq_dof));
    for(size_t i = 0; i < fit_params->n; i++) { /* Update final fitted values to the table (same as used for initial guess) */
        fit_variable *var = &(fit_params->vars[i]);
        if(!var->active)
            continue;
        assert(var->i_v < fit_params->n_active);
        var->value_final = fit_variable_value_from_x(var, gsl_vector_get(x, var->i_v));
        var->dvalue_dx = var->scale;
        *(var->value) = var->value_final;
        var->err = c * sqrt(gsl_matrix_get(covar, var->i_v, var->i_v)) * var->scale; /* Zero at a limit */
        var->err_rel = var->value_final != 0.0 ? var->err / fabs(var->value_final) : 0.0;
        var->sigmas = var->err > 0.0 ? (var->value_final - var->value_orig) / var->err : 0.0; /* How many standard deviations was the change in value */
    }
}

void fit_parameters_update_changed(const fit_params *fit_params) {
    for(size_t i = 0; i < fit_params->n; i++) {
        fit_variable *var = &(fit_params->vars[i]);
        if(!var->active)
            continue;
        if(*(var->value) != var->value_final) { /* Values changed by something (renormalization) */
            double scale = *(var->value) / var->value_final;
            var->value_final = (*var->value);
            var->err *= scale;
            var->dvalue_dx *= scale;
            /* var->err_rel stays the same */
        }
    }
}


int fit_params_enable_using_string(fit_params *params, const char *fit_vars) {
    DEBUGMSG("fitvars = %s", fit_vars);
    int status = EXIT_SUCCESS;
    if(!fit_vars)
        return EXIT_FAILURE;
    char *token, *s, *s_orig;
    s_orig = s = strdup(fit_vars);
    while((token = jibal_strsep_with_quotes(&s, ",")) != NULL) { /* parse comma separated list of parameters to fit */
        if(fit_params_enable(params, token, TRUE) == 0) {
            jabs_message(MSG_ERROR, "No matches for %s. See 'show fit variables' for a list of possible fit variables.\n", token);
            status = EXIT_FAILURE;
        }
        if(status == EXIT_FAILURE)
            break;
    }
    free(s_orig);
    return status;
}

fit_variable *fit_params_find_active(const fit_params *params, size_t i_v) {
    for(size_t i = 0; i < params->n; i++) {
        if(params->vars[i].i_v == i_v) {
            return &params->vars[i];
        }
    }
    DEBUGMSG("Could not find active fit parameter number i_v = %zu. This is a bug.", i_v);
    return NULL;
}

const char *fit_variable_type_str(const fit_variable *var) {
    if(!var) {
        return "null";
    }
    switch(var->type) {
        case FIT_VARIABLE_NONE:
            return "none";
        case FIT_VARIABLE_GENERIC:
            return "generic";
        case FIT_VARIABLE_BEAM:
            return "beam";
        case FIT_VARIABLE_GEOMETRY:
            return "geometry";
        case FIT_VARIABLE_DETECTOR:
            return "detector";
        case FIT_VARIABLE_SAMPLE:
            return "sample";
        default:
            return "unknown";
    }
}
