/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Properties: variables of JaBS that are accessible from scripts, either with
    "set name value" or as namespace members (sim.energy, det[1].theta, ...).
    Pointers are resolved on every access, nothing is cached.
 */

#ifndef JABS_SCRIPT_PROPS_H
#define JABS_SCRIPT_PROPS_H

#include <jibal_config.h>
#include "script_generic.h"
#include "script/interp.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    SCRIPT_PROP_BASE_SIM = 0,
    SCRIPT_PROP_BASE_PARAMS,
    SCRIPT_PROP_BASE_FIT,
    SCRIPT_PROP_BASE_FIT_STATS,
    SCRIPT_PROP_BASE_DET, /* Indexed */
    SCRIPT_PROP_BASE_SESSION
} script_prop_base;

typedef struct script_prop {
    const char *ns; /* NULL: only "set name" */
    const char *name; /* In namespace */
    const char *legacy; /* Name for "set", "show variable", "enable" and "disable", NULL if none */
    jibal_config_var_type type;
    const char *unit; /* Display unit */
    char unit_type; /* JIBAL unit type */
    script_prop_base base;
    size_t offset;
    const jibal_option *options;
    int readonly;
    int (*get)(script_session *s, size_t i, script_value *out, char *err); /* Overrides offset */
    const char *help;
} script_prop;

extern const script_prop script_props[]; /* Terminated by name == NULL */

int script_prop_get(script_session *s, const script_prop *p, size_t i, script_value *out, char *err);
int script_prop_set(script_session *s, const script_prop *p, size_t i, const script_value *v, int sanity_check, char *err); /* Checks dimensions, not strict mode */
int script_ns_is_root(const char *name);
int script_ns_det_index(script_session *s, const script_value *v, size_t *i, char *err); /* Detector number (1, 2, ...) or name to index */
size_t script_const_names(const char * const **names); /* const.<name> */
int script_ns_get(script_session *s, const script_path_segment *path, size_t n, script_value *out, char *err);
int script_ns_set(script_session *s, const script_path_segment *path, size_t n, const script_value *v, char *err);
void script_ns_print_members(script_session *s);
int script_ns_uncertainty(script_session *s, script_interp *in, const script_expr *e, script_value *out, char *err); /* err(expr) */

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_PROPS_H
