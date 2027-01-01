/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_SCRIPT_HOST_H
#define JABS_SCRIPT_HOST_H

#include "script_generic.h"
#include "script/interp.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    SCRIPT_HL_NONE = 0, /* Plain text */
    SCRIPT_HL_COMMENT,
    SCRIPT_HL_KEYWORD, /* if, while, do, for... */
    SCRIPT_HL_COMMAND,
    SCRIPT_HL_SUBCOMMAND, /* E.g. "detector" in "set detector" */
    SCRIPT_HL_PROPERTY, /* E.g. "energy" in "set energy" */
    SCRIPT_HL_KEY, /* Keys of commands, e.g. "theta" in "set det theta 165deg" */
    SCRIPT_HL_VARIABLE,
    SCRIPT_HL_NAMESPACE, /* E.g. sim.energy */
    SCRIPT_HL_FUNCTION,
    SCRIPT_HL_NUMBER, /* Also constants (true, false) */
    SCRIPT_HL_UNIT, /* Unit of a number, e.g. "keV" in "2keV" */
    SCRIPT_HL_STRING,
    SCRIPT_HL_N /* Number of classes */
} script_hl_class;

typedef struct script_hl_span {
    size_t pos; /* Bytes */
    size_t len;
    script_hl_class cls;
} script_hl_span;

typedef struct script_analysis {
    script_hl_span *spans; /* In order of application, later spans override earlier ones */
    size_t n_spans;
    script_diag *diags; /* Including diagnostics of loaded scripts (other filenames) */
} script_analysis;

script_interp *script_host_interp_new(script_session *s);
/* Highlighting and (if check) diagnostics of a script without running it. Session can be NULL (no commands are recognized). */
script_analysis *script_analyze(script_session *s, const char *text, size_t len, const char *filename, int check); /* Checks as in a fresh run, highlighting also knows the names in memory of s (e.g. variables of the last run) */
void script_analysis_free(script_analysis *an);
script_command_status script_exec_status_to_command_status(script_exec_status st);

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_HOST_H
