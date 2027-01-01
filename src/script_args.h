/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Commands with typed arguments, see script_argdef.h.
 */

#ifndef JABS_SCRIPT_ARGS_H
#define JABS_SCRIPT_ARGS_H

#include "script_argdef.h"
#include "script_generic.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Commands. Runs a command statement. Errors are reported (interpreter). */
script_command_status script_command_run(script_session *s, const script_stmt *stmt);
/* Checks a command statement. Words are evaluated with interpreter in (variables). Roles (one per argument) can be NULL.
 * visit is called for every command that would be run (can be NULL). Returns the number of errors. */
int script_check_command(const script_session *s, script_interp *in, const script_names *names, const script_stmt *stmt, const char *filename, script_diag **diags,
                         script_arg_role *roles, void (*visit)(const struct script_command *c, const script_args *a, void *data), void *data);

void script_args_help(char **out, const struct script_command *c, const char *path); /* Appends usage, help, keys, examples and subcommands to *out */
void script_args_examples_help(char **out, const struct script_command *c);

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_ARGS_H
