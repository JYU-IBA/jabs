/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef JABS_SCRIPT_GENERIC_H
#define JABS_SCRIPT_GENERIC_H

#include <time.h>
#include <jibal.h>
#include "defaults.h"
#include "fit.h"

#ifdef __cplusplus
extern "C" {
#endif

struct script_interp;
struct script_program;
struct script_command; /* Declaration is required, because script_session has struct script_command pointer and script_command has script_session pointer */

typedef struct script_file {
    FILE *f;
    char *filename;
    char *line;
    size_t line_size;
    size_t lineno;
    int interactive;
} script_file;

typedef struct script_session {
    jibal *jibal;
    struct fit_data *fit;
    int (*fit_iter_callback)(fit_stats stats);
    double start, end; /* Time */
    script_file *files[SCRIPT_FILES_NESTED_MAX];
    size_t file_depth;
    struct script_command *commands;
    struct script_interp *interp;
    int strict;
    int echo; /* Statements of scripts are shown (jabs> ...) */
    int table_style; /* jabs_table_format of tables in files: text (|) or plain (spaces) */
    int echo_depth_min;
    unsigned long echo_run; /* Of the last echoed line (script_interp_current_run()) */
    size_t echo_line_start;
    void (*statement_callback)(void *user_data, const struct script_command *cmd, int line); /* cmd is NULL for other than commands */
    void *statement_callback_data;
    const char * const *evals; /* -e statements of the command line (not owned), their names are known to checks */
    size_t n_evals;
} script_session;

#define SCRIPT_COMMAND_SUCCESS (0) /* Anything above and including zero is success */
#define SCRIPT_COMMAND_FAILURE (-1)
#define SCRIPT_COMMAND_NOT_FOUND (-2)
#define SCRIPT_COMMAND_EXIT (-3)
#define SCRIPT_COMMAND_EOF (-4)
#define SCRIPT_COMMAND_RESET (-5)
#define SCRIPT_COMMAND_NESTED_ERROR (-7) /* Already reported */

typedef int script_command_status; /* Negative on error (see defines above), SCRIPT_COMMAND_SUCCESS otherwise */

struct script_args;
struct script_argdef;
typedef script_command_status (*script_command_fn)(script_session *s, struct script_args *a);

typedef struct script_command {
    char *name;
    char *help_text; /* Short help text */
    script_command_fn f; /* Runs the command when arguments (args) match, can be NULL if there are subcommands */
    const struct script_argdef *args; /* Arguments of f, terminated by SCRIPT_ARGT_END. NULL: no arguments. */
    struct script_argdef *args_owned; /* Generated, e.g. for properties */
    const struct script_prop *prop; /* Generated commands of properties */
    const char *examples; /* Static, one example per line, explanation after '#'. Checked by command_examples_test. */
    struct script_command *subcommands;
    struct script_command *next;
} script_command;

struct help_topic {
    const char *name;
    const char *help_text;
};

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_GENERIC_H
