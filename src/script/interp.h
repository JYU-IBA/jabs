/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Commands and namespaces (e.g. sim.energy) are provided by the host.
 */

#ifndef JABS_SCRIPT_INTERP_H
#define JABS_SCRIPT_INTERP_H

#include "ast.h"
#include "value.h"

#ifdef __cplusplus
extern "C" {
#endif

#define SCRIPT_INTERP_DEPTH_MAX_DEFAULT 32

typedef enum {
    SCRIPT_EXEC_OK = 0,
    SCRIPT_EXEC_BREAK = 1,
    SCRIPT_EXEC_CONTINUE = 2,
    SCRIPT_EXEC_RETURN = 3, /* Inside a function */
    SCRIPT_EXEC_JUMP = 4, /* To a label of an enclosing block */
    SCRIPT_EXEC_ERROR = -1, /* Already reported */
    SCRIPT_EXEC_EXIT = -3,
    SCRIPT_EXEC_EXIT_ERROR = -6
} script_exec_status;

typedef struct script_interp script_interp;

#define SCRIPT_PATH_INDEX_MAX 2

typedef struct script_path_segment {
    const char *name;
    int n_index; /* E.g. 2 in fit.covar["thick1"]["fluence"] */
    script_value index[SCRIPT_PATH_INDEX_MAX];
} script_path_segment;

typedef struct script_host {
    void *ctx;
    /* Report errors with script_interp_error() */
    script_exec_status (*command)(void *ctx, script_interp *in, const script_stmt *cmd);
    int (*ns_is_root)(void *ctx, const char *name); /* e.g. "sim", can not be a user variable */
    int (*ns_get)(void *ctx, script_interp *in, const script_path_segment *path, size_t n, script_value *out, char *err);
    int (*ns_set)(void *ctx, script_interp *in, const script_path_segment *path, size_t n, const script_value *v, char *err);
    int (*abort_requested)(void *ctx);
    void (*on_statement)(void *ctx, script_interp *in, const script_stmt *s);
    void (*output)(void *ctx, const char *text);
    void (*diagnostic)(void *ctx, const script_diag *d);
    void (*check)(void *ctx, script_interp *in, const script_program *prog, script_diag **diags); /* Optional, errors prevent running */
    int (*uncertainty)(void *ctx, script_interp *in, const script_expr *e, script_value *out, char *err); /* err(expr), optional. Errors of evaluation are reported, others go to err */
} script_host;

typedef int (*script_builtin_fn)(script_interp *in, const script_value *args, size_t n, script_value *out, char *err);

script_interp *script_interp_new(const script_host *host);
void script_interp_free(script_interp *in);
void script_interp_set_max_depth(script_interp *in, int depth);
void *script_interp_host_ctx(const script_interp *in);

/* Nothing is run if there are syntax errors */
script_exec_status script_interp_run_string(script_interp *in, const char *text, size_t len, const char *filename);
script_exec_status script_interp_run_file(script_interp *in, const char *filename); /* No arguments for arg() */
script_exec_status script_interp_run_file_args(script_interp *in, const char *filename, char * const *args, size_t n); /* The file has its own arguments, the caller's are restored */
void script_interp_set_args(script_interp *in, char * const *args, size_t n); /* Arguments of the running (top level) script, copied */
script_exec_status script_interp_run_program(script_interp *in, const script_program *prog);
char *script_read_file(const char *filename, size_t *len);

int script_interp_eval(script_interp *in, const script_expr *e, script_value *out); /* Errors are reported */
int script_interp_eval_string(script_interp *in, const char *expr, script_value *out);
int script_interp_eval_word(script_interp *in, const char *text, script_value *out, char *err); /* Quiet, error to err (SCRIPT_ERR_LEN) */

const script_value *script_interp_var_get(const script_interp *in, const char *name);
int script_interp_var_set(script_interp *in, const char *name, const script_value *v);
int script_interp_var_unset(script_interp *in, const char *name);
void script_interp_vars_clear(script_interp *in); /* Also user functions */
size_t script_interp_files_close(script_interp *in); /* Files opened by fopen(), returns the number closed. Handles are not reused. */
int script_interp_function_unset(script_interp *in, const char *name);
size_t script_interp_function_list(const script_interp *in, const char ***texts, int **pure); /* Definitions as written (blocks: first line), whether usable in err(). Caller frees the arrays only */
size_t script_interp_var_names(const script_interp *in, const char ***names); /* Caller frees the array only */
size_t script_interp_function_names(const script_interp *in, const char ***names); /* Built-in, host and user functions (in can be NULL: built-in only), sorted, caller frees the array only */
int script_interp_register_function(script_interp *in, const char *name, int n_min, int n_max, script_builtin_fn fn, const char *usage, const char *help); /* usage and help are static strings */
int script_interp_register_function_ex(script_interp *in, const char *name, int n_min, int n_max, script_builtin_fn fn, const char *usage, const char *help,
                                       const char *effect, int lists); /* effect: side effect (e.g. "changes a spectrum"), the function can not be used in err(). lists: takes lists and records. */

typedef struct script_function_info {
    const char *name;
    const char *usage; /* E.g. "value(q [, \"unit\"])", definition of a user function */
    const char *help;
    int user;
} script_function_info;
size_t script_interp_functions(const script_interp *in, script_function_info **out); /* All functions sorted by name, caller frees the array only */

/* Modules (import foo): looked for in the directory of the importing script, the current directory and the directories added here */
void script_interp_module_dirs_add(script_interp *in, const char *dir);
size_t script_interp_modules(const script_interp *in, const char ***names, const char ***files); /* Imported in the running scope, caller frees the arrays only */
size_t script_interp_module_members(const script_interp *in, const char *module, const char ***names, int **is_function); /* Of a module imported in the running scope, 0 if none. Caller frees the arrays only */
char *script_interp_module_file(const script_interp *in, const char *importing_file, const char *spec, char *err); /* File of import spec, NULL if not found (err, SCRIPT_ERR_LEN). Caller frees. */

void script_interp_error(script_interp *in, script_loc loc, const char *fmt, ...);
void script_interp_warning(script_interp *in, script_loc loc, const char *fmt, ...);
void script_interp_report(script_interp *in, script_diag *diags); /* Frees diags */
const script_program *script_interp_current_program(const script_interp *in);
unsigned long script_interp_current_run(const script_interp *in); /* Serial of the running program, unique for each run of a program (unlike its address, which can be reused) */
const script_stmt *script_interp_current_statement(const script_interp *in);
int script_interp_depth(const script_interp *in);
const char *script_interp_module_current(const script_interp *in); /* Name of the module whose code runs, NULL: main script */
int script_interp_max_depth(const script_interp *in);
int script_interp_error_line(const script_interp *in); /* First error of the last top level run, as a line in that program (0: none) */

/* Static check of variables: names assigned anywhere in a program (and in programs it loads) are known.
 * Unknown names are errors, or warnings if names can be defined dynamically (eval). */
typedef struct script_names script_names;
script_names *script_names_new(void);
void script_names_add_program(script_names *n, const script_program *prog);
script_names *script_names_for_function(const script_names *n, const script_stmt *function); /* Copy with the parameters of function name(...) = { } */
void script_names_set_dynamic(script_names *n);
void script_names_add_module(script_names *n, const char *name, script_names *members); /* import name: takes members (names of the module) */
void script_names_set_isolated(script_names *n); /* Names of a module: variables of the running scope are not known */
int script_names_dynamic(const script_names *n);
size_t script_names_list(const script_names *n, const char * const **names);
void script_names_free(script_names *n);
int script_names_known(script_interp *in, const script_names *n, const char *name);
const script_expr *script_names_find_unknown(script_interp *in, const script_names *n, const script_expr *e);
void script_names_check_stmt(script_interp *in, const script_names *n, const script_stmt *stmt, const char *filename, script_diag **diags); /* Not nested statements */

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_INTERP_H
