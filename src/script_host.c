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
#include "jabs_debug.h"
#include "generic.h"
#include "message.h"
#include "script_command.h"
#include "script_host.h"
#include "script/parser.h"
#include "script_props.h"
#include "script_args.h"

static int host_ns_is_root(void *ctx, const char *name) {
    (void) ctx;
    return script_ns_is_root(name);
}

static int host_ns_get(void *ctx, script_interp *in, const script_path_segment *path, size_t n, script_value *out, char *err) {
    (void) in;
    return script_ns_get(ctx, path, n, out, err);
}

static int host_ns_set(void *ctx, script_interp *in, const script_path_segment *path, size_t n, const script_value *v, char *err) {
    (void) in;
    return script_ns_set(ctx, path, n, v, err);
}

static script_exec_status host_command(void *ctx, script_interp *in, const script_stmt *cmd) {
    script_session *s = ctx;
    script_command_status status = script_command_run(s, cmd);
    if(status >= 0) {
        return SCRIPT_EXEC_OK;
    }
    if(status == SCRIPT_COMMAND_EXIT) {
        return SCRIPT_EXEC_EXIT;
    }
    if(status == SCRIPT_COMMAND_NESTED_ERROR) {
        return SCRIPT_EXEC_ERROR;
    }
    script_interp_error(in, cmd->loc, "command \"%s\" failed (%s)", cmd->args[0].text, script_command_status_to_string(status));
    return SCRIPT_EXEC_ERROR;
}

static int host_abort_requested(void *ctx) {
    (void) ctx;
    return jabs_abort_requested();
}

static void host_on_statement(void *ctx, script_interp *in, const script_stmt *stmt) {
    script_session *s = ctx;
    if(s->statement_callback) {
        const script_command *c = NULL;
        if(stmt->kind == SCRIPT_STMT_COMMAND && stmt->n_args && stmt->args[0].kind == SCRIPT_ARG_WORD) {
            c = script_command_find(s->commands, stmt->args[0].text);
        }
        s->statement_callback(s->statement_callback_data, c, stmt->loc.line);
    }
    const script_program *prog = script_interp_current_program(in);
    if(!prog || script_interp_depth(in) < s->echo_depth_min) {
        return;
    }
    switch(stmt->kind) {
        case SCRIPT_STMT_IF:
        case SCRIPT_STMT_WHILE:
        case SCRIPT_STMT_FOR_RANGE:
        case SCRIPT_STMT_FOR_IN:
        case SCRIPT_STMT_BLOCK:
            return;
        default:
            break;
    }
    size_t start = stmt->loc.pos;
    if(start > prog->len) {
        return;
    }
    while(start > 0 && prog->text[start - 1] != '\n') {
        start--;
    }
    if(prog == s->echo_prog && start == s->echo_line_start) {
        return;
    }
    s->echo_prog = prog;
    s->echo_line_start = start;
    size_t end = start;
    while(end < prog->len && prog->text[end] != '\n' && prog->text[end] != '\r') {
        end++;
    }
    if(prog->filename) {
        jabs_message(MSG_INFO, "%s:%i %s%.*s\n", prog->filename, stmt->loc.line, PROMPT, (int)(end - start), prog->text + start);
    } else {
        jabs_message(MSG_INFO, "%s%.*s\n", PROMPT, (int)(end - start), prog->text + start);
    }
}

static void host_output(void *ctx, const char *text) {
    (void) ctx;
    jabs_message(MSG_IMPORTANT, "%s", text);
}

static void host_diagnostic(void *ctx, const script_diag *d) {
    (void) ctx;
    char *str = script_diag_format(d);
    jabs_message(d->severity == SCRIPT_DIAG_ERROR ? MSG_ERROR : (d->severity == SCRIPT_DIAG_WARNING ? MSG_WARNING : MSG_INFO), "%s\n", str);
    free(str);
}

typedef struct check_ctx {
    script_session *s;
    script_names *names;
    script_interp *in;
    script_diag **diags;
    const script_program *prog;
    char ***visited;
    size_t *n_visited;
    int depth;
} check_ctx;

static void check_file(check_ctx *cc, const script_stmt *load_stmt, const char *filename);

static const char *loaded_script(const script_command *c, const script_args *a, int *dynamic) { /* File of "load script" */
    *dynamic = 0;
    if(c->f != script_load_script || a->n == 0) {
        return NULL;
    }
    const script_argval *v = &a->v[0];
    if(v->src->kind == SCRIPT_ARG_EXPR) {
        *dynamic = 1;
        return NULL;
    }
    return v->str;
}

typedef struct check_visit {
    check_ctx *cc;
    const script_stmt *stmt;
} check_visit;

static void check_visit_cb(const script_command *c, const script_args *a, void *data) {
    check_visit *cv = data;
    int dynamic;
    const char *file = loaded_script(c, a, &dynamic);
    if(file && !dynamic) {
        check_file(cv->cc, cv->stmt, file);
    }
}

static void check_stmt(const script_stmt *stmt, void *data) {
    check_ctx *cc = data;
    script_names_check_stmt(cc->in, cc->names, stmt, cc->prog->filename, cc->diags);
    if(stmt->kind != SCRIPT_STMT_COMMAND || stmt->n_args == 0) {
        return;
    }
    check_visit cv = {cc, stmt};
    script_check_command(cc->s, cc->names, stmt, cc->prog->filename, cc->diags, NULL, check_visit_cb, &cv);
}

static void check_program(check_ctx *cc) {
    script_stmt_walk(cc->prog->body, check_stmt, cc);
}

typedef struct names_ctx {
    script_session *s;
    script_names *names;
    char ***visited;
    size_t *n_visited;
    int depth;
    int max_depth;
} names_ctx;

static void names_collect_file(names_ctx *nc, const char *filename);

static void names_visit_cb(const script_command *c, const script_args *a, void *data) {
    names_ctx *nc = data;
    int dynamic;
    const char *file = loaded_script(c, a, &dynamic);
    if(dynamic) {
        script_names_set_dynamic(nc->names);
    } else if(file) {
        names_collect_file(nc, file);
    }
}

static void names_collect_cb(const script_stmt *stmt, void *data) { /* Variables of loaded scripts are known too */
    names_ctx *nc = data;
    if(stmt->kind == SCRIPT_STMT_COMMAND) {
        script_check_command(nc->s, NULL, stmt, NULL, NULL, NULL, names_visit_cb, nc);
    }
}

static void names_collect_file(names_ctx *nc, const char *filename) {
    for(size_t i = 0; i < *nc->n_visited; i++) {
        if(strcmp((*nc->visited)[i], filename) == 0) {
            return;
        }
    }
    if(nc->depth + 1 >= nc->max_depth) {
        return;
    }
    *nc->visited = realloc(*nc->visited, sizeof(char *) * (*nc->n_visited + 1));
    (*nc->visited)[(*nc->n_visited)++] = strdup(filename);
    size_t len;
    char *text = script_read_file(filename, &len);
    if(!text) {
        script_names_set_dynamic(nc->names);
        return;
    }
    script_diag *diags = NULL;
    script_program *prog = script_parse(text, len, filename, &diags);
    free(text);
    script_diag_free(diags);
    if(prog) {
        script_names_add_program(nc->names, prog);
        names_ctx nested = *nc;
        nested.depth++;
        script_stmt_walk(prog->body, names_collect_cb, &nested);
        script_program_free(prog);
    }
}

static script_names *names_collect(script_session *s, script_interp *in, const script_program *prog) {
    script_names *names = script_names_new();
    script_names_add_program(names, prog);
    char **visited = NULL;
    size_t n_visited = 0;
    if(prog->filename) {
        visited = malloc(sizeof(char *));
        visited[n_visited++] = strdup(prog->filename);
    }
    names_ctx nc = {.s = s, .names = names, .visited = &visited, .n_visited = &n_visited, .depth = script_interp_depth(in), .max_depth = script_interp_max_depth(in)};
    script_stmt_walk(prog->body, names_collect_cb, &nc);
    for(size_t i = 0; i < n_visited; i++) {
        free(visited[i]);
    }
    free(visited);
    return names;
}

static void check_file(check_ctx *cc, const script_stmt *load_stmt, const char *filename) {
    if(cc->depth + 1 >= script_interp_max_depth(cc->in)) {
        return;
    }
    for(size_t i = 0; i < *cc->n_visited; i++) {
        if(strcmp((*cc->visited)[i], filename) == 0) {
            return;
        }
    }
    *cc->visited = realloc(*cc->visited, sizeof(char *) * (*cc->n_visited + 1));
    (*cc->visited)[(*cc->n_visited)++] = strdup(filename);
    size_t len;
    char *text = script_read_file(filename, &len);
    if(!text) { /* Checked at runtime instead */
        return;
    }
    script_diag *diags = NULL;
    script_program *prog = script_parse(text, len, filename, &diags);
    free(text);
    if(!prog) {
        return;
    }
    check_ctx nested = *cc;
    nested.diags = &diags;
    nested.prog = prog;
    nested.depth = cc->depth + 1;
    if(!script_diag_count(diags, SCRIPT_DIAG_ERROR)) {
        check_program(&nested);
    }
    if(script_diag_count(diags, SCRIPT_DIAG_ERROR)) {
        script_diag_append(cc->diags, diags);
        script_diag_add(cc->diags, SCRIPT_DIAG_NOTE, cc->prog->filename, load_stmt->loc, "errors in script \"%s\" loaded here", filename);
    } else {
        script_diag_append(cc->diags, diags);
    }
    script_program_free(prog);
}

static void host_check(void *ctx, script_interp *in, const script_program *prog, script_diag **diags) {
    char **visited = NULL;
    size_t n_visited = 0;
    script_names *names = names_collect(ctx, in, prog);
    check_ctx cc = {.s = ctx, .names = names, .in = in, .diags = diags, .prog = prog, .visited = &visited, .n_visited = &n_visited, .depth = script_interp_depth(in)};
    if(prog->filename) {
        visited = malloc(sizeof(char *));
        visited[n_visited++] = strdup(prog->filename);
    }
    check_program(&cc);
    for(size_t i = 0; i < n_visited; i++) {
        free(visited[i]);
    }
    free(visited);
    script_names_free(names);
}

script_interp *script_host_interp_new(script_session *s) {
    script_host host = {
        .ctx = s,
        .command = host_command,
        .ns_is_root = host_ns_is_root,
        .ns_get = host_ns_get,
        .ns_set = host_ns_set,
        .abort_requested = host_abort_requested,
        .on_statement = host_on_statement,
        .output = host_output,
        .diagnostic = host_diagnostic,
        .check = host_check
    };
    script_interp *in = script_interp_new(&host);
    script_interp_set_max_depth(in, SCRIPT_FILES_NESTED_MAX);
    return in;
}

script_command_status script_exec_status_to_command_status(script_exec_status st) {
    switch(st) {
        case SCRIPT_EXEC_OK:
        case SCRIPT_EXEC_BREAK:
        case SCRIPT_EXEC_CONTINUE:
            return SCRIPT_COMMAND_SUCCESS;
        case SCRIPT_EXEC_EXIT:
            return SCRIPT_COMMAND_EXIT;
        default:
            break;
    }
    return SCRIPT_COMMAND_FAILURE;
}
