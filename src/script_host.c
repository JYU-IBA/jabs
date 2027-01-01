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
#include "script_functions.h"
#include "script_args.h"
#include "script/lexer.h"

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

static int host_uncertainty(void *ctx, script_interp *in, const script_expr *e, script_value *out, char *err) {
    return script_ns_uncertainty(ctx, in, e, out, err);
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
    if(!s->echo || !prog || script_interp_depth(in) < s->echo_depth_min || script_interp_module_current(in)) { /* Modules are not echoed */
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
    unsigned long run = script_interp_current_run(in);
    if(run == s->echo_run && start == s->echo_line_start) { /* Statements on a line already echoed */
        return;
    }
    s->echo_run = run;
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

typedef struct hl_list {
    const char *text;
    script_hl_span *spans;
    size_t n, size;
} hl_list;

typedef struct check_ctx {
    script_session *s;
    hl_list *hl; /* Highlighting, top level only */
    int check; /* Diagnostics */
    script_names *names;
    script_interp *in;
    script_interp *mem; /* Interpreter of the session: its names (left by the last run) are highlighted as known, not used by checks */
    script_diag **diags;
    const script_program *prog;
    char ***visited;
    size_t *n_visited;
    int depth;
    int warn_missing; /* Missing loaded scripts (not when running, they can be created by the script) */
} check_ctx;

static void check_file(check_ctx *cc, const script_stmt *load_stmt, script_loc loc, const char *filename);
static void check_module(check_ctx *cc, const script_stmt *import_stmt);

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
        check_file(cv->cc, cv->stmt, a->v[0].src->loc, file);
    }
}

static void hl_stmt(const check_ctx *cc, const script_stmt *st, const script_arg_role *roles);

static void check_stmt(const script_stmt *stmt, void *data) {
    check_ctx *cc = data;
    if(cc->check) {
        script_names_check_stmt(cc->in, cc->names, stmt, cc->prog->filename, cc->diags);
    }
    script_arg_role *roles = NULL;
    if(cc->s && stmt->kind == SCRIPT_STMT_COMMAND && stmt->n_args) {
        if(cc->hl) {
            roles = calloc(stmt->n_args, sizeof(script_arg_role));
        }
        check_visit cv = {cc, stmt};
        script_check_command(cc->s, cc->in, cc->names, stmt, cc->prog->filename, cc->diags, roles, cc->check ? check_visit_cb : NULL, &cv);
    }
    if(cc->hl) {
        hl_stmt(cc, stmt, roles);
    }
    free(roles);
}

static void check_walk(check_ctx *cc, const script_stmt *stmt) { /* Like script_stmt_walk(), parameters are known in function bodies */
    if(!stmt) {
        return;
    }
    check_stmt(stmt, cc);
    if(stmt->kind == SCRIPT_STMT_IMPORT && cc->check) {
        check_module(cc, stmt);
        return;
    }
    if(stmt->kind == SCRIPT_STMT_FUNCTION_BLOCK) {
        check_ctx fc = *cc;
        fc.names = script_names_for_function(cc->names, stmt);
        check_walk(&fc, stmt->body);
        script_names_free(fc.names);
        return;
    }
    check_walk(cc, stmt->then_s);
    check_walk(cc, stmt->else_s);
    check_walk(cc, stmt->body);
    for(size_t i = 0; i < stmt->n_stmts; i++) {
        check_walk(cc, stmt->stmts[i]);
    }
}

static void check_program(check_ctx *cc) {
    check_walk(cc, cc->prog->body);
}

typedef struct names_ctx {
    script_session *s;
    script_interp *in;
    script_names *names;
    const char *filename; /* Of the program, modules are looked for in its directory */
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

static script_names *names_collect_depth(script_session *s, script_interp *in, const script_program *prog, int depth);

static void names_collect_module(names_ctx *nc, const script_stmt *stmt) { /* import foo: names of foo.jbs are known as foo.x */
    script_names *members = NULL;
    char err[SCRIPT_ERR_LEN];
    char *file = nc->depth + 1 < nc->max_depth ? script_interp_module_file(nc->in, nc->filename, stmt->names[0], err) : NULL;
    size_t len;
    char *text = file ? script_read_file(file, &len) : NULL;
    if(text) {
        script_diag *diags = NULL;
        script_program *prog = script_parse(text, len, file, &diags);
        script_diag_free(diags);
        if(prog) {
            members = names_collect_depth(nc->s, nc->in, prog, nc->depth + 1);
            script_program_free(prog);
        }
    }
    free(text);
    free(file);
    if(!members) { /* Not found (an error when checked) or too deep: anything goes */
        members = script_names_new();
        script_names_set_dynamic(members);
    }
    script_names_add_module(nc->names, stmt->var, members);
}

static void names_collect_cb(const script_stmt *stmt, void *data) { /* Variables of loaded scripts are known too */
    names_ctx *nc = data;
    if(stmt->kind == SCRIPT_STMT_IMPORT) {
        names_collect_module(nc, stmt);
        return;
    }
    if(stmt->kind == SCRIPT_STMT_COMMAND) {
        script_check_command(nc->s, nc->in, NULL, stmt, NULL, NULL, NULL, names_visit_cb, nc);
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
        nested.filename = filename;
        nested.depth++;
        script_stmt_walk(prog->body, names_collect_cb, &nested);
        script_program_free(prog);
    }
}

static script_names *names_collect(script_session *s, script_interp *in, const script_program *prog) {
    return names_collect_depth(s, in, prog, script_interp_depth(in));
}

static script_names *names_collect_depth(script_session *s, script_interp *in, const script_program *prog, int depth) {
    script_names *names = script_names_new();
    script_names_add_program(names, prog);
    char **visited = NULL;
    size_t n_visited = 0;
    if(prog->filename) {
        visited = malloc(sizeof(char *));
        visited[n_visited++] = strdup(prog->filename);
    }
    names_ctx nc = {.s = s, .in = in, .names = names, .filename = prog->filename, .visited = &visited, .n_visited = &n_visited, .depth = depth, .max_depth = script_interp_max_depth(in)};
    script_stmt_walk(prog->body, names_collect_cb, &nc);
    for(size_t i = 0; i < n_visited; i++) {
        free(visited[i]);
    }
    free(visited);
    return names;
}

static void check_file(check_ctx *cc, const script_stmt *load_stmt, script_loc loc, const char *filename) {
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
    if(!text) {
        if(cc->warn_missing) {
            script_diag_add(cc->diags, SCRIPT_DIAG_WARNING, cc->prog->filename, loc, "script \"%s\" not found, not checked", filename);
        }
        return;
    }
    script_diag *diags = NULL;
    script_program *prog = script_parse(text, len, filename, &diags);
    free(text);
    if(!prog) {
        return;
    }
    check_ctx nested = *cc;
    nested.hl = NULL;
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

static void check_module(check_ctx *cc, const script_stmt *import_stmt) { /* With the names of the module only */
    if(cc->depth + 1 >= script_interp_max_depth(cc->in)) {
        return;
    }
    char err[SCRIPT_ERR_LEN];
    char *file = script_interp_module_file(cc->in, cc->prog->filename, import_stmt->names[0], err);
    if(!file) {
        script_diag_add(cc->diags, SCRIPT_DIAG_ERROR, cc->prog->filename, import_stmt->loc, "%s", err);
        return;
    }
    for(size_t i = 0; i < *cc->n_visited; i++) {
        if(strcmp((*cc->visited)[i], file) == 0) { /* Checked, or circular (an error when imported) */
            free(file);
            return;
        }
    }
    *cc->visited = realloc(*cc->visited, sizeof(char *) * (*cc->n_visited + 1));
    (*cc->visited)[(*cc->n_visited)++] = strdup(file);
    size_t len;
    char *text = script_read_file(file, &len);
    if(!text) {
        script_diag_add(cc->diags, SCRIPT_DIAG_ERROR, cc->prog->filename, import_stmt->loc, "can not read module file \"%s\"", file);
        free(file);
        return;
    }
    script_diag *diags = NULL;
    script_program *prog = script_parse(text, len, file, &diags);
    free(text);
    if(prog && !prog->module && !prog->incomplete) {
        script_diag_add(cc->diags, SCRIPT_DIAG_ERROR, cc->prog->filename, import_stmt->loc, "\"%s\" is not a module (a module starts with a module declaration, e.g. module {version: \"1.0\"})", file);
        script_program_free(prog);
        prog = NULL;
    }
    free(file);
    if(!prog) {
        script_diag_free(diags);
        return;
    }
    check_ctx nested = *cc;
    nested.hl = NULL;
    nested.diags = &diags;
    nested.prog = prog;
    nested.depth = cc->depth + 1;
    nested.names = names_collect_depth(cc->s, cc->in, prog, nested.depth);
    script_names_set_isolated(nested.names);
    if(!script_diag_count(diags, SCRIPT_DIAG_ERROR)) {
        check_program(&nested);
    }
    int errors = (int)script_diag_count(diags, SCRIPT_DIAG_ERROR);
    script_diag_append(cc->diags, diags);
    if(errors) {
        script_diag_add(cc->diags, SCRIPT_DIAG_NOTE, cc->prog->filename, import_stmt->loc, "errors in module %s imported here", import_stmt->var);
    }
    script_names_free(nested.names);
    script_program_free(prog);
}

static void host_check(void *ctx, script_interp *in, const script_program *prog, script_diag **diags) {
    char **visited = NULL;
    size_t n_visited = 0;
    script_names *names = names_collect(ctx, in, prog);
    check_ctx cc = {.s = ctx, .check = 1, .names = names, .in = in, .diags = diags, .prog = prog, .visited = &visited, .n_visited = &n_visited, .depth = script_interp_depth(in)};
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

static char *user_modules_dir(void) { /* ~/.jabs/modules, %APPDATA%\\jabs\\modules on Windows (as JIBAL does for its files) */
#ifdef _WIN32
    const char *base = getenv("APPDATA");
    const char *sub = "\\jabs\\modules";
#else
    const char *base = getenv("HOME");
    const char *sub = "/.jabs/modules";
#endif
    char *dir = NULL;
    if(!base || !*base || asprintf(&dir, "%s%s", base, sub) < 0) {
        return NULL;
    }
    return dir;
}

script_interp *script_host_interp_new(script_session *s) {
    script_host host = {
        .ctx = s,
        .command = host_command,
        .ns_is_root = host_ns_is_root,
        .uncertainty = host_uncertainty,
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
    script_functions_register(in);
    char *modules = user_modules_dir();
    if(modules) {
        script_interp_module_dirs_add(in, modules);
        free(modules);
    }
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

static void hl_add(hl_list *h, size_t pos, size_t len, script_hl_class cls) {
    if(len == 0) {
        return;
    }
    if(h->n == h->size) {
        h->size = h->size ? 2 * h->size : 256;
        h->spans = realloc(h->spans, sizeof(script_hl_span) * h->size);
    }
    h->spans[h->n++] = (script_hl_span) {.pos = pos, .len = len, .cls = cls};
}

static void hl_lexical(hl_list *h, const char *text, size_t len) { /* Comments, strings and keywords */
    script_lexer lx;
    script_lexer_init(&lx, text, len);
    int stmt_start = 1;
    while(1) {
        script_token t;
        size_t pos_before = lx.pos;
        script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
        script_token_type type = t.type;
        const char *w = text + t.loc.pos;
        switch(type) {
            case SCRIPT_TOK_COMMENT:
                hl_add(h, t.loc.pos, t.loc.len, SCRIPT_HL_COMMENT);
                break;
            case SCRIPT_TOK_STRING:
                hl_add(h, t.loc.pos, t.loc.len, SCRIPT_HL_STRING);
                stmt_start = 0;
                break;
            case SCRIPT_TOK_NEWLINE:
            case SCRIPT_TOK_SEMICOLON:
            case SCRIPT_TOK_LBRACE:
            case SCRIPT_TOK_RBRACE:
                stmt_start = 1;
                break;
            case SCRIPT_TOK_WORD:
            case SCRIPT_TOK_IDENT:
                if(stmt_start && t.loc.len == 3 && strncmp(w, "REM", 3) == 0) {
                    script_lexer_skip_to_eol(&lx);
                    hl_add(h, t.loc.pos, lx.pos - t.loc.pos, SCRIPT_HL_COMMENT);
                    break;
                }
                {
                    size_t kw_len = 0; /* "if(x > 1)" is one word */
                    while(kw_len < t.loc.len && script_is_ident_char(w[kw_len])) {
                        kw_len++;
                    }
                    if(kw_len < t.loc.len && w[kw_len] != '(') {
                        kw_len = t.loc.len;
                    }
                    stmt_start = kw_len > 0 && script_is_keyword(w, kw_len);
                    if(stmt_start) {
                        hl_add(h, t.loc.pos, kw_len, SCRIPT_HL_KEYWORD);
                    }
                }
                break;
            default:
                stmt_start = 0;
                break;
        }
        script_token_free(&t);
        if(type == SCRIPT_TOK_EOF || lx.pos <= pos_before) {
            break;
        }
    }
}

static void hl_expr(hl_list *h, const script_expr *e, const check_ctx *known);

static void hl_ns_base(hl_list *h, const script_expr *e, const check_ctx *known) { /* Indices of a namespace path, e.g. det[i].theta */
    if(!e) {
        return;
    }
    if(e->kind == SCRIPT_EXPR_MEMBER) {
        hl_ns_base(h, e->a, known);
    } else if(e->kind == SCRIPT_EXPR_INDEX) {
        hl_ns_base(h, e->a, known);
        hl_expr(h, e->b, known);
        hl_expr(h, e->c, known);
    }
}

static int is_constant(const char *name) {
    return strcmp(name, "true") == 0 || strcmp(name, "false") == 0;
}

static void hl_number(hl_list *h, script_loc loc) {
    hl_add(h, loc.pos, loc.len, SCRIPT_HL_NUMBER);
    script_lexer lx;
    script_lexer_init_at(&lx, h->text, loc.pos + loc.len, loc.pos, loc.line, loc.col);
    script_token t;
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    if(t.type == SCRIPT_TOK_NUMBER && t.unit_len) {
        hl_add(h, t.unit_pos, t.unit_len, SCRIPT_HL_UNIT);
    }
    script_token_free(&t);
}

static void hl_expr(hl_list *h, const script_expr *e, const check_ctx *known) { /* known: only names known to be variables are highlighted (words of commands) */
    if(!e) {
        return;
    }
    switch(e->kind) {
        case SCRIPT_EXPR_LITERAL:
            if(e->val.type == SCRIPT_VALUE_STRING) {
                hl_add(h, e->loc.pos, e->loc.len, SCRIPT_HL_STRING);
            } else {
                hl_number(h, e->loc);
            }
            return;
        case SCRIPT_EXPR_VAR:
            if(is_constant(e->name)) {
                hl_add(h, e->loc.pos, e->loc.len, SCRIPT_HL_NUMBER);
            } else if(!known || (known->in && known->names && script_names_known(known->in, known->names, e->name)) || (known->mem && script_names_known(known->mem, NULL, e->name))) {
                hl_add(h, e->loc.pos, e->loc.len, SCRIPT_HL_VARIABLE);
            }
            return;
        case SCRIPT_EXPR_MEMBER:
            hl_add(h, e->loc.pos, e->loc.len, SCRIPT_HL_NAMESPACE);
            hl_ns_base(h, e->a, known);
            return;
        case SCRIPT_EXPR_CALL:
            hl_add(h, e->loc.pos, e->name ? strlen(e->name) : 0, SCRIPT_HL_FUNCTION);
            break;
        default:
            break;
    }
    hl_expr(h, e->a, known);
    hl_expr(h, e->b, known);
    hl_expr(h, e->c, known);
    for(size_t i = 0; i < e->n_args; i++) {
        hl_expr(h, e->args[i], known);
    }
}

static void hl_word_part(hl_list *h, const check_ctx *cc, const script_scope *scope, script_loc loc, size_t start, size_t end) { /* Words are values or expressions (e.g. E*1.1) */
    script_diag *diags = NULL;
    int col = loc.col + (int)(start - loc.pos);
    script_expr *e = start < end ? script_parse_expression_scoped(h->text, start, end, loc.line, col, NULL, &diags, scope) : NULL;
    if(e && !diags) {
        hl_expr(h, e, cc);
    }
    script_expr_free(e);
    script_diag_free(diags);
}

static void hl_word(hl_list *h, const check_ctx *cc, const script_scope *scope, const script_arg *a) {
    const char *w = h->text + a->loc.pos;
    size_t len = a->loc.len;
    if(len >= 2 && w[0] == '[' && w[len - 1] == ']') { /* Range */
        const char *colon = memchr(w, ':', len);
        if(colon) {
            size_t c = a->loc.pos + (size_t)(colon - w);
            hl_word_part(h, cc, scope, a->loc, a->loc.pos + 1, c);
            hl_word_part(h, cc, scope, a->loc, c + 1, a->loc.pos + len - 1);
        }
        return;
    }
    hl_word_part(h, cc, scope, a->loc, a->loc.pos, a->loc.pos + len);
}

static script_hl_class hl_role_class(script_arg_role role) {
    switch(role) {
        case SCRIPT_ROLE_COMMAND:
            return SCRIPT_HL_COMMAND;
        case SCRIPT_ROLE_OPTION:
            return SCRIPT_HL_SUBCOMMAND;
        case SCRIPT_ROLE_PROPERTY:
            return SCRIPT_HL_PROPERTY;
        case SCRIPT_ROLE_KEYWORD:
            return SCRIPT_HL_KEY;
        default:
            break;
    }
    return SCRIPT_HL_NONE;
}

static void hl_stmt(const check_ctx *cc, const script_stmt *st, const script_arg_role *roles) {
    hl_list *h = cc->hl;
    switch(st->kind) {
        case SCRIPT_STMT_COMMAND: {
            script_scope scope = {.block = st, .n_active = st->n_locals}; /* Local variables visible at the command */
            for(size_t i = 0; i < st->n_args; i++) {
                const script_arg *a = &st->args[i];
                script_hl_class cls = hl_role_class(roles ? roles[i] : SCRIPT_ROLE_NONE);
                if(cls == SCRIPT_HL_NONE) {
                    hl_add(h, a->loc.pos, a->loc.len, SCRIPT_HL_NONE); /* Overrides lexical keywords, e.g. "set det name if" */
                    if(a->kind == SCRIPT_ARG_STRING) {
                        hl_add(h, a->loc.pos, a->loc.len, SCRIPT_HL_STRING);
                    } else if(a->kind == SCRIPT_ARG_EXPR) {
                        hl_expr(h, a->expr, NULL);
                    } else if(!roles || i > 0) {
                        hl_word(h, cc, st->n_locals ? &scope : NULL, a);
                    }
                    continue;
                }
                hl_add(h, a->loc.pos, a->loc.len, cls);
            }
            break;
        }
        case SCRIPT_STMT_ASSIGN:
            hl_expr(h, st->target, NULL);
            hl_expr(h, st->value, NULL);
            break;
        case SCRIPT_STMT_FUNCTION:
            hl_add(h, st->loc.pos, strlen(st->var), SCRIPT_HL_FUNCTION);
            hl_expr(h, st->value, NULL);
            break;
        case SCRIPT_STMT_FUNCTION_BLOCK: { /* function name(...) */
            size_t pos = st->loc.pos + strlen("function");
            while(h->text[pos] == ' ' || h->text[pos] == '\t') {
                pos++;
            }
            hl_add(h, pos, strlen(st->var), SCRIPT_HL_FUNCTION);
            break;
        }
        case SCRIPT_STMT_RETURN:
        case SCRIPT_STMT_CALL:
            hl_expr(h, st->value, NULL);
            break;
        case SCRIPT_STMT_LABEL: /* name: */
            hl_add(h, st->loc.pos, st->loc.len, SCRIPT_HL_KEYWORD);
            break;
        case SCRIPT_STMT_IF:
        case SCRIPT_STMT_WHILE:
            hl_expr(h, st->cond, NULL);
            break;
        case SCRIPT_STMT_FOR_RANGE:
            hl_expr(h, st->start, NULL);
            hl_expr(h, st->end, NULL);
            hl_expr(h, st->step, NULL);
            break;
        case SCRIPT_STMT_FOR_IN:
            hl_expr(h, st->list, NULL);
            break;
        case SCRIPT_STMT_PRINT:
            for(size_t i = 0; i < st->n_exprs; i++) {
                hl_expr(h, st->exprs[i], NULL);
            }
            break;
        case SCRIPT_STMT_EVAL:
        case SCRIPT_STMT_EXIT:
            hl_expr(h, st->value, NULL);
            break;
        default:
            break;
    }
}

script_analysis *script_analyze(script_session *s, const char *text, size_t len, const char *filename, int check) {
    script_analysis *an = calloc(1, sizeof(script_analysis));
    if(!an) {
        return NULL;
    }
    hl_list h = {.text = text};
    hl_lexical(&h, text, len);
    script_diag *diags = NULL;
    script_program *prog = script_parse(text, len, filename, &diags);
    check = check && s && !script_diag_count(diags, SCRIPT_DIAG_ERROR); /* Like running, checks need a valid program */
    script_interp *in = s ? script_host_interp_new(s) : NULL; /* Like a fresh run: no variables from earlier runs */
    script_names *names;
    if(check) {
        names = names_collect(s, in, prog);
        for(size_t i = 0; i < s->n_evals; i++) { /* Variables defined with -e */
            script_program *ep = script_parse(s->evals[i], strlen(s->evals[i]), "-e", NULL);
            if(ep) {
                script_names_add_program(names, ep);
            }
            script_program_free(ep);
        }
    } else {
        names = script_names_new();
        script_names_add_program(names, prog);
    }
    char **visited = NULL;
    size_t n_visited = 0;
    if(filename) {
        visited = malloc(sizeof(char *));
        visited[n_visited++] = strdup(filename);
    }
    script_diag *check_diags = NULL;
    check_ctx cc = {.s = s, .hl = &h, .check = check, .names = names, .in = in, .mem = s ? s->interp : NULL, .diags = &check_diags, .prog = prog,
                    .visited = &visited, .n_visited = &n_visited, .depth = in ? script_interp_depth(in) : 0, .warn_missing = 1};
    check_program(&cc);
    if(check) {
        script_diag_append(&diags, check_diags);
    } else {
        script_diag_free(check_diags);
    }
    for(size_t i = 0; i < n_visited; i++) {
        free(visited[i]);
    }
    free(visited);
    script_names_free(names);
    script_program_free(prog);
    script_interp_free(in);
    an->spans = h.spans;
    an->n_spans = h.n;
    an->diags = diags;
    return an;
}

void script_analysis_free(script_analysis *an) {
    if(!an) {
        return;
    }
    free(an->spans);
    script_diag_free(an->diags);
    free(an);
}
