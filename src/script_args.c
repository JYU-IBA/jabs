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
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include "generic.h"
#include "message.h"
#include "simulation.h"
#include "script_command.h"
#include "script_args.h"

typedef struct walk {
    script_session *s;
    const script_stmt *st;
    script_bind_ctx ctx;
    script_arg_role *roles;
    void (*visit)(const script_command *c, const script_args *a, void *data);
    void *data;
    int errors;
} walk;

static void set_role(const walk *w, size_t i, script_arg_role role) {
    if(w->roles && i < w->st->n_args) {
        w->roles[i] = role;
    }
}

static void error_at(walk *w, size_t i, const char *fmt, ...) {
    w->errors++;
    set_role(w, i, SCRIPT_ROLE_ERROR);
    char msg[8192];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof(msg), fmt, ap);
    va_end(ap);
    script_loc loc = i < w->st->n_args ? w->st->args[i].loc : w->st->loc;
    script_diag_add(w->ctx.diags, SCRIPT_DIAG_ERROR, w->ctx.filename, loc, "%s", msg);
}

static int is_word(const script_arg *a) {
    return a && a->kind == SCRIPT_ARG_WORD;
}

static int is_command(const char *word, void *data) {
    return script_command_find(data, word) != NULL;
}

static int command_matches(const script_command *list, const char *name, const script_command **found) {
    int n = 0;
    *found = NULL;
    size_t len = strlen(name);
    for(const script_command *c = list; c; c = c->next) {
        if(strncmp(c->name, name, len) == 0) {
            if(strlen(c->name) == len) {
                *found = c;
                return 1;
            }
            n++;
            *found = c;
        }
    }
    return n;
}

static char *list_names(const script_command *list, const char *prefix) { /* For messages, wrapped if long */
    char *names = NULL;
    size_t len = prefix ? strlen(prefix) : 0;
    for(const script_command *c = list; c; c = c->next) {
        if(!prefix || strncmp(c->name, prefix, len) == 0) {
            script_list_add(&names, c->name);
        }
    }
    char *wrapped = script_list_wrap(names);
    free(names);
    return wrapped;
}

static void path_append(char *path, size_t size, const char *name) {
    size_t len = strlen(path);
    snprintf(path + len, size - len, "%s%s", len ? " " : "", name);
}

static script_command_status walk_run(walk *w) {
    const script_stmt *st = w->st;
    const script_command *cmds = w->s->commands, *parent = NULL, *last = NULL;
    char path[256] = "", path_parent[256] = "", expected[4096] = "";
    size_t i = 0;
    script_command_status status = SCRIPT_COMMAND_SUCCESS;
    while(i < st->n_args && status >= 0) {
        const script_arg *a = &st->args[i];
        if(a->kind != SCRIPT_ARG_WORD) {
            if(last) {
                error_at(w, i, "unexpected argument after \"%s\"%s%s", last->name, expected[0] ? ", expected " : "", expected);
            } else {
                error_at(w, i, parent ? "expected an option of \"%s\"" : "expected a command name", parent ? parent->name : "");
            }
            break;
        }
        const script_command *c;
        int n = command_matches(cmds, a->text, &c);
        if(n != 1) {
            char *names = list_names(cmds, n ? a->text : NULL);
            if(n == 0 && last && expected[0]) {
                error_at(w, i, "\"%s\" is not a valid %s", a->text, expected);
            } else if(n == 0 && last) {
                error_at(w, i, "unexpected \"%s\" after \"%s\"", a->text, last->name);
            } else if(n == 0 && parent) {
                error_at(w, i, "\"%s\" is not an option of \"%s\". Options:%s", a->text, parent->name, names);
            } else if(n == 0) {
                error_at(w, i, "unknown command \"%s\"", a->text);
            } else {
                error_at(w, i, "ambiguous %s \"%s\". Matches:%s", parent ? "option" : "command", a->text, names);
            }
            free(names);
            break;
        }
        set_role(w, i, c->prop ? SCRIPT_ROLE_PROPERTY : (parent ? SCRIPT_ROLE_OPTION : SCRIPT_ROLE_COMMAND));
        i++;
        snprintf(path, sizeof(path), "%s", path_parent);
        path_append(path, sizeof(path), c->name);
        const script_command *sub;
        if(c->subcommands && i < st->n_args && is_word(&st->args[i]) && command_matches(c->subcommands, st->args[i].text, &sub) == 1) {
            parent = c;
            cmds = c->subcommands;
            last = NULL;
            snprintf(path_parent, sizeof(path_parent), "%s", path);
            continue;
        }
        if(!c->f) {
            char *names = list_names(c->subcommands, NULL);
            if(i < st->n_args) {
                error_at(w, i, "\"%s\" is not an option of \"%s\". Options:%s", st->args[i].text, c->name, names);
            } else {
                error_at(w, i - 1, "\"%s\" needs more. Options:%s", c->name, names);
            }
            free(names);
            break;
        }
        script_args args = {.cmd = c};
        int errors = script_args_bind_partial(&w->ctx, c->args, st->args, st->n_args, &i, is_command, (void *)cmds, w->roles, expected, sizeof(expected), &args);
        args.cmd = c;
        if(errors) {
            w->errors += errors;
            char *usage = script_args_usage(c->args);
            script_diag_add(w->ctx.diags, SCRIPT_DIAG_NOTE, w->ctx.filename, a->loc, "usage: %s%s%s", path, usage[0] ? " " : "", usage);
            free(usage);
            script_args_free(&args);
            break;
        }
        if(w->ctx.check) {
            if(w->visit) {
                w->visit(c, &args, w->data);
            }
        } else {
            if(*w->ctx.diags) { /* Warnings */
                script_interp_report(w->ctx.in, *w->ctx.diags);
                *w->ctx.diags = NULL;
            }
            status = c->f(w->s, &args);
            w->ctx.sim = w->s->fit->sim; /* Could change, e.g. reset */
        }
        script_args_free(&args);
        last = c;
    }
    if(w->errors) {
        return SCRIPT_COMMAND_FAILURE;
    }
    return status;
}

script_command_status script_command_run(script_session *s, const script_stmt *stmt) {
    script_diag *diags = NULL;
    const script_program *prog = script_interp_current_program(s->interp);
    walk w = {.s = s, .st = stmt,
              .ctx = {.jibal = s->jibal, .in = s->interp, .sim = s->fit->sim, .filename = prog ? prog->filename : NULL, .diags = &diags}};
    script_command_status status = walk_run(&w);
    script_interp_report(s->interp, diags);
    if(w.errors) {
        return SCRIPT_COMMAND_NESTED_ERROR; /* Already reported */
    }
    return status;
}

int script_check_command(const script_session *s, script_interp *in, const script_names *names, const script_stmt *stmt, const char *filename, script_diag **diags,
                         script_arg_role *roles, void (*visit)(const script_command *c, const script_args *a, void *data), void *data) {
    if(roles) {
        for(size_t i = 0; i < stmt->n_args; i++) {
            roles[i] = SCRIPT_ROLE_NONE;
        }
    }
    script_diag *local = NULL;
    script_scope scope = {.block = stmt, .n_active = stmt->n_locals}; /* Locals visible at the command, the innermost last */
    walk w = {.s = (script_session *)s, .st = stmt, .roles = roles, .visit = visit, .data = data,
              .ctx = {.jibal = s->jibal, .in = in, .sim = s->fit->sim, .check = 1, .names = names, .filename = filename, .diags = diags ? diags : &local, .scope = stmt->n_locals ? &scope : NULL}};
    script_command_status status = walk_run(&w);
    script_diag_free(local);
    return status == SCRIPT_COMMAND_FAILURE ? 1 : 0;
}

void script_args_examples_help(char **out, const script_command *c) {
    if(!c->examples) {
        return;
    }
    int width = 0;
    for(const char *line = c->examples; *line;) {
        const char *end = strchr(line, '\n');
        size_t len = end ? (size_t)(end - line) : strlen(line);
        const char *hash = memchr(line, '#', len);
        size_t code_len = hash ? (size_t)(hash - line) : len;
        while(code_len && line[code_len - 1] == ' ') {
            code_len--;
        }
        width = JABS_MAX(width, (int)code_len);
        line += len + (end ? 1 : 0);
    }
    asprintf_append(out, "Examples:\n");
    for(const char *line = c->examples; *line;) {
        const char *end = strchr(line, '\n');
        size_t len = end ? (size_t)(end - line) : strlen(line);
        const char *hash = memchr(line, '#', len);
        size_t code_len = hash ? (size_t)(hash - line) : len;
        while(code_len && line[code_len - 1] == ' ') {
            code_len--;
        }
        if(hash) {
            asprintf_append(out, "  %-*.*s  %.*s\n", width, (int)code_len, line, (int)(len - (size_t)(hash - line)), hash);
        } else {
            asprintf_append(out, "  %.*s\n", (int)code_len, line);
        }
        line += len + (end ? 1 : 0);
    }
}

void script_args_help(char **out, const script_command *c, const char *path) {
    char *usage = script_args_usage(c->args);
    asprintf_append(out, "Usage: %s%s", path, usage[0] ? " " : "");
    script_help_wrap(out, 8 + strlen(path), 4, usage);
    free(usage);
    if(c->help_text) {
        script_help_wrap(out, 0, 0, c->help_text);
    }
    script_args_keys_help(out, c->args);
    script_args_examples_help(out, c);
    if(c->subcommands) {
        asprintf_append(out, "Subcommands:\n");
        script_commands_help(out, c->subcommands);
    }
}
