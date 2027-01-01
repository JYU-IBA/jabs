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
#include <stdarg.h>
#include <ctype.h>
#include "ast.h"

script_expr *script_expr_new(script_expr_kind kind, script_loc loc) {
    script_expr *e = calloc(1, sizeof(script_expr));
    e->kind = kind;
    e->loc = loc;
    e->val = script_value_none();
    return e;
}

void script_expr_free(script_expr *e) {
    if(!e) {
        return;
    }
    script_value_free(&e->val);
    free(e->name);
    script_expr_free(e->a);
    script_expr_free(e->b);
    script_expr_free(e->c);
    for(size_t i = 0; i < e->n_args; i++) {
        script_expr_free(e->args[i]);
    }
    free(e->args);
    script_shape_release(e->shape);
    script_shape_release(e->cache.shape);
    free(e);
}

script_expr *script_expr_clone(const script_expr *e) {
    if(!e) {
        return NULL;
    }
    script_expr *c = script_expr_new(e->kind, e->loc);
    c->val = script_value_copy(&e->val);
    c->name = e->name ? strdup(e->name) : NULL;
    c->op = e->op;
    c->a = script_expr_clone(e->a);
    c->b = script_expr_clone(e->b);
    c->c = script_expr_clone(e->c);
    c->is_range = e->is_range;
    if(e->n_args) {
        c->args = malloc(sizeof(script_expr *) * e->n_args);
        for(size_t i = 0; i < e->n_args; i++) {
            c->args[i] = script_expr_clone(e->args[i]);
        }
        c->n_args = e->n_args;
        c->shape = script_shape_ref(e->shape);
    }
    return c;
}

script_stmt *script_stmt_new(script_stmt_kind kind, script_loc loc) {
    script_stmt *s = calloc(1, sizeof(script_stmt));
    s->kind = kind;
    s->loc = loc;
    return s;
}

static char **strs_clone(char **v, size_t n) {
    if(!n) {
        return NULL;
    }
    char **c = malloc(sizeof(char *) * n);
    for(size_t i = 0; i < n; i++) {
        c[i] = strdup(v[i]);
    }
    return c;
}

script_stmt *script_stmt_clone(const script_stmt *s) {
    if(!s) {
        return NULL;
    }
    script_stmt *c = script_stmt_new(s->kind, s->loc);
    if(s->n_args) {
        c->args = calloc(s->n_args, sizeof(script_arg));
        for(size_t i = 0; i < s->n_args; i++) {
            c->args[i] = s->args[i];
            c->args[i].text = s->args[i].text ? strdup(s->args[i].text) : NULL;
            c->args[i].expr = script_expr_clone(s->args[i].expr);
        }
        c->n_args = s->n_args;
    }
    c->target = script_expr_clone(s->target);
    c->value = script_expr_clone(s->value);
    c->cond = script_expr_clone(s->cond);
    c->then_s = script_stmt_clone(s->then_s);
    c->else_s = script_stmt_clone(s->else_s);
    c->var = s->var ? strdup(s->var) : NULL;
    c->start = script_expr_clone(s->start);
    c->end = script_expr_clone(s->end);
    c->step = script_expr_clone(s->step);
    c->list = script_expr_clone(s->list);
    c->body = script_stmt_clone(s->body);
    if(s->n_stmts) {
        c->stmts = malloc(sizeof(script_stmt *) * s->n_stmts);
        for(size_t i = 0; i < s->n_stmts; i++) {
            c->stmts[i] = script_stmt_clone(s->stmts[i]);
        }
        c->n_stmts = s->n_stmts;
    }
    if(s->n_exprs) {
        c->exprs = malloc(sizeof(script_expr *) * s->n_exprs);
        for(size_t i = 0; i < s->n_exprs; i++) {
            c->exprs[i] = script_expr_clone(s->exprs[i]);
        }
        c->n_exprs = s->n_exprs;
    }
    c->names = strs_clone(s->names, s->n_names);
    c->n_names = s->n_names;
    c->exit_error = s->exit_error;
    c->incr = s->incr;
    c->is_private = s->is_private;
    int has_locals = s->kind == SCRIPT_STMT_BLOCK || s->kind == SCRIPT_STMT_COMMAND;
    c->locals = strs_clone(s->locals, has_locals ? s->n_locals : 0);
    c->ilocals = strs_clone(s->ilocals, has_locals ? s->n_locals : 0);
    c->n_locals = s->n_locals;
    return c;
}

void script_stmt_free(script_stmt *s) {
    if(!s) {
        return;
    }
    for(size_t i = 0; i < s->n_args; i++) {
        free(s->args[i].text);
        script_expr_free(s->args[i].expr);
    }
    free(s->args);
    script_expr_free(s->target);
    script_expr_free(s->value);
    script_expr_free(s->cond);
    script_stmt_free(s->then_s);
    script_stmt_free(s->else_s);
    free(s->var);
    script_expr_free(s->start);
    script_expr_free(s->end);
    script_expr_free(s->step);
    script_expr_free(s->list);
    script_stmt_free(s->body);
    for(size_t i = 0; i < s->n_stmts; i++) {
        script_stmt_free(s->stmts[i]);
    }
    free(s->stmts);
    for(size_t i = 0; i < s->n_exprs; i++) {
        script_expr_free(s->exprs[i]);
    }
    free(s->exprs);
    for(size_t i = 0; i < s->n_names; i++) {
        free(s->names[i]);
    }
    free(s->names);
    for(size_t i = 0; (s->kind == SCRIPT_STMT_BLOCK || s->kind == SCRIPT_STMT_COMMAND) && i < s->n_locals; i++) {
        free(s->locals[i]);
        free(s->ilocals[i]);
    }
    free(s->locals);
    free(s->ilocals);
    free(s);
}

const char *script_scope_find(const script_scope *sc, const char *name) {
    for(; sc; sc = sc->up) {
        size_t n = sc->n_active < sc->block->n_locals ? sc->n_active : sc->block->n_locals;
        for(size_t i = n; i-- > 0;) {
            if(strcmp(sc->block->locals[i], name) == 0) {
                return sc->block->ilocals[i];
            }
        }
    }
    return NULL;
}

int script_name_is_internal(const char *name) {
    return strchr(name, '@') != NULL;
}

static void internal_names_strip(char *msg) { /* "x@1f.2" is shown as "x" */
    char *w = msg;
    for(const char *r = msg; *r;) {
        if(*r == '@' && r > msg && (isalnum((unsigned char)r[-1]) || r[-1] == '_') && isxdigit((unsigned char)r[1])) {
            r++;
            while(isxdigit((unsigned char)*r)) {
                r++;
            }
            if(*r == '.' && isxdigit((unsigned char)r[1])) {
                r++;
                while(isxdigit((unsigned char)*r)) {
                    r++;
                }
            }
            continue;
        }
        *w++ = *r++;
    }
    *w = '\0';
}

void script_program_free(script_program *p) {
    if(!p) {
        return;
    }
    free(p->filename);
    free(p->text);
    script_stmt_free(p->body);
    for(size_t i = 0; i < p->n_module_vars; i++) {
        free(p->module_vars[i]);
    }
    free(p->module_vars);
    for(size_t i = 0; i < p->n_privates; i++) {
        free(p->privates[i]);
    }
    free(p->privates);
    free(p);
}

const char *script_stmt_kind_name(script_stmt_kind kind) {
    switch(kind) {
        case SCRIPT_STMT_COMMAND: return "command";
        case SCRIPT_STMT_ASSIGN: return "assignment";
        case SCRIPT_STMT_IF: return "if";
        case SCRIPT_STMT_WHILE: return "while";
        case SCRIPT_STMT_FOR_RANGE: return "do for";
        case SCRIPT_STMT_FOR_IN: return "do for";
        case SCRIPT_STMT_BLOCK: return "block";
        case SCRIPT_STMT_PRINT: return "print";
        case SCRIPT_STMT_EVAL: return "eval";
        case SCRIPT_STMT_UNDEFINE: return "undefine";
        case SCRIPT_STMT_FUNCTION: return "function definition";
        case SCRIPT_STMT_FUNCTION_BLOCK: return "function definition";
        case SCRIPT_STMT_RETURN: return "return";
        case SCRIPT_STMT_GLOBAL: return "global";
        case SCRIPT_STMT_CALL: return "function call";
        case SCRIPT_STMT_LABEL: return "jump target";
        case SCRIPT_STMT_JUMP: return "jump";
        case SCRIPT_STMT_BREAK: return "break";
        case SCRIPT_STMT_CONTINUE: return "continue";
        case SCRIPT_STMT_EXIT: return "exit";
        case SCRIPT_STMT_IMPORT: return "import";
        case SCRIPT_STMT_MODULE: return "module";
        case SCRIPT_STMT_PRIVATE: return "private";
        case SCRIPT_STMT_LOCAL: return "local";
    }
    return "unknown";
}

void script_stmt_walk(const script_stmt *s, void (*cb)(const script_stmt *s, void *data), void *data) {
    if(!s) {
        return;
    }
    cb(s, data);
    script_stmt_walk(s->then_s, cb, data);
    script_stmt_walk(s->else_s, cb, data);
    script_stmt_walk(s->body, cb, data);
    for(size_t i = 0; i < s->n_stmts; i++) {
        script_stmt_walk(s->stmts[i], cb, data);
    }
}

static char *vformat(const char *fmt, va_list ap) {
    va_list ap2;
    va_copy(ap2, ap);
    int n = vsnprintf(NULL, 0, fmt, ap2);
    va_end(ap2);
    if(n < 0) {
        return NULL;
    }
    char *s = malloc((size_t)n + 1);
    vsnprintf(s, (size_t)n + 1, fmt, ap);
    return s;
}

void script_diag_add(script_diag **list, script_diag_severity severity, const char *filename, script_loc loc, const char *fmt, ...) {
    if(!list) {
        return;
    }
    script_diag *d = calloc(1, sizeof(script_diag));
    d->severity = severity;
    if(filename) {
        size_t l = strlen(filename);
        d->filename = malloc(l + 1);
        memcpy(d->filename, filename, l + 1);
    }
    d->loc = loc;
    va_list ap;
    va_start(ap, fmt);
    d->msg = vformat(fmt, ap);
    va_end(ap);
    if(d->msg) {
        internal_names_strip(d->msg);
    }
    while(*list) {
        list = &(*list)->next;
    }
    *list = d;
}

void script_diag_append(script_diag **list, script_diag *other) {
    if(!list) {
        script_diag_free(other);
        return;
    }
    while(*list) {
        list = &(*list)->next;
    }
    *list = other;
}

void script_diag_free(script_diag *list) {
    while(list) {
        script_diag *next = list->next;
        free(list->filename);
        free(list->msg);
        free(list);
        list = next;
    }
}

size_t script_diag_count(const script_diag *list, script_diag_severity severity) {
    size_t n = 0;
    for(const script_diag *d = list; d; d = d->next) {
        if(d->severity == severity) {
            n++;
        }
    }
    return n;
}

char *script_diag_format(const script_diag *d) {
    const char *sev = d->severity == SCRIPT_DIAG_ERROR ? "error" : (d->severity == SCRIPT_DIAG_WARNING ? "warning" : "note");
    const char *f = d->filename ? d->filename : "(input)";
    int n = snprintf(NULL, 0, "%s:%i:%i: %s: %s", f, d->loc.line, d->loc.col, sev, d->msg ? d->msg : "");
    char *s = malloc((size_t)n + 1);
    snprintf(s, (size_t)n + 1, "%s:%i:%i: %s: %s", f, d->loc.line, d->loc.col, sev, d->msg ? d->msg : "");
    return s;
}
