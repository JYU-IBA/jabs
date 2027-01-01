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
#include <math.h>
#include <errno.h>
#include <stdint.h>
#include "interp.h"
#include "parser.h"

#define VAR_BUCKETS 64
#define NS_CACHE_SIZE 256 /* Power of two */
#define EVAL_DEPTH_MAX 1000
#define CALL_DEPTH_MAX 100 /* Nested calls of user functions */

typedef struct var_entry {
    char *name;
    script_value value;
    int from_ns; /* Computed from namespace values (e.g. fit results), a constant for err() */
    struct var_entry *next;
} var_entry;

typedef struct func_entry {
    char *name;
    int n_min, n_max; /* n_max < 0: unlimited */
    script_builtin_fn fn;
    const char *usage, *help; /* Static */
    const char *effect; /* Side effect (not allowed in err() or result()), NULL if none */
    int lists; /* Takes lists and records as arguments */
    struct func_entry *next;
} func_entry;

struct script_module;

typedef struct name_slot { /* Name of a function's frame: parameter or local (slot >= 0), or global (-1) */
    const char *name; /* NULL: empty */
    unsigned hash;
    int slot;
} name_slot;

typedef struct user_func { /* name(params) = body or function name(params) = { block } */
    char *name;
    struct script_module *module; /* Where it was defined, NULL: main script */
    char **params;
    size_t n_params;
    script_expr *body; /* Copy, programs may be freed */
    script_stmt *block; /* Copy, NULL for expression functions */
    script_program *src; /* Text and file of the block (no body), for messages and echo */
    char **globals; /* Names declared global in the block */
    size_t n_globals;
    char **locals; /* Names assigned in the block (not parameters or globals) */
    size_t n_locals;
    name_slot *map; /* Parameters, locals and globals by hash (open addressing) */
    size_t map_cap; /* Power of two */
    unsigned long id; /* Unique in the interpreter, for slots cached in expressions */
    char *filename; /* Where it was defined, for errors */
    char *text; /* Definition as written (blocks: first line) */
    char *qname, *qtext; /* Functions of modules: "foo.bar" and text with it */
    int calls; /* In progress */
    int removed; /* Undefined or redefined during a call, freed after it */
    struct user_func *next;
} user_func;

typedef struct scope { /* Variables, functions and imported modules of the main script or of a module */
    var_entry *vars[VAR_BUCKETS];
    user_func *ufuncs;
    struct script_module *modules;
} scope;

typedef struct name_set { /* Names by hash (open addressing), owned */
    name_slot *map;
    size_t cap, n; /* cap: power of two or 0 */
} name_set;

typedef struct script_module { /* import foo */
    char *name;
    script_value file; /* foo.file */
    script_value info; /* foo.module: record of the module declaration */
    char **vars; /* Variables of the module (assigned or declared private at its top level), functions use them directly */
    size_t n_vars;
    name_set privates; /* Not visible outside of the module */
    const script_program *prog; /* While it is imported */
    scope sc;
    int busy; /* Being imported or a function of it is running */
    int removed; /* Freed when no longer busy */
    struct script_module *next;
} script_module;

typedef struct call_frame {
    const user_func *f;
    script_value *args; /* Slots: parameters, then locals (n_params + n_locals) */
    char *set; /* Slot has a value (locals exist once assigned) */
    var_entry *locals; /* Others, e.g. assigned by eval */
    script_value ret; /* return in a block */
} call_frame;

struct script_interp {
    script_host host;
    scope main;
    unsigned long func_ids; /* Last id of a user function */
    unsigned long fn_gen; /* Changes when functions or modules change: calls cached in expressions are resolved again */
    struct ftable_entry *ftable; /* Special forms, built-in and host functions by hash (open addressing) */
    size_t ftable_cap, ftable_n;
    script_module *module; /* Scope of running code, NULL: main script */
    char **importing; /* Files of modules being imported, for circular imports */
    size_t n_importing;
    char **module_dirs; /* Where modules are looked for after the directory of the importing script and the current directory */
    size_t n_module_dirs;
    func_entry *funcs;
    call_frame *frame; /* Innermost call of a user function */
    unsigned long runs; /* Programs run so far */
    unsigned long run; /* Serial of the running program (runs when it started) */
    const script_scope *scope; /* Running blocks with local variables (of the running function or top level code), for eval and words of commands */
    int pure_only; /* err() is evaluating: no side effects, no output */
    script_exec_status pending_exit; /* exit in a function, ends the calling statement */
    const char *jump_target; /* SCRIPT_EXEC_JUMP: name of the target, in a block around */
    unsigned long ns_reads; /* Namespace values (or variables computed from them) read */
    const script_program *prog; /* Currently running */
    const script_stmt *stmt; /* Currently running */
    int depth; /* Nested programs */
    int max_depth;
    int loop_depth;
    int eval_depth;
    int call_depth;
    const script_stmt *top_stmt; /* Being executed at depth 1 */
    char *top_filename;
    int error_line; /* First error, as a line of the top level program */
    char *capture; /* If set, the first error goes here and nothing is reported */
    FILE **files; /* fopen(), handle i is files[i - 1], NULL if closed */
    size_t n_files;
    char **args; /* Arguments of the running script, arg() takes args[i_arg] */
    size_t n_args, i_arg;
    unsigned long var_gen; /* Changes when a global variable is removed: cached entries are valid only in the same generation */
    struct {
        char *name; /* NULL: empty */
        unsigned hash;
        int root;
    } ns_cache[NS_CACHE_SIZE]; /* Answers of host.ns_is_root() by name */
};

static char *str_dup(const char *s) {
    size_t l = strlen(s);
    char *out = malloc(l + 1);
    memcpy(out, s, l + 1);
    return out;
}

static char *str_concat(const char *a, const char *b, const char *c) {
    size_t la = strlen(a), lb = strlen(b), lc = strlen(c);
    char *out = malloc(la + lb + lc + 1);
    memcpy(out, a, la);
    memcpy(out + la, b, lb);
    memcpy(out + la + lb, c, lc + 1);
    return out;
}

/* Diagnostics */

static void report_diag(script_interp *in, script_diag *d) {
    if(in->host.diagnostic) {
        in->host.diagnostic(in->host.ctx, d);
    } else {
        char *s = script_diag_format(d);
        fprintf(stderr, "%s\n", s);
        free(s);
    }
}

void script_interp_report(script_interp *in, script_diag *diags) {
    if(in->capture) {
        for(script_diag *d = diags; d; d = d->next) {
            if(d->severity != SCRIPT_DIAG_WARNING && !in->capture[0]) {
                snprintf(in->capture, SCRIPT_ERR_LEN, "%s", d->msg);
            }
        }
        script_diag_free(diags);
        return;
    }
    for(script_diag *d = diags; d; d = d->next) {
        if(d->severity != SCRIPT_DIAG_WARNING && !in->error_line) {
            int same_file = (!d->filename && !in->top_filename) || (d->filename && in->top_filename && strcmp(d->filename, in->top_filename) == 0);
            if(same_file && in->depth <= 1) {
                in->error_line = d->loc.line;
            } else if(in->top_stmt) {
                in->error_line = in->top_stmt->loc.line;
            }
        }
        report_diag(in, d);
    }
    script_diag_free(diags);
}

static const char *report_filename(const script_interp *in) { /* File of the running code: the function, or eval in a block function */
    const call_frame *fr = in->frame;
    if(fr && (!fr->f->block || !in->prog || in->prog == fr->f->src)) {
        return fr->f->filename;
    }
    return in->prog ? in->prog->filename : NULL;
}

static void vreport(script_interp *in, script_diag_severity sev, script_loc loc, const char *fmt, va_list ap) {
    char msg[1024];
    vsnprintf(msg, sizeof(msg), fmt, ap);

    script_diag *d = NULL;
    const char *filename = report_filename(in);
    script_diag_add(&d, sev, filename, loc, "%s", msg);
    script_interp_report(in, d);
}

void script_interp_error(script_interp *in, script_loc loc, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    vreport(in, SCRIPT_DIAG_ERROR, loc, fmt, ap);
    va_end(ap);
}

void script_interp_warning(script_interp *in, script_loc loc, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    vreport(in, SCRIPT_DIAG_WARNING, loc, fmt, ap);
    va_end(ap);
}

static void vreport_note(script_interp *in, script_loc loc, const char *usage) {
    script_diag *d = NULL;
    script_diag_add(&d, SCRIPT_DIAG_NOTE, report_filename(in), loc, "usage: %s", usage);
    script_interp_report(in, d);
}

/* Variables */

static unsigned hash_str(const char *s) {
    unsigned h = 5381;
    while(*s) {
        h = h * 33u + (unsigned char)*s++;
    }
    return h;
}

static unsigned hash_name(const char *s) {
    return hash_str(s) % VAR_BUCKETS;
}

static int name_set_has(const name_set *s, const char *name) {
    if(!s->cap) {
        return 0;
    }
    unsigned h = hash_str(name);
    for(size_t i = h & (s->cap - 1); s->map[i].name; i = (i + 1) & (s->cap - 1)) {
        if(s->map[i].hash == h && strcmp(s->map[i].name, name) == 0) {
            return 1;
        }
    }
    return 0;
}

static void name_set_add(name_set *s, const char *name) {
    if(name_set_has(s, name)) {
        return;
    }
    if(2 * (s->n + 1) > s->cap) {
        name_set old = *s;
        s->cap = s->cap ? 2 * s->cap : 8;
        s->map = calloc(s->cap, sizeof(name_slot));
        s->n = 0;
        for(size_t i = 0; i < old.cap; i++) {
            if(old.map[i].name) {
                size_t j = old.map[i].hash & (s->cap - 1);
                while(s->map[j].name) {
                    j = (j + 1) & (s->cap - 1);
                }
                s->map[j] = old.map[i];
                s->n++;
            }
        }
        free(old.map);
    }
    unsigned h = hash_str(name);
    size_t i = h & (s->cap - 1);
    while(s->map[i].name) {
        i = (i + 1) & (s->cap - 1);
    }
    s->map[i] = (name_slot) {str_dup(name), h, 0};
    s->n++;
}

static void name_set_free(name_set *s) {
    for(size_t i = 0; i < s->cap; i++) {
        free((char *)s->map[i].name);
    }
    free(s->map);
    memset(s, 0, sizeof(*s));
}

static scope *cur_scope(const script_interp *in) {
    return in->module ? &in->module->sc : (scope *)&in->main;
}

static script_module *scope_module_find(const scope *sc, const char *name) {
    for(script_module *m = sc->modules; m; m = m->next) {
        if(strcmp(m->name, name) == 0) {
            return m;
        }
    }
    return NULL;
}

static script_module *module_find(const script_interp *in, const char *name) { /* Imported in the running scope */
    return scope_module_find(cur_scope(in), name);
}

static var_entry *scope_var_find(const scope *sc, const char *name) {
    for(var_entry *v = sc->vars[hash_name(name)]; v; v = v->next) {
        if(strcmp(v->name, name) == 0) {
            return v;
        }
    }
    return NULL;
}

static var_entry *var_find(const script_interp *in, const char *name) {
    for(var_entry *v = cur_scope(in)->vars[hash_name(name)]; v; v = v->next) {
        if(strcmp(v->name, name) == 0) {
            return v;
        }
    }
    return NULL;
}

const script_value *script_interp_var_get(const script_interp *in, const char *name) {
    var_entry *v = var_find(in, name);
    return v ? &v->value : NULL;
}

int script_interp_var_set(script_interp *in, const char *name, const script_value *value) {
    if(!name || !*name || !script_is_ident_start(*name)) {
        return -1;
    }
    int internal = 0; /* Local variable of a block (internal name) */
    for(const char *c = name; *c; c++) {
        if(*c == SCRIPT_LOCAL_MARK && !internal) {
            internal = 1;
        } else if(!script_is_ident_char(*c) && !(internal && *c == '.')) {
            return -1;
        }
    }
    var_entry *v = var_find(in, name);
    if(v) {
        script_value tmp = script_value_copy(value); /* value may point to v->value */
        script_value_free(&v->value);
        v->value = tmp;
        v->from_ns = 0;
        return 0;
    }
    v = calloc(1, sizeof(var_entry));
    v->name = str_dup(name);
    v->value = script_value_copy(value);
    unsigned h = hash_name(name);
    v->next = cur_scope(in)->vars[h];
    cur_scope(in)->vars[h] = v;
    return 0;
}

int script_interp_var_unset(script_interp *in, const char *name) {
    var_entry **pv = &cur_scope(in)->vars[hash_name(name)];
    while(*pv) {
        if(strcmp((*pv)->name, name) == 0) {
            var_entry *v = *pv;
            *pv = v->next;
            free(v->name);
            script_value_free(&v->value);
            free(v);
            in->var_gen++;
            return 0;
        }
        pv = &(*pv)->next;
    }
    return -1;
}

static int strs_has(char *const *v, size_t n, const char *s);

static void vars_free(var_entry *v) {
    while(v) {
        var_entry *next = v->next;
        free(v->name);
        script_value_free(&v->value);
        free(v);
        v = next;
    }
}

static const name_slot *func_map_find(const user_func *f, const char *name, unsigned h) {
    if(!f->map) {
        return NULL;
    }
    for(size_t i = h & (f->map_cap - 1);; i = (i + 1) & (f->map_cap - 1)) {
        const name_slot *e = &f->map[i];
        if(!e->name) {
            return NULL;
        }
        if(e->hash == h && strcmp(e->name, name) == 0) {
            return e;
        }
    }
}

static void func_map_add(user_func *f, const char *name, int slot) { /* The first one of a name stays */
    unsigned h = hash_str(name);
    if(func_map_find(f, name, h)) {
        return;
    }
    size_t i = h & (f->map_cap - 1);
    while(f->map[i].name) {
        i = (i + 1) & (f->map_cap - 1);
    }
    f->map[i] = (name_slot) {name, h, slot};
}

static void func_map_build(user_func *f) { /* Globals win over parameters, as "global" hides them */
    size_t n = f->n_globals + f->n_params + f->n_locals;
    f->map_cap = 8;
    while(f->map_cap < 2 * n + 2) {
        f->map_cap *= 2;
    }
    f->map = calloc(f->map_cap, sizeof(name_slot));
    for(size_t i = 0; i < f->n_globals; i++) {
        func_map_add(f, f->globals[i], -1);
    }
    for(size_t i = 0; i < f->n_params; i++) {
        func_map_add(f, f->params[i], (int)i);
    }
    for(size_t i = 0; i < f->n_locals; i++) {
        func_map_add(f, f->locals[i], (int)(f->n_params + i));
    }
}

static int frame_is_global(const call_frame *fr, const char *name) {
    if(!fr) {
        return 1;
    }
    const name_slot *e = func_map_find(fr->f, name, hash_str(name));
    return e && e->slot < 0;
}

static script_value *frame_extra(call_frame *fr, const char *name) {
    for(var_entry *v = fr->locals; v; v = v->next) {
        if(strcmp(v->name, name) == 0) {
            return &v->value;
        }
    }
    return NULL;
}

static script_value *frame_var(call_frame *fr, const char *name) { /* Parameter or local variable */
    if(!fr) {
        return NULL;
    }
    const name_slot *e = func_map_find(fr->f, name, hash_str(name));
    if(e) {
        return e->slot >= 0 && fr->set[e->slot] ? &fr->args[e->slot] : NULL;
    }
    return frame_extra(fr, name);
}

static const script_value *var_lookup(script_interp *in, const char *name, int *from_ns) { /* Parameters and locals hide globals */
    const script_value *v = frame_var(in->frame, name);
    if(v) {
        *from_ns = 0;
        return v;
    }
    const var_entry *ve = var_find(in, name);
    *from_ns = ve ? ve->from_ns : 0;
    return ve ? &ve->value : NULL;
}

static var_entry *global_cached(script_interp *in, const script_expr *e) { /* Global variable of VAR e, cached in e */
    script_expr *m = (script_expr *)e; /* Only the cache changes */
    const scope *sc = cur_scope(in);
    if(m->cache.owner == sc && m->cache.gen == in->var_gen && m->cache.entry) {
        return m->cache.entry;
    }
    var_entry *ve = var_find(in, e->name);
    if(ve) {
        m->cache.owner = sc;
        m->cache.gen = in->var_gen;
        m->cache.entry = ve;
    }
    return ve;
}

static int expr_slot(const call_frame *fr, const script_expr *e) { /* Slot of VAR e in the function of fr, -1: global, -2: neither. Cached in e. */
    script_expr *m = (script_expr *)e; /* Only the cache changes */
    if(m->cache.slot_fn != fr->f->id) {
        const name_slot *ns = func_map_find(fr->f, e->name, hash_str(e->name));
        m->cache.slot = ns ? ns->slot : -2;
        m->cache.slot_fn = fr->f->id;
    }
    return m->cache.slot;
}

static const script_value *var_lookup_expr(script_interp *in, const script_expr *e, int *from_ns) { /* var_lookup() of VAR e */
    call_frame *fr = in->frame;
    if(fr) {
        int slot = expr_slot(fr, e);
        const script_value *v = NULL;
        if(slot >= 0) {
            v = fr->set[slot] ? &fr->args[slot] : NULL;
        } else if(slot == -2 && fr->locals) {
            v = frame_extra(fr, e->name);
        }
        if(v) {
            *from_ns = 0;
            return v;
        }
    }
    const var_entry *ve = global_cached(in, e);
    *from_ns = ve ? ve->from_ns : 0;
    return ve ? &ve->value : NULL;
}

static user_func *user_func_find(const script_interp *in, const char *name);

static int is_ns_root(script_interp *in, const char *name);

static int var_assign(script_interp *in, const char *name, const script_value *value, int from_ns, script_loc loc) {
    call_frame *fr = in->frame;
    if(!frame_is_global(fr, name)) {
        script_value *v = frame_var(fr, name);
        if(v) {
            script_value tmp = script_value_copy(value);
            script_value_free(v);
            *v = tmp;
            return 0;
        }
        if(is_ns_root(in, name)) {
            script_interp_error(in, loc, "\"%s\" is a reserved name (namespace) and can not be assigned to", name);
            return -1;
        }
        if(module_find(in, name)) {
            script_interp_error(in, loc, "\"%s\" is a module, it can not be a variable too", name);
            return -1;
        }
        const name_slot *ns = func_map_find(fr->f, name, hash_str(name));
        if(ns && ns->slot >= 0) {
            fr->args[ns->slot] = script_value_copy(value);
            fr->set[ns->slot] = 1;
            return 0;
        }
        var_entry *e = calloc(1, sizeof(var_entry));
        e->name = str_dup(name);
        e->value = script_value_copy(value);
        e->next = fr->locals;
        fr->locals = e;
        return 0;
    }
    if(is_ns_root(in, name)) {
        script_interp_error(in, loc, "\"%s\" is a reserved name (namespace) and can not be assigned to", name);
        return -1;
    }
    if(in->pure_only) {
        script_interp_error(in, loc, "global variable \"%s\" can not be changed while err() evaluates", name);
        return -1;
    }
    if(user_func_find(in, name)) {
        script_interp_error(in, loc, "\"%s\" is a function, it can not be a variable too (\"undefine %s\" removes the function)", name, name);
        return -1;
    }
    if(module_find(in, name)) {
        script_interp_error(in, loc, "\"%s\" is a module, it can not be a variable too (\"undefine %s\" removes the module)", name, name);
        return -1;
    }
    if(in->module && strcmp(name, "file") == 0) {
        script_interp_error(in, loc, "\"file\" can not be a variable of a module (%s.file is the file of the module)", in->module->name);
        return -1;
    }
    if(script_interp_var_set(in, name, value)) {
        script_interp_error(in, loc, "invalid variable name \"%s\"", name);
        return -1;
    }
    var_find(in, name)->from_ns = from_ns;
    return 0;
}

static int module_unset(script_interp *in, const char *name);

static int var_undefine(script_interp *in, const char *name, script_loc loc) {
    call_frame *fr = in->frame;
    if(!frame_is_global(fr, name)) {
        if(strs_has(fr->f->params, fr->f->n_params, name)) {
            script_interp_error(in, loc, "parameter \"%s\" can not be undefined", name);
            return -1;
        }
        const name_slot *ns = func_map_find(fr->f, name, hash_str(name));
        if(ns && ns->slot >= 0) {
            script_value_free(&fr->args[ns->slot]);
            fr->args[ns->slot] = script_value_none();
            fr->set[ns->slot] = 0;
            return 0;
        }
        for(var_entry **pv = &fr->locals; *pv; pv = &(*pv)->next) {
            if(strcmp((*pv)->name, name) == 0) {
                var_entry *v = *pv;
                *pv = v->next;
                v->next = NULL;
                vars_free(v);
                break;
            }
        }
        return 0;
    }
    if(in->pure_only) {
        script_interp_error(in, loc, "\"%s\" can not be undefined while err() evaluates", name);
        return -1;
    }
    script_interp_var_unset(in, name);
    script_interp_function_unset(in, name);
    module_unset(in, name);
    return 0;
}

static void strs_free(char **v, size_t n) {
    for(size_t i = 0; i < n; i++) {
        free(v[i]);
    }
    free(v);
}

static int strs_has(char *const *v, size_t n, const char *s) {
    for(size_t i = 0; i < n; i++) {
        if(strcmp(v[i], s) == 0) {
            return 1;
        }
    }
    return 0;
}

static void strs_add(char ***v, size_t *n, const char *s) {
    if(!strs_has(*v, *n, s)) {
        *v = realloc(*v, sizeof(char *) * (*n + 1));
        (*v)[(*n)++] = str_dup(s);
    }
}

static void user_func_free(user_func *f) {
    free(f->name);
    strs_free(f->params, f->n_params);
    script_expr_free(f->body);
    script_stmt_free(f->block);
    script_program_free(f->src);
    strs_free(f->globals, f->n_globals);
    strs_free(f->locals, f->n_locals);
    free(f->map);
    free(f->filename);
    free(f->text);
    free(f->qname);
    free(f->qtext);
    free(f);
}

static void user_func_remove(user_func *f) { /* Already unlinked */
    if(f->calls) {
        f->removed = 1;
    } else {
        user_func_free(f);
    }
}


static user_func *scope_func_find(const scope *sc, const char *name) {
    for(user_func *f = sc->ufuncs; f; f = f->next) {
        if(strcmp(f->name, name) == 0) {
            return f;
        }
    }
    return NULL;
}

static user_func *user_func_find(const script_interp *in, const char *name) {
    for(user_func *f = cur_scope(in)->ufuncs; f; f = f->next) {
        if(strcmp(f->name, name) == 0) {
            return f;
        }
    }
    return NULL;
}

static const user_func *user_func_find_const(const script_interp *in, const char *name) {
    return user_func_find(in, name);
}

static const scope *func_scope(const script_interp *in, const user_func *f) { /* Where f runs, the running scope if f is NULL */
    return f ? (f->module ? &f->module->sc : &in->main) : cur_scope(in);
}

static user_func *call_func_in(const scope *sc, const script_expr *e) { /* User function of call e (name() or module.name()) in scope sc, NULL if none */
    if(e->a) {
        const script_module *m = e->a->kind == SCRIPT_EXPR_VAR ? scope_module_find(sc, e->a->name) : NULL;
        return m ? scope_func_find(&m->sc, e->name) : NULL;
    }
    return scope_func_find(sc, e->name);
}

int script_interp_function_unset(script_interp *in, const char *name) {
    for(user_func **pf = &cur_scope(in)->ufuncs; *pf; pf = &(*pf)->next) {
        if(strcmp((*pf)->name, name) == 0) {
            user_func *f = *pf;
            *pf = f->next;
            user_func_remove(f);
            in->fn_gen++;
            return 0;
        }
    }
    return -1;
}

static int user_func_impure(const script_interp *in, const user_func *f, char *msg);

size_t script_interp_function_list(const script_interp *in, const char ***texts, int **pure) {
    size_t n = 0;
    for(const user_func *f = cur_scope(in)->ufuncs; f; f = f->next) {
        n++;
    }
    *texts = calloc(n ? n : 1, sizeof(char *));
    *pure = calloc(n ? n : 1, sizeof(int));
    size_t i = n;
    for(const user_func *f = cur_scope(in)->ufuncs; f; f = f->next) { /* In the order of definition */
        i--;
        (*texts)[i] = f->text;
        (*pure)[i] = !user_func_impure(in, f, NULL);
    }
    return n;
}

static void module_release(script_interp *in, script_module *m);

static void scope_clear(script_interp *in, scope *sc) {
    while(sc->ufuncs) {
        user_func *next = sc->ufuncs->next;
        user_func_remove(sc->ufuncs);
        sc->ufuncs = next;
    }
    for(int i = 0; i < VAR_BUCKETS; i++) {
        vars_free(sc->vars[i]);
        sc->vars[i] = NULL;
    }
    while(sc->modules) {
        script_module *next = sc->modules->next;
        sc->modules->removed = 1;
        module_release(in, sc->modules);
        sc->modules = next;
    }
    in->var_gen++; /* Also for a freed module: its address may be reused */
    in->fn_gen++;
}

static void module_release(script_interp *in, script_module *m) { /* Removed (unlinked) modules are freed when not busy */
    if(m->removed && !m->busy) {
        scope_clear(in, &m->sc);
        free(m->name);
        script_value_free(&m->file);
        script_value_free(&m->info);
        strs_free(m->vars, m->n_vars);
        name_set_free(&m->privates);
        free(m);
    }
}

static int module_unset(script_interp *in, const char *name) {
    for(script_module **pm = &cur_scope(in)->modules; *pm; pm = &(*pm)->next) {
        if(strcmp((*pm)->name, name) == 0) {
            script_module *m = *pm;
            *pm = m->next;
            m->removed = 1;
            module_release(in, m);
            in->var_gen++;
            return 0;
        }
    }
    return -1;
}

void script_interp_vars_clear(script_interp *in) { /* Everything of the main script, also modules (a running module is freed when it finishes) */
    scope_clear(in, &in->main);
}

static int cmp_str_ptr(const void *a, const void *b) {
    return strcmp(*(const char *const *)a, *(const char *const *)b);
}

size_t script_interp_var_names(const script_interp *in, const char ***names) {
    size_t n = 0;
    for(int i = 0; i < VAR_BUCKETS; i++) {
        for(var_entry *v = cur_scope(in)->vars[i]; v; v = v->next) {
            n++;
        }
    }
    *names = malloc(sizeof(char *) * (n ? n : 1));
    size_t j = 0;
    for(int i = 0; i < VAR_BUCKETS; i++) {
        for(var_entry *v = cur_scope(in)->vars[i]; v; v = v->next) {
            if(!script_name_is_internal(v->name)) { /* Local variables of running blocks */
                (*names)[j++] = v->name;
            }
        }
    }
    qsort(*names, j, sizeof(char *), cmp_str_ptr);
    return j;
}

size_t script_interp_modules(const script_interp *in, const char ***names, const char ***files) {
    size_t n = 0;
    for(const script_module *m = cur_scope(in)->modules; m; m = m->next) {
        n++;
    }
    *names = malloc(sizeof(char *) * (n ? n : 1));
    *files = malloc(sizeof(char *) * (n ? n : 1));
    size_t i = n;
    for(const script_module *m = cur_scope(in)->modules; m; m = m->next) { /* In the order of import */
        i--;
        (*names)[i] = m->name;
        (*files)[i] = script_value_str(&m->file);
    }
    return n;
}

size_t script_interp_module_members(const script_interp *in, const char *module, const char ***names, int **is_function) {
    *names = NULL;
    *is_function = NULL;
    const script_module *m = module_find(in, module);
    if(!m) {
        return 0;
    }
    size_t n = 2; /* file, module */
    for(int i = 0; i < VAR_BUCKETS; i++) {
        for(const var_entry *v = m->sc.vars[i]; v; v = v->next) {
            n++;
        }
    }
    for(const user_func *f = m->sc.ufuncs; f; f = f->next) {
        n++;
    }
    *names = malloc(sizeof(char *) * n);
    *is_function = calloc(n, sizeof(int));
    size_t j = 0;
    (*names)[j++] = "file";
    (*names)[j++] = "module";
    for(int i = 0; i < VAR_BUCKETS; i++) {
        for(const var_entry *v = m->sc.vars[i]; v; v = v->next) {
            if(!name_set_has(&m->privates, v->name)) {
                (*names)[j++] = v->name;
            }
        }
    }
    for(const user_func *f = m->sc.ufuncs; f; f = f->next) {
        if(!name_set_has(&m->privates, f->name)) {
            (*is_function)[j] = 1;
            (*names)[j++] = f->name;
        }
    }
    return j; /* Without private names */
}

/* Builtin functions */

#define BERR(...) do { snprintf(err, SCRIPT_ERR_LEN, __VA_ARGS__); return -1; } while(0)

static int arg_number(const script_value *v, double *out, char *err) {
    return script_value_to_number(v, out, err);
}

static int arg_int(const script_value *v, long *out, char *err) {
    double d;
    if(script_value_to_number(v, &d, err)) {
        return -1;
    }
    if(!isfinite(d) || fabs(d) > 1e15) {
        BERR("integer argument out of range");
    }
    *out = (long)floor(d + 0.5);
    return 0;
}

static int fn_math1(const script_value *args, script_value *out, char *err, double (*f)(double)) {
    double x;
    if(arg_number(&args[0], &x, err)) {
        return -1;
    }
    *out = script_value_dimensionless(f(x));
    return 0;
}

static int fn_exp(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_math1(a, out, err, exp); }
static int fn_log(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_math1(a, out, err, log); }
static int fn_log10(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_math1(a, out, err, log10); }

static int fn_trig(const script_value *args, script_value *out, char *err, double (*f)(double)) {
    script_quantity q;
    if(script_value_to_quantity(&args[0], &q, err)) {
        return -1;
    }
    if(!script_dim_is_none(q.dim) && !script_dim_equal(q.dim, script_dim_angle)) {
        BERR("trigonometric functions need an angle or a dimensionless number");
    }
    *out = script_value_dimensionless(f(q.value));
    return 0;
}

static int fn_sin(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_trig(a, out, err, sin); }
static int fn_cos(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_trig(a, out, err, cos); }
static int fn_tan(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_trig(a, out, err, tan); }

static int fn_atrig(const script_value *args, script_value *out, char *err, double (*f)(double)) {
    double x;
    if(arg_number(&args[0], &x, err)) {
        return -1;
    }
    *out = script_value_number(f(x), script_dim_angle);
    return 0;
}

static int fn_asin(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_atrig(a, out, err, asin); }
static int fn_acos(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_atrig(a, out, err, acos); }
static int fn_atan(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_atrig(a, out, err, atan); }

static int fn_atan2(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    script_quantity y, x;
    if(script_value_to_quantity(&a[0], &y, err) || script_value_to_quantity(&a[1], &x, err)) {
        return -1;
    }
    if(!script_dim_equal(y.dim, x.dim)) {
        BERR("atan2 arguments must have the same dimension");
    }
    *out = script_value_number(atan2(y.value, x.value), script_dim_angle);
    return 0;
}

static int fn_sqrt(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    script_quantity q;
    if(script_value_to_quantity(&a[0], &q, err)) {
        return -1;
    }
    script_dim d;
    for(int i = 0; i < SCRIPT_DIM_N; i++) {
        if(q.dim.e[i] % 2) {
            BERR("square root of a quantity with odd unit exponents");
        }
        d.e[i] = (signed char)(q.dim.e[i] / 2);
    }
    *out = script_value_number(sqrt(q.value), d);
    return 0;
}

static int fn_abs(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    script_quantity q;
    if(script_value_to_quantity(&a[0], &q, err)) {
        return -1;
    }
    *out = script_value_number(fabs(q.value), q.dim);
    return 0;
}

static int fn_round(const script_value *a, script_value *out, char *err, double (*f)(double)) {
    double x;
    if(arg_number(&a[0], &x, err)) {
        return -1;
    }
    *out = script_value_dimensionless(f(x));
    return 0;
}

static int fn_floor(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_round(a, out, err, floor); }
static int fn_ceil(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_round(a, out, err, ceil); }
static int fn_int(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_round(a, out, err, trunc); }

static int list_arg(const script_value *v, char *err) {
    if(v->type != SCRIPT_VALUE_LIST) {
        BERR("needs a list (got %s)", script_value_type_name(v));
    }
    return 0;
}

static int range_count(script_quantity qs, script_quantity qe, script_quantity qstep, int has_step, long *n_out, char *err) { /* Values of do for [i = s:e:step] and range() */
    if(!has_step && !script_dim_is_none(qs.dim)) {
        BERR("a range of quantities with units needs an explicit step, e.g. [E = 1MeV:2MeV:100keV]");
    }
    if(!script_dim_equal(qs.dim, qe.dim) || !script_dim_equal(qs.dim, qstep.dim)) {
        BERR("start, end and step of a range must have the same dimension");
    }
    if(qstep.value == 0.0 || !isfinite(qstep.value) || !isfinite(qs.value) || !isfinite(qe.value)) {
        BERR("invalid range or step");
    }
    double n_d = floor((qe.value - qs.value) / qstep.value * (1.0 + 1e-12) + 1e-9) + 1.0;
    if(n_d > 1e9) {
        BERR("too many values in a range");
    }
    *n_out = n_d > 0 ? (long)n_d : 0;
    return 0;
}

static int fn_minmax(const script_value *a, size_t n, script_value *out, char *err, int is_max) {
    const script_list *l = NULL;
    if(n == 1 && a[0].type == SCRIPT_VALUE_LIST) { /* min(list) */
        l = script_value_data(&a[0]);
        if(l->n == 0) {
            BERR("empty list");
        }
        n = l->n;
    }
    script_value tmp;
    script_quantity best;
    if(script_value_to_quantity(l ? script_list_item(l, 0, &tmp) : &a[0], &best, err)) {
        return -1;
    }
    for(size_t i = 1; i < n; i++) {
        script_quantity q;
        if(script_value_to_quantity(l ? script_list_item(l, i, &tmp) : &a[i], &q, err)) {
            return -1;
        }
        if(!script_dim_equal(q.dim, best.dim)) {
            BERR("arguments of %s must have the same dimension", is_max ? "max" : "min");
        }
        if(is_max ? (q.value > best.value) : (q.value < best.value)) {
            best = q;
        }
    }
    *out = script_value_number(best.value, best.dim);
    return 0;
}

static int fn_min(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; return fn_minmax(a, n, out, err, 0); }
static int fn_max(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; return fn_minmax(a, n, out, err, 1); }

static int fn_len(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    if(a[0].type == SCRIPT_VALUE_LIST) {
        *out = script_value_dimensionless((double)script_value_data(&a[0])->n);
    } else if(a[0].type == SCRIPT_VALUE_STRING) {
        *out = script_value_dimensionless((double)strlen(script_value_str(&a[0])));
    } else {
        BERR("needs a list or a string (got %s)", script_value_type_name(&a[0]));
    }
    return 0;
}

static int fn_range(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in;
    script_quantity qs, qe, qstep = {.value = 1.0, .dim = SCRIPT_DIM_INIT_NONE};
    if(script_value_to_quantity(&a[0], &qs, err) || script_value_to_quantity(&a[1], &qe, err) || (n > 2 && script_value_to_quantity(&a[2], &qstep, err))) {
        return -1;
    }
    if(n < 3) {
        qstep.dim = qs.dim;
    }
    long count;
    if(range_count(qs, qe, qstep, n > 2, &count, err)) {
        return -1;
    }
    if(count > 10000000) {
        BERR("too many values in a range (%li)", count);
    }
    *out = script_value_list();
    for(long i = 0; i < count; i++) {
        script_value_list_append(out, script_value_number(qs.value + (double)i * qstep.value, qs.dim));
    }
    return 0;
}

static int fn_sum_mean(const script_value *a, script_value *out, char *err, int mean) {
    if(list_arg(&a[0], err)) {
        return -1;
    }
    const script_list *l = script_value_data(&a[0]);
    if(l->n == 0) {
        if(mean) {
            BERR("empty list");
        }
        *out = script_value_dimensionless(0.0);
        return 0;
    }
    script_quantity total = {.value = 0.0};
    for(size_t i = 0; i < l->n; i++) {
        script_quantity q;
        script_value tmp;
        if(script_value_to_quantity(script_list_item(l, i, &tmp), &q, err)) {
            return -1;
        }
        if(i == 0) {
            total.dim = q.dim;
        } else if(!script_dim_equal(q.dim, total.dim)) {
            BERR("elements must have the same dimension (element %zu differs from the first)", i + 1);
        }
        total.value += q.value;
    }
    *out = script_value_number(mean ? total.value / (double)l->n : total.value, total.dim);
    return 0;
}

static int fn_sum(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_sum_mean(a, out, err, 0); }
static int fn_mean(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_sum_mean(a, out, err, 1); }

static int fn_append(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in;
    if(list_arg(&a[0], err)) {
        return -1;
    }
    *out = script_value_copy(&a[0]);
    for(size_t i = 1; i < n; i++) {
        script_value_list_append(out, script_value_copy(&a[i]));
    }
    return 0;
}

static int fn_find(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    if(list_arg(&a[0], err)) {
        return -1;
    }
    const script_list *l = script_value_data(&a[0]);
    size_t found = 0;
    for(size_t i = 0; i < l->n && !found; i++) {
        script_value tmp;
        if(script_value_equal(script_list_item(l, i, &tmp), &a[1])) {
            found = i + 1;
        }
    }
    *out = script_value_dimensionless((double)found);
    return 0;
}

static int fn_join(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in;
    if(list_arg(&a[0], err)) {
        return -1;
    }
    char *sep = n > 1 ? script_value_to_string(&a[1]) : str_dup(" ");
    size_t len = 0;
    char *s = str_dup("");
    for(size_t i = 0; i < script_value_data(&a[0])->n; i++) {
        script_value tmp;
        char *e = script_value_to_string(script_list_item(script_value_data(&a[0]), i, &tmp));
        const char *parts[2] = {i ? sep : "", e};
        for(int k = 0; k < 2; k++) {
            size_t l = strlen(parts[k]);
            s = realloc(s, len + l + 1);
            memcpy(s + len, parts[k], l + 1);
            len += l;
        }
        free(e);
    }
    free(sep);
    *out = script_value_string_take(s);
    return 0;
}

static int fn_strlen(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n; (void)err;
    char *s = script_value_to_string(&a[0]);
    *out = script_value_dimensionless((double)strlen(s));
    free(s);
    return 0;
}

static char *substring(const char *s, long i, long j) { /* 1-based, inclusive, clamped */
    long len = (long)strlen(s);
    if(i < 1) {
        i = 1;
    }
    if(j > len) {
        j = len;
    }
    if(j < i) {
        return str_dup("");
    }
    size_t l = (size_t)(j - i + 1);
    char *out = malloc(l + 1);
    memcpy(out, s + i - 1, l);
    out[l] = '\0';
    return out;
}

static int fn_substr(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    long i, j;
    if(arg_int(&a[1], &i, err) || arg_int(&a[2], &j, err)) {
        return -1;
    }
    char *s = script_value_to_string(&a[0]);
    *out = script_value_string_take(substring(s, i, j));
    free(s);
    return 0;
}

static int fn_strstrt(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n; (void)err;
    char *s = script_value_to_string(&a[0]);
    char *t = script_value_to_string(&a[1]);
    char *p = strstr(s, t);
    *out = script_value_dimensionless(p ? (double)(p - s + 1) : 0.0);
    free(s);
    free(t);
    return 0;
}

static size_t split_words(const char *s, char ***words_out) {
    size_t n = 0;
    char **words = NULL;
    while(*s) {
        while(isspace((unsigned char)*s)) {
            s++;
        }
        if(!*s) {
            break;
        }
        const char *start;
        size_t len;
        if(*s == '"') {
            s++;
            start = s;
            while(*s && *s != '"') {
                s++;
            }
            len = (size_t)(s - start);
            if(*s) {
                s++;
            }
        } else {
            start = s;
            while(*s && !isspace((unsigned char)*s)) {
                s++;
            }
            len = (size_t)(s - start);
        }
        words = realloc(words, sizeof(char *) * (n + 1));
        words[n] = malloc(len + 1);
        memcpy(words[n], start, len);
        words[n][len] = '\0';
        n++;
    }
    *words_out = words;
    return n;
}

static void free_words(char **words, size_t n) {
    for(size_t i = 0; i < n; i++) {
        free(words[i]);
    }
    free(words);
}

static int fn_fields(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    if(a[0].type != SCRIPT_VALUE_RECORD) {
        BERR("needs a record (got %s)", script_value_type_name(&a[0]));
    }
    *out = script_value_list();
    for(size_t i = 0; i < script_value_data(&a[0])->n; i++) {
        script_value_list_append(out, script_value_string(script_value_data(&a[0])->shape->names[i]));
    }
    return 0;
}

static int fn_split(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in;
    if(a[0].type == SCRIPT_VALUE_LIST) {
        BERR("needs a string (got a list)");
    }
    char *s = script_value_to_string(&a[0]);
    *out = script_value_list();
    if(n < 2) { /* Words, as in do for [x in s] */
        char **words;
        size_t nw = split_words(s, &words);
        for(size_t i = 0; i < nw; i++) {
            script_value_list_append(out, script_value_string(words[i]));
        }
        free_words(words, nw);
        free(s);
        return 0;
    }
    char *sep = script_value_to_string(&a[1]);
    size_t ls = strlen(sep);
    if(ls == 0) {
        free(s);
        free(sep);
        script_value_free(out);
        BERR("separator can not be empty");
    }
    const char *p = s;
    while(1) {
        const char *q = strstr(p, sep);
        size_t l = q ? (size_t)(q - p) : strlen(p);
        char *part = malloc(l + 1);
        memcpy(part, p, l);
        part[l] = '\0';
        script_value_list_append(out, script_value_string_take(part));
        if(!q) {
            break;
        }
        p = q + ls;
    }
    free(s);
    free(sep);
    return 0;
}

static int fn_words(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n; (void)err;
    char *s = script_value_to_string(&a[0]);
    char **w;
    size_t nw = split_words(s, &w);
    free_words(w, nw);
    free(s);
    *out = script_value_dimensionless((double)nw);
    return 0;
}

static int fn_word(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    long i;
    if(arg_int(&a[1], &i, err)) {
        return -1;
    }
    char *s = script_value_to_string(&a[0]);
    char **w;
    size_t nw = split_words(s, &w);
    *out = script_value_string((i >= 1 && (size_t)i <= nw) ? w[i - 1] : "");
    free_words(w, nw);
    free(s);
    return 0;
}

static int fn_trim(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n; (void)err;
    char *s = script_value_to_string(&a[0]);
    char *start = s;
    while(isspace((unsigned char)*start)) {
        start++;
    }
    char *end = start + strlen(start);
    while(end > start && isspace((unsigned char)end[-1])) {
        end--;
    }
    *end = '\0';
    *out = script_value_string(start);
    free(s);
    return 0;
}

static int fn_exists(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)n;
    if(a[0].type != SCRIPT_VALUE_STRING) {
        BERR("exists() takes a variable name as a string, e.g. exists(\"E\")");
    }
    int from_ns;
    const char *name = script_value_str(&a[0]);
    const char *internal = script_scope_find(in->scope, name);
    *out = script_value_dimensionless(var_lookup(in, internal ? internal : name, &from_ns) != NULL);
    return 0;
}

static int fn_value(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in;
    script_quantity q;
    if(script_value_to_quantity(&a[0], &q, err)) {
        return -1;
    }
    if(n == 1) { /* value(q): SI value */
        *out = script_value_dimensionless(q.value);
        return 0;
    }
    char *unit = script_value_to_string(&a[1]);
    double v;
    int e = script_quantity_in_unit(q, unit, &v);
    if(e) {
        char d[64];
        script_dim_to_string(q.dim, d, sizeof(d));
        snprintf(err, SCRIPT_ERR_LEN, e == -2 ? "can not express %s in \"%s\"" : "%sinvalid unit \"%s\"", e == -2 ? d : "", unit);
        free(unit);
        return -1;
    }
    free(unit);
    *out = script_value_dimensionless(v);
    return 0;
}

static int format_pm_value(const script_value *x_v, const script_value *dx_v, const script_value *unit_v, script_value *out, char *err) { /* unit_v may be NULL */
    script_quantity x, dx;
    if(script_value_to_quantity(x_v, &x, err) || script_value_to_quantity(dx_v, &dx, err)) {
        return -1;
    }
    char d1[64], d2[64];
    if(!script_dim_equal(x.dim, dx.dim)) {
        script_dim_to_string(x.dim, d1, sizeof(d1));
        script_dim_to_string(dx.dim, d2, sizeof(d2));
        snprintf(err, SCRIPT_ERR_LEN, "value and uncertainty have different dimensions (%s, %s)", d1, d2);
        return -1;
    }
    char buf[128];
    if(!unit_v) {
        script_quantity_format_pm(x, dx.value, buf, sizeof(buf));
    } else {
        char *unit = script_value_to_string(unit_v);
        int r = script_quantity_format_pm_in(x, dx.value, unit, buf, sizeof(buf));
        if(r) {
            script_dim_to_string(x.dim, d1, sizeof(d1));
            snprintf(err, SCRIPT_ERR_LEN, r == -2 ? "can not express %s in \"%s\"" : "%sinvalid unit \"%s\"", r == -2 ? d1 : "", unit);
            free(unit);
            return -1;
        }
        free(unit);
    }
    *out = script_value_string(buf);
    return 0;
}

static int fn_pm(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in;
    return format_pm_value(&a[0], &a[1], n > 2 ? &a[2] : NULL, out, err);
}

static int fn_dim(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    script_quantity q;
    if(script_value_to_quantity(&a[0], &q, err)) {
        return -1;
    }
    char d[64];
    script_dim_to_string(q.dim, d, sizeof(d));
    *out = script_value_string(d);
    return 0;
}

static int fn_number(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    script_quantity q;
    if(script_value_to_quantity(&a[0], &q, err)) {
        return -1;
    }
    *out = script_value_number(q.value, q.dim);
    return 0;
}

static int fn_isnumber(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n; (void)err;
    script_quantity q;
    *out = script_value_dimensionless(script_value_to_quantity(&a[0], &q, NULL) == 0);
    return 0;
}

typedef struct {
    char *s;
    size_t len, size;
} strbuf;

static void sb_append(strbuf *b, const char *s, size_t l) {
    if(b->len + l + 1 > b->size) {
        b->size = (b->len + l + 1) * 2;
        b->s = realloc(b->s, b->size);
    }
    memcpy(b->s + b->len, s, l);
    b->len += l;
    b->s[b->len] = '\0';
}

static int format_values(const char *fmt, const script_value *args, size_t n, char **out, char *err) {
    strbuf b = {0};
    sb_append(&b, "", 0);
    size_t ai = 0;
    const char *p = fmt;
    while(*p) {
        if(*p == '\\' && (p[1] == 'n' || p[1] == 't' || p[1] == '\\')) { /* Escapes of C formats, other backslashes (paths) are kept */
            sb_append(&b, p[1] == 'n' ? "\n" : (p[1] == 't' ? "\t" : "\\"), 1);
            p += 2;
            continue;
        }
        if(*p != '%') {
            size_t l = strcspn(p + 1, "%\\") + 1;
            sb_append(&b, p, l);
            p += l;
            continue;
        }
        if(p[1] == '%') {
            sb_append(&b, "%", 1);
            p += 2;
            continue;
        }
        char spec[32];
        size_t sl = 0;
        spec[sl++] = *p++;
        while(*p && strchr("-+ #0", *p) && sl < 10) {
            spec[sl++] = *p++;
        }
        while(isdigit((unsigned char)*p) && sl < 16) {
            spec[sl++] = *p++;
        }
        if(*p == '.') {
            spec[sl++] = *p++;
            while(isdigit((unsigned char)*p) && sl < 24) {
                spec[sl++] = *p++;
            }
        }
        while(*p == 'l' || *p == 'h' || *p == 'L' || *p == 'q' || *p == 'z' || *p == 'j') {
            p++;
        }
        char conv = *p;
        if(!conv) {
            free(b.s);
            snprintf(err, SCRIPT_ERR_LEN, "incomplete format specifier");
            return -1;
        }
        p++;
        if(ai >= n) {
            free(b.s);
            snprintf(err, SCRIPT_ERR_LEN, "not enough arguments for format");
            return -1;
        }
        const script_value *v = &args[ai++];
        char buf[512];
        if(strchr("diouxXc", conv)) {
            double d;
            if(script_value_to_number(v, &d, err)) {
                free(b.s);
                return -1;
            }
            spec[sl++] = 'l';
            spec[sl++] = 'l';
            spec[sl++] = conv;
            spec[sl] = '\0';
            if(conv == 'd' || conv == 'i' || conv == 'c') {
                snprintf(buf, sizeof(buf), spec, (long long)d);
            } else {
                snprintf(buf, sizeof(buf), spec, (unsigned long long)(long long)d);
            }
            sb_append(&b, buf, strlen(buf));
        } else if(strchr("fFeEgGaA", conv)) {
            double d;
            if(script_value_to_number(v, &d, err)) {
                if(v->type == SCRIPT_VALUE_NUMBER) {
                    snprintf(err, SCRIPT_ERR_LEN, "format %%%c needs a dimensionless number, divide by a unit (e.g. E/1keV) or use %%s", conv);
                }
                free(b.s);
                return -1;
            }
            spec[sl++] = conv;
            spec[sl] = '\0';
            snprintf(buf, sizeof(buf), spec, d);
            sb_append(&b, buf, strlen(buf));
        } else if(conv == 's') {
            spec[sl++] = 's';
            spec[sl] = '\0';
            char *s = script_value_to_string(v);
            int l = snprintf(NULL, 0, spec, s);
            char *tmp = malloc((size_t)l + 1);
            snprintf(tmp, (size_t)l + 1, spec, s);
            sb_append(&b, tmp, (size_t)l);
            free(tmp);
            free(s);
        } else {
            free(b.s);
            snprintf(err, SCRIPT_ERR_LEN, "unsupported format conversion \"%%%c\"", conv);
            return -1;
        }
    }
    *out = b.s;
    return 0;
}

static int fn_sprintf(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in;
    char *fmt = script_value_to_string(&a[0]);
    char *s;
    int e = format_values(fmt, a + 1, n - 1, &s, err);
    free(fmt);
    if(e) {
        return -1;
    }
    *out = script_value_string_take(s);
    return 0;
}

static char *print_line(const script_value *v, size_t n) { /* Like print: values separated by spaces, newline */
    strbuf b = {0};
    sb_append(&b, "", 0);
    for(size_t i = 0; i < n; i++) {
        char *str = script_value_to_string(&v[i]);
        if(i) {
            sb_append(&b, " ", 1);
        }
        sb_append(&b, str, strlen(str));
        free(str);
    }
    sb_append(&b, "\n", 1);
    return b.s;
}

static int file_arg(script_interp *in, const script_value *v, FILE **f, char *err) {
    double d;
    if(script_value_to_number(v, &d, NULL) || d != floor(d) || d < 1 || d > (double)in->n_files || !in->files[(size_t)d - 1]) {
        char *s = script_value_to_string(v);
        snprintf(err, SCRIPT_ERR_LEN, "%s is not an open file (use the value returned by fopen())", s);
        free(s);
        return -1;
    }
    *f = in->files[(size_t)d - 1];
    return 0;
}

static int no_side_effects(script_interp *in, char *err) {
    if(in->pure_only) {
        BERR("not allowed while err() evaluates");
    }
    return 0;
}

static int fn_readlines(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in;
    (void)n;
    char *name = script_value_to_string(&a[0]);
    size_t len;
    char *text = script_read_file(name, &len);
    if(!text) {
        snprintf(err, SCRIPT_ERR_LEN, "can not read \"%s\": %s", name, strerror(errno));
        free(name);
        return -1;
    }
    free(name);
    *out = script_value_list();
    for(size_t i = 0; i < len;) { /* Lines without \n or \r\n, no empty line after the last newline */
        size_t j = i;
        while(j < len && text[j] != '\n') {
            j++;
        }
        size_t k = (j > i && text[j - 1] == '\r') ? j - 1 : j;
        char *line = malloc(k - i + 1);
        memcpy(line, text + i, k - i);
        line[k - i] = '\0';
        script_value_list_append(out, script_value_string_take(line));
        i = j + 1;
    }
    free(text);
    return 0;
}

static int fn_arg(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    if(no_side_effects(in, err)) {
        return -1;
    }
    if(in->i_arg < in->n_args) {
        *out = script_value_string(in->args[in->i_arg++]);
        return 0;
    }
    if(n > 0) { /* Default */
        *out = script_value_copy(&a[0]);
        return 0;
    }
    BERR("no arguments left (give them after \"--\" on the command line or after the file name in \"load script\")");
}

static int fn_nargs(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)a; (void)n; (void)err;
    *out = script_value_dimensionless((double)(in->n_args - in->i_arg));
    return 0;
}

static int fn_fopen(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)n;
    if(no_side_effects(in, err)) {
        return -1;
    }
    char *name = script_value_to_string(&a[0]);
    char *mode = script_value_to_string(&a[1]);
    if(strcmp(mode, "w") != 0 && strcmp(mode, "a") != 0 && strcmp(mode, "wb") != 0 && strcmp(mode, "ab") != 0) {
        free(name);
        free(mode);
        BERR("mode is \"w\" (write, the file is emptied first), \"a\" (append), or \"wb\" or \"ab\" (binary, for fwrite())");
    }
    FILE *f = fopen(name, mode);
    if(!f) {
        snprintf(err, SCRIPT_ERR_LEN, "can not open \"%s\": %s", name, strerror(errno));
        free(name);
        free(mode);
        return -1;
    }
    free(name);
    free(mode);
    in->files = realloc(in->files, sizeof(FILE *) * (in->n_files + 1)); /* Handles are not reused: a closed one stays invalid */
    in->files[in->n_files++] = f;
    *out = script_value_dimensionless((double)in->n_files);
    return 0;
}

static int fn_fclose(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)n;
    FILE *f;
    if(no_side_effects(in, err) || file_arg(in, &a[0], &f, err)) {
        return -1;
    }
    double d;
    script_value_to_number(&a[0], &d, NULL);
    in->files[(size_t)d - 1] = NULL;
    int r = fclose(f);
    *out = script_value_dimensionless(r ? -1.0 : 0.0);
    if(r) {
        BERR("closing failed: %s", strerror(errno));
    }
    return 0;
}

static int write_file(FILE *f, const char *s, script_value *out, char *err) {
    size_t l = strlen(s);
    if(fwrite(s, 1, l, f) != l) {
        BERR("writing failed: %s", strerror(errno));
    }
    *out = script_value_dimensionless((double)l);
    return 0;
}

static int fn_fprintf(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    FILE *f;
    if(no_side_effects(in, err) || file_arg(in, &a[0], &f, err)) {
        return -1;
    }
    char *fmt = script_value_to_string(&a[1]);
    char *s;
    int e = format_values(fmt, a + 2, n - 2, &s, err);
    free(fmt);
    if(e) {
        return -1;
    }
    e = write_file(f, s, out, err);
    free(s);
    return e;
}

static int byte_value(const script_value *v, unsigned char *b, char *err) {
    double d;
    if(v->type == SCRIPT_VALUE_LIST || v->type == SCRIPT_VALUE_RECORD || script_value_to_number(v, &d, NULL) || d != floor(d) || d < 0 || d > 255) {
        char *s = script_value_to_string(v);
        snprintf(err, SCRIPT_ERR_LEN, "%s is not a byte (an integer from 0 to 255)", s);
        free(s);
        return -1;
    }
    *b = (unsigned char)d;
    return 0;
}

static int fn_fwrite(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)n;
    FILE *f;
    if(no_side_effects(in, err) || file_arg(in, &a[0], &f, err)) {
        return -1;
    }
    int list = a[1].type == SCRIPT_VALUE_LIST;
    size_t len = list ? script_value_data(&a[1])->n : 1;
    unsigned char *buf = malloc(len ? len : 1);
    for(size_t i = 0; i < len; i++) {
        script_value tmp;
        if(byte_value(list ? script_list_item(script_value_data(&a[1]), i, &tmp) : &a[1], &buf[i], err)) {
            free(buf);
            return -1;
        }
    }
    size_t written = fwrite(buf, 1, len, f);
    free(buf);
    if(written != len) {
        BERR("writing failed: %s", strerror(errno));
    }
    *out = script_value_dimensionless((double)len);
    return 0;
}

static int fn_string_bytes(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n; (void)err;
    char *s = script_value_to_string(&a[0]);
    *out = script_value_list();
    for(const unsigned char *c = (const unsigned char *)s; *c; c++) {
        script_value_list_append(out, script_value_dimensionless(*c));
    }
    free(s);
    return 0;
}

#define BITS_MAX ((uint64_t)1 << 53) /* Integers of doubles are exact below this */

static int bits_arg(const script_value *v, uint64_t *out, char *err) {
    double d;
    if(script_value_to_number(v, &d, err)) {
        return -1;
    }
    if(d != floor(d) || d < 0 || d >= (double)BITS_MAX) {
        BERR("%g is not an integer from 0 to 2^53 - 1", d);
    }
    *out = (uint64_t)d;
    return 0;
}

static int fn_bits(const script_value *a, script_value *out, char *err, char op) {
    uint64_t x, y;
    if(bits_arg(&a[0], &x, err) || bits_arg(&a[1], &y, err)) {
        return -1;
    }
    *out = script_value_dimensionless((double)(op == '&' ? (x & y) : (op == '|' ? (x | y) : (x ^ y))));
    return 0;
}

static int fn_bits_and(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_bits(a, out, err, '&'); }
static int fn_bits_or(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_bits(a, out, err, '|'); }
static int fn_bits_xor(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) { (void)in; (void)n; return fn_bits(a, out, err, '^'); }

static int fn_bits_shift(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)n;
    uint64_t x;
    long k;
    if(bits_arg(&a[0], &x, err) || arg_int(&a[1], &k, err)) {
        return -1;
    }
    uint64_t r;
    if(k >= 0) {
        if(k >= 53 || (x && x >= (BITS_MAX >> k))) {
            BERR("%.0f shifted left by %li is 2^53 or more", (double)x, k);
        }
        r = x << k;
    } else {
        r = k <= -64 ? 0 : x >> -k;
    }
    *out = script_value_dimensionless((double)r);
    return 0;
}

static int fn_fprint(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    FILE *f;
    if(no_side_effects(in, err) || file_arg(in, &a[0], &f, err)) {
        return -1;
    }
    char *s = print_line(a + 1, n - 1);
    int e = write_file(f, s, out, err);
    free(s);
    return e;
}

typedef struct {
    const char *name;
    int n_min, n_max;
    script_builtin_fn fn;
    const char *usage, *help;
    const char *effect; /* Side effect (not allowed in err() or result()), NULL if none */
    int records; /* Takes records as arguments (others refuse them) */
} builtin_def;

static const builtin_def builtins[] = {
    {"sqrt", 1, 1, fn_sqrt, "sqrt(x)", "Square root, also of quantities with even unit exponents (sqrt(4m2) is 2 m)"},
    {"exp", 1, 1, fn_exp, "exp(x)", "Exponential function of a dimensionless number"},
    {"log", 1, 1, fn_log, "log(x)", "Natural logarithm of a dimensionless number"},
    {"log10", 1, 1, fn_log10, "log10(x)", "Base 10 logarithm of a dimensionless number"},
    {"sin", 1, 1, fn_sin, "sin(angle)", "Sine of an angle (e.g. 30deg) or a number (radians)"},
    {"cos", 1, 1, fn_cos, "cos(angle)", "Cosine of an angle (e.g. 30deg) or a number (radians)"},
    {"tan", 1, 1, fn_tan, "tan(angle)", "Tangent of an angle (e.g. 30deg) or a number (radians)"},
    {"asin", 1, 1, fn_asin, "asin(x)", "Inverse sine, an angle"},
    {"acos", 1, 1, fn_acos, "acos(x)", "Inverse cosine, an angle"},
    {"atan", 1, 1, fn_atan, "atan(x)", "Inverse tangent, an angle"},
    {"atan2", 2, 2, fn_atan2, "atan2(y, x)", "Angle of the point (x, y), y and x have the same dimension"},
    {"abs", 1, 1, fn_abs, "abs(x)", "Absolute value"},
    {"floor", 1, 1, fn_floor, "floor(x)", "Largest integer not greater than x"},
    {"ceil", 1, 1, fn_ceil, "ceil(x)", "Smallest integer not less than x"},
    {"int", 1, 1, fn_int, "int(x)", "Integer part of x (rounded towards zero)"},
    {"min", 1, -1, fn_min, "min(a, b, ...)", "Smallest of the values (same dimension), also of a list: min(l)"},
    {"max", 1, -1, fn_max, "max(a, b, ...)", "Largest of the values (same dimension), also of a list: max(l)"},
    {"len", 1, 1, fn_len, "len(x)", "Number of elements of a list, or characters of a string"},
    {"range", 2, 3, fn_range, "range(a, b [, step])", "List [a, a + step, ..., b], step is 1 if not given (needed for quantities with units)"},
    {"append", 2, -1, fn_append, "append(l, x, ...)", "List l with the values added at the end, e.g. l = append(l, x)", NULL, 1},
    {"sum", 1, 1, fn_sum, "sum(l)", "Sum of the elements of a list (same dimension)"},
    {"mean", 1, 1, fn_mean, "mean(l)", "Mean of the elements of a list (same dimension)"},
    {"find", 2, 2, fn_find, "find(l, x)", "Index of the first element of list l equal to x (the first element is 1), 0 if not found", NULL, 1},
    {"fields", 1, 1, fn_fields, "fields(r)", "List of the field names of a record", NULL, 1},
    {"split", 1, 2, fn_split, "split(s [, sep])", "List of the words of a string, or of its parts between separators sep"},
    {"join", 1, 2, fn_join, "join(l [, sep])", "String of the elements of a list, separated by sep (a space if not given)"},
    {"arg", 0, 1, fn_arg, "arg([default])", "Next argument of the script as a string (jabs script.jbs -- a b, load script \"file\" a b), or the default if none are left", "takes an argument of the script"},
    {"nargs", 0, 0, fn_nargs, "nargs()", "Number of arguments of the script not yet taken by arg()"},
    {"readlines", 1, 1, fn_readlines, "readlines(\"file\")", "Lines of a file as a list of strings (without newlines), e.g. do for [l in readlines(\"a.dat\")] { w = split(l) }", "reads a file"},
    {"fopen", 2, 2, fn_fopen, "fopen(\"file\", \"w\")", "Opens a file for writing (\"w\", emptied first) or appending (\"a\"), \"wb\" and \"ab\" are binary (no newline conversion on Windows, for fwrite()). The value is a handle for fprintf(), fprint(), fwrite() and fclose()", "writes a file"},
    {"fprintf", 2, -1, fn_fprintf, "fprintf(f, format, ...)", "Writes a formatted string to file f, like sprintf() (no newline is added, use \"\\n\")", "writes a file", 1},
    {"fprint", 1, -1, fn_fprint, "fprint(f, a, b, ...)", "Writes the values to file f like print: separated by spaces, with a newline", "writes a file", 1},
    {"fwrite", 2, 2, fn_fwrite, "fwrite(f, bytes)", "Writes bytes (a list of integers from 0 to 255, or one) to file f, opened with fopen(file, \"wb\"). The value is the number of bytes", "writes a file"},
    {"string_bytes", 1, 1, fn_string_bytes, "string_bytes(s)", "Bytes of a string as a list of integers (0 to 255, UTF-8 as written), e.g. string_bytes(\"A\") is [65]"},
    {"bits_and", 2, 2, fn_bits_and, "bits_and(a, b)", "Bitwise and of integers from 0 to 2^53 - 1"},
    {"bits_or", 2, 2, fn_bits_or, "bits_or(a, b)", "Bitwise or of integers from 0 to 2^53 - 1"},
    {"bits_xor", 2, 2, fn_bits_xor, "bits_xor(a, b)", "Bitwise exclusive or of integers from 0 to 2^53 - 1"},
    {"bits_shift", 2, 2, fn_bits_shift, "bits_shift(a, n)", "Integer a (0 to 2^53 - 1) shifted left by n bits, right if n is negative (bits_shift(1, 4) is 16, bits_shift(16, -4) is 1). Results of 2^53 or more are errors"},
    {"fclose", 1, 1, fn_fclose, "fclose(f)", "Closes file f (files are also closed by \"reset\" and when JaBS exits)", "writes a file"},
    {"strlen", 1, 1, fn_strlen, "strlen(s)", "Length of a string"},
    {"substr", 3, 3, fn_substr, "substr(s, i, j)", "Characters i to j of a string, the first character is 1 (same as s[i:j])"},
    {"strstrt", 2, 2, fn_strstrt, "strstrt(s, t)", "Position of string t in s (first character is 1), 0 if not found"},
    {"words", 1, 1, fn_words, "words(s)", "Number of words (separated by spaces) in a string"},
    {"word", 2, 2, fn_word, "word(s, i)", "Word i of a string, the first word is 1"},
    {"trim", 1, 1, fn_trim, "trim(s)", "String without leading and trailing spaces"},
    {"sprintf", 1, -1, fn_sprintf, "sprintf(format, ...)", "Formatted string, C style (e.g. sprintf(\"theta_%g.csv\", th))", NULL, 1},
    {"gprintf", 2, 2, fn_sprintf, "gprintf(format, x)", "Formatted string of one value"},
    {"exists", 1, 1, fn_exists, "exists(\"name\")", "True if a variable is defined"},
    {"value", 1, 2, fn_value, "value(q [, \"unit\"])", "Number of a quantity in a unit (value(2MeV, \"keV\") is 2000), in SI units if no unit is given"},
    {"dim", 1, 1, fn_dim, "dim(q)", "Dimension of a quantity as a string (e.g. \"energy\")"},
    {"pm", 2, 3, fn_pm, "pm(x, dx [, \"unit\"])", "Value with uncertainty as a string, e.g. \"32.62 +/- 0.24 tfu\" (unit can also be \"%\")"},
    {"number", 1, 1, fn_number, "number(s)", "Quantity from a string (number(\"2 MeV\") is 2 MeV)"},
    {"isnumber", 1, 1, fn_isnumber, "isnumber(s)", "True if the string is a number or a quantity"},
    {NULL, 0, 0, NULL, NULL, NULL}
};

static const builtin_def special_forms[] = { /* Arguments are expressions, not values */
    {"err", 1, 1, NULL, "err(expression)", "Uncertainty of the expression from the last fit, propagated using covariances of the fit variables. Give the expression (or a function), not a variable computed from it"},
    {"assert", 1, 2, NULL, "assert(condition [, message])", "Error \"assertion failed\" with the condition as written (and the message) if the condition is false"},
    {"result", 1, 2, NULL, "result(expression [, \"unit\"])", "Value of the expression with its uncertainty from the last fit, same as pm(expression, err(expression) [, \"unit\"])"},
    {NULL, 0, 0, NULL, NULL, NULL}
};

size_t script_interp_function_names(const script_interp *in, const char ***names) {
    size_t n = 0, cap = 64;
    const char **v = malloc(sizeof(char *) * cap);
    for(int table = 0; table < 2; table++) {
        for(const builtin_def *b = table ? special_forms : builtins; b->name; b++) {
            if(n == cap) {
                v = realloc(v, sizeof(char *) * (cap *= 2));
            }
            v[n++] = b->name;
        }
    }
    for(const func_entry *f = in ? in->funcs : NULL; f; f = f->next) {
        if(n == cap) {
            v = realloc(v, sizeof(char *) * (cap *= 2));
        }
        v[n++] = f->name;
    }
    for(const user_func *f = in ? cur_scope(in)->ufuncs : NULL; f; f = f->next) {
        if(f->removed) {
            continue;
        }
        if(n == cap) {
            v = realloc(v, sizeof(char *) * (cap *= 2));
        }
        v[n++] = f->name;
    }
    qsort(v, n, sizeof(char *), cmp_str_ptr);
    *names = v;
    return n;
}

typedef struct ftable_entry { /* Function by name: special form, host function (hides a built-in) or built-in */
    const char *name; /* NULL: empty */
    unsigned hash;
    int special; /* 1: assert, 2: err, 3: result */
    const builtin_def *form; /* Special form: its arguments and usage */
    const func_entry *host;
    const builtin_def *builtin;
} ftable_entry;

static ftable_entry *ftable_slot(const script_interp *in, const char *name, unsigned h) { /* Slot of name, or the empty slot for it */
    size_t i = h & (in->ftable_cap - 1);
    while(in->ftable[i].name && (in->ftable[i].hash != h || strcmp(in->ftable[i].name, name) != 0)) {
        i = (i + 1) & (in->ftable_cap - 1);
    }
    return &in->ftable[i];
}

static ftable_entry *ftable_add(script_interp *in, const char *name) {
    if(2 * (in->ftable_n + 1) > in->ftable_cap) {
        ftable_entry *old = in->ftable;
        size_t old_cap = in->ftable_cap;
        in->ftable_cap = old_cap ? 2 * old_cap : 256;
        in->ftable = calloc(in->ftable_cap, sizeof(ftable_entry));
        for(size_t i = 0; i < old_cap; i++) {
            if(old[i].name) {
                *ftable_slot(in, old[i].name, old[i].hash) = old[i];
            }
        }
        free(old);
    }
    unsigned h = hash_str(name);
    ftable_entry *sl = ftable_slot(in, name, h);
    if(!sl->name) {
        sl->name = name;
        sl->hash = h;
        in->ftable_n++;
    }
    return sl;
}

static void ftable_init(script_interp *in) {
    for(const builtin_def *b = builtins; b->name; b++) {
        ftable_add(in, b->name)->builtin = b;
    }
    for(const builtin_def *b = special_forms; b->name; b++) {
        ftable_entry *sl = ftable_add(in, b->name);
        sl->special = strcmp(b->name, "assert") == 0 ? 1 : (strcmp(b->name, "err") == 0 ? 2 : 3);
        sl->form = b;
    }
}

static const ftable_entry *ftable_find(const script_interp *in, const char *name);

static int call_signature(const script_interp *in, const char *name, int *n_min, int *n_max, const char **usage) { /* Special form, host or built-in function: 1 if found */
    const ftable_entry *sl = in ? ftable_find(in, name) : NULL;
    if(!sl) {
        return 0;
    }
    if(sl->special) {
        *n_min = sl->form->n_min;
        *n_max = sl->form->n_max;
        *usage = sl->form->usage;
    } else if(sl->host) {
        *n_min = sl->host->n_min;
        *n_max = sl->host->n_max;
        *usage = sl->host->usage;
    } else if(sl->builtin) {
        *n_min = sl->builtin->n_min;
        *n_max = sl->builtin->n_max;
        *usage = sl->builtin->usage;
    } else {
        return 0;
    }
    return 1;
}

static int args_count_wrong(int n_min, int n_max, size_t n) {
    return (int)n < n_min || (n_max >= 0 && (int)n > n_max);
}

static void args_count_message(char *buf, size_t size, const char *name, int n_min, int n_max, size_t n) { /* "function f takes at least 2 arguments, 1 given" */
    if(n_min == n_max) {
        snprintf(buf, size, "function %s takes %i argument%s, %zu given", name, n_min, n_min == 1 ? "" : "s", n);
    } else if(n_max < 0) {
        snprintf(buf, size, "function %s takes at least %i argument%s, %zu given", name, n_min, n_min == 1 ? "" : "s", n);
    } else {
        snprintf(buf, size, "function %s takes %i %s %i arguments, %zu given", name, n_min, n_max == n_min + 1 ? "or" : "to", n_max, n);
    }
}

static int args_count_check(script_interp *in, const script_expr *e) { /* Of a call of a special form, host or built-in function at run time: error with usage */
    int n_min, n_max;
    const char *usage;
    if(!call_signature(in, e->name, &n_min, &n_max, &usage) || !args_count_wrong(n_min, n_max, e->n_args)) {
        return 0;
    }
    char msg[256];
    args_count_message(msg, sizeof(msg), e->name, n_min, n_max, e->n_args);
    script_interp_error(in, e->loc, "%s", msg);
    if(usage) {
        vreport_note(in, e->loc, usage);
    }
    return -1;
}

static const ftable_entry *ftable_find(const script_interp *in, const char *name) {
    const ftable_entry *sl = ftable_slot(in, name, hash_str(name));
    return sl->name ? sl : NULL;
}

static int host_or_builtin(const script_interp *in, const char *name, const char **effect) { /* Function of the host or built-in (not a user function): its side effect or NULL */
    const ftable_entry *sl = ftable_find(in, name);
    const func_entry *h = sl ? sl->host : NULL;
    const builtin_def *b = sl && !h ? sl->builtin : NULL;
    *effect = h ? h->effect : (b ? b->effect : NULL);
    return h || b;
}

typedef enum {
    CALL_UNRESOLVED = 0,
    CALL_UNKNOWN,
    CALL_SPECIAL, /* target: ftable_entry */
    CALL_USER, /* user_func */
    CALL_HOST, /* func_entry */
    CALL_BUILTIN /* builtin_def */
} call_kind;

static user_func *scope_func_find(const scope *sc, const char *name);

static call_kind call_resolve(script_interp *in, const script_expr *e, const void **target) { /* Function of name(args), cached in e */
    script_expr *m = (script_expr *)e; /* Only the cache changes */
    const scope *sc = cur_scope(in);
    if(m->cache.call_kind == CALL_UNRESOLVED || m->cache.call_owner != sc || m->cache.call_gen != in->fn_gen) {
        const ftable_entry *sl = ftable_find(in, e->name);
        user_func *uf;
        if(sl && sl->special) {
            m->cache.call_kind = CALL_SPECIAL;
            m->cache.call_target = sl;
        } else if((uf = scope_func_find(sc, e->name))) {
            m->cache.call_kind = CALL_USER;
            m->cache.call_target = uf;
        } else if(sl && sl->host) {
            m->cache.call_kind = CALL_HOST;
            m->cache.call_target = sl->host;
        } else if(sl && sl->builtin) {
            m->cache.call_kind = CALL_BUILTIN;
            m->cache.call_target = sl->builtin;
        } else {
            m->cache.call_kind = CALL_UNKNOWN;
            m->cache.call_target = NULL;
        }
        m->cache.call_owner = sc;
        m->cache.call_gen = in->fn_gen;
    }
    *target = m->cache.call_target;
    return (call_kind)m->cache.call_kind;
}

static int cmp_function_info(const void *a, const void *b) {
    const char *x = ((const script_function_info *)a)->name, *y = ((const script_function_info *)b)->name;
    for(; *x && tolower((unsigned char)*x) == tolower((unsigned char)*y); x++, y++) {
    }
    return tolower((unsigned char)*x) - tolower((unsigned char)*y);
}

size_t script_interp_functions(const script_interp *in, script_function_info **out) {
    size_t n = 0;
    for(const builtin_def *b = builtins; b->name; b++) {
        n++;
    }
    for(const builtin_def *b = special_forms; b->name; b++) {
        n++;
    }
    for(const func_entry *f = in->funcs; f; f = f->next) {
        n++;
    }
    for(const user_func *f = cur_scope(in)->ufuncs; f; f = f->next) {
        n++;
    }
    for(const script_module *m = cur_scope(in)->modules; m; m = m->next) {
        for(const user_func *f = m->sc.ufuncs; f; f = f->next) {
            n++;
        }
    }
    script_function_info *info = calloc(n ? n : 1, sizeof(script_function_info));
    size_t i = 0;
    for(const builtin_def *b = builtins; b->name; b++) {
        info[i++] = (script_function_info) {.name = b->name, .usage = b->usage, .help = b->help};
    }
    for(const builtin_def *b = special_forms; b->name; b++) {
        info[i++] = (script_function_info) {.name = b->name, .usage = b->usage, .help = b->help};
    }
    for(const func_entry *f = in->funcs; f; f = f->next) {
        info[i++] = (script_function_info) {.name = f->name, .usage = f->usage ? f->usage : f->name, .help = f->help ? f->help : ""};
    }
    for(const user_func *f = cur_scope(in)->ufuncs; f; f = f->next) {
        info[i++] = (script_function_info) {.name = f->name, .usage = f->text,
                                            .help = user_func_impure(in, f, NULL) ? "User function, not pure (has side effects, can not be used in err() or result())" : "User function", .user = 1};
    }
    for(const script_module *m = cur_scope(in)->modules; m; m = m->next) {
        for(const user_func *f = m->sc.ufuncs; f; f = f->next) {
            info[i++] = (script_function_info) {.name = f->qname, .usage = f->qtext,
                                                .help = user_func_impure(in, f, NULL) ? "Function of a module, not pure (has side effects, can not be used in err() or result())" : "Function of a module", .user = 1};
        }
    }
    qsort(info, n, sizeof(script_function_info), cmp_function_info);
    *out = info;
    return n;
}

int script_interp_register_function(script_interp *in, const char *name, int n_min, int n_max, script_builtin_fn fn, const char *usage, const char *help) {
    return script_interp_register_function_ex(in, name, n_min, n_max, fn, usage, help, NULL, 0);
}

int script_interp_register_function_ex(script_interp *in, const char *name, int n_min, int n_max, script_builtin_fn fn, const char *usage, const char *help, const char *effect, int lists) {
    if(!in || !name || !fn) {
        return -1;
    }
    func_entry *f = calloc(1, sizeof(func_entry));
    f->name = str_dup(name);
    f->usage = usage;
    f->help = help;
    f->n_min = n_min;
    f->n_max = n_max;
    f->fn = fn;
    f->effect = effect;
    f->lists = lists;
    f->next = in->funcs;
    in->funcs = f;
    ftable_add(in, f->name)->host = f; /* The last one registered */
    in->fn_gen++;
    return 0;
}

/* Interpreter */

script_interp *script_interp_new(const script_host *host) {
    script_interp *in = calloc(1, sizeof(script_interp));
    if(host) {
        in->host = *host;
    }
    in->max_depth = SCRIPT_INTERP_DEPTH_MAX_DEFAULT;
    ftable_init(in);
    return in;
}

void script_interp_set_args(script_interp *in, char * const *args, size_t n) {
    strs_free(in->args, in->n_args);
    in->args = NULL;
    in->n_args = 0;
    in->i_arg = 0;
    if(n) {
        in->args = malloc(sizeof(char *) * n);
        for(size_t i = 0; i < n; i++) {
            in->args[i] = str_dup(args[i]);
        }
        in->n_args = n;
    }
}

size_t script_interp_files_close(script_interp *in) {
    size_t n = 0;
    for(size_t i = 0; i < in->n_files; i++) {
        if(in->files[i]) {
            fclose(in->files[i]);
            in->files[i] = NULL;
            n++;
        }
    }
    return n;
}

void script_interp_free(script_interp *in) {
    if(!in) {
        return;
    }
    script_interp_vars_clear(in);
    strs_free(in->module_dirs, in->n_module_dirs);
    free(in->importing); /* Empty, the strings are freed by exec_import() */
    for(size_t i = 0; i < NS_CACHE_SIZE; i++) {
        free(in->ns_cache[i].name);
    }
    free(in->top_filename);
    script_interp_files_close(in);
    free(in->files);
    script_interp_set_args(in, NULL, 0);
    free(in->ftable);
    func_entry *f = in->funcs;
    while(f) {
        func_entry *next = f->next;
        free(f->name);
        free(f);
        f = next;
    }
    free(in);
}

void script_interp_set_max_depth(script_interp *in, int depth) {
    in->max_depth = depth;
}

void *script_interp_host_ctx(const script_interp *in) {
    return in->host.ctx;
}

unsigned long script_interp_current_run(const script_interp *in) {
    return in->run;
}

const script_program *script_interp_current_program(const script_interp *in) {
    return in->prog;
}

const script_stmt *script_interp_current_statement(const script_interp *in) {
    return in->stmt;
}

int script_interp_depth(const script_interp *in) {
    return in->depth;
}

const char *script_interp_module_current(const script_interp *in) {
    return in->module ? in->module->name : NULL;
}

int script_interp_error_line(const script_interp *in) {
    return in->error_line;
}

int script_interp_max_depth(const script_interp *in) {
    return in->max_depth;
}

static int is_ns_root(script_interp *in, const char *name) { /* The host is asked once per name */
    if(strcmp(name, "script") == 0) {
        return 1;
    }
    if(!in->host.ns_is_root) {
        return 0;
    }
    unsigned h = hash_str(name);
    for(unsigned i = 0; i < NS_CACHE_SIZE; i++) {
        unsigned k = (h + i) & (NS_CACHE_SIZE - 1);
        if(!in->ns_cache[k].name) {
            int root = in->host.ns_is_root(in->host.ctx, name);
            if(i < NS_CACHE_SIZE / 2) { /* Keep probes short, others are asked every time */
                in->ns_cache[k].name = str_dup(name);
                in->ns_cache[k].hash = h;
                in->ns_cache[k].root = root;
            }
            return root;
        }
        if(in->ns_cache[k].hash == h && strcmp(in->ns_cache[k].name, name) == 0) {
            return in->ns_cache[k].root;
        }
    }
    return in->host.ns_is_root(in->host.ctx, name);
}

static int eval_ns_script(script_interp *in, const script_expr *e, script_value *out) { /* script.file, script.line, script.function: where e is */
    const char *member = e->kind == SCRIPT_EXPR_MEMBER && e->a && e->a->kind == SCRIPT_EXPR_VAR ? e->name : NULL;
    if(!member) {
        script_interp_error(in, e->loc, "use script.file, script.line or script.function");
        return -1;
    }
    if(strcmp(member, "file") == 0) {
        const char *filename = report_filename(in);
        *out = script_value_string(filename ? filename : "");
    } else if(strcmp(member, "line") == 0) {
        *out = script_value_dimensionless(e->loc.line);
    } else if(strcmp(member, "function") == 0) {
        *out = script_value_string(in->frame ? in->frame->f->name : "");
    } else {
        script_interp_error(in, e->loc, "\"%s\" is not a member of script (file, line or function)", member);
        return -1;
    }
    return 0;
}

static int eval(script_interp *in, const script_expr *e, script_value *out);

static void free_path(script_path_segment *path, size_t n) {
    for(size_t i = 0; i < n; i++) {
        for(int k = 0; k < path[i].n_index; k++) {
            script_value_free(&path[i].index[k]);
        }
    }
    free(path);
}

static int build_path(script_interp *in, const script_expr *e, script_path_segment **path_out, size_t *n_out) {
    size_t n = 0;
    for(const script_expr *x = e; x; x = (x->kind == SCRIPT_EXPR_VAR) ? NULL : x->a) {
        if(x->kind == SCRIPT_EXPR_MEMBER || x->kind == SCRIPT_EXPR_VAR) {
            n++;
        }
    }
    script_path_segment *path = calloc(n, sizeof(script_path_segment));
    size_t i = n;
    const script_expr *pending[SCRIPT_PATH_INDEX_MAX]; /* Outermost first */
    int n_pending = 0;
    for(const script_expr *x = e; x; x = (x->kind == SCRIPT_EXPR_VAR) ? NULL : x->a) {
        if(x->kind == SCRIPT_EXPR_INDEX) {
            if(n_pending == SCRIPT_PATH_INDEX_MAX || x->is_range) {
                script_interp_error(in, x->loc, x->is_range ? "ranges can not be used here" : "at most %i indices are allowed per name", SCRIPT_PATH_INDEX_MAX);
                free_path(path, n);
                return -1;
            }
            pending[n_pending++] = x;
            continue;
        }
        i--;
        path[i].name = x->name;
        for(int k = 0; k < n_pending; k++) {
            const script_expr *ix = pending[n_pending - 1 - k]->b;
            if(eval(in, ix, &path[i].index[k])) {
                free_path(path, n);
                return -1;
            }
            if(path[i].index[k].type == SCRIPT_VALUE_LIST || path[i].index[k].type == SCRIPT_VALUE_RECORD) {
                script_interp_error(in, ix->loc, "an index can not be a %s", script_value_type_name(&path[i].index[k]));
                path[i].n_index++;
                free_path(path, n);
                return -1;
            }
            path[i].n_index++;
        }
        n_pending = 0;
    }
    *path_out = path;
    *n_out = n;
    return 0;
}

static const script_expr *path_root(const script_expr *e) {
    while(e && (e->kind == SCRIPT_EXPR_MEMBER || e->kind == SCRIPT_EXPR_INDEX)) {
        e = e->a;
    }
    return e;
}

static int eval_ns(script_interp *in, const script_expr *e, script_value *out) {
    const script_expr *root = path_root(e);
    if(root && root->kind == SCRIPT_EXPR_VAR && strcmp(root->name, "script") == 0) {
        return eval_ns_script(in, e, out);
    }
    if(!in->host.ns_get) {
        script_interp_error(in, e->loc, "namespaces are not available");
        return -1;
    }
    script_path_segment *path;
    size_t n;
    if(build_path(in, e, &path, &n)) {
        return -1;
    }
    char err[SCRIPT_ERR_LEN] = "";
    int r = in->host.ns_get(in->host.ctx, in, path, n, out, err);
    in->ns_reads++;
    free_path(path, n);
    if(r) {
        script_interp_error(in, e->loc, "%s", *err ? err : "can not read value");
        return -1;
    }
    return 0;
}

static int list_index(script_interp *in, const script_expr *ix, size_t n, long i, int slice_end) { /* Checks a 1-based index of a list of n, slice_end allows n + 1 */
    if(i < 1 || i > (long)n + slice_end) {
        script_interp_error(in, ix->loc, "index %li is out of range (list has %zu element%s)", i, n, n == 1 ? "" : "s");
        return -1;
    }
    return 0;
}

static int index_var_root(script_interp *in, const script_expr *e) { /* x[...] where x is a variable, not a namespace */
    const script_expr *root = path_root(e);
    int from_ns;
    return root && root->kind == SCRIPT_EXPR_VAR && (var_lookup_expr(in, root, &from_ns) || !is_ns_root(in, root->name));
}

static void field_names(const script_value *rec, char *buf, size_t n) { /* "a, b, c" */
    buf[0] = '\0';
    for(size_t i = 0, l = 0; i < script_value_data(rec)->n && l < n; i++) {
        l += (size_t)snprintf(buf + l, n - l, "%s%s", i ? ", " : "", script_value_data(rec)->shape->names[i]);
    }
}

static script_value *record_field(script_interp *in, const script_value *rec, const script_expr *e) { /* e: member expression, error if not a record or no such field */
    if(rec->type != SCRIPT_VALUE_RECORD) {
        script_interp_error(in, e->loc, "only records have fields (got %s)", script_value_type_name(rec));
        return NULL;
    }
    script_value *f = script_value_record_field(rec, e->name);
    if(!f) {
        char names[SCRIPT_ERR_LEN];
        field_names(rec, names, sizeof(names));
        script_interp_error(in, e->loc, "no field \"%s\" in the record (fields: %s)", e->name, names);
    }
    return f;
}

static int simple_expr(script_interp *in, const script_expr *e) { /* Changes no variable: indices of a variable can be evaluated while it is referenced */
    if(!e) {
        return 1;
    }
    if(e->kind == SCRIPT_EXPR_INCR) {
        return 0;
    }
    if(e->kind == SCRIPT_EXPR_CALL) {
        const char *effect;
        const void *t;
        call_kind k = e->a ? CALL_UNKNOWN : call_resolve(in, e, &t);
        effect = k == CALL_HOST ? ((const func_entry *)t)->effect : (k == CALL_BUILTIN ? ((const builtin_def *)t)->effect : "");
        if(effect) {
            return 0;
        }
    }
    if(!simple_expr(in, e->a) || !simple_expr(in, e->b) || !simple_expr(in, e->c)) {
        return 0;
    }
    for(size_t i = 0; i < e->n_args; i++) {
        if(!simple_expr(in, e->args[i])) {
            return 0;
        }
    }
    return 1;
}

static const script_value *field_cached(const script_value *rec, const script_expr *e);

static script_module *module_of_root(script_interp *in, const script_expr *root) { /* VAR naming an imported module, not hidden by a parameter or a local */
    if(!root || root->kind != SCRIPT_EXPR_VAR || (in->frame && frame_var(in->frame, root->name))) {
        return NULL;
    }
    return module_find(in, root->name);
}

static int module_member(script_interp *in, const script_expr *e, const script_value **out) { /* 1 if e is module.name: *out its value, NULL if not found (error reported) */
    *out = NULL;
    if(e->kind != SCRIPT_EXPR_MEMBER) {
        return 0;
    }
    script_module *m = module_of_root(in, e->a);
    if(!m) {
        return 0;
    }
    if(strcmp(e->name, "file") == 0) {
        *out = &m->file;
        return 1;
    }
    if(strcmp(e->name, "module") == 0) {
        *out = &m->info;
        return 1;
    }
    if(name_set_has(&m->privates, e->name)) {
        script_interp_error(in, e->loc, "%s is private in module %s", e->name, m->name);
        return 1;
    }
    const var_entry *v = scope_var_find(&m->sc, e->name);
    if(v) {
        *out = &v->value;
        in->ns_reads += v->from_ns;
    } else if(scope_func_find(&m->sc, e->name)) {
        script_interp_error(in, e->loc, "%s.%s is a function, call it with arguments: %s.%s(...)", m->name, e->name, m->name, e->name);
    } else {
        script_interp_error(in, e->loc, "module %s has no variable \"%s\"", m->name, e->name);
    }
    return 1;
}

static int element_ref(script_interp *in, const script_expr *e, const script_value **out) { /* x, x[i], x.name (and chains) without a copy, *out NULL if e is not such an element. Nonzero: error (reported). */
    *out = NULL;
    const script_value *base;
    switch(e->kind) {
        case SCRIPT_EXPR_VAR: {
            int from_ns;
            *out = var_lookup_expr(in, e, &from_ns);
            in->ns_reads += *out ? from_ns : 0;
            return 0;
        }
        case SCRIPT_EXPR_INDEX: {
            if(e->is_range || !simple_expr(in, e->b)) {
                return 0;
            }
            if(element_ref(in, e->a, &base)) {
                return -1;
            }
            if(!base || base->type != SCRIPT_VALUE_LIST) {
                return 0;
            }
            script_value iv;
            if(eval(in, e->b, &iv)) {
                return -1;
            }
            long i;
            char err[SCRIPT_ERR_LEN];
            int r = arg_int(&iv, &i, err);
            script_value_free(&iv);
            const script_list *l = script_value_data(base);
            if(!r && i >= 1 && i <= (long)l->n && l->kind == SCRIPT_LIST_VALUES) { /* Elements of packed lists are not stored as values, and are not lists or records */
                *out = &l->u.items[i - 1];
            }
            return 0; /* Errors are reported when evaluated */
        }
        case SCRIPT_EXPR_MEMBER: {
            if(module_member(in, e, out)) {
                return *out ? 0 : -1;
            }
            const script_expr *root = path_root(e);
            int from_ns;
            if(!root || root->kind != SCRIPT_EXPR_VAR || (!var_lookup_expr(in, root, &from_ns) && is_ns_root(in, root->name))) {
                return 0;
            }
            if(element_ref(in, e->a, &base)) {
                return -1;
            }
            *out = base ? field_cached(base, e) : NULL;
            return 0;
        }
        default:
            return 0;
    }
}

static const script_value *field_cached(const script_value *rec, const script_expr *e) { /* Field of member e in a record, index cached in e by shape. NULL if not a record or no such field. */
    if(rec->type != SCRIPT_VALUE_RECORD) {
        return NULL;
    }
    script_expr *m = (script_expr *)e; /* Only the cache changes */
    script_shape *shape = script_value_data(rec)->shape;
    if(m->cache.shape != shape) {
        long i = script_shape_index(shape, e->name);
        if(i < 0) {
            return NULL;
        }
        script_shape_release(m->cache.shape);
        m->cache.shape = script_shape_ref(shape); /* Kept alive: the address is not reused for another shape */
        m->cache.index = (size_t)i;
    }
    return &script_value_data(rec)->u.items[m->cache.index];
}

static int eval_field(script_interp *in, const script_expr *e, script_value *out) { /* r.name */
    script_value owned = script_value_none();
    const script_value *base;
    if(element_ref(in, e->a, &base)) {
        return -1;
    }
    if(!base) {
        if(eval(in, e->a, &owned)) {
            return -1;
        }
        base = &owned;
    }
    const script_value *f = field_cached(base, e);
    if(!f) {
        f = record_field(in, base, e); /* Error */
    }
    if(f) {
        *out = script_value_copy(f);
    }
    script_value_free(&owned);
    return f ? 0 : -1;
}

static int eval_index(script_interp *in, const script_expr *e, script_value *out) {
    if(!index_var_root(in, e)) {
        const script_expr *root = path_root(e);
        if(root && root->kind == SCRIPT_EXPR_VAR) {
            return eval_ns(in, e, out);
        }
    }
    script_value owned = script_value_none();
    const script_value *base = NULL;
    if(simple_expr(in, e->b) && simple_expr(in, e->c) && element_ref(in, e->a, &base)) {
        return -1;
    }
    if(!base) {
        if(eval(in, e->a, &owned)) {
            return -1;
        }
        base = &owned;
    }
    if(base->type != SCRIPT_VALUE_STRING && base->type != SCRIPT_VALUE_LIST) {
        script_interp_error(in, e->loc, "only strings and lists can be indexed (got %s)", script_value_type_name(base));
        script_value_free(&owned);
        return -1;
    }
    int is_list = (base->type == SCRIPT_VALUE_LIST);
    long len = is_list ? (long)script_value_data(base)->n : (long)strlen(script_value_str(base));
    long i = 1, j = len;
    char err[SCRIPT_ERR_LEN];
    script_value v;
    if(e->b) {
        if(eval(in, e->b, &v)) {
            script_value_free(&owned);
            return -1;
        }
        int r = arg_int(&v, &i, err);
        script_value_free(&v);
        if(r) {
            script_interp_error(in, e->b->loc, "%s", err);
            script_value_free(&owned);
            return -1;
        }
    }
    if(!e->is_range) {
        j = i;
    } else if(e->c) {
        if(eval(in, e->c, &v)) {
            script_value_free(&owned);
            return -1;
        }
        int r = arg_int(&v, &j, err);
        script_value_free(&v);
        if(r) {
            script_interp_error(in, e->c->loc, "%s", err);
            script_value_free(&owned);
            return -1;
        }
    }
    if(!is_list) {
        *out = script_value_string_take(substring(script_value_str(base), i, j));
    } else if(!e->is_range) {
        if(list_index(in, e->b, script_value_data(base)->n, i, 0)) {
            script_value_free(&owned);
            return -1;
        }
        script_value tmp;
        *out = script_value_copy(script_list_item(script_value_data(base), (size_t)(i - 1), &tmp));
    } else {
        if(i < 1 || i > len + 1 || j < i - 1 || j > len) { /* Start 1 to n + 1, end start - 1 (empty) to n */
            script_interp_error(in, e->loc, "slice %li:%li is out of range (list has %li element%s)", i, j, len, len == 1 ? "" : "s");
            script_value_free(&owned);
            return -1;
        }
        *out = script_value_list();
        for(long k = i; k <= j; k++) {
            script_value tmp;
            script_value_list_append(out, script_value_copy(script_list_item(script_value_data(base), (size_t)(k - 1), &tmp)));
        }
    }
    script_value_free(&owned);
    return 0;
}

static script_value *var_storage(script_interp *in, const char *name, script_loc loc, var_entry **ve, int *fail) { /* Value of a variable to change in place: local, or global (not in err()). NULL: undefined, or a global in a function without "global". */
    *ve = NULL;
    script_value *v = frame_var(in->frame, name);
    if(v || !frame_is_global(in->frame, name)) {
        return v;
    }
    *ve = var_find(in, name);
    if(*ve && in->pure_only) {
        script_interp_error(in, loc, "global variable \"%s\" can not be changed while err() evaluates", name);
        *fail = 1;
        return NULL;
    }
    return *ve ? &(*ve)->value : NULL;
}

static script_exec_status assign_element(script_interp *in, const script_expr *t, const script_value *v, int from_ns) { /* l[i][j] = v, r.name = v, r.data[i].counts = v */
    size_t n = 0;
    const script_expr *x = t;
    for(; x->kind == SCRIPT_EXPR_INDEX || x->kind == SCRIPT_EXPR_MEMBER; x = x->a) {
        if(x->kind == SCRIPT_EXPR_INDEX && x->is_range) {
            script_interp_error(in, x->loc, "a slice can not be assigned to, only an element");
            return SCRIPT_EXEC_ERROR;
        }
        n++;
    }
    if(x->kind != SCRIPT_EXPR_VAR) {
        script_interp_error(in, t->loc, "can not assign to this (only variables, list elements, fields and namespace members can be assigned to)");
        return SCRIPT_EXEC_ERROR;
    }
    const script_expr **chain = malloc(sizeof(script_expr *) * n); /* Outermost first */
    long *idx = calloc(n, sizeof(long));
    size_t j = 0;
    for(const script_expr *y = t; y != x; y = y->a) {
        chain[j++] = y;
    }
    char err[SCRIPT_ERR_LEN];
    int fail = 0;
    for(size_t k = n; k-- > 0 && !fail;) { /* Indices before anything is changed */
        if(chain[k]->kind != SCRIPT_EXPR_INDEX) {
            continue;
        }
        script_value iv;
        if(eval(in, chain[k]->b, &iv)) {
            fail = 1;
            break;
        }
        if(arg_int(&iv, &idx[k], err)) {
            script_interp_error(in, chain[k]->b->loc, "%s", err);
            fail = 1;
        }
        script_value_free(&iv);
    }
    script_value whole = script_value_none();
    var_entry *ve = NULL;
    script_value *root = fail ? NULL : var_storage(in, x->name, t->loc, &ve, &fail);
    if(!fail && !root) {
        int var_from_ns;
        const script_value *cur = var_lookup(in, x->name, &var_from_ns);
        if(!cur) {
            script_interp_error(in, x->loc, "undefined variable \"%s\"", x->name);
            fail = 1;
        } else { /* A global in a function: the function gets a changed copy, as with x = v */
            whole = script_value_copy(cur);
            root = &whole;
        }
    }
    script_value *target = root;
    script_value *set_list = NULL; /* Last index: script_list_set(), keeps packed lists packed */
    size_t set_i = 0;
    for(size_t k = n; k-- > 0 && !fail;) {
        script_value_unshare(target); /* Copies of the variable keep their values */
        if(chain[k]->kind == SCRIPT_EXPR_MEMBER) { /* Only existing fields */
            target = record_field(in, target, chain[k]);
            fail = !target;
            continue;
        }
        if(target->type != SCRIPT_VALUE_LIST) {
            script_interp_error(in, chain[k]->loc, "only elements of a list can be assigned to (got %s)", script_value_type_name(target));
            fail = 1;
            break;
        }
        if(list_index(in, chain[k]->b, script_value_data(target)->n, idx[k], 0)) {
            fail = 1;
            break;
        }
        if(k == 0) {
            set_list = target;
            set_i = (size_t)(idx[k] - 1);
        } else {
            target = script_list_item_mut(target, (size_t)(idx[k] - 1));
        }
    }
    free(chain);
    free(idx);
    if(!fail) {
        script_value tmp = script_value_copy(v);
        if(set_list) {
            script_list_set(set_list, set_i, tmp);
        } else {
            script_value_free(target);
            *target = tmp;
        }
        if(root == &whole) {
            fail = var_assign(in, x->name, &whole, from_ns, t->loc);
        } else if(ve) {
            ve->from_ns = from_ns || ve->from_ns;
        }
    }
    script_value_free(&whole);
    return fail ? SCRIPT_EXEC_ERROR : SCRIPT_EXEC_OK;
}

static const user_func *user_func_find_const(const script_interp *in, const char *name);

typedef int (*expr_visit_fn)(const script_expr *e, void *data);

static int stmt_exprs(const script_stmt *s, expr_visit_fn fn, void *data) { /* Expressions of s and nested statements, stops at nonzero */
    if(!s) {
        return 0;
    }
    const script_expr *own[] = {s->target && s->target->kind != SCRIPT_EXPR_VAR ? s->target : NULL, s->value, s->cond, s->start, s->end, s->step, s->list};
    for(size_t i = 0; i < sizeof(own) / sizeof(own[0]); i++) {
        int r = own[i] ? fn(own[i], data) : 0;
        if(r) {
            return r;
        }
    }
    for(size_t i = 0; i < s->n_exprs; i++) {
        int r = fn(s->exprs[i], data);
        if(r) {
            return r;
        }
    }
    for(size_t i = 0; i < s->n_args; i++) {
        int r = s->args[i].expr ? fn(s->args[i].expr, data) : 0;
        if(r) {
            return r;
        }
    }
    int r;
    if((r = stmt_exprs(s->then_s, fn, data)) || (r = stmt_exprs(s->else_s, fn, data)) || (r = stmt_exprs(s->body, fn, data))) {
        return r;
    }
    for(size_t i = 0; i < s->n_stmts; i++) {
        if((r = stmt_exprs(s->stmts[i], fn, data))) {
            return r;
        }
    }
    return 0;
}

static int func_has_own(const user_func *f, const char *name) { /* Parameter or local of f */
    return f && (strs_has(f->params, f->n_params, name) || strs_has(f->locals, f->n_locals, name));
}

typedef struct constant_search {
    const script_interp *in;
    const user_func *f;
    int depth;
    const char *found;
} constant_search;

static const char *constant_from_ns(const script_interp *in, const script_expr *e, const user_func *f, int depth);

static int constant_visit(const script_expr *e, void *data) {
    constant_search *cs = data;
    cs->found = constant_from_ns(cs->in, e, cs->f, cs->depth);
    return cs->found != NULL;
}

static const char *constant_from_ns(const script_interp *in, const script_expr *e, const user_func *f, int depth) { /* Variable in e computed from namespace values, also in called functions (f: params and locals of e) */
    if(!e || depth > 32) {
        return NULL;
    }
    if(e->kind == SCRIPT_EXPR_VAR) {
        if(func_has_own(f, e->name)) {
            return NULL;
        }
        const var_entry *v = scope_var_find(func_scope(in, f), e->name);
        return v && v->from_ns ? v->name : NULL;
    }
    const char *name;
    if((name = constant_from_ns(in, e->a, f, depth)) || (name = constant_from_ns(in, e->b, f, depth)) || (name = constant_from_ns(in, e->c, f, depth))) {
        return name;
    }
    for(size_t i = 0; i < e->n_args; i++) {
        if((name = constant_from_ns(in, e->args[i], f, depth))) {
            return name;
        }
    }
    const user_func *called = e->kind == SCRIPT_EXPR_CALL ? call_func_in(func_scope(in, f), e) : NULL;
    if(!called) {
        return NULL;
    }
    if(!called->block) {
        return constant_from_ns(in, called->body, called, depth + 1);
    }
    constant_search cs = {.in = in, .f = called, .depth = depth + 1};
    stmt_exprs(called->block, constant_visit, &cs);
    return cs.found;
}

/* Purity: err() evaluates its expression many times, functions it calls must not have side effects */

typedef struct purity {
    const script_interp *in;
    const user_func **visited;
    size_t n_visited;
    char msg[SCRIPT_ERR_LEN];
} purity;

static int impure_expr(purity *pu, const script_expr *e, const user_func *owner, script_loc owner_loc);

static void purity_where(const user_func *f, script_loc loc, char *buf, size_t n) {
    if(f->filename) {
        snprintf(buf, n, "%s:%i", f->filename, loc.line);
    } else {
        snprintf(buf, n, "line %i", loc.line);
    }
}

static int impure_found(purity *pu, const user_func *f, script_loc loc, const char *what, const char *name) {
    char where[SCRIPT_ERR_LEN];
    purity_where(f, loc, where, sizeof(where));
    char w[SCRIPT_ERR_LEN];
    snprintf(w, sizeof(w), what, name ? name : "");
    snprintf(pu->msg, sizeof(pu->msg), "function %s is not pure: %s at %s", f->qname ? f->qname : f->name, w, where);
    return 1;
}

static int local_target(const user_func *f, const script_expr *t) { /* Assignment to t changes only a local variable (or its elements) of f */
    const script_expr *root = path_root(t);
    if(!f || !root || root->kind != SCRIPT_EXPR_VAR) {
        return 0;
    }
    for(const script_expr *x = t; x != root; x = x->a) {
        if(x->kind != SCRIPT_EXPR_INDEX && x->kind != SCRIPT_EXPR_MEMBER) {
            return 0;
        }
    }
    if(strs_has(f->params, f->n_params, root->name)) {
        return 1;
    }
    return f->block && strs_has(f->locals, f->n_locals, root->name) && !strs_has(f->globals, f->n_globals, root->name);
}

static int impure_stmt(purity *pu, const user_func *f, const script_stmt *s) {
    if(!s) {
        return 0;
    }
    int global_var = s->var && strs_has(f->globals, f->n_globals, s->var);
    switch(s->kind) {
        case SCRIPT_STMT_COMMAND:
            return impure_found(pu, f, s->loc, "command \"%s\"", s->n_args ? s->args[0].text : "");
        case SCRIPT_STMT_ASSIGN:
            if(!local_target(f, s->target)) {
                const script_expr *root = path_root(s->target);
                const char *name = root && root->kind == SCRIPT_EXPR_VAR ? root->name : "?";
                return impure_found(pu, f, s->loc, s->target->kind == SCRIPT_EXPR_MEMBER ? "assignment to a member of \"%s\"" : (f->module ? "assignment to variable \"%s\" of the module" : "assignment to global variable \"%s\""), name);
            }
            break;
        case SCRIPT_STMT_FOR_RANGE:
        case SCRIPT_STMT_FOR_IN:
            if(global_var) {
                return impure_found(pu, f, s->loc, "loop variable \"%s\" is global", s->var);
            }
            break;
        case SCRIPT_STMT_UNDEFINE:
            for(size_t i = 0; i < s->n_names; i++) {
                if(strs_has(f->globals, f->n_globals, s->names[i])) {
                    return impure_found(pu, f, s->loc, "undefine of global \"%s\"", s->names[i]);
                }
            }
            break;
        case SCRIPT_STMT_EVAL:
            return impure_found(pu, f, s->loc, "eval%s", NULL);
        case SCRIPT_STMT_EXIT:
            return impure_found(pu, f, s->loc, "exit%s", NULL);
        default:
            break;
    }
    const script_expr *own[] = {s->target && s->target->kind != SCRIPT_EXPR_VAR ? s->target : NULL, s->value, s->cond, s->start, s->end, s->step, s->list};
    for(size_t i = 0; i < sizeof(own) / sizeof(own[0]); i++) {
        if(impure_expr(pu, own[i], f, s->loc)) {
            return 1;
        }
    }
    for(size_t i = 0; i < s->n_exprs; i++) {
        if(impure_expr(pu, s->exprs[i], f, s->loc)) {
            return 1;
        }
    }
    if(impure_stmt(pu, f, s->then_s) || impure_stmt(pu, f, s->else_s) || impure_stmt(pu, f, s->body)) {
        return 1;
    }
    for(size_t i = 0; i < s->n_stmts; i++) {
        if(impure_stmt(pu, f, s->stmts[i])) {
            return 1;
        }
    }
    return 0;
}

static int impure_func(purity *pu, const user_func *f) {
    for(size_t i = 0; i < pu->n_visited; i++) {
        if(pu->visited[i] == f) { /* Being checked (recursion) or already found pure */
            return 0;
        }
    }
    pu->visited = realloc(pu->visited, sizeof(user_func *) * (pu->n_visited + 1));
    pu->visited[pu->n_visited++] = f;
    if(f->block) {
        return impure_stmt(pu, f, f->block);
    }
    return impure_expr(pu, f->body, f, f->body ? f->body->loc : (script_loc){0, 0, 0, 0});
}

static int impure_expr(purity *pu, const script_expr *e, const user_func *owner, script_loc owner_loc) { /* owner: function whose body e is, NULL at the call of err() */
    if(!e) {
        return 0;
    }
    if(impure_expr(pu, e->a, owner, owner_loc) || impure_expr(pu, e->b, owner, owner_loc) || impure_expr(pu, e->c, owner, owner_loc)) {
        return 1;
    }
    for(size_t i = 0; i < e->n_args; i++) {
        if(impure_expr(pu, e->args[i], owner, owner_loc)) {
            return 1;
        }
    }
    if(e->kind == SCRIPT_EXPR_INCR && !local_target(owner, e->a)) { /* err() evaluates many times, even a local of the caller would change */
        const script_expr *root = path_root(e->a);
        const char *name = root && root->kind == SCRIPT_EXPR_VAR ? root->name : "?";
        if(owner) {
            return impure_found(pu, owner, owner->block ? owner_loc : e->loc, "\"%s\" changes a global variable or member", e->op == SCRIPT_OP_ADD ? "++" : "--") || 1;
        }
        snprintf(pu->msg, sizeof(pu->msg), "\"%s\" changes \"%s\"", e->op == SCRIPT_OP_ADD ? "++" : "--", name);
        return 1;
    }
    const user_func *g = e->kind == SCRIPT_EXPR_CALL ? call_func_in(func_scope(pu->in, owner), e) : NULL;
    const char *effect = NULL;
    if(e->kind == SCRIPT_EXPR_CALL && !e->a && !g && host_or_builtin(pu->in, e->name, &effect) && effect) {
        if(owner) {
            char what[SCRIPT_ERR_LEN];
            snprintf(what, sizeof(what), "%s() %s", e->name, effect);
            return impure_found(pu, owner, owner->block ? owner_loc : e->loc, "%s", what);
        }
        snprintf(pu->msg, sizeof(pu->msg), "%s() %s", e->name, effect);
        return 1;
    }
    if(g && impure_func(pu, g)) {
        if(owner) {
            char where[SCRIPT_ERR_LEN];
            purity_where(owner, owner->block ? owner_loc : e->loc, where, sizeof(where));
            size_t l = strlen(pu->msg);
            snprintf(pu->msg + l, sizeof(pu->msg) - l, " (called from %s at %s)", owner->name, where);
        }
        return 1;
    }
    return 0;
}

static int user_func_impure(const script_interp *in, const user_func *f, char *msg) { /* msg: SCRIPT_ERR_LEN or NULL */
    purity pu = {.in = in};
    int r = impure_func(&pu, f);
    free(pu.visited);
    if(msg) {
        snprintf(msg, SCRIPT_ERR_LEN, "%s", pu.msg);
    }
    return r;
}

static int check_pure(script_interp *in, const script_expr *e, script_loc loc, const char *caller) { /* Before err() or result() evaluates anything */
    purity pu = {.in = in};
    int r = impure_expr(&pu, e, NULL, loc);
    free(pu.visited);
    if(r) {
        script_interp_error(in, loc, "%s: %s. Functions used in err() and result() must not have side effects", caller, pu.msg);
        return -1;
    }
    return 0;
}

static int uncertainty_of(script_interp *in, const script_expr *e, script_value *out) { /* err(expr), purity checked */
    if(!in->host.uncertainty) {
        script_interp_error(in, e->loc, "err() is not available");
        return -1;
    }
    const char *constant = constant_from_ns(in, e->args[0], in->frame ? in->frame->f : NULL, 0);
    if(constant) {
        script_interp_warning(in, e->loc, "variable \"%s\" was computed from simulation, fit or sample values, but here it is a constant: its uncertainty is not included. Use the expression or a function instead.", constant);
    }
    char err[SCRIPT_ERR_LEN] = "";
    *out = script_value_none();
    in->pure_only++;
    int r = in->host.uncertainty(in->host.ctx, in, e->args[0], out, err);
    in->pure_only--;
    if(r) {
        if(err[0]) {
            script_interp_error(in, e->loc, "err: %s", err);
        }
        return -1;
    }
    return 0;
}

static int eval_uncertainty(script_interp *in, const script_expr *e, script_value *out) { /* err(expr): expr is evaluated by the host, many times */
    *out = script_value_none();
    if(args_count_check(in, e)) {
        return -1;
    }
    if(check_pure(in, e->args[0], e->loc, "err")) {
        return -1;
    }
    return uncertainty_of(in, e, out);
}

static int is_builtin_function(const script_interp *in, const char *name) { /* Special form, host function or built-in */
    return ftable_find(in, name) != NULL;
}

static int eval_result(script_interp *in, const script_expr *e, script_value *out) { /* result(expr[, unit]) = pm(expr, err(expr)[, unit]) */
    *out = script_value_none();
    if(args_count_check(in, e)) {
        return -1;
    }
    if(check_pure(in, e->args[0], e->loc, "result")) {
        return -1;
    }
    script_value x, dx, unit = script_value_none();
    if(eval(in, e->args[0], &x)) {
        return -1;
    }
    script_expr err_call = *e; /* err() of the same expression */
    err_call.n_args = 1;
    if(uncertainty_of(in, &err_call, &dx)) {
        script_value_free(&x);
        return -1;
    }
    int r = (e->n_args == 2) ? eval(in, e->args[1], &unit) : 0;
    char err[SCRIPT_ERR_LEN] = "";
    if(!r && format_pm_value(&x, &dx, e->n_args == 2 ? &unit : NULL, out, err)) {
        script_interp_error(in, e->loc, "result: %s", err);
        r = -1;
    }
    script_value_free(&x);
    script_value_free(&dx);
    script_value_free(&unit);
    return r;
}

static script_exec_status exec(script_interp *in, const script_stmt *s);

static script_exec_status exec_block_call(script_interp *in, const user_func *f) { /* Frame is set */
    const script_program *prog_old = in->prog;
    const script_stmt *stmt_old = in->stmt;
    int loop_depth_old = in->loop_depth;
    in->prog = f->src;
    in->loop_depth = 0; /* break and continue do not leave the function */
    script_exec_status st = exec(in, f->block);
    in->loop_depth = loop_depth_old;
    in->prog = prog_old;
    in->stmt = stmt_old;
    return st;
}

static int eval_user_call(script_interp *in, const script_expr *e, user_func *f, script_value *out, int value_needed) {
    *out = script_value_none();
    if(e->n_args != f->n_params) {
        const char *fname = f->qname ? f->qname : f->name;
        script_interp_error(in, e->loc, "function %s takes %zu argument%s, %zu given", fname, f->n_params, f->n_params == 1 ? "" : "s", e->n_args);
        char usage[256];
        int len = snprintf(usage, sizeof(usage), "%s(", fname);
        for(size_t i = 0; i < f->n_params && len > 0 && (size_t)len < sizeof(usage); i++) {
            len += snprintf(usage + len, sizeof(usage) - (size_t)len, "%s%s", i ? ", " : "", f->params[i]);
        }
        if(len > 0 && (size_t)len < sizeof(usage) - 1) {
            strcat(usage, ")");
            vreport_note(in, e->loc, usage);
        }
        return -1;
    }
    if(in->call_depth >= CALL_DEPTH_MAX) {
        script_interp_error(in, e->loc, "function calls nested too deeply (maximum is %i)", CALL_DEPTH_MAX);
        return -1;
    }
    in->call_depth++;
    script_module *fm = f->module;
    if(fm) { /* Not freed during the call (undefine, reset), nor f */
        fm->busy++;
    }
    size_t n_slots = f->n_params + f->n_locals;
    script_value *args = calloc(n_slots ? n_slots : 1, sizeof(script_value));
    char *set = calloc(n_slots ? n_slots : 1, 1);
    int r = 0;
    for(size_t i = 0; i < e->n_args && !r; i++) {
        r = eval(in, e->args[i], &args[i]);
        set[i] = 1;
    }
    const char *fname = f->qname ? f->qname : f->name;
    if(!r) {
        call_frame frame = {.f = f, .args = args, .set = set, .ret = script_value_none()};
        call_frame *outer = in->frame;
        script_module *module_outer = in->module;
        const script_scope *scope_outer = in->scope;
        in->frame = &frame;
        in->module = f->module; /* Globals and functions of the module where f was defined */
        in->scope = NULL; /* Local variables of blocks around the call are not visible */
        f->calls++;
        script_exec_status st = SCRIPT_EXEC_OK;
        if(f->block) {
            st = exec_block_call(in, f);
            r = (st == SCRIPT_EXEC_OK || st == SCRIPT_EXEC_RETURN) ? 0 : -1;
        } else {
            r = eval(in, f->body, out);
        }
        f->calls--;
        in->frame = outer;
        in->module = module_outer;
        in->scope = scope_outer;
        vars_free(frame.locals);
        if(f->block) {
            if(st == SCRIPT_EXEC_EXIT || st == SCRIPT_EXEC_EXIT_ERROR) {
                in->pending_exit = st;
            } else if(!r && value_needed && frame.ret.type == SCRIPT_VALUE_NONE) {
                script_interp_error(in, e->loc, "function %s did not return a value", fname);
                r = -1;
            }
            if(!r) {
                *out = frame.ret;
                frame.ret = script_value_none();
            }
            script_value_free(&frame.ret);
        }
        if(r && !outer && in->pending_exit != SCRIPT_EXEC_EXIT) { /* Once, at the outermost call */
            script_diag *d = NULL;
            script_diag_add(&d, SCRIPT_DIAG_NOTE, in->prog ? in->prog->filename : NULL, e->loc, "in function %s called here", fname);
            script_interp_report(in, d);
        }
    }
    for(size_t i = 0; i < n_slots; i++) {
        script_value_free(&args[i]);
    }
    free(args);
    free(set);
    in->call_depth--;
    if(f->removed && !f->calls) {
        user_func_free(f);
    }
    if(fm) {
        fm->busy--;
        module_release(in, fm);
    }
    return r;
}

static int eval_truth(script_interp *in, const script_expr *e, int *t);

static int eval_assert(script_interp *in, const script_expr *e, script_value *out) { /* assert(condition [, message]) */
    *out = script_value_none();
    if(args_count_check(in, e)) {
        return -1;
    }
    int t;
    if(eval_truth(in, e->args[0], &t)) {
        return -1;
    }
    if(t) {
        return 0;
    }
    const char *cond = e->val.type == SCRIPT_VALUE_STRING ? script_value_str(&e->val) : "condition";
    if(e->n_args < 2) {
        script_interp_error(in, e->loc, "assertion failed: %s", cond);
        return -1;
    }
    script_value m;
    if(eval(in, e->args[1], &m)) {
        return -1;
    }
    char *s = script_value_to_string(&m);
    script_interp_error(in, e->loc, "assertion failed: %s (%s)", cond, s);
    free(s);
    script_value_free(&m);
    return -1;
}

static user_func *module_call_target(script_interp *in, const script_expr *e) { /* module.name(): the function, NULL if error (reported) */
    script_module *m = module_find(in, e->a->name);
    if(!m) {
        script_interp_error(in, e->a->loc, "\"%s\" is not an imported module (import %s)", e->a->name, e->a->name);
        return NULL;
    }
    if(name_set_has(&m->privates, e->name)) {
        script_interp_error(in, e->loc, "%s() is private in module %s", e->name, m->name);
        return NULL;
    }
    user_func *f = scope_func_find(&m->sc, e->name);
    if(!f) {
        script_interp_error(in, e->loc, "module %s has no function \"%s\"", m->name, e->name);
    }
    return f;
}

static int eval_call(script_interp *in, const script_expr *e, script_value *out) {
    if(e->a) {
        user_func *f = module_call_target(in, e);
        *out = script_value_none();
        return f ? eval_user_call(in, e, f, out, 1) : -1;
    }
    const void *t;
    call_kind k = call_resolve(in, e, &t);
    if(k == CALL_SPECIAL) {
        int sp = ((const ftable_entry *)t)->special;
        if(sp == 1) {
            script_interp_error(in, e->loc, "assert() has no value, use it as a statement");
            return -1;
        }
        return sp == 2 ? eval_uncertainty(in, e, out) : eval_result(in, e, out);
    }
    if(k == CALL_USER) {
        return eval_user_call(in, e, (user_func *)t, out, 1);
    }
    script_builtin_fn fn = NULL;
    int n_min = 0, n_max = 0, host = 0, records = 0;
    if(k == CALL_HOST) {
        const func_entry *f = t;
        if(f->effect && in->pure_only) {
            script_interp_error(in, e->loc, "%s: not allowed while err() evaluates (%s)", e->name, f->effect);
            return -1;
        }
        host = !f->lists;
        records = f->lists;
        fn = f->fn;
        n_min = f->n_min;
        n_max = f->n_max;
    } else if(k == CALL_BUILTIN) {
        const builtin_def *b = t;
        fn = b->fn;
        n_min = b->n_min;
        n_max = b->n_max;
        records = b->records;
    }
    if(!fn) {
        script_interp_error(in, e->loc, "unknown function \"%s\"", e->name);
        return -1;
    }
    if(args_count_wrong(n_min, n_max, e->n_args)) {
        return args_count_check(in, e);
    }
    script_value *args = calloc(e->n_args ? e->n_args : 1, sizeof(script_value));
    int r = 0;
    for(size_t i = 0; i < e->n_args; i++) {
        if(eval(in, e->args[i], &args[i])) {
            r = -1;
            break;
        }
        if(host && (args[i].type == SCRIPT_VALUE_LIST || args[i].type == SCRIPT_VALUE_RECORD)) { /* Host functions take no lists or records */
            script_interp_error(in, e->args[i]->loc, "%s: argument %zu can not be a %s, use %s", e->name, i + 1, script_value_type_name(&args[i]),
                                args[i].type == SCRIPT_VALUE_LIST ? "an element, e.g. l[1]" : "a field, e.g. r.name");
            r = -1;
            break;
        }
        if(!records && args[i].type == SCRIPT_VALUE_RECORD) {
            script_interp_error(in, e->args[i]->loc, "%s: argument %zu can not be a record, use a field, e.g. r.name", e->name, i + 1);
            r = -1;
            break;
        }
    }
    if(r == 0) {
        char err[SCRIPT_ERR_LEN] = "";
        *out = script_value_none();
        r = fn(in, args, e->n_args, out, err);
        if(r) {
            script_interp_error(in, e->loc, "%s: %s", e->name, *err ? err : "failed");
        }
    }
    for(size_t i = 0; i < e->n_args; i++) {
        script_value_free(&args[i]);
    }
    free(args);
    return r;
}

static int eval_incr(script_interp *in, const script_expr *e, script_value *out);

static int eval(script_interp *in, const script_expr *e, script_value *out) {
    *out = script_value_none();
    if(!e) {
        return -1;
    }
    if(++in->eval_depth > EVAL_DEPTH_MAX) {
        in->eval_depth--;
        script_interp_error(in, e->loc, "expression too deeply nested");
        return -1;
    }
    int r = 0;
    char err[SCRIPT_ERR_LEN] = "";
    switch(e->kind) {
        case SCRIPT_EXPR_LITERAL:
            *out = script_value_copy(&e->val);
            break;
        case SCRIPT_EXPR_VAR: {
            int from_ns;
            const script_value *v = var_lookup_expr(in, e, &from_ns);
            in->ns_reads += from_ns;
            if(v) {
                *out = script_value_copy(v);
            } else if(is_ns_root(in, e->name)) {
                r = eval_ns(in, e, out);
            } else if(strcmp(e->name, "true") == 0) {
                *out = script_value_dimensionless(1.0);
            } else if(strcmp(e->name, "false") == 0) {
                *out = script_value_dimensionless(0.0);
            } else if(module_find(in, e->name)) {
                script_interp_error(in, e->loc, "\"%s\" is a module, use its variables (%s.x) or functions (%s.f())", e->name, e->name, e->name);
                r = -1;
            } else {
                script_interp_error(in, e->loc, "undefined variable \"%s\"", e->name);
                r = -1;
            }
            break;
        }
        case SCRIPT_EXPR_MEMBER: {
            const script_value *mv;
            if(module_member(in, e, &mv)) {
                if(mv) {
                    *out = script_value_copy(mv);
                } else {
                    r = -1;
                }
                break;
            }
            const script_expr *root = path_root(e);
            int from_ns;
            if(root && root->kind == SCRIPT_EXPR_VAR && !var_lookup_expr(in, root, &from_ns) && is_ns_root(in, root->name)) {
                r = eval_ns(in, e, out);
            } else {
                r = eval_field(in, e, out);
            }
            break;
        }
        case SCRIPT_EXPR_INDEX:
            r = eval_index(in, e, out);
            break;
        case SCRIPT_EXPR_UNARY: {
            script_value a;
            if(eval(in, e->a, &a)) {
                r = -1;
                break;
            }
            r = script_value_unop(e->op, &a, out, err);
            script_value_free(&a);
            if(r) {
                script_interp_error(in, e->loc, "%s", err);
            }
            break;
        }
        case SCRIPT_EXPR_BINARY: {
            script_value a, b;
            if(eval(in, e->a, &a)) {
                r = -1;
                break;
            }
            if(e->op == SCRIPT_OP_AND || e->op == SCRIPT_OP_OR) { /* Short-circuit */
                int t;
                if(script_value_truth(&a, &t, err)) {
                    script_interp_error(in, e->a->loc, "%s", err);
                    script_value_free(&a);
                    r = -1;
                    break;
                }
                script_value_free(&a);
                if((e->op == SCRIPT_OP_AND && !t) || (e->op == SCRIPT_OP_OR && t)) {
                    *out = script_value_dimensionless(t);
                    break;
                }
                if(eval(in, e->b, &b)) {
                    r = -1;
                    break;
                }
                if(script_value_truth(&b, &t, err)) {
                    script_interp_error(in, e->b->loc, "%s", err);
                    r = -1;
                } else {
                    *out = script_value_dimensionless(t);
                }
                script_value_free(&b);
                break;
            }
            if(eval(in, e->b, &b)) {
                script_value_free(&a);
                r = -1;
                break;
            }
            r = script_value_binop(e->op, &a, &b, out, err);
            script_value_free(&a);
            script_value_free(&b);
            if(r) {
                script_interp_error(in, e->loc, "%s", err);
            }
            break;
        }
        case SCRIPT_EXPR_TERNARY: {
            script_value c;
            int t;
            if(eval(in, e->a, &c)) {
                r = -1;
                break;
            }
            r = script_value_truth(&c, &t, err);
            script_value_free(&c);
            if(r) {
                script_interp_error(in, e->a->loc, "%s", err);
                break;
            }
            r = eval(in, t ? e->b : e->c, out);
            break;
        }
        case SCRIPT_EXPR_CALL:
            r = eval_call(in, e, out);
            break;
        case SCRIPT_EXPR_INCR:
            r = eval_incr(in, e, out);
            break;
        case SCRIPT_EXPR_LIST:
            *out = script_value_list();
            for(size_t i = 0; i < e->n_args && !r; i++) {
                script_value item;
                r = eval(in, e->args[i], &item);
                if(!r) {
                    script_value_list_append(out, item);
                }
            }
            break;
        case SCRIPT_EXPR_RECORD:
            *out = script_value_record_new(e->shape);
            for(size_t i = 0; i < e->n_args && !r; i++) {
                script_value item;
                r = eval(in, e->args[i], &item);
                if(!r) {
                    script_value_record_set(out, i, item);
                }
            }
            break;
    }
    in->eval_depth--;
    if(r) {
        script_value_free(out);
        return -1;
    }
    return 0;
}

int script_interp_eval(script_interp *in, const script_expr *e, script_value *out) {
    return eval(in, e, out);
}

int script_interp_eval_string(script_interp *in, const char *expr, script_value *out) {
    script_diag *diags = NULL;
    const char *filename = in->prog ? in->prog->filename : NULL;
    script_expr *e = script_parse_expression_scoped(expr, 0, strlen(expr), 1, 1, filename, &diags, in->scope);
    if(!e) {
        script_interp_report(in, diags);
        *out = script_value_none();
        return -1;
    }
    script_diag_free(diags);
    int r = eval(in, e, out);
    script_expr_free(e);
    return r;
}

/* Statements */

int script_interp_eval_word(script_interp *in, const char *text, script_value *out, char *err) {
    char *capture_old = in->capture;
    err[0] = '\0';
    in->capture = err;
    script_diag *diags = NULL;
    script_expr *e = script_parse_expression_scoped(text, 0, strlen(text), 1, 1, NULL, &diags, in->scope);
    int r = -1;
    *out = script_value_none();
    if(e) {
        script_diag_free(diags);
        r = eval(in, e, out);
        script_expr_free(e);
    } else {
        script_interp_report(in, diags);
    }
    in->capture = capture_old;
    if(r && !err[0]) {
        snprintf(err, SCRIPT_ERR_LEN, "could not evaluate \"%s\"", text);
    }
    return r;
}

static int incr_value(script_interp *in, const script_expr *target, int incr, script_loc loc, double *old) { /* Value of x for x++ or x--, x must be an integer */
    script_value x;
    if(eval(in, target, &x)) {
        return -1;
    }
    char err[SCRIPT_ERR_LEN];
    double d;
    int r = script_value_to_number(&x, &d, err);
    char *str = script_value_to_string(&x);
    const char *q = x.type == SCRIPT_VALUE_STRING ? "\"" : "";
    script_value_free(&x);
    if(r || d != floor(d) || fabs(d) > 9e15) {
        script_interp_error(in, loc, "%s needs an integer (%s is %s%s%s)", incr > 0 ? "++" : "--", target->name ? target->name : "the value", q, str, q);
        free(str);
        return -1;
    }
    free(str);
    *old = d;
    return 0;
}

static script_exec_status assign_to(script_interp *in, const script_expr *t, const script_value *value, int from_ns, script_loc value_loc) { /* Variable, list element or namespace member */
    script_value v = *value; /* Not owned */
    script_exec_status st = SCRIPT_EXEC_OK;
    const script_module *m = t->kind != SCRIPT_EXPR_VAR ? module_of_root(in, path_root(t)) : NULL;
    if(m) {
        script_interp_error(in, t->loc, "variables of module %s can be changed only by the module (e.g. by its functions)", m->name);
        return SCRIPT_EXEC_ERROR;
    }
    int slot = t->kind == SCRIPT_EXPR_VAR && in->frame ? expr_slot(in->frame, t) : -1;
    if(slot >= 0 && in->frame->set[slot]) { /* Local that has a value */
        script_value tmp = script_value_copy(&v);
        script_value_free(&in->frame->args[slot]);
        in->frame->args[slot] = tmp;
        return SCRIPT_EXEC_OK;
    }
    var_entry *ve = t->kind == SCRIPT_EXPR_VAR && slot == -1 && !in->pure_only ? global_cached(in, t) : NULL;
    if(ve) { /* Existing global variable: not a namespace or a function */
        script_value tmp = script_value_copy(&v);
        script_value_free(&ve->value);
        ve->value = tmp;
        ve->from_ns = from_ns;
    } else if(t->kind == SCRIPT_EXPR_VAR) {
        if(is_ns_root(in, t->name)) {
            script_interp_error(in, t->loc, "\"%s\" is a reserved name (namespace) and can not be assigned to", t->name);
            st = SCRIPT_EXEC_ERROR;
        } else if(var_assign(in, t->name, &v, from_ns, t->loc)) {
            st = SCRIPT_EXEC_ERROR;
        }
    } else if((t->kind == SCRIPT_EXPR_INDEX || t->kind == SCRIPT_EXPR_MEMBER) && index_var_root(in, t) && path_root(t)->kind == SCRIPT_EXPR_VAR) {
        st = assign_element(in, t, &v, from_ns);
    } else {
        const script_expr *root = path_root(t);
        if(root && root->kind == SCRIPT_EXPR_VAR && strcmp(root->name, "script") == 0) {
            script_interp_error(in, t->loc, "members of script can not be changed");
            st = SCRIPT_EXEC_ERROR;
        } else if(!root || root->kind != SCRIPT_EXPR_VAR || !is_ns_root(in, root->name) || !in->host.ns_set) {
            script_interp_error(in, t->loc, "can not assign to this (only variables and namespace members can be assigned to)");
            st = SCRIPT_EXEC_ERROR;
        } else if(in->pure_only) {
            script_interp_error(in, t->loc, "\"%s\" can not be changed while err() evaluates", root->name);
            st = SCRIPT_EXEC_ERROR;
        } else if(v.type == SCRIPT_VALUE_LIST || v.type == SCRIPT_VALUE_RECORD) {
            script_interp_error(in, value_loc, "a %s can not be assigned to %s, use %s", script_value_type_name(&v), root->name,
                                v.type == SCRIPT_VALUE_LIST ? "an element, e.g. l[1]" : "a field, e.g. r.name");
            st = SCRIPT_EXEC_ERROR;
        } else {
            script_path_segment *path;
            size_t n;
            if(build_path(in, t, &path, &n)) {
                st = SCRIPT_EXEC_ERROR;
            } else {
                char err[SCRIPT_ERR_LEN] = "";
                if(in->host.ns_set(in->host.ctx, in, path, n, &v, err)) {
                    script_interp_error(in, t->loc, "%s", *err ? err : "can not set value");
                    st = SCRIPT_EXEC_ERROR;
                }
                free_path(path, n);
            }
        }
    }
    return st;
}

static int append_in_place(script_interp *in, const script_stmt *s, script_exec_status *st) { /* x = append(x, ...) and x = x . l (x .= l) add to the stored list. 0: not such an assignment. */
    const script_expr *v = s->value;
    const char *name = s->target && s->target->kind == SCRIPT_EXPR_VAR ? s->target->name : NULL;
    int call = v && v->kind == SCRIPT_EXPR_CALL && strcmp(v->name, "append") == 0 && v->n_args >= 2 && !user_func_find_const(in, v->name);
    int concat = v && v->kind == SCRIPT_EXPR_BINARY && v->op == SCRIPT_OP_CONCAT;
    const script_expr *first = call ? v->args[0] : (concat ? v->a : NULL);
    if(!name || s->incr || !first || first->kind != SCRIPT_EXPR_VAR || strcmp(first->name, name) != 0) {
        return 0;
    }
    var_entry *ve;
    int fail = 0;
    script_value *x = var_storage(in, name, s->loc, &ve, &fail);
    if(fail) {
        *st = SCRIPT_EXEC_ERROR;
        return 1;
    }
    if(!x || x->type != SCRIPT_VALUE_LIST) {
        return 0;
    }
    unsigned long ns_reads = in->ns_reads;
    size_t n = call ? v->n_args - 1 : 1;
    script_value *items = calloc(n, sizeof(script_value));
    size_t k = 0;
    for(; k < n; k++) { /* Before the list changes, the values may use it */
        if(eval(in, call ? v->args[k + 1] : v->b, &items[k])) {
            break;
        }
    }
    *st = SCRIPT_EXEC_OK;
    if(k < n) {
        *st = SCRIPT_EXEC_ERROR;
    } else if(concat && items[0].type != SCRIPT_VALUE_LIST) {
        script_value out;
        char err[SCRIPT_ERR_LEN];
        if(script_value_binop(SCRIPT_OP_CONCAT, x, &items[0], &out, err)) {
            script_interp_error(in, v->loc, "%s", err);
        } else {
            script_value_free(&out);
        }
        *st = SCRIPT_EXEC_ERROR;
    } else {
        x = var_storage(in, name, s->loc, &ve, &fail); /* Values could have redefined it */
        if(!x || x->type != SCRIPT_VALUE_LIST) {
            script_interp_error(in, s->loc, "\"%s\" changed while values were added to it", name);
            *st = SCRIPT_EXEC_ERROR;
        } else if(concat) {
            for(size_t i = 0; i < script_value_data(&items[0])->n; i++) {
                script_value tmp;
                script_value_list_append(x, script_value_copy(script_list_item(script_value_data(&items[0]), i, &tmp)));
            }
        } else {
            for(size_t i = 0; i < n; i++) {
                script_value_list_append(x, items[i]);
                items[i] = script_value_none();
            }
        }
        if(ve && *st == SCRIPT_EXEC_OK) {
            ve->from_ns = ve->from_ns || in->ns_reads != ns_reads;
        }
    }
    for(size_t i = 0; i < n; i++) {
        script_value_free(&items[i]);
    }
    free(items);
    return 1;
}

static script_exec_status exec_assign(script_interp *in, const script_stmt *s) {
    script_value v;
    script_exec_status st;
    if(append_in_place(in, s, &st)) {
        return st;
    }
    unsigned long ns_reads = in->ns_reads;
    if(s->incr) {
        double old;
        if(incr_value(in, s->target, s->incr, s->loc, &old)) {
            return SCRIPT_EXEC_ERROR;
        }
        v = script_value_dimensionless(old + s->incr);
    } else if(eval(in, s->value, &v)) {
        return SCRIPT_EXEC_ERROR;
    }
    st = assign_to(in, s->target, &v, in->ns_reads != ns_reads, s->value->loc);
    script_value_free(&v);
    return st;
}

static int eval_incr(script_interp *in, const script_expr *e, script_value *out) { /* x++ in an expression: x changes, the value is x before */
    int incr = e->op == SCRIPT_OP_ADD ? 1 : -1;
    double old;
    if(incr_value(in, e->a, incr, e->loc, &old)) {
        return -1;
    }
    script_value v = script_value_dimensionless(old + incr);
    if(assign_to(in, e->a, &v, 0, e->loc) != SCRIPT_EXEC_OK) {
        return -1;
    }
    *out = script_value_dimensionless(old);
    return 0;
}

static int eval_truth(script_interp *in, const script_expr *e, int *t) {
    script_value v;
    if(eval(in, e, &v)) {
        return -1;
    }
    char err[SCRIPT_ERR_LEN];
    int r = script_value_truth(&v, t, err);
    script_value_free(&v);
    if(r) {
        script_interp_error(in, e->loc, "%s", err);
    }
    return r;
}

static int aborted(script_interp *in, const script_stmt *s) {
    if(in->host.abort_requested && in->host.abort_requested(in->host.ctx)) {
        script_interp_error(in, s->loc, "aborted");
        return 1;
    }
    return 0;
}

static script_exec_status exec_loop_body(script_interp *in, const script_stmt *body, int *stop) {
    in->loop_depth++;
    script_exec_status st = exec(in, body);
    in->loop_depth--;
    *stop = 0;
    if(st == SCRIPT_EXEC_BREAK) {
        *stop = 1;
        return SCRIPT_EXEC_OK;
    }
    if(st == SCRIPT_EXEC_CONTINUE) {
        return SCRIPT_EXEC_OK;
    }
    if(st != SCRIPT_EXEC_OK) {
        *stop = 1;
    }
    return st;
}

static int loop_assign(script_interp *in, const script_stmt *s, var_entry **ve, unsigned long *gen, script_value *v);

static script_program *parse_checked(script_interp *in, const char *text, size_t len, const char *filename, script_diag *diags, int body);
static script_exec_status run_program(script_interp *in, const script_program *prog, int keep_frame);

static script_exec_status exec_for_range(script_interp *in, const script_stmt *s) {
    script_value vs, ve, vstep;
    script_quantity qs, qe, qstep = {.value = 1.0, .dim = SCRIPT_DIM_INIT_NONE};
    char err[SCRIPT_ERR_LEN];
    if(eval(in, s->start, &vs)) {
        return SCRIPT_EXEC_ERROR;
    }
    if(eval(in, s->end, &ve)) {
        script_value_free(&vs);
        return SCRIPT_EXEC_ERROR;
    }
    int r = script_value_to_quantity(&vs, &qs, err);
    if(!r) {
        r = script_value_to_quantity(&ve, &qe, err);
    }
    script_value_free(&vs);
    script_value_free(&ve);
    if(r) {
        script_interp_error(in, s->loc, "%s", err);
        return SCRIPT_EXEC_ERROR;
    }
    if(s->step) {
        if(eval(in, s->step, &vstep)) {
            return SCRIPT_EXEC_ERROR;
        }
        r = script_value_to_quantity(&vstep, &qstep, err);
        script_value_free(&vstep);
        if(r) {
            script_interp_error(in, s->step->loc, "%s", err);
            return SCRIPT_EXEC_ERROR;
        }
    } else {
        qstep.dim = qs.dim;
    }
    long n_iter;
    if(range_count(qs, qe, qstep, s->step != NULL, &n_iter, err)) {
        script_interp_error(in, s->loc, "%s", err);
        return SCRIPT_EXEC_ERROR;
    }
    var_entry *loop_ve = NULL;
    unsigned long loop_gen = 0;
    for(long i = 0; i < n_iter; i++) {
        if(aborted(in, s)) {
            return SCRIPT_EXEC_ERROR;
        }
        script_value v = script_value_number(qs.value + (double)i * qstep.value, qs.dim);
        if(loop_assign(in, s, &loop_ve, &loop_gen, &v)) {
            return SCRIPT_EXEC_ERROR;
        }
        int stop;
        script_exec_status st = exec_loop_body(in, s->body, &stop);
        if(stop) {
            return st;
        }
    }
    return SCRIPT_EXEC_OK;
}

static int loop_assign(script_interp *in, const script_stmt *s, var_entry **ve, unsigned long *gen, script_value *v) { /* Loop variable, takes v. *ve and *gen: entry of a global, kept between passes. */
    call_frame *fr = in->frame;
    const name_slot *ns = fr ? func_map_find(fr->f, s->var, hash_str(s->var)) : NULL;
    if(ns && ns->slot >= 0 && fr->set[ns->slot]) {
        script_value_free(&fr->args[ns->slot]);
        fr->args[ns->slot] = *v;
        *v = script_value_none();
        return 0;
    }
    if(!frame_is_global(in->frame, s->var) || in->pure_only) {
        int r = var_assign(in, s->var, v, 0, s->loc);
        script_value_free(v);
        return r;
    }
    if(!*ve || *gen != in->var_gen) {
        *ve = var_find(in, s->var);
        *gen = in->var_gen;
    }
    if(!*ve) {
        int r = var_assign(in, s->var, v, 0, s->loc);
        script_value_free(v);
        return r;
    }
    script_value_free(&(*ve)->value);
    (*ve)->value = *v;
    (*ve)->from_ns = 0;
    *v = script_value_none();
    return 0;
}

static script_exec_status exec_for_in(script_interp *in, const script_stmt *s) {
    script_value lv;
    if(eval(in, s->list, &lv)) {
        return SCRIPT_EXEC_ERROR;
    }
    char **words = NULL;
    size_t n;
    if(lv.type == SCRIPT_VALUE_LIST) { /* Elements, otherwise words of a string */
        n = script_value_data(&lv)->n;
    } else {
        char *str = script_value_to_string(&lv);
        n = split_words(str, &words);
        free(str);
    }
    script_exec_status result = SCRIPT_EXEC_OK;
    var_entry *ve = NULL;
    unsigned long gen = 0;
    for(size_t i = 0; i < n; i++) {
        if(aborted(in, s)) {
            result = SCRIPT_EXEC_ERROR;
            break;
        }
        script_value tmp;
        script_value v = lv.type == SCRIPT_VALUE_LIST ? script_value_copy(script_list_item(script_value_data(&lv), i, &tmp)) : script_value_string(words[i]);
        if(loop_assign(in, s, &ve, &gen, &v)) {
            result = SCRIPT_EXEC_ERROR;
            break;
        }
        int stop;
        script_exec_status st = exec_loop_body(in, s->body, &stop);
        if(stop) {
            result = st;
            break;
        }
    }
    free_words(words, words ? n : 0);
    script_value_free(&lv);
    return result;
}

static script_exec_status exec_print(script_interp *in, const script_stmt *s) {
    script_value *v = calloc(s->n_exprs ? s->n_exprs : 1, sizeof(script_value));
    script_exec_status st = SCRIPT_EXEC_OK;
    for(size_t i = 0; i < s->n_exprs && st == SCRIPT_EXEC_OK; i++) {
        if(eval(in, s->exprs[i], &v[i])) {
            st = SCRIPT_EXEC_ERROR;
        }
    }
    if(st == SCRIPT_EXEC_OK) {
        char *line = print_line(v, s->n_exprs);
        if(in->pure_only) { /* err() evaluates many times */
        } else if(in->host.output) {
            in->host.output(in->host.ctx, line);
        } else {
            fputs(line, stdout);
        }
        free(line);
    }
    for(size_t i = 0; i < s->n_exprs; i++) {
        script_value_free(&v[i]);
    }
    free(v);
    return st;
}

static void block_names_cb(const script_stmt *s, void *data) { /* Globals and locals of a function block */
    user_func *f = data;
    if(s->kind == SCRIPT_STMT_GLOBAL) {
        for(size_t i = 0; i < s->n_names; i++) {
            strs_add(&f->globals, &f->n_globals, s->names[i]);
        }
        return;
    }
    if(s->kind == SCRIPT_STMT_LOCAL) { /* Slots, also if only declared */
        for(size_t i = 0; i < s->n_names; i++) {
            strs_add(&f->locals, &f->n_locals, s->names[i]);
        }
        return;
    }
    const char *name = NULL;
    if(s->kind == SCRIPT_STMT_ASSIGN && s->target->kind == SCRIPT_EXPR_VAR) {
        name = s->target->name;
    } else if(s->kind == SCRIPT_STMT_FOR_RANGE || s->kind == SCRIPT_STMT_FOR_IN) {
        name = s->var;
    }
    if(name && !strs_has(f->params, f->n_params, name)) {
        strs_add(&f->locals, &f->n_locals, name);
    }
}

static script_exec_status exec_function_definition(script_interp *in, const script_stmt *s) {
    if(is_builtin_function(in, s->var)) {
        script_interp_error(in, s->loc, "\"%s\" is a built-in function", s->var);
        return SCRIPT_EXEC_ERROR;
    }
    if(is_ns_root(in, s->var)) {
        script_interp_error(in, s->loc, "\"%s\" is a reserved name (namespace) and can not be a function", s->var);
        return SCRIPT_EXEC_ERROR;
    }
    for(size_t i = 0; i < s->n_names; i++) {
        if(is_ns_root(in, s->names[i])) {
            script_interp_error(in, s->loc, "\"%s\" is a reserved name (namespace) and can not be a parameter", s->names[i]);
            return SCRIPT_EXEC_ERROR;
        }
    }
    if(var_find(in, s->var)) {
        script_interp_error(in, s->loc, "\"%s\" is a variable, it can not be a function too (\"undefine %s\" removes the variable)", s->var, s->var);
        return SCRIPT_EXEC_ERROR;
    }
    if(module_find(in, s->var)) {
        script_interp_error(in, s->loc, "\"%s\" is a module, it can not be a function too (\"undefine %s\" removes the module)", s->var, s->var);
        return SCRIPT_EXEC_ERROR;
    }
    script_interp_function_unset(in, s->var);
    user_func *f = calloc(1, sizeof(user_func));
    f->name = str_dup(s->var);
    f->n_params = s->n_names;
    f->params = calloc(s->n_names ? s->n_names : 1, sizeof(char *));
    for(size_t i = 0; i < s->n_names; i++) {
        f->params[i] = str_dup(s->names[i]);
    }
    f->body = script_expr_clone(s->value);
    f->filename = in->prog && in->prog->filename ? str_dup(in->prog->filename) : NULL;
    if(s->kind == SCRIPT_STMT_FUNCTION_BLOCK) {
        f->block = script_stmt_clone(s->body);
        f->src = calloc(1, sizeof(script_program));
        f->src->filename = f->filename ? str_dup(f->filename) : NULL;
        if(in->prog && in->prog->text) {
            f->src->text = malloc(in->prog->len + 1);
            memcpy(f->src->text, in->prog->text, in->prog->len);
            f->src->text[in->prog->len] = '\0';
            f->src->len = in->prog->len;
        }
        script_stmt_walk(f->block, block_names_cb, f);
        for(size_t i = 0; in->module && i < in->module->n_vars; i++) { /* Functions of a module use its variables, parameters hide them */
            if(!strs_has(f->params, f->n_params, in->module->vars[i])) {
                strs_add(&f->globals, &f->n_globals, in->module->vars[i]);
            }
        }
        for(size_t i = 0; i < f->n_globals; i++) { /* Globals are not locals, also if assigned before "global" */
            for(size_t j = 0; j < f->n_locals; j++) {
                if(strcmp(f->locals[j], f->globals[i]) == 0) {
                    free(f->locals[j]);
                    f->locals[j] = f->locals[--f->n_locals];
                    break;
                }
            }
        }
        strbuf b = {0};
        sb_append(&b, "function ", 9);
        sb_append(&b, f->name, strlen(f->name));
        sb_append(&b, "(", 1);
        for(size_t i = 0; i < f->n_params; i++) {
            if(i) {
                sb_append(&b, ", ", 2);
            }
            sb_append(&b, f->params[i], strlen(f->params[i]));
        }
        sb_append(&b, ") = { ... }", 11);
        f->text = b.s;
    } else if(in->prog && in->prog->text && s->loc.pos + s->loc.len <= in->prog->len) {
        f->text = malloc(s->loc.len + 1);
        memcpy(f->text, in->prog->text + s->loc.pos, s->loc.len);
        f->text[s->loc.len] = '\0';
    } else {
        f->text = str_dup(s->var);
    }
    f->module = in->module;
    if(f->module) {
        int fn = strncmp(f->text, "function ", 9) == 0;
        f->qname = str_concat(f->module->name, ".", f->name);
        f->qtext = fn ? str_concat("function ", f->module->name, ".") : str_concat(f->module->name, ".", "");
        char *t = str_concat(f->qtext, f->text + (fn ? 9 : 0), "");
        free(f->qtext);
        f->qtext = t;
    }
    f->id = ++in->func_ids;
    func_map_build(f);
    f->next = cur_scope(in)->ufuncs;
    cur_scope(in)->ufuncs = f;
    in->fn_gen++;
    return SCRIPT_EXEC_OK;
}

static script_exec_status exec_call_statement(script_interp *in, const script_stmt *s) {
    const script_expr *e = s->value;
    const void *t = NULL;
    user_func *uf = e->a ? module_call_target(in, e) : (call_resolve(in, e, &t) == CALL_USER ? (user_func *)t : NULL);
    script_value v = script_value_none();
    int r;
    if(e->a && !uf) {
        r = -1;
    } else if(uf) {
        r = eval_user_call(in, e, uf, &v, 0);
    } else if(strcmp(e->name, "assert") == 0) {
        r = eval_assert(in, e, &v);
    } else {
        r = eval(in, e, &v);
    }
    script_value_free(&v);
    return r ? SCRIPT_EXEC_ERROR : SCRIPT_EXEC_OK;
}

static script_exec_status side_effect_not_allowed(script_interp *in, const script_stmt *s, const char *what) {
    script_interp_error(in, s->loc, "%s is not allowed while err() evaluates", what);
    return SCRIPT_EXEC_ERROR;
}

static script_exec_status exec_stmt(script_interp *in, const script_stmt *s);
static script_exec_status exec_import(script_interp *in, const script_stmt *s);

static script_exec_status exec(script_interp *in, const script_stmt *s) {
    script_exec_status st = exec_stmt(in, s);
    if(st == SCRIPT_EXEC_ERROR && in->pending_exit) { /* exit in a function called by s */
        st = in->pending_exit;
        in->pending_exit = SCRIPT_EXEC_OK;
    }
    return st;
}

static void local_drop(script_interp *in, const char *name) { /* Local variable of a block (internal name), e.g. at the end of the block */
    call_frame *fr = in->frame;
    if(!fr) {
        script_interp_var_unset(in, name);
        return;
    }
    const name_slot *ns = func_map_find(fr->f, name, hash_str(name));
    if(ns && ns->slot >= 0) {
        script_value_free(&fr->args[ns->slot]);
        fr->args[ns->slot] = script_value_none();
        fr->set[ns->slot] = 0;
        return;
    }
    for(var_entry **pv = &fr->locals; *pv; pv = &(*pv)->next) { /* Declared in eval */
        if(strcmp((*pv)->name, name) == 0) {
            var_entry *v = *pv;
            *pv = v->next;
            v->next = NULL;
            vars_free(v);
            return;
        }
    }
}

static script_exec_status exec_block_locals(script_interp *in, const script_stmt *s) { /* Block with local variables: removed when it ends, however it ends */
    script_scope sc = {.block = s, .n_active = 0, .up = in->scope};
    in->scope = &sc;
    script_stmt plain = *s; /* Statements of the block without the scope */
    plain.n_locals = 0;
    script_exec_status st = exec_stmt(in, &plain);
    for(size_t i = 0; i < s->n_locals; i++) {
        local_drop(in, s->ilocals[i]);
    }
    in->scope = sc.up;
    return st;
}

static script_exec_status exec_stmt(script_interp *in, const script_stmt *s) {
    if(!s) {
        return SCRIPT_EXEC_OK;
    }
    if(s->kind != SCRIPT_STMT_BLOCK) {
        in->stmt = s;
        if(in->depth == 1 && !in->frame) {
            in->top_stmt = s;
        }
        if(in->host.on_statement && !in->pure_only) {
            in->host.on_statement(in->host.ctx, in, s);
        }
        if(aborted(in, s)) {
            return SCRIPT_EXEC_ERROR;
        }
    }
    switch(s->kind) {
        case SCRIPT_STMT_BLOCK:
            if(s->n_locals) {
                return exec_block_locals(in, s);
            }
            for(size_t i = 0; i < s->n_stmts; i++) {
                script_exec_status st = exec(in, s->stmts[i]);
                if(st == SCRIPT_EXEC_JUMP) {
                    size_t j;
                    for(j = 0; j < s->n_stmts; j++) {
                        if(s->stmts[j]->kind == SCRIPT_STMT_LABEL && strcmp(s->stmts[j]->var, in->jump_target) == 0) {
                            break;
                        }
                    }
                    if(j < s->n_stmts) { /* Here, continue after the target */
                        in->jump_target = NULL;
                        i = j;
                        continue;
                    }
                }
                if(st != SCRIPT_EXEC_OK) {
                    return st; /* Also a jump to a block around */
                }
            }
            return SCRIPT_EXEC_OK;
        case SCRIPT_STMT_COMMAND:
            if(!in->host.command) {
                script_interp_error(in, s->loc, "commands are not available");
                return SCRIPT_EXEC_ERROR;
            }
            if(in->pure_only) {
                return side_effect_not_allowed(in, s, "a command");
            }
            return in->host.command(in->host.ctx, in, s);
        case SCRIPT_STMT_ASSIGN:
            return exec_assign(in, s);
        case SCRIPT_STMT_IF: {
            int t;
            if(eval_truth(in, s->cond, &t)) {
                return SCRIPT_EXEC_ERROR;
            }
            return exec(in, t ? s->then_s : s->else_s);
        }
        case SCRIPT_STMT_WHILE:
            while(1) {
                int t;
                if(aborted(in, s) || eval_truth(in, s->cond, &t)) {
                    return SCRIPT_EXEC_ERROR;
                }
                if(!t) {
                    return SCRIPT_EXEC_OK;
                }
                int stop;
                script_exec_status st = exec_loop_body(in, s->body, &stop);
                if(stop) {
                    return st;
                }
            }
        case SCRIPT_STMT_FOR_RANGE:
            return exec_for_range(in, s);
        case SCRIPT_STMT_FOR_IN:
            return exec_for_in(in, s);
        case SCRIPT_STMT_PRINT:
            return exec_print(in, s);
        case SCRIPT_STMT_EVAL: {
            if(in->pure_only) {
                return side_effect_not_allowed(in, s, "eval");
            }
            script_value v;
            if(eval(in, s->value, &v)) {
                return SCRIPT_EXEC_ERROR;
            }
            char *str = script_value_to_string(&v);
            script_value_free(&v);
            char name[64];
            snprintf(name, sizeof(name), "eval at line %i", s->loc.line);
            script_exec_status st;
            if(in->frame) { /* In the function: its parameters and locals */
                script_program *prog = parse_checked(in, str, strlen(str), name, NULL, 1);
                st = prog ? run_program(in, prog, 1) : SCRIPT_EXEC_ERROR;
                script_program_free(prog);
            } else {
                st = script_interp_run_string(in, str, strlen(str), name);
            }
            free(str);
            return st;
        }
        case SCRIPT_STMT_UNDEFINE:
            for(size_t i = 0; i < s->n_names; i++) {
                if(var_undefine(in, s->names[i], s->loc)) {
                    return SCRIPT_EXEC_ERROR;
                }
            }
            return SCRIPT_EXEC_OK;
        case SCRIPT_STMT_FUNCTION:
        case SCRIPT_STMT_FUNCTION_BLOCK:
            if(in->pure_only) {
                return side_effect_not_allowed(in, s, "a function definition");
            }
            return exec_function_definition(in, s);
        case SCRIPT_STMT_RETURN:
            if(!in->frame || !in->frame->f->block) {
                script_interp_error(in, s->loc, "\"return\" outside of a function");
                return SCRIPT_EXEC_ERROR;
            }
            script_value_free(&in->frame->ret);
            if(s->value && eval(in, s->value, &in->frame->ret)) {
                return SCRIPT_EXEC_ERROR;
            }
            return SCRIPT_EXEC_RETURN;
        case SCRIPT_STMT_GLOBAL: /* Declaration, see block_names_cb() */
            for(size_t i = 0; in->frame && i < s->n_names; i++) {
                if(!frame_is_global(in->frame, s->names[i])) { /* Only in eval: globals are known when the function is defined */
                    script_interp_error(in, s->loc, "\"global %s\" must be in the function itself, not in eval", s->names[i]);
                    return SCRIPT_EXEC_ERROR;
                }
            }
            return SCRIPT_EXEC_OK;
        case SCRIPT_STMT_LABEL:
            return SCRIPT_EXEC_OK;
        case SCRIPT_STMT_JUMP: /* The parser checked that a block around has the target */
            in->jump_target = s->var;
            return SCRIPT_EXEC_JUMP;
        case SCRIPT_STMT_CALL:
            return exec_call_statement(in, s);
        case SCRIPT_STMT_IMPORT:
            if(in->pure_only) {
                return side_effect_not_allowed(in, s, "import");
            }
            return exec_import(in, s);
        case SCRIPT_STMT_MODULE: {
            if(!in->module || in->module->prog != in->prog) {
                char *name = in->prog && in->prog->filename ? script_module_name(in->prog->filename) : NULL;
                script_interp_error(in, s->loc, "this file is a module, import it instead (import %s)", name ? name : "name");
                free(name);
                return SCRIPT_EXEC_ERROR;
            }
            if(!s->value) {
                return SCRIPT_EXEC_OK;
            }
            script_value info;
            if(eval(in, s->value, &info)) {
                return SCRIPT_EXEC_ERROR;
            }
            script_value_free(&in->module->info);
            in->module->info = info;
            return SCRIPT_EXEC_OK;
        }
        case SCRIPT_STMT_PRIVATE: /* Only in modules (parser), names are hidden by the import */
            return SCRIPT_EXEC_OK;
        case SCRIPT_STMT_LOCAL: {
            script_scope *sc = (script_scope *)in->scope; /* Of the block of the declaration */
            if(sc && sc->n_active < s->n_locals + s->n_names) {
                sc->n_active = s->n_locals + s->n_names;
            }
            for(size_t i = 0; i < s->n_names; i++) { /* A new variable, also in each pass of a loop */
                local_drop(in, s->names[i]);
            }
            return s->value ? exec_assign(in, s) : SCRIPT_EXEC_OK;
        }
        case SCRIPT_STMT_BREAK:
        case SCRIPT_STMT_CONTINUE:
            if(in->loop_depth == 0) {
                script_interp_error(in, s->loc, "\"%s\" outside of a loop", script_stmt_kind_name(s->kind));
                return SCRIPT_EXEC_ERROR;
            }
            return s->kind == SCRIPT_STMT_BREAK ? SCRIPT_EXEC_BREAK : SCRIPT_EXEC_CONTINUE;
        case SCRIPT_STMT_EXIT:
            if(in->pure_only) {
                return side_effect_not_allowed(in, s, "exit");
            }
            if(s->exit_error) {
                char *msg = NULL;
                if(s->value) {
                    script_value v;
                    if(eval(in, s->value, &v) == 0) {
                        msg = script_value_to_string(&v);
                        script_value_free(&v);
                    }
                }
                script_interp_error(in, s->loc, "%s", msg ? msg : "exit error");
                free(msg);
                return SCRIPT_EXEC_EXIT_ERROR;
            }
            return SCRIPT_EXEC_EXIT;
    }
    return SCRIPT_EXEC_OK;
}

static script_exec_status run_program(script_interp *in, const script_program *prog, int keep_frame) { /* keep_frame: eval in a function, in its frame */
    if(!in || !prog) {
        return SCRIPT_EXEC_ERROR;
    }
    if(in->depth >= in->max_depth) {
        script_interp_error(in, in->stmt ? in->stmt->loc : prog->body->loc, "scripts nested too deeply (maximum depth is %i)", in->max_depth);
        return SCRIPT_EXEC_ERROR;
    }
    const script_program *prog_old = in->prog;
    const script_stmt *stmt_old = in->stmt;
    int loop_depth_old = in->loop_depth;
    call_frame *frame_old = in->frame;
    unsigned long run_old = in->run;
    in->prog = prog;
    in->run = ++in->runs;
    in->depth++;
    in->loop_depth = 0; /* break/continue do not cross program boundaries */
    if(!keep_frame) {
        in->frame = NULL; /* Loaded scripts run at the top level, also from a function */
    }
    script_exec_status st = exec(in, prog->body);
    in->frame = frame_old;
    if(st == SCRIPT_EXEC_BREAK || st == SCRIPT_EXEC_CONTINUE) {
        st = SCRIPT_EXEC_OK;
    }
    in->depth--;
    in->loop_depth = loop_depth_old;
    in->prog = prog_old;
    in->run = run_old;
    in->stmt = stmt_old;
    return st;
}

script_exec_status script_interp_run_program(script_interp *in, const script_program *prog) {
    return run_program(in, prog, 0);
}

static script_program *parse_checked(script_interp *in, const char *text, size_t len, const char *filename, script_diag *diags, int body) { /* NULL if errors (reported). body: as a function body (eval in a function) */
    script_program *prog = script_parse_scoped(text, len, filename, &diags, body, in->scope); /* eval sees local variables of blocks around */
    if(!prog) {
        script_diag_free(diags);
        return NULL;
    }
    if(in->host.check && !script_diag_count(diags, SCRIPT_DIAG_ERROR)) {
        in->host.check(in->host.ctx, in, prog, &diags);
    }
    int errors = (int)script_diag_count(diags, SCRIPT_DIAG_ERROR);
    script_interp_report(in, diags); /* Also warnings */
    if(errors) {
        script_program_free(prog);
        return NULL;
    }
    return prog;
}

script_exec_status script_interp_run_string(script_interp *in, const char *text, size_t len, const char *filename) {
    script_diag *diags = NULL;
    if(in->depth == 0) {
        free(in->top_filename);
        in->top_filename = filename ? str_dup(filename) : NULL;
        in->top_stmt = NULL;
        in->error_line = 0;
    }
    script_program *prog = parse_checked(in, text, len, filename, diags, 0);
    if(!prog) {
        return SCRIPT_EXEC_ERROR;
    }
    script_exec_status st = script_interp_run_program(in, prog);
    script_program_free(prog);
    return st;
}

char *script_read_file(const char *filename, size_t *len) {
    FILE *f = fopen(filename, "rb");
    if(!f) {
        return NULL;
    }
    size_t size = 4096, n = 0;
    char *buf = malloc(size);
    while(1) {
        size_t r = fread(buf + n, 1, size - n - 1, f);
        n += r;
        if(n + 1 < size) {
            if(feof(f) || ferror(f)) {
                break;
            }
            continue;
        }
        size *= 2;
        buf = realloc(buf, size);
    }
    int error = ferror(f);
    fclose(f);
    if(error) {
        free(buf);
        return NULL;
    }
    buf[n] = '\0';
    if(len) {
        *len = n;
    }
    return buf;
}

script_exec_status script_interp_run_file(script_interp *in, const char *filename) {
    return script_interp_run_file_args(in, filename, NULL, 0);
}

script_exec_status script_interp_run_file_args(script_interp *in, const char *filename, char * const *args, size_t n) {
    if(in->depth >= in->max_depth) {
        script_loc loc = in->stmt ? in->stmt->loc : (script_loc){0, 0, 0, 0};
        script_interp_error(in, loc, "scripts nested too deeply (maximum depth is %i), not loading \"%s\"", in->max_depth, filename);
        return SCRIPT_EXEC_ERROR;
    }
    size_t len;
    char *text = script_read_file(filename, &len);
    if(!text) {
        script_loc loc = in->stmt ? in->stmt->loc : (script_loc){0, 0, 0, 0};
        script_interp_error(in, loc, "can not open file \"%s\"", filename);
        return SCRIPT_EXEC_ERROR;
    }
    char **args_caller = in->args;
    size_t n_caller = in->n_args, i_caller = in->i_arg;
    in->args = NULL; /* Kept for the caller */
    in->n_args = 0;
    script_interp_set_args(in, args, n);
    const script_scope *scope_caller = in->scope; /* A loaded script runs at the top level */
    in->scope = NULL;
    script_exec_status st = script_interp_run_string(in, text, len, filename);
    in->scope = scope_caller;
    script_interp_set_args(in, NULL, 0);
    in->args = args_caller;
    in->n_args = n_caller;
    in->i_arg = i_caller;
    free(text);
    return st;
}

/* Modules: import foo */

static int file_readable(const char *path) {
    FILE *f = fopen(path, "rb");
    if(f) {
        fclose(f);
    }
    return f != NULL;
}

static int path_absolute(const char *path) {
    return path[0] == '/' || path[0] == '\\' || (isalpha((unsigned char)path[0]) && path[1] == ':');
}

static char *path_dir(const char *file) { /* "a/b.jbs" gives "a/", NULL if there is no directory */
    const char *end = NULL;
    for(const char *c = file; c && *c; c++) {
        if(*c == '/' || *c == '\\') {
            end = c + 1;
        }
    }
    if(!end) {
        return NULL;
    }
    char *dir = malloc((size_t)(end - file) + 1);
    memcpy(dir, file, (size_t)(end - file));
    dir[end - file] = '\0';
    return dir;
}

static char *path_full(const char *path) {
#ifdef _WIN32
    char *full = _fullpath(NULL, path, 0);
#else
    char *full = realpath(path, NULL);
#endif
    return full ? full : str_dup(path);
}

void script_interp_module_dirs_add(script_interp *in, const char *dir) {
    size_t l = strlen(dir);
    int sep = l && (dir[l - 1] == '/' || dir[l - 1] == '\\');
    in->module_dirs = realloc(in->module_dirs, sizeof(char *) * (in->n_module_dirs + 1));
    in->module_dirs[in->n_module_dirs++] = str_concat(dir, sep ? "" : "/", "");
}

char *script_interp_module_file(const script_interp *in, const char *importing_file, const char *spec, char *err) {
    size_t l = strlen(spec);
    char *file = (l > 4 && strcmp(spec + l - 4, ".jbs") == 0) ? str_dup(spec) : str_concat(spec, ".jbs", "");
    if(path_absolute(file)) {
        if(file_readable(file)) {
            return file;
        }
        snprintf(err, SCRIPT_ERR_LEN, "module file \"%s\" not found", file);
        free(file);
        return NULL;
    }
    char *dir = importing_file ? path_dir(importing_file) : NULL;
    size_t n = 0;
    const char **dirs = malloc(sizeof(char *) * (in->n_module_dirs + 2));
    if(dir) {
        dirs[n++] = dir;
    }
    dirs[n++] = "";
    for(size_t i = 0; i < in->n_module_dirs; i++) {
        dirs[n++] = in->module_dirs[i];
    }
    char *found = NULL;
    for(size_t i = 0; i < n && !found; i++) {
        char *candidate = str_concat(dirs[i], file, "");
        if(file_readable(candidate)) {
            found = candidate;
        } else {
            free(candidate);
        }
    }
    if(!found) {
        size_t len = (size_t)snprintf(err, SCRIPT_ERR_LEN, "module file \"%s\" not found (looked in", file);
        for(size_t i = 0; i < n && len < SCRIPT_ERR_LEN; i++) {
            len += (size_t)snprintf(err + len, SCRIPT_ERR_LEN - len, "%s %s", i ? "," : "", *dirs[i] ? dirs[i] : "the current directory");
        }
        if(len < SCRIPT_ERR_LEN) {
            snprintf(err + len, SCRIPT_ERR_LEN - len, ")");
        }
    }
    free(dirs);
    free(dir);
    free(file);
    return found;
}

static script_exec_status exec_import(script_interp *in, const script_stmt *s) {
    const char *name = s->var;
    if(module_find(in, name)) {
        script_interp_error(in, s->loc, "module %s is already imported (\"undefine %s\" removes it)", name, name);
        return SCRIPT_EXEC_ERROR;
    }
    if(is_ns_root(in, name)) {
        script_interp_error(in, s->loc, "\"%s\" is a reserved name (namespace) and can not be a module", name);
        return SCRIPT_EXEC_ERROR;
    }
    if(var_find(in, name) || user_func_find(in, name)) {
        script_interp_error(in, s->loc, "\"%s\" is a %s, it can not be a module too (\"undefine %s\" removes it)", name, var_find(in, name) ? "variable" : "function", name);
        return SCRIPT_EXEC_ERROR;
    }
    if(in->depth >= in->max_depth) {
        script_interp_error(in, s->loc, "scripts nested too deeply (maximum depth is %i), not importing %s", in->max_depth, name);
        return SCRIPT_EXEC_ERROR;
    }
    char err[SCRIPT_ERR_LEN] = "";
    char *file = script_interp_module_file(in, in->prog ? in->prog->filename : NULL, s->names[0], err);
    if(!file) {
        script_interp_error(in, s->loc, "%s", err);
        return SCRIPT_EXEC_ERROR;
    }
    char *full = path_full(file);
    for(size_t i = 0; i < in->n_importing; i++) {
        if(strcmp(in->importing[i], full) == 0) {
            script_interp_error(in, s->loc, "circular import: \"%s\" is being imported", full);
            free(file);
            free(full);
            return SCRIPT_EXEC_ERROR;
        }
    }
    size_t len;
    char *text = script_read_file(file, &len);
    if(!text) {
        script_interp_error(in, s->loc, "can not read module file \"%s\"", file);
        free(file);
        free(full);
        return SCRIPT_EXEC_ERROR;
    }
    script_module *m = calloc(1, sizeof(script_module));
    m->name = str_dup(name);
    m->file = script_value_string(full);
    m->busy = 1;
    script_module *outer = in->module;
    in->importing = realloc(in->importing, sizeof(char *) * (in->n_importing + 1));
    in->importing[in->n_importing++] = full;
    char **args_caller = in->args; /* A module has no arguments */
    size_t n_caller = in->n_args, i_caller = in->i_arg;
    in->args = NULL;
    in->n_args = 0;
    in->i_arg = 0;
    in->module = m; /* Also checked in its scope */
    const script_scope *scope_caller = in->scope;
    in->scope = NULL;
    m->info = script_value_record();
    script_program *prog = parse_checked(in, text, len, file, NULL, 0);
    if(prog && !prog->module) {
        script_interp_error(in, s->loc, "\"%s\" is not a module (a module starts with a module declaration, e.g. module {version: \"1.0\"})", file);
        script_program_free(prog);
        prog = NULL;
    }
    if(prog) {
        for(size_t i = 0; i < prog->n_module_vars; i++) {
            strs_add(&m->vars, &m->n_vars, prog->module_vars[i]);
        }
        for(size_t i = 0; i < prog->n_privates; i++) {
            name_set_add(&m->privates, prog->privates[i]);
        }
        m->prog = prog;
    }
    script_exec_status st = prog ? script_interp_run_program(in, prog) : SCRIPT_EXEC_ERROR;
    m->prog = NULL;
    in->scope = scope_caller;
    in->module = outer;
    in->args = args_caller;
    in->n_args = n_caller;
    in->i_arg = i_caller;
    in->n_importing--;
    script_program_free(prog);
    free(text);
    free(file);
    free(full);
    m->busy--;
    if(st == SCRIPT_EXEC_OK) {
        m->next = cur_scope(in)->modules;
        cur_scope(in)->modules = m;
        in->fn_gen++;
        return SCRIPT_EXEC_OK;
    }
    m->removed = 1;
    module_release(in, m);
    if(st == SCRIPT_EXEC_ERROR) {
        script_diag *d = NULL;
        script_diag_add(&d, SCRIPT_DIAG_NOTE, in->prog ? in->prog->filename : NULL, s->loc, "in module %s imported here", name);
        script_interp_report(in, d);
    }
    return st;
}

/* Static check of variable names */

typedef struct names_module {
    char *name;
    script_names *members;
} names_module;

struct script_names {
    char **names;
    size_t n;
    int dynamic;
    char **funcs; /* Defined functions and their numbers of parameters */
    size_t *n_params;
    size_t n_funcs;
    names_module *modules;
    size_t n_modules;
    int isolated; /* A module: variables of the running scope are not known */
    char **privates; /* A module: private variables and functions */
    size_t n_privates;
};

size_t script_names_list(const script_names *n, const char * const **names) {
    *names = (const char * const *)n->names;
    return n->n;
}

static void names_add(script_names *n, const char *name) {
    for(size_t i = 0; i < n->n; i++) {
        if(strcmp(n->names[i], name) == 0) {
            return;
        }
    }
    n->names = realloc(n->names, sizeof(char *) * (n->n + 1));
    n->names[n->n++] = str_dup(name);
}

static void names_collect_expr(script_names *n, const script_expr *e) { /* exists("x") counts as a definition of x */
    if(!e) {
        return;
    }
    if(e->kind == SCRIPT_EXPR_CALL && e->name && strcmp(e->name, "exists") == 0 && e->n_args == 1 && e->args[0]->kind == SCRIPT_EXPR_LITERAL && e->args[0]->val.type == SCRIPT_VALUE_STRING) {
        names_add(n, script_value_str(&e->args[0]->val));
    }
    names_collect_expr(n, e->a);
    names_collect_expr(n, e->b);
    names_collect_expr(n, e->c);
    for(size_t i = 0; i < e->n_args; i++) {
        names_collect_expr(n, e->args[i]);
    }
}

static void names_add_func(script_names *n, const char *name, size_t n_params) {
    for(size_t i = 0; i < n->n_funcs; i++) {
        if(strcmp(n->funcs[i], name) == 0) {
            if(n->n_params[i] != n_params) {
                n->n_params[i] = SIZE_MAX; /* Defined again with other parameters: calls are not checked */
            }
            return;
        }
    }
    n->funcs = realloc(n->funcs, sizeof(char *) * (n->n_funcs + 1));
    n->n_params = realloc(n->n_params, sizeof(size_t) * (n->n_funcs + 1));
    n->funcs[n->n_funcs] = str_dup(name);
    n->n_params[n->n_funcs++] = n_params;
}

static const names_module *names_module_find(const script_names *n, const char *name) {
    for(size_t i = 0; n && i < n->n_modules; i++) {
        if(strcmp(n->modules[i].name, name) == 0) {
            return &n->modules[i];
        }
    }
    return NULL;
}

static void names_collect_cb(const script_stmt *s, void *data) {
    script_names *n = data;
    switch(s->kind) {
        case SCRIPT_STMT_FUNCTION:
        case SCRIPT_STMT_FUNCTION_BLOCK:
            names_add_func(n, s->var, s->n_names);
            break;
        case SCRIPT_STMT_GLOBAL: /* Variables of the scope, also if only assigned by functions */
        case SCRIPT_STMT_LOCAL:
            for(size_t i = 0; i < s->n_names; i++) {
                names_add(n, s->names[i]);
            }
            break;
        case SCRIPT_STMT_ASSIGN:
            if(s->target && s->target->kind == SCRIPT_EXPR_VAR) {
                names_add(n, s->target->name);
            }
            break;
        case SCRIPT_STMT_FOR_RANGE:
        case SCRIPT_STMT_FOR_IN:
            if(s->var) {
                names_add(n, s->var);
            }
            break;
        case SCRIPT_STMT_EVAL:
            n->dynamic = 1;
            break;
        default:
            break;
    }
    names_collect_expr(n, s->value);
    names_collect_expr(n, s->cond);
    for(size_t i = 0; i < s->n_exprs; i++) {
        names_collect_expr(n, s->exprs[i]);
    }
}

script_names *script_names_new(void) {
    return calloc(1, sizeof(script_names));
}

void script_names_add_program(script_names *n, const script_program *prog) {
    if(prog) {
        script_stmt_walk(prog->body, names_collect_cb, n);
        for(size_t i = 0; i < prog->n_module_vars; i++) { /* Also private x without a value */
            names_add(n, prog->module_vars[i]);
        }
        for(size_t i = 0; i < prog->n_privates; i++) {
            strs_add(&n->privates, &n->n_privates, prog->privates[i]);
        }
    }
}

static script_names *names_clone(const script_names *n) {
    script_names *out = script_names_new();
    for(size_t i = 0; i < n->n; i++) {
        names_add(out, n->names[i]);
    }
    for(size_t i = 0; i < n->n_funcs; i++) {
        names_add_func(out, n->funcs[i], n->n_params[i]);
    }
    for(size_t i = 0; i < n->n_modules; i++) {
        script_names_add_module(out, n->modules[i].name, names_clone(n->modules[i].members));
    }
    for(size_t i = 0; i < n->n_privates; i++) {
        strs_add(&out->privates, &out->n_privates, n->privates[i]);
    }
    out->dynamic = n->dynamic;
    out->isolated = n->isolated;
    return out;
}

script_names *script_names_for_function(const script_names *n, const script_stmt *function) {
    script_names *out = names_clone(n);
    for(size_t i = 0; i < function->n_names; i++) {
        names_add(out, function->names[i]);
    }
    return out;
}

void script_names_add_module(script_names *n, const char *name, script_names *members) {
    for(size_t i = 0; i < n->n_modules; i++) {
        if(strcmp(n->modules[i].name, name) == 0) {
            script_names_free(n->modules[i].members);
            n->modules[i].members = members;
            return;
        }
    }
    n->modules = realloc(n->modules, sizeof(names_module) * (n->n_modules + 1));
    n->modules[n->n_modules].name = str_dup(name);
    n->modules[n->n_modules++].members = members;
}

void script_names_set_isolated(script_names *n) {
    n->isolated = 1;
}

void script_names_set_dynamic(script_names *n) {
    n->dynamic = 1;
}

int script_names_dynamic(const script_names *n) {
    return n->dynamic;
}

void script_names_free(script_names *n) {
    if(!n) {
        return;
    }
    for(size_t i = 0; i < n->n; i++) {
        free(n->names[i]);
    }
    free(n->names);
    strs_free(n->funcs, n->n_funcs);
    free(n->n_params);
    for(size_t i = 0; i < n->n_modules; i++) {
        free(n->modules[i].name);
        script_names_free(n->modules[i].members);
    }
    free(n->modules);
    strs_free(n->privates, n->n_privates);
    free(n);
}

int script_names_known(script_interp *in, const script_names *n, const char *name) {
    if(!(n && n->isolated) && in && frame_var(in->frame, name)) { /* eval in a function */
        return 1;
    }
    if((!(n && n->isolated) && script_interp_var_get(in, name)) || is_ns_root(in, name) || strcmp(name, "true") == 0 || strcmp(name, "false") == 0) {
        return 1;
    }
    if(names_module_find(n, name) || (!(n && n->isolated) && module_find(in, name))) { /* Its members are checked by names_check_modules() */
        return 1;
    }
    for(size_t i = 0; n && i < n->n; i++) {
        if(strcmp(n->names[i], name) == 0) {
            return 1;
        }
    }
    return 0;
}

const script_expr *script_names_find_unknown(script_interp *in, const script_names *n, const script_expr *e) {
    if(!e) {
        return NULL;
    }
    if(e->kind == SCRIPT_EXPR_VAR) {
        return script_names_known(in, n, e->name) ? NULL : e;
    }
    if(e->kind == SCRIPT_EXPR_MEMBER && e->a && e->a->kind == SCRIPT_EXPR_VAR && names_module_find(n, e->a->name)) { /* Checked by names_check_modules() */
        return NULL;
    }
    const script_expr *u;
    if(e->kind == SCRIPT_EXPR_CALL && e->a) { /* module.f(args): the module is checked by names_check_modules() */
        for(size_t i = 0; i < e->n_args; i++) {
            if((u = script_names_find_unknown(in, n, e->args[i]))) {
                return u;
            }
        }
        return NULL;
    }
    if((u = script_names_find_unknown(in, n, e->a)) || (u = script_names_find_unknown(in, n, e->b)) || (u = script_names_find_unknown(in, n, e->c))) {
        return u;
    }
    for(size_t i = 0; i < e->n_args; i++) {
        if((u = script_names_find_unknown(in, n, e->args[i]))) {
            return u;
        }
    }
    return NULL;
}

typedef struct {
    script_interp *in;
    const script_names *names;
    const char *filename;
    script_diag **diags;
    const script_expr *call_stmt; /* Value of a call statement, may be assert() */
} names_check;

static const script_expr *assert_value(const script_expr *e, const script_expr *allowed) { /* assert() used as a value */
    if(!e) {
        return NULL;
    }
    if(e != allowed && e->kind == SCRIPT_EXPR_CALL && strcmp(e->name, "assert") == 0) {
        return e;
    }
    const script_expr *found = assert_value(e->a, NULL);
    found = found ? found : assert_value(e->b, NULL);
    found = found ? found : assert_value(e->c, NULL);
    for(size_t i = 0; !found && i < e->n_args; i++) {
        found = assert_value(e->args[i], NULL);
    }
    return found;
}

static int script_member(const script_expr *e) { /* script.file, script.line or script.function */
    return e->kind == SCRIPT_EXPR_MEMBER && e->a && e->a->kind == SCRIPT_EXPR_VAR && strcmp(e->a->name, "script") == 0 &&
           (strcmp(e->name, "file") == 0 || strcmp(e->name, "line") == 0 || strcmp(e->name, "function") == 0);
}

static const script_expr *script_ns_bad(const script_expr *e) { /* Other use of script than its members */
    if(!e) {
        return NULL;
    }
    if(script_member(e)) {
        return NULL;
    }
    if(path_root(e) == e && e->kind == SCRIPT_EXPR_VAR && strcmp(e->name, "script") == 0) {
        return e;
    }
    if(e->kind == SCRIPT_EXPR_MEMBER || e->kind == SCRIPT_EXPR_INDEX) {
        const script_expr *root = path_root(e);
        if(root && root->kind == SCRIPT_EXPR_VAR && strcmp(root->name, "script") == 0) {
            return e;
        }
    }
    const script_expr *found = script_ns_bad(e->a);
    found = found ? found : script_ns_bad(e->b);
    found = found ? found : script_ns_bad(e->c);
    for(size_t i = 0; !found && i < e->n_args; i++) {
        found = script_ns_bad(e->args[i]);
    }
    return found;
}

static int names_has(const script_names *n, const char *name) {
    return strs_has(n->names, n->n, name);
}

static void names_check_modules(names_check *nc, const script_expr *e, int member_root) { /* foo.x and foo.f(args) of modules imported by the program */
    if(!e) {
        return;
    }
    const script_names *n = nc->names;
    if(e->kind == SCRIPT_EXPR_VAR) {
        if(!member_root && names_module_find(n, e->name)) {
            script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, e->loc, "\"%s\" is a module, use its variables (%s.x) or functions (%s.f())", e->name, e->name, e->name);
        }
        return;
    }
    const names_module *m = (e->kind == SCRIPT_EXPR_MEMBER || e->kind == SCRIPT_EXPR_CALL) && e->a && e->a->kind == SCRIPT_EXPR_VAR ? names_module_find(n, e->a->name) : NULL;
    script_diag_severity sev = m && m->members->dynamic ? SCRIPT_DIAG_WARNING : SCRIPT_DIAG_ERROR;
    if(e->kind == SCRIPT_EXPR_MEMBER && m) {
        if(strs_has(m->members->privates, m->members->n_privates, e->name)) {
            script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, e->loc, "%s is private in module %s", e->name, m->name);
        } else if(strcmp(e->name, "file") != 0 && strcmp(e->name, "module") != 0 && !names_has(m->members, e->name)) {
            if(strs_has(m->members->funcs, m->members->n_funcs, e->name)) {
                script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, e->loc, "%s.%s is a function, call it with arguments: %s.%s(...)", m->name, e->name, m->name, e->name);
            } else {
                script_diag_add(nc->diags, sev, nc->filename, e->loc, "module %s has no variable \"%s\"", m->name, e->name);
            }
        }
        return;
    }
    if(e->kind == SCRIPT_EXPR_CALL && e->a) {
        if(m) {
            size_t i;
            for(i = 0; i < m->members->n_funcs && strcmp(m->members->funcs[i], e->name) != 0; i++) {
            }
            if(strs_has(m->members->privates, m->members->n_privates, e->name)) {
                script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, e->loc, "%s() is private in module %s", e->name, m->name);
            } else if(i == m->members->n_funcs) {
                script_diag_add(nc->diags, sev, nc->filename, e->loc, "module %s has no function \"%s\"", m->name, e->name);
            } else if(m->members->n_params[i] != SIZE_MAX && m->members->n_params[i] != e->n_args) {
                script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, e->loc, "function %s.%s takes %zu argument%s, %zu given", m->name, e->name,
                                m->members->n_params[i], m->members->n_params[i] == 1 ? "" : "s", e->n_args);
            }
        } else if(e->a->kind == SCRIPT_EXPR_VAR && !(nc->in && !n->isolated && module_find(nc->in, e->a->name))) {
            script_diag_add(nc->diags, n->dynamic ? SCRIPT_DIAG_WARNING : SCRIPT_DIAG_ERROR, nc->filename, e->a->loc, "\"%s\" is not an imported module (import %s)", e->a->name, e->a->name);
        }
        for(size_t i = 0; i < e->n_args; i++) {
            names_check_modules(nc, e->args[i], 0);
        }
        return;
    }
    names_check_modules(nc, e->a, e->kind == SCRIPT_EXPR_MEMBER);
    names_check_modules(nc, e->b, 0);
    names_check_modules(nc, e->c, 0);
    for(size_t i = 0; i < e->n_args; i++) {
        names_check_modules(nc, e->args[i], 0);
    }
}

static void names_check_calls(names_check *nc, const script_expr *e) { /* Numbers of arguments */
    if(!e) {
        return;
    }
    if(e->kind == SCRIPT_EXPR_CALL && !e->a && e->name) {
        int n_min, n_max;
        const char *usage = NULL;
        int known = call_signature(nc->in, e->name, &n_min, &n_max, &usage);
        for(size_t i = 0; !known && nc->names && i < nc->names->n_funcs; i++) {
            if(strcmp(nc->names->funcs[i], e->name) == 0 && nc->names->n_params[i] != SIZE_MAX) {
                n_min = n_max = (int)nc->names->n_params[i];
                known = 1;
            }
        }
        if(known && args_count_wrong(n_min, n_max, e->n_args)) {
            char msg[256];
            args_count_message(msg, sizeof(msg), e->name, n_min, n_max, e->n_args);
            script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, e->loc, "%s", msg);
            if(usage) {
                script_diag_add(nc->diags, SCRIPT_DIAG_NOTE, nc->filename, e->loc, "usage: %s", usage);
            }
        }
    }
    names_check_calls(nc, e->a);
    names_check_calls(nc, e->b);
    names_check_calls(nc, e->c);
    for(size_t i = 0; i < e->n_args; i++) {
        names_check_calls(nc, e->args[i]);
    }
}

static void names_check_expr(names_check *nc, const script_expr *e) {
    names_check_modules(nc, e, 0);
    names_check_calls(nc, e);
    const script_expr *bad = script_ns_bad(e);
    if(bad) {
        script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, bad->loc, "use script.file, script.line or script.function");
    }
    const script_expr *a = assert_value(e, nc->call_stmt);
    if(a) {
        script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, a->loc, "assert() has no value, use it as a statement");
    }
    const script_expr *u = script_names_find_unknown(nc->in, nc->names, e);
    if(u) {
        script_diag_add(nc->diags, nc->names->dynamic ? SCRIPT_DIAG_WARNING : SCRIPT_DIAG_ERROR, nc->filename, u->loc, "undefined variable \"%s\"", u->name);
    }
}

static int call_without_effect(const script_interp *in, const char *name) { /* Built-in and host functions only read */
    if(strcmp(name, "assert") == 0) {
        return 0;
    }
    if(strcmp(name, "err") == 0 || strcmp(name, "result") == 0) {
        return 1;
    }
    const char *effect;
    return host_or_builtin(in, name, &effect) && !effect;
}

static void names_check_reserved(names_check *nc, const script_stmt *s) { /* Namespace names as variables, parameters or functions */
    if(!nc->in) {
        return;
    }
    const char *what = "assigned to";
    const char *name = NULL;
    if(s->kind == SCRIPT_STMT_ASSIGN && s->target && s->target->kind == SCRIPT_EXPR_VAR) {
        name = s->target->name;
    } else if(s->kind == SCRIPT_STMT_FOR_RANGE || s->kind == SCRIPT_STMT_FOR_IN) {
        name = s->var;
    } else if(s->kind == SCRIPT_STMT_FUNCTION || s->kind == SCRIPT_STMT_FUNCTION_BLOCK) {
        name = s->var;
        what = "a function";
    } else if(s->kind == SCRIPT_STMT_IMPORT) {
        name = s->var;
        what = "a module";
    }
    if(name && is_ns_root(nc->in, name)) {
        script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, s->loc, "\"%s\" is a reserved name (namespace) and can not be %s", name, what);
    } else if(name && s->kind != SCRIPT_STMT_IMPORT && names_module_find(nc->names, name)) {
        script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, s->loc, "\"%s\" is a module and can not be %s", name, what);
    }
    if(s->kind != SCRIPT_STMT_FUNCTION && s->kind != SCRIPT_STMT_FUNCTION_BLOCK && s->kind != SCRIPT_STMT_GLOBAL) {
        return;
    }
    for(size_t i = 0; i < s->n_names; i++) {
        if(is_ns_root(nc->in, s->names[i])) {
            script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, s->loc, "\"%s\" is a reserved name (namespace) and can not be %s", s->names[i], s->kind == SCRIPT_STMT_GLOBAL ? "a variable" : "a parameter");
        }
    }
}

static void names_check_cb(const script_stmt *s, void *data) {
    names_check *nc = data;
    names_check_reserved(nc, s);
    nc->call_stmt = s->kind == SCRIPT_STMT_CALL ? s->value : NULL;
    if(s->kind == SCRIPT_STMT_CALL && s->value && s->value->kind == SCRIPT_EXPR_CALL && nc->in && call_without_effect(nc->in, s->value->name)) {
        const script_expr *e = s->value;
        if(strcmp(e->name, "append") == 0 && e->n_args > 0 && e->args[0]->kind == SCRIPT_EXPR_VAR) {
            script_diag_add(nc->diags, SCRIPT_DIAG_WARNING, nc->filename, s->loc, "append() does not change %s, it gives a new list: %s = append(%s, ...)", e->args[0]->name, e->args[0]->name, e->args[0]->name);
        } else {
            script_diag_add(nc->diags, SCRIPT_DIAG_WARNING, nc->filename, s->loc, "the value of %s() is not used, the call does nothing", e->name);
        }
    }
    if(s->kind == SCRIPT_STMT_FUNCTION_BLOCK) {
        if(is_builtin_function(nc->in, s->var)) {
            script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, s->loc, "\"%s\" is a built-in function", s->var);
        }
        return;
    }
    if(s->kind == SCRIPT_STMT_FUNCTION) { /* Parameters are known in the body */
        if(is_builtin_function(nc->in, s->var)) {
            script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, s->loc, "\"%s\" is a built-in function", s->var);
            return;
        }
        script_names *local = script_names_for_function(nc->names, s);
        names_check local_nc = *nc;
        local_nc.names = local;
        names_check_expr(&local_nc, s->value);
        script_names_free(local);
        return;
    }
    if(s->target && s->target->kind != SCRIPT_EXPR_VAR) {
        const script_expr *root = path_root(s->target);
        if(root && root->kind == SCRIPT_EXPR_VAR && strcmp(root->name, "script") == 0) {
            script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, s->target->loc, "members of script can not be changed");
        } else if(root && root->kind == SCRIPT_EXPR_VAR && names_module_find(nc->names, root->name)) {
            script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, s->target->loc, "variables of module %s can be changed only by the module (e.g. by its functions)", root->name);
        } else {
            names_check_expr(nc, s->target);
        }
    }
    names_check_expr(nc, s->value);
    names_check_expr(nc, s->cond);
    names_check_expr(nc, s->start);
    names_check_expr(nc, s->end);
    names_check_expr(nc, s->step);
    names_check_expr(nc, s->list);
    for(size_t i = 0; i < s->n_exprs; i++) {
        names_check_expr(nc, s->exprs[i]);
    }
    for(size_t i = 0; i < s->n_args; i++) {
        names_check_expr(nc, s->args[i].expr);
    }
}

void script_names_check_stmt(script_interp *in, const script_names *n, const script_stmt *stmt, const char *filename, script_diag **diags) {
    names_check nc = {.in = in, .names = n, .filename = filename, .diags = diags};
    names_check_cb(stmt, &nc);
}
