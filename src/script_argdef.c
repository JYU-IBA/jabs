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
#include <ctype.h>
#include <math.h>
#include <jibal_material.h>
#include "generic.h"
#include "message.h"
#include "simulation.h"
#include "script/parser.h"
#include "script_argdef.h"

#define SCOPES_MAX 16

typedef struct binder {
    const script_bind_ctx *ctx;
    const script_arg *args;
    size_t n;
    size_t i;
    script_argval *v;
    size_t n_v;
    size_t size_v;
    int quiet; /* Trying alternatives */
    int errors;
    const script_argdef *scopes[SCOPES_MAX]; /* KEYED, innermost last */
    size_t n_scopes;
    int (*stop)(const char *word, void *data); /* E.g. next command */
    void *stop_data;
    char expected[4096]; /* Where binding stopped */
    const script_keydef *key; /* Values belong to this key */
    script_arg_role *roles;
} binder;

static const script_argdef no_args[] = {{0}};

static void internal_error(const script_argval *v, const char *what) {
    jabs_message(MSG_ERROR, "Internal error: argument %i (%s) is not %s. Please report this.\n", v ? v->id : -1, (v && v->def && v->def->name) ? v->def->name : "?", what);
}

double script_argval_double(const script_argval *v) {
    if(!v) {
        return 0.0;
    }
    switch(v->type) {
        case SCRIPT_ARGT_QUANTITY:
        case SCRIPT_ARGT_NUMBER:
            return v->q.value;
        case SCRIPT_ARGT_INT:
        case SCRIPT_ARGT_BOOL:
            return v->i;
        case SCRIPT_ARGT_SIZE:
            return (double)v->z;
        default:
            break;
    }
    internal_error(v, "a number");
    return 0.0;
}

script_quantity script_argval_quantity(const script_argval *v) {
    if(v && (v->type == SCRIPT_ARGT_QUANTITY || v->type == SCRIPT_ARGT_NUMBER)) {
        return v->q;
    }
    internal_error(v, "a quantity");
    return (script_quantity) {0.0, script_dim_none};
}

size_t script_argval_size(const script_argval *v) {
    if(v && (v->type == SCRIPT_ARGT_SIZE || v->type == SCRIPT_ARGT_DETECTOR)) {
        return v->z;
    }
    internal_error(v, "a non-negative integer");
    return 0;
}

int script_argval_int(const script_argval *v) {
    if(v && (v->type == SCRIPT_ARGT_INT || v->type == SCRIPT_ARGT_BOOL || v->type == SCRIPT_ARGT_OPTION || v->type == SCRIPT_ARGT_ELEMENT)) {
        return v->i;
    }
    internal_error(v, "an integer");
    return 0;
}

const char *script_argval_string(const script_argval *v) {
    if(v && v->str && (v->type == SCRIPT_ARGT_STRING || v->type == SCRIPT_ARGT_FILE || v->type == SCRIPT_ARGT_KEYWORD || v->type == SCRIPT_ARGT_REST ||
                       v->type == SCRIPT_ARGT_MATERIAL || v->type == SCRIPT_ARGT_OPTION)) {
        return v->str;
    }
    internal_error(v, "a string");
    return "";
}

const jibal_isotope *script_argval_isotope(const script_argval *v) {
    if(v && v->type == SCRIPT_ARGT_ISOTOPE) {
        return v->isotope;
    }
    internal_error(v, "an isotope");
    return NULL;
}

jibal_material *script_argval_take_material(script_argval *v) {
    if(!v || v->type != SCRIPT_ARGT_MATERIAL) {
        internal_error(v, "a material");
        return NULL;
    }
    jibal_material *m = v->material;
    v->material = NULL;
    return m;
}

void script_argval_range(const script_argval *v, size_t *low, size_t *high) {
    if(!v || v->type != SCRIPT_ARGT_RANGE) {
        internal_error(v, "a range");
        *low = *high = 0;
        return;
    }
    *low = v->z;
    *high = v->z_high;
}

const script_argval *script_args_find(const script_args *a, int id) {
    for(size_t i = 0; a && i < a->n; i++) {
        if(a->v[i].id == id) {
            return &a->v[i];
        }
    }
    return NULL;
}

int script_args_has(const script_args *a, int id) {
    return script_args_find(a, id) != NULL;
}

void script_args_free(script_args *a) {
    if(!a) {
        return;
    }
    for(size_t i = 0; i < a->n; i++) {
        free(a->v[i].str);
        jibal_material_free(a->v[i].material);
    }
    free(a->v);
    a->v = NULL;
    a->n = 0;
}

static int str_equal_nocase(const char *a, const char *b) {
    while(*a && *b) {
        if(tolower((unsigned char)*a) != tolower((unsigned char)*b)) {
            return 0;
        }
        a++;
        b++;
    }
    return *a == *b;
}

static int bool_word(const char *s, int *out) {
    static const char *t[] = {"true", "on", "yes", NULL};
    static const char *f[] = {"false", "off", "no", NULL};
    for(int i = 0; t[i]; i++) {
        if(str_equal_nocase(s, t[i])) {
            *out = 1;
            return 1;
        }
        if(str_equal_nocase(s, f[i])) {
            *out = 0;
            return 1;
        }
    }
    return 0;
}

static int all_digits(const char *s, size_t len) {
    if(len == 0) {
        return 0;
    }
    for(size_t i = 0; i < len; i++) {
        if(!isdigit((unsigned char)s[i])) {
            return 0;
        }
    }
    return 1;
}

static int is_identifier(const char *s) {
    if(!isalpha((unsigned char)*s) && *s != '_') {
        return 0;
    }
    for(s++; *s; s++) {
        if(!isalnum((unsigned char)*s) && *s != '_') {
            return 0;
        }
    }
    return 1;
}

static int is_word(const script_arg *a) {
    return a && a->kind == SCRIPT_ARG_WORD;
}

static const script_arg *cur(const binder *b) {
    return b->i < b->n ? &b->args[b->i] : NULL;
}

static size_t left(const binder *b) {
    return b->n - b->i;
}

static void set_role(const binder *b, const script_arg *a, script_arg_role role) {
    if(b->roles && a && a >= b->args && a < b->args + b->n) {
        b->roles[a - b->args] = role;
    }
}

static script_loc loc_after(const binder *b) { /* Missing argument */
    if(b->i < b->n) {
        return b->args[b->i].loc;
    }
    script_loc loc = b->n ? b->args[b->n - 1].loc : (script_loc) {0};
    loc.col += (int)loc.len;
    loc.pos += loc.len;
    loc.len = 1;
    return loc;
}

static void report(binder *b, script_diag_severity sev, const script_arg *a, const char *fmt, ...) {
    if(sev == SCRIPT_DIAG_ERROR) {
        b->errors++;
        set_role(b, a, SCRIPT_ROLE_ERROR);
    }
    if(b->quiet || !b->ctx->diags) {
        return;
    }
    char msg[8192];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof(msg), fmt, ap);
    va_end(ap);
    script_diag_add(b->ctx->diags, sev, b->ctx->filename, a ? a->loc : loc_after(b), "%s", msg);
}

static const char *def_name(const script_argdef *d) {
    if(d->name) {
        return d->name;
    }
    switch(d->type) {
        case SCRIPT_ARGT_QUANTITY:
            switch(d->unit) {
                case 'E': return "energy";
                case 'A': return "angle";
                case 'L': return "length";
                case 'T': return "time";
                case 'O': return "solid angle";
                case 'X': return "areal density";
                case 'D': return "density";
                case 'Q': return "charge";
                case 'M': return "mass";
                case 'r': return "energy or time";
                case 'k': return "per energy (number: per keV)";
                default: return "value";
            }
        case SCRIPT_ARGT_NUMBER: return "number";
        case SCRIPT_ARGT_INT:
        case SCRIPT_ARGT_SIZE: return "integer";
        case SCRIPT_ARGT_BOOL: return "true or false";
        case SCRIPT_ARGT_STRING: return "string";
        case SCRIPT_ARGT_FILE: return "file";
        case SCRIPT_ARGT_OPTION: return "option";
        case SCRIPT_ARGT_DETECTOR: return "detector";
        case SCRIPT_ARGT_ELEMENT: return "element";
        case SCRIPT_ARGT_ISOTOPE: return "isotope";
        case SCRIPT_ARGT_MATERIAL: return "material";
        case SCRIPT_ARGT_RANGE: return "range";
        case SCRIPT_ARGT_KEYED: return "key";
        default: break;
    }
    return "argument";
}

static int find_option(const jibal_option *options, int prefix, const char *s, const jibal_option **found) { /* Number of matches */
    int n = 0;
    size_t len = strlen(s);
    *found = NULL;
    for(const jibal_option *o = options; o && o->s; o++) {
        if(strcmp(o->s, s) == 0) {
            *found = o;
            return 1;
        }
        if(prefix && len && strncmp(o->s, s, len) == 0) {
            *found = o;
            n++;
        }
    }
    return n;
}

void script_list_add(char **list, const char *word) {
    asprintf_append(list, "%s%s", *list ? ", " : "", word);
}

char *script_list_wrap(const char *list) {
    const size_t width = 100, indent = 4;
    if(!list || !*list) {
        return strdup("");
    }
    if(strlen(list) <= 80) {
        char *out = NULL;
        asprintf_append(&out, " %s", list);
        return out;
    }
    char *out = NULL;
    size_t col = width;
    for(const char *w = list; *w;) {
        const char *end = strstr(w, ", ");
        size_t len = end ? (size_t)(end - w) + 1 : strlen(w); /* With the comma */
        if(col + 1 + len > width) {
            asprintf_append(&out, "\n%*s", (int)indent, "");
            col = indent;
        } else {
            asprintf_append(&out, " ");
            col++;
        }
        asprintf_append(&out, "%.*s", (int)len, w);
        col += len;
        w += len + (end ? 1 : 0);
    }
    return out;
}

static char *list_options(const jibal_option *options) {
    char *list = NULL;
    for(const jibal_option *o = options; o && o->s; o++) {
        script_list_add(&list, o->s);
    }
    return list ? list : strdup("");
}

static const script_keydef *find_key(const script_argdef *d, const char *s, int *ambiguous) {
    const script_keydef *found = NULL;
    int n = 0;
    size_t len = strlen(s);
    *ambiguous = 0;
    for(const script_keydef *k = d->keys; k->key || k->args; k++) {
        if(!k->key) {
            continue;
        }
        if(strcmp(k->key, s) == 0) {
            return k;
        }
        if((d->flags & SCRIPT_ARG_PREFIX) && len && strncmp(k->key, s, len) == 0) {
            found = k;
            n++;
        }
    }
    if(n > 1) {
        *ambiguous = 1;
        return NULL;
    }
    return found;
}

static const script_keydef *find_entry(const script_argdef *d) {
    for(const script_keydef *k = d->keys; k->key || k->args; k++) {
        if(!k->key) {
            return k;
        }
    }
    return NULL;
}

static char *list_keys(const script_argdef *d) {
    char *list = NULL;
    for(const script_keydef *k = d->keys; k->key || k->args; k++) {
        if(k->key) {
            script_list_add(&list, k->key);
        }
    }
    return list ? list : strdup("");
}

static int is_scope_key(const binder *b, const char *s) {
    for(size_t i = b->n_scopes; i > 0; i--) {
        int ambiguous;
        if(find_key(b->scopes[i - 1], s, &ambiguous)) {
            return 1;
        }
    }
    return 0;
}

static int is_sibling(const binder *b, const char *s) {
    return b->stop && b->stop(s, b->stop_data);
}

static int looks_like_expression(const script_arg *a) {
    script_diag *d = NULL;
    script_expr *e = script_parse_expression(a->text, 0, strlen(a->text), a->loc.line, a->loc.col, NULL, &d);
    int ok = e && !script_diag_count(d, SCRIPT_DIAG_ERROR);
    script_expr_free(e);
    script_diag_free(d);
    return ok;
}

static int range_shape(const char *t, const char **colon) {
    size_t len = strlen(t);
    *colon = strchr(t, ':');
    return len >= 3 && t[0] == '[' && t[len - 1] == ']' && *colon && !strchr(*colon + 1, ':');
}

static jibal_material *material_create(const binder *b, const char *s) {
    if(islower((unsigned char)*s)) { /* Not a formula, but e.g. a key ("length") */
        return NULL;
    }
    return jibal_material_create(b->ctx->jibal->elements, s);
}

static int material_ok(const binder *b, const char *s) {
    jibal_material *m = material_create(b, s);
    jibal_material_free(m);
    return m != NULL;
}

static int match(const binder *b, const script_argdef *d, const script_arg *a);

static void expect(const binder *b, const script_argdef *d, int entries) { /* At the end of arguments */
    script_expect *e = b->ctx->expect;
    if(!e || cur(b) || e->n == SCRIPT_EXPECT_MAX) {
        return;
    }
    e->def[e->n] = d;
    e->entries[e->n] = entries;
    e->n++;
}

static int match_seq_first(const binder *b, const script_argdef *seq, const script_arg *a) {
    return seq && seq[0].type != SCRIPT_ARGT_END && match(b, &seq[0], a);
}

static int match(const binder *b, const script_argdef *d, const script_arg *a) {
    if(!a) {
        return 0;
    }
    const jibal_option *o;
    int t;
    switch(d->type) {
        case SCRIPT_ARGT_QUANTITY:
        case SCRIPT_ARGT_NUMBER:
        case SCRIPT_ARGT_INT:
        case SCRIPT_ARGT_SIZE:
        case SCRIPT_ARGT_BOOL: {
            if(a->kind != SCRIPT_ARG_WORD) {
                return 1;
            }
            if(a->text[0] == '[') {
                return 0;
            }
            script_quantity q;
            if(script_quantity_parse(a->text, &q) == 0 || (d->type == SCRIPT_ARGT_BOOL && bool_word(a->text, &t))) {
                return 1;
            }
            return looks_like_expression(a);
        }
        case SCRIPT_ARGT_STRING:
        case SCRIPT_ARGT_FILE:
        case SCRIPT_ARGT_REST:
            return 1;
        case SCRIPT_ARGT_OPTION:
            return a->kind != SCRIPT_ARG_WORD || find_option(d->options, d->flags & SCRIPT_ARG_PREFIX, a->text, &o) == 1;
        case SCRIPT_ARGT_KEYWORD:
            return is_word(a) && (strcmp(a->text, d->name) == 0 || ((d->flags & SCRIPT_ARG_PREFIX) && strncmp(a->text, d->name, strlen(d->name)) == 0));
        case SCRIPT_ARGT_DETECTOR:
            if(a->kind == SCRIPT_ARG_EXPR) {
                return 1;
            }
            return is_word(a) && (all_digits(a->text, strlen(a->text)) || strcmp(a->text, "first") == 0 || strcmp(a->text, "last") == 0);
        case SCRIPT_ARGT_ELEMENT:
            return a->kind != SCRIPT_ARG_WORD || jibal_element_find(b->ctx->jibal->elements, a->text) != NULL;
        case SCRIPT_ARGT_ISOTOPE:
            return a->kind != SCRIPT_ARG_WORD || jibal_isotope_find(b->ctx->jibal->isotopes, a->text, 0, 0) != NULL;
        case SCRIPT_ARGT_MATERIAL:
            return a->kind != SCRIPT_ARG_WORD || material_ok(b, a->text);
        case SCRIPT_ARGT_RANGE: {
            const char *colon;
            return is_word(a) && range_shape(a->text, &colon);
        }
        case SCRIPT_ARGT_KEYED: {
            int ambiguous;
            if(is_word(a) && find_key(d, a->text, &ambiguous)) {
                return 1;
            }
            const script_keydef *entry = find_entry(d);
            return entry && match_seq_first(b, entry->args, a);
        }
        case SCRIPT_ARGT_ALT:
            for(const script_argdef * const *alt = d->alts; *alt; alt++) {
                if(match_seq_first(b, *alt, a)) {
                    return 1;
                }
            }
            return 0;
        default:
            break;
    }
    return 0;
}

static size_t min_required(const script_argdef *d) {
    size_t n = 0;
    for(; d->type != SCRIPT_ARGT_END; d++) {
        if(!(d->flags & SCRIPT_ARG_OPTIONAL) && d->type != SCRIPT_ARGT_REST) {
            n++;
        }
    }
    return n;
}

static int take_optional(const binder *b, const script_argdef *d, const script_argdef *rest) {
    const script_arg *a = cur(b);
    if(!a || left(b) - 1 < min_required(rest)) {
        return 0;
    }
    if(is_word(a) && d->type != SCRIPT_ARGT_KEYWORD && d->type != SCRIPT_ARGT_OPTION && (is_scope_key(b, a->text) || is_sibling(b, a->text))) {
        return 0;
    }
    if(d->type == SCRIPT_ARGT_DETECTOR) {
        if(match(b, d, a)) {
            return 1;
        }
        if(!(is_word(a) || a->kind == SCRIPT_ARG_STRING) || (is_word(a) && a->text[0] == '[')) {
            return 0;
        }
        if(rest->type != SCRIPT_ARGT_END && rest->type != SCRIPT_ARGT_FILE && match(b, rest, a)) { /* A file is never a bare word, and there is room for it (checked above) */
            return 0;
        }
        if(rest->type == SCRIPT_ARGT_KEYED) { /* Name, e.g. "set detector mydet theta 160deg" */
            return left(b) >= 2 && match(b, rest, a + 1);
        }
        return 1;
    }
    return match(b, d, a);
}

static void push(binder *b, const script_argdef *d, const script_keydef *k, const script_arg *a) {
    if(b->n_v == b->size_v) {
        b->size_v = b->size_v ? b->size_v * 2 : 8;
        b->v = realloc(b->v, b->size_v * sizeof(script_argval));
    }
    script_argval *v = &b->v[b->n_v++];
    memset(v, 0, sizeof(*v));
    v->def = d;
    v->key = k;
    v->src = a;
    if(d) {
        v->id = d->id;
        v->type = d->type;
        v->key = b->key;
    } else {
        v->id = k->id;
        v->type = SCRIPT_ARGT_KEY;
    }
}

static void free_values_from(binder *b, size_t n) {
    for(size_t i = n; i < b->n_v; i++) {
        free(b->v[i].str);
        jibal_material_free(b->v[i].material);
    }
    b->n_v = n;
}

static int bind_seq(binder *b, const script_argdef *defs);

static int bind_keyed(binder *b, const script_argdef *d) {
    if(b->n_scopes == SCOPES_MAX) {
        report(b, SCRIPT_DIAG_ERROR, cur(b), "arguments are nested too deep");
        return -1;
    }
    b->scopes[b->n_scopes++] = d;
    const script_keydef *entry = find_entry(d);
    size_t n_entries = 0, n_keys = 0;
    int error = 0;
    const script_keydef *given[64]; /* Keys since the last entry, each can be given once */
    size_t n_given = 0;
    const script_arg *a;
    while((a = cur(b))) {
        const script_keydef *k = NULL;
        if(is_word(a)) {
            int ambiguous;
            k = find_key(d, a->text, &ambiguous);
            if(ambiguous) {
                char *keys = list_keys(d);
                char *wrapped = script_list_wrap(keys);
                report(b, SCRIPT_DIAG_ERROR, a, "ambiguous %s \"%s\". Valid:%s", def_name(d), a->text, wrapped);
                free(keys);
                free(wrapped);
                error = 1;
                break;
            }
            if(k && k->after_entry && n_entries == 0) {
                k = NULL;
            }
        }
        if(!k && entry && match_seq_first(b, entry->args, a)) {
            k = entry;
        }
        if(!k) {
            break;
        }
        if(k->key) {
            int twice = 0;
            for(size_t j = 0; j < n_given; j++) {
                twice |= (given[j] == k);
            }
            if(twice) {
                report(b, SCRIPT_DIAG_ERROR, a, "%s \"%s\" is given twice", def_name(d), k->key);
                error = 1;
                break;
            }
            if(n_given < sizeof(given) / sizeof(given[0])) {
                given[n_given++] = k;
            }
        } else {
            n_given = 0;
        }
        size_t i_key = b->n_v;
        push(b, NULL, k, a);
        if(k->key) {
            set_role(b, a, SCRIPT_ROLE_KEYWORD);
            b->i++;
            n_keys++;
        } else {
            n_entries++;
        }
        const script_keydef *key_outer = b->key;
        b->key = k->key ? k : key_outer;
        int r = k->args ? bind_seq(b, k->args) : 0;
        b->key = key_outer;
        if(r) {
            error = 1;
            break;
        }
        b->v[i_key].n_children = b->n_v - i_key - 1;
    }
    b->n_scopes--;
    if(error) {
        return -1;
    }
    expect(b, d, n_entries > 0);
    char *keys = list_keys(d);
    char *wrapped = script_list_wrap(keys);
    free(keys);
    if(entry) {
        snprintf(b->expected, sizeof(b->expected), "%s or %s. Valid %ss:%s", def_name(&entry->args[0]), def_name(d), def_name(d), wrapped);
    } else {
        snprintf(b->expected, sizeof(b->expected), "%s. Valid:%s", def_name(d), wrapped);
    }
    int r = 0;
    if(!(d->flags & SCRIPT_ARG_OPTIONAL)) {
        if(entry && n_entries == 0) {
            report(b, SCRIPT_DIAG_ERROR, cur(b), cur(b) ? "\"%s\" is not a valid %s" : "%s%s needed", cur(b) ? cur(b)->text : "", def_name(&entry->args[0]));
            r = -1;
        } else if(!entry && n_keys == 0) {
            if(cur(b)) {
                report(b, SCRIPT_DIAG_ERROR, cur(b), "\"%s\" is not a valid %s. Valid:%s", cur(b)->text, def_name(d), wrapped);
            } else {
                report(b, SCRIPT_DIAG_ERROR, NULL, "%s needed. Valid:%s", def_name(d), wrapped);
            }
            r = -1;
        }
    }
    free(wrapped);
    return r;
}

static int can_continue(const binder *b) { /* Next argument (if any) can be bound by someone else */
    const script_arg *a = cur(b);
    return !a || (is_word(a) && (is_scope_key(b, a->text) || is_sibling(b, a->text)));
}

static int bind_alt(binder *b, const script_argdef *d) {
    size_t i0 = b->i, n0 = b->n_v, best_i = 0;
    const script_argdef *best = NULL;
    if(b->ctx->expect && !cur(b)) { /* Completion: all alternatives */
        int ok = 0;
        for(const script_argdef * const *alt = d->alts; *alt; alt++) {
            int errors = b->errors;
            b->quiet++;
            ok |= (bind_seq(b, *alt) == 0);
            b->quiet--;
            b->errors = errors;
            b->i = i0;
            free_values_from(b, n0);
        }
        return ok ? 0 : -1;
    }
    for(const script_argdef * const *alt = d->alts; *alt; alt++) {
        b->quiet++;
        int errors = b->errors;
        int r = bind_seq(b, *alt);
        b->quiet--;
        int ok = (r == 0 && can_continue(b));
        b->errors = errors;
        if(ok) {
            return 0;
        }
        if(!best || b->i > best_i) {
            best = *alt;
            best_i = b->i;
        }
        b->i = i0;
        free_values_from(b, n0);
    }
    if(best_i == i0) { /* No alternative got anywhere */
        char *first = NULL; /* Words that can start an alternative */
        for(const script_argdef * const *alt = d->alts; *alt; alt++) {
            const script_argdef *f = *alt;
            if(f->type == SCRIPT_ARGT_OPTION) {
                for(const jibal_option *o = f->options; o && o->s; o++) {
                    script_list_add(&first, o->s);
                }
            } else if(f->type == SCRIPT_ARGT_KEYED) {
                char *keys = list_keys(f);
                script_list_add(&first, keys);
                free(keys);
            } else if(f->type == SCRIPT_ARGT_KEYWORD) {
                script_list_add(&first, f->name);
            } else {
                char what[128];
                snprintf(what, sizeof(what), "<%s>", def_name(f));
                script_list_add(&first, what);
            }
        }
        char *wrapped = script_list_wrap(first);
        const script_arg *a = cur(b);
        report(b, SCRIPT_DIAG_ERROR, a, a ? "\"%s\" is not a valid %s. Valid:%s" : "%s%s needed. Valid:%s", a ? a->text : "", def_name(d), wrapped);
        free(first);
        free(wrapped);
        return -1;
    }
    if(best && bind_seq(b, best) == 0) { /* Errors of the best alternative */
        report(b, SCRIPT_DIAG_ERROR, cur(b), "\"%s\" is not valid here", cur(b) ? cur(b)->text : "");
    }
    return -1;
}

static int bind_seq(binder *b, const script_argdef *defs) {
    for(const script_argdef *d = defs; d->type != SCRIPT_ARGT_END; d++) {
        if(d->type == SCRIPT_ARGT_KEYED) {
            if(bind_keyed(b, d)) {
                return -1;
            }
            continue;
        }
        if(d->type == SCRIPT_ARGT_ALT) {
            if(bind_alt(b, d)) {
                return -1;
            }
            continue;
        }
        if(d->type == SCRIPT_ARGT_REST) {
            expect(b, d, 0);
            while(cur(b)) {
                push(b, d, NULL, cur(b));
                b->i++;
            }
            continue;
        }
        size_t count = 0;
        while(1) {
            const script_arg *a = cur(b);
            expect(b, d, 0);
            int required = (count == 0 && !(d->flags & SCRIPT_ARG_OPTIONAL));
            if(!required && !take_optional(b, d, d + 1)) {
                break;
            }
            if(!a) {
                report(b, SCRIPT_DIAG_ERROR, NULL, "missing %s%s%s", (!d->name && b->key) ? b->key->key : "", (!d->name && b->key) ? " " : "", def_name(d));
                return -1;
            }
            if(d->type == SCRIPT_ARGT_OPTION && a->kind == SCRIPT_ARG_WORD && !match(b, d, a)) { /* Checked here, an alternative must not take it */
                const jibal_option *o;
                int n = find_option(d->options, d->flags & SCRIPT_ARG_PREFIX, a->text, &o);
                char *valid = list_options(d->options);
                char *wrapped = script_list_wrap(valid);
                report(b, SCRIPT_DIAG_ERROR, a, "%s: \"%s\" is %s. Valid:%s", (!d->name && b->key) ? b->key->key : def_name(d), a->text, n ? "ambiguous" : "not valid", wrapped);
                free(valid);
                free(wrapped);
                return -1;
            }
            int named_detector = (d->type == SCRIPT_ARGT_DETECTOR && a->kind != SCRIPT_ARG_EXPR);
            int structural = (d->type == SCRIPT_ARGT_KEYWORD || d->type == SCRIPT_ARGT_RANGE);
            if(structural && !named_detector && !match(b, d, a)) {
                if(d->type == SCRIPT_ARGT_RANGE) {
                    report(b, SCRIPT_DIAG_ERROR, a, "\"%s\" is not a valid range, e.g. [100:200]", a->text);
                } else {
                    report(b, SCRIPT_DIAG_ERROR, a, "expected \"%s\", got \"%s\"", d->name, a->text);
                }
                return -1;
            }
            push(b, d, NULL, a);
            b->i++;
            count++;
            if(!(d->flags & SCRIPT_ARG_REPEAT)) {
                break;
            }
        }
        if(d->flags & SCRIPT_ARG_REPEAT) {
            snprintf(b->expected, sizeof(b->expected), "%s", def_name(d));
        }
    }
    return 0;
}

/* Resolution of values */

static void dim_text(script_dim d, char *buf, size_t n) {
    if(script_dim_is_none(d)) {
        snprintf(buf, n, "a number");
    } else {
        script_dim_to_string(d, buf, n);
    }
}

static const char *value_name(const script_argval *v) {
    if(!v->def->name && v->key && v->key->key) {
        return v->key->key;
    }
    return def_name(v->def);
}

static int check_dim(binder *b, const script_argval *v, script_quantity q) {
    const script_argdef *d = v->def;
    char d1[64], d2[64];
    char what[128] = "";
    if(d->name || (v->key && v->key->key)) { /* Without a name of its own, "angle: expected angle" */
        snprintf(what, sizeof(what), "%s: ", value_name(v));
    }
    int none = script_dim_is_none(q.dim);
    switch(d->type) {
        case SCRIPT_ARGT_NUMBER:
        case SCRIPT_ARGT_INT:
        case SCRIPT_ARGT_SIZE:
        case SCRIPT_ARGT_BOOL:
            if(!none) {
                dim_text(q.dim, d1, sizeof(d1));
                report(b, SCRIPT_DIAG_ERROR, v->src, "%sexpected %s, got %s (\"%s\")", what, d->type == SCRIPT_ARGT_BOOL ? "true or false" : "a number", d1, v->src->text);
                return -1;
            }
            if(d->type == SCRIPT_ARGT_INT && (q.value != floor(q.value) || fabs(q.value) > 2147483647.0)) {
                report(b, SCRIPT_DIAG_ERROR, v->src, "%s: expected an integer, got \"%s\"", what, v->src->text);
                return -1;
            }
            if(d->type == SCRIPT_ARGT_SIZE && (q.value < 0.0 || q.value != floor(q.value) || q.value > 9007199254740992.0)) {
                report(b, SCRIPT_DIAG_ERROR, v->src, "%s: expected a non-negative integer, got \"%s\"", what, v->src->text);
                return -1;
            }
            return 0;
        case SCRIPT_ARGT_QUANTITY:
            if(none || d->unit == '*') {
                return 0;
            }
            if(d->unit == 'r') {
                if(!script_dim_equal(q.dim, script_dim_energy) && !script_dim_equal(q.dim, script_dim_time)) {
                    dim_text(q.dim, d1, sizeof(d1));
                    report(b, SCRIPT_DIAG_ERROR, v->src, "%s: expected energy or time, got %s (\"%s\")", what, d1, v->src->text);
                    return -1;
                }
                return 0;
            } else if(d->unit == 'k') {
                script_dim per_energy = script_dim_div(script_dim_none, script_dim_energy);
                if(!script_dim_equal(q.dim, per_energy)) {
                    dim_text(q.dim, d1, sizeof(d1));
                    report(b, SCRIPT_DIAG_ERROR, v->src, "%s: expected a number (per keV) or per energy (e.g. 3e-6/keV), got %s (\"%s\")", what, d1, v->src->text);
                    return -1;
                }
            } else {
                int any;
                script_dim expected = script_dim_from_jibal_unit_type(d->unit, &any);
                if(!any && !script_dim_equal(q.dim, expected)) {
                    dim_text(expected, d1, sizeof(d1));
                    dim_text(q.dim, d2, sizeof(d2));
                    report(b, SCRIPT_DIAG_ERROR, v->src, "%sexpected %s, got %s (\"%s\")", what, d1, d2, v->src->text);
                    return -1;
                }
            }
            return 0;
        default:
            break;
    }
    return 0;
}

static int check_names(binder *b, const script_argval *v, const char *text, size_t len) { /* Static check of a word that is an expression */
    script_diag *d = NULL;
    const script_arg *a = v->src;
    script_expr *e = script_parse_expression_scoped(text, 0, len, a->loc.line, a->loc.col, NULL, &d, b->ctx->scope);
    int bad = !e || script_diag_count(d, SCRIPT_DIAG_ERROR);
    script_diag_free(d);
    if(bad) {
        script_expr_free(e);
        return -1;
    }
    const script_names *names = b->ctx->names;
    const script_expr *u = names ? script_names_find_unknown(b->ctx->in, names, e) : NULL;
    if(u) {
        if(script_names_dynamic(names)) {
            report(b, SCRIPT_DIAG_WARNING, a, "%s: undefined variable \"%s\"", value_name(v), u->name);
        } else {
            report(b, SCRIPT_DIAG_ERROR, a, "%s: \"%s\" is not valid (undefined variable \"%s\")", value_name(v), a->text, u->name);
            script_expr_free(e);
            return -2;
        }
    }
    script_expr_free(e);
    return 0;
}

static int value_of(binder *b, const script_arg *a, script_value *out) { /* Exec. Strings of words and strings are not evaluated. */
    if(a->kind == SCRIPT_ARG_EXPR) {
        if(!b->ctx->in) {
            report(b, SCRIPT_DIAG_ERROR, a, "expressions are not allowed here");
            return -1;
        }
        if(script_interp_eval(b->ctx->in, a->expr, out)) {
            b->errors++;
            return -1;
        }
        if(out->type == SCRIPT_VALUE_LIST || out->type == SCRIPT_VALUE_RECORD) {
            report(b, SCRIPT_DIAG_ERROR, a, out->type == SCRIPT_VALUE_LIST ? "a list can not be a command argument, use an element, e.g. l[1]" : "a record can not be a command argument, use a field, e.g. r.name");
            script_value_free(out);
            return -1;
        }
        return 0;
    }
    *out = script_value_string(a->text);
    return 0;
}

static char *string_of(binder *b, const script_arg *a) {
    if(b->ctx->check) {
        return strdup(a->text);
    }
    script_value val;
    if(value_of(b, a, &val)) {
        return NULL;
    }
    char *s = script_value_to_string(&val);
    script_value_free(&val);
    return s;
}

static int resolve_quantity(binder *b, script_argval *v) {
    const script_arg *a = v->src;
    script_quantity q;
    if(a->kind == SCRIPT_ARG_EXPR) {
        if(b->ctx->check) {
            return 0;
        }
        script_value val;
        char err[SCRIPT_ERR_LEN];
        if(value_of(b, a, &val)) {
            return -1;
        }
        int r = script_value_to_quantity(&val, &q, err);
        script_value_free(&val);
        if(r) {
            report(b, SCRIPT_DIAG_ERROR, a, "%s: %s", value_name(v), err);
            return -1;
        }
    } else {
        int bw;
        if(v->def->type == SCRIPT_ARGT_BOOL && bool_word(a->text, &bw)) {
            v->i = bw;
            return 0;
        }
        int r = script_quantity_parse(a->text, &q);
        if(r != 0 && a->kind == SCRIPT_ARG_STRING && b->ctx->check) {
            return 0; /* E.g. a string with variables, see eval */
        }
        if(r != 0) { /* "t", "E*2" or "thickness" (looks like 2.0 thickness) */
            if(b->ctx->check) {
                int e = check_names(b, v, a->text, strlen(a->text));
                if(e == -2) {
                    return -1;
                }
                if(e == 0) {
                    return 0;
                }
            } else if(b->ctx->in) {
                script_value val;
                char err[SCRIPT_ERR_LEN];
                if(script_interp_eval_word(b->ctx->in, a->text, &val, err) == 0) {
                    int e = script_value_to_quantity(&val, &q, err);
                    script_value_free(&val);
                    if(e == 0) {
                        r = 0;
                    }
                }
                if(r && r == -1) {
                    report(b, SCRIPT_DIAG_ERROR, a, "%s: \"%s\" is not valid (%s)", value_name(v), a->text, err);
                    return -1;
                }
            }
        }
        if(r != 0) {
            report(b, SCRIPT_DIAG_ERROR, a, "%s: \"%s\" is not valid (%s)", value_name(v), a->text, r == -1 ? "not a number or an expression" : script_quantity_parse_error_string(r));
            return -1;
        }
    }
    if(check_dim(b, v, q)) {
        return -1;
    }
    v->q = q;
    switch(v->def->type) {
        case SCRIPT_ARGT_INT:
            v->i = (int)q.value;
            break;
        case SCRIPT_ARGT_BOOL:
            v->i = (q.value != 0.0);
            break;
        case SCRIPT_ARGT_SIZE:
            v->z = (size_t)q.value;
            break;
        case SCRIPT_ARGT_QUANTITY:
            if(!b->ctx->check && v->def->unit != '*' && v->def->unit != 'r' && v->def->unit != 'k' && jabs_unit_sanity_check(q.value, v->def->unit) < 0) {
                report(b, SCRIPT_DIAG_ERROR, a, "%s: value \"%s\" is rejected", value_name(v), a->text);
                return -1;
            }
            break;
        default:
            break;
    }
    return 0;
}

static int resolve_detector(binder *b, script_argval *v) {
    const script_arg *a = v->src;
    if(b->ctx->check) {
        return 0;
    }
    const simulation *sim = b->ctx->sim;
    if(!sim || sim->n_det == 0) {
        report(b, SCRIPT_DIAG_ERROR, a, "no detectors");
        return -1;
    }
    char *name = NULL;
    double d = 0.0;
    int number = 0;
    if(a->kind == SCRIPT_ARG_EXPR) {
        script_value val;
        if(value_of(b, a, &val)) {
            return -1;
        }
        if(val.type == SCRIPT_VALUE_NUMBER) {
            d = script_value_num(&val);
            number = 1;
        } else {
            name = script_value_to_string(&val);
        }
        script_value_free(&val);
    } else if(a->kind == SCRIPT_ARG_WORD && strcmp(a->text, "first") == 0) {
        v->z = 0;
        return 0;
    } else if(a->kind == SCRIPT_ARG_WORD && strcmp(a->text, "last") == 0) {
        v->z = sim->n_det - 1;
        return 0;
    } else if(a->kind == SCRIPT_ARG_WORD && all_digits(a->text, strlen(a->text))) {
        d = strtod(a->text, NULL);
        number = 1;
    } else {
        name = strdup(a->text);
    }
    if(number) {
        if(d != floor(d) || d < 1.0 || d > (double)sim->n_det) {
            report(b, SCRIPT_DIAG_ERROR, a, "detector number %g is not valid (there %s %zu detector%s)", d, sim->n_det == 1 ? "is" : "are", sim->n_det, sim->n_det == 1 ? "" : "s");
            return -1;
        }
        v->z = (size_t)d - 1;
        return 0;
    }
    for(size_t i = 0; i < sim->n_det; i++) {
        if(sim->det[i]->name && strcmp(sim->det[i]->name, name) == 0) {
            v->z = i;
            free(name);
            return 0;
        }
    }
    report(b, SCRIPT_DIAG_ERROR, a, "no detector named \"%s\"", name);
    free(name);
    return -1;
}

static int resolve_range(binder *b, script_argval *v) {
    const script_arg *a = v->src;
    const char *colon;
    if(!range_shape(a->text, &colon)) {
        report(b, SCRIPT_DIAG_ERROR, a, "\"%s\" is not a valid range, e.g. [100:200]", a->text);
        return -1;
    }
    const char *part[2] = {a->text + 1, colon + 1};
    size_t part_len[2] = {(size_t)(colon - a->text - 1), strlen(colon + 1) - 1};
    size_t val[2] = {0, 0};
    for(int i = 0; i < 2; i++) { /* Parts can be expressions, e.g. [lo:lo+100] */
        if(all_digits(part[i], part_len[i])) {
            val[i] = strtoull(part[i], NULL, 10);
            continue;
        }
        if(b->ctx->check) {
            int e = check_names(b, v, part[i], part_len[i]);
            if(e == -1) {
                report(b, SCRIPT_DIAG_ERROR, a, "\"%s\" is not a valid range, e.g. [100:200]", a->text);
            }
            if(e) {
                return -1;
            }
            continue;
        }
        char *expr = malloc(part_len[i] + 1);
        memcpy(expr, part[i], part_len[i]);
        expr[part_len[i]] = '\0';
        script_value val_i;
        char err[SCRIPT_ERR_LEN];
        double d = -1.0;
        int r = b->ctx->in ? script_interp_eval_word(b->ctx->in, expr, &val_i, err) : -1;
        if(!b->ctx->in) {
            snprintf(err, sizeof(err), "not a channel number");
        }
        free(expr);
        if(r == 0) {
            r = script_value_to_number(&val_i, &d, err);
            script_value_free(&val_i);
            if(r == 0 && (d < 0.0 || d != floor(d))) {
                snprintf(err, sizeof(err), "channel should be a non-negative integer");
                r = -1;
            }
        }
        if(r) {
            report(b, SCRIPT_DIAG_ERROR, a, "range \"%s\": %s", a->text, err);
            return -1;
        }
        val[i] = (size_t)d;
    }
    if(!b->ctx->check && val[0] > val[1]) {
        report(b, SCRIPT_DIAG_ERROR, a, "range %s is not valid, because %zu > %zu", a->text, val[0], val[1]);
        return -1;
    }
    v->z = val[0];
    v->z_high = val[1];
    return 0;
}

static int resolve(binder *b, script_argval *v) {
    const script_arg *a = v->src;
    if(v->type == SCRIPT_ARGT_KEY) {
        return 0;
    }
    const script_argdef *d = v->def;
    set_role(b, a, d->type == SCRIPT_ARGT_KEYWORD ? SCRIPT_ROLE_KEYWORD : SCRIPT_ROLE_VALUE);
    const jibal_option *o;
    switch(d->type) {
        case SCRIPT_ARGT_QUANTITY:
        case SCRIPT_ARGT_NUMBER:
        case SCRIPT_ARGT_INT:
        case SCRIPT_ARGT_SIZE:
        case SCRIPT_ARGT_BOOL:
            return resolve_quantity(b, v);
        case SCRIPT_ARGT_FILE:
            if(is_word(a)) { /* File names are quoted or expressions in parentheses */
                if(is_identifier(a->text)) {
                    report(b, SCRIPT_DIAG_ERROR, a, "%s: bare word \"%s\", use \"%s\" for a file or (%s) for a variable", value_name(v), a->text, a->text, a->text);
                } else {
                    report(b, SCRIPT_DIAG_ERROR, a, "%s: file name must be quoted, \"%s\"", value_name(v), a->text);
                }
                return -1;
            }
            v->str = string_of(b, a);
            return v->str ? 0 : -1;
        case SCRIPT_ARGT_STRING:
            if(b->ctx->check && b->ctx->names && is_word(a) && is_identifier(a->text) && script_names_known(b->ctx->in, b->ctx->names, a->text)) {
                report(b, SCRIPT_DIAG_NOTE, a, "\"%s\" is taken literally, use (%s) for the variable", a->text, a->text);
            }
            v->str = string_of(b, a);
            return v->str ? 0 : -1;
        case SCRIPT_ARGT_REST:
            v->str = string_of(b, a);
            return v->str ? 0 : -1;
        case SCRIPT_ARGT_KEYWORD:
            v->str = strdup(d->name);
            return 0;
        case SCRIPT_ARGT_OPTION: {
            if(b->ctx->check && a->kind == SCRIPT_ARG_EXPR) {
                return 0;
            }
            char *s = string_of(b, a);
            if(!s) {
                return -1;
            }
            int n = find_option(d->options, d->flags & SCRIPT_ARG_PREFIX, s, &o);
            if(n != 1) {
                char *valid = list_options(d->options);
                char *wrapped = script_list_wrap(valid);
                report(b, SCRIPT_DIAG_ERROR, a, "%s: \"%s\" is %s. Valid:%s", value_name(v), s, n ? "ambiguous" : "not valid", wrapped);
                free(valid);
                free(wrapped);
                free(s);
                return -1;
            }
            free(s);
            v->i = o->val;
            v->str = strdup(o->s);
            return 0;
        }
        case SCRIPT_ARGT_DETECTOR:
            return resolve_detector(b, v);
        case SCRIPT_ARGT_RANGE:
            return resolve_range(b, v);
        case SCRIPT_ARGT_ELEMENT:
        case SCRIPT_ARGT_ISOTOPE:
        case SCRIPT_ARGT_MATERIAL: {
            if(b->ctx->check && a->kind == SCRIPT_ARG_EXPR) {
                return 0;
            }
            char *s = string_of(b, a);
            if(!s) {
                return -1;
            }
            int ok;
            if(d->type == SCRIPT_ARGT_ELEMENT) {
                const jibal_element *e = jibal_element_find(b->ctx->jibal->elements, s);
                ok = (e != NULL);
                v->i = e ? e->Z : 0;
            } else if(d->type == SCRIPT_ARGT_ISOTOPE) {
                v->isotope = jibal_isotope_find(b->ctx->jibal->isotopes, s, 0, 0);
                ok = (v->isotope != NULL);
            } else {
                v->material = b->ctx->check ? NULL : material_create(b, s);
                ok = b->ctx->check ? material_ok(b, s) : (v->material != NULL);
            }
            if(!ok) {
                report(b, SCRIPT_DIAG_ERROR, a, "\"%s\" is not a valid %s%s", s, def_name(d), d->type == SCRIPT_ARGT_ISOTOPE ? " (e.g. 28Si)" : "");
                free(s);
                return -1;
            }
            v->str = s;
            return 0;
        }
        default:
            break;
    }
    return 0;
}

static int resolve_all(binder *b) {
    for(size_t i = 0; i < b->n_v; i++) {
        if(resolve(b, &b->v[i])) {
            return -1;
        }
    }
    return 0;
}

static void binder_take(binder *b, script_args *out) {
    out->v = b->v;
    out->n = b->n_v;
    b->v = NULL;
    b->n_v = b->size_v = 0;
}

int script_args_bind_partial(const script_bind_ctx *ctx, const script_argdef *spec, const script_arg *args, size_t n, size_t *i,
                             int (*stop)(const char *word, void *data), void *stop_data, script_arg_role *roles, char *expected, size_t expected_size, script_args *out) {
    binder b = {.ctx = ctx, .args = args, .n = n, .i = *i, .stop = stop, .stop_data = stop_data, .roles = roles};
    int failed = bind_seq(&b, spec ? spec : no_args) || resolve_all(&b);
    *i = b.i;
    if(expected) {
        snprintf(expected, expected_size, "%s", b.expected);
    }
    binder_take(&b, out);
    return failed ? (b.errors ? b.errors : 1) : 0;
}

int script_args_bind(const script_bind_ctx *ctx, const script_argdef *spec, const script_arg *args, size_t n, script_args *out) {
    binder b = {.ctx = ctx, .args = args, .n = n};
    out->v = NULL;
    out->n = 0;
    if(bind_seq(&b, spec ? spec : no_args) == 0 && resolve_all(&b) == 0 && b.i < n) {
        if(b.expected[0]) {
            report(&b, SCRIPT_DIAG_ERROR, cur(&b), "\"%s\" is not a valid %s", cur(&b)->text, b.expected);
        } else {
            report(&b, SCRIPT_DIAG_ERROR, cur(&b), "unexpected \"%s\"", cur(&b)->text);
        }
    }
    binder_take(&b, out);
    return b.errors;
}

int script_args_bind_text(const script_bind_ctx *ctx, const script_argdef *spec, const char *text, script_args *out) {
    script_diag *diags = NULL;
    script_program *prog = script_parse(text, strlen(text), ctx->filename, &diags);
    out->v = NULL;
    out->n = 0;
    int errors = (int)script_diag_count(diags, SCRIPT_DIAG_ERROR);
    const script_stmt *st = (prog && prog->body && prog->body->n_stmts == 1) ? prog->body->stmts[0] : NULL;
    if(!errors && (!st || st->kind != SCRIPT_STMT_COMMAND)) {
        script_diag_add(&diags, SCRIPT_DIAG_ERROR, ctx->filename, st ? st->loc : (script_loc) {0}, "could not parse \"%s\"", text);
        errors++;
    }
    if(ctx->diags) {
        script_diag_append(ctx->diags, diags);
    } else {
        script_diag_free(diags);
    }
    if(!errors) {
        errors = script_args_bind(ctx, spec, st->args, st->n_args, out);
    }
    script_program_free(prog);
    return errors;
}

/* Usage */

static void usage_seq(char **out, const script_argdef *defs);

static void usage_one(char **out, const script_argdef *d) {
    int optional = d->flags & SCRIPT_ARG_OPTIONAL;
    const char *name = def_name(d);
    switch(d->type) {
        case SCRIPT_ARGT_KEYWORD:
            asprintf_append(out, optional ? "[%s]" : "%s", d->name);
            return;
        case SCRIPT_ARGT_KEYED: {
            const script_keydef *entry = find_entry(d);
            if(entry) {
                char *e = NULL;
                usage_seq(&e, entry->args);
                asprintf_append(out, optional ? "[%s [<%s> <value>] ...]" : "%s [<%s> <value>] ...", e ? e : "", name);
                free(e);
            } else {
                asprintf_append(out, optional ? "[<%s> <value> ...]" : "<%s> <value> ...", name);
            }
            return;
        }
        case SCRIPT_ARGT_ALT:
            for(const script_argdef * const *alt = d->alts; *alt; alt++) {
                char *e = NULL;
                usage_seq(&e, *alt);
                asprintf_append(out, "%s%s", alt == d->alts ? "" : " | ", e ? e : "");
                free(e);
            }
            return;
        case SCRIPT_ARGT_REST:
            asprintf_append(out, "[%s ...]", name);
            return;
        default:
            break;
    }
    if(d->type == SCRIPT_ARGT_OPTION && d->options) {
        char *valid = list_options(d->options);
        for(char *p = valid; (p = strstr(p, ", ")); ) {
            *p = '|';
            memmove(p + 1, p + 2, strlen(p + 2) + 1);
        }
        asprintf_append(out, optional ? "[%s]" : "%s", valid);
        free(valid);
    } else {
        asprintf_append(out, optional ? "[<%s>]" : "<%s>", name);
    }
    if(d->flags & SCRIPT_ARG_REPEAT) {
        asprintf_append(out, " ...");
    }
}

static void usage_seq(char **out, const script_argdef *defs) {
    for(const script_argdef *d = defs; d && d->type != SCRIPT_ARGT_END; d++) {
        if(d != defs) {
            asprintf_append(out, " ");
        }
        usage_one(out, d);
    }
}

char *script_args_usage(const script_argdef *spec) {
    char *out = NULL;
    usage_seq(&out, spec);
    return out ? out : strdup("");
}

typedef struct printed {
    const script_keydef *tables[32];
    size_t n;
} printed;

static int printed_already(printed *p, const script_keydef *keys) {
    for(size_t i = 0; i < p->n; i++) {
        if(p->tables[i] == keys) {
            return 1;
        }
    }
    if(p->n < 32) {
        p->tables[p->n++] = keys;
    }
    return 0;
}

#define KEY_COLUMN_WIDTH 36

static void keys_help(char **out, const script_argdef *defs, int depth, printed *p) {
    for(const script_argdef *d = defs; d && d->type != SCRIPT_ARGT_END && depth < 4; d++) {
        if(d->type == SCRIPT_ARGT_ALT) {
            for(const script_argdef * const *alt = d->alts; *alt; alt++) {
                keys_help(out, *alt, depth, p);
            }
        }
        if(d->type != SCRIPT_ARGT_KEYED || printed_already(p, d->keys)) {
            continue;
        }
        asprintf_append(out, "%*s<%s> is one of:\n", depth * 2, "", def_name(d));
        for(const script_keydef *k = d->keys; k->key || k->args; k++) {
            if(!k->key) {
                continue;
            }
            char *v = script_args_usage(k->args);
            const char *help = k->help ? k->help : "";
            int width = KEY_COLUMN_WIDTH - depth * 2; /* Same help column at every depth */
            int len = (int)(strlen(k->key) + (v[0] ? 1 + strlen(v) : 0));
            if(len <= width || !help[0]) {
                asprintf_append(out, "%*s  %s%s%-*s ", depth * 2, "", k->key, v[0] ? " " : "", width - (int)strlen(k->key) - (v[0] ? 1 : 0), v);
            } else { /* Help on the next line */
                asprintf_append(out, "%*s  %s %s\n  %*s ", depth * 2, "", k->key, v, KEY_COLUMN_WIDTH, "");
            }
            script_help_wrap(out, KEY_COLUMN_WIDTH + 3, KEY_COLUMN_WIDTH + 3, help);
            free(v);
        }
        for(const script_keydef *k = d->keys; k->key || k->args; k++) {
            if(k->args) {
                keys_help(out, k->args, depth + 1, p);
            }
        }
    }
}

void script_help_wrap(char **out, size_t col, size_t indent, const char *text) {
    const size_t width = SCRIPT_HELP_WIDTH;
    const char *c = text;
    while(*c) {
        if(*c == '\n') {
            asprintf_append(out, "\n%*s", (int)indent, "");
            col = indent;
            c++;
            continue;
        }
        if(*c == ' ') {
            c++;
            continue;
        }
        size_t len = strcspn(c, " \n");
        int first = (c == text || c[-1] == '\n');
        if(!first && col + 1 + len > width && col > indent) { /* A word longer than the line is not split */
            asprintf_append(out, "\n%*s", (int)indent, "");
            col = indent;
            first = 1;
        }
        asprintf_append(out, "%s%.*s", first ? "" : " ", (int)len, c);
        col += len + (first ? 0 : 1);
        c += len;
    }
    asprintf_append(out, "\n");
}

static const script_keydef *key_find(const script_argdef *defs, const char *word, size_t len, int depth, int exact, int *n_prefix) {
    const script_keydef *found = NULL;
    for(const script_argdef *d = defs; d && d->type != SCRIPT_ARGT_END && depth < 4; d++) {
        if(d->type == SCRIPT_ARGT_ALT) {
            for(const script_argdef * const *alt = d->alts; *alt && !(exact && found); alt++) {
                const script_keydef *k = key_find(*alt, word, len, depth, exact, n_prefix);
                found = k ? k : found;
            }
        }
        if(d->type != SCRIPT_ARGT_KEYED) {
            continue;
        }
        for(const script_keydef *k = d->keys; k->key || k->args; k++) {
            if(k->key && (exact ? strlen(k->key) == len : strlen(k->key) >= len) && strncmp(k->key, word, len) == 0 && found != k) {
                if(exact) {
                    return k;
                }
                found = k;
                (*n_prefix)++;
            }
            if(k->args) {
                const script_keydef *sub = key_find(k->args, word, len, depth + 1, exact, n_prefix);
                if(sub && exact) {
                    return sub;
                }
                found = sub ? sub : found;
            }
        }
    }
    return found;
}

const script_keydef *script_args_key_find(const script_argdef *spec, const char *word, size_t len) {
    int n = 0;
    const script_keydef *k = key_find(spec, word, len, 0, 1, &n);
    if(k) {
        return k;
    }
    k = key_find(spec, word, len, 0, 0, &n);
    return n == 1 ? k : NULL; /* A unique abbreviation */
}

void script_args_keys_help(char **out, const script_argdef *spec) {
    printed p = {.n = 0};
    keys_help(out, spec, 0, &p);
}
