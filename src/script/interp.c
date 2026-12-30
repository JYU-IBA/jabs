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
#include "interp.h"
#include "parser.h"

#define VAR_BUCKETS 64
#define EVAL_DEPTH_MAX 1000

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
    struct func_entry *next;
} func_entry;

typedef struct user_func { /* name(params) = body */
    char *name;
    char **params;
    size_t n_params;
    script_expr *body; /* Copy, programs may be freed */
    char *filename; /* Where it was defined, for errors */
    char *text; /* Definition as written */
    struct user_func *next;
} user_func;

typedef struct call_frame {
    const user_func *f;
    const script_value *args;
} call_frame;

struct script_interp {
    script_host host;
    var_entry *vars[VAR_BUCKETS];
    func_entry *funcs;
    user_func *ufuncs;
    const call_frame *frame; /* Innermost call of a user function */
    unsigned long ns_reads; /* Namespace values (or variables computed from them) read */
    const script_program *prog; /* Currently running */
    const script_stmt *stmt; /* Currently running */
    int depth; /* Nested programs */
    int max_depth;
    int loop_depth;
    int eval_depth;
    const script_stmt *top_stmt; /* Being executed at depth 1 */
    char *top_filename;
    int error_line; /* First error, as a line of the top level program */
    char *capture; /* If set, the first error goes here and nothing is reported */
};

static char *str_dup(const char *s) {
    size_t l = strlen(s);
    char *out = malloc(l + 1);
    memcpy(out, s, l + 1);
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

static void vreport(script_interp *in, script_diag_severity sev, script_loc loc, const char *fmt, va_list ap) {
    char msg[1024];
    vsnprintf(msg, sizeof(msg), fmt, ap);

    script_diag *d = NULL;
    const char *filename = in->frame ? in->frame->f->filename : (in->prog ? in->prog->filename : NULL);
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

/* Variables */

static unsigned hash_name(const char *s) {
    unsigned h = 5381;
    while(*s) {
        h = h * 33u + (unsigned char)*s++;
    }
    return h % VAR_BUCKETS;
}

static var_entry *var_find(const script_interp *in, const char *name) {
    for(var_entry *v = in->vars[hash_name(name)]; v; v = v->next) {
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
    for(const char *c = name; *c; c++) {
        if(!script_is_ident_char(*c)) {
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
    v->next = in->vars[h];
    in->vars[h] = v;
    return 0;
}

int script_interp_var_unset(script_interp *in, const char *name) {
    var_entry **pv = &in->vars[hash_name(name)];
    while(*pv) {
        if(strcmp((*pv)->name, name) == 0) {
            var_entry *v = *pv;
            *pv = v->next;
            free(v->name);
            script_value_free(&v->value);
            free(v);
            return 0;
        }
        pv = &(*pv)->next;
    }
    return -1;
}

static void user_func_free(user_func *f) {
    free(f->name);
    for(size_t i = 0; i < f->n_params; i++) {
        free(f->params[i]);
    }
    free(f->params);
    script_expr_free(f->body);
    free(f->filename);
    free(f->text);
    free(f);
}

static user_func *user_func_find(const script_interp *in, const char *name) {
    for(user_func *f = in->ufuncs; f; f = f->next) {
        if(strcmp(f->name, name) == 0) {
            return f;
        }
    }
    return NULL;
}

static const user_func *user_func_find_const(const script_interp *in, const char *name) {
    return user_func_find(in, name);
}

int script_interp_function_unset(script_interp *in, const char *name) {
    for(user_func **pf = &in->ufuncs; *pf; pf = &(*pf)->next) {
        if(strcmp((*pf)->name, name) == 0) {
            user_func *f = *pf;
            *pf = f->next;
            user_func_free(f);
            return 0;
        }
    }
    return -1;
}

size_t script_interp_function_list(const script_interp *in, const char ***texts) {
    size_t n = 0;
    for(const user_func *f = in->ufuncs; f; f = f->next) {
        n++;
    }
    *texts = calloc(n ? n : 1, sizeof(char *));
    size_t i = n;
    for(const user_func *f = in->ufuncs; f; f = f->next) { /* In the order of definition */
        (*texts)[--i] = f->text;
    }
    return n;
}

void script_interp_vars_clear(script_interp *in) {
    while(in->ufuncs) {
        user_func *next = in->ufuncs->next;
        user_func_free(in->ufuncs);
        in->ufuncs = next;
    }
    for(int i = 0; i < VAR_BUCKETS; i++) {
        var_entry *v = in->vars[i];
        while(v) {
            var_entry *next = v->next;
            free(v->name);
            script_value_free(&v->value);
            free(v);
            v = next;
        }
        in->vars[i] = NULL;
    }
}

static int cmp_str_ptr(const void *a, const void *b) {
    return strcmp(*(const char *const *)a, *(const char *const *)b);
}

size_t script_interp_var_names(const script_interp *in, const char ***names) {
    size_t n = 0;
    for(int i = 0; i < VAR_BUCKETS; i++) {
        for(var_entry *v = in->vars[i]; v; v = v->next) {
            n++;
        }
    }
    *names = malloc(sizeof(char *) * (n ? n : 1));
    size_t j = 0;
    for(int i = 0; i < VAR_BUCKETS; i++) {
        for(var_entry *v = in->vars[i]; v; v = v->next) {
            (*names)[j++] = v->name;
        }
    }
    qsort(*names, n, sizeof(char *), cmp_str_ptr);
    return n;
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

static int fn_minmax(const script_value *a, size_t n, script_value *out, char *err, int is_max) {
    script_quantity best;
    if(script_value_to_quantity(&a[0], &best, err)) {
        return -1;
    }
    for(size_t i = 1; i < n; i++) {
        script_quantity q;
        if(script_value_to_quantity(&a[i], &q, err)) {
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
    *out = script_value_dimensionless(script_interp_var_get(in, a[0].str) != NULL);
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
        if(*p != '%') {
            const char *q = strchr(p, '%');
            size_t l = q ? (size_t)(q - p) : strlen(p);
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

typedef struct {
    const char *name;
    int n_min, n_max;
    script_builtin_fn fn;
    const char *usage, *help;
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
    {"min", 1, -1, fn_min, "min(a, b, ...)", "Smallest of the values (same dimension)"},
    {"max", 1, -1, fn_max, "max(a, b, ...)", "Largest of the values (same dimension)"},
    {"strlen", 1, 1, fn_strlen, "strlen(s)", "Length of a string"},
    {"substr", 3, 3, fn_substr, "substr(s, i, j)", "Characters i to j of a string, the first character is 1 (same as s[i:j])"},
    {"strstrt", 2, 2, fn_strstrt, "strstrt(s, t)", "Position of string t in s (first character is 1), 0 if not found"},
    {"words", 1, 1, fn_words, "words(s)", "Number of words (separated by spaces) in a string"},
    {"word", 2, 2, fn_word, "word(s, i)", "Word i of a string, the first word is 1"},
    {"trim", 1, 1, fn_trim, "trim(s)", "String without leading and trailing spaces"},
    {"sprintf", 1, -1, fn_sprintf, "sprintf(format, ...)", "Formatted string, C style (e.g. sprintf(\"theta_%g.csv\", th))"},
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
    {"result", 1, 2, NULL, "result(expression [, \"unit\"])", "Value of the expression with its uncertainty from the last fit, same as pm(expression, err(expression) [, \"unit\"])"},
    {NULL, 0, 0, NULL, NULL, NULL}
};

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
    for(const user_func *f = in->ufuncs; f; f = f->next) {
        n++;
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
    for(const user_func *f = in->ufuncs; f; f = f->next) {
        info[i++] = (script_function_info) {.name = f->name, .usage = f->text, .help = "User function", .user = 1};
    }
    qsort(info, n, sizeof(script_function_info), cmp_function_info);
    *out = info;
    return n;
}

int script_interp_register_function(script_interp *in, const char *name, int n_min, int n_max, script_builtin_fn fn, const char *usage, const char *help) {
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
    f->next = in->funcs;
    in->funcs = f;
    return 0;
}

/* Interpreter */

script_interp *script_interp_new(const script_host *host) {
    script_interp *in = calloc(1, sizeof(script_interp));
    if(host) {
        in->host = *host;
    }
    in->max_depth = SCRIPT_INTERP_DEPTH_MAX_DEFAULT;
    return in;
}

void script_interp_free(script_interp *in) {
    if(!in) {
        return;
    }
    script_interp_vars_clear(in);
    free(in->top_filename);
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

const script_program *script_interp_current_program(const script_interp *in) {
    return in->prog;
}

const script_stmt *script_interp_current_statement(const script_interp *in) {
    return in->stmt;
}

int script_interp_depth(const script_interp *in) {
    return in->depth;
}

int script_interp_error_line(const script_interp *in) {
    return in->error_line;
}

int script_interp_max_depth(const script_interp *in) {
    return in->max_depth;
}

static int is_ns_root(script_interp *in, const char *name) {
    return in->host.ns_is_root && in->host.ns_is_root(in->host.ctx, name);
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
            if(eval(in, pending[n_pending - 1 - k]->b, &path[i].index[k])) {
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

static int eval_index(script_interp *in, const script_expr *e, script_value *out) {
    const script_expr *root = path_root(e);
    if(root && root->kind == SCRIPT_EXPR_VAR && !script_interp_var_get(in, root->name) && is_ns_root(in, root->name)) {
        return eval_ns(in, e, out);
    }
    /* Substring */
    script_value base;
    if(eval(in, e->a, &base)) {
        return -1;
    }
    if(base.type != SCRIPT_VALUE_STRING) {
        script_interp_error(in, e->loc, "only strings can be indexed (got %s)", script_value_type_name(&base));
        script_value_free(&base);
        return -1;
    }
    long len = (long)strlen(base.str);
    long i = 1, j = len;
    char err[SCRIPT_ERR_LEN];
    script_value v;
    if(e->b) {
        if(eval(in, e->b, &v)) {
            script_value_free(&base);
            return -1;
        }
        int r = arg_int(&v, &i, err);
        script_value_free(&v);
        if(r) {
            script_interp_error(in, e->b->loc, "%s", err);
            script_value_free(&base);
            return -1;
        }
    }
    if(!e->is_range) {
        j = i;
    } else if(e->c) {
        if(eval(in, e->c, &v)) {
            script_value_free(&base);
            return -1;
        }
        int r = arg_int(&v, &j, err);
        script_value_free(&v);
        if(r) {
            script_interp_error(in, e->c->loc, "%s", err);
            script_value_free(&base);
            return -1;
        }
    }
    *out = script_value_string_take(substring(base.str, i, j));
    script_value_free(&base);
    return 0;
}

static const user_func *user_func_find_const(const script_interp *in, const char *name);

static const char *constant_from_ns(const script_interp *in, const script_expr *e, const user_func *f, int depth) { /* Variable in e computed from namespace values, also in called functions (f: params of e) */
    if(!e || depth > 32) {
        return NULL;
    }
    if(e->kind == SCRIPT_EXPR_VAR) {
        for(size_t i = 0; f && i < f->n_params; i++) {
            if(strcmp(f->params[i], e->name) == 0) {
                return NULL;
            }
        }
        const var_entry *v = var_find(in, e->name);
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
    const user_func *called = e->kind == SCRIPT_EXPR_CALL ? user_func_find_const(in, e->name) : NULL;
    return called ? constant_from_ns(in, called->body, called, depth + 1) : NULL;
}

static int eval_uncertainty(script_interp *in, const script_expr *e, script_value *out) { /* err(expr): expr is evaluated by the host, many times */
    if(e->n_args != 1) {
        script_interp_error(in, e->loc, "function err takes 1 argument, %zu given", e->n_args);
        return -1;
    }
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
    if(in->host.uncertainty(in->host.ctx, in, e->args[0], out, err)) {
        if(err[0]) {
            script_interp_error(in, e->loc, "err: %s", err);
        }
        return -1;
    }
    return 0;
}

static int is_builtin_function(const script_interp *in, const char *name) {
    if(strcmp(name, "err") == 0 || strcmp(name, "result") == 0) {
        return 1;
    }
    for(const func_entry *f = in->funcs; f; f = f->next) {
        if(strcmp(f->name, name) == 0) {
            return 1;
        }
    }
    for(const builtin_def *b = builtins; b->name; b++) {
        if(strcmp(b->name, name) == 0) {
            return 1;
        }
    }
    return 0;
}

static int eval_result(script_interp *in, const script_expr *e, script_value *out) { /* result(expr[, unit]) = pm(expr, err(expr)[, unit]) */
    *out = script_value_none();
    if(e->n_args < 1 || e->n_args > 2) {
        script_interp_error(in, e->loc, "wrong number of arguments (%zu) for function result", e->n_args);
        return -1;
    }
    script_value x, dx, unit = script_value_none();
    if(eval(in, e->args[0], &x)) {
        return -1;
    }
    script_expr err_call = *e; /* err() of the same expression */
    err_call.n_args = 1;
    if(eval_uncertainty(in, &err_call, &dx)) {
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

static int eval_user_call(script_interp *in, const script_expr *e, const user_func *f, script_value *out) {
    if(e->n_args != f->n_params) {
        script_interp_error(in, e->loc, "function %s takes %zu argument%s, %zu given", f->name, f->n_params, f->n_params == 1 ? "" : "s", e->n_args);
        return -1;
    }
    script_value *args = calloc(f->n_params ? f->n_params : 1, sizeof(script_value));
    int r = 0;
    for(size_t i = 0; i < e->n_args && !r; i++) {
        r = eval(in, e->args[i], &args[i]);
    }
    if(!r) {
        call_frame frame = {.f = f, .args = args};
        const call_frame *outer = in->frame;
        in->frame = &frame;
        r = eval(in, f->body, out);
        in->frame = outer;
        if(r && !outer) { /* Once, at the outermost call */
            script_diag *d = NULL;
            script_diag_add(&d, SCRIPT_DIAG_NOTE, in->prog ? in->prog->filename : NULL, e->loc, "in function %s called here", f->name);
            script_interp_report(in, d);
        }
    }
    for(size_t i = 0; i < f->n_params; i++) {
        script_value_free(&args[i]);
    }
    free(args);
    return r;
}

static int eval_call(script_interp *in, const script_expr *e, script_value *out) {
    if(strcmp(e->name, "err") == 0) {
        return eval_uncertainty(in, e, out);
    }
    if(strcmp(e->name, "result") == 0) {
        return eval_result(in, e, out);
    }
    const user_func *uf = user_func_find(in, e->name);
    if(uf) {
        return eval_user_call(in, e, uf, out);
    }
    script_builtin_fn fn = NULL;
    int n_min = 0, n_max = 0;
    for(func_entry *f = in->funcs; f; f = f->next) {
        if(strcmp(f->name, e->name) == 0) {
            fn = f->fn;
            n_min = f->n_min;
            n_max = f->n_max;
            break;
        }
    }
    if(!fn) {
        for(const builtin_def *b = builtins; b->name; b++) {
            if(strcmp(b->name, e->name) == 0) {
                fn = b->fn;
                n_min = b->n_min;
                n_max = b->n_max;
                break;
            }
        }
    }
    if(!fn) {
        script_interp_error(in, e->loc, "unknown function \"%s\"", e->name);
        return -1;
    }
    if((int)e->n_args < n_min || (n_max >= 0 && (int)e->n_args > n_max)) {
        if(n_min == n_max) {
            script_interp_error(in, e->loc, "function %s takes %i argument%s, %zu given", e->name, n_min, n_min == 1 ? "" : "s", e->n_args);
        } else {
            script_interp_error(in, e->loc, "wrong number of arguments (%zu) for function %s", e->n_args, e->name);
        }
        return -1;
    }
    script_value *args = calloc(e->n_args ? e->n_args : 1, sizeof(script_value));
    int r = 0;
    for(size_t i = 0; i < e->n_args; i++) {
        if(eval(in, e->args[i], &args[i])) {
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
            const script_value *v = NULL;
            for(size_t i = 0; in->frame && i < in->frame->f->n_params; i++) { /* Parameters hide variables */
                if(strcmp(in->frame->f->params[i], e->name) == 0) {
                    v = &in->frame->args[i];
                    break;
                }
            }
            if(!v) {
                const var_entry *ve = var_find(in, e->name);
                if(ve) {
                    v = &ve->value;
                    in->ns_reads += ve->from_ns;
                }
            }
            if(v) {
                *out = script_value_copy(v);
            } else if(is_ns_root(in, e->name)) {
                r = eval_ns(in, e, out);
            } else if(strcmp(e->name, "pi") == 0) {
                *out = script_value_dimensionless(3.14159265358979323846);
            } else if(strcmp(e->name, "true") == 0) {
                *out = script_value_dimensionless(1.0);
            } else if(strcmp(e->name, "false") == 0) {
                *out = script_value_dimensionless(0.0);
            } else {
                script_interp_error(in, e->loc, "undefined variable \"%s\"", e->name);
                r = -1;
            }
            break;
        }
        case SCRIPT_EXPR_MEMBER: {
            const script_expr *root = path_root(e);
            if(!root || root->kind != SCRIPT_EXPR_VAR || script_interp_var_get(in, root->name) || !is_ns_root(in, root->name)) {
                script_interp_error(in, e->loc, "\"%s\" is not a namespace", (root && root->kind == SCRIPT_EXPR_VAR) ? root->name : "expression");
                r = -1;
            } else {
                r = eval_ns(in, e, out);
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
    script_expr *e = script_parse_expression(expr, 0, strlen(expr), 1, 1, filename, &diags);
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
    script_expr *e = script_parse_expression(text, 0, strlen(text), 1, 1, NULL, &diags);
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

static script_exec_status exec(script_interp *in, const script_stmt *s);

static script_exec_status exec_assign(script_interp *in, const script_stmt *s) {
    script_value v;
    unsigned long ns_reads = in->ns_reads;
    if(eval(in, s->value, &v)) {
        return SCRIPT_EXEC_ERROR;
    }
    int from_ns = (in->ns_reads != ns_reads);
    const script_expr *t = s->target;
    script_exec_status st = SCRIPT_EXEC_OK;
    if(t->kind == SCRIPT_EXPR_VAR) {
        if(is_ns_root(in, t->name)) {
            script_interp_error(in, t->loc, "\"%s\" is a reserved name (namespace) and can not be assigned to", t->name);
            st = SCRIPT_EXEC_ERROR;
        } else if(script_interp_var_set(in, t->name, &v)) {
            script_interp_error(in, t->loc, "invalid variable name \"%s\"", t->name);
            st = SCRIPT_EXEC_ERROR;
        } else {
            var_find(in, t->name)->from_ns = from_ns;
        }
    } else {
        const script_expr *root = path_root(t);
        if(!root || root->kind != SCRIPT_EXPR_VAR || !is_ns_root(in, root->name) || !in->host.ns_set) {
            script_interp_error(in, t->loc, "can not assign to this (only variables and namespace members can be assigned to)");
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
    script_value_free(&v);
    return st;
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
        if(!script_dim_is_none(qs.dim)) {
            script_interp_error(in, s->loc, "loop over quantities with units needs an explicit step, e.g. [E = 1MeV:2MeV:100keV]");
            return SCRIPT_EXEC_ERROR;
        }
    }
    if(!script_dim_equal(qs.dim, qe.dim) || !script_dim_equal(qs.dim, qstep.dim)) {
        script_interp_error(in, s->loc, "loop start, end and step must have the same dimension");
        return SCRIPT_EXEC_ERROR;
    }
    if(qstep.value == 0.0 || !isfinite(qstep.value) || !isfinite(qs.value) || !isfinite(qe.value)) {
        script_interp_error(in, s->loc, "invalid loop range or step");
        return SCRIPT_EXEC_ERROR;
    }
    double n_iter_d = floor((qe.value - qs.value) / qstep.value * (1.0 + 1e-12) + 1e-9) + 1.0;
    if(n_iter_d > 1e9) {
        script_interp_error(in, s->loc, "too many loop iterations");
        return SCRIPT_EXEC_ERROR;
    }
    long n_iter = n_iter_d > 0 ? (long)n_iter_d : 0;
    for(long i = 0; i < n_iter; i++) {
        if(aborted(in, s)) {
            return SCRIPT_EXEC_ERROR;
        }
        script_value v = script_value_number(qs.value + (double)i * qstep.value, qs.dim);
        script_interp_var_set(in, s->var, &v);
        int stop;
        script_exec_status st = exec_loop_body(in, s->body, &stop);
        if(stop) {
            return st;
        }
    }
    return SCRIPT_EXEC_OK;
}

static script_exec_status exec_for_in(script_interp *in, const script_stmt *s) {
    script_value lv;
    if(eval(in, s->list, &lv)) {
        return SCRIPT_EXEC_ERROR;
    }
    char *str = script_value_to_string(&lv);
    script_value_free(&lv);
    char **words;
    size_t n = split_words(str, &words);
    free(str);
    script_exec_status result = SCRIPT_EXEC_OK;
    for(size_t i = 0; i < n; i++) {
        if(aborted(in, s)) {
            result = SCRIPT_EXEC_ERROR;
            break;
        }
        script_value v = script_value_string(words[i]);
        script_interp_var_set(in, s->var, &v);
        script_value_free(&v);
        int stop;
        script_exec_status st = exec_loop_body(in, s->body, &stop);
        if(stop) {
            result = st;
            break;
        }
    }
    free_words(words, n);
    return result;
}

static script_exec_status exec_print(script_interp *in, const script_stmt *s) {
    strbuf b = {0};
    sb_append(&b, "", 0);
    for(size_t i = 0; i < s->n_exprs; i++) {
        script_value v;
        if(eval(in, s->exprs[i], &v)) {
            free(b.s);
            return SCRIPT_EXEC_ERROR;
        }
        char *str = script_value_to_string(&v);
        script_value_free(&v);
        if(i) {
            sb_append(&b, " ", 1);
        }
        sb_append(&b, str, strlen(str));
        free(str);
    }
    sb_append(&b, "\n", 1);
    if(in->host.output) {
        in->host.output(in->host.ctx, b.s);
    } else {
        fputs(b.s, stdout);
    }
    free(b.s);
    return SCRIPT_EXEC_OK;
}

static script_exec_status exec_function_definition(script_interp *in, const script_stmt *s) {
    if(is_builtin_function(in, s->var)) {
        script_interp_error(in, s->loc, "\"%s\" is a built-in function", s->var);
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
    if(in->prog && in->prog->text && s->loc.pos + s->loc.len <= in->prog->len) {
        f->text = malloc(s->loc.len + 1);
        memcpy(f->text, in->prog->text + s->loc.pos, s->loc.len);
        f->text[s->loc.len] = '\0';
    } else {
        f->text = str_dup(s->var);
    }
    f->next = in->ufuncs;
    in->ufuncs = f;
    return SCRIPT_EXEC_OK;
}

static script_exec_status exec(script_interp *in, const script_stmt *s) {
    if(!s) {
        return SCRIPT_EXEC_OK;
    }
    if(s->kind != SCRIPT_STMT_BLOCK) {
        in->stmt = s;
        if(in->depth == 1) {
            in->top_stmt = s;
        }
        if(in->host.on_statement) {
            in->host.on_statement(in->host.ctx, in, s);
        }
        if(aborted(in, s)) {
            return SCRIPT_EXEC_ERROR;
        }
    }
    switch(s->kind) {
        case SCRIPT_STMT_BLOCK:
            for(size_t i = 0; i < s->n_stmts; i++) {
                script_exec_status st = exec(in, s->stmts[i]);
                if(st != SCRIPT_EXEC_OK) {
                    return st;
                }
            }
            return SCRIPT_EXEC_OK;
        case SCRIPT_STMT_COMMAND:
            if(!in->host.command) {
                script_interp_error(in, s->loc, "commands are not available");
                return SCRIPT_EXEC_ERROR;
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
            script_value v;
            if(eval(in, s->value, &v)) {
                return SCRIPT_EXEC_ERROR;
            }
            char *str = script_value_to_string(&v);
            script_value_free(&v);
            char name[64];
            snprintf(name, sizeof(name), "eval at line %i", s->loc.line);
            script_exec_status st = script_interp_run_string(in, str, strlen(str), name);
            free(str);
            return st;
        }
        case SCRIPT_STMT_UNDEFINE:
            for(size_t i = 0; i < s->n_names; i++) {
                script_interp_var_unset(in, s->names[i]);
                script_interp_function_unset(in, s->names[i]);
            }
            return SCRIPT_EXEC_OK;
        case SCRIPT_STMT_FUNCTION:
            return exec_function_definition(in, s);
        case SCRIPT_STMT_BREAK:
        case SCRIPT_STMT_CONTINUE:
            if(in->loop_depth == 0) {
                script_interp_error(in, s->loc, "\"%s\" outside of a loop", script_stmt_kind_name(s->kind));
                return SCRIPT_EXEC_ERROR;
            }
            return s->kind == SCRIPT_STMT_BREAK ? SCRIPT_EXEC_BREAK : SCRIPT_EXEC_CONTINUE;
        case SCRIPT_STMT_EXIT:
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

script_exec_status script_interp_run_program(script_interp *in, const script_program *prog) {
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
    in->prog = prog;
    in->depth++;
    in->loop_depth = 0; /* break/continue do not cross program boundaries */
    script_exec_status st = exec(in, prog->body);
    if(st == SCRIPT_EXEC_BREAK || st == SCRIPT_EXEC_CONTINUE) {
        st = SCRIPT_EXEC_OK;
    }
    in->depth--;
    in->loop_depth = loop_depth_old;
    in->prog = prog_old;
    in->stmt = stmt_old;
    return st;
}

script_exec_status script_interp_run_string(script_interp *in, const char *text, size_t len, const char *filename) {
    script_diag *diags = NULL;
    if(in->depth == 0) {
        free(in->top_filename);
        in->top_filename = filename ? str_dup(filename) : NULL;
        in->top_stmt = NULL;
        in->error_line = 0;
    }
    script_program *prog = script_parse(text, len, filename, &diags);
    if(!prog) {
        return SCRIPT_EXEC_ERROR;
    }
    if(in->host.check && !script_diag_count(diags, SCRIPT_DIAG_ERROR)) {
        in->host.check(in->host.ctx, in, prog, &diags);
    }
    if(script_diag_count(diags, SCRIPT_DIAG_ERROR)) {
        script_interp_report(in, diags);
        script_program_free(prog);
        return SCRIPT_EXEC_ERROR;
    }
    script_interp_report(in, diags); /* Warnings */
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
    script_exec_status st = script_interp_run_string(in, text, len, filename);
    free(text);
    return st;
}

/* Static check of variable names */

struct script_names {
    char **names;
    size_t n;
    int dynamic;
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
        names_add(n, e->args[0]->val.str);
    }
    names_collect_expr(n, e->a);
    names_collect_expr(n, e->b);
    names_collect_expr(n, e->c);
    for(size_t i = 0; i < e->n_args; i++) {
        names_collect_expr(n, e->args[i]);
    }
}

static void names_collect_cb(const script_stmt *s, void *data) {
    script_names *n = data;
    switch(s->kind) {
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
    }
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
    free(n);
}

int script_names_known(script_interp *in, const script_names *n, const char *name) {
    if(script_interp_var_get(in, name) || is_ns_root(in, name) || strcmp(name, "pi") == 0 || strcmp(name, "true") == 0 || strcmp(name, "false") == 0) {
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
    const script_expr *u;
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
} names_check;

static void names_check_expr(names_check *nc, const script_expr *e) {
    const script_expr *u = script_names_find_unknown(nc->in, nc->names, e);
    if(u) {
        script_diag_add(nc->diags, nc->names->dynamic ? SCRIPT_DIAG_WARNING : SCRIPT_DIAG_ERROR, nc->filename, u->loc, "undefined variable \"%s\"", u->name);
    }
}

static void names_check_cb(const script_stmt *s, void *data) {
    names_check *nc = data;
    if(s->kind == SCRIPT_STMT_FUNCTION) { /* Parameters are known in the body */
        if(is_builtin_function(nc->in, s->var)) {
            script_diag_add(nc->diags, SCRIPT_DIAG_ERROR, nc->filename, s->loc, "\"%s\" is a built-in function", s->var);
            return;
        }
        script_names *local = script_names_new();
        for(size_t i = 0; i < nc->names->n; i++) {
            names_add(local, nc->names->names[i]);
        }
        for(size_t i = 0; i < s->n_names; i++) {
            names_add(local, s->names[i]);
        }
        local->dynamic = nc->names->dynamic;
        names_check local_nc = *nc;
        local_nc.names = local;
        names_check_expr(&local_nc, s->value);
        script_names_free(local);
        return;
    }
    if(s->target && s->target->kind != SCRIPT_EXPR_VAR) {
        names_check_expr(nc, s->target);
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
