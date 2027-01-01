/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "script/parser.h"
#include "script/interp.h"
#include "script_command.h"
#include "script_argdef.h"
#include "script_props.h"
#include "script_complete.h"
#include "script_functions.h"
#include "fit.h"
#include "simulation.h"

typedef struct cctx {
    script_session *s;
    const char *text;
    size_t len;
    script_completion *c;
    const char *prefix; /* Text from c->start to the cursor */
    size_t prefix_len;
} cctx;

static void add(cctx *cc, const char *word) {
    if(!word || strncmp(word, cc->prefix, cc->prefix_len) != 0) {
        return;
    }
    script_completion *c = cc->c;
    c->words = realloc(c->words, (c->n + 1) * sizeof(char *));
    c->words[c->n++] = strdup(word);
}

static void add_commands(cctx *cc, const script_command *list) {
    for(const script_command *c = list; c; c = c->next) {
        add(cc, c->name);
    }
}

static void add_variables(cctx *cc) {
    if(cc->s && cc->s->interp) {
        const char **names = NULL;
        size_t n = script_interp_var_names(cc->s->interp, &names);
        for(size_t i = 0; i < n; i++) {
            add(cc, names[i]);
        }
        free(names);
    }
    script_diag *diags = NULL;
    script_program *prog = script_parse(cc->text, cc->len, NULL, &diags);
    if(prog) {
        script_names *names = script_names_new();
        script_names_add_program(names, prog);
        const char * const *list;
        size_t n = script_names_list(names, &list);
        for(size_t i = 0; i < n; i++) {
            const char *at = strchr(list[i], SCRIPT_LOCAL_MARK); /* Local variable: its name as written */
            if(at) {
                char *w = strndup(list[i], (size_t)(at - list[i]));
                add(cc, w);
                free(w);
            } else {
                add(cc, list[i]);
            }
        }
        script_names_free(names);
    }
    script_program_free(prog);
    script_diag_free(diags);
}

static void add_function_def(const script_stmt *s, void *data) { /* Defined in the text being completed */
    if((s->kind == SCRIPT_STMT_FUNCTION || s->kind == SCRIPT_STMT_FUNCTION_BLOCK) && s->var) {
        char *w;
        if(asprintf(&w, "%s(", s->var) >= 0) {
            add(data, w);
            free(w);
        }
    }
}

static void add_functions(cctx *cc) { /* As "name(", calls are written without a space */
    const char **names = NULL;
    size_t n = script_interp_function_names(cc->s ? cc->s->interp : NULL, &names);
    for(size_t i = 0; i < n; i++) {
        char *w;
        if(asprintf(&w, "%s(", names[i]) < 0) {
            continue;
        }
        add(cc, w);
        free(w);
    }
    free(names);
    script_diag *diags = NULL;
    script_program *prog = script_parse(cc->text, cc->len, NULL, &diags);
    if(prog) {
        script_stmt_walk(prog->body, add_function_def, cc);
    }
    script_program_free(prog);
    script_diag_free(diags);
}

static void add_ns_roots(cctx *cc) { /* Incomplete: "sim." or "det[" */
    add(cc, "script.");
    add(cc, "fitvar.");
    add(cc, "sample.");
    add(cc, "const.");
    for(const script_prop *p = script_props; p->name; p++) {
        if(p->ns) {
            char *w;
            if(asprintf(&w, "%s%s", p->ns, p->base == SCRIPT_PROP_BASE_DET ? "[" : ".") >= 0) {
                add(cc, w);
                free(w);
            }
        }
    }
}

#define VALUES_VARIABLES 1
#define VALUES_EXPRESSIONS 2 /* Namespace members, constants */

static void add_values(cctx *cc, int values) {
    add_variables(cc);
    if(values & VALUES_EXPRESSIONS) {
        add_ns_roots(cc);
    }
}

static void add_member(cctx *cc, const char *base, size_t base_len, const char *name) {
    char *w = malloc(base_len + strlen(name) + 2);
    memcpy(w, base, base_len);
    w[base_len] = '.';
    strcpy(w + base_len + 1, name);
    add(cc, w);
    free(w);
}

static int is_root(const char *base, size_t root_len, const char *root) {
    return strlen(root) == root_len && strncmp(base, root, root_len) == 0;
}

static void add_ns_members(cctx *cc, const char *base, size_t base_len) { /* base: e.g. "det[1]" */
    size_t root_len = 0;
    while(root_len < base_len && (isalnum((unsigned char)base[root_len]) || base[root_len] == '_')) {
        root_len++;
    }
    int nested = memchr(base + root_len, '.', base_len - root_len) != NULL; /* E.g. "sample.layer[1]" */
    if(is_root(base, root_len, "fitvar")) {
        if(nested) {
            add_member(cc, base, base_len, "err");
            return;
        }
        fit_params *p = cc->s && cc->s->fit && cc->s->fit->sim ? fit_params_all(cc->s->fit) : NULL;
        for(size_t i = 0; p && i < p->n; i++) {
            add_member(cc, base, base_len, p->vars[i].name);
        }
        fit_params_free(p);
        return;
    }
    if(is_root(base, root_len, "script")) {
        if(!nested) {
            add_member(cc, base, base_len, "file");
            add_member(cc, base, base_len, "line");
            add_member(cc, base, base_len, "function");
        }
        return;
    }
    if(is_root(base, root_len, "const")) {
        const char * const *names;
        size_t n = script_const_names(&names);
        for(size_t i = 0; i < n; i++) {
            add_member(cc, base, base_len, names[i]);
        }
        return;
    }
    if(is_root(base, root_len, "sample")) {
        if(nested) {
            add_member(cc, base, base_len, "thickness");
            add_member(cc, base, base_len, "conc[");
            add_member(cc, base, base_len, "areal[");
        } else {
            add_member(cc, base, base_len, "n_layers");
            add_member(cc, base, base_len, "layer[");
            add_member(cc, base, base_len, "areal[");
        }
        return;
    }
    if(nested) {
        return;
    }
    if(is_root(base, root_len, "fit")) {
        add_member(cc, base, base_len, "vars");
        add_member(cc, base, base_len, "covar[");
        add_member(cc, base, base_len, "corr[");
    }
    for(const script_prop *p = script_props; p->name; p++) {
        if(p->ns && is_root(base, root_len, p->ns)) {
            add_member(cc, base, base_len, p->name);
        }
    }
}

static int is_ident_char(char c) {
    return isalnum((unsigned char)c) || c == '_';
}

static int is_ns_name(const char *base, size_t root_len) {
    for(const char **r = (const char *[]) {"fitvar", "script", "const", "sample", "fit", NULL}; *r; r++) {
        if(is_root(base, root_len, *r)) {
            return 1;
        }
    }
    char *root = strndup(base, root_len);
    int ns = script_ns_is_root(root);
    free(root);
    return ns;
}

static void add_value_fields(cctx *cc, const char *base, size_t base_len, const script_value *v, const script_shape **seen) { /* Of records in v, any depth */
    if(v->type == SCRIPT_VALUE_RECORD) {
        if(script_value_data(v)->shape != *seen) {
            *seen = script_value_data(v)->shape;
            for(size_t i = 0; i < script_value_data(v)->shape->n; i++) {
                add_member(cc, base, base_len, script_value_data(v)->shape->names[i]);
            }
        }
    }
    if(v->type == SCRIPT_VALUE_RECORD || (v->type == SCRIPT_VALUE_LIST && script_value_data(v)->kind == SCRIPT_LIST_VALUES)) { /* Packed lists are numbers */
        for(size_t i = 0; i < script_value_data(v)->n; i++) {
            add_value_fields(cc, base, base_len, &script_value_data(v)->u.items[i], seen);
        }
    }
}

static void add_text_fields(cctx *cc, const char *base, size_t base_len) { /* ".name" and "{name:" in the text, strings and comments skipped */
    const char *t = cc->text;
    size_t n = cc->len;
    for(size_t i = 0; i < n; i++) {
        if(t[i] == '"' || t[i] == '\'') {
            char q = t[i];
            for(i++; i < n && t[i] != q && t[i] != '\n'; i++) {}
            continue;
        }
        if(t[i] == '#') {
            for(; i < n && t[i] != '\n'; i++) {}
            continue;
        }
        size_t k = i + 1;
        if(t[i] == '.' && i > 0 && (is_ident_char(t[i - 1]) || t[i - 1] == ']' || t[i - 1] == ')' || t[i - 1] == '}')) {
            size_t b = i;
            while(b > 0 && is_ident_char(t[b - 1])) {
                b--;
            }
            if(b < i && isdigit((unsigned char)t[b])) {
                continue; /* Number */
            }
        } else if(t[i] == '{' || t[i] == ',') {
            while(k < n && isspace((unsigned char)t[k])) {
                k++;
            }
        } else {
            continue;
        }
        if(k >= n || !(isalpha((unsigned char)t[k]) || t[k] == '_')) {
            continue;
        }
        size_t end = k;
        while(end < n && is_ident_char(t[end])) {
            end++;
        }
        if(t[i] != '.') {
            size_t c = end;
            while(c < n && (t[c] == ' ' || t[c] == '\t')) {
                c++;
            }
            if(c >= n || t[c] != ':') {
                continue;
            }
        }
        if(t + i == base + base_len) {
            continue; /* The field being completed */
        }
        char *name = strndup(t + k, end - k);
        add_member(cc, base, base_len, name);
        free(name);
    }
}

static void add_fields(cctx *cc, const char *base, size_t base_len) { /* base: e.g. "p.inner" or "l[1]", not a namespace */
    script_interp *in = cc->s ? cc->s->interp : NULL;
    if(in) { /* foo.x and foo.f( of a module */
        char *module = strndup(base, base_len);
        const char **names;
        int *is_function;
        size_t n = script_interp_module_members(in, module, &names, &is_function);
        free(module);
        for(size_t i = 0; i < n; i++) {
            char *w = NULL;
            if(is_function[i] && asprintf(&w, "%s(", names[i]) < 0) {
                w = NULL;
            }
            add_member(cc, base, base_len, w ? w : names[i]);
            free(w);
        }
        free(names);
        free(is_function);
        if(n) {
            return;
        }
    }
    size_t root_len = 0;
    while(root_len < base_len && is_ident_char(base[root_len])) {
        root_len++;
    }
    char *root = strndup(base, root_len);
    int exists = in && script_interp_var_get(in, root);
    free(root);
    if(exists && !memchr(base, '(', base_len)) { /* No calls: no side effects */
        char *expr = strndup(base, base_len);
        script_value v;
        char err[SCRIPT_ERR_LEN];
        int r = script_interp_eval_word(in, expr, &v, err);
        free(expr);
        if(!r) {
            if(v.type == SCRIPT_VALUE_RECORD) {
                for(size_t i = 0; i < script_value_data(&v)->shape->n; i++) {
                    add_member(cc, base, base_len, script_value_data(&v)->shape->names[i]);
                }
            }
            script_value_free(&v);
            return; /* Known value: its fields, or nothing */
        }
    }
    if(in) { /* Unknown: any field in sight */
        const char **names = NULL;
        size_t n = script_interp_var_names(in, &names);
        for(size_t i = 0; i < n; i++) {
            const script_shape *seen = NULL;
            add_value_fields(cc, base, base_len, script_interp_var_get(in, names[i]), &seen);
        }
        free(names);
    }
    for(const char * const *f = script_functions_fields; *f; f++) {
        add_member(cc, base, base_len, *f);
    }
    add_text_fields(cc, base, base_len);
}

static void add_fit_variables(cctx *cc) { /* Comma separated, only the last one is completed */
    if(!cc->s || !cc->s->fit || !cc->s->fit->sim) {
        return;
    }
    const char *comma = strrchr(cc->prefix, ',');
    size_t head = comma ? (size_t)(comma - cc->prefix) + 1 : 0;
    fit_params *p = fit_params_all(cc->s->fit);
    if(!p) {
        return;
    }
    for(size_t i = 0; i < p->n; i++) {
        size_t len = strlen(p->vars[i].name);
        char *w = malloc(head + len + 1);
        memcpy(w, cc->prefix, head);
        memcpy(w + head, p->vars[i].name, len + 1);
        add(cc, w);
        free(w);
    }
    fit_params_free(p);
}

static void add_word_or_string(cctx *cc, const char *s) { /* Quoted if it is not one word */
    if(!s[strcspn(s, " \t\n\"'#;{}()[]")]) {
        add(cc, s);
    } else if(!strchr(s, '"')) {
        char *q;
        if(asprintf(&q, "\"%s\"", s) >= 0) {
            add(cc, q);
            free(q);
        }
    }
}

static void add_expected(cctx *cc, const script_argdef *d, int entries, int *values) {
    switch(d->type) {
        case SCRIPT_ARGT_QUANTITY:
        case SCRIPT_ARGT_NUMBER:
        case SCRIPT_ARGT_INT:
        case SCRIPT_ARGT_SIZE:
            *values |= VALUES_VARIABLES | VALUES_EXPRESSIONS;
            break;
        case SCRIPT_ARGT_BOOL:
            *values |= VALUES_VARIABLES;
            add(cc, "true");
            add(cc, "false");
            break;
        case SCRIPT_ARGT_STRING:
            if(d->complete == SCRIPT_COMPLETE_FIT_VARIABLES) {
                add_fit_variables(cc);
            }
            break;
        case SCRIPT_ARGT_FILE:
            cc->c->files = 1;
            break;
        case SCRIPT_ARGT_OPTION:
            for(const jibal_option *o = d->options; o && o->s; o++) {
                add(cc, o->s);
            }
            break;
        case SCRIPT_ARGT_KEYWORD:
            add(cc, d->name);
            break;
        case SCRIPT_ARGT_DETECTOR: {
            add(cc, "first");
            add(cc, "last");
            const simulation *sim = cc->s && cc->s->fit ? cc->s->fit->sim : NULL;
            for(size_t i = 0; sim && i < sim->n_det; i++) {
                const detector *det = sim_det(sim, i);
                if(det && det->name) {
                    add_word_or_string(cc, det->name);
                }
            }
            break;
        }
        case SCRIPT_ARGT_ELEMENT:
            if(cc->s && cc->s->jibal && cc->s->jibal->config) {
                for(int Z = 1; Z <= cc->s->jibal->config->Z_max; Z++) {
                    add(cc, cc->s->jibal->elements[Z].name);
                }
            }
            break;
        case SCRIPT_ARGT_KEYED:
            for(const script_keydef *k = d->keys; k && (k->key || k->args); k++) {
                if(!k->key) {
                    if(k->args && k->args[0].type != SCRIPT_ARGT_END) {
                        add_expected(cc, &k->args[0], 0, values);
                    }
                } else if(!k->after_entry || entries) {
                    add(cc, k->key);
                }
            }
            break;
        case SCRIPT_ARGT_ALT:
            for(const script_argdef * const *alt = d->alts; alt && *alt; alt++) {
                if((*alt)[0].type != SCRIPT_ARGT_END) {
                    add_expected(cc, &(*alt)[0], 0, values);
                }
            }
            break;
        default:
            break;
    }
}

static int is_command(const char *word, void *data) {
    return script_command_find(data, word) != NULL;
}

static size_t fragment_start(const char *text, size_t start, size_t cursor) { /* Of a name, e.g. det[1].theta, in an expression */
    size_t i = cursor;
    while(i > start) {
        char c = text[i - 1];
        if(is_ident_char(c) || c == '.') {
            i--;
        } else if(c == ']') {
            int depth = 0;
            while(i > start) {
                i--;
                if(text[i] == ']') {
                    depth++;
                } else if(text[i] == '[' && --depth == 0) {
                    break;
                }
            }
        } else {
            break;
        }
    }
    return i;
}

static void set_start(cctx *cc, size_t start, size_t cursor) {
    cc->c->start = start;
    cc->prefix = cc->text + start;
    cc->prefix_len = cursor - start;
}

static int is_det_index(const cctx *cc, size_t start) { /* E.g. "det[" before start */
    size_t i = start;
    while(i > 0 && (cc->text[i - 1] == ' ' || cc->text[i - 1] == '\t')) {
        i--;
    }
    if(i == 0 || cc->text[i - 1] != '[') {
        return 0;
    }
    size_t end = --i;
    while(i > 0 && is_ident_char(cc->text[i - 1])) {
        i--;
    }
    for(const script_prop *p = script_props; p->name; p++) {
        if(p->ns && p->base == SCRIPT_PROP_BASE_DET && strlen(p->ns) == end - i && strncmp(p->ns, cc->text + i, end - i) == 0) {
            return 1;
        }
    }
    return 0;
}

static void add_det_indices(cctx *cc) { /* Numbers and names (strings) */
    const simulation *sim = cc->s->fit ? cc->s->fit->sim : NULL;
    for(size_t i = 0; sim && i < sim->n_det; i++) {
        char *w;
        if(asprintf(&w, "%zu].", i + 1) >= 0) {
            add(cc, w);
            free(w);
        }
        const detector *det = sim_det(sim, i);
        if(det && det->name && !strchr(det->name, '"')) {
            char *q;
            if(asprintf(&q, "\"%s\"].", det->name) >= 0) {
                add(cc, q);
                free(q);
            }
        }
    }
}

static void complete_expression(cctx *cc, size_t word_start, size_t cursor) {
    size_t start = fragment_start(cc->text, word_start, cursor);
    int index = is_det_index(cc, start);
    if(start < cursor && isdigit((unsigned char)cc->text[start]) && !index) {
        return; /* Number */
    }
    set_start(cc, start, cursor);
    if(index) { /* Completes up to the member, e.g. det[1]. */
        add_det_indices(cc);
        size_t n = cc->c->n;
        add_variables(cc);
        for(size_t i = n; i < cc->c->n; i++) {
            char *w = realloc(cc->c->words[i], strlen(cc->c->words[i]) + 3);
            strcat(w, "].");
            cc->c->words[i] = w;
        }
        return;
    }
    const char *dot = NULL;
    for(size_t i = start; i < cursor; i++) {
        if(cc->text[i] == '.') {
            dot = cc->text + i;
        }
    }
    if(dot) {
        const char *base = cc->text + start;
        size_t base_len = (size_t)(dot - base);
        size_t root_len = 0;
        while(root_len < base_len && is_ident_char(base[root_len])) {
            root_len++;
        }
        if(is_ns_name(base, root_len)) {
            add_ns_members(cc, base, base_len);
        } else {
            add_fields(cc, base, base_len);
        }
    } else {
        add_values(cc, VALUES_VARIABLES | VALUES_EXPRESSIONS);
        add(cc, "true");
        add(cc, "false");
        add_functions(cc);
    }
}

static void complete_help(cctx *cc, const script_stmt *st) { /* help [command path] */
    const script_command *list = cc->s->commands;
    for(size_t i = 1; i < st->n_args; i++) {
        const script_command *c = script_command_find(list, st->args[i].text);
        if(!c || !c->subcommands) {
            return;
        }
        list = c->subcommands;
    }
    add_commands(cc, list);
    if(st->n_args == 1) { /* Topics and functions */
        const char *topic;
        for(size_t i = 0; (topic = script_help_topic_name(i)); i++) {
            add(cc, topic);
        }
        script_function_info *funcs;
        size_t n = script_interp_functions(cc->s->interp, &funcs);
        for(size_t i = 0; i < n; i++) {
            add(cc, funcs[i].name);
        }
        free(funcs);
    }
}

static void complete_command(cctx *cc, const script_stmt *st, size_t word_start, size_t cursor, int quoted) {
    const script_command *cmds = cc->s->commands, *parent = NULL;
    size_t i = 0;
    script_expect expect = {.n = 0};
    int chain = 0; /* A sibling command can follow */
    const script_command *c = NULL;
    size_t i_after_c = 0;
    while(i < st->n_args) {
        const script_arg *a = &st->args[i];
        if(a->kind != SCRIPT_ARG_WORD || !(c = script_command_find(cmds, a->text))) {
            return;
        }
        i++;
        if(!parent && strcmp(c->name, "help") == 0) {
            set_start(cc, word_start, cursor);
            complete_help(cc, st);
            return;
        }
        const script_command *sub;
        if(c->subcommands && i < st->n_args && st->args[i].kind == SCRIPT_ARG_WORD && (sub = script_command_find(c->subcommands, st->args[i].text))) {
            parent = c;
            cmds = c->subcommands;
            continue;
        }
        if(!c->f) {
            if(i < st->n_args) {
                return;
            }
            break;
        }
        i_after_c = i;
        script_diag *diags = NULL;
        expect.n = 0;
        script_bind_ctx ctx = {.jibal = cc->s->jibal, .in = cc->s->interp, .sim = cc->s->fit ? cc->s->fit->sim : NULL, .check = 1, .diags = &diags, .expect = &expect};
        script_args args = {.cmd = c};
        int errors = script_args_bind_partial(&ctx, c->args, st->args, st->n_args, &i, is_command, (void *)cmds, NULL, NULL, 0, &args);
        script_args_free(&args);
        script_diag_free(diags);
        if(i == st->n_args) {
            chain = (!errors && parent);
            break;
        }
        if(errors) {
            return;
        }
    }
    if(!c) {
        return;
    }
    int values = 0;
    if(quoted) {
        set_start(cc, word_start, cursor);
        for(size_t k = 0; k < expect.n; k++) {
            if(expect.def[k]->type == SCRIPT_ARGT_FILE) {
                cc->c->files = 1;
            }
        }
        return;
    }
    set_start(cc, word_start, cursor);
    if(c->subcommands && (!c->f || i_after_c == st->n_args)) {
        add_commands(cc, c->subcommands);
    }
    for(size_t k = 0; k < expect.n; k++) {
        add_expected(cc, expect.def[k], expect.entries[k], &values);
    }
    if(chain && expect.n == 0) { /* E.g. "set ion 4He energy 2MeV" */
        add_commands(cc, cmds);
    }
    if(values) {
        if(memchr(cc->text + word_start, '.', cursor - word_start) && (values & VALUES_EXPRESSIONS)) { /* E.g. det[1].th */
            complete_expression(cc, word_start, cursor);
        } else if(fragment_start(cc->text, word_start, cursor) == word_start) {
            add_values(cc, values);
        } else if(cc->c->n == 0) { /* E.g. 2*E */
            complete_expression(cc, word_start, cursor);
        }
    }
}

static int compare_words(const void *a, const void *b) {
    return strcmp(*(char * const *)a, *(char * const *)b);
}

static int is_assignment(const char *s, size_t len) { /* E.g. "x =", "det[1].theta=" */
    size_t i = 0;
    while(i < len && isspace((unsigned char)s[i])) {
        i++;
    }
    if(i == len || !(isalpha((unsigned char)s[i]) || s[i] == '_')) {
        return 0;
    }
    int depth = 0;
    for(; i < len; i++) {
        char c = s[i];
        if(c == '[') {
            depth++;
        } else if(c == ']') {
            depth--;
        } else if(depth == 0 && !(is_ident_char(c) || c == '.')) {
            break;
        }
    }
    while(i < len && (s[i] == ' ' || s[i] == '\t')) {
        i++;
    }
    if(i + 1 < len && strchr("+-*/%.", s[i]) && s[i + 1] == '=') { /* Compound, e.g. "t +=" */
        return 1;
    }
    return i < len && s[i] == '=' && (i + 1 == len || s[i + 1] != '=');
}

static int starts_with_keyword(const char *s, size_t len) {
    size_t i = 0;
    while(i < len && isspace((unsigned char)s[i])) {
        i++;
    }
    size_t k = i;
    while(k < len && is_ident_char(s[k])) {
        k++;
    }
    return k > i && k < len && script_is_keyword(s + i, k - i);
}

script_completion *script_complete(script_session *s, const char *text, size_t len, size_t cursor) {
    script_completion *c = calloc(1, sizeof(script_completion));
    if(!s || !text || cursor > len) {
        return c;
    }
    cctx cc = {.s = s, .text = text, .len = len, .c = c};
    set_start(&cc, cursor, cursor);
    size_t stmt = 0, word = 0, string_start = 0;
    char quote = 0;
    int depth = 0, comment = 0;
    for(size_t i = 0; i < cursor; i++) {
        char ch = text[i];
        if(comment) {
            if(ch == '\n') {
                comment = 0;
                stmt = word = i + 1;
            }
            continue;
        }
        if(quote) {
            if(quote == '"' && ch == '\\' && i + 1 < cursor) { /* Escape */
                i++;
            } else if(ch == quote) {
                if(quote == '\'' && i + 1 < cursor && text[i + 1] == '\'') {
                    i++;
                } else {
                    quote = 0;
                }
            }
            continue;
        }
        int token_start = (i == 0 || isspace((unsigned char)text[i - 1]) || strchr(";{}", text[i - 1]));
        if(ch == '#' && token_start && depth == 0) {
            comment = 1;
        } else if(ch == '"' || ch == '\'') {
            quote = ch;
            string_start = i;
        } else if(ch == '(' || ch == '[') {
            depth++;
        } else if((ch == ')' || ch == ']') && depth > 0) {
            depth--;
        } else if(depth == 0 && (ch == ';' || ch == '{' || ch == '}')) {
            stmt = word = i + 1;
        } else if(depth == 0 && ch == '\n') {
            size_t k = i;
            while(k > stmt && (text[k - 1] == ' ' || text[k - 1] == '\t')) {
                k--;
            }
            if(!(k > stmt && text[k - 1] == '\\')) {
                stmt = i + 1;
            }
            word = i + 1;
        } else if(depth == 0 && isspace((unsigned char)ch)) {
            word = i + 1;
        }
    }
    if(comment) {
        return c;
    }
    if(quote) {
        word = string_start;
    }
    if(quote && stmt < word && word - stmt >= 7 && strncmp(text + stmt + strspn(text + stmt, " \t"), "import ", 7) == 0) { /* import "dir/foo.jbs" */
        set_start(&cc, word + 1, cursor);
        c->files = 1;
    } else if(depth > 0 || starts_with_keyword(text + stmt, word - stmt) || is_assignment(text + stmt, cursor - stmt)) {
        if(!quote) {
            complete_expression(&cc, word, cursor);
        }
    } else {
        int first = 1;
        for(size_t i = stmt; i < word; i++) {
            if(!isspace((unsigned char)text[i]) && text[i] != '\\') {
                first = 0;
                break;
            }
        }
        if(first && !quote && memchr(text + word, '.', cursor - word)) { /* E.g. sim.energy = ... */
            complete_expression(&cc, word, cursor);
        } else if(first) {
            if(!quote) {
                set_start(&cc, word, cursor);
                add_commands(&cc, s->commands);
                for(const char **k = (const char *[]) {"if", "while", "do", "print", "eval", "undefine", "exit", "function", "return", "global", "jump", "import", NULL}; *k; k++) {
                    add(&cc, *k);
                }
                add_variables(&cc);
                add_ns_roots(&cc);
                add_functions(&cc);
            }
        } else {
            script_diag *diags = NULL;
            script_program *prog = script_parse(text + stmt, word - stmt, NULL, &diags);
            const script_stmt *st = (prog && prog->body && prog->body->n_stmts == 1) ? prog->body->stmts[0] : NULL;
            if(st && st->kind == SCRIPT_STMT_COMMAND && !script_diag_count(diags, SCRIPT_DIAG_ERROR)) {
                complete_command(&cc, st, quote ? word + 1 : word, cursor, quote != 0);
            }
            script_program_free(prog);
            script_diag_free(diags);
        }
    }
    qsort(c->words, c->n, sizeof(char *), compare_words);
    size_t n = 0;
    for(size_t i = 0; i < c->n; i++) {
        if(n && strcmp(c->words[n - 1], c->words[i]) == 0) {
            free(c->words[i]);
        } else {
            c->words[n++] = c->words[i];
        }
    }
    c->n = n;
    return c;
}

void script_completion_free(script_completion *c) {
    if(!c) {
        return;
    }
    for(size_t i = 0; i < c->n; i++) {
        free(c->words[i]);
    }
    free(c->words);
    free(c);
}
