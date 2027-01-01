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
#include <unistd.h>
#include <sys/stat.h>
#include <limits.h>
#include <math.h>
#include <time.h>
#include "script/units.h"
#include "script/value.h"
#include "script/lexer.h"
#include "script/parser.h"
#include "script/interp.h"

static int n_fail = 0;
static int n_pass = 0;

#define CHECK(cond) do { if(cond) { n_pass++; } else { n_fail++; fprintf(stderr, "%s:%i: CHECK failed: %s\n", __FILE__, __LINE__, #cond); } } while(0)
#define CHECK_CLOSE(a, b) do { double _a = (a), _b = (b); if(fabs(_a - _b) <= 1e-9 * fabs(_b) + 1e-300) { n_pass++; } else { n_fail++; fprintf(stderr, "%s:%i: CHECK_CLOSE failed: %s = %.15g, expected %.15g\n", __FILE__, __LINE__, #a, _a, _b); } } while(0)
#define CHECK_STR(a, b) do { const char *_a = (a), *_b = (b); if(_a && _b && strcmp(_a, _b) == 0) { n_pass++; } else { n_fail++; fprintf(stderr, "%s:%i: CHECK_STR failed: %s = \"%s\", expected \"%s\"\n", __FILE__, __LINE__, #a, _a ? _a : "(null)", _b ? _b : "(null)"); } } while(0)

#define KEV (1.602176634e-16)
#define DEG (3.14159265358979323846 / 180.0)

static void test_units(void) {
    script_quantity q;
    CHECK(script_quantity_parse("2 MeV", &q) == 0);
    CHECK_CLOSE(q.value, 2000.0 * KEV);
    CHECK(script_dim_equal(q.dim, script_dim_energy));
    CHECK(script_quantity_parse("2MeV", &q) == 0);
    CHECK_CLOSE(q.value, 2000.0 * KEV);
    CHECK(script_quantity_parse("5 m/m", &q) == 0);
    CHECK_CLOSE(q.value, 5.0);
    CHECK(script_dim_is_none(q.dim));
    CHECK(script_quantity_parse("1e15 at/cm2", &q) == 0);
    CHECK_CLOSE(q.value, 1e19);
    CHECK(script_dim_equal(q.dim, script_dim_areal_density));
    CHECK(script_quantity_parse("30tfu", &q) == 0);
    CHECK_CLOSE(q.value, 30e19);
    CHECK(script_quantity_parse("1 keV/ns", &q) == 0);
    CHECK_CLOSE(q.value, KEV / 1e-9);
    CHECK(script_quantity_parse("2.5 g/cm^3", &q) == 0);
    CHECK_CLOSE(q.value, 2500.0);
    CHECK(script_dim_equal(q.dim, script_dim_density));
    CHECK(script_quantity_parse("2.5 g/cm3", &q) == 0);
    CHECK_CLOSE(q.value, 2500.0);
    CHECK(script_quantity_parse("1/cm2", &q) == 0);
    CHECK_CLOSE(q.value, 1e4);
    CHECK(script_quantity_parse("0 deg", &q) == 0);
    CHECK(script_dim_equal(q.dim, script_dim_angle));
    CHECK(script_quantity_parse("165deg", &q) == 0);
    CHECK_CLOSE(q.value, 165 * DEG);
    CHECK(script_quantity_parse("5msr", &q) == 0);
    CHECK_CLOSE(q.value, 5e-3);
    CHECK(script_dim_equal(q.dim, script_dim_solid_angle));
    CHECK(script_quantity_parse("150ps", &q) == 0);
    CHECK_CLOSE(q.value, 150e-12);
    CHECK(script_quantity_parse("10 \xC2\xB5m", &q) == 0); /* µm */
    CHECK_CLOSE(q.value, 10e-6);
    CHECK(script_quantity_parse("10um", &q) == 0);
    CHECK_CLOSE(q.value, 10e-6);
    CHECK(script_quantity_parse("2.0e13", &q) == 0);
    CHECK_CLOSE(q.value, 2e13);
    CHECK(script_quantity_parse("-3.5 keV", &q) == 0);
    CHECK_CLOSE(q.value, -3.5 * KEV);
    CHECK(script_quantity_parse("1 uC", &q) == 0);
    CHECK(script_dim_equal(q.dim, script_dim_charge));
    CHECK(script_quantity_parse("2 min", &q) == 0);
    CHECK_CLOSE(q.value, 120.0);
    CHECK(script_quantity_parse("2 foo", &q) == -2);
    CHECK(script_quantity_parse("abc", &q) == -1);
    CHECK(script_quantity_parse("2 MeV x", &q) < 0);
    CHECK(script_quantity_parse("", &q) == -1);
    CHECK(script_quantity_parse("Au", &q) == -1);
    double v;
    script_quantity e = {2000.0 * KEV, SCRIPT_DIM_INIT_ENERGY};
    CHECK(script_quantity_in_unit(e, "MeV", &v) == 0);
    CHECK_CLOSE(v, 2.0);
    script_quantity q2;
    CHECK(script_quantity_parse("2.5 MeV", &q) == 0 && script_quantity_parse("2500keV", &q2) == 0);
    CHECK(q.value == q2.value);
    CHECK(script_quantity_parse("1/um", &q) == 0 && script_quantity_parse("1000/mm", &q2) == 0);
    CHECK(q.value == q2.value);
    CHECK(script_quantity_in_unit(e, "deg", &v) == -2);
    CHECK(script_quantity_in_unit(e, "blah", &v) == -1);
    char buf[64];
    script_quantity_format(e, buf, sizeof(buf));
    CHECK_STR(buf, "2000 keV");
}

static void test_value_layout(void) { /* One member of the union by type, copies and freeing */
    CHECK(sizeof(script_value) == 24);
    script_value none = script_value_none();
    int zero = 1;
    for(size_t i = 0; i < sizeof(none.spare); i++) {
        zero = zero && none.spare[i] == 0;
    }
    CHECK(none.type == SCRIPT_VALUE_NONE && zero);
    script_value q = script_value_number(2.5, script_dim_energy);
    script_value qc = script_value_copy(&q);
    CHECK(script_value_equal(&q, &qc) && script_value_num(&qc) == 2.5 && script_dim_equal(script_value_dim(&qc), script_dim_energy));
    script_value s = script_value_string("abc");
    script_value sc = script_value_copy(&s);
    CHECK(script_value_equal(&s, &sc) && script_value_str(&sc) != script_value_str(&s)); /* Strings are copied */
    script_value e = script_value_string_take(NULL);
    CHECK(e.type == SCRIPT_VALUE_STRING && strcmp(script_value_str(&e), "") == 0);
    script_value l = script_value_list();
    script_value_list_append(&l, script_value_copy(&q));
    script_value_list_append(&l, script_value_copy(&s));
    script_value lc = script_value_copy(&l);
    CHECK(script_value_data(&lc) == script_value_data(&l) && script_value_data(&l)->refs == 2); /* Shared until changed */
    script_value_list_append(&lc, script_value_dimensionless(1));
    CHECK(script_value_data(&lc) != script_value_data(&l) && script_value_data(&l)->n == 2 && script_value_data(&lc)->n == 3);
    script_value r = script_value_record();
    script_value_record_add(&r, "x", script_value_copy(&l));
    script_value rc = script_value_copy(&r);
    CHECK(script_value_equal(&r, &rc) && !script_value_equal(&r, &l));
    script_value vals[] = {q, qc, s, sc, e, l, lc, r, rc};
    for(size_t i = 0; i < sizeof(vals) / sizeof(vals[0]); i++) {
        script_value_free(&vals[i]);
        CHECK(vals[i].type == SCRIPT_VALUE_NONE);
    }
    char err[SCRIPT_ERR_LEN];
    script_value m90 = script_value_number(1.0, script_dim_none), m = script_value_number(1.0, script_dim_none), out;
    m90.u.q.dim.e[SCRIPT_DIM_LENGTH] = 90;
    m.u.q.dim.e[SCRIPT_DIM_LENGTH] = 10;
    CHECK(script_value_binop(SCRIPT_OP_MUL, &m90, &m, &out, err) == 0 && script_value_dim(&out).e[SCRIPT_DIM_LENGTH] == 100);
    m.u.q.dim.e[SCRIPT_DIM_LENGTH] = 11;
    CHECK(script_value_binop(SCRIPT_OP_MUL, &m90, &m, &out, err) != 0 && strstr(err, "unit exponent out of range"));
    m.u.q.dim.e[SCRIPT_DIM_LENGTH] = -11;
    CHECK(script_value_binop(SCRIPT_OP_DIV, &m90, &m, &out, err) != 0 && strstr(err, "unit exponent out of range"));
}

static void test_values(void) {
    char err[SCRIPT_ERR_LEN];
    script_value a = script_value_number(2000.0 * KEV, script_dim_energy);
    script_value b = script_value_dimensionless(2.0);
    script_value s = script_value_string("2 MeV");
    script_value out;
    CHECK(script_value_binop(SCRIPT_OP_MUL, &a, &b, &out, err) == 0);
    CHECK_CLOSE(script_value_num(&out), 4000.0 * KEV);
    CHECK(script_dim_equal(script_value_dim(&out), script_dim_energy));
    CHECK(script_value_binop(SCRIPT_OP_ADD, &a, &b, &out, err) != 0); /* energy + number */
    CHECK(script_value_binop(SCRIPT_OP_MUL, &s, &b, &out, err) == 0); /* "2 MeV" * 2 */
    CHECK_CLOSE(script_value_num(&out), 4000.0 * KEV);
    CHECK(script_value_binop(SCRIPT_OP_DIV, &a, &s, &out, err) == 0); /* 2 MeV / "2 MeV" */
    CHECK_CLOSE(script_value_num(&out), 1.0);
    CHECK(script_dim_is_none(script_value_dim(&out)));
    CHECK(script_value_binop(SCRIPT_OP_CONCAT, &s, &b, &out, err) == 0);
    CHECK_STR(script_value_str(&out), "2 MeV2");
    script_value_free(&out);
    CHECK(script_value_binop(SCRIPT_OP_POW, &a, &b, &out, err) == 0);
    CHECK(script_value_dim(&out).e[SCRIPT_DIM_LENGTH] == 4);
    script_value bad = script_value_string("nope");
    CHECK(script_value_binop(SCRIPT_OP_MUL, &bad, &b, &out, err) != 0);
    CHECK(strstr(err, "nope") != NULL);
    script_value_free(&s);
    script_value_free(&bad);
}


static double parse_seconds(size_t n_lines) { /* Parse n lines with strings and numbers, best of 3 */
    size_t cap = n_lines * 64 + 1, len = 0;
    char *text = malloc(cap);
    for(size_t i = 0; i < n_lines; i++) {
        len += (size_t)snprintf(text + len, cap - len, "x%zu = \"abc\\tdef\" . %zu*2keV . 'C:\\data'\n", i % 50, i);
    }
    double best = 1e9;
    for(int k = 0; k < 3; k++) {
        clock_t t0 = clock();
        script_diag *d = NULL;
        script_program *prog = script_parse(text, len, "t", &d);
        double t = (double)(clock() - t0) / CLOCKS_PER_SEC;
        CHECK(prog && !d);
        script_program_free(prog);
        script_diag_free(d);
        best = t < best ? t : best;
    }
    free(text);
    return best;
}

static void test_parse_speed(void) { /* Linear in the length of the script: 10 times longer takes about 10 times longer */
    double t1 = parse_seconds(2000), t2 = parse_seconds(20000);
    if(t2 > 0.01 && t2 > 30 * t1) {
        fprintf(stderr, "parsing is not linear: 2000 lines %g s, 20000 lines %g s\n", t1, t2);
        CHECK(0);
    } else {
        CHECK(1);
    }
}

static void test_lexer(void) {
    const char *text = "E = 2 MeV*x # comment\nset det theta 160deg";
    script_lexer lx;
    script_lexer_init(&lx, text, strlen(text));
    script_token t;
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_IDENT && t.loc.pos == 0 && t.loc.len == 1);
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_ASSIGN);
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_NUMBER && t.unit_len == 3);
    CHECK_CLOSE(t.num, 2000.0 * KEV);
    CHECK(t.loc.len == 5); /* "2 MeV" */
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_OP && t.op == SCRIPT_OP_MUL);
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_IDENT);
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_COMMENT);
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_NEWLINE);
    script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
    CHECK(t.type == SCRIPT_TOK_WORD && t.loc.line == 2 && t.loc.col == 1 && t.loc.len == 3);
    script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
    script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
    script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
    CHECK(t.type == SCRIPT_TOK_WORD && t.loc.col == 15 && t.loc.len == 6);
    script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
    CHECK(t.type == SCRIPT_TOK_EOF);

    /* "3 min(a,b)" must not take "min" as a unit */
    const char *t2 = "3 min(a,b)";
    script_lexer_init(&lx, t2, strlen(t2));
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_NUMBER && t.unit_len == 0 && t.loc.len == 1);
    /* member access vs concatenation */
    const char *t3 = "sim.energy . \"x\"";
    script_lexer_init(&lx, t3, strlen(t3));
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_MEMBER);
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    script_lexer_next(&lx, SCRIPT_LEX_EXPR, &t);
    CHECK(t.type == SCRIPT_TOK_OP && t.op == SCRIPT_OP_CONCAT);
    /* Words with parentheses containing spaces */
    const char *t4 = "set energy (E * 2) [1:2]";
    script_lexer_init(&lx, t4, strlen(t4));
    script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
    script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
    script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
    CHECK(t.type == SCRIPT_TOK_WORD && t.loc.len == 7);
    script_lexer_next(&lx, SCRIPT_LEX_ARG, &t);
    CHECK(t.type == SCRIPT_TOK_WORD && t.loc.len == 5);
}

/* Test host */

typedef struct {
    char out[8192];
    char cmds[8192];
    char diags[8192];
    int n_errors;
    double sim_energy;
    int strict;
} test_host;

static void th_output(void *ctx, const char *text) {
    test_host *h = ctx;
    strncat(h->out, text, sizeof(h->out) - strlen(h->out) - 1);
}

static void th_diag(void *ctx, const script_diag *d) {
    test_host *h = ctx;
    char *s = script_diag_format(d);
    strncat(h->diags, s, sizeof(h->diags) - strlen(h->diags) - 1);
    strncat(h->diags, "\n", sizeof(h->diags) - strlen(h->diags) - 1);
    if(d->severity == SCRIPT_DIAG_ERROR) {
        h->n_errors++;
    }
    free(s);
}

static script_exec_status th_command(void *ctx, script_interp *in, const script_stmt *cmd) {
    test_host *h = ctx;
    char line[512] = "";
    for(size_t i = 0; i < cmd->n_args; i++) {
        const script_arg *a = &cmd->args[i];
        char buf[256];
        if(a->kind == SCRIPT_ARG_EXPR) {
            script_value v;
            if(script_interp_eval(in, a->expr, &v)) {
                return SCRIPT_EXEC_ERROR;
            }
            char *s = script_value_to_string(&v);
            snprintf(buf, sizeof(buf), "<%s>", s);
            free(s);
            script_value_free(&v);
        } else if(a->kind == SCRIPT_ARG_STRING) {
            snprintf(buf, sizeof(buf), "\"%s\"", a->text);
        } else {
            snprintf(buf, sizeof(buf), "%s", a->text);
        }
        if(i) {
            strcat(line, " ");
        }
        strncat(line, buf, sizeof(line) - strlen(line) - 1);
    }
    if(strcmp(cmd->args[0].text, "fail") == 0) {
        script_interp_error(in, cmd->loc, "command failed");
        return SCRIPT_EXEC_ERROR;
    }
    if(strcmp(cmd->args[0].text, "load") == 0 && cmd->n_args == 2) {
        return script_interp_run_file(in, cmd->args[1].text);
    }
    strncat(h->cmds, line, sizeof(h->cmds) - strlen(h->cmds) - 1);
    strncat(h->cmds, "\n", sizeof(h->cmds) - strlen(h->cmds) - 1);
    return SCRIPT_EXEC_OK;
}

static int th_is_root(void *ctx, const char *name) {
    (void)ctx;
    return strcmp(name, "sim") == 0 || strcmp(name, "det") == 0;
}

static int th_get(void *ctx, script_interp *in, const script_path_segment *path, size_t n, script_value *out, char *err) {
    (void)in;
    test_host *h = ctx;
    if(n == 2 && strcmp(path[0].name, "sim") == 0 && strcmp(path[1].name, "energy") == 0) {
        *out = script_value_number(h->sim_energy, script_dim_energy);
        return 0;
    }
    if(n == 2 && strcmp(path[0].name, "det") == 0 && path[0].n_index == 1 && strcmp(path[1].name, "theta") == 0) {
        double i;
        if(script_value_to_number(&path[0].index[0], &i, err)) {
            return -1;
        }
        if(i != 1.0) {
            snprintf(err, SCRIPT_ERR_LEN, "no detector %g", i);
            return -1;
        }
        *out = script_value_number(165 * DEG, script_dim_angle);
        return 0;
    }
    snprintf(err, SCRIPT_ERR_LEN, "unknown");
    return -1;
}

static int th_set(void *ctx, script_interp *in, const script_path_segment *path, size_t n, const script_value *v, char *err) {
    (void)in;
    test_host *h = ctx;
    if(h->strict) {
        snprintf(err, SCRIPT_ERR_LEN, "read-only in strict mode");
        return -1;
    }
    if(n == 2 && strcmp(path[0].name, "sim") == 0 && strcmp(path[1].name, "energy") == 0) {
        script_quantity q;
        if(script_value_to_quantity(v, &q, err)) {
            return -1;
        }
        if(!script_dim_equal(q.dim, script_dim_energy)) {
            snprintf(err, SCRIPT_ERR_LEN, "energy expected");
            return -1;
        }
        h->sim_energy = q.value;
        return 0;
    }
    snprintf(err, SCRIPT_ERR_LEN, "unknown");
    return -1;
}

static script_interp *th_new(test_host *h) {
    memset(h, 0, sizeof(test_host));
    script_host host = {.ctx = h, .command = th_command, .ns_is_root = th_is_root, .ns_get = th_get, .ns_set = th_set, .output = th_output, .diagnostic = th_diag};
    return script_interp_new(&host);
}

static script_exec_status run(test_host *h, script_interp *in, const char *text) {
    h->out[0] = '\0';
    h->cmds[0] = '\0';
    h->diags[0] = '\0';
    h->n_errors = 0;
    return script_interp_run_string(in, text, strlen(text), "test");
}

static void check_diag(test_host *h, const char *script, const char *expected) {
    if(!strstr(h->diags, expected)) {
        fprintf(stderr, "%s: got \"%s\", expected \"%s\"\n", script, h->diags, expected);
        CHECK(0);
    } else {
        CHECK(1);
    }
}

static int th_uncertainty(void *ctx, script_interp *in, const script_expr *e, script_value *out, char *err) { /* Stub, the expression is not evaluated */
    (void)ctx; (void)in; (void)e; (void)err;
    *out = script_value_number(1.0, script_dim_energy);
    return 0;
}

static void test_err_constant_warning(void) { /* Variables computed from namespaces are constants in err() */
    test_host h;
    script_interp *in = th_new(&h);
    script_interp_free(in);
    script_host host = {.ctx = &h, .command = th_command, .ns_is_root = th_is_root, .ns_get = th_get, .ns_set = th_set, .output = th_output, .diagnostic = th_diag, .uncertainty = th_uncertainty};
    in = script_interp_new(&host);
    h.sim_energy = 2e6 * 1.602176634e-19;
    CHECK(run(&h, in, "E = sim.energy; E2 = 2*E; c = 1keV; f(x) = x + E; g(E) = E + sim.energy; h() = g(1keV)\n") == SCRIPT_EXEC_OK);
    const char *warn[] = {"print err(sim.energy + E)\n", "print err(sim.energy + E2)\n", "print err(f(1keV))\n", "print result(sim.energy*E/1keV)\n"};
    for(size_t i = 0; i < sizeof(warn) / sizeof(warn[0]); i++) {
        CHECK(run(&h, in, warn[i]) == SCRIPT_EXEC_OK);
        CHECK(strstr(h.diags, "warning: variable") != NULL);
    }
    const char *quiet[] = {"print err(sim.energy + c)\n", "print err(g(c))\n", "print err(h())\n", "E = 3keV; print err(sim.energy + E)\n"};
    for(size_t i = 0; i < sizeof(quiet) / sizeof(quiet[0]); i++) {
        CHECK(run(&h, in, quiet[i]) == SCRIPT_EXEC_OK);
        CHECK(h.diags[0] == '\0');
    }
    script_interp_free(in);
}

static void test_interp(void) {
    test_host h;
    script_interp *in = th_new(&h);

    CHECK(run(&h, in, "E_default = \"2 MeV\"\nE = E_default*2\nprint E\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "4000 keV\n");

    CHECK(run(&h, in, "E = 2 MeV; E = E*2; print E/1keV, dim(E)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "4000 energy\n");

    /* Legacy commands pass through untouched */
    CHECK(run(&h, in, "set ion 4He #4He is also known as \"a\"\nset sample \"6Li0.075 7Li0.925 O2\" 12000tfu Si 10000tfu\nadd fit range [200:449] [450:700]\nfit *calib*,fluence,thick1\nREM old comment\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.cmds, "set ion 4He\nset sample \"6Li0.075 7Li0.925 O2\" 12000tfu Si 10000tfu\nadd fit range [200:449] [450:700]\nfit *calib*,fluence,thick1\n");

    /* Expressions in arguments */
    CHECK(run(&h, in, "t = 30tfu\nset sample Au (2*t) Si 1000tfu\nsave spectra \"out_\" . sprintf(\"%g\", t/1tfu) . \".csv\"\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.cmds, "set sample Au <60 tfu> Si 1000tfu\nsave spectra <out_30.csv>\n");

    /* Flow control */
    CHECK(run(&h, in, "do for [th = 150:170:10] {\n  print th\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "150\n160\n170\n");
    CHECK(run(&h, in, "do for [E = 1MeV:2MeV:500keV] { print E }") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1000 keV\n1500 keV\n2000 keV\n");
    CHECK(run(&h, in, "do for [f in \"a.dat b.dat\"] { load_exp f }") == SCRIPT_EXEC_OK);
    CHECK_STR(h.cmds, "load_exp f\nload_exp f\n"); /* Bare words are not evaluated by the core */
    CHECK(run(&h, in, "do for [f in \"a.dat b.dat\"] { load_exp (f) }") == SCRIPT_EXEC_OK);
    CHECK_STR(h.cmds, "load_exp <a.dat>\nload_exp <b.dat>\n");
    CHECK(run(&h, in, "n = 0\nwhile (n < 10) {\n n = n + 1\n if (n == 3) { continue }\n if (n > 4) { break }\n print n\n}\nprint \"done\", n\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1\n2\n4\ndone 5\n");
    CHECK(run(&h, in, "x = 5\nif (x > 10) {\n print \"big\"\n} else if (x > 3) {\n print \"medium\"\n} else {\n print \"small\"\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "medium\n");
    CHECK(run(&h, in, "if (1) print \"one-liner\"\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "one-liner\n");
    CHECK(run(&h, in, "if (0) {\n print 1\n}\nelse {\n print 2\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "2\n");

    /* Strings */
    CHECK(run(&h, in, "s = \"hello world\"\nprint strlen(s), s[1:5], s[7:*], word(s, 2), words(s), strstrt(s, \"wor\"), trim(\"  x \") . \"|\"\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "11 hello world world 2 7 x|\n");
    CHECK(run(&h, in, "print sprintf(\"%05.1f|%d|%s|%x\", 3.14159, 42, 2MeV, 255)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "003.1|42|2000 keV|ff\n");
    CHECK(run(&h, in, "print \"a\" eq \"a\", \"a\" ne \"a\", 1 ? \"yes\" : \"no\", 2**-1, -2**2, 7 % 3\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1 0 yes 0.5 -4 1\n");
    CHECK(run(&h, in, "print value(2MeV, \"keV\"), sqrt(4 m^2)/1m, cos(60deg), atan(1)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "2000 2 0.5 45 deg\n");
    CHECK(run(&h, in, "print 2.5MeV == 2500keV, 1.7mm == 1700um, 1e15at/cm2 == 1tfu, value(1700um, \"mm\") == 1.7, \"2.5 MeV\" == 2.5e3keV\n") == SCRIPT_EXEC_OK); /* Same values, not just close */
    CHECK_STR(h.out, "1 1 1 1 1\n");
    CHECK(run(&h, in, "print pm(32.6167tfu, 0.242726tfu), \"|\", pm(2.0661e13, 6.3e10), \"|\", pm(2027keV, 1.234keV), \"|\", pm(1234567, 2345), \"|\", pm(2, 0)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "32.62 +/- 0.24 tfu | (2.0661 +/- 0.0063)e13 | 2027.0 +/- 1.2 keV | (1.2346 +/- 0.0023)e6 | 2 +/- 0\n");
    CHECK(run(&h, in, "print pm(1keV, 1tfu)\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "print pm(0.6667, 0.0021, \"%\"), \"|\", pm(2027keV, 1.234keV, \"MeV\"), \"|\", pm(32.6167tfu, 0.242726tfu, \"at/cm2\")\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "66.67 +/- 0.21 % | 2.0270 +/- 0.0012 MeV | (3.262 +/- 0.024)e16 at/cm2\n");
    CHECK(run(&h, in, "print pm(1keV, 1eV, \"%\")\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "print pm(1keV, 1eV, \"m\")\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "print result(1)\n") == SCRIPT_EXEC_ERROR); /* No host support */
    /* User functions */
    CHECK(run(&h, in, "sq(x) = x*x; hyp(a, b) = sqrt(sq(a) + sq(b)); fact(n) = n <= 1 ? 1 : n*fact(n - 1); x = 100; inc(x) = x + 1; E2() = 2MeV\n"
                      "print sq(3), hyp(3m, 4m) == 5m, fact(10), inc(1), x, E2() == 2000keV\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "9 1 3.6288e+06 2 100 1\n");
    CHECK(run(&h, in, "late(a) = a + later_var; later_var = 2; print late(1); later_var = 3; print late(1)\n") == SCRIPT_EXEC_OK); /* Evaluated at each call */
    CHECK_STR(h.out, "3\n4\n");
    CHECK(run(&h, in, "sq(x) = -x; print sq(3); undefine sq\n") == SCRIPT_EXEC_OK); /* Redefinition */
    CHECK_STR(h.out, "-3\n");
    CHECK(run(&h, in, "print sq(3)\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "print hyp(1)\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "sqrt(x) = x\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "inf(n) = inf(n + 1); print inf(1)\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "g(a, a) = a\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "g(a,) = a\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "print a\n") == SCRIPT_EXEC_ERROR); /* Parameters are not variables */
    CHECK(run(&h, in, "print err(1)\n") == SCRIPT_EXEC_ERROR); /* No host support */
    CHECK(run(&h, in, "eval \"q = 3\" . \"; print q*2\"\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "6\n");
    CHECK(run(&h, in, "z = 1\nundefine z\nprint exists(\"z\"), exists(\"q\")\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "0 1\n");

    /* Namespaces */
    h.sim_energy = 2000.0 * KEV;
    CHECK(run(&h, in, "print sim.energy, det[1].theta\nsim.energy = sim.energy * 1.5\nprint sim.energy\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "2000 keV 165 deg\n3000 keV\n");
    CHECK(run(&h, in, "print det[99].theta\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "no detector 99") != NULL);
    CHECK(run(&h, in, "sim = 3\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "sim.energy = 5deg\n") == SCRIPT_EXEC_ERROR);
    h.strict = 1;
    CHECK(run(&h, in, "sim.energy = 1MeV\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "strict") != NULL);
    h.strict = 0;

    /* Runtime errors */
    CHECK(run(&h, in, "print undefined_thing\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "test:1:7: error: undefined variable") != NULL);
    CHECK(run(&h, in, "x = 2MeV + 3deg\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "incompatible dimensions") != NULL);
    CHECK(run(&h, in, "print 1\nfail\nprint 2\n") == SCRIPT_EXEC_ERROR);
    CHECK_STR(h.out, "1\n");
    CHECK(run(&h, in, "exit error \"bad fit \" . 3\n") == SCRIPT_EXEC_EXIT_ERROR);
    CHECK(strstr(h.diags, "bad fit 3") != NULL);
    CHECK(run(&h, in, "print 1\nexit\nprint 2\n") == SCRIPT_EXEC_EXIT);
    CHECK_STR(h.out, "1\n");
    CHECK(run(&h, in, "break\n") == SCRIPT_EXEC_ERROR);

    /* Syntax errors are reported before anything runs */
    CHECK(run(&h, in, "print 1\nx = (2 + \nprint 3\nif (x { }\n") == SCRIPT_EXEC_ERROR);
    CHECK_STR(h.out, "");
    CHECK(h.n_errors == 2);
    CHECK(strstr(h.diags, "test:2:") != NULL);
    CHECK(strstr(h.diags, "test:4:") != NULL);
    CHECK(run(&h, in, "do for [i = 1:3] {\n print i\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "missing \"}\"") != NULL);
    CHECK(run(&h, in, "}\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "else { }\n") == SCRIPT_EXEC_ERROR);

    /* Line continuation: "\\" at the very end of a line */
    CHECK(run(&h, in, "x = 1 + \\\n    2\nprint x, \\\n  x*2\nset ion \\\r\n  4He\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "3 6\n");
    CHECK_STR(h.cmds, "set ion 4He\n");
    const char *spaced[] = {"x = 1 + \\ \n  2\n", "set ion \\\t\n  4He\n", "print 1 \\  "};
    for(size_t i = 0; i < sizeof(spaced) / sizeof(spaced[0]); i++) {
        CHECK(run(&h, in, spaced[i]) == SCRIPT_EXEC_ERROR);
        CHECK(strstr(h.diags, "remove the spaces") != NULL);
        CHECK_STR(h.cmds, "");
    }

    /* Recursion with a depth limit */
    FILE *f = fopen("recursive_test.jbs", "w");
    if(f) {
        fputs("depth = exists(\"depth\") ? depth + 1 : 1\nload recursive_test.jbs\n", f);
        fclose(f);
        script_interp_vars_clear(in);
        CHECK(run(&h, in, "load recursive_test.jbs\n") == SCRIPT_EXEC_ERROR);
        CHECK(strstr(h.diags, "nested too deeply") != NULL);
        const script_value *d = script_interp_var_get(in, "depth");
        CHECK(d && script_value_num(d) == SCRIPT_INTERP_DEPTH_MAX_DEFAULT - 1);
        remove("recursive_test.jbs");
    }
    script_interp_free(in);
}

static void test_parser_incomplete(void) {
    script_diag *d = NULL;
    const char *t = "if (1) {\n print 1\n";
    script_program *p = script_parse(t, strlen(t), "x", &d);
    CHECK(p->incomplete);
    script_program_free(p);
    script_diag_free(d);
    d = NULL;
    t = "if (1) {\n print 1\n}\n";
    p = script_parse(t, strlen(t), "x", &d);
    CHECK(!p->incomplete && d == NULL);
    script_program_free(p);
    t = "x = 1 + \\"; /* Interactive: the next line of input continues */
    p = script_parse(t, strlen(t), "x", &d);
    CHECK(p->incomplete);
    script_program_free(p);
    script_diag_free(d);
    d = NULL;
}

static void test_exact(void) {
    script_quantity q;
    CHECK(script_quantity_parse("2.5g/cm3", &q) == 0);
    CHECK(q.value == 2500.0); /* Exact, like JIBAL's g/cm3 */
    CHECK(script_quantity_parse("2027keV", &q) == 0);
    CHECK(q.value == 2027.0 * (1.602176634e-19 * 1e3));
    CHECK(script_quantity_parse("12mm", &q) == 0);
    CHECK(q.value == 12.0 * 1e-3);
    char buf[128];
    script_quantity in = {2027.0 * KEV / 3.0, script_dim_energy};
    script_quantity_format_exact(in, buf, sizeof(buf));
    CHECK(script_quantity_parse(buf, &q) == 0);
    CHECK(q.value == in.value);
    CHECK(script_dim_equal(q.dim, script_dim_energy));
    in = (script_quantity) {0.1234567, script_dim_none};
    script_quantity_format_exact(in, buf, sizeof(buf));
    CHECK_STR(buf, "0.1234567");
    in = (script_quantity) {3e-21, script_dim_density};
    script_quantity_format_exact(in, buf, sizeof(buf));
    CHECK(script_quantity_parse(buf, &q) == 0 && q.value == in.value && script_dim_equal(q.dim, script_dim_density));
}

static void test_eval_word_and_names(void) {
    test_host h;
    script_interp *in = th_new(&h);
    run(&h, in, "t = 500tfu");
    script_value v;
    char err[SCRIPT_ERR_LEN];
    CHECK(script_interp_eval_word(in, "2*t", &v, err) == 0);
    CHECK_CLOSE(script_value_num(&v), 1000.0 * 1e19);
    script_value_free(&v);
    h.n_errors = 0;
    CHECK(script_interp_eval_word(in, "t2", &v, err) != 0);
    CHECK(strstr(err, "t2") != NULL);
    CHECK(h.n_errors == 0); /* Quiet */
    script_diag *d = NULL;
    const char *text = "x = 1\nprint x + y\ndo for [i=1:2] { print i }\nif (exists(\"z\")) { print z }\nprint sim.energy, true, t\n";
    script_program *prog = script_parse(text, strlen(text), NULL, &d);
    CHECK(prog && !d);
    script_names *names = script_names_new();
    script_names_add_program(names, prog);
    for(size_t i = 0; prog && i < prog->body->n_stmts; i++) {
        script_names_check_stmt(in, names, prog->body->stmts[i], NULL, &d);
    }
    CHECK(script_diag_count(d, SCRIPT_DIAG_ERROR) == 1);
    CHECK(d && strstr(d->msg, "\"y\"") && d->loc.line == 2);
    CHECK(script_names_known(in, names, "i") && script_names_known(in, names, "z") && !script_names_known(in, names, "y"));
    script_diag_free(d);
    script_names_free(names);
    script_program_free(prog);
    d = NULL; /* Namespace names are not variables, parameters or functions */
    text = "sim = 1\ndet += 1\ndo for [sim in [1]] { }\nsim(x) = x\nf(det) = det\nfunction g(sim) = {\n}\n";
    prog = script_parse(text, strlen(text), NULL, &d);
    CHECK(prog && !d);
    names = script_names_new();
    script_names_add_program(names, prog);
    for(size_t i = 0; prog && i < prog->body->n_stmts; i++) {
        script_names_check_stmt(in, names, prog->body->stmts[i], NULL, &d);
    }
    CHECK(script_diag_count(d, SCRIPT_DIAG_ERROR) == 6);
    script_diag_free(d);
    script_names_free(names);
    script_program_free(prog);
    const char *bad[] = {"sim = 1\n", "do for [det = 1:2] { }\n", "do for [sim in [1]] { }\n", "sim(x) = x\n", "f(det) = det\n", "function g() = {\n  sim = 1\n}\ng()\n"};
    for(size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++) {
        CHECK(run(&h, in, bad[i]) == SCRIPT_EXEC_ERROR);
        if(!strstr(h.diags, "is a reserved name (namespace)")) {
            fprintf(stderr, "%s: got \"%s\"\n", bad[i], h.diags);
            CHECK(0);
        }
    }
    script_interp_free(in);
}

static int th_uncertainty_eval(void *ctx, script_interp *in, const script_expr *e, script_value *out, char *err) { /* Evaluates the expression several times, like err() */
    (void)ctx; (void)err;
    for(int i = 0; i < 3; i++) {
        script_value v;
        if(script_interp_eval(in, e, &v)) {
            return -1;
        }
        script_value_free(&v);
    }
    *out = script_value_number(1.0 * KEV, script_dim_energy);
    return 0;
}

static int count_str(const char *s, const char *sub) {
    int n = 0;
    for(const char *p = strstr(s, sub); p; p = strstr(p + 1, sub)) {
        n++;
    }
    return n;
}

static void test_functions(void) {
    test_host h;
    memset(&h, 0, sizeof(h));
    script_host host = {.ctx = &h, .command = th_command, .ns_is_root = th_is_root, .ns_get = th_get, .ns_set = th_set, .output = th_output, .diagnostic = th_diag, .uncertainty = th_uncertainty_eval};
    script_interp *in = script_interp_new(&host);

    /* Locals, loops and return */
    CHECK(run(&h, in, "x = 10\nfunction f(n) = {\n  x = 1\n  do for [i = 1:n] {\n    x = x*i\n  }\n  return x\n}\nprint f(5), x, exists(\"i\")\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "120 10 0\n");
    CHECK(run(&h, in, "count = 0\nfunction inc() = {\n  count = count + 100\n  global count\n  count = count + 1\n}\ninc()\ninc()\nprint count\n") == SCRIPT_EXEC_OK); /* "global" is for the whole function */
    CHECK_STR(h.out, "202\n");
    CHECK(run(&h, in, "function first(n) = {\n  do for [i = 1:10] {\n    do for [j = 1:10] {\n      if(i*j == n) { return i . \"x\" . j }\n    }\n  }\n  return \"none\"\n}\n"
                      "function upto(n) = {\n  k = 0\n  while(1) {\n    k = k + 1\n    if(k >= n) { break }\n  }\n  return k\n}\n"
                      "do for [m = 1:2] {\n  print first(6), upto(3), first(1000)\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1x6 3 none\n1x6 3 none\n");
    CHECK(run(&h, in, "function fact(n) = {\n  if(n <= 1) { return 1 }\n  return n*fact(n - 1)\n}\nprint fact(10)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "3.6288e+06\n");
    CHECK(run(&h, in, "function down(n) = {\n  down(n + 1)\n}\ndown(1)\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "function calls nested too deeply (maximum is 100)") != NULL);
    CHECK(run(&h, in, "g(n) = g(n + 1)\nprint g(1)\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "function calls nested too deeply") != NULL);
    CHECK(run(&h, in, "function deep(n) = {\n  if(n <= 1) { return 1 }\n  return 1 + deep(n - 1)\n}\nprint deep(100)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "100\n");
    CHECK(run(&h, in, "print deep(101)\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "function brk() = {\n  break\n}\ndo for [i = 1:2] {\n  brk()\n}\n") == SCRIPT_EXEC_ERROR); /* Not the caller's loop */

    /* Without a value, called as a statement */
    CHECK(run(&h, in, "function hello(who) = {\n  print \"hello\", who\n  return\n  print \"not here\"\n}\nhello(\"you\")\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "hello you\n");
    CHECK(run(&h, in, "x = hello(\"me\")\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "did not return a value") != NULL);
    CHECK(run(&h, in, "nofunc(1)\n") == SCRIPT_EXEC_ERROR);

    /* Commands, parameters can be assigned */
    CHECK(run(&h, in, "function scan(a, b) = {\n  b = b + 10\n  do for [th = a:b:10] {\n    set det theta (th)\n  }\n}\nscan(150, 160)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.cmds, "set det theta <150>\nset det theta <160>\nset det theta <170>\n");

    /* Redefinition, also of a function while it runs */
    CHECK(run(&h, in, "sq(x) = x*x\nfunction sq(x) = {\n  return -x\n}\nprint sq(3)\nsq(x) = x*x\nprint sq(3)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "-3\n9\n");
    CHECK(run(&h, in, "function self() = {\n  global self\n  undefine self\n  return 5\n}\nprint self()\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "5\n");
    CHECK(run(&h, in, "print self()\n") == SCRIPT_EXEC_ERROR);

    /* exit in a function stops the script */
    CHECK(run(&h, in, "function stop() = {\n  exit\n}\nstop()\nprint 1\n") == SCRIPT_EXEC_EXIT);
    CHECK_STR(h.out, "");
    CHECK(h.diags[0] == '\0');
    CHECK(run(&h, in, "function bad() = {\n  exit error \"bad\"\n}\ndo for [i = 1:2] {\n  x = bad()\n}\nprint 1\n") == SCRIPT_EXEC_EXIT_ERROR);
    CHECK_STR(h.out, "");

    /* Loaded scripts run at the top level */
    FILE *file = fopen("function_load_test.jbs", "w");
    if(file) {
        fputs("loaded = 7\n", file);
        fclose(file);
        CHECK(run(&h, in, "function ld() = {\n  load function_load_test.jbs\n  return exists(\"loaded\")\n}\nprint ld(), loaded\n") == SCRIPT_EXEC_OK);
        CHECK_STR(h.out, "1 7\n"); /* Global */
        remove("function_load_test.jbs");
    }

    /* err() and result() need pure functions */
    h.sim_energy = 2000.0 * KEV;
    CHECK(run(&h, in, "function e2() = {\n  e = sim.energy\n  print \"e2\"\n  return 2*e\n}\nprint result(e2())\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "e2\n4000.0 +/- 1.0 keV\n"); /* Printed once, local e is not a constant */
    CHECK(h.diags[0] == '\0');
    CHECK(run(&h, in, "function r(n) = {\n  if(n <= 0) { return sim.energy }\n  return r(n - 1)\n}\nprint err(r(3))\n") == SCRIPT_EXEC_OK);
    CHECK(run(&h, in, "n_calls = 0\nfunction side() = {\n  global n_calls\n  n_calls = n_calls + 1\n  return sim.energy\n}\nprint result(side())\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "function side is not pure: assignment to global variable \"n_calls\" at test:4") != NULL);
    CHECK(run(&h, in, "print n_calls\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "0\n"); /* Did not run */
    CHECK(run(&h, in, "k = 1\nprint err(sim.energy*k++)\n") == SCRIPT_EXEC_ERROR); /* Increments in err() */
    CHECK(strstr(h.diags, "\"++\" changes \"k\"") != NULL);
    CHECK(run(&h, in, "print k\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1\n");
    CHECK(run(&h, in, "function cnt() = {\n  global k\n  k++\n  return sim.energy\n}\nprint err(cnt())\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "function cnt is not pure: assignment to global variable \"k\"") != NULL);
    CHECK(run(&h, in, "function loc(m) = {\n  m++\n  l = [0]\n  l[1]++\n  j = l[1]++\n  return sim.energy*(m + j)\n}\ninc(m) = sim.energy*m++\nprint result(loc(1)), result(inc(1))\n") == SCRIPT_EXEC_OK); /* Locals and parameters are fine */
    CHECK_STR(h.out, "6000.0 +/- 1.0 keV 2000.0 +/- 1.0 keV\n");
    CHECK(run(&h, in, "function cmd() = {\n  set energy 1MeV\n  return sim.energy\n}\nwrap(x) = x*cmd()\nprint err(wrap(2))\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "function cmd is not pure: command \"set\" at test:2 (called from wrap at test:5)") != NULL);
    CHECK_STR(h.cmds, "");
    CHECK(run(&h, in, "function nsw() = {\n  sim.energy = 1MeV\n  return 1\n}\nprint err(nsw())\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "assignment to a member of \"sim\"") != NULL);
    const char **texts;
    int *pure;
    size_t n = script_interp_function_list(in, &texts, &pure);
    int n_impure = 0;
    for(size_t i = 0; i < n; i++) {
        if(strcmp(texts[i], "function e2() = { ... }") == 0) {
            CHECK(pure[i]);
        }
        n_impure += !pure[i];
    }
    CHECK(n_impure == 9); /* inc scan stop bad ld side cmd wrap nsw */
    free(texts);
    free(pure);

    /* Syntax */
    const char *bad[] = {"return 1\n", "global x\n", "function f() = {\n  g() = 1\n}\n", "function f() = {\n  function g() = {\n  }\n}\n", "function f(a) = {\n  global a\n}\n", "function f() = 1\n", "function f() {\n}\n", "function if() = {\n}\n"};
    for(size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++) {
        CHECK(run(&h, in, bad[i]) == SCRIPT_EXEC_ERROR);
    }
    CHECK(run(&h, in, "function sqrt(x) = {\n  return x\n}\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "both = 1\nboth(x) = x\n") == SCRIPT_EXEC_ERROR); /* Variables and functions share names */
    CHECK(strstr(h.diags, "is a variable") != NULL);
    CHECK(run(&h, in, "undefine both\nboth(x) = x\nboth = 1\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "is a function") != NULL);
    CHECK(run(&h, in, "do for [both = 1:2] { }\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "function loc(both) = {\n  return both*2\n}\nprint loc(2)\n") == SCRIPT_EXEC_OK); /* Parameters and locals can */
    CHECK_STR(h.out, "4\n");
    const char *spaced[] = {"print sqrt (4)\n", "sq2 (x) = x*x\n", "function sq3 (x) = {\n  return x\n}\n"}; /* Always f(x) */
    for(size_t i = 0; i < sizeof(spaced) / sizeof(spaced[0]); i++) {
        CHECK(run(&h, in, spaced[i]) == SCRIPT_EXEC_ERROR);
        CHECK(strstr(h.diags, "no space is allowed before \"(\"") != NULL);
    }
    script_interp_free(in);
}

static void test_lists(void) {
    test_host h;
    memset(&h, 0, sizeof(h));
    script_host host = {.ctx = &h, .command = th_command, .ns_is_root = th_is_root, .ns_get = th_get, .ns_set = th_set, .output = th_output, .diagnostic = th_diag, .uncertainty = th_uncertainty_eval};
    script_interp *in = script_interp_new(&host);
    CHECK(run(&h, in, "th = [150deg, 160deg, 170deg]\nprint th, th[1], th[2:3], th[2:*], th[3:2], [], [\"a\", [1]]\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[150 deg, 160 deg, 170 deg] 150 deg [160 deg, 170 deg] [160 deg, 170 deg] [] [] [\"a\", [1]]\n");
    CHECK(run(&h, in, "th[2] = 165deg\nth = th . [175deg]\nr = [[1, 2], [3, 4]]\nr[2][1] = 5\nprint th, r, r[2][1], [1, 2][2]\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[150 deg, 165 deg, 170 deg, 175 deg] [[1, 2], [5, 4]] 5 2\n");
    CHECK(run(&h, in, "print [1000eV] == [1keV], [1, \"a\"] == [1, \"a\"], [1] != [1, 1], [1] eq [1], [[1]] == [[2]], [1] == [\"1\"]\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1 1 1 1 0 0\n");
    CHECK(run(&h, in, "do for [t in th[1:2]] {\n  print t + 1deg\n}\ndo for [w in \"a b\"] {\n  print w\n}\ndo for [x in []] {\n  print x\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "151 deg\n166 deg\na\nb\n"); /* Elements keep units, strings are words */
    CHECK(run(&h, in, "print len(th), len(\"abc\"), range(1, 3), range(1MeV, 2MeV, 500keV), range(3, 1), sum(th), mean([1, 2]), sum([]), min(th), max([3, 1, 2])\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "4 3 [1, 2, 3] [1000 keV, 1500 keV, 2000 keV] [] 660 deg 1.5 0 150 deg 3\n");
    CHECK(run(&h, in, "print find(th, 170deg), find(th, 1), find([\"a\", \"b\"], \"b\"), split(\"a  b\"), split(\"a,,b\", \",\"), join([\"a\", 1keV]), join(split(\"x y\"), \"-\")\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "3 0 2 [\"a\", \"b\"] [\"a\", \"\", \"b\"] a 1 keV x-y\n");
    CHECK(run(&h, in, "x = 1\nx += 5\nx *= 2\nx -= 1\nx /= 2\nx %= 4\ns = \"a\"\ns .= \"b\"\nr = [1, 2]\nr[2] += 10\nr .= [3]\nE = 1MeV\nE += 500keV\nprint x, s, r, E\n") == SCRIPT_EXEC_OK); /* Compound assignments */
    CHECK_STR(h.out, "1.5 ab [1, 12, 3] 1500 keV\n");
    CHECK(run(&h, in, "i = 1\ni++\ni++\ni--\nn = \"5\"\nn++\nr[2]--\nprint i, n, r, 1++2\n") == SCRIPT_EXEC_OK); /* Integers only, also strings */
    CHECK_STR(h.out, "2 6 [1, 11, 3] 3\n");
    CHECK(run(&h, in, "x = 1.5\nx++\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "++ needs an integer (x is 1.5)") != NULL);
    CHECK(run(&h, in, "E = 1keV\nE--\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "s = \"a\"\ns++\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "(s is \"a\")") != NULL);
    CHECK(run(&h, in, "undefined_y++\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "n = 5\nprint(n++)\nx = n++ + 1\ny = n+++1\nz = n-- - 1\nq = [1, 2]\nprint n, x, y, z, q[1]++, q, 1++2\n") == SCRIPT_EXEC_OK); /* In expressions, as in C */
    CHECK_STR(h.out, "5\n7 7 8 7 1 [2, 2] 3\n");
    CHECK(run(&h, in, "i = 0\nwhile(i++ < 3) {\n  print i\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1\n2\n3\n");
    CHECK(run(&h, in, "x = 1\nprint x++2\n") == SCRIPT_EXEC_ERROR); /* (x++) 2 */
    CHECK(run(&h, in, "x = 1.5\nprint x++\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "undefined_y += 1\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "x = 1\nx += 1m\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "print 1 += 2\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "a = append([], 1)\nprint append(a, \"x\", [2]), a\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[1, \"x\", [2]] [1]\n");

    /* Copies: a function changes its own copy, or the global with "global" */
    CHECK(run(&h, in, "l = [1, 2]\nfunction f(x) = {\n  x[1] = 9\n  return x\n}\nfunction g() = {\n  global l\n  l[2] = 8\n}\nm = l\nm[1] = 7\nprint f(l), l\ng()\nprint l, m\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[9, 2] [1, 2]\n[1, 8] [7, 2]\n");
    CHECK(run(&h, in, "set det theta th[1]\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.cmds, "set det theta th[1]\n");

    const char *bad[][2] = {
        {"print th + 1deg\n", "\"+\" can not be used with a list"},
        {"print th < th\n", "\"<\" can not be used with a list"},
        {"print -th\n", "\"-\" can not be used with a list"},
        {"if(th) {\n}\n", "a list can not be used as a condition"},
        {"print \"a\" . th\n", "joins two lists or two strings"},
        {"print th == 1\n", "a list can only be compared to a list"},
        {"print th[0]\n", "index 0 is out of range (list has 4 elements)"},
        {"print th[5]\n", "index 5 is out of range"},
        {"print th[2:6]\n", "slice 2:6 is out of range"},
        {"th[5] = 1\n", "index 5 is out of range"},
        {"th[1:2] = 1\n", "a slice can not be assigned to"},
        {"x = 1\nx[1] = 2\n", "only elements of a list can be assigned to (got number)"},
        {"print sqrt(th)\n", "expected a number, got a list"},
        {"print sum([1, 1m])\n", "sum: elements must have the same dimension (element 2 differs from the first)"},
        {"print mean([])\n", "mean: empty list"},
        {"print max([])\n", "max: empty list"},
        {"print len(1)\n", "len: needs a list or a string (got number)"},
        {"print range(1MeV, 2MeV)\n", "needs an explicit step"},
        {"print split(\"a\", \"\")\n", "separator can not be empty"},
        {"print sim[th].energy\n", "an index can not be a list"},
        {"sim.energy = th\n", "a list can not be assigned to sim"},
        {"print result(th)\n", "expected a number, got a list"},
        {"print [1,]\n", "expected a value"},
        {"print append(1, 2)\n", "append: needs a list (got number)"},
    };
    for(size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++) {
        CHECK(run(&h, in, bad[i][0]) == SCRIPT_EXEC_ERROR);
        if(!strstr(h.diags, bad[i][1])) {
            fprintf(stderr, "%s: got \"%s\", expected \"%s\"\n", bad[i][0], h.diags, bad[i][1]);
            CHECK(0);
        }
    }
    h.sim_energy = 2000.0 * KEV;
    CHECK(run(&h, in, "e = [sim.energy, 1]\nf() = [sim.energy, 2][1]\nprint result(f())\n") == SCRIPT_EXEC_OK); /* Elements in err() */
    CHECK_STR(h.out, "2000.0 +/- 1.0 keV\n");
    script_interp_free(in);
}

static int var_kind(script_interp *in, const char *name) { /* script_list_kind, -1 if not a list */
    const script_value *v = script_interp_var_get(in, name);
    return v && v->type == SCRIPT_VALUE_LIST ? script_value_data(v)->kind : -1;
}

static int list_nums(const script_value *l, const double *x, size_t n) { /* Elements of l are numbers x */
    if(script_value_data(l)->n != n) {
        return 0;
    }
    for(size_t i = 0; i < n; i++) {
        script_value tmp;
        const script_value *e = script_list_item(script_value_data(l), i, &tmp);
        if(e->type != SCRIPT_VALUE_NUMBER || script_value_num(e) != x[i] || signbit(script_value_num(e)) != signbit(x[i])) {
            return 0;
        }
    }
    return 1;
}

static void test_packed_lists(void) { /* Numbers with one dimension in the narrowest kind that fits, widened when needed */
    script_value b = script_value_list();
    script_value_list_append(&b, script_value_dimensionless(0));
    script_value_list_append(&b, script_value_dimensionless(255));
    CHECK(script_value_data(&b)->kind == SCRIPT_LIST_BYTES);
    script_value c = script_value_copy(&b);
    script_list_set(&c, 0, script_value_dimensionless(256)); /* Own copy, widened */
    double b0[] = {0, 255}, c0[] = {256, 255};
    CHECK(script_value_data(&b)->kind == SCRIPT_LIST_BYTES && list_nums(&b, b0, 2));
    CHECK(script_value_data(&c)->kind == SCRIPT_LIST_INT32 && list_nums(&c, c0, 2));
    script_value_list_append(&c, script_value_dimensionless(-2147483648.0));
    script_value_list_append(&c, script_value_dimensionless(2147483647.0));
    CHECK(script_value_data(&c)->kind == SCRIPT_LIST_INT32);
    script_value_list_append(&c, script_value_dimensionless(2147483648.0));
    double c1[] = {256, 255, -2147483648.0, 2147483647.0, 2147483648.0};
    CHECK(script_value_data(&c)->kind == SCRIPT_LIST_DOUBLES && list_nums(&c, c1, 5));
    script_value z = script_value_copy(&b);
    script_value_list_append(&z, script_value_dimensionless(-0.0)); /* Not an integer in storage: the sign would be lost */
    script_value_list_append(&z, script_value_dimensionless(0.5));
    double z0[] = {0, 255, -0.0, 0.5};
    CHECK(script_value_data(&z)->kind == SCRIPT_LIST_DOUBLES && list_nums(&z, z0, 4));
    script_value e = script_value_list();
    script_value_list_append(&e, script_value_number(1.0, script_dim_energy));
    script_value_list_append(&e, script_value_number(2.0, script_dim_energy));
    CHECK(script_value_data(&e)->kind == SCRIPT_LIST_BYTES); /* Integers with a dimension */
    script_value_list_append(&e, script_value_dimensionless(3.0)); /* Another dimension: values */
    script_value tmp;
    const script_value *e1 = script_list_item(script_value_data(&e), 1, &tmp);
    CHECK(script_value_data(&e)->kind == SCRIPT_LIST_VALUES && e1 != &tmp && script_value_num(e1) == 2.0 && script_dim_equal(script_value_dim(e1), script_dim_energy));
    script_value d = script_value_list(); /* Same elements in any kind are equal */
    script_value_list_append(&d, script_value_dimensionless(0.5));
    script_value_list_append(&d, script_value_dimensionless(255));
    script_list_set(&d, 0, script_value_dimensionless(0));
    script_value v = script_value_list();
    script_value_list_append(&v, script_value_string("x"));
    script_list_set(&v, 0, script_value_dimensionless(0));
    script_value_list_append(&v, script_value_dimensionless(255));
    CHECK(script_value_data(&d)->kind == SCRIPT_LIST_DOUBLES && script_value_data(&v)->kind == SCRIPT_LIST_VALUES);
    CHECK(script_value_equal(&b, &d) && script_value_equal(&d, &v) && script_value_equal(&v, &b));
    script_list_set(&b, 1, script_value_string("a")); /* Strings: values */
    CHECK(script_value_data(&b)->kind == SCRIPT_LIST_VALUES && strcmp(script_value_str(script_list_item(script_value_data(&b), 1, &tmp)), "a") == 0);
    script_value m = script_value_list();
    script_value_list_append(&m, script_value_string("a")); /* An empty list is decided again by its first element */
    script_value_free(script_list_item_mut(&m, 0));
    script_value_data(&m)->n = 0;
    script_value_list_append(&m, script_value_dimensionless(7.0));
    CHECK(script_value_data(&m)->kind == SCRIPT_LIST_BYTES);
    *script_list_item_mut(&m, 0) = script_value_string("b"); /* To change in place: values */
    CHECK(script_value_data(&m)->kind == SCRIPT_LIST_VALUES && strcmp(script_value_str(script_list_item(script_value_data(&m), 0, &tmp)), "b") == 0);
    script_value vals[] = {b, c, z, e, d, v, m};
    for(size_t i = 0; i < sizeof(vals) / sizeof(vals[0]); i++) {
        script_value_free(&vals[i]);
    }

    test_host h;
    script_interp *in = th_new(&h);
    CHECK(run(&h, in, "a = [1, 2, 3]\nb = a\nb[2] = 20\nc = a[2:3]\nd = []\nd .= [1 keV]\nd = append(d, 2 keV)\ne = [[1, 2], [3]]\nf = [1, \"a\"]\ng = a . [4]\nprint a, b, c, d, e, f, g\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[1, 2, 3] [1, 20, 3] [2, 3] [1 keV, 2 keV] [[1, 2], [3]] [1, \"a\"] [1, 2, 3, 4]\n");
    CHECK(var_kind(in, "a") == SCRIPT_LIST_BYTES && var_kind(in, "b") == SCRIPT_LIST_BYTES && var_kind(in, "c") == SCRIPT_LIST_BYTES && var_kind(in, "g") == SCRIPT_LIST_BYTES);
    CHECK(var_kind(in, "d") == SCRIPT_LIST_DOUBLES && var_kind(in, "e") == SCRIPT_LIST_VALUES && var_kind(in, "f") == SCRIPT_LIST_VALUES); /* keV in SI is not an integer */
    CHECK(run(&h, in, "e[1][2] = 5\nb[1] = 1 keV\nd[2] = \"x\"\nprint e, b, d, a == [1, 2, 3], b == [1 keV, 20, 3]\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[[1, 5], [3]] [1 keV, 20, 3] [1 keV, \"x\"] 1 1\n");
    CHECK(var_kind(in, "a") == SCRIPT_LIST_BYTES && var_kind(in, "b") == SCRIPT_LIST_VALUES && var_kind(in, "d") == SCRIPT_LIST_VALUES && var_kind(in, "e") == SCRIPT_LIST_VALUES);
    CHECK(run(&h, in, "s = 0\ndo for [x in a] {\n    s += x\n}\nprint s, sum(a), mean(a), min(a), max(a), find(a, 3), join(a, \"-\"), len(a), a[3], a[2]++, a\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "6 6 2 1 3 3 1-2-3 3 3 2 [1, 3, 3]\n");
    CHECK(var_kind(in, "a") == SCRIPT_LIST_BYTES);
    CHECK(run(&h, in, "w = string_bytes(\"ab\")\nw[1] += 1000\nk = [-1, 70000]\nprint w, k\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[1097, 98] [-1, 70000]\n");
    CHECK(var_kind(in, "w") == SCRIPT_LIST_INT32 && var_kind(in, "k") == SCRIPT_LIST_INT32);
    CHECK(run(&h, in, "x = a[1][1]\n") == SCRIPT_EXEC_ERROR); /* Elements of packed lists are numbers */
    check_diag(&h, "a[1][1]", "only strings and lists can be indexed (got number)");
    CHECK(run(&h, in, "a[1][1] = 2\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "a[1][1] = 2", "only elements of a list can be assigned to (got number)");
    CHECK(run(&h, in, "y = a[1].name\n") == SCRIPT_EXEC_ERROR);
    script_interp_free(in);
}

static char *str_printf(const char *fmt, ...) { /* Allocated */
    va_list ap;
    va_start(ap, fmt);
    int n = vsnprintf(NULL, 0, fmt, ap);
    va_end(ap);
    char *s = malloc((size_t)n + 1);
    va_start(ap, fmt);
    vsnprintf(s, (size_t)n + 1, fmt, ap);
    va_end(ap);
    return s;
}

static void test_records(void) {
    test_host h;
    memset(&h, 0, sizeof(h));
    script_host host = {.ctx = &h, .command = th_command, .ns_is_root = th_is_root, .ns_get = th_get, .ns_set = th_set, .output = th_output, .diagnostic = th_diag, .uncertainty = th_uncertainty_eval};
    script_interp *in = script_interp_new(&host);
    CHECK(run(&h, in, "p = {name: \"Au\", E: 2MeV, th: [150deg, 160deg]}\nprint p, p.name, p.th[2], fields(p)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "{name: \"Au\", E: 2000 keV, th: [150 deg, 160 deg]} Au 160 deg [\"name\", \"E\", \"th\"]\n");
    CHECK(run(&h, in, "q = p\nq.E *= 2\nq.th[1] = 155deg\nq.th .= [170deg]\nprint p.E, p.th, q.E, q.th\n") == SCRIPT_EXEC_OK); /* Copies are independent */
    CHECK_STR(h.out, "2000 keV [150 deg, 160 deg] 4000 keV [155 deg, 160 deg, 170 deg]\n");
    CHECK(run(&h, in, "print {a: 1, b: 2} == {b: 2, a: 1}, {a: 1} == {a: 2}, {a: 1} != {b: 1}, {a: [1]} == {a: [1]}, [{a: 1}] == [{a: 1}]\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1 0 1 1 1\n");
    CHECK(run(&h, in, "function f(r) = {\n  r.E = 1keV\n  return r\n}\nx = f(p)\nprint x.E, p.E\n") == SCRIPT_EXEC_OK); /* Arguments are values */
    CHECK_STR(h.out, "1 keV 2000 keV\n");
    CHECK(run(&h, in, "l = [{v: 1}, {v: 2}]\nm = l\nm[2].v++\nn = {inner: {v: 7}}\nk = n\nk.inner.v = 8\nprint l, m, n.inner.v, k.inner.v\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[{v: 1}, {v: 2}] [{v: 1}, {v: 3}] 7 8\n");
    CHECK(run(&h, in, "s = [1]\nt = s\ns = append(s, 2)\ns .= [3]\nu = s\nu = append(u, u)\nprint t, s, u\n") == SCRIPT_EXEC_OK); /* Appending in place keeps copies */
    CHECK_STR(h.out, "[1] [1, 2, 3] [1, 2, 3, [1, 2, 3]]\n");
    CHECK(run(&h, in, "s = []\ndo for [i in range(1, 3)] {\n  s = append(s, {i: i})\n  s[i].i *= 10\n}\nt = 0\ndo for [c in s] {\n  t += c.i\n}\nprint t, find(s, {i: 20})\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "60 2\n");
    CHECK(run(&h, in, "function g() = {\n  global gr\n  gr.v = 5\n}\ngr = {v: 1}\ng()\nprint gr\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "{v: 5}\n");
    const char *bad[][2] = {
        {"print {}\n", "a record needs at least one field"},
        {"print {a: 1, a: 2}\n", "field \"a\" is given twice"},
        {"print p.mass\n", "no field \"mass\" in the record (fields: name, E, th)"},
        {"p.mass = 1\n", "no field \"mass\""},
        {"x = 1\nprint x.a\n", "only records have fields (got number)"},
        {"print p + 1\n", "can not be used with a record"},
        {"if(p) {\n}\n", "a record can not be used as a condition"},
        {"print p * 2keV\n", "can not be used with a record"},
        {"print sin(p)\n", "record"},
        {"print fields(1)\n", "fields: needs a record (got number)"},
        {"sim.energy = p\n", "record"},
    };
    for(size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++) {
        CHECK(run(&h, in, bad[i][0]) == SCRIPT_EXEC_ERROR);
        if(!strstr(h.diags, bad[i][1])) {
            fprintf(stderr, "%s: got \"%s\", expected \"%s\"\n", bad[i][0], h.diags, bad[i][1]);
            CHECK(0);
        }
    }
    script_interp_free(in);
}

static void test_files(void) {
    test_host h;
    memset(&h, 0, sizeof(h));
    script_host host = {.ctx = &h, .command = th_command, .ns_is_root = th_is_root, .ns_get = th_get, .ns_set = th_set, .output = th_output, .diagnostic = th_diag, .uncertainty = th_uncertainty_eval};
    script_interp *in = script_interp_new(&host);
    CHECK(run(&h, in, "print(1, 2keV, \"a\")\nprint (3), 4\nprint (5) + 1, 6\nprint()\n") == SCRIPT_EXEC_OK); /* print(a, b) */
    CHECK_STR(h.out, "1 2 keV a\n3 4\n6 6\n\n");
    CHECK(run(&h, in, "print sprintf('a\\tb\\\\c C:\\data\\x%d.dat', 3)\n") == SCRIPT_EXEC_OK); /* \t and \\ in formats, other backslashes are kept */
    CHECK_STR(h.out, "a\tb\\c C:\\data\\x3.dat\n");
    CHECK(run(&h, in, "s = \"a\\tb\\nc\\\\d\\\"e\\r\"\nprint string_bytes(s), strlen('C:\\new\\d''x')\n") == SCRIPT_EXEC_OK); /* Escapes in double quotes, single quotes as written */
    CHECK_STR(h.out, "[97, 9, 98, 10, 99, 92, 100, 34, 101, 13] 10\n");
    CHECK(run(&h, in, "x = \"C:\\data\"\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "unknown escape", "unknown escape in a string");
    check_diag(&h, "unknown escape", "test:1:8:");

    const char *tmp = getenv("TMPDIR");
    char *path = str_printf("%s/jabs_script_core_test_XXXXXX", tmp && *tmp ? tmp : "/tmp");
    int fd = mkstemp(path);
    CHECK(fd >= 0);
    close(fd);
    char *script = str_printf("f = fopen(\"%s\", \"w\")\nn = fprintf(f, \"%%g,%%s\\n\", 1.5, \"x\")\nfprint(f, 1keV, [1, 2], \"b\")\nfclose(f)\ng = fopen(\"%s\", \"a\")\nfprint(g)\nfclose(g)\nprint n, f, g\n", path, path);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "6 1 2\n");
    FILE *f = fopen(path, "r");
    char content[256] = "";
    CHECK(f && fread(content, 1, sizeof(content) - 1, f) > 0);
    if(f) {
        fclose(f);
    }
    CHECK_STR(content, "1.5,x\n1 keV [1, 2] b\n\n");
    const char *bad[][2] = {
        {"fprint(f, 1)\n", "1 is not an open file"}, /* Closed, handles are not reused */
        {"fprintf(7, \"x\")\n", "7 is not an open file"},
        {"x = fopen(\"/nonexistent_dir/x\", \"w\")\n", "can not open"},
        {"x = fopen(\"x\", \"r\")\n", "mode is \"w\""},
        {"print err(fprint(1, sim.energy))\n", "err: fprint() writes a file"},
        {"w(x) = fprint(1, x) + x\nprint result(w(1))\n", "function w is not pure: fprint() writes a file"},
    };
    for(size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++) {
        CHECK(run(&h, in, bad[i][0]) == SCRIPT_EXEC_ERROR);
        if(!strstr(h.diags, bad[i][1])) {
            fprintf(stderr, "%s: got \"%s\", expected \"%s\"\n", bad[i][0], h.diags, bad[i][1]);
            CHECK(0);
        }
    }
    free(script);
    script = str_printf("r = fopen(\"%s\", \"w\")\n", path); /* Closed by reset */
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK);
    CHECK(script_interp_files_close(in) == 1);
    CHECK(script_interp_files_close(in) == 0);
    CHECK(run(&h, in, "fprint(r, 1)\n") == SCRIPT_EXEC_ERROR);
    free(script);
    script = str_printf("k = fopen(\"%s\", \"w\")\n", path); /* Left open: closed when the interpreter is freed */
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK);
    free(script);
    script_interp_free(in);
    unlink(path);
    free(path);
}

static void write_text(const char *dir, const char *name, const char *text) {
    char *path = str_printf("%s/%s", dir, name);
    FILE *f = fopen(path, "w");
    CHECK(f != NULL);
    if(f) {
        fputs(text, f);
        fclose(f);
    }
    free(path);
}


static void test_modules(void) {
    const char *tmp = getenv("TMPDIR");
    char *dir = str_printf("%s/jabs_modules_XXXXXX", tmp && *tmp ? tmp : "/tmp");
    CHECK(mkdtemp(dir) != NULL);
    char *lib = str_printf("%s/lib", dir);
    CHECK(mkdir(lib, 0700) == 0);
    write_text(dir, "foo.jbs",
               "# A module\nmodule {version: \"1.2\", authors: [\"A. Author\"]}\nx = 5\nn = 0\nl = [1, 2]\nr = {a: 1}\ncmd here\n"
               "function bar(y) = {\n    n++\n    return x*y\n}\n"
               "twice(y) = 2*bar(y)\np(y) = 2*y\nfunction w(y) = {\n    n = y\n    return y\n}\n"
               "function g() = {\n    return main_x\n}\nfunction local_file() = {\n    file = 1\n    return file\n}\n");
    write_text(dir, "main.jbs", "import foo\nprint foo.x\n"); /* By name, in the directory of the script */
    write_text(dir, "a.jbs", "module\nimport b\nfa() = 1\n");
    write_text(dir, "b.jbs", "module\nimport a\n");
    write_text(dir, "nested.jbs", "module\nimport foo\nk() = foo.bar(1) + 1\n");
    write_text(dir, "badfile.jbs", "module\nfile = 1\n");
    write_text(dir, "err.jbs", "module\ny = 1\nfail\n");
    write_text(lib, "libmod.jbs", "module\nv = 7\n");
    write_text(dir, "evalmod.jbs", "module\nk = 0\neval \"a = 1\"\nfunction f() = {\n    eval \"w = 3\"\n    eval \"k = 5\"\n    return w\n}\n");
    write_text(dir, "priv.jbs", "module {license: \"GPL-2.0-or-later\"}\nprivate count = 0\nprivate cache\nlimit = 3\n"
               "private function step(i) = {\n    count += i\n    return count\n}\nprivate half(x) = x/2\n"
               "function run(n) = {\n    cache = n\n    do for [limit = 1:n] {\n        step(1)\n    }\n    return half(count)\n}\n"
               "function shadow(count) = {\n    return count\n}\n");
    write_text(dir, "plain.jbs", "x = 1\n");
    test_host h;
    script_host host = {.ctx = &h, .command = th_command, .ns_is_root = th_is_root, .ns_get = th_get, .ns_set = th_set, .output = th_output, .diagnostic = th_diag, .uncertainty = th_uncertainty};
    memset(&h, 0, sizeof(h));
    script_interp *in = script_interp_new(&host);
    char *script = str_printf("import \"%s/foo.jbs\"\nprint foo.x, foo.bar(3), foo.twice(2), foo.n, foo.l[2], foo.r.a\nfoo.bar(1)\nprint foo.n\n", dir);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "5 15 20 2 2 1\n3\n");
    CHECK_STR(h.cmds, "cmd here\n"); /* The module runs once, commands too */
    free(script);
    script = str_printf("import \"%s/evalmod.jbs\"\nprint evalmod.a, evalmod.f(), exists(\"a\"), exists(\"w\")\n", dir);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK); /* eval in a module makes variables of the module, in its functions locals (except variables of the module) */
    CHECK_STR(h.out, "1 3 0 0\n");
    free(script);
    CHECK(run(&h, in, "print evalmod.k\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "5\n");
    script = str_printf("import \"%s/priv.jbs\"\nprint priv.run(4), priv.limit, priv.shadow(9), priv.module.license, foo.module.version, foo.module.authors\n", dir);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK); /* Functions of a module change its variables, also as loop variables, parameters hide them */
    CHECK_STR(h.out, "2 4 9 GPL-2.0-or-later 1.2 [\"A. Author\"]\n");
    free(script);
    const char **members;
    int *is_function;
    size_t n_members = script_interp_module_members(in, "priv", &members, &is_function);
    int shown = 0, hidden = 0;
    for(size_t i = 0; i < n_members; i++) {
        shown += strcmp(members[i], "run") == 0 || strcmp(members[i], "limit") == 0 || strcmp(members[i], "module") == 0;
        hidden += strcmp(members[i], "count") == 0 || strcmp(members[i], "step") == 0 || strcmp(members[i], "half") == 0 || strcmp(members[i], "cache") == 0;
    }
    free(members);
    free(is_function);
    CHECK(shown == 3 && hidden == 0); /* Completion */
    const char *hidden_bad[][2] = {
        {"print priv.count\n", "count is private in module priv"},
        {"print priv.cache\n", "cache is private in module priv"},
        {"print priv.step(1)\n", "step() is private in module priv"},
        {"priv.half(2)\n", "half() is private in module priv"},
    };
    for(size_t i = 0; i < sizeof(hidden_bad) / sizeof(hidden_bad[0]); i++) {
        CHECK(run(&h, in, hidden_bad[i][0]) == SCRIPT_EXEC_ERROR);
        check_diag(&h, hidden_bad[i][0], hidden_bad[i][1]);
    }
    script = str_printf("import \"%s/plain.jbs\"\n", dir);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_ERROR);
    check_diag(&h, script, "plain.jbs\" is not a module (a module starts with a module declaration");
    free(script);
    char *priv_path = str_printf("%s/priv.jbs", dir);
    CHECK(script_interp_run_file(in, priv_path) == SCRIPT_EXEC_ERROR);
    check_diag(&h, priv_path, "this file is a module, import it instead (import priv)");
    free(priv_path);
    const char *bad_decl[][2] = {
        {"private x = 1\n", "\"private\" is only for modules"},
        {"x = 1\nmodule\n", "the module declaration must be the first statement of the file"},
        {"module\nif(1) {\n    private y\n}\n", "\"private\" is only at the top level of a module"},
        {"module\nfunction f() = {\n    global x\n}\n", "\"global\" in a module: functions of a module use its variables"},
        {"module {version: v}\n", "information of a module is a record of constant values"},
        {"module\nprivate x[1] = 2\n", "\"private\" declares variables or functions"},
    };
    for(size_t i = 0; i < sizeof(bad_decl) / sizeof(bad_decl[0]); i++) {
        script_diag *diags = NULL;
        script_program *prog = script_parse(bad_decl[i][0], strlen(bad_decl[i][0]), "test", &diags);
        int found = 0;
        for(const script_diag *d = diags; d; d = d->next) {
            found += d->severity == SCRIPT_DIAG_ERROR && strstr(d->msg, bad_decl[i][1]) != NULL;
        }
        if(!found) {
            fprintf(stderr, "%s: expected \"%s\"\n", bad_decl[i][0], bad_decl[i][1]);
        }
        CHECK(found);
        script_diag_free(diags);
        script_program_free(prog);
    }
    const char *loop_mod = "module\ni = 0\nfunction f() = {\n    do for [i = 1:3] {\n    }\n}\n";
    script_diag *diags = NULL;
    script_program *prog = script_parse(loop_mod, strlen(loop_mod), "test", &diags);
    CHECK(prog && prog->module && prog->n_module_vars == 1 && diags && diags->severity == SCRIPT_DIAG_WARNING && strstr(diags->msg, "the loop changes \"i\", a variable of the module"));
    script_diag_free(diags);
    script_program_free(prog);
    char full[4096];
    char *foo_path = str_printf("%s/foo.jbs", dir);
    CHECK(realpath(foo_path, full) != NULL);
    CHECK(run(&h, in, "print foo.file\n") == SCRIPT_EXEC_OK);
    char *expected = str_printf("%s\n", full);
    CHECK_STR(h.out, expected);
    free(expected);
    script_function_info *funcs;
    size_t n_funcs = script_interp_functions(in, &funcs);
    int listed = 0;
    for(size_t i = 0; i < n_funcs; i++) {
        listed += (funcs[i].name && strcmp(funcs[i].name, "foo.bar") == 0 && strcmp(funcs[i].usage, "function foo.bar(y) = { ... }") == 0);
    }
    free(funcs);
    CHECK(listed == 1);
    const char *bad[][2] = {
        {"foo.x = 3\n", "variables of module foo can be changed only by the module"},
        {"foo.l[1] = 3\n", "variables of module foo can be changed only by the module"},
        {"foo.r.a = 3\n", "variables of module foo can be changed only by the module"},
        {"print foo.y\n", "module foo has no variable \"y\""},
        {"print foo.bar\n", "foo.bar is a function, call it with arguments: foo.bar(...)"},
        {"print foo.nope(1)\n", "module foo has no function \"nope\""},
        {"print foo.bar(1, 2)\n", "function foo.bar takes 1 argument, 2 given"},
        {"print bar(1)\n", "unknown function \"bar\""}, /* Functions of a module are foo.bar() */
        {"print x\n", "undefined variable \"x\""}, /* And its variables foo.x */
        {"main_x = 1\nprint foo.g()\n", "undefined variable \"main_x\""}, /* A module does not see the variables of the main script */
        {"print foo\n", "\"foo\" is a module, use its variables (foo.x) or functions (foo.f())"},
        {"foo = 1\n", "\"foo\" is a module, it can not be a variable too"},
        {"foo(x) = x\n", "\"foo\" is a module, it can not be a function too"},
        {"print nomod.f(1)\n", "\"nomod\" is not an imported module"},
        {"print foo.x.y(1)\n", "only functions of a module can be called with \".\""},
        {"print err(foo.w(sim.energy))\n", "function foo.w is not pure: assignment to variable \"n\" of the module"},
        {"import foo\n", "module foo is already imported (\"undefine foo\" removes it)"},
        {"import nothere\n", "module file \"nothere.jbs\" not found (looked in the current directory)"},
        {"function f() = {\n    import foo\n}\n", "\"import\" in a function"},
        {"import \"1x.jbs\"\n", "\"1x.jbs\" is not a name of a module"},
    };
    for(size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++) {
        CHECK(run(&h, in, bad[i][0]) == SCRIPT_EXEC_ERROR);
        check_diag(&h, bad[i][0], bad[i][1]);
    }
    CHECK(run(&h, in, "print foo.local_file(), err(foo.p(sim.energy))\n") == SCRIPT_EXEC_OK); /* A local named file is fine, pure functions in err() */
    CHECK(strncmp(h.out, "1 ", 2) == 0); /* The stub of err() gives 1 J */

    CHECK(run(&h, in, "undefine foo\nprint exists(\"foo\")\n") == SCRIPT_EXEC_OK); /* Removed, can be imported again */
    CHECK_STR(h.out, "0\n");
    script = str_printf("import \"%s/foo.jbs\"\nprint foo.n\n", dir);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "0\n");
    script_interp_vars_clear(in); /* reset */
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK);
    free(script);

    char *main_path = str_printf("%s/main.jbs", dir);
    script_interp_vars_clear(in);
    h.out[0] = '\0';
    CHECK(script_interp_run_file(in, main_path) == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "5\n");
    free(main_path);

    script = str_printf("import \"%s/a.jbs\"\n", dir);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_ERROR);
    check_diag(&h, script, "circular import");
    check_diag(&h, script, "in module a imported here");
    free(script);
    script = str_printf("import \"%s/nested.jbs\"\nprint nested.k()\n", dir); /* Imports of a module are its own */
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "6\n");
    CHECK(run(&h, in, "print nested.foo.x\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "nested.foo.x", "module nested has no variable \"foo\"");
    free(script);
    script = str_printf("import \"%s/badfile.jbs\"\n", dir);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_ERROR);
    check_diag(&h, script, "\"file\" can not be a variable of a module (badfile.file is the file of the module)");
    free(script);
    script = str_printf("import \"%s/err.jbs\"\n", dir); /* Errors: no module */
    CHECK(run(&h, in, script) == SCRIPT_EXEC_ERROR);
    check_diag(&h, script, "command failed");
    CHECK(run(&h, in, "print err.y\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "err.y", "undefined variable \"err\"");
    free(script);

    CHECK(run(&h, in, "import libmod\n") == SCRIPT_EXEC_ERROR); /* Directories added by the host, after the current directory */
    script_interp_module_dirs_add(in, lib);
    CHECK(run(&h, in, "import libmod\nprint libmod.v\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "7\n");
    char err[SCRIPT_ERR_LEN];
    char *file = script_interp_module_file(in, NULL, "nothere", err);
    CHECK(file == NULL && strstr(err, "looked in the current directory, ") && strstr(err, "/lib/)"));
    write_text(lib, "foo.jbs", "module\nx = 1\n"); /* The directory of the script first */
    file = script_interp_module_file(in, foo_path, "foo", err);
    CHECK(file && strcmp(file, foo_path) == 0);
    free(file);

    const char *lines = "a b\r\n\n3\nlast";
    write_text(dir, "lines.txt", lines);
    script = str_printf("l = readlines(\"%s/lines.txt\")\nprint len(l), l[1], l[3], l[4], strlen(l[2])\n", dir);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "4 a b 3 last 0\n");
    free(script);
    CHECK(run(&h, in, "l = readlines(\"/nonexistent_dir/x\")\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "readlines", "can not read");

    script = str_printf("f = fopen(\"%s/bytes.bin\", \"wb\")\nprint fwrite(f, [0, 10, 13, 255]), fwrite(f, 65)\nfclose(f)\n", dir);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "4 1\n");
    free(script);
    char *bin = str_printf("%s/bytes.bin", dir);
    FILE *bf = fopen(bin, "rb");
    unsigned char bytes[8];
    size_t nb = bf ? fread(bytes, 1, sizeof(bytes), bf) : 0;
    CHECK(nb == 5 && bytes[0] == 0 && bytes[1] == 10 && bytes[2] == 13 && bytes[3] == 255 && bytes[4] == 65);
    if(bf) {
        fclose(bf);
    }
    const char *bad_writes[][2] = {
        {"fwrite(f, [1, 256])", "256 is not a byte"},
        {"fwrite(f, 1.5)", "1.5 is not a byte"},
        {"fwrite(f, [\"a\"])", "a is not a byte"},
        {"fwrite(f, [[1]])", "is not a byte"},
    };
    for(size_t i = 0; i < sizeof(bad_writes) / sizeof(bad_writes[0]); i++) {
        script = str_printf("f = fopen(\"%s\", \"ab\")\n%s\n", bin, bad_writes[i][0]);
        CHECK(run(&h, in, script) == SCRIPT_EXEC_ERROR);
        check_diag(&h, bad_writes[i][0], bad_writes[i][1]);
        free(script);
        CHECK(run(&h, in, "fclose(f)\n") == SCRIPT_EXEC_OK);
    }
    CHECK(run(&h, in, "fwrite(f, 1)\n") == SCRIPT_EXEC_ERROR); /* Closed */
    script = str_printf("f = fopen(\"%s\", \"x\")\n", bin);
    CHECK(run(&h, in, script) == SCRIPT_EXEC_ERROR);
    check_diag(&h, "fopen x", "\"wb\"");
    free(script);
    free(bin);
    script_interp_free(in);
    const char *names[] = {"foo.jbs", "main.jbs", "a.jbs", "b.jbs", "nested.jbs", "badfile.jbs", "err.jbs", "lines.txt", "bytes.bin", "evalmod.jbs", "priv.jbs", "plain.jbs", "lib/libmod.jbs", "lib/foo.jbs"};
    for(size_t i = 0; i < sizeof(names) / sizeof(names[0]); i++) {
        char *path = str_printf("%s/%s", dir, names[i]);
        unlink(path);
        free(path);
    }
    rmdir(lib);
    rmdir(dir);
    free(lib);
    free(foo_path);
    free(dir);
}

static int host_seven(script_interp *in, const script_value *a, size_t n, script_value *out, char *err) {
    (void)in; (void)a; (void)n; (void)err;
    *out = script_value_dimensionless(7);
    return 0;
}

static void test_caches(void) { /* Names resolved once and cached in expressions, resolved again when they change */
    test_host h;
    script_interp *in = th_new(&h);
    CHECK(run(&h, in, "f(x) = x + 1\nfunction g(x) = {\n    return f(x)\n}\nprint g(1)\nf(x) = x + 10\nprint g(1)\nundefine f\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "2\n11\n");
    CHECK(run(&h, in, "print g(1)\n") == SCRIPT_EXEC_ERROR); /* f removed */
    check_diag(&h, "removed f", "unknown function \"f\"");
    CHECK(run(&h, in, "function k() = {\n    return seven()\n}\n") == SCRIPT_EXEC_OK);
    CHECK(run(&h, in, "print k()\n") == SCRIPT_EXEC_ERROR);
    script_interp_register_function(in, "seven", 0, 0, host_seven, "seven()", "7");
    CHECK(run(&h, in, "print k()\n") == SCRIPT_EXEC_OK); /* Registered after the call was resolved */
    CHECK_STR(h.out, "7\n");
    /* Locals: a global is read until a local of the same name is assigned, undefine, eval, loops, recursion */
    CHECK(run(&h, in, "x = 5\nfunction h1() = {\n    y = x\n    x = 1\n    z = x\n    undefine x\n    return [y, z, x]\n}\nprint h1(), x\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[5, 1, 5] 5\n");
    CHECK(run(&h, in, "function h2() = {\n    eval \"w = 3\"\n    w += 1\n    return w\n}\nprint h2(), exists(\"w\")\n") == SCRIPT_EXEC_OK); /* eval in a function: w is a local */
    CHECK_STR(h.out, "4 0\n");
    /* eval in a function runs in it: parameters and locals, new names are locals, globals need "global" in the function */
    CHECK(run(&h, in, "function e1(p) = {\n    x = 5\n    eval \"print x + p\"\n    eval \"x = 2\"\n    eval \"c = 1\"\n    eval \"c += x\"\n    return c\n}\nprint e1(1), e1(1), exists(\"c\")\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "6\n6\n3 3 0\n");
    CHECK(run(&h, in, "gg = 1\nfunction e2() = {\n    global gg\n    eval \"gg = 5\"\n    eval \"return gg + 1\"\n    return 0\n}\nprint e2(), gg\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "6 5\n");
    const char *bad_eval[][2] = {
        {"function e3() = {\n    eval \"global q\"\n    return 0\n}\nx = e3()\n", "\"global q\" must be in the function itself, not in eval"},
        {"function e3() = {\n    eval \"z() = 1\"\n    return 0\n}\nx = e3()\n", "functions can not be defined inside a function"},
        {"function e3() = {\n    eval \"import foo\"\n    return 0\n}\nx = e3()\n", "\"import\" in a function"},
        {"function e3() = {\n    eval \"y = nothere\"\n    return 0\n}\nx = e3()\n", "eval at line 2:1:5: error: undefined variable \"nothere\""},
    };
    for(size_t i = 0; i < sizeof(bad_eval) / sizeof(bad_eval[0]); i++) {
        CHECK(run(&h, in, bad_eval[i][0]) == SCRIPT_EXEC_ERROR);
        check_diag(&h, bad_eval[i][0], bad_eval[i][1]);
    }
    CHECK(run(&h, in, "function fact(n) = {\n    if(n <= 1) {\n        return 1\n    }\n    return n*fact(n - 1)\n}\nfunction h3() = {\n    s = 0\n    do for [i = 1:4] {\n        s += i\n    }\n    do for [i in [10, 20]] {\n        s += i\n    }\n    return [s, i, fact(5)]\n}\nprint h3()\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[40, 20, 120]\n");
    CHECK(run(&h, in, "g2 = 1\nfunction h4() = {\n    global g2\n    g2 = 2\n    return g2\n}\nprint h4(), g2\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "2 2\n");
    CHECK(run(&h, in, "function h5(p) = {\n    p = p*2\n    return p\n}\nprint h5(3), h5(4)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "6 8\n");
    script_interp_free(in);
}

static void test_bits(void) {
    test_host h;
    script_interp *in = th_new(&h);
    CHECK(run(&h, in, "print bits_and(12, 10), bits_or(12, 10), bits_xor(12, 10), bits_shift(1, 4), bits_shift(16, -4), bits_shift(5, -10)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "8 14 6 16 1 0\n");
    CHECK(run(&h, in, "print bits_xor(3988292384, 4294967295) == 306674911, bits_shift(1, 52) == 2**52, bits_and(2**53 - 1, 255)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1 1 255\n");
    const char *bad[][2] = {
        {"bits_and(-1, 1)", "-1 is not an integer from 0 to 2^53 - 1"},
        {"bits_or(1.5, 1)", "1.5 is not an integer"},
        {"bits_xor(2**53, 1)", "is not an integer"},
        {"bits_and(1keV, 1)", "dimensionless"},
        {"bits_shift(1, 53)", "2^53 or more"},
        {"bits_shift(2**52, 1)", "2^53 or more"},
    };
    for(size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++) {
        char *script = str_printf("x = %s\n", bad[i][0]);
        CHECK(run(&h, in, script) == SCRIPT_EXEC_ERROR);
        check_diag(&h, bad[i][0], bad[i][1]);
        free(script);
    }
    CHECK(run(&h, in, "print 0xFF, 0X1f + 1, -0x10, bits_and(0xFFFF, 0xFF00), 0xEDB88320 == 3988292384, 0x1FFFFFFFFFFFFF == 2**53 - 1\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "255 32 -16 65280 1 1\n");
    CHECK(run(&h, in, "x = 2^3\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "2^3", "use ** for powers");
    CHECK(run(&h, in, "x = 2 m^2\nprint x\n") == SCRIPT_EXEC_OK); /* In units ^ is a power */
    CHECK_STR(h.out, "2 m^2\n");
    const char *bad_hex[][2] = {
        {"0x20000000000000", "hexadecimal number is too large"},
        {"0x1keV", "invalid hexadecimal number"},
        {"0xFG", "invalid hexadecimal number"},
        {"0x1.5", "invalid hexadecimal number"},
    };
    for(size_t i = 0; i < sizeof(bad_hex) / sizeof(bad_hex[0]); i++) {
        char *script = str_printf("x = %s\n", bad_hex[i][0]);
        CHECK(run(&h, in, script) == SCRIPT_EXEC_ERROR);
        check_diag(&h, bad_hex[i][0], bad_hex[i][1]);
        free(script);
    }
    CHECK(run(&h, in, "print string_bytes(\"A b\"), string_bytes(\"\xc3\xa4\"), string_bytes(\"\"), string_bytes(12)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "[65, 32, 98] [195, 164] [] [49, 50]\n");
    script_interp_free(in);
}

static void test_args(void) {
    test_host h;
    memset(&h, 0, sizeof(h));
    script_host host = {.ctx = &h, .command = th_command, .ns_is_root = th_is_root, .ns_get = th_get, .ns_set = th_set, .output = th_output, .diagnostic = th_diag, .uncertainty = th_uncertainty_eval};
    script_interp *in = script_interp_new(&host);
    char * const top[] = {"a", "a", "165deg"};
    script_interp_set_args(in, top, 3);
    CHECK(run(&h, in, "print nargs(), arg(), arg(), arg()*2, arg(\"d\"), nargs()\n") == SCRIPT_EXEC_OK); /* Repeated values are kept, strings become quantities */
    CHECK_STR(h.out, "3 a a 330 deg d 0\n");
    CHECK(run(&h, in, "x = arg()\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "arg: no arguments left") != NULL);
    script_interp_set_args(in, top, 3);
    CHECK(run(&h, in, "print err(sim.energy*arg())\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "err: arg() takes an argument of the script") != NULL);
    CHECK(run(&h, in, "print nargs()\n") == SCRIPT_EXEC_OK); /* Not taken */
    CHECK_STR(h.out, "3\n");

    const char *tmp = getenv("TMPDIR");
    char *path = str_printf("%s/jabs_script_core_test_XXXXXX", tmp && *tmp ? tmp : "/tmp");
    int fd = mkstemp(path);
    CHECK(fd >= 0);
    const char *inner = "print \"inner\", nargs(), arg(\"none\"), arg(\"none\")\n";
    CHECK(write(fd, inner, strlen(inner)) == (ssize_t)strlen(inner));
    close(fd);
    char * const args[] = {"x y", "2"};
    CHECK(run(&h, in, "print arg()\n") == SCRIPT_EXEC_OK);
    CHECK(script_interp_run_file_args(in, path, args, 2) == SCRIPT_EXEC_OK); /* Own arguments */
    CHECK(script_interp_run_file(in, path) == SCRIPT_EXEC_OK); /* None, the caller's are not shared */
    CHECK(run(&h, in, "print nargs(), arg()\n") == SCRIPT_EXEC_OK); /* Caller's restored */
    CHECK_STR(h.out, "2 a\n");
    script_interp_set_args(in, NULL, 0);
    unlink(path);
    free(path);
    script_interp_free(in);
}

static void test_assert(void) {
    test_host h;
    memset(&h, 0, sizeof(h));
    script_host host = {.ctx = &h, .command = th_command, .ns_is_root = th_is_root, .ns_get = th_get, .ns_set = th_set, .output = th_output, .diagnostic = th_diag, .uncertainty = th_uncertainty_eval};
    script_interp *in = script_interp_new(&host);
    CHECK(run(&h, in, "x = 3\nassert(x == 3)\nassert(x > 1, \"x is \" . x)\nprint \"ok\"\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "ok\n");
    CHECK(run(&h, in, "assert(x  <  2 )\nprint \"not here\"\n") == SCRIPT_EXEC_ERROR); /* Condition as written, trailing spaces dropped */
    CHECK(strstr(h.diags, "test:1:1: error: assertion failed: x  <  2\n") != NULL);
    CHECK(h.out[0] == '\0');
    CHECK(run(&h, in, "assert(x == 2, \"x is \" . x)\n") == SCRIPT_EXEC_ERROR); /* Message evaluated only on failure */
    CHECK(strstr(h.diags, "assertion failed: x == 2 (x is 3)") != NULL);
    CHECK(run(&h, in, "function f(a) = {\n    assert(a > 0, a)\n    return a\n}\ny = f(1)\ny = f(-1)\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "test:2:5: error: assertion failed: a > 0 (-1)") != NULL && strstr(h.diags, "test:6:5: note: in function f called here") != NULL);
    CHECK(run(&h, in, "y = assert(1)\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "assert() has no value") != NULL);
    CHECK(run(&h, in, "assert([1])\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "a list can not be used as a condition") != NULL);
    CHECK(run(&h, in, "assert()\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "function assert(a) = {\n    return a\n}\n") == SCRIPT_EXEC_ERROR); /* Built-in */

    CHECK(run(&h, in, "print script.file, script.line, \"[\" . script.function . \"]\"\n\nfunction where(a) = {\n    return script.function . \":\" . script.line\n}\nprint where(1)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "test 1 []\nwhere:4\n");
    CHECK(run(&h, in, "print script.foo\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "\"foo\" is not a member of script") != NULL);
    CHECK(run(&h, in, "script.line = 2\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.diags, "members of script can not be changed") != NULL);
    CHECK(run(&h, in, "script = 2\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "print script\n") == SCRIPT_EXEC_ERROR);
    script_interp_free(in);
}

static void test_jumps(void) {
    test_host h;
    script_interp *in = th_new(&h);
    CHECK(run(&h, in, "n = 0\nagain:\nn = n + 1\nif(n < 3) {\n  jump again\n}\nprint n\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "3\n");
    CHECK(run(&h, in, "do for [i = 1:10] {\n  do for [j = 1:10] {\n    if(i*j == 12) { jump found }\n  }\n}\nfound: # Out of loops\nprint i, j\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "2 6\n");
    CHECK(run(&h, in, "jump end\nprint 1\nend:\nprint 2\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "2\n");
    CHECK(run(&h, in, "function f(x) = {\n  k = 0\n  top:\n  k = k + 1\n  if(k < x) { jump top }\n  return k\n}\nprint f(4)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "4\n");
    CHECK(run(&h, in, "do for [i = 1:3] {\n  jump next\n  print \"no\"\n  next:\n  print i\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1\n2\n3\n");
    const char *bad[] = {"jump nowhere\n", "if(1) {\n  inner:\n}\njump inner\n", "x:\nx:\n", "if(1) x:\n", "y:\nif(1) {\n  y:\n}\n",
                         "x:\nfunction g() = {\n  jump x\n}\n", "print 1\njump x\n"};
    for(size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); i++) {
        CHECK(run(&h, in, bad[i]) == SCRIPT_EXEC_ERROR);
        CHECK_STR(h.out, ""); /* Found before running */
    }
    script_interp_free(in);
}

static void test_args_count(void) { /* Errors give the numbers of arguments and usage */
    test_host h;
    script_interp *in = th_new(&h);
    CHECK(run(&h, in, "x = append([1])\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "append", "function append takes at least 2 arguments, 1 given");
    check_diag(&h, "append", "usage: append(l, x, ...)");
    CHECK(run(&h, in, "x = result(1, 2, 3)\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "result", "function result takes 1 or 2 arguments, 3 given");
    CHECK(run(&h, in, "function f(a, b) = {\n  return a\n}\neval \"x = f(1)\"\n") == SCRIPT_EXEC_ERROR); /* eval: not checked before running */
    check_diag(&h, "user function", "function f takes 2 arguments, 1 given");
    check_diag(&h, "user function", "usage: f(a, b)");
    script_interp_free(in);
}

static void test_locals(void) { /* local x: a variable of the block around until its end */
    test_host h;
    script_interp *in = th_new(&h);
    CHECK(run(&h, in, "x = 10\ndo for [i = 1:3] {\n  local x = i * 2\n  x += 1\n  print x\n}\nprint x\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "3\n5\n7\n10\n");
    CHECK(run(&h, in, "if(1) {\n  local a = \"in\"\n  if(1) {\n    local a = a . \"!\"\n    print a\n  }\n  print a\n}\nprint exists(\"a\")\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "in!\nin\n0\n"); /* The value of a declaration uses the variable around */
    CHECK(run(&h, in, "do for [i = 1:2] {\n  local q\n  print exists(\"q\")\n  q = i\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "0\n0\n"); /* A new variable in each pass */
    CHECK(run(&h, in, "if(1) {\n  local y = 7, \n}\n") == SCRIPT_EXEC_ERROR);
    CHECK(run(&h, in, "if(1) {\n  local y, z\n  y = 1\n  z = 2\n  eval \"print y + z\"\n  print exists(\"z\")\n}\nprint exists(\"y\")\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "3\n1\n0\n"); /* eval sees the locals */
    CHECK(run(&h, in, "function f(n) = {\n  local s = 0\n  do for [k = 1:n] {\n    local t = k\n    s += t\n  }\n  return s\n}\nprint f(4)\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "10\n");
    CHECK(run(&h, in, "w = 1\nfunction g() = {\n  global w\n  return w\n}\nif(1) {\n  local w = 2\n  print g()\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "1\n"); /* Functions do not see locals of the caller */
    CHECK(run(&h, in, "if(1) {\n  local m = [1, 2]\n  m[1] = 5\n  m .= [3]\n  print m\n  y = 1 keV + 1\n}\n") == SCRIPT_EXEC_ERROR);
    CHECK(strstr(h.out, "[5, 2, 3]") != NULL);
    const char **names;
    size_t n = script_interp_var_names(in, &names);
    for(size_t i = 0; i < n; i++) {
        CHECK(strchr(names[i], SCRIPT_LOCAL_MARK) == NULL); /* Removed also after an error */
    }
    free(names);
    CHECK(run(&h, in, "do for [i = 1:3] {\n  local k = i\n  if(i == 2) { break }\n}\nprint exists(\"k\")\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.out, "0\n");
    CHECK(run(&h, in, "if(1) {\n  local e = 1 keV\n  cmd (e*2)\n}\n") == SCRIPT_EXEC_OK);
    CHECK_STR(h.cmds, "cmd <2 keV>\n");
    CHECK(run(&h, in, "if(1) {\n  local a\n  local a\n}\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "local a twice", "\"a\" is already a local variable of this block");
    CHECK(run(&h, in, "if(1) {\n  local u = 1 m + 1\n}\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "internal name", "incompatible dimensions");
    CHECK(strchr(h.diags, SCRIPT_LOCAL_MARK) == NULL);
    CHECK(run(&h, in, "assert(0, \"data@de.txt foo@bar\")\n") == SCRIPT_EXEC_ERROR);
    check_diag(&h, "text with @", "data@de.txt foo@bar"); /* Only internal names are changed in messages */
    script_interp_free(in);
}

int main(void) {
    test_units();
    test_exact();
    test_eval_word_and_names();
    test_value_layout();
    test_values();
    test_lexer();
    test_interp();
    test_err_constant_warning();
    test_parser_incomplete();
    test_functions();
    test_jumps();
    test_locals();
    test_args_count();
    test_lists();
    test_packed_lists();
    test_records();
    test_files();
    test_modules();
    test_bits();
    test_caches();
    test_parse_speed();
    test_args();
    test_assert();
    fprintf(stderr, "%i checks passed, %i failed.\n", n_pass, n_fail);
    return n_fail ? EXIT_FAILURE : EXIT_SUCCESS;
}
