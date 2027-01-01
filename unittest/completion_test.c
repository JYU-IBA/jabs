/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Completion (script_complete()). With arguments, prints completions of them ('|' is the cursor).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <jibal.h>
#include "script_session.h"
#include "script_complete.h"

static script_completion *complete(script_session *s, const char *input) {
    char *t = strdup(input);
    char *bar = strchr(t, '|');
    size_t cursor = bar ? (size_t)(bar - t) : strlen(t);
    if(bar) {
        memmove(bar, bar + 1, strlen(bar));
    }
    script_completion *c = script_complete(s, t, strlen(t), cursor);
    free(t);
    return c;
}

static void print(script_session *s, const char *input) {
    script_completion *c = complete(s, input);
    printf("%-28s start %zu files %d (%zu):", input, c->start, c->files, c->n);
    for(size_t i = 0; i < c->n; i++) {
        printf(" %s", c->words[i]);
    }
    printf("\n");
    script_completion_free(c);
}

typedef struct {
    const char *input; /* '|' is the cursor, default: end */
    const char *has; /* Space separated words that must be there */
    const char *not; /* Must not be there */
    int files;
    int n; /* -1: any */
} test_case;

static const test_case cases[] = {
    {"se", "set", NULL, 0, 1},
    {"set d", "detector ds", "energy", 0, -1},
    {"set det th", "theta", NULL, 0, 1},
    {"set det theta ", "myvar", "theta phi", 0, -1},
    {"set det theta 160deg ", "phi solid name", "energy fluence", 0, -1},
    {"set energy 2MeV ", "fluence detector", NULL, 0, -1},
    {"set energy my", "myvar", NULL, 0, 1},
    {"set energy 2*my", "myvar", NULL, 0, 1},
    {"set det| theta", "detector", NULL, 0, 1},
    {"set det type ", "energy tof", "theta", 0, -1},
    {"load ", "experimental script sample", NULL, 0, -1},
    {"load exp ", "first last \"my\\ det\"", "my", 1, -1},
    {"load script \"ex", NULL, NULL, 1, 0},
    {"fit fluence,det1_s", "fluence,det1_solid", NULL, 0, 1},
    {"fit det1_calib_", "det1_calib_offset det1_calib_resolution det1_calib_slope", NULL, 0, 3},
    {"help set d", "detector ds", "energy", 0, -1},
    {"help kin_", "kin_erd kin_nra kin_rbs", NULL, 0, 3},
    {"help syn", "syntax", NULL, 0, 1},
    {"show var", "variable", NULL, 0, 1},
    {"x = sim.ene", "sim.energy sim.energy_broad", NULL, 0, 2},
    {"x = det[1].th", "det[1].theta", NULL, 0, 1},
    {"if (my", "myvar", NULL, 0, 1},
    {"print fit.", "fit.chisq", NULL, 0, -1},
    {"do for [th = 1:3] { set det theta t", "th", NULL, 0, 1},
    {"if (1) {\n    local lvar = 1\n    set energy lv", "lvar", NULL, 0, 1}, /* Local variables as written */
    {"a = 1\nb = 2\nset energy ", "a b myvar", NULL, 0, -1},
    {"set ds ", "true false myvar", "det[ sim. pi", 0, -1},
    {"set energy ", "myvar det[ sim. fit.", "det sim", 0, -1},
    {"ass", "assert(", NULL, 0, 1}, /* Functions as "name(", also at the start of a statement */
    {"x = sq", "sqrt(", NULL, 0, 1},
    {"x = 1 + ap", "append(", NULL, 0, 1},
    {"x = co", "const. cos( counts(", NULL, 0, 3}, /* Built-in and host functions */
    {"x = er", "err(", NULL, 0, 1},
    {"function foo(a) = {\n}\nx = fo", "foo( fopen(", NULL, 0, 2}, /* Defined in the text */
    {"g(x) = x\ng", "g( gprintf(", NULL, 0, -1},
    {"set det theta (sq", "sqrt(", NULL, 0, 1},
    {"set det theta ", "script. const.", "sqrt( sin( true pi", 0, -1}, /* Words, not calls */
    {"if(x == f", "false", NULL, 0, -1},
    {"x = script.", "script.file script.line script.function", NULL, 0, 3},
    {"t += sim.ene", "sim.energy", NULL, 0, -1}, /* Compound assignment */
    {"x = rec.", "rec.name rec.inner", "rec.channel rec.q", 0, 2}, /* Fields of the value */
    {"rec.in", "rec.inner", NULL, 0, 1},
    {"x = rec.inner.", "rec.inner.depth rec.inner.width", NULL, 0, 2},
    {"x = rl[1].", "rl[1].q", NULL, 0, 1},
    {"x = rl[2].n", "rl[2].name", NULL, 0, 1},
    {"x = myvar.", NULL, NULL, 0, 0}, /* Not a record */
    {"do for [c in spectrum(\"sim\")] {t += c.", "c.channel c.energy c.counts c.data c.name c.q c.depth", "c.c", 0, -1}, /* Unknown: any field */
    {"p = {mass: 1, Z: 2}; q = {a: 1}.b; print z.", "z.mass z.Z z.b z.a", NULL, 0, -1}, /* Fields in the text */
    {"print 1.5 + z.", NULL, "z.5", 0, -1},
    {"print \"s.str\" + z.", NULL, "z.str", 0, -1},
    {"x = tr", "true trim(", NULL, 0, 2},
    {"set energy det[1].th", "det[1].theta", NULL, 0, 1},
    {"set ds_grazing_angle det[", "1]. \"my\\ det\"]. myvar]. rec]. rl].", "det[ sim. pi", 0, 5},
    {"x = det[1", "1].", NULL, 0, 1},
    {"show det ", "\"my\\ det\" first last", "my", 0, 3},
    {"sim.ene", "sim.energy sim.energy_broad", NULL, 0, 2},
    {"# set det th", NULL, NULL, 0, 0},
    {"undefine my", "myvar", NULL, 0, 1},
    {"x = 2; set det t", "theta type", "detector", 0, -1},
    {"x = fitvar.flu", "fitvar.fluence", NULL, 0, 1},
    {"x = fitvar.fluence.", "fitvar.fluence.err", NULL, 0, 1},
    {"x = sample.", "sample.n_layers sample.layer[ sample.areal[", NULL, 0, 3},
    {"x = sample.layer[1].", "sample.layer[1].thickness sample.layer[1].conc[ sample.layer[1].areal[", NULL, 0, 3},
    {"x = fit.c", "fit.chisq fit.covar[ fit.corr[", NULL, 0, -1},
    {"x = ", "fitvar. sample. const. fit. sim. det[", NULL, 0, -1},
    {"x = const.m_", "const.m_e const.m_p const.m_n", NULL, 0, 3},
    {"add sample l", "layer", NULL, 0, 1},
    {"x = cmod.", "cmod.v cmod.f( cmod.file cmod.module", NULL, 0, 4}, /* Variables and functions of a module, its file and information */
    {"print cmod.f", "cmod.f( cmod.file", NULL, 0, 2},
    {"import \"", NULL, NULL, 1, 0}, /* File of a module */
    {"imp", "import", NULL, 0, 1},
    {NULL, NULL, NULL, 0, 0}
};

static int has_word(const script_completion *c, const char *w, size_t len) {
    for(size_t i = 0; i < c->n; i++) {
        if(strlen(c->words[i]) == len && strncmp(c->words[i], w, len) == 0) {
            return 1;
        }
    }
    return 0;
}

static int check_words(const test_case *t, const script_completion *c, const char *words, int want) {
    int fails = 0;
    for(const char *w = words; w && *w;) { /* Space separated, "\\ " is a space in a word */
        char word[256];
        size_t len = 0;
        while(*w && *w != ' ' && len < sizeof(word) - 1) {
            if(*w == '\\' && w[1] == ' ') {
                w++;
            }
            word[len++] = *w++;
        }
        word[len] = '\0';
        if(*w == ' ') {
            w++;
        }
        if(has_word(c, word, len) != want) {
            fprintf(stderr, "\"%s\": \"%s\" %s\n", t->input, word, want ? "missing" : "should not be there");
            fails++;
        }
    }
    return fails;
}

static int run_case(script_session *s, const test_case *t) {
    script_completion *c = complete(s, t->input);
    int fails = check_words(t, c, t->has, 1) + check_words(t, c, t->not, 0);
    if(c->files != t->files) {
        fprintf(stderr, "\"%s\": files %d, expected %d\n", t->input, c->files, t->files);
        fails++;
    }
    if(t->n >= 0 && c->n != (size_t)t->n) {
        fprintf(stderr, "\"%s\": %zu words, expected %d\n", t->input, c->n, t->n);
        fails++;
    }
    for(size_t i = 1; i < c->n; i++) {
        if(strcmp(c->words[i - 1], c->words[i]) >= 0) {
            fprintf(stderr, "\"%s\": words are not sorted and unique\n", t->input);
            fails++;
            break;
        }
    }
    script_completion_free(c);
    return fails;
}

int main(int argc, char **argv) {
    jibal *jibal = jibal_init(NULL);
    if(!jibal || jibal->error) {
        fprintf(stderr, "JIBAL initialization failed.\n");
        jibal_free(jibal);
        return EXIT_FAILURE;
    }
    FILE *mod = fopen("cmod.jbs", "w"); /* Module imported by the setup */
    if(mod) {
        fputs("module\nv = 1\nf(x) = 2*x\n", mod);
        fclose(mod);
    }
    script_session *s = script_session_init(jibal, NULL);
    const char *setup = "import cmod\nmyvar = 2MeV\nset det name \"my det\"\nrec = {name: \"Au\", inner: {depth: 1, width: 2}}\nrl = [{q: 1}, rec]\n";
    script_interp_run_string(s->interp, setup, strlen(setup), "setup");
    int fails = 0;
    if(argc > 1) {
        for(int i = 1; i < argc; i++) {
            print(s, argv[i]);
        }
    } else {
        size_t n = 0;
        for(const test_case *t = cases; t->input; t++, n++) {
            fails += run_case(s, t);
        }
        fprintf(stderr, "%zu completion cases, %i failures.\n", n, fails);
    }
    script_session_free(s);
    jibal_free(jibal);
    remove("cmod.jbs");
    return fails ? EXIT_FAILURE : EXIT_SUCCESS;
}
