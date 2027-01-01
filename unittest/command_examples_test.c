/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
/* Every example of every command must pass the static checker. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <jibal.h>
#include "script_session.h"
#include "script_host.h"
#include "script_command.h"
#include "generic.h"
#ifndef _WIN32
#include <unistd.h>
#endif

static int check_command(script_session *s, const script_command *c, const char *path, size_t *n_examples) {
    int fails = 0;
    char *full;
    if(asprintf(&full, "%s%s%s", path, path[0] ? " " : "", c->name) < 0) {
        return 1;
    }
    for(const char *line = c->examples; line && *line;) {
        const char *end = strchr(line, '\n');
        size_t len = end ? (size_t)(end - line) : strlen(line);
        script_analysis *an = script_analyze(s, line, len, "example", 1);
        (*n_examples)++;
        for(const script_diag *d = an ? an->diags : NULL; d; d = d->next) {
            if(d->severity == SCRIPT_DIAG_NOTE) {
                continue;
            }
            fprintf(stderr, "%s: example \"%.*s\": %s\n", full, (int)len, line, d->msg);
            fails++;
        }
        if(!an) {
            fprintf(stderr, "%s: example \"%.*s\" could not be analyzed\n", full, (int)len, line);
            fails++;
        }
        script_analysis_free(an);
        line += len + (end ? 1 : 0);
    }
    for(const script_command *sub = c->subcommands; sub; sub = sub->next) {
        fails += check_command(s, sub, full, n_examples);
    }
    free(full);
    return fails;
}

static int has_span(const script_analysis *an, size_t pos, size_t len, script_hl_class cls) {
    for(size_t i = 0; i < an->n_spans; i++) {
        if(an->spans[i].pos == pos && an->spans[i].len == len && an->spans[i].cls == cls) {
            return 1;
        }
    }
    return 0;
}

static int check_highlight(void) { /* Keywords also directly followed by "(" */
    const char *text = "if(x > 1) {\n}\nwhile (1) {\n}\n";
    script_analysis *an = script_analyze(NULL, text, strlen(text), "test", 0);
    int fails = !an || !has_span(an, 0, 2, SCRIPT_HL_KEYWORD) || !has_span(an, 14, 5, SCRIPT_HL_KEYWORD);
    if(fails) {
        fprintf(stderr, "keywords are not highlighted in \"%s\"\n", text);
    }
    script_analysis_free(an);
    return fails;
}

static int check_highlight_memory(script_session *s) { /* Words of commands are variables if known, also from memory (the last run), checks are as in a fresh run */
    const char *text = "set det theta th\n";
    script_analysis *before = script_analyze(s, text, strlen(text), "test", 1);
    script_value th = script_value_dimensionless(1.0);
    script_interp_var_set(s->interp, "th", &th);
    script_analysis *mem = script_analyze(s, text, strlen(text), "test", 1);
    script_interp_vars_clear(s->interp);
    script_analysis *after = script_analyze(s, text, strlen(text), "test", 1);
    int fails = 0;
    if(!before || !mem || !after || has_span(before, 14, 2, SCRIPT_HL_VARIABLE) || !has_span(mem, 14, 2, SCRIPT_HL_VARIABLE) || has_span(after, 14, 2, SCRIPT_HL_VARIABLE)) {
        fprintf(stderr, "\"th\" in \"%s\" is highlighted as a variable only when it is in memory\n", text);
        fails++;
    }
    if(before && mem && script_diag_count(before->diags, SCRIPT_DIAG_ERROR) + script_diag_count(before->diags, SCRIPT_DIAG_WARNING) != script_diag_count(mem->diags, SCRIPT_DIAG_ERROR) + script_diag_count(mem->diags, SCRIPT_DIAG_WARNING)) {
        fprintf(stderr, "checks of \"%s\" depend on memory\n", text);
        fails++;
    }
    script_analysis_free(before);
    script_analysis_free(mem);
    script_analysis_free(after);
    return fails;
}

static int check_rejected(script_session *s) { /* Must be errors */
    const char *lines[] = {"set det aperture aperture circle diameter 5mm", "set det aperture", "set det aperture theta 160deg",
                           "set aperture aperture circle diameter 5mm", "set det theta 160deg theta 150deg", "set aperture blah"};
    int fails = 0;
    for(size_t i = 0; i < sizeof(lines) / sizeof(lines[0]); i++) {
        script_analysis *an = script_analyze(s, lines[i], strlen(lines[i]), "test", 1);
        if(!an || !script_diag_count(an->diags, SCRIPT_DIAG_ERROR)) {
            fprintf(stderr, "\"%s\" was accepted\n", lines[i]);
            fails++;
        }
        script_analysis_free(an);
    }
    return fails;
}

static int check_unused_call(script_session *s) { /* Calls that do nothing are warned about */
    const char *text = "th = [1]\nappend(th, 2)\nsqrt(2)\nth = append(th, 2)\n";
    script_analysis *an = script_analyze(s, text, strlen(text), "test", 1);
    int fails = 0;
    size_t n = 0;
    for(const script_diag *d = an ? an->diags : NULL; d; d = d->next) {
        if(d->severity == SCRIPT_DIAG_WARNING && (strstr(d->msg, "append() does not change th") || strstr(d->msg, "value of sqrt() is not used"))) {
            n++;
        }
    }
    if(n != 2 || script_diag_count(an->diags, SCRIPT_DIAG_ERROR)) {
        fprintf(stderr, "unused calls: %zu warnings, expected 2\n", n);
        fails++;
    }
    script_analysis_free(an);
    return fails;
}

static int check_errors(script_session *s, const char *text, size_t n_expected, const char *msg) { /* Errors found by --check */
    script_analysis *an = script_analyze(s, text, strlen(text), "test", 1);
    size_t n = 0;
    for(const script_diag *d = an ? an->diags : NULL; d; d = d->next) {
        if(d->severity == SCRIPT_DIAG_ERROR && strstr(d->msg, msg)) {
            n++;
        }
    }
    script_analysis_free(an);
    if(n != n_expected) {
        fprintf(stderr, "check of \"%s\": %zu errors \"%s\", expected %zu\n", text, n, msg, n_expected);
        return 1;
    }
    return 0;
}

static int check_help_words(const script_session *s) { /* Help at a cursor ('|') */
    static const struct {
        const char *text;
        const char *words;
    } cases[] = {
        {"set det th|eta 160deg", "set detector"},
        {"se|t energy 2MeV", "set"},
        {"x = s|in(30deg)", "sin"},
        {"do for [i = 1:2] { simu|late }", "simulate"},
        {"do f|or [i = 1:2] { simulate }", "syntax flow"},
        {"print \"a; set\"; fit| fluence", "fit"},
        {"x| = 1", "help"},
        {"load exp \"a.dat\"\nset det| theta 160deg", "set detector"},
    };
    int fails = 0;
    for(size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        const char *bar = strchr(cases[i].text, '|');
        char text[256];
        size_t cursor = (size_t)(bar - cases[i].text);
        snprintf(text, sizeof(text), "%.*s%s", (int)cursor, cases[i].text, bar + 1);
        char **words;
        size_t n = script_help_words_at(s, text, strlen(text), cursor, &words);
        char got[256] = "";
        for(size_t k = 0; k < n; k++) {
            snprintf(got + strlen(got), sizeof(got) - strlen(got), "%s%s", k ? " " : "", words[k]);
            free(words[k]);
        }
        free(words);
        if(strcmp(got, cases[i].words) != 0) {
            fprintf(stderr, "help words of \"%s\": got \"%s\", expected \"%s\"\n", cases[i].text, got, cases[i].words);
            fails++;
        }
    }
    return fails;
}

static int check_match(void) { /* Fit variable patterns */
    static const struct {
        const char *name;
        const char *pattern;
        int match;
    } cases[] = {
        {"thick1", "thick1*", 1}, {"thick1", "*1", 1}, {"thick1", "*1*", 1}, {"thick1", "thick?", 1}, {"thick1", "*", 1},
        {"det1_calib_slope", "det*_calib_*", 1}, {"aab", "*ab", 1}, {"abab", "*ab*ab", 1}, {"thick12", "thick?", 0},
        {"thick1", "rough*", 0}, {"thick1", "thick1?", 0}, {"", "*", 1}, {"", "?", 0}, {"abc", "a*c*d", 0},
    };
    int fails = 0;
    for(size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        if(is_match(cases[i].name, cases[i].pattern) != cases[i].match) {
            fprintf(stderr, "is_match(\"%s\", \"%s\") is not %i\n", cases[i].name, cases[i].pattern, cases[i].match);
            fails++;
        }
    }
    return fails;
}

static int check_help_brief(const script_session *s) { /* Brief help at a cursor ('|'), NULL: none */
    static const struct {
        const char *text;
        const char *has;
    } cases[] = {
        {"set det th|eta 160deg", "theta <"},
        {"set d|et theta 160deg", "set detector"},
        {"x = s|in(30deg)", "sin(angle)"},
        {"simu|late", "simulate"},
        {"x| = 1", NULL},
        {"do f|or [i = 1:2] { simulate }", NULL},
    };
    int fails = 0;
    for(size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        const char *bar = strchr(cases[i].text, '|');
        char text[256];
        size_t cursor = (size_t)(bar - cases[i].text);
        snprintf(text, sizeof(text), "%.*s%s", (int)cursor, cases[i].text, bar + 1);
        char *brief = script_help_brief(s, text, strlen(text), cursor);
        int ok = cases[i].has ? (brief && strstr(brief, cases[i].has) != NULL) : brief == NULL;
        if(!ok) {
            fprintf(stderr, "brief help of \"%s\": got \"%s\", expected %s%s%s\n", cases[i].text, brief ? brief : "(none)", cases[i].has ? "\"" : "", cases[i].has ? cases[i].has : "none", cases[i].has ? "\"" : "");
            fails++;
        }
        free(brief);
    }
    return fails;
}

static int check_echo(script_session *s) { /* Each program run is echoed, also when a new one is at the address of the previous one (command lines of qjabs) */
#ifdef _WIN32
    (void)s;
    return 0;
#else
    const char *lines[] = {"e1 = 1\n", "e2 = 2\n", "e3 = 3\n", "e3 = 3; e4 = 4\n"};
    fflush(stderr);
    int saved = dup(2);
    FILE *t = tmpfile();
    if(saved < 0 || !t) {
        return 1;
    }
    dup2(fileno(t), 2);
    int echo_old = s->echo, depth_old = s->echo_depth_min;
    s->echo = 1;
    s->echo_depth_min = 1;
    for(size_t i = 0; i < sizeof(lines) / sizeof(lines[0]); i++) {
        script_interp_run_string(s->interp, lines[i], strlen(lines[i]), NULL);
    }
    s->echo = echo_old;
    s->echo_depth_min = depth_old;
    fflush(stderr);
    dup2(saved, 2);
    close(saved);
    char out[1024] = "";
    rewind(t);
    size_t n = fread(out, 1, sizeof(out) - 1, t);
    out[n] = '\0';
    fclose(t);
    const char *expected = "jabs> e1 = 1\njabs> e2 = 2\njabs> e3 = 3\njabs> e3 = 3; e4 = 4\n"; /* A line once */
    if(strcmp(out, expected) != 0) {
        fprintf(stderr, "echo: got \"%s\", expected \"%s\"\n", out, expected);
        return 1;
    }
    return 0;
#endif
}

int main(void) {
    jibal *jibal = jibal_init(NULL);
    if(!jibal || jibal->error) {
        fprintf(stderr, "JIBAL initialization failed.\n");
        jibal_free(jibal);
        return EXIT_FAILURE;
    }
    script_session *s = script_session_init(jibal, NULL);
    if(!s) {
        jibal_free(jibal);
        return EXIT_FAILURE;
    }
    int fails = check_match() + check_help_words(s) + check_help_brief(s) + check_echo(s) + check_highlight() + check_highlight_memory(s) + check_rejected(s) + check_unused_call(s)
        + check_errors(s, "y = assert(1)\nprint 1 + assert(1)\nassert(1)\nh(x) = assert(x)\n", 3, "assert() has no value")
        + check_errors(s, "x = script.line . script.file . script.function\ny = script.foo\nprint script\n", 2, "use script.file, script.line or script.function")
        + check_errors(s, "script.line = 2\n", 1, "members of script can not be changed");
    size_t n_examples = 0;
    for(const script_command *c = s->commands; c; c = c->next) {
        fails += check_command(s, c, "", &n_examples);
    }
    script_session_free(s);
    jibal_free(jibal);
    fprintf(stderr, "%zu examples checked, %i problems.\n", n_examples, fails);
    return fails ? EXIT_FAILURE : EXIT_SUCCESS;
}
