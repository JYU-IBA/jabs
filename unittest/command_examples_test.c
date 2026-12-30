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
    int fails = check_highlight() + check_rejected(s) + check_unused_call(s)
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
