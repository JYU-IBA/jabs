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
    int fails = 0;
    size_t n_examples = 0;
    for(const script_command *c = s->commands; c; c = c->next) {
        fails += check_command(s, c, "", &n_examples);
    }
    script_session_free(s);
    jibal_free(jibal);
    fprintf(stderr, "%zu examples checked, %i problems.\n", n_examples, fails);
    return fails ? EXIT_FAILURE : EXIT_SUCCESS;
}
