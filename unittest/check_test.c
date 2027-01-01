/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Static checks of scripts (jabs --check) with the JaBS host: imported modules.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <jibal.h>
#include "script_session.h"
#include "script_host.h"

typedef struct {
    const char *script; /* Checked as main.jbs in the directory of the modules */
    const char *has; /* Text of a diagnostic, NULL: no errors */
    int warning; /* The diagnostic is a warning */
} check_case;

#define PRIV "module {version: \"1.0\"}\nprivate c = 1\nprivate cache\nprivate function h() = {\n    c += 1\n    cache = c\n    return c\n}\nfunction g() = {\n    return h()\n}\n"

static const check_case cases[] = {
    {"import priv\nprint priv.g(), priv.module.version, priv.file\n", NULL, 0},
    {"import priv\nprint priv.c\n", "c is private in module priv", 0},
    {"import priv\nprint priv.cache\n", "cache is private in module priv", 0},
    {"import priv\nprint priv.h()\n", "h() is private in module priv", 0},
    {"import plain\n", "plain.jbs\" is not a module", 0},
    {PRIV, NULL, 0}, /* A module checked by itself (jabs --check priv.jbs) */
    {"module\ni = 0\nfunction f() = {\n    do for [i = 1:2] {\n    }\n}\n", "the loop changes \"i\", a variable of the module", 1},
    {"module\ni = 0\nfunction f() = {\n    local i\n    do for [i = 1:2] {\n    }\n}\n", NULL, 0},
    {"if(1) {\n    local E = 1MeV\n    set energy E\n    set energy (E*2)\n}\n", NULL, 0}, /* Local variables in words of commands */
    {"if(1) {\n    local E = 1MeV\n}\nset energy E\n", "undefined variable \"E\"", 0},
    {"if(1) {\n    local a = 1\n}\nprint a\n", "undefined variable \"a\"", 0},
    {"if(1) {\n    local a, a\n}\n", "\"a\" is already a local variable of this block", 0},
    {"function f() = {\n    local a\n    global a\n}\n", "\"a\" is a local variable, it can not be global", 0},
    {"local\n", "a variable name (local x, y or local x = 1)", 0},
    {"x = append([1])\n", "function append takes at least 2 arguments, 1 given", 0}, /* Numbers of arguments */
    {"x = append([1])\n", "usage: append(l, x, ...)", 0},
    {"x = sqrt(1, 2)\n", "function sqrt takes 1 argument, 2 given", 0},
    {"assert(1, \"a\", \"b\")\n", "function assert takes 1 or 2 arguments, 3 given", 0},
    {"print err()\n", "usage: err(expression)", 0},
    {"f(a, b) = a + b\nprint f(1)\n", "function f takes 2 arguments, 1 given", 0},
    {"g(x) = x\ng(x, y) = x\nprint g(1), g(1, 2)\n", NULL, 0}, /* Defined again with other parameters: not checked */
    {"import foo\nprint foo.x, foo.bar(1), foo.file, foo.n\nfoo.bar(2)\n", NULL, 0},
    {"import foo\nprint foo.y\n", "module foo has no variable \"y\"", 0},
    {"import foo\nprint foo.bar(1, 2)\n", "function foo.bar takes 1 argument, 2 given", 0},
    {"import foo\nprint foo.baz(1)\n", "module foo has no function \"baz\"", 0},
    {"import foo\nprint foo.bar\n", "foo.bar is a function, call it with arguments: foo.bar(...)", 0},
    {"import foo\nfoo.x = 2\n", "variables of module foo can be changed only by the module", 0},
    {"import foo\nfoo = 2\n", "\"foo\" is a module and can not be assigned to", 0},
    {"import foo\nprint foo\n", "\"foo\" is a module, use its variables", 0},
    {"print nomod.f(1)\n", "\"nomod\" is not an imported module", 0},
    {"import nothere\n", "module file \"nothere.jbs\" not found", 0},
    {"import bad\n", "undefined variable \"main_only\"", 0}, /* The module is checked with its own names */
    {"import bad\n", "errors in module bad imported here", 0},
    {"main_only = 1\nimport bad\n", "undefined variable \"main_only\"", 0},
    {"import dyn\nprint dyn.anything\n", "module dyn has no variable \"anything\"", 1}, /* eval in the module: names are not known */
    {"import sim\n", "\"sim\" is a reserved name (namespace) and can not be a module", 0},
    {NULL, NULL, 0}
};

static void write_text(const char *dir, const char *name, const char *text) {
    char path[4096];
    snprintf(path, sizeof(path), "%s/%s", dir, name);
    FILE *f = fopen(path, "w");
    if(f) {
        fputs(text, f);
        fclose(f);
    }
}

int main(void) {
    jibal *jibal = jibal_init(NULL);
    if(!jibal || jibal->error) {
        fprintf(stderr, "JIBAL initialization failed.\n");
        jibal_free(jibal);
        return EXIT_FAILURE;
    }
    const char *tmp = getenv("TMPDIR");
    char dir[4096];
    snprintf(dir, sizeof(dir), "%s/jabs_check_XXXXXX", tmp && *tmp ? tmp : "/tmp");
    if(!mkdtemp(dir)) {
        fprintf(stderr, "Can not make a directory.\n");
        return EXIT_FAILURE;
    }
    write_text(dir, "foo.jbs", "module\nx = 1\nn = 0\nfunction bar(y) = {\n    n = y\n    return x*y\n}\n");
    write_text(dir, "bad.jbs", "module\nprint main_only\n");
    write_text(dir, "dyn.jbs", "module\neval \"a = 1\"\n");
    write_text(dir, "priv.jbs", PRIV);
    write_text(dir, "plain.jbs", "x = 1\n");
    script_session *s = script_session_init(jibal, NULL);
    int fails = 0;
    size_t n = 0;
    char main_path[4096];
    snprintf(main_path, sizeof(main_path), "%s/main.jbs", dir);
    for(const check_case *c = cases; c->script; c++, n++) {
        script_analysis *an = script_analyze(s, c->script, strlen(c->script), main_path, 1);
        int found = 0;
        size_t errors = an ? script_diag_count(an->diags, SCRIPT_DIAG_ERROR) : 1;
        for(const script_diag *d = an ? an->diags : NULL; d; d = d->next) {
            found |= c->has && strstr(d->msg, c->has) && (d->severity == SCRIPT_DIAG_WARNING) == (c->warning != 0);
        }
        int ok = c->has ? found : errors == 0;
        if(!ok) {
            fails++;
            fprintf(stderr, "Case %zu failed: \"%s\", expected %s%s\n", n + 1, c->script, c->has ? c->has : "no errors", c->warning ? " (warning)" : "");
            for(const script_diag *d = an ? an->diags : NULL; d; d = d->next) {
                char *str = script_diag_format(d);
                fprintf(stderr, "    %s\n", str);
                free(str);
            }
        }
        script_analysis_free(an);
    }
    fprintf(stderr, "%zu check cases, %i failures.\n", n, fails);
    script_session_free(s);
    jibal_free(jibal);
    const char *files[] = {"foo.jbs", "bad.jbs", "dyn.jbs", "priv.jbs", "plain.jbs"};
    for(size_t i = 0; i < sizeof(files) / sizeof(files[0]); i++) {
        char path[4096];
        snprintf(path, sizeof(path), "%s/%s", dir, files[i]);
        unlink(path);
    }
    rmdir(dir);
    return fails ? EXIT_FAILURE : EXIT_SUCCESS;
}
