/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_SCRIPT_PARSER_H
#define JABS_SCRIPT_PARSER_H

#include "ast.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Returns a (possibly partial) program even on errors, which are appended to diags */
script_program *script_parse(const char *text, size_t len, const char *filename, script_diag **diags);
script_program *script_parse_function_body(const char *text, size_t len, const char *filename, script_diag **diags); /* As in a function block (eval in a function): return and global, no function definitions or import */
script_program *script_parse_scoped(const char *text, size_t len, const char *filename, script_diag **diags, int in_function, const script_scope *scope); /* Local variables of scope are known (eval in a block) */

/* Parses text[start, end), line and col are those of text[start] */
script_expr *script_parse_expression(const char *text, size_t start, size_t end, int line, int col, const char *filename, script_diag **diags);
script_expr *script_parse_expression_scoped(const char *text, size_t start, size_t end, int line, int col, const char *filename, script_diag **diags, const script_scope *scope);

int script_is_keyword(const char *name, size_t len);
char *script_module_name(const char *spec); /* "foo" or "dir/foo.jbs" gives "foo", NULL if that is not a name. Caller frees. */

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_PARSER_H
