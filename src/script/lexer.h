/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    In command argument mode a token is a whitespace delimited word
    (parentheses and brackets may contain whitespace) or a string.
 */

#ifndef JABS_SCRIPT_LEXER_H
#define JABS_SCRIPT_LEXER_H

#include <stddef.h>
#include "units.h"
#include "value.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    SCRIPT_TOK_EOF = 0,
    SCRIPT_TOK_NEWLINE,
    SCRIPT_TOK_SEMICOLON,
    SCRIPT_TOK_LBRACE,
    SCRIPT_TOK_RBRACE,
    SCRIPT_TOK_LPAREN,
    SCRIPT_TOK_RPAREN,
    SCRIPT_TOK_LBRACKET,
    SCRIPT_TOK_RBRACKET,
    SCRIPT_TOK_COMMA,
    SCRIPT_TOK_COLON,
    SCRIPT_TOK_QUESTION,
    SCRIPT_TOK_ASSIGN,
    SCRIPT_TOK_OP_ASSIGN, /* += -= *= /= %= .=, op is the operator */
    SCRIPT_TOK_MEMBER, /* sim.energy */
    SCRIPT_TOK_OP,
    SCRIPT_TOK_NUMBER,
    SCRIPT_TOK_STRING,
    SCRIPT_TOK_IDENT,
    SCRIPT_TOK_WORD,
    SCRIPT_TOK_COMMENT,
    SCRIPT_TOK_ERROR
} script_token_type;

typedef enum {
    SCRIPT_LEX_EXPR = 0,
    SCRIPT_LEX_ARG = 1
} script_lex_mode;

typedef struct script_loc {
    size_t pos;
    size_t len;
    int line; /* 1-based */
    int col; /* 1-based, in bytes */
} script_loc;

typedef struct script_token {
    script_token_type type;
    script_loc loc;
    script_op op;
    double num; /* SI */
    script_dim dim;
    size_t unit_pos;
    size_t unit_len;
    char *str;
    const char *err;
} script_token;

typedef struct script_lexer {
    const char *text;
    size_t len;
    size_t pos;
    int line;
    int col;
} script_lexer;

void script_lexer_init(script_lexer *lx, const char *text, size_t len);
void script_lexer_init_at(script_lexer *lx, const char *text, size_t len, size_t pos, int line, int col); /* Locations refer to the larger source */
int script_lexer_next(script_lexer *lx, script_lex_mode mode, script_token *tok); /* Free tok with script_token_free() */
void script_token_free(script_token *tok);
const char *script_token_type_name(script_token_type type);
int script_lexer_at_line_start(const script_lexer *lx);
void script_lexer_skip_to_eol(script_lexer *lx);
int script_is_ident_start(char c);
int script_is_ident_char(char c);

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_LEXER_H
