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
#include "lexer.h"

void script_lexer_init(script_lexer *lx, const char *text, size_t len) {
    script_lexer_init_at(lx, text, len, 0, 1, 1);
}

void script_lexer_init_at(script_lexer *lx, const char *text, size_t len, size_t pos, int line, int col) {
    lx->text = text;
    lx->len = len;
    lx->pos = pos;
    lx->line = line;
    lx->col = col;
}

void script_token_free(script_token *tok) {
    if(!tok) {
        return;
    }
    free(tok->str);
    tok->str = NULL;
}

const char *script_token_type_name(script_token_type type) {
    switch(type) {
        case SCRIPT_TOK_EOF: return "end of input";
        case SCRIPT_TOK_NEWLINE: return "end of line";
        case SCRIPT_TOK_SEMICOLON: return "\";\"";
        case SCRIPT_TOK_LBRACE: return "\"{\"";
        case SCRIPT_TOK_RBRACE: return "\"}\"";
        case SCRIPT_TOK_LPAREN: return "\"(\"";
        case SCRIPT_TOK_RPAREN: return "\")\"";
        case SCRIPT_TOK_LBRACKET: return "\"[\"";
        case SCRIPT_TOK_RBRACKET: return "\"]\"";
        case SCRIPT_TOK_COMMA: return "\",\"";
        case SCRIPT_TOK_COLON: return "\":\"";
        case SCRIPT_TOK_QUESTION: return "\"?\"";
        case SCRIPT_TOK_ASSIGN: return "\"=\"";
        case SCRIPT_TOK_OP_ASSIGN: return "an assignment operator";
        case SCRIPT_TOK_MEMBER: return "\".\"";
        case SCRIPT_TOK_OP: return "operator";
        case SCRIPT_TOK_NUMBER: return "number";
        case SCRIPT_TOK_STRING: return "string";
        case SCRIPT_TOK_IDENT: return "identifier";
        case SCRIPT_TOK_WORD: return "word";
        case SCRIPT_TOK_COMMENT: return "comment";
        case SCRIPT_TOK_ERROR: return "error";
    }
    return "unknown";
}

int script_is_ident_start(char c) {
    return isalpha((unsigned char)c) || c == '_';
}

int script_is_ident_char(char c) {
    return isalnum((unsigned char)c) || c == '_';
}

static char cur(const script_lexer *lx) {
    return lx->pos < lx->len ? lx->text[lx->pos] : '\0';
}

static char peek(const script_lexer *lx, size_t offset) {
    return lx->pos + offset < lx->len ? lx->text[lx->pos + offset] : '\0';
}

static void advance(script_lexer *lx, size_t n) {
    for(size_t i = 0; i < n && lx->pos < lx->len; i++) {
        if(lx->text[lx->pos] == '\n') {
            lx->line++;
            lx->col = 1;
        } else {
            lx->col++;
        }
        lx->pos++;
    }
}

static int is_line_continuation(const script_lexer *lx) {
    if(cur(lx) != '\\') {
        return 0;
    }
    if(peek(lx, 1) == '\n') {
        return 2;
    }
    if(peek(lx, 1) == '\r' && peek(lx, 2) == '\n') {
        return 3;
    }
    return 0;
}

static void skip_whitespace(script_lexer *lx) {
    while(lx->pos < lx->len) {
        char c = cur(lx);
        if(c == ' ' || c == '\t' || c == '\r' || c == '\f' || c == '\v') {
            advance(lx, 1);
            continue;
        }
        int n = is_line_continuation(lx);
        if(n) {
            advance(lx, (size_t)n);
            continue;
        }
        break;
    }
}

int script_lexer_at_line_start(const script_lexer *lx) {
    size_t p = lx->pos;
    while(p > 0) {
        char c = lx->text[p - 1];
        if(c == '\n') {
            return 1;
        }
        if(c != ' ' && c != '\t' && c != '\r') {
            return 0;
        }
        p--;
    }
    return 1;
}

void script_lexer_skip_to_eol(script_lexer *lx) {
    while(lx->pos < lx->len && cur(lx) != '\n') {
        advance(lx, 1);
    }
}

static void tok_begin(const script_lexer *lx, script_token *tok, script_token_type type) {
    memset(tok, 0, sizeof(script_token));
    tok->type = type;
    tok->loc.pos = lx->pos;
    tok->loc.line = lx->line;
    tok->loc.col = lx->col;
    tok->dim = script_dim_none;
}

static void tok_end(const script_lexer *lx, script_token *tok) {
    tok->loc.len = lx->pos - tok->loc.pos;
}

static int string_escape(char c) { /* Character of escape \c in double quotes, 0: unknown */
    switch(c) {
        case 'n': return '\n';
        case 't': return '\t';
        case 'r': return '\r';
        case '\\': return '\\';
        case '"': return '"';
        default: return 0;
    }
}

static int lex_string(script_lexer *lx, script_token *tok) { /* "a\tb" has escapes, 'C:\data' is as written ('' is a quote) */
    tok_begin(lx, tok, SCRIPT_TOK_STRING);
    char q = cur(lx);
    size_t i = lx->pos + 1, n = 0;
    int closed = 0;
    size_t bad = 0; /* Position of an unknown escape + 1 */
    while(i < lx->len && lx->text[i] != '\n') { /* Length first, then the string */
        char c = lx->text[i];
        if(q == '"' && c == '\\' && i + 1 < lx->len && lx->text[i + 1] != '\n') {
            if(!bad && !string_escape(lx->text[i + 1])) {
                bad = i + 1;
            }
            i += 2;
            n++;
            continue;
        }
        if(c == q) {
            if(q == '\'' && i + 1 < lx->len && lx->text[i + 1] == '\'') {
                i += 2;
                n++;
                continue;
            }
            closed = 1;
            break;
        }
        i++;
        n++;
    }
    if(!closed || bad) {
        if(bad) {
            advance(lx, bad - 1 - lx->pos);
            tok_begin(lx, tok, SCRIPT_TOK_ERROR);
            advance(lx, 2);
            tok->err = "unknown escape in a string (escapes are \\n, \\t, \\r, \\\\ and \\\"), in single quotes backslashes are as written: 'C:\\data'";
            if(closed) { /* Skip the rest of the string */
                advance(lx, i + 1 - lx->pos);
            }
        } else {
            advance(lx, i - lx->pos);
            tok->type = SCRIPT_TOK_ERROR;
            tok->err = "unterminated string";
        }
        tok_end(lx, tok);
        return 0;
    }
    char *out = malloc(n + 1);
    size_t k = 0;
    for(size_t j = lx->pos + 1; j < i; j++) {
        char c = lx->text[j];
        if(q == '"' && c == '\\') {
            out[k++] = (char)string_escape(lx->text[++j]);
        } else if(q == '\'' && c == '\'') {
            out[k++] = c;
            j++;
        } else {
            out[k++] = c;
        }
    }
    out[k] = '\0';
    advance(lx, i + 1 - lx->pos);
    tok_end(lx, tok);
    tok->str = out;
    return 0;
}

static void lex_comment(script_lexer *lx, script_token *tok) {
    tok_begin(lx, tok, SCRIPT_TOK_COMMENT);
    script_lexer_skip_to_eol(lx);
    tok_end(lx, tok);
}

static int is_spaced_continuation(const script_lexer *lx) { /* "\\" with only spaces after it: not a line continuation */
    if(cur(lx) != '\\') {
        return 0;
    }
    size_t n = 1;
    while(peek(lx, n) == ' ' || peek(lx, n) == '\t') {
        n++;
    }
    char c = peek(lx, n);
    return n > 1 && (c == '\n' || c == '\r' || c == '\0');
}

static int lex_spaced_continuation(script_lexer *lx, script_token *tok) {
    if(!is_spaced_continuation(lx)) {
        return 0;
    }
    tok_begin(lx, tok, SCRIPT_TOK_ERROR);
    tok->err = "\"\\\" continues a line only at the very end of it, remove the spaces after it";
    advance(lx, 1);
    tok_end(lx, tok);
    return 1;
}

static void lex_word(script_lexer *lx, script_token *tok) {
    tok_begin(lx, tok, SCRIPT_TOK_WORD);
    int depth = 0;
    while(lx->pos < lx->len) {
        char c = cur(lx);
        if(c == '\n') {
            break;
        }
        if(depth == 0 && (c == ' ' || c == '\t' || c == '\r' || c == ';' || c == '{' || c == '}')) {
            break;
        }
        if(depth == 0 && is_line_continuation(lx)) {
            break;
        }
        if(c == '(' || c == '[') {
            depth++;
        } else if((c == ')' || c == ']') && depth > 0) {
            depth--;
        } else if((c == '"' || c == '\'') && depth > 0) {
            char q = c;
            advance(lx, 1);
            while(lx->pos < lx->len && cur(lx) != q && cur(lx) != '\n') {
                if(q == '"' && cur(lx) == '\\' && peek(lx, 1) != '\n' && peek(lx, 1) != '\0') {
                    advance(lx, 1);
                }
                advance(lx, 1);
            }
            if(cur(lx) != q) {
                break;
            }
        }
        advance(lx, 1);
    }
    tok_end(lx, tok);
    if(depth > 0) {
        tok->type = SCRIPT_TOK_ERROR;
        tok->err = "unbalanced parentheses or brackets";
    }
}

static int lex_hex(script_lexer *lx, script_token *tok) { /* 0xFF: dimensionless integer, no unit */
    if(cur(lx) != '0' || (peek(lx, 1) != 'x' && peek(lx, 1) != 'X') || !isxdigit((unsigned char)peek(lx, 2))) {
        return 0;
    }
    tok_begin(lx, tok, SCRIPT_TOK_NUMBER);
    advance(lx, 2);
    double num = 0.0;
    while(isxdigit((unsigned char)cur(lx))) {
        int c = cur(lx);
        num = 16.0 * num + (isdigit(c) ? c - '0' : tolower(c) - 'a' + 10);
        advance(lx, 1);
    }
    tok->num = num;
    tok->dim = script_dim_none;
    if(num >= 9007199254740992.0) { /* 2^53, integers above are not exact */
        tok->type = SCRIPT_TOK_ERROR;
        tok->err = "hexadecimal number is too large (maximum is 0x1FFFFFFFFFFFFF)";
    } else if(script_is_ident_char(cur(lx)) || cur(lx) == '.') {
        while(script_is_ident_char(cur(lx)) || cur(lx) == '.') {
            advance(lx, 1);
        }
        tok->type = SCRIPT_TOK_ERROR;
        tok->err = "invalid hexadecimal number (digits are 0-9 and A-F, no units)";
    }
    tok_end(lx, tok);
    return 1;
}

static void lex_number(script_lexer *lx, script_token *tok) {
    if(lex_hex(lx, tok)) {
        return;
    }
    tok_begin(lx, tok, SCRIPT_TOK_NUMBER);
    double num;
    size_t n = script_number_scan(lx->text + lx->pos, &num);
    advance(lx, n);
    tok->num = num;
    tok->dim = script_dim_none;
    /* Optional unit: "2MeV", "2 MeV" */
    script_lexer save = *lx;
    while(cur(lx) == ' ' || cur(lx) == '\t') {
        advance(lx, 1);
    }
    script_quantity u;
    int e10 = 0;
    size_t ul = 0;
    if(lx->pos < lx->len) {
        char buf[64];
        size_t avail = lx->len - lx->pos;
        size_t l = avail < sizeof(buf) - 1 ? avail : sizeof(buf) - 1;
        memcpy(buf, lx->text + lx->pos, l);
        buf[l] = '\0';
        ul = script_unit_parse_scaled(buf, &u, &e10);
        if(ul && ul < l && buf[ul] == '(') { /* "3 min(a, b)" is a call, not minutes */
            ul = 0;
        }
    }
    if(ul) {
        tok->unit_pos = lx->pos;
        tok->unit_len = ul;
        script_number_scan_e10(lx->text + tok->loc.pos, e10, &tok->num);
        tok->num *= u.value;
        tok->dim = u.dim;
        advance(lx, ul);
    } else {
        *lx = save;
    }
    tok_end(lx, tok);
}

static int lex_op(script_lexer *lx, script_token *tok) {
    char c = cur(lx);
    char c2 = peek(lx, 1);
    script_token_type type = SCRIPT_TOK_OP;
    script_op op = SCRIPT_OP_NONE;
    size_t n = 1;
    switch(c) {
        case '+': op = SCRIPT_OP_ADD; break;
        case '-': op = SCRIPT_OP_SUB; break;
        case '*':
            if(c2 == '*') {
                op = SCRIPT_OP_POW;
                n = 2;
            } else {
                op = SCRIPT_OP_MUL;
            }
            break;
        case '/': op = SCRIPT_OP_DIV; break;
        case '%': op = SCRIPT_OP_MOD; break;
        case '=':
            if(c2 == '=') {
                op = SCRIPT_OP_EQ;
                n = 2;
            } else {
                type = SCRIPT_TOK_ASSIGN;
            }
            break;
        case '!':
            if(c2 == '=') {
                op = SCRIPT_OP_NE;
                n = 2;
            } else {
                op = SCRIPT_OP_NOT;
            }
            break;
        case '<':
            if(c2 == '=') {
                op = SCRIPT_OP_LE;
                n = 2;
            } else {
                op = SCRIPT_OP_LT;
            }
            break;
        case '>':
            if(c2 == '=') {
                op = SCRIPT_OP_GE;
                n = 2;
            } else {
                op = SCRIPT_OP_GT;
            }
            break;
        case '&':
            if(c2 != '&') {
                return -1;
            }
            op = SCRIPT_OP_AND;
            n = 2;
            break;
        case '|':
            if(c2 != '|') {
                return -1;
            }
            op = SCRIPT_OP_OR;
            n = 2;
            break;
        case '.': {
            char prev = lx->pos > 0 ? lx->text[lx->pos - 1] : '\0';
            if((script_is_ident_char(prev) || prev == ']' || prev == ')') && script_is_ident_start(c2)) {
                type = SCRIPT_TOK_MEMBER;
            } else {
                op = SCRIPT_OP_CONCAT;
            }
            break;
        }
        case '(': type = SCRIPT_TOK_LPAREN; break;
        case ')': type = SCRIPT_TOK_RPAREN; break;
        case '[': type = SCRIPT_TOK_LBRACKET; break;
        case ']': type = SCRIPT_TOK_RBRACKET; break;
        case '{': type = SCRIPT_TOK_LBRACE; break;
        case '}': type = SCRIPT_TOK_RBRACE; break;
        case ',': type = SCRIPT_TOK_COMMA; break;
        case ':': type = SCRIPT_TOK_COLON; break;
        case '?': type = SCRIPT_TOK_QUESTION; break;
        case ';': type = SCRIPT_TOK_SEMICOLON; break;
        default:
            return -1;
    }
    if(type == SCRIPT_TOK_OP && n == 1 && c2 == '=' && (op == SCRIPT_OP_ADD || op == SCRIPT_OP_SUB || op == SCRIPT_OP_MUL || op == SCRIPT_OP_DIV || op == SCRIPT_OP_MOD || op == SCRIPT_OP_CONCAT)) {
        type = SCRIPT_TOK_OP_ASSIGN;
        n = 2;
    }
    tok_begin(lx, tok, type);
    tok->op = op;
    advance(lx, n);
    tok_end(lx, tok);
    return 0;
}

int script_lexer_next(script_lexer *lx, script_lex_mode mode, script_token *tok) {
    skip_whitespace(lx);
    if(lx->pos >= lx->len) {
        tok_begin(lx, tok, SCRIPT_TOK_EOF);
        return 0;
    }
    char c = cur(lx);
    if(c == '\n') {
        tok_begin(lx, tok, SCRIPT_TOK_NEWLINE);
        advance(lx, 1);
        tok_end(lx, tok);
        return 0;
    }
    if(c == '#') {
        lex_comment(lx, tok);
        return 0;
    }
    if(c == '"' || c == '\'') {
        return lex_string(lx, tok);
    }
    if(mode == SCRIPT_LEX_ARG) {
        if(c == ';' || c == '{' || c == '}') {
            return lex_op(lx, tok);
        }
        if(lex_spaced_continuation(lx, tok)) {
            return 0;
        }
        lex_word(lx, tok);
        return 0;
    }
    if(isdigit((unsigned char)c) || (c == '.' && isdigit((unsigned char)peek(lx, 1)))) {
        lex_number(lx, tok);
        return 0;
    }
    if(script_is_ident_start(c)) {
        tok_begin(lx, tok, SCRIPT_TOK_IDENT);
        while(script_is_ident_char(cur(lx))) {
            advance(lx, 1);
        }
        tok_end(lx, tok);
        return 0;
    }
    if(lex_op(lx, tok) == 0) {
        return 0;
    }
    if(lex_spaced_continuation(lx, tok)) {
        return 0;
    }
    tok_begin(lx, tok, SCRIPT_TOK_ERROR);
    tok->err = c == '^' ? "use ** for powers (2**3), ^ is not an operator (bits_xor(a, b) is exclusive or)" : "unexpected character";
    advance(lx, 1);
    tok_end(lx, tok);
    return 0;
}
