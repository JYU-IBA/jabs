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
#include <stdint.h>
#include "parser.h"

#define PARSER_DEPTH_MAX 200

typedef struct parser {
    script_lexer lx;
    const char *filename;
    script_diag **diags;
    int incomplete;
    int failed; /* Suppresses cascading errors until recovery */
    int depth;
    int in_function; /* Body of function name(...) = { } */
    int module; /* Started with a module declaration */
    size_t n_top; /* Statements at the top level so far */
    const script_scope *scope; /* Blocks with local variables around */
    uintptr_t id; /* Of the program, internal names of local variables are unique among programs */
    size_t n_ilocals; /* Local variables declared so far */
    const script_stmt *function; /* Its definition (parameters) */
    int la_valid; /* Lookahead: token la at la_from (expression mode), lexer after it la_to */
    script_lexer la_from;
    script_lexer la_to;
    script_token la;
} parser;

static const char *keywords[] = {"if", "else", "while", "do", "for", "print", "eval", "undefine", "break", "continue", "exit", "function", "return", "global", "jump", "import", "module", "private", "local", NULL};

int script_is_keyword(const char *name, size_t len) {
    for(const char **k = keywords; *k; k++) {
        if(strlen(*k) == len && strncmp(*k, name, len) == 0) {
            return 1;
        }
    }
    return 0;
}

static char *substr_dup(const char *s, size_t len);

static char *name_resolved(const parser *p, const char *text, size_t len) { /* The internal name if a local variable */
    char *name = substr_dup(text, len);
    const char *internal = script_scope_find(p->scope, name);
    if(internal) {
        free(name);
        name = substr_dup(internal, strlen(internal));
    }
    return name;
}

static void command_locals(const parser *p, script_stmt *s) { /* Local variables visible at a command, for its words (checks) */
    const script_scope *chain[PARSER_DEPTH_MAX + 2];
    size_t n = 0;
    for(const script_scope *sc = p->scope; sc && n < sizeof(chain) / sizeof(chain[0]); sc = sc->up) {
        chain[n++] = sc;
    }
    while(n-- > 0) { /* Outermost first, inner ones are found first (script_scope_find() searches from the end) */
        const script_stmt *b = chain[n]->block;
        size_t m = chain[n]->n_active < b->n_locals ? chain[n]->n_active : b->n_locals;
        for(size_t i = 0; i < m; i++) {
            s->locals = realloc(s->locals, sizeof(char *) * (s->n_locals + 1));
            s->ilocals = realloc(s->ilocals, sizeof(char *) * (s->n_locals + 1));
            s->locals[s->n_locals] = substr_dup(b->locals[i], strlen(b->locals[i]));
            s->ilocals[s->n_locals++] = substr_dup(b->ilocals[i], strlen(b->ilocals[i]));
        }
    }
}

char *script_module_name(const char *spec) {
    const char *base = spec;
    for(const char *c = spec; *c; c++) {
        if(*c == '/' || *c == '\\') {
            base = c + 1;
        }
    }
    size_t len = strlen(base);
    if(len > 4 && strcmp(base + len - 4, ".jbs") == 0) {
        len -= 4;
    }
    if(!len || !script_is_ident_start(base[0]) || script_is_keyword(base, len)) {
        return NULL;
    }
    for(size_t i = 1; i < len; i++) {
        if(!script_is_ident_char(base[i])) {
            return NULL;
        }
    }
    char *out = malloc(len + 1);
    memcpy(out, base, len);
    out[len] = '\0';
    return out;
}

static char *substr_dup(const char *s, size_t len) {
    char *out = malloc(len + 1);
    memcpy(out, s, len);
    out[len] = '\0';
    return out;
}

static void error_at(parser *p, script_loc loc, const char *fmt, const char *a) {
    if(p->failed) {
        return;
    }
    p->failed = 1;
    script_diag_add(p->diags, SCRIPT_DIAG_ERROR, p->filename, loc, fmt, a ? a : "");
}

static int paren_spaced(const script_token *name, const script_token *paren) { /* Calls and definitions are written f(x), not f (x) */
    return paren->loc.pos != name->loc.pos + name->loc.len;
}

static void error_paren_spaced(parser *p, const script_token *paren);

static int la_here(const parser *p) {
    return p->la_valid && p->la_from.pos == p->lx.pos && p->la_from.text == p->lx.text && p->la_from.len == p->lx.len;
}

static void parser_free(parser *p) {
    if(p->la_valid) {
        script_token_free(&p->la);
        p->la_valid = 0;
    }
}

static void peek(parser *p, script_token *tok) { /* String value is not kept, use take() for that. Lexed once for peek() and take(). */
    if(!la_here(p)) {
        parser_free(p);
        p->la_from = p->lx;
        script_lexer_next(&p->lx, SCRIPT_LEX_EXPR, &p->la);
        p->la_to = p->lx;
        p->lx = p->la_from;
        p->la_valid = 1;
    }
    *tok = p->la;
    tok->str = NULL;
}

static void take(parser *p, script_token *tok) {
    if(la_here(p)) {
        *tok = p->la;
        p->lx = p->la_to;
        p->la_valid = 0;
        return;
    }
    script_lexer_next(&p->lx, SCRIPT_LEX_EXPR, tok);
}

static void skip(parser *p) {
    script_token t;
    take(p, &t);
    script_token_free(&t);
}

static int tok_is_ident(const parser *p, const script_token *t, const char *name) {
    return t->type == SCRIPT_TOK_IDENT && strlen(name) == t->loc.len && strncmp(p->lx.text + t->loc.pos, name, t->loc.len) == 0;
}

static const char *tok_describe(const parser *p, const script_token *t, char *buf, size_t n) {
    if(t->type == SCRIPT_TOK_EOF || t->type == SCRIPT_TOK_NEWLINE || t->type == SCRIPT_TOK_ERROR) {
        return t->type == SCRIPT_TOK_ERROR ? t->err : script_token_type_name(t->type);
    }
    size_t l = t->loc.len < n - 3 ? t->loc.len : n - 3;
    buf[0] = '"';
    memcpy(buf + 1, p->lx.text + t->loc.pos, l);
    buf[l + 1] = '"';
    buf[l + 2] = '\0';
    return buf;
}

static void error_paren_spaced(parser *p, const script_token *paren) {
    error_at(p, paren->loc, "no space is allowed before \"(\" of a function%s", NULL);
}

static void error_unexpected(parser *p, const script_token *t, const char *expected) {
    if(p->failed) {
        return;
    }
    char buf[64];
    char msg[256];
    if(t->type == SCRIPT_TOK_ERROR) {
        snprintf(msg, sizeof(msg), "%s", t->err);
    } else if(expected) {
        snprintf(msg, sizeof(msg), "expected %s, got %s", expected, tok_describe(p, t, buf, sizeof(buf)));
    } else {
        snprintf(msg, sizeof(msg), "unexpected %s", tok_describe(p, t, buf, sizeof(buf)));
    }
    error_at(p, t->loc, "%s", msg);
}

static int expect(parser *p, script_token_type type, const char *what) {
    script_token t;
    take(p, &t);
    if(t.type != type) {
        error_unexpected(p, &t, what);
        script_token_free(&t);
        return -1;
    }
    script_token_free(&t);
    return 0;
}

static script_loc loc_span(script_loc a, script_loc b) {
    script_loc out = a;
    if(b.pos + b.len > a.pos) {
        out.len = b.pos + b.len - a.pos;
    }
    return out;
}

/* Expressions */

static script_expr *parse_expr(parser *p);
static script_expr *parse_unary(parser *p);

static script_expr *make_binary(script_op op, script_expr *a, script_expr *b) {
    script_expr *e = script_expr_new(SCRIPT_EXPR_BINARY, loc_span(a->loc, b->loc));
    e->op = op;
    e->a = a;
    e->b = b;
    return e;
}

static int parse_call_args(parser *p, script_expr *call) { /* Also elements of a list, up to "]" */
    script_token_type close = call->kind == SCRIPT_EXPR_LIST ? SCRIPT_TOK_RBRACKET : SCRIPT_TOK_RPAREN;
    script_token t;
    peek(p, &t);
    if(t.type == close) {
        skip(p);
        call->loc = loc_span(call->loc, t.loc);
        return 0;
    }
    while(1) {
        size_t start = t.loc.pos;
        script_expr *arg = parse_expr(p);
        if(!arg) {
            return -1;
        }
        call->args = realloc(call->args, sizeof(script_expr *) * (call->n_args + 1));
        call->args[call->n_args++] = arg;
        take(p, &t);
        if(call->kind == SCRIPT_EXPR_CALL && call->name && call->n_args == 1 && strcmp(call->name, "assert") == 0) { /* Condition as written, for the error */
            size_t end = t.loc.pos;
            while(end > start && (p->lx.text[end - 1] == ' ' || p->lx.text[end - 1] == '\t')) {
                end--;
            }
            call->val = script_value_string_take(substr_dup(p->lx.text + start, end - start));
        }
        if(t.type == SCRIPT_TOK_COMMA) {
            script_token_free(&t);
            peek(p, &t);
            continue;
        }
        if(t.type == close) {
            call->loc = loc_span(call->loc, t.loc);
            return 0;
        }
        error_unexpected(p, &t, close == SCRIPT_TOK_RBRACKET ? "\",\" or \"]\"" : "\",\" or \")\"");
        script_token_free(&t);
        return -1;
    }
}

static script_expr *parse_record(parser *p, script_loc open) { /* {name: value, ...}, after "{" */
    script_expr *e = script_expr_new(SCRIPT_EXPR_RECORD, open);
    e->shape = script_shape_new();
    script_token t;
    while(1) {
        take(p, &t);
        if(t.type == SCRIPT_TOK_RBRACE && e->n_args == 0) {
            error_at(p, t.loc, "a record needs at least one field, e.g. {name: %s}", "\"Au\"");
            break;
        }
        if(t.type != SCRIPT_TOK_IDENT) {
            error_unexpected(p, &t, "a field name");
            break;
        }
        char *name = substr_dup(p->lx.text + t.loc.pos, t.loc.len);
        if(script_shape_index(e->shape, name) >= 0) {
            error_at(p, t.loc, "field \"%s\" is given twice", name);
            free(name);
            break;
        }
        script_token_free(&t);
        take(p, &t);
        if(t.type != SCRIPT_TOK_COLON) {
            error_unexpected(p, &t, "\":\" after the field name");
            free(name);
            break;
        }
        script_token_free(&t);
        script_expr *v = parse_expr(p);
        if(!v) {
            free(name);
            script_expr_free(e);
            return NULL;
        }
        e->args = realloc(e->args, sizeof(script_expr *) * (e->n_args + 1));
        e->args[e->n_args++] = v;
        script_shape_add(&e->shape, name);
        free(name);
        take(p, &t);
        if(t.type == SCRIPT_TOK_COMMA) {
            script_token_free(&t);
            continue;
        }
        if(t.type == SCRIPT_TOK_RBRACE) {
            e->loc = loc_span(e->loc, t.loc);
            return e;
        }
        error_unexpected(p, &t, "\",\" or \"}\"");
        break;
    }
    script_token_free(&t);
    script_expr_free(e);
    return NULL;
}

static script_expr *parse_primary(parser *p) {
    script_token t;
    take(p, &t);
    script_expr *e = NULL;
    switch(t.type) {
        case SCRIPT_TOK_NUMBER:
            e = script_expr_new(SCRIPT_EXPR_LITERAL, t.loc);
            e->val = script_value_number(t.num, t.dim);
            return e;
        case SCRIPT_TOK_STRING:
            e = script_expr_new(SCRIPT_EXPR_LITERAL, t.loc);
            e->val = script_value_string_take(t.str);
            t.str = NULL;
            return e;
        case SCRIPT_TOK_IDENT: {
            script_token t2;
            peek(p, &t2);
            if(script_is_keyword(p->lx.text + t.loc.pos, t.loc.len)) {
                char *kw = substr_dup(p->lx.text + t.loc.pos, t.loc.len);
                error_at(p, t.loc, "keyword \"%s\" can not be used in an expression", kw);
                free(kw);
                script_token_free(&t2);
                return NULL;
            }
            if(t2.type == SCRIPT_TOK_LPAREN) {
                if(paren_spaced(&t, &t2)) {
                    error_paren_spaced(p, &t2);
                    return NULL;
                }
                skip(p);
                e = script_expr_new(SCRIPT_EXPR_CALL, t.loc);
                e->name = substr_dup(p->lx.text + t.loc.pos, t.loc.len);
                if(parse_call_args(p, e)) {
                    script_expr_free(e);
                    return NULL;
                }
                return e;
            }
            script_token_free(&t2);
            e = script_expr_new(SCRIPT_EXPR_VAR, t.loc);
            e->name = name_resolved(p, p->lx.text + t.loc.pos, t.loc.len);
            return e;
        }
        case SCRIPT_TOK_LBRACE:
            return parse_record(p, t.loc);
        case SCRIPT_TOK_LBRACKET:
            e = script_expr_new(SCRIPT_EXPR_LIST, t.loc);
            if(parse_call_args(p, e)) {
                script_expr_free(e);
                return NULL;
            }
            return e;
        case SCRIPT_TOK_LPAREN:
            e = parse_expr(p);
            if(!e) {
                return NULL;
            }
            if(expect(p, SCRIPT_TOK_RPAREN, "\")\"")) {
                script_expr_free(e);
                return NULL;
            }
            return e;
        default:
            break;
    }
    error_unexpected(p, &t, "a value");
    script_token_free(&t);
    return NULL;
}

static int is_star(const script_token *t) {
    return t->type == SCRIPT_TOK_OP && t->op == SCRIPT_OP_MUL;
}

static int is_incr(parser *p, const script_expr *e, const script_token *t) { /* e++ or e-- after a variable, list element or member, as in C: n++ + 1 is (n++) + 1 */
    if(e->kind != SCRIPT_EXPR_VAR && e->kind != SCRIPT_EXPR_INDEX && e->kind != SCRIPT_EXPR_MEMBER) {
        return 0;
    }
    if(t->type != SCRIPT_TOK_OP || (t->op != SCRIPT_OP_ADD && t->op != SCRIPT_OP_SUB)) {
        return 0;
    }
    script_lexer save = p->lx;
    script_token t2;
    skip(p);
    take(p, &t2);
    int result = t2.type == SCRIPT_TOK_OP && t2.op == t->op && t2.loc.pos == t->loc.pos + 1;
    script_token_free(&t2);
    p->lx = save;
    return result;
}

static script_expr *parse_postfix_incr(parser *p, int allow_incr) { /* allow_incr is 0 for targets of assignments */
    script_expr *e = parse_primary(p);
    while(e) {
        script_token t;
        peek(p, &t);
        if(allow_incr && is_incr(p, e, &t)) {
            script_token t2;
            skip(p);
            take(p, &t2);
            script_expr *x = script_expr_new(SCRIPT_EXPR_INCR, loc_span(e->loc, t2.loc));
            x->op = t.op;
            x->a = e;
            script_token_free(&t2);
            return x;
        }
        if(t.type == SCRIPT_TOK_MEMBER) {
            skip(p);
            script_token name;
            take(p, &name);
            if(name.type != SCRIPT_TOK_IDENT) {
                error_unexpected(p, &name, "a name after \".\"");
                script_token_free(&name);
                script_expr_free(e);
                return NULL;
            }
            script_token paren;
            peek(p, &paren);
            int call = paren.type == SCRIPT_TOK_LPAREN && paren.loc.pos == name.loc.pos + name.loc.len;
            script_token_free(&paren);
            if(call) { /* module.name(args) */
                if(e->kind != SCRIPT_EXPR_VAR) {
                    error_at(p, name.loc, "only functions of a module can be called with \".\" (e.g. foo.bar(x))%s", NULL);
                    script_token_free(&name);
                    script_expr_free(e);
                    return NULL;
                }
                skip(p);
                script_expr *c = script_expr_new(SCRIPT_EXPR_CALL, loc_span(e->loc, name.loc));
                c->a = e;
                c->name = substr_dup(p->lx.text + name.loc.pos, name.loc.len);
                script_token_free(&name);
                if(parse_call_args(p, c)) {
                    script_expr_free(c);
                    return NULL;
                }
                e = c;
                continue;
            }
            script_expr *m = script_expr_new(SCRIPT_EXPR_MEMBER, loc_span(e->loc, name.loc));
            m->a = e;
            m->name = substr_dup(p->lx.text + name.loc.pos, name.loc.len);
            script_token_free(&name);
            e = m;
            continue;
        }
        if(t.type == SCRIPT_TOK_LBRACKET) {
            skip(p);
            script_expr *ix = script_expr_new(SCRIPT_EXPR_INDEX, e->loc);
            ix->a = e;
            e = ix;
            script_token t2;
            peek(p, &t2);
            if(is_star(&t2)) {
                skip(p);
            } else if(t2.type != SCRIPT_TOK_COLON) {
                script_token_free(&t2);
                ix->b = parse_expr(p);
                if(!ix->b) {
                    script_expr_free(e);
                    return NULL;
                }
            }
            peek(p, &t2);
            if(t2.type == SCRIPT_TOK_COLON) {
                skip(p);
                ix->is_range = 1;
                peek(p, &t2);
                if(is_star(&t2)) {
                    skip(p);
                } else if(t2.type != SCRIPT_TOK_RBRACKET) {
                    script_token_free(&t2);
                    ix->c = parse_expr(p);
                    if(!ix->c) {
                        script_expr_free(e);
                        return NULL;
                    }
                }
            } else {
                script_token_free(&t2);
            }
            script_token close;
            take(p, &close);
            if(close.type != SCRIPT_TOK_RBRACKET) {
                error_unexpected(p, &close, "\"]\"");
                script_token_free(&close);
                script_expr_free(e);
                return NULL;
            }
            if(!ix->b && !ix->is_range) {
                error_at(p, close.loc, "empty index%s", NULL);
                script_expr_free(e);
                return NULL;
            }
            ix->loc = loc_span(ix->loc, close.loc);
            continue;
        }
        script_token_free(&t);
        break;
    }
    return e;
}

static script_expr *parse_postfix(parser *p) {
    return parse_postfix_incr(p, 1);
}

static script_expr *parse_power(parser *p) {
    script_expr *a = parse_postfix(p);
    if(!a) {
        return NULL;
    }
    script_token t;
    peek(p, &t);
    if(t.type == SCRIPT_TOK_OP && t.op == SCRIPT_OP_POW) {
        skip(p);
        script_expr *b = parse_unary(p); /* Right associative, allows 2**-1 */
        if(!b) {
            script_expr_free(a);
            return NULL;
        }
        return make_binary(SCRIPT_OP_POW, a, b);
    }
    return a;
}

static script_expr *parse_unary(parser *p) {
    if(++p->depth > PARSER_DEPTH_MAX) {
        script_token t;
        peek(p, &t);
        error_at(p, t.loc, "expression nested too deeply%s", NULL);
        script_token_free(&t);
        p->depth--;
        return NULL;
    }
    script_token t;
    peek(p, &t);
    script_expr *e;
    if(t.type == SCRIPT_TOK_OP && (t.op == SCRIPT_OP_SUB || t.op == SCRIPT_OP_ADD || t.op == SCRIPT_OP_NOT)) {
        skip(p);
        script_expr *a = parse_unary(p);
        if(!a) {
            p->depth--;
            return NULL;
        }
        e = script_expr_new(SCRIPT_EXPR_UNARY, loc_span(t.loc, a->loc));
        e->op = (t.op == SCRIPT_OP_SUB) ? SCRIPT_OP_NEG : (t.op == SCRIPT_OP_ADD ? SCRIPT_OP_PLUS : SCRIPT_OP_NOT);
        e->a = a;
    } else {
        script_token_free(&t);
        e = parse_power(p);
    }
    p->depth--;
    return e;
}

typedef script_expr *(*parse_fn)(parser *p);

static script_op binop_match(parser *p, const script_token *t, int level) {
    if(t->type == SCRIPT_TOK_OP) {
        switch(level) {
            case 0: /* multiplicative */
                if(t->op == SCRIPT_OP_MUL || t->op == SCRIPT_OP_DIV || t->op == SCRIPT_OP_MOD) return t->op;
                break;
            case 1: /* additive */
                if(t->op == SCRIPT_OP_ADD || t->op == SCRIPT_OP_SUB || t->op == SCRIPT_OP_CONCAT) return t->op;
                break;
            case 2: /* relational */
                if(t->op == SCRIPT_OP_LT || t->op == SCRIPT_OP_LE || t->op == SCRIPT_OP_GT || t->op == SCRIPT_OP_GE) return t->op;
                break;
            case 3: /* equality */
                if(t->op == SCRIPT_OP_EQ || t->op == SCRIPT_OP_NE) return t->op;
                break;
            case 4:
                if(t->op == SCRIPT_OP_AND) return t->op;
                break;
            case 5:
                if(t->op == SCRIPT_OP_OR) return t->op;
                break;
            default:
                break;
        }
    }
    if(level == 3) {
        if(tok_is_ident(p, t, "eq")) return SCRIPT_OP_STR_EQ;
        if(tok_is_ident(p, t, "ne")) return SCRIPT_OP_STR_NE;
    }
    return SCRIPT_OP_NONE;
}

static script_expr *parse_level(parser *p, int level) {
    script_expr *a = (level == 0) ? parse_unary(p) : parse_level(p, level - 1);
    while(a) {
        script_token t;
        peek(p, &t);
        script_op op = binop_match(p, &t, level);
        script_token_free(&t);
        if(op == SCRIPT_OP_NONE) {
            break;
        }
        skip(p);
        script_expr *b = (level == 0) ? parse_unary(p) : parse_level(p, level - 1);
        if(!b) {
            script_expr_free(a);
            return NULL;
        }
        a = make_binary(op, a, b);
    }
    return a;
}

static script_expr *parse_expr(parser *p) {
    if(++p->depth > PARSER_DEPTH_MAX) {
        script_token t;
        peek(p, &t);
        error_at(p, t.loc, "expression nested too deeply%s", NULL);
        script_token_free(&t);
        p->depth--;
        return NULL;
    }
    script_expr *cond = parse_level(p, 5);
    if(cond) {
        script_token t;
        peek(p, &t);
        if(t.type == SCRIPT_TOK_QUESTION) {
            skip(p);
            script_expr *e = script_expr_new(SCRIPT_EXPR_TERNARY, cond->loc);
            e->a = cond;
            e->b = parse_expr(p);
            if(!e->b || expect(p, SCRIPT_TOK_COLON, "\":\"")) {
                script_expr_free(e);
                p->depth--;
                return NULL;
            }
            e->c = parse_expr(p);
            if(!e->c) {
                script_expr_free(e);
                p->depth--;
                return NULL;
            }
            e->loc = loc_span(e->loc, e->c->loc);
            cond = e;
        } else {
            script_token_free(&t);
        }
    }
    p->depth--;
    return cond;
}

script_expr *script_parse_expression(const char *text, size_t start, size_t end, int line, int col, const char *filename, script_diag **diags) {
    return script_parse_expression_scoped(text, start, end, line, col, filename, diags, NULL);
}

script_expr *script_parse_expression_scoped(const char *text, size_t start, size_t end, int line, int col, const char *filename, script_diag **diags, const script_scope *scope) {
    parser p = {.filename = filename, .diags = diags, .scope = scope};
    script_lexer_init_at(&p.lx, text, end, start, line, col);
    script_expr *e = parse_expr(&p);
    if(e) {
        script_token t;
        take(&p, &t);
        if(t.type != SCRIPT_TOK_EOF) {
            error_unexpected(&p, &t, NULL);
            script_expr_free(e);
            e = NULL;
        }
        script_token_free(&t);
    }
    parser_free(&p);
    return e;
}

/* Statements */

typedef enum {
    PARSE_OK = 0,
    PARSE_NOTHING = 1, /* E.g. a REM comment */
    PARSE_ERROR = -1
} parse_status;

static parse_status parse_statement(parser *p, script_stmt **out);
static script_stmt *parse_block_body(parser *p, script_loc open_loc, int braced);

static int is_end_of_statement(const script_token *t) {
    return t->type == SCRIPT_TOK_NEWLINE || t->type == SCRIPT_TOK_SEMICOLON || t->type == SCRIPT_TOK_EOF ||
           t->type == SCRIPT_TOK_RBRACE || t->type == SCRIPT_TOK_COMMENT;
}

static int is_step(parser *p, const script_token *t) { /* After a target: ++ or -- (adjacent) and the end of the statement */
    if(t->type != SCRIPT_TOK_OP || (t->op != SCRIPT_OP_ADD && t->op != SCRIPT_OP_SUB)) {
        return 0;
    }
    script_lexer save = p->lx;
    script_token t2, t3;
    take(p, &t2);
    peek(p, &t3);
    int result = t2.type == SCRIPT_TOK_OP && t2.op == t->op && t2.loc.pos == t->loc.pos + 1 && is_end_of_statement(&t3);
    script_token_free(&t2);
    script_token_free(&t3);
    p->lx = save;
    return result;
}

static int is_print_call(parser *p) { /* Lookahead: ( ... ) and the end of the statement. print (a) + 1, b is not one. */
    script_lexer save = p->lx;
    script_token t;
    take(p, &t);
    int depth = (t.type == SCRIPT_TOK_LPAREN);
    int result = 0;
    while(depth > 0) {
        script_token_free(&t);
        take(p, &t);
        if(t.type == SCRIPT_TOK_LPAREN) {
            depth++;
        } else if(t.type == SCRIPT_TOK_RPAREN) {
            depth--;
        } else if(t.type == SCRIPT_TOK_EOF || t.type == SCRIPT_TOK_NEWLINE || t.type == SCRIPT_TOK_ERROR) {
            break;
        }
    }
    if(depth == 0 && t.type == SCRIPT_TOK_RPAREN) {
        script_token_free(&t);
        peek(p, &t);
        result = is_end_of_statement(&t);
    }
    script_token_free(&t);
    p->lx = save;
    return result;
}

static int is_assignment(parser *p) { /* Lookahead: ident ( .ident | [ ... ] )* = (or +=, ..., ++, --) */
    script_lexer save = p->lx;
    script_token t;
    int result = 0;
    take(p, &t);
    if(t.type != SCRIPT_TOK_IDENT) {
        goto done;
    }
    while(1) {
        script_token_free(&t);
        take(p, &t);
        if(t.type == SCRIPT_TOK_ASSIGN || t.type == SCRIPT_TOK_OP_ASSIGN || is_step(p, &t)) {
            result = 1;
            break;
        }
        if(t.type == SCRIPT_TOK_MEMBER) {
            script_token_free(&t);
            take(p, &t);
            if(t.type != SCRIPT_TOK_IDENT) {
                break;
            }
            continue;
        }
        if(t.type == SCRIPT_TOK_LBRACKET) {
            int depth = 1;
            while(depth > 0) {
                script_token_free(&t);
                take(p, &t);
                if(t.type == SCRIPT_TOK_LBRACKET) {
                    depth++;
                } else if(t.type == SCRIPT_TOK_RBRACKET) {
                    depth--;
                } else if(t.type == SCRIPT_TOK_EOF || t.type == SCRIPT_TOK_NEWLINE || t.type == SCRIPT_TOK_ERROR) {
                    goto done;
                }
            }
            continue;
        }
        break;
    }
done:
    script_token_free(&t);
    p->lx = save;
    return result;
}

static int is_function_definition(parser *p) { /* Lookahead: ident ( ... ) = */
    script_lexer save = p->lx;
    script_token t;
    int result = 0;
    take(p, &t);
    if(t.type == SCRIPT_TOK_IDENT) {
        script_token_free(&t);
        take(p, &t);
        int depth = (t.type == SCRIPT_TOK_LPAREN);
        while(depth > 0) {
            script_token_free(&t);
            take(p, &t);
            if(t.type == SCRIPT_TOK_LPAREN) {
                depth++;
            } else if(t.type == SCRIPT_TOK_RPAREN) {
                depth--;
            } else if(t.type == SCRIPT_TOK_EOF || t.type == SCRIPT_TOK_NEWLINE || t.type == SCRIPT_TOK_ERROR) {
                break;
            }
        }
        if(depth == 0 && t.type == SCRIPT_TOK_RPAREN) {
            script_token_free(&t);
            take(p, &t);
            result = (t.type == SCRIPT_TOK_ASSIGN);
        }
    }
    script_token_free(&t);
    p->lx = save;
    return result;
}

static int parse_params(parser *p, script_stmt *s) { /* After "(", up to and including ")" */
    script_token t;
    peek(p, &t);
    if(t.type == SCRIPT_TOK_RPAREN) {
        skip(p);
        return 0;
    }
    while(1) {
        take(p, &t);
        if(t.type != SCRIPT_TOK_IDENT || script_is_keyword(p->lx.text + t.loc.pos, t.loc.len)) {
            error_unexpected(p, &t, "a parameter name");
            script_token_free(&t);
            return -1;
        }
        char *param = substr_dup(p->lx.text + t.loc.pos, t.loc.len);
        for(size_t i = 0; i < s->n_names; i++) {
            if(strcmp(s->names[i], param) == 0) {
                error_at(p, t.loc, "parameter \"%s\" is given twice", param);
                free(param);
                script_token_free(&t);
                return -1;
            }
        }
        script_token_free(&t);
        s->names = realloc(s->names, sizeof(char *) * (s->n_names + 1));
        s->names[s->n_names++] = param;
        take(p, &t);
        if(t.type == SCRIPT_TOK_RPAREN) {
            script_token_free(&t);
            return 0;
        }
        if(t.type != SCRIPT_TOK_COMMA) {
            error_unexpected(p, &t, "\",\" or \")\"");
            script_token_free(&t);
            return -1;
        }
        script_token_free(&t);
    }
}

static parse_status parse_function_definition(parser *p, const script_token *name_tok, script_stmt **out) {
    if(p->in_function) {
        error_at(p, name_tok->loc, "functions can not be defined inside a function%s", NULL);
        return PARSE_ERROR;
    }
    skip(p); /* Name */
    script_token paren;
    take(p, &paren);
    if(paren_spaced(name_tok, &paren)) {
        error_paren_spaced(p, &paren);
        return PARSE_ERROR;
    }
    script_stmt *s = script_stmt_new(SCRIPT_STMT_FUNCTION, name_tok->loc);
    s->var = substr_dup(p->lx.text + name_tok->loc.pos, name_tok->loc.len);
    if(parse_params(p, s) || expect(p, SCRIPT_TOK_ASSIGN, "\"=\"")) {
        script_stmt_free(s);
        return PARSE_ERROR;
    }
    const script_scope *outer = p->scope;
    p->scope = NULL;
    s->value = parse_expr(p);
    p->scope = outer;
    if(!s->value) {
        script_stmt_free(s);
        return PARSE_ERROR;
    }
    s->loc = loc_span(s->loc, s->value->loc);
    *out = s;
    return PARSE_OK;
}

static size_t matching_paren_end(const char *s, size_t len) {
    int depth = 0;
    for(size_t i = 0; i < len; i++) {
        char c = s[i];
        if(c == '"' || c == '\'') {
            char q = c;
            i++;
            while(i < len && s[i] != q) {
                if(q == '"' && s[i] == '\\' && i + 1 < len) { /* Escape */
                    i++;
                }
                i++;
            }
            continue;
        }
        if(c == '(') {
            depth++;
        } else if(c == ')') {
            depth--;
            if(depth == 0) {
                return i;
            }
        }
    }
    return len;
}

static int add_arg(parser *p, script_stmt *s, const script_token *first, const script_token *last, int concat) {
    script_arg a = {0};
    a.loc = loc_span(first->loc, last->loc);
    const char *text = p->lx.text + a.loc.pos;
    if(concat) {
        a.kind = SCRIPT_ARG_EXPR;
        a.text = substr_dup(text, a.loc.len);
        a.expr = script_parse_expression_scoped(p->lx.text, a.loc.pos, a.loc.pos + a.loc.len, a.loc.line, a.loc.col, p->filename, p->diags, p->scope);
        if(!a.expr) {
            p->failed = 1;
            free(a.text);
            return -1;
        }
    } else if(first->type == SCRIPT_TOK_STRING) {
        a.kind = SCRIPT_ARG_STRING;
        a.text = substr_dup(first->str, strlen(first->str));
    } else {
        a.text = substr_dup(text, a.loc.len);
        if(a.loc.len >= 2 && text[0] == '(' && matching_paren_end(text, a.loc.len) == a.loc.len - 1) {
            a.kind = SCRIPT_ARG_EXPR;
            a.expr = script_parse_expression_scoped(p->lx.text, a.loc.pos + 1, a.loc.pos + a.loc.len - 1, a.loc.line, a.loc.col + 1, p->filename, p->diags, p->scope);
            if(!a.expr) {
                p->failed = 1;
                free(a.text);
                return -1;
            }
        } else {
            a.kind = SCRIPT_ARG_WORD;
        }
    }
    s->args = realloc(s->args, sizeof(script_arg) * (s->n_args + 1));
    s->args[s->n_args++] = a;
    s->loc = loc_span(s->loc, a.loc);
    return 0;
}

static int arg_is_concat_dot(const parser *p, const script_token *t) {
    return t->type == SCRIPT_TOK_WORD && t->loc.len == 1 && p->lx.text[t->loc.pos] == '.';
}

static parse_status parse_command(parser *p, script_stmt **out) {
    script_token t;
    script_lexer save = p->lx;
    script_lexer_next(&p->lx, SCRIPT_LEX_ARG, &t);
    script_stmt *s = script_stmt_new(SCRIPT_STMT_COMMAND, t.loc);
    command_locals(p, s);
    s->loc.len = 0;
    while(1) {
        if(is_end_of_statement(&t)) {
            script_token_free(&t);
            p->lx = save; /* Terminator is not consumed here */
            break;
        }
        if(t.type == SCRIPT_TOK_ERROR || t.type == SCRIPT_TOK_LBRACE) {
            error_unexpected(p, &t, NULL);
            script_token_free(&t);
            script_stmt_free(s);
            return PARSE_ERROR;
        }
        if(s->n_args == 0 && t.type != SCRIPT_TOK_WORD) {
            error_unexpected(p, &t, "a command");
            script_token_free(&t);
            script_stmt_free(s);
            return PARSE_ERROR;
        }
        script_token first = t;
        script_token last = t;
        int concat = 0;
        while(1) { /* String concatenation chain: "a" . b . "c" */
            script_lexer save2 = p->lx;
            script_token dot;
            script_lexer_next(&p->lx, SCRIPT_LEX_ARG, &dot);
            if(!arg_is_concat_dot(p, &dot)) {
                script_token_free(&dot);
                p->lx = save2;
                break;
            }
            script_token next;
            script_lexer_next(&p->lx, SCRIPT_LEX_ARG, &next);
            if(next.type != SCRIPT_TOK_WORD && next.type != SCRIPT_TOK_STRING) {
                error_unexpected(p, &next, "a value after \".\"");
                script_token_free(&next);
                script_token_free(&first);
                if(last.str != first.str) {
                    script_token_free(&last);
                }
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            if(last.str != first.str) {
                script_token_free(&last);
            }
            last = next;
            concat = 1;
        }
        int err = add_arg(p, s, &first, &last, concat);
        if(last.str != first.str) {
            script_token_free(&last);
        }
        script_token_free(&first);
        if(err) {
            script_stmt_free(s);
            return PARSE_ERROR;
        }
        save = p->lx;
        script_lexer_next(&p->lx, SCRIPT_LEX_ARG, &t);
    }
    *out = s;
    return PARSE_OK;
}

static parse_status parse_body(parser *p, script_stmt **out) {
    script_token t;
    peek(p, &t);
    if(t.type == SCRIPT_TOK_LBRACE) {
        skip(p);
        *out = parse_block_body(p, t.loc, 1);
        return *out ? PARSE_OK : PARSE_ERROR;
    }
    if(is_end_of_statement(&t)) {
        error_unexpected(p, &t, "\"{\" or a statement");
        script_token_free(&t);
        return PARSE_ERROR;
    }
    script_token_free(&t);
    parse_status st = parse_statement(p, out);
    if(st == PARSE_NOTHING) {
        error_at(p, t.loc, "expected a statement%s", NULL);
        return PARSE_ERROR;
    }
    return st;
}

static script_expr *parse_paren_expr(parser *p) {
    if(expect(p, SCRIPT_TOK_LPAREN, "\"(\"")) {
        return NULL;
    }
    script_expr *e = parse_expr(p);
    if(!e) {
        return NULL;
    }
    if(expect(p, SCRIPT_TOK_RPAREN, "\")\"")) {
        script_expr_free(e);
        return NULL;
    }
    return e;
}

static parse_status parse_if(parser *p, script_token *kw, script_stmt **out) {
    script_stmt *s = script_stmt_new(SCRIPT_STMT_IF, kw->loc);
    s->cond = parse_paren_expr(p);
    if(!s->cond || parse_body(p, &s->then_s) != PARSE_OK) {
        script_stmt_free(s);
        return PARSE_ERROR;
    }
    /* Look for "else", possibly on a following line */
    script_lexer save = p->lx;
    script_token t;
    while(1) {
        take(p, &t);
        if(t.type == SCRIPT_TOK_NEWLINE || t.type == SCRIPT_TOK_COMMENT) {
            continue;
        }
        break;
    }
    if(tok_is_ident(p, &t, "else")) {
        script_token t2;
        peek(p, &t2);
        if(tok_is_ident(p, &t2, "if")) {
            skip(p);
            if(parse_if(p, &t2, &s->else_s) != PARSE_OK) {
                script_stmt_free(s);
                return PARSE_ERROR;
            }
        } else {
            script_token_free(&t2);
            if(parse_body(p, &s->else_s) != PARSE_OK) {
                script_stmt_free(s);
                return PARSE_ERROR;
            }
        }
    } else {
        script_token_free(&t);
        p->lx = save;
    }
    *out = s;
    return PARSE_OK;
}

static parse_status parse_do_for(parser *p, script_token *kw, script_stmt **out) {
    script_token t;
    take(p, &t);
    if(!tok_is_ident(p, &t, "for")) {
        error_unexpected(p, &t, "\"for\" after \"do\"");
        script_token_free(&t);
        return PARSE_ERROR;
    }
    if(expect(p, SCRIPT_TOK_LBRACKET, "\"[\"")) {
        return PARSE_ERROR;
    }
    take(p, &t);
    if(t.type != SCRIPT_TOK_IDENT || script_is_keyword(p->lx.text + t.loc.pos, t.loc.len)) {
        error_unexpected(p, &t, "a loop variable name");
        script_token_free(&t);
        return PARSE_ERROR;
    }
    script_stmt *s = script_stmt_new(SCRIPT_STMT_FOR_RANGE, kw->loc);
    s->var = name_resolved(p, p->lx.text + t.loc.pos, t.loc.len);
    take(p, &t);
    if(t.type == SCRIPT_TOK_ASSIGN) {
        s->start = parse_expr(p);
        if(!s->start || expect(p, SCRIPT_TOK_COLON, "\":\"")) {
            script_stmt_free(s);
            return PARSE_ERROR;
        }
        s->end = parse_expr(p);
        if(!s->end) {
            script_stmt_free(s);
            return PARSE_ERROR;
        }
        script_token t2;
        peek(p, &t2);
        if(t2.type == SCRIPT_TOK_COLON) {
            skip(p);
            s->step = parse_expr(p);
            if(!s->step) {
                script_stmt_free(s);
                return PARSE_ERROR;
            }
        } else {
            script_token_free(&t2);
        }
    } else if(tok_is_ident(p, &t, "in")) {
        s->kind = SCRIPT_STMT_FOR_IN;
        s->list = parse_expr(p);
        if(!s->list) {
            script_stmt_free(s);
            return PARSE_ERROR;
        }
    } else {
        error_unexpected(p, &t, "\"=\" or \"in\"");
        script_token_free(&t);
        script_stmt_free(s);
        return PARSE_ERROR;
    }
    if(expect(p, SCRIPT_TOK_RBRACKET, "\"]\"") || parse_body(p, &s->body) != PARSE_OK) {
        script_stmt_free(s);
        return PARSE_ERROR;
    }
    *out = s;
    return PARSE_OK;
}

static parse_status parse_function_block(parser *p, const script_token *kw, script_stmt **out) { /* function name(params) = { stmts } */
    if(p->in_function) {
        error_at(p, kw->loc, "functions can not be defined inside a function%s", NULL);
        return PARSE_ERROR;
    }
    script_token t;
    take(p, &t);
    if(t.type != SCRIPT_TOK_IDENT || script_is_keyword(p->lx.text + t.loc.pos, t.loc.len)) {
        error_unexpected(p, &t, "a function name");
        script_token_free(&t);
        return PARSE_ERROR;
    }
    script_stmt *s = script_stmt_new(SCRIPT_STMT_FUNCTION_BLOCK, kw->loc);
    s->var = substr_dup(p->lx.text + t.loc.pos, t.loc.len);
    script_token paren;
    peek(p, &paren);
    if(paren.type == SCRIPT_TOK_LPAREN && paren_spaced(&t, &paren)) {
        error_paren_spaced(p, &paren);
        script_token_free(&t);
        script_stmt_free(s);
        return PARSE_ERROR;
    }
    script_token_free(&t);
    if(expect(p, SCRIPT_TOK_LPAREN, "\"(\"") || parse_params(p, s) || expect(p, SCRIPT_TOK_ASSIGN, "\"=\"")) {
        script_stmt_free(s);
        return PARSE_ERROR;
    }
    take(p, &t);
    if(t.type != SCRIPT_TOK_LBRACE) {
        error_unexpected(p, &t, "\"{\"");
        script_token_free(&t);
        script_stmt_free(s);
        return PARSE_ERROR;
    }
    p->in_function++;
    p->function = s;
    const script_scope *outer = p->scope; /* A function does not see local variables around its definition */
    p->scope = NULL;
    s->body = parse_block_body(p, t.loc, 1);
    p->scope = outer;
    p->function = NULL;
    p->in_function--;
    if(!s->body) {
        script_stmt_free(s);
        return PARSE_ERROR;
    }
    s->loc = loc_span(s->loc, s->body->loc);
    *out = s;
    return PARSE_OK;
}

static int is_call_statement(parser *p, const script_token *name_tok) { /* name( without space, e.g. scan(150, 170) */
    script_lexer save = p->lx;
    script_token t;
    skip(p);
    take(p, &t);
    int result = (t.type == SCRIPT_TOK_LPAREN && t.loc.pos == name_tok->loc.pos + name_tok->loc.len);
    script_token_free(&t);
    p->lx = save;
    return result;
}

static int is_module_call_statement(parser *p, const script_token *name_tok) { /* module.name( without spaces */
    script_lexer save = p->lx;
    script_token dot, name, paren;
    skip(p);
    take(p, &dot);
    take(p, &name);
    take(p, &paren);
    int result = dot.type == SCRIPT_TOK_MEMBER && dot.loc.pos == name_tok->loc.pos + name_tok->loc.len && name.type == SCRIPT_TOK_IDENT &&
                 paren.type == SCRIPT_TOK_LPAREN && paren.loc.pos == name.loc.pos + name.loc.len;
    script_token_free(&dot);
    script_token_free(&name);
    script_token_free(&paren);
    p->lx = save;
    return result;
}

static int is_jump_target(parser *p, const script_token *name_tok) { /* name: with nothing else on the line */
    script_lexer save = p->lx;
    script_token t;
    skip(p);
    take(p, &t);
    int result = (t.type == SCRIPT_TOK_COLON && t.loc.pos == name_tok->loc.pos + name_tok->loc.len);
    script_token_free(&t);
    if(result) {
        peek(p, &t);
        result = is_end_of_statement(&t);
        script_token_free(&t);
    }
    p->lx = save;
    return result;
}

static int is_constant_expr(const script_expr *e) { /* Literals, lists and records of them, e.g. information of a module */
    switch(e->kind) {
        case SCRIPT_EXPR_LITERAL:
            return 1;
        case SCRIPT_EXPR_UNARY:
            return e->a && e->a->kind == SCRIPT_EXPR_LITERAL;
        case SCRIPT_EXPR_LIST:
        case SCRIPT_EXPR_RECORD:
            for(size_t i = 0; i < e->n_args; i++) {
                if(!is_constant_expr(e->args[i])) {
                    return 0;
                }
            }
            return 1;
        default:
            return 0;
    }
}

static parse_status parse_statement(parser *p, script_stmt **out) {
    *out = NULL;
    script_token t;
    peek(p, &t);
    if(t.type == SCRIPT_TOK_LBRACE) {
        skip(p);
        *out = parse_block_body(p, t.loc, 1);
        return *out ? PARSE_OK : PARSE_ERROR;
    }
    if(t.type != SCRIPT_TOK_IDENT) {
        script_token_free(&t);
        return parse_command(p, out);
    }
    const char *name = p->lx.text + t.loc.pos;
    size_t len = t.loc.len;
    if(len == 3 && strncmp(name, "REM", 3) == 0) { /* Legacy comment */
        char c = (t.loc.pos + 3 < p->lx.len) ? p->lx.text[t.loc.pos + 3] : '\0';
        script_lexer tmp = p->lx;
        tmp.pos = t.loc.pos;
        if(script_lexer_at_line_start(&tmp) && (c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\0')) {
            script_lexer_skip_to_eol(&p->lx);
            return PARSE_NOTHING;
        }
    }
    if(!script_is_keyword(name, len)) {
        if(is_function_definition(p)) {
            return parse_function_definition(p, &t, out);
        }
        if(is_assignment(p)) {
            script_stmt *s = script_stmt_new(SCRIPT_STMT_ASSIGN, t.loc);
            s->target = parse_postfix_incr(p, 0);
            script_token op;
            if(s->target) {
                take(p, &op); /* "=", e.g. "+=" or the first of "++", checked by is_assignment() */
                if(op.type == SCRIPT_TOK_OP) { /* x++ is x = x + 1, the value must be an integer */
                    script_token second;
                    take(p, &second);
                    script_expr *one = script_expr_new(SCRIPT_EXPR_LITERAL, second.loc);
                    one->val = script_value_dimensionless(1.0);
                    s->incr = op.op == SCRIPT_OP_ADD ? 1 : -1;
                    op.type = SCRIPT_TOK_OP_ASSIGN;
                    s->value = one;
                    s->loc = loc_span(s->loc, second.loc);
                    script_token_free(&second);
                }
            }
            if(s->target && !s->value) {
                s->value = parse_expr(p);
            }
            if(!s->value) {
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            if(op.type == SCRIPT_TOK_OP_ASSIGN) { /* x += e is x = x + e */
                script_expr *b = script_expr_new(SCRIPT_EXPR_BINARY, loc_span(s->target->loc, s->value->loc));
                b->op = op.op;
                b->a = script_expr_clone(s->target);
                b->b = s->value;
                s->value = b;
            }
            s->loc = loc_span(s->loc, s->value->loc);
            *out = s;
            return PARSE_OK;
        }
        if(is_jump_target(p, &t)) {
            script_stmt *s = script_stmt_new(SCRIPT_STMT_LABEL, t.loc);
            s->var = substr_dup(name, len);
            skip(p); /* Name */
            skip(p); /* : */
            s->loc.len++;
            *out = s;
            return PARSE_OK;
        }
        if(is_call_statement(p, &t) || is_module_call_statement(p, &t)) {
            script_stmt *s = script_stmt_new(SCRIPT_STMT_CALL, t.loc);
            s->value = parse_postfix(p);
            if(!s->value) {
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            if(s->value->kind != SCRIPT_EXPR_CALL) {
                error_at(p, s->value->loc, "expected a function call%s", NULL);
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            s->loc = loc_span(s->loc, s->value->loc);
            *out = s;
            return PARSE_OK;
        }
        return parse_command(p, out);
    }
    skip(p); /* The keyword */
#define KW(s) (len == strlen(s) && strncmp(name, s, len) == 0)
    if(KW("if")) {
        return parse_if(p, &t, out);
    }
    if(KW("while")) {
        script_stmt *s = script_stmt_new(SCRIPT_STMT_WHILE, t.loc);
        s->cond = parse_paren_expr(p);
        if(!s->cond || parse_body(p, &s->body) != PARSE_OK) {
            script_stmt_free(s);
            return PARSE_ERROR;
        }
        *out = s;
        return PARSE_OK;
    }
    if(KW("do")) {
        return parse_do_for(p, &t, out);
    }
    if(KW("print")) {
        script_stmt *s = script_stmt_new(SCRIPT_STMT_PRINT, t.loc);
        script_token t2;
        peek(p, &t2);
        if(is_end_of_statement(&t2)) {
            script_token_free(&t2);
            *out = s;
            return PARSE_OK;
        }
        script_token_free(&t2);
        if(is_print_call(p)) { /* print(a, b) */
            script_expr *call = script_expr_new(SCRIPT_EXPR_CALL, t.loc);
            skip(p);
            if(parse_call_args(p, call)) {
                script_expr_free(call);
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            s->exprs = call->args;
            s->n_exprs = call->n_args;
            call->args = NULL;
            call->n_args = 0;
            s->loc = loc_span(s->loc, call->loc);
            script_expr_free(call);
            *out = s;
            return PARSE_OK;
        }
        while(1) {
            script_expr *e = parse_expr(p);
            if(!e) {
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            s->exprs = realloc(s->exprs, sizeof(script_expr *) * (s->n_exprs + 1));
            s->exprs[s->n_exprs++] = e;
            peek(p, &t2);
            if(t2.type != SCRIPT_TOK_COMMA) {
                script_token_free(&t2);
                break;
            }
            skip(p);
        }
        *out = s;
        return PARSE_OK;
    }
    if(KW("eval")) {
        script_stmt *s = script_stmt_new(SCRIPT_STMT_EVAL, t.loc);
        s->value = parse_expr(p);
        if(!s->value) {
            script_stmt_free(s);
            return PARSE_ERROR;
        }
        *out = s;
        return PARSE_OK;
    }
    if(KW("undefine")) {
        script_stmt *s = script_stmt_new(SCRIPT_STMT_UNDEFINE, t.loc);
        while(1) {
            script_token t2;
            peek(p, &t2);
            if(t2.type == SCRIPT_TOK_COMMA) {
                skip(p);
                continue;
            }
            if(t2.type != SCRIPT_TOK_IDENT) {
                if(s->n_names == 0 || !is_end_of_statement(&t2)) {
                    error_unexpected(p, &t2, "a variable name");
                    script_token_free(&t2);
                    script_stmt_free(s);
                    return PARSE_ERROR;
                }
                script_token_free(&t2);
                break;
            }
            skip(p);
            s->names = realloc(s->names, sizeof(char *) * (s->n_names + 1));
            s->names[s->n_names++] = name_resolved(p, p->lx.text + t2.loc.pos, t2.loc.len);
        }
        *out = s;
        return PARSE_OK;
    }
    if(KW("break")) {
        *out = script_stmt_new(SCRIPT_STMT_BREAK, t.loc);
        return PARSE_OK;
    }
    if(KW("continue")) {
        *out = script_stmt_new(SCRIPT_STMT_CONTINUE, t.loc);
        return PARSE_OK;
    }
    if(KW("exit")) {
        script_stmt *s = script_stmt_new(SCRIPT_STMT_EXIT, t.loc);
        script_token t2;
        peek(p, &t2);
        if(tok_is_ident(p, &t2, "error")) {
            skip(p);
            s->exit_error = 1;
            peek(p, &t2);
            if(!is_end_of_statement(&t2)) {
                s->value = parse_expr(p);
                if(!s->value) {
                    script_token_free(&t2);
                    script_stmt_free(s);
                    return PARSE_ERROR;
                }
            }
        }
        script_token_free(&t2);
        *out = s;
        return PARSE_OK;
    }
    if(KW("function")) {
        return parse_function_block(p, &t, out);
    }
    if(KW("return")) {
        if(!p->in_function) {
            error_at(p, t.loc, "\"return\" outside of a function%s", NULL);
            return PARSE_ERROR;
        }
        script_stmt *s = script_stmt_new(SCRIPT_STMT_RETURN, t.loc);
        script_token t2;
        peek(p, &t2);
        if(!is_end_of_statement(&t2)) {
            s->value = parse_expr(p);
            if(!s->value) {
                script_token_free(&t2);
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            s->loc = loc_span(s->loc, s->value->loc);
        }
        script_token_free(&t2);
        *out = s;
        return PARSE_OK;
    }
    if(KW("module")) {
        if(p->in_function || p->depth != 1 || p->n_top) {
            error_at(p, t.loc, "the module declaration must be the first statement of the file (only comments before it)%s", NULL);
            return PARSE_ERROR;
        }
        script_stmt *s = script_stmt_new(SCRIPT_STMT_MODULE, t.loc);
        script_token t2;
        peek(p, &t2);
        if(!is_end_of_statement(&t2)) {
            s->value = parse_expr(p);
            if(!s->value) {
                script_token_free(&t2);
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            if(s->value->kind != SCRIPT_EXPR_RECORD || !is_constant_expr(s->value)) {
                error_at(p, s->value->loc, "information of a module is a record of constant values, e.g. module {version: \"1.0\", authors: [\"A. Author\"], license: \"GPL-2.0-or-later\"}%s", NULL);
                script_token_free(&t2);
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            s->loc = loc_span(s->loc, s->value->loc);
        }
        script_token_free(&t2);
        p->module = 1;
        *out = s;
        return PARSE_OK;
    }
    if(KW("private")) {
        if(!p->module && !p->in_function) {
            error_at(p, t.loc, "\"private\" is only for modules (a module starts with a module declaration, e.g. module {version: \"1.0\"})%s", NULL);
            return PARSE_ERROR;
        }
        if(p->in_function || p->depth != 1) {
            error_at(p, t.loc, "\"private\" is only at the top level of a module (not in functions or blocks)%s", NULL);
            return PARSE_ERROR;
        }
        script_token t2;
        peek(p, &t2);
        int kw_function = t2.type == SCRIPT_TOK_IDENT && t2.loc.len == 8 && strncmp(p->lx.text + t2.loc.pos, "function", 8) == 0;
        int named = t2.type == SCRIPT_TOK_IDENT && !script_is_keyword(p->lx.text + t2.loc.pos, t2.loc.len);
        script_token_free(&t2);
        if(kw_function || (named && (is_function_definition(p) || is_assignment(p)))) { /* private function f() = { }, private f(x) = x, private x = 1 */
            script_stmt *s = NULL;
            if(parse_statement(p, &s) != PARSE_OK) {
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            if(!(s->kind == SCRIPT_STMT_FUNCTION || s->kind == SCRIPT_STMT_FUNCTION_BLOCK || (s->kind == SCRIPT_STMT_ASSIGN && s->target->kind == SCRIPT_EXPR_VAR && !s->incr))) {
                error_at(p, s->loc, "\"private\" declares variables or functions, e.g. private x = 1, private x, y or private function f(x) = { }%s", NULL);
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            s->is_private = 1;
            s->loc = loc_span(t.loc, s->loc);
            *out = s;
            return PARSE_OK;
        }
        script_stmt *s = script_stmt_new(SCRIPT_STMT_PRIVATE, t.loc); /* private a, b */
        while(1) {
            take(p, &t2);
            if(t2.type != SCRIPT_TOK_IDENT || script_is_keyword(p->lx.text + t2.loc.pos, t2.loc.len)) {
                error_unexpected(p, &t2, "a name (private x, y declares private variables or functions of the module)");
                script_token_free(&t2);
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            s->names = realloc(s->names, sizeof(char *) * (s->n_names + 1));
            s->names[s->n_names++] = substr_dup(p->lx.text + t2.loc.pos, t2.loc.len);
            s->loc = loc_span(s->loc, t2.loc);
            script_token_free(&t2);
            peek(p, &t2);
            if(t2.type != SCRIPT_TOK_COMMA) {
                script_token_free(&t2);
                break;
            }
            skip(p);
        }
        *out = s;
        return PARSE_OK;
    }
    if(KW("local")) { /* local a, b or local a = value: variables of the block until its end */
        script_stmt *block = (script_stmt *)p->scope->block;
        script_stmt *s = script_stmt_new(SCRIPT_STMT_LOCAL, t.loc);
        s->n_locals = block->n_locals;
        char **names = NULL; /* As written, added to the block after the value (local x = x + 1 uses the x around) */
        script_loc *locs = NULL;
        size_t n = 0;
        int fail = 0;
        while(!fail) {
            script_token t2;
            take(p, &t2);
            if(t2.type != SCRIPT_TOK_IDENT || script_is_keyword(p->lx.text + t2.loc.pos, t2.loc.len)) {
                error_unexpected(p, &t2, "a variable name (local x, y or local x = 1)");
                script_token_free(&t2);
                fail = 1;
                break;
            }
            names = realloc(names, sizeof(char *) * (n + 1));
            locs = realloc(locs, sizeof(script_loc) * (n + 1));
            names[n] = substr_dup(p->lx.text + t2.loc.pos, t2.loc.len);
            locs[n++] = t2.loc;
            s->loc = loc_span(s->loc, t2.loc);
            script_token_free(&t2);
            peek(p, &t2);
            if(t2.type == SCRIPT_TOK_ASSIGN && n == 1) {
                script_token_free(&t2);
                skip(p);
                s->value = parse_expr(p);
                if(!s->value) {
                    fail = 1;
                    break;
                }
                s->loc = loc_span(s->loc, s->value->loc);
                break;
            }
            if(t2.type != SCRIPT_TOK_COMMA) {
                script_token_free(&t2);
                break;
            }
            script_token_free(&t2);
            skip(p);
        }
        for(size_t i = 0; i < n && !fail; i++) {
            for(size_t j = 0; j < block->n_locals; j++) {
                if(strcmp(block->locals[j], names[i]) == 0) {
                    error_at(p, locs[i], "\"%s\" is already a local variable of this block", names[i]);
                    fail = 1;
                    break;
                }
            }
            for(size_t j = 0; j < i && !fail; j++) {
                if(strcmp(names[j], names[i]) == 0) {
                    error_at(p, locs[i], "\"%s\" is already a local variable of this block", names[i]);
                    fail = 1;
                }
            }
        }
        for(size_t i = 0; i < n; i++) {
            if(!fail) {
                char internal[256];
                snprintf(internal, sizeof(internal), "%.200s%c%lx.%zx", names[i], SCRIPT_LOCAL_MARK, (unsigned long)(p->id >> 4), p->n_ilocals++);
                block->locals = realloc(block->locals, sizeof(char *) * (block->n_locals + 1));
                block->ilocals = realloc(block->ilocals, sizeof(char *) * (block->n_locals + 1));
                block->locals[block->n_locals] = names[i];
                block->ilocals[block->n_locals++] = substr_dup(internal, strlen(internal));
                s->names = realloc(s->names, sizeof(char *) * (s->n_names + 1));
                s->names[s->n_names++] = substr_dup(internal, strlen(internal));
            } else {
                free(names[i]);
            }
        }
        free(names);
        free(locs);
        if(fail) {
            script_stmt_free(s);
            return PARSE_ERROR;
        }
        if(s->value) {
            s->target = script_expr_new(SCRIPT_EXPR_VAR, s->loc);
            s->target->name = substr_dup(s->names[0], strlen(s->names[0]));
        }
        *out = s;
        return PARSE_OK;
    }
    if(KW("global")) {
        if(p->module) {
            error_at(p, t.loc, "\"global\" in a module: functions of a module use its variables (assigned or declared private at its top level) directly%s", NULL);
            return PARSE_ERROR;
        }
        if(!p->in_function) {
            error_at(p, t.loc, "\"global\" outside of a function%s", NULL);
            return PARSE_ERROR;
        }
        script_stmt *s = script_stmt_new(SCRIPT_STMT_GLOBAL, t.loc);
        while(1) {
            script_token t2;
            take(p, &t2);
            if(t2.type != SCRIPT_TOK_IDENT || script_is_keyword(p->lx.text + t2.loc.pos, t2.loc.len)) {
                error_unexpected(p, &t2, "a variable name");
                script_token_free(&t2);
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            char *name = substr_dup(p->lx.text + t2.loc.pos, t2.loc.len);
            if(script_scope_find(p->scope, name)) {
                error_at(p, t2.loc, "\"%s\" is a local variable, it can not be global", name);
                free(name);
                script_token_free(&t2);
                script_stmt_free(s);
                return PARSE_ERROR;
            }
            for(size_t i = 0; p->function && i < p->function->n_names; i++) {
                if(strcmp(p->function->names[i], name) == 0) {
                    error_at(p, t2.loc, "\"%s\" is a parameter, it can not be global", name);
                    free(name);
                    script_token_free(&t2);
                    script_stmt_free(s);
                    return PARSE_ERROR;
                }
            }
            s->names = realloc(s->names, sizeof(char *) * (s->n_names + 1));
            s->names[s->n_names++] = name;
            s->loc = loc_span(s->loc, t2.loc);
            script_token_free(&t2);
            peek(p, &t2);
            if(t2.type != SCRIPT_TOK_COMMA) {
                script_token_free(&t2);
                break;
            }
            skip(p);
        }
        *out = s;
        return PARSE_OK;
    }
    if(KW("import")) {
        if(p->in_function) {
            error_at(p, t.loc, "\"import\" in a function (import modules outside of functions)%s", NULL);
            return PARSE_ERROR;
        }
        script_token t2;
        take(p, &t2);
        char *spec = NULL;
        if(t2.type == SCRIPT_TOK_IDENT && !script_is_keyword(p->lx.text + t2.loc.pos, t2.loc.len)) {
            spec = substr_dup(p->lx.text + t2.loc.pos, t2.loc.len);
        } else if(t2.type == SCRIPT_TOK_STRING && t2.str) {
            spec = strdup(t2.str);
        } else {
            error_unexpected(p, &t2, "the name of a module (import foo) or its file (import \"dir/foo.jbs\")");
            script_token_free(&t2);
            return PARSE_ERROR;
        }
        char *name = script_module_name(spec);
        if(!name) {
            error_at(p, t2.loc, "\"%s\" is not a name of a module (the file name without .jbs must be a name, e.g. foo.jbs)", spec);
            free(spec);
            script_token_free(&t2);
            return PARSE_ERROR;
        }
        script_stmt *s = script_stmt_new(SCRIPT_STMT_IMPORT, t.loc);
        s->var = name;
        s->names = malloc(sizeof(char *));
        s->names[0] = spec;
        s->n_names = 1;
        s->loc = loc_span(s->loc, t2.loc);
        script_token_free(&t2);
        *out = s;
        return PARSE_OK;
    }
    if(KW("jump")) {
        script_token t2;
        take(p, &t2);
        if(t2.type != SCRIPT_TOK_IDENT || script_is_keyword(p->lx.text + t2.loc.pos, t2.loc.len)) {
            error_unexpected(p, &t2, "the name of a jump target");
            script_token_free(&t2);
            return PARSE_ERROR;
        }
        script_stmt *s = script_stmt_new(SCRIPT_STMT_JUMP, t.loc);
        s->var = substr_dup(p->lx.text + t2.loc.pos, t2.loc.len);
        s->loc = loc_span(s->loc, t2.loc);
        script_token_free(&t2);
        *out = s;
        return PARSE_OK;
    }
    if(KW("else")) {
        error_at(p, t.loc, "\"else\" without \"if\"%s", NULL);
        return PARSE_ERROR;
    }
    error_at(p, t.loc, "unexpected keyword%s", NULL); /* e.g. "for" without "do" */
    return PARSE_ERROR;
#undef KW
}

static void recover(parser *p) { /* Skip rest of the line */
    script_lexer_skip_to_eol(&p->lx);
    p->failed = 0;
}

static script_stmt *parse_block_body(parser *p, script_loc open_loc, int braced) {
    script_stmt *block = script_stmt_new(SCRIPT_STMT_BLOCK, open_loc);
    if(++p->depth > PARSER_DEPTH_MAX) {
        error_at(p, open_loc, "blocks nested too deeply%s", NULL);
        p->depth--;
        script_stmt_free(block);
        return NULL;
    }
    script_scope sc = {.block = block, .n_active = SIZE_MAX, .up = p->scope}; /* Locals of the block are known after their declarations */
    p->scope = &sc;
    while(1) {
        script_token t;
        peek(p, &t);
        if(t.type == SCRIPT_TOK_NEWLINE || t.type == SCRIPT_TOK_SEMICOLON || t.type == SCRIPT_TOK_COMMENT) {
            skip(p);
            continue;
        }
        if(t.type == SCRIPT_TOK_EOF) {
            if(braced) {
                p->incomplete = 1;
                p->failed = 0;
                error_at(p, open_loc, "missing \"}\" for this \"{\"%s", NULL);
                p->failed = 0;
            }
            break;
        }
        if(t.type == SCRIPT_TOK_RBRACE) {
            skip(p);
            if(braced) {
                block->loc = loc_span(block->loc, t.loc);
                break;
            }
            error_at(p, t.loc, "unexpected \"}\"%s", NULL);
            p->failed = 0;
            continue;
        }
        script_token_free(&t);
        script_stmt *s = NULL;
        parse_status st = parse_statement(p, &s);
        if(st == PARSE_ERROR) {
            if(p->incomplete) { /* Nested block hit end of input, propagate */
                break;
            }
            recover(p);
            continue;
        }
        if(st == PARSE_NOTHING) {
            continue;
        }
        block->stmts = realloc(block->stmts, sizeof(script_stmt *) * (block->n_stmts + 1));
        block->stmts[block->n_stmts++] = s;
        if(p->depth == 1 && !p->in_function) {
            p->n_top++;
        }
        peek(p, &t);
        if(!is_end_of_statement(&t)) {
            error_unexpected(p, &t, "end of statement");
            script_token_free(&t);
            recover(p);
            continue;
        }
        script_token_free(&t);
    }
    p->scope = sc.up;
    p->depth--;
    return block;
}

typedef struct label_scope { /* Blocks around a statement, their labels can be jumped to */
    const script_stmt *block;
    const struct label_scope *up;
} label_scope;

static const script_stmt *scope_label(const label_scope *sc, const char *name) {
    for(; sc; sc = sc->up) {
        for(size_t i = 0; i < sc->block->n_stmts; i++) {
            const script_stmt *s = sc->block->stmts[i];
            if(s->kind == SCRIPT_STMT_LABEL && strcmp(s->var, name) == 0) {
                return s;
            }
        }
    }
    return NULL;
}

static void check_labels_block(parser *p, const script_stmt *block, const label_scope *up);

static void check_labels_stmt(parser *p, const script_stmt *s, const label_scope *sc, int in_block) {
    if(!s) {
        return;
    }
    switch(s->kind) {
        case SCRIPT_STMT_BLOCK:
            check_labels_block(p, s, sc);
            return;
        case SCRIPT_STMT_FUNCTION_BLOCK: /* Jumps do not leave a function */
            check_labels_block(p, s->body, NULL);
            return;
        case SCRIPT_STMT_LABEL:
            if(!in_block) {
                script_diag_add(p->diags, SCRIPT_DIAG_ERROR, p->filename, s->loc, "a jump target must be in a block, e.g. if(x) {\n    %s:\n}", s->var);
            }
            return;
        case SCRIPT_STMT_JUMP:
            if(!scope_label(sc, s->var)) {
                script_diag_add(p->diags, SCRIPT_DIAG_ERROR, p->filename, s->loc, "jump target \"%s:\" not found (a jump can go to a target in the same block or a block around it, not into a block or out of a function)", s->var);
            }
            return;
        default:
            break;
    }
    check_labels_stmt(p, s->then_s, sc, 0);
    check_labels_stmt(p, s->else_s, sc, 0);
    check_labels_stmt(p, s->body, sc, 0);
}

static void check_labels_block(parser *p, const script_stmt *block, const label_scope *up) {
    if(!block) {
        return;
    }
    label_scope sc = {.block = block, .up = up};
    for(size_t i = 0; i < block->n_stmts; i++) {
        const script_stmt *s = block->stmts[i];
        if(s->kind != SCRIPT_STMT_LABEL) {
            continue;
        }
        const script_stmt *other = scope_label(up, s->var); /* Blocks around */
        for(size_t j = 0; j < i && !other; j++) {
            const script_stmt *e = block->stmts[j];
            other = (e->kind == SCRIPT_STMT_LABEL && strcmp(e->var, s->var) == 0) ? e : NULL;
        }
        if(other) {
            script_diag_add(p->diags, SCRIPT_DIAG_ERROR, p->filename, s->loc, "jump target \"%s:\" is defined twice (also on line %i)", s->var, other->loc.line);
        }
    }
    for(size_t i = 0; i < block->n_stmts; i++) {
        check_labels_stmt(p, block->stmts[i], &sc, 1);
    }
}

static int names_has(char *const *v, size_t n, const char *s) {
    for(size_t i = 0; i < n; i++) {
        if(strcmp(v[i], s) == 0) {
            return 1;
        }
    }
    return 0;
}

static void names_add(char ***v, size_t *n, const char *s) {
    if(!names_has(*v, *n, s)) {
        *v = realloc(*v, sizeof(char *) * (*n + 1));
        (*v)[(*n)++] = substr_dup(s, strlen(s));
    }
}

typedef struct module_names {
    script_program *prog;
    char **funcs; /* Functions of the module */
    size_t n_funcs;
    char **declared; /* private a, b */
    size_t n_declared;
} module_names;

static void module_names_collect(module_names *mn, const script_stmt *s) { /* Top level of a module, not bodies of functions */
    if(!s) {
        return;
    }
    script_program *prog = mn->prog;
    switch(s->kind) {
        case SCRIPT_STMT_FUNCTION:
        case SCRIPT_STMT_FUNCTION_BLOCK:
            names_add(&mn->funcs, &mn->n_funcs, s->var);
            if(s->is_private) {
                names_add(&prog->privates, &prog->n_privates, s->var);
            }
            return;
        case SCRIPT_STMT_ASSIGN:
            if(s->target->kind == SCRIPT_EXPR_VAR && !script_name_is_internal(s->target->name)) {
                names_add(&prog->module_vars, &prog->n_module_vars, s->target->name);
                if(s->is_private) {
                    names_add(&prog->privates, &prog->n_privates, s->target->name);
                }
            }
            return;
        case SCRIPT_STMT_FOR_RANGE:
        case SCRIPT_STMT_FOR_IN:
            if(!script_name_is_internal(s->var)) {
                names_add(&prog->module_vars, &prog->n_module_vars, s->var);
            }
            break;
        case SCRIPT_STMT_PRIVATE:
            for(size_t i = 0; i < s->n_names; i++) {
                names_add(&prog->privates, &prog->n_privates, s->names[i]);
                names_add(&mn->declared, &mn->n_declared, s->names[i]);
            }
            return;
        default:
            break;
    }
    module_names_collect(mn, s->then_s);
    module_names_collect(mn, s->else_s);
    module_names_collect(mn, s->body);
    for(size_t i = 0; i < s->n_stmts; i++) {
        module_names_collect(mn, s->stmts[i]);
    }
}

typedef struct module_check {
    parser *p;
    const script_program *prog;
} module_check;

static void module_check_loop_cb(const script_stmt *s, void *data) { /* Loop variables of functions change variables of the module, probably not intended */
    const module_check *mc = data;
    if((s->kind == SCRIPT_STMT_FOR_RANGE || s->kind == SCRIPT_STMT_FOR_IN) && names_has(mc->prog->module_vars, mc->prog->n_module_vars, s->var)) {
        script_diag_add(mc->p->diags, SCRIPT_DIAG_WARNING, mc->p->filename, s->loc, "the loop changes \"%s\", a variable of the module", s->var);
    }
}

static void module_check_functions(module_check *mc, const script_stmt *s) {
    if(!s) {
        return;
    }
    if(s->kind == SCRIPT_STMT_FUNCTION || s->kind == SCRIPT_STMT_FUNCTION_BLOCK) { /* Parameters hide variables of the module */
        script_stmt_walk(s->body, module_check_loop_cb, mc);
        return;
    }
    module_check_functions(mc, s->then_s);
    module_check_functions(mc, s->else_s);
    module_check_functions(mc, s->body);
    for(size_t i = 0; i < s->n_stmts; i++) {
        module_check_functions(mc, s->stmts[i]);
    }
}

static void module_analyze(parser *p, script_program *prog) { /* Variables and private names of a module, warnings for loops of functions changing them */
    module_names mn = {.prog = prog};
    module_names_collect(&mn, prog->body);
    for(size_t i = 0; i < mn.n_declared; i++) { /* private x without a value: a variable unless a function */
        if(!names_has(mn.funcs, mn.n_funcs, mn.declared[i])) {
            names_add(&prog->module_vars, &prog->n_module_vars, mn.declared[i]);
        }
    }
    for(size_t i = 0; i < mn.n_funcs; i++) {
        free(mn.funcs[i]);
    }
    free(mn.funcs);
    for(size_t i = 0; i < mn.n_declared; i++) {
        free(mn.declared[i]);
    }
    free(mn.declared);
    module_check mc = {.p = p, .prog = prog};
    module_check_functions(&mc, prog->body);
}

static script_program *parse_program(const char *text, size_t len, const char *filename, script_diag **diags, int in_function, const script_scope *scope) {
    script_program *prog = calloc(1, sizeof(script_program));
    if(!prog) {
        return NULL;
    }
    prog->text = substr_dup(text ? text : "", text ? len : 0);
    prog->len = text ? len : 0;
    prog->filename = filename ? substr_dup(filename, strlen(filename)) : NULL;
    parser p = {.filename = prog->filename, .diags = diags, .in_function = in_function, .scope = scope, .id = (uintptr_t)prog};
    script_lexer_init(&p.lx, prog->text, prog->len);
    script_loc start = {0, 0, 1, 1};
    prog->body = parse_block_body(&p, start, 0);
    if(prog->len > 0 && prog->text[prog->len - 1] == '\\') {
        p.incomplete = 1;
    }
    prog->incomplete = p.incomplete;
    prog->module = p.module;
    if(!p.incomplete) {
        check_labels_block(&p, prog->body, NULL);
        if(p.module && prog->body) {
            module_analyze(&p, prog);
        }
    }
    parser_free(&p);
    return prog;
}

script_program *script_parse(const char *text, size_t len, const char *filename, script_diag **diags) {
    return parse_program(text, len, filename, diags, 0, NULL);
}

script_program *script_parse_function_body(const char *text, size_t len, const char *filename, script_diag **diags) {
    return parse_program(text, len, filename, diags, 1, NULL);
}

script_program *script_parse_scoped(const char *text, size_t len, const char *filename, script_diag **diags, int in_function, const script_scope *scope) {
    return parse_program(text, len, filename, diags, in_function, scope);
}
