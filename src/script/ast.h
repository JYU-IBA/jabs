/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_SCRIPT_AST_H
#define JABS_SCRIPT_AST_H

#include <stddef.h>
#include "lexer.h"
#include "value.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    SCRIPT_EXPR_LITERAL = 0,
    SCRIPT_EXPR_VAR, /* name */
    SCRIPT_EXPR_MEMBER, /* a.name */
    SCRIPT_EXPR_INDEX, /* a[b] or a[b:c], b or c NULL if omitted or "*" */
    SCRIPT_EXPR_UNARY, /* op a */
    SCRIPT_EXPR_BINARY, /* a op b */
    SCRIPT_EXPR_TERNARY, /* a ? b : c */
    SCRIPT_EXPR_CALL, /* name(args), module.name(args) if a is set (VAR module) */
    SCRIPT_EXPR_LIST, /* [args] */
    SCRIPT_EXPR_INCR, /* a++ (op ADD) or a-- (op SUB), value is a before the change */
    SCRIPT_EXPR_RECORD /* {names[0]: args[0], ...} */
} script_expr_kind;

typedef struct script_expr {
    script_expr_kind kind;
    script_loc loc;
    script_value val;
    char *name;
    script_op op;
    struct script_expr *a, *b, *c;
    int is_range;
    struct script_expr **args;
    size_t n_args;
    script_shape *shape; /* RECORD: field names (n_args), shared with the records */
    struct { /* Lookups of the interpreter, not copied */
        const void *owner; /* VAR: interpreter of entry */
        void *entry; /* VAR: global variable */
        unsigned long gen; /* VAR: generation of variables of owner */
        script_shape *shape; /* MEMBER: referenced */
        size_t index; /* MEMBER: index of the field in shape */
        unsigned long slot_fn; /* VAR in a function: id of the function of slot */
        int slot; /* Its slot, -1: global, -2: neither */
        const void *call_owner; /* CALL: scope where the name was resolved */
        unsigned long call_gen; /* CALL: generation of functions of the interpreter */
        int call_kind; /* CALL: kind of function, 0: not resolved */
        const void *call_target; /* CALL: the function */
    } cache;
} script_expr;

typedef enum {
    SCRIPT_ARG_WORD = 0, /* Meaning depends on the command */
    SCRIPT_ARG_STRING, /* Quoted string */
    SCRIPT_ARG_EXPR /* (expr) or "a" . b */
} script_arg_kind;

typedef struct script_arg {
    script_arg_kind kind;
    script_loc loc;
    char *text; /* Raw text of word or contents of string */
    script_expr *expr; /* SCRIPT_ARG_EXPR */
} script_arg;

typedef enum {
    SCRIPT_STMT_COMMAND = 0,
    SCRIPT_STMT_ASSIGN,
    SCRIPT_STMT_IF,
    SCRIPT_STMT_WHILE,
    SCRIPT_STMT_FOR_RANGE,
    SCRIPT_STMT_FOR_IN,
    SCRIPT_STMT_BLOCK,
    SCRIPT_STMT_PRINT,
    SCRIPT_STMT_EVAL,
    SCRIPT_STMT_UNDEFINE,
    SCRIPT_STMT_BREAK,
    SCRIPT_STMT_CONTINUE,
    SCRIPT_STMT_EXIT,
    SCRIPT_STMT_FUNCTION, /* name(params) = expr */
    SCRIPT_STMT_FUNCTION_BLOCK, /* function name(params) = { stmts } */
    SCRIPT_STMT_RETURN,
    SCRIPT_STMT_GLOBAL,
    SCRIPT_STMT_CALL, /* name(args), value is not used */
    SCRIPT_STMT_LABEL, /* name: (jump target) */
    SCRIPT_STMT_JUMP, /* jump name: to a target in the same block or a block around it */
    SCRIPT_STMT_IMPORT, /* import name or import "file": var is the name of the module, names[0] the name or file as written */
    SCRIPT_STMT_MODULE, /* module or module {version: "1.0", ...}: the file is a module, value is its information (record literal) or NULL */
    SCRIPT_STMT_PRIVATE, /* private a, b: names of a module hidden from scripts importing it */
    SCRIPT_STMT_LOCAL /* local a, b or local a = value: variables of the block around, names are internal names (target: VAR of the first, value may be NULL) */
} script_stmt_kind;

typedef struct script_stmt {
    script_stmt_kind kind;
    script_loc loc;
    script_arg *args; /* COMMAND */
    size_t n_args;
    script_expr *target; /* ASSIGN */
    script_expr *value; /* ASSIGN, EVAL, EXIT (message), FUNCTION (body), RETURN (may be NULL), CALL */
    script_expr *cond; /* IF, WHILE */
    struct script_stmt *then_s, *else_s; /* IF */
    char *var; /* FOR, FUNCTION, FUNCTION_BLOCK, LABEL, JUMP, IMPORT (name) */
    script_expr *start, *end, *step; /* FOR_RANGE (step may be NULL) */
    script_expr *list; /* FOR_IN */
    struct script_stmt *body; /* WHILE, FOR, FUNCTION_BLOCK */
    struct script_stmt **stmts; /* BLOCK */
    size_t n_stmts;
    script_expr **exprs; /* PRINT */
    size_t n_exprs;
    char **names; /* UNDEFINE, GLOBAL, FUNCTION and FUNCTION_BLOCK (parameters), IMPORT, PRIVATE */
    size_t n_names;
    int exit_error; /* EXIT */
    int incr; /* ASSIGN: 1 for x++, -1 for x-- (value is x + 1 or x - 1), 0 otherwise */
    int is_private; /* ASSIGN, FUNCTION, FUNCTION_BLOCK: private x = 1, private function f() = { } */
    char **locals; /* BLOCK: local variables declared in it (as written), in order. COMMAND: those visible (words are parsed later). */
    char **ilocals; /* BLOCK, COMMAND: their internal names (name, SCRIPT_LOCAL_MARK, hex serials "1f.2"), used in place of the names */
    size_t n_locals; /* BLOCK, COMMAND; LOCAL: index of its first name in the locals of its block */
} script_stmt;

#define SCRIPT_LOCAL_MARK '\x1f' /* Separates the name of a local variable from its serial in its internal name, not in text of scripts */

typedef struct script_scope { /* Blocks with local variables, innermost first */
    const script_stmt *block;
    size_t n_active; /* Locals of the block declared so far */
    const struct script_scope *up;
} script_scope;

const char *script_scope_find(const script_scope *sc, const char *name); /* Internal name of local variable name, NULL if not local */
int script_name_is_internal(const char *name); /* Internal name of a local variable */

typedef enum {
    SCRIPT_DIAG_ERROR = 0,
    SCRIPT_DIAG_WARNING = 1,
    SCRIPT_DIAG_NOTE = 2
} script_diag_severity;

typedef struct script_diag {
    script_diag_severity severity;
    char *filename;
    script_loc loc;
    char *msg;
    struct script_diag *next;
} script_diag;

typedef struct script_program {
    char *filename;
    char *text; /* Source, owned */
    size_t len;
    script_stmt *body; /* Block */
    int incomplete; /* More input could make this valid (open block) */
    int module; /* Starts with a module declaration */
    char **module_vars; /* Module: variables, names assigned or declared private at its top level (not in functions) */
    size_t n_module_vars;
    char **privates; /* Module: private variables and functions */
    size_t n_privates;
} script_program;

script_expr *script_expr_new(script_expr_kind kind, script_loc loc);
void script_expr_free(script_expr *e);
script_expr *script_expr_clone(const script_expr *e);
script_stmt *script_stmt_new(script_stmt_kind kind, script_loc loc);
script_stmt *script_stmt_clone(const script_stmt *s);
void script_stmt_free(script_stmt *s);
void script_program_free(script_program *p);
const char *script_stmt_kind_name(script_stmt_kind kind);
void script_stmt_walk(const script_stmt *s, void (*cb)(const script_stmt *s, void *data), void *data);

void script_diag_add(script_diag **list, script_diag_severity severity, const char *filename, script_loc loc, const char *fmt, ...);
void script_diag_free(script_diag *list);
size_t script_diag_count(const script_diag *list, script_diag_severity severity);
char *script_diag_format(const script_diag *d);
void script_diag_append(script_diag **list, script_diag *other);

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_AST_H
