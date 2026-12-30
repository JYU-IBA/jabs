/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_SCRIPT_VALUE_H
#define JABS_SCRIPT_VALUE_H

#include "units.h"

#ifdef __cplusplus
extern "C" {
#endif

#define SCRIPT_ERR_LEN 256

typedef enum {
    SCRIPT_VALUE_NONE = 0,
    SCRIPT_VALUE_NUMBER = 1,
    SCRIPT_VALUE_STRING = 2,
    SCRIPT_VALUE_LIST = 3
} script_value_type;

struct script_list;

typedef struct script_value {
    script_value_type type;
    double num; /* SI */
    script_dim dim;
    char *str;
    struct script_list *list; /* Owned, copied with the value */
} script_value;

typedef struct script_list {
    size_t n;
    size_t cap;
    script_value *items;
} script_list;

typedef enum {
    SCRIPT_OP_NONE = 0,
    SCRIPT_OP_ADD, SCRIPT_OP_SUB, SCRIPT_OP_MUL, SCRIPT_OP_DIV, SCRIPT_OP_MOD, SCRIPT_OP_POW,
    SCRIPT_OP_EQ, SCRIPT_OP_NE, SCRIPT_OP_LT, SCRIPT_OP_LE, SCRIPT_OP_GT, SCRIPT_OP_GE,
    SCRIPT_OP_AND, SCRIPT_OP_OR,
    SCRIPT_OP_CONCAT, SCRIPT_OP_STR_EQ, SCRIPT_OP_STR_NE,
    SCRIPT_OP_NEG, SCRIPT_OP_PLUS, SCRIPT_OP_NOT /* Unary */
} script_op;

const char *script_op_to_string(script_op op);

script_value script_value_none(void);
script_value script_value_number(double num, script_dim dim);
script_value script_value_dimensionless(double num);
script_value script_value_string(const char *s);
script_value script_value_string_take(char *s);
script_value script_value_list(void); /* Empty list */
void script_value_list_append(script_value *list, script_value item); /* Takes item */
size_t script_value_list_len(const script_value *v); /* 0 if not a list */
script_value script_value_copy(const script_value *v);
int script_value_equal(const script_value *a, const script_value *b); /* Deep, numbers with dimensions, no conversions */
void script_value_free(script_value *v);
const char *script_value_type_name(const script_value *v);

int script_value_to_quantity(const script_value *v, script_quantity *out, char *err); /* Converts strings. err can be NULL. */
int script_value_to_number(const script_value *v, double *out, char *err);
char *script_value_to_string(const script_value *v);
int script_value_truth(const script_value *v, int *out, char *err);
int script_value_binop(script_op op, const script_value *a, const script_value *b, script_value *out, char *err);
int script_value_unop(script_op op, const script_value *a, script_value *out, char *err);

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_VALUE_H
