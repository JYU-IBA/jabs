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

#include <stdint.h>
#include <assert.h>
#include <string.h>
#include "units.h"

#ifdef __cplusplus
extern "C" {
#endif

#define SCRIPT_ERR_LEN 256

typedef enum {
    SCRIPT_VALUE_NONE = 0,
    SCRIPT_VALUE_NUMBER = 1,
    SCRIPT_VALUE_STRING = 2,
    SCRIPT_VALUE_LIST = 3,
    SCRIPT_VALUE_RECORD = 4 /* Named fields, {name: "Au", E: 2 MeV} */
} script_value_type;

struct script_list;

typedef struct script_shape { /* Field names of records, shared by records with the same fields */
    size_t refs;
    size_t n;
    char **names;
} script_shape;

typedef struct script_value {
    uint8_t type; /* script_value_type */
    uint8_t spare[7]; /* Free for later use, zero */
    union { /* Only the member of the type is valid */
        script_quantity q; /* NUMBER: value (SI) and dimension */
        char *str; /* STRING */
        struct script_list *list; /* LIST and RECORD: shared by copies (reference counted), see script_value_unshare() */
    } u;
} script_value;

typedef char script_value_size_check[sizeof(script_value) == 24 ? 1 : -1]; /* Lists are arrays of these */

static inline double script_value_num(const script_value *v) { /* Value of a NUMBER (SI) */
    assert(v->type == SCRIPT_VALUE_NUMBER);
    return v->u.q.value;
}

static inline script_dim script_value_dim(const script_value *v) { /* Dimension of a NUMBER */
    assert(v->type == SCRIPT_VALUE_NUMBER);
    return v->u.q.dim;
}

static inline const char *script_value_str(const script_value *v) { /* Text of a STRING */
    assert(v->type == SCRIPT_VALUE_STRING);
    return v->u.str;
}

static inline struct script_list *script_value_data(const script_value *v) { /* Elements of a LIST or fields of a RECORD */
    assert(v->type == SCRIPT_VALUE_LIST || v->type == SCRIPT_VALUE_RECORD);
    return v->u.list;
}

typedef enum { /* Storage of list elements. Packed lists hold numbers with one dimension (dim) in the narrowest kind that fits them all. */
    SCRIPT_LIST_VALUES = 0, /* script_value, also records */
    SCRIPT_LIST_BYTES = 1, /* Integers 0 to 255 */
    SCRIPT_LIST_INT32 = 2, /* Integers */
    SCRIPT_LIST_DOUBLES = 3
} script_list_kind;

typedef struct script_list {
    size_t n;
    size_t cap;
    union {
        script_value *items; /* SCRIPT_LIST_VALUES. Record: fields in the order of the shape, in the same allocation */
        uint8_t *bytes;
        int32_t *ints;
        double *nums; /* SI */
    } u;
    script_shape *shape; /* Record: names of the fields, NULL for a list */
    size_t refs; /* Values sharing this */
    uint8_t kind; /* script_list_kind. Decided by the first element, widened (once per kind) when an element does not fit, never narrowed. */
    script_dim dim; /* Packed */
} script_list;

static inline double script_list_num(const script_list *l, size_t i) { /* Element i of a packed list */
    switch(l->kind) {
        case SCRIPT_LIST_BYTES:
            return l->u.bytes[i];
        case SCRIPT_LIST_INT32:
            return l->u.ints[i];
        default:
            return l->u.nums[i];
    }
}

static inline const script_value *script_list_item(const script_list *l, size_t i, script_value *tmp) { /* Element i (from 0), in tmp if packed. Not to be changed. */
    assert(i < l->n);
    if(l->kind == SCRIPT_LIST_VALUES) {
        return &l->u.items[i];
    }
    memset(tmp, 0, sizeof(*tmp));
    tmp->type = SCRIPT_VALUE_NUMBER;
    tmp->u.q.value = script_list_num(l, i);
    tmp->u.q.dim = l->dim;
    return tmp;
}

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
void script_list_set(script_value *list, size_t i, script_value item); /* Takes item, replaces element i (from 0) */
script_value *script_list_item_mut(script_value *list, size_t i); /* Element i (from 0) to change in place, own copy of the list, unpacked */
size_t script_value_list_len(const script_value *v); /* 0 if not a list */
script_shape *script_shape_new(void); /* No names, one reference */
void script_shape_add(script_shape **shape, const char *name); /* Own copy if shared, name must be new */
script_shape *script_shape_ref(script_shape *shape);
void script_shape_release(script_shape *shape);
long script_shape_index(const script_shape *shape, const char *name); /* -1 if there is no such field */
script_value script_value_record(void); /* No fields */
script_value script_value_record_new(script_shape *shape); /* Fields of shape, all undefined, set with script_value_record_set() */
void script_value_record_set(script_value *rec, size_t i, script_value item); /* Takes item, field i of a new record */
void script_value_record_add(script_value *rec, const char *name, script_value item); /* Takes item, name must be new */
script_value *script_value_record_field(const script_value *rec, const char *name); /* NULL if there is no such field */
script_value script_value_copy(const script_value *v); /* Lists and records are shared until changed */
void script_value_unshare(script_value *v); /* Before changing a list or record in place: own copy if shared, elements stay shared */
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
