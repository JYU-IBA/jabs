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
#include <math.h>
#include "value.h"

#define SET_ERR(...) do { if(err) { snprintf(err, SCRIPT_ERR_LEN, __VA_ARGS__); } } while(0)

static char *str_dup(const char *s) {
    if(!s) {
        return NULL;
    }
    size_t l = strlen(s);
    char *out = malloc(l + 1);
    if(out) {
        memcpy(out, s, l + 1);
    }
    return out;
}

const char *script_op_to_string(script_op op) {
    switch(op) {
        case SCRIPT_OP_ADD: return "+";
        case SCRIPT_OP_SUB: return "-";
        case SCRIPT_OP_MUL: return "*";
        case SCRIPT_OP_DIV: return "/";
        case SCRIPT_OP_MOD: return "%";
        case SCRIPT_OP_POW: return "**";
        case SCRIPT_OP_EQ: return "==";
        case SCRIPT_OP_NE: return "!=";
        case SCRIPT_OP_LT: return "<";
        case SCRIPT_OP_LE: return "<=";
        case SCRIPT_OP_GT: return ">";
        case SCRIPT_OP_GE: return ">=";
        case SCRIPT_OP_AND: return "&&";
        case SCRIPT_OP_OR: return "||";
        case SCRIPT_OP_CONCAT: return ".";
        case SCRIPT_OP_STR_EQ: return "eq";
        case SCRIPT_OP_STR_NE: return "ne";
        case SCRIPT_OP_NEG: return "-";
        case SCRIPT_OP_PLUS: return "+";
        case SCRIPT_OP_NOT: return "!";
        default: break;
    }
    return "?";
}

script_value script_value_none(void) {
    script_value v;
    memset(&v, 0, sizeof(v)); /* Also the spare bytes and the whole union */
    return v;
}

script_value script_value_number(double num, script_dim dim) {
    script_value v = script_value_none();
    v.type = SCRIPT_VALUE_NUMBER;
    v.u.q.value = num;
    v.u.q.dim = dim;
    return v;
}

script_value script_value_dimensionless(double num) {
    return script_value_number(num, script_dim_none);
}

script_value script_value_string(const char *s) {
    return script_value_string_take(str_dup(s ? s : ""));
}

script_value script_value_string_take(char *s) {
    script_value v = script_value_none();
    v.type = SCRIPT_VALUE_STRING;
    v.u.str = s ? s : str_dup("");
    return v;
}

script_value script_value_list(void) {
    script_value v = script_value_none();
    v.type = SCRIPT_VALUE_LIST;
    v.u.list = calloc(1, sizeof(script_list));
    v.u.list->refs = 1;
    return v;
}

script_shape *script_shape_new(void) {
    script_shape *s = calloc(1, sizeof(script_shape));
    s->refs = 1;
    return s;
}

void script_shape_add(script_shape **shape, const char *name) {
    script_shape *s = *shape;
    if(s->refs > 1) {
        script_shape *c = script_shape_new();
        c->names = malloc(sizeof(char *) * (s->n + 1));
        for(size_t i = 0; i < s->n; i++) {
            c->names[i] = str_dup(s->names[i]);
        }
        c->n = s->n;
        s->refs--;
        s = c;
    } else {
        s->names = realloc(s->names, sizeof(char *) * (s->n + 1));
    }
    s->names[s->n++] = str_dup(name);
    *shape = s;
}

script_shape *script_shape_ref(script_shape *shape) {
    if(shape) {
        shape->refs++;
    }
    return shape;
}

void script_shape_release(script_shape *shape) {
    if(!shape || --shape->refs) {
        return;
    }
    for(size_t i = 0; i < shape->n; i++) {
        free(shape->names[i]);
    }
    free(shape->names);
    free(shape);
}

long script_shape_index(const script_shape *shape, const char *name) {
    for(size_t i = 0; i < shape->n; i++) {
        if(strcmp(shape->names[i], name) == 0) {
            return (long)i;
        }
    }
    return -1;
}

static script_list *record_alloc(script_shape *shape) { /* Takes a reference of shape, fields undefined */
    script_list *l = calloc(1, sizeof(script_list) + sizeof(script_value) * shape->n);
    l->refs = 1;
    l->n = l->cap = shape->n;
    l->u.items = (script_value *)(l + 1);
    l->shape = shape;
    return l;
}

void script_value_unshare(script_value *v) {
    if((v->type != SCRIPT_VALUE_LIST && v->type != SCRIPT_VALUE_RECORD) || v->u.list->refs == 1) {
        return;
    }
    const script_list *old = v->u.list;
    script_list *l;
    if(old->shape) {
        l = record_alloc(script_shape_ref(old->shape));
    } else {
        l = calloc(1, sizeof(script_list));
        l->refs = 1;
        l->n = l->cap = old->n;
        l->packed = old->packed;
        l->dim = old->dim;
    }
    if(l->packed) {
        l->u.nums = malloc(sizeof(double) * (l->cap ? l->cap : 1));
        if(old->n) {
            memcpy(l->u.nums, old->u.nums, sizeof(double) * old->n);
        }
    } else {
        if(!old->shape) {
            l->u.items = malloc(sizeof(script_value) * (l->cap ? l->cap : 1));
        }
        for(size_t i = 0; i < old->n; i++) {
            l->u.items[i] = script_value_copy(&old->u.items[i]);
        }
    }
    v->u.list->refs--;
    v->u.list = l;
}

static int list_packs(const script_list *l, const script_value *item) { /* item can be stored in packed l as a number */
    return item->type == SCRIPT_VALUE_NUMBER && script_dim_equal(item->u.q.dim, l->dim);
}

static void list_unpack(script_list *l) {
    script_value *items = malloc(sizeof(script_value) * (l->cap ? l->cap : 1));
    for(size_t i = 0; i < l->n; i++) {
        items[i] = script_value_number(l->u.nums[i], l->dim);
    }
    free(l->u.nums);
    l->u.items = items;
    l->packed = 0;
}

void script_value_list_append(script_value *list, script_value item) {
    script_value_unshare(list);
    script_list *l = list->u.list;
    if(l->n == 0) { /* The first element decides */
        uint8_t packed = (item.type == SCRIPT_VALUE_NUMBER);
        if(packed != l->packed) {
            free(l->u.items);
            l->u.items = NULL;
            l->cap = 0;
            l->packed = packed;
        }
        if(packed) {
            l->dim = item.u.q.dim;
        }
    } else if(l->packed && !list_packs(l, &item)) {
        list_unpack(l);
    }
    if(l->n == l->cap) {
        l->cap = l->cap ? 2 * l->cap : 4;
        if(l->packed) {
            l->u.nums = realloc(l->u.nums, l->cap * sizeof(double));
        } else {
            l->u.items = realloc(l->u.items, l->cap * sizeof(script_value));
        }
    }
    if(l->packed) {
        l->u.nums[l->n++] = item.u.q.value;
    } else {
        l->u.items[l->n++] = item;
    }
}

void script_list_set(script_value *list, size_t i, script_value item) {
    script_value_unshare(list);
    script_list *l = list->u.list;
    assert(i < l->n);
    if(l->packed) {
        if(list_packs(l, &item)) {
            l->u.nums[i] = item.u.q.value;
            return;
        }
        list_unpack(l);
    }
    script_value_free(&l->u.items[i]);
    l->u.items[i] = item;
}

script_value *script_list_item_mut(script_value *list, size_t i) {
    script_value_unshare(list);
    script_list *l = list->u.list;
    assert(i < l->n);
    if(l->packed) {
        list_unpack(l);
    }
    return &l->u.items[i];
}

size_t script_value_list_len(const script_value *v) {
    return v->type == SCRIPT_VALUE_LIST ? v->u.list->n : 0;
}

script_value script_value_record_new(script_shape *shape) {
    script_value v = script_value_none();
    v.type = SCRIPT_VALUE_RECORD;
    v.u.list = record_alloc(script_shape_ref(shape));
    return v;
}

script_value script_value_record(void) {
    script_shape *s = script_shape_new();
    script_value v = script_value_record_new(s);
    script_shape_release(s);
    return v;
}

void script_value_record_set(script_value *rec, size_t i, script_value item) {
    script_value_free(&rec->u.list->u.items[i]);
    rec->u.list->u.items[i] = item;
}

void script_value_record_add(script_value *rec, const char *name, script_value item) { /* A new record with one more field */
    const script_list *old = rec->u.list;
    script_shape *shape = script_shape_ref(old->shape);
    script_shape_add(&shape, name);
    script_list *l = record_alloc(shape);
    for(size_t i = 0; i < old->n; i++) {
        l->u.items[i] = script_value_copy(&old->u.items[i]);
    }
    l->u.items[old->n] = item;
    script_value_free(rec);
    rec->type = SCRIPT_VALUE_RECORD;
    rec->u.list = l;
}

script_value *script_value_record_field(const script_value *rec, const char *name) {
    if(rec->type != SCRIPT_VALUE_RECORD) {
        return NULL;
    }
    long i = script_shape_index(rec->u.list->shape, name);
    return i < 0 ? NULL : &rec->u.list->u.items[i];
}

script_value script_value_copy(const script_value *v) {
    script_value out = *v;
    if(v->type == SCRIPT_VALUE_STRING) {
        out.u.str = str_dup(v->u.str);
    } else if(v->type == SCRIPT_VALUE_LIST || v->type == SCRIPT_VALUE_RECORD) {
        v->u.list->refs++;
    }
    return out;
}

void script_value_free(script_value *v) {
    if(!v) {
        return;
    }
    if(v->type == SCRIPT_VALUE_STRING) {
        free(v->u.str);
    } else if((v->type == SCRIPT_VALUE_LIST || v->type == SCRIPT_VALUE_RECORD) && --v->u.list->refs == 0) {
        script_list *l = v->u.list;
        if(l->packed) {
            free(l->u.nums);
        } else {
            for(size_t i = 0; i < l->n; i++) {
                script_value_free(&l->u.items[i]);
            }
            if(l->shape) { /* Record: fields are in the same allocation */
                script_shape_release(l->shape);
            } else {
                free(l->u.items);
            }
        }
        free(v->u.list);
    }
    *v = script_value_none();
}

int script_value_equal(const script_value *a, const script_value *b) {
    if(a->type != b->type) {
        return 0;
    }
    switch(a->type) {
        case SCRIPT_VALUE_NUMBER:
            return a->u.q.value == b->u.q.value && script_dim_equal(a->u.q.dim, b->u.q.dim);
        case SCRIPT_VALUE_STRING:
            return strcmp(a->u.str, b->u.str) == 0;
        case SCRIPT_VALUE_LIST:
            if(a->u.list->n != b->u.list->n) {
                return 0;
            }
            for(size_t i = 0; i < a->u.list->n; i++) { /* Packed or not */
                script_value ta, tb;
                if(!script_value_equal(script_list_item(a->u.list, i, &ta), script_list_item(b->u.list, i, &tb))) {
                    return 0;
                }
            }
            return 1;
        case SCRIPT_VALUE_RECORD: /* Same fields (in any order) with equal values */
            if(a->u.list->n != b->u.list->n) {
                return 0;
            }
            for(size_t i = 0; i < a->u.list->n; i++) {
                const script_value *f = a->u.list->shape == b->u.list->shape ? &b->u.list->u.items[i] : script_value_record_field(b, a->u.list->shape->names[i]);
                if(!f || !script_value_equal(&a->u.list->u.items[i], f)) {
                    return 0;
                }
            }
            return 1;
        default:
            return 1;
    }
}

const char *script_value_type_name(const script_value *v) {
    switch(v->type) {
        case SCRIPT_VALUE_NONE:
            return "undefined";
        case SCRIPT_VALUE_NUMBER:
            return script_dim_is_none(v->u.q.dim) ? "number" : "quantity";
        case SCRIPT_VALUE_STRING:
            return "string";
        case SCRIPT_VALUE_LIST:
            return "list";
        case SCRIPT_VALUE_RECORD:
            return "record";
    }
    return "unknown";
}

int script_value_to_quantity(const script_value *v, script_quantity *out, char *err) {
    if(v->type == SCRIPT_VALUE_NUMBER) {
        out->value = v->u.q.value;
        out->dim = v->u.q.dim;
        return 0;
    }
    if(v->type == SCRIPT_VALUE_STRING) {
        int e = script_quantity_parse(v->u.str, out);
        if(e) {
            SET_ERR("can not convert string \"%s\" to a number: %s", v->u.str, script_quantity_parse_error_string(e));
            return -1;
        }
        return 0;
    }
    if(v->type == SCRIPT_VALUE_LIST) {
        SET_ERR("expected a number, got a list (use an element, e.g. l[1])");
        return -1;
    }
    if(v->type == SCRIPT_VALUE_RECORD) {
        SET_ERR("expected a number, got a record (use a field, e.g. r.%s)", v->u.list->n ? v->u.list->shape->names[0] : "name");
        return -1;
    }
    SET_ERR("value is undefined");
    return -1;
}

int script_value_to_number(const script_value *v, double *out, char *err) {
    script_quantity q;
    if(script_value_to_quantity(v, &q, err)) {
        return -1;
    }
    if(!script_dim_is_none(q.dim)) {
        char d[64];
        script_dim_to_string(q.dim, d, sizeof(d));
        SET_ERR("expected a dimensionless number, got %s", d);
        return -1;
    }
    *out = q.value;
    return 0;
}

char *script_value_to_string(const script_value *v) {
    if(v->type == SCRIPT_VALUE_STRING) {
        return str_dup(v->u.str);
    }
    if(v->type == SCRIPT_VALUE_NUMBER) {
        char buf[128];
        script_quantity q = {.value = v->u.q.value, .dim = v->u.q.dim};
        script_quantity_format(q, buf, sizeof(buf));
        return str_dup(buf);
    }
    if(v->type == SCRIPT_VALUE_LIST || v->type == SCRIPT_VALUE_RECORD) { /* [1, 2 deg, "a"], {name: "Au", E: 2 MeV} */
        int rec = (v->type == SCRIPT_VALUE_RECORD);
        size_t len = 1, cap = 64;
        char *s = malloc(cap);
        strcpy(s, rec ? "{" : "[");
        for(size_t i = 0; i < v->u.list->n; i++) {
            script_value tmp;
            const script_value *e = script_list_item(v->u.list, i, &tmp);
            char *es = script_value_to_string(e);
            const char *name = rec ? v->u.list->shape->names[i] : "";
            size_t need = len + strlen(name) + strlen(es) + 7;
            if(need > cap) {
                cap = 2 * need;
                s = realloc(s, cap);
            }
            const char *q = e->type == SCRIPT_VALUE_STRING ? "\"" : "";
            len += (size_t)snprintf(s + len, cap - len, "%s%s%s%s%s%s", i ? ", " : "", name, rec ? ": " : "", q, es, q);
            free(es);
        }
        s = realloc(s, len + 2);
        strcpy(s + len, rec ? "}" : "]");
        return s;
    }
    return str_dup("");
}

int script_value_truth(const script_value *v, int *out, char *err) {
    if(v->type == SCRIPT_VALUE_NUMBER) {
        *out = (v->u.q.value != 0.0);
        return 0;
    }
    if(v->type == SCRIPT_VALUE_STRING) {
        script_quantity q;
        if(script_quantity_parse(v->u.str, &q) == 0) {
            *out = (q.value != 0.0);
            return 0;
        }
        SET_ERR("string \"%s\" can not be used as a condition", v->u.str);
        return -1;
    }
    if(v->type == SCRIPT_VALUE_LIST) {
        SET_ERR("a list can not be used as a condition (use e.g. len(l) > 0)");
        return -1;
    }
    if(v->type == SCRIPT_VALUE_RECORD) {
        SET_ERR("a record can not be used as a condition (use a field)");
        return -1;
    }
    SET_ERR("undefined value can not be used as a condition");
    return -1;
}

static int dim_mismatch(script_op op, script_dim a, script_dim b, char *err) {
    char da[64], db[64];
    script_dim_to_string(a, da, sizeof(da));
    script_dim_to_string(b, db, sizeof(db));
    SET_ERR("incompatible dimensions in \"%s\": %s and %s", script_op_to_string(op), da, db);
    return -1;
}

static int is_integer(double x) {
    return isfinite(x) && floor(x) == x && fabs(x) < 1e6;
}

static int list_binop(script_op op, const script_value *a, const script_value *b, script_value *out, char *err) {
    int both = (a->type == SCRIPT_VALUE_LIST && b->type == SCRIPT_VALUE_LIST);
    if(op == SCRIPT_OP_CONCAT && both) {
        *out = script_value_copy(a);
        for(size_t i = 0; i < b->u.list->n; i++) {
            script_value tmp;
            script_value_list_append(out, script_value_copy(script_list_item(b->u.list, i, &tmp)));
        }
        return 0;
    }
    if(op == SCRIPT_OP_CONCAT) {
        SET_ERR("\".\" joins two lists or two strings, not a list and a %s (put an element in a list: l . [x])", script_value_type_name(a->type == SCRIPT_VALUE_LIST ? b : a));
        return -1;
    }
    if(op == SCRIPT_OP_EQ || op == SCRIPT_OP_NE || op == SCRIPT_OP_STR_EQ || op == SCRIPT_OP_STR_NE) {
        if(!both) {
            SET_ERR("a list can only be compared to a list");
            return -1;
        }
        int eq = script_value_equal(a, b);
        *out = script_value_dimensionless((op == SCRIPT_OP_EQ || op == SCRIPT_OP_STR_EQ) ? eq : !eq);
        return 0;
    }
    if(op == SCRIPT_OP_AND || op == SCRIPT_OP_OR) {
        SET_ERR("a list can not be used as a condition (use e.g. len(l) > 0)");
        return -1;
    }
    SET_ERR("\"%s\" can not be used with a list (use a loop, or a function such as sum())", script_op_to_string(op));
    return -1;
}

static int record_binop(script_op op, const script_value *a, const script_value *b, script_value *out, char *err) {
    if(op == SCRIPT_OP_EQ || op == SCRIPT_OP_NE || op == SCRIPT_OP_STR_EQ || op == SCRIPT_OP_STR_NE) {
        if(a->type != b->type) {
            SET_ERR("a record can only be compared to a record");
            return -1;
        }
        int eq = script_value_equal(a, b);
        *out = script_value_dimensionless((op == SCRIPT_OP_EQ || op == SCRIPT_OP_STR_EQ) ? eq : !eq);
        return 0;
    }
    if(op == SCRIPT_OP_AND || op == SCRIPT_OP_OR) {
        SET_ERR("a record can not be used as a condition (use a field)");
        return -1;
    }
    SET_ERR("\"%s\" can not be used with a record (use a field, e.g. r.name)", script_op_to_string(op));
    return -1;
}

int script_value_binop(script_op op, const script_value *a, const script_value *b, script_value *out, char *err) {
    if(a->type == SCRIPT_VALUE_NUMBER && b->type == SCRIPT_VALUE_NUMBER && op != SCRIPT_OP_CONCAT && op != SCRIPT_OP_STR_EQ && op != SCRIPT_OP_STR_NE && op != SCRIPT_OP_AND && op != SCRIPT_OP_OR) {
        goto numbers;
    }
    if(a->type == SCRIPT_VALUE_RECORD || b->type == SCRIPT_VALUE_RECORD) {
        return record_binop(op, a, b, out, err);
    }
    if(a->type == SCRIPT_VALUE_LIST || b->type == SCRIPT_VALUE_LIST) {
        return list_binop(op, a, b, out, err);
    }
    if(op == SCRIPT_OP_CONCAT) {
        char *sa = script_value_to_string(a);
        char *sb = script_value_to_string(b);
        size_t la = strlen(sa), lb = strlen(sb);
        char *s = malloc(la + lb + 1);
        memcpy(s, sa, la);
        memcpy(s + la, sb, lb + 1);
        free(sa);
        free(sb);
        *out = script_value_string_take(s);
        return 0;
    }
    if(op == SCRIPT_OP_STR_EQ || op == SCRIPT_OP_STR_NE) {
        char *sa = script_value_to_string(a);
        char *sb = script_value_to_string(b);
        int eq = (strcmp(sa, sb) == 0);
        free(sa);
        free(sb);
        *out = script_value_dimensionless(op == SCRIPT_OP_STR_EQ ? eq : !eq);
        return 0;
    }
    if((op == SCRIPT_OP_EQ || op == SCRIPT_OP_NE) && a->type == SCRIPT_VALUE_STRING && b->type == SCRIPT_VALUE_STRING) {
        int eq = (strcmp(a->u.str, b->u.str) == 0);
        *out = script_value_dimensionless(op == SCRIPT_OP_EQ ? eq : !eq);
        return 0;
    }
    if(op == SCRIPT_OP_AND || op == SCRIPT_OP_OR) {
        int ta, tb;
        if(script_value_truth(a, &ta, err) || script_value_truth(b, &tb, err)) {
            return -1;
        }
        *out = script_value_dimensionless(op == SCRIPT_OP_AND ? (ta && tb) : (ta || tb));
        return 0;
    }
    script_quantity qa, qb;
numbers:
    if(a->type == SCRIPT_VALUE_NUMBER && b->type == SCRIPT_VALUE_NUMBER) {
        qa.value = a->u.q.value;
        qa.dim = a->u.q.dim;
        qb.value = b->u.q.value;
        qb.dim = b->u.q.dim;
    } else if(script_value_to_quantity(a, &qa, err) || script_value_to_quantity(b, &qb, err)) {
        return -1;
    }
    double r;
    switch(op) {
        case SCRIPT_OP_ADD:
        case SCRIPT_OP_SUB:
            if(!script_dim_equal(qa.dim, qb.dim)) {
                return dim_mismatch(op, qa.dim, qb.dim, err);
            }
            *out = script_value_number(op == SCRIPT_OP_ADD ? qa.value + qb.value : qa.value - qb.value, qa.dim);
            return 0;
        case SCRIPT_OP_MUL:
        case SCRIPT_OP_DIV: {
            script_dim d;
            if(script_dim_product(qa.dim, qb.dim, op == SCRIPT_OP_MUL ? 1 : -1, &d)) {
                SET_ERR("unit exponent out of range (over 100) in \"%s\"", script_op_to_string(op));
                return -1;
            }
            if(op == SCRIPT_OP_MUL) {
                *out = script_value_number(qa.value * qb.value, d);
                return 0;
            }
            if(qb.value == 0.0) {
                SET_ERR("division by zero");
                return -1;
            }
            *out = script_value_number(qa.value / qb.value, d);
            return 0;
        }
        case SCRIPT_OP_MOD:
            if(!script_dim_equal(qa.dim, qb.dim)) {
                return dim_mismatch(op, qa.dim, qb.dim, err);
            }
            if(qb.value == 0.0) {
                SET_ERR("modulo by zero");
                return -1;
            }
            *out = script_value_number(fmod(qa.value, qb.value), qa.dim);
            return 0;
        case SCRIPT_OP_POW:
            if(!script_dim_is_none(qb.dim)) {
                SET_ERR("exponent must be dimensionless");
                return -1;
            }
            if(script_dim_is_none(qa.dim)) {
                *out = script_value_dimensionless(pow(qa.value, qb.value));
                return 0;
            }
            if(!is_integer(qb.value)) {
                SET_ERR("a quantity with a unit can only be raised to an integer power");
                return -1;
            }
            script_dim d;
            if(script_dim_pow(qa.dim, (int)qb.value, &d)) {
                SET_ERR("exponent too large for a quantity with a unit");
                return -1;
            }
            *out = script_value_number(pow(qa.value, qb.value), d);
            return 0;
        case SCRIPT_OP_EQ:
        case SCRIPT_OP_NE:
        case SCRIPT_OP_LT:
        case SCRIPT_OP_LE:
        case SCRIPT_OP_GT:
        case SCRIPT_OP_GE:
            if(!script_dim_equal(qa.dim, qb.dim)) {
                return dim_mismatch(op, qa.dim, qb.dim, err);
            }
            switch(op) {
                case SCRIPT_OP_EQ: r = (qa.value == qb.value); break;
                case SCRIPT_OP_NE: r = (qa.value != qb.value); break;
                case SCRIPT_OP_LT: r = (qa.value < qb.value); break;
                case SCRIPT_OP_LE: r = (qa.value <= qb.value); break;
                case SCRIPT_OP_GT: r = (qa.value > qb.value); break;
                default: r = (qa.value >= qb.value); break;
            }
            *out = script_value_dimensionless(r);
            return 0;
        default:
            break;
    }
    SET_ERR("unsupported binary operator \"%s\"", script_op_to_string(op));
    return -1;
}

int script_value_unop(script_op op, const script_value *a, script_value *out, char *err) {
    if(a->type == SCRIPT_VALUE_LIST && op != SCRIPT_OP_NOT) {
        SET_ERR("\"%s\" can not be used with a list (use a loop, or a function such as sum())", script_op_to_string(op));
        return -1;
    }
    if(a->type == SCRIPT_VALUE_RECORD && op != SCRIPT_OP_NOT) {
        SET_ERR("\"%s\" can not be used with a record (use a field, e.g. r.name)", script_op_to_string(op));
        return -1;
    }
    if(op == SCRIPT_OP_NOT) {
        int t;
        if(script_value_truth(a, &t, err)) {
            return -1;
        }
        *out = script_value_dimensionless(!t);
        return 0;
    }
    script_quantity q;
    if(script_value_to_quantity(a, &q, err)) {
        return -1;
    }
    if(op == SCRIPT_OP_NEG) {
        *out = script_value_number(-q.value, q.dim);
        return 0;
    }
    if(op == SCRIPT_OP_PLUS) {
        *out = script_value_number(q.value, q.dim);
        return 0;
    }
    SET_ERR("unsupported unary operator \"%s\"", script_op_to_string(op));
    return -1;
}
