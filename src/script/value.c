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
    script_value v = {.type = SCRIPT_VALUE_NONE, .num = 0.0, .dim = SCRIPT_DIM_INIT_NONE, .str = NULL};
    return v;
}

script_value script_value_number(double num, script_dim dim) {
    script_value v = {.type = SCRIPT_VALUE_NUMBER, .num = num, .dim = dim, .str = NULL};
    return v;
}

script_value script_value_dimensionless(double num) {
    return script_value_number(num, script_dim_none);
}

script_value script_value_string(const char *s) {
    return script_value_string_take(str_dup(s ? s : ""));
}

script_value script_value_string_take(char *s) {
    script_value v = {.type = SCRIPT_VALUE_STRING, .num = 0.0, .dim = SCRIPT_DIM_INIT_NONE, .str = s};
    if(!v.str) {
        v.str = str_dup("");
    }
    return v;
}

script_value script_value_list(void) {
    script_value v = script_value_none();
    v.type = SCRIPT_VALUE_LIST;
    v.list = calloc(1, sizeof(script_list));
    return v;
}

void script_value_list_append(script_value *list, script_value item) {
    script_list *l = list->list;
    if(l->n == l->cap) {
        l->cap = l->cap ? 2 * l->cap : 4;
        l->items = realloc(l->items, l->cap * sizeof(script_value));
    }
    l->items[l->n++] = item;
}

size_t script_value_list_len(const script_value *v) {
    return v->type == SCRIPT_VALUE_LIST ? v->list->n : 0;
}

script_value script_value_copy(const script_value *v) {
    script_value out = *v;
    if(v->type == SCRIPT_VALUE_STRING) {
        out.str = str_dup(v->str);
    } else if(v->type == SCRIPT_VALUE_LIST) {
        out = script_value_list();
        for(size_t i = 0; i < v->list->n; i++) {
            script_value_list_append(&out, script_value_copy(&v->list->items[i]));
        }
    }
    return out;
}

void script_value_free(script_value *v) {
    if(!v) {
        return;
    }
    free(v->str);
    if(v->list) {
        for(size_t i = 0; i < v->list->n; i++) {
            script_value_free(&v->list->items[i]);
        }
        free(v->list->items);
        free(v->list);
    }
    *v = script_value_none();
}

int script_value_equal(const script_value *a, const script_value *b) {
    if(a->type != b->type) {
        return 0;
    }
    switch(a->type) {
        case SCRIPT_VALUE_NUMBER:
            return a->num == b->num && script_dim_equal(a->dim, b->dim);
        case SCRIPT_VALUE_STRING:
            return strcmp(a->str, b->str) == 0;
        case SCRIPT_VALUE_LIST:
            if(a->list->n != b->list->n) {
                return 0;
            }
            for(size_t i = 0; i < a->list->n; i++) {
                if(!script_value_equal(&a->list->items[i], &b->list->items[i])) {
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
            return script_dim_is_none(v->dim) ? "number" : "quantity";
        case SCRIPT_VALUE_STRING:
            return "string";
        case SCRIPT_VALUE_LIST:
            return "list";
    }
    return "unknown";
}

int script_value_to_quantity(const script_value *v, script_quantity *out, char *err) {
    if(v->type == SCRIPT_VALUE_NUMBER) {
        out->value = v->num;
        out->dim = v->dim;
        return 0;
    }
    if(v->type == SCRIPT_VALUE_STRING) {
        int e = script_quantity_parse(v->str, out);
        if(e) {
            SET_ERR("can not convert string \"%s\" to a number: %s", v->str, script_quantity_parse_error_string(e));
            return -1;
        }
        return 0;
    }
    if(v->type == SCRIPT_VALUE_LIST) {
        SET_ERR("expected a number, got a list (use an element, e.g. l[1])");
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
        return str_dup(v->str);
    }
    if(v->type == SCRIPT_VALUE_NUMBER) {
        char buf[128];
        script_quantity q = {.value = v->num, .dim = v->dim};
        script_quantity_format(q, buf, sizeof(buf));
        return str_dup(buf);
    }
    if(v->type == SCRIPT_VALUE_LIST) { /* [1, 2 deg, "a"] */
        size_t len = 1, cap = 64;
        char *s = malloc(cap);
        strcpy(s, "[");
        for(size_t i = 0; i < v->list->n; i++) {
            const script_value *e = &v->list->items[i];
            char *es = script_value_to_string(e);
            size_t need = len + strlen(es) + 5;
            if(need > cap) {
                cap = 2 * need;
                s = realloc(s, cap);
            }
            const char *q = e->type == SCRIPT_VALUE_STRING ? "\"" : "";
            len += (size_t)snprintf(s + len, cap - len, "%s%s%s%s", i ? ", " : "", q, es, q);
            free(es);
        }
        s = realloc(s, len + 2);
        strcpy(s + len, "]");
        return s;
    }
    return str_dup("");
}

int script_value_truth(const script_value *v, int *out, char *err) {
    if(v->type == SCRIPT_VALUE_NUMBER) {
        *out = (v->num != 0.0);
        return 0;
    }
    if(v->type == SCRIPT_VALUE_STRING) {
        script_quantity q;
        if(script_quantity_parse(v->str, &q) == 0) {
            *out = (q.value != 0.0);
            return 0;
        }
        SET_ERR("string \"%s\" can not be used as a condition", v->str);
        return -1;
    }
    if(v->type == SCRIPT_VALUE_LIST) {
        SET_ERR("a list can not be used as a condition (use e.g. len(l) > 0)");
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
        for(size_t i = 0; i < b->list->n; i++) {
            script_value_list_append(out, script_value_copy(&b->list->items[i]));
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

int script_value_binop(script_op op, const script_value *a, const script_value *b, script_value *out, char *err) {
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
        int eq = (strcmp(a->str, b->str) == 0);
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
    if(script_value_to_quantity(a, &qa, err) || script_value_to_quantity(b, &qb, err)) {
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
            *out = script_value_number(qa.value * qb.value, script_dim_mul(qa.dim, qb.dim));
            return 0;
        case SCRIPT_OP_DIV:
            if(qb.value == 0.0) {
                SET_ERR("division by zero");
                return -1;
            }
            *out = script_value_number(qa.value / qb.value, script_dim_div(qa.dim, qb.dim));
            return 0;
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
