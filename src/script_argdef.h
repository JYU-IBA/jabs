/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Typed arguments. Commands (and e.g. sample descriptions) declare their arguments (script_argdef),
    the binder matches statement arguments to them and resolves values (literals, variables and
    expressions, with dimensions). The same binder checks scripts statically (no evaluation) and gives
    roles of arguments for highlighting. See script_args.h for commands.
 */

#ifndef JABS_SCRIPT_ARGDEF_H
#define JABS_SCRIPT_ARGDEF_H

#include <jibal.h>
#include "script/ast.h"
#include "script/interp.h"

#ifdef __cplusplus
extern "C" {
#endif

struct script_command;
struct simulation;

typedef enum {
    SCRIPT_ARGT_END = 0,
    SCRIPT_ARGT_QUANTITY, /* unit: JIBAL unit type, '*' (any) or 'r' (resolution: energy, time or dimensionless) */
    SCRIPT_ARGT_NUMBER, /* Dimensionless */
    SCRIPT_ARGT_INT,
    SCRIPT_ARGT_SIZE, /* Non-negative integer */
    SCRIPT_ARGT_BOOL,
    SCRIPT_ARGT_STRING,
    SCRIPT_ARGT_FILE,
    SCRIPT_ARGT_OPTION, /* From options */
    SCRIPT_ARGT_KEYWORD, /* The word "name" */
    SCRIPT_ARGT_DETECTOR, /* Number, first, last or name. Index. */
    SCRIPT_ARGT_ELEMENT,
    SCRIPT_ARGT_ISOTOPE,
    SCRIPT_ARGT_MATERIAL,
    SCRIPT_ARGT_RANGE, /* [low:high] */
    SCRIPT_ARGT_KEYED, /* Keys (with values) from keys, e.g. "theta 160deg phi 0deg" */
    SCRIPT_ARGT_ALT, /* First matching alternative from alts */
    SCRIPT_ARGT_REST, /* Remaining arguments as strings */
    SCRIPT_ARGT_KEY /* Bound keys only */
} script_argtype;

#define SCRIPT_ARG_OPTIONAL (1 << 0)
#define SCRIPT_ARG_REPEAT (1 << 1) /* One or more, zero or more if optional */
#define SCRIPT_ARG_PREFIX (1 << 2) /* OPTION, KEYED and KEYWORD: unique prefixes are accepted */

typedef enum {
    SCRIPT_COMPLETE_DEFAULT = 0, /* By type */
    SCRIPT_COMPLETE_FIT_VARIABLES /* Comma separated fit variables */
} script_complete_kind;

struct script_keydef;

typedef struct script_argdef {
    script_argtype type;
    int id;
    const char *name;
    char unit; /* JIBAL unit type, or '*' (any), 'r' (energy or time), 'k' (per energy, a number is per keV) */
    int flags;
    const jibal_option *options; /* OPTION */
    const struct script_keydef *keys; /* KEYED */
    const struct script_argdef * const *alts; /* ALT, NULL terminated */
    script_complete_kind complete;
} script_argdef;

typedef struct script_keydef {
    const char *key; /* NULL: an entry without a key (e.g. a layer of a sample), first argument decides if it matches */
    int id;
    const script_argdef *args; /* NULL if the key has no values */
    int after_entry; /* Only after an entry, applies to the previous entry (e.g. roughness of a layer) */
    const char *help;
} script_keydef; /* Arrays are terminated by key == NULL and args == NULL */

typedef struct script_argval {
    int id;
    script_argtype type;
    const script_argdef *def; /* NULL for keys */
    const script_keydef *key; /* KEY: the key, others: key the value belongs to (if any) */
    const script_arg *src;
    size_t n_children; /* KEY: number of values that follow and belong to this key */
    script_quantity q; /* QUANTITY, NUMBER */
    size_t z; /* SIZE, DETECTOR, RANGE (low) */
    size_t z_high; /* RANGE */
    int i; /* INT, BOOL, OPTION, ELEMENT (Z) */
    char *str; /* STRING, FILE, KEYWORD, REST, MATERIAL (name) */
    const jibal_isotope *isotope;
    jibal_material *material; /* Owned, see script_argval_take_material() */
} script_argval;

typedef struct script_args {
    const struct script_command *cmd; /* NULL if not a command */
    script_argval *v;
    size_t n;
} script_args;

typedef enum script_arg_role {
    SCRIPT_ROLE_NONE = 0,
    SCRIPT_ROLE_COMMAND,
    SCRIPT_ROLE_OPTION, /* Subcommand, e.g. "detector" in "set detector theta 165deg" */
    SCRIPT_ROLE_PROPERTY, /* Subcommand of a property, e.g. "energy" in "set energy 2MeV" */
    SCRIPT_ROLE_KEYWORD, /* Key or keyword, e.g. "theta" above or "rough" in a sample description */
    SCRIPT_ROLE_VALUE,
    SCRIPT_ROLE_ERROR
} script_arg_role;

#define SCRIPT_EXPECT_MAX 64

typedef struct script_expect { /* Completion: arguments that could follow the last argument */
    const script_argdef *def[SCRIPT_EXPECT_MAX];
    int entries[SCRIPT_EXPECT_MAX]; /* KEYED: an entry was given, keys that apply to an entry are possible */
    size_t n;
} script_expect;

typedef struct script_bind_ctx {
    const jibal *jibal;
    script_interp *in; /* Variables and expressions. NULL: literals only. */
    const struct simulation *sim; /* Detector names and numbers, can be NULL */
    int check; /* Static check: nothing is evaluated */
    const script_names *names; /* Check: known variables, can be NULL */
    const char *filename;
    script_diag **diags;
    script_expect *expect; /* Completion, can be NULL */
    const script_scope *scope; /* Check: local variables visible at the command, can be NULL */
} script_bind_ctx;

/* Values. Type of the argument is checked, a mismatch is a bug and it is reported. */
double script_argval_double(const script_argval *v); /* QUANTITY (SI), NUMBER, INT, SIZE, BOOL */
script_quantity script_argval_quantity(const script_argval *v); /* QUANTITY, NUMBER */
size_t script_argval_size(const script_argval *v); /* SIZE, DETECTOR */
int script_argval_int(const script_argval *v); /* INT, BOOL, OPTION, ELEMENT */
const char *script_argval_string(const script_argval *v); /* STRING, FILE, KEYWORD, REST, MATERIAL, OPTION (matched) */
const jibal_isotope *script_argval_isotope(const script_argval *v);
jibal_material *script_argval_take_material(script_argval *v);
void script_argval_range(const script_argval *v, size_t *low, size_t *high);

const script_argval *script_args_find(const script_args *a, int id); /* First, at any depth */
int script_args_has(const script_args *a, int id);
void script_args_free(script_args *a);

/* Binds arguments to a spec. Errors go to ctx->diags. Returns the number of errors. Arguments that are left over (not matching
 * the spec) are an error. */
int script_args_bind(const script_bind_ctx *ctx, const script_argdef *spec, const script_arg *args, size_t n, script_args *out);
/* Binds from *i on, stops where arguments no longer match (*i). stop: a word that can not be a value (e.g. a command). */
int script_args_bind_partial(const script_bind_ctx *ctx, const script_argdef *spec, const script_arg *args, size_t n, size_t *i,
                             int (*stop)(const char *word, void *data), void *stop_data, script_arg_role *roles, char *expected, size_t expected_size, script_args *out);
int script_args_bind_text(const script_bind_ctx *ctx, const script_argdef *spec, const char *text, script_args *out); /* E.g. "Si 1000tfu" */

char *script_args_usage(const script_argdef *spec); /* E.g. "[<detector>] <file>" */
void script_list_add(char **list, const char *word); /* "a, b, c", *list can be NULL */
char *script_list_wrap(const char *list); /* For messages: as is if short, otherwise on indented lines after a newline */
/* Help text: appended to *out (can be NULL, see asprintf_append()) */
void script_args_keys_help(char **out, const script_argdef *spec); /* Keys of KEYED arguments with help */
const script_keydef *script_args_key_find(const script_argdef *spec, const char *word, size_t len); /* Key (also nested) named word[0, len) or its unique abbreviation, NULL if none */
#define SCRIPT_HELP_WIDTH 100
void script_help_wrap(char **out, size_t col, size_t indent, const char *text); /* Text from column col, words wrapped at SCRIPT_HELP_WIDTH, lines after the first (also after "\n" in text) indented, ends with a newline */

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_ARGDEF_H
