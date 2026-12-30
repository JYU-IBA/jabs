/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

    Completion of commands, options, keys, variables, namespace members etc. at a cursor position,
    used by the terminal (readline) and qjabs.
 */

#ifndef JABS_SCRIPT_COMPLETE_H
#define JABS_SCRIPT_COMPLETE_H

#include <stddef.h>
#include "script_session.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct script_completion {
    size_t start; /* Words replace text from start to the cursor */
    char **words; /* Sorted, unique, all begin with the text from start to the cursor. Words ending with '.' or '[' are incomplete (e.g. "sim."), no space after them. */
    size_t n;
    int files; /* File names are possible too, frontend completes them (the text from start to the cursor is a part of the name) */
} script_completion;

/* text: whole script (variables assigned anywhere in it are known) or a line, cursor: byte offset */
script_completion *script_complete(script_session *s, const char *text, size_t len, size_t cursor);
void script_completion_free(script_completion *c);

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_COMPLETE_H
