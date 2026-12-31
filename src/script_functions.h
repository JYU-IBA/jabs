/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_SCRIPT_FUNCTIONS_H
#define JABS_SCRIPT_FUNCTIONS_H

#include "script/interp.h"
#include "script_generic.h"

void script_functions_register(script_interp *in); /* Host context of in is a script_session */
extern const char * const script_functions_fields[]; /* Fields of records made by host functions, NULL terminated */

#endif // JABS_SCRIPT_FUNCTIONS_H
