/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_SCRIPT_HOST_H
#define JABS_SCRIPT_HOST_H

#include "script_generic.h"
#include "script/interp.h"

#ifdef __cplusplus
extern "C" {
#endif

script_interp *script_host_interp_new(script_session *s);
script_command_status script_exec_status_to_command_status(script_exec_status st);

#ifdef __cplusplus
}
#endif
#endif // JABS_SCRIPT_HOST_H
