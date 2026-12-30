/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#include <stdlib.h>
#include <string.h>
#include "screening.h"
#include "jabs_debug.h"
#include "fit.h"
#include "message.h"
#include "script_command.h"
#include "script_file.h"
#include "script_session.h"
#include "table.h"
#include "script_host.h"

script_session *script_session_init(jibal *jibal, simulation *sim) {
    if(!jibal)
        return NULL;
    script_session *s = calloc(1, sizeof(script_session));
    s->jibal = jibal;
    if(!sim) { /* Sim shouldn't be NULL. If it is, we make a new one. */
        sim = sim_init(jibal);
    }
    if(!sim) { /* If it is still NULL, something is wrong. */
        free(s);
        return NULL;
    }
    s->fit_iter_callback = NULL;
    s->fit = fit_data_new(jibal, sim); /* Not just fit, but this conveniently holds everything we need. */
    if(!s->fit) {
        jabs_message(MSG_ERROR,"Script session initialization failed.\n");
        free(s);
        return NULL;
    }
    s->file_depth = 0;
    s->files[0] = NULL;
    s->commands = script_commands_create(s);
    s->interp = script_host_interp_new(s);
    s->strict = TRUE;
    s->echo = TRUE;
    s->table_style = JABS_TABLE_FORMAT_TEXT;
    s->echo_depth_min = 2; /* Echo only loaded scripts */
    return s;
}

int script_session_load_script(script_session *s, const char *filename) {
    if(!s)
        return EXIT_FAILURE;
    if(s->file_depth >= SCRIPT_FILES_NESTED_MAX) {
        jabs_message(MSG_ERROR, "Script files nested too deep.\n");
        return EXIT_FAILURE;
    }
    script_file *sfile = script_file_open(filename);
    if(!sfile) {
        jabs_message(MSG_ERROR, "Can not open file \"%s\".\n", filename);
        return EXIT_FAILURE;
    }
    s->files[s->file_depth] = sfile;

    s->file_depth++;
    DEBUGMSG("Successfully opened file %s, depth now %zu.", sfile->filename, s->file_depth);
    return EXIT_SUCCESS;
}

void script_session_free(script_session *s) {
    if(!s)
        return;
    sim_free(s->fit->sim);
    sample_model_free(s->fit->sm);
    fit_data_free(s->fit);
    script_commands_free(s->commands);
    script_interp_free(s->interp);
    screening_tables_free();
    free(s);
}
