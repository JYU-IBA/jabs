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
#include <stdio.h>
#include <string.h>
#include "jabs_debug.h"
#include "message.h"
#include "script.h"
#include "script_session.h"
#include "script_command.h"
#include "script_file.h"
#include "script_host.h"
#include "script/parser.h"

#define PROMPT_CONTINUATION "  ...> "

static script_command_status script_process_file(script_session *s, script_file *sfile) {
    size_t len;
    char *text = script_file_read_all(sfile, &len);
    if(!text) {
        jabs_message(MSG_ERROR, "Could not read file \"%s\".\n", sfile->filename);
        return SCRIPT_COMMAND_FAILURE;
    }
    int echo_old = s->echo_depth_min;
    s->echo_depth_min = 1;
    script_exec_status st = script_interp_run_string(s->interp, text, len, sfile->filename);
    s->echo_depth_min = echo_old;
    free(text);
    if(st == SCRIPT_EXEC_ERROR || st == SCRIPT_EXEC_EXIT_ERROR) {
        jabs_message(MSG_ERROR, "Aborting script \"%s\" due to errors.\n", sfile->filename);
    }
    return script_exec_status_to_command_status(st);
}

static script_command_status script_process_lines(script_session *s, script_file *sfile) {
    char *buf = NULL;
    size_t len = 0;
    while(1) {
        if(script_file_getline(sfile, len ? PROMPT_CONTINUATION : PROMPT) < 0) {
            free(buf);
            if(len) {
                jabs_message(MSG_ERROR, "End of input inside a block.\n");
            }
            return SCRIPT_COMMAND_EXIT;
        }
        size_t l = strlen(sfile->line);
        char *b = realloc(buf, len + l + 2);
        if(!b) {
            free(buf);
            return SCRIPT_COMMAND_FAILURE;
        }
        buf = b;
        memcpy(buf + len, sfile->line, l);
        len += l;
        buf[len++] = '\n';
        buf[len] = '\0';
        script_diag *diags = NULL;
        script_program *prog = script_parse(buf, len, sfile->filename, &diags);
        if(!prog) {
            free(buf);
            return SCRIPT_COMMAND_FAILURE;
        }
        if(prog->incomplete) {
            script_diag_free(diags);
            script_program_free(prog);
            continue;
        }
        script_exec_status st;
        if(script_diag_count(diags, SCRIPT_DIAG_ERROR)) {
            script_interp_report(s->interp, diags);
            st = SCRIPT_EXEC_ERROR;
        } else {
            script_interp_report(s->interp, diags);
            st = script_interp_run_program(s->interp, prog);
        }
        script_program_free(prog);
        free(buf);
        buf = NULL;
        len = 0;
        if(st == SCRIPT_EXEC_EXIT) {
            return SCRIPT_COMMAND_EXIT;
        }
    }
}

static script_command_status script_process_interactive(script_session *s, script_file *sfile) {
    script_file_set_completion(s);
    script_command_status status = script_process_lines(s, sfile);
    script_file_set_completion(NULL);
    return status;
}

int script_process(script_session *s) {
    if(!s)
        return SCRIPT_COMMAND_FAILURE;
    script_command_status status = SCRIPT_COMMAND_SUCCESS;
    while(s->file_depth > 0) {
        script_file *sfile = s->files[s->file_depth - 1];
        if(status == SCRIPT_COMMAND_SUCCESS) {
            status = sfile->interactive ? script_process_interactive(s, sfile) : script_process_file(s, sfile);
        }
        script_file_close(sfile);
        s->file_depth--;
        DEBUGMSG("Depth now %zu, status = %s", s->file_depth, script_command_status_to_string(status));
    }
    fflush(stderr);
    return status;
}
