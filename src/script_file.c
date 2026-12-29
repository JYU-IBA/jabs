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
#ifdef WIN32
#include <io.h>
#include "win_compat.h"
#else
#include <unistd.h>
#endif
#include "jabs_debug.h"
#include "script_command.h"
#include "script_file.h"
#include "generic.h"

#ifdef _READLINE
#include <readline/readline.h>
#include <readline/history.h>
#endif

script_file *script_file_open(const char *filename) {
    script_file *sfile = malloc(sizeof(script_file));
    sfile->filename = strdup_non_null(filename);
    sfile->line_size = 0;
    sfile->lineno = 0;
    sfile->line = NULL;
    sfile->f = fopen_file_or_stream(filename, "r");
    if(sfile->f == stdin) {
        sfile->filename = strdup("(standard input)");
    }
    if(!sfile->f) {
        script_file_close(sfile);
        return NULL;
    }
    sfile->interactive = (sfile->f == stdin && isatty(fileno(stdin)));
    return sfile;
}

void script_file_close(script_file *sfile) {
    if(!sfile)
        return;
    if(sfile->f) {
        fclose_file_or_stream(sfile->f);
    }
    DEBUGMSG("Closed file %s", sfile->filename);
    free(sfile->filename);
    free(sfile->line);
    free(sfile);
}

ssize_t script_file_getline_no_rl(script_file *sfile, const char *prompt) {
    if(sfile->interactive) {
        fputs(prompt, stderr);
    }
    ssize_t n = getline(&sfile->line, &sfile->line_size, sfile->f);
    if(n <= 0) {
        return n;
    }
    sfile->lineno++;
    jabs_strip_newline(sfile->line);
    return n;
}

ssize_t script_file_getline(script_file *sfile, const char *prompt) {
#ifdef _READLINE
    if(!sfile->interactive) {
       return script_file_getline_no_rl(sfile, prompt);
    }
    rl_completer_quote_characters = "\"";
    char *line = readline(prompt);
    if(!line) {
        free(sfile->line);
        sfile->line = NULL;
        sfile->line_size = 0;
        return -1;
    }
    sfile->lineno++;
    if(*line) {
        add_history(line);
    }
    free(sfile->line);
    sfile->line = line;
    sfile->line_size = strlen(line) + 1;
    return (ssize_t)sfile->line_size; /* Includes (virtual) newline, so that empty lines are not EOF */
#else
    return script_file_getline_no_rl(sfile, prompt);
#endif
}

char *script_file_read_all(script_file *sfile, size_t *len) {
    size_t size = 4096, n = 0;
    char *buf = malloc(size);
    if(!buf) {
        return NULL;
    }
    while(1) {
        size_t r = fread(buf + n, 1, size - n - 1, sfile->f);
        n += r;
        if(r == 0) {
            break;
        }
        if(n + 1 >= size) {
            size *= 2;
            char *b = realloc(buf, size);
            if(!b) {
                free(buf);
                return NULL;
            }
            buf = b;
        }
    }
    if(ferror(sfile->f)) {
        free(buf);
        return NULL;
    }
    buf[n] = '\0';
    if(len) {
        *len = n;
    }
    return buf;
}
