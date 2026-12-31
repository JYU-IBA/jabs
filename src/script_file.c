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
#include <sys/stat.h>
#include "script_complete.h"

static script_session *completion_session;

typedef struct match_list {
    char **m; /* m[0] is for the common part (readline) */
    size_t n;
} match_list;

static void match_add(match_list *l, char *s) {
    l->m = realloc(l->m, (l->n + 3) * sizeof(char *));
    l->m[++l->n] = s;
    l->m[l->n + 1] = NULL;
}

static int is_dir(const char *path) {
    struct stat st;
    return stat(path, &st) == 0 && S_ISDIR(st.st_mode);
}

static char **completion_words; /* Matches as they are in the line from our start, for display */
static int completion_n_words;

static void completion_words_free(void) {
    for(int i = 0; i < completion_n_words; i++) {
        free(completion_words[i]);
    }
    free(completion_words);
    completion_words = NULL;
    completion_n_words = 0;
}

static void completion_display(char **matches, int n, int max_len) { /* Readline's word may start later than ours (after a quote) */
    (void)matches;
    (void)n;
    (void)max_len;
    int len = 0;
    for(int i = 0; i < completion_n_words; i++) {
        int l = (int)strlen(completion_words[i]);
        len = l > len ? l : len;
    }
    char **list = calloc((size_t)completion_n_words + 2, sizeof(char *));
    list[0] = (char *)"";
    for(int i = 0; i < completion_n_words; i++) {
        list[i + 1] = completion_words[i];
    }
    rl_display_match_list(list, completion_n_words, len);
    free(list);
    rl_forced_update_display();
}

static char **completion_attempt(const char *text, int start, int end) {
    rl_attempted_completion_over = 1; /* No default (file name) completion */
    rl_completion_append_character = '\0';
#if RL_READLINE_VERSION >= 0x0500 /* Not libedit */
    rl_completion_suppress_quote = 1;
#endif
    script_completion *c = script_complete(completion_session, rl_line_buffer, (size_t)rl_end, (size_t)end);
    if(!c) {
        return NULL;
    }
    size_t ours = c->start;
    size_t head = (size_t)start < ours ? ours - (size_t)start : 0; /* Readline's word starts before ours */
    size_t skip = (size_t)start > ours ? (size_t)start - ours : 0;
    match_list l = {.m = NULL, .n = 0};
    for(size_t i = 0; i < c->n; i++) {
        if(strlen(c->words[i]) < skip) {
            continue;
        }
        char *w = malloc(head + strlen(c->words[i] + skip) + 2);
        memcpy(w, rl_line_buffer + start, head);
        strcpy(w + head, c->words[i] + skip);
        match_add(&l, w);
    }
    size_t n_words = l.n;
    int quoted = (start > 0 && (rl_line_buffer[start - 1] == '"' || rl_line_buffer[start - 1] == '\''));
    char quote = quoted ? rl_line_buffer[start - 1] : '"';
    if(c->files) { /* File names are always quoted */
        char *f;
        for(int state = 0; (f = rl_filename_completion_function(text, state)); state++) {
            int dir = is_dir(f);
            char *w;
            int ok = asprintf(&w, "%s%s%s", quoted ? "" : (char[]) {quote, '\0'}, f, dir ? "/" : "") >= 0;
            free(f);
            if(ok) {
                match_add(&l, w);
            }
        }
    }
    completion_words_free();
    completion_words = calloc(l.n + 1, sizeof(char *));
    for(size_t i = 1; i <= l.n; i++) { /* Undo head and skip */
        const char *w = l.m[i];
        char *d = malloc(skip + strlen(w) + 1);
        memcpy(d, rl_line_buffer + ours, skip);
        strcpy(d + skip, strlen(w) >= head ? w + head : w);
        completion_words[completion_n_words++] = d;
    }
    script_completion_free(c);
    if(l.n == 0) {
        free(l.m);
        return NULL;
    }
    if(l.n == 1) {
        const char *w = l.m[1];
        size_t len = strlen(w);
        if(n_words == 1) {
            if(len && w[len - 1] != '.' && w[len - 1] != '[') { /* E.g. "sim." is not complete */
                strcat(l.m[1], " ");
            }
        } else if(len && w[len - 1] != '/') {
            l.m[1] = realloc(l.m[1], len + 3);
            l.m[1][len] = quote;
            l.m[1][len + 1] = ' ';
            l.m[1][len + 2] = '\0';
        }
        l.m[0] = l.m[1];
        l.m[1] = NULL;
        return l.m;
    }
    size_t common = strlen(l.m[1]);
    for(size_t i = 2; i <= l.n; i++) {
        size_t k = 0;
        while(k < common && l.m[i][k] == l.m[1][k]) {
            k++;
        }
        common = k;
    }
    if(common < strlen(text)) { /* E.g. words and quoted file names */
        l.m[0] = strdup(text);
    } else {
        l.m[0] = malloc(common + 1);
        memcpy(l.m[0], l.m[1], common);
        l.m[0][common] = '\0';
    }
    return l.m;
}

void script_file_set_completion(script_session *s) {
    completion_session = s;
    if(!s) {
        completion_words_free();
    }
    rl_attempted_completion_function = s ? completion_attempt : NULL;
    rl_completer_word_break_characters = " \t\n;{}()[]=*+<>!&|,?:";
    rl_completer_quote_characters = "\"'";
#if RL_READLINE_VERSION >= 0x0500
    rl_completion_display_matches_hook = s ? completion_display : NULL;
#else
    rl_completion_display_matches_hook = s ? (VFunction *)completion_display : NULL;
#endif
}
#else
void script_file_set_completion(script_session *s) {
    (void)s;
}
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
