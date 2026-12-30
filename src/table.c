/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#define _GNU_SOURCE /* vasprintf() */
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#ifdef WIN32
#include "win_compat.h"
#endif
#include "table.h"

#define TABLE_SEPARATOR " | "

typedef struct {
    char *header;
    char *unit;
    jabs_table_align align;
    int width; /* Minimum, or fixed after jabs_table_print_header() */
} table_column;

typedef struct {
    char **cells;
    size_t n;
    int span; /* Last cell fills rest of the row */
} table_row;

struct jabs_table {
    int flags;
    jabs_table_format format;
    table_column *cols;
    size_t n_cols;
    table_row *rows;
    size_t n_rows;
};

jabs_table *jabs_table_new(int flags) {
    jabs_table *t = calloc(1, sizeof(jabs_table));
    if(t) {
        t->flags = flags;
    }
    return t;
}

static void table_rows_free(jabs_table *t) {
    for(size_t i = 0; i < t->n_rows; i++) {
        for(size_t j = 0; j < t->rows[i].n; j++) {
            free(t->rows[i].cells[j]);
        }
        free(t->rows[i].cells);
    }
    free(t->rows);
    t->rows = NULL;
    t->n_rows = 0;
}

jabs_table_format jabs_table_format_from_filename(const char *filename, jabs_table_format text_format) {
    size_t l = filename ? strlen(filename) : 0;
    if(l > 4 && strcmp(filename + l - 4, ".csv") == 0) {
        return JABS_TABLE_FORMAT_CSV;
    }
    if(l > 4 && strcmp(filename + l - 4, ".tsv") == 0) {
        return JABS_TABLE_FORMAT_TSV;
    }
    return text_format == JABS_TABLE_FORMAT_PLAIN ? JABS_TABLE_FORMAT_PLAIN : JABS_TABLE_FORMAT_TEXT;
}

void jabs_table_set_format(jabs_table *t, jabs_table_format format) {
    if(t) {
        t->format = format;
    }
}

void jabs_table_free(jabs_table *t) {
    if(!t) {
        return;
    }
    table_rows_free(t);
    for(size_t i = 0; i < t->n_cols; i++) {
        free(t->cols[i].header);
        free(t->cols[i].unit);
    }
    free(t->cols);
    free(t);
}

void jabs_table_column(jabs_table *t, const char *header, const char *unit, jabs_table_align align) {
    if(!t) {
        return;
    }
    table_column *cols = realloc(t->cols, (t->n_cols + 1) * sizeof(table_column));
    if(!cols) {
        return;
    }
    t->cols = cols;
    t->cols[t->n_cols] = (table_column) {.header = header ? strdup(header) : NULL, .unit = unit ? strdup(unit) : NULL, .align = align, .width = 0};
    t->n_cols++;
}

void jabs_table_column_width(jabs_table *t, int width) {
    if(t && t->n_cols) {
        t->cols[t->n_cols - 1].width = width;
    }
}

static table_row *table_row_for_cell(jabs_table *t) { /* Last row, or a new one if it is full */
    if(t->n_rows == 0 || t->rows[t->n_rows - 1].span || t->rows[t->n_rows - 1].n >= t->n_cols) {
        table_row *rows = realloc(t->rows, (t->n_rows + 1) * sizeof(table_row));
        if(!rows) {
            return NULL;
        }
        t->rows = rows;
        t->rows[t->n_rows] = (table_row) {.cells = calloc(t->n_cols ? t->n_cols : 1, sizeof(char *)), .n = 0, .span = 0};
        if(!t->rows[t->n_rows].cells) {
            return NULL;
        }
        t->n_rows++;
    }
    return &t->rows[t->n_rows - 1];
}

static void table_cell_add(jabs_table *t, int span, const char *format, va_list ap) {
    if(!t || t->n_cols == 0) {
        return;
    }
    table_row *row = table_row_for_cell(t);
    if(!row) {
        return;
    }
    char *s = NULL;
    if(vasprintf(&s, format, ap) < 0) {
        s = NULL;
    }
    row->cells[row->n++] = s ? s : strdup("");
    row->span = span;
}

void jabs_table_cell(jabs_table *t, const char *format, ...) {
    va_list ap;
    va_start(ap, format);
    table_cell_add(t, 0, format, ap);
    va_end(ap);
}

void jabs_table_cell_span(jabs_table *t, const char *format, ...) {
    va_list ap;
    va_start(ap, format);
    table_cell_add(t, 1, format, ap);
    va_end(ap);
}

static int text_width(const char *s) { /* Characters, not bytes, of UTF-8 */
    int w = 0;
    for(; s && *s; s++) {
        if(((unsigned char)*s & 0xC0) != 0x80) {
            w++;
        }
    }
    return w;
}

static int cell_needs_quotes(const jabs_table *t, const char *s) {
    switch(t->format) {
        case JABS_TABLE_FORMAT_CSV:
            return strpbrk(s, ",\"\n") != NULL || *s == ' ' || (*s && s[strlen(s) - 1] == ' ');
        case JABS_TABLE_FORMAT_TSV:
            return 0;
        case JABS_TABLE_FORMAT_TEXT:
        case JABS_TABLE_FORMAT_PLAIN:
        default:
            return (t->flags & JABS_TABLE_QUOTE) && (*s == '\0' || strpbrk(s, " \t|\"#") != NULL);
    }
}

static char *cell_text(const jabs_table *t, const char *s) { /* Quoted if needed */
    if(!cell_needs_quotes(t, s)) {
        char *out = strdup(s);
        if(out && t->format == JABS_TABLE_FORMAT_TSV) {
            for(char *c = out; *c; c++) {
                if(*c == '\t' || *c == '\n') {
                    *c = ' ';
                }
            }
        }
        return out;
    }
    size_t n_quotes = 0;
    for(const char *c = s; *c; c++) {
        n_quotes += (*c == '"');
    }
    char *out = malloc(strlen(s) + n_quotes + 3);
    if(!out) {
        return NULL;
    }
    char *o = out;
    *o++ = '"';
    for(const char *c = s; *c; c++) {
        if(*c == '"') {
            *o++ = '"';
        }
        *o++ = *c;
    }
    *o++ = '"';
    *o = '\0';
    return out;
}

static void table_widths(jabs_table *t, int *widths, int include_rows) {
    for(size_t j = 0; j < t->n_cols; j++) {
        widths[j] = t->cols[j].width;
        if(t->cols[j].header) {
            char *h = cell_text(t, t->cols[j].header);
            if(h && text_width(h) > widths[j]) {
                widths[j] = text_width(h);
            }
            free(h);
        }
        if(t->cols[j].unit && text_width(t->cols[j].unit) > widths[j]) {
            widths[j] = text_width(t->cols[j].unit);
        }
    }
    if(!include_rows) {
        return;
    }
    for(size_t i = 0; i < t->n_rows; i++) {
        const table_row *row = &t->rows[i];
        for(size_t j = 0; j < row->n; j++) {
            if(row->span && j == row->n - 1) {
                continue;
            }
            char *c = cell_text(t, row->cells[j]);
            if(c && text_width(c) > widths[j]) {
                widths[j] = text_width(c);
            }
            free(c);
        }
    }
}

static void line_append(char **line, size_t *len, const char *s, int pad_left, int pad_right) {
    size_t n = strlen(s);
    char *l = realloc(*line, *len + n + (size_t)pad_left + (size_t)pad_right + 1);
    if(!l) {
        return;
    }
    *line = l;
    memset(l + *len, ' ', (size_t)pad_left);
    *len += (size_t)pad_left;
    memcpy(l + *len, s, n);
    *len += n;
    memset(l + *len, ' ', (size_t)pad_right);
    *len += (size_t)pad_right;
    l[*len] = '\0';
}

static void line_print(char *line, size_t len, int trim, jabs_msg_level level, FILE *f) {
    while(trim && len && line[len - 1] == ' ') {
        len--;
    }
    line[len] = '\0';
    if(f) {
        jabs_message_printf(level, f, "%s\n", line);
    } else {
        jabs_message(level, "%s\n", line);
    }
}

static void table_line_print(const jabs_table *t, const int *widths, char * const *cells, size_t n, int span, int quote, jabs_msg_level level, FILE *f) {
    char *line = NULL;
    size_t len = 0;
    const int text = (t->format == JABS_TABLE_FORMAT_TEXT || t->format == JABS_TABLE_FORMAT_PLAIN);
    line_append(&line, &len, "", 0, 0);
    for(size_t j = 0; j < n && j < t->n_cols; j++) {
        if(j) {
            line_append(&line, &len, text ? (t->format == JABS_TABLE_FORMAT_PLAIN ? "  " : TABLE_SEPARATOR) : (t->format == JABS_TABLE_FORMAT_CSV ? "," : "\t"), 0, 0);
        }
        if(!text) {
            char *c = cell_text(t, cells[j] ? cells[j] : "");
            if(c) {
                line_append(&line, &len, c, 0, 0);
            }
            free(c);
            continue;
        }
        const char *s = cells[j] ? cells[j] : "";
        char *c = quote ? cell_text(t, s) : strdup(s);
        if(!c) {
            continue;
        }
        int pad = widths[j] - text_width(c);
        if(pad < 0 || (span && j == n - 1)) {
            pad = 0;
        }
        if(t->cols[j].align == JABS_ALIGN_LEFT) {
            line_append(&line, &len, c, 0, pad);
        } else {
            line_append(&line, &len, c, pad, 0);
        }
        free(c);
    }
    if(line) {
        line_print(line, len, text, level, f);
    }
    free(line);
}

static void table_header_print(const jabs_table *t, const int *widths, jabs_msg_level level, FILE *f) {
    int has_header = 0, has_unit = 0;
    char **headers = calloc(t->n_cols ? t->n_cols : 1, sizeof(char *));
    char **units = calloc(t->n_cols ? t->n_cols : 1, sizeof(char *));
    if(!headers || !units) {
        free(headers);
        free(units);
        return;
    }
    char **combined = NULL; /* CSV and TSV: "header (unit)" */
    for(size_t j = 0; j < t->n_cols; j++) {
        headers[j] = t->cols[j].header;
        units[j] = t->cols[j].unit;
        has_header |= (headers[j] != NULL);
        has_unit |= (units[j] != NULL);
    }
    if(t->format == JABS_TABLE_FORMAT_CSV || t->format == JABS_TABLE_FORMAT_TSV) {
        combined = calloc(t->n_cols ? t->n_cols : 1, sizeof(char *));
        for(size_t j = 0; combined && j < t->n_cols; j++) {
            if(units[j] && asprintf(&combined[j], "%s (%s)", headers[j] ? headers[j] : "", units[j]) < 0) {
                combined[j] = NULL;
            }
            if(!combined[j]) {
                combined[j] = strdup(headers[j] ? headers[j] : "");
            }
        }
        if(combined && (has_header || has_unit)) {
            table_line_print(t, widths, combined, t->n_cols, 0, 1, level, f);
        }
        for(size_t j = 0; combined && j < t->n_cols; j++) {
            free(combined[j]);
        }
        free(combined);
        has_header = has_unit = 0;
    }
    if(has_header) {
        table_line_print(t, widths, headers, t->n_cols, 0, 1, level, f);
    }
    if(has_unit) {
        table_line_print(t, widths, units, t->n_cols, 0, 0, level, f);
    }
    free(headers);
    free(units);
}

void jabs_table_print(jabs_table *t, jabs_msg_level level, FILE *f) {
    if(!t || !t->n_cols) {
        return;
    }
    int *widths = calloc(t->n_cols, sizeof(int));
    if(!widths) {
        return;
    }
    table_widths(t, widths, 1);
    table_header_print(t, widths, level, f);
    for(size_t i = 0; i < t->n_rows; i++) {
        table_line_print(t, widths, t->rows[i].cells, t->rows[i].n, t->rows[i].span, 1, level, f);
    }
    free(widths);
}

void jabs_table_print_header(jabs_table *t, jabs_msg_level level, FILE *f) {
    if(!t || !t->n_cols) {
        return;
    }
    int *widths = calloc(t->n_cols, sizeof(int));
    if(!widths) {
        return;
    }
    table_widths(t, widths, 0);
    for(size_t j = 0; j < t->n_cols; j++) {
        t->cols[j].width = widths[j];
    }
    table_header_print(t, widths, level, f);
    free(widths);
}

void jabs_table_print_rows(jabs_table *t, jabs_msg_level level, FILE *f) {
    if(!t || !t->n_cols) {
        return;
    }
    int *widths = calloc(t->n_cols, sizeof(int));
    if(!widths) {
        return;
    }
    for(size_t j = 0; j < t->n_cols; j++) {
        widths[j] = t->cols[j].width;
    }
    for(size_t i = 0; i < t->n_rows; i++) {
        table_line_print(t, widths, t->rows[i].cells, t->rows[i].n, t->rows[i].span, 1, level, f);
    }
    free(widths);
    table_rows_free(t); /* Printed rows are not needed */
}

static int cells_append(char ***cells, int *n, char *cell) {
    char **c = realloc(*cells, (size_t)(*n + 1) * sizeof(char *));
    if(!cell || !c) {
        free(cell);
        if(c) {
            *cells = c;
        }
        return -1;
    }
    *cells = c;
    (*cells)[(*n)++] = cell;
    return 0;
}

static char *cell_quoted(const char **sp) { /* *sp points after the opening quote, moved after the closing quote. NULL if unterminated. */
    const char *s = *sp;
    char *cell = malloc(strlen(s) + 1);
    if(!cell) {
        return NULL;
    }
    size_t len = 0;
    while(1) {
        if(*s == '\0' || *s == '\n' || *s == '\r') {
            free(cell);
            return NULL;
        }
        if(*s == '"') {
            if(s[1] == '"') {
                cell[len++] = '"';
                s += 2;
                continue;
            }
            s++;
            break;
        }
        cell[len++] = *s++;
    }
    cell[len] = '\0';
    *sp = s;
    return cell;
}

static char *cell_copy(const char *s, size_t len) {
    while(len && (s[len - 1] == '\r' || s[len - 1] == '\n')) {
        len--;
    }
    char *cell = malloc(len + 1);
    if(cell) {
        memcpy(cell, s, len);
        cell[len] = '\0';
    }
    return cell;
}

static int table_split_text(const char *s, char ***cells, int *n) {
    while(*s) {
        while(*s == ' ' || *s == '\t' || *s == '|' || *s == '\r' || *s == '\n') {
            s++;
        }
        if(*s == '\0' || *s == '#') {
            break;
        }
        char *cell;
        if(*s == '"') {
            s++;
            cell = cell_quoted(&s);
            if(!cell) {
                return -1;
            }
        } else {
            size_t len = strcspn(s, " \t|\r\n");
            cell = cell_copy(s, len);
            s += len;
        }
        if(cells_append(cells, n, cell)) {
            return -1;
        }
    }
    return 0;
}

static int table_split_csv(const char *s, char ***cells, int *n) {
    if(s[strspn(s, " \r\n")] == '\0') { /* Empty line, no cells */
        return 0;
    }
    while(1) {
        while(*s == ' ') {
            s++;
        }
        char *cell;
        if(*s == '"') {
            s++;
            cell = cell_quoted(&s);
            if(!cell) {
                return -1;
            }
            while(*s == ' ') {
                s++;
            }
            if(*s && *s != ',' && *s != '\r' && *s != '\n') { /* Garbage after closing quote */
                free(cell);
                return -1;
            }
        } else {
            size_t len = strcspn(s, ",\r\n");
            while(len && s[len - 1] == ' ') {
                len--;
            }
            cell = cell_copy(s, len);
            s += strcspn(s, ",\r\n");
        }
        if(cells_append(cells, n, cell)) {
            return -1;
        }
        if(*s != ',') {
            break;
        }
        s++;
    }
    return 0;
}

static int table_split_tsv(const char *s, char ***cells, int *n) {
    if(s[strspn(s, "\r\n")] == '\0') {
        return 0;
    }
    while(1) {
        size_t len = strcspn(s, "\t\r\n");
        if(cells_append(cells, n, cell_copy(s, len))) {
            return -1;
        }
        s += len;
        if(*s != '\t') {
            break;
        }
        s++;
    }
    return 0;
}

int jabs_table_split(const char *line, jabs_table_format format, char ***cells_out) {
    char **cells = NULL;
    int n = 0;
    int ret;
    *cells_out = NULL;
    if(!line) {
        return 0;
    }
    switch(format) {
        case JABS_TABLE_FORMAT_CSV:
            ret = table_split_csv(line, &cells, &n);
            break;
        case JABS_TABLE_FORMAT_TSV:
            ret = table_split_tsv(line, &cells, &n);
            break;
        case JABS_TABLE_FORMAT_TEXT:
        case JABS_TABLE_FORMAT_PLAIN:
        default:
            ret = table_split_text(line, &cells, &n);
            break;
    }
    if(ret) {
        jabs_table_cells_free(cells, n);
        return -1;
    }
    *cells_out = cells;
    return n;
}

void jabs_table_cells_free(char **cells, int n) {
    for(int i = 0; i < n; i++) {
        free(cells[i]);
    }
    free(cells);
}
