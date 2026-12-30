/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */
#ifndef JABS_TABLE_H
#define JABS_TABLE_H
#include <stdio.h>
#include "message.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Columns are separated by " | ". Column widths come from contents (and headers), unless rows are printed as they come. */
typedef struct jabs_table jabs_table;

typedef enum {
    JABS_TABLE_QUOTE = 1 /* Cells with spaces, '|', '"' or '#' and empty cells are quoted, so that jabs_table_split() reads them back */
} jabs_table_flags;

typedef enum {
    JABS_TABLE_FORMAT_TEXT = 0, /* Aligned columns separated by " | " */
    JABS_TABLE_FORMAT_CSV = 1, /* Comma separated, quotes ("" is a quote inside quotes) */
    JABS_TABLE_FORMAT_TSV = 2, /* Tab separated */
    JABS_TABLE_FORMAT_PLAIN = 3 /* Aligned columns separated by spaces */
} jabs_table_format;

typedef enum {
    JABS_ALIGN_RIGHT = 0,
    JABS_ALIGN_LEFT = 1
} jabs_table_align;

jabs_table *jabs_table_new(int flags);
jabs_table_format jabs_table_format_from_filename(const char *filename, jabs_table_format text_format); /* .csv, .tsv, otherwise text_format (text or plain). filename can be NULL. */
void jabs_table_set_format(jabs_table *t, jabs_table_format format); /* Default is text. CSV and TSV have units in headers, e.g. "energy (keV)". */
void jabs_table_free(jabs_table *t);
void jabs_table_column(jabs_table *t, const char *header, const char *unit, jabs_table_align align); /* header and unit can be NULL. Header row (unit row) is printed if any column has one. */
void jabs_table_column_width(jabs_table *t, int width); /* Minimum width of the last added column */
void jabs_table_cell(jabs_table *t, const char *format, ...) __attribute__((format(printf, 2, 3))); /* Next cell, rows are filled in column order */
void jabs_table_cell_span(jabs_table *t, const char *format, ...) __attribute__((format(printf, 2, 3))); /* Cell that fills the rest of the row */
void jabs_table_print(jabs_table *t, jabs_msg_level level, FILE *f); /* Whole table. f NULL: messages. */
void jabs_table_print_header(jabs_table *t, jabs_msg_level level, FILE *f); /* For printing rows as they come: fixes column widths (minimum widths and headers) */
void jabs_table_print_rows(jabs_table *t, jabs_msg_level level, FILE *f); /* Rows added since last call, after jabs_table_print_header() */

/* Splits a row to cells. Text and plain: cells are separated by whitespace or '|', quotes ("" is a quote inside quotes) are removed and '#' outside quotes starts a comment.
 * CSV: comma separated, quotes as in text, spaces around cells are ignored. TSV: tab separated. Empty cells count in CSV and TSV.
 * Returns the number of cells, cells must be freed with jabs_table_cells_free(). Returns -1 on error (unterminated quote). */
int jabs_table_split(const char *line, jabs_table_format format, char ***cells);
void jabs_table_cells_free(char **cells, int n);

#ifdef __cplusplus
}
#endif
#endif // JABS_TABLE_H
