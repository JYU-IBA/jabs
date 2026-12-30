/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#include <string.h>
#include <assert.h>
#include <gsl/gsl_minmax.h>
#include "jabs_debug.h"
#include "generic.h"
#include "table.h"
#include "spectrum.h"
#include "message.h"
#include "histogram.h"
#include "win_compat.h"

result_spectra *result_spectra_alloc(size_t n) {
    result_spectra *spectra = malloc(sizeof(result_spectra));
    spectra->n_spectra = n;
    spectra->s = calloc(n, sizeof(result_spectrum));
    return spectra;
}

void result_spectra_free(result_spectra *spectra) {
    if(!spectra) {
        return;
    }
    for(size_t i = 0; i < spectra->n_spectra; i++) {
        result_spectrum *s = &spectra->s[i];
        if(!s) {
            continue;
        }
        jabs_histogram_free(s->histo);
        free(s->name);
    }
    free(spectra->s);
    spectra->s = NULL;
    spectra->n_spectra = 0;
}

int result_spectra_copy(result_spectra *dest, const result_spectra *src) {
    dest->n_spectra = src->n_spectra;
    dest->s = calloc(dest->n_spectra, sizeof(result_spectrum));
    for(size_t i = 0; i < src->n_spectra; i++) {
        result_spectrum_copy(&dest->s[i], &src->s[i]);
    }
    return EXIT_SUCCESS;
}

int result_spectrum_copy(result_spectrum *dest, const result_spectrum *src) {
    result_spectrum_set(dest, src->histo, src->name, src->target_isotope, src->type);
    dest->ds = src->ds;
    return EXIT_SUCCESS;
}

int result_spectrum_set(result_spectrum *dest, const jabs_histogram *h, const char *name, const jibal_isotope *target_isotope, const reaction_type type) {
    dest->histo = h ? jabs_histogram_clone(h) : NULL;
    dest->name = name ? strdup(name) : NULL;
    dest->target_isotope = target_isotope;
    dest->type = type;
    dest->ds = FALSE;
    return EXIT_SUCCESS;
}

size_t result_spectra_n_ch(const result_spectra *spectra) {
    size_t n_ch = 0;
    for(size_t i = 0; i < spectra->n_spectra; i++) {
        if(!spectra->s[i].histo) {
            continue;
        }
        n_ch = GSL_MAX(n_ch, spectra->s[i].histo->n);
    }
    return n_ch;
}

jabs_histogram *result_spectrum_histo(const result_spectra *spectra, size_t i_spectrum) {
    if(i_spectrum < spectra->n_spectra) {
        return spectra->s[i_spectrum].histo;
    }
    return NULL;
}
jabs_histogram *result_spectra_reaction_histo(const result_spectra *spectra, size_t i_reaction) {
    return result_spectrum_histo(spectra, RESULT_SPECTRA_N_FIXED + i_reaction);
}

jabs_histogram *result_spectra_simulated_histo(const result_spectra *spectra) {
    return result_spectrum_histo(spectra, RESULT_SPECTRA_SIMULATED);
}

jabs_histogram *result_spectra_experimental_histo(const result_spectra *spectra) {
    return result_spectrum_histo(spectra, RESULT_SPECTRA_EXPERIMENTAL);
}

jabs_histogram *result_spectra_uncertainty_histo_negative(const result_spectra *spectra) {
    return result_spectrum_histo(spectra, RESULT_SPECTRA_UNCERTAINTY_NEGATIVE);
}

jabs_histogram *result_spectra_uncertainty_histo_positive(const result_spectra *spectra) {
    return result_spectrum_histo(spectra, RESULT_SPECTRA_UNCERTAINTY_POSITIVE);
}

jabs_histogram *spectrum_read(const char *filename, size_t skip, size_t channels_max, size_t column, size_t compress) { /* Column 0 is channel (or line number - 1 if column is 0). CSV: first line is a header. */
    char *line = NULL;
    size_t line_size = 0;
    FILE *in = fopen_file_or_stream(filename, "r");
    int error = FALSE;
    if(!in)
        return NULL;
    jabs_table_format format = jabs_table_format_from_filename(filename, JABS_TABLE_FORMAT_TEXT);
    if(format == JABS_TABLE_FORMAT_CSV && skip == 0) {
        skip = 1; /* Header */
    }
    const char *name = filename ? filename : "(standard input)";
    jabs_histogram *h = jabs_histogram_alloc(channels_max);
    jabs_histogram_reset(h);
    h->n = 0; /* We will calculate the real number of channels based on input. */
    size_t lineno = 0;
    DEBUGMSG("Reading experimental spectrum from file %s. Detector column is %zu and it can have up to %zu channels.", filename, column, channels_max);
    while(!error && getline(&line, &line_size, in) > 0) {
        lineno++;
        if(skip) {
            skip--;
            continue;
        }
        if(jabs_line_is_comment(line)) {
            continue;
        }
        char **cells;
        int n = jabs_table_split(line, format, &cells);
        if(n < 0) {
            jabs_message(MSG_ERROR, "%s:%zu: unterminated quote.\n", name, lineno);
            error = TRUE;
            break;
        }
        if(n == 0) { /* Empty line */
            free(cells);
            continue;
        }
        size_t ch;
        char *end;
        if(column >= (size_t)n) {
            jabs_message(MSG_ERROR, "%s:%zu: not enough columns in spectrum, expected %zu, got %i.\n", name, lineno, column + 1, n);
            error = TRUE;
        } else if(column == 0) {
            ch = lineno - 1;
        } else {
            ch = strtoul(cells[0], &end, 10);
            if(*end != '\0' || end == cells[0]) {
                jabs_message(MSG_ERROR, "%s:%zu: \"%s\" is not a channel number (unsigned integer).\n", name, lineno, cells[0]);
                error = TRUE;
            }
        }
        if(!error && ch >= channels_max) {
            jabs_message(MSG_ERROR, "%s:%zu: channel %zu is too large (max %zu channels).\n", name, lineno, ch, channels_max);
            error = TRUE;
        }
        if(!error) {
            ch /= compress;
            double y = strtod(cells[column], &end);
            if(*end != '\0' || end == cells[column]) {
                jabs_message(MSG_ERROR, "%s:%zu: \"%s\" in column %zu is not a number.\n", name, lineno, cells[column], column);
                error = TRUE;
            } else {
                h->bin[ch] += y;
                if(ch > h->n)
                    h->n = ch;
            }
        }
        jabs_table_cells_free(cells, n);
    }
    if(h->n == 0 || error) {
        jabs_message(MSG_ERROR, "Spectrum could not be read from file \"%s\". Read %zu lines before stopping.\n", name, lineno);
        jabs_histogram_free(h);
        h = NULL;
    } else {
        h->n++;
        DEBUGMSG("Read %zu lines from \"%s\", probably %zu channels. Allocation of %zu channels.", lineno, filename, h->n, channels_max);
    }
    free(line);
    fclose_file_or_stream(in);
    return h;
}

jabs_histogram *spectrum_read_detector(const char *filename, const detector *det) {
    if(!det)
        return NULL;
    return spectrum_read(filename, 0, det->channels, det->column, det->compress);
}
