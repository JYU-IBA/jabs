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
#include <assert.h>
#include <string.h>
#include "jabs_debug.h"
#include "defaults.h"
#include "generic.h"
#include "sample.h"
#include "message.h"
#include "win_compat.h"
#include <jibal_generic.h>
#include "generic.h"


depth depth_seek(const sample *sample, double x) {
    depth depth;
    for(size_t i = 0; i < sample->n_ranges - 1; i++) {
        if(x < sample->ranges[i + 1].x) {
            depth.x = x;
            depth.i = i;
            return depth;
        }
    }
    depth.i = sample->n_ranges-1;
    depth.x = sample->ranges[sample->n_ranges-1].x;
    return depth;
}

extern inline double depth_diff(depth a, depth b);
extern inline double *sample_conc_bin(const sample *s, size_t i_range, size_t i_isotope);
extern inline double *sample_model_conc_bin(const sample_model *sm, size_t i_range, size_t i_material);
extern inline double get_conc(const sample *s, depth depth, size_t i_isotope);

double get_conc_interpolate(const sample *s, const depth depth, size_t i_isotope) {
    assert(i_isotope < s->n_isotopes);
    size_t i_range = depth.i;
    assert(i_range < s->n_ranges-1);
#ifdef RANGE_PEDANTIC
    assert(x >= s->ranges[i_range].x);
    assert(x <= s->ranges[i_range+1].x);
#endif
    size_t i = i_range * s->n_isotopes + i_isotope;
    if(s->ranges[i_range+1].x - s->ranges[i_range].x == 0) /* Zero width. Return value of left side. */
        return s->cbins[i];
    const double x = depth.x;
    return s->cbins[i] + ((s->cbins[i+s->n_isotopes] - s->cbins[i])/(s->ranges[i_range+1].x - s->ranges[i_range].x)) * (x - s->ranges[i_range].x);
}

sample *sample_alloc(size_t n_isotopes, size_t n_ranges) {
    sample *s = malloc(sizeof(sample));
    if(!s)
        return NULL;
    s->no_conc_gradients = FALSE;
    s->n_ranges = n_ranges;
    s->n_isotopes = n_isotopes;
    s->isotopes = calloc(n_isotopes, sizeof(jibal_isotope *));
    s->cbins = calloc( n_ranges * n_isotopes, sizeof(double));
    s->ranges = calloc(n_ranges, sizeof(sample_range));
    return s;
}

sample_model *sample_model_alloc(size_t n_materials, size_t n_ranges) {
    sample_model *sm = malloc(sizeof(sample_model));
    if(!sm)
        return NULL;
    sm->type = SAMPLE_MODEL_NONE;
    sm->n_ranges = n_ranges;
    sm->n_materials = n_materials;
    sm->materials = calloc(n_materials, sizeof(jibal_material *));
    sm->cbins = calloc(n_ranges * n_materials, sizeof(double));
    sm->ranges = calloc(n_ranges, sizeof(sample_range));
    return sm;
}

int sample_model_sanity_check(const sample_model *sm) {
    if(!sm) {
        jabs_message(MSG_ERROR, "Sample model fails sanity check (null pointer).\n");
        return EXIT_FAILURE;
    }
    for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
        const jibal_material *mat = sm->materials[i_mat];
        double elemsum = 0.0;
        for(size_t i_elem = 0; i_elem < mat->n_elements; i_elem++) {
            const jibal_element *elem =&mat->elements[i_elem];
            elemsum += mat->concs[i_elem];
            double isotopesum = 0.0;
            for(size_t i_isotope = 0; i_isotope < elem->n_isotopes; i_isotope++) {
                isotopesum += elem->concs[i_isotope];
            }
            DEBUGMSG("Mat %zu elem %zu isotope sum %g", i_mat, i_elem, isotopesum);  /* isotopesum should be one (sum of concentrations of constituent isotopes) since element is normalized */
            double isotopesum_err = fabs(1.0 - isotopesum); /* Should be zero */
            if(isotopesum_err > 1e-3) {
                jabs_message(MSG_ERROR, "Sample model fails sanity check (isotopic abundances of \"%s\" don't sum to unity, but rather to %g). Try specifying an isotope (or a mixture of isotopes) rather than a natural element.\n", mat->name, isotopesum);
                return EXIT_FAILURE;
            }
        }
        DEBUGMSG("Mat %zu elemsum %g", i_mat, elemsum); /* elemsum should be one (sum of concentrations of constituent elements) since material is normalized */
    }

    for(size_t i = 0; i < sm->n_ranges; i++) {
        const sample_range *r = &sm->ranges[i];
        if(sm->type == SAMPLE_MODEL_LAYERED || sm->type == SAMPLE_MODEL_POINT_BY_POINT_CUMULATIVE) {
            if(r->x < 0.0) {
                jabs_message(MSG_ERROR, "Sample model fails sanity check (layer %zu thickness negative).\n", i + 1);
                return EXIT_FAILURE;
            }
        } else if(sm->type == SAMPLE_MODEL_POINT_BY_POINT) {
            if(i && r->x < sm->ranges[i-1].x) {
                jabs_message(MSG_ERROR, "Sample model fails sanity check (non-monotonous range %zu, %.12g tfu < %.12g tfu).\n", i + 1, r->x / C_TFU, sm->ranges[i-1].x / C_TFU);
                return EXIT_FAILURE;
            }
        }
        for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
            if(*(sample_model_conc_bin(sm, i, i_mat)) < 0.0) {
                jabs_message(MSG_ERROR, "Sample model fails sanity check (negative concentration of %s (%zu) in layer/range %zu).   \n", sm->materials[i_mat]->name, i_mat + 1, i + 1);
                return EXIT_FAILURE;
            }
        }
        if(r->rough.x < 0.0) {
            jabs_message(MSG_ERROR, "Sample model fails sanity check (negative roughness range at layer/range %zu).\n", i + 1);
            return EXIT_FAILURE;
        }
        if(r->bragg < 0.0 || r->stragg < 0.0 || r->yield < 0.0) {
            jabs_message(MSG_ERROR, "Sample model fails sanity check (negative ad-hoc correction parameter (bragg (%g), stragg (%g) or yield (%g)) at layer/range %zu).\n",
                         r->bragg, r->stragg, r->yield, i + 1);
#ifdef DEBUG
            sample_model_print("debug_sample.txt", sm, MSG_INFO);
#endif
            return EXIT_FAILURE;
        }
    }
    return EXIT_SUCCESS;
}

int sample_model_renormalize(sample_model *sm) {
#ifdef SAMPLE_MODEL_RENORM_MATERIALS
    /* This step should be unnecessary, unless materials are modified after they are created. */
    for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
        jibal_material_normalize(sm->materials[i_mat]);
    }
#endif
    for(size_t i = 0; i < sm->n_ranges; i++) {
        if(sm->type == SAMPLE_MODEL_LAYERED || sm->type == SAMPLE_MODEL_POINT_BY_POINT_CUMULATIVE) {
            if(sm->ranges[i].x < 0.0) {
                sm->ranges[i].x = 0.0;
            }
        } else if (sm->type == SAMPLE_MODEL_POINT_BY_POINT) {
            if(i && sm->ranges[i].x < sm->ranges[i-1].x) { /* Forces monotonicity */
                sm->ranges[i].x = sm->ranges[i - 1].x;
            }
        }
        double sum = 0.0;
        for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
            if(*(sample_model_conc_bin(sm, i, i_mat)) < 0.0) {
                *(sample_model_conc_bin(sm, i, i_mat)) = 0.0;
            }
            sum += *(sample_model_conc_bin(sm, i, i_mat));
        }
        if(sum == 0.0) {
            return EXIT_FAILURE;
            continue;
        }
        for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
            *(sample_model_conc_bin(sm, i, i_mat)) /= sum;
        }
    }
    return EXIT_SUCCESS;
}

void sample_renormalize(sample *sample) {
    if(!sample) {
        return;
    }
    for(size_t i = 0; i < sample->n_ranges; i++) {
        double sum = 0.0;
        for(size_t i_isotope = 0; i_isotope < sample->n_isotopes; i_isotope++) {
            if(*(sample_conc_bin(sample, i, i_isotope)) < 0.0)
                *(sample_conc_bin(sample, i, i_isotope)) = 0.0;
            sum += *(sample_conc_bin(sample, i, i_isotope));
        }
        if(sum == 0.0)
            continue;
        for(size_t i_isotope = 0; i_isotope < sample->n_isotopes; i_isotope++) {
            *(sample_conc_bin(sample, i, i_isotope)) /= sum;
        }
    }
}

sample_model *sample_model_split_elements(const sample_model *sm) {
    if(!sm)
        return NULL;
    sample_model *out = sample_model_alloc(sample_model_element_count(sm), sm->n_ranges);
    out->type = sm->type;
#ifdef DEBUG
    fprintf(stderr, "Splitting sample model with %zu ranges and %zu materials to one with %zu materials (=elements).\n", sm->n_ranges, sm->n_materials, out->n_materials);
#endif
    size_t i = 0; /* Material index in output */
    for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
        for(size_t i_elem = 0; i_elem < sm->materials[i_mat]->n_elements; i_elem++) {
            jibal_element *e = jibal_element_copy(&sm->materials[i_mat]->elements[i_elem], JIBAL_ALL_ISOTOPES);
            out->materials[i] = malloc(sizeof(jibal_material));
            jibal_material *mat = out->materials[i];
            mat->elements = malloc(sizeof(jibal_element));
            mat->elements[0] = *e;
            mat->name = strdup(e->name);
            mat->n_elements = 1;
            mat->concs = malloc(sizeof(double));
            mat->concs[0] = 1.0;
            for(size_t i_range = 0; i_range < sm->n_ranges; i_range++) {
                *sample_model_conc_bin(out, i_range, i) += *sample_model_conc_bin(sm, i_range, i_mat) * sm->materials[i_mat]->concs[i_elem];
            }
            free(e);
            i++;
        }
    }
    for(size_t i_range = 0; i_range < sm->n_ranges; i_range++) {
        sample_range_copy(&out->ranges[i_range], &sm->ranges[i_range]);
    }
    return out;
}

size_t sample_model_element_count(const sample_model *sm) {
    size_t n_elements = 0;
    for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
        n_elements += sm->materials[i_mat]->n_elements;
    }
    return n_elements;
}

sample_model *sample_model_to_point_by_point(const sample_model *sm) { /* Converts a layered model to a point-by-point, allocates space and doesn't share data with the original (deep copy) */
    sample_model *sm_out = NULL;
    if(sm->type == SAMPLE_MODEL_LAYERED) { /* From layer model, make two points from one layer with the same concentration, i.e. no concentration gradient */
        sm_out = sample_model_alloc(sm->n_materials, sm->n_ranges*2);
        for(size_t i = 0; i < sm->n_materials; i++) {
            sm_out->materials[i] = jibal_material_copy(sm->materials[i]);
        }
        for(size_t i = 0; i < sm->n_ranges; i++) {
            sm_out->ranges[2*i] = sm->ranges[i];
            sm_out->ranges[2*i+1] = sm->ranges[i];
            for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
                *(sample_model_conc_bin(sm_out, 2*i, i_mat)) = *(sample_model_conc_bin(sm, i, i_mat));
                *(sample_model_conc_bin(sm_out, 2*i+1, i_mat)) = *(sample_model_conc_bin(sm, i, i_mat));
            }
        }
        for(size_t i = 0; i < sm_out->n_ranges; i += 2) {
            if(i) {
                sm_out->ranges[i].x = sm_out->ranges[i - 1].x; /* In layer models, the first point has the same depth as the second point of previous layer */
            } else { /* i == 0 */
                sm_out->ranges[i].x = 0.0; /* Surface */
            }
            sm_out->ranges[i+1].x += sm_out->ranges[i].x; /* The second point is naturally deeper by thickness. This thickness accumulates => depth. */
            sm_out->ranges[i].rough.x = 0.0; /* First points are not rough, the second point carries this information (thickness variation) */
            sm_out->ranges[i].rough.model = ROUGHNESS_NONE;
            sm_out->ranges[i].rough.n = 0;
            sm_out->ranges[i].rough.file = NULL;
            sm_out->ranges[i+1].rough.file = roughness_file_copy(sm_out->ranges[i+1].rough.file); /* Deep copy of roughness file */
        }
        sm_out->type = SAMPLE_MODEL_LAYERED; /* Yes, this is odd. */
    }
    if(sm->type == SAMPLE_MODEL_POINT_BY_POINT_CUMULATIVE) { /* We have concentration gradient like in point-by-point profiles, but instead of depth we have thickness. We need to accumulate thickness to get depth in output. */
        sm_out = sample_model_clone(sm);
        for(size_t i = 0; i < sm_out->n_ranges; i++) {
            if(i) {
                sm_out->ranges[i].x += sm_out->ranges[i - 1].x;
            } else { /* i == 0 */
                sm_out->ranges[i].x = 0.0; /* Surface */
            }
        }
    }
    return sm_out;
}

sample *sample_from_sample_model(const sample_model *sm) { /* TODO: renormalize concentrations! */
    if(sample_model_sanity_check(sm)) {
        return NULL;
    }
    sample *s = malloc(sizeof(sample));
    sample_model *sm_copy = NULL;
    if(sm->type == SAMPLE_MODEL_LAYERED || sm->type == SAMPLE_MODEL_POINT_BY_POINT_CUMULATIVE) {
        sm_copy = sample_model_to_point_by_point(sm);
        if(!sm_copy) {
            free(s);
            return NULL;
        }
        sm = sm_copy;
        s->no_conc_gradients = (sm->type == SAMPLE_MODEL_LAYERED);
    } else {
        s->no_conc_gradients = FALSE;
    }
#ifdef DEBUG
    fprintf(stderr, "Point-by-point sample model for simulation:\n");
    sample_model_print(NULL, sm, MSG_INFO);
#endif
    size_t n_isotopes = 0;
    for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
        for(size_t i_elem = 0; i_elem < sm->materials[i_mat]->n_elements; i_elem++) {
            n_isotopes += sm->materials[i_mat]->elements[i_elem].n_isotopes;
#ifdef DEBUG
            fprintf(stderr, "Material %zu element %zu has %zu isotopes.\n", i_mat, i_elem, sm->materials[i_mat]->elements[i_elem].n_isotopes);
#endif
        }
    }
    size_t i = 0;
    const jibal_isotope **isotopes = calloc(n_isotopes, sizeof(jibal_isotope *));
    for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
        for(size_t i_elem = 0; i_elem < sm->materials[i_mat]->n_elements; i_elem++) {
            for(size_t i_isotope = 0; i_isotope < sm->materials[i_mat]->elements[i_elem].n_isotopes; i_isotope++) {
                assert(i < n_isotopes);
                isotopes[i] = sm->materials[i_mat]->elements[i_elem].isotopes[i_isotope];
                i++;
            }
        }
    }
    s->n_isotopes = n_isotopes;

    s->n_ranges = sm->n_ranges;
    s->isotopes = isotopes;
#ifdef DEBUG
    fprintf(stderr, "%zu isotopes before duplicates have been removed, they are:\n", s->n_isotopes);
    for(i = 0; i < s->n_isotopes; i++) {
        fprintf(stderr, "%zu: %s  (Z = %i, A = %i)\n", i, s->isotopes[i]->name, s->isotopes[i]->Z, s->isotopes[i]->A);
    }
#endif
    sample_sort_and_remove_duplicate_isotopes(s);
#ifdef DEBUG
    fprintf(stderr, "%zu isotopes remain after duplicates have been removed, they are:\n", s->n_isotopes);
    for(i = 0; i < s->n_isotopes; i++) {
        fprintf(stderr, "%zu: %s  (Z = %i, A = %i)\n", i, s->isotopes[i]->name, s->isotopes[i]->Z, s->isotopes[i]->A);
    }
#endif
    s->ranges = calloc(s->n_ranges, sizeof(sample_range));
    s->cbins = calloc(s->n_ranges * s->n_isotopes, sizeof(double));
    memcpy(s->ranges, sm->ranges, sizeof (sample_range) * sm->n_ranges);
    for(i = 0; i < sm->n_ranges; i++) {
        sample_range_copy(&s->ranges[i], &sm->ranges[i]);
    }

    for(i = 0; i < s->n_isotopes; i++) { /* Build table of isotopic concentrations by looping over all isotopes in all elements in all materials and ranges*/
        for(size_t i_mat = 0; i_mat < sm->n_materials; i_mat++) {
            for(size_t i_elem = 0; i_elem < sm->materials[i_mat]->n_elements; i_elem++) {
                for(size_t i_isotope = 0; i_isotope < sm->materials[i_mat]->elements[i_elem].n_isotopes; i_isotope++) {
                    if(s->isotopes[i] != sm->materials[i_mat]->elements[i_elem].isotopes[i_isotope])
                        continue;
                    for(size_t i_range = 0; i_range < sm->n_ranges; i_range++) {
                        *(sample_conc_bin(s, i_range, i)) += *(sample_model_conc_bin(sm, i_range, i_mat))  * sm->materials[i_mat]->elements[i_elem].concs[i_isotope] * sm->materials[i_mat]->concs[i_elem];
                    }
                }
            }
        }
    }

    for(size_t i_range = 0; i_range < s->n_ranges; i_range++) { /* Set defaults for roughness and copy thickness distribution */
        sample_range *r = &s->ranges[i_range]; /* Shallow copy in case of roughness file, handled below */
        if(r->rough.model == ROUGHNESS_GAMMA && r->rough.n == 0) { /* Zero is not valid number, but it means "auto" */
            /* TODO: implement variable number of spectra based on absolute and relative roughness. */
            r->rough.n = GAMMA_ROUGHNESS_STEPS;
#ifdef DEBUG
            fprintf(stderr, "Range %zu roughness is gamma, number of steps is automatic and set to %zu\n", i_range, r->rough.n);
#endif
        }
        roughness_reset_if_below_tolerance(&r->rough);
    }
    sample_model_free(sm_copy);
    sample_thickness_recalculate(s);
    sample_renormalize(s);
    return s;
}

int sample_model_print(const char *filename, const sample_model *sm, jabs_msg_level msg_level) {
    if(!sm) {
        return EXIT_FAILURE;
    }
    if(sm->type == SAMPLE_MODEL_NONE) {
        return 0;
    }
    FILE *f = fopen_file_or_stream(filename, "w");
    if(!f) {
        return EXIT_FAILURE;
    }
    size_t n_rl = sample_model_number_of_rough_ranges(sm);
    size_t n_braggstragg = sample_model_number_of_ranges_with_bragg_or_stragg_corrections(sm);
    size_t n_yield = sample_model_number_of_ranges_with_yield_corrections(sm);
    size_t n_nonzero_density = sample_model_number_of_range_with_non_zero_density(sm);
    switch(sm->type) {
        case SAMPLE_MODEL_NONE:
            return 0;
        case SAMPLE_MODEL_POINT_BY_POINT:
            jabs_message_printf(msg_level, f, "       depth");
            break;
        case SAMPLE_MODEL_LAYERED:
            jabs_message_printf(msg_level, f, "       thick");
            break;
        case SAMPLE_MODEL_POINT_BY_POINT_CUMULATIVE:
            jabs_message_printf(msg_level, f, "       width");
            break;
    }
    if(n_rl) {
        jabs_message_printf(msg_level, f, "          rough");
        jabs_message_printf(msg_level, f, " n_rough");
    }
    if(n_nonzero_density) {
        jabs_message_printf(msg_level, f, "  density");
    }
    if(n_yield) {
        jabs_message_printf(msg_level, f, "  yield");
        jabs_message_printf(msg_level, f, "  yield_slope");
    }
    if(n_braggstragg) {
        jabs_message_printf(msg_level, f, "  bragg");
        jabs_message_printf(msg_level, f, "  stragg");
    }
    for (size_t i = 0; i < sm->n_materials; i++) {
        jabs_message_printf(msg_level, f, " %8s", sm->materials[i]->name);
    }
    jabs_message_printf(msg_level, f, "\n");
    for (size_t i = 0; i < sm->n_ranges; i++) {
        const sample_range *r = &(sm->ranges[i]);
        jabs_message_printf(msg_level, f, "%12.3lf", r->x / C_TFU);
        if(n_rl) {
            if(r->rough.model == ROUGHNESS_FILE) {
                jabs_message_printf(msg_level, f, " %14s", r->rough.file->filename);
            } else {
                jabs_message_printf(msg_level, f, " %14.3lf", r->rough.x / C_TFU);
            }
            jabs_message_printf(msg_level, f, " %7zu", r->rough.n);
        }
        if(n_nonzero_density) {
            jabs_message_printf(msg_level, f, " %8.4lf", r->density / C_G_CM3);
        }
        if(n_yield) {
            jabs_message_printf(msg_level, f, " %5.4lf %12.8lf", r->yield, r->yield_slope);
        }
        if(n_braggstragg) {
            jabs_message_printf(msg_level, f, " %6.4lf %7.4lf", r->bragg, r->stragg);
        }
        for (size_t j = 0; j < sm->n_materials; j++) {
            jabs_message_printf(msg_level, f, " %8.4lf", *sample_model_conc_bin(sm, i, j) * 100.0);
        }
        jabs_message_printf(msg_level, f, "\n");
    }
    fclose_file_or_stream(f);
    return 0;
}

size_t sample_model_number_of_rough_ranges(const sample_model *sm) {
    if(!sm)
        return 0;
    size_t n = 0;
    for(size_t i = 0; i < sm->n_ranges; i++) {
        if(sm->ranges[i].rough.model != ROUGHNESS_NONE)
            n++;
    }
    return n;
}

size_t sample_model_number_of_ranges_with_bragg_or_stragg_corrections(const sample_model *sm) { /* Used to determine if "bragg" or "stragg" fields need to be output by sample_model_print() */
    if(!sm)
        return 0;
    size_t n = 0;
    for(size_t i = 0; i < sm->n_ranges; i++) {
        const sample_range *r = &(sm->ranges[i]);
        if(r->bragg != 1.0 || r->stragg != 1.0)
            n++;
    }
    return n;
}

size_t sample_model_number_of_ranges_with_yield_corrections(const sample_model *sm) { /* Used to determine if "yield", "yield_slope" fields need to be output by sample_model_print() */
    if(!sm)
        return 0;
    size_t n = 0;
    for(size_t i = 0; i < sm->n_ranges; i++) {
        const sample_range *r = &(sm->ranges[i]);
        if(r->yield != 1.0 || r->yield_slope != 0.0)
            n++;
    }
    return n;
}

size_t sample_model_number_of_range_with_non_zero_density(const sample_model *sm) { /* Used to determine if "nm" field needs to be output by sample_model_print() */
    if(!sm)
        return 0;
    size_t n = 0;
    for(size_t i = 0; i < sm->n_ranges; i++) {
        const sample_range *r = &(sm->ranges[i]);
        if(r->density > 0.0)
            n++;
    }
    return n;
}

void sample_thickness_recalculate(sample *sample) {
    if(!sample || sample->n_ranges == 0) {
        return;
    }
    sample->thickness = sample->ranges[sample->n_ranges - 1].x;
}

size_t sample_number_of_rough_ranges(const sample *sample) {
    if(!sample)
        return 0;
    size_t n = 0;
    for(size_t i = 0; i < sample->n_ranges; i++) {
        if(sample->ranges[i].rough.model != ROUGHNESS_NONE)
            n++;
    }
    return n;
}

sample_model *sample_model_from_file(const jibal *jibal, const char *filename) {
    FILE *in;
    if(!filename) {
        return NULL;
    }
    in = fopen(filename, "r");
    if(!in) {
        return NULL;
    }
    sample_model *sm = malloc(sizeof(sample_model));
    sm->n_ranges = 0;
    sm->n_materials = 0;
    sm->ranges = NULL;
    sm->materials = NULL;
    sm->cbins = NULL;
    sm->type = SAMPLE_MODEL_NONE;

    char *line = NULL;
    size_t line_size = 0;
    size_t lineno = 0;

    size_t i_depth = 0, i_rough = 0, i_nrough = 0, i_bragg = 0, i_yield = 0, i_yield_slope = 0, i_stragg = 0, i_density = 0;

    int headers = 1;

    while(getline(&line, &line_size, in) > 0) {
        lineno++;
        if(jabs_line_is_comment(line)) {
            continue;
        }
        jabs_strip_newline(line);
        char *line_split = line;
        char *col;
        size_t n = 0; /* Number of columns on this row */
        size_t i_material = 0;
        while((col = jibal_strsep_with_quotes(&line_split, " \t")) != NULL) {
            if(*col == '\0') {/* Multiple separators are treated as one */
                continue;
            }
            if(headers) { /* Headers */
                if(strncmp(col, "bragg", 5) == 0) {
                    i_bragg = n;
                } else if(strcmp(col, "yield_slope") == 0) {
                    i_yield_slope = n;
                } else if(strncmp(col, "yield", 5) == 0) {
                    i_yield = n;
                } else if(strncmp(col, "stragg", 5) == 0) {
                    i_stragg = n;
                } else if(strcmp(col, "density") == 0) {
                    i_density = n;
                } else if(strncmp(col, "rough", 5) == 0) {
                    i_rough = n;
                } else if(strncmp(col, "n_rough", 7) == 0) {
                    i_nrough = n;
                } else if(strncmp(col, "thick", 5) == 0) {
                    if(sm->type == SAMPLE_MODEL_NONE) {
                        i_depth = n;
                        sm->type = SAMPLE_MODEL_LAYERED;
                    } else {
                        jabs_message(MSG_WARNING, "Ignoring column %s (multiple depth/thick/width columns defined)\n");
                    }
                } else if(strncmp(col, "depth", 5) == 0) {
                    if(sm->type == SAMPLE_MODEL_NONE) {
                        sm->type = SAMPLE_MODEL_POINT_BY_POINT;
                        i_depth = n;
                    } else {
                        jabs_message(MSG_WARNING, "Ignoring column %s (multiple depth/thick/width columns defined)\n");
                    }
                } else if(strncmp(col, "width", 5) == 0) {
                    if(sm->type == SAMPLE_MODEL_NONE) {
                        i_depth = n;
                        sm->type = SAMPLE_MODEL_POINT_BY_POINT_CUMULATIVE;
                    } else {
                        jabs_message(MSG_WARNING, "Ignoring column %s (multiple depth/thick/width columns defined)\n");
                    }
                } else {
                    sm->materials = realloc(sm->materials, sizeof (jibal_material *) * (sm->n_materials + 1)); /* TODO: check allocation */
                    sm->materials[sm->n_materials] = jibal_material_create(jibal->elements, col);
                    if(!sm->materials[sm->n_materials]) {
                        jabs_message(MSG_WARNING, "Could not create material %s, ignoring it!\n", col);
                    } else {
                        sm->n_materials++;
                    }
                }
                n++;
                continue;
            }
            if(n == 0) {
                sm->ranges = realloc(sm->ranges, sizeof(sample_range) * (sm->n_ranges + 1));
                sm->cbins = realloc(sm->cbins, sizeof(double) * (sm->n_ranges + 1) * sm->n_materials);
                assert(sm->cbins && sm->ranges);
                sample_range *r = &sm->ranges[sm->n_ranges];
                r->x = 0.0;
                r->yield = 1.0;
                r->yield_slope = 0.0;
                r->bragg = 1.0;
                r->stragg = 1.0;
                r->density = 0.0;
                r->rough.model = ROUGHNESS_NONE;
                roughness_reset(&r->rough);
                sm->n_ranges++;
                DEBUGMSG("Sample from file: NEW POINT, n = %zu, n_ranges = %zu, n_materials=%zu", n, sm->n_ranges, sm->n_materials);
                i_material = 0;
                /* TODO: invalidate layer if not loaded properly */
            }
            sample_range *r = &sm->ranges[sm->n_ranges-1];

            double x = strtod(col, NULL);
            if(n == i_depth) {
                if(sm->n_ranges == 1 && (sm->type == SAMPLE_MODEL_POINT_BY_POINT || sm->type == SAMPLE_MODEL_POINT_BY_POINT_CUMULATIVE) && x != 0.0) {
                    jabs_message(MSG_WARNING, "Point-by-point profiles should define sample starting from surface. Depth %g tfu will be interpreted as zero.\n", x);
                }
                r->x = x*C_TFU; /* Will be corrected later in case of a layer model*/
                /* TODO: for p by p profile, check depth monotonicity */
            } else if (n == i_bragg) {
                r->bragg = x;
            } else if (n == i_yield) {
                r->yield = x;
            } else if (n == i_yield_slope) {
                r->yield_slope = x;
            } else if (n == i_stragg) {
                r->stragg = x;
            } else if (n == i_density) {
                r->density = x*C_G_CM3;
            } else if (n == i_rough) {
                r->rough.x = x*C_TFU;
            } else if (n == i_nrough) {
                r->rough.n = floor(x);
            }else if(i_material < sm->n_materials) {
                *(sample_model_conc_bin(sm, sm->n_ranges-1, i_material)) = x;
                i_material++;
            }
            n++;
        }
        headers = 0;
    }
    free(line);
    fclose(in);
    jabs_message(MSG_VERBOSE, "Read %zu lines from \"%s\": got %zu ranges.\n", lineno, filename, sm->n_ranges);

    for(size_t i_range = 0; i_range < sm->n_ranges; i_range++) { /* Set defaults (roughness model) for roughness. */
        sample_range *r = &sm->ranges[i_range];
        if(r->rough.x > ROUGH_TOLERANCE) {
            r->rough.model = ROUGHNESS_GAMMA; /* TODO: other models */
        } else {
            roughness_reset(&r->rough);
        }
    }

    int valid = TRUE; /* Unless proved otherwise */
    if(sm->type == SAMPLE_MODEL_NONE) {
        jabs_message(MSG_ERROR, "Sample model type undefined. Please specify one column of type \"depth\", \"thick\" or \"width\" for depth information.\n");
        valid = FALSE;
    }
    if(sm->n_ranges == 0) {
        jabs_message(MSG_ERROR, "No valid ranges (sample layers) defined.\n");
        valid = FALSE;
    }
    if(sm->type == SAMPLE_MODEL_POINT_BY_POINT || sm->type == SAMPLE_MODEL_POINT_BY_POINT_CUMULATIVE) {
        if(sm->n_ranges < 2) {
            jabs_message(MSG_ERROR, "Need at least two ranges for point-by-point profiles, I got %zu.\n", sm->n_ranges);
            valid = FALSE;
        }
    }

    if(sample_model_renormalize(sm)) {
        jabs_message(MSG_ERROR, "Could not renormalize concentrations.\n");
        valid = FALSE;
    }

    if(valid) {
        return sm;
    } else {
        sample_model_free(sm);
        return NULL;
    }
}

void sample_model_free(sample_model *sm) {
    if(!sm)
        return;
    for(size_t i = 0; i < sm->n_materials; i++) {
        jibal_material_free(sm->materials[i]);
    }
    for(size_t i = 0; i < sm->n_ranges; i++) {
        sample_range *range = &sm->ranges[i];
        roughness_file_free(range->rough.file);
    }
    free(sm->ranges);
    free(sm->materials);
    free(sm->cbins);
    free(sm);
}

sample_model *sample_model_clone(const sample_model *sm_orig) {
    if(!sm_orig) {
        return NULL;
    }
    sample_model *sm = sample_model_alloc(sm_orig->n_materials, sm_orig->n_ranges);
    sm->type = sm_orig->type;
    for(size_t i = 0; i < sm->n_materials; i++) {
        sm->materials[i] = jibal_material_copy(sm_orig->materials[i]);
    }
    for(size_t i = 0; i < sm->n_ranges; i++) {
        sample_range_copy(&sm->ranges[i], &sm_orig->ranges[i]);
    }
    memcpy(sm->cbins, sm_orig->cbins, sizeof (double) * sm->n_materials * sm->n_ranges);
    return sm;
}

enum {
    SAMPLE_ARG_NOSIMPLIFY = 100,
    SAMPLE_ARG_MATERIAL,
    SAMPLE_ARG_THICKNESS,
    SAMPLE_ARG_ROUGH,
    SAMPLE_ARG_N_ROUGH,
    SAMPLE_ARG_ROUGHNESSFILE,
    SAMPLE_ARG_YIELD,
    SAMPLE_ARG_YIELD_SLOPE,
    SAMPLE_ARG_BRAGG,
    SAMPLE_ARG_STRAGG,
    SAMPLE_ARG_DENSITY
};

static const script_argdef sample_layer_args[] = {
        {.type = SCRIPT_ARGT_MATERIAL, .id = SAMPLE_ARG_MATERIAL, .name = "material"},
        {.type = SCRIPT_ARGT_QUANTITY, .id = SAMPLE_ARG_THICKNESS, .name = "thickness", .unit = JIBAL_UNIT_TYPE_LAYER_THICKNESS},
        {0}
};
static const script_argdef sample_rough_args[] = {{.type = SCRIPT_ARGT_QUANTITY, .id = SAMPLE_ARG_ROUGH, .name = "roughness", .unit = JIBAL_UNIT_TYPE_LAYER_THICKNESS}, {0}};
static const script_argdef sample_n_rough_args[] = {{.type = SCRIPT_ARGT_SIZE, .id = SAMPLE_ARG_N_ROUGH, .name = "number of thickness steps"}, {0}};
static const script_argdef sample_roughnessfile_args[] = {{.type = SCRIPT_ARGT_FILE, .id = SAMPLE_ARG_ROUGHNESSFILE, .name = "file"}, {0}};
static const script_argdef sample_yield_args[] = {{.type = SCRIPT_ARGT_NUMBER, .id = SAMPLE_ARG_YIELD, .name = "yield"}, {0}};
static const script_argdef sample_yield_slope_args[] = {{.type = SCRIPT_ARGT_NUMBER, .id = SAMPLE_ARG_YIELD_SLOPE, .name = "yield slope"}, {0}};
static const script_argdef sample_bragg_args[] = {{.type = SCRIPT_ARGT_NUMBER, .id = SAMPLE_ARG_BRAGG, .name = "stopping correction"}, {0}};
static const script_argdef sample_stragg_args[] = {{.type = SCRIPT_ARGT_NUMBER, .id = SAMPLE_ARG_STRAGG, .name = "straggling correction"}, {0}};
static const script_argdef sample_density_args[] = {{.type = SCRIPT_ARGT_QUANTITY, .id = SAMPLE_ARG_DENSITY, .name = "density", .unit = JIBAL_UNIT_TYPE_DENSITY}, {0}};

static const script_keydef sample_keys[] = {
        {.args = sample_layer_args, .help = "Layer: material and areal density (thickness)"},
        {.key = "rough", .args = sample_rough_args, .after_entry = 1, .help = "Roughness (gamma distributed thickness, standard deviation) of the layer"},
        {.key = "gamma", .args = sample_rough_args, .after_entry = 1, .help = "Same as rough"},
        {.key = "n_rough", .args = sample_n_rough_args, .after_entry = 1, .help = "Number of thickness steps of a rough layer"},
        {.key = "roughnessfile", .args = sample_roughnessfile_args, .after_entry = 1, .help = "Thickness distribution of the layer from a file"},
        {.key = "yield", .args = sample_yield_args, .after_entry = 1, .help = "Yield correction (e.g. channeling)"},
        {.key = "yield_slope", .args = sample_yield_slope_args, .after_entry = 1, .help = "Yield correction slope (per tfu)"},
        {.key = "bragg", .args = sample_bragg_args, .after_entry = 1, .help = "Stopping correction factor"},
        {.key = "stragg", .args = sample_stragg_args, .after_entry = 1, .help = "Straggling correction factor"},
        {.key = "density", .args = sample_density_args, .after_entry = 1, .help = "Density of the layer, used to show the thickness in nm"},
        {0}
};

const script_argdef sample_spec[] = {
        {.type = SCRIPT_ARGT_KEYWORD, .id = SAMPLE_ARG_NOSIMPLIFY, .name = "nosimplify", .flags = SCRIPT_ARG_OPTIONAL},
        {.type = SCRIPT_ARGT_KEYED, .name = "layer property", .keys = sample_keys},
        {0}
};

sample_model *sample_model_from_argvals(const jibal *jibal, script_argval *v, size_t n) {
    (void) jibal;
    sample_model *sm = calloc(1, sizeof(sample_model));
    sm->type = SAMPLE_MODEL_LAYERED;
    size_t n_alloc = 0;
    int simplify = TRUE;
    sample_range *range = NULL;
    for(size_t i = 0; i < n; i++) {
        script_argval *a = &v[i];
        switch(a->id) {
            case 0: /* Keys */
                break;
            case SAMPLE_ARG_NOSIMPLIFY:
                simplify = FALSE;
                break;
            case SAMPLE_ARG_MATERIAL:
                if(sm->n_ranges == n_alloc) {
                    n_alloc = n_alloc ? 2 * n_alloc : 8;
                    sm->ranges = realloc(sm->ranges, n_alloc * sizeof(sample_range));
                    sm->materials = realloc(sm->materials, n_alloc * sizeof(jibal_material *));
                }
                sm->materials[sm->n_ranges] = script_argval_take_material(a);
                range = &sm->ranges[sm->n_ranges];
                range->x = 0.0;
                range->bragg = 1.0;
                range->yield = 1.0;
                range->yield_slope = 0.0;
                range->stragg = 1.0;
                range->density = 0.0;
                range->rough.model = ROUGHNESS_NONE;
                roughness_reset(&range->rough);
                sm->n_ranges++;
                sm->n_materials++;
                break;
            case SAMPLE_ARG_THICKNESS:
                range->x = script_argval_double(a);
                break;
            case SAMPLE_ARG_ROUGH:
                range->rough.x = script_argval_double(a);
                range->rough.model = ROUGHNESS_GAMMA;
                range->rough.file = NULL;
                break;
            case SAMPLE_ARG_N_ROUGH:
                if(range->rough.model == ROUGHNESS_GAMMA) {
                    range->rough.n = script_argval_size(a);
                } else {
                    jabs_message(MSG_WARNING, "Number of thickness steps (n_rough) is ignored, roughness (rough) of the layer must be given first.\n");
                }
                break;
            case SAMPLE_ARG_ROUGHNESSFILE:
                if(roughness_set_from_file(&range->rough, script_argval_string(a))) {
                    jabs_message(MSG_WARNING, "Warning: setting roughness from file \"%s\" failed.\n", script_argval_string(a));
                } else {
                    range->x = thickness_probability_table_areal_density(range->rough.file->tpd);
                }
                break;
            case SAMPLE_ARG_YIELD:
                range->yield = script_argval_double(a);
                break;
            case SAMPLE_ARG_YIELD_SLOPE:
                range->yield_slope = script_argval_double(a);
                break;
            case SAMPLE_ARG_BRAGG:
                range->bragg = script_argval_double(a);
                break;
            case SAMPLE_ARG_STRAGG:
                range->stragg = script_argval_double(a);
                break;
            case SAMPLE_ARG_DENSITY:
                range->density = script_argval_double(a);
                break;
            default:
                jabs_message(MSG_ERROR, "Internal error: unhandled sample argument %i.\n", a->id);
                sample_model_free(sm);
                return NULL;
        }
    }
    if(sm->n_ranges == 0) {
        sample_model_free(sm);
        return NULL;
    }
    sm->cbins = calloc(sm->n_ranges * sm->n_ranges, sizeof(double));
    for(size_t i = 0; i < sm->n_ranges; i++) {
        *sample_model_conc_bin(sm, i, i) = 1.0;
    }
    if(simplify) {
        sample_model *sm2 = sample_model_split_elements(sm);
        sample_model_free(sm);
        sm = sm2;
    }
    return sm;
}

sample_model *sample_model_from_string(const jibal *jibal, const char *str) {
    script_diag *diags = NULL;
    script_bind_ctx ctx = {.jibal = jibal, .diags = &diags};
    script_args a;
    sample_model *sm = NULL;
    if(script_args_bind_text(&ctx, sample_spec, str, &a) == 0) {
        sm = sample_model_from_argvals(jibal, a.v, a.n);
    }
    for(const script_diag *d = diags; d; d = d->next) {
        jabs_message(d->severity == SCRIPT_DIAG_ERROR ? MSG_ERROR : MSG_WARNING, "Sample \"%s\": %s\n", str, d->msg);
    }
    script_diag_free(diags);
    script_args_free(&a);
    return sm;
}

char *sample_model_to_string(const sample_model *sm) {
    char *out = NULL;
    if(sm->type != SAMPLE_MODEL_LAYERED) /* TODO: point-by-point */
        return NULL;
    for(size_t i_range= 0; i_range < sm->n_ranges; i_range++) {
        const sample_range *r = &sm->ranges[i_range];
        asprintf_append(&out, "%s", i_range?" ":"");
        for(size_t i_material = 0; i_material < sm->n_materials; i_material++) {
            double conc = *(sample_model_conc_bin(sm, i_range, i_material));
            const char *name = sm->materials[i_material]->name;
            if(conc > (1.0 - CONC_TOLERANCE)) { /* Omit unnecessary "1" */
                asprintf_append(&out, "%s", name);
            } else if(conc > CONC_TOLERANCE) { /* Only print if concentration above zero. */
                asprintf_append(&out, "%s%g", name, conc);
            }
        }
        asprintf_append(&out, " %g%s", r->x/C_TFU, "tfu");
        if(r->rough.model == ROUGHNESS_GAMMA && r->x > ROUGH_TOLERANCE) {
            asprintf_append(&out, " gamma %gtfu", r->rough.x/C_TFU, "tfu");
            if(r->rough.n != 0) {
                asprintf_append(&out, " n_rough %zu", r->rough.n);
            }
        }
        if(r->rough.model == ROUGHNESS_FILE && r->rough.file) {
            asprintf_append(&out, " roughnessfile \"%s\"", r->rough.file->filename);
        }
        if(r->bragg != 1.0) {
            asprintf_append(&out, " bragg %g", r->bragg);
        }
        if(r->yield != 1.0) {
            asprintf_append(&out, " yield %g", r->yield);
        }
        if(r->yield_slope != 0.0) {
            asprintf_append(&out, " yield_slope %g", r->yield);
        }
        if(r->stragg != 1.0) {
            asprintf_append(&out, " stragg %g", r->stragg);
        }
        if(r->density != 0.0) {
            asprintf_append(&out, " density %g", r->density);
        }
    }
    return out;
}

sample *sample_copy(const sample *s_in) {
    sample *s_out = sample_alloc(s_in->n_isotopes, s_in->n_ranges);
    if(!s_out)
        return NULL;
    s_out->no_conc_gradients = s_in->no_conc_gradients;
    memcpy(s_out->isotopes, s_in->isotopes, sizeof(jibal_isotope *) * s_out->n_isotopes);
    memcpy(s_out->ranges, s_in->ranges, sizeof (sample_range) * s_out->n_ranges);
    memcpy(s_out->cbins, s_in->cbins, sizeof (double) * s_out->n_isotopes * s_out->n_ranges);
    for(size_t i = 0; i < s_in->n_ranges; i++) {
        sample_range_copy(&s_out->ranges[i], &s_in->ranges[i]);
    }
#ifdef DEBUG
        fprintf(stderr, "Made a sample copy with %zu ranges and %zu isotopes.\n", s_out->n_ranges, s_out->n_isotopes);
#endif
    s_out->thickness = s_in->thickness;
    return s_out;
}

double sample_mass_density_range(const sample *sample, size_t i_range) {
    if(i_range < 1 || i_range >= sample->n_ranges)
        return 0.0;
    double thickness = (sample->ranges[i_range].x - sample->ranges[i_range-1].x); /* areal density */
    double sum = 0.0;
    for (size_t i = 0; i < sample->n_isotopes; i++) {
        double conc = 0.5 * ( *(sample_conc_bin(sample, i_range, i)) + *(sample_conc_bin(sample, i_range-1, i))); /* average */
        sum += conc * sample->isotopes[i]->mass;
    }
    return sum * thickness;
}

double sample_thickness_in_nm_range(const sample *sample, size_t i_range) {
    if(i_range < 1 || i_range >= sample->n_ranges)
        return 0.0;
    double massdensity = sample_mass_density_range(sample, i_range); /* kg/m2 areal mass density */
    double avgdensity = 0.5*(sample->ranges[i_range-1].density + sample->ranges[i_range].density); /* kg/m3 density */
    return massdensity/avgdensity;
}

double sample_areal_density_isotope_range(const sample *sample, size_t i_isotope, size_t i_range) {
    if(i_range < 1 || i_range >= sample->n_ranges)
        return 0.0;
    if(i_isotope >= sample->n_isotopes)
        return 0.0;
    double thickness = (sample->ranges[i_range].x - sample->ranges[i_range-1].x);
    return 0.5 * ( *(sample_conc_bin(sample, i_range, i_isotope)) + *(sample_conc_bin(sample, i_range-1, i_isotope))) * thickness;
}

void sample_areal_densities_print(const sample *sample, int print_isotopes, jabs_msg_level msg_level) {
    if(!sample)
        return;
    jabs_message(msg_level, "SUM (tfu)        ");
    double sum = 0.0;
    for (size_t i = 0; i < sample->n_isotopes; i++) {
        for (size_t j = 1; j < sample->n_ranges; j++) {
            sum += sample_areal_density_isotope_range(sample, i, j);
        }
        if (print_isotopes || i == sample->n_isotopes-1 || sample->isotopes[i]->Z != sample->isotopes[i+1]->Z) {
            jabs_message(msg_level, " %9.3lf", sum/C_TFU);
            sum = 0.0;
        }
    }
    jabs_message(msg_level, "\n");
}


int sample_print_thicknesses(const char *filename, const sample *sample, jabs_msg_level msg_level) {
    if(!sample)
        return EXIT_FAILURE;
    FILE *f = fopen_file_or_stream(filename, "w");
    if(!f)
        return EXIT_FAILURE;
    if(sample->no_conc_gradients) {
        jabs_message_printf(msg_level, f, "Layer       tfu     ug/cm2       nm\n");
        for(size_t i = 1; i < sample->n_ranges; i += 2) {
            jabs_message_printf(msg_level, f, "%5zu %9.3lf  %9.3lf %8.1lf\n", (i + 1) / 2,
                                (sample->ranges[i].x - sample->ranges[i-1].x) / C_TFU,
                                sample_mass_density_range(sample, i) / (C_UG / C_CM2),
                                sample_thickness_in_nm_range(sample, i) / C_NM);
        }
    }
    fclose_file_or_stream(f);
    return EXIT_SUCCESS;
}

int sample_print(const sample *sample, int print_isotopes, jabs_msg_level msg_level) {
    if(!sample)
        return EXIT_FAILURE;
    jabs_message(msg_level, "    DEPTH   ROUGH");
    int Z = 0;
    for (size_t i = 0; i < sample->n_isotopes; i++) {
        if(print_isotopes) {
            jabs_message(msg_level, " %9s", sample->isotopes[i]->name);
        } else if(Z != sample->isotopes[i]->Z){
            const char *s = sample->isotopes[i]->name;
            while(*s >= '0' && *s <= '9') {s++;} /* Skip numbers, e.g. 28Si -> Si */
            jabs_message(msg_level, " %9s", s);
            Z = sample->isotopes[i]->Z; /* New element */
        }
    }
    jabs_message(msg_level, "\n");
    jabs_message(msg_level, "      tfu     tfu\n");
    for (size_t i = 0; i < sample->n_ranges; i++) {
        jabs_message(msg_level, "%9.3lf", sample->ranges[i].x / C_TFU);
        jabs_message(msg_level, " %7.3lf", sample->ranges[i].rough.x / C_TFU);
        double sum = 0.0;
        for (size_t j = 0; j < sample->n_isotopes; j++) {
            sum += sample->cbins[i * sample->n_isotopes + j];
            if (print_isotopes || j == sample->n_isotopes-1 || sample->isotopes[j]->Z != sample->isotopes[j+1]->Z) { /* Last isotope or next isotope belongs to another element, print. */
                jabs_message(msg_level, " %9.4lf", sum * 100.0);
                sum = 0.0;
            }
        }
        jabs_message(msg_level, "\n");
    }
    if(!print_isotopes) {
        sample_areal_densities_print(sample, FALSE, msg_level);
    }
    return EXIT_SUCCESS;
}

void sample_free(sample *sample) {
    if(!sample)
        return;
    for(size_t i = 0; i < sample->n_ranges; i++) {
        roughness_file_free(sample->ranges[i].rough.file);
    }
    free(sample->ranges);
    free(sample->isotopes);
    free(sample->cbins);
    free(sample);
}

double sample_isotope_max_depth(const sample *sample, size_t i_isotope) {
    const size_t i_max = sample->n_ranges - 1;
    double out = 0.0;
    for(size_t i = i_max; i > 0; i--) {
        double c_deeper = *(sample_conc_bin(sample, i, i_isotope));
        double c = *(sample_conc_bin(sample, i - 1, i_isotope));
        if(c_deeper > ABUNDANCE_THRESHOLD || c > ABUNDANCE_THRESHOLD) { /* If either end of range has non-zero concentration the entire range (up to depth given by range i) might contain the isotope, since gradients can go down to zero. Consider the trivial case of one element at surface (i == 0) with concentration of 100% and drop to 0% in range with i == 1. We must return sample->range[1].x and not [0].x (== 0.0!). */
            out = sample->ranges[i].x;
            break;
        }
    }
    DEBUGMSG("Isotope %zu max depth %g tfu.", i_isotope, out / C_TFU);
    return out;
}

void sample_sort_isotopes(sample *sample) {
    qsort(sample->isotopes, sample->n_isotopes, sizeof(jibal_isotope *), &isotope_compar);
}

void sample_sort_and_remove_duplicate_isotopes(sample *s) {
    sample_sort_isotopes(s);
    size_t i_dst = 0;
    for(size_t i_src = 0; i_src < s->n_isotopes; i_src++) {
        if(i_src && s->isotopes[i_src] == s->isotopes[i_src-1])
            continue;
        s->isotopes[i_dst] = s->isotopes[i_src];
        i_dst++;
    }
    s->n_isotopes = i_dst;
    s->isotopes = realloc(s->isotopes, sizeof (jibal_isotope *) * s->n_isotopes); /* Frees unused memory */
}

int isotope_compar(const void *a, const void *b) {
    const jibal_isotope *isotope_a = *((const jibal_isotope **)a);
    const jibal_isotope *isotope_b = *((const jibal_isotope **)b);
    if(isotope_a->Z == isotope_b->Z) { /* Same Z, compare by A */
        return isotope_a->A - isotope_b->A;
    } else {
        return isotope_a->Z - isotope_b->Z;
    }
}

void sample_range_copy(sample_range *dst, const sample_range *src) {
    *dst = *src;
    assert((src->rough.model == ROUGHNESS_FILE && src->rough.file != NULL) || src->rough.model != ROUGHNESS_FILE); /* checks that file is NOT null */
    dst->rough.file = roughness_file_copy(src->rough.file);
#ifdef DEBUG
    if(src->rough.file || dst->rough.file) {
        fprintf(stderr, "Made a deep copy of roughness file %p, new file %p\n", (void *) src->rough.file, (void *) dst->rough.file);
    }
#endif
}

int sample_has_isotope(const sample *s, const jibal_isotope *isotope) {
    if(!s) {
        return FALSE;
    }
    for(size_t i_isotope = 0; i_isotope < s->n_isotopes; i_isotope++) {
        const jibal_isotope *i = s->isotopes[i_isotope];
        if(i == isotope) {
            return TRUE;
        }
    }
    return FALSE;
}
