#include <stdlib.h>
#include <jibal_units.h>
#include <string.h>
#include "jabs_debug.h"
#include "generic.h"
#include "aperture.h"
#include "message.h"

const char *aperture_name(const aperture *a) {
    if(!a)
        return aperture_option[APERTURE_NONE].s;
    return aperture_option[a->type].s;
}

void aperture_free(aperture *a) {
    free(a);
}

aperture *aperture_default(void) {
    aperture *a = malloc(sizeof(aperture));
    a->type = APERTURE_NONE;
    a->width = 0.0;
    a->height = 0.0;
    return a;
}

aperture *aperture_clone(const aperture *a_orig) {
    if(!a_orig) {
        return NULL;
    }
    aperture *a = malloc(sizeof(aperture));
    *a = *a_orig;
    return a;
}

double aperture_shape_parameter(const aperture *a) {
    static const double shape_circle = 0.5 * C_FWHM/2.0;
    static const double shape_rect = 0.5 * C_FWHM/1.7320508075688772;
    if(a->type == APERTURE_CIRCLE || a->type == APERTURE_ELLIPSE) {
        return shape_circle;
    }
    if(a->type == APERTURE_SQUARE || a->type == APERTURE_RECTANGLE) {
        return shape_rect;
    }
    return 0.0;
}

double aperture_width_shape_product(const aperture *a, const char direction) {
    if(!a)
        return 0.0;
    double shape = aperture_shape_parameter(a);
    if(direction == 'x') {
        return shape * a->width;
    }
    if(direction == 'y') {
        return shape * a->height;
    }
    return 0.0;
}

enum {
    APERTURE_ARG_TYPE = 200,
    APERTURE_ARG_WIDTH,
    APERTURE_ARG_HEIGHT,
    APERTURE_ARG_DIAMETER
};

static const script_argdef aperture_width_args[] = {{.type = SCRIPT_ARGT_QUANTITY, .id = APERTURE_ARG_WIDTH, .unit = JIBAL_UNIT_TYPE_DISTANCE}, {0}};
static const script_argdef aperture_height_args[] = {{.type = SCRIPT_ARGT_QUANTITY, .id = APERTURE_ARG_HEIGHT, .unit = JIBAL_UNIT_TYPE_DISTANCE}, {0}};
static const script_argdef aperture_diameter_args[] = {{.type = SCRIPT_ARGT_QUANTITY, .id = APERTURE_ARG_DIAMETER, .unit = JIBAL_UNIT_TYPE_DISTANCE}, {0}};

static const script_keydef aperture_keys[] = {
        {.key = "width", .args = aperture_width_args, .help = "Width (or side of a square)"},
        {.key = "height", .args = aperture_height_args, .help = "Height"},
        {.key = "diameter", .args = aperture_diameter_args, .help = "Diameter of a circle"},
        {0}
};

static const script_argdef aperture_shape_args[] = { /* Shape, maybe with a size */
        {.type = SCRIPT_ARGT_OPTION, .id = APERTURE_ARG_TYPE, .name = "shape", .flags = SCRIPT_ARG_PREFIX, .options = aperture_option},
        {.type = SCRIPT_ARGT_KEYED, .name = "size", .flags = SCRIPT_ARG_OPTIONAL | SCRIPT_ARG_PREFIX, .keys = aperture_keys},
        {0}
};

static const script_argdef aperture_size_args[] = { /* Size of the current shape */
        {.type = SCRIPT_ARGT_KEYED, .name = "size", .flags = SCRIPT_ARG_PREFIX, .keys = aperture_keys},
        {0}
};

static const script_argdef * const aperture_alts[] = {aperture_shape_args, aperture_size_args, NULL};

const script_argdef aperture_spec[] = {{.type = SCRIPT_ARGT_ALT, .name = "aperture", .alts = aperture_alts}, {0}};

aperture *aperture_set_from_argvals(aperture *a, const script_argval *v, size_t n) {
    if(!a) {
        a = aperture_default();
    }
    for(size_t i = 0; i < n; i++) {
        switch(v[i].id) {
            case 0:
                break;
            case APERTURE_ARG_TYPE:
                a->type = script_argval_int(&v[i]);
                break;
            case APERTURE_ARG_WIDTH:
                a->width = script_argval_double(&v[i]);
                break;
            case APERTURE_ARG_HEIGHT:
                a->height = script_argval_double(&v[i]);
                break;
            case APERTURE_ARG_DIAMETER:
                if(a->type != APERTURE_CIRCLE) {
                    jabs_message(MSG_ERROR, "Diameter can be given for a circular aperture only (aperture type is %s).\n", aperture_name(a));
                    aperture_free(a);
                    return NULL;
                }
                a->width = script_argval_double(&v[i]); /* Height is set below */
                break;
            default:
                jabs_message(MSG_ERROR, "Internal error: unhandled aperture argument %i.\n", v[i].id);
                aperture_free(a);
                return NULL;
        }
    }
    if(a->type == APERTURE_CIRCLE || a->type == APERTURE_SQUARE) { /* One parameter only, override the second one */
        a->height = a->width;
    }
    return a;
}

aperture *aperture_from_string(const jibal *jibal, const char *str) {
    script_diag *diags = NULL;
    script_bind_ctx ctx = {.jibal = jibal, .diags = &diags};
    script_args args;
    aperture *a = NULL;
    if(script_args_bind_text(&ctx, aperture_spec, str, &args) == 0) {
        a = aperture_set_from_argvals(NULL, args.v, args.n);
    }
    for(const script_diag *d = diags; d; d = d->next) {
        jabs_message(d->severity == SCRIPT_DIAG_ERROR ? MSG_ERROR : MSG_WARNING, "Aperture \"%s\": %s\n", str, d->msg);
    }
    script_diag_free(diags);
    script_args_free(&args);
    return a;
}

char *aperture_to_string(const aperture *a) {
    char *out = NULL;
    asprintf_append(&out, "%s", aperture_name(a));
    if(!a)
        return out;
    switch(a->type) {
        case APERTURE_NONE:
            break;
        case APERTURE_CIRCLE:
            asprintf_append(&out, " diameter %gmm", a->width/C_MM);
            break;
        case APERTURE_ELLIPSE:
            /* falls through */
        case APERTURE_RECTANGLE:
            asprintf_append(&out, " width %gmm height %gmm", a->width/C_MM, a->height/C_MM);
            break;
        case APERTURE_SQUARE:
            asprintf_append(&out, " width %gmm", a->width/C_MM);
            break;
    }
    return out;
}
