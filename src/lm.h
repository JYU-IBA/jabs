/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#ifndef JABS_LM_H
#define JABS_LM_H

/* Levenberg-Marquardt for weighted nonlinear least squares, min sum_i w_i f_i(x)^2, with bounds lo <= x <= hi.
 *
 * Damping is mu * D^2, D_j is the largest norm of column j of the weighted Jacobian seen during the solve (More), with a floor.
 * Damping of a variable does not decrease when it becomes less sensitive, which keeps it from taking huge steps.
 * Trial steps are projected onto the bounds. A trial point that can not be evaluated is rejected like a step that does not reduce chi squared. */

#include <stddef.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum lm_eval_status {
    LM_EVAL_OK = 0,
    LM_EVAL_FAILED = 1, /* Point can not be evaluated, e.g. simulation fails. Trial step is rejected. */
    LM_EVAL_FATAL = 2 /* Abort or allocation failure, solver stops */
} lm_eval_status;

typedef enum lm_status {
    LM_SUCCESS_DELTA = 1, /* Step size below tolerance */
    LM_SUCCESS_CHISQ = 2, /* Relative change of chi squared below tolerance */
    LM_SUCCESS_MINIMUM = 3, /* Steps rejected, but no reduction was predicted either */
    LM_SUCCESS_ROUGH = 5, /* Chi squared increases by a finite amount (chisq_jump) also for vanishingly small steps: a minimum within the accuracy of the model, which has small jumps */
    LM_SUCCESS_STALLED = 4, /* Steps rejected although reduction was predicted, also with recalculated Jacobians, after earlier accepted steps (e.g. model not smooth). Result is the best point. */
    LM_ERROR_MAXITER = -1,
    LM_ERROR_NO_PROGRESS = -2, /* Steps rejected although reduction was predicted, no step was accepted */
    LM_ERROR_EVAL = -3, /* Trial points could not be evaluated (consecutive failures) */
    LM_ERROR_INIT = -4, /* Starting point could not be evaluated */
    LM_ERROR_JACOBIAN = -5,
    LM_ERROR_FATAL = -6, /* Callback returned LM_EVAL_FATAL */
    LM_ERROR_ABORTED = -7, /* Iteration callback asked to stop */
    LM_ERROR_ALLOC = -8
} lm_status;

typedef struct lm_info { /* State after an accepted step (or at the start, iter == 0) */
    size_t iter;
    double chisq;
    double chisq0; /* At the start */
    double rcond; /* Reciprocal condition number of the weighted Jacobian */
    double mu;
    size_t n_rejected; /* Trial steps rejected before this one was accepted */
    size_t n_failed; /* Of those, trial points that could not be evaluated */
    size_t n_at_limit; /* Variables at a bound */
    size_t n_evals; /* Function evaluations, total */
    size_t n_jacobians;
    size_t n_jacobian_retries; /* Jacobians recalculated after rejected steps, total */
    double chisq_jump; /* LM_SUCCESS_ROUGH: increase of chi squared for the smallest step */
} lm_info;

typedef struct lm_problem {
    size_t n; /* Residuals */
    size_t p; /* Parameters, p <= n */
    lm_eval_status (*f)(const gsl_vector *x, gsl_vector *f, void *data); /* Unweighted residuals */
    lm_eval_status (*df)(const gsl_vector *x, gsl_matrix *J, size_t retry, void *data); /* Jacobian of unweighted residuals. Called after f and accept at the same x, except when retry is nonzero (f was evaluated last at a rejected trial point). Retry is nonzero when steps from the previous Jacobian at this x were all rejected: a numerical Jacobian should use a larger difference step (model may not be smooth). */
    void (*accept)(const gsl_vector *x, const gsl_vector *f, void *data); /* Optional. x (f evaluated last) becomes the current point. */
    int (*iter)(const lm_info *info, void *data); /* Optional. After each accepted step and at the start. Nonzero stops (LM_ERROR_ABORTED). */
    const double *weights; /* n, NULL for unweighted */
    const double *lo, *hi; /* p, NULL for no bounds, -/+ infinity for one-sided */
    const int *approach_only; /* p, NULL for none. Steps approach the bounds of these variables but do not land on them (model is degenerate there, e.g. zero width). */
    void *data;
} lm_problem;

typedef struct lm_params {
    size_t maxiter; /* Accepted steps */
    double xtol; /* Converged when |dx_j| <= xtol * |x_j + x_offset_j| + xtol^2 for all j */
    const double *x_offset; /* p, NULL for zero. Value of variable j is proportional to x_j + x_offset_j. */
    double chisq_tol; /* Converged when relative reduction of chi squared of an accepted step is below this */
    size_t max_rejects; /* Consecutive rejected trial steps before giving up */
    double rho_min; /* Step is accepted if actual reduction / predicted reduction exceeds this */
    double mu_init;
    double mu_max;
    double damp_floor; /* D_j >= damp_floor * max_k D_k */
    double bound_fraction; /* A step that would cross a bound goes this fraction of the way to it, to the bound if the previous step also wanted to cross it. Models can be degenerate at a bound (e.g. zero roughness), a variable passing by should not stop there. */
    int damp_max; /* Default 1. If 0, D_j is the column norm at the current point (Marquardt) instead of the largest seen. */
    size_t max_jacobian_retries; /* Jacobian is recalculated (retry 1, 2, ...) this many times at a point where all steps are rejected before giving up */
} lm_params;

typedef struct lm_workspace lm_workspace;

lm_params lm_params_default(void);
lm_workspace *lm_alloc(const lm_problem *prob);
void lm_free(lm_workspace *w);
lm_status lm_solve(lm_workspace *w, const lm_params *params, gsl_vector *x); /* x is the starting point (moved inside bounds) and the result (last accepted point) */
const gsl_vector *lm_residual(const lm_workspace *w); /* Weighted residuals at the result */
const gsl_matrix *lm_jacobian(const lm_workspace *w); /* Weighted Jacobian at the result */
const lm_info *lm_get_info(const lm_workspace *w);
int lm_at_limit(const lm_workspace *w, size_t j); /* Variable j of the result is at a bound */
const char *lm_status_str(lm_status status);

#ifdef __cplusplus
}
#endif
#endif /* JABS_LM_H */
