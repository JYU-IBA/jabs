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
#include <math.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_blas.h>
#include "lm.h"

#define LM_JUMP_RATIO (100.0) /* Actual increase of chi squared this many times the predicted reduction of a negligible step: model has a jump at the current point */
#define LM_MU_TINY (1e-10) /* Nearly Gauss-Newton step, used to tell a minimum from a lack of progress */

struct lm_workspace {
    lm_problem prob;
    gsl_vector *x, *x_trial, *f, *f_trial;
    gsl_vector *sw; /* sqrt(weights) */
    gsl_vector *r; /* Weighted residuals at x */
    gsl_matrix *J, *Jw; /* Jacobian and weighted Jacobian at x */
    gsl_matrix *QR; /* QR decomposition of Jw */
    gsl_vector *tau_qr;
    gsl_vector *qtr; /* Q^T r (n), first p elements are c */
    gsl_vector *g; /* Jw^T r */
    gsl_vector *D;
    gsl_vector *delta;
    gsl_matrix *M; /* Damped problem [R_F; sqrt(mu) D_F], at most 2p x p */
    gsl_vector *tau_m, *b, *sol, *res;
    gsl_vector *work; /* 3p, for rcond */
    int *free_var;
    gsl_vector *D_max; /* Largest column norms so far */
    gsl_vector *D_max_prev; /* Before the Jacobian at the current point, a recalculated Jacobian replaces its contribution */
    double *d_fixed; /* Step of variables that are not free (truncated at a bound) */
    int *cross, *cross_prev; /* Step would cross a bound (-1 lower, 1 upper): trial step, accepted step */
    double chisq;
    lm_info info;
};

lm_params lm_params_default(void) {
    lm_params p = {
        .maxiter = 100,
        .xtol = 1e-7,
        .x_offset = NULL,
        .chisq_tol = 1e-6,
        .max_rejects = 10,
        .rho_min = 1e-4,
        .mu_init = 1e-3,
        .mu_max = 1e10,
        .damp_floor = 1e-6,
        .bound_fraction = 0.5,
        .damp_max = 1
    };
    return p;
}

lm_workspace *lm_alloc(const lm_problem *prob) {
    if(!prob || prob->p == 0 || prob->n < prob->p || !prob->f || !prob->df) {
        return NULL;
    }
    lm_workspace *w = calloc(1, sizeof(lm_workspace));
    if(!w) {
        return NULL;
    }
    const size_t n = prob->n, p = prob->p;
    w->prob = *prob;
    w->x = gsl_vector_alloc(p);
    w->x_trial = gsl_vector_alloc(p);
    w->f = gsl_vector_alloc(n);
    w->f_trial = gsl_vector_alloc(n);
    w->sw = gsl_vector_alloc(n);
    w->r = gsl_vector_alloc(n);
    w->J = gsl_matrix_alloc(n, p);
    w->Jw = gsl_matrix_alloc(n, p);
    w->QR = gsl_matrix_alloc(n, p);
    w->tau_qr = gsl_vector_alloc(p);
    w->qtr = gsl_vector_alloc(n);
    w->g = gsl_vector_alloc(p);
    w->D = gsl_vector_alloc(p);
    w->delta = gsl_vector_alloc(p);
    w->M = gsl_matrix_alloc(2 * p, p);
    w->tau_m = gsl_vector_alloc(p);
    w->b = gsl_vector_alloc(2 * p);
    w->sol = gsl_vector_alloc(p);
    w->res = gsl_vector_alloc(2 * p);
    w->work = gsl_vector_alloc(3 * p);
    w->free_var = calloc(p, sizeof(int));
    w->D_max = gsl_vector_alloc(p);
    w->D_max_prev = gsl_vector_alloc(p);
    w->cross = calloc(p, sizeof(int));
    w->d_fixed = calloc(p, sizeof(double));
    w->cross_prev = calloc(p, sizeof(int));
    if(!w->x || !w->x_trial || !w->f || !w->f_trial || !w->sw || !w->r || !w->J || !w->Jw || !w->QR || !w->tau_qr || !w->qtr || !w->g || !w->D ||
       !w->delta || !w->M || !w->tau_m || !w->b || !w->sol || !w->res || !w->work || !w->free_var || !w->D_max || !w->D_max_prev || !w->cross || !w->cross_prev || !w->d_fixed) {
        lm_free(w);
        return NULL;
    }
    for(size_t i = 0; i < n; i++) {
        double wi = prob->weights ? prob->weights[i] : 1.0;
        gsl_vector_set(w->sw, i, wi > 0.0 ? sqrt(wi) : 0.0);
    }
    return w;
}

void lm_free(lm_workspace *w) {
    if(!w) {
        return;
    }
    gsl_vector *vecs[] = {w->x, w->x_trial, w->f, w->f_trial, w->sw, w->r, w->tau_qr, w->qtr, w->g, w->D, w->delta, w->tau_m, w->b, w->sol, w->res, w->work, w->D_max, w->D_max_prev};
    for(size_t i = 0; i < sizeof(vecs) / sizeof(vecs[0]); i++) {
        if(vecs[i]) {
            gsl_vector_free(vecs[i]);
        }
    }
    gsl_matrix *mats[] = {w->J, w->Jw, w->QR, w->M};
    for(size_t i = 0; i < sizeof(mats) / sizeof(mats[0]); i++) {
        if(mats[i]) {
            gsl_matrix_free(mats[i]);
        }
    }
    free(w->free_var);
    free(w->cross);
    free(w->cross_prev);
    free(w->d_fixed);
    free(w);
}

static double lo_of(const lm_workspace *w, size_t j) {
    return w->prob.lo ? w->prob.lo[j] : -INFINITY;
}

static double hi_of(const lm_workspace *w, size_t j) {
    return w->prob.hi ? w->prob.hi[j] : INFINITY;
}

static int approach_only(const lm_workspace *w, size_t j) {
    return w->prob.approach_only && w->prob.approach_only[j];
}

static int at_limit(const lm_workspace *w, const gsl_vector *x, size_t j) {
    double xj = gsl_vector_get(x, j);
    return xj <= lo_of(w, j) || xj >= hi_of(w, j);
}

static void clamp(const lm_workspace *w, gsl_vector *x) {
    for(size_t j = 0; j < x->size; j++) {
        double xj = gsl_vector_get(x, j);
        if(xj < lo_of(w, j)) {
            xj = lo_of(w, j);
        }
        if(xj > hi_of(w, j)) {
            xj = hi_of(w, j);
        }
        gsl_vector_set(x, j, xj);
    }
}

static int residuals_finite(const gsl_vector *f) {
    for(size_t i = 0; i < f->size; i++) {
        if(!isfinite(gsl_vector_get(f, i))) {
            return 0;
        }
    }
    return 1;
}

static double weighted_chisq(const lm_workspace *w, const gsl_vector *f) {
    double sum = 0.0;
    for(size_t i = 0; i < f->size; i++) {
        double ri = gsl_vector_get(w->sw, i) * gsl_vector_get(f, i);
        sum += ri * ri;
    }
    return sum;
}

static lm_status at_point(lm_workspace *w, int careful) { /* w->x and w->f are the new current point: Jacobian, damping and QR there */
    const size_t n = w->prob.n, p = w->prob.p;
    if(w->prob.accept && !careful) { /* Careful: same point again */
        w->prob.accept(w->x, w->f, w->prob.data);
    }
    for(size_t i = 0; i < n; i++) {
        gsl_vector_set(w->r, i, gsl_vector_get(w->sw, i) * gsl_vector_get(w->f, i));
    }
    gsl_blas_ddot(w->r, w->r, &w->chisq);
    lm_eval_status s = w->prob.df(w->x, w->J, careful, w->prob.data);
    w->info.n_jacobians++;
    if(s == LM_EVAL_FATAL) {
        return LM_ERROR_FATAL;
    }
    if(s != LM_EVAL_OK) {
        return LM_ERROR_JACOBIAN;
    }
    for(size_t j = 0; j < p; j++) { /* Damping floor is applied by apply_damp_floor() */
        double norm2 = 0.0;
        for(size_t i = 0; i < n; i++) {
            double v = gsl_vector_get(w->sw, i) * gsl_matrix_get(w->J, i, j);
            if(!isfinite(v)) {
                return LM_ERROR_JACOBIAN;
            }
            gsl_matrix_set(w->Jw, i, j, v);
            norm2 += v * v;
        }
        gsl_vector_set(w->D, j, sqrt(norm2));
    }
    gsl_blas_dgemv(CblasTrans, 1.0, w->Jw, w->r, 0.0, w->g);
    gsl_matrix_memcpy(w->QR, w->Jw);
    gsl_linalg_QR_decomp(w->QR, w->tau_qr);
    gsl_vector_memcpy(w->qtr, w->r);
    gsl_linalg_QR_QTvec(w->QR, w->tau_qr, w->qtr);
    gsl_matrix_const_view R = gsl_matrix_const_submatrix(w->QR, 0, 0, p, p);
    if(gsl_linalg_tri_rcond(CblasUpper, &R.matrix, &w->info.rcond, w->work) || !isfinite(w->info.rcond)) {
        w->info.rcond = 0.0; /* E.g. a variable has no effect */
    }
    w->info.chisq = w->chisq;
    w->info.n_at_limit = 0;
    for(size_t j = 0; j < p; j++) {
        w->info.n_at_limit += at_limit(w, w->x, j);
    }
    return 0;
}

static void apply_damp_floor(lm_workspace *w, double damp_floor, int damp_max, int first) { /* Insensitive variables are still damped */
    if(damp_max) {
        for(size_t j = 0; j < w->D->size; j++) {
            double d = gsl_vector_get(w->D, j);
            if(first || d > gsl_vector_get(w->D_max, j)) {
                gsl_vector_set(w->D_max, j, d);
            }
            gsl_vector_set(w->D, j, gsl_vector_get(w->D_max, j));
        }
    }
    double d_max = gsl_vector_max(w->D);
    for(size_t j = 0; j < w->D->size; j++) {
        double d = gsl_vector_get(w->D, j);
        double floor = d_max > 0.0 ? damp_floor * d_max : 1.0;
        if(d < floor) {
            gsl_vector_set(w->D, j, floor);
        }
    }
}

static int solve_free(lm_workspace *w, double mu) { /* Minimizes |R delta + c|^2 + mu |D delta|^2 over free variables, others are fixed to d_fixed */
    const size_t p = w->prob.p;
    size_t pf = 0;
    for(size_t j = 0; j < p; j++) {
        pf += w->free_var[j];
        gsl_vector_set(w->delta, j, w->free_var[j] ? 0.0 : w->d_fixed[j]);
    }
    if(pf == 0) {
        return 0;
    }
    gsl_matrix_view M = gsl_matrix_submatrix(w->M, 0, 0, p + pf, pf);
    gsl_vector_view tau = gsl_vector_subvector(w->tau_m, 0, pf);
    gsl_vector_view b = gsl_vector_subvector(w->b, 0, p + pf);
    gsl_vector_view sol = gsl_vector_subvector(w->sol, 0, pf);
    gsl_vector_view res = gsl_vector_subvector(w->res, 0, p + pf);
    gsl_matrix_set_zero(&M.matrix);
    gsl_vector_set_zero(&b.vector);
    size_t k = 0;
    for(size_t j = 0; j < p; j++) {
        if(!w->free_var[j]) {
            continue;
        }
        for(size_t i = 0; i <= j; i++) { /* Column j of R (upper triangular) */
            gsl_matrix_set(&M.matrix, i, k, gsl_matrix_get(w->QR, i, j));
        }
        gsl_matrix_set(&M.matrix, p + k, k, sqrt(mu) * gsl_vector_get(w->D, j));
        k++;
    }
    for(size_t i = 0; i < p; i++) { /* -(c + R delta_fixed) */
        double bi = gsl_vector_get(w->qtr, i);
        for(size_t j = i; j < p; j++) {
            if(!w->free_var[j]) {
                bi += gsl_matrix_get(w->QR, i, j) * w->d_fixed[j];
            }
        }
        gsl_vector_set(&b.vector, i, -bi);
    }
    if(gsl_linalg_QR_decomp(&M.matrix, &tau.vector) || gsl_linalg_QR_lssolve(&M.matrix, &tau.vector, &b.vector, &sol.vector, &res.vector)) {
        return -1;
    }
    k = 0;
    for(size_t j = 0; j < p; j++) {
        if(w->free_var[j]) {
            gsl_vector_set(w->delta, j, gsl_vector_get(&sol.vector, k));
            k++;
        }
    }
    return 0;
}

static int outward(const lm_workspace *w, size_t j, double direction) { /* Moving x_j in direction would leave the bounds */
    double xj = gsl_vector_get(w->x, j);
    return (xj <= lo_of(w, j) && direction < 0.0) || (xj >= hi_of(w, j) && direction > 0.0);
}

static double predicted_reduction(const lm_workspace *w) { /* |c|^2 - |R delta + c|^2 = chisq - |Jw delta + r|^2 */
    const size_t p = w->prob.p;
    double c2 = 0.0, m2 = 0.0;
    for(size_t i = 0; i < p; i++) {
        double ci = gsl_vector_get(w->qtr, i);
        double ri = ci;
        for(size_t j = i; j < p; j++) {
            ri += gsl_matrix_get(w->QR, i, j) * gsl_vector_get(w->delta, j);
        }
        c2 += ci * ci;
        m2 += ri * ri;
    }
    return c2 - m2;
}

static int trial_step(lm_workspace *w, double mu, double bound_fraction, double *pred) { /* Projected step in w->delta, trial point in w->x_trial */
    const size_t p = w->prob.p;
    for(size_t j = 0; j < p; j++) { /* At a bound with descent direction (-g) outward: held */
        w->cross[j] = 0;
        w->free_var[j] = !outward(w, j, -gsl_vector_get(w->g, j));
        w->d_fixed[j] = 0.0;
    }
    for(size_t pass = 0; pass <= p; pass++) { /* Variables whose step would cross a bound are truncated and held, others are solved again */
        if(solve_free(w, mu)) {
            return -1;
        }
        int changed = 0;
        for(size_t j = 0; j < p; j++) {
            if(!w->free_var[j]) {
                continue;
            }
            double xj = gsl_vector_get(w->x, j);
            double dj = gsl_vector_get(w->delta, j);
            int side = (xj + dj < lo_of(w, j)) ? -1 : ((xj + dj > hi_of(w, j)) ? 1 : 0);
            if(!side) {
                continue;
            }
            double bound = side < 0 ? lo_of(w, j) : hi_of(w, j);
            double fraction = (w->cross_prev[j] == side && !approach_only(w, j)) ? 1.0 : bound_fraction; /* Second time in a row: to the bound */
            w->cross[j] = side;
            w->free_var[j] = 0;
            w->d_fixed[j] = fraction * (bound - xj);
            changed = 1;
        }
        if(!changed) {
            break;
        }
    }
    gsl_vector_memcpy(w->x_trial, w->x);
    gsl_vector_add(w->x_trial, w->delta);
    clamp(w, w->x_trial);
    gsl_vector_memcpy(w->delta, w->x_trial);
    gsl_vector_sub(w->delta, w->x); /* Step actually taken */
    *pred = predicted_reduction(w);
    return 0;
}

static int delta_converged(const lm_workspace *w, const lm_params *params) {
    for(size_t j = 0; j < w->prob.p; j++) {
        double offset = params->x_offset ? params->x_offset[j] : 0.0;
        double tolerance = params->xtol * fabs(gsl_vector_get(w->x, j) + offset) + params->xtol * params->xtol;
        if(fabs(gsl_vector_get(w->delta, j)) > tolerance) {
            return 0;
        }
    }
    return 1;
}

static int step_is_zero(const lm_workspace *w) {
    for(size_t j = 0; j < w->prob.p; j++) {
        if(gsl_vector_get(w->delta, j) != 0.0) {
            return 0;
        }
    }
    return 1;
}

static lm_status recalculate_carefully(lm_workspace *w, const lm_params *params, int first) { /* Jacobian at the current point again, its column norms replace those of the earlier one in damping */
    w->info.n_jacobian_retries++;
    lm_status status = at_point(w, 1);
    if(status) {
        return status;
    }
    if(!first) {
        gsl_vector_memcpy(w->D_max, w->D_max_prev);
    }
    apply_damp_floor(w, params->damp_floor, params->damp_max, first);
    return 0;
}

static lm_status give_up(lm_workspace *w, const lm_params *params, size_t n_rejected, size_t n_failed, double increase_last, double pred_last, int progress) { /* Too many consecutive rejections at the current point, also with a carefully calculated Jacobian. Last (smallest) evaluated trial step increased chi squared by increase_last, pred_last was predicted. Progress: earlier steps were accepted. */
    if(n_failed == n_rejected) {
        return LM_ERROR_EVAL;
    }
    if(increase_last > LM_JUMP_RATIO * GSL_MAX_DBL(pred_last, 0.0) && increase_last > 0.0) { /* A smooth model would change by about pred_last */
        w->info.chisq_jump = increase_last;
        return LM_SUCCESS_ROUGH;
    }
    double pred;
    if(!trial_step(w, LM_MU_TINY, params->bound_fraction, &pred) && pred <= params->chisq_tol * w->chisq) {
        return LM_SUCCESS_MINIMUM;
    }
    return progress ? LM_SUCCESS_STALLED : LM_ERROR_NO_PROGRESS;
}

lm_status lm_solve(lm_workspace *w, const lm_params *params, gsl_vector *x) {
    if(!w || !params || !x || x->size != w->prob.p) {
        return LM_ERROR_ALLOC;
    }
    lm_info zero = {0};
    w->info = zero;
    for(size_t j = 0; j < w->prob.p; j++) {
        w->cross_prev[j] = 0;
    }
    gsl_vector_memcpy(w->x, x);
    clamp(w, w->x);
    lm_eval_status s = w->prob.f(w->x, w->f, w->prob.data);
    w->info.n_evals++;
    if(s == LM_EVAL_FATAL) {
        return LM_ERROR_FATAL;
    }
    if(s != LM_EVAL_OK || !residuals_finite(w->f)) {
        return LM_ERROR_INIT;
    }
    lm_status status = at_point(w, 0);
    if(status) {
        gsl_vector_memcpy(x, w->x);
        return status;
    }
    apply_damp_floor(w, params->damp_floor, params->damp_max, 1);
    int careful = 0; /* Jacobian at the current point was calculated carefully, after rejected steps */
    w->info.chisq0 = w->chisq;
    double mu = params->mu_init, nu = 2.0;
    w->info.mu = mu;
    if(w->prob.iter && w->prob.iter(&w->info, w->prob.data)) {
        gsl_vector_memcpy(x, w->x);
        return LM_ERROR_ABORTED;
    }
    status = LM_ERROR_MAXITER;
    for(size_t iter = 1; iter <= params->maxiter; iter++) {
        size_t n_rejected = 0, n_failed = 0;
        double chisq_trial = 0.0;
        double pred_last = 0.0, increase_last = 0.0; /* Last evaluated trial step */
        while(1) {
            double pred;
            if(trial_step(w, mu, params->bound_fraction, &pred)) {
                status = LM_ERROR_NO_PROGRESS;
                goto done;
            }
            if(step_is_zero(w)) { /* All variables that could reduce chi squared are at bounds */
                status = LM_SUCCESS_MINIMUM;
                goto done;
            }
            int accepted = 0;
            s = w->prob.f(w->x_trial, w->f_trial, w->prob.data);
            w->info.n_evals++;
            if(s == LM_EVAL_FATAL) {
                status = LM_ERROR_FATAL;
                goto done;
            }
            if(s != LM_EVAL_OK || !residuals_finite(w->f_trial)) {
                n_failed++;
                pred_last = increase_last = 0.0;
            } else {
                chisq_trial = weighted_chisq(w, w->f_trial);
                pred_last = pred;
                increase_last = chisq_trial - w->chisq;
                double rho = pred > 0.0 ? (w->chisq - chisq_trial) / pred : -1.0;
                if(rho > params->rho_min) {
                    mu *= fmax(1.0 / 3.0, 1.0 - pow(2.0 * rho - 1.0, 3));
                    nu = 2.0;
                    accepted = 1;
                }
            }
            if(accepted) {
                break;
            }
            n_rejected++;
            mu *= nu;
            nu *= 2.0;
            if(n_rejected >= params->max_rejects || mu > params->mu_max) {
                if(n_failed < n_rejected && !careful) { /* Jacobian may be wrong, e.g. a jump of the model inside the difference step */
                    careful = 1;
                    status = recalculate_carefully(w, params, iter == 1);
                    if(status) {
                        goto done;
                    }
                    mu = params->mu_init; /* Damping of the earlier Jacobian is not relevant */
                    nu = 2.0;
                    n_rejected = 0;
                    n_failed = 0;
                    continue;
                }
                status = give_up(w, params, n_rejected, n_failed, increase_last, pred_last, iter > 1);
                goto done;
            }
        }
        double chisq_old = w->chisq;
        int *tmp = w->cross_prev;
        w->cross_prev = w->cross;
        w->cross = tmp;
        gsl_vector_swap(w->x, w->x_trial);
        gsl_vector_swap(w->f, w->f_trial);
        gsl_vector_memcpy(w->D_max_prev, w->D_max);
        const int step_careful = careful;
        careful = 0;
        status = at_point(w, careful);
        if(status) {
            goto done;
        }
        apply_damp_floor(w, params->damp_floor, params->damp_max, 0);
        w->info.iter = iter;
        w->info.mu = mu;
        w->info.n_rejected = n_rejected;
        w->info.n_failed = n_failed;
        if(w->prob.iter && w->prob.iter(&w->info, w->prob.data)) {
            status = LM_ERROR_ABORTED;
            goto done;
        }
        const int small_delta = delta_converged(w, params); /* w->delta is still the accepted step */
        const int small_change = chisq_old > 0.0 && (chisq_old - w->chisq) / chisq_old < params->chisq_tol;
        if(small_delta || small_change) {
            if(mu <= params->mu_init || step_careful) {
                status = small_delta ? LM_SUCCESS_DELTA : LM_SUCCESS_CHISQ;
                goto done;
            }
            careful = 1; /* With strong damping (e.g. a wrong Jacobian), a small step is not convergence. One more step from a careful Jacobian decides. */
            status = recalculate_carefully(w, params, 0);
            if(status) {
                goto done;
            }
            mu = params->mu_init;
            nu = 2.0;
        }
        status = LM_ERROR_MAXITER;
    }
done:
    gsl_vector_memcpy(x, w->x);
    return status;
}

const gsl_vector *lm_residual(const lm_workspace *w) {
    return w->r;
}

const gsl_matrix *lm_jacobian(const lm_workspace *w) {
    return w->Jw;
}

const lm_info *lm_get_info(const lm_workspace *w) {
    return &w->info;
}

int lm_at_limit(const lm_workspace *w, size_t j) {
    return j < w->prob.p && at_limit(w, w->x, j);
}

const char *lm_status_str(lm_status status) {
    switch(status) {
        case LM_SUCCESS_DELTA:
            return "step size below tolerance";
        case LM_SUCCESS_CHISQ:
            return "chi squared change below tolerance";
        case LM_SUCCESS_MINIMUM:
            return "minimum found (no further reduction of chi squared possible)";
        case LM_SUCCESS_ROUGH:
            return "minimum within the accuracy of the model (chi squared increases also for vanishingly small steps)";
        case LM_SUCCESS_STALLED:
            return "steps were rejected although chi squared should decrease, also with a carefully calculated Jacobian";
        case LM_ERROR_MAXITER:
            return "maximum number of iterations reached";
        case LM_ERROR_NO_PROGRESS:
            return "steps were rejected although chi squared should decrease";
        case LM_ERROR_EVAL:
            return "trial points could not be evaluated";
        case LM_ERROR_INIT:
            return "starting point could not be evaluated";
        case LM_ERROR_JACOBIAN:
            return "Jacobian could not be evaluated";
        case LM_ERROR_FATAL:
            return "evaluation failed fatally";
        case LM_ERROR_ABORTED:
            return "aborted";
        case LM_ERROR_ALLOC:
            return "allocation or argument error";
    }
    return "unknown";
}
