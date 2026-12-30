/*

    Jaakko's Backscattering Simulator (JaBS)
    Copyright (C) 2021 - 2026 Jaakko Julin

    This program is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    See LICENSE.txt for the full license.

 */

#include <stdio.h>
#include <math.h>
#include "lm.h"

static int n_fail = 0;
static int n_pass = 0;

#define CHECK(cond) do { if(cond) { n_pass++; } else { n_fail++; fprintf(stderr, "%s:%i: CHECK failed: %s\n", __FILE__, __LINE__, #cond); } } while(0)
#define CHECK_NEAR(a, b, tol) do { double _a = (a), _b = (b); if(fabs(_a - _b) <= (tol)) { n_pass++; } else { n_fail++; fprintf(stderr, "%s:%i: CHECK_NEAR failed: %s = %.15g, expected %.15g\n", __FILE__, __LINE__, #a, _a, _b); } } while(0)
#define CHECK_STATUS(s, expected) do { lm_status _s = (s); if(_s == (expected)) { n_pass++; } else { n_fail++; fprintf(stderr, "%s:%i: status %i (%s), expected %s\n", __FILE__, __LINE__, _s, lm_status_str(_s), #expected); } } while(0)

static int is_success(lm_status s) {
    return s > 0;
}

/* Rosenbrock: f1 = 10 (x2 - x1^2), f2 = 1 - x1, minimum at (1, 1) */
static lm_eval_status rosenbrock_f(const gsl_vector *x, gsl_vector *f, void *data) {
    (void) data;
    double x1 = gsl_vector_get(x, 0), x2 = gsl_vector_get(x, 1);
    gsl_vector_set(f, 0, 10.0 * (x2 - x1 * x1));
    gsl_vector_set(f, 1, 1.0 - x1);
    return LM_EVAL_OK;
}

static lm_eval_status rosenbrock_df(const gsl_vector *x, gsl_matrix *J, size_t retry, void *data) {
    (void) retry;
    (void) data;
    gsl_matrix_set(J, 0, 0, -20.0 * gsl_vector_get(x, 0));
    gsl_matrix_set(J, 0, 1, 10.0);
    gsl_matrix_set(J, 1, 0, -1.0);
    gsl_matrix_set(J, 1, 1, 0.0);
    return LM_EVAL_OK;
}

static void test_rosenbrock(void) {
    lm_problem prob = {.n = 2, .p = 2, .f = rosenbrock_f, .df = rosenbrock_df};
    lm_workspace *w = lm_alloc(&prob);
    CHECK(w != NULL);
    gsl_vector *x = gsl_vector_alloc(2);
    gsl_vector_set(x, 0, -1.2);
    gsl_vector_set(x, 1, 1.0);
    lm_params params = lm_params_default();
    params.xtol = 1e-10;
    params.chisq_tol = 0.0;
    lm_status s = lm_solve(w, &params, x);
    CHECK(is_success(s));
    CHECK_NEAR(gsl_vector_get(x, 0), 1.0, 1e-6);
    CHECK_NEAR(gsl_vector_get(x, 1), 1.0, 1e-6);
    CHECK(lm_get_info(w)->chisq < 1e-12);
    gsl_vector_free(x);
    lm_free(w);
}

/* y = A exp(-lambda t) + b, 40 points, exact data */
#define EXP_N 40
static const double exp_true[3] = {5.0, 0.4, 1.0};

static double exp_model(const double *p, double t) {
    return p[0] * exp(-p[1] * t) + p[2];
}

static lm_eval_status exp_f(const gsl_vector *x, gsl_vector *f, void *data) {
    (void) data;
    double p[3] = {gsl_vector_get(x, 0), gsl_vector_get(x, 1), gsl_vector_get(x, 2)};
    for(size_t i = 0; i < EXP_N; i++) {
        double t = 0.25 * i;
        gsl_vector_set(f, i, exp_model(p, t) - exp_model(exp_true, t));
    }
    return LM_EVAL_OK;
}

static lm_eval_status exp_df(const gsl_vector *x, gsl_matrix *J, size_t retry, void *data) {
    (void) retry;
    (void) data;
    double A = gsl_vector_get(x, 0), lambda = gsl_vector_get(x, 1);
    for(size_t i = 0; i < EXP_N; i++) {
        double t = 0.25 * i, e = exp(-lambda * t);
        gsl_matrix_set(J, i, 0, e);
        gsl_matrix_set(J, i, 1, -t * A * e);
        gsl_matrix_set(J, i, 2, 1.0);
    }
    return LM_EVAL_OK;
}

static void test_exponential(void) {
    double weights[EXP_N];
    for(size_t i = 0; i < EXP_N; i++) {
        weights[i] = 1.0 / (1.0 + i); /* Weights must not change an exact solution */
    }
    lm_problem prob = {.n = EXP_N, .p = 3, .f = exp_f, .df = exp_df, .weights = weights};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(3);
    gsl_vector_set(x, 0, 1.0);
    gsl_vector_set(x, 1, 2.0);
    gsl_vector_set(x, 2, 0.0);
    lm_params params = lm_params_default();
    params.xtol = 1e-10;
    params.chisq_tol = 0.0;
    lm_status s = lm_solve(w, &params, x);
    CHECK(is_success(s));
    for(size_t j = 0; j < 3; j++) {
        CHECK_NEAR(gsl_vector_get(x, j), exp_true[j], 1e-6);
    }
    gsl_vector_free(x);
    lm_free(w);
}

static void test_exponential_bound(void) { /* b <= 0.5, the solution is at the bound */
    double lo[3] = {-INFINITY, 0.0, -INFINITY};
    double hi[3] = {INFINITY, INFINITY, 0.5};
    lm_problem prob = {.n = EXP_N, .p = 3, .f = exp_f, .df = exp_df, .lo = lo, .hi = hi};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(3);
    gsl_vector_set(x, 0, 1.0);
    gsl_vector_set(x, 1, 2.0);
    gsl_vector_set(x, 2, 0.0);
    lm_params params = lm_params_default();
    lm_status s = lm_solve(w, &params, x);
    CHECK(is_success(s));
    CHECK(gsl_vector_get(x, 2) == 0.5);
    CHECK(lm_at_limit(w, 2));
    CHECK(!lm_at_limit(w, 0));
    CHECK(gsl_vector_get(x, 1) > 0.0);
    CHECK(lm_get_info(w)->n_at_limit == 1);
    CHECK(lm_get_info(w)->iter < 20); /* Lands on the bound when it is crossed twice in a row */
    gsl_vector_free(x);
    lm_free(w);
}

static void test_exponential_approach_only(void) { /* Same, but b must not land on the bound (degenerate model there) */
    double lo[3] = {-INFINITY, 0.0, -INFINITY};
    double hi[3] = {INFINITY, INFINITY, 0.5};
    int approach_only[3] = {0, 0, 1};
    lm_problem prob = {.n = EXP_N, .p = 3, .f = exp_f, .df = exp_df, .lo = lo, .hi = hi, .approach_only = approach_only};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(3);
    gsl_vector_set(x, 0, 1.0);
    gsl_vector_set(x, 1, 2.0);
    gsl_vector_set(x, 2, 0.0);
    lm_params params = lm_params_default();
    lm_status s = lm_solve(w, &params, x);
    CHECK(is_success(s));
    CHECK(gsl_vector_get(x, 2) < 0.5);
    CHECK_NEAR(gsl_vector_get(x, 2), 0.5, 1e-3);
    CHECK(!lm_at_limit(w, 2));
    CHECK(lm_get_info(w)->iter < 40);
    gsl_vector_free(x);
    lm_free(w);
}

/* f = x - 5 with x <= 3, starting at the bound: no step possible */
static lm_eval_status linear_f(const gsl_vector *x, gsl_vector *f, void *data) {
    (void) data;
    gsl_vector_set(f, 0, gsl_vector_get(x, 0) - 5.0);
    return LM_EVAL_OK;
}

static lm_eval_status linear_df(const gsl_vector *x, gsl_matrix *J, size_t retry, void *data) {
    (void) retry;
    (void) x;
    (void) data;
    gsl_matrix_set(J, 0, 0, 1.0);
    return LM_EVAL_OK;
}

static void test_start_at_bound(void) {
    double hi[1] = {3.0};
    lm_problem prob = {.n = 1, .p = 1, .f = linear_f, .df = linear_df, .hi = hi};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(1);
    gsl_vector_set(x, 0, 10.0); /* Outside, moved to the bound */
    lm_params params = lm_params_default();
    lm_status s = lm_solve(w, &params, x);
    CHECK_STATUS(s, LM_SUCCESS_MINIMUM);
    CHECK(gsl_vector_get(x, 0) == 3.0);
    CHECK(lm_at_limit(w, 0));
    CHECK(lm_get_info(w)->n_evals == 1);
    gsl_vector_free(x);
    lm_free(w);
}

/* f = log(x) - log(2), can not be evaluated for x <= 0. Gauss-Newton step from x = 20 goes to x = -26. */
typedef struct {
    size_t n_failed_seen;
    size_t n_accept;
    double last_accepted;
} fail_data;

static lm_eval_status log_f(const gsl_vector *x, gsl_vector *f, void *data) {
    (void) data;
    double x0 = gsl_vector_get(x, 0);
    if(x0 <= 0.0) {
        return LM_EVAL_FAILED;
    }
    gsl_vector_set(f, 0, log(x0) - log(2.0));
    return LM_EVAL_OK;
}

static lm_eval_status log_df(const gsl_vector *x, gsl_matrix *J, size_t retry, void *data) {
    (void) retry;
    fail_data *d = data;
    CHECK(gsl_vector_get(x, 0) == d->last_accepted); /* Jacobian only at accepted points */
    gsl_matrix_set(J, 0, 0, 1.0 / gsl_vector_get(x, 0));
    return LM_EVAL_OK;
}

static void log_accept(const gsl_vector *x, const gsl_vector *f, void *data) {
    (void) f;
    fail_data *d = data;
    d->n_accept++;
    d->last_accepted = gsl_vector_get(x, 0);
}

static int log_iter(const lm_info *info, void *data) {
    fail_data *d = data;
    d->n_failed_seen += info->n_failed;
    return 0;
}

static void test_failing_region(void) {
    fail_data d = {0};
    lm_problem prob = {.n = 1, .p = 1, .f = log_f, .df = log_df, .accept = log_accept, .iter = log_iter, .data = &d};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(1);
    gsl_vector_set(x, 0, 20.0);
    lm_params params = lm_params_default();
    params.mu_init = 1e-12; /* First trial is the Gauss-Newton step */
    params.xtol = 1e-10;
    params.chisq_tol = 0.0;
    lm_status s = lm_solve(w, &params, x);
    CHECK(is_success(s));
    CHECK_NEAR(gsl_vector_get(x, 0), 2.0, 1e-8);
    CHECK(d.n_failed_seen >= 1);
    CHECK(d.n_accept == lm_get_info(w)->iter + 1);
    gsl_vector_free(x);
    lm_free(w);
}

static lm_eval_status log_f_always_fails(const gsl_vector *x, gsl_vector *f, void *data) {
    (void) data;
    if(gsl_vector_get(x, 0) != 20.0) {
        return LM_EVAL_FAILED;
    }
    return log_f(x, f, data);
}

static void test_evaluation_fails(void) {
    fail_data d = {0};
    lm_problem prob = {.n = 1, .p = 1, .f = log_f_always_fails, .df = log_df, .accept = log_accept, .data = &d};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(1);
    gsl_vector_set(x, 0, 20.0);
    lm_params params = lm_params_default();
    lm_status s = lm_solve(w, &params, x);
    CHECK_STATUS(s, LM_ERROR_EVAL);
    CHECK(gsl_vector_get(x, 0) == 20.0); /* Last accepted point */
    CHECK(lm_get_info(w)->n_evals >= 2 && lm_get_info(w)->n_evals <= 1 + params.max_rejects); /* mu_max may be reached first */
    gsl_vector_set(x, 0, -1.0);
    CHECK_STATUS(lm_solve(w, &params, x), LM_ERROR_INIT);
    gsl_vector_free(x);
    lm_free(w);
}

/* Jacobian with the wrong sign: every step increases chi squared, also small ones */
static lm_eval_status wrong_df(const gsl_vector *x, gsl_matrix *J, size_t retry, void *data) {
    (void) retry;
    (void) data;
    gsl_matrix_set(J, 0, 0, -1.0 / gsl_vector_get(x, 0));
    return LM_EVAL_OK;
}

static void test_no_progress(void) {
    lm_problem prob = {.n = 1, .p = 1, .f = log_f, .df = wrong_df};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(1);
    gsl_vector_set(x, 0, 20.0);
    lm_params params = lm_params_default();
    lm_status s = lm_solve(w, &params, x);
    CHECK_STATUS(s, LM_ERROR_NO_PROGRESS);
    CHECK(gsl_vector_get(x, 0) == 20.0);
    gsl_vector_free(x);
    lm_free(w);
}

/* Wrong sign, except when the Jacobian is calculated again after rejected steps */
static lm_eval_status wrong_unless_retry_df(const gsl_vector *x, gsl_matrix *J, size_t retry, void *data) {
    (void) data;
    gsl_matrix_set(J, 0, 0, (retry ? 1.0 : -1.0) / gsl_vector_get(x, 0));
    return LM_EVAL_OK;
}

static void test_jacobian_retry(void) {
    lm_problem prob = {.n = 1, .p = 1, .f = log_f, .df = wrong_unless_retry_df};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(1);
    gsl_vector_set(x, 0, 20.0);
    lm_params params = lm_params_default();
    lm_status s = lm_solve(w, &params, x);
    CHECK(is_success(s));
    CHECK_NEAR(gsl_vector_get(x, 0), 2.0, 1e-3);
    CHECK(lm_get_info(w)->n_jacobian_retries > 0);
    params.max_jacobian_retries = 0;
    gsl_vector_set(x, 0, 20.0);
    CHECK_STATUS(lm_solve(w, &params, x), LM_ERROR_NO_PROGRESS);
    gsl_vector_free(x);
    lm_free(w);
}

/* f1 = x - 2, f2 is 10 except at x = 2.5 exactly (a narrow dip of the model, Jacobian does not see it) */
static lm_eval_status dip_f(const gsl_vector *x, gsl_vector *f, void *data) {
    (void) data;
    double x0 = gsl_vector_get(x, 0);
    gsl_vector_set(f, 0, x0 - 2.0);
    gsl_vector_set(f, 1, x0 == 2.5 ? 0.0 : 10.0);
    return LM_EVAL_OK;
}

static lm_eval_status dip_df(const gsl_vector *x, gsl_matrix *J, size_t retry, void *data) {
    (void) x;
    (void) retry;
    (void) data;
    gsl_matrix_set(J, 0, 0, 1.0);
    gsl_matrix_set(J, 1, 0, 0.0);
    return LM_EVAL_OK;
}

static void test_dip(void) {
    lm_problem prob = {.n = 2, .p = 1, .f = dip_f, .df = dip_df};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(1);
    gsl_vector_set(x, 0, 2.5);
    lm_params params = lm_params_default();
    CHECK_STATUS(lm_solve(w, &params, x), LM_SUCCESS_ROUGH);
    CHECK(gsl_vector_get(x, 0) == 2.5);
    CHECK_NEAR(lm_get_info(w)->chisq_jump, 100.0, 1e-3);
    gsl_vector_free(x);
    lm_free(w);
}

static int abort_iter(const lm_info *info, void *data) {
    (void) data;
    return info->iter >= 2;
}

static lm_eval_status fatal_f(const gsl_vector *x, gsl_vector *f, void *data) {
    (void) data;
    if(gsl_vector_get(x, 0) != -1.2) {
        return LM_EVAL_FATAL;
    }
    return rosenbrock_f(x, f, data);
}

static void test_abort(void) {
    lm_problem prob = {.n = 2, .p = 2, .f = rosenbrock_f, .df = rosenbrock_df, .iter = abort_iter};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(2);
    gsl_vector_set(x, 0, -1.2);
    gsl_vector_set(x, 1, 1.0);
    lm_params params = lm_params_default();
    CHECK_STATUS(lm_solve(w, &params, x), LM_ERROR_ABORTED);
    CHECK(lm_get_info(w)->iter == 2);
    lm_free(w);
    prob.f = fatal_f;
    prob.iter = NULL;
    w = lm_alloc(&prob);
    gsl_vector_set(x, 0, -1.2);
    gsl_vector_set(x, 1, 1.0);
    CHECK_STATUS(lm_solve(w, &params, x), LM_ERROR_FATAL);
    CHECK(gsl_vector_get(x, 0) == -1.2);
    gsl_vector_free(x);
    lm_free(w);
}

static void test_maxiter(void) {
    lm_problem prob = {.n = 2, .p = 2, .f = rosenbrock_f, .df = rosenbrock_df};
    lm_workspace *w = lm_alloc(&prob);
    gsl_vector *x = gsl_vector_alloc(2);
    gsl_vector_set(x, 0, -1.2);
    gsl_vector_set(x, 1, 1.0);
    lm_params params = lm_params_default();
    params.maxiter = 2;
    params.chisq_tol = 0.0;
    params.xtol = 0.0;
    CHECK_STATUS(lm_solve(w, &params, x), LM_ERROR_MAXITER);
    CHECK(lm_get_info(w)->iter == 2);
    gsl_vector_free(x);
    lm_free(w);
}

int main(void) {
    test_rosenbrock();
    test_exponential();
    test_exponential_bound();
    test_exponential_approach_only();
    test_start_at_bound();
    test_failing_region();
    test_evaluation_fails();
    test_no_progress();
    test_jacobian_retry();
    test_dip();
    test_abort();
    test_maxiter();
    fprintf(stderr, "%i checks passed, %i failed.\n", n_pass, n_fail);
    return n_fail ? 1 : 0;
}
