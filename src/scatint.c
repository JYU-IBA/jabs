#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <jibal.h>
#include <jibal_units.h>
#include <jibal_phys.h>
#include <jibal_kin.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_roots.h>
#include <gsl/gsl_integration.h>
#include "jabs_debug.h"
#include "nlh.h"
#include "scatint.h"

double scatint_sigma(scatint_params *p) {
    if(s_seek(p, p->theta_cm)) {
        DEBUGSTR("Did not work.");
        return 0.0;
    }
    if(cs(p)) {
        DEBUGSTR("Could not calculate cross section.");
        return 0.0;
    }
    return p->sigma_lab * p->ik_scaling;
}

double scatint_sigma_lab(scatint_params *p, double E_lab, double theta_lab) { /* This can be called after scatint_init(), returns lab cross section or zero on failure */
    if(!p) {
        return 0.0;
    }
    scatint_set_theta(p, theta_lab);
    scatint_set_energy(p, E_lab);
    return scatint_sigma(p);
}

int main_scatint(int argc, char **argv) {
    if(argc < 5) {
        fprintf(stderr, "Wrong number of arguments! Usage: scatint <incident> <target isotope> <lab angle> <energy>\n");
        return EXIT_FAILURE;
    }
    jibal *jibal = jibal_init(NULL);
    if(jibal->error) {
        fprintf(stderr, "Initializing JIBAL failed with error code: %i (%s)\n", jibal->error,
                jibal_error_string(jibal->error));
        return EXIT_FAILURE;
    }

    const jibal_isotope *incident = jibal_isotope_find(jibal->isotopes, argv[1], 0, 0);
    if(!incident) {
        fprintf(stderr, "There is no isotope %s in my database.\n", argv[1]);
        return -1;
    }
    const jibal_isotope *target = jibal_isotope_find(jibal->isotopes, argv[2], 0, 0);
    if(!target) {
        fprintf(stderr, "There is no isotope %s in my database.\n", argv[2]);
        return -1;
    }
    fprintf(stderr, "Z1 = %i\nZ2 = %i\n", incident->Z, target->Z);

    double theta = jibal_get_val(jibal->units, JIBAL_UNIT_TYPE_ANGLE, argv[3]);
    fprintf(stderr, "theta = %g deg\n", theta/C_DEG);
    if(theta < 0.0 || theta > C_PI) {
        fprintf(stderr, "Scattering angle must be between 0 and 180 degrees. You gave %g deg.\n", theta/C_DEG);
        return EXIT_FAILURE;
    }

    double E = jibal_get_val(jibal->units, JIBAL_UNIT_TYPE_ENERGY, argv[4]);
    fprintf(stderr, "E_lab = %g keV\n", E/C_KEV);
    if(E < 1.0*C_EV) {
        fprintf(stderr, "Energy must be above zero.\n");
        return EXIT_FAILURE;
    }
    if(E > 1.0e9 * C_EV) {
        fprintf(stderr, "Are you sure about your energy units? You gave %g MeV.\n", E/C_MEV);
        return EXIT_FAILURE;
    }

    potential_type pt = POTENTIAL_UNIVERSAL; /* Default */

    if(argc > 5) {
        if(strcmp(argv[5], "Andersen") == 0) {
            pt = POTENTIAL_ANDERSEN;
        } else if(strcmp(argv[5], "Rutherford") == 0) {
            pt = POTENTIAL_RUTHERFORD;
        } else if(strcmp(argv[5], "Bohr") == 0) {
            pt = POTENTIAL_BOHR;
        }
    }

    size_t n_params = 3;
    scatint_params **params = calloc(n_params, sizeof(scatint_params *));
    params[0] = scatint_init(REACTION_RBS, pt, incident, target);
    params[1] = scatint_init(REACTION_RBS_ALT, pt, incident, target);
    params[2] = scatint_init(REACTION_ERD, pt, incident, target);

    double theta_max = asin(target->mass/incident->mass);
    if(incident->mass >= target->mass) { /* Print maximum scattering angle for convenience. */
        fprintf(stderr, "theta_max = %g deg\n", theta_max/C_DEG);
    }

    for(size_t i_p = 0; i_p < n_params; i_p++) {
        scatint_params *p = params[i_p];
        fprintf(stderr, "\nReaction: %s\n",scatint_reaction_name(p->rt));
        scatint_set_energy(p, E);
        scatint_set_theta(p, theta);
        if(!scatint_has_solution(p)) {
            fprintf(stderr, "No solution.\n");
            continue;
        }
        print_cs(p, TRUE);
    }

    for(size_t i_p = 0; i_p < n_params; i_p++) {
        scatint_params_free(params[i_p]);
    }
    free(params);
    return EXIT_SUCCESS;
}

double potential_universal(const scatint_params *p, double x) {
    return 0.1818*exp(-3.2*(x)) +  0.5099*exp(-0.9423*(x)) + 0.2802*exp(-0.4029*(x)) + 0.02817*exp(-0.2016*(x));
}

double potential_test(const scatint_params *p, double x) {
    return 0.1818*exp(-3.2*(x)) +  0.5099*exp(-0.9423*(x)) + 0.2802*exp(-0.4029*(x)) + 0.02817*exp(-0.2016*(x));
}

double potential_andersen(const scatint_params *p, double x) {
    if(x < 1.0/1.586) {
        return 1.0 - 1.586 * x;
    } else {
        return 0.0;
    }
}

double potential_rutherford(const scatint_params *p, double x) { /* Good old Coulomb */
    (void) x;
    return 1.0;
}

double potential_thomas_fermi_sommerfeld(const scatint_params *p, double x) { /* Sommerfeld approximation of Thomas-Fermi screening function */
    const double alpha = 5.2414828; /* 12^(2/3) */
    const double beta = 0.8034;
    const double gamma = 3.734;
    return pow(1.0 + pow(x / alpha, beta), -1.0 * gamma);
}

double potential_bohr(const scatint_params *p, double x) {
    return exp(-(x));
}

double potential_nlh(const scatint_params *p, double x) {
    const nlhcoeff *nlh = nlh_coeffs(p->Z1, p->Z2);
    return nlh->a1*exp(-nlh->b1*x) + nlh->a2*exp(-nlh->b2*x) + nlh->a3*exp(-nlh->b3*x);
}

double apsis_f (double x, void *p) {
    scatint_params * params = (scatint_params *)p;
    double s = (params->s);
    double E_rel = (params->E_rel);
    double out = 1.0 - (s*s)/(x*x) - params->potential(params, x) / x / E_rel;
//    fprintf(stderr, "apsis_f(s = %g, E_rel = %g, r = %g) = %g\n", s, E_rel, x, out); 
    return out;
}


int apsis(scatint_params *params) { /* Distance of closest approach R (root of apsis_f), relative accuracy APSIS_ACCURACY */
    gsl_function F;
    F.function = &apsis_f;
    F.params = params;
    double x_lo = IMPACT_MIN, x_hi = IMPACT_MAX;
    gsl_root_fsolver *solver = gsl_root_fsolver_alloc(gsl_root_fsolver_brent);
    if(!solver) {
        params->R = -1.0;
        return EXIT_FAILURE;
    }
    gsl_set_error_handler_off();
    int status = gsl_root_fsolver_set(solver, &F, x_lo, x_hi);
    double r = 0.0;
    for(int iter = 0; status == GSL_SUCCESS || status == GSL_CONTINUE; iter++) {
        if(iter == APSIS_ITER_MAX) {
            status = GSL_EMAXITER;
            break;
        }
        status = gsl_root_fsolver_iterate(solver);
        if(status) {
            break;
        }
        r = gsl_root_fsolver_root(solver);
        x_lo = gsl_root_fsolver_x_lower(solver);
        x_hi = gsl_root_fsolver_x_upper(solver);
        status = gsl_root_test_interval(x_lo, x_hi, 0.0, APSIS_ACCURACY);
        if(status == GSL_SUCCESS) {
            break;
        }
    }
    gsl_root_fsolver_free(solver);
    if(status != GSL_SUCCESS) {
        DEBUGMSG("Apsis not found, status %i (%s).", status, gsl_strerror(status));
        params->R = -1.0;
        return EXIT_FAILURE;
    }
    params->R = r;
    return EXIT_SUCCESS;
}

double scat_theta_f(double t, void *params) { /* Integrand of the scattering angle with y = R/r = 1 - t^2, nonsingular in [0, 1] */
    const scatint_params *p = (const scatint_params *) params;
    if(t < SCATINT_T_MIN) { /* g ~ t^2 is calculated with cancellation near t = 0, but the integrand is constant to O(t^2) there */
        t = SCATINT_T_MIN;
    }
    const double y = 1.0 - t * t;
    const double sR = p->s / p->R;
    const double v_R = p->potential(p, p->R); /* g(y) = apsis_f(R/y) - apsis_f(R), written so that terms vanishing at y = 1 do not cancel against 1 */
    const double yv = y > 0.0 ? y * p->potential(p, p->R / y) : 0.0;
    const double g = sR * sR * t * t * (2.0 - t * t) + (v_R - yv) / (p->R * p->E_rel);
    if(g <= 0.0) {
        return 0.0;
    }
    return 2.0 * t / sqrt(g);
}

int calc_scattering_angle(scatint_params *params) { /* theta_cm = pi - 2 s int_R^inf dr / (r^2 sqrt(apsis_f(r))) = pi - (2 s / R) int_0^1 scat_theta_f(t) dt */
    double result, error;
    gsl_function F;
    F.function = &scat_theta_f;
    F.params = params;
    if(apsis(params)) {
        DEBUGSTR("Could not calculate apsis.");
        return EXIT_FAILURE;
    }
    double pts[5]; /* Breakpoints where r = R/y is 1/100, 1/10 and 1 screening lengths, the potential varies there and the region is small (in t) when R is small */
    size_t n_pts = 0;
    pts[n_pts++] = 0.0;
    for(double k = 100.0; k >= 1.0; k /= 10.0) {
        const double y = k * params->R;
        if(y < 0.5) {
            pts[n_pts++] = sqrt(1.0 - y);
        }
    }
    pts[n_pts++] = 1.0;
    gsl_set_error_handler_off();
    int status = gsl_integration_qagp(&F, pts, n_pts, 0.0, params->accuracy, params->w->limit, params->w, &result, &error);
    if(status == GSL_EROUND && error < SCATINT_ROUNDOFF_ACCEPT * fabs(result)) { /* Roundoff prevents reaching the requested accuracy, but the result is accurate enough */
        status = 0;
    }
    DEBUGVERBOSEMSG("result          = % .18f", result);
    DEBUGVERBOSEMSG("estimated error = %.18f", error);
    DEBUGVERBOSEMSG("intervals       = %zu", params->w->size);
    params->theta_cm = C_PI - 2.0 * params->s / params->R * result;
    return status;
}

int cs(scatint_params *p) {
    DEBUGVERBOSEMSG("E_cm = %g keV", p->E_cm/C_KEV);
    DEBUGVERBOSEMSG("E_rel = %g", p->E_rel);
    DEBUGVERBOSEMSG("a = %g (%g angstrom)", p->a, p->a/ C_ANGSTROM);
    DEBUGVERBOSEMSG("c = %g (%g keV)", p->c, p->c/C_KEV);

    if(calc_scattering_angle(p)) {
        DEBUGSTR("Failed to calculate angle.");
        return EXIT_FAILURE;
    }
    scatint_params p1 = *p, p2 = *p; /* Central difference d(s^2)/d(cos theta). Relative step SCATINT_DERIVATIVE_STEP: a small step amplifies the error of the scattering angle (integral), which is large relative to small angles. */
    p1.s = p->s * (1.0 - SCATINT_DERIVATIVE_STEP);
    p2.s = p->s * (1.0 + SCATINT_DERIVATIVE_STEP);
    if(calc_scattering_angle(&p1) || calc_scattering_angle(&p2)) {
        DEBUGSTR("Failed to calculate angle (with difference).");
        return EXIT_FAILURE;
    }
    double cos_theta_cm_delta = cos(p2.theta_cm) - cos(p1.theta_cm);
    double sigma_cm = 2.0 * C_PI * (pow2(p2.s)-pow2(p1.s))/cos_theta_cm_delta; /* TODO: this is positive diff */
    sigma_cm *= p->a * p->a / (4.0 * C_PI);
    double theta_lab = atan2(sin(p->theta_cm), (cos(p->theta_cm) + p->m12));
    DEBUGVERBOSEMSG("Sigma conversion from C.M to lab is %g", p->sigma_lab_to_cm_ratio);
    double sigma_lab = fabs(p->sigma_lab_to_cm_ratio * sigma_cm);
    DEBUGVERBOSEMSG("theta_cm = %g (%.5lf deg)\n", p->theta_cm, p->theta_cm/C_DEG);
    DEBUGVERBOSEMSG("ratio %g", p->sigma_lab_to_cm_ratio);
    DEBUGVERBOSEMSG("Diff. scatt. cross-section = %g", sigma_cm);
    DEBUGVERBOSEMSG("In other units = %g mb/sr (C.M.)", sigma_cm / C_MB_SR);
    DEBUGVERBOSEMSG("Cross section (lab) = %g mb/sr", sigma_lab / C_MB_SR);
    DEBUGVERBOSEMSG("theta_lab = %g (%g deg)", theta_lab, 180.0*theta_lab/C_PI);
    p->theta_lab = theta_lab;
    p->sigma_lab = sigma_lab;
    p->sigma_cm = sigma_cm;
    return EXIT_SUCCESS;
}


scatint_params *scatint_init(reaction_type rt, potential_type pt, const jibal_isotope *incident, const jibal_isotope *target) {
    if(!incident || !target) {
        return NULL;
    }
    scatint_params *p = calloc(1, sizeof(scatint_params));
    p->rt = rt;
    p->pt = pt;
    if(rt == REACTION_ERD) { /* ERD will be done with inverse kinematics */
        p->incident = target;
        p->target = incident;
    } else if(rt == REACTION_RBS || rt == REACTION_RBS_ALT){
        p->incident = incident;
        p->target = target;
    } else {
        jabs_message(MSG_ERROR, "Can not calculate cross sections using a scattering integral solver for reaction type %s.", reaction_type_to_string(rt));
        free(p);
        return NULL;
    }
    p->a = scatint_screening_length(pt, incident->Z, target->Z);
    switch(p->pt) {
        case POTENTIAL_BOHR:
            p->potential = potential_bohr;
            break;
        case POTENTIAL_UNIVERSAL:
            p->potential = potential_universal;
            break;
        case POTENTIAL_TEST:
            p->potential = potential_test;
            break;
        case POTENTIAL_ANDERSEN:
            p->potential = potential_andersen;
            break;
        case POTENTIAL_RUTHERFORD:
            p->potential = potential_rutherford;
            break;
        case POTENTIAL_TF_SOMMERFELD:
            p->potential = potential_thomas_fermi_sommerfeld;
            break;
        case POTENTIAL_NLH:
            p->potential = potential_nlh;
            break;
        case POTENTIAL_NONE:
        default:
            p->potential = NULL;
            break;
    }
    if(!p->potential) {
        free(p);
        return NULL;
    }
    p->s = 0.0; /* Will be changed later */
    p->E_lab = 0.0;
    p->E_rel = 0.0;
    p->theta_cm = 0.0;
    p->theta_lab = 0.0;
    p->c = scatint_energy_scale(pt, incident->Z, target->Z);
    p->Z1 = p->incident->Z;
    p->Z2 = p->target->Z;
    p->m1 = p->incident->mass;
    p->m2 = p->target->mass;
    p->m12 = p->incident->mass / p->target->mass;
    p->m21 = p->target->mass / p->incident->mass;
    p->theta_max = asin(target->mass/incident->mass); /* only valid when incident->mass >= target->mass */
    p->ik_scaling = 1.0; /* Will be changed for ERD when theta is changed */
    p->E_ik_ratio = target->mass / incident->mass; /* Remember, target and incident are already inverted */
    p->w = gsl_integration_workspace_alloc(INTEGRATION_WORKSPACE_N);
    if(!p->w) {
        free(p);
        return NULL;
    }
    p->accuracy = INTEGRATION_ACCURACY;
    return p;
}

void scatint_params_free(scatint_params *p) {
    if(!p) {
        return;
    }
    gsl_integration_workspace_free(p->w);
    free(p);
}

int scatint_set_energy(scatint_params *p, double E_lab) {
    if(p->pt == POTENTIAL_TEST) { /* If screening length has energy dependence, p->a and p->c must be recomputed here. */
        p->a = screening_length_test(p->Z1, p->Z2, E_lab / p->m1);
        p->c = (1.0 / (4.0 * C_PI * C_EPSILON0)) * p->Z1 * p->Z2 * C_E * C_E / p->a;
        //fprintf(stderr, "Screening length %g is %g times Universal\n", p->a, p->a/screening_length_universal(p->Z1, p->Z2));
    }
    if(p->rt == REACTION_ERD) { /* ERD: calculate inverse kinematics */
        p->E_lab = p->E_ik_ratio * E_lab;
    } else {
        p->E_lab = E_lab;
    }
    p->E_cm = p->E_lab * p->m21 / (1.0 + p->m21);
    p->E_rel = p->E_cm / p->c;
    return EXIT_SUCCESS;
}

int scatint_set_energy_cm(scatint_params *p, double E_cm) { /* alternative to scatint_set_energy() */
    if(p->rt == REACTION_ERD) {
        p->E_cm = p->E_ik_ratio * E_cm;
    } else {
        p->E_cm = E_cm;
    }
    p->E_lab = p->E_cm * (1.0 + p->m21) / p->m21;
    p->E_rel = p->E_cm / p->c;
    return EXIT_SUCCESS;
}

int scatint_set_theta(scatint_params *p, double theta_lab) {
    switch(p->rt) {
        case REACTION_RBS:
            p->theta_cm = theta_lab + asin(p->m12 * sin(theta_lab));
            p->theta_lab = theta_lab;
            p->ik_scaling = 1.0;
        break;
        case REACTION_RBS_ALT:
            p->theta_cm = C_PI - (asin(p->m12 * sin(theta_lab)) - theta_lab);
            p->theta_lab = theta_lab;
            p->ik_scaling = 1.0;
            break;
        case REACTION_ERD:
            p->theta_cm = C_PI - 2 * theta_lab; /* theta angle is now the lab angle of the recoil (usually called phi) */
            p->theta_lab = atan2(sin(p->theta_cm), (cos(p->theta_cm) + p->m12)); /* "RBS" angle, i.e. lab angle of the other guy (not the recoil). Note that m12 is for inverse kinematics. */
            p->ik_scaling = inverse_kinematics_erd_scale(p->theta_cm, p->theta_lab, theta_lab);
            break;
        default:
            return EXIT_FAILURE;
    }
    p->sigma_lab_to_cm_ratio = sigma_lab_to_cm(p->theta_cm, p->m12);
#ifdef DEBUG
    fprintf(stderr, "Angles calculated based on theta_lab = %g deg. Reaction type %i. theta_cm = %g deg, theta_lab = %g deg, ik_scaling = %g.\n", theta_lab/C_DEG, p->rt, p->theta_cm/C_DEG, p->theta_lab/C_DEG, p->ik_scaling);
#endif
    return EXIT_SUCCESS;
}

int s_seek(scatint_params *p, double theta_cm) {
    double s_low = 0.0;
    double s_high = IMPACT_MAX;
    const size_t n_iter_max = 100;
    double s = sqrt(IMPACT_MIN*IMPACT_MAX);
    double accuracy = IMPACT_FACTOR_ACCURACY; /* of theta_cm */
    if(!p->potential) {
        fprintf(stderr, "No potential has been set.\n");
        return EXIT_FAILURE;
    }
    for(size_t i = 0; i < n_iter_max; i++) { /* Find s for a given theta_cm. Small s => large theta_cm */
        p->s = s;
        if(calc_scattering_angle(p)) {
            DEBUGMSG("Fail on iter %zu. Could not calculate scattering angle with s = %g (%g m).\n", i+1, p->s, scatint_get_impact_parameter(p));
            return EXIT_FAILURE;
        }
        double result = p->theta_cm;
        DEBUGVERBOSEMSG("Iter %zu [%g, %g], tried %g got %g, diff %g", i+1, s_low, s_high, s, result, result - theta_cm);
        if(fabs(theta_cm - result) / theta_cm < accuracy) {
            return EXIT_SUCCESS;
        }
        if(s_high - s_low < 1e-12 * s) { /* Bisection has converged, but theta_cm is not accurate enough. Scattering angle (integral) has relative accuracy params->accuracy, which is larger than accuracy here, and theta_cm(s) is not exactly continuous. */
            return EXIT_SUCCESS;
        }
        if(result < theta_cm) {
            s_high = s;
        } else {
            s_low = s;
        }
        s = (s_low + s_high)/2.0;
    }
    p->s = -1.0; /* Invalidate */
    return EXIT_FAILURE;
}

double scatint_get_impact_parameter(const scatint_params *p) {
    return p->s * p->a;
}

int print_cs(scatint_params *p, int verbose) {
    const char *pot_name = scatint_potential_name(p->pt);
    if(s_seek(p, p->theta_cm)) {
        DEBUGSTR("Did not work.");
        return EXIT_FAILURE;
    }
    if(cs(p)) {
        DEBUGSTR("Could not calculate cross section.");
        return EXIT_FAILURE;
    }
    if(verbose) {
        if(p->rt == REACTION_ERD) {
            fprintf(stderr,
                    "This ERD cross section is calculated by inverse kinematics.\nERD cross section is %g times the RBS cross section for %g MeV %s scattering from %s to an angle of %g deg\n",
                    p->ik_scaling,
                    p->E_lab / C_MEV,
                    p->incident->name, /* Target and incident are named correctly for inverse kinematics */
                    p->target->name,
                    p->theta_lab / C_DEG
            );
        }
        fprintf(stderr, "Impact parameter is %g, i.e. %g meters.\n", p->s, scatint_get_impact_parameter(p));
        double aps = p->R * p->a;
        const double bohr_scaled = C_BOHR_RADIUS/p->Z2;
        const double nuclear_radius = 1.25e-15 * pow(p->target->A, 1.0/3.0);
        fprintf(stderr, "Apsis (%s potential) is %g meters, that is %g times the Bohr radius / Z2 and %g times nuclear radius, assuming it is 1.25e-15 * A^(1/3) m.\n", pot_name, aps, aps/bohr_scaled, aps/nuclear_radius);
#if 0
        double a_Coulomb = p->Z1 * p->Z2 * pow2(C_E) / p->E_lab / (4.0*C_PI*C_EPSILON0);
        fprintf(stderr, "Apsis (pure Coulomb) is %g meters, i.e. %g times the Bohr radius / Z2.\n", a_Coulomb, a_Coulomb/bohr_scaled);
#endif
    }
    double sigma_rutherford_cm = scatint_sigma_rutherford_cm(p);
    sigma_rutherford_cm *= p->ik_scaling;
    double sigma_rutherford_lab = sigma_rutherford_cm * p->sigma_lab_to_cm_ratio;
    double F_andersen = jibal_andersen_correction(p->Z1, p->Z2, p->E_cm, p->theta_cm);
    p->sigma_cm *= p->ik_scaling;
    p->sigma_lab *= p->ik_scaling;
    if(verbose) {
        fprintf(stderr, "E_lab = %g keV\n", p->E_lab / C_KEV);
        fprintf(stderr, "theta_cm = %g deg\n", p->theta_cm / C_DEG);
        fprintf(stderr, "E_cm = %g keV\n", p->E_cm / C_KEV);
        fprintf(stderr, "theta_lab = %lf deg (sanity check)\n", p->theta_lab / C_DEG);
        fprintf(stderr, "Sigma (Rutherford, analytical) = %g mb/sr (C.M.)\n", sigma_rutherford_cm / C_MB_SR);
        fprintf(stderr, "Sigma (Rutherford, analytical) = %g mb/sr (lab)\n", sigma_rutherford_lab / C_MB_SR);
        fprintf(stderr, "Sigma (Andersen, analytical) = %g mb/sr (C.M.)\n", F_andersen * sigma_rutherford_cm / C_MB_SR);
        fprintf(stderr, "Sigma (Andersen, analytical) = %g mb/sr (lab)\n", F_andersen * sigma_rutherford_lab / C_MB_SR);
        fprintf(stderr, "Sigma (%s) = %g mb/sr (C.M.)\n", pot_name, p->sigma_cm / C_MB_SR);
        fprintf(stderr, "Sigma (%s) = %g mb/sr (lab)\n", pot_name, p->sigma_lab / C_MB_SR);
        fprintf(stderr, "Screening factor (Andersen, analytical) = %lf\n", F_andersen);
        fprintf(stderr, "Screening factor (%s) = %lf\n", pot_name, p->sigma_cm / sigma_rutherford_cm);
    } else {
        printf(" %e %e %e", p->sigma_lab / C_MB_SR, F_andersen * sigma_rutherford_lab / C_MB_SR, sigma_rutherford_lab / C_MB_SR);
    }
    return EXIT_SUCCESS;
}

double scatint_sigma_rutherford_cm(const scatint_params *p) {
    return pow2((p->Z1*C_E*p->Z2*C_E)/(4.0*C_PI*C_EPSILON0))*pow2(1.0/(4.0*p->E_cm))*pow4(1.0/sin(p->theta_cm/2.0));
}

double scatint_screening_length(potential_type pt, int Z1, int Z2) { /* Z1 is incident, Z2 target (of the original reaction, also for ERD) */
    switch(pt) {
        case POTENTIAL_BOHR:
            return screening_length_bohr(Z1, Z2);
        case POTENTIAL_UNIVERSAL:
            return screening_length_universal(Z1, Z2);
        case POTENTIAL_ANDERSEN:
            return screening_length_andersen(Z1, Z2);
        case POTENTIAL_RUTHERFORD:
            return C_BOHR_RADIUS; /* This can be an arbitrary number (no screening length) but it is best to choose a number comparable to the other models */
        case POTENTIAL_TF_SOMMERFELD:
            return screening_length_thomas_fermi(Z2);
        case POTENTIAL_NLH:
            return 1.0e-10; /* There is no "screening length" in NLH, but some coefficients are given in units of angstrom, so we can do the conversion here */
        case POTENTIAL_TEST: /* Energy dependent, set by scatint_set_energy() */
        case POTENTIAL_NONE:
        default:
            return 0.0;
    }
}

double scatint_energy_scale(potential_type pt, int Z1, int Z2) { /* Energy parameter c (reduced energy E_rel = E_cm / c), zero if not defined */
    const double a = scatint_screening_length(pt, Z1, Z2);
    if(a == 0.0) {
        return 0.0;
    }
    return (1.0 / (4.0 * C_PI * C_EPSILON0)) * Z1 * Z2 * C_E * C_E / a;
}

int scatint_potential_is_universal(potential_type pt) { /* Screening (sigma / sigma_Rutherford) as a function of reduced energy and CM angle does not depend on Z1 and Z2 */
    return pt == POTENTIAL_BOHR || pt == POTENTIAL_UNIVERSAL || pt == POTENTIAL_ANDERSEN || pt == POTENTIAL_RUTHERFORD || pt == POTENTIAL_TF_SOMMERFELD;
}

double scatint_screening_cm(scatint_params *p, double E_rel, double theta_cm) { /* Screening factor (cross section relative to Rutherford, same in CM and lab) at reduced energy E_rel and CM angle theta_cm, zero on failure */
    if(!p || !p->potential || p->c == 0.0) {
        return 0.0;
    }
    scatint_set_energy_cm(p, E_rel * p->c);
    p->theta_cm = theta_cm;
    if(s_seek(p, theta_cm)) {
        return 0.0;
    }
    if(cs(p)) {
        return 0.0;
    }
    return p->sigma_cm / scatint_sigma_rutherford_cm(p);
}

double screening_length_universal(int Z1, int Z2) {
    return 0.8853 * C_BOHR_RADIUS / (pow(Z1 * 1.0, 0.23) + pow(Z2 * 1.0, 0.23)); /* 0.5*pow(3.0*C_PI/4.0, 2.0/3.0) = 0.885341377 */
}

double screening_length_test(int Z1, int Z2, double em) { /* It is possible to include an energy dependence to screening length. */
    (void) em;
    double gamma = 0.0;
    return 0.8853 * C_BOHR_RADIUS / (pow((1.0 - gamma) * Z1 * 1.0, 0.23) + pow(Z2 * 1.0, 0.23)); /* 0.5*pow(3.0*C_PI/4.0, 2.0/3.0) = 0.885341377 */
}

double screening_length_bohr(int Z1, int Z2) {
    return C_BOHR_RADIUS / sqrt(pow(Z1, 2.0/3.0) + pow(Z2, 2.0/3.0));
}

double screening_length_andersen(int Z1, int Z2) { /* Screening length used by Andersen */
    return 0.8853 * C_BOHR_RADIUS / sqrt(pow(Z1, 2.0/3.0) + pow(Z2, 2.0/3.0));
}

double screening_length_thomas_fermi(int Z2) {
    return 0.8853 * C_BOHR_RADIUS * pow(Z2, -1.0/3.0);
}

const char *scatint_potential_name(potential_type pt) {
    switch(pt) {
        case POTENTIAL_BOHR:
            return "Bohr";
        case POTENTIAL_UNIVERSAL:
            return "Universal";
        case POTENTIAL_TEST:
            return "Test";
        case POTENTIAL_ANDERSEN:
            return "Andersen";
        case POTENTIAL_RUTHERFORD:
            return "Rutherford";
        case POTENTIAL_NLH:
            return "NLH";
        case POTENTIAL_TF_SOMMERFELD:
            return "Thomas-Fermi";
        case POTENTIAL_NONE:
        default:
            return "None";
    }
}

const char *scatint_reaction_name(reaction_type rt) {
    switch(rt) {
        case REACTION_ERD:
            return "ERD";
        case REACTION_RBS:
            return "RBS";
        case REACTION_RBS_ALT:
            return "RBS alternative";
        case REACTION_NONE:
        default:
            return "None";
    }
}

int scatint_has_solution(scatint_params *p) {
    if(p->incident->mass >= p->target->mass && p->theta_lab > p->theta_max) {
        DEBUGMSG("No solution, %g u > %g u and %g deg > %g deg", p->incident->mass/C_U, p->target->mass/C_U, p->theta_lab/C_DEG, p->theta_max/C_DEG);
        return FALSE;
    }
    if(p->rt == REACTION_RBS_ALT) {
        if(p->target->mass < p->incident->mass) {
            return TRUE;
        } else {
            return FALSE;
        }
    }
    if(p->rt == REACTION_ERD && p->theta_cm < 0.0) { /* We can't rely on theta_lab due to inverse kinematics. phi > 90 deg (lab) results in negative theta_cm (quite unphysical..) so we use it instead */
        return FALSE;
    }
    return TRUE;
}

double inverse_kinematics_erd_scale(double theta_cm, double theta_lab, double phi_lab) { /* "RBS" angles theta_lab and theta_cm, phi is ERD in lab. */
    return fabs(4.0 * pow(sin(theta_lab), 2.0) * cos(theta_cm - theta_lab) * cos(phi_lab) / (pow(sin(theta_cm), 2.0)));
}
double sigma_lab_to_cm(double theta_cm, double m12) { /* m12 = m1/m2 */
    return fabs(pow((1.0 + pow2(m12) + 2.0 * m12 * cos(theta_cm)), 3.0 / 2.0) / (1.0 + m12 * cos(theta_cm)));
}
