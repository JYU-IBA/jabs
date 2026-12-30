# Fitting

JaBS fits simulated spectra to experimental spectra by nonlinear least squares, using its own implementation of the
Levenberg-Marquardt (L-M) algorithm in [`src/lm.c`](../src/lm.c). Linear algebra (QR decomposition, BLAS) and the covariance
matrix are from [GSL](https://www.gnu.org/software/gsl/). The solver does not depend on the rest of JaBS and has unit tests in
[`unittest/lm_test.c`](../unittest/lm_test.c). The interface to JaBS (fit variables, derivatives, phases, results) is in
[`src/fit.c`](../src/fit.c).

## Usage

```
add fit range [500:900] [1000:1200]
fit *calib*,fluence,thick1
show fit
```

`show fit variables` lists the variables that can be fitted, `*` and `?` are wildcards.

| Setting | Default | Description |
|---|---|---|
| `set maxiter` | 100 | Maximum number of accepted steps. |
| `set xtolerance` | 1e-7 | Converged when the step of every variable is below this relative to its value (see below). |
| `set chisq_tolerance` | 1e-6 | Converged when the relative reduction of chi squared of an accepted step is below this. |
| `set chisq_fast_tolerance` | 1e-4 | Same for the fast phase. |
| `set fit fast`, `set fit slow`, `set fit double` | slow | Fit with fast simulation parameters, normal ones, or first fast then normal. |

## Chi squared

Residuals are *f_i* = *N*_sim,i − *N*_exp,i in the channels of the fit ranges, weighted by *w_i* = 1/*N*_exp,i (1/4 when
*N*_exp,i ≤ 4). The fit minimizes χ² = Σ *w_i* *f_i*². Reported chisq/dof is χ² divided by the number of channels minus the
number of fitted variables.

## Fit variables

Every variable is fitted as

*value* = *value*_orig + *x* · *scale*

where *value*_orig is the value at the start of the fit, so the fit starts from *x* = 0. *scale* is the larger of
|*value*_orig| and a default for the kind of variable: its unit (e.g. 1 keV, 1 tfu, 1 deg, 1 %), or 1e-4/tfu for yield slopes.
Variables can therefore start from zero (e.g. calibration offset) and all *x* are of order one. The step convergence test is
|Δ*x_j*| ≤ xtol · |*x_j* + *value*_orig/*scale*| + xtol², i.e. relative to the value, or to *scale* for values near zero.

Variables have physical limits:

| Variables | Limits |
|---|---|
| fluence, energy, thicknesses, roughness, concentrations, yields, Bragg and straggling corrections, solid angle, live time, flat tail | ≥ 0 |
| resolution, tail length | > 0 (≥ 1e-6 in their units) |
| tail fraction | 0 … 1 |
| detector theta | 0 … 180 deg |
| alpha | −90 … 90 deg |
| calibration, phi, yield slopes | none |

Concentrations are not normalized during the fit, the sample model is renormalized after it.

## Algorithm

At the current point the solver calculates the weighted Jacobian *J* (derivatives of the weighted residuals) and its QR
decomposition. A trial step δ minimizes

|*J* δ + *r*|² + μ |*D* δ|²

where *r* are the weighted residuals and μ is the damping parameter. *D* is diagonal, *D_j* is the largest norm of column *j* of
*J* seen so far (as in MINPACK and GSL), but at least 1e-6 times the largest *D_k*, so that variables with no effect are damped
too. The damped problem is solved with a QR decomposition of size 2*p* × *p* (*p* variables), so a trial step costs little
compared to a simulation.

A trial step is accepted when the actual reduction of χ² is more than 1e-4 times the reduction predicted by the linear model
(ratio ρ). After an accepted step μ is multiplied by max(1/3, 1 − (2ρ − 1)³), after a rejected one by ν, and ν is doubled
(Nielsen). The initial μ is 1e-3.

**Limits.** A variable at a limit whose descent direction points outwards is held, and the step is solved again for the others.
A step that would cross a limit goes half way to it, and to the limit if the previous step also tried to cross it. Widths
(roughness, resolution) never land on their limit, because the derivative is zero there and the fit could not leave. The
predicted reduction is that of the step actually taken.

**Failed simulations.** A trial point where the simulation fails (e.g. the sample or detector is not physical) is rejected like a
step that increases χ², and the fit continues with a smaller step. The fit ends with an error only if the starting point fails, or
if all of 10 consecutive trial points fail.

## Derivatives

The Jacobian is calculated with forward differences, one simulation per variable, in parallel (OpenMP). The difference step is
*h* · max(|*value*| / *scale*, 1) in *x*, *h* = 10 sqrt(ε) ≈ 1.5e-7. At an upper limit the difference goes backwards.

Simulated spectra are not perfectly smooth: e.g. the number of integration steps changes with a thickness, which makes small
jumps in the spectra. A forward difference across one can give a derivative that is many times too large, and the steps of the
fit are then rejected. When 10 consecutive steps are rejected (or μ exceeds 1e10), the Jacobian is calculated again at the same
point with central differences (forward and backward), which do not use the simulation at the point itself and are less affected
by a jump on one side. Damping starts again from the initial μ. The Jacobian of the next point is again calculated with forward
differences.

## Stopping

The fit stops after an accepted step when

- the step is small (`xtolerance`, "step size below tolerance"), or
- the relative reduction of χ² is small (`chisq_tolerance`, "chi squared change below tolerance").

A small step or change with strong damping (μ above its initial value) can also be due to a wrong Jacobian. Then the Jacobian is
calculated again with central differences and one more step is taken, the fit stops if that step is small too.

When steps are rejected also with the Jacobian calculated with central differences, the reason is reported:

| Reason | Result |
|---|---|
| χ² increases by more than 100 times the predicted change also for the smallest step: a jump of the simulation at the point. "minimum within the accuracy of the simulation" | success |
| An undamped step predicts a reduction below `chisq_tolerance`, or all variables that could reduce χ² are at their limits: "minimum found" | success |
| A reduction is predicted but no step achieves it, after earlier accepted steps: "no step reduces chi squared although a reduction is predicted" | warning, the best point is the result |
| As above, but no step was accepted | error |
| All trial points fail to simulate | error |
| `maxiter` accepted steps | error |

On error the variables are restored to their original values.

## Uncertainties

After the fit, the Jacobian at the result is calculated with central differences. The difference step used during the fit
(1e-7 relative) is much smaller than the uncertainties, and a derivative across a small jump of the simulation can be far too
large, which makes the uncertainty much too small. Therefore the uncertainties from the first Jacobian give the difference steps
of the next: half of the uncertainty of each variable (but both sides within its limits). This is repeated, at most three
Jacobians in all, until the uncertainties agree with the steps they were calculated with within a factor of two. The derivatives
then describe the change of the spectra over the range of the uncertainty. The covariance matrix is
C = (*J*ᵀ*J*)⁻¹ (weighted *J*), and uncertainties of variables are sqrt(*C_jj*) · *scale* multiplied by max(1, sqrt(chisq/dof)).

Variables at a limit are reported as "at limit" without an uncertainty, and left out of the covariance. A warning is printed for
fully correlated variables (|correlation coefficient| > 0.999, e.g. fluence and solid angle), their uncertainties are not
meaningful. The correlation matrix is printed in verbose output.

Confidence limits of the simulated spectra (`set cl true`) are diag(*J* *C* *J*ᵀ), with the same multiplier, so they use the same
Jacobian and covariance. The scaling of the variables cancels out.

## Notes

- The fit finds a local minimum. A poor starting point (e.g. a layer far too thin) can end in a different one.
- Because of the small jumps of simulated spectra, fits that take different paths can end at slightly different points, with
  differences of chi squared much larger than the uncertainties of the variables would suggest. Fitting again from the result is
  a quick check.
- The progress table shows, for each accepted step, the condition number of the Jacobian, |f(x)|, chisq/dof, function evaluations
  and spectra calculated. Verbose output (`--verbose=1`) shows when the Jacobian is calculated again with central differences.
