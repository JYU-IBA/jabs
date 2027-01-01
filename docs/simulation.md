# How a spectrum is simulated

This describes the calculation of one reaction spectrum for one detector, the calculation settings, and the presets
(`set simulation fast` etc). The implementation is in [`src/jabs.c`](../src/jabs.c), [`src/stop.c`](../src/stop.c) and
[`src/brick.c`](../src/brick.c). Stopping and straggling data are described in [stopping.md](stopping.md), cross sections
in [cross_sections.md](cross_sections.md), dual and multiple scattering in [ds_ms.md](ds_ms.md).

## Overview

1. The incident ion is followed from the surface into the sample. Its mean energy and energy spread (straggling) are
   tabulated as a function of depth.
2. The sample is divided into slices, **bricks**, along the path of the incident ion. For each brick boundary, the reaction
   product is followed out of the sample (and through the detector foil), giving its detected energy and energy spread.
3. The number of counts of a brick is the fluence times the solid angle times the areal density of the target isotope in the
   brick times the cross section, averaged over the energy distribution of the incident ions.
4. Each brick is spread evenly over its detected energy range and convoluted with a Gaussian whose variance is the sum of the
   straggling, the detector resolution and the geometric straggling. The sum of the bricks is the spectrum.

A rough layer is simulated as several samples with different thicknesses of the layer, and their spectra are summed with
the weights of the thickness distribution.

## Energy loss

The mean energy *E* of an ion is integrated along its path *l*: d*E*/d*l* = −*S*(*E*), where *S* is the stopping (electronic
and, by default, nuclear) of the material at that depth. By default the fourth order Runge-Kutta method (RK4) is used; with
`rk4 false` a first order method.

Each step is an energy loss, determined by straggling: the step is `sigmas` times the current straggling standard
deviation, limited by `min` and `max`, and at most `max_rel` times the energy. A step never crosses a layer boundary, it stops
there. The incident and exiting ions have their own settings, `incident_stop_step_*` and `exiting_stop_step_*`. A non-zero
`incident_stop_step` or `exiting_stop_step` is a fixed step that overrides the rest.

| Setting | Incident | Exiting |
|---|---|---|
| `*_stop_step` | 0 (automatic) | 0 (automatic) |
| `*_stop_step_sigmas` | 1 | 5 |
| `*_stop_step_min` | 0.5 keV | 20 keV |
| `*_stop_step_max` | 50 keV | 250 keV |
| `*_stop_step_max_rel` | 0.1 | 0.1 |

Exiting ions can also use adaptive steps (Dormand-Prince 5(4)) with the energy error tolerance `exiting_stop_accuracy`
(default 0: fixed RK4 steps). In a layer of constant composition without multiple scattering, exiting ions cross the layer
in one step using a range table (path length as a function of energy), so the steps matter mostly in layers with
concentration gradients.

## Straggling and non-statistical broadening

The energy loss variance Ω² of the ions changes along the path as

d(Ω²)/d*l* = *W* − 2 (d*S*/d*E*) Ω²

where *W* is the straggling of the material per unit path length. The first term is the statistical straggling. The second
term is the non-statistical broadening (Tschalär): ions with different energies lose energy at different rates, so an
existing energy spread grows where stopping decreases with energy (above the stopping maximum) and narrows where it increases
(below the maximum). It is
integrated together with the energy, in the form *u* = Ω²/*S*², which makes the derivative of stopping cancel out in layers
of constant composition. Energy loss straggling data are described in [stopping.md](stopping.md).

### Skewed straggling

In thin layers the energy loss distribution is skewed: few collisions, most of them small and some large, give a sharp
high energy edge and a low energy tail. With `set stragg_shape TPND` (default `gaussian`) the third cumulant κ₃ of the
energy is integrated along the path like the variance, as *w* = κ₃/*S*³:

d*w*/d*l* = −*K*₃/*S*³ − 3 *w* (d*S*/d*l*)<sub>*E*</sub>/*S*

where *K*₃ is the third cumulant of energy loss per unit path length. It comes from collisions with free electrons, with the
largest energy transfer *T*<sub>max</sub> = 4 (*m*<sub>e</sub>/*M*) *E*, cut off at the smallest transfer that gives both the
stopping and the straggling: *K*₃ = *W* *T*<sub>max</sub> (1 + *y*<sub>m</sub>)/2, where the cutoff *y*<sub>m</sub> (in
units of *T*<sub>max</sub>) solves ln(1/*y*<sub>m</sub>)/(1 − *y*<sub>m</sub>) = *S*<sub>e</sub>*T*<sub>max</sub>/*W*. When
that ratio is at most one (the straggling is larger than free electrons can give, e.g. heavy ions), *K*₃ = *W*²/*S*<sub>e</sub>.
Through a reaction κ₃ is multiplied by the cube of the derivative
of the product energy, as the variance by its square.

The convolution then uses a two-piece normal distribution (TPND, half-Gaussians of different widths joined at the mode)
with the mean, the variance and the third cumulant of the energy. Its skewness is at most 0.995; larger values are reduced
to 0.99. The Gaussian parts (detector, geometric straggling) add to the variance only. With multiple scattering,
`stragg_shape TPND` also takes the energy spread of multiple scattering to second order in the angles, and the shape of
each of its components is then not a TPND, see [ds_ms.md](ds_ms.md#second-order-energy-spread).

The shape matters only at high resolution. 2 MeV ⁴He backscattered at 165° from 0.1 nm Au under 2 nm Al (skewness −0.9)
compared with a Monte Carlo simulation (Vavilov straggling): the largest difference, relative to the peak height, is

| Resolution (FWHM) | 0.5 keV | 1 keV | 2 keV | 5 keV |
|-------------------|--------:|------:|------:|------:|
| `gaussian`        | 21 %    | 11 %  | 3.4 % | 0.4 % |
| `TPND`            | 10 %    | 2.7 % | 0.4 % | 0.1 % |

Under 5 nm Al (skewness −0.6) TPND gives 6.7 %, 3.1 %, 0.7 % and 0.1 %. At even higher resolution the cusp of the TPND at
its mode overshoots. Mean, variance and area do not change.

## Bricks

Bricks are as wide as `brick_width_sigmas` (default 2) times the total standard deviation (straggling and detector
resolution) in detected energy. A brick is shortened further when:

- the yield (cross section times concentration) varies more than `brick_yield_max_variation` (default 0.2, relative) across
  it, since the counts of a brick are spread evenly in energy. This matters at resonances and sharp features of cross sections.
- the multiple scattering energy spread changes too much across it (when `ms` is on).

Bricks where the reaction products start or stop getting out of the sample are counted partially, estimated from the
remaining range of the products (`brick_exit_threshold`, default true). With `bricks_skip_zero_conc_ranges`, layers
without the target isotope are skipped.

## Cross section of a brick

The cross section is averaged over the energy distribution of the incident ions (a Gaussian with the straggling width).
By default the average has `cs_n_stragg_steps` (7) points; 0 means adaptive numerical integration with accuracy
`int_cs_stragg_accuracy`. The yield of a brick is integrated over its depth in steps of at most `cs_stragg_step_sigmas` (2)
straggling standard deviations, `cs_energy_step_max` (10 keV) and `cs_depth_step_max` (100 tfu), or with `cs_adaptive`
(the `accurate` preset) adaptively with accuracy `int_cs_accuracy`. With
`mean_conc_and_energy` (the `fast` preset), the cross section and concentration are taken at the middle of the brick instead.

## Convolution

Each brick is a uniform distribution between the detected energies of its boundaries, convoluted with a Gaussian (or a
two-piece normal distribution, see [Skewed straggling](#skewed-straggling)). The variance of the Gaussian is the sum of:

- energy loss straggling of the incident ion and the product, propagated to detected energy,
- detector resolution ([detectors.md](detectors.md)),
- geometric straggling (`geostragg`, default false): the spread of scattering and exit angles due to the sizes of the beam
  (`set aperture`) and the detector (`aperture`, `distance`).

The width of the Gaussian changes between the ends of a brick, which is taken into account. With `stragg_shape TPND`
bricks are divided into parts of constant width (and third cumulant), the lost correlation of energy and width is added to
the third cumulant of each part. Multiple scattering adds a
non-Gaussian component, see [ds_ms.md](ds_ms.md). The Gaussian is cut at `sigmas_cutoff` (default 5) standard deviations.
By default a fast approximation of the Gaussian distribution function is used (Tsay et al., J Prod Anal 39 (2013) 259);
`gaussian_accurate true` uses the exact one. The low energy tail and pile-up are added after the convolution, see
[tail.md](tail.md) and [pileup.md](pileup.md).

## Presets

`set simulation defaults`, `brisk`, `fast`, `improved` and `accurate` set all calculation settings. Each starts from the
defaults, so setting a preset undoes manual changes, also `ds`, `ms` and `geostragg`: set those after the preset. `show calc_params` shows the current settings.

| Preset | Changes to the defaults |
|---|---|
| `fast` | Cross section and concentration at the middle of bricks, fewer thicknesses in rough layers, cutoff 3.5 sigmas, longer stopping steps, skips layers without the target isotope. |
| `brisk` | Fewer straggling points in cross sections, cutoff 4 sigmas, somewhat longer steps, skips layers without the target isotope. |
| `defaults` | As described above. |
| `improved` | More straggling points in cross sections, cutoff 5.5 sigmas, exact Gaussians, shorter steps, narrower bricks. |
| `accurate` | Adaptive integration of cross sections (over straggling and depth), cutoff 6 sigmas, exact Gaussians, shorter steps, adaptive exiting steps (1 eV), bricks a quarter as wide. |

Fits can use a faster model first, see [fitting.md](fitting.md). `emin` (default 50 keV) is the lowest energy that is
followed; spectra below it are not calculated.
