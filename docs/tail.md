# Low energy tail

JaBS can add an empirical low energy tail to simulated spectra. It is meant for counts below the peaks that the physics of the
simulation does not produce, e.g. ions scattered by the slits (beam with lower energy and a spread of directions) or regions of the
sample that are not described by the sample model. The implementation is in [`src/tail.c`](../src/tail.c).

## Usage

```
set det tail_fraction 0.01 tail_length 20keV tail_flat 3e-6
fit ...,det1_tail_fraction,det1_tail_flat
```

| Variable | Default | Description |
|---|---|---|
| `tail_fraction` | 0 | Counts in the exponential tail relative to the counts in the source bin. |
| `tail_length` | 0 | Decay length (energy) of the exponential tail. |
| `tail_flat` | 0 | Flat tail (plateau) from each bin down to zero energy, fraction of the counts in the source bin per keV. |

The tail is disabled when all of these are zero. Fit variables `detN_tail_fraction` and `detN_tail_length` exist when
`tail_fraction` is non-zero, `detN_tail_flat` when `tail_flat` is non-zero. The fraction and the length are strongly correlated with
each other and with the energy resolution and roughness: in most cases fix `tail_length` and fit only `tail_fraction` and `tail_flat`.
Like other parameters (e.g. thicknesses and concentrations), the tail parameters can not be negative and a fit is aborted if a step
makes them negative.

## Model

For every bin *i* of the spectrum of each reaction (and of its dual scattering spectrum) with *N_i* counts, at bin center *E_i*,
the tail adds

*N_i* [ *f* exp(−*x* / *λ*) / *λ* + *p* ]

counts per unit energy at energy *E_i* − *x*, *x* > 0, integrated over the bins exactly (also the lower half of bin *i*). *f* is
`tail_fraction`, *λ* `tail_length` and *p* `tail_flat`. The exponential tail is calculated up to 30 *λ* below the source, the flat
tail down to zero energy. Spectra of reactions include their tails, so the sum spectrum is the sum of the reactions as before.

**The tail adds counts, it does not move them.** The peaks keep their counts (the yield given by fluence, solid angle and cross
section), and the counts in the tail are extra, about *f* + *p* *E* of the counts of each peak. This is the intended behaviour for
causes outside the detector, e.g. scattering by the slits, where the ions in the tail are additional to the ions hitting the sample
with full energy. If the tail was a detector response (e.g. incomplete charge collection), counts would be lost from the peak, and
fitted areal densities (with fluence fixed) would be too small by the fraction in the tail.

The tail is applied in energy, so it is applied only for energy detectors. It is applied after the convolution with the detector
resolution and before pile-up, i.e. tail counts pile up like other counts.

## Limitations

- The shape is the same for all reactions and energies (fraction and length do not depend on energy, mass or depth).
- The tail is not written to IDF files.
