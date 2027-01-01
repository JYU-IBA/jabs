# Dual and multiple scattering

Single scattering (one collision between the beam and the detector, see [simulation.md](simulation.md)) does not describe
everything in a spectrum. **Dual scattering** (DS) adds trajectories with two large-angle collisions: it adds counts below the
peaks, e.g. the background below the signal of a heavy layer and the increase of counts at low energies. **Multiple scattering**
(MS) is the sum of many small-angle collisions: it spreads the directions and path lengths of ions, which broadens the
spectrum in energy, especially at grazing angles and deep in the sample. The implementation is in
[`src/jabs.c`](../src/jabs.c) (DS) and [`src/ms.c`](../src/ms.c) (MS).

## Dual scattering

```
set ds true
```

The incident ion scatters first at some depth, into a direction that is sampled from a grid of polar angles (relative to the
incident direction) and azimuthal angles. From there it goes on, and the reaction (e.g. RBS or ERD) towards the detector
happens at a second depth. The first scattering uses the cross section model `cs_ds` (`auto`: same as `cs_rbs`, `none`:
no dual scattering). With ERD reactions, there are also recoil-first trajectories: the recoil is produced first, then it
scatters towards the detector.

Trajectories with one small scattering angle are mostly single scattering. They are included only when the path length
differs from that of the corresponding single scattering trajectory by the factor `ds_path_cutoff`, as in Barradas
(NIMB 225 (2004) 318).

| Setting | Default | Description |
|---|---|---|
| `ds_steps_polar` | 21 | Polar angle bins of the first scattering. |
| `ds_steps_polar_substeps` | 9 | Substeps in each polar bin. |
| `ds_steps_azi` | 15 | Azimuthal steps. |
| `ds_small_angles` | `auto` | Include trajectories with one small angle (`true`, `false`, `auto`: when the geometry allows the path length criterion). |
| `ds_small_angle_min`, `ds_small_angle_max` | 2 deg, 20 deg | Angles below the maximum are small. |
| `ds_small_angle_steps` | 10 | Polar steps (logarithmic) for small angles. |
| `ds_path_cutoff` | 1.5 | Path length criterion for trajectories with a small angle. |
| `ds_beam_loss` | true | The incident beam is attenuated by the ions scattered out of it. |
| `ds_lateral_spread` | true | Multiple scattering spreads ions sideways between the two scatterings, so they see the concentrations of nearby depths. |
| `ds_grazing_angle` | 0.06 deg | Trajectories closer than this to the surface are not calculated. |
| `ds_skip_fraction` | 0 | Trajectories with the smallest weights, together this fraction of the total, are skipped. |
| `ds_accurate` | false | Trajectories are calculated with the same settings as single scattering. |
| `ds_reaction_spectra` | `included` | DS in reaction spectra: `included`, `separate` (own spectra) or `none`. The sum of DS is always a spectrum of its own. |

Zero for the numbers of steps means the default. Without `ds_accurate`, DS trajectories are calculated faster: the
cross sections are not averaged over straggling, geometric straggling is left out, Gaussians are approximated and exiting
ion steps are longer. DS spectra are smooth, so this changes little. Straggling is included, the energy spread of multiple
scattering is not.

DS is slow: the number of trajectories is the number of depth steps times the polar and azimuthal steps times the
isotopes of the sample. It runs in
parallel threads. Start with the defaults, and check by changing the numbers of steps that the result does not depend on
them.

## Multiple scattering

```
set ms TF
```

| Setting | Default | Description |
|---|---|---|
| `ms` | `none` | `TF`, `LJ` or `Universal`: angular distributions for the Thomas-Fermi, Lenz-Jensen or universal (ZBL) potential. |
| `ms_screening` | `auto` | Electrons bound to the ion in the screening length: `auto` (`bare` for H and He, `ZBL` for heavier ions), `ZBL`, `neutral` or `bare` (see below). |

The angular spread is calculated from the universal projected angular distributions of Amsel, Battistig and L'Hoir (NIMB 201
(2003) 325). In layers with several elements it is combined with the transformation method of Szilágyi, Pászti and Amsel
(NIMB 100 (1995) 103). The energy spread follows from the angular spread and the correlated lateral spread, both on the way
in and on the way out (Amsel et al. Sections 4.3 and 8.1).

The screening length is a = 0.8853 *a*₀ / (*Z*<sub>1</sub>\*<sup>2/3</sup> + *Z*<sub>2</sub><sup>2/3</sup>)<sup>1/2</sup>
(TF and LJ), where *Z*<sub>1</sub>\* is the number of electrons bound to the ion (Amsel et al. Section 2.2.2). With
`ms_screening`:

- `bare`: *Z*<sub>1</sub>\* = 0, a fully stripped ion, as for MeV H and He ions.
- `ZBL`: *Z*<sub>1</sub>\* = *Z*<sub>1</sub> (1 − *q*), where *q* is the degree of ionization of ZBL at the velocity of the ion.
  The number of electrons that screen may differ from the one that determines the effective charge in stopping.
- `neutral`: *Z*<sub>1</sub>\* = *Z*<sub>1</sub>.
- `auto` (default): `bare` for H and He, `ZBL` for heavier ions.

For `Universal` the tables are calculated for the universal potential of Ziegler, Biersack and Littmark by the small
angle transport theory of Sigmund and Winterbon, with the impulse approximation of the potential (program `ms_table` in
src, not built by default). The screening length is 0.8854 *a*₀ / (*Z*<sub>1</sub>\*<sup>0.23</sup> +
*Z*<sub>2</sub><sup>0.23</sup>), with *Z*<sub>1</sub>\* as above; `neutral` gives the usual universal screening length. Because
of the power 0.23, even a fraction of an electron changes it considerably, which is why `auto` uses `bare` for H and He. In
thin layers the universal potential gives a narrower core and longer tails than TF.

The distributions are not Gaussian: they have long tails. Their shape is approximated by Pearson VII (Student's t)
distributions, given as mixtures of ten Gaussians, so they can be convoluted with the Gaussian straggling and detector
resolution. The half width of the energy spread is limited to half of the detected energy, where the theory fails. Bricks are
shortened where the energy spread changes fast. With MS, exiting ions are followed in steps, not with range tables, so the
simulation is slower.

### Second order energy spread

With `set stragg_shape TPND` (see [simulation.md](simulation.md#skewed-straggling)) the energy spread of MS is calculated
to second order in the angles, separately for the incident ion and the product. Two effects are included:

- Path lengthening: ½∫θ² d*l* along the path (θ is the angle to the mean direction) and the second order change of the
  chord length. It always increases the energy loss, which shifts the distribution to lower energies and gives it a low
  energy tail, also at normal incidence.
- Kinematic curvature: the second derivatives of the detected energy with respect to the angles at the reaction.

For each Gaussian component of the Pearson VII mixture, the angles along the path are treated as a Brownian path
(16 terms of its Karhunen-Loève expansion per direction). The mean and the second, third and fourth cumulants of the
energy are calculated exactly for this quadratic form. The incident and outgoing parts are combined by convolution, keeping
four cumulants. Cross terms between the incident and outgoing parts are not included, nor is the coupling with geometric
straggling.

The distribution of each component is X = *g z* + *a* (*z*² − 1) + σ*w*, where *z* and *w* are standard normal,
represented by five shifted Gaussians (Gauss-Hermite nodes in part of *z*) that are convoluted with the brick. The
parameters are fitted so that the five Gaussians have the mean, the variance and the third cumulant (including electronic
straggling) of the component exactly, and its fourth cumulant as closely as the family allows.

The effect is largest at grazing angles, where the peak moves to lower energies and the low energy side becomes wider.
Plural scattering, which is also important at grazing angles, is not included (see dual scattering). Simulations with MS
take three to four times longer without DS.
