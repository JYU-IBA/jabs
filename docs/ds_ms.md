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
| `ms` | `none` | `TF` or `LJ`: angular distributions for the Thomas-Fermi or Lenz-Jensen potential. |
| `ms_screening` | `bare` | Screening length with a fully stripped ion (`bare`) or with the electrons bound to the ion in ZBL's effective charge (`ZBL`). |

The angular spread is calculated from the universal projected angular distributions of Amsel, Battistig and L'Hoir (NIMB 201
(2003) 325). In layers with several elements it is combined with the transformation method of Szilágyi, Pászti and Amsel
(NIMB 100 (1995) 103). The energy spread follows from the angular spread and the correlated lateral spread, both on the way
in and on the way out (Amsel et al. Sections 4.3 and 8.1).

The distributions are not Gaussian: they have long tails. Their shape is approximated by Pearson VII (Student's t)
distributions, given as mixtures of ten Gaussians, so they can be convoluted with the Gaussian straggling and detector
resolution. The half width of the energy spread is limited to half of the detected energy, where the theory fails. Bricks are
shortened where the energy spread changes fast. With MS, exiting ions are followed in steps, not with range tables, so the
simulation is slower.
