# Reactions

A reaction is what happens to the beam in a collision with one target isotope: elastic scattering (RBS), recoiling the target
(ERD), or a nuclear reaction with a cross section from a file. Every simulated spectrum is the sum of the spectra of the
reactions. The implementation is in [`src/reaction.c`](../src/reaction.c) and [`src/sim_reaction.c`](../src/sim_reaction.c).

## Types

| Type | Product | Notes |
|---|---|---|
| `RBS` | The ion, scattered | Higher energy solution. |
| `RBS-` | The ion, scattered | Lower energy solution, only when the ion is heavier than the target. |
| `ERD` | The target isotope, recoiled | Forward angles only (theta < 90 deg). |
| `FILE` | From the file | Cross section from an R33 file, see below. |
| `PLUGIN` | From the plugin | Cross section from a plugin (`load reaction plugin <plugin> <target isotope> [argument ...]`). |

## Adding reactions

```
set sample Au 100tfu SiO2 1000tfu
add reactions                                # RBS (and RBS-) for all isotopes of the sample, ERD if needed
add reaction RBS 16O cs Andersen max 1.769MeV
add reaction FILE "reaction.r33"
show reactions
remove reaction 2
reset reactions
```

If there are no reactions when a simulation or a fit starts, they are added as by `add reactions`. RBS reactions are added
when the variable `rbs` is true (default). ERD reactions are added when `erd` is true (default) and a detector is at a forward
angle, or dual scattering (`ds`) is on. Setting the sample or the ion removes the reactions (with a warning), since they
depend on both.

Reactions are numbered in the order of `show reactions`, sorted by type, then by target. Adding or removing a reaction can
change the numbers of others, so a script should not rely on a number it did not just look up.

Options of `add reaction`, `load reaction` and `kinematics`:

| Option | Description |
|---|---|
| `min`, `max` | Energy range of the incident ion where the reaction is used. R33 files give the range of their data. |
| `cs` | Cross section model, see below. |
| `yield` | Scaling factor of the cross section. |

## Cross section models

The physics of the models is in [cross_sections.md](cross_sections.md).

| Model | Description |
|---|---|
| `Rutherford` | Unscreened Coulomb scattering. |
| `Andersen` | Rutherford with the analytical screening correction of Andersen et al. |
| `LEcuyer` | Rutherford with the screening correction of L'Ecuyer et al. |
| `Universal` | Screened scattering computed numerically with the universal (ZBL) potential. |
| `ThomasFermi` | Numerically, with the Thomas-Fermi potential (Sommerfeld approximation). |
| `NLH` | Numerically, with the Nordlund-Lehtola-Hobler (NLH) potentials, atomic numbers up to 92. |
| `auto` | The default of the reaction type: variables `cs_rbs` and `cs_erd`, whose `auto` is the JIBAL default (Andersen). |
| `none` | No cross section. |

`cs_ds` is the model of the scatterings of dual scattering that are not reactions (`auto`: same as `cs_rbs`, `none`: no dual
scattering). The numerical models use tables of screening corrections (any angle and energy), computed once and kept until
`reset reactions`. The analytical corrections are evaluated directly, or tabulated when `screening_tables` is true (default
false).

## R33 files

An R33 file gives the cross section at one angle as a function of energy, in one of these units:

- **Ratio to Rutherford**, only for elastic scattering (the product is the ion).
- **mb/sr**, differential cross section.
- **Total cross section (mb)**, valid at any angle: it is converted to a differential cross section for each detector. If the
  product has two kinematic solutions, only the higher energy one is used.

A file with an angle is used for a detector only if their angles differ by at most `reaction_file_angle_tolerance` (default
1 deg). `Composition` in R33 files is not supported.

## Looking at reactions

`kinematics` gives the product energy, channel and cross section of a reaction at each detector, at the beam energy, without
adding it:

```
kinematics RBS 197Au
kinematics ERD 1H
kinematics 1                  # Reaction number 1
```

In scripts, `reactions()` is a list of records (`reaction`, `name`, `type`, `incident`, `target`, `product`, `residual`, `Q`,
`emin`, `emax`, `cs`, `yield`, `file`), and `spectrum("RBS 197Au")` is the simulated spectrum of one reaction. Kinematic factors
and cross sections are also functions: `kin_rbs()`, `kin_erd()`, `kin_nra()`, `sigma_rbs()` and `sigma_erd()` (see
`help functions`).
