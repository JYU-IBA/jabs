# Cross sections

How to choose models for reactions is in [reactions.md](reactions.md). This describes the models. The implementation is in
[`src/sim_reaction.c`](../src/sim_reaction.c), [`src/screening.c`](../src/screening.c) and
[`src/scatint.c`](../src/scatint.c).

## Rutherford and screening

RBS and ERD cross sections are the Rutherford cross section (unscreened Coulomb scattering, in the laboratory frame) times a
screening correction *f* = σ/σ_R, which depends on the model:

| Model | Correction |
|---|---|
| `Rutherford` | None, *f* = 1. |
| `Andersen` | Analytical, Andersen et al.: *f* = (1 + r/2)² / (1 + r + (r / (2 sin(θ_cm/2)))²)² with r = V₁/E_cm, V₁ = 48.73 eV Z₁Z₂ (Z₁^2/3 + Z₂^2/3)^1/2. |
| `LEcuyer` | Analytical, L'Ecuyer et al. (NIM 160 (1979) 337): *f* = 1 − V₁/E_cm with V₁ = 48.73 eV Z₁Z₂^4/3. Independent of angle. |
| `Universal` | Numerical, universal (ZBL) interatomic potential. |
| `ThomasFermi` | Numerical, Thomas-Fermi potential (Sommerfeld approximation of the screening function). |
| `NLH` | Numerical, the pair-specific repulsive potentials of Nordlund, Lehtola and Hobler (NLH) for Z up to 92: K. Nordlund, S. Lehtola, G. Hobler, *Repulsive interatomic potentials calculated at three levels of theory*, Phys. Rev. A 111, 032818 (2025). Parameters from [doi:10.5281/zenodo.14172632](https://doi.org/10.5281/zenodo.14172632). |

`auto` is the default of the reaction type (`cs_rbs`, `cs_erd`), which in turn defaults to JIBAL's default model. Screening
reduces the cross section at low energies and small angles, and more for heavy ions.

## Numerical models

For the numerical models, the scattering angle is solved from the classical scattering integral of the potential as a
function of the impact parameter, and the cross section from its derivative. The result is a table of *f* as a function of
the center of mass angle and energy, interpolated bicubically in ln *f*. The correction is the same for RBS and ERD of the
same pair of atoms (at the same center of mass energy and angle), so one table serves any reaction, detector and energy of
the pair. For Universal and Thomas-Fermi potentials the table does not depend on the atoms (the potentials have a universal
shape). Tables are computed when first needed and kept until `reset reactions`.

## Tabulated cross sections

A cross section from an R33 file is interpolated linearly between the energies of the file, and it is zero outside them. A
total cross section is isotropic in the center of mass frame, and it is converted to a laboratory differential
cross section at the angle of each detector. See [reactions.md](reactions.md) for how files are matched to detectors.

## Averaging

In the simulation, the cross section is averaged over the energy distribution of the incident ions, which matters at
resonances and other sharp features. See [simulation.md](simulation.md). `sigma_rbs()` and `sigma_erd()` give the cross
section at one energy and angle with any model, e.g. `sigma_rbs("4He", "28Si", 165deg, 1MeV, "Universal")`.
