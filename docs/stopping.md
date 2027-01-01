# Stopping and straggling

Electronic stopping and energy loss straggling come from [JIBAL](https://github.com/JYU-IBA/jibal) as tables (GSTO files)
for each pair of incident element and target element. How they are used in the calculation is described in
[simulation.md](simulation.md). The implementation is in [`src/ion.c`](../src/ion.c), [`src/stop.c`](../src/stop.c) and
[`src/nuclear_stopping.c`](../src/nuclear_stopping.c).

## Data files

The files known to JIBAL are listed in `files.txt` in its configuration directory (e.g. `~/.jibal`). A typical installation
has:

| File | Kind |
|---|---|
| `srim2013` | Electronic stopping (SRIM 2013) |
| `dpass` | Electronic stopping (DPASS) |
| `yang` | Straggling, Yang et al. (includes charge state effects, empirical) |
| `chu` | Straggling, Chu's correction to Bohr straggling |
| `bohr` | Straggling, Bohr (high energy limit) |

## Assignments

For each pair that is needed and has no assignment, JIBAL picks a file that has data for it (with the files above,
`srim2013` for stopping and `yang` for straggling). Default assignments can be given in JIBAL's `assignments.txt`. In JaBS:

```
set stopping srim2013 He Si O        # Stopping of He in Si and O from srim2013
set stopping chu He Si               # Straggling files are assigned the same way
show stopping                        # Assignments, automatic ones are made when a simulation needs them
reset stopping                       # Removes assignments
```

Whether a file gives stopping or straggling is decided by the file. An assignment is by element, it applies to all isotopes:
stopping tables are functions of energy per mass, i.e. velocity.

When the data of a file do not cover the energies of the simulation, JaBS warns. Below the lowest energy of the data, the
simulation of that ion is cut off; above the highest energy, the value at the highest energy is used.

## Compounds and corrections

Stopping and straggling of a mixture are the sums of those of its elements weighted by concentration (Bragg's rule). Stopping
of a layer can be corrected with a factor, `bragg`, and straggling likewise with `stragg` (layer properties, see
[sample.md](sample.md)). Both can be fitted (`braggN`, `straggN`).

## Nuclear stopping

Nuclear stopping is added to the electronic stopping by default (`nuclear_stopping true`). It is the universal (ZBL) nuclear
stopping, calculated for each isotope pair. It matters for heavy ions and low energies; it does not add to straggling.
