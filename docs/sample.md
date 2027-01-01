# Sample

The sample is a stack of layers, or a depth profile with concentrations that change linearly between points. The
implementation is in [`src/sample.c`](../src/sample.c) and [`src/roughness.c`](../src/roughness.c).

## Layers

```
set sample Au 30tfu SiO2 6500tfu Si 20000tfu     # From the surface down, the last layer is the substrate
add sample layer C 50tfu                         # Under the others
show sample
```

Thicknesses are areal densities, usually in tfu (thin film units, 1e15 atoms/cm2). A layer's material is an element, an
isotope (`6Li`), or a formula (`SiO2`, `Si0.5O0.5`), normalized to 100 %. Each layer is simplified to elements, so the
concentrations of Si and O in a SiO2 layer are fitted separately. With `nosimplify` before the layers, materials are kept as
they are, e.g. `set sample nosimplify SiO2 6500tfu Si 20000tfu`: fitting the concentration of SiO2 against another material
keeps the Si/O ratio.

Properties after a layer apply to it:

| Property | Description |
|---|---|
| `rough` (or `gamma`) | Roughness: gamma distributed thickness with this standard deviation. |
| `n_rough` | Number of thickness steps of a rough layer (0: chosen automatically). |
| `roughnessfile` | Thickness distribution from a file, see below. |
| `density` | Density, only used to show the thickness in nm. |
| `yield`, `yield_slope` | Yield correction (e.g. channeling), and its change per tfu of depth. |
| `bragg`, `stragg` | Stopping and straggling correction factors. |

```
set sample Au 30tfu rough 20tfu SiO2 6500tfu Si 20000tfu
set sample Au 300tfu density 19.3g/cm3 Si 20000tfu
set sample Si 20000tfu yield 0.05                # Channeling in the substrate
```

## Roughness from a file

A thickness distribution is read from a file with two columns: thickness (tfu) and weight. The weights are normalized.

```
load roughness 1 "roughness.txt"
```

## Sample files

`load sample` reads a table, `save sample` writes one. The first line has the column names:

- One of `thick` (layers), `depth` (a profile, concentrations linear between the points) or `width` (a profile like `depth`,
  but each row gives the thickness from the previous point).
- Materials, with their concentrations in %.
- Optionally `rough`, `n_rough`, `density` (g/cm3), `yield`, `yield_slope`, `bragg` and `stragg`.

```
thick    rough       Au     SiO2       Si   n_rough
 30.0    20.0  100.0000   0.0000   0.0000   10
 6800    0.000   0.0000 100.0000   0.0000    0
10000    0.000   0.0000   0.0000 100.0000    0
```

```
       depth      TiN     SiO2       Si
       0.000  50.0000  50.0000   0.0000
     250.000   0.0000 100.0000   0.0000
     750.000 100.0000   0.0000   0.0000
    1000.000 100.0000   0.0000   0.0000
    1000.000   0.0000   0.0000 100.0000
   20000.000   0.0000   0.0000 100.0000
```

A sharp interface in a profile is two points at the same depth. `show sample profile` shows the sample as elements at each
depth, with the areal density of each element in total.

## Stopping

Stopping and straggling come from [JIBAL](https://github.com/JYU-IBA/jibal). Other stopping data (GSTO) can be assigned to
pairs of the incident particle and target element, e.g. `set stopping srim2013 He Si O`. `show stopping` lists the
assignments. `bragg` and `stragg` of a layer scale its stopping and straggling.

## Fitting

Fit variables of layer *N* are `thickN` (not with a roughness file), `roughN` (rough layers), `concN_X` for each material *X*, `yieldN`, `yield_slopeN`,
`braggN` and `straggN`. `channeling` and `channeling_slope` are the yield and yield slope of the last layer.
`show fit variables` lists them, e.g. `fit thick1,conc2_O`. Changing the sample removes the reactions, see
[reactions.md](reactions.md).

In scripts, the sample is a value: `sample.n_layers`, `sample.layer[1].thickness`, `sample.layer[1].conc["Si"]`,
`sample.layer[1].areal["Si"]` and `sample.areal["Au"]` (the sum of the layers). `result(sample.areal["Au"])` gives it with
its uncertainty after a fit.
