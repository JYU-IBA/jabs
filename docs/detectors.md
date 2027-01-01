# Detectors

A simulation has one or more detectors. Each has its own geometry, calibration, resolution and experimental spectrum, and
the spectra of all detectors are fitted together. The implementation is in [`src/detector.c`](../src/detector.c) and
[`src/calibration.c`](../src/calibration.c).

## Defining detectors

There is a detector 1 from the start. More are added with `add detector default`, with the same defaults (`reset
detectors` removes all of them):

| Property | Default | Description |
|---|---|---|
| `type` | `energy` | `energy`, `tof` (time of flight) or `electrostatic`, see below. |
| `theta` | 165 deg | Scattering angle. |
| `phi` | 0 deg | Azimuth angle: 0 is IBM geometry, 90 deg Cornell geometry. |
| `solid` | 10 msr | Solid angle. |
| `resolution` | 15 keV | Resolution (FWHM), see below. |
| `calibration` | `linear slope 1keV offset 0keV` | Channel to energy, see below. |
| `channels` | 16384 | Number of channels. |
| `distance` | 100 mm | Distance from the target, for geometric straggling. |
| `length` | 1000 mm | Flight length (ToF). |
| `column` | 1 | Column of the spectrum in a data file. |

```
set det theta 160deg phi 90deg solid 5msr        # Detector 1
add detector default
set det 2 name fwd theta 30deg                   # Detector 2, named
set det fwd solid 2msr                           # By name
show det                                         # All detectors, "show det 2" one in detail
load exp 2 "forward.dat"                         # Experimental spectrum of detector 2
```

`help set detector` lists all properties. In scripts, the properties are values: `det[1].theta`, `det["fwd"].solid`.

## Geometry

The exit angle (beta) is calculated from theta, phi and the sample tilt. It can be set with `beta` if `beta_manual` is true,
but then dual scattering and geometric straggling do not work. With an `aperture` and `distance`, geometric straggling
(`geostragg`, default false) includes the spread of angles from the size of the detector and of the beam (`set aperture`), see
[simulation.md](simulation.md). The solid angle is always `solid`: `show det` also
shows the solid angle calculated from the aperture and distance, which is not used.

A `foil` in front of the detector is a sample of its own, e.g. `set det foil C 1000tfu`. The products lose energy in it
before they are detected.

## Calibration and resolution

A linear calibration gives the energy of channel *ch* as `offset + slope * ch`. A polynomial calibration of degree *n* has
*n* + 1 coefficients, constant term first:

```
set det calibration linear slope 2keV offset 10keV
set det slope 2keV offset 10keV                  # The same
set det calibration poly 2 1000keV 2.5keV 0.003keV
```

Particles other than the ion (e.g. recoils in ERD) can have their own calibration and resolution, used for the spectra of the
reactions whose product is of that element:

```
set det calibration H linear slope 1.9keV offset 20keV resolution 20keV
```

An element without a calibration of its own uses the calibration of the detector. The first calibration parameter set for an
element makes a copy of the detector calibration for it.

The resolution (FWHM) depends on the type of the detector:

| Type | `resolution` | Energy resolution |
|---|---|---|
| `energy` | Energy | The resolution (FWHM), the same at all energies. With `rslope`, a term that grows with energy is added: variance is (resolution / 2.355)² + `rslope` * *E*. |
| `tof` | Time | Time resolution converted to energy with `length` and the mass of the particle. |
| `electrostatic` | Relative | Proportional to the energy. |

## Data files

An experimental spectrum is read from a text file, one channel per line. Column 0 is the channel number, the spectrum is in
`column` (default 1). With `column 0`, the channel is the line number (counted from zero) and the counts are in the first
column. A CSV file has a header line. `compress` *n* sums *n* channels into one when a spectrum is read, the calibration is
still that of the channels in the file.

## Fitting

Fit variables of detector *N* are `detN_solid`, `detN_theta`, `detN_phi`, `detN_calib_slope`, `detN_calib_offset`,
`detN_calib_resolution`, `detN_calib_rslope` (when it is non-zero), and for an element with its own calibration e.g.
`detN_calib_H_slope`. `show fit variables det*` lists them. The solid angle and the fluence are fully correlated: fit one of
them. See [fitting.md](fitting.md).

## See also

- Pile-up: [pileup.md](pileup.md) (`live_time`, `real_time`, `pileup_*`).
- Low energy tail: [tail.md](tail.md) (`tail_fraction`, `tail_length`, `tail_flat`).
