# JaBS - Jaakko's Backscattering Simulator

[![DOI](release_scripts/zenodo.svg)](https://doi.org/10.5281/zenodo.6362701)

Simulates and fits RBS, EBS, ERD and NRA spectra rapidly.
    
    Copyright (C) 2021 - 2026 Jaakko Julin
    
    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 2 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.

Please see additional notes regarding copyrights of included open source code at the end of this document.

Additional information and resources might be available on [JaBS home page](http://users.jyu.fi/~jaakjuli/jabs/).

## Binary packages
Supported platforms are Windows, macOS and Linux.

Some ready-to-use binary packages for each [release](https://github.com/JYU-IBA/jabs/releases) for Windows and macOS are be available.
The Windows distribution includes two executables: `jabs.exe` (command line) and `qjabs.exe` (graphical interface).
No installation is required and all necessary data files are included.

The macOS binary is a disk image (dmg) of a regular application bundle (.app).
All necessary data files (stopping etc.) are included in these distributions, but the command line version is not.
You can install (compile) this with Homebrew if you want to, see see [instructions](INSTALL.md) on how to compile JaBS from sources. Since the application is from an unregistered developer, you have to follow Apple instructions on [how to open a Mac app from an unknown developer](https://support.apple.com/en-gb/guide/mac-help/mh40616/mac).

JaBS is tested on Linux, but binary packages are not currently available, but you can easily install JaBS from sources or you can contact the author for binaries.

## Getting started

One [example](example/) showing basic use is provided, along with more complex [test-cases](example/tests/). Try running `help` and `help commands` in the interactive mode. XML files in IDF format created by other programs can be imported.

See the [getting started](http://users.jyu.fi/~jaakjuli/jabs/jabs_getting_started.pdf) document.

## Installation from sources

See [instructions](INSTALL.md).

## Graphical user interface

Simple Qt-based [GUI](qjabs/) is provided. Scripts can be edited and run, simulated spectra and experimental spectra are plotted (if available).
      
## Interactive or scripted usage

Launch JaBS in interactive mode simply by running `jabs` or `jabs --interactive`. Scripts (i.e. files with commands identical to interactive mode input) can be given as command line parameters e.g. `jabs script.jbs`, piped in `jabs < script.jbs` or run using the interactive mode.

The interactive mode should be self-explanatory and an internal help is provided. Please see [the example script](example/example.jbs) to get started. Note that scripts are executed in the directory where the file is located, when opened in the GUI, but in the current working directory by the command-line program. This affects loading and saving filenames.

The scripting language has variables, quantities with units (`E = 2 MeV`), strings, lists (`th = [150deg, 160deg]`, `th[1]`, `do for [t in th]`), records (`p = {name: "Au", E: 2MeV}`, `p.E`), spectra as lists of records (`do for [c in spectrum("sim")] { t += c.counts }`, also reaction spectra and `spectra()`, reactions as records with `reactions()`), expressions, C-style compound assignments (`x += 5`, `i++`), tests (`assert(n == 3)`), script arguments (`load script "fit.jbs" a.dat 165deg` or `jabs fit.jbs -- a.dat 165deg`, read with `f = arg()`; `jabs -e 'th = 165deg' fit.jbs` runs statements first), writing files (`f = fopen("out.csv", "w")`, `fprintf(f, "%g\n", x)`, `fprint(f, a, b)`, `fclose(f)`), modules (`import foo` runs `foo.jbs` once, its variables and functions are then `foo.x` and `foo.f(x)`, see [docs/modules.md](docs/modules.md)), flow control (`if`, `while`, `do for`, `jump` to a target written as `name:`) and read access to the simulation, fit and detectors (e.g. `sim.energy`, `fit.chisq`, `det[1].theta`). Old scripts work as before. See [docs/syntax.md](docs/syntax.md) for the syntax. For example:

```
set ion 4He
set energy 2MeV
set sample Au 1000tfu Si 20000tfu
do for [th = 150:170:10] {
    set det theta th*1deg
    simulate
    save spectra (sprintf("theta_%g.csv", th))
}
```

User functions (`OSi() = sample.layer[2].conc["O"]/sample.layer[2].conc["Si"]`) are evaluated each time they are called. Functions with statements (`function scan(t1, t2) = { ... }`) can run commands, use flow control and local variables (`global x` writes a global variable) and `return` a value. Functions are always called as `f(x)`, without a space before the parenthesis. Results of a fit can be printed with uncertainties propagated from the covariances of the fit, e.g. `print result(sample.areal["Au"])` or `print result(OSi())`. Functions used in `result()` and `err()` must not have side effects (commands, assignments to global variables). See `help syntax`. Other scripts may be loaded, which in turn may load other scripts. Scripts are checked for errors before they are run, `jabs --check script.jbs` checks a script without running it. Interactive mode and the GUI have tab completion.

## Features
### Implemented
 - Basic RBS spectrum simulation with Rutherford and Andersen cross-sections. See [docs/simulation.md](docs/simulation.md) and [docs/cross_sections.md](docs/cross_sections.md).
 - Atomic data, electronic stopping and straggling given by [JIBAL](https://github.com/JYU-IBA/jibal). See [docs/stopping.md](docs/stopping.md).
 - Automatic simulation of recoil spectra when working in forward angles (ERDA) and simulation of both solutions (+/-) for RBS when possible
 - Arbitrary cross sections and reactions from R33 files. Both EBS (Q-value is zero) and particle-particle NRA are implemented. Screened cross sections (Andersen, L'Ecuyer, or computed from the universal, Thomas-Fermi or NLH potential). See [docs/reactions.md](docs/reactions.md).
 - Point-by-point and layered sample models. See [docs/sample.md](docs/sample.md).
 - Roughness using a gamma distribution and arbitrary roughness using files (weight and thickness tables)
 - Arbitrary geometry, detector and sample tilt can be expressed in arbitrary spherical coordinates
 - Transmission geometry
 - Non-linear detector calibration (polynomial of arbitrary degree) and constant detector energy resolution or timing resolution (for ToF detectors)
 - Different calibrations are possible for different elements (Z-specific calibration).
 - Multilayer foil in front of detector
 - Reading of experimental data, integer factor compress
 - Fitting to experimental spectrum (multidimensional non-linear least squares fitting)
 - Simultaneous multi-detector simulation and fitting. See [docs/detectors.md](docs/detectors.md).
 - Faster (less accurate) modes
 - Slower (more accurate) modes 
 - Two-phase fitting, where faster physics model is used in the beginning and more accurate (user configurable) model is turned on after the first phase is starting to converge. User can skip the faster fitting phase.
 - User defined "molecules" i.e. elements with fixed concentration ratios (e.g. you can fit C in SiO2 without changing Si/O ratio)
 - Kinematic (geometric) broadening due to finite detector size and beam spot
 - Stopping corrections can be supplied by user (Bragg correction) for a specific layer as well as similar corrections for straggling and yield
 - Testing of areal sum (counts) and residuals. Some test cases are run by the developer to check sanity and accuracy of simulations for every new release.
 - Higher accuracy mode using adaptive integration for more accurate handling of sharp peaks in cross sections (resonances) and accurate weighting of cross sections by (Gaussian) straggling. Average beam energy after scattering can also be calculated accurately, taking into account the so-called resonance effect.
 - Conversion tool from IDF to JaBS script (partial support)
 - Export of simulations to IDF (partial support)
 - Simulation of large angle plural scattering (dual scattering model), also for recoils (ERD first, then scattering). See [docs/ds_ms.md](docs/ds_ms.md).
 - Multiprocessor support when simulating multiple detectors and when fitting multiple parameters
 - Pile-up of pulse pairs with a trapezoidal (digital) or Gaussian (analog, CR-RC^n) shaper, with or without pile-up rejection, including tail pile-up (e.g. `set det live_time 100s real_time 102s pileup_shaper gaussian pileup_shaping 0.5us pileup_pair_resolution 0.4us` or `pileup_shaper trapezoid pileup_rise 1us pileup_flat 0.5us`). Second pulse of a pair is lost (`pileup_tail first`, default, peak detector holds the first maximum until conversion starts, see `pileup_conversion_delay`) or recorded (`both`), or the pair is recorded at the highest maximum (`sum`). See [docs/pileup.md](docs/pileup.md).
 - Small angle multiple scattering by the model of Amsel et al. (2003) with Thomas-Fermi or Lenz-Jensen potential (`set ms TF` or `set ms LJ`), or with tables for the universal potential (`set ms Universal`). The screening length is that of a fully stripped ion for H and He and includes the electrons bound to the ion, given by the ZBL degree of ionization, for heavier ions (`set ms_screening auto`, default); `bare`, `ZBL` and `neutral` set it for all ions. See [docs/ds_ms.md](docs/ds_ms.md).
 - Empirical low energy tail (exponential and flat) added to simulated spectra, e.g. for slit scattering (`set det tail_fraction 0.01 tail_length 20keV tail_flat 3e-6`). Tail counts are added, not moved from the peaks. See [docs/tail.md](docs/tail.md).

### Not implemented, but planned or being worked on
 - Support for more input and output data formats
 - Simulation of dead time
 - Simulation of time-of-flight spectra

### Distant future, if ever
 - Advanced fitting algorithms
 - Fitting of spectra from different measurements (different beam, fluence etc for each simulation)

### Known issues
 - Saving a detector to a file is not supported. Calibrations can be saved as a script.
 - Ad-hoc channeling correction is the same for all detectors
 - Import and export of IDF files might not produce intended results, since the IDF support is only partial. Use caution and common sense.

## Fitting

The multidimensional nonlinear least-squares fitting uses the Levenberg-Marquardt algorithm ([lm.c](src/lm.c)), linear algebra is from [GSL](https://www.gnu.org/software/gsl/).

Fit variables have physical limits (e.g. thicknesses and fluence can not be negative, resolution must be positive), and steps of the fit stay within them. A step where the simulation fails is rejected and the fit continues with a smaller step. Variables can start from zero (e.g. calibration offset). A variable that ends at its limit is reported as such, without an uncertainty. Fit stops when the step size (`set xtolerance`) or relative change of chi squared (`set chisq_tolerance`) is small enough, or when no step reduces chi squared. Simulated spectra are not perfectly smooth (e.g. the number of integration steps changes with a thickness), a derivative calculated across such a jump is wrong. When steps are rejected, the derivatives are calculated again with central differences. If chi squared increases also for vanishingly small steps, the result is a minimum within the accuracy of the simulation. A fit that does not reduce chi squared at all is an error. Uncertainties are calculated with central differences at the result, with difference steps of half the uncertainties. See [docs/fitting.md](docs/fitting.md) for details.

Example:

    jabs> add fit range [500:900] [1000:1200]
    jabs> fit *calib*,fluence,thick1
    jabs> show fit

Use `show fit variables` to see a list of variables that can be fitted. This list changes when the sample and detector(s) change. Using `*` or `?` wildcards is possible, the example above will add all calibration parameters of all detectors.

## Open source licenses

This repository contains following open source software, or parts of them:
 * Code derived from GSL (GNU Scientific Library) examples, e.g. in [fit.c](src/fit.c). Used under the terms of GPL v3.
 * Coordinate rotate routine from MCERD [rotate.c](src/rotate.c). Copyright Kai Arstila. Used under the terms of GPL v2.
 * Some routines from NetBSD, Copyright (c) 2011 The NetBSD Foundation, Inc. See [win_compat.c](src/win_compat.c) for the full copyright notice.
 * Qt Toolkit examples used under terms of the BSD license.
 * [Material Design](https://google.github.io/material-design-icons/) [icons](qjabs/icons) licensed under [Apache 2.0 license](https://www.apache.org/licenses/LICENSE-2.0.html).
 * Version tracking from Git, [cmake-git-version-tracking](https://github.com/andrew-hardin/cmake-git-version-tracking) Copyright (c) 2020 Andrew Harding. Used under the terms of [MIT License](https://raw.githubusercontent.com/andrew-hardin/cmake-git-version-tracking/master/LICENSE).

Binary distributions contain following open source software:
 * [Qt6](https://www.qt.io/) GUI is distributed under the provisions of [LGPL version 3](https://doc.qt.io/qt-6/lgpl.html). Qt Toolkit is Copyright (C) 2018 The Qt Company Ltd. and other contributors.
 * [libxml2](https://gitlab.gnome.org/GNOME/libxml2) library, used under the terms of [MIT License](https://www.opensource.org/licenses/mit-license.html). Copyright (C) 1998-2012 Daniel Veillard. 
 * [QCustomPlot](https://www.qcustomplot.com/), Copyright (C) 2011-2021 Emanuel Eichhammer. Used under the terms of GPL v3.
