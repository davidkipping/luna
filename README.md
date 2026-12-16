# LUNA

LUNA generates transit light curves of a planet with a single moon, analytically accounting for
shadow overlaps, stellar limb darkening and planet–moon dynamical motion (TTVs, TDVs, and the
moon's own transits).

Method paper: Kipping, D. M., 2011, *LUNA: an algorithm for generating dynamic planet–moon
transits*, MNRAS, 416, 689 ([arXiv:1105.3499](https://arxiv.org/abs/1105.3499)). Please cite it
if you use this code.

## Contents

This is LUNA **version 1.9** with its light-curve (forward) simulator. Earlier versions (1.4 to 1.8) are in the
git history.

| File | Purpose |
|---|---|
| `luna.f90` | LUNA itself (module `lunamod`): orbits, the 27-case area tree, limb darkening of the planet (`ldplanet`) and of the small moon (`ldsmall`) |
| `jasmine.f90` | Transit durations and the true anomaly at transit minimum |
| `transit.f90` | Converts fitted parameters to LUNA inputs, handles exposure-time resampling |
| `plotit.f90` | Example driver: sets a planet + moon system and writes `PRI_full.jam` |
| `seriesP.jam` | Example time array (time, flux, error, epoch) read by `plotit` |
| `1_Create_times.nb` | Mathematica notebook that makes the time array |
| `2_build.sh` | Builds the `3_luna` executable with gfortran |
| `4_plot.nb` | Mathematica notebook that plots the output |

## Building and running

```sh
./2_build.sh
./3_luna        # writes PRI_full.jam: time, flux
```

## Parameter notes

From v1.5, `is` is the mutual inclination of the moon's orbit to the barycentre's orbit, in
radians: 0 is coplanar prograde, π/2 polar, π coplanar retrograde (v1.4 used π/2 for coplanar).
`plotit.f90` passes it straight through `transit.f90` to `luna`. For isotropic sampling in a
fit, draw cos(is) uniformly on [-1, 1]. The moon's node `Os` is measured from the planet's
periapsis (only `wb + Os` enters the equations).

## Tests

`tests/run_tests.sh` builds small drivers against `luna.f90` and `transit.f90` and checks them
against independent references (a numerical area integral, a numpy port of the geometry, exact
uniform-source fluxes); see `tests/README.md`. It needs gfortran and python3 with numpy.

## License

Copyright (C) 2011-2026 David Kipping. LUNA is free software, released under the GNU General
Public License, version 3 (GPL-3.0); see `LICENSE`. Earlier releases (up to commit 1047c21)
were distributed under the MIT license, and copies obtained under those terms keep them.

Up to version 1.8 the planet's limb darkening came from Mandel & Agol's `occultquad`
(`mandel.f`, under its authors' terms; still in the git history). From version 1.9 it is
LUNA's own `ldplanet`, written from the published mathematics: in the star's interior, the
mean-value series with a proven error bound of Hippke et al. (pizzetti), after Pizzetti
(1909); elsewhere, the Mandel & Agol (2002) solution with exact elliptic integrals. Please
also cite Mandel & Agol (2002), ApJ, 580, L171.
