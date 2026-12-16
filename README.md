# LUNA

LUNA generates transit light curves of a planet with a single moon, analytically accounting for
shadow overlaps, stellar limb darkening and planet–moon dynamical motion (TTVs, TDVs, and the
moon's own transits).

Method paper: Kipping, D. M., 2011, *LUNA: an algorithm for generating dynamic planet–moon
transits*, MNRAS, 416, 689 ([arXiv:1105.3499](https://arxiv.org/abs/1105.3499)). Please cite it
if you use this code.

## Contents

This is LUNA **version 1.4** with its light-curve simulator.

| File | Purpose |
|---|---|
| `luna.f90` | LUNA itself (module `lunamod`): orbits, the 27-case area tree, small-moon limb darkening |
| `mandel.f` | Mandel & Agol (2002) quadratic limb-darkening routine for the planet |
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

In `transit.f90` the moon's inclination input is a cos(i_s)-like code: values in [-1, 1) give a
prograde orbit with i_s = acos(x), values in [1, 3) a retrograde one with i_s = acos(x - 2) + π.
In v1.4's convention i_s = π/2 is coplanar with the planet's orbit, so an input of 0 is a
coplanar prograde moon. The moon's node `Os` is measured from the planet's periapsis (only
`wb + Os` enters the equations).

## License

MIT; see `LICENSE`. The MIT license covers the LUNA code only. `mandel.f` contains the
Mandel & Agol (2002) `occultquad` routine, which keeps its original authors' terms; please
cite Mandel & Agol (2002), ApJ, 580, L171 if you use it.
