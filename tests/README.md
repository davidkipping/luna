# LUNA tests

`./run_tests.sh` builds small Fortran drivers against `../luna.f90` and `../transit.f90`
(gfortran; set `FC` to use another compiler) and runs `test_luna.py` (python3 with numpy).
`./run_tests.sh --full` runs larger sweeps. A few minutes either way.

What is tested, against references that share no code with LUNA:

| # | Test | Reference |
|---|---|---|
| 1 | The reference itself | closed-form lens areas |
| 2 | Case 14, every subcase, several planet/moon sizes | `ref_area`: the moon's area inside the star and outside the planet, integrated numerically |
| 3 | All principal cases, random geometries | `ref_area` |
| 4 | Star, planet and moon exactly in line | `ref_area` |
| 5 | No NaN near contacts, for nested discs, or a zero-size moon | finiteness |
| 6 | Uniform-source light curves (eccentric, and in line) | exact flux from an independent numpy port of the geometry |
| 7 | Kepler's equation: continuous in e, exact at e = 0 | flux differences |
| 8 | Front/back test; invalid orbits return NaN | line-of-sight coordinates |
| 9 | `ldsmall` at its case boundaries | continuity |
| 10 | `transit.f90`'s `luna_inreach` | `luna`: identical but for an ulp or two at a few points (v1.8's warm-started Kepler) |
| 11 | `ldplanet` (planet limb darkening), including within 1e-15 of each contact | numerical integral over the stellar radius |

Files: `reference.py` (area reference and geometry port), `harness.py` (runs the drivers),
`gen_areas.py` (wraps section 4 of `luna.f90`, verbatim, so the area code can be called at
chosen separations), `drv_*.f90` (drivers), `compare_elome.py` (optional, below).

## Comparison with elome

`compare_elome.py` compares LUNA with [elome](https://github.com/davidkipping/elome), an
independent planet + moon model with exact limb darkening. elome needs MLX (Apple silicon,
Python >= 3.10). Run it after `run_tests.sh` has built the drivers:

    python3 compare_elome.py

With a uniform source the two agree to ~1e-11. With quadratic limb darkening the only
difference is LUNA's small-moon approximation for the moon: ~0.5, 7 and 37 ppm for moon
radii of 0.01, 0.03 and 0.06 stellar radii, and about three times that during mutual events.
