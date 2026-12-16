#!/bin/bash
# Builds the test drivers against ../luna.f90 and ../transit.f90, then runs the tests.
# Usage: ./run_tests.sh [--full]      (needs gfortran and python3 with numpy)
set -e
cd "$(dirname "$0")"
FC=${FC:-gfortran}
mkdir -p build
python3 gen_areas.py ../luna.f90 build/areas_gen.f90
cd build
$FC -O3 -c ../../jasmine.f90 ../../luna.f90 ../../transit.f90 areas_gen.f90
$FC -O3 -o drv_area ../drv_area.f90 luna.o areas_gen.o
$FC -O3 -o drv_lc ../drv_lc.f90 jasmine.o luna.o transit.o
$FC -O3 -o drv_ld ../drv_ld.f90 luna.o
$FC -O3 -o drv_planet ../drv_planet.f90 luna.o
cd ..
python3 test_luna.py "$@"
