#!/bin/bash
#

compiler='gfortran'
rm -f *~ *.mod *.o plotit
$compiler -O3 -c jasmine.f90
$compiler -O3 -c mandel.f
$compiler -O3 -c luna.f90
$compiler -O3 -c transit.f90
$compiler -O3 -o 3_luna plotit.f90 *.o