"""Wraps section 4 of luna.f90 (subsections 4.1-4.4, verbatim) in a subroutine that takes
the separations directly, so the area code can be tested at chosen geometries.
Usage: python3 gen_areas.py ../luna.f90 build/areas_gen.f90"""
import sys
src = open(sys.argv[1]).read().split('\n')
i0 = next(i for i, l in enumerate(src) if 'SUBSECTION 4.1' in l)
i1 = next(i for i, l in enumerate(src) if 'SECTION 5: LIMB-DARKENING' in l) - 1
hdr = '''MODULE areamod
use lunamod
implicit none
CONTAINS
SUBROUTINE areas(nz,S_P,S_S,S_PS,p,s,prinny,subby,A_p,A_s)
implicit none
INTEGER :: nz, i
REAL(8), DIMENSION(nz) :: S_P, S_S, S_PS
REAL(8) :: p, s, temp
INTEGER, DIMENSION(nz) :: prinny, subby
REAL(8), DIMENSION(nz) :: x12, y12, x13, y13, x23, y23, cost1, sint1, cost2, sint2, c1, c2, c3, A_p, A_s
REAL(8) :: pin1, pout1, sin1, sout1, psin1, psout1
REAL(8), PARAMETER :: pi = 3.14159265358979323846D0
 pin1   = (1.0D0 - p)
 pout1  = (1.0D0 + p)
 sin1   = (1.0D0 - s)
 sout1  = (1.0D0 + s)
 psin1  = (p - s)
 psout1 = (p + s)
'''
open(sys.argv[2], 'w').write(hdr + '\n'.join(src[i0:i1]) + '\nEND SUBROUTINE areas\nEND MODULE areamod\n')
