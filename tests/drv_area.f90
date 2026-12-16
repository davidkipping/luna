PROGRAM drv_area
! Calls LUNA's area code (section 4 of luna.f90, wrapped by gen_areas.py) at given
! separations. In: area_in.bin = n, p, s, SP(n), SS(n), SPS(n). Out: area_out.bin =
! prinny(n), subby(n), A_p(n), A_s(n).
use areamod
implicit none
INTEGER :: n
REAL(8) :: p, s
REAL(8), ALLOCATABLE :: SP(:), SS(:), SPS(:), Ap(:), As(:)
INTEGER, ALLOCATABLE :: pr(:), sb(:)
open(1,file='area_in.bin',access='stream',form='unformatted',status='old')
read(1) n, p, s
allocate(SP(n),SS(n),SPS(n),Ap(n),As(n),pr(n),sb(n))
read(1) SP, SS, SPS
close(1)
call areas(n,SP,SS,SPS,p,s,pr,sb,Ap,As)
open(2,file='area_out.bin',access='stream',form='unformatted',status='replace')
write(2) pr, sb, Ap, As
close(2)
END PROGRAM
