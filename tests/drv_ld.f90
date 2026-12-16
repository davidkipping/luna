PROGRAM drv_ld
! Calls ldsmall directly. In: ld_in.bin = n, r, c1..c4, S(n), A(n). Out: ld_out.bin = I0(n).
use lunamod
implicit none
INTEGER :: n
REAL(8) :: r, c(4)
REAL(8), ALLOCATABLE :: S(:), A(:), I0(:)
open(1,file='ld_in.bin',access='stream',form='unformatted',status='old')
read(1) n, r, c
allocate(S(n),A(n),I0(n))
read(1) S, A
close(1)
call ldsmall(S,A,c(1),c(2),c(3),c(4),r,I0,n)
open(2,file='ld_out.bin',access='stream',form='unformatted',status='replace')
write(2) I0
close(2)
END PROGRAM
