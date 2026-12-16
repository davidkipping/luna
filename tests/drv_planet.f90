PROGRAM drv_planet
! Calls ldplanet directly. In: pl_in.bin = n, p, u1, u2, z(n). Out: pl_out.bin = F(n).
use lunamod
implicit none
INTEGER :: n
REAL(8) :: p, u1, u2
REAL(8), ALLOCATABLE :: z(:), F(:)
open(1,file='pl_in.bin',access='stream',form='unformatted',status='old')
read(1) n, p, u1, u2
allocate(z(n),F(n))
read(1) z
close(1)
call ldplanet(z,u1,u2,p,F,n)
open(2,file='pl_out.bin',access='stream',form='unformatted',status='replace')
write(2) F
close(2)
END PROGRAM
