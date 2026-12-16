PROGRAM drv_lc
! Light curves from luna and from transit.f90's luna_inreach, same inputs.
! In: lc_in.bin = nz, limb, reverse, 20 parameters, t(nz). Out: lc_out.bin = F_luna(nz), F_inreach(nz).
! Parameters: Pb,T_b,p,ab,eb,wb,bb,Ps,phi_s,s,as,es,ws,is,Os,Msp,u1,u2,fplan,(unused)
use lunamod
use transitmod, ONLY: luna_inreach
implicit none
INTEGER :: nz, limb, rev
REAL(8) :: q(20)
REAL(8), ALLOCATABLE :: t(:), F(:), G(:)
open(1,file='lc_in.bin',access='stream',form='unformatted',status='old')
read(1) nz, limb, rev
read(1) q
allocate(t(nz),F(nz),G(nz))
read(1) t
close(1)
call luna(t,q(1),q(2),q(3),q(4),q(5),q(6),q(7),q(8),q(9),q(10),q(11),q(12),q(13),q(14),&
          q(15),q(16),q(17),q(18),q(19),rev.EQ.1,nz,0,0,limb,F)
call luna_inreach(t,q(1),q(2),q(3),q(4),q(5),q(6),q(7),q(8),q(9),q(10),q(11),q(12),q(13),q(14),&
          q(15),q(16),q(17),q(18),q(19),rev.EQ.1,nz,0,0,limb,G)
open(2,file='lc_out.bin',access='stream',form='unformatted',status='replace')
write(2) F, G
close(2)
END PROGRAM
