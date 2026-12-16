MODULE transitmod

use lunamod
use jasminemod
implicit none
      
contains
      
      
!=======================================================================
SUBROUTINE transit(Rin,nz,ressy,show,globalflag,&
                   tobs,fobs,sigfobs,epoch_seq,fobswei,sigfobswei,&
                   Nresam,integ_big,flick,seccy,&
                   nparam,OOTlen,nparamorig,taulen)
         
 implicit none
      
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 INTEGER, INTENT(IN) :: nparam, OOTlen, nparamorig, taulen
 REAL(8), INTENT(IN) :: flick
 INTEGER, INTENT(IN) :: nz, Nresam, show, globalflag, seccy     
 REAL(8), DIMENSION(nparam) :: Rin           ! R in vector      
 REAL(8), INTENT(IN) :: integ_big
 REAL(8) :: chi2                                ! merit function of fit
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 INTEGER :: i, j
 ! Data terms
 REAL(8), DIMENSION(nz), INTENT(IN) :: tobs, fobs, sigfobs, fobswei, sigfobswei
 INTEGER, DIMENSION(nz), INTENT(IN) :: epoch_seq
 REAL(8), DIMENSION(nz) :: tdiff, flux, ressy
 REAL(8), DIMENSION(OOTlen) :: OOTvec, weivec
 REAL(8), DIMENSION(taulen) :: tauvec
 !!REAL(8), DIMENSION(OOSlen) :: OOSvec
 ! Parameters
 REAL(8) :: p, rhomstar, bp, Pdays, samrecip, u1, tmid, w1, w2!, u1pu2
 REAL(8) :: rhoplan, rhosat, phi_s, Rsp, asp_p, es, ws, is, Os, Msp
 ! Derived parameters
 REAL(8) :: u2, p2, b2, wrad, wavP, wavS, e, aR, as, s, rhoP, rhoS, Ps
 REAL(8) :: secpri, tsec, secphas, fpri
 REAL(8) :: tT, tF, DurP, t12, t34, rhostar, ideg, RVoffset, s14
 ! Blending stuff
 REAL(8), DIMENSION(17) :: gam
 REAL(8), DIMENSION(nz) :: gammy
 REAL(8), DIMENSION(nz*Nresam) :: gammy_big
 REAL(8) :: gamrecip, sam, gamglobal
 ! Explosion variables
 INTEGER :: k_big, k_max, nz_big
 REAL(8) :: Ndash, integ_small
 ! Explosion flag array
 INTEGER, DIMENSION(nz) :: explo
 ! Unflattened arrays
 REAL(8), DIMENSION(Nresam,nz) :: t_arr, flux_arr
 ! Flattened arrays
 REAL(8), DIMENSION(nz*Nresam) :: t_big
 REAL(8), DIMENSION(nz*Nresam) :: mulimb0!, b0
 INTEGER, DIMENSION(nz*Nresam) :: epoch_seq_big
 ! show=1 variables
 REAL(8), DIMENSION(nz) :: res
 REAL(8) :: time, epoch, epochmid, tmidfold, tsecfold
 REAL(8), PARAMETER :: pi = 3.14159265358979323846D0
 REAL(8), PARAMETER :: Grv = 6.67428D-11
 REAL(8), PARAMETER :: third = 0.333333333333333333D0
 REAL(8), PARAMETER :: Grvx = 5.2864092327892624D-2 ! Grvx = (86400^2*Grv)/(3pi)
 LOGICAL :: reverse

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
 ! === 1.0 DECLARATIONS ===
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 gam(:)  = 1.0D0

 ! PLANET TERMS
 p = Rin(1)   ! Planet's size
 rhomstar = Rin(2)  ! rho_{*}
 bp = Rin(3)  ! Barycentre's impact parameter
 Pdays = Rin(4)     ! Barycentre's period [days]
 gamglobal = 1.0D0       ! Blending factor
 samrecip = TINY(1.0D0) !DABS(Rin(7)) ! Fp/F*
 w1 = Rin(6)    ! Limb darkening w1
 w2 = Rin(7) ! Limb darkening w2
 tmid = Rin(5)     ! Barycentre's transit time
 e = 2.0D-8 ! Barycentre's e
 wrad = 0.7853981633974483D0 ! Barycentre's w DATAN2(hb,kb)

 ! MOON TERMS
 Ps = Rin(8)			! Moon's period [days]
 asp_p = Rin(9)			! a_{SP}/R_P
 phi_s = Rin(10)		! Moon's phase angle [radians]
 is = Rin(11)		        ! Moon's inclination
 Os = Rin(12) 			! Moon's longitude of ascending node [radians]
 es = 2.0D-8			! Moon's h
 ws = 0.7853981633974483D0	! Moon's k
 Msp = Rin(13)			!(DSQRT((rhomsat/rhomplan)**3))*Rsp**3 ! Moon/Planet mass
 Rsp = Rin(14)			! Moon's radius
 IF( Rsp .LT. 0.0D0 ) THEN
   reverse = .TRUE.
   Rsp = -Rsp
   !write(*,*) 'l'
 ELSE
   reverse = .FALSE.
 END IF

 ! LUNA v1.5: is is the mutual inclination in radians, passed straight through
 ! (0 = coplanar prograde, pi/2 = polar, pi = coplanar retrograde)

 ! tauarray
 IF( globalflag .EQ. 0 ) THEN
   DO i=1,taulen
     tauvec(i) = Rin(nparamorig+i)
   END DO
 END IF

 ! Override secondary eclipses if sec flag is off
 IF( seccy .NE. 1 ) THEN
   samrecip = 1.0D0 ! Dummy Fp/F*
 END IF

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
 ! === 2.0 CONVERT FITTED PARAMETERS ===
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 nz_big = nz*Nresam

 ! Simple ones
 p2 = p*p
 b2 = bp*bp
 s = Rsp*p

 ! Calculate wavP
 wavP = (2.5D0*pi) - wrad
 IF (wavP > (2.0D0*pi)) THEN
   wavP = wavP - (2.0D0*pi)
 END IF
 wavS = wavP + pi
 IF (wavS > (2.0D0*pi)) THEN
   wavS = wavS - (2.0D0*pi)
 END IF
 ! Calculate varrhoP and varrhoS
 rhoP = (1.0D0-e*e)/(1.0D0+e*DCOS(wavP))
 rhoS = (1.0D0-e*e)/(1.0D0+e*DCOS(wavS))

 ! Convert rhoplan to as
 rhoplan = Grvx*(1.0D0+Msp)*Ps**2
 rhoplan = asp_p**3/rhoplan
 rhosat = (rhoplan*Msp)/(DABS(Rsp)**3)
 as = (asp_p*p)/(1.0D0+Msp)

 ! Convert rhomstar to aR (keep units in days)
 aR = (rhomstar*Grv)/(3.0D0*pi)
 aR = aR + ((as**3*(1.0D0+Msp)**3)/((Ps*86400.0D0)**2))
 aR = ( aR*(Pdays*86400.0D0)**2 )**third

 ! Get u2
 u2 = DSQRT(w1) !u1+u2
 u1 = 2.0D0*u2*w2
 u2 = u2 - u1
 ! Override secondary eclipses to have no LD
 IF ( seccy .EQ. 1 ) THEN
   u1 = 0.0D0
   u2 = 0.0D0
 END IF

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
 ! === 3.0 TIME ARRAY ===
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
 ! 3.1 Offset time array for mid-transit time
 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

 DO i = 1,nz
   IF( globalflag .EQ. 1 .OR. seccy .EQ. 1 ) THEN
     ! Use a global tmid time
     tdiff(i) = tobs(i) - tmid
   ELSE IF( globalflag .EQ. 0 .AND. seccy .EQ. 0 ) THEN
     ! Use individual transit times
     tdiff(i) = tobs(i) - tauvec(epoch_seq(i))
     !tdiff(i) = tobs(i) - tmid ! Temp holding until intelligence.o included
   END IF
 END DO

 DO i = 1,nz
   IF( tobs(i) .GE. 54964.51146512045D0 .AND. tobs(i) .LT. 55002.51997350468D0 ) THEN
     gammy(i) = gam(1)
   ELSE IF( tobs(i) .GE. 55002.51997350468D0 .AND. tobs(i) .LT. 55093.2147943383D0 ) THEN
     gammy(i) = gam(2)
   ELSE IF( tobs(i) .GE. 55093.2147943383D0 .AND. tobs(i) .LT. 55185.375810579266D0 ) THEN
     gammy(i) = gam(3)
   ELSE IF( tobs(i) .GE. 55185.375810579266D0 .AND. tobs(i) .LT. 55276.48955000917D0 ) THEN
     gammy(i) = gam(4)
   ELSE IF( tobs(i) .GE. 55276.48955000917D0 .AND. tobs(i) .LT. 55372.44940168748D0 ) THEN
     gammy(i) = gam(5)
   ELSE IF( tobs(i) .GE. 55372.44940168748D0 .AND. tobs(i) .LT. 55467.015344030755D0 ) THEN
     gammy(i) = gam(6)
   ELSE IF( tobs(i) .GE. 55467.015344030755D0 .AND. tobs(i) .LT. 55515.99331677365D0 ) THEN
     gammy(i) = gam(7)
   ELSE IF( tobs(i) .GE. 55515.99331677365D0 .AND. tobs(i) .LT. 55642.53724335384D0 ) THEN
     gammy(i) = gam(8)
   ELSE IF( tobs(i) .GE. 55642.53724335384D0 .AND. tobs(i) .LT. 55728.994186294054D0 ) THEN
     gammy(i) = gam(9)
   ELSE IF( tobs(i) .GE. 55739.835638486584D0 .AND. tobs(i) .LT. 55833.277845301614D0 ) THEN
     gammy(i) = gam(10)
   ELSE IF( tobs(i) .GE. 55834.1986379302D0 .AND. tobs(i) .LT. 55931.33445044336D0 ) THEN
     gammy(i) = gam(11)
   ELSE IF( tobs(i) .GE. 55932.418064826525D0 .AND. tobs(i) .LT. 56015.03062305053D0 ) THEN
     gammy(i) = gam(12)
   ELSE IF( tobs(i) .GE. 56015.72674011688D0 .AND. tobs(i) .LT. 56106.066162428935D0 ) THEN
     gammy(i) = gam(13)
   ELSE IF( tobs(i) .GE. 56107.13008618061D0 .AND. tobs(i) .LT. 56204.331588511515D0 ) THEN
     gammy(i) = gam(14)
   ELSE IF( tobs(i) .GE. 56206.50817485861D0 .AND. tobs(i) .LT. 56304.13718779086D0 ) THEN
     gammy(i) = gam(15)
   ELSE IF( tobs(i) .GE. 56305.08740097D0 .AND. tobs(i) .LT. 56390.96969746D0 ) THEN
     gammy(i) = gam(16)
   ELSE IF( tobs(i) .GE. 56390.97969746D0 .AND. tobs(i) .LT. 66390.96969746D0 ) THEN
     gammy(i) = gam(17)
   ELSE
     gammy(i) = 1.0D0
   END IF
 END DO

 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
 ! 3.2 Jasmine Call
 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~    

 ! We call Jasmine here so that we may implement
 ! selecive resampling

 ! Jasmine calculates various durations in an exact manner
 call jasmine(bp,p,e,wrad,aR,Pdays,0,&
      tT,tF,DurP,t12,t34,rhostar,ideg,secpri,s14,RVoffset,fpri)
 ! Use Jasmine's secpri value to get tsec & secphas
 !secpri = 0.5D0*86400.0D0*Pdays
 !fpri = 1.5707963267948966D0 - wrad
 tsec = (secpri/86400.0D0) + tmid
 secphas = secpri/(86400.0D0*Pdays)

 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
 ! 3.3 Explode the time array
 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

 ! We now have to 'explode' the time array
 ! This is part of the process for accounting for the integration time
 ! of each time stamp.
 ! CAVEATS:
 ! * If m=0, no integration is required.
 ! * If we are in OOT, no integation is required (we define intransit times stamps
 !   as those < 1.1*0.5*(t_T + integration_time) (the 1.1 gives a 10% safety net)
 ! * Points which are exploded are assigned a logic flag 1 in the exploded(i) array

 IF( Nresam .GT. 1 ) THEN ! We only need to do this if Nresam > 1
  ! Stage one, create 2D time array
  k_big = 0
  Ndash = 0.5D0*(Nresam+1.0D0)     ! These two are commonly used
  integ_small = integ_big/Nresam   ! later, so easier to define here
  DO i=1,nz
   ! You add a 2nd condition here eg selective resampling, SC/LC mixed data, etc
   IF( sigfobs(i) .LE. flick ) THEN ! All data before this point is LC
    explo(i) = 1 ! Explosion is occuring, flag it
    DO j=1,Nresam
     ! Performing explosion
     k_big = k_big + 1
     t_arr(j,i) = tdiff(i) + (j-Ndash)*integ_small
     ! Stage two, flatten the 2D array into a 1D array
     t_big(k_big) = t_arr(j,i)
     gammy_big(k_big) = gammy(i)
     epoch_seq_big(k_big) = epoch_seq(i)
    END DO
   ELSE
    k_big = k_big + 1
    explo(i) = 0 ! No explosion occured for this timestamp
    t_big(k_big) = tdiff(i)
    gammy_big(k_big) = gammy(i)
    epoch_seq_big(k_big) = epoch_seq(i)
   END IF
  END DO
  k_max = k_big
 ELSE
  ! Infinitessimal integration time => go as normal
  DO i=1,nz
   t_big(i) = tdiff(i)
   gammy_big(i) = gammy(i)
   explo(i) = 0
   epoch_seq_big(i) = epoch_seq(i)
  END DO
  k_max = nz
 END IF

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
 ! === 4.0 GENERATE LIGHTCURVE ===
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
 ! 4.1 Main call to LUNA
 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

 call luna_inreach(t_big,Pdays,0.0D0,p,aR,e,wrad,bp,&
      Ps,phi_s,s,as,es,ws,is,Os,Msp,&
      u1,u2,fpri,reverse,&
      k_max,0,0,1,mulimb0)

 !  ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
 ! 4.2 Transformations
 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

 ! Define reciprocals of various parameters to speed up computation
 sam = 1.0D0/samrecip
 gamrecip = 1.0D0/gamglobal ! gam = blending factor
 DO i=1,k_max
   ! PERFORM MODEL -> OBSERVATIONS TRANSFORMATIONS
   ! i) Secondary Eclipse Transformation
   mulimb0(i) = mulimb0(i) + (sam-1.0D0)
   mulimb0(i) = mulimb0(i)*samrecip
   ! ii) Blending Transformation
   mulimb0(i) = mulimb0(i) + (gammy_big(i)-1.0D0)
   mulimb0(i) = mulimb0(i)/gammy_big(i)
   mulimb0(i) = mulimb0(i) + (gamglobal-1.0D0)
   mulimb0(i) = mulimb0(i)*gamrecip
 END DO

 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
 ! 4.3 Implode the flux array
 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

 ! Implode the flux array, using standard binning
 ! First stage is to un-flatten the flux array from a
 ! a 1D vector to a 2D array

 IF( Nresam .GT. 1 ) THEN  ! Nresam>1 => implosions required
  k_big = 0
  DO i=1,nz
   ! For ith point, is an implosion needed?
   IF( explo(i) == 1 ) THEN
    ! Stage one, un-flatten the flux array
    DO j=1,Nresam
     k_big = k_big + 1
     flux_arr(j,i) = mulimb0(k_big)
    END DO
    ! Stage two, perform binning
    flux(i) = 0.0D0
    DO j=1,Nresam
     flux(i) = flux(i) + flux_arr(j,i)
    END DO
    flux(i) = flux(i)/Nresam
   ELSE
    k_big = k_big + 1
    flux(i) = mulimb0(k_big)
   END IF
  END DO
 ELSE
 ! Infinitessimal integration time => go as normal
  DO i=1,nz
   flux(i) = mulimb0(i)
  END DO
 END IF

 ! Linear optimization of OOTsfobswei, sigfobswei
 OOTvec(:) = 0.0D0; weivec(:) = 0.0D0
 DO j=1,OOTlen
   DO i=1,nz
     IF( epoch_seq(i) .EQ. j ) THEN
       OOTvec(j) = OOTvec(j) + flux(i)*fobswei(i)
       weivec(j) = weivec(j) + flux(i)*flux(i)*sigfobswei(i)
     END IF
   END DO
   IF( weivec(j) .NE. 0.0D0 ) THEN
     OOTvec(j) = OOTvec(j)/weivec(j)
   ELSE
     OOTvec(j) = 1984.0D0 ! error flag
   END IF
 END DO
 OOTvec(:) = 1.0D0

 ! Now normalize
 DO i=1,nz
   ! iii) OOT Transformation
   flux(i) = flux(i)*OOTvec(epoch_seq(i))
 END DO

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
 ! === 5.0 PRINT RESULTS ===
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 res(:) = 0.0D0
 ! PRIMARY TRANSIT
 IF (show == 1) then
 ! First we do full lightcurve
   open(unit=91,file=TRIM('PRI_full.jam'))
   DO i=1,nz
     IF( globalflag .EQ. 1 .OR. seccy .EQ. 1 ) THEN
       time = tdiff(i) + tmid
     ELSE IF( globalflag .EQ. 0 .AND. seccy .EQ. 0 ) THEN
       time = tdiff(i) + tauvec(epoch_seq(i))
     END IF
     res(i) = ( fobs(i) - flux(i) )*1.0D6
     write(91,*) time,flux(i)
   END DO
   close(91)
 ! Next we do the the folded LC
   epochmid = tmid/Pdays
   tmidfold = tmid - epochmid*Pdays
   !open(unit=92,file='PRI_fold.jam')
   DO i=1,nz
     IF( globalflag .EQ. 1 .OR. seccy .EQ. 1 ) THEN
       time = tdiff(i) + tmid
     ELSE IF( globalflag .EQ. 0 .AND. seccy .EQ. 0 ) THEN
       time = tdiff(i) + tauvec(epoch_seq(i))
     END IF
     epoch = time/(Pdays)
     time = time - epoch*Pdays
     time = time - tmidfold
     IF( time .GE. 0.5D0*Pdays) THEN
       time = time - Pdays
     ELSE IF( time .LE. (-0.5D0*Pdays)) THEN
       time = time + Pdays
     END IF
     !write(92,*) time,fobs(i),sigfobs(i),flux(i)
   END DO
   !close(92) 
 END IF
 ! SECONDARY ECLIPSE
 IF (show == 2) THEN
   ! First we do full lightcurve
   open(unit=93,file='SEC_full.jam')
   DO i=1,nz
     time = tdiff(i) + tmid
     res(i) = ( fobs(i) - flux(i) )*1.0D6
     write(93,*) time,fobs(i),sigfobs(i),flux(i)
   END DO
   close(93)
   ! Next we do the the folded LC
   epochmid = tsec/Pdays
   tsecfold = tsec - epochmid*Pdays
   open(unit=94,file='SEC_fold.jam')
   DO i=1,nz
     time = tdiff(i)+tmid
     epoch = time/(Pdays)
     time = time - epoch*Pdays
     time = time - tsecfold
     IF( time .GE. 0.5D0*Pdays) THEN
       time = time - Pdays
     ELSE IF( time .LE. (-0.5D0*Pdays)) THEN
       time = time + Pdays
     END IF
     write(94,*) time,fobs(i),sigfobs(i),flux(i)
   ENDDO
   close(94) 
 END IF

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
 ! === 6.0 COMPUTE CHI^2 ===
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
 ! 6.1 Basic chi^2
 ! ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

 ! Calculated flux = flux(i)
 ! Observed flux = fobs(i)
 ! Observed error = sigfobs(i)
 chi2=0.0D0
 DO i=1,nz
   chi2 = chi2 + ((flux(i) - fobs(i))/sigfobs(i))**2
 END DO

 DO i=1,nz
   ressy(i) = flux(i) - fobs(i)
 END DO

 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
 ! === 7.0 CLOSE PROGRAM ===
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

END SUBROUTINE transit
!=======================================================================

!=======================================================================
SUBROUTINE luna_inreach(t,Pb,T_b,p,ab,eb,wb,bb,Ps,phi_s,s,as,es,ws,is,Os,Msp,&
                        u1,u2,fplan,reverse,nz,show,animate,limb,ItotL)
! A drop-in replacement for luna, with the same arguments and, point for
! point, the same output: luna is called only on the time stamps from which
! the planet or the moon may reach the star (inreach), and every other
! point is set to exactly 1, the value luna itself returns there. (From
! v1.8, luna's Kepler solve starts from the previous time stamp's solution,
! so a few kept points can differ from a full luna call by an ulp or two.)

 implicit none
 INTEGER, INTENT(IN) :: nz, show, animate, limb
 REAL(8), INTENT(IN) :: Pb, T_b, p, ab, eb, wb, bb
 REAL(8), INTENT(IN) :: Ps, phi_s, s, as, es, ws, is, Os, Msp
 REAL(8), INTENT(IN) :: u1, u2, fplan
 LOGICAL, INTENT(IN) :: reverse
 REAL(8), DIMENSION(nz), INTENT(IN) :: t
 REAL(8), DIMENSION(nz), INTENT(OUT) :: ItotL
 LOGICAL, DIMENSION(nz) :: keep
 REAL(8), DIMENSION(nz) :: t_in, F_in
 INTEGER :: n_in, show_, animate_, limb_

 show_ = show; animate_ = animate; limb_ = limb
 call inreach(t,nz,Pb,T_b,ab,eb,wb,bb,fplan,p,s,as,es,Msp,keep)
 n_in = COUNT(keep)
 ItotL(:) = 1.0D0
 IF( n_in .GT. 0 ) THEN
   t_in(1:n_in) = PACK(t,keep)
   call luna(t_in(1:n_in),Pb,T_b,p,ab,eb,wb,bb,Ps,phi_s,s,as,es,ws,is,Os,Msp,&
             u1,u2,fplan,reverse,n_in,show_,animate_,limb_,F_in(1:n_in))
   ItotL(:) = UNPACK(F_in(1:n_in),keep,ItotL)
 END IF

END SUBROUTINE luna_inreach
!=======================================================================

!=======================================================================
SUBROUTINE inreach(t,n,Pb,T_b,ab,eb,wb,bb,fplan,p,s,as,es,Msp,keep)
! Flags (keep = .TRUE.) the time stamps from which the planet or the moon may
! occult the star; at every other one luna returns exactly 1. Arguments are
! luna's. With u = f + wb, the barycentre's sky distance is at least
! ab(1-eb)|cos u|, and the planet and moon lie within as(1+es)*max(Msp,1) of
! it, so beyond |cos u| = c both are off the star's disc. That leaves an arc
! of u about pi/2 (transit) and one about 3pi/2, where both bodies are behind
! the star (luna's front/back test, v1.6+) whenever ab(1-eb) sin(ib) cos(du)
! exceeds that reach in depth. The arcs map exactly to mean anomaly; the test
! is then one reduction per time stamp. Anything the bound cannot settle
! (close-in orbits, invalid inputs) is kept.

 implicit none
 INTEGER, INTENT(IN) :: n
 REAL(8), DIMENSION(n), INTENT(IN) :: t
 REAL(8), INTENT(IN) :: Pb, T_b, ab, eb, wb, bb, fplan, p, s, as, es, Msp
 LOGICAL, DIMENSION(n), INTENT(OUT) :: keep
 INTEGER :: i
 REAL(8) :: A, R, rmin, c, du, cosib, sinib, M_ref, Mt, lo1, len1, lo2, len2
 LOGICAL :: behind
 REAL(8), PARAMETER :: pi = 3.14159265358979323846D0
 REAL(8), PARAMETER :: twopi = 6.283185307179586D0
 REAL(8), PARAMETER :: halfpi = 1.5707963267948966D0
 REAL(8), PARAMETER :: margin = 1.0D-6     ! [rad] in u, against rounding

 keep(:) = .TRUE.
 IF( eb .LT. 0.0D0 .OR. eb .GE. 1.0D0 .OR. es .LT. 0.0D0 .OR. es .GE. 1.0D0 ) RETURN
 A = as*(1.0D0 + es)                              ! moon's largest offset
 R = 1.0D0 + MAX(p + Msp*A, s + A)                ! reach from the barycentre
 rmin = ab*(1.0D0 - eb)
 c = R/rmin
 cosib = bb/( ab*(1.0D0 - eb**2)/(1.0D0 + eb*DSIN(wb)) )
 IF( c .GE. 0.9D0 .OR. DABS(cosib) .GT. 1.0D0 ) RETURN
 sinib = DSQRT(1.0D0 - cosib**2)
 du = DASIN(c) + margin
 behind = rmin*sinib*DCOS(du) .GT. A*MAX(1.0D0,Msp)*(1.0D0 + margin)

 ! arcs in mean anomaly: start lo, length len (both in [0, 2pi))
 lo1 = Mof(halfpi - du - wb)
 len1 = MODULO(Mof(halfpi + du - wb) - lo1, twopi)
 lo2 = Mof(halfpi + pi - du - wb)
 len2 = MODULO(Mof(halfpi + pi + du - wb) - lo2, twopi)
 M_ref = Mof(fplan)
 DO i=1,n
   Mt = twopi*(t(i) - T_b)/Pb + M_ref
   keep(i) = MODULO(Mt - lo1, twopi) .LE. len1
   IF( .NOT. behind ) keep(i) = keep(i) .OR. MODULO(Mt - lo2, twopi) .LE. len2
 END DO

 CONTAINS

   REAL(8) FUNCTION Mof(f)
   ! mean anomaly at true anomaly f, in [0, 2pi)
   REAL(8), INTENT(IN) :: f
   REAL(8) :: E
   E = 2.0D0*DATAN2(DSQRT(1.0D0-eb)*DSIN(0.5D0*f), DSQRT(1.0D0+eb)*DCOS(0.5D0*f))
   Mof = MODULO(E - eb*DSIN(E), twopi)
   END FUNCTION Mof

END SUBROUTINE inreach
!=======================================================================

!=======================================================================
CHARACTER(LEN=20) FUNCTION str(k)

 INTEGER :: k
 
 write(str,*) k
 str = adjustl(str)
 
END FUNCTION
!=======================================================================

END MODULE transitmod
