! =====================================================================================
! LUNA version 1.9
!
! AUTHOR: David Kipping
!         Columbia University
!         Email: d.kipping@columbia.edu
!
! CITATION: If using this code, please cite Kipping, D., 2011, 
!           'LUNA: An algorithm for generating dynamic planet-moon transits', 
!           MNRAS, 416, 689
!
! DESCRIPTION: LUNA generates dynamically accurate lightcurves from a 
!              planet-moon pair
!         
!        File unit numbers...
!          1 - luna_in.txt
!          9 - luna.log
!         10 - full_output.dat
!         11 - lightcurve.dat
!
! CHANGES: * v1.0 is the first new version since v0.1. It is aimed at being a 
!            non-beta code. This entails removing a lot of inefficient code, 
!            comments, unnecessary checks. It also implements several more 
!            efficient versions of the LUNA eqns.
!          * v1.1 corrects some minor errors with gamma/beta
!          * v1.2 corrects psi1 = bb -> ab*DCOS(ib)
!          * v1.3 switches esinw/ecosw to e/w; removes Kstar & error call terms
!          * v1.4 includes some minor speed enhancements
!          * v1.5 fixes issue with moon inclination and retrograde orbits
!          * v1.6 fixes the moon's segment in case 14.1b (major, not minor)
!          * v1.6 replaces condition E (14.2a vs 14.2b) with a geometric test:
!            is the moon's point farthest from the planet's centre on the star?
!          * v1.6 solves Kepler's equation for every e > 0 (was e >= 0.9D-4)
!          * v1.6 converges Kepler's equation to 1D-12 rad in E (was 10 s)
!          * v1.6 adds a front/back test: a body behind the star occults nothing
!          * v1.7 clamps the case-14 triangle cosines and chord square roots, fixing
!            star, planet and moon in line (e.g. bb = 0 with is = 0 or pi), which
!            fell through every subcase test as NaN and into case 14.7
!          * v1.7 clamps alpha's acos and sqrt arguments: no NaN at contacts from
!            rounding, and nested circles give the smaller disc's area
!          * v1.7 returns NaN fluxes at once for impossible orbits (bb beyond the
!            orbit's reach, e outside [0,1)); callers should reject them
!          * v1.7 ldsmall: no sqrt of negatives; S = 1+r and zero area are case I,
!            S = r is case IX
!          * v1.8 kepler returns cos f, sin f and r/a = 1 - e cos E directly from E
!            (no atan2, cos, sin of f), and starts Newton from the previous
!            time's solution when it is close; 3-5x faster per solve
!          * v1.9 replaces Mandel & Agol's occultquad (mandel.f) for the planet
!            with ldplanet: a series with a proven error bound inside the star
!            (Pizzetti's mean-value series) and, elsewhere, the Mandel & Agol
!            solution with exact elliptic integrals and no cancellation at the
!            contacts; planet fluxes accurate to ~1D-14 (was ~1D-8, and up to
!            ~1D-4 within 1D-10 of z = p)
!
! NOTE ON INCLINATION CONVENTION:
! As of v1.5, LUNA assumes the standard physical inclination convention:
!   is = 0      -> coplanar prograde
!   is = pi/2   -> polar
!   is = pi     -> coplanar retrograde
!
! =====================================================================================

MODULE lunamod
implicit none

CONTAINS

! ==============================================================
! === SUBROUTINE: LUNA ===
!
SUBROUTINE luna(t,Pb,T_b,p_in,ab,eb,wb,bb,Ps,phi_s,s_in,as,es,ws,is,Os,Msp_in,&
           u1,u2,fplan,reverse,nz,show,animate,limb,ItotL)

implicit none

 ! 1. LUNA controls
 INTEGER :: i, j, nz, error
 INTEGER :: show, animate, limb
 REAL(8) :: tstep
 ! Input parameters
 REAL(8), INTENT(IN) :: Pb, T_b, p_in, ab, eb, wb, bb
 REAL(8), INTENT(IN) :: Ps, phi_s, s_in, as, es, ws, is, Os, Msp_in
 REAL(8), INTENT(IN) :: u1, u2, fplan
 REAL(8) :: p, s, fmoon, Msp
 ! Preamble parameters
 REAL(8) :: T_s, rb_mid, rs_mid, ib
 REAL(8) :: cosib, sinib, cosis, sinis, coswbOs, sinwbOs
 REAL(8) :: coswb, sinwb, cosws, sinws
 REAL(8) :: pin1, pout1, sin1, sout1, psin1, psout1
 REAL(8) :: temp
 ! 2. Time/True Anomalies
 REAL(8), DIMENSION(nz) :: varrhob, varrhos
 REAL(8), DIMENSION(nz), INTENT(IN) :: t
 REAL(8), DIMENSION(nz) :: tb, ts
 REAL(8), DIMENSION(nz) :: cosfb, sinfb, cosfs, sinfs
 ! 3. Motion parameters
 REAL(8) :: gamma1, gamma2, beta1, beta2, psi1, epsilon2
 REAL(8) :: zeta1, zeta2, Zb, Zoff
 REAL(8), DIMENSION(nz) :: gammy, belly
 REAL(8), DIMENSION(nz) :: S_P, S_S, S_PS
 ! 4. Areal parameters
 INTEGER, DIMENSION(nz) :: prinny, subby        ! Case description
 REAL(8), DIMENSION(nz) :: x12, y12, x13, y13, x23, y23
 REAL(8), DIMENSION(nz) :: cost1, sint1, cost2, sint2
 REAL(8), DIMENSION(nz) :: c1, c2, c3
 REAL(8), DIMENSION(nz) :: A_p, A_s
 ! 5. Limb darkening
 REAL(8), DIMENSION(nz) :: IpL, IsL              ! Limb darkened output
 REAL(8), DIMENSION(nz), INTENT(OUT) :: ItotL    ! Limb darkened output
 REAL(8), DIMENSION(nz) :: IpN, IsN, ItotN       ! Non-LDed output
 ! 6. Animation
 REAL(8), DIMENSION(nz) :: Xb, Yb, Xp, Yp, Xs, Ys
 ! Constants
 REAL(8), PARAMETER :: pi = 3.14159265358979323846D0
 REAL(8), PARAMETER :: twopi = 6.283185307179586D0
 REAL(8), PARAMETER :: halfpi = 1.5707963267948966D0
 REAL(8), PARAMETER :: piI = 0.318309886D0
 REAL(8), PARAMETER :: rad = 0.017453292519943295D0
 REAL(8), PARAMETER :: third = 0.3333333333333333D0
 REAL(8), PARAMETER :: Grv = 6.67428D-11
 LOGICAL :: verb, reverse

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! SECTION 1: COMMAND & CONTROL
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 
! Open up luna.log
 verb = .FALSE. ! By default, verb 1 gives a LOT of output
  IF( verb ) THEN
   open(2,FILE='luna.log',FORM='FORMATTED',ACCESS='APPEND')
   write(2,*) ' - - - - - - - - - - - - - - - - - - - - - - - - -'
  END IF
 
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! SECTION 2: TIME CONVERSION
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 ! SUBSECTION 2.1: Pre-amble

 error = 0
 p = p_in
 s = s_in
 Msp = Msp_in

 ! SUBSECTION 2.2: Pre-amble
 
 ! Get fmoon = true anomaly at time of inferior conjunction of moon
 fmoon = halfpi - ws
 IF( fmoon .LT. 0.0D0 ) THEN
  fmoon = fmoon + twopi
 END IF

 ! [Note, in all cases, ab&aw&as are in units of stellar radii]
 coswb = DCOS(wb); sinwb = DSIN(wb)
 cosws = DCOS(ws); sinws = DSIN(ws)
 rb_mid = ab*(1.0D0 - eb**2)/(1.0D0 + eb*sinwb)
 rs_mid = as*(1.0D0 - es**2)/(1.0D0 + es*sinws)
 cosib = bb/rb_mid
 ! Impossible orbits [v1.7]: no flux exists, so return NaN for the caller to reject
 IF( DABS(cosib) .GT. 1.0D0 .OR. eb .LT. 0.0D0 .OR. eb .GE. 1.0D0 .OR. &
     es .LT. 0.0D0 .OR. es .GE. 1.0D0 ) THEN
  ItotL(:) = TRANSFER(-2251799813685248_8, 1.0D0)   ! quiet NaN, 0xFFF8000000000000
  RETURN
 END IF
 ib = DACOS(cosib)      ! We use cosine here because ib=90 for bb=0
 sinib = DSIN(ib)
 cosis = DCOS(is); sinis = DSIN(is)
 coswbOs = DCOS(wb+Os); sinwbOs = DSIN(wb+Os)

 ! Contact points
 pin1   = (1.0D0 - p)
 pout1  = (1.0D0 + p)
 sin1   = (1.0D0 - s)
 sout1  = (1.0D0 + s)
 psin1  = (p - s)
 psout1 = (p + s)

 ! SUBSECTION 2.3: Call Kepler

 ! Offset times
 T_s = 0.5D0*piI*phi_s*Ps
 DO i=1,nz
  tb(i) = t(i) - T_b
  ts(i) = tb(i) - T_s
 END DO

 ! Kepler converts time array into cos f, sin f and r/a [v1.8]
 call kepler(eb,wb,Pb,fplan,nz,tb,cosfb,sinfb,varrhob)
 call kepler(es,ws,Ps,fmoon,nz,ts,cosfs,sinfs,varrhos)

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! SECTION 3: PLANET-MOON MOTION
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 ! SUBSECTION 3.1: Pre-amble
 ! [v1.8: cosf, sinf and varrho now come straight from kepler]

 ! Gamma & beta definitions  [CORRECTED]
 beta1  = -as*cosis*sinwbOs
 beta2  =  as*coswbOs
 gamma1 =  as*( cosib*cosis*coswbOs - sinib*sinis )
 gamma2 =  as*cosib*sinwbOs
 ! epsilon and psi
 epsilon2 = ab
 psi1 = ab*cosib

 ! SUBSECTION 3.2: Planetary motion
 DO i=1,nz
  ! belly = beta in the guide
  belly(i) = beta1*varrhos(i)*( cosws*sinfs(i) + cosfs(i)*sinws ) + &
             beta2*varrhos(i)*( cosfs(i)*cosws - sinfs(i)*sinws )
  ! gammy = gamma in the guide
  gammy(i) = gamma1*varrhos(i)*( cosws*sinfs(i) + cosfs(i)*sinws ) + &
             gamma2*varrhos(i)*( cosfs(i)*cosws - sinfs(i)*sinws )
  ! Now S_P
  S_P(i) = ( epsilon2*varrhob(i)*( cosfb(i)*coswb - sinfb(i)*sinwb ) - &
             Msp*belly(i) )**2 + &
           ( psi1*varrhob(i)*( coswb*sinfb(i) + cosfb(i)*sinwb ) - &
             Msp*gammy(i) )**2
  S_P(i) = DSQRT(S_P(i))
  !!The following lines may be used if one wishes to fit for two-planets instead
  !!DO i=1,nz
  !! S_P(i) = rb(i)*DSQRT( 1.0D0 - ( DSIN(ib)*DSIN(fb(i)+wb) )**2 )
  !!END DO
 END DO

 ! SUBSECTION 3.3: Satellite motion
 DO i=1,nz
  S_S(i) = ( epsilon2*varrhob(i)*( cosfb(i)*coswb - sinfb(i)*sinwb ) + &
             belly(i) )**2 &
           + ( psi1*varrhob(i)*( coswb*sinfb(i) + cosfb(i)*sinwb ) + &
               gammy(i) )**2
  S_S(i) = DSQRT(S_S(i))
  !!The following lines may be used if one wishes to fit for two-planets instead
  !!DO i=1,nz
  !! S_S(i) = rs(i)*DSQRT( 1.0D0 - ( DSIN(is)*DSIN(fs(i)+ws) )**2 )
  !!END DO
 END DO

 ! SUBSECTION 3.4: PS motion
 DO i=1,nz
  S_PS(i) = (1.0D0+Msp)**2*(gammy(i)**2+belly(i)**2)
  S_PS(i) = DSQRT(S_PS(i))
  !!The following lines may be used if one wishes to fit for two-planets instead
  !!DO i=1,nz
  !!  S_PS(i) = ( rb(i)*DCOS(fb(i)+wb) - &
  !!              rs(i)*( DCOS(fs(i)+ws)*DCOS(Os) + &
  !!              DCOS(is)*DSIN(fs(i)+ws)*DSIN(Os) ) )**2 + &
  !!            ( rb(i)*DCOS(ib)*DSIN(fb(i)+wb) - &
  !!              rs(i)*DCOS(is)*DCOS(Os)*DSIN(fs(i)+ws) + &
  !!              rs(i)*DCOS(fs(i)+ws)*DSIN(Os) )**2
  !!  S_PS(i) = DSQRT(S_PS(i))
  !!END DO
 END DO

 ! SUBSECTION 3.5: Front/back test [v1.6]
 ! Line-of-sight coordinates (observer at +Z): a body behind the star
 ! occults nothing, so its separation is pushed beyond the star's reach.
 ! Points with both bodies in front are untouched.
 zeta1 = as*( sinib*cosis*coswbOs + cosib*sinis )  ! moon offset, x sin(fs+ws)
 zeta2 = as*sinib*sinwbOs                          ! moon offset, x cos(fs+ws)
 DO i=1,nz
  Zb = ab*varrhob(i)*sinib*( coswb*sinfb(i) + cosfb(i)*sinwb )
  Zoff = zeta1*varrhos(i)*( cosws*sinfs(i) + cosfs(i)*sinws ) + &
         zeta2*varrhos(i)*( cosfs(i)*cosws - sinfs(i)*sinws )
  IF( Zb - Msp*Zoff .LT. 0.0D0 ) THEN
   S_P(i) = S_P(i) + 2.0D0 + p
  END IF
  IF( Zb + Zoff .LT. 0.0D0 ) THEN
   S_S(i) = S_S(i) + 2.0D0 + s
  END IF
 END DO

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! SECTION 4: AREA OF OCCULTATION
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 ! SUBSECTION 4.1: Determine Principal Cases
 DO i=1,nz
  ! Defaults
  prinny(i) = 0; subby(i) = 0; temp = 0.0D0
  x12(i) = 0.0D0; y12(i) = 0.0D0
  x13(i) = 0.0D0; y13(i) = 0.0D0
  x23(i) = 0.0D0; y23(i) = 0.0D0
  cost1(i) = 0.0D0; sint1(i) = 0.0D0
  cost2(i) = 0.0D0; sint2(i) = 0.0D0
  c1(i) = 0.0D0 ; c2(i) = 0.0D0; c3(i) = 0.0D0
  ! Decision 1
  IF( S_P(i) .GE. pout1 ) THEN
   ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   ! Tree: "p_out" => cases 1-9
   ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   ! Decision 2
   IF ( S_S(i) .GE. sout1 ) THEN
    ! Sub-tree: "p_out-s_out" => cases 1,2,3 = case 1
    prinny(i) = 1
   ELSE IF ( S_S(i) .LE. sin1 ) THEN
    ! Sub-tree: "p_out-s_in" => cases 7,8,9 = case 7
    ! [cases 8,9 are unphysical => we must have case 7]
    prinny(i) = 7
   ELSE !IF(sin1.LT.S_S(i) .AND. S_S(i).LT.sout1) THEN !<-not needed since only 3 possibilities
    ! Sub-tree: "p_out-s_part" => cases 4,5,6 = 4
    ! [case 6 is unphysical, cases 4&5 give same A_S value]
    prinny(i) = 4
   END IF
  ELSE IF( S_P(i) .LE. pin1 ) THEN
   ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   ! Tree: "p_in" => cases 19-27
   ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   ! Decision 2
   IF ( S_S(i) .GE. sout1 ) THEN
    ! Sub-tree: "p_in-s_out" => cases 19,20,21 = case 19
    prinny(i) = 19
   ELSE IF ( S_S(i) .LE. sin1 ) THEN
    ! Sub-tree: "p_in-s_in" => cases 25,26,27
    ! Decision 3
    IF( S_PS(i) .LE. psin1 ) THEN
     prinny(i) = 27
    ELSE IF( S_PS(i) .GE. psout1 ) THEN
     prinny(i) = 25
    ELSE !IF(psin1.LT.S_PS(i) .AND. S_PS(i).LT.psout1) THEN
     prinny(i) = 26
    END IF
   ELSE !IF( sin1.LT.S_S(i) .AND. S_S(i).LT.sout1) THEN !<-not needed since only 3 possibilities
    ! Sub-tree: "p_in-s_part" => cases 22,23,24 = case 22 or 23
    ! [case 24 is unphysical]
    ! Decision 3
    IF( S_PS(i) .GE. psout1 ) THEN
     prinny(i) = 22
    ELSE !IF(psin1.LT.S_PS(i) .AND. S_PS(i).LT.psout1) THEN
     prinny(i) = 23
    END IF
   END IF
  ELSE !IF(pin1.LT.S_P(i) .AND. S_P(i).LT.pout1) THEN
   ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   ! Tree: "p_part" => cases 10-19
   ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   ! Decision 2
   IF ( S_S(i) .GE. sout1 ) THEN
    ! Sub-tree: "p_part-s_out" => cases 10,11,12 = case 10
    prinny(i) = 10
   ELSE IF ( S_S(i) .LE. sin1 ) THEN
    ! Sub-tree: "p_part-s_in" => cases 16,17,18
    ! Decision 3
    IF( S_PS(i) .LE. psin1 ) THEN
     prinny(i) = 18
    ELSE IF( S_PS(i) .GE. psout1 ) THEN
     prinny(i) = 16
    ELSE !IF(psin1.LT.S_PS(i) .AND. S_PS(i).LT.psout1) THEN
     prinny(i) = 17
    END IF
   ELSE !IF( sin1.LT.S_S(i) .AND. S_S(i).LT.sout1) THEN !<-not needed since only 3 possibilities
    ! Sub-tree: "p_part-s_part" => cases 13,14**,15
    ! Decision 3
    IF( S_PS(i) .LE. psin1 ) THEN
     prinny(i) = 15
    ELSE IF( S_PS(i) .GE. psout1 ) THEN
     prinny(i) = 13
    ELSE !IF(psin1.LT.S_PS(i) .AND. S_PS(i).LT.psout1) THEN
     prinny(i) = 14
     ! SUBSECTION 4.2: Determine Sub Cases
     ! Case 14 has 7 possible sub-case states.
     ! Decision 1: Evaluate condition B.
     ! Condition B requires new materials: x12, y12, cost1, sint1
     x12(i) = ( 1.0D0 - p**2 + S_P(i)**2 )/( 2.0D0*S_P(i) )
     ! [v1.7] clamped: in-line bodies round cost1 past 1 (NaN sint1)
     y12(i) = ( DSQRT(MAX(0.0D0,2.0D0*S_P(i)**2*(1.0D0+p**2) &
              - (1.0D0-p**2)**2 - S_P(i)**4)) )/( 2.0D0*S_P(i) )
     cost1(i) = ( S_P(i)**2 + S_S(i)**2 - S_PS(i)**2 ) /( 2.0D0*S_P(i)*S_S(i) )
     cost1(i) = MAX(-1.0D0,MIN(1.0D0,cost1(i)))
     sint1(i) = DSQRT(1.0D0 - cost1(i)**2)
     ! Perform condition B evaluation
     IF( ( (x12(i)-S_S(i)*cost1(i))**2 & 
          + (y12(i)+S_S(i)*sint1(i))**2 ) .LT. s**2 ) THEN
      ! Condition B accepted => case 14.3a or 14.3b
      ! Perform condition F evaluation
      IF( S_P(i) .GT. 1.0D0 ) THEN
       subby(i) = 5  ! 14.3a
      ELSE !IF S_P(i) .LT. 1.0D0 ) THEN
       subby(i) = 6  ! 14.3b
      END IF
     ELSE
      ! Condition B rejected => case 14.1, 14.2 or 14.7
      ! The following material will be needed...
      y13(i) = -( DSQRT(MAX(0.0D0, 2.0D0*S_S(i)**2*(1.0D0+s**2) &
               - (1.0D0-s**2)**2 - S_S(i)**4 )) )/(2.0D0*S_S(i))
      temp = (1.0D0 - s**2 + S_S(i)**2)/(2.0D0*S_S(i))
      x13(i) = temp*cost1(i) - y13(i)*sint1(i)
      y13(i) = temp*sint1(i) + y13(i)*cost1(i)
      cost2(i) = -(S_P(i)**2 + S_PS(i)**2 - S_S(i)**2)/(2.0D0*S_P(i)*S_PS(i))
      cost2(i) = MAX(-1.0D0,MIN(1.0D0,cost2(i)))
      sint2(i) = DSQRT(1.0D0 - cost2(i)**2)
      y23(i) = ( DSQRT(MAX(0.0D0,2.0D0*S_PS(i)**2*(p**2+s**2) - (p**2-s**2)**2 & 
               - S_PS(i)**4)) )/(2.0D0*S_PS(i))
      temp = (p*p - s*s + S_PS(i)**2)/(2.0D0*S_PS(i))
      x23(i) = temp*cost2(i) - y23(i)*sint2(i) + S_P(i)
      y23(i) = temp*sint2(i) + y23(i)*cost2(i)
      ! Decision 2: Evaluate condition A
      ! Condition A does not require any new materials
      IF( ( (x12(i)-S_S(i)*cost1(i))**2 &
           + (y12(i)-S_S(i)*sint1(i))**2 ) .LT. s*s ) THEN
       ! Condition A accepted => case 14.1a or 14.1b
       ! Decision 3: Evaluate condition C
       ! Perform evaluation of condition C
       IF( (S_S(i)*sint1(i)) .GT. ( y13(i) &
          + ( (y23(i)-y13(i))/(x23(i)-x13(i)) )*( S_S(i)*cost1(i) - x13(i) ) ) ) THEN
        ! Condition C accepted => 14.1a
        subby(i) = 1
       ELSE
        ! Condition C rejected => 14.2b
        subby(i) = 2
       END IF
      ELSE
       ! Condition A rejected => 14.2 or 14.7
       ! Decision 3: Evaluate condition D
       IF( ((x13(i)-S_P(i))**2 + (y13(i))**2) .LT. p**2 ) THEN
        ! Condition D accepted => case 14.2a or 14.2b
        ! Decision 4: Evaluate condition E [v1.6]
        ! The limb crosses the moon only inside the planet, so the moon's
        ! part outside the planet lies wholly on or wholly off the star.
        ! Test its point farthest from the planet's centre: the moon's
        ! centre plus s along the planet-to-moon direction.
        temp = 1.0D0 + s/S_PS(i)
        IF( ( S_P(i) + temp*(S_S(i)*cost1(i) - S_P(i)) )**2 + &
            ( temp*S_S(i)*sint1(i) )**2 .LT. 1.0D0 ) THEN
         ! Condition E accepted => case 14.2a
         subby(i) = 3
        ELSE
         ! Condition E rejected => case 14.2b
         subby(i) = 4
        END IF
       ELSE
        ! Condition D rejected => case 14.7a or 14.7b
        ! Decision 4: Evaluate condition G
        IF( (x23(i)**2 + y23(i)**2) .LT. 1.0D0 ) THEN
         ! Condition G accepted => case 14.7b
         subby(i) = 8
        ELSE
         ! Condition G rejected => case 14.7a
         subby(i) = 7
        END IF
       END IF
      END IF
     END IF ! Condition B
     !
    END IF
   END IF
  END IF
 END DO

 ! SUBSECTION 4.3: Determine Area of Occultation of Planet
 ! [ *** This will eventually be deleted since MA02 will do this part ]

 DO i=1,nz
  IF( prinny(i) .LE. 9 ) THEN
   A_p(i) = 0.0D0
  ELSE IF( prinny(i) .GE. 19 ) THEN
   A_p(i) = pi*p**2
  ELSE
   call alpha(1.0D0,p,S_P(i),A_p(i))
  END IF
 END DO

 ! SUBSECTION 4.4: Determine Area of Occultation of Moon
 DO i=1,nz
 ! --------------------------------------------
 IF( prinny(i).EQ.1 .OR. prinny(i).EQ.10 .OR. &
 prinny(i).EQ.15 .OR. prinny(i).EQ.18 .OR. &
 prinny(i).EQ.19 .OR. prinny(i).EQ.27 ) THEN
  ! Zero cases... [1,2,3],[10,11,12],15,18,[19,20,21],27
  A_s(i) = 0.0D0
 ! --------------------------------------------
 ELSE IF( prinny(i).EQ.7 .OR. prinny(i).EQ.16 .OR. prinny(i).EQ.25 ) THEN
  ! Full cases... [7,8,9], 16, 25
  A_s(i) = pi*s**2
 ! --------------------------------------------
 ELSE IF( prinny(i).EQ.4 .OR. prinny(i).EQ.13 &
 .OR. prinny(i).EQ.22) THEN
  ! Alpha_S* cases... [4,5,6], 13, 22
  call alpha(1.0D0,s,S_S(i),A_s(i))
 ! --------------------------------------------
 ELSE IF( prinny(i).EQ.17 .OR. prinny(i).EQ.26 ) THEN
  ! Alpha_SP cases... 17, 26
  call alpha(p,s,S_PS(i),A_s(i))
  A_s(i) = pi*s**2 - A_s(i)
 ! --------------------------------------------
 ELSE IF( prinny(i).EQ.23 ) THEN
  ! Case 23 = alpha_S* - alpha_SP... 23
  call alpha(1.0D0,s,S_S(i),temp)
  call alpha(p,s,S_PS(i),A_s(i))
  A_s(i) = temp - A_s(i)
 ! --------------------------------------------
 ELSE IF( prinny(i).EQ.14 ) THEN
  ! Case 14... 14
  IF( subby(i).EQ.4 ) THEN  ! Case 14.2b
   A_s(i) = 0.0D0
  ELSE IF( subby(i).EQ.3 ) THEN  ! Case 14.2a
   call alpha(p,s,S_PS(i),A_s(i))
   A_s(i) = pi*s**2 - A_s(i)
  ELSE IF( subby(i).EQ.7 ) THEN ! Case 14.7a
   call alpha(1.0D0,s,S_S(i),A_s(i))
  ELSE IF( subby(i).EQ.5 ) THEN ! Case 14.3a
   call alpha(1.0D0,s,S_S(i),temp)
   call alpha(1.0D0,p,S_P(i),A_s(i))
   A_s(i) = temp - A_s(i)
  ELSE IF( subby(i).EQ.6 ) THEN ! Case 14.3b
   call alpha(p,s,S_PS(i),temp)      ! alpha_SP
   call alpha(1.0D0,p,S_P(i),A_s(i)) ! alpha_P*
   A_s(i) = A_s(i) + temp
   call alpha(1.0D0,s,S_S(i),temp) ! alpha_S*
   A_s(i) = pi*p**2 + temp - A_s(i)
  ELSE IF( subby(i).EQ.8 ) THEN ! Case 14.7b
   call alpha(1.0D0,s,S_S(i),temp)
   call alpha(p,s,S_PS(i),A_s(i))
   A_s(i) = temp - A_s(i)
  ELSE IF( subby(i).EQ.1 .OR. subby(i).EQ.2 ) THEN ! Case 14.1a&b
   ! Find chord lengths
   c3(i) = DSQRT( (x13(i)-x23(i))**2 + (y13(i)-y23(i))**2 )
   c1(i) = DSQRT( (x12(i)-x13(i))**2 + (y12(i)-y13(i))**2 )
   c2(i) = DSQRT( (x12(i)-x23(i))**2 + (y12(i)-y23(i))**2 )
   ! The moon's segment: minor in 14.1a, major in 14.1b [v1.6]
   IF( subby(i).EQ.1 ) THEN
    temp = s**2*DASIN(0.5D0*c3(i)/s)
   ELSE
    temp = s**2*(pi - DASIN(0.5D0*c3(i)/s))
   END IF
   A_s(i) = 0.25D0*DSQRT( (c1(i)+c2(i)+c3(i))*(c2(i)+c3(i)-c1(i))*&
           (c1(i)+c3(i)-c2(i))*(c1(i)+c2(i)-c3(i)) ) + &
           DASIN(0.5D0*c1(i)) + p**2*DASIN(0.5D0*c2(i)/p) + &
           temp - &
           0.25D0*c1(i)*DSQRT(4.0D0-c1(i)**2) - &
           0.25D0*c2(i)*DSQRT(4.0D0*p**2-c2(i)**2)
   IF( subby(i).EQ.1 ) THEN ! Case 14.1a
    A_s(i) = A_s(i) - 0.25D0*c3(i)*DSQRT(4.0D0*s**2-c3(i)**2)
   ELSE                     ! Case 14.1b
    A_s(i) = A_s(i) + 0.25D0*c3(i)*DSQRT(4.0D0*s**2-c3(i)**2)
   END IF
   call alpha(1.0D0,s,S_S(i),temp)
   A_s(i) = temp - A_s(i)
  ELSE
   !write(2,*) 'ERROR: no sub case identified for point ',i
  END IF
 ! --------------------------------------------
 ELSE
  !write(2,*) 'ERROR: no principal case identified for point ',i
 END IF
 ! Error catcher
 IF( A_s(i) .LT. 0.0D0 ) THEN
  !write(2,*) 'ERROR: Negative A_s for point ',i,' case ',prinny(i),' sub',subby(i)
  !write(2,*) 'A_s(i) = ',A_s(i)
  !write(2,*) 'S_P(i) = ',S_P(i),'; S_S(i) = ',S_S(i),';S_PS(i) = ',S_PS(i)
  !write(2,*) 'p = ',p,'; s = ',s,'; swapped = ',swapped
  A_s(i) = 0.0D0 ! Override implemented
 END IF
 END DO

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! SECTION 5: LIMB-DARKENING
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 
 ! Get non-LDed lightcurves for S and tot...
 DO i=1,nz
  IsN(i) = 1.0D0 - (A_s(i)*piI)
  ItotN(i) = 1.0D0 - ( (A_p(i)+A_s(i))*piI )
 END DO

 ! See if we want LD or not...
 IF( limb .EQ. 1 ) THEN
  ! SUBSECTION 5.1: Planetary limb darkening
  ! [v1.9: ldplanet, was occultquad from mandel.f]
  call ldplanet(S_P,u1,u2,p,IpL,nz)
  ! IpL = LDed flux; IpN = non-LDed flux
  DO i=1,nz
   IpN(i) = 1.0D0 - A_p(i)*piI
  END DO
  !
  ! SUBSECTION 5.2: Lunar limb darkening
  ! Call ldsmall subroutine for quadratic limb darkening
  call ldsmall(S_S,A_s,0.0D0,u1+2.0D0*u2,0.0D0,-u2,s,IsL,nz)
  !
 ELSE
  !'Limb darkening de-activated'
  DO i=1,nz
   IpN(i) = 1.0D0 - A_p(i)*piI  ! Non-LDed flux has not been calc'd
   IpL(i) = IpN(i)
   IsL(i) = 1.0D0 - A_s(i)*piI
  END DO
 END IF

 ! Combine
 IF( reverse ) THEN
   DO i=1,nz
    !ItotL(i) = 1.0D0 - ( (1.0D0-IpL(i)) + (1.0D0-IsL(i)) )
    ItotL(i) = IpL(i) + 1.0D0 - IsL(i)
   END DO
 ELSE
   DO i=1,nz
    !ItotL(i) = 1.0D0 - ( (1.0D0-IpL(i)) + (1.0D0-IsL(i)) )
    ItotL(i) = IpL(i) - 1.0D0 + IsL(i)
   END DO
 END IF

! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! SECTION 6: OUTPUT
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 ! Test output: this is useful for debugging, but not normally used
! open(10,FILE='full_output.dat',FORM='FORMATTED',STATUS='UNKNOWN')
! DO i=1,nz
!  write(10,*) i,t(i),tb(i),ts(i),fb(i),fs(i),rb(i),rs(i),&
!              S_P(i),S_S(i),S_PS(i),&
!              prinny(i),subby(i),A_p(i),A_s(i)
! END DO
! close(10) 

 ! Test output: this is the outputted lightcurve
 ! The 'animate' option priduces the columns needed to generate an animation
 ! of the orbital motion

! ! REMOVE COMMENT SECTION FOR ANIMATION
! IF( show .EQ. 1 ) THEN
!  IF( animate .EQ. 1 ) THEN
!   ! Do animate
!   open(11,FILE='lightcurve.dat',FORM='FORMATTED',STATUS='UNKNOWN')
!   DO i=1,nz
!     ! Barycentre sky position
!     Xb(i) = epsilon2*varrhob(i)*( cosfb(i)*coswb - sinfb(i)*sinwb )
!     Yb(i) = psi1*varrhob(i)*( coswb*sinfb(i) + cosfb(i)*sinwb )
!     ! Planet sky position
!     Xp(i) = Xb(i) - Msp*belly(i)
!     Yp(i) = Yb(i) - Msp*gammy(i)
!     ! Moon's motion
!     Xs(i) = Xb(i) + belly(i)
!     Ys(i) = Yb(i) + gammy(i)
!     ! write the output
!     write(11,*) t(i),ItotL(i),IpL(i),IsL(i),&
!                 ItotN(i),IpN(i),IsN(i),&
!                 S_P(i),S_S(i),S_PS(i),&
!                 Xp(i),Yp(i),Xs(i),Ys(i)
!   END DO
!   close(11)
!  ELSE
!   ! Do not animate
!   open(11,FILE='lightcurve.dat',FORM='FORMATTED',STATUS='UNKNOWN')
!   DO i=1,nz
!    write(11,*) t(i),&
!                ItotL(i),IpL(i),IsL(i),&
!                ItotN(i),IpN(i),IsN(i)
!   END DO
!   close(11)
!  END IF
! END IF
! ! END OF REMOVE COMMENT SECTION FOR ANIMATION

 ! Close the log file
 IF( verb ) THEN
  close(2)
 END IF

 END SUBROUTINE luna

! ==============================================================
! === SUBROUTINE: KEPLER ===
!
 SUBROUTINE kepler(e,wrad,Pdays,f_ref,n,t,cosf,sinf,varrho)
 ! Solves Kepler's equation and returns cos f(t), sin f(t) and
 ! varrho(t) = r/a = 1 - e cos E [v1.8: was f(t) alone]

 implicit none
 INTEGER :: i, j, n!, tt
 REAL(8), INTENT(IN) :: e, wrad, Pdays, f_ref
 REAL(8) :: E_ref, M_ref, ek, Pk, dE, q, Mr, EA, sE, cE, s0, Ep, Mp
 REAL(8), DIMENSION(n), INTENT(IN) :: t
 REAL(8), DIMENSION(n), INTENT(OUT) :: cosf, sinf, varrho
 REAL(8), PARAMETER :: halfpi = 1.5707963267948966D0
 REAL(8), PARAMETER :: twopi = 6.2831853071795864769D0
 REAL(8), PARAMETER :: toler = 1.0D-12   ! on E [rad], with M reduced to [-pi,pi] [v1.6]
 REAL(8), PARAMETER :: warm = 0.1D0      ! largest step in M or E for a warm start [v1.8]
 INTEGER, PARAMETER :: maxit = 50

 ! Time is in days, so all references to P must be Pdays
 ! The following values are predefined for speed
 ek = DSQRT((1.0D0+e)/(1.0D0-e))
 Pk = twopi/Pdays
 IF( e .EQ. 0.0D0 ) THEN   ! Exactly circular [v1.6: was e < 0.9D-4]
   ! 2) Solve Kepler's equation: f = E = M
   DO i=1,n
     Mr = Pk*t(i) + f_ref
     cosf(i) = DCOS(Mr)
     sinf(i) = DSIN(Mr)
     varrho(i) = 1.0D0
   END DO
 ELSE
   ! If e>0, we must first solve f(t).
   E_ref = 2.0D0*DATAN((1.0D0/ek)*DTAN(f_ref*0.5D0))
   IF(E_ref .LT. -halfpi) THEN
     E_ref = E_ref + twopi
   END IF
   M_ref = E_ref - e*DSIN(E_ref)
   ! 2) Solve Kepler's equation [v1.6: to 1D-12 rad in E, not a 10 s
   !    tolerance; M reduced to [-pi,pi]; Danby's starting value; capped]
   ! [v1.8: Newton starts from the previous time's E, one step ahead, when
   !  that step is small; cos E and sin E are carried out of the last Newton
   !  step; cos f = (cos E - e)/(1 - e cos E), sin f = q sin E/(1 - e cos E)]
   q = DSQRT((1.0D0-e)*(1.0D0+e))
   Mp = 1.0D300
   Ep = 0.0D0
   cE = 1.0D0
   DO i=1,n
     Mr = Pk*t(i) + M_ref
     Mr = Mr - twopi*ANINT(Mr/twopi)
     dE = (Mr - Mp)/(1.0D0 - e*cE)
     IF( DABS(Mr - Mp) .LT. warm .AND. DABS(dE) .LT. warm ) THEN
       EA = Ep + dE
     ELSE
       EA = Mr + DSIGN(0.85D0*e,DSIN(Mr))
     END IF
     DO j=1,maxit
       sE = DSIN(EA)
       cE = DCOS(EA)
       dE = (EA - e*sE - Mr)/(1.0D0 - e*cE)
       EA = EA - dE
       IF( DABS(dE) .LT. toler ) EXIT
     END DO
     IF( DABS(dE) .LT. 1.0D-6 ) THEN
       ! Move sin E, cos E through the last step (error ~ dE**3)
       s0 = sE
       sE = s0*(1.0D0 - 0.5D0*dE*dE) - cE*dE
       cE = cE*(1.0D0 - 0.5D0*dE*dE) + s0*dE
     ELSE
       sE = DSIN(EA)
       cE = DCOS(EA)
     END IF
     Ep = EA
     Mp = Mr
     varrho(i) = 1.0D0 - e*cE
     cosf(i) = (cE - e)/varrho(i)
     sinf(i) = q*sE/varrho(i)
   END DO
 END IF

 END SUBROUTINE kepler
! =======================================================

! ==============================================================
! === SUBROUTINE: ALPHA ===
!
 SUBROUTINE alpha(Rb,Rs,S,alph)
 ! Computes area of intersection (alpha) between two circles 
 ! of radii R and r separated by distance S.

 implicit none
 REAL(8), INTENT(IN) :: Rb, Rs, S
 REAL(8) :: kap0, kap1, kap2
 REAL(8), INTENT(OUT) :: alph
     
 ! [v1.7] clamped: rounding near contact, and nested circles (-> smaller disc)
 kap0 = DACOS( MAX(-1.0D0,MIN(1.0D0,(S**2 + Rs**2 - Rb**2)/(2.0D0*S*Rs))) )
 kap1 = DACOS( MAX(-1.0D0,MIN(1.0D0,(S**2 + Rb**2 - Rs**2)/(2.0D0*S*Rb))) )
 kap2 = DSQRT(MAX(0.0D0,0.25D0*(4.0D0*S**2*Rb**2 - (Rb**2+S**2-Rs**2)**2)))
 
 alph = Rs**2*kap0 + Rb**2*kap1 - kap2

 END SUBROUTINE alpha
! =======================================================

! ==============================================================
! === SUBROUTINE: LDSMALL ===
!
 SUBROUTINE ldsmall(S,Ar_occ,c1,c2,c3,c4,r,I0,n)
 ! Computes limb darkened flux assuming small-planet approximation

 implicit none
 REAL(8), DIMENSION(n), INTENT(IN) :: S, Ar_occ
 REAL(8), INTENT(IN) :: c1, c2, c3, c4, r
 INTEGER, INTENT(IN) :: n
 INTEGER :: i
 REAL(8) :: Ftot
 REAL(8), DIMENSION(n) :: am, bm, amR, bmR
 REAL(8), DIMENSION(n) :: Ar_ann, Fl_ann
 REAL(8), DIMENSION(n), INTENT(OUT) :: I0
 REAL(8), PARAMETER :: pi = 3.14159265358979323846D0
 REAL(8), PARAMETER :: third = 0.33333333333333333333D0
 REAL(8), PARAMETER :: seventh = 0.1428571428571428D0
 
 Ftot = 1.0D0 - 0.2D0*c1 - third*c2 - 3.0D0*seventh*c3 - 0.5D0*c4

 DO i=1,n
 am(i) = (S(i)-r)**2
 bm(i) = (S(i)+r)**2
 amR(i) = DSQRT(DSQRT(MAX(0.0D0,1.0D0-am(i))))   ! [v1.7] no sqrt of negatives
 bmR(i) = DSQRT(DSQRT(MAX(0.0D0,1.0D0-bm(i))))
 ! 4 CASES
  IF( S(i).GE.(1.0D0+r) .OR. Ar_occ(i).LE.0.0D0 ) THEN   ! [v1.7] was S > 1+r
   ! CASE I
   Ar_ann(i) = 0.0D0
   Fl_ann(i) = 0.0D0
   I0(i) = 1.0D0
  ELSE IF( S(i).GT.r .AND. S(i).LT.(1.0D0-r) ) THEN 
   ! CASE III
   ! Area of annulus is given by...
   Ar_ann(i) = pi*(bm(i) - am(i))
   ! Flux of annulus is given by...
   Fl_ann(i) = (am(i)-bm(i))*(c1+c2+c3+c4-1.0D0) + &
               0.8D0*c1*amr(i)**5 + 2.0D0*third*c2*amr(i)**6 + &
               4.0D0*seventh*c3*amr(i)**7 + 0.5D0*c4*amr(i)**8 - &
               0.8D0*c1*bmr(i)**5 - 2.0D0*third*c2*bmr(i)**6 - &
               4.0D0*seventh*c3*bmr(i)**7 - 0.5D0*c4*bmr(i)**8
    ! Intensity...
    I0(i) = 1.0D0 - (Ar_occ(i)/Ar_ann(i))*(Fl_ann(i)/Ftot)
  ELSE IF( S(i).LE.r ) THEN   ! [v1.7] was S < r
   ! CASE IX
   ! Area of annulus is given by...
   Ar_ann(i) = pi*bm(i)
   ! Flux of annulus is given by...
   Fl_ann(i) = -bm(i)*(c1+c2+c3+c4-1.0D0) + &
               0.8D0*c1 + 2.0D0*third*c2 + 4.0D0*seventh*c3 + 0.5D0*c4 - &
               0.8D0*c1*bmr(i)**5 - 2.0D0*third*c2*bmr(i)**6 - &
               4.0D0*seventh*c3*bmr(i)**7 - 0.5D0*c4*bmr(i)**8
   ! Intensity...    
   I0(i) = 1.0D0 - (Ar_occ(i)/Ar_ann(i))*(Fl_ann(i)/Ftot)
  ELSE !IF( S(i).LT.(1.0D0+r) .AND. S(i).LT.(1.0D0-r) ) THEN
   ! CASE II
   ! Area of annulus is given by...
   Ar_ann(i) = pi*(1.0D0-am(i))
   ! Flux of annulus is given by...
   Fl_ann(i) = (am(i)-1.0D0)*(c1+c2+c3+c4-1.0D0) + &
               0.8D0*c1*amr(i)**5 + 2.0D0*third*c2*amr(i)**6 + &
               4.0D0*seventh*c3*amr(i)**7 + 0.5D0*c4*amr(i)**8
   ! Intensity...    
   I0(i) = 1.0D0 - (Ar_occ(i)/Ar_ann(i))*(Fl_ann(i)/Ftot)
  END IF
 END DO

 END SUBROUTINE ldsmall
! =======================================================

! ==============================================================
! === SUBROUTINE: LDPLANET ===
!
 SUBROUTINE ldplanet(z,u1,u2,p,F,n)
 ! [v1.9] Quadratic limb darkened flux of a star occulted by a disc of radius p
 ! at separations z, I(mu) = 1 - u1*(1-mu) - u2*(1-mu)**2.
 ! With c0 = 1-u1-u2, c1 = u1+2*u2, c2 = -u2 and Omega = 1-u1/3-u2/6, a disc
 ! wholly on the star (z+p < 1) blocks
 !   1 - F = (p**2/Omega)*( c0 + c1*<mu> + c2*(1 - z**2 - p**2/2) ),
 ! where <mu> is the mean of mu over the disc. Writing a point of the disc
 ! as (z + rho*cos(phi), rho*sin(phi)), mu**2 = w*(1-eps) with w = 1-z**2 and
 ! eps = (2*z*rho*cos(phi) + rho**2)/w, |eps| <= e = (2*z*p + p**2)/w < 1, so
 !   <mu> = sqrt(w) * sum_m beta_m <eps**m>,  beta_m = (-1)**m binom(1/2,m),
 !   <eps**m> = v**m sum_{l even} binom(m,l) binom(l,l/2) 2/(2m-l+2) z**l p**(2m-l)
 ! with v = 1/w (Pizzetti's mean-value series; Hippke et al.). Truncated at
 ! m = mm this is sqrt(w)*sum_j a_j v**j, with a_j(p) set once per call.
 ! Every beta_m (m >= 1) is negative and |beta_m| falls with m, while every
 ! <eps**m> >= 0, so the remainder is at most
 !   B = sqrt(w)*|beta_{mm+1}|*<eps**(mm+1)>/(1-e),
 ! which grows with z. Points with z <= zc, the largest z at which the flux
 ! bound (p**2/Omega)*|c1|*B equals tol, use the series; the rest use the
 ! Mandel & Agol (2002) solution with exact elliptic integrals (occultqx).
 implicit none
 INTEGER, INTENT(IN) :: n
 REAL(8), DIMENSION(n), INTENT(IN) :: z
 REAL(8), INTENT(IN) :: u1, u2, p
 REAL(8), DIMENSION(n), INTENT(OUT) :: F
 INTEGER, PARAMETER :: mm = 11
 REAL(8), PARAMETER :: tol = 1.0D-14   ! bound on the series' flux error
 REAL(8) :: a(0:mm), g(0:mm+1,0:mm+1), beta(0:mm+1)
 REAL(8) :: c0, c1, c2, norm, zc, zlo, zhi, w, v, sv, A0, A1
 INTEGER :: i, j, k, m

 c0 = 1.0D0 - u1 - u2
 c1 = u1 + 2.0D0*u2
 c2 = -u2
 norm = p*p/(1.0D0 - u1/3.0D0 - u2/6.0D0)

 ! Series coefficients: beta_m and g(m,k) = binom(m,2k) binom(2k,k) 2/(2m-2k+2)
 beta(0) = 1.0D0
 DO m=1,mm+1
   beta(m) = -beta(m-1)*(1.5D0 - m)/m
 END DO
 DO m=0,mm+1
   DO k=0,m/2
     g(m,k) = binom(m,2*k)*binom(2*k,k)*2.0D0/(2*m-2*k+2)
   END DO
 END DO
 ! a_j: z**(2k) = (1-w)**k = sum_i binom(k,i) (-w)**i turns v**m into v**(m-i)
 a = 0.0D0
 DO m=0,mm
   DO k=0,m/2
     DO i=0,k
       a(m-i) = a(m-i) + beta(m)*g(m,k)*p**(2*m-2*k)*binom(k,i)*(-1.0D0)**i
     END DO
   END DO
 END DO

 ! zc by bisection on the (monotone) bound; zc < 0: no series
 zc = -1.0D0
 IF( p .GT. 0.0D0 .AND. p .LT. 1.0D0 .AND. c1 .NE. 0.0D0 ) THEN
   IF( bound(0.0D0) .LE. tol ) THEN
     zlo = 0.0D0
     zhi = 1.0D0 - p
     DO j=1,60
       zc = 0.5D0*(zlo + zhi)
       IF( bound(zc) .LE. tol ) THEN
         zlo = zc
       ELSE
         zhi = zc
       END IF
     END DO
     zc = zlo
   END IF
 ELSE IF( p .GT. 0.0D0 .AND. p .LT. 1.0D0 ) THEN
   zc = 1.0D0 - p   ! linear term absent: the interior flux is a polynomial
 END IF

 A0 = 1.0D0 - norm*( c0 + c2*(1.0D0 - 0.5D0*p*p) )
 A1 = norm*c2
 DO i=1,n
   IF( z(i) .LT. zc ) THEN
     w = (1.0D0 - z(i))*(1.0D0 + z(i))
     v = 1.0D0/w
     sv = a(mm)
     DO j=mm-1,0,-1
       sv = sv*v + a(j)
     END DO
     F(i) = A0 + A1*z(i)*z(i) - norm*c1*DSQRT(w)*sv
   ELSE
     F(i) = occultqx(z(i),p,u1,u2)
   END IF
 END DO

 CONTAINS

 REAL(8) FUNCTION bound(zz)
 REAL(8), INTENT(IN) :: zz
 REAL(8) :: ww, ee, s
 INTEGER :: kk
 ww = (1.0D0 - zz)*(1.0D0 + zz)
 ee = (2.0D0*zz*p + p*p)/ww
 s = 0.0D0
 DO kk=0,(mm+1)/2
   s = s + g(mm+1,kk)*zz**(2*kk)*p**(2*(mm+1)-2*kk)
 END DO
 bound = norm*DABS(c1)*DSQRT(ww)*DABS(beta(mm+1))*s/ww**(mm+1)/(1.0D0 - ee)
 IF( ee .GE. 1.0D0 ) bound = HUGE(1.0D0)
 END FUNCTION bound

 END SUBROUTINE ldplanet

 REAL(8) FUNCTION binom(n,k)
 INTEGER, INTENT(IN) :: n, k
 INTEGER :: j
 binom = 1.0D0
 DO j=1,k
   binom = binom*(n-k+j)/j
 END DO
 END FUNCTION binom

! ==============================================================
! === FUNCTION: OCCULTQX ===
!
 REAL(8) FUNCTION occultqx(z0,p,u1,u2)
 ! Mandel & Agol (2002) quadratic limb darkened flux at one separation z0,
 ! rewritten to stay accurate up to every contact:
 ! * complete elliptic integrals are exact (Bulirsch's cel), not Hastings'
 !   polynomial fits;
 ! * the third-kind term -3*(x3/x1)*Pi(n), n -> infinity as z -> p, is
 !   split with Pi(n) = K - Pi(k**2/n) + (pi/2)*sqrt(n/((1+n)*(n+k**2))):
 !   the last piece contributes -sign(p-z)/3, cancelling the 2/3 step in
 !   lambda_d + (2/3)*[p > z], and K - Pi(m) = m*cel(kc,1+m,0,1) is formed
 !   without cancellation, so z = p needs no special case;
 ! * the contact factors p+z-1, 1+p-z, 1-p+z are formed exactly (Sterbenz),
 !   and the angles kappa0, kappa1 come from atan2 with Heron's product.
 implicit none
 REAL(8), INTENT(IN) :: z0, p, u1, u2
 REAL(8) :: z, x1, x2, x3, kap0, kap1, kc, m, Ek, Kk, Ck, ld, ed, le, om, sd
 REAL(8) :: f1, f2, f3, f4, del
 REAL(8), PARAMETER :: pi = 3.14159265358979323846D0, tol = 1.0D-14

 IF( .NOT. (z0 .EQ. z0) ) THEN
   occultqx = z0          ! NaN in, NaN out
   RETURN
 END IF
 z = DABS(z0)
 IF( z .LT. tol ) z = 0.0D0
 ! Unocculted
 IF( z .GE. 1.0D0 + p .OR. p .LE. 0.0D0 ) THEN
   occultqx = 1.0D0
   RETURN
 END IF
 ! Star wholly covered
 IF( p .GE. 1.0D0 .AND. z .LE. p - 1.0D0 ) THEN
   occultqx = 0.0D0
   RETURN
 END IF
 om = 1.0D0 - u1/3.0D0 - u2/6.0D0
 x1 = (p - z)**2
 x2 = (p + z)**2
 x3 = (p - z)*(p + z)
 ! Contact factors: f1 = p+z-1, f2 = 1+p-z, f3 = 1-p+z, f4 = 1+p+z
 IF( z .GE. 0.5D0 ) THEN
   f1 = (z - 1.0D0) + p
   f2 = (1.0D0 - z) + p
 ELSE
   f1 = (p - 1.0D0) + z
   f2 = (1.0D0 + p) - z
 END IF
 IF( p .GE. 0.5D0 ) THEN
   f3 = (1.0D0 - p) + z
 ELSE
   f3 = (1.0D0 + z) - p
 END IF
 f4 = 1.0D0 + p + z
 ld = 0.0D0
 ed = 0.0D0
 le = 0.0D0
 sd = 0.0D0     ! 1 when lambda_d below already includes the 2/3 step

 IF( f1 .GE. 0.0D0 ) THEN
   ! Disc across the limb (z >= 1-p): uniform part
   del = DSQRT(f1*f2*f3*f4)     ! = sqrt(4z^2 - (1+z^2-p^2)^2) = sqrt((1-x1)(x2-1))
   kap1 = DATAN2(del, (1.0D0 - p)*(1.0D0 + p) + z*z)
   kap0 = DATAN2(del, (p - 1.0D0)*(p + 1.0D0) + z*z)
   le = (p*p*kap0 + kap1 - 0.5D0*del)/pi
   ed = (kap1 + p*p*(p*p + 2.0D0*z*z)*kap0 - 0.25D0*(1.0D0 + 5.0D0*p*p + z*z)*del)/(2.0D0*pi)
   IF( f1 .GT. 0.0D0 ) THEN
     ! Limb darkened part
     kc = DSQRT(f1*f4/(4.0D0*p*z))
     m = x1/(4.0D0*p*z)
     IF( kc .LT. 1.0D0 ) THEN
       call ellke2(kc,Kk,Ek)
       Ck = cel(kc,1.0D0 + m,0.0D0,1.0D0)
       ld = 2.0D0/(9.0D0*pi*DSQRT(4.0D0*p*z))*( ((1.0D0 - x2)*(2.0D0*x2 + x1 - 3.0D0) - &
            3.0D0*x3*(x2 - 2.0D0))*Kk + 4.0D0*p*z*(z*z + 7.0D0*p*p - 4.0D0)*Ek - &
            3.0D0*x3/(4.0D0*p*z)*Ck ) + 1.0D0/3.0D0
       sd = 1.0D0
     ELSE
       ! kc >= 1 cannot occur here (it needs z+p <= 1); kept for safety
       ld = 0.0D0
     END IF
   ELSE
     ! Second contact, z = 1-p
     ld = 2.0D0/(3.0D0*pi)*DACOS(1.0D0 - 2.0D0*p) - &
          4.0D0/(9.0D0*pi)*DSQRT(p*(1.0D0 - p))*(3.0D0 + 2.0D0*p - 8.0D0*p*p)
     IF( p .GT. 0.5D0 ) ld = ld - 2.0D0/3.0D0
   END IF
 ELSE
   ! Disc wholly on the star (z < 1-p)
   ed = 0.5D0*p*p*(p*p + 2.0D0*z*z)
   le = p*p
   IF( z .EQ. 0.0D0 ) THEN
     ld = -2.0D0/3.0D0*(1.0D0 - p*p)**1.5D0
   ELSE
     kc = DSQRT(-f1*f4/(f3*f2))
     m = x1/(f3*f2)
     call ellke2(kc,Kk,Ek)
     Ck = cel(kc,1.0D0 + m,0.0D0,1.0D0)
     ld = 2.0D0/(9.0D0*pi*DSQRT(f3*f2))*( (1.0D0 - 5.0D0*z*z + p*p + x3*x3)*Kk + &
          f3*f2*(z*z + 7.0D0*p*p - 4.0D0)*Ek - 3.0D0*x3/(f3*f2)*Ck ) + 1.0D0/3.0D0
     sd = 1.0D0
   END IF
 END IF

 IF( sd .EQ. 0.0D0 .AND. p .GT. z ) ld = ld + 2.0D0/3.0D0
 occultqx = 1.0D0 - ((1.0D0 - u1 - 2.0D0*u2)*le + (u1 + 2.0D0*u2)*ld + u2*ed)/om
 END FUNCTION occultqx

! ==============================================================
! === SUBROUTINE: ELLKE2 ===
!
 SUBROUTINE ellke2(kc0,Kk,Ek)
 ! Complete elliptic integrals K and E of complementary modulus kc0:
 ! Bulirsch's cel with p = 1 for (a,b) = (1,1) and (1,kc**2) in one loop
 implicit none
 REAL(8), INTENT(IN) :: kc0
 REAL(8), INTENT(OUT) :: Kk, Ek
 REAL(8) :: kc, p, a, b, a2, b2, e, em, f, g
 REAL(8), PARAMETER :: halfpi = 1.5707963267948966D0, ca = 1.0D-8
 INTEGER :: j
 kc = DABS(kc0)
 a = 1.0D0
 b = 1.0D0
 a2 = 1.0D0
 b2 = kc*kc
 p = 1.0D0
 e = kc
 em = 1.0D0
 DO j=1,40
   f = a
   a = a + b/p
   g = e/p
   b = b + f*g
   b = b + b
   f = a2
   a2 = a2 + b2/p
   b2 = b2 + f*g
   b2 = b2 + b2
   p = g + p
   g = em
   em = kc + em
   IF( DABS(g - kc) .LE. g*ca ) EXIT
   kc = 2.0D0*DSQRT(e)
   e = kc*em
 END DO
 Kk = halfpi*(b + a*em)/(em*(em + p))
 Ek = halfpi*(b2 + a2*em)/(em*(em + p))
 END SUBROUTINE ellke2

! ==============================================================
! === FUNCTION: CEL ===
!
 REAL(8) FUNCTION cel(kc0,p0,a0,b0)
 ! Bulirsch's (1969) general complete elliptic integral,
 !   int_0^{pi/2} (a cos^2 + b sin^2)/((cos^2 + p sin^2) sqrt(cos^2 + kc^2 sin^2)) dphi
 ! so K = cel(kc,1,1,1), E = cel(kc,1,1,kc**2), Pi(n) = cel(kc,1+n,1,1)
 implicit none
 REAL(8), INTENT(IN) :: kc0, p0, a0, b0
 REAL(8) :: kc, p, a, b, e, em, f, g, q
 REAL(8), PARAMETER :: halfpi = 1.5707963267948966D0, ca = 1.0D-8
 INTEGER :: j
 kc = DABS(kc0)
 a = a0
 b = b0
 p = p0
 e = kc
 em = 1.0D0
 IF( p .GT. 0.0D0 ) THEN
   p = DSQRT(p)
   b = b/p
 ELSE
   f = kc*kc
   q = 1.0D0 - f
   g = 1.0D0 - p
   f = f - p
   q = q*(b - a*p)
   p = DSQRT(f/g)
   a = (a - b)/g
   b = -q/(g*g*p) + a*p
 END IF
 DO j=1,40
   f = a
   a = a + b/p
   g = e/p
   b = b + f*g
   b = b + b
   p = g + p
   g = em
   em = kc + em
   IF( DABS(g - kc) .LE. g*ca ) EXIT
   kc = 2.0D0*DSQRT(e)
   e = kc*em
 END DO
 cel = halfpi*(b + a*em)/(em*(em + p))
 END FUNCTION cel


END MODULE lunamod
