! =====================================================================================
! PLOTIT
!
! =====================================================================================

PROGRAM plotit
use transitmod
implicit none

 INTEGER :: i, j
 INTEGER :: priflag, nplen, nparam, globalflag, NresamP, OOTlen, nparamorig, taulen
 REAL(8), ALLOCATABLE, DIMENSION(:) :: tp, fp, sigfp, resP, fpwei, sigfpwei
 INTEGER, ALLOCATABLE, DIMENSION(:) :: epochp_seq
 REAL(8) :: facP, integ_bigP, flick
 REAL(8), ALLOCATABLE, DIMENSION(:) :: Rp
 REAL(8) :: Pastro, bp, asptot, Rsp, Msp, phis
 REAL(8), PARAMETER :: pi = 3.141592653589793D0
 REAL(8), PARAMETER :: RSun = 6.955D8
 REAL(8), PARAMETER :: RJup = 69911.0D3
 REAL(8), PARAMETER :: MJup = 1.8982D27
 REAL(8), PARAMETER :: RNep = 24764000.0D0
 REAL(8), PARAMETER :: REarth = 6378.1D3
 REAL(8), PARAMETER :: MEarth = 5.972D24
 REAL(8), PARAMETER :: MGany = 1.4819D23
 REAL(8), PARAMETER :: RGany = 2634.1D3
 REAL(8), PARAMETER :: rhoSun = 1411.0958124314845D0
 
 ! Will always need to change
 nplen = 24470 ! # of data points in seriesP.dat
 
 ! Will sometimes need to change
 NresamP = 30 ! resampling rate for integration effect (default = 30, off = 1)
 integ_bigP = 0.02043361111111111D0 ! integration time (telescope specific)
 OOTlen = 1 ! # of transit epochs

 ! Will rarely need to change
 facP = 1.0D0 ! scale factor for errors (default = 1)
 priflag = 1  ! logical flag for transits present (default = 1)
 nparam = 14 ! # of free parameters (default = 14)
 globalflag = 1 ! flag for linear ephemeris (default = 1)
 nparamorig = 14 ! # of free parameters - ttv parameters (default = 14) 
 taulen = 0 ! # of tau fitted parameters (default = 0)
 flick = 1.0D0 ! threshold for uncertainties to trigger SC mode (default = 1)

 ALLOCATE(tp(nplen))
 ALLOCATE(fp(nplen))
 ALLOCATE(sigfp(nplen))
 ALLOCATE(epochp_seq(nplen))
 ALLOCATE(fpwei(nplen))
 ALLOCATE(sigfpwei(nplen))

! Read-in the seriesP.dat
 IF( priflag .EQ. 1 ) THEN
   open(unit=30301,file='seriesP.jam')
   DO i = 1,nplen
     read(30301,*) tp(i),fp(i),sigfp(i),epochp_seq(i)
     sigfp(i) = sigfp(i)*facP
     fpwei(i) = fp(i)/(sigfp(i)**2)
     sigfpwei(i) = 1.0D0/(sigfp(i)**2)
   END DO
   close(30301)
 END IF

 ALLOCATE(Rp(nparam))
 ALLOCATE(resP(nplen))
 
 ! Planet
 Rp(1) = RJup/RSun ! ratio of the planetray radius to the stellar radius
 Rp(2) = rhoSun ! mean density of the host star [kg/m^3]
 Rp(3) = 0.5D0 ! transit impact parameter of the planet-moon barycenter across the star
 Rp(4) = 100.0D0 ! orbital period of the planet-moon barycenter around the star [days]
 Rp(5) = 0.0D0 ! time of transit minimum for the barycenter of the planet-moon pair
 Rp(6) = 0.3D0 ! q1 limb darkening coefficient [https://arxiv.org/abs/1308.0009]
 Rp(7) = 0.3D0 ! q2 limb darkening coefficient [https://arxiv.org/abs/1308.0009]
 ! Satellite
 Rp(8) = 5.0D0 ! orbital period of the satellite around the planet [days]
 Rp(9) = 10.0D0 ! asp_p = semi-major axis of the planet-satellite system in units of the planetary radius (i.e. asp/Rp)
 Rp(10)= 0.0D0 ! phis, orbital phase of the satellite relative to the planet at the instant of the planet-moon barycenter's time of inferior conjunction
 Rp(11)= 0.0D0 ! is, mutual inclination of the satellite's orbit to the planet-moon barycenter's orbit [radians] (0 = coplanar prograde, pi = coplanar retrograde)
 Rp(12)= 0.0D0 ! Os, long. of the asc. node of the satellite relative to the planet-moon barycenter's orbital plane around the star (0 = coplanar)
 Rp(13)= 20.0*MEarth/MJup ! Msp, Ms/Mp mass ratio
 Rp(14)= 4.0*REarth/RJup ! Rsp, Rs/Rp radius ratio

 ! Call transit to primary transit
 call transit(Rp,nplen,resP,1,globalflag,&
              tp,fp,sigfp,epochp_seq,fpwei,sigfpwei,&
              NresamP,integ_bigP,flick,0,&
              nparam,OOTlen,nparamorig,taulen)

CONTAINS

	! ======================================================================
	 SUBROUTINE random_flat(n,rando)

	 INTEGER :: i, n
	 REAL(8) :: ranny, rando(n)

	 call inity_random_seed()
	 DO i=1,n
	   call random_number(rando(i))
	 END DO

	 END SUBROUTINE random_flat
	! ======================================================================

	! ======================================================================
	SUBROUTINE inity_random_seed()

	 INTEGER :: i, n, clock
	 INTEGER, DIMENSION(:), ALLOCATABLE :: seed

	 CALL RANDOM_SEED(size = n)
	 ALLOCATE(seed(n))

	 CALL SYSTEM_CLOCK(COUNT=clock)

	 seed = clock + 37 * (/ (i - 1, i = 1, n) /)
	 CALL RANDOM_SEED(PUT = seed)

	 DEALLOCATE(seed)

	END SUBROUTINE inity_random_seed
	! ======================================================================

END PROGRAM plotit
