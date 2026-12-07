      SUBROUTINE ROUGH_SURFACE_REFLECTION_OPERATOR_NML( )
      IMPLICIT NONE
      INTEGER    TYPE_METHOD, IMREF, ITEST, IGRID, NXY, NXY_MAX
      INTEGER    NFFT, NFFT_START, NFFT_MAX, NFFT_REQUIRED, INFO
      INTEGER    NSRF, NSRFSTP, MAXIT, MRESTART, IOS
      REAL*8     PI, WAVELENGTH, SIGMAH, CORRL, LXY, LXY_FACTOR
      REAL*8     THETA0, PHI0, ALPHAPOL, RTOL, RTOL_SRF
      COMPLEX*16 MREF, E0AMP
      LOGICAL    ITERATIVE_SOLVER
      LOGICAL    COMPUTE_KIRCHHOFF, COMPUTE_SOLS
      LOGICAL    DO_CONVERGENCE_TEST, CONVERGE, CONTINUESIMUL
C
      NAMELIST /PHYSICAL_PARAMETERS/
     & TYPE_METHOD, WAVELENGTH, IMREF, ITEST, SIGMAH, CORRL,
     & THETA0, PHI0, ALPHAPOL, E0AMP, LXY_FACTOR
C
      NAMELIST /GRID_PARAMETERS/
     & IGRID, NFFT, NXY, NFFT_MAX, NXY_MAX,
     & DO_CONVERGENCE_TEST
C
      NAMELIST /SOLVER_PARAMETERS/
     & ITERATIVE_SOLVER, MAXIT, MRESTART, RTOL
C
      NAMELIST /ENSEMBLE_PARAMETERS/
     & NSRF, NSRFSTP, RTOL_SRF,
     & COMPUTE_KIRCHHOFF, COMPUTE_SOLS
C
      PI = DACOS(-1.D0)
C     ------------------------------------------------------------------
C     Default values.
C     ------------------------------------------------------------------
      TYPE_METHOD = 1
C
      WAVELENGTH = 5.6D-2
      IMREF = 3
C
      ITEST = 3
      SIGMAH = 1.0D-2
      CORRL  = 1.0D-1
C
      THETA0 = 30.D0
      PHI0   = 45.D0
      ALPHAPOL = 45.D0
      E0AMP    = DCMPLX(1.0D0,0.0D0)
C
      LXY_FACTOR = 10.D0
C
      IGRID = 2
      NFFT = 44
      NXY  = 88
      NFFT_MAX = 64
      NXY_MAX  = 128
      DO_CONVERGENCE_TEST = .FALSE.
C
      ITERATIVE_SOLVER = .FALSE.
      MAXIT = 1000
      MRESTART = 100
      RTOL = 1.D-3
C
      COMPUTE_KIRCHHOFF = .TRUE.
      COMPUTE_SOLS = .TRUE.
C
      NSRF = 10
      NSRFSTP = 2
      RTOL_SRF = 5.D-2
C     ------------------------------------------------------------------
C     Read input parameters.
C     ------------------------------------------------------------------
      OPEN(UNIT=10,FILE='ReflectionOperatorInput.dat',
     &     STATUS='OLD',IOSTAT=IOS)
      IF ( IOS .NE. 0 ) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'ERROR: ReflectionOperatorInput.dat cannot be opened.'
        STOP
      END IF
C
      READ(10,NML=PHYSICAL_PARAMETERS,IOSTAT=IOS)
      IF ( IOS .NE. 0 ) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'ERROR reading namelist PHYSICAL_PARAMETERS.'
        CLOSE(10)
        STOP
      END IF
C
      READ(10,NML=GRID_PARAMETERS,IOSTAT=IOS)
      IF ( IOS .NE. 0 ) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'ERROR reading namelist GRID_PARAMETERS.'
        CLOSE(10)
        STOP
      END IF
C
      READ(10,NML=SOLVER_PARAMETERS,IOSTAT=IOS)
      IF ( IOS .NE. 0 ) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'ERROR reading namelist SOLVER_PARAMETERS.'
        CLOSE(10)
        STOP
      END IF
C
      READ(10,NML=ENSEMBLE_PARAMETERS,IOSTAT=IOS)
      IF ( IOS .NE. 0 ) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'ERROR reading namelist ENSEMBLE_PARAMETERS.'
        CLOSE(10)
        STOP
      END IF
      CLOSE(10)
C     -------------------------------------------------------------------
C     TYPE_METHOD:
C     - 1: T-Operator Method using ensemble averaging with shifted grid
C          for arbitray incidence
C     - 2: R-Operator Method using ensemble averaging with shifted grid
C          for arbitray incidence
C     -------------------------------------------------------------------
      IF ( TYPE_METHOD .NE. 1 .AND. TYPE_METHOD .NE. 2 ) THEN
        WRITE(6,*)
        WRITE(6,'(A,I4)')
     &  'ERROR: invalid TYPE_METHOD = ',TYPE_METHOD
        STOP
      END IF
C     ------------------------------------------------------------------
C     MREF: 1. Very dry soil: DCMPLX(1.732D0,0.010D0)
C           2. Medium-dry soil: DCMPLX(3.57D0,0.25D0)
C           3. Wet soil: DCMPLX(3.96D0,0.56D0)
C           4. Dry ice: DCMPLX(1.775D0,0.001D0)
C     ------------------------------------------------------------------
      IF ( IMREF .EQ. 1 ) THEN
        MREF = DCMPLX(1.732D0,0.010D0)
      ELSE IF ( IMREF .EQ. 2 ) THEN
        MREF = DCMPLX(3.57D0,0.25D0)
      ELSE IF ( IMREF .EQ. 3 ) THEN
        MREF = DCMPLX(3.96D0,0.56D0)
      ELSE IF ( IMREF .EQ. 4 ) THEN
        MREF = DCMPLX(1.775D0,0.001D0)
      ELSE
        WRITE(6,*)
        WRITE(6,'(A,I4)')
     &  'ERROR: invalid IMREF = ',IMREF
        STOP
      END IF
C     ------------------------------------------------------------------
C     Gaussian surface: selection of SIGMAH, CORRL
C
C     Case   SIGMAH [m]   CORRL [m]   Purpose
C     .....  ..........   .........   ........
C
C      1      0.005        0.10        Reference case; moderate surface
C                                      height and surface slope.
C
C      2      0.005        0.08        Same surface height but shorter
C                                      correlation length and larger
C                                      surface slopes; tests sensitivity
C                                      of SOLS and Kirchhoff to slope.
C
C      3      0.010        0.10        Larger surface height with a
C                                      relatively long correlation length;
C                                      tests stronger roughness without
C                                      excessively large surface slopes.
C
C      4      User defined. SIGMAH and CORRL are read from
C             ReflectionOperatorInput.dat.
C     ------------------------------------------------------------------
      IF ( ITEST .EQ. 1 ) THEN
         SIGMAH = 5.0D-3
         CORRL  = 1.0D-1
      ELSE IF ( ITEST .EQ. 2 ) THEN
         SIGMAH = 5.0D-3
         CORRL  = 8.0D-2
      ELSE IF ( ITEST .EQ. 3 ) THEN
         SIGMAH = 1.0D-2
         CORRL  = 1.0D-1
      ELSE IF ( ITEST .EQ. 4 ) THEN
C        SIGMAH and CORRL are user defined.
      ELSE
         WRITE(6,*)
         WRITE(6,'(A,I4)')
     &   'ERROR: invalid ITEST = ',ITEST
         STOP
      END IF
C
      WRITE(6,*)
      WRITE(6,'(A,I4)')
     &   'ROUGH-SURFACE TEST CASE = ',ITEST
      WRITE(6,'(A,1PE14.6)')
     &   'SIGMAH = ',SIGMAH
      WRITE(6,'(A,1PE14.6)')
     &   'CORRL  = ',CORRL
      WRITE(6,'(A,F10.4)')
     &   'SIGMAH/CORRL = ',SIGMAH/CORRL
C     ------------------------------------------------------------------
C     Length of computational domain
C        LXY = LXY_FACTOR*WAVELENGTH
C     ------------------------------------------------------------------
      LXY = LXY_FACTOR*WAVELENGTH
C     ------------------------------------------------------------------
C     Number of discrete points for the spatial and Fourier grids
C       IGRID = 1 : SELECT_SURFACE_GRID
C       IGRID = 2 : AUTO_CHOOSE_NXY_NFFT_SHIFTED
C       IGRID = 3 : NFFT and NXY are read from the input file
C     ------------------------------------------------------------------
      IF ( IGRID .EQ. 1 ) THEN
        CALL SELECT_SURFACE_GRID
     I     ( WAVELENGTH, CORRL, LXY, THETA0, NFFT_MAX,
     O       NXY, NFFT, NFFT_REQUIRED, INFO )
      ELSE IF ( IGRID .EQ. 2 ) THEN
        CALL AUTO_CHOOSE_SHIFTED_GRID_RAD
     I     ( LXY, WAVELENGTH, MREF, SIGMAH, CORRL,
     I       THETA0*PI/180.D0, PHI0*PI/180.D0, NXY_MAX, NFFT_MAX,
     O       NXY, NFFT, INFO )
        IF (INFO .LT. 0) THEN
          WRITE(6,*) 'Automatic grid selection failed, INFO = ',INFO
          STOP
        ENDIF
        IF (INFO .GT. 0) WRITE(6,*)
     &    'Automatic grid reached its limit without convergence.'
      ELSE IF ( IGRID .EQ. 3 ) THEN
C       NFFT and NXY are user defined.
      ELSE
        WRITE(6,*)
        WRITE(6,'(A,I4)')
     &  'ERROR: invalid IGRID = ',IGRID
        STOP
      END IF
C     ------------------------------------------------------------------
C     Set and report parallel execution parameters.
C     ------------------------------------------------------------------
C     CALL SET_PARALLEL_CONFIGURATION( 10, 10 )
C     ------------------------------------------------------------------
C     Convergence test of NFFT
C     ------------------------------------------------------------------
      IF ( DO_CONVERGENCE_TEST ) THEN
        NFFT_START = NFFT
        NXY_MAX = MAX(NXY_MAX,NXY)
        CALL CHECK_SHIFTED_NFFT_CONFIG
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       NXY_MAX, NFFT_START, NFFT_MAX,
     I       THETA0, PHI0, ALPHAPOL, E0AMP,
     I       TYPE_METHOD, ITERATIVE_SOLVER, MAXIT, MRESTART, RTOL,
     I       LXY,
     O       NXY, NFFT, CONVERGE )
        IF ( CONVERGE ) THEN
          WRITE(6,*)
          WRITE(6,'(2(A,I3))')
     &   'NFFT convergence test is satisfied with NFFT = ', NFFT,
     &    ' and NXY = ', NXY
          WRITE(6,*)
        ELSE
          WRITE(6,*)
          WRITE(6,'(A)') 'NFFT convergence test is not satisfied:'
          WRITE(6,'(2(A,I3),A)')
     &   'Enter TRUE to continue with NFFT = ', NFFT,
     &   ' and NXY = ', NXY, ' or FALSE to stop'
          READ(5,*) CONTINUESIMUL
          IF ( .NOT. CONTINUESIMUL ) STOP
          WRITE(6,*)
        END IF
      END IF
C     ------------------------------------------------------------------
C     T-Operator Method using ensemble averaging with shifted grid
C     for arbitray incidence
C     ------------------------------------------------------------------
      IF ( TYPE_METHOD .EQ. 1 ) THEN
        CALL RoughSurfaceShiftedEnsembleT
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       LXY, NXY, NFFT, NSRF, NSRFSTP,
     I       THETA0, PHI0, ALPHAPOL, E0AMP,
     I       ITERATIVE_SOLVER, MAXIT, MRESTART, RTOL, RTOL_SRF,
     I       COMPUTE_KIRCHHOFF, COMPUTE_SOLS )
C     ------------------------------------------------------------------
C     R-Operator Method using ensemble averaging with shifted grid
C     for arbitray incidence
C     ------------------------------------------------------------------
      ELSE IF ( TYPE_METHOD .EQ. 2 ) THEN
        CALL RoughSurfaceShiftedEnsembleR
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       LXY, NXY, NFFT, NSRF, NSRFSTP,
     I       THETA0, PHI0, ALPHAPOL, E0AMP,
     I       ITERATIVE_SOLVER, MAXIT, MRESTART, RTOL, RTOL_SRF,
     I       COMPUTE_KIRCHHOFF, COMPUTE_SOLS )
      END IF
      END
C     ********************************************************************
      SUBROUTINE ROUGH_SURFACE_REFLECTION_OPERATOR( )
      IMPLICIT NONE
      INTEGER    TYPE_METHOD, IMREF, ITEST, IGRID, NXY, NXY_MAX
      INTEGER    NFFT, NFFT_START, NFFT_MAX, NFFT_REQUIRED, INFO
      INTEGER    NSRF, NSRFSTP, MAXIT, MRESTART
      REAL*8     PI, WAVELENGTH, SIGMAH, CORRL, LXY
      REAL*8     THETA0, PHI0, ALPHAPOL, RTOL, RTOL_SRF
      COMPLEX*16 MREF, E0AMP
      LOGICAL    ITERATIVE_SOLVER
      LOGICAL    COMPUTE_KIRCHHOFF, COMPUTE_SOLS
      LOGICAL    DO_CONVERGENCE_TEST, CONVERGE, CONTINUESIMUL
C
      PI = DACOS(-1.D0)
C     -------------------------------------------------------------------
C     TYPE_METHOD:
C     - 1: T-Operator Method using ensemble averaging with shifted grid
C          for arbitray incidence
C
C     - 2: R-Operator Method using ensemble averaging with shifted grid
C          for arbitray incidence
C     -------------------------------------------------------------------
      TYPE_METHOD = 1
C     ------------------------------------------------------------------
C     WAVELENGTH: 0.040 (C), 0.056(C), 0.080(S) m
C     ----------------------------------------------------------------
      WAVELENGTH = 5.6D-2
C     ----------------------------------------------------------------
C     MREF: 1. Very dry soil: DCMPLX(1.732D0,0.010D0)
C
C           2. Medium-dry soil: DCMPLX(3.57D0,0.25D0)
C
C           3. Wet soil: DCMPLX(3.96D0,0.56D0)
C
C           4. Dry ice: DCMPLX(1.775D0,0.001D0)
C     ---------------------------------------------------------------
      IMREF = 3
      IF ( IMREF .EQ. 1 ) THEN
        MREF = DCMPLX(1.732D0,0.010D0)
      ELSE IF ( IMREF .EQ. 2 ) THEN
        MREF = DCMPLX(3.57D0,0.25D0)
      ELSE IF ( IMREF .EQ. 3 ) THEN
        MREF = DCMPLX(3.96D0,0.56D0)
      ELSE IF ( IMREF .EQ. 4 ) THEN
        MREF = DCMPLX(1.775D0,0.001D0)
      ELSE
        MREF = DCMPLX(1.5D0,0.D0)
      END IF
C     ----------------------------------------------------------------
C     Gaussian surface: selection of SIGMAH, CORRL
C
C     Case   SIGMAH [m]   CORRL [m]   Purpose
C     .....  ..........   .........   ........
C
C      1      0.005        0.10        Reference case; moderate surface
C                                      height and surface slope.
C
C      2      0.005        0.08        Same surface height but shorter
C                                      correlation length and larger
C                                      surface slopes; tests sensitivity
C                                      of SOLS and Kirchhoff to slope.
C
C      3      0.010        0.10        Larger surface height with a
C                                      relatively long correlation length;
C                                      tests stronger roughness without
C                                      excessively large surface slopes.
C
C      4      User defined
C     ----------------------------------------------------------------
      ITEST = 3
      IF ( ITEST .EQ. 1 ) THEN
         SIGMAH = 5.0D-3
         CORRL  = 1.0D-1
      ELSE IF ( ITEST .EQ. 2 ) THEN
         SIGMAH = 5.0D-3
         CORRL  = 8.0D-2
      ELSE IF ( ITEST .EQ. 3 ) THEN
         SIGMAH = 1.0D-2
         CORRL  = 1.0D-1
      ELSE
         SIGMAH = 1.0D-2 !5.0D-3
         CORRL  = 1.0D-1
      END IF
      WRITE(6,*)
      WRITE(6,'(A,I4)')
     &   'ROUGH-SURFACE TEST CASE = ',ITEST
      WRITE(6,'(A,1PE14.6)')
     &   'SIGMAH = ',SIGMAH
      WRITE(6,'(A,1PE14.6)')
     &   'CORRL  = ',CORRL
      WRITE(6,'(A,F10.4)')
     &   'SIGMAH/CORRL = ',SIGMAH/CORRL
C     ------------------------------------------------------------------
C     Incident wave
C        THETA0   : zenith angle of the incident wave in degrees
C        PHI0     : azimuthal angle of the incident wave in degrees
C        ALPHAPOL : polarization angle in degrees
C        E0AMP    : amplitude of the incident wave
C     ------------------------------------------------------------------
      THETA0 =  30.D0
      PHI0   =  45.D0
C
      ALPHAPOL = 45.D0
      E0AMP    = DCMPLX(1.0D0,0.0D0)
C     ------------------------------------------------------------------
C     Length of Computational domain
C     ------------------------------------------------------------------
      LXY = 10.D0*WAVELENGTH
C     ------------------------------------------------------------------
C     Maximum value of NFFT and NXY
C     ------------------------------------------------------------------
      NFFT_MAX = 64
      NXY_MAX  = 128
C     ------------------------------------------------------------------
C     Number of discrete points for the spatial and Fourier grids
C     ------------------------------------------------------------------
      IGRID = 2
      IF ( IGRID .EQ. 1 ) THEN
        CALL SELECT_SURFACE_GRID
     I     ( WAVELENGTH, CORRL, LXY, THETA0, NFFT_MAX,
     O       NXY, NFFT, NFFT_REQUIRED, INFO )
      ELSE IF ( IGRID .EQ. 2 ) THEN
        CALL AUTO_CHOOSE_SHIFTED_GRID_RAD
     I     ( LXY, WAVELENGTH, MREF, SIGMAH, CORRL,
     I       THETA0*PI/180.D0, PHI0*PI/180.D0, NXY_MAX, NFFT_MAX,
     O       NXY, NFFT, INFO )
        IF (INFO .LT. 0) THEN
          WRITE(6,*) 'Automatic grid selection failed, INFO = ',INFO
          STOP
        ENDIF
        IF (INFO .GT. 0) WRITE(6,*)
     &    'Automatic grid reached its limit without convergence.'
      ELSE
        NFFT = 44
        NXY  = 2*NFFT
      END IF
C     ------------------------------------------------------------------
C     Solver options
C       ITERATIVE_SOLVER = .TRUE.  : matrix-free GMRES is used; QPP is
C                                    neither assembled nor stored.
C
C       ITERATIVE_SOLVER = .FALSE. : QPP is assembled and stored; a
C                                    direct solver is used.
C
C       MAXIT    : maximum number of GMRES iterations
C       MRESTART : number of GMRES iterations between restarts
C       RTOL     : relative tolerance for convergence of the iterative
C                  solver
C     ------------------------------------------------------------------
      ITERATIVE_SOLVER = .FALSE.
      MAXIT = 1000
      MRESTART = 100
      RTOL = 1.D-3
C     ------------------------------------------------------------------
C     Approximate methods
C        COMPUTE_KIRCHHOFF : if .TRUE., the Kirchhoff approximation
C                            is computed.
C
C        COMPUTE_SOLS     : if .TRUE., the second-order slope
C                            approximation is computed.
C     ------------------------------------------------------------------
      COMPUTE_KIRCHHOFF = .TRUE.
      COMPUTE_SOLS = .TRUE.
C     ------------------------------------------------------------------
C     Surface realizations
C        NSRF     : total number of surface realizations
C
C        NSRFSTP  : number of surface realizations between convergence
C                   checks
C
C        RTOL_SRF : relative tolerance for convergence of the ensemble
C                   average over surface realizations
C     ------------------------------------------------------------------
      NSRF = 10
      NSRFSTP = 2
      RTOL_SRF = 5.D-2
C     ------------------------------------------------------------------
C     Set and report parallel execution parameters.
C     ------------------------------------------------------------------
C     CALL SET_PARALLEL_CONFIGURATION( 10, 10 )
C     ------------------------------------------------------------------
C     Convergence test of NFFT
C     ------------------------------------------------------------------
      DO_CONVERGENCE_TEST = .FALSE.
      IF ( DO_CONVERGENCE_TEST ) THEN
        NFFT_START = NFFT
        NXY_MAX = MAX(NXY_MAX,NXY)
        CALL CHECK_SHIFTED_NFFT_CONFIG
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       NXY_MAX, NFFT_START, NFFT_MAX,
     I       THETA0, PHI0, ALPHAPOL, E0AMP,
     I       TYPE_METHOD, ITERATIVE_SOLVER, MAXIT, MRESTART, RTOL,
     I       LXY,
     O       NXY, NFFT, CONVERGE )
        IF ( CONVERGE ) THEN
          WRITE(6,*)
          WRITE(6,'(2(A,I3))')
     &   'NFFT convergence test is satisfied with NFFT = ', NFFT,
     &    ' and NXY = ', NXY
          WRITE(6,*)
        ELSE
          WRITE(6,*)
          WRITE(6,'(A)') 'NFFT convergence test is not satisfied:'
          WRITE(6,'(2(A,I3),A)')
     &   'Enter TRUE to continue with NFFT = ', NFFT,
     &   ' and NXY = ', NXY, ' or FALSE to stop'
          READ(5,*) CONTINUESIMUL
          IF ( .NOT. CONTINUESIMUL ) STOP
          WRITE(6,*)
        END IF
      END IF
C     ------------------------------------------------------------------
C     T-Operator Method using ensemble averaging with shifted grid
C                       for arbitray incidence
C     ------------------------------------------------------------------
      IF ( TYPE_METHOD .EQ. 1 ) THEN
        CALL RoughSurfaceShiftedEnsembleT
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       LXY, NXY, NFFT, NSRF, NSRFSTP,
     I       THETA0, PHI0, ALPHAPOL, E0AMP,
     I       ITERATIVE_SOLVER, MAXIT, MRESTART, RTOL, RTOL_SRF,
     I       COMPUTE_KIRCHHOFF, COMPUTE_SOLS )
C     ------------------------------------------------------------------
C     R-Operator Method using ensemble averaging with shifted grid
C                       for arbitray incidence
C     ------------------------------------------------------------------
      ELSE IF ( TYPE_METHOD .EQ. 2 ) THEN
        CALL RoughSurfaceShiftedEnsembleR
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       LXY, NXY, NFFT, NSRF, NSRFSTP,
     I       THETA0, PHI0, ALPHAPOL, E0AMP,
     I       ITERATIVE_SOLVER, MAXIT, MRESTART, RTOL, RTOL_SRF,
     I       COMPUTE_KIRCHHOFF, COMPUTE_SOLS )
      END IF
      END
C     ******************************************************************
C
C
C
C                        T-Operator Method
C     Ensemble Averaging with Shifted Grid for Arbitray Incidence
C
C
C
C     ******************************************************************
      SUBROUTINE RoughSurfaceShiftedEnsembleT
     I         ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I           LXY, NXY, NFFT, NSRF, NSRFSTP,
     I           THETA_DEG_IN, PHI_DEG_IN, POL_DEG_IN, E0AMP,
     I           ITERATIVE_SOLVER, MAXIT, MRESTART, RTOL, RTOL_SRF,
     I           COMPUTE_KIRCHHOFF, COMPUTE_SOLS )
C     ------------------------------------------------------------------
C     Rough-surface scattering for NSRF statistically independent
C     Gaussian surface realizations.
C
C     For every realization the routine computes:
C
C        1. rigorous transition/reflection operator and far field;
C        2. Kirchhoff far field, when COMPUTE_KIRCHHOFF=.TRUE.;
C        3. SOLS far field, when COMPUTE_SOLS=.TRUE.
C
C     The ensemble averages accumulated at every observation direction
C     are
C
C        <F_phi>, <F_theta>,
C        <|F_phi|^2>, <|F_theta|^2>,
C        <|F_phi|^2+|F_theta|^2>.
C     ------------------------------------------------------------------
      IMPLICIT NONE

C     --- arguments ---
      INTEGER          NXY, NFFT, NSRF, NSRFSTP, MAXIT, MRESTART
      REAL*8           WAVELENGTH, SIGMAH, CORRL, LXY
      REAL*8           THETA_DEG_IN, PHI_DEG_IN, POL_DEG_IN
      REAL*8           THETA0, PHI0, ALPHAPOL, RTOL, RTOL_SRF
      COMPLEX*16       MREF, E0AMP
      LOGICAL          ITERATIVE_SOLVER
      LOGICAL          COMPUTE_KIRCHHOFF, COMPUTE_SOLS

C     --- integer variables ---
      INTEGER          ISEED0, ISEED
      INTEGER          ISRF, ISTAT, INFO
      INTEGER          NSRF_VALID, NSRF_FAILED
      INTEGER          NTHETAOBS, NPHIOBS, NOBS
      INTEGER          NGRID, NCUT, IBACK, ISPEC, ICUT
      PARAMETER        ( NCUT = 361 )
      REAL*8           CUTANG(NCUT), CUTMEAN(3,NCUT)
      REAL*8           CUTM2(3,NCUT), CUTSE, BACKERR
C     Complex amplitude moments: four Jones and two field components.
      COMPLEX*16       AMEAN(6,3,NCUT)
      REAL*8           AM2(6,3,NCUT)
      INTEGER          ITHETA, IPHI, IOBS
      INTEGER          IOBS_MAX, IOBS_MAX_KA, IOBS_MAX_SOLS
      INTEGER          IX, IY
      INTEGER          NORMAL_STEP
      INTEGER          NSRF_LASTCHK, NCONVCHK

C     --- physical/numerical parameters ---
      REAL*8           PI, K1, DK
      REAL*8           K0X, K0Y, K0Z
      REAL*8           RCOND_EST, RESMAX
      REAL*8           THETAOBS_MIN_DEG, THETAOBS_MAX_DEG
      REAL*8           PHIOBS_MIN_DEG, PHIOBS_MAX_DEG
      REAL*8           DTHETAOBS_DEG, DPHIOBS_DEG
      REAL*8           THETA_DEG, PHI_DEG, KPERP
      REAL*8           ITOT_MAX, ITOT_MAX_KA, ITOT_MAX_SOLS
      REAL*8           THETA_MAX_DEG, PHI_MAX_DEG
C
C     --- convergence over surface realizations ---
      REAL*8           CONV_RIG, CONV_KA, CONV_SOLS
      REAL*8           NUMCONV, DENCONV, CURAVG, OLDAVG
      LOGICAL          CONVERGED_RIG, CONVERGED_KA, CONVERGED_SOLS
      LOGICAL          ENSEMBLE_CONVERGED

C     --- execution controls ---
      LOGICAL          CHECK_SURFACE
      LOGICAL          FLAT_SURFACE

C     --- filenames ---
      CHARACTER*72     FILENAME
      CHARACTER*72     HEIGHT_FILENAME
      CHARACTER*72     NORMAL_FILENAME
C     ------------------------------------------------------------------
C     Surface arrays.
C     ------------------------------------------------------------------
      REAL*8, ALLOCATABLE :: X(:), Y(:)
      REAL*8, ALLOCATABLE :: H(:,:)
      REAL*8, ALLOCATABLE :: NX(:,:), NY(:,:), NZ(:,:)
C     ------------------------------------------------------------------
C     Stored Q matrices and transition operator.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: T21(:,:,:,:)
C     ------------------------------------------------------------------
C     Independent observation-angle grid.
C     ------------------------------------------------------------------
      REAL*8, ALLOCATABLE :: THETAOBS(:), PHIOBS(:)
      REAL*8, ALLOCATABLE :: COSTHETAOBS(:)
      REAL*8, ALLOCATABLE :: KXOBS(:), KYOBS(:), KZOBS(:)
C     ------------------------------------------------------------------
C     Rigorous reflection/far-field arrays for one realization.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: R21OBS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: ASROBS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: FROBS(:,:)
C     ------------------------------------------------------------------
C     Kirchhoff arrays for one realization.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: R21OBS_KA(:,:,:)
      COMPLEX*16, ALLOCATABLE :: ASROBS_KA(:,:,:)
      COMPLEX*16, ALLOCATABLE :: FROBS_KA(:,:)
C     ------------------------------------------------------------------
C     SOLS arrays for one realization.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: R21_SOLS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: ASROBS_SOLS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: FROBS_SOLS(:,:)
C     ------------------------------------------------------------------
C     Ensemble accumulators: rigorous solution.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: FSUM(:,:)
      REAL*8, ALLOCATABLE :: IFPHI_SUM(:)
      REAL*8, ALLOCATABLE :: IFTHETA_SUM(:)
      REAL*8, ALLOCATABLE :: ITOT_SUM(:)
C     ------------------------------------------------------------------
C     Ensemble accumulators: Kirchhoff approximation.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: FSUM_KA(:,:)
      REAL*8, ALLOCATABLE :: IFPHI_SUM_KA(:)
      REAL*8, ALLOCATABLE :: IFTHETA_SUM_KA(:)
      REAL*8, ALLOCATABLE :: ITOT_SUM_KA(:)
C     ------------------------------------------------------------------
C     Ensemble accumulators: SOLS.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: FSUM_SOLS(:,:)
      REAL*8, ALLOCATABLE :: IFPHI_SUM_SOLS(:)
      REAL*8, ALLOCATABLE :: IFTHETA_SUM_SOLS(:)
      REAL*8, ALLOCATABLE :: ITOT_SUM_SOLS(:)
      REAL*8, ALLOCATABLE :: ITOT_OLD(:)
      REAL*8, ALLOCATABLE :: ITOT_OLD_KA(:)
      REAL*8, ALLOCATABLE :: ITOT_OLD_SOLS(:)
C     ------------------------------------------------------------------
C     Energay conservation
C     ------------------------------------------------------------------
      REAL*8           REF1, TRA1, ERR1
      REAL*8           REF2, TRA2, ERR2
      REAL*8           ERR1_SUM, ERR2_SUM
      REAL*8           ERR1_MAX, ERR2_MAX
      REAL*8           TOL_MREF
      LOGICAL          CHECK_ENERGY

      PI = DACOS(-1.0D0)
C
      CHECK_SURFACE = .FALSE.
      FLAT_SURFACE  = .FALSE.
c
c     --- convert angles in radians ---
      THETA0   = THETA_DEG_IN * PI / 180.D0
      PHI0     = PHI_DEG_IN * PI / 180.D0
      ALPHAPOL = POL_DEG_IN * PI/180.D0
C     ------------------------------------------------------------------
C                              PARAMETERS
C     ------------------------------------------------------------------
      IF (NSRF .LE. 0) THEN
         WRITE(6,'(A,I8)') 'Invalid number of realizations NSRF = ',
     &                     NSRF
         STOP
      ENDIF
      IF (NSRFSTP .LE. 0) THEN
         WRITE(6,'(A,I8)')
     &      'Invalid convergence step NSRFSTP = ',NSRFSTP
         STOP
      ENDIF
      IF (RTOL_SRF .LE. 0.0D0) THEN
         WRITE(6,'(A,1PE16.8)')
     &      'Invalid convergence tolerance RTOL_SRF = ',RTOL_SRF
         STOP
      ENDIF
C
      K1     = 2.0D0*PI/WAVELENGTH
      ISEED0 = 13579
C     ------------------------------------------------------------------
C     Prescribed physical incident wave.
C     ------------------------------------------------------------------
      IF (THETA0 .LT. 0.0D0 .OR.
     &    THETA0 .GE. 0.5D0*PI) THEN
         WRITE(6,'(A)') 'Invalid incident zenith angle THETA0.'
         STOP
      ENDIF
C
      K0X = K1*DSIN(THETA0)*DCOS(PHI0)
      K0Y = K1*DSIN(THETA0)*DSIN(PHI0)
      K0Z = K1*DCOS(THETA0)
C     ------------------------------------------------------------------
C     Adjust LXY before constructing any shifted Fourier grid and before
C     generating the rough surface.
C     ------------------------------------------------------------------
      CALL ADJUST_LXY_AVOID_GRAZING_SHIFTED
     I   ( NFFT, K1, K0X, K0Y,
     I     LXY,
     O     ISTAT )
      IF (ISTAT .LT. 0) THEN
         WRITE(6,'(/,A,I6)')
     &      'ADJUST_LXY_AVOID_GRAZING_SHIFTED failed, ISTAT = ',ISTAT
         STOP
      ENDIF
C
C     Fourier spacing corresponding to the FINAL accepted LXY.
C
      DK = 2.0D0*PI/LXY
C
C     Number of realizations retained in the ensemble average and
C     number rejected because the T-operator equation failed.
C
      NSRF_VALID  = 0
      NSRF_FAILED = 0
C
      WRITE(6,*)
      WRITE(6,'(A,1PE16.8)')
     &   'Final accepted LXY = ',LXY
      WRITE(6,'(A,1PE16.8)')
     &   'Final Fourier spacing DK = ',DK
      WRITE(6,'(A,I8)')
     &   'Number of surface realizations NSRF = ',NSRF
      WRITE(6,'(A,F12.5,A)')
     &   'THETA0 = ',THETA0*180.0D0/PI,' deg'
      WRITE(6,'(A,F12.5,A)')
     &   'PHI0   = ',PHI0*180.0D0/PI,' deg'
      WRITE(6,'(A,1PE16.8)') 'K0X = ',K0X
      WRITE(6,'(A,1PE16.8)') 'K0Y = ',K0Y
      WRITE(6,'(A,1PE16.8)') 'K0Z = ',K0Z
C     ------------------------------------------------------------------
C                          OBSERVATION-ANGLE GRID
C     ------------------------------------------------------------------
      THETAOBS_MIN_DEG = 90.5D0
      THETAOBS_MAX_DEG = 180.0D0
      DTHETAOBS_DEG    = 1.0D0
C
      PHIOBS_MIN_DEG = 0.0D0
      PHIOBS_MAX_DEG = 358.0D0
      DPHIOBS_DEG    = 2.0D0
C
      NTHETAOBS = NINT((THETAOBS_MAX_DEG-THETAOBS_MIN_DEG)
     &           /DTHETAOBS_DEG)+1
      NPHIOBS = NINT((PHIOBS_MAX_DEG-PHIOBS_MIN_DEG)
     &         /DPHIOBS_DEG)+1
      NGRID = NTHETAOBS*NPHIOBS
      NOBS = NGRID+NCUT
      CALL BUILD_INCIDENCE_PLANE_CUT
     I   ( THETA0, NCUT,
     O     CUTANG, IBACK, ISPEC )
      CUTMEAN = 0.0D0
      CUTM2   = 0.0D0
      AMEAN   = DCMPLX(0.0D0,0.0D0)
      AM2     = 0.0D0
      ALLOCATE(THETAOBS(NOBS),PHIOBS(NOBS),COSTHETAOBS(NOBS))
      ALLOCATE(KXOBS(NOBS),KYOBS(NOBS),KZOBS(NOBS))
      IOBS = 0
      DO IPHI = 1,NPHIOBS
         PHI_DEG = PHIOBS_MIN_DEG+DBLE(IPHI-1)*DPHIOBS_DEG
         IF (IPHI .EQ. NPHIOBS) PHI_DEG = PHIOBS_MAX_DEG
         DO ITHETA = 1,NTHETAOBS
            IOBS = IOBS+1
            THETA_DEG = THETAOBS_MIN_DEG+DBLE(ITHETA-1)*DTHETAOBS_DEG
            IF (ITHETA .EQ. NTHETAOBS) THETA_DEG = THETAOBS_MAX_DEG
C
            THETAOBS(IOBS) = THETA_DEG*PI/180.0D0
            PHIOBS(IOBS)   = PHI_DEG*PI/180.0D0
            COSTHETAOBS(IOBS) = DCOS(THETAOBS(IOBS))
C
            KPERP = K1*DSIN(THETAOBS(IOBS))
            KXOBS(IOBS) = KPERP*DCOS(PHIOBS(IOBS))
            KYOBS(IOBS) = KPERP*DSIN(PHIOBS(IOBS))
            KZOBS(IOBS) = K1*COSTHETAOBS(IOBS)
         END DO
      END DO
C     ------------------------------------------------------------------
C                             ALLOCATIONS
C     ------------------------------------------------------------------
C     ------------------------------------------------------------------
C     Additional incidence-plane cut (exact specular/backscattering).
C     Keep the original rectangular angular grid in the first NGRID
C     entries.  CUTANG is signed from the downward vertical.
C     ------------------------------------------------------------------
      DO ICUT = 1,NCUT
         IOBS = NGRID+ICUT
         THETAOBS(IOBS) = PI-DABS(CUTANG(ICUT))
         PHIOBS(IOBS) = MODULO(PHI0,2.0D0*PI)
         IF (CUTANG(ICUT) .LT. 0.0D0) THEN
            PHIOBS(IOBS) = MODULO(PHI0+PI,2.0D0*PI)
         ENDIF
         COSTHETAOBS(IOBS) = DCOS(THETAOBS(IOBS))
         KPERP = K1*DSIN(DABS(CUTANG(ICUT)))
         KXOBS(IOBS) = KPERP*DCOS(PHIOBS(IOBS))
         KYOBS(IOBS) = KPERP*DSIN(PHIOBS(IOBS))
         KZOBS(IOBS) = K1*COSTHETAOBS(IOBS)
      END DO
      ALLOCATE(X(-NXY/2:NXY/2-1))
      ALLOCATE(Y(-NXY/2:NXY/2-1))
      ALLOCATE(H(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1))
      ALLOCATE(NX(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1))
      ALLOCATE(NY(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1))
      ALLOCATE(NZ(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1))
C
      ALLOCATE(T21(2,2,-NFFT/2:NFFT/2-1,-NFFT/2:NFFT/2-1))
      ALLOCATE(R21OBS(2,2,NOBS))
      ALLOCATE(ASROBS(2,2,NOBS))
      ALLOCATE(FROBS(2,NOBS))
C
      IF (COMPUTE_KIRCHHOFF) THEN
         ALLOCATE(R21OBS_KA(2,2,NOBS))
         ALLOCATE(ASROBS_KA(2,2,NOBS))
         ALLOCATE(FROBS_KA(2,NOBS))
      ENDIF
C
      IF (COMPUTE_SOLS) THEN
         ALLOCATE(R21_SOLS(2,2,NOBS))
         ALLOCATE(ASROBS_SOLS(2,2,NOBS))
         ALLOCATE(FROBS_SOLS(2,NOBS))
      ENDIF

C     --- rigorous ensemble accumulators ---
      ALLOCATE(FSUM(2,NOBS))
      ALLOCATE(IFPHI_SUM(NOBS),IFTHETA_SUM(NOBS),ITOT_SUM(NOBS))
      ALLOCATE(ITOT_OLD(NOBS))
C
      FSUM        = DCMPLX(0.0D0,0.0D0)
      IFPHI_SUM   = 0.0D0
      IFTHETA_SUM = 0.0D0
      ITOT_SUM    = 0.0D0
      ITOT_OLD    = 0.0D0
C
C     --- Kirchhoff ensemble accumulators ---
      IF (COMPUTE_KIRCHHOFF) THEN
         ALLOCATE(FSUM_KA(2,NOBS))
         ALLOCATE(IFPHI_SUM_KA(NOBS))
         ALLOCATE(IFTHETA_SUM_KA(NOBS))
         ALLOCATE(ITOT_SUM_KA(NOBS))
         ALLOCATE(ITOT_OLD_KA(NOBS))

         FSUM_KA        = DCMPLX(0.0D0,0.0D0)
         IFPHI_SUM_KA   = 0.0D0
         IFTHETA_SUM_KA = 0.0D0
         ITOT_SUM_KA    = 0.0D0
         ITOT_OLD_KA    = 0.0D0
      ENDIF
C
C     --- SOLS ensemble accumulators ---
      IF (COMPUTE_SOLS) THEN
         ALLOCATE(FSUM_SOLS(2,NOBS))
         ALLOCATE(IFPHI_SUM_SOLS(NOBS))
         ALLOCATE(IFTHETA_SUM_SOLS(NOBS))
         ALLOCATE(ITOT_SUM_SOLS(NOBS))
         ALLOCATE(ITOT_OLD_SOLS(NOBS))

         FSUM_SOLS        = DCMPLX(0.0D0,0.0D0)
         IFPHI_SUM_SOLS   = 0.0D0
         IFTHETA_SUM_SOLS = 0.0D0
         ITOT_SUM_SOLS    = 0.0D0
         ITOT_OLD_SOLS    = 0.0D0
      ENDIF
c
c     --- Energy conservation ---
      TOL_MREF    = 1.0D-12
      CHECK_ENERGY = DABS(DIMAG(MREF)) .LE. TOL_MREF
      ERR1_SUM = 0.0D0
      ERR2_SUM = 0.0D0
      ERR1_MAX = 0.0D0
      ERR2_MAX = 0.0D0
      IF (CHECK_ENERGY) THEN
         WRITE(6,'(A)')
     &      'Energy conservation check: ENABLED'
      ELSE
         WRITE(6,'(A)')
     &      'Energy conservation check: DISABLED'
         WRITE(6,'(A)')
     &      'Reason: lower medium is absorbing.'
      ENDIF
C     ------------------------------------------------------------------
C     Initialize convergence test over surface realizations.
C     ------------------------------------------------------------------
      NSRF_LASTCHK = 0
      NCONVCHK     = 0
      CONV_RIG     = 1.0D100
      CONV_KA      = 1.0D100
      CONV_SOLS   = 1.0D100
      ENSEMBLE_CONVERGED = .FALSE.
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     &   'Surface convergence step NSRFSTP = ',NSRFSTP
      WRITE(6,'(A,1PE16.8)')
     &   'Surface convergence RTOL_SRF     = ',RTOL_SRF
      WRITE(6,*)
C     ------------------------------------------------------------------
C                      LOOP OVER SURFACE REALIZATIONS
C     ------------------------------------------------------------------
      DO ISRF = 1,NSRF
C
C        Use a different deterministic seed for every realization.
C
         ISEED = ISEED0+104729*(ISRF-1)
C
         WRITE(6,*)
         WRITE(6,'(A,I8,A,I8)')
     &      'SURFACE REALIZATION ',ISRF,' OF ',NSRF
C        ---------------------------------------------------------------
C        Generate Gaussian rough surface using the FINAL accepted LXY.
C        ---------------------------------------------------------------
         CALL GENERATE_GAUSSIAN_SURFACE
     I      ( NXY, LXY, SIGMAH, CORRL, ISEED,
     O        X, Y, H, NX, NY, NZ )
         IF (CHECK_SURFACE .AND. ISRF .EQ. 1) THEN
            CALL TEST_GAUSSIAN_SURFACE()
         ENDIF
C
C        Write surface data only for the first realization.
C
         IF (ISRF .EQ. 1) THEN
            HEIGHT_FILENAME = 'Results/SurfaceHeight.dat'
            NORMAL_FILENAME = 'Results/SurfaceNormals.dat'
            NORMAL_STEP = 4
            CALL WRITE_SURFACE_HEIGHT_NORMALS
     I         ( NXY, X, Y, H, NX, NY, NZ, NORMAL_STEP,
     I           HEIGHT_FILENAME, NORMAL_FILENAME,
     O           INFO )
            IF (INFO .NE. 0) THEN
               WRITE(6,'(A,I6)')
     &            'WRITE_SURFACE_HEIGHT_NORMALS failed, INFO = ',INFO
               STOP
            ENDIF
            CALL RUN_OPERATOR_PLOT('SurfaceHeightNormalsPlot.plt',
     &                             ' ')
         ENDIF
C
C        Optional flat-surface diagnostic.
C
         IF (FLAT_SURFACE) THEN
            DO IX = -NXY/2,NXY/2-1
               DO IY = -NXY/2,NXY/2-1
                  H(IX,IY)  = 0.0D0
                  NX(IX,IY) = 0.0D0
                  NY(IX,IY) = 0.0D0
                  NZ(IX,IY) = -1.0D0
               END DO
            END DO
         ENDIF
C        ---------------------------------------------------------------
C        Rigorous transition operator.
C        ---------------------------------------------------------------
         CALL SOLVE_SHIFTED_SURFACE_MODES
     I      ( 1, ITERATIVE_SOLVER, NXY, NFFT, LXY, K1, MREF,
     I        K0X, K0Y, X, Y, H, NX, NY, NZ,
     I        MAXIT, MRESTART, RTOL,
     O        T21, RCOND_EST, RESMAX, INFO )
         IF (INFO .NE. 0) THEN
            NSRF_FAILED = NSRF_FAILED+1
            WRITE(6,'(/,A,I6,A,I8)')
     &         'T-operator solution failed, INFO = ',INFO,
     &         ', realization = ',ISRF
            WRITE(6,'(A)')
     &         'This surface realization is excluded from the'
            WRITE(6,'(A)')
     &         'ensemble averages. Continuing with the next one.'
            CYCLE
         ENDIF
C        ---------------------------------------------------------------
C        Energy-conservation check for this realization.
C        ---------------------------------------------------------------
         IF (CHECK_ENERGY) THEN
           CALL CHECK_ENERGY_CONSERVATION_SHIFTED
     I        ( NXY, NFFT, LXY, K1, MREF,
     I          K0X, K0Y,
     I          X, Y, H, NX, NY, NZ,
     I          T21,
     O          REF1, TRA1, ERR1,
     O          REF2, TRA2, ERR2,
     O          INFO )
           IF (INFO .NE. 0) THEN
             WRITE(6,'(A,I6,A,I8)')
     &         'Energy check failed, INFO = ',INFO,
     &         ', realization = ',ISRF
             STOP
           ENDIF
C
           ERR1_SUM = ERR1_SUM+ERR1
           ERR2_SUM = ERR2_SUM+ERR2
C
           ERR1_MAX = DMAX1(ERR1_MAX,ERR1)
           ERR2_MAX = DMAX1(ERR2_MAX,ERR2)
         ENDIF
C
C        The T-operator equation has been solved successfully.
C        All quantities for this realization are retained in the
C        ensemble averages.
C
         NSRF_VALID = NSRF_VALID+1
C        ---------------------------------------------------------------
C        Kirchhoff approximation.
C        ---------------------------------------------------------------
         IF (COMPUTE_KIRCHHOFF) THEN
            CALL KIRCHHOFF_REFLECTION_OPERATOR
     I         ( NXY, X, Y, H, NX, NY, NZ,
     I           WAVELENGTH, MREF,
     I           THETA0, PHI0,
     I           NOBS, THETAOBS, PHIOBS,
     O           R21OBS_KA, INFO )
            IF (INFO .NE. 0) THEN
               WRITE(6,'(A,I6,A,I8)')
     &            'Kirchhoff R-operator failed, INFO = ',INFO,
     &            ', realization = ',ISRF
               STOP
            ENDIF
C
            CALL COMPUTE_FAR_FIELD_AT_ANGLES_ONE
     I         ( K1, NOBS,
     I           THETAOBS, PHIOBS, COSTHETAOBS,
     I           R21OBS_KA, ALPHAPOL, E0AMP,
     O           ASROBS_KA, FROBS_KA, INFO )
            IF (INFO .NE. 0) STOP 'Kirchhoff far field failed.'
C
            DO IOBS = 1,NOBS
               FSUM_KA(1,IOBS) = FSUM_KA(1,IOBS) + FROBS_KA(1,IOBS)
               FSUM_KA(2,IOBS) = FSUM_KA(2,IOBS) + FROBS_KA(2,IOBS)

               IFPHI_SUM_KA(IOBS) = IFPHI_SUM_KA(IOBS)
     &                            + CDABS(FROBS_KA(1,IOBS))**2
               IFTHETA_SUM_KA(IOBS) = IFTHETA_SUM_KA(IOBS)
     &                              + CDABS(FROBS_KA(2,IOBS))**2
               ITOT_SUM_KA(IOBS) = ITOT_SUM_KA(IOBS)
     &                           + CDABS(FROBS_KA(1,IOBS))**2
     &                           + CDABS(FROBS_KA(2,IOBS))**2
            END DO
         ENDIF
C        ---------------------------------------------------------------
C        Second-order local-slope approximation.
C        ---------------------------------------------------------------
         IF (COMPUTE_SOLS) THEN
            CALL SECOND_ORDER_SLOPE_REFLECTION_OPERATOR
     I         ( NXY, X, Y, H, NX, NY, NZ,
     I           WAVELENGTH, MREF,
     I           THETA0, PHI0,
     I           NOBS, THETAOBS, PHIOBS,
     O           R21_SOLS, INFO )
            IF (INFO .NE. 0) THEN
               WRITE(6,'(A,I6,A,I8)')
     &            'SOLS R-operator failed, INFO = ',INFO,
     &            ', realization = ',ISRF
               STOP
            ENDIF
C
            CALL COMPUTE_FAR_FIELD_AT_ANGLES_ONE
     I         ( K1, NOBS,
     I           THETAOBS, PHIOBS, COSTHETAOBS,
     I           R21_SOLS, ALPHAPOL, E0AMP,
     O           ASROBS_SOLS, FROBS_SOLS, INFO )
            IF (INFO .NE. 0) STOP 'SOLS far field failed.'

            DO IOBS = 1,NOBS
               FSUM_SOLS(1,IOBS) = FSUM_SOLS(1,IOBS)
     &                           + FROBS_SOLS(1,IOBS)
               FSUM_SOLS(2,IOBS) = FSUM_SOLS(2,IOBS)
     &                           + FROBS_SOLS(2,IOBS)

               IFPHI_SUM_SOLS(IOBS) = IFPHI_SUM_SOLS(IOBS)
     &                              + CDABS(FROBS_SOLS(1,IOBS))**2
               IFTHETA_SUM_SOLS(IOBS) = IFTHETA_SUM_SOLS(IOBS)
     &                                + CDABS(FROBS_SOLS(2,IOBS))**2
               ITOT_SUM_SOLS(IOBS) = ITOT_SUM_SOLS(IOBS)
     &                             + CDABS(FROBS_SOLS(1,IOBS))**2
     &                             + CDABS(FROBS_SOLS(2,IOBS))**2
            END DO
         ENDIF
C        ---------------------------------------------------------------
C        Rigorous reflection operator and far field.
C        ---------------------------------------------------------------
         CALL COMPUTE_REFLECTION_OPERATOR_AT_ANGLES_FAST_SHIFTED
     I      ( NXY, NFFT, LXY, K1, MREF,
     I        K0X, K0Y,
     I        X, Y, H, NX, NY, NZ,
     I        NOBS, KXOBS, KYOBS, KZOBS,
     I        T21,
     O        R21OBS, INFO )
         IF (INFO .NE. 0) THEN
            WRITE(6,'(A,I6,A,I8)')
     &         'Rigorous R-operator failed, INFO = ',INFO,
     &         ', realization = ',ISRF
            STOP
         ENDIF
C
C        Align the fixed polar basis used by the spectral solver
C        with the requested azimuthal polarization basis.
         CALL ALIGN_FAR_FIELD_POLAR_BASIS
     I      ( K1, NOBS, K0X, K0Y, PHI0,
     I        KXOBS, KYOBS, PHIOBS,
     I        R21OBS )
C
         CALL COMPUTE_FAR_FIELD_AT_ANGLES_ONE
     I      ( K1, NOBS,
     I        THETAOBS, PHIOBS, COSTHETAOBS,
     I        R21OBS, ALPHAPOL, E0AMP,
     O        ASROBS, FROBS, INFO )
         IF (INFO .NE. 0) STOP 'Rigorous far field failed.'
C
C        Accumulate rigorous ensemble quantities.
C
         DO IOBS = 1,NOBS
            FSUM(1,IOBS) = FSUM(1,IOBS)+FROBS(1,IOBS)
            FSUM(2,IOBS) = FSUM(2,IOBS)+FROBS(2,IOBS)

            IFPHI_SUM(IOBS) = IFPHI_SUM(IOBS)
     &                      + CDABS(FROBS(1,IOBS))**2
            IFTHETA_SUM(IOBS) = IFTHETA_SUM(IOBS)
     &                        + CDABS(FROBS(2,IOBS))**2
            ITOT_SUM(IOBS) = ITOT_SUM(IOBS)
     &                     + CDABS(FROBS(1,IOBS))**2
     &                     + CDABS(FROBS(2,IOBS))**2
         END DO
C        Accumulate pointwise intensity moments on the angular cut.
         DO ICUT = 1,NCUT
            IOBS = NGRID+ICUT
            CALL UPDATE_INCIDENCE_CUT_MOMENTS
     I         ( NSRF_VALID, FROBS(1,IOBS),
     I           CUTMEAN(1,ICUT), CUTM2(1,ICUT) )
            CALL UPDATE_POLARIZED_CUT_MOMENTS
     I         ( NSRF_VALID, ASROBS(1,1,IOBS),
     I           FROBS(1,IOBS),
     I           AMEAN(1,1,ICUT), AM2(1,1,ICUT) )
            IF (COMPUTE_KIRCHHOFF) THEN
               CALL UPDATE_INCIDENCE_CUT_MOMENTS
     I            ( NSRF_VALID, FROBS_KA(1,IOBS),
     I              CUTMEAN(2,ICUT), CUTM2(2,ICUT) )
               CALL UPDATE_POLARIZED_CUT_MOMENTS
     I         ( NSRF_VALID, ASROBS_KA(1,1,IOBS),
     I           FROBS_KA(1,IOBS),
     I           AMEAN(1,2,ICUT), AM2(1,2,ICUT) )
            ENDIF
            IF (COMPUTE_SOLS) THEN
               CALL UPDATE_INCIDENCE_CUT_MOMENTS
     I            ( NSRF_VALID, FROBS_SOLS(1,IOBS),
     I              CUTMEAN(3,ICUT), CUTM2(3,ICUT) )
               CALL UPDATE_POLARIZED_CUT_MOMENTS
     I         ( NSRF_VALID, ASROBS_SOLS(1,1,IOBS),
     I           FROBS_SOLS(1,IOBS),
     I           AMEAN(1,3,ICUT), AM2(1,3,ICUT) )
            ENDIF
         END DO
         WRITE(6,'(A,I8,A,1PE14.6)')
     &      'Completed realization ',ISRF,
     &      ', T-operator residual = ',RESMAX
C        ---------------------------------------------------------------
C        Convergence test over ACCEPTED surface realizations.
C        ---------------------------------------------------------------
         IF (MOD(NSRF_VALID,NSRFSTP) .EQ. 0 .AND.
     &       NSRF_VALID .GT. NSRF_LASTCHK) THEN
            NCONVCHK = NCONVCHK+1
C
C           Rigorous ensemble-averaged total intensity.
C
            NUMCONV = 0.0D0
            DENCONV = 0.0D0
            DO IOBS = 1,NGRID
               CURAVG = ITOT_SUM(IOBS)/DBLE(NSRF_VALID)
               IF (NCONVCHK .GT. 1) THEN
                  OLDAVG = ITOT_OLD(IOBS)
                  NUMCONV = NUMCONV+(CURAVG-OLDAVG)**2
                  DENCONV = DENCONV+CURAVG**2
               ENDIF
               ITOT_OLD(IOBS) = CURAVG
            END DO
            IF (NCONVCHK .GT. 1) THEN
               IF (DENCONV .GT. 0.0D0) THEN
                  CONV_RIG = DSQRT(NUMCONV/DENCONV)
               ELSE
                  CONV_RIG = DSQRT(NUMCONV)
               ENDIF
            ELSE
               CONV_RIG = 1.0D100
            ENDIF
C
C           Kirchhoff ensemble, if enabled.
C
            IF (COMPUTE_KIRCHHOFF) THEN
               NUMCONV = 0.0D0
               DENCONV = 0.0D0
               DO IOBS = 1,NGRID
                  CURAVG = ITOT_SUM_KA(IOBS)/DBLE(NSRF_VALID)
                  IF (NCONVCHK .GT. 1) THEN
                     OLDAVG = ITOT_OLD_KA(IOBS)
                     NUMCONV = NUMCONV+(CURAVG-OLDAVG)**2
                     DENCONV = DENCONV+CURAVG**2
                  ENDIF
                  ITOT_OLD_KA(IOBS) = CURAVG
               END DO
               IF (NCONVCHK .GT. 1) THEN
                  IF (DENCONV .GT. 0.0D0) THEN
                     CONV_KA = DSQRT(NUMCONV/DENCONV)
                  ELSE
                     CONV_KA = DSQRT(NUMCONV)
                  ENDIF
               ELSE
                  CONV_KA = 1.0D100
               ENDIF
            ENDIF
C
C           SOLS ensemble, if enabled.
C
            IF (COMPUTE_SOLS) THEN
               NUMCONV = 0.0D0
               DENCONV = 0.0D0
               DO IOBS = 1,NGRID
                  CURAVG = ITOT_SUM_SOLS(IOBS)/DBLE(NSRF_VALID)
                  IF (NCONVCHK .GT. 1) THEN
                     OLDAVG = ITOT_OLD_SOLS(IOBS)
                     NUMCONV = NUMCONV+(CURAVG-OLDAVG)**2
                     DENCONV = DENCONV+CURAVG**2
                  ENDIF
                  ITOT_OLD_SOLS(IOBS) = CURAVG
               END DO
               IF (NCONVCHK .GT. 1) THEN
                  IF (DENCONV .GT. 0.0D0) THEN
                     CONV_SOLS = DSQRT(NUMCONV/DENCONV)
                  ELSE
                     CONV_SOLS = DSQRT(NUMCONV)
                  ENDIF
               ELSE
                  CONV_SOLS = 1.0D100
               ENDIF
            ENDIF
C
            WRITE(6,*)
            WRITE(6,'(A)')'SURFACE-REALIZATION CONVERGENCE CHECK'
            WRITE(6,'(A,I8)')'Accepted realizations = ',NSRF_VALID
            IF (NCONVCHK .EQ. 1) THEN
               WRITE(6,'(A)')
     &            'First checkpoint stored; no comparison yet.'
            ELSE
               WRITE(6,'(A,1PE16.8)')
     &            'Rigorous relative L2 change  = ',CONV_RIG
               IF (COMPUTE_KIRCHHOFF) THEN
                  WRITE(6,'(A,1PE16.8)')
     &               'Kirchhoff relative L2 change = ',CONV_KA
               ENDIF
               IF (COMPUTE_SOLS) THEN
                  WRITE(6,'(A,1PE16.8)')
     &               'SOLS relative L2 change     = ',CONV_SOLS
               ENDIF
               WRITE(6,'(A,1PE16.8)')
     &            'Required tolerance RTOL_SRF   = ',RTOL_SRF
            ENDIF
C
            CONVERGED_RIG = NCONVCHK .GT. 1 .AND.
     &                      CONV_RIG .LE. RTOL_SRF
            CONVERGED_KA = .TRUE.
            IF (COMPUTE_KIRCHHOFF) THEN
               CONVERGED_KA = NCONVCHK .GT. 1 .AND.
     &                        CONV_KA .LE. RTOL_SRF
            ENDIF
            CONVERGED_SOLS = .TRUE.
            IF (COMPUTE_SOLS) THEN
               CONVERGED_SOLS = NCONVCHK .GT. 1 .AND.
     &                          CONV_SOLS .LE. RTOL_SRF
            ENDIF
C
            ENSEMBLE_CONVERGED = CONVERGED_RIG .AND.
     &                           CONVERGED_KA .AND.
     &                           CONVERGED_SOLS
C           The global norm may be insensitive to weak backscattering.
C           Require a pointwise standard-error test for the rigorous
C           intensity at the exact backscattering direction as well.
            BACKERR = 1.0D100
            IF (NSRF_VALID .GT. 1 .AND.
     &          CUTMEAN(1,IBACK) .GT. 0.0D0) THEN
               CUTSE = DSQRT(DMAX1(0.0D0,CUTM2(1,IBACK))
     &                 /DBLE(NSRF_VALID-1)/DBLE(NSRF_VALID))
               BACKERR = CUTSE/CUTMEAN(1,IBACK)
            ENDIF
            WRITE(6,'(A,1PE16.8)')
     &         'Backscattering relative standard error = ',BACKERR
            ENSEMBLE_CONVERGED = ENSEMBLE_CONVERGED .AND.
     &         NSRF_VALID .GE. 10 .AND. BACKERR .LE. RTOL_SRF
            NSRF_LASTCHK = NSRF_VALID
C
            IF (ENSEMBLE_CONVERGED) THEN
               WRITE(6,'(A)')
     &            'Surface-realization ensemble has converged.'
               WRITE(6,'(A,I8)')
     &            'Stopping after accepted realizations = ',NSRF_VALID
               WRITE(6,*)
               EXIT
            ELSE IF (NCONVCHK .GT. 1) THEN
               WRITE(6,'(A)')
     &            'Surface-realization ensemble not yet converged.'
               WRITE(6,*)
            ENDIF
         ENDIF
c
      END DO !end surface realizations
C     ------------------------------------------------------------------
C                      END LOOP OVER SURFACE REALIZATIONS
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     &   'Requested surface realizations = ',NSRF
      WRITE(6,'(A,I8)')
     &   'Accepted surface realizations  = ',NSRF_VALID
      WRITE(6,'(A,I8)')
     &   'Rejected surface realizations  = ',NSRF_FAILED
C
      IF (NSRF_VALID .LE. 0) THEN
         WRITE(6,'(/,A)')
     &      'ERROR: NO VALID SURFACE REALIZATIONS REMAIN.'
         WRITE(6,'(A)')
     &      '       ALL T-OPERATOR SOLUTIONS FAILED.'
         WRITE(6,'(A)')
     &      '       ENSEMBLE AVERAGES CANNOT BE COMPUTED.'
         STOP
      ENDIF
C     ------------------------------------------------------------------
C     Energy-conservation statistics.
C     ------------------------------------------------------------------
      IF (CHECK_ENERGY) THEN
         WRITE(6,*)
         WRITE(6,'(A)')
     &      'ENERGY-CONSERVATION STATISTICS'
         WRITE(6,'(A)')
     &      '-----------------------------------------------'
         WRITE(6,'(A,1PE16.8)')
     &      'Mean error, polarization 1 = ',
     &      ERR1_SUM/DBLE(NSRF_VALID)
         WRITE(6,'(A,1PE16.8)')
     &      'Maximum error, polarization 1 = ',ERR1_MAX
         WRITE(6,'(A,1PE16.8)')
     &      'Mean error, polarization 2 = ',
     &      ERR2_SUM/DBLE(NSRF_VALID)
         WRITE(6,'(A,1PE16.8)')
     &      'Maximum error, polarization 2 = ',ERR2_MAX
         WRITE(6,'(A)')
     &      '-----------------------------------------------'
         WRITE(6,*)
      ENDIF
C     ------------------------------------------------------------------
C                      WRITE ENSEMBLE AVERAGES
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'WRITE ENSEMBLE-AVERAGED FAR-FIELD QUANTITIES'
C
C     --- rigorous ---
      CALL WRITE_POLARIZED_INCIDENCE_CUT
     I   ( 'T', NCUT, NSRF_VALID, CUTANG, PHI0,
     I     THETA0, LXY, AMEAN, AM2,
     I     COMPUTE_KIRCHHOFF, COMPUTE_SOLS,
     O     INFO )
      IF (INFO .NE. 0) STOP 'Writing polarized cut failed.'
C
      CALL WRITE_INCIDENCE_PLANE_CUT
     I   ( 'T', NCUT, NSRF_VALID, CUTANG, PHI0,
     I     IBACK, ISPEC, CUTMEAN, CUTM2,
     I     COMPUTE_KIRCHHOFF, COMPUTE_SOLS,
     O     INFO )
      IF (INFO .NE. 0) STOP 'Writing incidence-plane cut failed.'
C
      FILENAME = 'Results/FarFieldObservationGrid.dat'
      CALL WRITE_ENSEMBLE_AVERAGED_FAR_FIELD
     I   ( NTHETAOBS, NPHIOBS, NGRID, NSRF_VALID,
     I     THETAOBS, PHIOBS,
     I     IFPHI_SUM, IFTHETA_SUM, ITOT_SUM,
     I     FILENAME,
     O     INFO )
      IF (INFO .NE. 0) STOP 'Writing rigorous average failed.'

      CALL RUN_OPERATOR_PLOT(
     &      'FarFieldObservationGridPlot.plt',' ')
C
C     --- Kirchhoff ---
      IF (COMPUTE_KIRCHHOFF) THEN
         FILENAME = 'Results/FarFieldObservationGridKirchhoff.dat'
         CALL WRITE_ENSEMBLE_AVERAGED_FAR_FIELD
     I      ( NTHETAOBS, NPHIOBS, NGRID, NSRF_VALID,
     I        THETAOBS, PHIOBS,
     I        IFPHI_SUM_KA, IFTHETA_SUM_KA, ITOT_SUM_KA,
     I        FILENAME,
     O        INFO )
         IF (INFO .NE. 0) STOP 'Writing Kirchhoff average failed.'

         CALL RUN_OPERATOR_PLOT(
     &      'FarFieldObservationGridKirchhoffPlot.plt',' ')
      ENDIF

C     --- SOLS ---
      IF (COMPUTE_SOLS) THEN
         FILENAME = 'Results/FarFieldObservationGridSOLS.dat'
         CALL WRITE_ENSEMBLE_AVERAGED_FAR_FIELD
     I      ( NTHETAOBS, NPHIOBS, NGRID, NSRF_VALID,
     I        THETAOBS, PHIOBS,
     I        IFPHI_SUM_SOLS, IFTHETA_SUM_SOLS, ITOT_SUM_SOLS,
     I        FILENAME,
     O        INFO )
         IF (INFO .NE. 0) STOP 'Writing SOLS average failed.'

         CALL RUN_OPERATOR_PLOT(
     &      'FarFieldObservationGridSOLSPlot.plt',' ')
      ENDIF
C     ------------------------------------------------------------------
C     MAXIMA OF ENSEMBLE-AVERAGED INTENSITY
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'MAXIMA OF ENSEMBLE-AVERAGED TOTAL FAR-FIELD INTENSITY'
      WRITE(6,'(A)')
     &   '-----------------------------------------------------'
C
C     --- rigorous solution ---
      IOBS_MAX = 1
      DO IOBS = 2,NOBS
         IF (ITOT_SUM(IOBS) .GT. ITOT_SUM(IOBS_MAX)) THEN
            IOBS_MAX = IOBS
         ENDIF
      END DO
C
      ITOT_MAX = ITOT_SUM(IOBS_MAX)/DBLE(NSRF_VALID)
      THETA_MAX_DEG = THETAOBS(IOBS_MAX)*180.0D0/PI
      PHI_MAX_DEG   = PHIOBS(IOBS_MAX)*180.0D0/PI
C
      WRITE(6,*)
      WRITE(6,'(A)') 'RIGOROUS METHOD'
      WRITE(6,'(A,1PE16.8)')
     &   'Maximum <|F_phi|^2+|F_theta|^2> = ',ITOT_MAX
      WRITE(6,'(A,F12.5,A)')
     &   'Position: THETA = ',THETA_MAX_DEG,' deg'
      WRITE(6,'(A,F12.5,A)')
     &   '          PHI   = ',PHI_MAX_DEG,' deg'
      WRITE(6,'(A,I8)')
     &   'Observation index IOBS = ',IOBS_MAX
C
C     --- Kirchhoff approximation ---
      IF (COMPUTE_KIRCHHOFF) THEN
         IOBS_MAX_KA = 1
         DO IOBS = 2,NOBS
            IF (ITOT_SUM_KA(IOBS) .GT.
     &          ITOT_SUM_KA(IOBS_MAX_KA)) THEN
               IOBS_MAX_KA = IOBS
            ENDIF
         END DO
C
         ITOT_MAX_KA = ITOT_SUM_KA(IOBS_MAX_KA)/DBLE(NSRF_VALID)
         THETA_MAX_DEG = THETAOBS(IOBS_MAX_KA)*180.0D0/PI
         PHI_MAX_DEG   = PHIOBS(IOBS_MAX_KA)*180.0D0/PI
C
         WRITE(6,*)
         WRITE(6,'(A)') 'KIRCHHOFF APPROXIMATION'
         WRITE(6,'(A,1PE16.8)')
     &      'Maximum <|F_phi|^2+|F_theta|^2> = ',ITOT_MAX_KA
         WRITE(6,'(A,F12.5,A)')
     &      'Position: THETA = ',THETA_MAX_DEG,' deg'
         WRITE(6,'(A,F12.5,A)')
     &      '          PHI   = ',PHI_MAX_DEG,' deg'
         WRITE(6,'(A,I8)')
     &      'Observation index IOBS = ',IOBS_MAX_KA
      ENDIF
C
C     --- second-order slope approximation ---
      IF (COMPUTE_SOLS) THEN
         IOBS_MAX_SOLS = 1
         DO IOBS = 2,NOBS
            IF (ITOT_SUM_SOLS(IOBS) .GT.
     &          ITOT_SUM_SOLS(IOBS_MAX_SOLS)) THEN
               IOBS_MAX_SOLS = IOBS
            ENDIF
         END DO
C
         ITOT_MAX_SOLS = ITOT_SUM_SOLS(IOBS_MAX_SOLS)/DBLE(NSRF_VALID)
         THETA_MAX_DEG = THETAOBS(IOBS_MAX_SOLS)*180.0D0/PI
         PHI_MAX_DEG   = PHIOBS(IOBS_MAX_SOLS)*180.0D0/PI
C
         WRITE(6,*)
         WRITE(6,'(A)') 'SECOND-ORDER SLOPE APPROXIMATION'
         WRITE(6,'(A,1PE16.8)')
     &      'Maximum <|F_phi|^2+|F_theta|^2> = ',
     &      ITOT_MAX_SOLS
         WRITE(6,'(A,F12.5,A)')
     &      'Position: THETA = ',THETA_MAX_DEG,' deg'
         WRITE(6,'(A,F12.5,A)')
     &      '          PHI   = ',PHI_MAX_DEG,' deg'
         WRITE(6,'(A,I8)')
     &      'Observation index IOBS = ',IOBS_MAX_SOLS
      ENDIF
C
      WRITE(6,*)
C     ------------------------------------------------------------------
C                              DEALLOCATION
C     ------------------------------------------------------------------
      IF (ALLOCATED(ITOT_OLD_SOLS))    DEALLOCATE(ITOT_OLD_SOLS)
      IF (ALLOCATED(FSUM_SOLS))        DEALLOCATE(FSUM_SOLS)
      IF (ALLOCATED(IFPHI_SUM_SOLS))   DEALLOCATE(IFPHI_SUM_SOLS)
      IF (ALLOCATED(IFTHETA_SUM_SOLS)) DEALLOCATE(IFTHETA_SUM_SOLS)
      IF (ALLOCATED(ITOT_SUM_SOLS))    DEALLOCATE(ITOT_SUM_SOLS)

      IF (ALLOCATED(ITOT_OLD_KA))    DEALLOCATE(ITOT_OLD_KA)
      IF (ALLOCATED(FSUM_KA))        DEALLOCATE(FSUM_KA)
      IF (ALLOCATED(IFPHI_SUM_KA))   DEALLOCATE(IFPHI_SUM_KA)
      IF (ALLOCATED(IFTHETA_SUM_KA)) DEALLOCATE(IFTHETA_SUM_KA)
      IF (ALLOCATED(ITOT_SUM_KA))    DEALLOCATE(ITOT_SUM_KA)

      IF (ALLOCATED(ITOT_OLD))    DEALLOCATE(ITOT_OLD)
      IF (ALLOCATED(FSUM))        DEALLOCATE(FSUM)
      IF (ALLOCATED(IFPHI_SUM))   DEALLOCATE(IFPHI_SUM)
      IF (ALLOCATED(IFTHETA_SUM)) DEALLOCATE(IFTHETA_SUM)
      IF (ALLOCATED(ITOT_SUM))    DEALLOCATE(ITOT_SUM)

      IF (ALLOCATED(FROBS_SOLS))  DEALLOCATE(FROBS_SOLS)
      IF (ALLOCATED(ASROBS_SOLS)) DEALLOCATE(ASROBS_SOLS)
      IF (ALLOCATED(R21_SOLS))    DEALLOCATE(R21_SOLS)

      IF (ALLOCATED(FROBS_KA))     DEALLOCATE(FROBS_KA)
      IF (ALLOCATED(ASROBS_KA))    DEALLOCATE(ASROBS_KA)
      IF (ALLOCATED(R21OBS_KA))    DEALLOCATE(R21OBS_KA)

      IF (ALLOCATED(FROBS))        DEALLOCATE(FROBS)
      IF (ALLOCATED(ASROBS))       DEALLOCATE(ASROBS)
      IF (ALLOCATED(R21OBS))       DEALLOCATE(R21OBS)

      IF (ALLOCATED(T21)) DEALLOCATE(T21)

      IF (ALLOCATED(KZOBS))       DEALLOCATE(KZOBS)
      IF (ALLOCATED(KYOBS))       DEALLOCATE(KYOBS)
      IF (ALLOCATED(KXOBS))       DEALLOCATE(KXOBS)
      IF (ALLOCATED(COSTHETAOBS)) DEALLOCATE(COSTHETAOBS)
      IF (ALLOCATED(PHIOBS))      DEALLOCATE(PHIOBS)
      IF (ALLOCATED(THETAOBS))    DEALLOCATE(THETAOBS)

      IF (ALLOCATED(NZ)) DEALLOCATE(NZ)
      IF (ALLOCATED(NY)) DEALLOCATE(NY)
      IF (ALLOCATED(NX)) DEALLOCATE(NX)
      IF (ALLOCATED(H))  DEALLOCATE(H)
      IF (ALLOCATED(Y))  DEALLOCATE(Y)
      IF (ALLOCATED(X))  DEALLOCATE(X)

      WRITE(6,*)
      WRITE(6,'(A,I8,A)')
     &   'Ensemble averages computed from ',NSRF_VALID,
     &   ' valid surface realizations.'
      WRITE(6,'(A,I8,A,I8)')
     &   'Rejected realizations = ',NSRF_FAILED,
     &   ' out of requested NSRF = ',NSRF
      WRITE(6,*)

      RETURN
      END
C     ******************************************************************
      SUBROUTINE SOLVE_SHIFTED_SURFACE_MODES
     I    ( METHOD, ITERATIVE, NXY, NF, LXY, K1, MREF, KX, KY,
     I      X, Y, H, NX, NY, NZ, MAXIT, MRESTART, RTOL,
     O      MODES, RCOND, RESID, INFO )
C     Common solve for production and the fixed-realization grid test.
      IMPLICIT NONE
      INTEGER METHOD,NXY,NF,MAXIT,MRESTART,INFO,ISTAT,LO,HI
      LOGICAL ITERATIVE
      REAL*8 LXY,K1,KX,KY,X(NXY),Y(NXY),H(NXY,NXY),NX(NXY,NXY),
     &       NY(NXY,NXY),NZ(NXY,NXY),RTOL,RCOND,RESID
      COMPLEX*16 MREF,MODES(2,2,-NF/2:NF/2-1,-NF/2:NF/2-1)
      COMPLEX*16, ALLOCATABLE :: Q(:,:,:,:,:,:), RHS(:,:,:,:)
      IF (ITERATIVE) THEN
        IF (METHOD .EQ. 1) THEN
          CALL SOLVE_TRANSITION_OPERATOR_ONE_GMRES_MFREE_SHIFTED
     I      ( NXY,NF,LXY,K1,MREF,KX,KY,X,Y,H,NX,NY,NZ,
     I        MAXIT,MRESTART,RTOL,
     O        MODES,RCOND,RESID,INFO )
        ELSE
          CALL SOLVE_REFLECTION_OPERATOR_ONE_GMRES_MFREE_SHIFTED
     I      ( NXY,NF,LXY,K1,MREF,KX,KY,X,Y,H,NX,NY,NZ,
     I        MAXIT,MRESTART,RTOL,
     O        MODES,RCOND,RESID,INFO )
        ENDIF
        RETURN
      ENDIF
      LO = -NF/2
      HI = NF/2-1
      ALLOCATE(Q(2,2,LO:HI,LO:HI,LO:HI,LO:HI),STAT=ISTAT)
      IF (ISTAT .NE. 0) STOP 'Allocation of shifted Q failed.'
      IF (METHOD .EQ. 1) THEN
        CALL COMPUTE_QPP_MATRIX_FAST_SHIFTED
     I    ( NXY,NF,LXY,K1,MREF,KX,KY,X,Y,H,NX,NY,NZ,
     O      Q,ISTAT )
        IF (ISTAT .NE. 0) STOP 'Shifted Q++ assembly failed.'
        CALL SOLVE_TRANSITION_OPERATOR_ONE_OPENMP_SHIFTED1
     I    ( NF,LXY,Q,
     O      MODES,RCOND,RESID,INFO )
      ELSE
        ALLOCATE(RHS(2,2,LO:HI,LO:HI),STAT=ISTAT)
        IF (ISTAT .NE. 0) STOP 'Allocation of shifted RHS failed.'
        CALL COMPUTE_Q_REFLECTION_MATRIX_FAST_SHIFTED
     I    ( NXY,NF,LXY,K1,MREF,KX,KY,X,Y,H,NX,NY,NZ,
     O      Q,ISTAT )
        IF (ISTAT .NE. 0) STOP 'Shifted reflection Q assembly failed.'
        CALL COMPUTE_P_RHS_FAST_SHIFTED
     I    ( NXY,NF,LXY,K1,MREF,KX,KY,X,Y,H,NX,NY,NZ,
     O      RHS,ISTAT )
        IF (ISTAT .NE. 0) STOP 'Shifted reflection RHS failed.'
        CALL SOLVE_REFLECTION_OPERATOR_ONE_OPENMP_SHIFTED
     I    ( NF,LXY,Q,RHS,.FALSE.,.TRUE.,
     O      MODES,RCOND,RESID,INFO )
      ENDIF
      END
C     ******************************************************************
      SUBROUTINE RoughSurfaceShiftedConvergenceNFFT
     I         ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I           NXYMAX, NFFT_START, NFFTMAX,
     I           THETA0, PHI0, ALPHAPOL, E0AMP,
     O           NXY, NFFT, CONVERGE )
C     Compatibility entry point for the original direct T test.
      IMPLICIT NONE
      REAL*8 WAVELENGTH,SIGMAH,CORRL,THETA0,PHI0,ALPHAPOL,LXY
      COMPLEX*16 MREF,E0AMP
      INTEGER NXYMAX,NFFT_START,NFFTMAX,NXY,NFFT
      LOGICAL CONVERGE
      LXY = 10.D0*WAVELENGTH
      CALL CHECK_SHIFTED_NFFT_CONFIG
     I    ( WAVELENGTH,MREF,SIGMAH,CORRL,NXYMAX,NFFT_START,NFFTMAX,
     I      THETA0,PHI0,ALPHAPOL,E0AMP,1,.FALSE.,1,1,1.D-3,LXY,
     O      NXY,NFFT,CONVERGE )
      END
C     ******************************************************************
      SUBROUTINE CHECK_SHIFTED_NFFT_CONFIG
     I         ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I           NXYMAX, NFFT_START, NFFTMAX,
     I           THETA0, PHI0, ALPHAPOL, E0AMP,
     I           METHOD, ITERATIVE, MAXIT, MRESTART, RTOL, LXYC,
     O           NXY, NFFT, CONVERGE )
C     ------------------------------------------------------------------
C     NFFT-convergence test for ONE FIXED Gaussian rough-surface
C     realization.
C
C     Use the same adjusted cell, spatial grid, operator formulation
C     and solver settings as the ensuing production calculation.
C
C     Two relative changes are reported:
C
C       ERR_L2  = ||I_N-I_(N-4)||_2 / ||I_N||_2,
C
C       ERR_MAX = |IMAX_N-IMAX_(N-4)| / IMAX_N,
C
C     where I_N=|F_phi|**2+|F_theta|**2 on the same observation grid.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXYMAX, NFFT_START, NFFTMAX
      INTEGER          NXY, NFFT, METHOD, MAXIT, MRESTART
      LOGICAL          ITERATIVE
      REAL*8           RTOL
      REAL*8           WAVELENGTH, SIGMAH, CORRL
      REAL*8           THETA0, PHI0, ALPHAPOL
      COMPLEX*16       MREF, E0AMP
      LOGICAL          CONVERGE
C
C     --- fixed convergence parameters ---
      INTEGER          NFFT_STEP
      PARAMETER       (NFFT_STEP=4)
C
C     --- integer variables ---
      INTEGER          NFFTC, ISTEP
      INTEGER          ISEED, ISTAT, INFO
      INTEGER          NTHETAOBS, NPHIOBS, NOBS
      INTEGER          ITHETA, IPHI, IOBS
C
C     --- physical/numerical parameters ---
      REAL*8           PI, K1, LXYC, DK, DX
      REAL*8           K0X, K0Y, K0Z
      REAL*8           THETA0R, PHI0R, ALPHAPOLR
      REAL*8           THETAOBS_MIN_DEG, THETAOBS_MAX_DEG
      REAL*8           PHIOBS_MIN_DEG, PHIOBS_MAX_DEG
      REAL*8           DTHETAOBS_DEG, DPHIOBS_DEG
      REAL*8           THETA_DEG, PHI_DEG, KPERP
      REAL*8           RCOND_EST, RESMAX
      REAL*8           NUMERR, DENERR, RELERR_L2, TOLL2
      REAL*8           IMAX_CUR, IMAX_OLD, RELERR_MAX
C
C     --- fixed surface arrays, generated once ---
      REAL*8, ALLOCATABLE :: X(:), Y(:)
      REAL*8, ALLOCATABLE :: H(:,:)
      REAL*8, ALLOCATABLE :: NX(:,:), NY(:,:), NZ(:,:)
C
C     --- rigorous transition/reflection/far-field arrays ---
      COMPLEX*16, ALLOCATABLE :: MODES(:,:,:,:)
      COMPLEX*16, ALLOCATABLE :: R21OBS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: ASROBS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: FROBS(:,:)
C
C     --- fixed observation-angle grid ---
      REAL*8, ALLOCATABLE :: THETAOBS(:), PHIOBS(:)
      REAL*8, ALLOCATABLE :: COSTHETAOBS(:)
      REAL*8, ALLOCATABLE :: KXOBS(:), KYOBS(:), KZOBS(:)
C
C     --- convergence arrays ---
      REAL*8, ALLOCATABLE :: ITOT_CUR(:), ITOT_OLD(:)
C     ------------------------------------------------------------------
C                            PARAMETERS
C     ------------------------------------------------------------------
      PI = DACOS(-1.0D0)
      TOLL2 = 1.D-3
C
C     --- intialize output ---
      NFFT = NFFT_START
      NXY  = NXYMAX
      CONVERGE = .FALSE.

      K1 = 2.0D0*PI/WAVELENGTH
C
C     Use one deterministic realization for all convergence steps.
C
      ISEED = 13579
C
C     Input angles are in degrees.  Do not overwrite the dummy arguments.
C
      THETA0R   = THETA0*PI/180.0D0
      PHI0R     = PHI0*PI/180.0D0
      ALPHAPOLR = ALPHAPOL*PI/180.0D0
C
      IF (THETA0R .LT. 0.0D0 .OR.
     &    THETA0R .GE. 0.5D0*PI) THEN
         WRITE(6,'(A)') 'Invalid incident zenith angle THETA0.'
         STOP
      ENDIF
      IF (NFFT_START .LT. 2 .OR. MOD(NFFT_START,2) .NE. 0
     &    .OR. MOD(NFFTMAX,2) .NE. 0) STOP 'Invalid NFFT test grid.'
      IF (NFFTMAX .LT. NFFT_START) THEN
         WRITE(6,'(A,I8)')
     &      'NFFTMAX is smaller than NFFT_START = ',NFFT_START
         STOP
      ENDIF
      IF (MOD(NXYMAX,2) .NE. 0) THEN
         WRITE(6,'(A,I8)') 'NXYMAX must be even. NXYMAX = ',NXYMAX
         STOP
      ENDIF
      IF (NXYMAX .LT. 2*NFFTMAX) THEN
         WRITE(6,'(A,I8)')
     &      'NXYMAX is too small for NFFTMAX. NXYMAX = ',NXYMAX
         WRITE(6,'(A,I8)')
     &      'Require NXYMAX >= 2*NFFTMAX = ',2*NFFTMAX
         STOP
      ENDIF
C
      K0X = K1*DSIN(THETA0R)*DCOS(PHI0R)
      K0Y = K1*DSIN(THETA0R)*DSIN(PHI0R)
      K0Z = K1*DCOS(THETA0R)
C     The finest candidate contains every tested mode. Adjust only
C     once, before generating the surface, and return this same LXY.
      CALL ADJUST_LXY_AVOID_GRAZING_SHIFTED
     I    ( NFFTMAX,K1,K0X,K0Y,LXYC,
     O      ISTAT )
      IF (ISTAT .LT. 0) STOP 'No admissible cell for NFFT test.'
      DK = 2.0D0*PI/LXYC
C     ------------------------------------------------------------------
C                        GENERATE ONE FIXED ROUGH SURFACE
C     ------------------------------------------------------------------
      DX = LXYC/DBLE(NXYMAX)
C
      ALLOCATE(X(-NXYMAX/2:NXYMAX/2-1))
      ALLOCATE(Y(-NXYMAX/2:NXYMAX/2-1))
      ALLOCATE(H(-NXYMAX/2:NXYMAX/2-1,-NXYMAX/2:NXYMAX/2-1))
      ALLOCATE(NX(-NXYMAX/2:NXYMAX/2-1,-NXYMAX/2:NXYMAX/2-1))
      ALLOCATE(NY(-NXYMAX/2:NXYMAX/2-1,-NXYMAX/2:NXYMAX/2-1))
      ALLOCATE(NZ(-NXYMAX/2:NXYMAX/2-1,-NXYMAX/2:NXYMAX/2-1))
C
      CALL GENERATE_GAUSSIAN_SURFACE
     I   ( NXYMAX, LXYC, SIGMAH, CORRL, ISEED,
     O     X, Y, H, NX, NY, NZ )
C     ------------------------------------------------------------------
C                        FIXED OBSERVATION-ANGLE GRID
C     ------------------------------------------------------------------
      THETAOBS_MIN_DEG = 90.5D0
      THETAOBS_MAX_DEG = 180.0D0
      DTHETAOBS_DEG    = 1.0D0
C
      PHIOBS_MIN_DEG = 0.0D0
      PHIOBS_MAX_DEG = 358.0D0
      DPHIOBS_DEG    = 2.0D0
C
      NTHETAOBS = NINT((THETAOBS_MAX_DEG-THETAOBS_MIN_DEG)
     &           /DTHETAOBS_DEG)+1
      NPHIOBS = NINT((PHIOBS_MAX_DEG-PHIOBS_MIN_DEG)
     &         /DPHIOBS_DEG)+1
      NOBS = NTHETAOBS*NPHIOBS
      ALLOCATE(THETAOBS(NOBS),PHIOBS(NOBS),COSTHETAOBS(NOBS))
      ALLOCATE(KXOBS(NOBS),KYOBS(NOBS),KZOBS(NOBS))
      ALLOCATE(ITOT_CUR(NOBS),ITOT_OLD(NOBS))
      IOBS = 0
      DO IPHI = 1,NPHIOBS
         PHI_DEG = PHIOBS_MIN_DEG+DBLE(IPHI-1)*DPHIOBS_DEG
         IF (IPHI .EQ. NPHIOBS) PHI_DEG = PHIOBS_MAX_DEG
         DO ITHETA = 1,NTHETAOBS
            IOBS = IOBS+1
            THETA_DEG = THETAOBS_MIN_DEG+DBLE(ITHETA-1)*DTHETAOBS_DEG
            IF (ITHETA .EQ. NTHETAOBS) THETA_DEG = THETAOBS_MAX_DEG
C
            THETAOBS(IOBS) = THETA_DEG*PI/180.0D0
            PHIOBS(IOBS)   = PHI_DEG*PI/180.0D0
            COSTHETAOBS(IOBS) = DCOS(THETAOBS(IOBS))
C
            KPERP = K1*DSIN(THETAOBS(IOBS))
            KXOBS(IOBS) = KPERP*DCOS(PHIOBS(IOBS))
            KYOBS(IOBS) = KPERP*DSIN(PHIOBS(IOBS))
            KZOBS(IOBS) = K1*COSTHETAOBS(IOBS)
         END DO
      END DO
C
      ITOT_OLD = 0.0D0
      IMAX_OLD = 0.0D0
C
      WRITE(6,*)
      WRITE(6,'(A)') 'NFFT GRID-CONVERGENCE TEST'
      WRITE(6,'(A)') '--------------------------'
      WRITE(6,'(A,1PE14.6)') 'WAVELENGTH = ',WAVELENGTH
      WRITE(6,'(A,1PE14.6)') 'Fixed LXY = ',LXYC
      WRITE(6,'(A,1PE14.6)') 'Fixed DK = ',DK
      WRITE(6,'(A,I8)')      'NFFT start = ',NFFT_START
      WRITE(6,'(A,I8)')      'NFFT step  = ',NFFT_STEP
      WRITE(6,'(A,I8)')      'Fixed NXY  = ',NXYMAX
      WRITE(6,'(A,1PE14.6)')    'DX/LAMBDA  = ',DX/WAVELENGTH
      WRITE(6,'(A,I8)')         'NFFT max   = ',NFFTMAX
C     ------------------------------------------------------------------
C                         NFFT CONVERGENCE LOOP
C     ------------------------------------------------------------------
      WRITE(6,*) 'Method, iterative solver = ',METHOD,ITERATIVE
      DO ISTEP=1,1+(NFFTMAX-NFFT_START+NFFT_STEP-1)/NFFT_STEP
         NFFTC = MIN(NFFTMAX,NFFT_START+(ISTEP-1)*NFFT_STEP)
C        ---------------------------------------------------------------
C        Allocate only NFFT-dependent arrays.
C        ---------------------------------------------------------------
         ALLOCATE(MODES(2,2,-NFFTC/2:NFFTC/2-1,
     &                    -NFFTC/2:NFFTC/2-1))
         ALLOCATE(R21OBS(2,2,NOBS))
         ALLOCATE(ASROBS(2,2,NOBS))
         ALLOCATE(FROBS(2,NOBS))
C        ---------------------------------------------------------------
         CALL SOLVE_SHIFTED_SURFACE_MODES
     I      ( METHOD,ITERATIVE,NXYMAX,NFFTC,LXYC,K1,MREF,K0X,K0Y,
     I        X,Y,H,NX,NY,NZ,MAXIT,MRESTART,RTOL,
     O        MODES,RCOND_EST,RESMAX,INFO )
         IF (INFO .NE. 0) THEN
            WRITE(6,*)
            WRITE(6,'(A,I8,A,I8)')
     &         'Operator solve failed for NFFT = ',NFFTC,
     &         ', INFO = ',INFO
            STOP
         ENDIF
C        ---------------------------------------------------------------
C        Rigorous reflection operator and far field on the SAME fixed
C        observation-angle grid for every NFFT.
C        ---------------------------------------------------------------
         IF (METHOD .EQ. 1) THEN
           CALL COMPUTE_REFLECTION_OPERATOR_AT_ANGLES_FAST_SHIFTED
     I      ( NXYMAX, NFFTC, LXYC, K1, MREF,
     I        K0X, K0Y,
     I        X, Y, H, NX, NY, NZ,
     I        NOBS, KXOBS, KYOBS, KZOBS,
     I        MODES,
     O        R21OBS, INFO )
         ELSE
           CALL COMPUTE_REFLECTION_OPERATOR_AT_ANGLES_FROM_RGRID
     I      ( NXYMAX, NFFTC, LXYC, K1, MREF,
     I        K0X, K0Y,
     I        X, Y, H, NX, NY, NZ,
     I        NOBS, KXOBS, KYOBS, KZOBS,
     I        MODES,
     O        R21OBS, INFO )
         ENDIF
         IF (INFO .NE. 0) THEN
            WRITE(6,'(A,I8,A,I8)')
     &         'R-operator failed for NFFT = ',NFFTC,
     &         ', INFO = ',INFO
            STOP
         ENDIF
C
         CALL ALIGN_FAR_FIELD_POLAR_BASIS
     I      ( K1,NOBS,K0X,K0Y,PHI0R,KXOBS,KYOBS,PHIOBS,R21OBS )
         CALL COMPUTE_FAR_FIELD_AT_ANGLES_ONE
     I      ( K1, NOBS,
     I        THETAOBS, PHIOBS, COSTHETAOBS,
     I        R21OBS, ALPHAPOLR, E0AMP,
     O        ASROBS, FROBS, INFO )
C
         IF (INFO .NE. 0) THEN
            WRITE(6,'(A,I8,A,I8)')
     &         'Far field failed for NFFT = ',NFFTC,
     &         ', INFO = ',INFO
            STOP
         ENDIF
C        ---------------------------------------------------------------
C        Total far-field intensity and relative L2 change.
C        ---------------------------------------------------------------
         DO IOBS = 1,NOBS
            ITOT_CUR(IOBS) = CDABS(FROBS(1,IOBS))**2
     &                     + CDABS(FROBS(2,IOBS))**2
         END DO
C
         IMAX_CUR = 0.0D0
         DO IOBS = 1,NOBS
            IMAX_CUR = DMAX1(IMAX_CUR,ITOT_CUR(IOBS))
         END DO
C
         NFFT = NFFTC
         IF (ISTEP .EQ. 1) THEN
            WRITE(6,'(A,I3,A,I3,A)')
     &         'ISTEP = ', ISTEP,
     &         ', NFFT = ', NFFTC,
     &         ', RELERR_L2 = reference, RELERR_MAX = reference'
         ELSE
            NUMERR = 0.0D0
            DENERR = 0.0D0
            DO IOBS = 1,NOBS
               NUMERR = NUMERR+(ITOT_CUR(IOBS)-ITOT_OLD(IOBS))**2
               DENERR = DENERR+ITOT_CUR(IOBS)**2
            END DO
C
            IF (DENERR .GT. 0.0D0) THEN
               RELERR_L2 = DSQRT(NUMERR/DENERR)
            ELSE
               RELERR_L2 = DSQRT(NUMERR)
            ENDIF
C
            IF (IMAX_CUR .GT. 0.0D0) THEN
               RELERR_MAX = DABS(IMAX_CUR-IMAX_OLD)/IMAX_CUR
            ELSE
               RELERR_MAX = DABS(IMAX_CUR-IMAX_OLD)
            ENDIF
C
            WRITE(6,'(A,I3,A,I3,2(A,1PE11.4))')
     &         'ISTEP = ', ISTEP,
     &         ', NFFT = ', NFFTC,
     &         ', RELERR_L2 = ', RELERR_L2,
     &         ', RELERR_MAX = ', RELERR_MAX

            IF ( RELERR_L2 .LT. TOLL2 ) THEN
               CONVERGE = .TRUE.
               IF (ALLOCATED(FROBS))  DEALLOCATE(FROBS)
               IF (ALLOCATED(ASROBS)) DEALLOCATE(ASROBS)
               IF (ALLOCATED(R21OBS)) DEALLOCATE(R21OBS)
               IF (ALLOCATED(MODES))    DEALLOCATE(MODES)
               GOTO 1
            END IF
         ENDIF
C
         ITOT_OLD = ITOT_CUR
         IMAX_OLD = IMAX_CUR
C        ---------------------------------------------------------------
C        Deallocate all resolution-dependent arrays before NFFT changes.
C        ---------------------------------------------------------------
         IF (ALLOCATED(FROBS))  DEALLOCATE(FROBS)
         IF (ALLOCATED(ASROBS)) DEALLOCATE(ASROBS)
         IF (ALLOCATED(R21OBS)) DEALLOCATE(R21OBS)
         IF (ALLOCATED(MODES))    DEALLOCATE(MODES)
C
      END DO
1     CONTINUE
C     ------------------------------------------------------------------
C                          DEALLOCATION
C     ------------------------------------------------------------------
      IF (ALLOCATED(ITOT_OLD)) DEALLOCATE(ITOT_OLD)
      IF (ALLOCATED(ITOT_CUR)) DEALLOCATE(ITOT_CUR)
C
      IF (ALLOCATED(NZ)) DEALLOCATE(NZ)
      IF (ALLOCATED(NY)) DEALLOCATE(NY)
      IF (ALLOCATED(NX)) DEALLOCATE(NX)
      IF (ALLOCATED(H))  DEALLOCATE(H)
      IF (ALLOCATED(Y))  DEALLOCATE(Y)
      IF (ALLOCATED(X))  DEALLOCATE(X)
C
      IF (ALLOCATED(KZOBS))       DEALLOCATE(KZOBS)
      IF (ALLOCATED(KYOBS))       DEALLOCATE(KYOBS)
      IF (ALLOCATED(KXOBS))       DEALLOCATE(KXOBS)
      IF (ALLOCATED(COSTHETAOBS)) DEALLOCATE(COSTHETAOBS)
      IF (ALLOCATED(PHIOBS))      DEALLOCATE(PHIOBS)
      IF (ALLOCATED(THETAOBS))    DEALLOCATE(THETAOBS)
C
      RETURN
      END
C     ******************************************************************
C
C
C
C                        R-Operator Method
C      Ensemble Averaging with Shifted Grid for Arbitray Incidence
C
C
C
C     ******************************************************************
      SUBROUTINE RoughSurfaceShiftedEnsembleR
     I         ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I           LXY, NXY, NFFT, NSRF, NSRFSTP,
     I           THETA_DEG_IN, PHI_DEG_IN, POL_DEG_IN, E0AMP,
     I           ITERATIVE_SOLVER, MAXIT, MRESTART, RTOL, RTOL_SRF,
     I           COMPUTE_KIRCHHOFF, COMPUTE_SOLS )
C     ------------------------------------------------------------------
C     Rough-surface scattering for NSRF statistically independent
C     Gaussian surface realizations.
C
C     For every realization the routine computes:
C
C        1. rigorous direct reflection operator and far field;
C        2. Kirchhoff far field, when COMPUTE_KIRCHHOFF=.TRUE.;
C        3. SOLS far field, when COMPUTE_SOLS=.TRUE.
C
C     The ensemble averages accumulated at every observation direction
C     are
C
C        <F_phi>, <F_theta>,
C        <|F_phi|^2>, <|F_theta|^2>,
C        <|F_phi|^2+|F_theta|^2>.
C     ------------------------------------------------------------------
      IMPLICIT NONE

C     --- arguments ---
      INTEGER          NXY, NFFT, NSRF, NSRFSTP, MAXIT, MRESTART
      REAL*8           WAVELENGTH, SIGMAH, CORRL, LXY
      REAL*8           THETA_DEG_IN, PHI_DEG_IN, POL_DEG_IN
      REAL*8           THETA0, PHI0, ALPHAPOL, RTOL, RTOL_SRF
      COMPLEX*16       MREF, E0AMP
      LOGICAL          ITERATIVE_SOLVER
      LOGICAL          COMPUTE_KIRCHHOFF, COMPUTE_SOLS

C     --- integer variables ---
      INTEGER          ISEED0, ISEED
      INTEGER          ISRF, ISTAT, INFO
      INTEGER          NSRF_VALID, NSRF_FAILED
      INTEGER          NTHETAOBS, NPHIOBS, NOBS
      INTEGER          NGRID, NCUT, IBACK, ISPEC, ICUT
      PARAMETER        ( NCUT = 361 )
      REAL*8           CUTANG(NCUT), CUTMEAN(3,NCUT)
      REAL*8           CUTM2(3,NCUT), CUTSE, BACKERR
C     Complex amplitude moments: four Jones and two field components.
      COMPLEX*16       AMEAN(6,3,NCUT)
      REAL*8           AM2(6,3,NCUT)
      INTEGER          ITHETA, IPHI, IOBS
      INTEGER          IOBS_MAX, IOBS_MAX_KA, IOBS_MAX_SOLS
      INTEGER          IX, IY
      INTEGER          NORMAL_STEP
      INTEGER          NSRF_LASTCHK, NCONVCHK

C     --- physical/numerical parameters ---
      REAL*8           PI, K1, DK
      REAL*8           K0X, K0Y, K0Z
      REAL*8           RCOND_EST, RESMAX
      REAL*8           THETAOBS_MIN_DEG, THETAOBS_MAX_DEG
      REAL*8           PHIOBS_MIN_DEG, PHIOBS_MAX_DEG
      REAL*8           DTHETAOBS_DEG, DPHIOBS_DEG
      REAL*8           THETA_DEG, PHI_DEG, KPERP
      REAL*8           ITOT_MAX, ITOT_MAX_KA, ITOT_MAX_SOLS
      REAL*8           THETA_MAX_DEG, PHI_MAX_DEG
C
C     --- convergence over surface realizations ---
      REAL*8           CONV_RIG, CONV_KA, CONV_SOLS
      REAL*8           NUMCONV, DENCONV, CURAVG, OLDAVG
      LOGICAL          CONVERGED_RIG, CONVERGED_KA, CONVERGED_SOLS
      LOGICAL          ENSEMBLE_CONVERGED

C     --- execution controls ---
      LOGICAL          CHECK_SURFACE
      LOGICAL          FLAT_SURFACE

C     --- filenames ---
      CHARACTER*72     FILENAME
      CHARACTER*72     HEIGHT_FILENAME
      CHARACTER*72     NORMAL_FILENAME
C     ------------------------------------------------------------------
C     Surface arrays.
C     ------------------------------------------------------------------
      REAL*8, ALLOCATABLE :: X(:), Y(:)
      REAL*8, ALLOCATABLE :: H(:,:)
      REAL*8, ALLOCATABLE :: NX(:,:), NY(:,:), NZ(:,:)
C     ------------------------------------------------------------------
C     Stored direct reflection-equation arrays.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: R21GRID(:,:,:,:)
C     ------------------------------------------------------------------
C     Independent observation-angle grid.
C     ------------------------------------------------------------------
      REAL*8, ALLOCATABLE :: THETAOBS(:), PHIOBS(:)
      REAL*8, ALLOCATABLE :: COSTHETAOBS(:)
      REAL*8, ALLOCATABLE :: KXOBS(:), KYOBS(:), KZOBS(:)
C     ------------------------------------------------------------------
C     Rigorous reflection/far-field arrays for one realization.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: R21OBS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: ASROBS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: FROBS(:,:)
C     ------------------------------------------------------------------
C     Kirchhoff arrays for one realization.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: R21OBS_KA(:,:,:)
      COMPLEX*16, ALLOCATABLE :: ASROBS_KA(:,:,:)
      COMPLEX*16, ALLOCATABLE :: FROBS_KA(:,:)
C     ------------------------------------------------------------------
C     SOLS arrays for one realization.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: R21_SOLS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: ASROBS_SOLS(:,:,:)
      COMPLEX*16, ALLOCATABLE :: FROBS_SOLS(:,:)
C     ------------------------------------------------------------------
C     Ensemble accumulators: rigorous solution.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: FSUM(:,:)
      REAL*8, ALLOCATABLE :: IFPHI_SUM(:)
      REAL*8, ALLOCATABLE :: IFTHETA_SUM(:)
      REAL*8, ALLOCATABLE :: ITOT_SUM(:)
C     ------------------------------------------------------------------
C     Ensemble accumulators: Kirchhoff approximation.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: FSUM_KA(:,:)
      REAL*8, ALLOCATABLE :: IFPHI_SUM_KA(:)
      REAL*8, ALLOCATABLE :: IFTHETA_SUM_KA(:)
      REAL*8, ALLOCATABLE :: ITOT_SUM_KA(:)
C     ------------------------------------------------------------------
C     Ensemble accumulators: SOLS.
C     ------------------------------------------------------------------
      COMPLEX*16, ALLOCATABLE :: FSUM_SOLS(:,:)
      REAL*8, ALLOCATABLE :: IFPHI_SUM_SOLS(:)
      REAL*8, ALLOCATABLE :: IFTHETA_SUM_SOLS(:)
      REAL*8, ALLOCATABLE :: ITOT_SUM_SOLS(:)
      REAL*8, ALLOCATABLE :: ITOT_OLD(:)
      REAL*8, ALLOCATABLE :: ITOT_OLD_KA(:)
      REAL*8, ALLOCATABLE :: ITOT_OLD_SOLS(:)
C     ------------------------------------------------------------------
C     Energay conservation
C     ------------------------------------------------------------------
      REAL*8           ERR1_SUM, ERR2_SUM
      REAL*8           ERR1_MAX, ERR2_MAX
      REAL*8           TOL_MREF
      LOGICAL          CHECK_ENERGY

      PI = DACOS(-1.0D0)
C
      CHECK_SURFACE = .FALSE.
      FLAT_SURFACE  = .FALSE.
c
c     --- convert angles in radians ---
      THETA0   = THETA_DEG_IN * PI / 180.D0
      PHI0     = PHI_DEG_IN * PI / 180.D0
      ALPHAPOL = POL_DEG_IN * PI/180.D0
C     ------------------------------------------------------------------
C                           PARAMETERS
C     ------------------------------------------------------------------
      IF (NSRF .LE. 0) THEN
         WRITE(6,'(A,I8)') 'Invalid number of realizations NSRF = ',
     &                     NSRF
         STOP
      ENDIF
      IF (NSRFSTP .LE. 0) THEN
         WRITE(6,'(A,I8)')
     &      'Invalid convergence step NSRFSTP = ',NSRFSTP
         STOP
      ENDIF
      IF (RTOL_SRF .LE. 0.0D0) THEN
         WRITE(6,'(A,1PE16.8)')
     &      'Invalid convergence tolerance RTOL_SRF = ',RTOL_SRF
         STOP
      ENDIF

      K1     = 2.0D0*PI/WAVELENGTH
      ISEED0 = 13579
C     ------------------------------------------------------------------
C     Prescribed physical incident wave.
C     ------------------------------------------------------------------
      IF (THETA0 .LT. 0.0D0 .OR.
     &    THETA0 .GE. 0.5D0*PI) THEN
         WRITE(6,'(A)') 'Invalid incident zenith angle THETA0.'
         STOP
      ENDIF
C
      K0X = K1*DSIN(THETA0)*DCOS(PHI0)
      K0Y = K1*DSIN(THETA0)*DSIN(PHI0)
      K0Z = K1*DCOS(THETA0)
C     ------------------------------------------------------------------
C     Adjust LXY before constructing any shifted Fourier grid and before
C     generating the rough surface.
C     ------------------------------------------------------------------
      CALL ADJUST_LXY_AVOID_GRAZING_SHIFTED
     I   ( NFFT, K1, K0X, K0Y,
     I     LXY,
     O     ISTAT )
C
      IF (ISTAT .LT. 0) THEN
         WRITE(6,'(/,A,I6)')
     &      'ADJUST_LXY_AVOID_GRAZING_SHIFTED failed, ISTAT = ',ISTAT
         STOP
      ENDIF
C
C     Fourier spacing corresponding to the FINAL accepted LXY.
C
      DK = 2.0D0*PI/LXY
C
C     Number of realizations retained in the ensemble average and
C     number rejected because the T-operator equation failed.
C
      NSRF_VALID  = 0
      NSRF_FAILED = 0
C
      WRITE(6,*)
      WRITE(6,'(A,1PE16.8)')
     &   'Final accepted LXY = ',LXY
      WRITE(6,'(A,1PE16.8)')
     &   'Final Fourier spacing DK = ',DK
      WRITE(6,'(A,I8)')
     &   'Number of surface realizations NSRF = ',NSRF
      WRITE(6,'(A,F12.5,A)')
     &   'THETA0 = ',THETA0*180.0D0/PI,' deg'
      WRITE(6,'(A,F12.5,A)')
     &   'PHI0   = ',PHI0*180.0D0/PI,' deg'
      WRITE(6,'(A,1PE16.8)') 'K0X = ',K0X
      WRITE(6,'(A,1PE16.8)') 'K0Y = ',K0Y
      WRITE(6,'(A,1PE16.8)') 'K0Z = ',K0Z
C     ------------------------------------------------------------------
C                     OBSERVATION-ANGLE GRID
C     ------------------------------------------------------------------
      THETAOBS_MIN_DEG = 90.5D0
      THETAOBS_MAX_DEG = 180.0D0
      DTHETAOBS_DEG    = 1.0D0

      PHIOBS_MIN_DEG = 0.0D0
      PHIOBS_MAX_DEG = 358.0D0
      DPHIOBS_DEG    = 2.0D0

      NTHETAOBS = NINT((THETAOBS_MAX_DEG-THETAOBS_MIN_DEG)
     &           /DTHETAOBS_DEG)+1
      NPHIOBS = NINT((PHIOBS_MAX_DEG-PHIOBS_MIN_DEG)
     &         /DPHIOBS_DEG)+1
      NGRID = NTHETAOBS*NPHIOBS
      NOBS = NGRID+NCUT
      CALL BUILD_INCIDENCE_PLANE_CUT
     I   ( THETA0, NCUT,
     O     CUTANG, IBACK, ISPEC )
      CUTMEAN = 0.0D0
      CUTM2   = 0.0D0
      AMEAN   = DCMPLX(0.0D0,0.0D0)
      AM2     = 0.0D0
      ALLOCATE(THETAOBS(NOBS),PHIOBS(NOBS),COSTHETAOBS(NOBS))
      ALLOCATE(KXOBS(NOBS),KYOBS(NOBS),KZOBS(NOBS))
      IOBS = 0
      DO IPHI = 1,NPHIOBS
         PHI_DEG = PHIOBS_MIN_DEG+DBLE(IPHI-1)*DPHIOBS_DEG
         IF (IPHI .EQ. NPHIOBS) PHI_DEG = PHIOBS_MAX_DEG

         DO ITHETA = 1,NTHETAOBS
            IOBS = IOBS+1
            THETA_DEG = THETAOBS_MIN_DEG+DBLE(ITHETA-1)*DTHETAOBS_DEG
            IF (ITHETA .EQ. NTHETAOBS) THETA_DEG = THETAOBS_MAX_DEG

            THETAOBS(IOBS) = THETA_DEG*PI/180.0D0
            PHIOBS(IOBS)   = PHI_DEG*PI/180.0D0
            COSTHETAOBS(IOBS) = DCOS(THETAOBS(IOBS))

            KPERP = K1*DSIN(THETAOBS(IOBS))
            KXOBS(IOBS) = KPERP*DCOS(PHIOBS(IOBS))
            KYOBS(IOBS) = KPERP*DSIN(PHIOBS(IOBS))
            KZOBS(IOBS) = K1*COSTHETAOBS(IOBS)
         END DO
      END DO
C     ------------------------------------------------------------------
C                          ALLOCATIONS
C     ------------------------------------------------------------------
C     ------------------------------------------------------------------
C     Additional incidence-plane cut (exact specular/backscattering).
C     Keep the original rectangular angular grid in the first NGRID
C     entries.  CUTANG is signed from the downward vertical.
C     ------------------------------------------------------------------
      DO ICUT = 1,NCUT
         IOBS = NGRID+ICUT
         THETAOBS(IOBS) = PI-DABS(CUTANG(ICUT))
         PHIOBS(IOBS) = MODULO(PHI0,2.0D0*PI)
         IF (CUTANG(ICUT) .LT. 0.0D0) THEN
            PHIOBS(IOBS) = MODULO(PHI0+PI,2.0D0*PI)
         ENDIF
         COSTHETAOBS(IOBS) = DCOS(THETAOBS(IOBS))
         KPERP = K1*DSIN(DABS(CUTANG(ICUT)))
         KXOBS(IOBS) = KPERP*DCOS(PHIOBS(IOBS))
         KYOBS(IOBS) = KPERP*DSIN(PHIOBS(IOBS))
         KZOBS(IOBS) = K1*COSTHETAOBS(IOBS)
      END DO
      ALLOCATE(X(-NXY/2:NXY/2-1))
      ALLOCATE(Y(-NXY/2:NXY/2-1))
      ALLOCATE(H(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1))
      ALLOCATE(NX(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1))
      ALLOCATE(NY(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1))
      ALLOCATE(NZ(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1))

      ALLOCATE(R21GRID(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1))
      ALLOCATE(R21OBS(2,2,NOBS))
      ALLOCATE(ASROBS(2,2,NOBS))
      ALLOCATE(FROBS(2,NOBS))

      IF (COMPUTE_KIRCHHOFF) THEN
         ALLOCATE(R21OBS_KA(2,2,NOBS))
         ALLOCATE(ASROBS_KA(2,2,NOBS))
         ALLOCATE(FROBS_KA(2,NOBS))
      ENDIF

      IF (COMPUTE_SOLS) THEN
         ALLOCATE(R21_SOLS(2,2,NOBS))
         ALLOCATE(ASROBS_SOLS(2,2,NOBS))
         ALLOCATE(FROBS_SOLS(2,NOBS))
      ENDIF

C     --- rigorous ensemble accumulators ---
      ALLOCATE(FSUM(2,NOBS))
      ALLOCATE(IFPHI_SUM(NOBS),IFTHETA_SUM(NOBS),ITOT_SUM(NOBS))
      ALLOCATE(ITOT_OLD(NOBS))

      FSUM        = DCMPLX(0.0D0,0.0D0)
      IFPHI_SUM   = 0.0D0
      IFTHETA_SUM = 0.0D0
      ITOT_SUM    = 0.0D0
      ITOT_OLD    = 0.0D0

C     --- Kirchhoff ensemble accumulators ---
      IF (COMPUTE_KIRCHHOFF) THEN
         ALLOCATE(FSUM_KA(2,NOBS))
         ALLOCATE(IFPHI_SUM_KA(NOBS))
         ALLOCATE(IFTHETA_SUM_KA(NOBS))
         ALLOCATE(ITOT_SUM_KA(NOBS))
         ALLOCATE(ITOT_OLD_KA(NOBS))

         FSUM_KA        = DCMPLX(0.0D0,0.0D0)
         IFPHI_SUM_KA   = 0.0D0
         IFTHETA_SUM_KA = 0.0D0
         ITOT_SUM_KA    = 0.0D0
         ITOT_OLD_KA    = 0.0D0
      ENDIF

C     --- SOLS ensemble accumulators ---
      IF (COMPUTE_SOLS) THEN
         ALLOCATE(FSUM_SOLS(2,NOBS))
         ALLOCATE(IFPHI_SUM_SOLS(NOBS))
         ALLOCATE(IFTHETA_SUM_SOLS(NOBS))
         ALLOCATE(ITOT_SUM_SOLS(NOBS))
         ALLOCATE(ITOT_OLD_SOLS(NOBS))

         FSUM_SOLS        = DCMPLX(0.0D0,0.0D0)
         IFPHI_SUM_SOLS   = 0.0D0
         IFTHETA_SUM_SOLS = 0.0D0
         ITOT_SUM_SOLS    = 0.0D0
         ITOT_OLD_SOLS    = 0.0D0
      ENDIF
c
c     --- Energy conservation ---
C     In the direct reflection-operator formulation used here, only
C     R21 is solved.  The transmission operator is not available at
C     this stage, and therefore the complete REF+TRA energy check used
C     by the transition-operator implementation is disabled.
C
      TOL_MREF     = 1.0D-12
      CHECK_ENERGY = .FALSE.
      ERR1_SUM = 0.0D0
      ERR2_SUM = 0.0D0
      ERR1_MAX = 0.0D0
      ERR2_MAX = 0.0D0
      WRITE(6,'(A)')
     &   'Energy conservation check: DISABLED'
      WRITE(6,'(A)')
     &   'Reason: direct R-equation gives R21 but not T21.'
C     ------------------------------------------------------------------
C     Initialize convergence test over surface realizations.
C     ------------------------------------------------------------------
      NSRF_LASTCHK = 0
      NCONVCHK     = 0
      CONV_RIG     = 1.0D100
      CONV_KA      = 1.0D100
      CONV_SOLS   = 1.0D100
      ENSEMBLE_CONVERGED = .FALSE.
C
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     &   'Surface convergence step NSRFSTP = ',NSRFSTP
      WRITE(6,'(A,1PE16.8)')
     &   'Surface convergence RTOL_SRF     = ',RTOL_SRF
      WRITE(6,*)
C     ------------------------------------------------------------------
C                      LOOP OVER SURFACE REALIZATIONS
C     ------------------------------------------------------------------
      DO ISRF = 1,NSRF
C
C        Use a different deterministic seed for every realization.
C
         ISEED = ISEED0+104729*(ISRF-1)

         WRITE(6,*)
         WRITE(6,'(A,I8,A,I8)')
     &      'SURFACE REALIZATION ',ISRF,' OF ',NSRF
C        WRITE(6,'(A,I12)') 'Surface random seed = ',ISEED
C        ---------------------------------------------------------------
C        Generate Gaussian rough surface using the FINAL accepted LXY.
C        ---------------------------------------------------------------
         CALL GENERATE_GAUSSIAN_SURFACE
     I      ( NXY, LXY, SIGMAH, CORRL, ISEED,
     O        X, Y, H, NX, NY, NZ )
         IF (CHECK_SURFACE .AND. ISRF .EQ. 1) THEN
            CALL TEST_GAUSSIAN_SURFACE()
         ENDIF
C
C        Write surface data only for the first realization.
C
         IF (ISRF .EQ. 1) THEN
            HEIGHT_FILENAME = 'Results/SurfaceHeight.dat'
            NORMAL_FILENAME = 'Results/SurfaceNormals.dat'
            NORMAL_STEP = 4
            CALL WRITE_SURFACE_HEIGHT_NORMALS
     I         ( NXY, X, Y, H, NX, NY, NZ, NORMAL_STEP,
     I           HEIGHT_FILENAME, NORMAL_FILENAME,
     O           INFO )
            IF (INFO .NE. 0) THEN
               WRITE(6,'(A,I6)')
     &            'WRITE_SURFACE_HEIGHT_NORMALS failed, INFO = ',INFO
               STOP
            ENDIF
            CALL RUN_OPERATOR_PLOT('SurfaceHeightNormalsPlot.plt',
     &                             ' ')
         ENDIF
C
C        Optional flat-surface diagnostic.
C
         IF (FLAT_SURFACE) THEN
            DO IX = -NXY/2,NXY/2-1
               DO IY = -NXY/2,NXY/2-1
                  H(IX,IY)  = 0.0D0
                  NX(IX,IY) = 0.0D0
                  NY(IX,IY) = 0.0D0
                  NZ(IX,IY) = -1.0D0
               END DO
            END DO
         ENDIF
C        ---------------------------------------------------------------
C        Rigorous direct reflection-operator equation.
C        ---------------------------------------------------------------
         CALL SOLVE_SHIFTED_SURFACE_MODES
     I      ( 2, ITERATIVE_SOLVER, NXY, NFFT, LXY, K1, MREF,
     I        K0X, K0Y, X, Y, H, NX, NY, NZ,
     I        MAXIT, MRESTART, RTOL,
     O        R21GRID, RCOND_EST, RESMAX, INFO )
         IF (INFO .NE. 0) THEN
            NSRF_FAILED = NSRF_FAILED+1
            WRITE(6,'(/,A,I6,A,I8)')
     &         'R-operator equation solution failed, INFO = ',INFO,
     &         ', realization = ',ISRF
            WRITE(6,'(A)')
     &         'This surface realization is excluded from the'
            WRITE(6,'(A)')
     &         'ensemble averages. Continuing with the next one.'
            CYCLE
         ENDIF
c
c        --- check for flat surface ---
         IF (FLAT_SURFACE) THEN
           DK = 2.0D0*PI/LXY
           WRITE(6,*)
           WRITE(6,'(A)')
     &    'CHECK OF FLAT-SURFACE CENTRAL REFLECTION BLOCK'
           WRITE(6,'(A,1PE16.8)') 'DK**2 = ',DK*DK
           WRITE(6,'(A,2(1PE16.8,1X))') 'DK2*R11 = ',
     &          (DK*DK)*DBLE(R21GRID(1,1,0,0)),
     &          (DK*DK)*DIMAG(R21GRID(1,1,0,0))
           WRITE(6,'(A,2(1PE16.8,1X))') 'DK2*R12 = ',
     &          (DK*DK)*DBLE(R21GRID(1,2,0,0)),
     &          (DK*DK)*DIMAG(R21GRID(1,2,0,0))
           WRITE(6,'(A,2(1PE16.8,1X))') 'DK2*R21 = ',
     &          (DK*DK)*DBLE(R21GRID(2,1,0,0)),
     &          (DK*DK)*DIMAG(R21GRID(2,1,0,0))
           WRITE(6,'(A,2(1PE16.8,1X))') 'DK2*R22 = ',
     &          (DK*DK)*DBLE(R21GRID(2,2,0,0)),
     &          (DK*DK)*DIMAG(R21GRID(2,2,0,0))
         END IF
C
C        The direct reflection-operator equation has been solved
C        successfully.  All quantities for this realization are retained
C        in the ensemble averages.
C
         NSRF_VALID = NSRF_VALID+1
C        ---------------------------------------------------------------
C        Kirchhoff approximation.
C        ---------------------------------------------------------------
         IF (COMPUTE_KIRCHHOFF) THEN
            CALL KIRCHHOFF_REFLECTION_OPERATOR
     I         ( NXY, X, Y, H, NX, NY, NZ,
     I           WAVELENGTH, MREF,
     I           THETA0, PHI0,
     I           NOBS, THETAOBS, PHIOBS,
     O           R21OBS_KA, INFO )
            IF (INFO .NE. 0) THEN
               WRITE(6,'(A,I6,A,I8)')
     &            'Kirchhoff R-operator failed, INFO = ',INFO,
     &            ', realization = ',ISRF
               STOP
            ENDIF
C
            CALL COMPUTE_FAR_FIELD_AT_ANGLES_ONE
     I         ( K1, NOBS,
     I           THETAOBS, PHIOBS, COSTHETAOBS,
     I           R21OBS_KA, ALPHAPOL, E0AMP,
     O           ASROBS_KA, FROBS_KA, INFO )
            IF (INFO .NE. 0) STOP 'Kirchhoff far field failed.'

            DO IOBS = 1,NOBS
               FSUM_KA(1,IOBS) = FSUM_KA(1,IOBS) + FROBS_KA(1,IOBS)
               FSUM_KA(2,IOBS) = FSUM_KA(2,IOBS) + FROBS_KA(2,IOBS)

               IFPHI_SUM_KA(IOBS) = IFPHI_SUM_KA(IOBS)
     &                            + CDABS(FROBS_KA(1,IOBS))**2
               IFTHETA_SUM_KA(IOBS) = IFTHETA_SUM_KA(IOBS)
     &                              + CDABS(FROBS_KA(2,IOBS))**2
               ITOT_SUM_KA(IOBS) = ITOT_SUM_KA(IOBS)
     &                           + CDABS(FROBS_KA(1,IOBS))**2
     &                           + CDABS(FROBS_KA(2,IOBS))**2
            END DO
         ENDIF
C        ---------------------------------------------------------------
C        Second-order slope approximation.
C        ---------------------------------------------------------------
         IF (COMPUTE_SOLS) THEN
            CALL SECOND_ORDER_SLOPE_REFLECTION_OPERATOR
     I         ( NXY, X, Y, H, NX, NY, NZ,
     I           WAVELENGTH, MREF,
     I           THETA0, PHI0,
     I           NOBS, THETAOBS, PHIOBS,
     O           R21_SOLS, INFO )
            IF (INFO .NE. 0) THEN
               WRITE(6,'(A,I6,A,I8)')
     &            'SOLS R-operator failed, INFO = ',INFO,
     &            ', realization = ',ISRF
               STOP
            ENDIF
C
            CALL COMPUTE_FAR_FIELD_AT_ANGLES_ONE
     I         ( K1, NOBS,
     I           THETAOBS, PHIOBS, COSTHETAOBS,
     I           R21_SOLS, ALPHAPOL, E0AMP,
     O           ASROBS_SOLS, FROBS_SOLS, INFO )
            IF (INFO .NE. 0) STOP 'SOLS far field failed.'

            DO IOBS = 1,NOBS
               FSUM_SOLS(1,IOBS) = FSUM_SOLS(1,IOBS)
     &                           + FROBS_SOLS(1,IOBS)
               FSUM_SOLS(2,IOBS) = FSUM_SOLS(2,IOBS)
     &                           + FROBS_SOLS(2,IOBS)

               IFPHI_SUM_SOLS(IOBS) = IFPHI_SUM_SOLS(IOBS)
     &                              + CDABS(FROBS_SOLS(1,IOBS))**2
               IFTHETA_SUM_SOLS(IOBS) = IFTHETA_SUM_SOLS(IOBS)
     &                                + CDABS(FROBS_SOLS(2,IOBS))**2
               ITOT_SUM_SOLS(IOBS) = ITOT_SUM_SOLS(IOBS)
     &                             + CDABS(FROBS_SOLS(1,IOBS))**2
     &                             + CDABS(FROBS_SOLS(2,IOBS))**2
            END DO
         ENDIF
C        ---------------------------------------------------------------
C        Rigorous reflection operator and far field.
C        ---------------------------------------------------------------
         CALL COMPUTE_REFLECTION_OPERATOR_AT_ANGLES_FROM_RGRID
     I      ( NXY, NFFT, LXY, K1, MREF,
     I        K0X, K0Y,
     I        X, Y, H, NX, NY, NZ,
     I        NOBS, KXOBS, KYOBS, KZOBS,
     I        R21GRID,
     O        R21OBS, INFO )
         IF (INFO .NE. 0) THEN
            WRITE(6,'(A,I6,A,I8)')
     &         'Rigorous R-operator failed, INFO = ',INFO,
     &         ', realization = ',ISRF
            STOP
         ENDIF

C        Align the fixed polar basis used by the spectral solver
C        with the requested azimuthal polarization basis.
         CALL ALIGN_FAR_FIELD_POLAR_BASIS
     I      ( K1, NOBS, K0X, K0Y, PHI0,
     I        KXOBS, KYOBS, PHIOBS,
     I        R21OBS )
C
         CALL COMPUTE_FAR_FIELD_AT_ANGLES_ONE
     I      ( K1, NOBS,
     I        THETAOBS, PHIOBS, COSTHETAOBS,
     I        R21OBS, ALPHAPOL, E0AMP,
     O        ASROBS, FROBS, INFO )
         IF (INFO .NE. 0) STOP 'Rigorous far field failed.'
C
C        Accumulate rigorous ensemble quantities.
C
         DO IOBS = 1,NOBS
            FSUM(1,IOBS) = FSUM(1,IOBS)+FROBS(1,IOBS)
            FSUM(2,IOBS) = FSUM(2,IOBS)+FROBS(2,IOBS)

            IFPHI_SUM(IOBS) = IFPHI_SUM(IOBS)
     &                      + CDABS(FROBS(1,IOBS))**2
            IFTHETA_SUM(IOBS) = IFTHETA_SUM(IOBS)
     &                        + CDABS(FROBS(2,IOBS))**2
            ITOT_SUM(IOBS) = ITOT_SUM(IOBS)
     &                     + CDABS(FROBS(1,IOBS))**2
     &                     + CDABS(FROBS(2,IOBS))**2
         END DO
C        Accumulate pointwise intensity moments on the angular cut.
         DO ICUT = 1,NCUT
            IOBS = NGRID+ICUT
            CALL UPDATE_INCIDENCE_CUT_MOMENTS
     I         ( NSRF_VALID, FROBS(1,IOBS),
     I           CUTMEAN(1,ICUT), CUTM2(1,ICUT) )
            CALL UPDATE_POLARIZED_CUT_MOMENTS
     I         ( NSRF_VALID, ASROBS(1,1,IOBS),
     I           FROBS(1,IOBS),
     I           AMEAN(1,1,ICUT), AM2(1,1,ICUT) )
            IF (COMPUTE_KIRCHHOFF) THEN
               CALL UPDATE_INCIDENCE_CUT_MOMENTS
     I            ( NSRF_VALID, FROBS_KA(1,IOBS),
     I              CUTMEAN(2,ICUT), CUTM2(2,ICUT) )
               CALL UPDATE_POLARIZED_CUT_MOMENTS
     I         ( NSRF_VALID, ASROBS_KA(1,1,IOBS),
     I           FROBS_KA(1,IOBS),
     I           AMEAN(1,2,ICUT), AM2(1,2,ICUT) )
            ENDIF
            IF (COMPUTE_SOLS) THEN
               CALL UPDATE_INCIDENCE_CUT_MOMENTS
     I            ( NSRF_VALID, FROBS_SOLS(1,IOBS),
     I              CUTMEAN(3,ICUT), CUTM2(3,ICUT) )
               CALL UPDATE_POLARIZED_CUT_MOMENTS
     I         ( NSRF_VALID, ASROBS_SOLS(1,1,IOBS),
     I           FROBS_SOLS(1,IOBS),
     I           AMEAN(1,3,ICUT), AM2(1,3,ICUT) )
            ENDIF
         END DO
         WRITE(6,'(A,I8,A,1PE14.6)')
     &      'Completed realization ',ISRF,
     &      ', R-equation residual = ',RESMAX
C        ---------------------------------------------------------------
C        Convergence test over ACCEPTED surface realizations.
C        ---------------------------------------------------------------
         IF (MOD(NSRF_VALID,NSRFSTP) .EQ. 0 .AND.
     &       NSRF_VALID .GT. NSRF_LASTCHK) THEN
C
            NCONVCHK = NCONVCHK+1
C
C           Rigorous ensemble-averaged total intensity.
C
            NUMCONV = 0.0D0
            DENCONV = 0.0D0
            DO IOBS = 1,NGRID
               CURAVG = ITOT_SUM(IOBS)/DBLE(NSRF_VALID)
               IF (NCONVCHK .GT. 1) THEN
                  OLDAVG = ITOT_OLD(IOBS)
                  NUMCONV = NUMCONV+(CURAVG-OLDAVG)**2
                  DENCONV = DENCONV+CURAVG**2
               ENDIF
               ITOT_OLD(IOBS) = CURAVG
            END DO
            IF (NCONVCHK .GT. 1) THEN
               IF (DENCONV .GT. 0.0D0) THEN
                  CONV_RIG = DSQRT(NUMCONV/DENCONV)
               ELSE
                  CONV_RIG = DSQRT(NUMCONV)
               ENDIF
            ELSE
               CONV_RIG = 1.0D100
            ENDIF
C
C           Kirchhoff ensemble, if enabled.
C
            IF (COMPUTE_KIRCHHOFF) THEN
               NUMCONV = 0.0D0
               DENCONV = 0.0D0
               DO IOBS = 1,NGRID
                  CURAVG = ITOT_SUM_KA(IOBS)/DBLE(NSRF_VALID)
                  IF (NCONVCHK .GT. 1) THEN
                     OLDAVG = ITOT_OLD_KA(IOBS)
                     NUMCONV = NUMCONV+(CURAVG-OLDAVG)**2
                     DENCONV = DENCONV+CURAVG**2
                  ENDIF
                  ITOT_OLD_KA(IOBS) = CURAVG
               END DO
               IF (NCONVCHK .GT. 1) THEN
                  IF (DENCONV .GT. 0.0D0) THEN
                     CONV_KA = DSQRT(NUMCONV/DENCONV)
                  ELSE
                     CONV_KA = DSQRT(NUMCONV)
                  ENDIF
               ELSE
                  CONV_KA = 1.0D100
               ENDIF
            ENDIF
C
C           SOLS ensemble, if enabled.
C
            IF (COMPUTE_SOLS) THEN
               NUMCONV = 0.0D0
               DENCONV = 0.0D0
               DO IOBS = 1,NGRID
                  CURAVG = ITOT_SUM_SOLS(IOBS)/DBLE(NSRF_VALID)
                  IF (NCONVCHK .GT. 1) THEN
                     OLDAVG = ITOT_OLD_SOLS(IOBS)
                     NUMCONV = NUMCONV+(CURAVG-OLDAVG)**2
                     DENCONV = DENCONV+CURAVG**2
                  ENDIF
                  ITOT_OLD_SOLS(IOBS) = CURAVG
               END DO
               IF (NCONVCHK .GT. 1) THEN
                  IF (DENCONV .GT. 0.0D0) THEN
                     CONV_SOLS = DSQRT(NUMCONV/DENCONV)
                  ELSE
                     CONV_SOLS = DSQRT(NUMCONV)
                  ENDIF
               ELSE
                  CONV_SOLS = 1.0D100
               ENDIF
            ENDIF
C
            WRITE(6,*)
            WRITE(6,'(A)')
     &         'SURFACE-REALIZATION CONVERGENCE CHECK'
            WRITE(6,'(A,I8)')
     &         'Accepted realizations = ',NSRF_VALID
            IF (NCONVCHK .EQ. 1) THEN
               WRITE(6,'(A)')
     &            'First checkpoint stored; no comparison yet.'
            ELSE
               WRITE(6,'(A,1PE16.8)')
     &            'Rigorous relative L2 change  = ',CONV_RIG
               IF (COMPUTE_KIRCHHOFF) THEN
                  WRITE(6,'(A,1PE16.8)')
     &               'Kirchhoff relative L2 change = ',CONV_KA
               ENDIF
               IF (COMPUTE_SOLS) THEN
                  WRITE(6,'(A,1PE16.8)')
     &               'SOLS relative L2 change     = ',CONV_SOLS
               ENDIF
               WRITE(6,'(A,1PE16.8)')
     &            'Required tolerance RTOL_SRF   = ',RTOL_SRF
            ENDIF
C
            CONVERGED_RIG = NCONVCHK .GT. 1 .AND.
     &                      CONV_RIG .LE. RTOL_SRF
            CONVERGED_KA = .TRUE.
            IF (COMPUTE_KIRCHHOFF) THEN
               CONVERGED_KA = NCONVCHK .GT. 1 .AND.
     &                        CONV_KA .LE. RTOL_SRF
            ENDIF
            CONVERGED_SOLS = .TRUE.
            IF (COMPUTE_SOLS) THEN
               CONVERGED_SOLS = NCONVCHK .GT. 1 .AND.
     &                           CONV_SOLS .LE. RTOL_SRF
            ENDIF
C
            ENSEMBLE_CONVERGED = CONVERGED_RIG .AND.
     &                           CONVERGED_KA .AND.
     &                           CONVERGED_SOLS
C           The global norm may be insensitive to weak backscattering.
C           Require a pointwise standard-error test for the rigorous
C           intensity at the exact backscattering direction as well.
            BACKERR = 1.0D100
            IF (NSRF_VALID .GT. 1 .AND.
     &          CUTMEAN(1,IBACK) .GT. 0.0D0) THEN
               CUTSE = DSQRT(DMAX1(0.0D0,CUTM2(1,IBACK))
     &                 /DBLE(NSRF_VALID-1)/DBLE(NSRF_VALID))
               BACKERR = CUTSE/CUTMEAN(1,IBACK)
            ENDIF
            WRITE(6,'(A,1PE16.8)')
     &         'Backscattering relative standard error = ',BACKERR
            ENSEMBLE_CONVERGED = ENSEMBLE_CONVERGED .AND.
     &         NSRF_VALID .GE. 10 .AND. BACKERR .LE. RTOL_SRF
            NSRF_LASTCHK = NSRF_VALID
C
            IF (ENSEMBLE_CONVERGED) THEN
               WRITE(6,'(A)')
     &            'Surface-realization ensemble has converged.'
               WRITE(6,'(A,I8)')
     &            'Stopping after accepted realizations = ',NSRF_VALID
               WRITE(6,*)
               EXIT
            ELSE IF (NCONVCHK .GT. 1) THEN
               WRITE(6,'(A)')
     &            'Surface-realization ensemble not yet converged.'
               WRITE(6,*)
            ENDIF
         ENDIF
c
      END DO !end surface realizations
C     ------------------------------------------------------------------
C                 END LOOP OVER SURFACE REALIZATIONS
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     &   'Requested surface realizations = ',NSRF
      WRITE(6,'(A,I8)')
     &   'Accepted surface realizations  = ',NSRF_VALID
      WRITE(6,'(A,I8)')
     &   'Rejected surface realizations  = ',NSRF_FAILED
C
      IF (NSRF_VALID .LE. 0) THEN
         WRITE(6,'(/,A)')
     &      'ERROR: NO VALID SURFACE REALIZATIONS REMAIN.'
         WRITE(6,'(A)')
     &      '       ALL R-OPERATOR EQUATION SOLUTIONS FAILED.'
         WRITE(6,'(A)')
     &      '       ENSEMBLE AVERAGES CANNOT BE COMPUTED.'
         STOP
      ENDIF
C     ------------------------------------------------------------------
C     Energy-conservation statistics.
C     Currently unreachable because CHECK_ENERGY=.FALSE. for the direct
C     reflection-equation implementation.
C     ------------------------------------------------------------------
      IF (CHECK_ENERGY) THEN
         WRITE(6,*)
         WRITE(6,'(A)')
     &      'ENERGY-CONSERVATION STATISTICS'
         WRITE(6,'(A)')
     &      '-----------------------------------------------'
         WRITE(6,'(A,1PE16.8)')
     &      'Mean error, polarization 1 = ',
     &      ERR1_SUM/DBLE(NSRF_VALID)
         WRITE(6,'(A,1PE16.8)')
     &      'Maximum error, polarization 1 = ',ERR1_MAX
         WRITE(6,'(A,1PE16.8)')
     &      'Mean error, polarization 2 = ',
     &      ERR2_SUM/DBLE(NSRF_VALID)
         WRITE(6,'(A,1PE16.8)')
     &      'Maximum error, polarization 2 = ',ERR2_MAX
         WRITE(6,'(A)')
     &      '-----------------------------------------------'
         WRITE(6,*)
      ENDIF
C     ------------------------------------------------------------------
C                       WRITE ENSEMBLE AVERAGES
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'WRITE ENSEMBLE-AVERAGED FAR-FIELD QUANTITIES'

C     --- rigorous ---
      CALL WRITE_POLARIZED_INCIDENCE_CUT
     I   ( 'R', NCUT, NSRF_VALID, CUTANG, PHI0,
     I     THETA0, LXY, AMEAN, AM2,
     I     COMPUTE_KIRCHHOFF, COMPUTE_SOLS,
     O     INFO )
      IF (INFO .NE. 0) STOP 'Writing polarized cut failed.'
C
      CALL WRITE_INCIDENCE_PLANE_CUT
     I   ( 'R', NCUT, NSRF_VALID, CUTANG, PHI0,
     I     IBACK, ISPEC, CUTMEAN, CUTM2,
     I     COMPUTE_KIRCHHOFF, COMPUTE_SOLS,
     O     INFO )
      IF (INFO .NE. 0) STOP 'Writing incidence-plane cut failed.'
C
      FILENAME = 'Results/FarFieldObservationGrid.dat'
      CALL WRITE_ENSEMBLE_AVERAGED_FAR_FIELD
     I   ( NTHETAOBS, NPHIOBS, NGRID, NSRF_VALID,
     I     THETAOBS, PHIOBS,
     I     IFPHI_SUM, IFTHETA_SUM, ITOT_SUM,
     I     FILENAME,
     O     INFO )
      IF (INFO .NE. 0) STOP 'Writing rigorous average failed.'

      CALL RUN_OPERATOR_PLOT(
     &      'FarFieldObservationGridPlot.plt',' ')

C     --- Kirchhoff ---
      IF (COMPUTE_KIRCHHOFF) THEN
         FILENAME = 'Results/FarFieldObservationGridKirchhoff.dat'
         CALL WRITE_ENSEMBLE_AVERAGED_FAR_FIELD
     I      ( NTHETAOBS, NPHIOBS, NGRID, NSRF_VALID,
     I        THETAOBS, PHIOBS,
     I        IFPHI_SUM_KA, IFTHETA_SUM_KA, ITOT_SUM_KA,
     I        FILENAME,
     O        INFO )
         IF (INFO .NE. 0) STOP 'Writing Kirchhoff average failed.'

         CALL RUN_OPERATOR_PLOT(
     &      'FarFieldObservationGridKirchhoffPlot.plt',' ')
      ENDIF

C     --- SOLS ---
      IF (COMPUTE_SOLS) THEN
         FILENAME = 'Results/FarFieldObservationGridSOLS.dat'
         CALL WRITE_ENSEMBLE_AVERAGED_FAR_FIELD
     I      ( NTHETAOBS, NPHIOBS, NGRID, NSRF_VALID,
     I        THETAOBS, PHIOBS,
     I        IFPHI_SUM_SOLS, IFTHETA_SUM_SOLS, ITOT_SUM_SOLS,
     I        FILENAME,
     O        INFO )
         IF (INFO .NE. 0) STOP 'Writing SOLS average failed.'

         CALL RUN_OPERATOR_PLOT(
     &      'FarFieldObservationGridSOLSPlot.plt',' ')
      ENDIF
C     ------------------------------------------------------------------
C                  MAXIMA OF ENSEMBLE-AVERAGED INTENSITY
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'MAXIMA OF ENSEMBLE-AVERAGED TOTAL FAR-FIELD INTENSITY'
      WRITE(6,'(A)')
     &   '-----------------------------------------------------'
C
C     --- rigorous solution ---
      IOBS_MAX = 1
      DO IOBS = 2,NOBS
         IF (ITOT_SUM(IOBS) .GT. ITOT_SUM(IOBS_MAX)) THEN
            IOBS_MAX = IOBS
         ENDIF
      END DO
C
      ITOT_MAX = ITOT_SUM(IOBS_MAX)/DBLE(NSRF_VALID)
      THETA_MAX_DEG = THETAOBS(IOBS_MAX)*180.0D0/PI
      PHI_MAX_DEG   = PHIOBS(IOBS_MAX)*180.0D0/PI
C
      WRITE(6,*)
      WRITE(6,'(A)') 'RIGOROUS METHOD'
      WRITE(6,'(A,1PE16.8)')
     &   'Maximum <|F_phi|^2+|F_theta|^2> = ',ITOT_MAX
      WRITE(6,'(A,F12.5,A)')
     &   'Position: THETA = ',THETA_MAX_DEG,' deg'
      WRITE(6,'(A,F12.5,A)')
     &   '          PHI   = ',PHI_MAX_DEG,' deg'
      WRITE(6,'(A,I8)')
     &   'Observation index IOBS = ',IOBS_MAX
C
C     --- Kirchhoff approximation ---
      IF (COMPUTE_KIRCHHOFF) THEN
         IOBS_MAX_KA = 1
         DO IOBS = 2,NOBS
            IF (ITOT_SUM_KA(IOBS) .GT.
     &          ITOT_SUM_KA(IOBS_MAX_KA)) THEN
               IOBS_MAX_KA = IOBS
            ENDIF
         END DO
C
         ITOT_MAX_KA = ITOT_SUM_KA(IOBS_MAX_KA)/DBLE(NSRF_VALID)
         THETA_MAX_DEG = THETAOBS(IOBS_MAX_KA)*180.0D0/PI
         PHI_MAX_DEG   = PHIOBS(IOBS_MAX_KA)*180.0D0/PI
C
         WRITE(6,*)
         WRITE(6,'(A)') 'KIRCHHOFF APPROXIMATION'
         WRITE(6,'(A,1PE16.8)')
     &      'Maximum <|F_phi|^2+|F_theta|^2> = ',ITOT_MAX_KA
         WRITE(6,'(A,F12.5,A)')
     &      'Position: THETA = ',THETA_MAX_DEG,' deg'
         WRITE(6,'(A,F12.5,A)')
     &      '          PHI   = ',PHI_MAX_DEG,' deg'
         WRITE(6,'(A,I8)')
     &      'Observation index IOBS = ',IOBS_MAX_KA
      ENDIF
C
C     --- second-order slope approximation ---
      IF (COMPUTE_SOLS) THEN
         IOBS_MAX_SOLS = 1
         DO IOBS = 2,NOBS
            IF (ITOT_SUM_SOLS(IOBS) .GT.
     &          ITOT_SUM_SOLS(IOBS_MAX_SOLS)) THEN
               IOBS_MAX_SOLS = IOBS
            ENDIF
         END DO
C
         ITOT_MAX_SOLS = ITOT_SUM_SOLS(IOBS_MAX_SOLS)/DBLE(NSRF_VALID)
         THETA_MAX_DEG = THETAOBS(IOBS_MAX_SOLS)*180.0D0/PI
         PHI_MAX_DEG   = PHIOBS(IOBS_MAX_SOLS)*180.0D0/PI
C
         WRITE(6,*)
         WRITE(6,'(A)') 'SECOND-ORDER SLOPE APPROXIMATION'
         WRITE(6,'(A,1PE16.8)')
     &      'Maximum <|F_phi|^2+|F_theta|^2> = ',
     &      ITOT_MAX_SOLS
         WRITE(6,'(A,F12.5,A)')
     &      'Position: THETA = ',THETA_MAX_DEG,' deg'
         WRITE(6,'(A,F12.5,A)')
     &      '          PHI   = ',PHI_MAX_DEG,' deg'
         WRITE(6,'(A,I8)')
     &      'Observation index IOBS = ',IOBS_MAX_SOLS
      ENDIF
C
      WRITE(6,*)
C     ------------------------------------------------------------------
C                          DEALLOCATION
C     ------------------------------------------------------------------
      IF (ALLOCATED(ITOT_OLD_SOLS))    DEALLOCATE(ITOT_OLD_SOLS)
      IF (ALLOCATED(FSUM_SOLS))        DEALLOCATE(FSUM_SOLS)
      IF (ALLOCATED(IFPHI_SUM_SOLS))   DEALLOCATE(IFPHI_SUM_SOLS)
      IF (ALLOCATED(IFTHETA_SUM_SOLS)) DEALLOCATE(IFTHETA_SUM_SOLS)
      IF (ALLOCATED(ITOT_SUM_SOLS))    DEALLOCATE(ITOT_SUM_SOLS)

      IF (ALLOCATED(ITOT_OLD_KA))    DEALLOCATE(ITOT_OLD_KA)
      IF (ALLOCATED(FSUM_KA))        DEALLOCATE(FSUM_KA)
      IF (ALLOCATED(IFPHI_SUM_KA))   DEALLOCATE(IFPHI_SUM_KA)
      IF (ALLOCATED(IFTHETA_SUM_KA)) DEALLOCATE(IFTHETA_SUM_KA)
      IF (ALLOCATED(ITOT_SUM_KA))    DEALLOCATE(ITOT_SUM_KA)

      IF (ALLOCATED(ITOT_OLD))    DEALLOCATE(ITOT_OLD)
      IF (ALLOCATED(FSUM))        DEALLOCATE(FSUM)
      IF (ALLOCATED(IFPHI_SUM))   DEALLOCATE(IFPHI_SUM)
      IF (ALLOCATED(IFTHETA_SUM)) DEALLOCATE(IFTHETA_SUM)
      IF (ALLOCATED(ITOT_SUM))    DEALLOCATE(ITOT_SUM)

      IF (ALLOCATED(FROBS_SOLS))  DEALLOCATE(FROBS_SOLS)
      IF (ALLOCATED(ASROBS_SOLS)) DEALLOCATE(ASROBS_SOLS)
      IF (ALLOCATED(R21_SOLS))    DEALLOCATE(R21_SOLS)

      IF (ALLOCATED(FROBS_KA))     DEALLOCATE(FROBS_KA)
      IF (ALLOCATED(ASROBS_KA))    DEALLOCATE(ASROBS_KA)
      IF (ALLOCATED(R21OBS_KA))    DEALLOCATE(R21OBS_KA)

      IF (ALLOCATED(FROBS))        DEALLOCATE(FROBS)
      IF (ALLOCATED(ASROBS))       DEALLOCATE(ASROBS)
      IF (ALLOCATED(R21OBS))       DEALLOCATE(R21OBS)

      IF (ALLOCATED(R21GRID)) DEALLOCATE(R21GRID)

      IF (ALLOCATED(KZOBS))       DEALLOCATE(KZOBS)
      IF (ALLOCATED(KYOBS))       DEALLOCATE(KYOBS)
      IF (ALLOCATED(KXOBS))       DEALLOCATE(KXOBS)
      IF (ALLOCATED(COSTHETAOBS)) DEALLOCATE(COSTHETAOBS)
      IF (ALLOCATED(PHIOBS))      DEALLOCATE(PHIOBS)
      IF (ALLOCATED(THETAOBS))    DEALLOCATE(THETAOBS)

      IF (ALLOCATED(NZ)) DEALLOCATE(NZ)
      IF (ALLOCATED(NY)) DEALLOCATE(NY)
      IF (ALLOCATED(NX)) DEALLOCATE(NX)
      IF (ALLOCATED(H))  DEALLOCATE(H)
      IF (ALLOCATED(Y))  DEALLOCATE(Y)
      IF (ALLOCATED(X))  DEALLOCATE(X)

      WRITE(6,*)
      WRITE(6,'(A,I8,A)')
     &   'Ensemble averages computed from ',NSRF_VALID,
     &   ' valid surface realizations.'
      WRITE(6,'(A,I8,A,I8)')
     &   'Rejected realizations = ',NSRF_FAILED,
     &   ' out of requested NSRF = ',NSRF
      WRITE(6,*)

      RETURN
      END
C     ******************************************************************
      SUBROUTINE ADJUST_LXY_AVOID_GRAZING_SHIFTED
     I          ( NFFT, K1, K0X, K0Y,
     I            LXY,
     O            ISTAT )
C     ------------------------------------------------------------------
C     Modify LXY, if necessary, before calling a matrix-free transition-
C     operator solver based on the shifted Fourier grid
C          KX(U) = K0X + U*DK,
C          KY(V) = K0Y + V*DK,
C          DK    = 2*PI/LXY,
C     so that no transverse Fourier mode of medium 1 is numerically
C     grazing.
C
C     Output:
C       ISTAT =  0 : original LXY accepted
C       ISTAT =  1 : LXY changed and accepted
C       ISTAT = -1 : invalid input
C       ISTAT = -2 : exact incident wave is not propagating
C       ISTAT = -3 : no acceptable LXY found in search interval
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
      INTEGER          NFFT, ISTAT
      INTEGER          NFH, U, V, NTRY, MAXTRY
      DOUBLE PRECISION K1, K0X, K0Y, LXY
      DOUBLE PRECISION PI, LXY0, LXYTRY
      DOUBLE PRECISION DK
      DOUBLE PRECISION KX1, KY1, KPERP2
      DOUBLE PRECISION RATIO, KZREL, KZRELMIN
      DOUBLE PRECISION K0PERP2
      DOUBLE PRECISION DLXY, KZSAFE
      LOGICAL          ACCEPT
C
      PARAMETER       ( PI =
     &  3.141592653589793238462643383279502884197D0 )
      PARAMETER       ( KZSAFE = 1.0D-5 )
      PARAMETER       ( MAXTRY = 1000 )
C     ------------------------------------------------------------------
C     Check input.
C     ------------------------------------------------------------------
      ISTAT = 0
C
      IF (NFFT .LT. 2 .OR. MOD(NFFT,2) .NE. 0 .OR.
     &    K1 .LE. 0.0D0 .OR. LXY .LE. 0.0D0) THEN
         ISTAT = -1
         RETURN
      ENDIF
      NFH = NFFT/2
C     ------------------------------------------------------------------
C     The exact incident transverse wave vector is independent of LXY
C     and must correspond to a propagating wave in medium 1.
C     ------------------------------------------------------------------
      K0PERP2 = K0X*K0X + K0Y*K0Y
      IF (K0PERP2 .GE. K1*K1) THEN
         ISTAT = -2
         RETURN
      ENDIF
      LXY0 = LXY
C     A relative perturbation preserves the dimensionless geometry
C     across wavelength units. Try the original cell first.
      DLXY = 1.0D-6*LXY0
C     ------------------------------------------------------------------
C     Test the requested LXY first, then increase it in steps DLXY.
C     ------------------------------------------------------------------
      DO NTRY = 0,MAXTRY
         LXYTRY = LXY0 + DLXY*DBLE(NTRY)
         DK     = 2.0D0*PI/LXYTRY
C
         ACCEPT   = .TRUE.
         KZRELMIN = 1.0D100
C
         DO V = -NFH,NFH-1
            DO U = -NFH,NFH-1
               KX1 = K0X + DBLE(U)*DK
               KY1 = K0Y + DBLE(V)*DK
               KPERP2 = KX1*KX1 + KY1*KY1
C
C              For real K1,
C                 |KZ1|/K1 = SQRT(ABS(1-KPERP2/K1**2))
C              for propagating as well as evanescent modes.
C
               RATIO = KPERP2/(K1*K1)
               KZREL = DSQRT(DABS(1.0D0-RATIO))
               KZRELMIN = DMIN1(KZRELMIN,KZREL)
               IF (KZREL .LE. KZSAFE) THEN
                  ACCEPT = .FALSE.
                  GO TO 100
               ENDIF
            END DO
         END DO
C
         IF (ACCEPT) THEN
            LXY = LXYTRY
            IF (NTRY .EQ. 0) THEN
               ISTAT = 0
            ELSE
               ISTAT = 1
            ENDIF
            WRITE(6,*)
            WRITE(6,'(A,1PE16.8)')
     &         'Original LXY                = ',LXY0
            WRITE(6,'(A,1PE16.8)')
     &         'Accepted LXY                = ',LXY
            WRITE(6,'(A,1PE16.8)')
     &         'LXY increment               = ',LXY-LXY0
            WRITE(6,'(A,1PE16.8)')
     &         'Minimum |KZ1|/K1 on grid    = ',KZRELMIN
            WRITE(6,*)
            RETURN
         ENDIF
C
  100    CONTINUE
      END DO
C     ------------------------------------------------------------------
C     No acceptable LXY was found.
C     ------------------------------------------------------------------
      LXY   = LXY0
      ISTAT = -3
      RETURN
      END
C     ******************************************************************
      SUBROUTINE WRITE_ENSEMBLE_AVERAGED_FAR_FIELD
     I          ( NTHETAOBS, NPHIOBS, NOBS, NSRF,
     I            THETAOBS, PHIOBS,
     I            IFPHI_SUM, IFTHETA_SUM, ITOT_SUM,
     I            FILENAME,
     O            INFO )
C     ------------------------------------------------------------------
C     Write ensemble-averaged far-field intensities
C
C     The quantities averaged over the NSRF surface realizations are
C
C        F1 = < |F_phi|^2 >,
C        F2 = < |F_theta|^2 >,
C        FT = < |F_phi|^2 + |F_theta|^2 >.
C
C     Two output files are created.
C
C     1. FILENAME
C
C        The three ensemble-averaged intensities are normalized
C        independently by their maxima and expressed in dB:
C
C          F1DB = 10*LOG10(F1/F1MAX),
C          F2DB = 10*LOG10(F2/F2MAX),
C          FTDB = 10*LOG10(FT/FTMAX).
C
C        Output columns:
C
C          1  PHI_DEG
C          2  THETA_DEG
C          3  P = SIN(THETA)*COS(PHI)
C          4  Q = SIN(THETA)*SIN(PHI)
C          5  normalized <|F_phi|^2>   [dB]
C          6  normalized <|F_theta|^2> [dB]
C          7  normalized total intensity [dB]
C
C        This is exactly the format expected by the original gnuplot
C        scripts.
C
C     2. FILENAME1
C
C        FILENAME1 is obtained by inserting 'Data' before '.dat'.
C        It contains the unnormalized ensemble-averaged intensities:
C
C          1  PHI_DEG
C          2  THETA_DEG
C          3  P
C          4  Q
C          5  <|F_phi|^2>
C          6  <|F_theta|^2>
C          7  <|F_phi|^2+|F_theta|^2>
C
C     A blank line separates consecutive constant-THETA scan lines.
C
C     For the rigorous file Results/FarFieldObservationGrid.dat, the
C     three maximum-location files used by FarFieldObservationGridPlot
C     are also rewritten from the ensemble-averaged intensities.
C     ------------------------------------------------------------------
      IMPLICIT NONE

C     --- arguments ---
      INTEGER          NTHETAOBS, NPHIOBS, NOBS, NSRF, INFO
      DOUBLE PRECISION THETAOBS(NOBS), PHIOBS(NOBS)
      DOUBLE PRECISION IFPHI_SUM(NOBS)
      DOUBLE PRECISION IFTHETA_SUM(NOBS)
      DOUBLE PRECISION ITOT_SUM(NOBS)
      CHARACTER*(*)    FILENAME

C     --- local integer variables ---
      INTEGER          ITHETA, IPHI, IOBS
      INTEGER          IOS, LF

C     --- local real variables ---
      DOUBLE PRECISION PI, RAD2DEG, EPS
      DOUBLE PRECISION THETA, PHI, THETADEG, PHIDEG
      DOUBLE PRECISION P, Q
      DOUBLE PRECISION F1, F2, FT
      DOUBLE PRECISION F1MAX, F2MAX, FTMAX
      DOUBLE PRECISION F1DB, F2DB, FTDB
      DOUBLE PRECISION PHI1, THETA1, P1, Q1
      DOUBLE PRECISION PHI2, THETA2, P2, Q2
      DOUBLE PRECISION PHIT, THETAT, PT, QT

C     --- local character variables ---
      CHARACTER*256    FILENAME1
      LOGICAL          WRITE_MAXIMUM_FILES

      PARAMETER       ( PI =
     &  3.141592653589793238462643383279502884197D0 )

      INFO    = 0
      RAD2DEG = 180.0D0/PI
      EPS     = 1.0D-20
C     ------------------------------------------------------------------
C     Check dimensions.
C     ------------------------------------------------------------------
      IF (NTHETAOBS .LT. 1 .OR. NPHIOBS .LT. 1) THEN
         INFO = -1
         RETURN
      ENDIF
      IF (NOBS .NE. NTHETAOBS*NPHIOBS) THEN
         INFO = -2
         RETURN
      ENDIF
      IF (NSRF .LE. 0) THEN
         INFO = -3
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Determine maxima of the ENSEMBLE-AVERAGED linear intensities.
C     ------------------------------------------------------------------
      F1MAX = -1.0D100
      F2MAX = -1.0D100
      FTMAX = -1.0D100

      PHI1   = 0.0D0
      THETA1 = 0.0D0
      P1     = 0.0D0
      Q1     = 0.0D0

      PHI2   = 0.0D0
      THETA2 = 0.0D0
      P2     = 0.0D0
      Q2     = 0.0D0

      PHIT   = 0.0D0
      THETAT = 0.0D0
      PT     = 0.0D0
      QT     = 0.0D0
c
      DO ITHETA = 1,NTHETAOBS
         DO IPHI = 1,NPHIOBS
            IOBS = ITHETA+(IPHI-1)*NTHETAOBS
            THETA = THETAOBS(IOBS)
            PHI   = PHIOBS(IOBS)
            THETADEG = THETA*RAD2DEG
            PHIDEG   = PHI*RAD2DEG
            P = DSIN(THETA)*DCOS(PHI)
            Q = DSIN(THETA)*DSIN(PHI)
            F1 = IFPHI_SUM(IOBS)/DBLE(NSRF)
            F2 = IFTHETA_SUM(IOBS)/DBLE(NSRF)
            FT = ITOT_SUM(IOBS)/DBLE(NSRF)
            F1 = DMAX1(F1,0.0D0)
            F2 = DMAX1(F2,0.0D0)
            FT = DMAX1(FT,0.0D0)
            IF (F1 .GT. F1MAX) THEN
               F1MAX  = F1
               PHI1   = PHIDEG
               THETA1 = THETADEG
               P1     = P
               Q1     = Q
            ENDIF
            IF (F2 .GT. F2MAX) THEN
               F2MAX  = F2
               PHI2   = PHIDEG
               THETA2 = THETADEG
               P2     = P
               Q2     = Q
            ENDIF
            IF (FT .GT. FTMAX) THEN
               FTMAX  = FT
               PHIT   = PHIDEG
               THETAT = THETADEG
               PT     = P
               QT     = Q
            ENDIF
         END DO
      END DO
      IF (F1MAX .LE. 0.0D0) F1MAX = 1.0D0
      IF (F2MAX .LE. 0.0D0) F2MAX = 1.0D0
      IF (FTMAX .LE. 0.0D0) FTMAX = 1.0D0
C     ------------------------------------------------------------------
C     Write normalized dB map in EXACT original plotting format.
C     ------------------------------------------------------------------
      OPEN(UNIT=44,FILE=TRIM(FILENAME),STATUS='UNKNOWN',
     &     IOSTAT=IOS)
      IF (IOS .NE. 0) THEN
         INFO = -5
         RETURN
      ENDIF
      WRITE(44,'(A)',IOSTAT=IOS)
     & '# Ensemble-averaged far-field map'
      IF (IOS .NE. 0) THEN
         INFO = -6
         CLOSE(44)
         RETURN
      ENDIF
      WRITE(44,'(A,I10)',IOSTAT=IOS)
     & '# Number of surface realizations = ',NSRF
      WRITE(44,'(A)',IOSTAT=IOS)
     & '# PHI_DEG THETA_DEG P Q F2PHI_DB F2THETA_DB F2TOTAL_DB'
      DO ITHETA = 1,NTHETAOBS
         DO IPHI = 1,NPHIOBS
            IOBS = ITHETA+(IPHI-1)*NTHETAOBS
            THETA = THETAOBS(IOBS)
            PHI   = PHIOBS(IOBS)
            THETADEG = THETA*RAD2DEG
            PHIDEG   = PHI*RAD2DEG
            P = DSIN(THETA)*DCOS(PHI)
            Q = DSIN(THETA)*DSIN(PHI)
            F1 = IFPHI_SUM(IOBS)/DBLE(NSRF)
            F2 = IFTHETA_SUM(IOBS)/DBLE(NSRF)
            FT = ITOT_SUM(IOBS)/DBLE(NSRF)
            F1 = DMAX1(F1,0.0D0)
            F2 = DMAX1(F2,0.0D0)
            FT = DMAX1(FT,0.0D0)
            F1DB = 10.0D0*DLOG10(DMAX1(F1/F1MAX,EPS))
            F2DB = 10.0D0*DLOG10(DMAX1(F2/F2MAX,EPS))
            FTDB = 10.0D0*DLOG10(DMAX1(FT/FTMAX,EPS))
            WRITE(44,'(7(1PE18.10,2X))',IOSTAT=IOS)
     &         PHIDEG, THETADEG, P, Q,
     &         F1DB, F2DB, FTDB
            IF (IOS .NE. 0) THEN
               INFO = -6
               CLOSE(44)
               RETURN
            ENDIF
         END DO
C
C        Blank line separating constant-THETA scan lines.
C
         WRITE(44,*,IOSTAT=IOS)

         IF (IOS .NE. 0) THEN
            INFO = -6
            CLOSE(44)
            RETURN
         ENDIF
      END DO
      CLOSE(44)
C     ------------------------------------------------------------------
C     Construct companion unnormalized-data filename.
C     ------------------------------------------------------------------
      LF = LEN_TRIM(FILENAME)
      IF (LF .LT. 5) THEN
         INFO = -7
         RETURN
      ENDIF
      IF (FILENAME(LF-3:LF) .NE. '.dat') THEN
         INFO = -7
         RETURN
      ENDIF
      FILENAME1 = FILENAME(1:LF-4)//'Data.dat'
C     ------------------------------------------------------------------
C     Write unnormalized ensemble-averaged linear intensities.
C     ------------------------------------------------------------------
      OPEN(UNIT=45,FILE=TRIM(FILENAME1),STATUS='UNKNOWN',
     &     IOSTAT=IOS)
      IF (IOS .NE. 0) THEN
         INFO = -5
         RETURN
      ENDIF
      WRITE(45,'(A)',IOSTAT=IOS)
     & '# Ensemble-averaged unnormalized far-field intensities'
      WRITE(45,'(A,I10)',IOSTAT=IOS)
     & '# Number of surface realizations = ',NSRF
      WRITE(45,'(A)',IOSTAT=IOS)
     & '# PHI_DEG THETA_DEG P Q F2PHI F2THETA F2TOTAL'
      DO ITHETA = 1,NTHETAOBS
         DO IPHI = 1,NPHIOBS
            IOBS = ITHETA+(IPHI-1)*NTHETAOBS
            THETA = THETAOBS(IOBS)
            PHI   = PHIOBS(IOBS)
            THETADEG = THETA*RAD2DEG
            PHIDEG   = PHI*RAD2DEG
            P = DSIN(THETA)*DCOS(PHI)
            Q = DSIN(THETA)*DSIN(PHI)
            F1 = DMAX1(IFPHI_SUM(IOBS)/DBLE(NSRF),0.0D0)
            F2 = DMAX1(IFTHETA_SUM(IOBS)/DBLE(NSRF),0.0D0)
            FT = DMAX1(ITOT_SUM(IOBS)/DBLE(NSRF),0.0D0)
            WRITE(45,'(7(1PE18.10,2X))',IOSTAT=IOS)
     &         PHIDEG, THETADEG, P, Q, F1, F2, FT
            IF (IOS .NE. 0) THEN
               INFO = -6
               CLOSE(45)
               RETURN
            ENDIF
         END DO
         WRITE(45,*,IOSTAT=IOS)
         IF (IOS .NE. 0) THEN
            INFO = -6
            CLOSE(45)
            RETURN
         ENDIF
      END DO
      CLOSE(45)
C     ------------------------------------------------------------------
C     Recreate the three maximum-location files used by the rigorous
C     gnuplot script.
C     ------------------------------------------------------------------
      WRITE_MAXIMUM_FILES = (TRIM(FILENAME) .EQ.
     &                    'Results/FarFieldObservationGrid.dat')
      IF (WRITE_MAXIMUM_FILES) THEN
         OPEN(UNIT=46,
     &      FILE='Results/FarFieldObservationGridMaximumPhi.dat',
     &      STATUS='UNKNOWN',IOSTAT=IOS)
         IF (IOS .NE. 0) THEN
            INFO = -8
            RETURN
         ENDIF
         WRITE(46,'(5(1PE18.10,2X))',IOSTAT=IOS)
     &      PHI1,THETA1,P1,Q1,F1MAX
         CLOSE(46)

         OPEN(UNIT=46,
     &      FILE='Results/FarFieldObservationGridMaximumTheta.dat',
     &      STATUS='UNKNOWN',IOSTAT=IOS)
         IF (IOS .NE. 0) THEN
            INFO = -8
            RETURN
         ENDIF
         WRITE(46,'(5(1PE18.10,2X))',IOSTAT=IOS)
     &      PHI2,THETA2,P2,Q2,F2MAX
         CLOSE(46)

         OPEN(UNIT=46,
     &      FILE='Results/FarFieldObservationGridMaximumTotal.dat',
     &      STATUS='UNKNOWN',IOSTAT=IOS)
         IF (IOS .NE. 0) THEN
            INFO = -8
            RETURN
         ENDIF
         WRITE(46,'(5(1PE18.10,2X))',IOSTAT=IOS)
     &      PHIT,THETAT,PT,QT,FTMAX
         CLOSE(46)
      ENDIF
C     ------------------------------------------------------------------
C     Print the names of all files written by this routine.
C     ------------------------------------------------------------------
      WRITE(6,'(/,A)')
     &   '------------------------------------------------------------'
      WRITE(6,'(A)')
     &   ' ENSEMBLE-AVERAGED FAR-FIELD DATA WRITTEN TO FILES'
      WRITE(6,'(A)')
     &   '------------------------------------------------------------'
      WRITE(6,'(A,A)')
     &   ' Normalized far-field data   : ',TRIM(FILENAME)
      WRITE(6,'(A,A)')
     &   ' Unnormalized far-field data : ',TRIM(FILENAME1)
      IF (WRITE_MAXIMUM_FILES) THEN
         WRITE(6,'(A,A)')
     &      ' Maximum F_phi data         : ',
     &      'Results/FarFieldObservationGridMaximumPhi.dat'
         WRITE(6,'(A,A)')
     &      ' Maximum F_theta data       : ',
     &      'Results/FarFieldObservationGridMaximumTheta.dat'
         WRITE(6,'(A,A)')
     &      ' Maximum total data         : ',
     &      'Results/FarFieldObservationGridMaximumTotal.dat'
      ENDIF
      WRITE(6,'(A)')
     &   '------------------------------------------------------------'

      INFO = 0
      RETURN
      END
C     ******************************************************************
      SUBROUTINE CHECK_ENERGY_CONSERVATION_SHIFTED
     I         ( NXY, NFFT, LXY, K1, MREF,
     I           K0X, K0Y,
     I           X, Y, H, NX, NY, NZ,
     I           T21,
     O           REF1, TRA1, ERR1,
     O           REF2, TRA2, ERR2,
     O           INFO )
C     ------------------------------------------------------------------
C     Check energy conservation for one realization of a NONABSORBING
C     rough surface.
C
C     The two independent incident polarization states are checked
C     separately:
C
C          polarization 1 : (1,0)
C          polarization 2 : (0,1)
C
C     For a lossless interface,
C
C          REF1 + TRA1 = 1,
C          REF2 + TRA2 = 1.
C
C     The corresponding absolute energy errors are
C
C          ERR1 = |1 - REF1 - TRA1|,
C          ERR2 = |1 - REF2 - TRA2|.
C
C     In addition, the off-diagonal energy defect and two norms of the
C     complete Hermitian defect matrix are printed. The original
C     output parameters are unchanged.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT, INFO
      DOUBLE PRECISION LXY, K1, K0X, K0Y
      DOUBLE PRECISION REF1, TRA1, ERR1
      DOUBLE PRECISION REF2, TRA2, ERR2
      COMPLEX*16       MREF
C
      DOUBLE PRECISION X(-NXY/2:NXY/2-1)
      DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
      DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                   -NXY/2:NXY/2-1)
      DOUBLE PRECISION NX(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NY(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NZ(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
C
      COMPLEX*16       T21(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
C     --- local variables ---
      INTEGER          NFH
      INTEGER          U, V, IOBS, NREF
      INTEGER          IERR
C
      DOUBLE PRECISION PI, DK, WEIGHT, WEIGHT2
      DOUBLE PRECISION MREAL, TOLM
      DOUBLE PRECISION K2
      DOUBLE PRECISION K0PERP2, K0Z
      DOUBLE PRECISION KX, KY, KPERP2
      DOUBLE PRECISION KZ1, KZ2
      DOUBLE PRECISION AMP2, ERRMAT, ERRMAX, D11, D22
      COMPLEX*16       OFF12
C
C     Arrays containing all propagating reflected Fourier channels.
C
      DOUBLE PRECISION, ALLOCATABLE :: KXREF(:)
      DOUBLE PRECISION, ALLOCATABLE :: KYREF(:)
      DOUBLE PRECISION, ALLOCATABLE :: KZREF(:)
      INTEGER, ALLOCATABLE :: UREF(:), VREF(:)
C
      COMPLEX*16, ALLOCATABLE :: R21REF(:,:,:)
C     ------------------------------------------------------------------
C     Initialize.
C     ------------------------------------------------------------------
      INFO = 0
      OFF12 = DCMPLX(0.0D0,0.0D0)
C
      REF1 = 0.0D0
      TRA1 = 0.0D0
      ERR1 = 0.0D0
C
      REF2 = 0.0D0
      TRA2 = 0.0D0
      ERR2 = 0.0D0
C
      PI     = DACOS(-1.0D0)
      NFH    = NFFT/2
      DK     = 2.0D0*PI/LXY
      WEIGHT = DK*DK
      WEIGHT2 = WEIGHT*WEIGHT
C     ------------------------------------------------------------------
C     This routine is valid only for a nonabsorbing medium 2.
C     ------------------------------------------------------------------
      TOLM = 1.0D-12
      IF (DABS(DIMAG(MREF)) .GT. TOLM) THEN
         INFO = -1
         WRITE(6,'(/,A)')
     &      'ENERGY CHECK ERROR: MREF is complex.'
         WRITE(6,'(A)')
     &      'Energy conservation R+T=1 is tested only for a'
         WRITE(6,'(A)')
     &      'nonabsorbing lower medium.'
         RETURN
      ENDIF
      MREAL = DBLE(MREF)
      IF (MREAL .LE. 0.0D0) THEN
         INFO = -2
         WRITE(6,'(/,A,1PE16.8)')
     &      'ENERGY CHECK ERROR: invalid real MREF = ',MREAL
         RETURN
      ENDIF
      K2 = MREAL*K1
C     ------------------------------------------------------------------
C     Incident longitudinal wave number.
C     ------------------------------------------------------------------
      K0PERP2 = K0X*K0X + K0Y*K0Y
      IF (K0PERP2 .GE. K1*K1) THEN
         INFO = -3
         WRITE(6,'(/,A)')
     &      'ENERGY CHECK ERROR: incident wave is not propagating.'
         RETURN
      ENDIF
      K0Z = DSQRT(K1*K1-K0PERP2)
C     ------------------------------------------------------------------
C     Count the propagating reflected modes.
C     ------------------------------------------------------------------
      NREF = 0
      DO V = -NFH,NFH-1
         KY = K0Y+DBLE(V)*DK
         DO U = -NFH,NFH-1
            KX = K0X+DBLE(U)*DK
            KPERP2 = KX*KX+KY*KY
            IF (KPERP2 .LT. K1*K1) THEN
               NREF = NREF+1
            ENDIF
         END DO
      END DO
      IF (NREF .LE. 0) THEN
         INFO = -4
         WRITE(6,'(/,A)')
     &      'ENERGY CHECK ERROR: no propagating reflected modes.'
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Store the physical wave vectors of all propagating reflected
C     Fourier channels.
C     ------------------------------------------------------------------
      ALLOCATE(KXREF(NREF),KYREF(NREF),KZREF(NREF),
     &         UREF(NREF),VREF(NREF),
     &         R21REF(2,2,NREF),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         WRITE(6,'(/,A)')
     &      'ENERGY CHECK ERROR: allocation failed.'
         RETURN
      ENDIF
      IOBS = 0
      DO V = -NFH,NFH-1
         KY = K0Y+DBLE(V)*DK
         DO U = -NFH,NFH-1
            KX = K0X+DBLE(U)*DK
            KPERP2 = KX*KX+KY*KY
            IF (KPERP2 .LT. K1*K1) THEN
               IOBS = IOBS+1
               KZ1 = DSQRT(K1*K1-KPERP2)
               KXREF(IOBS) = KX
               KYREF(IOBS) = KY
               KZREF(IOBS) = -KZ1
               UREF(IOBS)  = U
               VREF(IOBS)  = V
            ENDIF
         END DO
      END DO
C     ------------------------------------------------------------------
C     Compute R21 at exactly the propagating reflected Fourier
C     channels of the shifted spectral grid.
C     ------------------------------------------------------------------
      CALL COMPUTE_REFLECTION_OPERATOR_AT_ANGLES_FAST_SHIFTED
     I   ( NXY, NFFT, LXY, K1, MREF,
     I     K0X, K0Y,
     I     X, Y, H, NX, NY, NZ,
     I     NREF, KXREF, KYREF, KZREF,
     I     T21,
     O     R21REF, INFO )
      IF (INFO .NE. 0) THEN
         WRITE(6,'(/,A,I8)')
     &      'ENERGY CHECK: reflection operator failed, INFO = ',
     &      INFO
C
         DEALLOCATE(R21REF,UREF,VREF,KZREF,KYREF,KXREF)
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Reflected power.
C     ------------------------------------------------------------------
      DO IOBS = 1,NREF
         U = UREF(IOBS)
         V = VREF(IOBS)
         KZ1 = -KZREF(IOBS)
         AMP2 = CDABS(R21REF(1,1,IOBS))**2
     &        + CDABS(R21REF(2,1,IOBS))**2
         REF1 = REF1 + WEIGHT2*(KZ1/K0Z)*AMP2
         AMP2 = CDABS(R21REF(1,2,IOBS))**2
     &        + CDABS(R21REF(2,2,IOBS))**2
         REF2 = REF2 + WEIGHT2*(KZ1/K0Z)*AMP2
         OFF12 = OFF12 + WEIGHT2*(KZ1/K0Z)*
     &     (DCONJG(R21REF(1,1,IOBS))*R21REF(1,2,IOBS)
     &     +DCONJG(R21REF(2,1,IOBS))*R21REF(2,2,IOBS))
      END DO
C     ------------------------------------------------------------------
C     Transmitted power.
C     ------------------------------------------------------------------
      DO V = -NFH,NFH-1
         KY = K0Y+DBLE(V)*DK
         DO U = -NFH,NFH-1
            KX = K0X+DBLE(U)*DK
            KPERP2 = KX*KX+KY*KY
            IF (KPERP2 .LT. K2*K2) THEN
               KZ2 = DSQRT(K2*K2-KPERP2)
               AMP2 = CDABS(T21(1,1,U,V))**2
     &              + CDABS(T21(2,1,U,V))**2
               TRA1 = TRA1 + WEIGHT2*(KZ2/K0Z)*AMP2
               AMP2 = CDABS(T21(1,2,U,V))**2
     &              + CDABS(T21(2,2,U,V))**2
               TRA2 = TRA2 + WEIGHT2*(KZ2/K0Z)*AMP2
               OFF12 = OFF12 + WEIGHT2*(KZ2/K0Z)*
     &           (DCONJG(T21(1,1,U,V))*T21(1,2,U,V)
     &           +DCONJG(T21(2,1,U,V))*T21(2,2,U,V))
            ENDIF
         END DO
      END DO
C     ------------------------------------------------------------------
C     Energy-conservation errors.
C     ------------------------------------------------------------------
      ERR1 = DABS(1.0D0-REF1-TRA1)
      ERR2 = DABS(1.0D0-REF2-TRA2)
C     ------------------------------------------------------------------
C     Hermitian energy-defect matrix for arbitrary incident polarization.
C     ERRMAT is its normalized Frobenius norm; ERRMAX is its spectral
C     norm, i.e. the maximum absolute error over unit Jones vectors.
C     ------------------------------------------------------------------
      D11 = REF1+TRA1-1.0D0
      D22 = REF2+TRA2-1.0D0
      ERRMAT = DSQRT((D11**2+D22**2+2.0D0*CDABS(OFF12)**2)
     &               /2.0D0)
      ERRMAX = DABS(0.5D0*(D11+D22))+
     &         DSQRT((0.5D0*(D11-D22))**2+CDABS(OFF12)**2)
C     ------------------------------------------------------------------
C     Print results.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     &   '------------------------------------------------------------'
      WRITE(6,'(A)')
     &   'ENERGY CONSERVATION CHECK'
      WRITE(6,'(A)')
     &   '------------------------------------------------------------'
      WRITE(6,'(A,1PE16.8)')
     &   'Incident K0Z                         = ',K0Z
      WRITE(6,'(A,I8)')
     &   'Number of propagating reflected modes = ',NREF
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'Incident polarization 1'
      WRITE(6,'(A,1PE16.8)')
     &   '  Total reflected power      R1 = ',REF1
      WRITE(6,'(A,1PE16.8)')
     &   '  Total transmitted power    T1 = ',TRA1
      WRITE(6,'(A,1PE16.8)')
     &   '  R1 + T1                       = ',REF1+TRA1
      WRITE(6,'(A,1PE16.8)')
     &   '  Energy error |1-R1-T1|        = ',ERR1
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'Incident polarization 2'
      WRITE(6,'(A,1PE16.8)')
     &   '  Total reflected power      R2 = ',REF2
      WRITE(6,'(A,1PE16.8)')
     &   '  Total transmitted power    T2 = ',TRA2
      WRITE(6,'(A,1PE16.8)')
     &   '  R2 + T2                       = ',REF2+TRA2
      WRITE(6,'(A,1PE16.8)')
     &   '  Energy error |1-R2-T2|        = ',ERR2
      WRITE(6,*)
      WRITE(6,'(A,2(1PE16.8,1X))')
     &   '  Energy defect (1,2), Re/Im    = ',OFF12
      WRITE(6,'(A,1PE16.8)')
     &   '  Relative Frobenius error     = ',ERRMAT
      WRITE(6,'(A,1PE16.8)')
     &   '  Maximum polarization error   = ',ERRMAX
      WRITE(6,'(A)')
     &   '------------------------------------------------------------'
      WRITE(6,*)
C
      DEALLOCATE(R21REF,UREF,VREF,KZREF,KYREF,KXREF)
      INFO = 0
C
      RETURN
      END
C     ***********************************************************************
C
C
C
C                       AUXILIARY ROUTINES
C
C
C
C     ******************************************************************
      SUBROUTINE SELECT_SURFACE_GRID
     I         ( WAVELENGTH, CORRL, LXY, THETA0, NFFT_MAX,
     O           NXY, NFFT, NFFT_REQUIRED, INFO )
C     ------------------------------------------------------------------
C     Select the physical surface-grid size NXY, and the transition-operator
C     spectral-grid size NFFT.
C
C     The numerical parameters have different meanings:
C
C          NXY  : number of physical surface points per coordinate;
C
C          NFFT : number of transverse spectral modes per coordinate
C                 in the transition-operator calculation.
C
C     NXY and NFFT are independent discretization parameters.
C
C     THETA0 is specified in DEGREES.
C
C     Physical surface-grid criterion
C     -------------------------------
C          DX = LXY/NXY
C     is required to satisfy
C          DX <= WAVELENGTH/8
C     and
C          DX <= CORRL/3.
C
C     NXY is rounded upward to the next multiple of 8.
C
C     Spectral-grid criterion
C     -----------------------
C     The shifted transverse spectral grid has spacing
C          DK = 2*PI/LXY.
C     A conservative spectral half-width is estimated from
C          KPROP = K1*(1+SIN(THETA0))
C     and from the Gaussian roughness-spectrum cutoff
C          QC = (2/CORRL)*SQRT(LOG(1/EPS_SPEC)).
C     The required spectral width is
C          KREQ = MAX(KPROP,QC).
C     EPS_SPEC = 1.E-2 is used.
C
C     NFFT_REQUIRED is rounded upward to a multiple of 8.
C
C     The minimum value is NFFT = 32.
C
C     Machine-dependent limitation
C     ----------------------------
C     NFFT_MAX is specified by the calling program.
C
C     If NFFT_REQUIRED > NFFT_MAX, the calculation uses
C          NFFT = NFFT_MAX
C     and a warning is issued.
C
C     INFO = 0 : selected NFFT satisfies the automatic criterion.
C     INFO = 1 : NFFT_REQUIRED > NFFT_MAX
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER           NFFT_MAX
      INTEGER           NXY, NFFT, NFFT_REQUIRED, INFO
      DOUBLE PRECISION  WAVELENGTH, LXY, CORRL, THETA0
C
C     --- local variables ---
      INTEGER           NXY_REQUIRED
      INTEGER           MREQ
      DOUBLE PRECISION  PI
      DOUBLE PRECISION  THETA0_RAD
      DOUBLE PRECISION  K1, KPAR
      DOUBLE PRECISION  DX, DK
      DOUBLE PRECISION  DXMAX
      DOUBLE PRECISION  XREQ
      DOUBLE PRECISION  KPROP, QC, KREQ
      DOUBLE PRECISION  EPS_SPEC
      DOUBLE PRECISION  NLAMBDA, NCORR
      DOUBLE PRECISION  PPLAMBDA, PPCORR
      DOUBLE PRECISION  KSPAN
C
C     --- numerical parameters ---
      DOUBLE PRECISION  NPOINT_LAMBDA
      DOUBLE PRECISION  NPOINT_CORR
C
      PARAMETER        ( NPOINT_LAMBDA  =  8.D0 )
      PARAMETER        ( NPOINT_CORR    =  3.D0 )
      PARAMETER        ( EPS_SPEC       =  1.D-2 )
C
      PI = DACOS(-1.D0)
      INFO = 0
C     ------------------------------------------------------------------
C     Check input parameters.
C     ------------------------------------------------------------------
      IF ( WAVELENGTH .LE. 0.D0 ) THEN
         WRITE(*,'(/,A)')
     &   'SELECT_SURFACE_GRID: WAVELENGTH MUST BE POSITIVE.'
         STOP
      ENDIF
      IF ( CORRL .LE. 0.D0 ) THEN
         WRITE(*,'(/,A)')
     &   'SELECT_SURFACE_GRID: CORRL MUST BE POSITIVE.'
         STOP
      ENDIF
      IF ( THETA0 .LT. 0.D0 .OR. THETA0 .GE. 90.D0 ) THEN
         WRITE(*,'(/,A)')
     &   'SELECT_SURFACE_GRID: THETA0 MUST BE IN [0,90) DEG.'
         STOP
      ENDIF
C
      THETA0_RAD = THETA0*PI/180.D0
      K1 = 2.D0*PI/WAVELENGTH
C     ------------------------------------------------------------------
C     Required physical surface-grid size NXY_REQUIRED.
C     Impose
C             DX <= WAVELENGTH/8
C     and
C             DX <= CORRL/3.
C     ------------------------------------------------------------------
      DXMAX = DMIN1( WAVELENGTH/NPOINT_LAMBDA,CORRL/NPOINT_CORR )
      XREQ = LXY/DXMAX
      NXY_REQUIRED = INT(XREQ)
      IF ( DBLE(NXY_REQUIRED) .LT. XREQ ) THEN
         NXY_REQUIRED = NXY_REQUIRED + 1
      ENDIF
C     ------------------------------------------------------------------
C     Spectral spacing.
C     ------------------------------------------------------------------
      DK = 2.D0*PI/LXY
C     ------------------------------------------------------------------
C     Estimate required spectral range.
C     ------------------------------------------------------------------
      KPAR  = K1*DSIN(THETA0_RAD)
      KPROP = K1 + KPAR
C
C     Gaussian surface-spectrum cutoff:
C        EXP[-CORRL**2 * Q**2 / 4] = EPS_SPEC.
C
      QC = (2.D0/CORRL)*DSQRT(DLOG(1.D0/EPS_SPEC))
C
      KREQ = DMAX1(KPROP,QC)
C     ------------------------------------------------------------------
C     For the grid
C          U = -NFFT/2,...,NFFT/2-1
C     the smaller of the two spectral half-widths is
C          (NFFT/2-1)*DK.
C     Therefore require
C          (NFFT/2-1)*DK >= KREQ.
C     ------------------------------------------------------------------
      XREQ = KREQ/DK
      MREQ = INT(XREQ)
      IF ( DBLE(MREQ) .LT. XREQ ) THEN
         MREQ = MREQ + 1
      ENDIF
      NFFT_REQUIRED = 2*(MREQ+1)
C
C     Minimum spectral grid.
C
      IF ( NFFT_REQUIRED .LT. 32 ) NFFT_REQUIRED = 32
C
C     Round upward to next multiple of 8.
C
      NFFT_REQUIRED = 8*((NFFT_REQUIRED+7)/8)
C     ------------------------------------------------------------------
C     Apply machine-dependent computational limit.
C     ------------------------------------------------------------------
      IF ( NFFT_REQUIRED .LE. NFFT_MAX ) THEN
         NFFT = NFFT_REQUIRED
         INFO = 0
      ELSE
         NFFT = NFFT_MAX
         INFO = 1
      ENDIF
C     ------------------------------------------------------------------
C     Select physical surface-grid size NXY.
C     ------------------------------------------------------------------
      NXY = 8*((NXY_REQUIRED+7)/8)
      NXY = MAX( NXY, 2*NFFT )
C
      DX = LXY/DBLE(NXY)
C     ------------------------------------------------------------------
C     Diagnostics.
C     ------------------------------------------------------------------
      NLAMBDA = LXY/WAVELENGTH
      NCORR   = LXY/CORRL
C
      PPLAMBDA = WAVELENGTH/DX
      PPCORR   = CORRL/DX
C
C     Actual smaller spectral half-width.
C
      KSPAN = (DBLE(NFFT)/2.D0-1.D0)*DK
C
      WRITE(*,*)
      WRITE(*,'(A)')
     &' AUTOMATIC ROUGH-SURFACE GRID SELECTION'
      WRITE(*,'(A)')
     &'---------------------------------------'
      WRITE(*,'(A,1PE13.5)')
     &     ' Wavelength                         = ',WAVELENGTH
      WRITE(*,'(A,1PE13.5)')
     &     ' Correlation length                 = ',CORRL
      WRITE(*,'(A,F10.3)')
     &     ' Incident zenith angle [deg]        = ',THETA0
C
      WRITE(*,'(A,1PE13.5)')
     &     ' Selected domain length LXY         = ',LXY
      WRITE(*,'(A,F10.3)')
     &     ' Number of wavelengths in LXY       = ',NLAMBDA
      WRITE(*,'(A,F10.3)')
     &     ' Number of correlation lengths      = ',NCORR
C
      WRITE(*,'(A,I8)')
     &     ' Selected surface-grid size NXY     = ',NXY
      WRITE(*,'(A,1PE13.5)')
     &     ' Surface grid spacing DX            = ',DX
      WRITE(*,'(A,F10.3)')
     &     ' Grid points per wavelength         = ',PPLAMBDA
      WRITE(*,'(A,F10.3)')
     &     ' Grid points per correlation length = ',PPCORR
C
      WRITE(*,'(A,1PE13.5)')
     &     ' Spectral spacing DK                = ',DK
      WRITE(*,'(A,1PE13.5)')
     &     ' Propagating-sector requirement     = ',KPROP
      WRITE(*,'(A,1PE13.5)')
     &     ' Roughness-spectrum cutoff QC       = ',QC
      WRITE(*,'(A,1PE13.5)')
     &     ' Required spectral half-width       = ',KREQ
C
      WRITE(*,'(A,I8)')
     &     ' Recommended NFFT                   = ',NFFT_REQUIRED
      WRITE(*,'(A,I8)')
     &     ' Machine limit NFFT_MAX             = ',NFFT_MAX
      WRITE(*,'(A,I8)')
     &     ' Selected NFFT                      = ',NFFT
      WRITE(*,'(A,1PE13.5)')
     &     ' Actual spectral half-width         = ',KSPAN
C     ------------------------------------------------------------------
C     Warnings.
C     ------------------------------------------------------------------
      IF ( INFO .EQ. 0 ) THEN
         WRITE(*,'(/,A)')
     &   ' AUTOMATIC GRID CRITERIA ARE SATISFIED.'
      ELSE IF ( INFO .EQ. 1 ) THEN
         WRITE(*,'(/,A)')
     &   ' WARNING: RECOMMENDED NFFT EXCEEDS NFFT_MAX.'
         WRITE(*,'(A,I8)')
     &   '          RECOMMENDED NFFT = ',NFFT_REQUIRED
         WRITE(*,'(A,I8)')
     &   '          NFFT USED        = ',NFFT
      ENDIF
C
      RETURN
      END
C     *************************************************************************
C
C
C                       Selection of NXY and NFFT
C
C
C
C     *************************************************************************
      SUBROUTINE AUTO_CHOOSE_NXY_NFFT_SHIFTED
     I         ( LXY, WAVELENGTH, MREF, SIGMAH, CORRL, THETA0, PHI0,
     O           NXY_CHOSEN, NFFT_CHOSEN, INFO )
C     Preserve the original explicitly callable radian interface.
      IMPLICIT NONE
      REAL*8 LXY,WAVELENGTH,SIGMAH,CORRL,THETA0,PHI0
      COMPLEX*16 MREF
      INTEGER NXY_CHOSEN,NFFT_CHOSEN,INFO
      CALL AUTO_CHOOSE_SHIFTED_GRID_RAD
     I   ( LXY,WAVELENGTH,MREF,SIGMAH,CORRL,THETA0,PHI0,512,256,
     O     NXY_CHOSEN,NFFT_CHOSEN,INFO )
      END
C     ******************************************************************
      SUBROUTINE AUTO_CHOOSE_SHIFTED_GRID_RAD
     I         ( LXY, WAVELENGTH, MREF, SIGMAH, CORRL, THETA0, PHI0,
     I           NXYMAX, NFFT_LIMIT,
     O           NXY_CHOSEN, NFFT_CHOSEN, INFO )
C     -------------------------------------------------------------------------
C     AUTO_CHOOSE_NXY_SHIFTED
C     chooses the smallest nested NXY (multiple of 4) whose selected
C     scalar surface integrals I(q,gamma) agree with the finest supplied
C     NXYMAX grid to a prescribed hard-coded tolerance.
C
C     AUTO_CHOOSE_NFFT_SHIFTED
C     chooses NFFT from multiples of 4 by monitoring one selected row of
C     Q++: the k-space row norm, its relative increment, and its outer
C     spectral-tail fraction.  The row is computed only once on NFFTMAX.
C     -------------------------------------------------------------------------
      IMPLICIT NONE
      REAL*8  LXY, WAVELENGTH, SIGMAH, CORRL, THETA0, PHI0
      COMPLEX*16 MREF
C
      INTEGER NXY_CHOSEN, NFFT_CHOSEN, INFO
C
C     --- local variables ---
      INTEGER NFFTMAX, NFFT_LIMIT, NXYMAX, ISEED, INFO1, INFO2
      REAL*8  PI, K1, K0X, K0Y
      REAL*8, ALLOCATABLE :: X(:), Y(:)
      REAL*8, ALLOCATABLE :: H(:,:)
      REAL*8, ALLOCATABLE :: NX(:,:), NY(:,:), NZ(:,:)
c
      DOUBLE PRECISION  DX, DK
      DOUBLE PRECISION  NLAMBDA, NCORR
      DOUBLE PRECISION  PPLAMBDA, PPCORR
      DOUBLE PRECISION  NPOINT_LAMBDA, NPOINT_CORR
      DOUBLE PRECISION  NPOINT_CORR_COARSE
      PARAMETER        ( NPOINT_LAMBDA      =  6.D0 )
      PARAMETER        ( NPOINT_CORR        =  6.D0 )
      PARAMETER        ( NPOINT_CORR_COARSE =  4.D0 )

      WRITE(6,*)
      WRITE(6,'(A)') 'SPATIAL AND FOURIER GRID POINTS NXY AND NFFT'
      WRITE(6,'(A)') '--------------------------------------------'

      INFO = 0
C
      PI = DACOS(-1.D0)
C     Keep spectral trial sizes on the four-mode grid and within the
C     spatial sampling budget used by the ensemble drivers.
      NFFTMAX = 4*(MIN(NFFT_LIMIT,NXYMAX/2)/4)
      IF (MOD(NXYMAX,2) .NE. 0 .OR. NFFTMAX .LT. 32) THEN
         INFO = -1
         RETURN
      ENDIF
      K1      = 2.0D0*PI/WAVELENGTH
      ISEED   = 13579
      K0X = K1*DSIN(THETA0)*DCOS(PHI0)
      K0Y = K1*DSIN(THETA0)*DSIN(PHI0)
C
      ALLOCATE( X(-NXYMAX/2:NXYMAX/2-1), Y(-NXYMAX/2:NXYMAX/2-1),
     &          H(-NXYMAX/2:NXYMAX/2-1, -NXYMAX/2:NXYMAX/2-1) )
      ALLOCATE(NX(-NXYMAX/2:NXYMAX/2-1,-NXYMAX/2:NXYMAX/2-1))
      ALLOCATE(NY(-NXYMAX/2:NXYMAX/2-1,-NXYMAX/2:NXYMAX/2-1))
      ALLOCATE(NZ(-NXYMAX/2:NXYMAX/2-1,-NXYMAX/2:NXYMAX/2-1))
      WRITE(6,'(A)') '- Generate Gaussian surface'
      CALL GENERATE_GAUSSIAN_SURFACE
     I   ( NXYMAX, LXY, SIGMAH, CORRL, ISEED,
     O     X, Y, H, NX, NY, NZ )
C
      WRITE(6,'(A)') '- Selection of NXY'
      CALL AUTO_CHOOSE_NXY_SHIFTED
     I   ( NXYMAX, LXY, K1, MREF, K0X, K0Y, X, Y, H,
     O     NXY_CHOSEN, INFO1 )
      IF (INFO1 .LT. 0) THEN
         INFO = INFO1
         RETURN
      ENDIF

C     Use the finest surface grid here.  This isolates the NFFT test from
C     NXY quadrature errors.
C
      WRITE(6,'(A)') '- Selection of NFFT'
      CALL AUTO_CHOOSE_NFFT_SHIFTED
     I   ( NXYMAX, NFFTMAX, LXY, K1, MREF, K0X, K0Y, X, Y, H,
     O     NFFT_CHOSEN, INFO2 )
      IF (INFO2 .LT. 0) THEN
         INFO = INFO2
         RETURN
      ENDIF
C
C     Recompute NXY_CHOSEN
C
      IF( NXY_CHOSEN .LT. 2*NFFT_CHOSEN ) NXY_CHOSEN = 2*NFFT_CHOSEN
C
C     INFO flag
C
      IF (INFO1 .GT. 0 .OR. INFO2 .GT. 0) INFO = 1
C     ------------------------------------------------------------------
C     Spatial and spectral resolutions.
C        DX is determined by the physical surface grid NXY.
C        DK is determined by the physical domain LXY.
C     ------------------------------------------------------------------
      DX = LXY / DBLE(NXY_CHOSEN)
      DK = 2.D0 * PI / LXY
C
      NLAMBDA = LXY / WAVELENGTH
      NCORR   = LXY / CORRL
C
      PPLAMBDA = WAVELENGTH / DX
      PPCORR   = CORRL / DX
C     ------------------------------------------------------------------
C     Print the selected computational grid.
C     ------------------------------------------------------------------
      WRITE(*,*)
      WRITE(*,'(A)')
     &' ROUGH-SURFACE COMPUTATIONAL GRID'
      WRITE(*,'(A)')
     &'---------------------------------'
      WRITE(*,'(A,1PE13.5)')
     &     ' Wavelength                         = ',WAVELENGTH
      WRITE(*,'(A,1PE13.5)')
     &     ' Correlation length                 = ',CORRL
      WRITE(*,'(A,1PE13.5)')
     &     ' Selected domain length LXY         = ',LXY
      WRITE(*,'(A,I8)')
     &     ' Surface-grid size NXY              = ',NXY_CHOSEN
      WRITE(*,'(A,I8)')
     &     ' Spectral-grid size NFFT            = ',NFFT_CHOSEN
      WRITE(*,'(A,1PE13.5)')
     &     ' Surface grid spacing DX            = ',DX
      WRITE(*,'(A,1PE13.5)')
     &     ' Spectral grid spacing DK           = ',DK
      WRITE(*,'(A,F10.3)')
     &     ' Number of wavelengths in LXY       = ',NLAMBDA
      WRITE(*,'(A,F10.3)')
     &     ' Number of correlation lengths      = ',NCORR
      WRITE(*,'(A,F10.3)')
     &     ' Grid points per wavelength         = ',PPLAMBDA
      WRITE(*,'(A,F10.3)')
     &     ' Grid points per correlation length = ',PPCORR
C     ------------------------------------------------------------------
C     Surface-resolution diagnostics.
C     ------------------------------------------------------------------
      IF ( PPLAMBDA .GE. NPOINT_LAMBDA .AND.
     &     PPCORR   .GE. NPOINT_CORR ) THEN
         WRITE(*,'(/,A)')
     &   ' GRID SATISFIES THE NOMINAL SURFACE-RESOLUTION CRITERIA.'
      ELSE
         WRITE(*,'(/,A)')
     &   ' WARNING: NOMINAL SURFACE-RESOLUTION CRITERIA'
         WRITE(*,'(A)')
     &   '          ARE NOT SATISFIED.'
         IF ( PPLAMBDA .LT. NPOINT_LAMBDA ) THEN
            WRITE(*,'(A,F8.3,A,F6.1)')
     &      '          POINTS PER WAVELENGTH = ',PPLAMBDA,
     &      '  REQUIRED = ',NPOINT_LAMBDA
         ENDIF
         IF ( PPCORR .LT. NPOINT_CORR ) THEN
            WRITE(*,'(A,F8.3,A,F6.1)')
     &      '          POINTS PER CORRL       = ',PPCORR,
     &      '  REQUIRED = ',NPOINT_CORR
         ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Additional warning for a poorly represented correlation length.
C     ------------------------------------------------------------------
      IF ( PPCORR .LT. NPOINT_CORR_COARSE ) THEN
         WRITE(*,'(/,A)')
     &   ' WARNING: CORRELATION LENGTH IS VERY POORLY RESOLVED.'
         WRITE(*,'(A,F8.3)')
     &   '          POINTS PER CORRELATION LENGTH = ',PPCORR
         WRITE(*,'(A)')
     &   '          THIS NXY IS NOT RECOMMENDED EVEN FOR A'
         WRITE(*,'(A)')
     &   '          COARSE-GRID SENSITIVITY CALCULATION.'
      ENDIF
C
      DEALLOCATE( X, Y, H, NX, NY, NZ )
      RETURN
      END
C     *************************************************************************
      SUBROUTINE AUTO_CHOOSE_NXY_SHIFTED
     I        ( NXYMAX, LXY, K1, MREF, K0X, K0Y, X, Y, H,
     O          NXY_CHOSEN, INFO )
      IMPLICIT NONE

C     --- arguments ---
      INTEGER NXYMAX,NXY_CHOSEN,INFO
      REAL*8 LXY,K1,K0X,K0Y
      REAL*8 X(-NXYMAX/2:NXYMAX/2-1)
      REAL*8 Y(-NXYMAX/2:NXYMAX/2-1)
      REAL*8 H(-NXYMAX/2:NXYMAX/2-1,
     &         -NXYMAX/2:NXYMAX/2-1)
      COMPLEX*16 MREF

C     --- hard-coded diagnostic mode pairs ---
      INTEGER NPAIR
      PARAMETER (NPAIR=8)
      INTEGER U1(NPAIR),V1(NPAIR),U2(NPAIR),V2(NPAIR)
      DATA U1 / 0, 0, 0, 0, 2, 0, 0,-4 /
      DATA V1 / 0, 0, 0, 0, 0, 0, 0, 2 /
      DATA U2 / 0, 2, 4, 4, 6, 8, 8, 4 /
      DATA V2 / 0, 0, 0, 4, 2, 0, 8,-2 /

C     --- hard-coded control parameters ---
      INTEGER NXY_MIN,NXY_MULT
      PARAMETER (NXY_MIN=16,NXY_MULT=4)
      REAL*8 TOL_NXY,REF_FLOOR
      PARAMETER (TOL_NXY=1.0D-3,REF_FLOOR=1.0D-3)
      CHARACTER*72 FILENAME

C     --- local variables ---
      INTEGER IP,IBR,NCAND,ISTEP,ISTAT,NPASS
      REAL*8 PI,DK,QX,QY,DEN,ERR,MAXERR,RMSERR,SUMERR
      REAL*8 ABSERR,MAXABSERR
      REAL*8 KX1,KY1,KX2,KY2
      COMPLEX*16 K2,K1Z,K2Z,GAMMA,IVAL
      COMPLEX*16 IREF(NPAIR,2)
      LOGICAL PRINTINFO, FOUND

      PRINTINFO = .FALSE.
      FILENAME = 'Results/NXYAutoChoice.dat'

      INFO = 0
      NXY_CHOSEN = NXYMAX
      FOUND = .FALSE.

      IF (NXYMAX .LT. NXY_MIN) THEN
         INFO = -1
         RETURN
      ENDIF
      IF (MOD(NXYMAX,2) .NE. 0) THEN
         INFO = -2
         RETURN
      ENDIF
C
      PI = DACOS(-1.0D0)
      DK = 2.0D0*PI/LXY
      K2 = MREF*K1
C     ---------------------------------------------------------------
C     Reference values on the finest supplied surface grid.
C     ---------------------------------------------------------------
      DO IP=1,NPAIR
         KX1 = K0X+DBLE(U1(IP))*DK
         KY1 = K0Y+DBLE(V1(IP))*DK
         KX2 = K0X+DBLE(U2(IP))*DK
         KY2 = K0Y+DBLE(V2(IP))*DK
         CALL OUTGOING_KZ(DCMPLX(K1,0.0D0),KX1,KY1,K1Z)
         CALL OUTGOING_KZ(K2,KX2,KY2,K2Z)
         QX = DBLE(U2(IP)-U1(IP))*DK
         QY = DBLE(V2(IP)-V1(IP))*DK
         DO IBR=1,2
            IF (IBR .EQ. 1) THEN
               GAMMA = K2Z-K1Z
            ELSE
               GAMMA = K2Z+K1Z
            ENDIF
            CALL COMPUTE_I_STRIDE
     I           ( NXYMAX,LXY,X,Y,H,QX,QY,GAMMA,1,
     O             IREF(IP,IBR),ISTAT )
            IF (ISTAT .NE. 0) THEN
               INFO = -10-ISTAT
               RETURN
            ENDIF
         END DO
      END DO
C
      OPEN(UNIT=91,FILE=FILENAME,STATUS='UNKNOWN',IOSTAT=ISTAT)
      IF (ISTAT .NE. 0) THEN
         INFO = -20
         RETURN
      ENDIF
      WRITE(91,'(A)') '# Automatic NXY choice from scalar I(q,gamma)'
      WRITE(91,'(A,I8)') '# finest NXYMAX = ',NXYMAX
      WRITE(91,'(A,1PE18.10)') '# LXY = ',LXY
      WRITE(91,'(A,1PE18.10)') '# DK  = ',DK
      WRITE(91,'(A,2(1X,ES20.12))') '# K0X/K1 and K0Y/K1 = ',
     &     K0X/K1,K0Y/K1
      WRITE(91,'(A,1PE18.10)') '# tolerance = ',TOL_NXY
      WRITE(91,'(A)')
     & '# NXY stride max_scaled_err rms_scaled_err max_abs_err_over_A'
C     ---------------------------------------------------------------
C     Scan all nested subgrids whose size is a multiple of 4.
C     A candidate NCAND is admissible when NCAND divides NXYMAX.
C     ---------------------------------------------------------------
      NPASS = 0
      DO NCAND=NXY_MIN,NXYMAX,NXY_MULT
         IF (MOD(NXYMAX,NCAND) .NE. 0) GOTO 110
         ISTEP = NXYMAX/NCAND
         MAXERR = 0.0D0
         MAXABSERR = 0.0D0
         SUMERR = 0.0D0
         DO IP=1,NPAIR
            KX1 = K0X+DBLE(U1(IP))*DK
            KY1 = K0Y+DBLE(V1(IP))*DK
            KX2 = K0X+DBLE(U2(IP))*DK
            KY2 = K0Y+DBLE(V2(IP))*DK
            CALL OUTGOING_KZ(DCMPLX(K1,0.0D0),KX1,KY1,K1Z)
            CALL OUTGOING_KZ(K2,KX2,KY2,K2Z)
            QX = DBLE(U2(IP)-U1(IP))*DK
            QY = DBLE(V2(IP)-V1(IP))*DK
            DO IBR=1,2
               IF (IBR .EQ. 1) THEN
                  GAMMA = K2Z-K1Z
               ELSE
                  GAMMA = K2Z+K1Z
               ENDIF
               CALL COMPUTE_I_STRIDE
     I              ( NXYMAX,LXY,X,Y,H,QX,QY,GAMMA,ISTEP,
     O                IVAL,ISTAT )
               IF (ISTAT .NE. 0) THEN
                  CLOSE(91)
                  INFO = -30-ISTAT
                  RETURN
               ENDIF
C
C              Scaled relative error.  The floor prevents a nearly zero
C              reference integral from controlling the automatic choice.
C
               DEN = DMAX1(CDABS(IREF(IP,IBR)),
     &                     REF_FLOOR*LXY*LXY)
               ERR = CDABS(IVAL-IREF(IP,IBR))/DEN
               ABSERR = CDABS(IVAL-IREF(IP,IBR))/(LXY*LXY)
C
               MAXERR = DMAX1(MAXERR,ERR)
               MAXABSERR = DMAX1(MAXABSERR,ABSERR)
               SUMERR = SUMERR+ERR*ERR
            END DO
         END DO
         RMSERR = DSQRT(SUMERR/DBLE(2*NPAIR))
         WRITE(91,'(2I8,3(1X,1PE18.10))')
     &        NCAND,ISTEP,MAXERR,RMSERR,MAXABSERR
C
C        The finest grid is the reference and therefore always has zero
C        error.  To claim convergence we require a coarser grid to pass.
C
         IF (.NOT.FOUND .AND. NCAND .LT. NXYMAX .AND.
     &       MAXERR .LE. TOL_NXY) THEN
            NXY_CHOSEN = NCAND
            FOUND = .TRUE.
         ENDIF

  110    CONTINUE
      END DO

      IF (.NOT.FOUND) THEN
C
C        No coarser admissible grid passed.  Return the finest grid with
C        INFO=1 to indicate that convergence was not demonstrated below NXYMAX.
C
         NXY_CHOSEN = NXYMAX
         INFO = 1
      ENDIF
      WRITE(91,'(A)') '#'
      WRITE(91,'(A,I8)') '# chosen NXY = ',NXY_CHOSEN
      WRITE(91,'(A,I8)') '# INFO = ',INFO
      CLOSE(91)
      IF ( PRINTINFO ) THEN
        WRITE(6,*)
        WRITE(6,'(A)') 'AUTOMATIC NXY CHOICE'
        WRITE(6,'(A,I8)') '  finest NXYMAX = ',NXYMAX
        WRITE(6,'(A,I8)') '  chosen NXY    = ',NXY_CHOSEN
        WRITE(6,'(A,1PE12.4)') '  tolerance     = ',TOL_NXY
        IF (INFO .EQ. 1) THEN
         WRITE(6,'(A)')
     &      '  WARNING: no coarser nested grid satisfied tolerance.'
        ENDIF
      END IF
      RETURN
      END
C     *************************************************************************
      SUBROUTINE COMPUTE_I_STRIDE
     I         ( NXY, LXY, X, Y, H, QX, QY, GAMMA, ISTEP,
     O           IVAL, INFO )
      IMPLICIT NONE
      INTEGER NXY,ISTEP,INFO
      INTEGER IX,IY,ILO,IHI
      REAL*8 LXY,QX,QY,DX,DW,PHR
      REAL*8 X(-NXY/2:NXY/2-1)
      REAL*8 Y(-NXY/2:NXY/2-1)
      REAL*8 H(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1)
      COMPLEX*16 GAMMA,IVAL,ARG,CJ

      INFO = 0
      IVAL = DCMPLX(0.0D0,0.0D0)
      CJ = DCMPLX(0.0D0,1.0D0)
      IF (ISTEP .LE. 0) THEN
         INFO = 1
         RETURN
      ENDIF
      IF (MOD(NXY,ISTEP) .NE. 0) THEN
         INFO = 2
         RETURN
      ENDIF
      ILO = -NXY/2
      IHI =  NXY/2-1
      DX = LXY/DBLE(NXY)
      DW = DBLE(ISTEP)*DX
      DO IY=ILO,IHI,ISTEP
         DO IX=ILO,IHI,ISTEP
            PHR = QX*X(IX)+QY*Y(IY)
            ARG = CJ*(DCMPLX(PHR,0.0D0)+GAMMA*H(IX,IY))
            IVAL = IVAL+EXP(ARG)
         END DO
      END DO
      IVAL = IVAL*DW*DW
      RETURN
      END
C     *************************************************************************
      SUBROUTINE AUTO_CHOOSE_NFFT_SHIFTED
     I         ( NXY, NFFTMAX, LXY, K1, MREF, K0X, K0Y, X, Y, H,
     O           NFFT_CHOSEN, INFO )
      IMPLICIT NONE

C     --- arguments ---
      INTEGER NXY,NFFTMAX,NFFT_CHOSEN,INFO
      REAL*8 LXY,K1,K0X,K0Y
      REAL*8 X(-NXY/2:NXY/2-1)
      REAL*8 Y(-NXY/2:NXY/2-1)
      REAL*8 H(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1)
      COMPLEX*16 MREF

C     --- hard-coded selected row and spectral-tail definition ---
      INTEGER UROW,VROW
      PARAMETER (UROW=0,VROW=0)
      REAL*8 TAILFRAC
      PARAMETER (TAILFRAC=0.75D0)
      CHARACTER*72 FILENAME

C     --- hard-coded automatic-choice controls ---
      INTEGER NFFT_STEP,NFFT_MIN_USER,NREQPASS
      PARAMETER (NFFT_STEP=4,NFFT_MIN_USER=32,NREQPASS=3)
      REAL*8 TOL_NFFT,TOL_TAIL
      PARAMETER (TOL_NFFT=1.0D-2,TOL_TAIL=1.0D-2)

C     --- local variables ---
      INTEGER ILOMAX,IHIMAX,U2,V2,ISTAT,IERR
      INTEGER NF,ILO,IHI,OLDILO,OLDIHI,UMAX,VMAX,ITER
      INTEGER NHALFREQ,NFFTMIN,NFFT_PROP,NPASS
      REAL*8, ALLOCATABLE :: QNORM(:,:)
      COMPLEX*16 Q(2,2),K2
      REAL*8 PI,DK,K2ABS,RREQ
      REAL*8 SUMTOT,SUMTAIL,SUMPROP,SUMEVAN
      REAL*8 QTOT,QTAIL,QPROP,QEVAN,FRTAIL
      REAL*8 QMAX,KX2,KY2,RHO2,EDGE
      REAL*8 PREVPROP,RELCHG,DEN,QN
      LOGICAL PRINTINFO, FOUND, FIRST
C
      PRINTINFO = .FALSE.
C
      FILENAME = 'Results/NFFTAutoChoice.dat'
C
      INFO = 0
      FOUND = .FALSE.
      FIRST = .TRUE.
      NFFT_CHOSEN = NFFTMAX
      IF (NFFTMAX .LT. NFFT_MIN_USER) THEN
         INFO = -1
         RETURN
      ENDIF
      IF (MOD(NFFTMAX,4) .NE. 0) THEN
         INFO = -2
         RETURN
      ENDIF

      PI = DACOS(-1.0D0)
      DK = 2.0D0*PI/LXY
      K2 = MREF*K1
      K2ABS = CDABS(K2)
C     ------------------------------------------------------------------
C     Starting value for the automatic convergence test.
C     ------------------------------------------------------------------
      NFFTMIN = MAX0(NFFT_MIN_USER,32)
      IF (MOD(NFFTMIN,4) .NE. 0) THEN
        NFFTMIN = NFFTMIN+4-MOD(NFFTMIN,4)
      END IF
      IF (NFFTMIN .GT. NFFTMAX) THEN
         INFO = -3
         NFFT_CHOSEN = NFFTMAX
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Informational value only:
C     ------------------------------------------------------------------
      RREQ = DMAX1((DABS(K0X)+K2ABS)/DK,(DABS(K0Y)+K2ABS)/DK)
      NHALFREQ = INT(RREQ)
      IF (DBLE(NHALFREQ) .LT. RREQ) NHALFREQ = NHALFREQ+1
      NFFT_PROP = 2*(NHALFREQ+1)
      NFFT_PROP = 4*((NFFT_PROP+3)/4)
C     ------------------------------------------------------------------
C     Allocate storage for the maximum possible row.
C     ------------------------------------------------------------------
      ILOMAX = -NFFTMAX/2
      IHIMAX =  NFFTMAX/2-1
      ALLOCATE(QNORM(ILOMAX:IHIMAX,ILOMAX:IHIMAX),STAT=ISTAT)
      IF (ISTAT .NE. 0) THEN
         INFO = -4
         RETURN
      ENDIF
      QNORM = -1.0D0

      OPEN(UNIT=92,FILE=FILENAME,STATUS='UNKNOWN',IOSTAT=ISTAT)
      IF (ISTAT .NE. 0) THEN
         DEALLOCATE(QNORM)
         INFO = -20
         RETURN
      ENDIF
      WRITE(92,'(A)')
     & '# Automatic NFFT choice from one Q++ row'
      WRITE(92,'(A,I8)') '# NFFTMAX = ',NFFTMAX
      WRITE(92,'(A,I8)') '# NXY = ',NXY
      WRITE(92,'(A,2I8)') '# hard-coded row (u,v) = ',UROW,VROW
      WRITE(92,'(A,1PE18.10)') '# tail fraction edge = ',TAILFRAC
      WRITE(92,'(A,1PE18.10)') '# relative-change tol = ',TOL_NFFT
      WRITE(92,'(A,1PE18.10)') '# tail-fraction tol = ',TOL_TAIL
      WRITE(92,'(A,I8)') '# starting NFFT = ',NFFTMIN
      WRITE(92,'(A,I8)')
     & '# NFFT for complete medium-2 propagating disk = ',NFFT_PROP
      WRITE(92,'(A)')
     & '# NFFT Qtotal rel_change_prop prop_tail_fraction Qprop Qevan Qmax umax vmax'

      PREVPROP = -1.0D0
      NPASS = 0
      OLDILO = 1
      OLDIHI = 0
C     ------------------------------------------------------------------
C     Candidate loop.
C     ------------------------------------------------------------------
      WRITE(6,'(A)') '  ITER     RELATIVE ERROR'
      DO NF=NFFTMIN,NFFTMAX,NFFT_STEP
         ITER = (NF-NFFTMIN)/NFFT_STEP+1
         ILO = -NF/2
         IHI =  NF/2-1
         IERR = 0
C        ---------------------------------------------------------------
C        First candidate: compute complete square.
C        ---------------------------------------------------------------
         IF (FIRST) THEN
C$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED)
C$OMP& PRIVATE(U2,V2,Q,ISTAT,QN) REDUCTION(+:IERR)
C$OMP& SCHEDULE(DYNAMIC,8)
            DO V2=ILO,IHI
               DO U2=ILO,IHI
                  CALL COMPUTE_QPP_ELEMENT_REDUCED
     I                 ( NXY,LXY,K1,MREF,K0X,K0Y,X,Y,H,
     I                   UROW,VROW,U2,V2,
     O                   Q,ISTAT )
                  IF (ISTAT .EQ. 0) THEN
                     QN = DREAL(Q(1,1))*DREAL(Q(1,1))
     &                   +DIMAG(Q(1,1))*DIMAG(Q(1,1))
     &                   +DREAL(Q(1,2))*DREAL(Q(1,2))
     &                   +DIMAG(Q(1,2))*DIMAG(Q(1,2))
     &                   +DREAL(Q(2,1))*DREAL(Q(2,1))
     &                   +DIMAG(Q(2,1))*DIMAG(Q(2,1))
     &                   +DREAL(Q(2,2))*DREAL(Q(2,2))
     &                   +DIMAG(Q(2,2))*DIMAG(Q(2,2))
                     QNORM(U2,V2) = QN
                  ELSE
                     QNORM(U2,V2) = -1.0D0
                     IERR = IERR+1
                  ENDIF
               END DO
            END DO
C$OMP END PARALLEL DO
            FIRST = .FALSE.
C        ---------------------------------------------------------------
C        Subsequent candidates: compute only new strips.
C        ---------------------------------------------------------------
         ELSE
C           ---- lower strip ----
C$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED)
C$OMP& PRIVATE(U2,V2,Q,ISTAT,QN) REDUCTION(+:IERR)
C$OMP& SCHEDULE(DYNAMIC,8)
            DO V2=ILO,OLDILO-1
               DO U2=ILO,IHI
                  CALL COMPUTE_QPP_ELEMENT_REDUCED
     I                 ( NXY,LXY,K1,MREF,K0X,K0Y,X,Y,H,
     I                   UROW,VROW,U2,V2,
     O                   Q,ISTAT )
                  IF (ISTAT .EQ. 0) THEN
                     QN = DREAL(Q(1,1))*DREAL(Q(1,1))
     &                   +DIMAG(Q(1,1))*DIMAG(Q(1,1))
     &                   +DREAL(Q(1,2))*DREAL(Q(1,2))
     &                   +DIMAG(Q(1,2))*DIMAG(Q(1,2))
     &                   +DREAL(Q(2,1))*DREAL(Q(2,1))
     &                   +DIMAG(Q(2,1))*DIMAG(Q(2,1))
     &                   +DREAL(Q(2,2))*DREAL(Q(2,2))
     &                   +DIMAG(Q(2,2))*DIMAG(Q(2,2))
                     QNORM(U2,V2) = QN
                  ELSE
                     QNORM(U2,V2) = -1.0D0
                     IERR = IERR+1
                  ENDIF

               END DO
            END DO
C$OMP END PARALLEL DO

C           ---- upper strip ---
C$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED)
C$OMP& PRIVATE(U2,V2,Q,ISTAT,QN) REDUCTION(+:IERR)
C$OMP& SCHEDULE(DYNAMIC,8)
            DO V2=OLDIHI+1,IHI
               DO U2=ILO,IHI
                  CALL COMPUTE_QPP_ELEMENT_REDUCED
     I                 ( NXY,LXY,K1,MREF,K0X,K0Y,X,Y,H,
     I                   UROW,VROW,U2,V2,
     O                   Q,ISTAT )
                  IF (ISTAT .EQ. 0) THEN
                     QN = DREAL(Q(1,1))*DREAL(Q(1,1))
     &                   +DIMAG(Q(1,1))*DIMAG(Q(1,1))
     &                   +DREAL(Q(1,2))*DREAL(Q(1,2))
     &                   +DIMAG(Q(1,2))*DIMAG(Q(1,2))
     &                   +DREAL(Q(2,1))*DREAL(Q(2,1))
     &                   +DIMAG(Q(2,1))*DIMAG(Q(2,1))
     &                   +DREAL(Q(2,2))*DREAL(Q(2,2))
     &                   +DIMAG(Q(2,2))*DIMAG(Q(2,2))
                     QNORM(U2,V2) = QN
                  ELSE
                     QNORM(U2,V2) = -1.0D0
                     IERR = IERR+1
                  ENDIF
               END DO
            END DO
C$OMP END PARALLEL DO

C           ---- left strip ---
C$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED)
C$OMP& PRIVATE(U2,V2,Q,ISTAT,QN) REDUCTION(+:IERR)
C$OMP& SCHEDULE(DYNAMIC,8)
            DO V2=OLDILO,OLDIHI
               DO U2=ILO,OLDILO-1
                  CALL COMPUTE_QPP_ELEMENT_REDUCED
     I                 ( NXY,LXY,K1,MREF,K0X,K0Y,X,Y,H,
     I                   UROW,VROW,U2,V2,
     O                   Q,ISTAT )
                  IF (ISTAT .EQ. 0) THEN
                     QN = DREAL(Q(1,1))*DREAL(Q(1,1))
     &                   +DIMAG(Q(1,1))*DIMAG(Q(1,1))
     &                   +DREAL(Q(1,2))*DREAL(Q(1,2))
     &                   +DIMAG(Q(1,2))*DIMAG(Q(1,2))
     &                   +DREAL(Q(2,1))*DREAL(Q(2,1))
     &                   +DIMAG(Q(2,1))*DIMAG(Q(2,1))
     &                   +DREAL(Q(2,2))*DREAL(Q(2,2))
     &                   +DIMAG(Q(2,2))*DIMAG(Q(2,2))
                     QNORM(U2,V2) = QN
                  ELSE
                     QNORM(U2,V2) = -1.0D0
                     IERR = IERR+1
                  ENDIF
               END DO
            END DO
C$OMP END PARALLEL DO

C           ---- right strip ----
C$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED)
C$OMP& PRIVATE(U2,V2,Q,ISTAT,QN) REDUCTION(+:IERR)
C$OMP& SCHEDULE(DYNAMIC,8)
            DO V2=OLDILO,OLDIHI
               DO U2=OLDIHI+1,IHI
                  CALL COMPUTE_QPP_ELEMENT_REDUCED
     I                 ( NXY,LXY,K1,MREF,K0X,K0Y,X,Y,H,
     I                   UROW,VROW,U2,V2,
     O                   Q,ISTAT )
                  IF (ISTAT .EQ. 0) THEN
                     QN = DREAL(Q(1,1))*DREAL(Q(1,1))
     &                   +DIMAG(Q(1,1))*DIMAG(Q(1,1))
     &                   +DREAL(Q(1,2))*DREAL(Q(1,2))
     &                   +DIMAG(Q(1,2))*DIMAG(Q(1,2))
     &                   +DREAL(Q(2,1))*DREAL(Q(2,1))
     &                   +DIMAG(Q(2,1))*DIMAG(Q(2,1))
     &                   +DREAL(Q(2,2))*DREAL(Q(2,2))
     &                   +DIMAG(Q(2,2))*DIMAG(Q(2,2))
                     QNORM(U2,V2) = QN
                  ELSE
                     QNORM(U2,V2) = -1.0D0
                     IERR = IERR+1
                  ENDIF
               END DO
            END DO
C$OMP END PARALLEL DO
         ENDIF
         IF (IERR .NE. 0) THEN
            CLOSE(92)
            DEALLOCATE(QNORM)
            INFO = -10
            RETURN
         ENDIF
C        ---------------------------------------------------------------
C        Compute diagnostics for the present candidate.
C        ---------------------------------------------------------------
         EDGE = TAILFRAC*DBLE(NF/2)

         SUMTOT  = 0.0D0
         SUMTAIL = 0.0D0
         SUMPROP = 0.0D0
         SUMEVAN = 0.0D0

         QMAX = -1.0D0
         UMAX = 0
         VMAX = 0

C$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED)
C$OMP& PRIVATE(U2,V2,QN,KX2,KY2,RHO2)
C$OMP& REDUCTION(+:SUMTOT,SUMTAIL,SUMPROP,SUMEVAN)
C$OMP& SCHEDULE(STATIC)
         DO V2=ILO,IHI
            DO U2=ILO,IHI
               QN = QNORM(U2,V2)
               SUMTOT = SUMTOT+QN
               KX2 = K0X+DBLE(U2)*DK
               KY2 = K0Y+DBLE(V2)*DK
               RHO2 = DSQRT(KX2*KX2+KY2*KY2)
C
C              The convergence test uses only the spectral disk
C                    |k_2,parallel| < |k_2|.
C              For a real refractive index this is the propagating
C              disk.  For a complex refractive index it is used as
C              the corresponding reference spectral disk.
C
               IF (RHO2 .LT. K2ABS) THEN
                  SUMPROP = SUMPROP+QN
                  IF (DMAX1(DABS(DBLE(U2)),DABS(DBLE(V2)))
     &                .GE. EDGE) THEN
                     SUMTAIL = SUMTAIL+QN
                  ENDIF
               ELSE
                  SUMEVAN = SUMEVAN+QN
               ENDIF
            END DO
         END DO
C$OMP END PARALLEL DO
C
C        QMAX search is inexpensive and kept serial.
C
         DO V2=ILO,IHI
            DO U2=ILO,IHI
               IF (QNORM(U2,V2) .GT. QMAX) THEN
                  QMAX = QNORM(U2,V2)
                  UMAX = U2
                  VMAX = V2
               ENDIF
            END DO
         END DO
         QTOT  = DK*DK*SUMTOT
         QTAIL = DK*DK*SUMTAIL
         QPROP = DK*DK*SUMPROP
         QEVAN = DK*DK*SUMEVAN
C
C        Tail fraction of the propagating/reference spectral part only.
C
         IF (SUMPROP .GT. 0.0D0) THEN
            FRTAIL = SUMTAIL/SUMPROP
         ELSE
            FRTAIL = 0.0D0
         ENDIF
C
C        Relative convergence error based only on QPROP.
C        The evanescent contribution QEVAN is diagnostic and does not
C        enter the stopping criterion.
C
         IF (PREVPROP .GT. 0.0D0) THEN
            DEN = DMAX1(DABS(QPROP),1.0D-300)
            RELCHG = DABS(QPROP-PREVPROP)/DEN
         ELSE
            RELCHG = 1.0D100
         ENDIF
C
C        Print calculation progress to screen:
C        only iteration number and relative error.
C
         IF (PREVPROP .GT. 0.0D0) THEN
            WRITE(6,'(I5,3X,1PE12.4)') ITER,RELCHG
         ELSE
            WRITE(6,'(I5,3X,A)') ITER,'     ---'
         ENDIF
C
         WRITE(92,'(I8,6(1X,1PE18.10),2I8)')
     &        NF,QTOT,RELCHG,FRTAIL,QPROP,QEVAN,QMAX,UMAX,VMAX
C
C        Require three consecutive candidates to satisfy both criteria:
C          1. QPROP is converged,
C          2. the propagating/reference tail is sufficiently small.
C
         IF (PREVPROP .GT. 0.0D0 .AND.
     &       RELCHG .LE. TOL_NFFT .AND.
     &       FRTAIL .LE. TOL_TAIL) THEN
            NPASS = NPASS+1
         ELSE
            NPASS = 0
         ENDIF
         IF (NPASS .GE. NREQPASS) THEN
            NFFT_CHOSEN = NF
            FOUND = .TRUE.
            GOTO 210
         ENDIF
         PREVPROP = QPROP
         OLDILO = ILO
         OLDIHI = IHI
      END DO
  210 CONTINUE
      IF (.NOT.FOUND) THEN
         NFFT_CHOSEN = NFFTMAX
         INFO = 1
      ENDIF
      WRITE(92,'(A)') '#'
      WRITE(92,'(A,I8)') '# chosen NFFT = ',NFFT_CHOSEN
      WRITE(92,'(A,I8)') '# INFO = ',INFO
      CLOSE(92)
      DEALLOCATE(QNORM)
C
      IF ( PRINTINFO ) THEN
        WRITE(6,*)
        WRITE(6,'(A)') 'AUTOMATIC NFFT CHOICE'
        WRITE(6,'(A,I8)') '  starting NFFT = ',NFFTMIN
        WRITE(6,'(A,I8)') '  NFFTMAX       = ',NFFTMAX
        WRITE(6,'(A,I8)') '  chosen NFFT   = ',NFFT_CHOSEN
        WRITE(6,'(A,I8)')
     & '  complete propagating-disk NFFT = ',NFFT_PROP
        WRITE(6,'(A,1PE12.4)') '  dQ/Q tol      = ',TOL_NFFT
        WRITE(6,'(A,1PE12.4)') '  tail tol      = ',TOL_TAIL
        IF (NFFT_CHOSEN .LT. NFFT_PROP) THEN
          WRITE(6,'(A)')
     &      '  NOTE: chosen NFFT is below the complete-disk value.'
        ENDIF
        IF (INFO .EQ. 1) THEN
          WRITE(6,'(A)')
     &      '  WARNING: convergence not reached below NFFTMAX.'
        ENDIF
      ENDIF
C
      RETURN
      END
C     *************************************************************************
      SUBROUTINE COMPUTE_QPP_ELEMENT_REDUCED
     I         ( NXY, LXY, K1, MREF, K0X, K0Y, X, Y, H,
     I           U1, V1, U2, V2,
     O           Q, INFO )
      IMPLICIT NONE
      INTEGER NXY,U1,V1,U2,V2,INFO,ISTAT
      REAL*8 LXY,K1,K0X,K0Y,PI,DK,QX,QY
      REAL*8 KX1,KY1,KX2,KY2,TOL
      REAL*8 X(-NXY/2:NXY/2-1)
      REAL*8 Y(-NXY/2:NXY/2-1)
      REAL*8 H(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1)
      COMPLEX*16 MREF,Q(2,2),K2,K1Z,K2Z,GAMMA,IVAL,COEF
      COMPLEX*16 PHI1(3),THETA1(3),PHI2(3),THETA2(3)
      COMPLEX*16 DOT11,DOT12,DOT21,DOT22

      PI = DACOS(-1.0D0)
      DK = 2.0D0*PI/LXY
      K2 = MREF*K1
      INFO = 0

      KX1 = K0X+DBLE(U1)*DK
      KY1 = K0Y+DBLE(V1)*DK
      KX2 = K0X+DBLE(U2)*DK
      KY2 = K0Y+DBLE(V2)*DK
      CALL OUTGOING_KZ(DCMPLX(K1,0.0D0),KX1,KY1,K1Z)
      CALL OUTGOING_KZ(K2,KX2,KY2,K2Z)
      TOL = 1.0D-12*K1
      IF (CDABS(K1Z) .LE. TOL) THEN
         INFO = 1
         RETURN
      ENDIF
      GAMMA = K2Z-K1Z
      IF (CDABS(GAMMA) .LE. TOL) THEN
         INFO = 2
         RETURN
      ENDIF
      QX = DBLE(U2-U1)*DK
      QY = DBLE(V2-V1)*DK
      CALL COMPUTE_I_STRIDE
     I     ( NXY,LXY,X,Y,H,QX,QY,GAMMA,1,IVAL,ISTAT )
      IF (ISTAT .NE. 0) THEN
         INFO = 3
         RETURN
      ENDIF
      CALL POLARIZATION_PLUS(DCMPLX(K1,0.0D0),KX1,KY1,K1Z,
     O                       PHI1,THETA1)
      CALL POLARIZATION_PLUS(K2,KX2,KY2,K2Z,
     O                       PHI2,THETA2)
      DOT11 = PHI1(1)*PHI2(1)+PHI1(2)*PHI2(2)
     &       +PHI1(3)*PHI2(3)
      DOT12 = PHI1(1)*THETA2(1)+PHI1(2)*THETA2(2)
     &       +PHI1(3)*THETA2(3)
      DOT21 = THETA1(1)*PHI2(1)+THETA1(2)*PHI2(2)
     &       +THETA1(3)*PHI2(3)
      DOT22 = THETA1(1)*THETA2(1)+THETA1(2)*THETA2(2)
     &       +THETA1(3)*THETA2(3)
      COEF = (K1*K1)*(MREF*MREF-DCMPLX(1.0D0,0.0D0))*IVAL
     &       /(8.0D0*PI*PI*K1Z*GAMMA)
      Q(1,1) = COEF*DOT11
      Q(1,2) = COEF*DOT12
      Q(2,1) = COEF*DOT21
      Q(2,2) = COEF*DOT22
      RETURN
      END
C     *************************************************************************
      SUBROUTINE OUTGOING_KZ(K,KX,KY,KZ)
      IMPLICIT NONE
      REAL*8 KX,KY,TOL
      COMPLEX*16 K,KZ,Z

      Z = K*K-DCMPLX(KX*KX+KY*KY,0.0D0)
      KZ = SQRT(Z)
      TOL = 1.0D-14*DMAX1(1.0D0,CDABS(K))
      IF (DREAL(KZ) .LT. -TOL) KZ = -KZ
      IF (DABS(DREAL(KZ)) .LE. TOL .AND.
     &    DIMAG(KZ) .LT. 0.0D0) KZ = -KZ
      RETURN
      END
C     *************************************************************************
      SUBROUTINE POLARIZATION_PLUS(K,KX,KY,KZ,PHI,THETA)
      IMPLICIT NONE
      REAL*8 KX,KY,RHO,TOL,RX,RY
      COMPLEX*16 K,KZ,PHI(3),THETA(3)

      RHO = DSQRT(KX*KX+KY*KY)
      TOL = 1.0D-14*DMAX1(1.0D0,CDABS(K))
      IF (RHO .GT. TOL) THEN
         RX = KX/RHO
         RY = KY/RHO
         PHI(1) = DCMPLX(-RY,0.0D0)
         PHI(2) = DCMPLX( RX,0.0D0)
         PHI(3) = DCMPLX(0.0D0,0.0D0)
         THETA(1) = (KZ/K)*RX
         THETA(2) = (KZ/K)*RY
         THETA(3) = -DCMPLX(RHO,0.0D0)/K
      ELSE
C        Fixed polar basis at k_parallel=0: phi0 = xhat.
C        theta+ = phi0 x khat+ = -yhat.
         PHI(1) = DCMPLX(1.0D0,0.0D0)
         PHI(2) = DCMPLX(0.0D0,0.0D0)
         PHI(3) = DCMPLX(0.0D0,0.0D0)
         THETA(1) = DCMPLX(0.0D0,0.0D0)
         THETA(2) = DCMPLX(-1.0D0,0.0D0)
         THETA(3) = DCMPLX(0.0D0,0.0D0)
      ENDIF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE BUILD_INCIDENCE_PLANE_CUT
     I          ( THETA0, NCUT,
     O            CUTANG, IBACK, ISPEC )
C     ------------------------------------------------------------------
C     Signed angle from the downward vertical.  The positive half lies
C     in the incident azimuth; the negative half lies in its opposite.
C     Include exact specular and backscattering directions even when
C     THETA0 is not a multiple of the nominal angular step.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER NCUT, IBACK, ISPEC, NH, NC, I, J
      REAL*8 THETA0, CUTANG(NCUT), PI, AMAX, A
C
      PI = DACOS(-1.0D0)
      NH = (NCUT-1)/2
      IF (NCUT .LT. 5 .OR. MOD(NCUT,2) .EQ. 0)
     &   STOP 'Invalid incidence-plane cut size.'
      AMAX = DMAX1(89.5D0*PI/180.0D0,
     &             0.5D0*(THETA0+0.5D0*PI))
      NC = MAX(1,MIN(NH-1,NINT(NH*THETA0/AMAX)))
      IF (THETA0 .EQ. 0.0D0) NC = 0
      CUTANG(NH+1) = 0.0D0
      DO I = 1,NH
         IF (I .LE. NC) THEN
            A = THETA0*DBLE(I)/DBLE(NC)
         ELSE
            A = THETA0+(AMAX-THETA0)*DBLE(I-NC)/DBLE(NH-NC)
         ENDIF
         IF (I .EQ. NC) A = THETA0
         J = NH+1+I
         CUTANG(J) = A
         CUTANG(NCUT+1-J) = -A
      END DO
      IBACK = NH+1-NC
      ISPEC = NH+1+NC
      RETURN
      END
C     ******************************************************************
      SUBROUTINE UPDATE_INCIDENCE_CUT_MOMENTS
     I          ( NSRF, F,
     I            FMEAN, FM2 )
C     ------------------------------------------------------------------
C     Stable online mean and central second moment of total intensity.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER NSRF
      COMPLEX*16 F(2)
      REAL*8 FMEAN, FM2, VAL, DELTA
C
      VAL = CDABS(F(1))**2+CDABS(F(2))**2
      DELTA = VAL-FMEAN
      FMEAN = FMEAN+DELTA/DBLE(NSRF)
      FM2 = FM2+DELTA*(VAL-FMEAN)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE WRITE_INCIDENCE_PLANE_CUT
     I          ( METHOD, NCUT, NSRF, CUTANG, PHI0,
     I            IBACK, ISPEC, CUTMEAN, CUTM2,
     I            COMPUTE_KIRCHHOFF, COMPUTE_SOLS,
     O            INFO )
C     ------------------------------------------------------------------
C     Write absolute ensemble-averaged intensities, sampling standard
C     errors and a common reference intensity for dB plots.
C     A negative entry denotes an unavailable method or standard error.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      CHARACTER*1 METHOD
      INTEGER NCUT, NSRF, IBACK, ISPEC, INFO
      INTEGER I, J, IU, IOS
      REAL*8 CUTANG(NCUT), PHI0, CUTMEAN(3,NCUT), CUTM2(3,NCUT)
      REAL*8 RAD2DEG, PI, PHI, REF, VAL(3), SE(3), RATIO
      LOGICAL COMPUTE_KIRCHHOFF, COMPUTE_SOLS, ACTIVE(3)
      CHARACTER*128 FILENAME
      CHARACTER*80 OPTIONS
C
      INFO = 0
      PI = DACOS(-1.0D0)
      RAD2DEG = 180.0D0/PI
      ACTIVE(1) = .TRUE.
      ACTIVE(2) = COMPUTE_KIRCHHOFF
      ACTIVE(3) = COMPUTE_SOLS
      REF = MAXVAL(CUTMEAN(1,:))
      FILENAME = 'Results/FarFieldIncidencePlane'//METHOD//'.dat'
      OPEN(NEWUNIT=IU,FILE=FILENAME,STATUS='REPLACE',IOSTAT=IOS)
      IF (IOS .NE. 0) THEN
         INFO = IOS
         RETURN
      ENDIF
      WRITE(IU,'(A)') '# Signed theta from downward vertical [deg]'
      WRITE(IU,'(A,I10)') '# Accepted realizations: ',NSRF
      WRITE(IU,'(A)') '# -1 = unavailable; intensities not clipped'
      WRITE(IU,'(A)') '# angle theta phi NF SE KA SE SOLS SE NFref'
      DO I = 1,NCUT
         PHI = MODULO(PHI0,2.0D0*PI)
         IF (CUTANG(I) .LT. 0.0D0)
     &       PHI = MODULO(PHI0+PI,2.0D0*PI)
         VAL = -1.0D0
         SE  = -1.0D0
         DO J = 1,3
            IF (ACTIVE(J)) THEN
               VAL(J) = CUTMEAN(J,I)
               IF (NSRF .GT. 1) THEN
                  SE(J) = DSQRT(DMAX1(0.0D0,CUTM2(J,I))
     &                 /DBLE(NSRF-1)/DBLE(NSRF))
               ENDIF
            ENDIF
         END DO
         WRITE(IU,'(3F18.10,7(1X,ES24.15E3))',IOSTAT=IOS)
     &      CUTANG(I)*RAD2DEG,180.0D0-DABS(CUTANG(I))*RAD2DEG,
     &      PHI*RAD2DEG,VAL(1),SE(1),VAL(2),SE(2),VAL(3),SE(3),REF
         IF (IOS .NE. 0) THEN
            INFO = IOS
            CLOSE(IU)
            RETURN
         ENDIF
      END DO
      CLOSE(IU,IOSTAT=IOS)
      IF (IOS .NE. 0) THEN
         INFO = IOS
         RETURN
      ENDIF
C     Print absolute specular and backscattering values and uncertainty.
      WRITE(6,'(/,A)') 'INCIDENCE-PLANE CUT: '//METHOD
      WRITE(6,'(A,F12.6)') 'Signed specular angle = ',
     &    CUTANG(ISPEC)*RAD2DEG
      WRITE(6,'(A,F12.6)') 'Signed backscattering angle = ',
     &    CUTANG(IBACK)*RAD2DEG
      DO J = 1,3
         IF (.NOT.ACTIVE(J)) CYCLE
         WRITE(6,'(A,I2,A)') 'Method ',J,' (1=NF, 2=KA, 3=SOLS)'
         WRITE(6,'(A,1PE18.10)') 'Specular intensity = ',
     &       CUTMEAN(J,ISPEC)
         WRITE(6,'(A,1PE18.10)') 'Backscattering intensity = ',
     &       CUTMEAN(J,IBACK)
         IF (NSRF .GT. 1) THEN
            SE(J) = DSQRT(DMAX1(0.0D0,CUTM2(J,IBACK))
     &                 /DBLE(NSRF-1)/DBLE(NSRF))
            WRITE(6,'(A,1PE18.10)') 'Backscattering std. error = ',SE(J)
            IF (CUTMEAN(J,IBACK) .GT. 0.0D0) THEN
               RATIO = SE(J)/CUTMEAN(J,IBACK)
               WRITE(6,'(A,1PE18.10)') 'Relative std. error = ',RATIO
            ENDIF
         ENDIF
         IF (CUTMEAN(J,IBACK) .GT. 0.0D0 .AND.
     &       CUTMEAN(J,ISPEC) .GT. 0.0D0) THEN
            WRITE(6,'(A,F16.6)') 'Back/specular [dB] = ',
     &          10.0D0*(DLOG10(CUTMEAN(J,IBACK))-
     &                  DLOG10(CUTMEAN(J,ISPEC)))
         ENDIF
      END DO
C     Plot the two cut files for this method and incidence angle.
      WRITE(OPTIONS,'(A,A,A,F20.10,A)')
     &     '-e "method=''',METHOD,''';theta0=',
     &     CUTANG(ISPEC)*RAD2DEG,'"'
      CALL RUN_OPERATOR_PLOT('FarFieldIncidencePlanePlot.plt',
     &                       OPTIONS)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE RUN_OPERATOR_PLOT(SCRIPT,OPTIONS)
      IMPLICIT NONE
      CHARACTER*(*) SCRIPT, OPTIONS
      LOGICAL EXISTS
      INTEGER ISTAT
      INQUIRE(FILE='GnuPlot/'//SCRIPT,EXIST=EXISTS)
      IF (.NOT.EXISTS) THEN
         WRITE(6,'(2A)') 'Plot script missing: GnuPlot/',SCRIPT
         RETURN
      ENDIF
      CALL SYSTEM('gnuplot '//TRIM(OPTIONS)//' GnuPlot/'//SCRIPT,
     &            ISTAT)
      IF (ISTAT .NE. 0) WRITE(6,'(2A,I8)')
     &   'Plot failed: ',SCRIPT//'  status = ',ISTAT
      RETURN
      END

C     ******************************************************************
      SUBROUTINE WRITE_POLARIZED_INCIDENCE_CUT
     I          ( METHOD, NCUT, NSRF, CUTANG, PHI0,
     I            THETA0, LXY, AMEAN, AM2,
     I            COMPUTE_KIRCHHOFF, COMPUTE_SOLS,
     O            INFO )
C     ------------------------------------------------------------------
C     Write total, coherent and incoherent far-field intensities for
C     the prescribed incident Jones vector, and absolute DRCs for
C     unit incident p and s polarizations.  Each method has 15 columns:
C     intensity (3), pp (3), sp (3), ps (3), ss (3).
C     In each triplet the order is total, coherent, incoherent.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      CHARACTER*1 METHOD
      INTEGER NCUT, NSRF, INFO, IU, IOS, I, J, K, L
      REAL*8 CUTANG(NCUT), PHI0, THETA0, LXY
      COMPLEX*16 AMEAN(6,3,NCUT)
      REAL*8 AM2(6,3,NCUT), VAL(15,3), MOM(3,6)
      REAL*8 PI, PHI, RAD2DEG, FAC
      LOGICAL COMPUTE_KIRCHHOFF, COMPUTE_SOLS, ACTIVE(3)
      CHARACTER*128 FILENAME
C
      INFO = 0
      IF (NSRF .LT. 1 .OR. LXY .LE. 0.0D0 .OR.
     &    DCOS(THETA0) .LE. 0.0D0) THEN
         INFO = -1
         RETURN
      ENDIF
      PI = DACOS(-1.0D0)
      RAD2DEG = 180.0D0/PI
      FAC = 1.0D0/(LXY*LXY*DCOS(THETA0))
      ACTIVE(1) = .TRUE.
      ACTIVE(2) = COMPUTE_KIRCHHOFF
      ACTIVE(3) = COMPUTE_SOLS
      FILENAME = 'Results/FarFieldPolarizedCut'//METHOD//'.dat'
      OPEN(NEWUNIT=IU,FILE=FILENAME,STATUS='REPLACE',IOSTAT=IOS)
      IF (IOS .NE. 0) THEN
         INFO = IOS
         RETURN
      ENDIF
      WRITE(IU,'(A,I10)') '# Accepted realizations: ',NSRF
      WRITE(IU,'(A)') '# angle theta phi [deg]; NF, KA, SOLS blocks'
      WRITE(IU,'(A)') '# Each block: intensity, pp, sp, ps, ss'
      WRITE(IU,'(A)') '# Each triplet: total coherent incoherent'
      WRITE(IU,'(A)') '# sp means s incident, p scattered'
      WRITE(IU,'(A)') '# DRC in inverse steradians; -1 unavailable'
      WRITE(IU,'(A)') '# Incoherent moment uses divisor NSRF'
      DO I = 1,NCUT
         PHI = MODULO(PHI0,2.0D0*PI)
         IF (CUTANG(I) .LT. 0.0D0)
     &      PHI = MODULO(PHI0+PI,2.0D0*PI)
         VAL = -1.0D0
         DO J = 1,3
            IF (.NOT.ACTIVE(J)) CYCLE
            DO K = 1,6
               CALL FAR_FIELD_AMPLITUDE_MOMENTS
     I            ( NSRF, AMEAN(K,J,I), AM2(K,J,I),
     O              MOM(1,K) )
            END DO
            DO L = 1,3
               VAL(L,J) = MOM(L,5)+MOM(L,6)
            END DO
            DO K = 1,4
               DO L = 1,3
                  VAL(3*K+L,J) = FAC*MOM(L,K)
               END DO
            END DO
C           One realization cannot estimate diffuse scattering.
            IF (NSRF .EQ. 1) THEN
               DO K = 0,4
                  VAL(3*K+3,J) = -1.0D0
               END DO
            ENDIF
         END DO
         IF (DABS(CUTANG(I)+THETA0) .LE. 1.0D-12) THEN
            WRITE(6,'(/,A)') 'Polarized incoherent backscatter DRC:'
            DO J = 1,3
               IF (.NOT.ACTIVE(J)) CYCLE
               WRITE(6,'(A,I2,A,4(1X,ES16.8))')
     &            ' Method ',J,' pp, s->p, p->s, ss = ',
     &            VAL(6,J),VAL(9,J),VAL(12,J),VAL(15,J)
            END DO
         ENDIF
         WRITE(IU,'(3F18.10,45(1X,ES24.15E3))',IOSTAT=IOS)
     &      CUTANG(I)*RAD2DEG,180.0D0-DABS(CUTANG(I))*RAD2DEG,
     &      PHI*RAD2DEG,VAL
         IF (IOS .NE. 0) THEN
            INFO = IOS
            CLOSE(IU)
            RETURN
         ENDIF
      END DO
      CLOSE(IU,IOSTAT=IOS)
      INFO = IOS
      WRITE(6,'(A)') 'Polarized cut: '//TRIM(FILENAME)
      IF (NSRF .LT. 2) WRITE(6,'(A)')
     &   'Incoherent DRC unavailable for one realization.'
      RETURN
      END
