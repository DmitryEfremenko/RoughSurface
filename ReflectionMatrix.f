      SUBROUTINE ROUGH_SURFACE_REFLECTION_MATRICES_NML( )
C     ------------------------------------------------------------------
C     Compute one of three representative approximation tests:
C
C       Case 1: KA(MC) versus SOLS(MC),
C       Case 2: KA(MC) versus GO(MC),
C       Case 3: finite-square Gaussian GO versus statistical GO.
C
C     Reflection-matrix convention:
C
C       incident field    : upward propagation,
C       reflected field   : downward propagation,
C       transmitted field : upward propagation,
C       surface normal    : downward.
C
C     Thus,
C         RMAT(I,J,IDOS,IDOI)
C     corresponds to
C     - incident direction:
C         THETA_INC  = THETAUP(IDOI),
C         PHI_INC    = PHIUP(IDOI),
C     - reflected direction:
C         THETA_SCAT = THETADOWN(IDOS),
C         PHI_SCAT   = PHIDOWN(IDOS).
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- main arguments ---
      INTEGER    NXY, NMU, NPHI, NSRF, NSRFSTP
      REAL*8     WAVELENGTH, SIGMAH, CORRL, LXY, RTOL_SRF
      REAL*8     THETA_MAXDO, THETA_MAXERR
      REAL*8     THETA_MAXDO_DEG, THETA_MAXERR_DEG
      REAL*8     THETA_TARGET_DEG, PHI_TARGET_DEG
      REAL*8     LXY_FACTOR
      COMPLEX*16 MREF
C
C     --- local integers ---
      INTEGER    IMREF, ICASE, IREFCONV, NDO, NDO2, NXYMIN
      INTEGER    IOS
      INTEGER    IDOI, IDOS
      INTEGER    I, J
      INTEGER    INFO
      INTEGER    IEXCLUDE
      INTEGER    NPAIR_USED, NPAIR_EXCLUDED
      INTEGER    IDOI_PLOT
      INTEGER    NXY1
C
C     --- angular-grid arrays ---
      INTEGER, ALLOCATABLE :: NPHI0(:)
      REAL*8, ALLOCATABLE :: THETA(:), PHI(:,:)
      REAL*8, ALLOCATABLE :: THETAUP(:), PHIUP(:)
      REAL*8, ALLOCATABLE :: THETADOWN(:), PHIDOWN(:)
      INTEGER, ALLOCATABLE :: JDOUP(:), KDOUP(:)
      INTEGER, ALLOCATABLE :: JDODOWN(:), KDODOWN(:)
      INTEGER, ALLOCATABLE :: IDOMAP(:,:)
C
C     --- reflection matrices ---
      REAL*8, ALLOCATABLE :: RMAT_KA_MC(:,:,:,:)
      REAL*8, ALLOCATABLE :: RMAT_SOLS_MC(:,:,:,:)
      REAL*8, ALLOCATABLE :: RMAT_GO_MC(:,:,:,:)
      REAL*8, ALLOCATABLE :: RMAT_GO_STAT(:,:,:,:)
C
      REAL*8, ALLOCATABLE :: RMAT_KA_MC1(:,:,:,:)
      REAL*8, ALLOCATABLE :: RMAT_SOLS_MC1(:,:,:,:)
C
C     --- vectors used to identify excluded angular pairs ---
      REAL*8     SHAT(3), KHAT_R(3)
      REAL*8     EPHI_S(3), ETHETA_S(3)
      REAL*8     EPHI_R(3), ETHETA_R(3)
C
C     --- GO / GO_STAT comparison ---
      REAL*8     SUMREF_GO(4,4), SUMDIF_GO(4,4)
      REAL*8     ERR_GO(4,4)
      REAL*8     SUMREF_GO_ALL, SUMDIF_GO_ALL
      REAL*8     ERR_GO_ALL
      REAL*8     DIFF_GO
C
C     --- KA_MC / GO_MC comparison ---
      REAL*8     SUMREF_KA(4,4), SUMDIF_KA_GO(4,4)
      REAL*8     ERR_KA_GO(4,4)
      REAL*8     SUMREF_KA_ALL, SUMDIF_KA_GO_ALL
      REAL*8     ERR_KA_GO_ALL
      REAL*8     DIFF_KA_GO
C
C     --- KA_MC / SOLS_MC comparison ---
      REAL*8     SUMREF_KA_SOLS(4,4)
      REAL*8     SUMDIF_KA_SOLS(4,4)
      REAL*8     ERR_KA_SOLS(4,4)
      REAL*8     SUMREF_KA_SOLS_ALL
      REAL*8     SUMDIF_KA_SOLS_ALL
      REAL*8     ERR_KA_SOLS_ALL
      REAL*8     DIFF_KA_SOLS
C
C     --- plot-angle selection ---
      REAL*8     PI, RAD2DEG
      REAL*8     THETA_TARGET, PHI_TARGET
      REAL*8     DTHETA, DPHI, DIST, DISTMIN
      CHARACTER*72 FILENAME
      CHARACTER*72 GO_TITLE
C
C     --- integral test ---
      REAL*8     THETA_INC, PHI_INC
      REAL*8     THETA_SCAT, PHI_SCAT
C
C     --- switches ---
      LOGICAL    COMPUTE_NXY, SMALL_SLOPE
      LOGICAL    TEST_METHOD_VALIDITY, TEST_GO_STATISTICS
      LOGICAL    TEST_CONVERGENCE_KA, TEST_CONVERGENCE_SOLS
      LOGICAL    TEST_KA_GO_ONE_SURFACE
      LOGICAL    TEST_RECIPROCITY
      LOGICAL    DO_GO_MONTE_CARLO
      LOGICAL    DO_KA, DO_SOLS, DO_GO, DO_GO_STAT
C
C     --- input namelists ---
      NAMELIST /PHYSICAL_PARAMETERS/
     & ICASE, SMALL_SLOPE, WAVELENGTH, LXY_FACTOR,
     & IMREF, IREFCONV
C
      NAMELIST /GRID_PARAMETERS/
     & COMPUTE_NXY, NXY, NMU,
     & THETA_MAXDO_DEG, THETA_MAXERR_DEG,
     & THETA_TARGET_DEG, PHI_TARGET_DEG
C
      NAMELIST /ENSEMBLE_PARAMETERS/
     & NSRF, NSRFSTP, RTOL_SRF
C
      NAMELIST /TEST_PARAMETERS/
     & TEST_RECIPROCITY, TEST_METHOD_VALIDITY,
     & TEST_GO_STATISTICS, TEST_KA_GO_ONE_SURFACE,
     & TEST_CONVERGENCE_KA, TEST_CONVERGENCE_SOLS
C
      REAL*8     TOL
      PARAMETER ( TOL = 1.0D-12 )
C     ------------------------------------------------------------------
C     Parameters defining the regular angular subset.
C
C     CROSS2_MIN excludes the singular antiparallel/collinear GO pairs.
C     DZ_MIN excludes stationary-phase geometries with vanishing
C     vertical direction difference.
C     ------------------------------------------------------------------
      REAL*8    MU_INC_PLOT, MU_SCAT_PLOT
      REAL*8    MU_INC_ERR, MU_SCAT_ERR
      REAL*8    CROSS2_MIN, DZ_MIN
      PARAMETER ( CROSS2_MIN = 1.0D-4 )
      PARAMETER ( DZ_MIN     = 1.0D-4 )
C
      PI      = DACOS(-1.0D0)
      RAD2DEG = 180.0D0/PI
C     ------------------------------------------------------------------
C     Default input values.
C     ------------------------------------------------------------------
      ICASE       = 3
      SMALL_SLOPE = .TRUE.
C
      WAVELENGTH = 5.6D-2
      LXY_FACTOR = 25.0D0
C
      IMREF    = 1
      IREFCONV = 1
C
      COMPUTE_NXY = .FALSE.
      NXY = 256
C
      NMU = 16
C
      THETA_MAXDO_DEG  = 90.0D0
      THETA_MAXERR_DEG = 60.0D0
      THETA_TARGET_DEG = 30.0D0
      PHI_TARGET_DEG   = 60.0D0
C
      NSRF     = 500
      NSRFSTP  = 10
      RTOL_SRF = 2.0D-2
C
      TEST_RECIPROCITY = .TRUE.
C
      TEST_METHOD_VALIDITY   = .TRUE.
      TEST_GO_STATISTICS     = .FALSE.
      TEST_KA_GO_ONE_SURFACE = .FALSE.
C
      TEST_CONVERGENCE_KA   = .FALSE.
      TEST_CONVERGENCE_SOLS = .FALSE.
C     ------------------------------------------------------------------
C     Read input parameters.
C     ------------------------------------------------------------------
      OPEN(UNIT=10,FILE='ReflectionMatricesInput.dat',
     &     STATUS='OLD',IOSTAT=IOS)
      IF ( IOS .NE. 0 ) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'ERROR: ReflectionMatricesInput.dat cannot be opened.'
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
      READ(10,NML=ENSEMBLE_PARAMETERS,IOSTAT=IOS)
      IF ( IOS .NE. 0 ) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'ERROR reading namelist ENSEMBLE_PARAMETERS.'
        CLOSE(10)
        STOP
      END IF
C
      READ(10,NML=TEST_PARAMETERS,IOSTAT=IOS)
      IF ( IOS .NE. 0 ) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'ERROR reading namelist TEST_PARAMETERS.'
        CLOSE(10)
        STOP
      END IF
      CLOSE(10)
C     ------------------------------------------------------------------
C     Reflection-matrix output convention.
C
C     IREFCONV = 1: Native convention.
C         - Incident field  propagates upward.
C         - Reflected field propagates downward.
C         - Surface normal points downward.
C
C                             + Z
C                             |
C                /////////////|///////////////
C                -------------X--------------+ X
C                            +|\
C                           / | \
C                     E0   /  +  + ER
C                             N
C
C     IREFCONV = 2: Reversed convention.
C         - Incident field  propagates downward.
C         - Reflected field propagates upward.
C         - Surface normal points upward.
C                             +Z
C                      ER  +  |  / E0
C                           \ | /
C                            \|+
C                -------------X--------------+ X
C                /////////////////////////////
C
C     For IREFCONV = 2 the propagation directions and polarization
C     bases are transformed when the reflection matrices are written.
C     The internally computed matrices are not modified.
C     ------------------------------------------------------------------
      IF ( IREFCONV .NE. 1 .AND. IREFCONV .NE. 2 ) THEN
        WRITE(6,*)
        WRITE(6,'(A,I4)')
     &  'ERROR: invalid IREFCONV = ',IREFCONV
        STOP
      END IF
C     ------------------------------------------------------------------
C     Wavelength and length of computational domain.
C     ------------------------------------------------------------------
      IF ( WAVELENGTH .LE. 0.0D0 ) THEN
        WRITE(6,'(A)') 'ERROR: WAVELENGTH must be positive.'
        STOP
      END IF
      IF ( LXY_FACTOR .LE. 0.0D0 ) THEN
        WRITE(6,'(A)') 'ERROR: LXY_FACTOR must be positive.'
        STOP
      END IF
C
      LXY = LXY_FACTOR*WAVELENGTH
C     ------------------------------------------------------------------
C     Gaussian surface: selection of SIGMAH and CORRL.
C
C     Case 1: KA(MC) / SOLS(MC)
C                 SIGMAH = 0.1*lambda
C                 CORRL  = 2.0*lambda.
C
C     Case 2: KA(MC) / GO(MC)
C                 SIGMAH = 1.1*lambda
C                 If SMALL_SLOPE = .TRUE., then
C                    CORRL = 12.0*lambda
C                 Else
C                    CORRL = 6.0*lambda.
C
C     Case 3: GO_GAUSSIAN / GO_STAT
C                 SIGMAH = 0.5*lambda
C                 If SMALL_SLOPE = .TRUE., then
C                    CORRL = 5.0*lambda
C                 Else
C                    CORRL = 2.5*lambda.
C     ------------------------------------------------------------------
      IF (ICASE .LT. 1 .OR. ICASE .GT. 3)
     &  STOP 'ROUGH_SURFACE_REFLECTION_MATRICES: invalid ICASE'
      CALL ROUGH_SURFACE_TEST_CASE
     I   ( ICASE, SMALL_SLOPE, WAVELENGTH, LXY,
     O     SIGMAH, CORRL, NXYMIN )
C     ------------------------------------------------------------------
C     Methods evaluated in each test case.
C     ------------------------------------------------------------------
      DO_KA               = .FALSE.
      DO_SOLS             = .FALSE.
      DO_GO               = .FALSE.
      DO_GO_STAT          = .FALSE.
      DO_GO_MONTE_CARLO   = .FALSE.
C
      IF (ICASE .EQ. 1) THEN
        DO_KA   = .TRUE.
        DO_SOLS = .TRUE.
      ELSE IF (ICASE .EQ. 2) THEN
        DO_KA             = .TRUE.
        DO_GO             = .TRUE.
        DO_GO_MONTE_CARLO = .TRUE.
      ELSE IF (ICASE .EQ. 3) THEN
        DO_GO             = .TRUE.
        DO_GO_STAT        = .TRUE.
        DO_GO_MONTE_CARLO = .FALSE.
      ENDIF
C     ------------------------------------------------------------------
C     Refractive index.
C
C     IMREF:  1. Very dry soil:    DCMPLX(1.732D0,0.010D0)
C             2. Medium-dry soil: DCMPLX(3.57D0,0.25D0)
C             3. Wet soil:        DCMPLX(3.96D0,0.56D0)
C             4. Dry ice:         DCMPLX(1.775D0,0.001D0)
C             5. Reference case:  DCMPLX(1.5D0,0.0D0)
C     ------------------------------------------------------------------
      IF ( IMREF .EQ. 1 ) THEN
        MREF = DCMPLX(1.732D0,0.010D0)
      ELSE IF ( IMREF .EQ. 2 ) THEN
        MREF = DCMPLX(3.57D0,0.25D0)
      ELSE IF ( IMREF .EQ. 3 ) THEN
        MREF = DCMPLX(3.96D0,0.56D0)
      ELSE IF ( IMREF .EQ. 4 ) THEN
        MREF = DCMPLX(1.775D0,0.001D0)
      ELSE IF ( IMREF .EQ. 5 ) THEN
        MREF = DCMPLX(1.5D0,0.0D0)
      ELSE
        WRITE(6,*)
        WRITE(6,'(A,I4)')
     &  'ERROR: invalid IMREF = ',IMREF
        STOP
      END IF
C     ------------------------------------------------------------------
C     Surface realizations.
C
C       NSRF     : maximum number of surface realizations,
C       NSRFSTP  : number of realizations between convergence checks,
C       RTOL_SRF : relative ensemble-convergence tolerance.
C     ------------------------------------------------------------------
      IF ( NSRF .LE. 0 ) THEN
        WRITE(6,'(A)') 'ERROR: NSRF must be positive.'
        STOP
      END IF
      IF ( NSRFSTP .LE. 0 ) THEN
        WRITE(6,'(A)') 'ERROR: NSRFSTP must be positive.'
        STOP
      END IF
C     ------------------------------------------------------------------
C     Discrete ordinates for the reflection-matrix calculation.
C     ------------------------------------------------------------------
      IF ( NMU .LE. 0 ) THEN
        WRITE(6,'(A)') 'ERROR: NMU must be positive.'
        STOP
      END IF
      NPHI = 2*NMU
C     ------------------------------------------------------------------
C     NXY selection.
C     ------------------------------------------------------------------
      IF ( COMPUTE_NXY ) THEN
        CALL DETERMINE_NXY
     I     ( WAVELENGTH, SIGMAH, CORRL, LXY,
     O       NXY )
        IF (NXY .LT. NXYMIN) NXY = NXYMIN
        WRITE(6,'(A,I3)') 'Proposed NXY = ',NXY
        WRITE(6,'(A)') 'Enter to continue'
        READ(5,*)
      ELSE
        IF ( NXY .LE. 0 ) THEN
          WRITE(6,'(A)') 'ERROR: NXY must be positive.'
          STOP
        END IF
      END IF
C     ------------------------------------------------------------------
C     Optional one-realization KA/GO diagnostic. Only meaningful for
C     Case 2, for which the diagnostic uses the same physical surface
C     parameters as the main test.
C     ------------------------------------------------------------------
      IF (TEST_KA_GO_ONE_SURFACE .AND. ICASE .EQ. 2) THEN
        CALL DIAGNOSE_KA_GO_ONE_SURFACE
     I     ( NXY, WAVELENGTH, MREF,
     O       INFO )
        IF (INFO .NE. 0)
     &    STOP 'DIAGNOSE_KA_GO_ONE_SURFACE failed'
      ENDIF
C     ------------------------------------------------------------------
C     Construct angular grid.
C
C     THETA_MAXDO defines the angular range used for the discrete-
C     ordinate calculation and for the 2-D plots.
C
C     THETA_MAXERR defines the smaller angular range used only for the
C     comparison errors.
C     ------------------------------------------------------------------
      ALLOCATE( NPHI0(NMU), THETA(NMU), PHI(NMU,NPHI) )
C
      THETA_MAXDO  = THETA_MAXDO_DEG*PI/180.0D0
      THETA_MAXERR = THETA_MAXERR_DEG*PI/180.0D0
C
      MU_INC_PLOT  = DCOS(THETA_MAXDO)
      MU_SCAT_PLOT = MU_INC_PLOT
C
      MU_INC_ERR   = DCOS(THETA_MAXERR)
      MU_SCAT_ERR  = MU_INC_ERR
      CALL MAKE_ANGLE_SET
     I   ( NMU, NPHI, THETA_MAXDO,
     O     NPHI0, THETA, PHI, NDO )
      IF (MOD(NDO,2) .NE. 0)
     &  STOP 'ROUGH_SURFACE_REFLECTION_MATRICES: NDO must be even'
C
      NDO2 = NDO/2
      ALLOCATE( THETAUP(NDO2), PHIUP(NDO2) )
      ALLOCATE( THETADOWN(NDO2), PHIDOWN(NDO2) )
      ALLOCATE( JDOUP(NDO2), KDOUP(NDO2) )
      ALLOCATE( JDODOWN(NDO2), KDODOWN(NDO2) )
      ALLOCATE( IDOMAP(NMU,NPHI) )
C     ------------------------------------------------------------------
C     Separate upward and downward DO sets.
C     ------------------------------------------------------------------
      CALL MAKE_DO_ANGLE_SET
     I   ( NDO, NMU, NPHI, NPHI0, THETA, PHI, THETA_MAXDO,
     O     THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O     JDOUP, KDOUP, JDODOWN, KDODOWN, IDOMAP )
C     ------------------------------------------------------------------
C     Print physical and numerical validity diagnostics.
C     ------------------------------------------------------------------
      IF (TEST_METHOD_VALIDITY) THEN
        CALL PRINT_ROUGH_SURFACE_METHOD_VALIDITY
     I     ( WAVELENGTH, SIGMAH, CORRL, LXY, NXY, NSRF,
     I       MU_INC_ERR, MU_SCAT_ERR, CROSS2_MIN, DZ_MIN )
        WRITE(6,'(A)') 'Enter to continue'
        READ(5,*)
      ENDIF
C     ------------------------------------------------------------------
C     Choose incident direction for testing and the 2-D figures.
C     ------------------------------------------------------------------
      THETA_TARGET = THETA_TARGET_DEG*PI/180.0D0
      PHI_TARGET   = PHI_TARGET_DEG*PI/180.0D0
      DISTMIN      = 1.0D100
      IDOI_PLOT    = 1
      DO IDOI = 1, NDO2
        DTHETA = DABS(THETAUP(IDOI)-THETA_TARGET)
        DPHI   = DABS(PHIUP(IDOI)-PHI_TARGET)
        DPHI   = DMIN1(DPHI,2.0D0*PI-DPHI)
C
        DIST = DTHETA*DTHETA+DPHI*DPHI
        IF (DIST .LT. DISTMIN) THEN
          DISTMIN   = DIST
          IDOI_PLOT = IDOI
        ENDIF
      ENDDO
      WRITE(6,'(/A,I8)')
     & 'Incident DO used for 2-D plots = ',IDOI_PLOT
      WRITE(6,'(A,F12.5,A)')
     & 'Incident theta                 = ',
     & THETAUP(IDOI_PLOT)*RAD2DEG,' deg'
      WRITE(6,'(A,F12.5,A)')
     & 'Incident phi                   = ',
     & PHIUP(IDOI_PLOT)*RAD2DEG,' deg'
C     ------------------------------------------------------------------
C     Test GO statistics.
C     ------------------------------------------------------------------
      IF (TEST_GO_STATISTICS .AND. ICASE .EQ. 3) THEN
        THETA_INC = THETAUP(IDOI_PLOT)
        PHI_INC   = PHIUP(IDOI_PLOT)
C
C       Corresponding mean-plane specular downward direction.
        THETA_SCAT = PI-THETA_INC
        PHI_SCAT   = PHI_INC
C
        CALL TEST_IH_SECOND_MOMENT
     I     ( WAVELENGTH, SIGMAH, CORRL, LXY, NXY, NSRF,
     I       THETA_INC, PHI_INC, THETA_SCAT, PHI_SCAT )
        WRITE(6,'(A)') 'Enter to continue'
        READ(5,*)
      ENDIF
C     ------------------------------------------------------------------
C     Allocate reflection matrices.
C     ------------------------------------------------------------------
      IF (DO_KA)      ALLOCATE( RMAT_KA_MC(4,4,NDO2,NDO2) )
      IF (DO_SOLS)    ALLOCATE( RMAT_SOLS_MC(4,4,NDO2,NDO2) )
      IF (DO_GO)      ALLOCATE( RMAT_GO_MC(4,4,NDO2,NDO2) )
      IF (DO_GO_STAT) ALLOCATE( RMAT_GO_STAT(4,4,NDO2,NDO2) )
C     ------------------------------------------------------------------
C     Kirchhoff approximation.
C     ------------------------------------------------------------------
      IF (DO_KA) THEN
        WRITE(6,'(/A)')
     &   'Monte-Carlo Kirchhoff reflection matrix'
        WRITE(6,'(A)')
     &   '---------------------------------------'
        CALL ROUGH_SURFACE_KIRCHHOFF_MONTE_CARLO_OPENMP
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       LXY, NXY, NSRF, NSRFSTP, RTOL_SRF,
     I       NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O       RMAT_KA_MC )
C
C       --- convergence test ---
        IF (TEST_CONVERGENCE_KA) THEN
          ALLOCATE( RMAT_KA_MC1(4,4,NDO2,NDO2) )
          NXY1 = NXY + 8
          CALL ROUGH_SURFACE_KIRCHHOFF_MONTE_CARLO_OPENMP
     I       ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I         LXY, NXY1, NSRF, NSRFSTP, RTOL_SRF,
     I         NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O         RMAT_KA_MC1 )
          CALL CHECK_REFLECTION_MATRIX_NXY
     I       ( NDO2,
     I         RMAT_KA_MC, RMAT_KA_MC1 )
          DEALLOCATE( RMAT_KA_MC1 )
          STOP
        ENDIF
        CALL APPLY_ROUGH_SURFACE_SHADOWING
     I     ( SIGMAH, CORRL, NDO2,
     I       THETAUP, THETADOWN,
     O       RMAT_KA_MC )
C
        IF (TEST_RECIPROCITY) THEN
          CALL CHECK_REFLECTION_MATRIX_RECIPROCITY
     I       ( 'Kirchhoff Monte Carlo', NDO2,
     I         THETAUP, PHIUP,
     I         THETADOWN, PHIDOWN,
     I         RMAT_KA_MC )
        ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Second-order local-slope approximation.
C     ------------------------------------------------------------------
      IF (DO_SOLS) THEN
        WRITE(6,'(/A)')
     &   'Monte-Carlo second-order slope reflection matrix'
        WRITE(6,'(A)')
     &   '------------------------------------------------'
        CALL ROUGH_SURFACE_SOLS_MONTE_CARLO_OPENMP
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       LXY, NXY, NSRF, NSRFSTP, RTOL_SRF,
     I       NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O       RMAT_SOLS_MC )
C
C       --- convergence test ---
        IF (TEST_CONVERGENCE_SOLS) THEN
          ALLOCATE( RMAT_SOLS_MC1(4,4,NDO2,NDO2) )
          NXY1 = NXY + 8
          CALL ROUGH_SURFACE_SOLS_MONTE_CARLO_OPENMP
     I       ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I         LXY, NXY1, NSRF, NSRFSTP, RTOL_SRF,
     I         NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O         RMAT_SOLS_MC1 )
          CALL CHECK_REFLECTION_MATRIX_NXY
     I       ( NDO2,
     I         RMAT_SOLS_MC, RMAT_SOLS_MC1 )
          DEALLOCATE( RMAT_SOLS_MC1 )
          STOP
        ENDIF
        CALL APPLY_ROUGH_SURFACE_SHADOWING
     I     ( SIGMAH, CORRL, NDO2,
     I       THETAUP, THETADOWN,
     O       RMAT_SOLS_MC )
C
        IF (TEST_RECIPROCITY) THEN
          CALL CHECK_REFLECTION_MATRIX_RECIPROCITY
     I       ( 'Second-order local-slope MC', NDO2,
     I         THETAUP, PHIUP,
     I         THETADOWN, PHIDOWN,
     I         RMAT_SOLS_MC )
        ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Geometrical-optics method: Monte-Carlo GO or
C     finite-square Gaussian GO.
C     ------------------------------------------------------------------
      IF (DO_GO) THEN
        WRITE(6,'(/A)')
     &   'Geometrical-optics reflection matrix'
        WRITE(6,'(A)')
     &   '------------------------------------'
        IF (DO_GO_MONTE_CARLO) THEN
          GO_TITLE = 'Monte-Carlo geometrical optics'
          CALL ROUGH_SURFACE_GO_MONTE_CARLO_OPENMP
     I       ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I         LXY, NXY, NSRF, NSRFSTP, RTOL_SRF,
     I         NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O         RMAT_GO_MC )
        ELSE
          GO_TITLE = 'Finite-square Gaussian geometrical optics'
          CALL ROUGH_SURFACE_GO_GAUSSIAN_OPENMP
     I       ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I         LXY, NXY,
     I         NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O         RMAT_GO_MC )
        ENDIF
        CALL APPLY_ROUGH_SURFACE_SHADOWING
     I     ( SIGMAH, CORRL, NDO2,
     I       THETAUP, THETADOWN,
     O       RMAT_GO_MC )
C
        IF (TEST_RECIPROCITY) THEN
          CALL CHECK_REFLECTION_MATRIX_RECIPROCITY
     I       ( GO_TITLE, NDO2,
     I         THETAUP, PHIUP,
     I         THETADOWN, PHIDOWN,
     I         RMAT_GO_MC )
        ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Analytical/statistical GO.
C     ------------------------------------------------------------------
      IF (DO_GO_STAT) THEN
        WRITE(6,'(/A)')
     &   'Analytical geometrical-optics reflection matrix'
        WRITE(6,'(A)')
     &   '-----------------------------------------------'
        CALL ROUGH_SURFACE_GO_STATISTICAL
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O       RMAT_GO_STAT )
        CALL APPLY_ROUGH_SURFACE_SHADOWING
     I     ( SIGMAH, CORRL, NDO2,
     I       THETAUP, THETADOWN,
     O       RMAT_GO_STAT )
C
        IF (TEST_RECIPROCITY) THEN
          CALL CHECK_REFLECTION_MATRIX_RECIPROCITY
     I       ( 'Analytical statistical GO', NDO2,
     I         THETAUP, PHIUP,
     I         THETADOWN, PHIDOWN,
     I         RMAT_GO_STAT )
        ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Compute comparison errors.
C
C     Case 1: KA(MC) / SOLS(MC).
C     Case 2: KA(MC) / GO(MC).
C     Case 3: GO_GAUSSIAN / GO_STAT.
C     ------------------------------------------------------------------
      SUMREF_GO       = 0.0D0
      SUMDIF_GO       = 0.0D0
      SUMREF_KA       = 0.0D0
      SUMDIF_KA_GO    = 0.0D0
      SUMREF_KA_SOLS  = 0.0D0
      SUMDIF_KA_SOLS  = 0.0D0
C
      NPAIR_USED      = 0
      NPAIR_EXCLUDED  = 0
      DO IDOI = 1, NDO2
        IF (ICASE .GE. 2) THEN
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETAUP(IDOI), PHIUP(IDOI),
     O         SHAT, EPHI_S, ETHETA_S )
        ENDIF
        DO IDOS = 1, NDO2
          IEXCLUDE = 0
C
C         Restrict the comparison error to THETA_MAXERR.
C
          IF (THETAUP(IDOI) .GT. THETA_MAXERR+TOL)
     &      IEXCLUDE = 1
          IF (THETADOWN(IDOS) .LT. PI-THETA_MAXERR-TOL)
     &      IEXCLUDE = 1
C
C         Additional GO regularity conditions for Cases 2 and 3.
C
          IF (ICASE .GE. 2 .AND. IEXCLUDE .EQ. 0) THEN
            CALL DIRECTION_POLARIZATION_BASIS
     I         ( THETADOWN(IDOS), PHIDOWN(IDOS),
     O           KHAT_R, EPHI_R, ETHETA_R )
            CALL CHECK_REGULAR_ANGULAR_PAIR
     I         ( SHAT, KHAT_R,
     I           MU_INC_ERR, MU_SCAT_ERR, CROSS2_MIN, DZ_MIN,
     O           IEXCLUDE )
          ENDIF
          IF (IEXCLUDE .EQ. 1) THEN
            NPAIR_EXCLUDED = NPAIR_EXCLUDED+1
            CYCLE
          ENDIF
          NPAIR_USED = NPAIR_USED+1
          DO J = 1, 4
            DO I = 1, 4
              IF (ICASE .EQ. 1) THEN
C
C               --- KA(MC) versus SOLS(MC) ---
                DIFF_KA_SOLS = RMAT_KA_MC(I,J,IDOS,IDOI)
     &                       - RMAT_SOLS_MC(I,J,IDOS,IDOI)
                SUMDIF_KA_SOLS(I,J) = SUMDIF_KA_SOLS(I,J)
     &                              + DIFF_KA_SOLS*DIFF_KA_SOLS
                SUMREF_KA_SOLS(I,J) = SUMREF_KA_SOLS(I,J)
     &                              + RMAT_KA_MC(I,J,IDOS,IDOI)**2
              ELSE IF (ICASE .EQ. 2) THEN
C
C               --- KA(MC) versus GO(MC) ---
                DIFF_KA_GO = RMAT_KA_MC(I,J,IDOS,IDOI)
     &                     - RMAT_GO_MC(I,J,IDOS,IDOI)
                SUMDIF_KA_GO(I,J) = SUMDIF_KA_GO(I,J)
     &                            + DIFF_KA_GO*DIFF_KA_GO
                SUMREF_KA(I,J) = SUMREF_KA(I,J)
     &                         + RMAT_KA_MC(I,J,IDOS,IDOI)**2
              ELSE
C
C               --- finite-square Gaussian GO versus GO_STAT ---
                DIFF_GO = RMAT_GO_MC(I,J,IDOS,IDOI)
     &                  - RMAT_GO_STAT(I,J,IDOS,IDOI)
                SUMDIF_GO(I,J) = SUMDIF_GO(I,J)
     &                         + DIFF_GO*DIFF_GO
                SUMREF_GO(I,J) = SUMREF_GO(I,J)
     &                         + RMAT_GO_STAT(I,J,IDOS,IDOI)**2
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Element-wise relative errors.
C     ------------------------------------------------------------------
      ERR_GO      = 0.0D0
      ERR_KA_GO   = 0.0D0
      ERR_KA_SOLS = 0.0D0
C
      SUMREF_GO_ALL       = 0.0D0
      SUMDIF_GO_ALL       = 0.0D0
      SUMREF_KA_ALL       = 0.0D0
      SUMDIF_KA_GO_ALL    = 0.0D0
      SUMREF_KA_SOLS_ALL  = 0.0D0
      SUMDIF_KA_SOLS_ALL  = 0.0D0
      DO J = 1, 4
        DO I = 1, 4
          IF (ICASE .EQ. 1) THEN
            IF (SUMREF_KA_SOLS(I,J) .GT. 0.0D0)
     &        ERR_KA_SOLS(I,J) =
     &        DSQRT(SUMDIF_KA_SOLS(I,J)/SUMREF_KA_SOLS(I,J))
C
            SUMREF_KA_SOLS_ALL = SUMREF_KA_SOLS_ALL
     &                          + SUMREF_KA_SOLS(I,J)
            SUMDIF_KA_SOLS_ALL = SUMDIF_KA_SOLS_ALL
     &                          + SUMDIF_KA_SOLS(I,J)
          ELSE IF (ICASE .EQ. 2) THEN
            IF (SUMREF_KA(I,J) .GT. 0.0D0)
     &        ERR_KA_GO(I,J) =
     &        DSQRT(SUMDIF_KA_GO(I,J)/SUMREF_KA(I,J))
C
            SUMREF_KA_ALL = SUMREF_KA_ALL+SUMREF_KA(I,J)
            SUMDIF_KA_GO_ALL = SUMDIF_KA_GO_ALL
     &                        + SUMDIF_KA_GO(I,J)
          ELSE
            IF (SUMREF_GO(I,J) .GT. 0.0D0)
     &        ERR_GO(I,J) =
     &        DSQRT(SUMDIF_GO(I,J)/SUMREF_GO(I,J))
C
            SUMREF_GO_ALL = SUMREF_GO_ALL+SUMREF_GO(I,J)
            SUMDIF_GO_ALL = SUMDIF_GO_ALL+SUMDIF_GO(I,J)
          ENDIF
        ENDDO
      ENDDO

      IF (ICASE .EQ. 3) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'GO_GAUSS / GO_STAT element-wise errors'
        WRITE(6,'(A)')
     &  '---------------------------------------'
        DO I = 1, 4
          WRITE(6,'(4(1PE14.6,1X))')
     &      (ERR_GO(I,J),J=1,4)
        ENDDO
        WRITE(6,*)
      ENDIF
C     ------------------------------------------------------------------
C     Global errors.
C     ------------------------------------------------------------------
      ERR_GO_ALL      = 0.0D0
      ERR_KA_GO_ALL   = 0.0D0
      ERR_KA_SOLS_ALL = 0.0D0
      IF (ICASE .EQ. 1) THEN
        IF (SUMREF_KA_SOLS_ALL .GT. 0.0D0)
     &    ERR_KA_SOLS_ALL =
     &    DSQRT(SUMDIF_KA_SOLS_ALL/SUMREF_KA_SOLS_ALL)
      ELSE IF (ICASE .EQ. 2) THEN
        IF (SUMREF_KA_ALL .GT. 0.0D0)
     &    ERR_KA_GO_ALL =
     &    DSQRT(SUMDIF_KA_GO_ALL/SUMREF_KA_ALL)
      ELSE
        IF (SUMREF_GO_ALL .GT. 0.0D0)
     &    ERR_GO_ALL =
     &    DSQRT(SUMDIF_GO_ALL/SUMREF_GO_ALL)
      ENDIF
C     ------------------------------------------------------------------
C     Print comparison errors.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & 'Global reflection-matrix comparison error:'
      WRITE(6,'(A)')
     & '------------------------------------------'
c      WRITE(6,'(A,I8)')
c     & 'Direction pairs used          = ',NPAIR_USED
c      WRITE(6,'(A,I8)')
c     & 'Direction pairs excluded      = ',NPAIR_EXCLUDED
      IF (ICASE .EQ. 1) THEN
        WRITE(6,'(A,1PE16.8)')
     &   'Global KA_MC/SOLS_MC error   = ',ERR_KA_SOLS_ALL
      ELSE IF (ICASE .EQ. 2) THEN
        WRITE(6,'(A,1PE16.8)')
     &   'Global KA_MC/GO_MC error     = ',ERR_KA_GO_ALL
      ELSE
        WRITE(6,'(A,1PE16.8)')
     &   'Global GO_GAUSS/GO_STAT error= ',ERR_GO_ALL
      ENDIF
C     ------------------------------------------------------------------
C     Write reflection matrices to files.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & 'Results: Data Files'
      WRITE(6,'(A)')
     & '-------------------'
      IF (DO_KA) THEN
        FILENAME = 'Results/ReflectionMatrix_KA_MC.dat'
        CALL WRITE_REFLECTION_MATRIX_DO_CONVENTION
     I     ( FILENAME,
     I       'Monte-Carlo Kirchhoff',
     I       IREFCONV,
     I       NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT_KA_MC )
      ENDIF
      IF (DO_SOLS) THEN
        FILENAME = 'Results/ReflectionMatrix_SOLS_MC.dat'
        CALL WRITE_REFLECTION_MATRIX_DO_CONVENTION
     I     ( FILENAME,
     I       'Monte-Carlo second-order slope approximation',
     I       IREFCONV,
     I       NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT_SOLS_MC )
      ENDIF
      IF (DO_GO) THEN
        FILENAME = 'Results/ReflectionMatrix_GO.dat'
        CALL WRITE_REFLECTION_MATRIX_DO_CONVENTION
     I     ( FILENAME,
     I       GO_TITLE,
     I       IREFCONV,
     I       NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT_GO_MC )
      ENDIF
      IF (DO_GO_STAT) THEN
        FILENAME = 'Results/ReflectionMatrix_GO_STAT.dat'
        CALL WRITE_REFLECTION_MATRIX_DO_CONVENTION
     I     ( FILENAME,
     I       'Analytical geometrical optics',
     I       IREFCONV,
     I       NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT_GO_STAT )
      ENDIF
C     ------------------------------------------------------------------
C     Write the 2-D plotting files.
C     ------------------------------------------------------------------
      IF (DO_KA) THEN
        FILENAME = 'Results/Reflection2D_KA_MC.dat'
        CALL WRITE_REFLECTION_2D_DATA
     I     ( FILENAME,
     I       'Monte-Carlo Kirchhoff',
     I       NDO2, IDOI_PLOT,
     I       THETA_MAXDO, THETAUP, PHIUP, THETADOWN,
     I       NMU, NPHI, NPHI0, THETA, PHI, IDOMAP,
     I       RMAT_KA_MC,
     I       MU_INC_PLOT, MU_SCAT_PLOT,
     I       CROSS2_MIN, DZ_MIN )
      ELSE
        CALL SYSTEM('rm -f Results/Reflection2D_KA_MC.dat')
      ENDIF
      IF (DO_SOLS) THEN
        FILENAME = 'Results/Reflection2D_SOLS_MC.dat'
        CALL WRITE_REFLECTION_2D_DATA
     I     ( FILENAME,
     I       'Monte-Carlo second-order slope approximation',
     I       NDO2, IDOI_PLOT,
     I       THETA_MAXDO, THETAUP, PHIUP, THETADOWN,
     I       NMU, NPHI, NPHI0, THETA, PHI, IDOMAP,
     I       RMAT_SOLS_MC,
     I       MU_INC_PLOT, MU_SCAT_PLOT,
     I       CROSS2_MIN, DZ_MIN )
      ELSE
        CALL SYSTEM('rm -f Results/Reflection2D_SOLS_MC.dat')
      ENDIF
C
C     RMAT_GO_MC contains GO(MC) in Case 2 and GO_GAUSSIAN in Case 3.
      IF (DO_GO) THEN
        FILENAME = 'Results/Reflection2D_GO_MC.dat'
        CALL WRITE_REFLECTION_2D_DATA
     I     ( FILENAME,
     I       GO_TITLE,
     I       NDO2, IDOI_PLOT,
     I       THETA_MAXDO, THETAUP, PHIUP, THETADOWN,
     I       NMU, NPHI, NPHI0, THETA, PHI, IDOMAP,
     I       RMAT_GO_MC,
     I       MU_INC_PLOT, MU_SCAT_PLOT,
     I       CROSS2_MIN, DZ_MIN )
      ELSE
        CALL SYSTEM('rm -f Results/Reflection2D_GO_MC.dat')
      ENDIF
      IF (DO_GO_STAT) THEN
        FILENAME = 'Results/Reflection2D_GO_STAT.dat'
        CALL WRITE_REFLECTION_2D_DATA
     I     ( FILENAME,
     I       'Analytical geometrical optics',
     I       NDO2, IDOI_PLOT,
     I       THETA_MAXDO, THETAUP, PHIUP, THETADOWN,
     I       NMU, NPHI, NPHI0, THETA, PHI, IDOMAP,
     I       RMAT_GO_STAT,
     I       MU_INC_PLOT, MU_SCAT_PLOT,
     I       CROSS2_MIN, DZ_MIN )
      ELSE
        CALL SYSTEM('rm -f Results/Reflection2D_GO_STAT.dat')
      ENDIF
C     ------------------------------------------------------------------
C     Make the plots.
C       ICASE = 1 : KA(MC)       / SOLS(MC)
C       ICASE = 2 : KA(MC)       / GO(MC)
C       ICASE = 3 : GO_GAUSSIAN  / GO_STATISTICAL
C     ------------------------------------------------------------------
      IF (ICASE .EQ. 1) THEN
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=1" -p GnuPlot/R11_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=1" -p GnuPlot/R12_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=1" -p GnuPlot/R21_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=1" -p GnuPlot/R22_2D.plt')
      ELSE IF (ICASE .EQ. 2) THEN
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=2" -p GnuPlot/R11_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=2" -p GnuPlot/R12_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=2" -p GnuPlot/R21_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=2" -p GnuPlot/R22_2D.plt')
      ELSE IF (ICASE .EQ. 3) THEN
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=3" -p GnuPlot/R11_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=3" -p GnuPlot/R12_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=3" -p GnuPlot/R21_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=3" -p GnuPlot/R22_2D.plt')

      ENDIF
C     ------------------------------------------------------------------
C     Deallocate.
C     ------------------------------------------------------------------
      DEALLOCATE( NPHI0, THETA, PHI )
      DEALLOCATE( THETAUP, PHIUP, THETADOWN, PHIDOWN )
      DEALLOCATE( JDOUP, KDOUP, JDODOWN, KDODOWN, IDOMAP )
C
      IF (ALLOCATED(RMAT_KA_MC)) DEALLOCATE(RMAT_KA_MC)
      IF (ALLOCATED(RMAT_SOLS_MC)) DEALLOCATE(RMAT_SOLS_MC)
      IF (ALLOCATED(RMAT_GO_MC)) DEALLOCATE(RMAT_GO_MC)
      IF (ALLOCATED(RMAT_GO_STAT)) DEALLOCATE(RMAT_GO_STAT)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE ROUGH_SURFACE_REFLECTION_MATRICES( )
C     ------------------------------------------------------------------
C     Compute one of three representative approximation tests:
C
C       Case 1: KA(MC) versus SOLS(MC),
C       Case 2: KA(MC) versus GO(MC),
C       Case 3: finite-square Gaussian GO versus statistical GO.
C
C     Reflection-matrix convention:
C
C       incident field    : upward propagation,
C       reflected field   : downward propagation,
C       transmitted field : upward propagation,
C       surface normal    : downward.
C
C     Thus,
C         RMAT(I,J,IDOS,IDOI)
C     corresponds to
C     - incident direction:
C         THETA_INC  = THETAUP(IDOI),
C         PHI_INC    = PHIUP(IDOI),
C     - reflected direction:
C         THETA_SCAT = THETADOWN(IDOS),
C         PHI_SCAT   = PHIDOWN(IDOS).
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- main arguments ---
      INTEGER    NXY, NMU, NPHI, NSRF, NSRFSTP
      REAL*8     WAVELENGTH, SIGMAH, CORRL, LXY, RTOL_SRF
      REAL*8     THETA_MAXDO, THETA_MAXERR
      COMPLEX*16 MREF
C
C     --- local integers ---
      INTEGER    IMREF, ICASE, IREFCONV, NDO, NDO2, NXYMIN
      INTEGER    IDOI, IDOS
      INTEGER    I, J
      INTEGER    INFO
      INTEGER    IEXCLUDE
      INTEGER    NPAIR_USED, NPAIR_EXCLUDED
      INTEGER    IDOI_PLOT
      INTEGER    NXY1
C
C     --- angular-grid arrays ---
      INTEGER, ALLOCATABLE :: NPHI0(:)
      REAL*8, ALLOCATABLE :: THETA(:), PHI(:,:)
      REAL*8, ALLOCATABLE :: THETAUP(:), PHIUP(:)
      REAL*8, ALLOCATABLE :: THETADOWN(:), PHIDOWN(:)
      INTEGER, ALLOCATABLE :: JDOUP(:), KDOUP(:)
      INTEGER, ALLOCATABLE :: JDODOWN(:), KDODOWN(:)
      INTEGER, ALLOCATABLE :: IDOMAP(:,:)
C
C     --- reflection matrices ---
      REAL*8, ALLOCATABLE :: RMAT_KA_MC(:,:,:,:)
      REAL*8, ALLOCATABLE :: RMAT_SOLS_MC(:,:,:,:)
      REAL*8, ALLOCATABLE :: RMAT_GO_MC(:,:,:,:)
      REAL*8, ALLOCATABLE :: RMAT_GO_STAT(:,:,:,:)
C
      REAL*8, ALLOCATABLE :: RMAT_KA_MC1(:,:,:,:)
      REAL*8, ALLOCATABLE :: RMAT_SOLS_MC1(:,:,:,:)
C
C     --- vectors used to identify excluded angular pairs ---
      REAL*8     SHAT(3), KHAT_R(3)
      REAL*8     EPHI_S(3), ETHETA_S(3)
      REAL*8     EPHI_R(3), ETHETA_R(3)
C
C     --- GO / GO_STAT comparison ---
      REAL*8     SUMREF_GO(4,4), SUMDIF_GO(4,4)
      REAL*8     ERR_GO(4,4)
      REAL*8     SUMREF_GO_ALL, SUMDIF_GO_ALL
      REAL*8     ERR_GO_ALL
      REAL*8     DIFF_GO
C
C     --- KA_MC / GO_MC comparison ---
      REAL*8     SUMREF_KA(4,4), SUMDIF_KA_GO(4,4)
      REAL*8     ERR_KA_GO(4,4)
      REAL*8     SUMREF_KA_ALL, SUMDIF_KA_GO_ALL
      REAL*8     ERR_KA_GO_ALL
      REAL*8     DIFF_KA_GO
C
C     --- KA_MC / SOLS_MC comparison ---
      REAL*8     SUMREF_KA_SOLS(4,4)
      REAL*8     SUMDIF_KA_SOLS(4,4)
      REAL*8     ERR_KA_SOLS(4,4)
      REAL*8     SUMREF_KA_SOLS_ALL
      REAL*8     SUMDIF_KA_SOLS_ALL
      REAL*8     ERR_KA_SOLS_ALL
      REAL*8     DIFF_KA_SOLS
C
C     --- plot-angle selection ---
      REAL*8     PI, RAD2DEG
      REAL*8     THETA_TARGET, PHI_TARGET
      REAL*8     DTHETA, DPHI, DIST, DISTMIN
      CHARACTER*72 FILENAME
      CHARACTER*72 GO_TITLE
C
C     --- integral test ---
      REAL*8     THETA_INC, PHI_INC
      REAL*8     THETA_SCAT, PHI_SCAT
C
C     --- switches ---
      LOGICAL    COMPUTE_NXY, SMALL_SLOPE
      LOGICAL    TEST_METHOD_VALIDITY, TEST_GO_STATISTICS
      LOGICAL    TEST_CONVERGENCE_KA, TEST_CONVERGENCE_SOLS
      LOGICAL    TEST_KA_GO_ONE_SURFACE
      LOGICAL    TEST_RECIPROCITY
      LOGICAL    DO_GO_MONTE_CARLO
      LOGICAL    DO_KA, DO_SOLS, DO_GO, DO_GO_STAT
C
      REAL*8     TOL
      PARAMETER ( TOL = 1.0D-12 )
C     ------------------------------------------------------------------
C     Parameters defining the regular angular subset.
C
C     CROSS2_MIN excludes the singular antiparallel/collinear GO pairs.
C     DZ_MIN excludes stationary-phase geometries with vanishing
C     vertical direction difference.
C     ------------------------------------------------------------------
      REAL*8    MU_INC_PLOT, MU_SCAT_PLOT
      REAL*8    MU_INC_ERR, MU_SCAT_ERR
      REAL*8    CROSS2_MIN, DZ_MIN
      PARAMETER ( CROSS2_MIN = 1.0D-4 )
      PARAMETER ( DZ_MIN     = 1.0D-4 )
C
      PI      = DACOS(-1.0D0)
      RAD2DEG = 180.0D0/PI
C
      COMPUTE_NXY = .FALSE.
C
      TEST_RECIPROCITY = .TRUE.
C
      TEST_METHOD_VALIDITY  = .TRUE.
      TEST_GO_STATISTICS    = .FALSE.
      TEST_KA_GO_ONE_SURFACE= .FALSE.
C
      TEST_CONVERGENCE_KA   = .FALSE.
      TEST_CONVERGENCE_SOLS = .FALSE.
C     ------------------------------------------------------------------
C     Reflection-matrix output convention.
C
C     IREFCONV = 1: Native convention.
C         - Incident field  propagates upward.
C         - Reflected field propagates downward.
C         - Surface normal points downward.
C
C                             + Z
C                             |
C                /////////////|///////////////
C                -------------X--------------+ X
C                            +|\
C                           / | \
C                     E0   /  +  + ER
C                             N
C
C     IREFCONV = 2: Reversed convention.
C         - Incident field  propagates downward.
C         - Reflected field propagates upward.
C         - Surface normal points upward.
C                             +Z
C                      ER  +  |  / E0
C                           \ | /
C                            \|+
C                -------------X--------------+ X
C                /////////////////////////////
C
C
C     For IREFCONV = 2 the propagation directions and polarization
C     bases are transformed when the reflection matrices are written.
C     The internally computed matrices are not modified.
C
C     IN THE PRESENT APPLICATION, USE IREFCONV = 1
C     ------------------------------------------------------------------
      IREFCONV = 1
C     ------------------------------------------------------------------
C     Wavelength.
C     ------------------------------------------------------------------
      WAVELENGTH = 5.6D-2
C     ------------------------------------------------------------------
C     Length of computational domain.
C     ------------------------------------------------------------------
      LXY = 25.0D0*WAVELENGTH
C     ------------------------------------------------------------------
C     Gaussian surface: selection of SIGMAH and CORRL.
C
C     Case 1: KA(MC) / SOLS(MC)
C                 SIGMAH = 0.1*lambda
C                 CORRL  = 2.0*lambda.
C
C     Case 2: KA(MC) / GO(MC)
C                 SIGMAH = 1.1*lambda
C                 If SMALL_SLOPE = .TRUE., then
C                    CORRL = 12.0*lambda
C                 Else
C                    CORRL = 6.0*lambda.
C
C     Case 3: GO_GAUSSIAN / GO_STAT
C                 SIGMAH = 0.5*lambda
C                 If SMALL_SLOPE = .TRUE., then
C                    CORRL = 5.0*lambda
C                 Else
C                    CORRL = 2.5*lambda.
C     ------------------------------------------------------------------
      ICASE = 3
      SMALL_SLOPE = .TRUE.
C
      IF (ICASE .LT. 1 .OR. ICASE .GT. 3)
     &  STOP 'ROUGH_SURFACE_REFLECTION_MATRICES: invalid ICASE'
      CALL ROUGH_SURFACE_TEST_CASE
     I   ( ICASE, SMALL_SLOPE, WAVELENGTH, LXY,
     O     SIGMAH, CORRL, NXYMIN )
C     ------------------------------------------------------------------
C     Methods evaluated in each test case.
C     ------------------------------------------------------------------
      DO_KA               = .FALSE.
      DO_SOLS             = .FALSE.
      DO_GO               = .FALSE.
      DO_GO_STAT          = .FALSE.
      DO_GO_MONTE_CARLO   = .FALSE.
C
      IF (ICASE .EQ. 1) THEN
        DO_KA   = .TRUE.
        DO_SOLS = .TRUE.
      ELSE IF (ICASE .EQ. 2) THEN
        DO_KA             = .TRUE.
        DO_GO             = .TRUE.
        DO_GO_MONTE_CARLO = .TRUE.
      ELSE IF (ICASE .EQ. 3) THEN
        DO_GO             = .TRUE.
        DO_GO_STAT        = .TRUE.
        DO_GO_MONTE_CARLO = .FALSE.
      ENDIF
C     ------------------------------------------------------------------
C     Refractive index.
C
C     IMREF:  1. Very dry soil:    DCMPLX(1.732D0,0.010D0)
C             2. Medium-dry soil: DCMPLX(3.57D0,0.25D0)
C             3. Wet soil:        DCMPLX(3.96D0,0.56D0)
C             4. Dry ice:         DCMPLX(1.775D0,0.001D0)
C             5. Reference case:  DCMPLX(1.5D0,0.0D0)
C     ------------------------------------------------------------------
      IMREF = 1
      IF ( IMREF .EQ. 1 ) THEN
        MREF = DCMPLX(1.732D0,0.010D0)
      ELSE IF ( IMREF .EQ. 2 ) THEN
        MREF = DCMPLX(3.57D0,0.25D0)
      ELSE IF ( IMREF .EQ. 3 ) THEN
        MREF = DCMPLX(3.96D0,0.56D0)
      ELSE IF ( IMREF .EQ. 4 ) THEN
        MREF = DCMPLX(1.775D0,0.001D0)
      ELSE
        MREF = DCMPLX(1.5D0,0.0D0)
      ENDIF
C     ------------------------------------------------------------------
C     Surface realizations.
C
C       NSRF     : maximum number of surface realizations,
C       NSRFSTP  : number of realizations between convergence checks,
C       RTOL_SRF : relative ensemble-convergence tolerance.
C     ------------------------------------------------------------------
      NSRF     = 500
      NSRFSTP  = 10
      RTOL_SRF = 2.0D-2
C     ------------------------------------------------------------------
C     Discrete ordinates for the reflection-matrix calculation.
C     ------------------------------------------------------------------
      NMU  = 16
      NPHI = 2*NMU
C     ------------------------------------------------------------------
C     NXY selection.
C     ------------------------------------------------------------------
      IF ( COMPUTE_NXY ) THEN
        CALL DETERMINE_NXY
     I     ( WAVELENGTH, SIGMAH, CORRL, LXY,
     O       NXY )
        IF (NXY .LT. NXYMIN) NXY = NXYMIN
        WRITE(6,'(A,I3)') 'Proposed NXY = ',NXY
        WRITE(6,'(A)') 'Enter to continue'
        READ(5,*)
      ELSE
        IF (ICASE .EQ. 1) THEN
          NXY = 128
        ELSE IF (ICASE .EQ. 2) THEN
          NXY = 128
        ELSE IF (ICASE .EQ. 3) THEN
          NXY = 256
        END IF
      END IF
C     ------------------------------------------------------------------
C     Optional one-realization KA/GO diagnostic. Only meaningful for
C     Case 2, for which the diagnostic uses the same physical surface
C     parameters as the main test.
C     ------------------------------------------------------------------
      IF (TEST_KA_GO_ONE_SURFACE .AND. ICASE .EQ. 2) THEN
        CALL DIAGNOSE_KA_GO_ONE_SURFACE
     I     ( NXY, WAVELENGTH, MREF,
     O       INFO )
        IF (INFO .NE. 0)
     &    STOP 'DIAGNOSE_KA_GO_ONE_SURFACE failed'
      ENDIF
C     ------------------------------------------------------------------
C     Construct angular grid.
C
C     THETA_MAXDO defines the angular range used for the discrete-
C     ordinate calculation and for the 2-D plots.
C
C     THETA_MAXERR defines the smaller angular range used only for the
C     comparison errors.
C     ------------------------------------------------------------------
      ALLOCATE( NPHI0(NMU), THETA(NMU), PHI(NMU,NPHI) )
C
      THETA_MAXDO  = 60.0D0*PI/180.0D0
      IF ( ICASE .EQ. 3  ) THETA_MAXDO  = 90.0D0*PI/180.0D0
C
      THETA_MAXERR = 60.0D0*PI/180.0D0
C
      MU_INC_PLOT  = DCOS(THETA_MAXDO)
      MU_SCAT_PLOT = MU_INC_PLOT
C
      MU_INC_ERR   = DCOS(THETA_MAXERR)
      MU_SCAT_ERR  = MU_INC_ERR
      CALL MAKE_ANGLE_SET
     I   ( NMU, NPHI, THETA_MAXDO,
     O     NPHI0, THETA, PHI, NDO )
      IF (MOD(NDO,2) .NE. 0)
     &  STOP 'ROUGH_SURFACE_REFLECTION_MATRICES: NDO must be even'
C
      NDO2 = NDO/2
      ALLOCATE( THETAUP(NDO2), PHIUP(NDO2) )
      ALLOCATE( THETADOWN(NDO2), PHIDOWN(NDO2) )
      ALLOCATE( JDOUP(NDO2), KDOUP(NDO2) )
      ALLOCATE( JDODOWN(NDO2), KDODOWN(NDO2) )
      ALLOCATE( IDOMAP(NMU,NPHI) )
C     ------------------------------------------------------------------
C     Separate upward and downward DO sets.
C     ------------------------------------------------------------------
      CALL MAKE_DO_ANGLE_SET
     I   ( NDO, NMU, NPHI, NPHI0, THETA, PHI, THETA_MAXDO,
     O     THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O     JDOUP, KDOUP, JDODOWN, KDODOWN, IDOMAP )
C     ------------------------------------------------------------------
C     Print physical and numerical validity diagnostics.
C     ------------------------------------------------------------------
      IF (TEST_METHOD_VALIDITY) THEN
        CALL PRINT_ROUGH_SURFACE_METHOD_VALIDITY
     I     ( WAVELENGTH, SIGMAH, CORRL, LXY, NXY, NSRF,
     I       MU_INC_ERR, MU_SCAT_ERR, CROSS2_MIN, DZ_MIN )
        WRITE(6,'(A)') 'Enter to continue'
        READ(5,*)
      ENDIF
C     ------------------------------------------------------------------
C     Choose incident direction for testing and the 2-D figures.
C     ------------------------------------------------------------------
      THETA_TARGET = 30.D0 * PI/180.D0   !PI/4.0D0
      PHI_TARGET   = 60.D0 * PI/180.D0   !PI/4.0D0
      DISTMIN      = 1.0D100
      IDOI_PLOT    = 1
      DO IDOI = 1, NDO2
        DTHETA = DABS(THETAUP(IDOI)-THETA_TARGET)
        DPHI   = DABS(PHIUP(IDOI)-PHI_TARGET)
        DPHI   = DMIN1(DPHI,2.0D0*PI-DPHI)
C
        DIST = DTHETA*DTHETA+DPHI*DPHI
        IF (DIST .LT. DISTMIN) THEN
          DISTMIN   = DIST
          IDOI_PLOT = IDOI
        ENDIF
      ENDDO
      WRITE(6,'(/A,I8)')
     & 'Incident DO used for 2-D plots = ',IDOI_PLOT
      WRITE(6,'(A,F12.5,A)')
     & 'Incident theta                 = ',
     & THETAUP(IDOI_PLOT)*RAD2DEG,' deg'
      WRITE(6,'(A,F12.5,A)')
     & 'Incident phi                   = ',
     & PHIUP(IDOI_PLOT)*RAD2DEG,' deg'
C     ------------------------------------------------------------------
C     Test GO statistics.
C     ------------------------------------------------------------------
      IF (TEST_GO_STATISTICS .AND. ICASE .EQ. 3) THEN
        THETA_INC = THETAUP(IDOI_PLOT)
        PHI_INC   = PHIUP(IDOI_PLOT)
C
C       Corresponding mean-plane specular downward direction.
        THETA_SCAT = PI-THETA_INC
        PHI_SCAT   = PHI_INC
C
        CALL TEST_IH_SECOND_MOMENT
     I     ( WAVELENGTH, SIGMAH, CORRL, LXY, NXY, NSRF,
     I       THETA_INC, PHI_INC, THETA_SCAT, PHI_SCAT )
        WRITE(6,'(A)') 'Enter to continue'
        READ(5,*)
      ENDIF
C     ------------------------------------------------------------------
C     Allocate reflection matrices.
C     ------------------------------------------------------------------
      IF (DO_KA)      ALLOCATE( RMAT_KA_MC(4,4,NDO2,NDO2) )
      IF (DO_SOLS)    ALLOCATE( RMAT_SOLS_MC(4,4,NDO2,NDO2) )
      IF (DO_GO)      ALLOCATE( RMAT_GO_MC(4,4,NDO2,NDO2) )
      IF (DO_GO_STAT) ALLOCATE( RMAT_GO_STAT(4,4,NDO2,NDO2) )
C     ------------------------------------------------------------------
C     Kirchhoff approximation.
C     ------------------------------------------------------------------
      IF (DO_KA) THEN
        WRITE(6,'(/A)')
     &   'Monte-Carlo Kirchhoff reflection matrix'
        WRITE(6,'(A)')
     &   '---------------------------------------'
        CALL ROUGH_SURFACE_KIRCHHOFF_MONTE_CARLO_OPENMP
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       LXY, NXY, NSRF, NSRFSTP, RTOL_SRF,
     I       NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O       RMAT_KA_MC )
C
C       --- convergence test ---
        IF (TEST_CONVERGENCE_KA) THEN
          ALLOCATE( RMAT_KA_MC1(4,4,NDO2,NDO2) )
          NXY1 = NXY + 8
          CALL ROUGH_SURFACE_KIRCHHOFF_MONTE_CARLO_OPENMP
     I       ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I         LXY, NXY1, NSRF, NSRFSTP, RTOL_SRF,
     I         NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O         RMAT_KA_MC1 )
          CALL CHECK_REFLECTION_MATRIX_NXY
     I       ( NDO2,
     I         RMAT_KA_MC, RMAT_KA_MC1 )
          DEALLOCATE( RMAT_KA_MC1 )
          STOP
        ENDIF
        CALL APPLY_ROUGH_SURFACE_SHADOWING
     I     ( SIGMAH, CORRL, NDO2,
     I       THETAUP, THETADOWN,
     O       RMAT_KA_MC )
C
        IF (TEST_RECIPROCITY) THEN
          CALL CHECK_REFLECTION_MATRIX_RECIPROCITY
     I       ( 'Kirchhoff Monte Carlo', NDO2,
     I         THETAUP, PHIUP,
     I         THETADOWN, PHIDOWN,
     I         RMAT_KA_MC )
        ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Second-order local-slope approximation.
C     ------------------------------------------------------------------
      IF (DO_SOLS) THEN
        WRITE(6,'(/A)')
     &   'Monte-Carlo second-order slope reflection matrix'
        WRITE(6,'(A)')
     &   '------------------------------------------------'
        CALL ROUGH_SURFACE_SOLS_MONTE_CARLO_OPENMP
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       LXY, NXY, NSRF, NSRFSTP, RTOL_SRF,
     I       NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O       RMAT_SOLS_MC )
C
C       --- convergence test ---
        IF (TEST_CONVERGENCE_SOLS) THEN
          ALLOCATE( RMAT_SOLS_MC1(4,4,NDO2,NDO2) )
          NXY1 = NXY + 8
          CALL ROUGH_SURFACE_SOLS_MONTE_CARLO_OPENMP
     I       ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I         LXY, NXY1, NSRF, NSRFSTP, RTOL_SRF,
     I         NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O         RMAT_SOLS_MC1 )
          CALL CHECK_REFLECTION_MATRIX_NXY
     I       ( NDO2,
     I         RMAT_SOLS_MC, RMAT_SOLS_MC1 )
          DEALLOCATE( RMAT_SOLS_MC1 )
          STOP
        ENDIF
        CALL APPLY_ROUGH_SURFACE_SHADOWING
     I     ( SIGMAH, CORRL, NDO2,
     I       THETAUP, THETADOWN,
     O       RMAT_SOLS_MC )
C
        IF (TEST_RECIPROCITY) THEN
          CALL CHECK_REFLECTION_MATRIX_RECIPROCITY
     I       ( 'Second-order local-slope MC', NDO2,
     I         THETAUP, PHIUP,
     I         THETADOWN, PHIDOWN,
     I         RMAT_SOLS_MC )
        ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Geometrical-optics method: Monte-Carlo GO or
C     finite-square Gaussian GO.
C     ------------------------------------------------------------------
      IF (DO_GO) THEN
        WRITE(6,'(/A)')
     &   'Geometrical-optics reflection matrix'
        WRITE(6,'(A)')
     &   '------------------------------------'
        IF (DO_GO_MONTE_CARLO) THEN
          GO_TITLE = 'Monte-Carlo geometrical optics'
          CALL ROUGH_SURFACE_GO_MONTE_CARLO_OPENMP
     I       ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I         LXY, NXY, NSRF, NSRFSTP, RTOL_SRF,
     I         NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O         RMAT_GO_MC )
        ELSE
          GO_TITLE = 'Finite-square Gaussian geometrical optics'
          CALL ROUGH_SURFACE_GO_GAUSSIAN_OPENMP
     I       ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I         LXY, NXY,
     I         NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O         RMAT_GO_MC )
        ENDIF
        CALL APPLY_ROUGH_SURFACE_SHADOWING
     I     ( SIGMAH, CORRL, NDO2,
     I       THETAUP, THETADOWN,
     O       RMAT_GO_MC )
C
        IF (TEST_RECIPROCITY) THEN
          CALL CHECK_REFLECTION_MATRIX_RECIPROCITY
     I       ( GO_TITLE, NDO2,
     I         THETAUP, PHIUP,
     I         THETADOWN, PHIDOWN,
     I         RMAT_GO_MC )
        ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Analytical/statistical GO.
C     ------------------------------------------------------------------
      IF (DO_GO_STAT) THEN
        WRITE(6,'(/A)')
     &   'Analytical geometrical-optics reflection matrix'
        WRITE(6,'(A)')
     &   '-----------------------------------------------'
        CALL ROUGH_SURFACE_GO_STATISTICAL
     I     ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I       NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O       RMAT_GO_STAT )
        CALL APPLY_ROUGH_SURFACE_SHADOWING
     I     ( SIGMAH, CORRL, NDO2,
     I       THETAUP, THETADOWN,
     O       RMAT_GO_STAT )
C
        IF (TEST_RECIPROCITY) THEN
          CALL CHECK_REFLECTION_MATRIX_RECIPROCITY
     I       ( 'Analytical statistical GO', NDO2,
     I         THETAUP, PHIUP,
     I         THETADOWN, PHIDOWN,
     I         RMAT_GO_STAT )
        ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Compute comparison errors.
C
C     Case 1: KA(MC) / SOLS(MC).
C     Case 2: KA(MC) / GO(MC).
C     Case 3: GO_GAUSSIAN / GO_STAT.
C     ------------------------------------------------------------------
      SUMREF_GO       = 0.0D0
      SUMDIF_GO       = 0.0D0
      SUMREF_KA       = 0.0D0
      SUMDIF_KA_GO    = 0.0D0
      SUMREF_KA_SOLS  = 0.0D0
      SUMDIF_KA_SOLS  = 0.0D0
C
      NPAIR_USED      = 0
      NPAIR_EXCLUDED  = 0
      DO IDOI = 1, NDO2
        IF (ICASE .GE. 2) THEN
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETAUP(IDOI), PHIUP(IDOI),
     O         SHAT, EPHI_S, ETHETA_S )
        ENDIF
        DO IDOS = 1, NDO2
          IEXCLUDE = 0
C
C         Restrict the comparison error to THETA_MAXERR.
C
          IF (THETAUP(IDOI) .GT. THETA_MAXERR+TOL)
     &      IEXCLUDE = 1
          IF (THETADOWN(IDOS) .LT. PI-THETA_MAXERR-TOL)
     &      IEXCLUDE = 1
C
C         Additional GO regularity conditions for Cases 2 and 3.
C
          IF (ICASE .GE. 2 .AND. IEXCLUDE .EQ. 0) THEN
            CALL DIRECTION_POLARIZATION_BASIS
     I         ( THETADOWN(IDOS), PHIDOWN(IDOS),
     O           KHAT_R, EPHI_R, ETHETA_R )
            CALL CHECK_REGULAR_ANGULAR_PAIR
     I         ( SHAT, KHAT_R,
     I           MU_INC_ERR, MU_SCAT_ERR, CROSS2_MIN, DZ_MIN,
     O           IEXCLUDE )
          ENDIF
          IF (IEXCLUDE .EQ. 1) THEN
            NPAIR_EXCLUDED = NPAIR_EXCLUDED+1
            CYCLE
          ENDIF
          NPAIR_USED = NPAIR_USED+1
          DO J = 1, 4
            DO I = 1, 4
              IF (ICASE .EQ. 1) THEN
C
C               --- KA(MC) versus SOLS(MC) ---
                DIFF_KA_SOLS = RMAT_KA_MC(I,J,IDOS,IDOI)
     &                       - RMAT_SOLS_MC(I,J,IDOS,IDOI)
                SUMDIF_KA_SOLS(I,J) = SUMDIF_KA_SOLS(I,J)
     &                              + DIFF_KA_SOLS*DIFF_KA_SOLS
                SUMREF_KA_SOLS(I,J) = SUMREF_KA_SOLS(I,J)
     &                              + RMAT_KA_MC(I,J,IDOS,IDOI)**2
              ELSE IF (ICASE .EQ. 2) THEN
C
C               --- KA(MC) versus GO(MC) ---
                DIFF_KA_GO = RMAT_KA_MC(I,J,IDOS,IDOI)
     &                     - RMAT_GO_MC(I,J,IDOS,IDOI)
                SUMDIF_KA_GO(I,J) = SUMDIF_KA_GO(I,J)
     &                            + DIFF_KA_GO*DIFF_KA_GO
                SUMREF_KA(I,J) = SUMREF_KA(I,J)
     &                         + RMAT_KA_MC(I,J,IDOS,IDOI)**2
              ELSE
C
C               --- finite-square Gaussian GO versus GO_STAT ---
                DIFF_GO = RMAT_GO_MC(I,J,IDOS,IDOI)
     &                  - RMAT_GO_STAT(I,J,IDOS,IDOI)
                SUMDIF_GO(I,J) = SUMDIF_GO(I,J)
     &                         + DIFF_GO*DIFF_GO
                SUMREF_GO(I,J) = SUMREF_GO(I,J)
     &                         + RMAT_GO_STAT(I,J,IDOS,IDOI)**2
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Element-wise relative errors.
C     ------------------------------------------------------------------
      ERR_GO      = 0.0D0
      ERR_KA_GO   = 0.0D0
      ERR_KA_SOLS = 0.0D0
C
      SUMREF_GO_ALL       = 0.0D0
      SUMDIF_GO_ALL       = 0.0D0
      SUMREF_KA_ALL       = 0.0D0
      SUMDIF_KA_GO_ALL    = 0.0D0
      SUMREF_KA_SOLS_ALL  = 0.0D0
      SUMDIF_KA_SOLS_ALL  = 0.0D0
      DO J = 1, 4
        DO I = 1, 4
          IF (ICASE .EQ. 1) THEN
            IF (SUMREF_KA_SOLS(I,J) .GT. 0.0D0)
     &        ERR_KA_SOLS(I,J) =
     &        DSQRT(SUMDIF_KA_SOLS(I,J)/SUMREF_KA_SOLS(I,J))
C
            SUMREF_KA_SOLS_ALL = SUMREF_KA_SOLS_ALL
     &                          + SUMREF_KA_SOLS(I,J)
            SUMDIF_KA_SOLS_ALL = SUMDIF_KA_SOLS_ALL
     &                          + SUMDIF_KA_SOLS(I,J)
          ELSE IF (ICASE .EQ. 2) THEN
            IF (SUMREF_KA(I,J) .GT. 0.0D0)
     &        ERR_KA_GO(I,J) =
     &        DSQRT(SUMDIF_KA_GO(I,J)/SUMREF_KA(I,J))
C
            SUMREF_KA_ALL = SUMREF_KA_ALL+SUMREF_KA(I,J)
            SUMDIF_KA_GO_ALL = SUMDIF_KA_GO_ALL
     &                        + SUMDIF_KA_GO(I,J)
          ELSE
            IF (SUMREF_GO(I,J) .GT. 0.0D0)
     &        ERR_GO(I,J) =
     &        DSQRT(SUMDIF_GO(I,J)/SUMREF_GO(I,J))
C
            SUMREF_GO_ALL = SUMREF_GO_ALL+SUMREF_GO(I,J)
            SUMDIF_GO_ALL = SUMDIF_GO_ALL+SUMDIF_GO(I,J)
          ENDIF
        ENDDO
      ENDDO

      IF (ICASE .EQ. 3) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'GO_GAUSS / GO_STAT element-wise errors'
        WRITE(6,'(A)')
     &  '---------------------------------------'
        DO I = 1, 4
          WRITE(6,'(4(1PE14.6,1X))')
     &      (ERR_GO(I,J),J=1,4)
        ENDDO
        WRITE(6,*)
      ENDIF
C     ------------------------------------------------------------------
C     Global errors.
C     ------------------------------------------------------------------
      ERR_GO_ALL      = 0.0D0
      ERR_KA_GO_ALL   = 0.0D0
      ERR_KA_SOLS_ALL = 0.0D0
      IF (ICASE .EQ. 1) THEN
        IF (SUMREF_KA_SOLS_ALL .GT. 0.0D0)
     &    ERR_KA_SOLS_ALL =
     &    DSQRT(SUMDIF_KA_SOLS_ALL/SUMREF_KA_SOLS_ALL)
      ELSE IF (ICASE .EQ. 2) THEN
        IF (SUMREF_KA_ALL .GT. 0.0D0)
     &    ERR_KA_GO_ALL =
     &    DSQRT(SUMDIF_KA_GO_ALL/SUMREF_KA_ALL)
      ELSE
        IF (SUMREF_GO_ALL .GT. 0.0D0)
     &    ERR_GO_ALL =
     &    DSQRT(SUMDIF_GO_ALL/SUMREF_GO_ALL)
      ENDIF
C     ------------------------------------------------------------------
C     Print comparison errors.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & 'Global reflection-matrix comparison error:'
      WRITE(6,'(A)')
     & '------------------------------------------'
c      WRITE(6,'(A,I8)')
c     & 'Direction pairs used          = ',NPAIR_USED
c      WRITE(6,'(A,I8)')
c     & 'Direction pairs excluded      = ',NPAIR_EXCLUDED
      IF (ICASE .EQ. 1) THEN
        WRITE(6,'(A,1PE16.8)')
     &   'Global KA_MC/SOLS_MC error   = ',ERR_KA_SOLS_ALL
      ELSE IF (ICASE .EQ. 2) THEN
        WRITE(6,'(A,1PE16.8)')
     &   'Global KA_MC/GO_MC error     = ',ERR_KA_GO_ALL
      ELSE
        WRITE(6,'(A,1PE16.8)')
     &   'Global GO_GAUSS/GO_STAT error= ',ERR_GO_ALL
      ENDIF
C     ------------------------------------------------------------------
C     Write reflection matrices to files.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & 'Results: Data Files'
      WRITE(6,'(A)')
     & '-------------------'
      IF (DO_KA) THEN
        FILENAME = 'Results/ReflectionMatrix_KA_MC.dat'
        CALL WRITE_REFLECTION_MATRIX_DO_CONVENTION
     I     ( FILENAME,
     I       'Monte-Carlo Kirchhoff',
     I       IREFCONV,
     I       NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT_KA_MC )
      ENDIF
      IF (DO_SOLS) THEN
        FILENAME = 'Results/ReflectionMatrix_SOLS_MC.dat'
        CALL WRITE_REFLECTION_MATRIX_DO_CONVENTION
     I     ( FILENAME,
     I       'Monte-Carlo second-order slope approximation',
     I       IREFCONV,
     I       NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT_SOLS_MC )
      ENDIF
      IF (DO_GO) THEN
        FILENAME = 'Results/ReflectionMatrix_GO.dat'
        CALL WRITE_REFLECTION_MATRIX_DO_CONVENTION
     I     ( FILENAME,
     I       GO_TITLE,
     I       IREFCONV,
     I       NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT_GO_MC )
      ENDIF
      IF (DO_GO_STAT) THEN
        FILENAME = 'Results/ReflectionMatrix_GO_STAT.dat'
        CALL WRITE_REFLECTION_MATRIX_DO_CONVENTION
     I     ( FILENAME,
     I       'Analytical geometrical optics',
     I       IREFCONV,
     I       NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT_GO_STAT )
      ENDIF
C     ------------------------------------------------------------------
C     Write the 2-D plotting files.
C     ------------------------------------------------------------------
      IF (DO_KA) THEN
        FILENAME = 'Results/Reflection2D_KA_MC.dat'
        CALL WRITE_REFLECTION_2D_DATA
     I     ( FILENAME,
     I       'Monte-Carlo Kirchhoff',
     I       NDO2, IDOI_PLOT,
     I       THETA_MAXDO, THETAUP, PHIUP, THETADOWN,
     I       NMU, NPHI, NPHI0, THETA, PHI, IDOMAP,
     I       RMAT_KA_MC,
     I       MU_INC_PLOT, MU_SCAT_PLOT,
     I       CROSS2_MIN, DZ_MIN )
      ELSE
        CALL SYSTEM('rm -f Results/Reflection2D_KA_MC.dat')
      ENDIF
      IF (DO_SOLS) THEN
        FILENAME = 'Results/Reflection2D_SOLS_MC.dat'
        CALL WRITE_REFLECTION_2D_DATA
     I     ( FILENAME,
     I       'Monte-Carlo second-order slope approximation',
     I       NDO2, IDOI_PLOT,
     I       THETA_MAXDO, THETAUP, PHIUP, THETADOWN,
     I       NMU, NPHI, NPHI0, THETA, PHI, IDOMAP,
     I       RMAT_SOLS_MC,
     I       MU_INC_PLOT, MU_SCAT_PLOT,
     I       CROSS2_MIN, DZ_MIN )
      ELSE
        CALL SYSTEM('rm -f Results/Reflection2D_SOLS_MC.dat')
      ENDIF
C
C     RMAT_GO_MC contains GO(MC) in Case 2 and GO_GAUSSIAN in Case 3.
      IF (DO_GO) THEN
        FILENAME = 'Results/Reflection2D_GO_MC.dat'
        CALL WRITE_REFLECTION_2D_DATA
     I     ( FILENAME,
     I       GO_TITLE,
     I       NDO2, IDOI_PLOT,
     I       THETA_MAXDO, THETAUP, PHIUP, THETADOWN,
     I       NMU, NPHI, NPHI0, THETA, PHI, IDOMAP,
     I       RMAT_GO_MC,
     I       MU_INC_PLOT, MU_SCAT_PLOT,
     I       CROSS2_MIN, DZ_MIN )
      ELSE
        CALL SYSTEM('rm -f Results/Reflection2D_GO_MC.dat')
      ENDIF
      IF (DO_GO_STAT) THEN
        FILENAME = 'Results/Reflection2D_GO_STAT.dat'
        CALL WRITE_REFLECTION_2D_DATA
     I     ( FILENAME,
     I       'Analytical geometrical optics',
     I       NDO2, IDOI_PLOT,
     I       THETA_MAXDO, THETAUP, PHIUP, THETADOWN,
     I       NMU, NPHI, NPHI0, THETA, PHI, IDOMAP,
     I       RMAT_GO_STAT,
     I       MU_INC_PLOT, MU_SCAT_PLOT,
     I       CROSS2_MIN, DZ_MIN )
      ELSE
        CALL SYSTEM('rm -f Results/Reflection2D_GO_STAT.dat')
      ENDIF
C     ------------------------------------------------------------------
C     Make the plots.
C       ICASE = 1 : KA(MC)       / SOLS(MC)
C       ICASE = 2 : KA(MC)       / GO(MC)
C       ICASE = 3 : GO_GAUSSIAN  / GO_STATISTICAL
C     ------------------------------------------------------------------
      IF (ICASE .EQ. 1) THEN
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=1" -p GnuPlot/R11_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=1" -p GnuPlot/R12_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=1" -p GnuPlot/R21_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=1" -p GnuPlot/R22_2D.plt')
      ELSE IF (ICASE .EQ. 2) THEN
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=2" -p GnuPlot/R11_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=2" -p GnuPlot/R12_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=2" -p GnuPlot/R21_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=2" -p GnuPlot/R22_2D.plt')
      ELSE IF (ICASE .EQ. 3) THEN
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=3" -p GnuPlot/R11_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=3" -p GnuPlot/R12_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=3" -p GnuPlot/R21_2D.plt')
        CALL SYSTEM(
     &   'gnuplot -e "ICASE=3" -p GnuPlot/R22_2D.plt')

      ENDIF
C     ------------------------------------------------------------------
C     Deallocate.
C     ------------------------------------------------------------------
      DEALLOCATE( NPHI0, THETA, PHI )
      DEALLOCATE( THETAUP, PHIUP, THETADOWN, PHIDOWN )
      DEALLOCATE( JDOUP, KDOUP, JDODOWN, KDODOWN, IDOMAP )
C
      IF (ALLOCATED(RMAT_KA_MC)) DEALLOCATE(RMAT_KA_MC)
      IF (ALLOCATED(RMAT_SOLS_MC)) DEALLOCATE(RMAT_SOLS_MC)
      IF (ALLOCATED(RMAT_GO_MC)) DEALLOCATE(RMAT_GO_MC)
      IF (ALLOCATED(RMAT_GO_STAT)) DEALLOCATE(RMAT_GO_STAT)
      RETURN
      END
C     ******************************************************************
C
C
C          Selection of test case, choice of NXY, and validity routine
C
C
C     ******************************************************************
      SUBROUTINE ROUGH_SURFACE_TEST_CASE
     I         ( ICASE, SMALL_SLOPE, WAVELENGTH, LXY,
     O           SIGMAH, CORRL, NXYMIN )
C     ------------------------------------------------------------------
C     Purpose:
C     --------
C     Define three representative rough-surface test cases for checking
C     the approximate scattering methods.
C
C     The three cases are designed to test three distinct approximation
C     steps:
C
C     Case 1: Kirchhoff approximation versus SOLS
C     ----------------------------------------------
C     Compare
C                 KA(MC)  versus  SOLS(MC).
C
C     Both reflection matrices are obtained by averaging over the same
C     ensemble of Gaussian rough-surface realizations.
C
C     This test checks only the second-order local-slope expansion of
C     the Kirchhoff kernel. The complete height-dependent phase factor
C     is retained in both methods.
C
C     Case 2: Kirchhoff approximation versus GO
C     -------------------------------------------
C     Compare
C                 KA(MC)  versus  GO(MC),
C
C     Both methods are evaluated for the same Gaussian surface
C     statistics and the same finite computational area.
C
C     This test checks the geometrical-optics approximation of the
C     Kirchhoff diffraction integral, i.e. replacement of the local
C     Kirchhoff kernel by its value at the stationary/specular normal.
C
C     Case 3: finite-square Gaussian GO versus statistical GO
C     --------------------------------------------------------
C     Compare
C             GO_GAUSSIAN  versus  GO_STATISTICAL,
C
C
C     Validity parameters:
C     --------------------
C     Here
C          k  = 2*pi/WAVELENGTH,
C          RC = CORRL**2/SIGMAH.
C     Practical criteria used for diagnostic purposes are
C     - Kirchhoff approximation:
C          k*CORRL >= 10,
C          k*RC    >= 30,
C          SIGMAH/CORRL <= 0.20,
C     - SOLS:
C          all Kirchhoff conditions and
C          SIGMAH/CORRL <= 0.10,
C     - geometrical optics:
C          SIGMAH*cos(THETA_INC)/WAVELENGTH >= 0.17,
C          k*CORRL >= 12,
C          k*RC    >= 30,
C          SIGMAH/CORRL <= 0.20,
C     - statistical GO:
C          all GO conditions,
C          Gaussian surface statistics,
C          LXY/CORRL >= 10.
C
C     These thresholds are practical diagnostics, not universal
C     mathematical limits.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          ICASE, NXYMIN
      DOUBLE PRECISION WAVELENGTH, LXY
      DOUBLE PRECISION SIGMAH, CORRL
      LOGICAL          SMALL_SLOPE
C
C     --- local variables ---
      DOUBLE PRECISION PI, K0
      DOUBLE PRECISION RC
      DOUBLE PRECISION KSIGMA, KCORR, KRC
      DOUBLE PRECISION SLOPE
      DOUBLE PRECISION NCORR
      DOUBLE PRECISION MU70, MU80
      DOUBLE PRECISION GOROUGH70, GOROUGH80
      DOUBLE PRECISION RREQ_WAVE, RREQ_CORR, RREQ
C     ------------------------------------------------------------------
C     Check input parameters.
C     ------------------------------------------------------------------
      IF (WAVELENGTH .LE. 0.0D0 .OR. LXY .LE. 0.0D0) THEN
         WRITE(6,*)
         WRITE(6,*) 'ROUGH_SURFACE_TEST_CASE:'
         WRITE(6,*) 'WAVELENGTH AND LXY MUST BE POSITIVE.'
         SIGMAH = 0.0D0
         CORRL  = 0.0D0
         NXYMIN = 0
         RETURN
      ENDIF
C
      PI   = DACOS(-1.0D0)
      K0   = 2.0D0*PI/WAVELENGTH
      MU70 = DCOS(70.0D0*PI/180.0D0)
      MU80 = DCOS(80.0D0*PI/180.0D0)
C     ------------------------------------------------------------------
C     Case 1: KA(MC) / SOLS(MC)
C     ------------------------------------------------------------------
      IF (ICASE .EQ. 1) THEN
         SIGMAH = 0.10D0*WAVELENGTH
         CORRL  = 2.00D0*WAVELENGTH
C     ------------------------------------------------------------------
C     Case 2: KA(MC) / GO(MC)
C     ------------------------------------------------------------------
      ELSE IF (ICASE .EQ. 2) THEN
         SIGMAH = 1.10D0*WAVELENGTH
         CORRL  = 6.00D0*WAVELENGTH
         IF ( SMALL_SLOPE ) CORRL = 2.D0 * CORRL
C     ------------------------------------------------------------------
C     Case 3: GO_GAUSSIAN / GO_STATISTICAL
C     ------------------------------------------------------------------
      ELSE IF (ICASE .EQ. 3) THEN
         SIGMAH = 0.50D0*WAVELENGTH
         CORRL  = 2.50D0*WAVELENGTH
         IF ( SMALL_SLOPE ) CORRL = 2.D0 * CORRL
      ENDIF
C     ------------------------------------------------------------------
C     Derived surface parameters.
C     ------------------------------------------------------------------
      SLOPE = SIGMAH/CORRL
      RC    = CORRL*CORRL/SIGMAH
C
      KSIGMA = K0*SIGMAH
      KCORR  = K0*CORRL
      KRC    = K0*RC
C
      NCORR = LXY/CORRL
C
      GOROUGH70 = SIGMAH*MU70/WAVELENGTH
      GOROUGH80 = SIGMAH*MU80/WAVELENGTH
C     ------------------------------------------------------------------
C     Recommended minimum NXY.
C
C     Use the grid criteria
C
C          WAVELENGTH/DX >= 5,
C          CORRL/DX      >= 8,
C
C     where DX = LXY/NXY.
C
C     NXY is rounded upward to the nearest multiple of 8, with
C     NXY >= 32.  No power-of-two restriction is imposed.
C     ------------------------------------------------------------------
      RREQ_WAVE = 5.0D0*LXY/WAVELENGTH
      RREQ_CORR = 8.0D0*LXY/CORRL
      RREQ = DMAX1(RREQ_WAVE,RREQ_CORR)
C
      NXYMIN = INT(RREQ)
      IF (DBLE(NXYMIN) .LT. RREQ) NXYMIN = NXYMIN+1
C
      NXYMIN = 8*((NXYMIN+7)/8)
      IF (NXYMIN .LT. 32) NXYMIN = 32
C     ------------------------------------------------------------------
C     Print selected test case.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A,I3)') 'ROUGH-SURFACE TEST CASE = ',ICASE
      WRITE(6,*)        '------------------------------'
      IF (ICASE .EQ. 1) THEN
         WRITE(6,'(A)')
     &   'Comparison: KA(MC) versus SOLS(MC)'
         WRITE(6,'(A)')
     &   'Tested approximation: second-order local-slope expansion'
         WRITE(6,'(A)')
     &   'of the Kirchhoff local kernel.'
      ELSE IF (ICASE .EQ. 2) THEN
         WRITE(6,'(A)')
     &   'Comparison: KA(MC) versus GO(MC)'
         WRITE(6,'(A)')
     &   'Tested approximation: Kirchhoff -> geometrical optics.'
      ELSE
         WRITE(6,'(A)')
     &   'Comparison: GO_GAUSSIAN versus GO_STATISTICAL'
         WRITE(6,'(A)')
     &   'Tested approximation: finite-square Gaussian GO ->'
         WRITE(6,'(A)')
     &   'large-area statistical GO.'
      ENDIF
C     ------------------------------------------------------------------
C     Print numerical parameters.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A,1PE14.6)')
     &  'WAVELENGTH                   = ',WAVELENGTH
      WRITE(6,'(A,1PE14.6)')
     &  'SIGMAH                       = ',SIGMAH
      WRITE(6,'(A,1PE14.6)')
     &  'CORRL                        = ',CORRL
      WRITE(6,'(A,1PE14.6)')
     &  'LXY                          = ',LXY
C
      WRITE(6,*)
      WRITE(6,'(A,F11.5)')
     &  'SIGMAH/WAVELENGTH            = ',
     &  SIGMAH/WAVELENGTH
      WRITE(6,'(A,F11.5)')
     &  'CORRL/WAVELENGTH             = ',
     &  CORRL/WAVELENGTH
      WRITE(6,'(A,F11.5)')
     &  'LXY/WAVELENGTH               = ',
     &  LXY/WAVELENGTH
C
      WRITE(6,*)
      WRITE(6,'(A,F11.5)')
     &  'SIGMAH/CORRL                 = ',SLOPE
      WRITE(6,'(A,F11.5)')
     &  'k*SIGMAH                     = ',KSIGMA
      WRITE(6,'(A,F11.5)')
     &  'k*CORRL                      = ',KCORR
      WRITE(6,'(A,F11.5)')
     &  'k*RC                         = ',KRC
      WRITE(6,'(A,F11.5)')
     &  'LXY/CORRL                    = ',NCORR
C
      WRITE(6,'(A,F11.5)')
     &  'SIGMAH*cos(70deg)/lambda     = ',GOROUGH70
      WRITE(6,'(A,F11.5)')
     &  'SIGMAH*cos(80deg)/lambda     = ',GOROUGH80
C
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     &  'Recommended minimum NXY      = ',NXYMIN
      WRITE(6,'(A)')
     &  'Grid rule: lambda/dx >= 5, L_c/dx >= 8; NXY mult. of 8'
      WRITE(6,'(A,1PE14.6)')
     &  'DX at NXYMIN                 = ',
     &  LXY/DBLE(NXYMIN)
      WRITE(6,*)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE DETERMINE_NXY
     I         ( WAVELENGTH, SIGMAH, CORRL, LXY,
     O           NXY )
C     ------------------------------------------------------------------
C     Determine automatically a practical spatial-grid size NXY for
C     the rough-surface validation calculations.
C
C     The computational square has side length LXY, with
C
C          DX = LXY/NXY.
C
C     The grid is required to satisfy
C
C       1. wavelength/phase resolution:
C
C              WAVELENGTH/DX >= 5,
C
C       2. correlation-length resolution:
C
C              CORRL/DX >= 8.
C
C     Equivalently,
C
C          NXY >= 5*LXY/WAVELENGTH,
C          NXY >= 8*LXY/CORRL.
C
C     NXY is selected as the smallest multiple of 8 satisfying both
C     conditions, with a minimum value NXY = 32.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- input arguments ---
      REAL*8     WAVELENGTH, SIGMAH, CORRL, LXY
C
C     --- output argument ---
      INTEGER    NXY
C
C     --- local variables ---
      INTEGER    NXY_REQ_WAVE
      INTEGER    NXY_REQ_CORR
      INTEGER    NXY_REQ
      INTEGER    NXY_FINE
C
      REAL*8     RREQ
      REAL*8     DX
      REAL*8     PTS_WAVELENGTH
      REAL*8     PTS_CORRL
      REAL*8     NWAVE_BOX
      REAL*8     NCORR_BOX
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (WAVELENGTH .LE. 0.0D0)
     &  STOP 'DETERMINE_NXY: WAVELENGTH must be positive'
      IF (SIGMAH .LT. 0.0D0)
     &  STOP 'DETERMINE_NXY: SIGMAH must be nonnegative'
      IF (CORRL .LE. 0.0D0)
     &  STOP 'DETERMINE_NXY: CORRL must be positive'
      IF (LXY .LE. 0.0D0)
     &  STOP 'DETERMINE_NXY: LXY must be positive'
C     ------------------------------------------------------------------
C     Required grid sizes.
C     ------------------------------------------------------------------
      RREQ = 5.0D0*LXY/WAVELENGTH
      NXY_REQ_WAVE = INT(RREQ)
      IF (DBLE(NXY_REQ_WAVE) .LT. RREQ)
     &  NXY_REQ_WAVE = NXY_REQ_WAVE+1
C
      RREQ = 8.0D0*LXY/CORRL
      NXY_REQ_CORR = INT(RREQ)
      IF (DBLE(NXY_REQ_CORR) .LT. RREQ)
     &  NXY_REQ_CORR = NXY_REQ_CORR+1
C
      NXY_REQ = MAX0(NXY_REQ_WAVE,NXY_REQ_CORR)
C     ------------------------------------------------------------------
C     Select the smallest multiple of 8 not smaller than NXY_REQ.
C     Minimum allowed value:
C          NXY = 32.
C     ------------------------------------------------------------------
      NXY = 8*((NXY_REQ+7)/8)
      IF (NXY .LT. 32) NXY = 32
C
C     Suggested finer grid for an explicit convergence test.
C
      NXY_FINE = 2*NXY
C     ------------------------------------------------------------------
C     Derived grid parameters.
C     ------------------------------------------------------------------
      DX             = LXY/DBLE(NXY)
      PTS_WAVELENGTH = WAVELENGTH/DX
      PTS_CORRL      = CORRL/DX
      NWAVE_BOX      = LXY/WAVELENGTH
      NCORR_BOX      = LXY/CORRL
C     ------------------------------------------------------------------
C     Diagnostics.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     & 'SPATIAL-GRID SELECTION'
      WRITE(6,'(A)')
     & '----------------------'
      WRITE(6,'(A,1PE16.8)')
     & 'Wavelength                         = ',WAVELENGTH
      WRITE(6,'(A,1PE16.8)')
     & 'Correlation length                 = ',CORRL
      WRITE(6,'(A,1PE16.8)')
     & 'Domain length LXY                  = ',LXY
      WRITE(6,'(A,F12.4)')
     & 'Number of wavelengths in LXY       = ',NWAVE_BOX
      WRITE(6,'(A,F12.4)')
     & 'Number of correlation lengths      = ',NCORR_BOX
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     & 'NXY required by wavelength         = ',NXY_REQ_WAVE
      WRITE(6,'(A,I8)')
     & 'NXY required by correlation length = ',NXY_REQ_CORR
      WRITE(6,'(A,I8)')
     & 'Selected NXY                       = ',NXY
      WRITE(6,'(A,I8)')
     & 'Suggested finer NXY                = ',NXY_FINE
      WRITE(6,'(A,1PE16.8)')
     & 'Spatial grid spacing DX            = ',DX
      WRITE(6,'(A,F12.4)')
     & 'Points per wavelength              = ',PTS_WAVELENGTH
      WRITE(6,'(A,F12.4)')
     & 'Points per correlation length      = ',PTS_CORRL
C     ------------------------------------------------------------------
C     Check grid criteria.
C     ------------------------------------------------------------------
      IF (PTS_WAVELENGTH .GE. 5.0D0) THEN
        WRITE(6,'(A)')
     &  'Wavelength-resolution condition   = SATISFIED'
      ELSE
        WRITE(6,'(A)')
     &  'Wavelength-resolution condition   = NOT SATISFIED'
      ENDIF
C
      IF (PTS_CORRL .GE. 8.0D0) THEN
        WRITE(6,'(A)')
     &  'Correlation-resolution condition  = SATISFIED'
      ELSE
        WRITE(6,'(A)')
     &  'Correlation-resolution condition  = NOT SATISFIED'
      ENDIF
C
      IF (MOD(NXY,8) .EQ. 0) THEN
        WRITE(6,'(A)')
     &  'NXY multiple-of-8 condition       = SATISFIED'
      ELSE
        WRITE(6,'(A)')
     &  'NXY multiple-of-8 condition       = NOT SATISFIED'
      ENDIF
      WRITE(6,*)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE PRINT_ROUGH_SURFACE_METHOD_VALIDITY
     I         ( WAVELENGTH, SIGMAH, CORRL, LXY, NXY, NSRF,
     I           MU_INC_MIN, MU_SCAT_MIN, CROSS2_MIN, DZ_MIN )
C     ------------------------------------------------------------------
C     Print practical validity conditions for
C       1. Kirchhoff approximation (KA),
C       2. second-order local-slope approximation (SOLS),
C       3. geometrical optics (GO),
C       4. analytical/statistical GO (GO_STAT),
C     together with numerical surface-grid diagnostics.
C
C     Physical criteria:
C       KA:
C          k*CORRL >= 10,  k*RC >= 30,
C          SIGMAH/CORRL <= 0.20.
C       SOLS:
C          k*CORRL >= 10,  k*RC >= 30,
C          SIGMAH/CORRL <= 0.10.
C       GO:
C          SIGMAH*COS(THETA_INC)/WAVELENGTH >= 0.17,
C          k*CORRL >= 12,  k*RC >= 30,
C          SIGMAH/CORRL <= 0.20.
C       GO_STAT:
C          all GO conditions, Gaussian statistics, and
C          LXY/CORRL >= 10.
C     Here
C          RC = CORRL**2/SIGMAH.
C     MU_INC_MIN must correspond to the most grazing incident
C     direction actually included in the comparison.
C
C     Practical numerical-grid criteria:
C          WAVELENGTH/DX >= 5,
C          CORRL/DX      >= 8,
C          MOD(NXY,8)    = 0,
C     where DX = LXY/NXY.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER NXY, NSRF
C
      REAL*8  WAVELENGTH, SIGMAH, CORRL, LXY
      REAL*8  MU_INC_MIN, MU_SCAT_MIN, CROSS2_MIN, DZ_MIN
C
C     --- local variables ---
      REAL*8  PI, K0
      REAL*8  KSIGMA, KCORR
      REAL*8  SLOPE
      REAL*8  RC, KRC
      REAL*8  GOROUGH
C
      REAL*8  DX
      REAL*8  NPOINT_WAVE
      REAL*8  NPOINT_CORR
      REAL*8  NWAVE_BOX
      REAL*8  NCORR_BOX
C
      INTEGER IKA1, IKA2, IKA3
      INTEGER ISOLS1, ISOLS2, ISOLS3
      INTEGER IGO1, IGO2, IGO3, IGO4
      INTEGER ISTAT1, ISTAT2, ISTAT3
      INTEGER IGRID1, IGRID2, IGRID3
C
      CHARACTER*13 STATUS
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (WAVELENGTH .LE. 0.0D0)
     &  STOP 'VALIDITY: WAVELENGTH must be positive'
      IF (SIGMAH .LT. 0.0D0)
     &  STOP 'VALIDITY: SIGMAH must be nonnegative'
      IF (CORRL .LE. 0.0D0)
     &  STOP 'VALIDITY: CORRL must be positive'
      IF (LXY .LE. 0.0D0)
     &  STOP 'VALIDITY: LXY must be positive'
      IF (NXY .LE. 0)
     &  STOP 'VALIDITY: NXY must be positive'
C     ------------------------------------------------------------------
C     Physical dimensionless parameters.
C     ------------------------------------------------------------------
      PI = DACOS(-1.0D0)
      K0 = 2.0D0*PI/WAVELENGTH
C
      KSIGMA = K0*SIGMAH
      KCORR  = K0*CORRL
      SLOPE  = SIGMAH/CORRL
C
      IF (SIGMAH .GT. 0.0D0) THEN
        RC  = CORRL*CORRL/SIGMAH
        KRC = K0*RC
      ELSE
C
C       Flat-surface limit: curvature radius is infinite.
C
        RC  = 1.0D99
        KRC = 1.0D99
      ENDIF
C
C     Optical roughness for the most grazing incident direction
C     actually included in the comparison.
C
      GOROUGH = SIGMAH*MU_INC_MIN/WAVELENGTH
C     ------------------------------------------------------------------
C     Numerical surface parameters.
C     ------------------------------------------------------------------
      DX          = LXY/DBLE(NXY)
      NPOINT_WAVE = WAVELENGTH/DX
      NPOINT_CORR = CORRL/DX
      NWAVE_BOX   = LXY/WAVELENGTH
      NCORR_BOX   = LXY/CORRL
C     ------------------------------------------------------------------
C     Kirchhoff approximation.
C     ------------------------------------------------------------------
      IF (KCORR .GE. 10.0D0) THEN
        IKA1 = 2
      ELSE
        IKA1 = 0
      ENDIF
      IF (KRC .GE. 30.0D0) THEN
        IKA2 = 2
      ELSE
        IKA2 = 0
      ENDIF
      IF (SLOPE .LE. 0.20D0) THEN
        IKA3 = 2
      ELSE
        IKA3 = 0
      ENDIF
C     ------------------------------------------------------------------
C     Second-order local-slope approximation.
C     ------------------------------------------------------------------
      ISOLS1 = IKA1
      ISOLS2 = IKA2
      IF (SLOPE .LE. 0.10D0) THEN
        ISOLS3 = 2
      ELSEIF (SLOPE .LE. 0.20D0) THEN
        ISOLS3 = 1
      ELSE
        ISOLS3 = 0
      ENDIF
C     ------------------------------------------------------------------
C     Geometrical optics.
C     ------------------------------------------------------------------
      IF (GOROUGH .GE. 0.17D0) THEN
        IGO1 = 2
      ELSE
        IGO1 = 0
      ENDIF
      IF (KCORR .GE. 12.0D0) THEN
        IGO2 = 2
      ELSE
        IGO2 = 0
      ENDIF
      IF (KRC .GE. 30.0D0) THEN
        IGO3 = 2
      ELSE
        IGO3 = 0
      ENDIF
      IF (SLOPE .LE. 0.20D0) THEN
        IGO4 = 2
      ELSE
        IGO4 = 0
      ENDIF
C     ------------------------------------------------------------------
C     Analytical/statistical GO.
C     ------------------------------------------------------------------
C
C     Condition 1: underlying GO regime.
C
      ISTAT1 = MIN0(IGO1,IGO2,IGO3,IGO4)
C
C     Condition 2: Gaussian surface statistics.
C     The present test cases use the Gaussian correlation model.
C
      ISTAT2 = 2
C
C     Condition 3: practical large-area condition.
C
      IF (NCORR_BOX .GE. 10.0D0) THEN
        ISTAT3 = 2
      ELSE
        ISTAT3 = 0
      ENDIF
C     ------------------------------------------------------------------
C     Numerical grid-resolution criteria.
C          WAVELENGTH/DX >= 5
C          CORRL/DX      >= 8
C          MOD(NXY,8)    = 0
C     ------------------------------------------------------------------
      IF (NPOINT_WAVE .GE. 5.0D0) THEN
        IGRID1 = 2
      ELSE
        IGRID1 = 0
      ENDIF
C
      IF (NPOINT_CORR .GE. 8.0D0) THEN
        IGRID2 = 2
      ELSE
        IGRID2 = 0
      ENDIF
C
      IF (MOD(NXY,8) .EQ. 0) THEN
        IGRID3 = 2
      ELSE
        IGRID3 = 0
      ENDIF
C     ------------------------------------------------------------------
C     Diagnostics.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     & 'ROUGH-SURFACE APPROXIMATION VALIDITY'
      WRITE(6,'(A)')
     & '------------------------------------'
C     ------------------------------------------------------------------
C     Basic parameters.
C     ------------------------------------------------------------------
      WRITE(6,'(A)') 'Basic physical parameters'
C
      WRITE(6,'(A,1PE14.6)')
     & '   Wavelength lambda              = ',WAVELENGTH
      WRITE(6,'(A,1PE14.6)')
     & '   RMS surface height sigma_h     = ',SIGMAH
      WRITE(6,'(A,1PE14.6)')
     & '   Correlation length L_c         = ',CORRL
      WRITE(6,'(A,1PE14.6)')
     & '   k*sigma_h                      = ',KSIGMA
      WRITE(6,'(A,1PE14.6)')
     & '   k*L_c                          = ',KCORR
      WRITE(6,'(A,1PE14.6)')
     & '   sigma_h/L_c                    = ',SLOPE
      WRITE(6,'(A,1PE14.6)')
     & '   k*R_c                          = ',KRC
      WRITE(6,'(A,1PE14.6)')
     & '   sigma_h*mu_inc_min/lambda      = ',GOROUGH
C     ------------------------------------------------------------------
C     Kirchhoff approximation.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & '   KIRCHHOFF APPROXIMATION'
      WRITE(6,'(A)')
     & '   ------------------------'
      CALL SET_VALIDITY_STATUS
     I   ( IKA1,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   k*L_c >= 10                      : ',STATUS
      CALL SET_VALIDITY_STATUS
     I   ( IKA2,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   k*R_c >= 30                      : ',STATUS
      CALL SET_VALIDITY_STATUS
     I   ( IKA3,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   sigma_h/L_c <= 0.20              : ',STATUS
      CALL PRINT_OVERALL_VALIDITY
     I   ( 'KA', MIN0(IKA1,IKA2,IKA3) )
C     ------------------------------------------------------------------
C     Second-order local-slope approximation.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & '   SECOND-ORDER LOCAL-SLOPE APPROXIMATION'
      WRITE(6,'(A)')
     & '   --------------------------------------'
      CALL SET_VALIDITY_STATUS
     I   ( ISOLS1,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   k*L_c >= 10                      : ',STATUS
      CALL SET_VALIDITY_STATUS
     I   ( ISOLS2,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   k*R_c >= 30                      : ',STATUS
      CALL SET_VALIDITY_STATUS
     I   ( ISOLS3,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   small surface slope              : ',STATUS
      WRITE(6,'(A,1PE14.6)')
     & '   sigma_h/L_c                      = ',SLOPE
      WRITE(6,'(A)')
     & '   <=0.10 satisfied; 0.10--0.20 transitional'
      CALL PRINT_OVERALL_VALIDITY
     I   ( 'SOLS', MIN0(ISOLS1,ISOLS2,ISOLS3) )
C     ------------------------------------------------------------------
C     Geometrical optics.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & '   GEOMETRICAL-OPTICS APPROXIMATION'
      WRITE(6,'(A)')
     & '   --------------------------------'
      CALL SET_VALIDITY_STATUS
     I   ( IGO1,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   optical roughness >= 0.17        : ',STATUS
      WRITE(6,'(A,1PE14.6)')
     & '   sigma_h*mu_inc_min/lambda        = ',GOROUGH
      CALL SET_VALIDITY_STATUS
     I   ( IGO2,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   k*L_c >= 12                      : ',STATUS
      CALL SET_VALIDITY_STATUS
     I   ( IGO3,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   k*R_c >= 30                      : ',STATUS
      CALL SET_VALIDITY_STATUS
     I   ( IGO4,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   sigma_h/L_c <= 0.20              : ',STATUS
      CALL PRINT_OVERALL_VALIDITY
     I   ( 'GO', MIN0(IGO1,IGO2,IGO3,IGO4) )
C     ------------------------------------------------------------------
C     Analytical/statistical GO.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & '   ANALYTICAL/STATISTICAL GO'
      WRITE(6,'(A)')
     & '   -------------------------'
      CALL SET_VALIDITY_STATUS
     I   ( ISTAT1,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   underlying GO regime             : ',STATUS
      CALL SET_VALIDITY_STATUS
     I   ( ISTAT2,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   Gaussian surface statistics      : ',STATUS
      CALL SET_VALIDITY_STATUS
     I   ( ISTAT3,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   L_xy/L_c >= 10                   : ',STATUS
      WRITE(6,'(A,F12.4)')
     & '   L_xy/L_c                         = ',NCORR_BOX
      CALL PRINT_OVERALL_VALIDITY
     I   ( 'GO_STAT', MIN0(ISTAT1,ISTAT2,ISTAT3) )
C     ------------------------------------------------------------------
C     Numerical surface diagnostics.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & '   NUMERICAL SURFACE PARAMETERS'
      WRITE(6,'(A)')
     & '   ----------------------------'
      WRITE(6,'(A,I10)')
     & '   Number of grid points NXY          = ',NXY
      WRITE(6,'(A,1PE14.6)')
     & '   Surface-grid spacing dx            = ',DX
      WRITE(6,'(A,F12.4)')
     & '   Wavelengths in box                 = ',NWAVE_BOX
      WRITE(6,'(A,F12.4)')
     & '   Correlation lengths in box         = ',NCORR_BOX
      CALL SET_VALIDITY_STATUS
     I   ( IGRID1,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   Points per wavelength >= 5         : ',STATUS
      WRITE(6,'(A,F12.4)')
     & '   Points per wavelength              = ',NPOINT_WAVE
      CALL SET_VALIDITY_STATUS
     I   ( IGRID2,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   Points per correlation length >= 8 : ',STATUS
      WRITE(6,'(A,F12.4)')
     & '   Points per correlation length      = ',NPOINT_CORR
      CALL SET_VALIDITY_STATUS
     I   ( IGRID3,
     O     STATUS )
      WRITE(6,'(A,A)')
     & '   NXY is a multiple of 8              : ',STATUS
      WRITE(6,'(A,I10)')
     & '   Number of realizations NSRF        = ',NSRF
      CALL PRINT_OVERALL_VALIDITY
     I   ( 'GRID', MIN0(IGRID1,IGRID2,IGRID3) )
C     ------------------------------------------------------------------
C     Angular regularity parameters.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & '   ANGULAR REGULARITY PARAMETERS'
      WRITE(6,'(A)')
     & '   -----------------------------'
      WRITE(6,'(A,F12.5)')
     & '   Minimum cos(theta_inc)            = ',MU_INC_MIN
      WRITE(6,'(A,F12.5)')
     & '   Minimum |cos(theta_scat)|         = ',MU_SCAT_MIN
      WRITE(6,'(A,1PE14.6)')
     & '   Minimum |s x k_r|^2               = ',CROSS2_MIN
      WRITE(6,'(A,1PE14.6)')
     & '   Minimum |(k_r-s).z|               = ',DZ_MIN
      WRITE(6,*)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE SET_VALIDITY_STATUS
     I         ( ISTAT,
     O           STATUS )
      IMPLICIT NONE
C
      INTEGER      ISTAT
      CHARACTER*13 STATUS
C
      IF (ISTAT .EQ. 2) THEN
        STATUS = 'SATISFIED'
      ELSEIF (ISTAT .EQ. 1) THEN
        STATUS = 'TRANSITIONAL'
      ELSE
        STATUS = 'NOT SATISFIED'
      ENDIF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE PRINT_OVERALL_VALIDITY
     I         ( METHOD, ISTAT )
      IMPLICIT NONE
C
      INTEGER      ISTAT
      CHARACTER*(*) METHOD
C
      IF (ISTAT .EQ. 2) THEN
        WRITE(6,'(A,A,A)')
     &  '   Result     : ',METHOD,' regime is SATISFIED.'
      ELSEIF (ISTAT .EQ. 1) THEN
        WRITE(6,'(A,A,A)')
     &  '   Result     : ',METHOD,' regime is TRANSITIONAL.'
      ELSE
        WRITE(6,'(A,A,A)')
     &  '   Result     : ',METHOD,' regime is NOT SATISFIED.'
      ENDIF
      RETURN
      END
C     ******************************************************************
C
C
C                        Checking routines
C
C
C
C     ******************************************************************
      SUBROUTINE DIAGNOSE_KA_GO_ONE_SURFACE
     I          ( NXY, WAVELENGTH, MREF,
     O            INFO )
C     ------------------------------------------------------------------
C     Compare the Kirchhoff approximation and geometrical optics for
C     ONE Gaussian rough-surface realization.
C
C     The routine prints
C       - physical and numerical parameters,
C       - the complex KA and GO reflection matrices,
C       - their difference,
C       - elementwise ratios where defined,
C       - the relative Frobenius error
C             ||R_KA-R_GO||_F / ||R_GO||_F.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, INFO
      DOUBLE PRECISION WAVELENGTH
      COMPLEX*16       MREF
C
C     --- local arrays ---
      DOUBLE PRECISION, ALLOCATABLE :: X(:), Y(:)
      DOUBLE PRECISION, ALLOCATABLE :: H(:,:)
      DOUBLE PRECISION, ALLOCATABLE :: NX(:,:), NY(:,:), NZ(:,:)
C
      COMPLEX*16       RKA(2,2,1)
      COMPLEX*16       RGO(2,2,1)
C
      DOUBLE PRECISION THETA_SCAT(1), PHI_SCAT(1)
C
C     --- local variables ---
      INTEGER          UMIN, UMAX, VMIN, VMAX
      INTEGER          NSCAT
      INTEGER          ISEED
      INTEGER          INFO_KA, INFO_GO
      INTEGER          I, J
C
      DOUBLE PRECISION PI, DEG2RAD
      DOUBLE PRECISION SIGMAH, CORRL, LXY
      DOUBLE PRECISION THETA_INC, PHI_INC
      DOUBLE PRECISION K1, RC
      DOUBLE PRECISION PAR_KL, PAR_KRC
      DOUBLE PRECISION PAR_SLOPE, PAR_OPTICAL
      DOUBLE PRECISION DX
      DOUBLE PRECISION PTS_WAVE, PTS_CORR
C
      DOUBLE PRECISION NORM_KA2
      DOUBLE PRECISION NORM_GO2
      DOUBLE PRECISION NORM_DIFF2
      DOUBLE PRECISION RELERR
      DOUBLE PRECISION ABSGO
      DOUBLE PRECISION TOLRATIO
C
      COMPLEX*16       DIFF, RATIO
C
      PARAMETER       ( PI =
     &  3.1415926535897932384626433832795D0 )
      PARAMETER       ( TOLRATIO = 1.0D-14 )
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      INFO = 0
C
      IF (NXY .LT. 4 .OR. WAVELENGTH .LE. 0.0D0) THEN
         INFO = 1
         RETURN
      ENDIF
      IF (MOD(NXY,2) .NE. 0) THEN
         WRITE(6,*)
         WRITE(6,*) 'DIAGNOSE_KA_GO_ONE_SURFACE:'
         WRITE(6,*) 'NXY must be even.'
         INFO = 2
         RETURN
      ENDIF
C
      UMIN = -NXY/2
      UMAX =  NXY/2-1
      VMIN = -NXY/2
      VMAX =  NXY/2-1
C     ------------------------------------------------------------------
C     Allocate surface arrays.
C     ------------------------------------------------------------------
      ALLOCATE(X(UMIN:UMAX))
      ALLOCATE(Y(VMIN:VMAX))
C
      ALLOCATE(H (UMIN:UMAX,VMIN:VMAX))
      ALLOCATE(NX(UMIN:UMAX,VMIN:VMAX))
      ALLOCATE(NY(UMIN:UMAX,VMIN:VMAX))
      ALLOCATE(NZ(UMIN:UMAX,VMIN:VMAX))
C     ------------------------------------------------------------------
C     Representative KA / GO rough-surface parameters.
C          SIGMAH/CORRL = 0.18333
C          k*CORRL      = 12*pi
C          k*RC         = 205.63
C     where
C          RC = CORRL**2/SIGMAH.
C     ------------------------------------------------------------------
      SIGMAH =  1.10D0*WAVELENGTH
      CORRL  =  6.00D0*WAVELENGTH
      LXY    = 25.00D0*WAVELENGTH
C
      K1 = 2.0D0*PI/WAVELENGTH
      RC = CORRL*CORRL/SIGMAH
C
      PAR_KL    = K1*CORRL
      PAR_KRC   = K1*RC
      PAR_SLOPE = SIGMAH/CORRL
C     ------------------------------------------------------------------
C     Test angles.
C     Mean-plane specular geometry:
C          incident  : theta =  45 deg, phi = 0
C          reflected : theta = 135 deg, phi = 0
C     ------------------------------------------------------------------
      DEG2RAD   = PI/180.0D0
      THETA_INC = 45.0D0*DEG2RAD
      PHI_INC   =  0.0D0
C
      NSCAT = 1
      THETA_SCAT(1) = 135.0D0*DEG2RAD
      PHI_SCAT(1)   =   0.0D0
C
      PAR_OPTICAL = SIGMAH*DCOS(THETA_INC)/WAVELENGTH
C     ------------------------------------------------------------------
C     Generate ONE Gaussian rough-surface realization.
C     A fixed seed ensures that repeated calculations use the same
C     realization.
C     ------------------------------------------------------------------
      ISEED = 13579
      CALL GENERATE_GAUSSIAN_SURFACE
     I     ( NXY, LXY, SIGMAH, CORRL, ISEED,
     O       X, Y, H, NX, NY, NZ )
      DX = X(UMIN+1)-X(UMIN)
      IF (DABS(DX) .LE. 1.0D-30) THEN
         WRITE(6,*)
         WRITE(6,*) 'DIAGNOSE_KA_GO_ONE_SURFACE:'
         WRITE(6,*) 'Invalid surface-grid spacing.'
         INFO = 4
         GOTO 900
      ENDIF
C     ------------------------------------------------------------------
C     Conservative grid-resolution diagnostics.
C     ------------------------------------------------------------------
      PTS_WAVE = WAVELENGTH/DABS(DX)
      PTS_CORR = CORRL/DABS(DX)
C     ------------------------------------------------------------------
C     Print diagnostic parameters.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)') '       ONE-SURFACE KA / GO DIAGNOSTIC'
      WRITE(6,'(A)') '------------------------------------------------'
      WRITE(6,*)
C
      WRITE(6,1000) NXY
      WRITE(6,1010) WAVELENGTH
      WRITE(6,1020) SIGMAH
      WRITE(6,1030) CORRL
      WRITE(6,1040) LXY
      WRITE(6,1050) DX
C
      WRITE(6,*)
      WRITE(6,1060) PAR_SLOPE
      WRITE(6,1070) PAR_KL
      WRITE(6,1080) PAR_KRC
      WRITE(6,1090) PAR_OPTICAL
C
      WRITE(6,*)
      WRITE(6,1092) PTS_WAVE
      WRITE(6,1094) PTS_CORR
C
      IF (PTS_WAVE .LT. 20.0D0) THEN
         WRITE(6,*)
         WRITE(6,*) 'WARNING: fewer than 20 points per wavelength.'
      ENDIF
      IF (PTS_CORR .LT. 16.0D0) THEN
         WRITE(6,*)
         WRITE(6,*) 'WARNING: fewer than 16 points per correlation length.'
      ENDIF
C
      WRITE(6,*)
      WRITE(6,1100) THETA_INC/DEG2RAD
      WRITE(6,1110) PHI_INC/DEG2RAD
      WRITE(6,1120) THETA_SCAT(1)/DEG2RAD
      WRITE(6,1130) PHI_SCAT(1)/DEG2RAD
      WRITE(6,*)
C
 1000 FORMAT(' NXY                         = ',I8)
 1010 FORMAT(' WAVELENGTH                  = ',1PE16.8)
 1020 FORMAT(' SIGMAH                      = ',1PE16.8)
 1030 FORMAT(' CORRL                       = ',1PE16.8)
 1040 FORMAT(' LXY                         = ',1PE16.8)
 1050 FORMAT(' DX                          = ',1PE16.8)
 1060 FORMAT(' SIGMAH/CORRL                = ',1PE16.8)
 1070 FORMAT(' k*CORRL                     = ',1PE16.8)
 1080 FORMAT(' k*RC                        = ',1PE16.8)
 1090 FORMAT(' SIGMAH*cos(theta0)/lambda   = ',1PE16.8)
 1092 FORMAT(' POINTS/WAVELENGTH           = ',F12.4)
 1094 FORMAT(' POINTS/CORRL                = ',F12.4)
 1100 FORMAT(' THETA_INC                   = ',F12.6,' deg')
 1110 FORMAT(' PHI_INC                     = ',F12.6,' deg')
 1120 FORMAT(' THETA_SCAT                  = ',F12.6,' deg')
 1130 FORMAT(' PHI_SCAT                    = ',F12.6,' deg')
C     ------------------------------------------------------------------
C     Kirchhoff reflection operator.
C     ------------------------------------------------------------------
      CALL KIRCHHOFF_REFLECTION_OPERATOR1
     I     ( NXY, X, Y, H, NX, NY, NZ,
     I       WAVELENGTH, MREF,
     I       THETA_INC, PHI_INC,
     I       NSCAT, THETA_SCAT, PHI_SCAT,
     O       RKA, INFO_KA )
      IF (INFO_KA .NE. 0) THEN
         WRITE(6,*)
         WRITE(6,*) 'ERROR IN KIRCHHOFF_REFLECTION_OPERATOR'
         WRITE(6,*) 'INFO_KA = ',INFO_KA
         INFO = 100 + INFO_KA
         GOTO 900
      ENDIF
C     ------------------------------------------------------------------
C     Geometrical-optics reflection operator.
C     ------------------------------------------------------------------
      CALL GEOMETRICAL_OPTICS_REFLECTION_OPERATOR_MC1
     I     ( NXY, X, Y, H,
     I       WAVELENGTH, MREF,
     I       THETA_INC, PHI_INC,
     I       NSCAT, THETA_SCAT, PHI_SCAT,
     O       RGO, INFO_GO )
      IF (INFO_GO .NE. 0) THEN
         WRITE(6,*)
         WRITE(6,*) 'ERROR IN GO REFLECTION OPERATOR'
         WRITE(6,*) 'INFO_GO = ',INFO_GO
         INFO = 200 + INFO_GO
         GOTO 900
      ENDIF
C     ------------------------------------------------------------------
C     Print Kirchhoff matrix.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)') 'R21 KIRCHHOFF'
      WRITE(6,'(A)') '-------------'
      DO I = 1, 2
         DO J = 1, 2
            WRITE(6,1200) I,J, DREAL(RKA(I,J,1)), DIMAG(RKA(I,J,1)),
     &                    CDABS(RKA(I,J,1))
         ENDDO
      ENDDO
 1200 FORMAT(' RKA(',I1,',',I1,') = ',
     &       1PE17.9,' ',SP,1PE17.9,' i',
     &       SS,'   ABS = ',1PE17.9)
C     ------------------------------------------------------------------
C     Print GO matrix.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)') 'R21 GEOMETRICAL OPTICS'
      WRITE(6,'(A)') '----------------------'
      DO I = 1, 2
         DO J = 1, 2
            WRITE(6,1210) I,J, DREAL(RGO(I,J,1)), DIMAG(RGO(I,J,1)),
     &                    CDABS(RGO(I,J,1))
         ENDDO
      ENDDO
 1210 FORMAT(' RGO(',I1,',',I1,') = ',
     &       1PE17.9,' ',SP,1PE17.9,' i',
     &       SS,'   ABS = ',1PE17.9)
C     ------------------------------------------------------------------
C     Difference.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)') 'DIFFERENCE RKA - RGO'
      WRITE(6,'(A)') '--------------------'
      DO I = 1, 2
         DO J = 1, 2
            DIFF = RKA(I,J,1)-RGO(I,J,1)
            WRITE(6,1220) I,J, DREAL(DIFF), DIMAG(DIFF),
     &                    CDABS(DIFF)
         ENDDO
      ENDDO
 1220 FORMAT(' DIF(',I1,',',I1,') = ',
     &       1PE17.9,' ',SP,1PE17.9,' i',
     &       SS,'   ABS = ',1PE17.9)
C     ------------------------------------------------------------------
C     Elementwise ratios RKA/RGO.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)') 'ELEMENTWISE RATIO RKA / RGO'
      WRITE(6,'(A)') '---------------------------'
      DO I = 1, 2
         DO J = 1, 2
            ABSGO = CDABS(RGO(I,J,1))
            IF (ABSGO .GT. TOLRATIO) THEN
               RATIO = RKA(I,J,1)/RGO(I,J,1)
               WRITE(6,1230) I,J, DREAL(RATIO), DIMAG(RATIO),
     &                       CDABS(RATIO)
            ELSE
               WRITE(6,1240) I,J
            ENDIF
         ENDDO
      ENDDO
 1230 FORMAT(' RATIO(',I1,',',I1,') = ',
     &       1PE17.9,' ',SP,1PE17.9,' i',
     &       SS,'   ABS = ',1PE17.9)
 1240 FORMAT(' RATIO(',I1,',',I1,') = undefined',
     &       '  (GO element approximately zero)')
C     ------------------------------------------------------------------
C     Frobenius norms.
C     ------------------------------------------------------------------
      NORM_KA2   = 0.0D0
      NORM_GO2   = 0.0D0
      NORM_DIFF2 = 0.0D0
      DO I = 1, 2
         DO J = 1, 2
            DIFF = RKA(I,J,1)-RGO(I,J,1)
            NORM_KA2 = NORM_KA2 + CDABS(RKA(I,J,1))**2
            NORM_GO2 = NORM_GO2 + CDABS(RGO(I,J,1))**2
            NORM_DIFF2 = NORM_DIFF2 + CDABS(DIFF)**2
         ENDDO
      ENDDO
      WRITE(6,*)
      WRITE(6,'(A)') 'FROBENIUS-NORM COMPARISON'
      WRITE(6,'(A)') '-------------------------'
      WRITE(6,1300) DSQRT(NORM_KA2)
      WRITE(6,1310) DSQRT(NORM_GO2)
      WRITE(6,1320) DSQRT(NORM_DIFF2)
      IF (NORM_GO2 .GT. TOLRATIO*TOLRATIO) THEN
         RELERR = DSQRT(NORM_DIFF2/NORM_GO2)
         WRITE(6,1330) RELERR
      ELSE
         WRITE(6,*)
     &      'RELATIVE ERROR UNDEFINED: GO NORM IS ZERO.'
      ENDIF
C
 1300 FORMAT(' ||RKA||_F       = ',1PE16.8)
 1310 FORMAT(' ||RGO||_F       = ',1PE16.8)
 1320 FORMAT(' ||RKA-RGO||_F   = ',1PE16.8)
 1330 FORMAT(' RELATIVE ERROR  = ',1PE16.8)
C
      WRITE(6,*)
C     ------------------------------------------------------------------
C     Cleanup.
C     ------------------------------------------------------------------
  900 CONTINUE
C
      IF (ALLOCATED(X))  DEALLOCATE(X)
      IF (ALLOCATED(Y))  DEALLOCATE(Y)
      IF (ALLOCATED(H))  DEALLOCATE(H)
      IF (ALLOCATED(NX)) DEALLOCATE(NX)
      IF (ALLOCATED(NY)) DEALLOCATE(NY)
      IF (ALLOCATED(NZ)) DEALLOCATE(NZ)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE CHECK_REFLECTION_MATRIX_NXY
     I         ( NDO2,
     I           RMAT_COARSE, RMAT_FINE )
C     ------------------------------------------------------------------
C     Compare two Mueller reflection matrices obtained at consecutive
C     spatial grids.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
      INTEGER NDO2
      REAL*8  RMAT_COARSE(4,4,NDO2,NDO2)
      REAL*8  RMAT_FINE(4,4,NDO2,NDO2)
C
      INTEGER I,J,IDOI,IDOS
      INTEGER IMAX,JMAX,IDOIMAX,IDOSMAX
      REAL*8 RMAX, DENOM, ERR, ERRMAX
      REAL*8 SIGNAL_FLOOR
C
      SIGNAL_FLOOR = 1.0D-1
C
      RMAX = 0.0D0
      DO IDOI = 1,NDO2
        DO IDOS = 1,NDO2
          DO J = 1,4
            DO I = 1,4
              RMAX = DMAX1(RMAX,DABS(RMAT_FINE(I,J,IDOS,IDOI)))
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C
      IF (RMAX .LE. 0.0D0) THEN
        ERRMAX = 0.0D0
        RETURN
      ENDIF
C
      ERRMAX   = 0.0D0
      IMAX     = 0
      JMAX     = 0
      IDOIMAX  = 0
      IDOSMAX  = 0
C
      DO IDOI = 1,NDO2
        DO IDOS = 1,NDO2
          DO J = 1,4
            DO I = 1,4
              DENOM = DMAX1( DABS(RMAT_FINE(I,J,IDOS,IDOI)),
     &                       SIGNAL_FLOOR*RMAX )
              ERR = DABS( RMAT_FINE(I,J,IDOS,IDOI)
     &            - RMAT_COARSE(I,J,IDOS,IDOI) )/DENOM
              IF (ERR .GT. ERRMAX) THEN
                ERRMAX  = ERR
                IMAX    = I
                JMAX    = J
                IDOSMAX = IDOS
                IDOIMAX = IDOI
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C
      WRITE(6,'(/A)')
     & 'Reflection-matrix NXY convergence test:'
      WRITE(6,'(A,1PE14.6)')
     & '  maximum relative error = ',ERRMAX
      WRITE(6,'(A,4I8)')
     & '  I,J,IDOS,IDOI          = ',
     & IMAX,JMAX,IDOSMAX,IDOIMAX
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE TEST_IH_SECOND_MOMENT
     I         ( WAVELENGTH, SIGMAH, CORRL, LXY, NXY, NSRF,
     I           THETA_INC, PHI_INC, THETA_SCAT, PHI_SCAT )
C     ------------------------------------------------------------------
C     Test directly the second moment
C          < |I_R^h(rhat,shat)|^2 >_S,
C     where
C          I_R^h = integral_S exp[j*t.r] d^2 r_perp,
C          t = k1*(shat-rhat).
C
C     Diagnostic interpretation:
C
C       1. IH2_MC = IH2_GAUSS but not IH2_ASYM:
C          the disagreement comes from the asymptotic statistical-GO
C          reduction, not from the sampled surface integral.
C
C       2. IH2_MC disagrees with IH2_GAUSS:
C          inspect the generated surface covariance, RMS height,
C          finite grid, and surface generator.
C
C       3. IH2_GAUSS ~ IH2_ASYM:
C          the high-frequency/local-slope asymptotic regime has been
C          reached for this geometry.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER    NXY, NSRF
      REAL*8     WAVELENGTH, SIGMAH, CORRL, LXY
      REAL*8     THETA_INC, PHI_INC
      REAL*8     THETA_SCAT, PHI_SCAT
C
C     --- local variables ---
      INTEGER    ISRF, ISEED
      INTEGER    U, V, IU, IV
      INTEGER    UMIN, UMAX, VMIN, VMAX
      INTEGER    NPOINT, NSLOPE
C
      REAL*8     PI, K1, DX, DY, DAREA, AREA
      REAL*8     TX, TY, TZ, TPERP2
      REAL*8     S2, S2FDX, S2FDY
      REAL*8     EXPARG
      REAL*8     SHAT(3), RHAT(3)
      REAL*8     EPHI(3), ETHETA(3)
      REAL*8     PHASE_ARG
      REAL*8     VAL, SUM1, SUM2, VARMC
      REAL*8     DU, DV, UU, VV, OVERLAP, COVN
      REAL*8     H2, H2_SUM
      REAL*8     AX, AY, S2X_SUM, S2Y_SUM
      REAL*8     S2X_REAL, S2Y_REAL
      REAL*8     RATIO_ASYM, RATIO_GAUSS
C
      COMPLEX*16 CI, IH
      COMPLEX*16 PHASE_FACTOR
C
      REAL*8     IH2_MC, IH2_MC_ERR
      REAL*8     IH2_ASYM, IH2_GAUSS
C
C     --- rough-surface arrays ---
      REAL*8, ALLOCATABLE :: X(:), Y(:)
      REAL*8, ALLOCATABLE :: H(:,:)
      REAL*8, ALLOCATABLE :: NX(:,:), NY(:,:), NZ(:,:)
C
      PARAMETER ( PI =
     &  3.1415926535897932384626433832795D0 )
      PARAMETER ( CI = (0.0D0,1.0D0) )
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (WAVELENGTH .LE. 0.0D0)
     &    STOP 'TEST_IH: invalid wavelength'
      IF (SIGMAH .LE. 0.0D0)
     &    STOP 'TEST_IH: SIGMAH must be positive'
      IF (CORRL .LE. 0.0D0)
     &    STOP 'TEST_IH: CORRL must be positive'
      IF (LXY .LE. 0.0D0)
     &    STOP 'TEST_IH: LXY must be positive'
      IF (NXY .LT. 4)
     &    STOP 'TEST_IH: NXY must be at least 4'
      IF (MOD(NXY,2) .NE. 0)
     &    STOP 'TEST_IH: NXY must be even'
      IF (NSRF .LE. 0)
     &    STOP 'TEST_IH: NSRF must be positive'
C
      UMIN = -NXY/2
      UMAX =  NXY/2-1
      VMIN = -NXY/2
      VMAX =  NXY/2-1
C
      ALLOCATE( X(UMIN:UMAX), Y(VMIN:VMAX) )
      ALLOCATE( H(UMIN:UMAX,VMIN:VMAX) )
      ALLOCATE( NX(UMIN:UMAX,VMIN:VMAX) )
      ALLOCATE( NY(UMIN:UMAX,VMIN:VMAX) )
      ALLOCATE( NZ(UMIN:UMAX,VMIN:VMAX) )
C     ------------------------------------------------------------------
C     Geometry and t-vector.
C     ------------------------------------------------------------------
      K1   = 2.0D0*PI/WAVELENGTH
      AREA = LXY*LXY
C
      CALL DIRECTION_POLARIZATION_BASIS
     I   ( THETA_INC, PHI_INC,
     O     SHAT, EPHI, ETHETA )
C
      CALL DIRECTION_POLARIZATION_BASIS
     I   ( THETA_SCAT, PHI_SCAT,
     O     RHAT, EPHI, ETHETA )
C
      TX = K1*(SHAT(1)-RHAT(1))
      TY = K1*(SHAT(2)-RHAT(2))
      TZ = K1*(SHAT(3)-RHAT(3))
      TPERP2 = TX*TX+TY*TY
      IF (DABS(TZ) .LE. 1.0D-14)
     &    STOP 'TEST_IH: TZ is zero'
C     ------------------------------------------------------------------
C     Continuum variance of one slope component for
C          W(rho)=exp[-rho^2/CORRL^2].
C          sigma_s^2 = 2*sigma_h^2/CORRL^2.
C     ------------------------------------------------------------------
      S2 = 2.0D0*SIGMAH*SIGMAH/(CORRL*CORRL)
C     ------------------------------------------------------------------
C     Asymptotic statistical-GO expression.
C     ------------------------------------------------------------------
      EXPARG = -TPERP2/(2.0D0*TZ*TZ*S2)
      IH2_ASYM = 2.0D0*PI*AREA/(TZ*TZ*S2)*DEXP(EXPARG)
C     ------------------------------------------------------------------
C     Monte-Carlo surface-integral calculation.
C     ------------------------------------------------------------------
      SUM1     = 0.0D0
      SUM2     = 0.0D0
      H2_SUM   = 0.0D0
      S2X_SUM  = 0.0D0
      S2Y_SUM  = 0.0D0
C
      S2FDX = 0.0D0
      S2FDY = 0.0D0
C
      ISEED = 13579
      DO ISRF = 1, NSRF
        CALL GENERATE_GAUSSIAN_SURFACE
     I     ( NXY, LXY, SIGMAH, CORRL, ISEED,
     O       X, Y, H, NX, NY, NZ )
        DX = X(UMIN+1)-X(UMIN)
        DY = Y(VMIN+1)-Y(VMIN)
        IF (DABS(DX) .LE. 0.0D0 .OR.
     &      DABS(DY) .LE. 0.0D0)
     &      STOP 'TEST_IH: invalid surface grid'
        DAREA = DABS(DX*DY)
C       ---------------------------------------------------------------
C       Theoretical variance of the centered finite-difference slope:
C          dh/dx ~ [h(x+DX)-h(x-DX)]/(2*DX).
C       ---------------------------------------------------------------
        IF (ISRF .EQ. 1) THEN
          S2FDX = SIGMAH*SIGMAH/(2.0D0*DX*DX)
     &          *(1.0D0-DEXP(-4.0D0*DX*DX/(CORRL*CORRL)))
C
          S2FDY = SIGMAH*SIGMAH/(2.0D0*DY*DY)
     &          *(1.0D0-DEXP(-4.0D0*DY*DY/(CORRL*CORRL)))
        ENDIF
C       ---------------------------------------------------------------
C       Surface phase integral.
C       ---------------------------------------------------------------
        IH = DCMPLX(0.0D0,0.0D0)
        DO V = VMIN, VMAX
          DO U = UMIN, UMAX
            PHASE_ARG = TX*X(U)+TY*Y(V)+TZ*H(U,V)
            PHASE_FACTOR = CDEXP(CI*PHASE_ARG)
            IH = IH+PHASE_FACTOR*DAREA
          ENDDO
        ENDDO
C
        VAL  = DBLE(IH*DCONJG(IH))
        SUM1 = SUM1+VAL
        SUM2 = SUM2+VAL*VAL
C       ---------------------------------------------------------------
C       Check the generated RMS surface height.
C       ---------------------------------------------------------------
        H2 = 0.0D0
        NPOINT = NXY*NXY
C
        DO V = VMIN, VMAX
          DO U = UMIN, UMAX
            H2 = H2+H(U,V)*H(U,V)
          ENDDO
        ENDDO
        H2 = H2/DBLE(NPOINT)
        H2_SUM = H2_SUM+H2
C       ---------------------------------------------------------------
C       Check slope-component variances directly from H using centered
C       differences.
C       ---------------------------------------------------------------
        S2X_REAL = 0.0D0
        S2Y_REAL = 0.0D0
        NSLOPE   = 0
        DO V = VMIN+1, VMAX-1
          DO U = UMIN+1, UMAX-1
            AX = (H(U+1,V)-H(U-1,V))/(2.0D0*DX)
            AY = (H(U,V+1)-H(U,V-1))/(2.0D0*DY)
C
            S2X_REAL = S2X_REAL+AX*AX
            S2Y_REAL = S2Y_REAL+AY*AY
            NSLOPE   = NSLOPE+1
          ENDDO
        ENDDO
        S2X_REAL = S2X_REAL/DBLE(NSLOPE)
        S2Y_REAL = S2Y_REAL/DBLE(NSLOPE)
C
        S2X_SUM = S2X_SUM+S2X_REAL
        S2Y_SUM = S2Y_SUM+S2Y_REAL
      ENDDO
C     ------------------------------------------------------------------
C     Monte-Carlo mean and error.
C     ------------------------------------------------------------------
      IH2_MC = SUM1/DBLE(NSRF)
      IF (NSRF .GT. 1) THEN
        VARMC = (SUM2-DBLE(NSRF)*IH2_MC*IH2_MC)
     &        /DBLE(NSRF-1)
        IF (VARMC .LT. 0.0D0) VARMC = 0.0D0
        IH2_MC_ERR = DSQRT(VARMC/DBLE(NSRF))
      ELSE
        IH2_MC_ERR = 0.0D0
      ENDIF
C     ------------------------------------------------------------------
C     Finite-square Gaussian-covariance benchmark.
C     ------------------------------------------------------------------
      DU = LXY/DBLE(NXY)
      DV = DU
      IH2_GAUSS = 0.0D0
      DO IV = -(NXY-1), NXY-1
        VV = DBLE(IV)*DV
        DO IU = -(NXY-1), NXY-1
          UU = DBLE(IU)*DU
          OVERLAP = (LXY-DABS(UU))*(LXY-DABS(VV))
          COVN = DEXP(-(UU*UU+VV*VV)/(CORRL*CORRL))
C
          IH2_GAUSS = IH2_GAUSS + OVERLAP*DCOS(TX*UU+TY*VV)
     &              * DEXP(-TZ*TZ*SIGMAH*SIGMAH
     &              * (1.0D0-COVN))*DU*DV
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Diagnostics.
C     ------------------------------------------------------------------
      RATIO_ASYM  = 0.0D0
      RATIO_GAUSS = 0.0D0
      IF (IH2_ASYM .GT. 0.0D0)
     &  RATIO_ASYM = IH2_MC/IH2_ASYM
      IF (IH2_GAUSS .GT. 0.0D0)
     &  RATIO_GAUSS = IH2_MC/IH2_GAUSS
C
      WRITE(6,*)
      WRITE(6,'(A)') ' TEST OF < |I_R^h|^2 >_S'
      WRITE(6,'(A)') '------------------------'
      WRITE(6,'(A,1PE16.8)')
     & 'Wavelength                    = ',WAVELENGTH
      WRITE(6,'(A,1PE16.8)')
     & 'sigma_h                       = ',SIGMAH
      WRITE(6,'(A,1PE16.8)')
     & 'correlation length            = ',CORRL
      WRITE(6,'(A,1PE16.8)')
     & 'surface side L                = ',LXY
      WRITE(6,'(A,1PE16.8)')
     & 'surface area A=L^2            = ',AREA
      WRITE(6,'(A,I10)')
     & 'NXY                           = ',NXY
      WRITE(6,'(A,I10)')
     & 'NSRF                          = ',NSRF
      WRITE(6,'(/A,1PE16.8)')
     & 'tx                            = ',TX
      WRITE(6,'(A,1PE16.8)')
     & 'ty                            = ',TY
      WRITE(6,'(A,1PE16.8)')
     & 'tz                            = ',TZ
      WRITE(6,'(A,1PE16.8)')
     & 'k*sigma_h                     = ',K1*SIGMAH
      WRITE(6,'(A,1PE16.8)')
     & '|tz|*sigma_h                  = ',DABS(TZ)*SIGMAH
C     ------------------------------------------------------------------
C     Generated-surface diagnostics.
C     ------------------------------------------------------------------
      WRITE(6,'(/A,1PE16.8)')
     & 'mean generated <h^2>          = ',
     & H2_SUM/DBLE(NSRF)
      WRITE(6,'(A,1PE16.8)')
     & 'target sigma_h^2              = ',
     & SIGMAH*SIGMAH
      WRITE(6,'(/A,1PE16.8)')
     & 'mean generated var(dh/dx)     = ',
     & S2X_SUM/DBLE(NSRF)
      WRITE(6,'(A,1PE16.8)')
     & 'target FD var(dh/dx)          = ',
     & S2FDX
      WRITE(6,'(A,1PE16.8)')
     & 'mean generated var(dh/dy)     = ',
     & S2Y_SUM/DBLE(NSRF)
      WRITE(6,'(A,1PE16.8)')
     & 'target FD var(dh/dy)          = ',
     & S2FDY
      WRITE(6,'(A,1PE16.8)')
     & 'target continuum slope var.   = ',
     & S2
C     ------------------------------------------------------------------
C     Second-moment comparison.
C     ------------------------------------------------------------------
      WRITE(6,'(/A,1PE16.8)')
     & 'MC <|Ih|^2>                   = ',
     & IH2_MC
      WRITE(6,'(A,1PE16.8)')
     & 'MC standard error             = ',
     & IH2_MC_ERR
      WRITE(6,'(A,1PE16.8)')
     & 'Asymptotic analytical value   = ',
     & IH2_ASYM
      WRITE(6,'(A,1PE16.8)')
     & 'Finite-square Gaussian value  = ',
     & IH2_GAUSS
      WRITE(6,'(A,1PE16.8)')
     & 'MC / asymptotic               = ',
     & RATIO_ASYM
      WRITE(6,'(A,1PE16.8)')
     & 'MC / Gaussian benchmark       = ',
     & RATIO_GAUSS
      WRITE(6,*)
C
      DEALLOCATE( X, Y, H, NX, NY, NZ )
      RETURN
      END
C     ******************************************************************
C
C
C                           Printing routines
C
C
C
C     ******************************************************************
      SUBROUTINE WRITE_REFLECTION_MATRIX_DO_CONVENTION
     I         ( FILENAME, TITLE, IREFCONV,
     I           NDO2,
     I           THETAUP, PHIUP,
     I           THETADOWN, PHIDOWN,
     I           RMAT )
C     ------------------------------------------------------------------
C     Write a discrete-ordinate Mueller reflection matrix using either
C     the native or the reversed propagation convention.
C
C     IREFCONV = 1
C         Native convention:
C           incident field    : upward propagation,
C           reflected field   : downward propagation,
C           transmitted field : upward propagation,
C           surface normal    : downward.
C
C     IREFCONV = 2
C         Reversed convention:
C           incident field    : downward propagation,
C           reflected field   : upward propagation,
C           transmitted field : downward propagation,
C           surface normal    : upward.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- input arguments ---
      CHARACTER*(*) FILENAME
      CHARACTER*(*) TITLE
C
      INTEGER       IREFCONV
      INTEGER       NDO2
C
      REAL*8        THETAUP(NDO2), PHIUP(NDO2)
      REAL*8        THETADOWN(NDO2), PHIDOWN(NDO2)
      REAL*8        RMAT(4,4,NDO2,NDO2)
C
C     --- local allocatable arrays ---
      REAL*8, ALLOCATABLE :: THETAINC_REV(:)
      REAL*8, ALLOCATABLE :: PHIINC_REV(:)
      REAL*8, ALLOCATABLE :: THETASCAT_REV(:)
      REAL*8, ALLOCATABLE :: PHISCAT_REV(:)
      REAL*8, ALLOCATABLE :: RMAT_REV(:,:,:,:)
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (NDO2 .LE. 0) THEN
        WRITE(6,'(/,A,I8)')
     &    'WRITE_REFLECTION_MATRIX_DO_CONVENTION: invalid NDO2 = ',
     &    NDO2
        STOP
      ENDIF
      IF (IREFCONV .NE. 1 .AND. IREFCONV .NE. 2) THEN
        WRITE(6,'(/,A,I8)')
     &    'WRITE_REFLECTION_MATRIX_DO_CONVENTION: invalid IREFCONV = ',
     &    IREFCONV
        WRITE(6,'(A)')
     &    '  IREFCONV = 1: native propagation convention'
        WRITE(6,'(A)')
     &    '  IREFCONV = 2: reversed propagation convention'
        STOP
      ENDIF
C     ------------------------------------------------------------------
C     Native convention.
C     ------------------------------------------------------------------
      IF (IREFCONV .EQ. 1) THEN
C
C       The input angular arrays already contain the physical
C       directions associated with the native convention:
C            THETAUP, PHIUP - upward incident directions,
C            THETADOWN, PHIDOWN - downward reflected directions.
C
        CALL WRITE_REFLECTION_MATRIX_DO
     I     ( FILENAME,
     I       TITLE,
     I       IREFCONV,
     I       NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT )
C     ------------------------------------------------------------------
C     Reversed convention.
C     ------------------------------------------------------------------
      ELSE
C
C       Allocate temporary arrays only when the reversed convention
C       is requested.
C
        ALLOCATE( THETAINC_REV(NDO2) )
        ALLOCATE( PHIINC_REV(NDO2) )
        ALLOCATE( THETASCAT_REV(NDO2) )
        ALLOCATE( PHISCAT_REV(NDO2) )
        ALLOCATE( RMAT_REV(4,4,NDO2,NDO2) )
C
C       Transform the physical propagation directions and the Mueller
C       reflection matrix.
C
        CALL REVERSE_REFLECTION_MATRIX_DO
     I     ( NDO2,
     I       THETAUP, PHIUP,
     I       THETADOWN, PHIDOWN,
     I       RMAT,
     O       THETAINC_REV, PHIINC_REV,
     O       THETASCAT_REV, PHISCAT_REV,
     O       RMAT_REV )
C
C       Write the transformed representation.
C
        CALL WRITE_REFLECTION_MATRIX_DO
     I     ( FILENAME,
     I       TITLE,
     I       IREFCONV,
     I       NDO2,
     I       THETAINC_REV, PHIINC_REV,
     I       THETASCAT_REV, PHISCAT_REV,
     I       RMAT_REV )
C
C       Release temporary storage.
        DEALLOCATE( THETAINC_REV )
        DEALLOCATE( PHIINC_REV )
        DEALLOCATE( THETASCAT_REV )
        DEALLOCATE( PHISCAT_REV )
        DEALLOCATE( RMAT_REV )
      ENDIF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE REVERSE_REFLECTION_MATRIX_DO
     I         ( NDO2,
     I           THETAUP, PHIUP,
     I           THETADOWN, PHIDOWN,
     I           RMAT,
     O           THETAINC_REV, PHIINC_REV,
     O           THETASCAT_REV, PHISCAT_REV,
     O           RMAT_REV )
C     ------------------------------------------------------------------
C     Construct the reflection matrix for the reversed propagation
C     convention.
C
C     Native convention
C     -----------------
C       incident field    : upward propagation,
C       reflected field   : downward propagation,
C       transmitted field : upward propagation,
C       surface normal    : downward.
C
C     The input matrix
C         RMAT(I,J,IDOS,IDOI)
C     is associated with the incident direction:
C         THETA_INC  = THETAUP(IDOI),
C         PHI_INC    = PHIUP(IDOI),
C      and the reflected direction:
C         THETA_SCAT = THETADOWN(IDOS),
C         PHI_SCAT   = PHIDOWN(IDOS).
C
C     Reversed convention
C     -------------------
C       incident field    : downward propagation,
C       reflected field   : upward propagation,
C       transmitted field : downward propagation,
C       surface normal    : upward.
C
C     All propagation directions are reversed:
C       k_rev = -k.
C     Consequently,
C       THETA_rev = PI - THETA,
C       PHI_rev   = PHI + PI  (mod 2*PI).
C     Hence
C       THETAINC_REV(IDOI) = PI - THETAUP(IDOI),
C       PHIINC_REV(IDOI) = PHIUP(IDOI) + PI  (mod 2*PI),
C     and
C       THETASCAT_REV(IDOS) = PI - THETADOWN(IDOS),
C       PHISCAT_REV(IDOS) = PHIDOWN(IDOS) + PI  (mod 2*PI).
C
C     Polarization transformation
C     ---------------------------
C     For the spherical polarization basis used here,
C       PHIHAT(-k)   = -PHIHAT(k),
C       THETAHAT(-k) =  THETAHAT(k).
C     Therefore the Jones/amplitude matrix transforms as
C       A_rev = D*A*D,
C     with
C       D = diag(-1,+1).
C     For Stokes ordering
C       (I,Q,U,V),
C     the corresponding Mueller transformation is
C       RMAT_rev = P*RMAT*P,
C     where
C       P = diag(1,1,-1,-1).
C     Thus
C       RMAT_REV(I,J,IDOS,IDOI) = SGN(I)*SGN(J)*RMAT(I,J,IDOS,IDOI),
C     with
C       SGN = (1,1,-1,-1).
C
C     Therefore
C       R11, R12, R21, R22,
C       R33, R34, R43, R44
C     are unchanged, while
C       R13, R14, R23, R24,
C       R31, R32, R41, R42
C     change sign.
C
C     Important statistical qualification
C     -----------------------------------
C     For an individual deterministic rough surface
C       z = h(x,y),
C     complete spatial inversion produces
C       h_rev(x,y) = -h(-x,-y).
C     In general h_rev is not identical to h.  Consequently, the
C     transformation implemented here must not be interpreted as the
C     reflection matrix of exactly the same deterministic realization
C     illuminated from the opposite side.
C
C     In the present application the surfaces form a zero-mean,
C     statistically homogeneous and isotropic Gaussian ensemble.
C     For such an ensemble
C       h(x,y)
C     and
C       -h(-x,-y)
C     have the same statistical distribution.  Thus the original and
C     spatially inverted ensembles are statistically equivalent, and
C     the transformation can be applied to the ensemble-averaged
C     reflection matrix without performing a second Monte-Carlo
C     calculation for an ensemble of inverted surfaces.
C
C     Indexing convention
C     -------------------
C     No discrete-ordinate index permutation is performed here.
C
C     RMAT_REV(:,:,IDOS,IDOI) retains the same storage indices as
C     RMAT(:,:,IDOS,IDOI), but is associated with the explicitly
C     transformed angular pair
C       THETAINC_REV(IDOI),  PHIINC_REV(IDOI),
C       THETASCAT_REV(IDOS), PHISCAT_REV(IDOS).
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- input arguments ---
      INTEGER   NDO2
      REAL*8    THETAUP(NDO2), PHIUP(NDO2)
      REAL*8    THETADOWN(NDO2), PHIDOWN(NDO2)
      REAL*8    RMAT(4,4,NDO2,NDO2)
C
C     --- output arguments ---
      REAL*8    THETAINC_REV(NDO2), PHIINC_REV(NDO2)
      REAL*8    THETASCAT_REV(NDO2), PHISCAT_REV(NDO2)
      REAL*8    RMAT_REV(4,4,NDO2,NDO2)
C
C     --- local variables ---
      INTEGER   I, J, IDOI, IDOS
      REAL*8    PI, TWOPI
      REAL*8    SGN(4)
C
      PI    = DACOS(-1.0D0)
      TWOPI = 2.0D0*PI
C
      SGN(1) =  1.0D0
      SGN(2) =  1.0D0
      SGN(3) = -1.0D0
      SGN(4) = -1.0D0
C     ------------------------------------------------------------------
C     Reverse incident directions.
C     ------------------------------------------------------------------
      DO IDOI = 1,NDO2
        THETAINC_REV(IDOI) = PI-THETAUP(IDOI)
        PHIINC_REV(IDOI)   = PHIUP(IDOI)+PI
C
        IF (PHIINC_REV(IDOI) .GE. TWOPI)
     &      PHIINC_REV(IDOI) = PHIINC_REV(IDOI)-TWOPI
        IF (PHIINC_REV(IDOI) .LT. 0.0D0)
     &      PHIINC_REV(IDOI) = PHIINC_REV(IDOI)+TWOPI
      ENDDO
C     ------------------------------------------------------------------
C     Reverse reflected directions.
C     ------------------------------------------------------------------
      DO IDOS = 1,NDO2
        THETASCAT_REV(IDOS) = PI-THETADOWN(IDOS)
        PHISCAT_REV(IDOS)   = PHIDOWN(IDOS)+PI
C
        IF (PHISCAT_REV(IDOS) .GE. TWOPI)
     &      PHISCAT_REV(IDOS) = PHISCAT_REV(IDOS)-TWOPI
        IF (PHISCAT_REV(IDOS) .LT. 0.0D0)
     &      PHISCAT_REV(IDOS) = PHISCAT_REV(IDOS)+TWOPI
      ENDDO
C     ------------------------------------------------------------------
C     Transform Mueller reflection matrix.
C     ------------------------------------------------------------------
      DO IDOI = 1,NDO2
        DO IDOS = 1,NDO2
          DO J = 1,4
            DO I = 1,4
              RMAT_REV(I,J,IDOS,IDOI) =
     &          SGN(I)*SGN(J)*RMAT(I,J,IDOS,IDOI)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE WRITE_REFLECTION_MATRIX_DO
     I         ( FILENAME, METHOD, IREFCONV,
     I           NDO2,
     I           THETAINC, PHIINC,
     I           THETASCAT, PHISCAT,
     I           RMAT )
C     ------------------------------------------------------------------
C     Write the complete radiative-transfer reflection matrix on a
C     discrete-ordinate angular grid.
C
C     The propagation convention is specified by IREFCONV:
C     IREFCONV = 1:
C         Native convention.
C           incident field    : upward propagation,
C           reflected field   : downward propagation,
C           transmitted field : upward propagation,
C           surface normal    : downward.
C         In this case
C           THETAINC,  PHIINC
C         contain upward incident directions, while
C           THETASCAT, PHISCAT
C         contain downward reflected directions.
C
C
C     IREFCONV = 2:
C         Reversed convention.
C           incident field    : downward propagation,
C           reflected field   : upward propagation,
C           transmitted field : downward propagation,
C           surface normal    : upward.
C         In this case
C           THETAINC,  PHIINC
C         contain downward incident directions, while
C           THETASCAT, PHISCAT
C         contain upward reflected directions.
C
C     The input RMAT is assumed to have already been transformed
C     according to the reversed propagation/polarization convention.
C
C     For every incident discrete ordinate
C          IDOI = 1,...,NDO2
C     and every reflected discrete ordinate
C          IDOS = 1,...,NDO2,
C     the routine writes the incident and scattering angles together
C     with all 16 elements of
C          RMAT(I,J,IDOS,IDOI).
C     All angular quantities are written in degrees.
C
C     The output columns are:
C       1   IDOI
C       2   IDOS
C       3   THETA_INC  [deg]
C       4   PHI_INC    [deg]
C       5   THETA_SCAT [deg]
C       6   PHI_SCAT   [deg]
C
C       7   R11
C       8   R12
C       9   R13
C      10   R14
C
C      11   R21
C      12   R22
C      13   R23
C      14   R24
C
C      15   R31
C      16   R32
C      17   R33
C      18   R34
C
C      19   R41
C      20   R42
C      21   R43
C      22   R44
C
C     A blank line is written after every incident direction.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      CHARACTER*(*) FILENAME
      CHARACTER*(*) METHOD
C
      INTEGER       IREFCONV, NDO2
C
      REAL*8        THETAINC(NDO2), PHIINC(NDO2)
      REAL*8        THETASCAT(NDO2), PHISCAT(NDO2)
      REAL*8        RMAT(4,4,NDO2,NDO2)
C
C     --- local variables ---
      INTEGER       IDOI, IDOS
      INTEGER       UNIT
C
      REAL*8        PI, RAD2DEG
      REAL*8        THETA_INC_DEG, PHI_INC_DEG
      REAL*8        THETA_SCAT_DEG, PHI_SCAT_DEG
C     ------------------------------------------------------------------
C     Numerical constants.
C     ------------------------------------------------------------------
      PI      = DACOS(-1.0D0)
      RAD2DEG = 180.0D0/PI
      UNIT    = 82
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (NDO2 .LE. 0) THEN
        WRITE(6,'(A,I8)')
     &    'WRITE_REFLECTION_MATRIX_DO: invalid NDO2 = ',NDO2
        STOP
      ENDIF
      IF (IREFCONV .NE. 1 .AND. IREFCONV .NE. 2) THEN
        WRITE(6,'(/,A,I8)')
     &    'WRITE_REFLECTION_MATRIX_DO: invalid IREFCONV = ',
     &    IREFCONV
        WRITE(6,'(A)')
     &    '  IREFCONV = 1: native propagation convention'
        WRITE(6,'(A)')
     &    '  IREFCONV = 2: reversed propagation convention'
        STOP
      ENDIF
C     ------------------------------------------------------------------
C     Open output file.
C     ------------------------------------------------------------------
      OPEN(UNIT=UNIT,FILE=FILENAME,STATUS='REPLACE',ACTION='WRITE')
C     ------------------------------------------------------------------
C     General file header.
C     ------------------------------------------------------------------
      WRITE(UNIT,'(A)')
     & '# ==============================================================='
      WRITE(UNIT,'(A)')
     & '# Radiative-transfer reflection matrix'
      WRITE(UNIT,'(A)')
     & '# ==============================================================='
      WRITE(UNIT,'(A,A)')
     & '# Method: ',METHOD
      WRITE(UNIT,'(A)')
     & '#'
C     ------------------------------------------------------------------
C     Propagation-convention header.
C     ------------------------------------------------------------------
      IF (IREFCONV .EQ. 1) THEN
        WRITE(UNIT,'(A)')
     & '# Propagation convention: native'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '#   Incident field    : upward propagation'
        WRITE(UNIT,'(A)')
     & '#   Reflected field   : downward propagation'
        WRITE(UNIT,'(A)')
     & '#   Transmitted field : upward propagation'
        WRITE(UNIT,'(A)')
     & '#   Surface normal    : downward'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '# THETA_INC and PHI_INC specify the actual upward'
        WRITE(UNIT,'(A)')
     & '# incident propagation direction.'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '# THETA_SCAT and PHI_SCAT specify the actual downward'
        WRITE(UNIT,'(A)')
     & '# reflected propagation direction.'
      ELSE
        WRITE(UNIT,'(A)')
     & '# Propagation convention: reversed'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '#   Incident field    : downward propagation'
        WRITE(UNIT,'(A)')
     & '#   Reflected field   : upward propagation'
        WRITE(UNIT,'(A)')
     & '#   Transmitted field : downward propagation'
        WRITE(UNIT,'(A)')
     & '#   Surface normal    : upward'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '# THETA_INC and PHI_INC specify the actual downward'
        WRITE(UNIT,'(A)')
     & '# incident propagation direction.'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '# THETA_SCAT and PHI_SCAT specify the actual upward'
        WRITE(UNIT,'(A)')
     & '# reflected propagation direction.'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '# The reflection matrix is expressed in the reversed'
        WRITE(UNIT,'(A)')
     & '# spherical polarization bases.'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '# The reversed angles are related to the native angles by'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '#   THETA_REV = PI - THETA'
        WRITE(UNIT,'(A)')
     & '#   PHI_REV   = PHI + PI  (mod 2*PI).'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '# For Stokes ordering (I,Q,U,V), the Mueller matrix'
        WRITE(UNIT,'(A)')
     & '# transformation is'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '#   RMAT_REV = P * RMAT * P,'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '# with'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '#   P = diag(1,1,-1,-1).'
        WRITE(UNIT,'(A)')
     & '#'
        WRITE(UNIT,'(A)')
     & '# For the zero-mean statistically homogeneous and isotropic'
        WRITE(UNIT,'(A)')
     & '# Gaussian surface ensemble considered here, h(x,y) and'
        WRITE(UNIT,'(A)')
     & '# -h(-x,-y) have the same statistical distribution.'
        WRITE(UNIT,'(A)')
     & '# Therefore this transformation is applicable to the'
        WRITE(UNIT,'(A)')
     & '# ensemble-averaged reflection matrix.'
      ENDIF
      WRITE(UNIT,'(A)') '#'
C     ------------------------------------------------------------------
C     Angular-grid information.
C     ------------------------------------------------------------------
      WRITE(UNIT,'(A,I8)')
     & '# Number of incident directions  = ',NDO2
      WRITE(UNIT,'(A,I8)')
     & '# Number of reflected directions = ',NDO2
      WRITE(UNIT,'(A)')
     & '# Angles are expressed in degrees.'
      WRITE(UNIT,'(A)') '#'
C     ------------------------------------------------------------------
C     Column information.
C     ------------------------------------------------------------------
      WRITE(UNIT,'(A)') '# Columns:'
      WRITE(UNIT,'(A)') '#  1 IDOI'
      WRITE(UNIT,'(A)') '#  2 IDOS'
      WRITE(UNIT,'(A)') '#  3 THETA_INC  [deg]'
      WRITE(UNIT,'(A)') '#  4 PHI_INC    [deg]'
      WRITE(UNIT,'(A)') '#  5 THETA_SCAT [deg]'
      WRITE(UNIT,'(A)') '#  6 PHI_SCAT   [deg]'
      WRITE(UNIT,'(A)') '#  7-22 R11 R12 R13 R14 R21 R22 R23 R24'
      WRITE(UNIT,'(A)') '#       R31 R32 R33 R34 R41 R42 R43 R44'
      WRITE(UNIT,'(A)')
     & '# ==============================================================='
C     ------------------------------------------------------------------
C     Loop over incident directions.
C     ------------------------------------------------------------------
      DO IDOI = 1,NDO2
        THETA_INC_DEG = THETAINC(IDOI)*RAD2DEG
        PHI_INC_DEG   = PHIINC(IDOI)*RAD2DEG
C       ---------------------------------------------------------------
C       Loop over scattering directions.
C       ---------------------------------------------------------------
        DO IDOS = 1,NDO2
          THETA_SCAT_DEG = THETASCAT(IDOS)*RAD2DEG
          PHI_SCAT_DEG   = PHISCAT(IDOS)*RAD2DEG
          WRITE(UNIT,'(2(I8,2X),20(1PE18.10,2X))')
     &      IDOI,
     &      IDOS,
     &      THETA_INC_DEG,
     &      PHI_INC_DEG,
     &      THETA_SCAT_DEG,
     &      PHI_SCAT_DEG,
     &      RMAT(1,1,IDOS,IDOI),
     &      RMAT(1,2,IDOS,IDOI),
     &      RMAT(1,3,IDOS,IDOI),
     &      RMAT(1,4,IDOS,IDOI),
     &      RMAT(2,1,IDOS,IDOI),
     &      RMAT(2,2,IDOS,IDOI),
     &      RMAT(2,3,IDOS,IDOI),
     &      RMAT(2,4,IDOS,IDOI),
     &      RMAT(3,1,IDOS,IDOI),
     &      RMAT(3,2,IDOS,IDOI),
     &      RMAT(3,3,IDOS,IDOI),
     &      RMAT(3,4,IDOS,IDOI),
     &      RMAT(4,1,IDOS,IDOI),
     &      RMAT(4,2,IDOS,IDOI),
     &      RMAT(4,3,IDOS,IDOI),
     &      RMAT(4,4,IDOS,IDOI)
        ENDDO
C
C       Blank line after each incident direction.
C
        WRITE(UNIT,*)
      ENDDO
      CLOSE(UNIT)
C     ------------------------------------------------------------------
C     Print output-file information.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)') 'Reflection matrix written to file:'
      WRITE(6,'(A,A)') '  ',TRIM(FILENAME)
      IF (IREFCONV .EQ. 1) THEN
        WRITE(6,'(A)') '  Propagation convention: native'
      ELSE
        WRITE(6,'(A)') '  Propagation convention: reversed'
      ENDIF
      WRITE(6,*)
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE WRITE_REFLECTION_2D_DATA
     I         ( FILENAME, METHOD,
     I           NDO2, IDOI_PLOT,
     I           THETA_MAXDO, THETAUP, PHIUP, THETADOWN,
     I           NMU, NPHI, NPHI0, THETA, PHI, IDOMAP,
     I           RMAT,
     I           MU_INC_MIN, MU_SCAT_MIN,
     I           CROSS2_MIN, DZ_MIN )
C     ------------------------------------------------------------------
C     Write R11, R12, R21 and R22 on a regular rectangular angular grid
C     for one fixed incident discrete ordinate.
C
C     Columns:
C       1  PHI_SCAT       [deg]
C       2  THETA_SCAT     [deg]
C       3  P = sin(theta)*cos(phi)
C       4  Q = sin(theta)*sin(phi)
C       5  R11
C       6  R12
C       7  R21
C       8  R22
C
C     A blank line is written after every constant-THETA block.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- module arguments ---
      CHARACTER*72  FILENAME
      CHARACTER*(*) METHOD
C
      INTEGER       NDO2, IDOI_PLOT
      INTEGER       NMU, NPHI
      INTEGER       NPHI0(NMU)
      INTEGER       IDOMAP(NMU,NPHI)
C
      REAL*8        THETA_MAXDO
      REAL*8        THETAUP(NDO2), PHIUP(NDO2)
      REAL*8        THETADOWN(NDO2)
      REAL*8        THETA(NMU), PHI(NMU,NPHI)
      REAL*8        RMAT(4,4,NDO2,NDO2)
C
      REAL*8        MU_INC_MIN, MU_SCAT_MIN
      REAL*8        CROSS2_MIN, DZ_MIN
C
C     --- local variables ---
      INTEGER       IT, IPHI, IDOS
      INTEGER       IEXCLUDE
      INTEGER       INFO
      INTEGER       UNIT
C
      INTEGER       NTHETA_PLOT, NPHI_PLOT
      PARAMETER   ( NTHETA_PLOT = 90 )
      PARAMETER   ( NPHI_PLOT   = 180 )
C
      REAL*8        PI, DEG2RAD
      REAL*8        THETA_MIN, THETA_MAX
      REAL*8        PHI_MIN, PHI_MAX
      REAL*8        DELTHETA, DELPHI
C
      REAL*8        THETA_SCAT, PHI_SCAT
      REAL*8        THETADEG, PHIDEG
      REAL*8        P, Q
C
      REAL*8        SHAT(3), KHAT_R(3)
      REAL*8        EPHI_S(3), ETHETA_S(3)
      REAL*8        EPHI_R(3), ETHETA_R(3)
C
      REAL*8        RINT(4,4)
C
      PI      = DACOS(-1.0D0)
      DEG2RAD = PI/180.0D0
      UNIT    = 81
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (NDO2 .LE. 0)
     &    STOP 'WRITE_REFLECTION_2D_DATA: invalid NDO2'
      IF (IDOI_PLOT .LT. 1 .OR. IDOI_PLOT .GT. NDO2)
     &    STOP 'WRITE_REFLECTION_2D_DATA: invalid IDOI_PLOT'
      IF (NMU .LE. 0 .OR. MOD(NMU,2) .NE. 0)
     &    STOP 'WRITE_REFLECTION_2D_DATA: invalid NMU'
      IF (NPHI .LE. 0)
     &    STOP 'WRITE_REFLECTION_2D_DATA: invalid NPHI'
C     ------------------------------------------------------------------
C     Regular plotting domain.
C     ------------------------------------------------------------------
C     Restrict the polar-angle interval to the interval actually
C     covered by the downward Gauss-Legendre ordinates.  This avoids
C     extrapolation toward THETA_SCAT=90 deg and THETA_SCAT=180 deg.
C
      THETA_MIN =  1.0D100
      THETA_MAX = -1.0D100
      DO IDOS = 1, NDO2
        THETA_MIN = DMIN1(THETA_MIN,
     &                    THETADOWN(IDOS)/DEG2RAD)
        THETA_MAX = DMAX1(THETA_MAX,
     &                    THETADOWN(IDOS)/DEG2RAD)
      ENDDO
      PHI_MIN =   0.0D0
      PHI_MAX = 360.0D0
C
      DELTHETA = (THETA_MAX-THETA_MIN)/DBLE(NTHETA_PLOT)
      DELPHI   = (PHI_MAX-PHI_MIN)/DBLE(NPHI_PLOT)
C     ------------------------------------------------------------------
C     Incident direction.
C     ------------------------------------------------------------------
      CALL DIRECTION_POLARIZATION_BASIS
     I   ( THETAUP(IDOI_PLOT), PHIUP(IDOI_PLOT),
     O     SHAT, EPHI_S, ETHETA_S )
C     ------------------------------------------------------------------
C     Open output file.
C     ------------------------------------------------------------------
      OPEN(UNIT=UNIT,FILE=FILENAME,STATUS='REPLACE',ACTION='WRITE')
      WRITE(UNIT,'(A,A)') '# Method: ',METHOD
      WRITE(UNIT,'(A,I8)')
     & '# Incident DO                    = ',IDOI_PLOT
      WRITE(UNIT,'(A,F16.8)')
     & '# Incident theta [deg]           = ',
     & THETAUP(IDOI_PLOT)/DEG2RAD
      WRITE(UNIT,'(A,F16.8)')
     & '# Incident phi [deg]             = ',
     & PHIUP(IDOI_PLOT)/DEG2RAD
      WRITE(UNIT,'(A,F16.8)')
     & '# THETA_MAXDO [deg]              = ',
     & THETA_MAXDO/DEG2RAD
      WRITE(UNIT,'(A,F16.8)')
     & '# Plot theta minimum [deg]       = ',THETA_MIN
      WRITE(UNIT,'(A,F16.8)')
     & '# Plot theta maximum [deg]       = ',THETA_MAX
      WRITE(UNIT,'(A,I8)')
     & '# Number of theta intervals      = ',NTHETA_PLOT
      WRITE(UNIT,'(A,I8)')
     & '# Number of phi intervals        = ',NPHI_PLOT
      WRITE(UNIT,'(A,F12.6)')
     & '# Minimum cos(theta_inc)         = ',MU_INC_MIN
      WRITE(UNIT,'(A,F12.6)')
     & '# Minimum abs(cos(theta_scat))   = ',MU_SCAT_MIN
      WRITE(UNIT,'(A,1PE14.6)')
     & '# Minimum abs(s cross r)**2      = ',CROSS2_MIN
      WRITE(UNIT,'(A,F12.6)')
     & '# Minimum abs((r-s).z)           = ',DZ_MIN
      WRITE(UNIT,'(A)')
     & '# Columns: phi_s theta_s p q R11 R12 R21 R22'
C     ------------------------------------------------------------------
C     Loop over the regular angular grid.
C     ------------------------------------------------------------------
      DO IT = 0, NTHETA_PLOT
        THETADEG  = THETA_MIN + DBLE(IT)*DELTHETA
        THETA_SCAT = THETADEG*DEG2RAD
        DO IPHI = 0, NPHI_PLOT
          PHIDEG = PHI_MIN+DBLE(IPHI)*DELPHI
C
C         At the periodic endpoint use the direction PHI=0.
C
          IF (IPHI .EQ. NPHI_PLOT) THEN
            PHI_SCAT = 0.0D0
          ELSE
            PHI_SCAT = PHIDEG*DEG2RAD
          ENDIF
C
          P = DSIN(THETA_SCAT)*DCOS(PHI_SCAT)
          Q = DSIN(THETA_SCAT)*DSIN(PHI_SCAT)
C         --------------------------------------------------------------
C         Construct target scattering direction.
C         --------------------------------------------------------------
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETA_SCAT, PHI_SCAT,
     O         KHAT_R, EPHI_R, ETHETA_R )
C         --------------------------------------------------------------
C         Check the regular angular subset.
C         --------------------------------------------------------------
          CALL CHECK_REGULAR_ANGULAR_PAIR
     I       ( SHAT, KHAT_R,
     I         MU_INC_MIN, MU_SCAT_MIN,
     I         CROSS2_MIN, DZ_MIN,
     O         IEXCLUDE )
C
          IF (IEXCLUDE .EQ. 0) THEN
C           ------------------------------------------------------------
C           Interpolate the four-by-four reflection matrix from the
C           original downward DO grid to the target direction.  The
C           interpolation follows the Gauss-Legendre ring structure.
C           ------------------------------------------------------------
            CALL INTERPOLATE_REFLECTION_DO
     I         ( NMU, NPHI, NPHI0,
     I           NDO2, IDOI_PLOT,
     I           SHAT, THETA, PHI, IDOMAP, RMAT,
     I           THETA_SCAT, PHI_SCAT,
     O           RINT, INFO )
            IF (INFO .EQ. 0) THEN
              WRITE(UNIT,'(8(1PE18.10,2X))')
     &          PHIDEG,
     &          THETADEG,
     &          P,
     &          Q,
     &          RINT(1,1),
     &          RINT(1,2),
     &          RINT(2,1),
     &          RINT(2,2)
            ELSE
              WRITE(UNIT,'(4(1PE18.10,2X),4(A,2X))')
     &          PHIDEG,
     &          THETADEG,
     &          P,
     &          Q,
     &          'NaN','NaN','NaN','NaN'
            ENDIF
          ELSE
C           ------------------------------------------------------------
C           Preserve the rectangular grid but mark an invalid target
C           direction as missing.
C           ------------------------------------------------------------
            WRITE(UNIT,'(4(1PE18.10,2X),4(A,2X))')
     &        PHIDEG,
     &        THETADEG,
     &        P,
     &        Q,
     &        'NaN','NaN','NaN','NaN'
          ENDIF
        ENDDO
C
C       Blank line after every constant-theta block.
C
        WRITE(UNIT,*)
      ENDDO
      CLOSE(UNIT)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE INTERPOLATE_REFLECTION_DO
     I         ( NMU, NPHI, NPHI0,
     I           NDO2, IDOI,
     I           SHAT, THETA, PHI, IDOMAP, RMAT,
     I           THETA_TARGET, PHI_TARGET,
     O           RINT, INFO )
C     ------------------------------------------------------------------
C     Interpolate a reflection matrix from the downward nonrectangular
C     discrete-ordinate grid to one arbitrary target direction.
C
C     INFO:
C       INFO = 0 : successful interpolation,
C       INFO = 1 : interpolation could not be constructed.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- module arguments ---
      INTEGER       NMU, NPHI, NDO2, IDOI, INFO
      INTEGER       NPHI0(NMU)
      INTEGER       IDOMAP(NMU,NPHI)
C
      REAL*8        SHAT(3)
      REAL*8        THETA(NMU), PHI(NMU,NPHI)
      REAL*8        RMAT(4,4,NDO2,NDO2)
C
      REAL*8        THETA_TARGET, PHI_TARGET
C
      REAL*8        RINT(4,4)
C
C     --- local variables ---
      INTEGER       J, J1, J2
      INTEGER       JRING(2)
      INTEGER       NRING, IR
      INTEGER       NPHIJ
      INTEGER       K1, K2
      INTEGER       IDOS1, IDOS2
      INTEGER       I, K
      INTEGER       IEXCLUDE
      INTEGER       IVALID1, IVALID2
C
      REAL*8        PI, TWOPI
      REAL*8        MU_TARGET, MU1, MU2
      REAL*8        MU_FIRST, MU_LAST
      REAL*8        WMU(2)
C
      REAL*8        PHI0, DELPHI, XPHI, APHI
      REAL*8        WPHI1, WPHI2, WSUMPHI
C
      REAL*8        KHAT_DO(3)
      REAL*8        EPHI_DO(3), ETHETA_DO(3)
C
      REAL*8        RPHI(4,4,2)
C
      REAL*8        TOLMU, TOLPHI
      REAL*8        TOLANTI_CROSS, TOLANTI_DOT
      PARAMETER   ( TOLMU         = 1.0D-12 )
      PARAMETER   ( TOLPHI        = 1.0D-12 )
      PARAMETER   ( TOLANTI_CROSS = 1.0D-12 )
      PARAMETER   ( TOLANTI_DOT   = 1.0D-10 )
C
      PI    = DACOS(-1.0D0)
      TWOPI = 2.0D0*PI
C     ------------------------------------------------------------------
C     Initialization.
C     ------------------------------------------------------------------
      INFO = 0
      DO K = 1,4
        DO I = 1,4
          RINT(I,K)    = 0.0D0
          RPHI(I,K,1) = 0.0D0
          RPHI(I,K,2) = 0.0D0
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (NMU .LE. 0 .OR. MOD(NMU,2) .NE. 0) THEN
        INFO = 1
        RETURN
      ENDIF
      IF (NPHI .LE. 0 .OR. NDO2 .LE. 0) THEN
        INFO = 1
        RETURN
      ENDIF
      IF (IDOI .LT. 1 .OR. IDOI .GT. NDO2) THEN
        INFO = 1
        RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Normalize target azimuth.
C     ------------------------------------------------------------------
      PHI0 = DMOD(PHI_TARGET,TWOPI)
      IF (PHI0 .LT. 0.0D0) PHI0 = PHI0+TWOPI
C     ------------------------------------------------------------------
C     Determine the bracketing downward polar rings.
C     ------------------------------------------------------------------
C     The downward rings are J=1,...,NMU/2.  Their MU values are
C     ordered monotonically from the most negative ordinate toward
C     grazing incidence.
C
      MU_TARGET = DCOS(THETA_TARGET)
      MU_FIRST  = DCOS(THETA(1))
      MU_LAST   = DCOS(THETA(NMU/2))
C
      IF (MU_TARGET .LT. DMIN1(MU_FIRST,MU_LAST)-TOLMU .OR.
     &    MU_TARGET .GT. DMAX1(MU_FIRST,MU_LAST)+TOLMU) THEN
        INFO = 1
        RETURN
      ENDIF
C
C     Check first whether the target lies exactly on a polar ring.
C
      NRING = 0
      DO J = 1, NMU/2
        IF (DABS(MU_TARGET-DCOS(THETA(J))) .LE. TOLMU) THEN
          NRING    = 1
          JRING(1) = J
          WMU(1)   = 1.0D0
          WMU(2)   = 0.0D0
          EXIT
        ENDIF
      ENDDO
C
C     Otherwise find the two neighbouring rings.
C
      IF (NRING .EQ. 0) THEN
        J1 = 0
        J2 = 0
        DO J = 1, NMU/2-1
          MU1 = DCOS(THETA(J))
          MU2 = DCOS(THETA(J+1))
          IF ((MU_TARGET-MU1)*(MU_TARGET-MU2)
     &        .LE. 0.0D0) THEN
            J1 = J
            J2 = J+1
            EXIT
          ENDIF
        ENDDO
        IF (J1 .EQ. 0 .OR. J2 .EQ. 0) THEN
          INFO = 1
          RETURN
        ENDIF
        MU1 = DCOS(THETA(J1))
        MU2 = DCOS(THETA(J2))
        IF (DABS(MU2-MU1) .LE. TOLMU) THEN
          INFO = 1
          RETURN
        ENDIF
        NRING    = 2
        JRING(1) = J1
        JRING(2) = J2
        WMU(2)   = (MU_TARGET-MU1)/(MU2-MU1)
        WMU(1)   = 1.0D0-WMU(2)
      ENDIF
C     ------------------------------------------------------------------
C     Periodic azimuthal interpolation on each polar ring.
C     ------------------------------------------------------------------
      DO IR = 1, NRING
        J = JRING(IR)
        NPHIJ = NPHI0(J)
        IF (NPHIJ .LE. 0 .OR. NPHIJ .GT. NPHI) THEN
          INFO = 1
          RETURN
        ENDIF
        IF (NPHIJ .EQ. 1) THEN
          K1    = 1
          K2    = 1
          APHI  = 0.0D0
        ELSE
          DELPHI = TWOPI/DBLE(NPHIJ)
          XPHI   = PHI0/DELPHI
          K1     = INT(XPHI)+1
C
C         Protect against round-off at PHI=2*PI.
C
          IF (K1 .GT. NPHIJ) K1 = 1
          IF (K1 .LT. 1)     K1 = 1
C
          APHI = XPHI-DBLE(INT(XPHI))
          IF (APHI .LT. 0.0D0) APHI = 0.0D0
          IF (APHI .GT. 1.0D0) APHI = 1.0D0
C
          K2 = K1+1
          IF (K2 .GT. NPHIJ) K2 = 1
        ENDIF
        WPHI1 = 1.0D0-APHI
        WPHI2 = APHI
C
C       For a downward direction IDOMAP(J,K)=-IDOS.
C
        IDOS1 = -IDOMAP(J,K1)
        IDOS2 = -IDOMAP(J,K2)
        IF (IDOS1 .LT. 1 .OR. IDOS1 .GT. NDO2) THEN
          INFO = 1
          RETURN
        ENDIF
        IF (IDOS2 .LT. 1 .OR. IDOS2 .GT. NDO2) THEN
          INFO = 1
          RETURN
        ENDIF
C       ---------------------------------------------------------------
C       Determine whether the first azimuthal source point can be used.
C       Only a numerically antiparallel source direction is rejected.
C       ---------------------------------------------------------------
        IVALID1 = 0
        IF (WPHI1 .GT. TOLPHI) THEN
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETA(J), PHI(J,K1),
     O         KHAT_DO, EPHI_DO, ETHETA_DO )
          CALL CHECK_ANTIPARALLEL_DO
     I       ( SHAT, KHAT_DO,
     I         TOLANTI_CROSS, TOLANTI_DOT,
     O         IEXCLUDE )
          IF (IEXCLUDE .EQ. 0) IVALID1 = 1
        ENDIF
C       ---------------------------------------------------------------
C       Determine whether the second azimuthal source point can be used.
C       ---------------------------------------------------------------
        IVALID2 = 0
        IF (WPHI2 .GT. TOLPHI) THEN
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETA(J), PHI(J,K2),
     O         KHAT_DO, EPHI_DO, ETHETA_DO )
          CALL CHECK_ANTIPARALLEL_DO
     I       ( SHAT, KHAT_DO,
     I         TOLANTI_CROSS, TOLANTI_DOT,
     O         IEXCLUDE )
          IF (IEXCLUDE .EQ. 0) IVALID2 = 1
        ENDIF
C       ---------------------------------------------------------------
C       Interpolate in azimuth using all valid source points.
C       ---------------------------------------------------------------
        WSUMPHI = 0.0D0
        IF (IVALID1 .EQ. 1) WSUMPHI = WSUMPHI+WPHI1
        IF (IVALID2 .EQ. 1) WSUMPHI = WSUMPHI+WPHI2
        IF (WSUMPHI .LE. TOLPHI) THEN
          INFO = 1
          RETURN
        ENDIF
        DO K = 1,4
          DO I = 1,4
            RPHI(I,K,IR) = 0.0D0
            IF (IVALID1 .EQ. 1) THEN
              RPHI(I,K,IR) = RPHI(I,K,IR) + WPHI1*RMAT(I,K,IDOS1,IDOI)
            ENDIF
C
            IF (IVALID2 .EQ. 1) THEN
              RPHI(I,K,IR) = RPHI(I,K,IR) + WPHI2*RMAT(I,K,IDOS2,IDOI)
            ENDIF
            RPHI(I,K,IR) = RPHI(I,K,IR)/WSUMPHI
          ENDDO
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Interpolate in MU.
C     ------------------------------------------------------------------
      IF (NRING .EQ. 1) THEN
        DO K = 1,4
          DO I = 1,4
            RINT(I,K) = RPHI(I,K,1)
          ENDDO
        ENDDO
      ELSE
        DO K = 1,4
          DO I = 1,4
            RINT(I,K) = WMU(1)*RPHI(I,K,1) + WMU(2)*RPHI(I,K,2)
          ENDDO
        ENDDO
      ENDIF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE CHECK_REGULAR_ANGULAR_PAIR
     I         ( SHAT, KHAT_R,
     I           MU_INC_MIN, MU_SCAT_MIN, CROSS2_MIN, DZ_MIN,
     O           IEXCLUDE )
C     ------------------------------------------------------------------
C     Return IEXCLUDE=0 only for a regular angular pair satisfying
C
C       SHAT(3)              >= MU_INC_MIN,
C       abs(KHAT_R(3))       >= MU_SCAT_MIN,
C       |SHAT x KHAT_R|**2   >= CROSS2_MIN,
C       |KHAT_R(3)-SHAT(3)|  >= DZ_MIN.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
      INTEGER IEXCLUDE
      REAL*8  SHAT(3), KHAT_R(3)
      REAL*8  MU_INC_MIN, MU_SCAT_MIN, CROSS2_MIN, DZ_MIN
C
      REAL*8  CROSS_SK(3), CROSS2, DZ
C
      CROSS_SK(1) = SHAT(2)*KHAT_R(3) - SHAT(3)*KHAT_R(2)
      CROSS_SK(2) = SHAT(3)*KHAT_R(1) - SHAT(1)*KHAT_R(3)
      CROSS_SK(3) = SHAT(1)*KHAT_R(2) - SHAT(2)*KHAT_R(1)
C
      CROSS2 = CROSS_SK(1)**2 + CROSS_SK(2)**2 + CROSS_SK(3)**2
C
      DZ = DABS(KHAT_R(3)-SHAT(3))
      IEXCLUDE = 0
      IF (SHAT(3) .LT. MU_INC_MIN) IEXCLUDE = 1
      IF (DABS(KHAT_R(3)) .LT. MU_SCAT_MIN) IEXCLUDE = 1
      IF (CROSS2 .LT. CROSS2_MIN) IEXCLUDE = 1
      IF (DZ .LT. DZ_MIN) IEXCLUDE = 1
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE CHECK_ANTIPARALLEL_DO
     I         ( SHAT, KHAT_R, TOL, TOLANTI,
     O           IEXCLUDE )
C     ------------------------------------------------------------------
C     Return IEXCLUDE=1 when KHAT_R is numerically antiparallel to SHAT.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER IEXCLUDE
      REAL*8  SHAT(3), KHAT_R(3), TOL, TOLANTI
      REAL*8  CROSS_SK(3), CROSS2, DOT_SK
C
      CROSS_SK(1) = SHAT(2)*KHAT_R(3)-SHAT(3)*KHAT_R(2)
      CROSS_SK(2) = SHAT(3)*KHAT_R(1)-SHAT(1)*KHAT_R(3)
      CROSS_SK(3) = SHAT(1)*KHAT_R(2)-SHAT(2)*KHAT_R(1)
C
      CROSS2 = CROSS_SK(1)**2+CROSS_SK(2)**2+CROSS_SK(3)**2
      DOT_SK = SHAT(1)*KHAT_R(1) + SHAT(2)*KHAT_R(2) + SHAT(3)*KHAT_R(3)
C
      IEXCLUDE = 0
      IF (CROSS2 .LE. TOL .AND.
     &    DOT_SK .LT. -1.0D0+TOLANTI) IEXCLUDE = 1
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE DIRECTION_FROM_ANGLES
     I         ( THETA, PHI,
     O           KHAT )
      IMPLICIT NONE
      REAL*8 THETA, PHI, KHAT(3), ST
C
      ST = DSIN(THETA)
      KHAT(1) = ST*DCOS(PHI)
      KHAT(2) = ST*DSIN(PHI)
      KHAT(3) = DCOS(THETA)
C
      RETURN
      END
C     *************************************************************************
c
c
C                            Discrete Ordinates
c
C
C     *************************************************************************
      SUBROUTINE MAKE_ANGLE_SET
     I         ( NMU, NPHI, THETA_MAX,
     O           NPHI0, THETA, PHI, NDO )
C     -------------------------------------------------------------------------
C     Make the set of angles for the discrete ordinate representation.
C     1. NMU is the total number of polar ordinates and must be even.
C     2. NPHI is the maximum number of azimuthal ordinates. Standard choice
C              NMU  = 16
C              NPHI = 2*NMU.
C     3. Grazing directions are excluded: The polar quadrature is
C        restricted to
C              MU = cos(THETA) > MU_MIN = cos(THETA_MAX)
C     4. The Gauss-Legendre ordering is:
C              -MU1, -MU2, ..., -MUK, MU1, MU2, ..., MUK,
C        where
C              MU1 > MU2 > ... > MUK > MU_MIN.
C        Therefore, the negative ordinates are stored first, followed by
C        the corresponding positive ordinates.
C     5. For each polar ordinate THETA(J), the actual number of azimuthal
C        angles is NPHI0(J).
C     6. THETA is given in radians:
C              THETA(J) = ACOS(MU(J)).
C     7. For each THETA(J), the azimuthal angles PHI(J,K) are uniformly
C        distributed over [0,2*pi). PHI is given in radians.
C     8. NDO is the total number of discrete ordinates.
C     -------------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER   NMU, NPHI
      REAL*8    THETA_MAX
C
      INTEGER   NPHI0(NMU)
      INTEGER   NDO
      REAL*8    THETA(NMU), PHI(NMU,NPHI)
C
C     --- local variables ---
      INTEGER   MAXNPHI, J, K
      REAL*8    PI, DELPHI, ARG
      REAL*8    MU_MIN
C
      PARAMETER ( MAXNPHI = 128 )
C
      REAL*8, ALLOCATABLE :: MU(:), WTMU(:)
C
      INTEGER   GOODNXY(MAXNPHI)
      DATA GOODNXY/1,2,3,4,5,6,7,8,   9,10,11,12,13,14,16,16,
     .      18,18,20,20,24,24,24,24,  25,27,27,30,30,30,32,32,
     .      36,36,36,36,40,40,40,40,  45,45,45,45,45,48,48,48,
     .      50,50,54,54,54,54,60,60,  60,60,60,60,64,64,64,64,
     .      72,72,72,72,72,72,72,72,  80,80,80,80,80,80,80,80,
     .      81,90,90,90,90,90,90,90,  90,90,96,96,96,96,96,96,
     .      100,100,100,100,108,108,108,108,
     .      108,108,108,108,120,120,120,120,
     .      120,120,120,120,120,120,120,120,
     .      128,128,128,128,128,128,128,128/
C     -------------------------------------------------------------------------
C                              Input checks.
C     -------------------------------------------------------------------------
      IF (NMU .LE. 0)
     &    STOP 'MAKE_ANGLE_SET: NMU must be positive'
      IF (MOD(NMU,2) .NE. 0)
     &    STOP 'MAKE_ANGLE_SET: NMU must be even'
      IF (NPHI .LE. 0)
     &    STOP 'MAKE_ANGLE_SET: NPHI must be positive'
      IF (NPHI .GT. MAXNPHI)
     &    STOP 'MAKE_ANGLE_SET: NPHI exceeds MAXNPHI'
C
      PI = DACOS(-1.0D0)
C
C     Maximum zenith angle in the upward hemisphere.
C
      MU_MIN = DCOS(THETA_MAX)
      NDO = 0
C     -------------------------------------------------------------------------
C     Generate the symmetric Gauss-Legendre quadrature on
C            [-1,-MU_MIN] union [MU_MIN,1].
C     -------------------------------------------------------------------------
      ALLOCATE( MU(NMU), WTMU(NMU) )
      CALL GAUSQUADS
     I   ( NMU, MU_MIN,
     O     MU, WTMU )
C     -------------------------------------------------------------------------
C                         Construct angular grid.
C     -------------------------------------------------------------------------
      DO J = 1, NMU
C
C       --- polar angle in radians ---
        THETA(J) = DACOS(MU(J))
C
C       --- number of azimuthal ordinates ---
        ARG = 1.0D0-MU(J)**2
        IF (ARG .LT. 0.0D0) ARG = 0.0D0
C
        NPHI0(J) = INT(0.9D0+DBLE(NPHI)*DSQRT(ARG))
        IF (NPHI0(J) .LT. 1)    NPHI0(J) = 1
        IF (NPHI0(J) .GT. NPHI) NPHI0(J) = NPHI
        NPHI0(J) = GOODNXY(NPHI0(J))
C
C       --- uniformly spaced azimuthal angles ---
        DELPHI = 2.0D0*PI/DBLE(NPHI0(J))
        DO K = 1, NPHI0(J)
          PHI(J,K) = DBLE(K-1)*DELPHI
        ENDDO
C
        DO K = NPHI0(J)+1, NPHI
          PHI(J,K) = 0.0D0
        ENDDO
C
        NDO = NDO+NPHI0(J)
      ENDDO
C
      DEALLOCATE( MU, WTMU )
C
      RETURN
      END
C     *************************************************************************
      SUBROUTINE MAKE_DO_ANGLE_SET
     I         ( NDO, NMU, NPHI, NPHI0, THETA, PHI, THETA_MAX,
     O           THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O           JDOUP, KDOUP, JDODOWN, KDODOWN, IDOMAP )
C     -------------------------------------------------------------------------
C     Organize the discrete-ordinate angular grid into upward and downward
C     directions.
C
C     The ordering convention is
C          negative MU values first,
C          positive MU values second.
C
C     Since THETA = ACOS(MU), the first NMU/2 polar ordinates correspond
C     to downward directions and the last NMU/2 polar ordinates correspond
C     to upward directions.
C
C     The original angular grid is
C          THETA(J), PHI(J,K),
C     with
C          J = 1,...,NMU,
C          K = 1,...,NPHI0(J).
C     Because the polar grid is symmetric, each hemisphere contains
C     NDO/2 discrete ordinates.
C
C     The upward directions are stored as
C          THETAUP(IDO), PHIUP(IDO),
C     and the downward directions as
C          THETADOWN(IDO), PHIDOWN(IDO),
C     where
C          IDO = 1,...,NDO/2.
C     In the present application:
C          THETAUP,   PHIUP    : incident-field directions,
C          THETADOWN, PHIDOWN  : scattered-field directions.
C     The maps
C          JDOUP(IDO), KDOUP(IDO)
C     identify the original indices (J,K) associated with the upward
C     discrete ordinate IDO.
C     Similarly,
C          JDODOWN(IDO), KDODOWN(IDO)
C     identify the original indices associated with the downward
C     discrete ordinate IDO.
C
C     The inverse map IDOMAP(J,K) is defined by
C          IDOMAP(J,K) = +IDO   for an upward direction,
C          IDOMAP(J,K) = -IDO   for a downward direction.
C     For unused entries K > NPHI0(J),
C          IDOMAP(J,K) = 0.
C     -------------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER   NDO, NMU, NPHI
      INTEGER   NPHI0(NMU)
      REAL*8    THETA_MAX
C
      REAL*8    THETA(NMU), PHI(NMU,NPHI)
C
      REAL*8    THETAUP(NDO/2), PHIUP(NDO/2)
      REAL*8    THETADOWN(NDO/2), PHIDOWN(NDO/2)
C
      INTEGER   JDOUP(NDO/2), KDOUP(NDO/2)
      INTEGER   JDODOWN(NDO/2), KDODOWN(NDO/2)
      INTEGER   IDOMAP(NMU,NPHI)
C
C     --- local variables ---
      INTEGER   J, K
      INTEGER   IDOUP, IDODOWN
      REAL*8    PI, PI2
      REAL*8    THETA_MIN_DOWN
      REAL*8    TOL
C
      PARAMETER ( TOL = 1.0D-12 )
C
      PI  = DACOS(-1.0D0)
      PI2 = 0.5D0*PI
C
      THETA_MIN_DOWN = PI-THETA_MAX
C     -------------------------------------------------------------------------
C     Check number of ordinates.
C     -------------------------------------------------------------------------
      IF (MOD(NDO,2) .NE. 0)
     &    STOP 'MAKE_DO_ANGLE_SET: NDO must be even'
C     -------------------------------------------------------------------------
C     Initialize inverse map.
C     -------------------------------------------------------------------------
      DO J = 1, NMU
        DO K = 1, NPHI
          IDOMAP(J,K) = 0
        ENDDO
      ENDDO
C
      IDOUP   = 0
      IDODOWN = 0
C     -------------------------------------------------------------------------
C     Construct upward and downward ordinate sets.
C     -------------------------------------------------------------------------
      DO J = 1, NMU
C
C       Safety check: no polar ordinate should occur in the excluded
C       angular interval
C
        IF (THETA(J) .GT. THETA_MAX+TOL .AND.
     &      THETA(J) .LT. THETA_MIN_DOWN-TOL) THEN
          WRITE(6,'(/A,I6)')
     &    'MAKE_DO_ANGLE_SET: excluded polar ordinate J = ',J
          WRITE(6,'(A,F14.7)')
     &    'THETA [deg] = ',THETA(J)*180.0D0/PI
          STOP
        ENDIF
C
        DO K = 1, NPHI0(J)
C         ---------------------------------------------------------------
C         Upward direction.
C         ---------------------------------------------------------------
          IF (THETA(J) .LT. PI2) THEN
            IDOUP = IDOUP+1
            IF (IDOUP .GT. NDO/2)
     &        STOP 'MAKE_DO_ANGLE_SET: too many upward directions'
            THETAUP(IDOUP) = THETA(J)
            PHIUP(IDOUP)   = PHI(J,K)
C
            JDOUP(IDOUP) = J
            KDOUP(IDOUP) = K
C
            IDOMAP(J,K) = IDOUP
C         ---------------------------------------------------------------
C         Downward direction.
C         ---------------------------------------------------------------
          ELSE IF (THETA(J) .GT. PI2) THEN
            IDODOWN = IDODOWN+1
            IF (IDODOWN .GT. NDO/2)
     &        STOP 'MAKE_DO_ANGLE_SET: too many downward directions'
            THETADOWN(IDODOWN) = THETA(J)
            PHIDOWN(IDODOWN)   = PHI(J,K)
C
            JDODOWN(IDODOWN) = J
            KDODOWN(IDODOWN) = K
C
            IDOMAP(J,K) = -IDODOWN
          ELSE
            STOP 'MAKE_DO_ANGLE_SET: THETA = 90 degrees'
          ENDIF
        ENDDO
      ENDDO
C     -------------------------------------------------------------------------
C     Consistency checks.
C     -------------------------------------------------------------------------
      IF (IDOUP .NE. NDO/2)
     &    STOP 'MAKE_DO_ANGLE_SET: wrong number of upward directions'
      IF (IDODOWN .NE. NDO/2)
     &    STOP 'MAKE_DO_ANGLE_SET: wrong number of downward directions'
C
      RETURN
      END
C     *************************************************************************
      SUBROUTINE GAUSQUADS
     I         ( N, MU_MIN,
     O           XA, WT )
C     -------------------------------------------------------------------------
C     Generate a symmetric Gauss-Legendre quadrature excluding grazing
C     directions.
C
C     N must be even. Let
C          K = N/2.
C     A K-point Gauss-Legendre quadrature is generated on [-1,1] and
C     mapped to
C          [MU_MIN,1].
C     The corresponding negative nodes are obtained by symmetry.
C     Hence the final N abscissas cover
C          [-1,-MU_MIN] union [MU_MIN,1].
c
C     The weights WT include the mapping from [-1,1] to [MU_MIN,1].
C     -------------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER  N
      REAL*8   MU_MIN
      REAL*8   XA(*), WT(*)
C
C     --- local variables ---
      INTEGER  K
      INTEGER  I, J, L
C
      REAL*8   PI, X, XP
      REAL*8   PL, PL1, PL2, DPL
      REAL*8   W
      REAL*8   A, B
      REAL*8   MUP
      REAL*8   TINY
C
      REAL*8, ALLOCATABLE :: XPOS(:), WPOS(:)
C
      PARAMETER ( TINY = 3.0D-12 )

      PI = DACOS(-1.D0)
C     -------------------------------------------------------------------------
C     Input checks.
C     -------------------------------------------------------------------------
      K = N/2
      IF (2*K .NE. N)
     &    STOP 'GAUSQUADS: N must be even'
      IF (N .LE. 0)
     &    STOP 'GAUSQUADS: N must be positive'
      IF (MU_MIN .LT. 0.0D0 .OR. MU_MIN .GE. 1.0D0)
     &    STOP 'GAUSQUADS: invalid MU_MIN'
C     -------------------------------------------------------------------------
C     Mapping from x in [-1,1] to mu in [MU_MIN,1]:
C          mu = A + B*x,
C     where
C          A = (1+MU_MIN)/2,
C          B = (1-MU_MIN)/2.
C     -------------------------------------------------------------------------
      A = 0.5D0*(1.0D0+MU_MIN)
      B = 0.5D0*(1.0D0-MU_MIN)
C
      ALLOCATE( XPOS(K), WPOS(K) )
C     -------------------------------------------------------------------------
C     Compute the K Gauss-Legendre roots of P_K on [-1,1].
C
C     The initial guesses generate the roots in descending order:
C          x1 > x2 > ... > xK.
C     After mapping, this gives
C          MU1 > MU2 > ... > MUK.
C     -------------------------------------------------------------------------
      DO J = 1, K
        X = DCOS( PI*(DBLE(J)-0.25D0)/(DBLE(K)+0.5D0) )
C
        I = 0
100     CONTINUE
C
        PL1 = 1.0D0
        PL  = X
        IF (K .GT. 1) THEN
          DO L = 2, K
            PL2 = PL1
            PL1 = PL
            PL  = (DBLE(2*L-1)*X*PL1-DBLE(L-1)*PL2)/DBLE(L)
          ENDDO
        ENDIF
        DPL = DBLE(K)*(X*PL-PL1)/(X*X-1.0D0)
        XP = X
        X  = XP-PL/DPL
        I  = I+1
        IF (DABS(X-XP) .GT. TINY) THEN
          IF (I .LT. 100) THEN
            GO TO 100
          ELSE
            WRITE(6,'(A,I6)')
     &      'GAUSQUADS: Newton iteration failed for J = ',J
            STOP
          ENDIF
        ENDIF
C
C       Recompute polynomial and derivative at converged root.
C
        PL1 = 1.0D0
        PL  = X
        IF (K .GT. 1) THEN
          DO L = 2, K
            PL2 = PL1
            PL1 = PL
            PL  = (DBLE(2*L-1)*X*PL1-DBLE(L-1)*PL2)/DBLE(L)
          ENDDO
        ENDIF
        DPL = DBLE(K)*(X*PL-PL1)/(X*X-1.0D0)
C
C       Gauss-Legendre weight on [-1,1].
C
        W = 2.0D0/((1.0D0-X*X)*DPL*DPL)
C
C       Map root and weight to [MU_MIN,1].
C
        MUP = A+B*X
        W   = B*W
C
        XPOS(J) = MUP
        WPOS(J) = W
      ENDDO
C     -------------------------------------------------------------------------
C     Store nodes using the old ordering convention:
C
C          -MU1, -MU2, ..., -MUK, MU1, MU2, ..., MUK.
C     -------------------------------------------------------------------------
      DO J = 1, K
        XA(J)   = -XPOS(J)
        WT(J)   =  WPOS(J)
C
        XA(J+K) =  XPOS(J)
        WT(J+K) =  WPOS(J)
      ENDDO
      DEALLOCATE( XPOS, WPOS )
      RETURN
      END
C     *************************************************************************
c
c
C                        Kirchhoff approximation.
c
C
C     *************************************************************************
      SUBROUTINE ROUGH_SURFACE_KIRCHHOFF_MONTE_CARLO_OPENMP
     I         ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I           LXY, NXY, NSRF, NSRFSTP, RTOL_SRF,
     I           NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O           RMAT )
C     ------------------------------------------------------------------
C     Compute the radiative-transfer reflection matrix of a Gaussian
C     rough surface using the Kirchhoff approximation and Monte-Carlo
C     averaging over statistically independent surface realizations.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER    NXY, NSRF, NSRFSTP, NDO
      REAL*8     WAVELENGTH, SIGMAH, CORRL, LXY
      REAL*8     RTOL_SRF
      COMPLEX*16 MREF
C
      REAL*8     THETAUP(NDO/2)
      REAL*8     PHIUP(NDO/2)
      REAL*8     THETADOWN(NDO/2)
      REAL*8     PHIDOWN(NDO/2)
C
      REAL*8     RMAT(4,4,NDO/2,NDO/2)
C
C     --- local integer variables ---
      INTEGER    NDO2
      INTEGER    ISRF, NSRF_USED
      INTEGER    IDOI, IDOS
      INTEGER    I, J
      INTEGER    INFO
      INTEGER    ISEED
      INTEGER    ERRORFLAG
C
C     --- convergence variables ---
      REAL*8     NUMSE, DENMEAN
      REAL*8     RELSE_RMAT
      REAL*8     CURAVG
      REAL*8     VARSAMPLE, VARMEAN
      REAL*8     SUM1, SUM2
      LOGICAL    ENSEMBLE_CONVERGED
C
C     --- physical variables ---
      REAL*8     PI, K1
      REAL*8     DELTAA
      REAL*8     THETA_INC, PHI_INC
      COMPLEX*16 CI
      COMPLEX*16 FAC
C
C     --- precomputed angular quantities ---
      REAL*8, ALLOCATABLE     :: COS_INC(:)
      REAL*8, ALLOCATABLE     :: COS_SCAT(:)
      REAL*8, ALLOCATABLE     :: CR_DO(:,:)
      COMPLEX*16, ALLOCATABLE :: FAC_SCAT(:)
C
C     --- rough-surface arrays ---
      REAL*8, ALLOCATABLE :: X(:), Y(:)
      REAL*8, ALLOCATABLE :: H(:,:)
      REAL*8, ALLOCATABLE :: NX(:,:), NY(:,:), NZ(:,:)
C
C     --- Monte-Carlo accumulators ---
C
C     MSUM  contains SUM MMAT.
C     MSUM2 contains SUM MMAT**2.
C
      REAL*8, ALLOCATABLE :: MSUM(:,:,:,:)
      REAL*8, ALLOCATABLE :: MSUM2(:,:,:,:)
C
C     --- thread-private work arrays ---
      COMPLEX*16 R21OBS_KA(2,2,NDO/2)
      COMPLEX*16 ASR(2,2)
      REAL*8     MMAT(4,4)
C
      PARAMETER ( CI = (0.0D0,1.0D0) )
C     ------------------------------------------------------------------
C     Numerical constants.
C     ------------------------------------------------------------------
      PI     = DACOS(-1.0D0)
      K1     = 2.0D0*PI/WAVELENGTH
      DELTAA = LXY*LXY
C     ------------------------------------------------------------------
C     Check input data.
C     ------------------------------------------------------------------
      IF (NDO .LE. 0)
     &   STOP 'ROUGH_SURFACE_KIRCHHOFF: NDO must be positive'
      IF (MOD(NDO,2) .NE. 0)
     &   STOP 'ROUGH_SURFACE_KIRCHHOFF: NDO must be even'
      IF (NXY .LE. 0 .OR. MOD(NXY,2) .NE. 0)
     &   STOP 'ROUGH_SURFACE_KIRCHHOFF: invalid NXY'
      IF (NSRF .LE. 1)
     &   STOP 'ROUGH_SURFACE_KIRCHHOFF: NSRF must be larger than 1'
      IF (NSRFSTP .LE. 0)
     &   STOP 'ROUGH_SURFACE_KIRCHHOFF: NSRFSTP must be positive'
      IF (RTOL_SRF .LE. 0.0D0)
     &   STOP 'ROUGH_SURFACE_KIRCHHOFF: invalid RTOL_SRF'
      IF (WAVELENGTH .LE. 0.0D0)
     &   STOP 'ROUGH_SURFACE_KIRCHHOFF: invalid wavelength'
      IF (LXY .LE. 0.0D0)
     &   STOP 'ROUGH_SURFACE_KIRCHHOFF: invalid surface area'
C
      NDO2 = NDO/2
C     ------------------------------------------------------------------
C     Allocate rough-surface arrays.
C     ------------------------------------------------------------------
      ALLOCATE( X(-NXY/2:NXY/2-1) )
      ALLOCATE( Y(-NXY/2:NXY/2-1) )
      ALLOCATE( H(-NXY/2:NXY/2-1,
     &            -NXY/2:NXY/2-1) )
      ALLOCATE( NX(-NXY/2:NXY/2-1,
     &             -NXY/2:NXY/2-1) )
      ALLOCATE( NY(-NXY/2:NXY/2-1,
     &             -NXY/2:NXY/2-1) )
      ALLOCATE( NZ(-NXY/2:NXY/2-1,
     &             -NXY/2:NXY/2-1) )
      ALLOCATE( MSUM(4,4,NDO2,NDO2) )
      ALLOCATE( MSUM2(4,4,NDO2,NDO2) )
C     ------------------------------------------------------------------
C     Allocate angular quantities.
C     ------------------------------------------------------------------
      ALLOCATE( COS_INC(NDO2) )
      ALLOCATE( COS_SCAT(NDO2) )
      ALLOCATE( FAC_SCAT(NDO2) )
      ALLOCATE( CR_DO(NDO2,NDO2) )
C     ------------------------------------------------------------------
C     Initialize output arrays.
C     ------------------------------------------------------------------
      MSUM  = 0.0D0
      MSUM2 = 0.0D0
      RMAT  = 0.0D0
C     ------------------------------------------------------------------
C     Precompute angle-dependent quantities.
C     ------------------------------------------------------------------
      DO IDOI = 1, NDO2
        COS_INC(IDOI) = DCOS(THETAUP(IDOI))
        IF (COS_INC(IDOI) .LE. 0.0D0) THEN
          WRITE(6,'(A,I6,A,1PE15.7)')
     &    'Invalid incident direction IDOI = ',IDOI,
     &    ', COS(THETA_INC) = ',COS_INC(IDOI)
          STOP 'ROUGH_SURFACE_KIRCHHOFF: invalid incident direction'
        ENDIF
      ENDDO
C
      DO IDOS = 1, NDO2
        COS_SCAT(IDOS) = DCOS(THETADOWN(IDOS))
        IF (COS_SCAT(IDOS) .GE. 0.0D0) THEN
          WRITE(6,'(A,I6,A,1PE15.7)')
     &    'Invalid reflected direction IDOS = ',IDOS,
     &    ', COS(THETA_SCAT) = ',COS_SCAT(IDOS)
          STOP 'ROUGH_SURFACE_KIRCHHOFF: invalid reflected direction'
        ENDIF
        FAC_SCAT(IDOS) = -2.0D0*PI*CI*K1*DABS(COS_SCAT(IDOS))
      ENDDO
      DO IDOI = 1, NDO2
        DO IDOS = 1, NDO2
          CR_DO(IDOS,IDOI) = PI/(DELTAA*DABS(COS_SCAT(IDOS))
     &                     * COS_INC(IDOI))
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Initial random-number seed.
C     ------------------------------------------------------------------
      ISEED = 13579
C     ------------------------------------------------------------------
C     Initialize surface-realization convergence test.
C     ------------------------------------------------------------------
      NSRF_USED          = 0
      RELSE_RMAT         = 1.0D100
      ENSEMBLE_CONVERGED = .FALSE.
C
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     &   'Surface convergence step NSRFSTP = ',NSRFSTP
      WRITE(6,'(A,1PE16.8)')
     &   'Surface standard-error tolerance = ',RTOL_SRF
      WRITE(6,*)
C     ------------------------------------------------------------------
C     Loop over surface realizations.
C     ------------------------------------------------------------------
      DO ISRF = 1, NSRF
C
C       Print only the first realization and convergence steps.
C
c        IF (ISRF .EQ. 1 .OR.
c     &      MOD(ISRF,NSRFSTP) .EQ. 0) THEN
          WRITE(6,'(A,I8,A,I8)')
     &      'SURFACE REALIZATION ',ISRF,' OF ',NSRF
c        ENDIF
C       ----------------------------------------------------------------
C       Generate Gaussian rough surface.
C       ----------------------------------------------------------------
        CALL GENERATE_GAUSSIAN_SURFACE
     I     ( NXY, LXY, SIGMAH, CORRL, ISEED,
     O       X, Y, H, NX, NY, NZ )
        ERRORFLAG = 0
C       ----------------------------------------------------------------
C       Parallel loop over incident discrete ordinates.
C       ----------------------------------------------------------------
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP& PRIVATE(IDOI,IDOS,I,J,INFO,
C$OMP&         THETA_INC,PHI_INC,
C$OMP&         FAC,R21OBS_KA,ASR,MMAT)
C$OMP& SCHEDULE(STATIC)
        DO IDOI = 1, NDO2
C         --------------------------------------------------------------
C         Incident discrete-ordinate direction.
C         --------------------------------------------------------------
          THETA_INC = THETAUP(IDOI)
          PHI_INC   = PHIUP(IDOI)
C         --------------------------------------------------------------
C         Compute Kirchhoff reflection operator for all downward
C         scattering directions.
C         --------------------------------------------------------------
          CALL KIRCHHOFF_REFLECTION_OPERATOR1
     I       ( NXY, X, Y, H, NX, NY, NZ,
     I         WAVELENGTH, MREF,
     I         THETA_INC, PHI_INC,
     I         NDO2, THETADOWN, PHIDOWN,
     O         R21OBS_KA, INFO )
C
          IF (INFO .NE. 0) THEN
C$OMP CRITICAL(KIRCHHOFF_ERROR)
            WRITE(6,'(A,I6,A,I6)')
     &      'KIRCHHOFF_REFLECTION_OPERATOR failed, IDOI = ',
     &      IDOI, ', INFO = ',INFO
            ERRORFLAG = 1
C$OMP END CRITICAL(KIRCHHOFF_ERROR)
          ELSE
C           ------------------------------------------------------------
C           Loop over scattering directions.
C           ------------------------------------------------------------
            DO IDOS = 1, NDO2
C             ----------------------------------------------------------
C             Convert R21 into the far-field scattering dyadic:
C             ----------------------------------------------------------
              FAC = FAC_SCAT(IDOS)
              DO J = 1, 2
                DO I = 1, 2
                  ASR(I,J) = FAC*R21OBS_KA(I,J,IDOS)
                ENDDO
              ENDDO
C             ----------------------------------------------------------
C             Compute Mueller matrix.
C             ----------------------------------------------------------
              CALL AMPLITUDE_TO_MUELLER
     I           ( ASR,
     O             MMAT )
C             ----------------------------------------------------------
C             Accumulate first and second Monte-Carlo moments.
C             ----------------------------------------------------------
              DO J = 1, 4
                DO I = 1, 4
                  MSUM(I,J,IDOS,IDOI)  = MSUM(I,J,IDOS,IDOI)+MMAT(I,J)
                  MSUM2(I,J,IDOS,IDOI) = MSUM2(I,J,IDOS,IDOI)
     &                                 + MMAT(I,J)*MMAT(I,J)
                ENDDO
              ENDDO
            ENDDO
          ENDIF
        ENDDO
C$OMP END PARALLEL DO
C
C       Stop after leaving the parallel region if an error occurred.
C
        IF (ERRORFLAG .NE. 0)
     &    STOP 'ROUGH_SURFACE_KIRCHHOFF: OpenMP calculation failed'
C
        NSRF_USED = ISRF
C       ----------------------------------------------------------------
C       Statistical convergence over surface realizations.
C       ----------------------------------------------------------------
        IF (MOD(ISRF,NSRFSTP) .EQ. 0 .AND. ISRF .GE. 2) THEN
          NUMSE   = 0.0D0
          DENMEAN = 0.0D0
          DO IDOI = 1, NDO2
            DO IDOS = 1, NDO2
C
              DO J = 1, 4
                DO I = 1, 4
                  SUM1 = MSUM(I,J,IDOS,IDOI)
                  SUM2 = MSUM2(I,J,IDOS,IDOI)
C
                  CURAVG = CR_DO(IDOS,IDOI)*SUM1/DBLE(ISRF)
C                 ------------------------------------------------------
C                 Sample variance of the unnormalized Mueller-matrix
C                 contribution.
C                 ------------------------------------------------------
                  VARSAMPLE = (SUM2-SUM1*SUM1/DBLE(ISRF))/DBLE(ISRF-1)
C
C                 Remove a very small negative value due only to
C                 floating-point roundoff.
C
                  IF (VARSAMPLE .LT. 0.0D0 .AND.
     &                DABS(VARSAMPLE) .LE.
     &                1.0D-12*DMAX1(1.0D0,SUM2)) THEN
                    VARSAMPLE = 0.0D0
                  ENDIF
                  IF (VARSAMPLE .LT. 0.0D0) THEN
                    WRITE(6,'(/A)')
     &              'ERROR: negative sample variance.'
                    WRITE(6,'(A,I6,A,I6)')
     &              'IDOI = ',IDOI,', IDOS = ',IDOS
                    WRITE(6,'(A,I4,A,I4)')
     &              'I = ',I,', J = ',J
                    STOP
                  ENDIF
C
C                 Variance of the radiative-transfer ensemble mean.
C
                  VARMEAN = CR_DO(IDOS,IDOI)*CR_DO(IDOS,IDOI)
     &                    * VARSAMPLE/DBLE(ISRF)
                  NUMSE   = NUMSE+VARMEAN
                  DENMEAN = DENMEAN+CURAVG*CURAVG
                ENDDO
              ENDDO
            ENDDO
          ENDDO
C
          IF (DENMEAN .GT. 0.0D0) THEN
            RELSE_RMAT = DSQRT(NUMSE/DENMEAN)
          ELSE
            RELSE_RMAT = DSQRT(NUMSE)
          ENDIF
C
          WRITE(6,*)
          WRITE(6,'(A)')
     &      'SURFACE-REALIZATION STATISTICAL CONVERGENCE CHECK'
          WRITE(6,'(A,I8)')
     &      'Surface realizations = ',ISRF
          WRITE(6,'(A,1PE16.8)')
     &      'Global relative standard error = ',RELSE_RMAT
          WRITE(6,'(A,1PE16.8)')
     &      'Required tolerance RTOL_SRF    = ',RTOL_SRF
C
          ENSEMBLE_CONVERGED = RELSE_RMAT .LE. RTOL_SRF
          IF (ENSEMBLE_CONVERGED) THEN
            WRITE(6,'(A)')
     &        'Surface-realization ensemble has converged.'
            WRITE(6,'(A,I8)')
     &        'Stopping after surface realizations = ',ISRF
            WRITE(6,*)
            EXIT
          ELSE
            WRITE(6,'(A)')
     &        'Surface-realization ensemble not yet converged.'
            WRITE(6,*)
          ENDIF
        ENDIF
      ENDDO
C     ------------------------------------------------------------------
C     End surface-realization loop.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     &   'Requested surface realizations = ',NSRF
      WRITE(6,'(A,I8)')
     &   'Surface realizations used      = ',NSRF_USED
C
      IF (ENSEMBLE_CONVERGED) THEN
        WRITE(6,'(A)')
     &    'Final status: surface ensemble converged.'
        WRITE(6,'(A,1PE16.8)')
     &    'Final relative standard error = ',RELSE_RMAT
      ELSE
        WRITE(6,'(A)')
     &    'Final status: maximum number of realizations reached.'
        IF (NSRF_USED .GE. 2) THEN
          WRITE(6,'(A,1PE16.8)')
     &      'Final relative standard error = ',RELSE_RMAT
          WRITE(6,'(A,1PE16.8)')
     &      'Required tolerance            = ',RTOL_SRF
        ELSE
          WRITE(6,'(A)')
     &      'At least two realizations are required for the error.'
        ENDIF
      ENDIF
      WRITE(6,*)
C     ------------------------------------------------------------------
C     Construct final radiative-transfer reflection matrix.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP& PRIVATE(IDOI,IDOS,I,J)
C$OMP& COLLAPSE(2)
C$OMP& SCHEDULE(STATIC)
      DO IDOI = 1, NDO2
        DO IDOS = 1, NDO2
          DO J = 1, 4
            DO I = 1, 4
              RMAT(I,J,IDOS,IDOI) = CR_DO(IDOS,IDOI)*MSUM(I,J,IDOS,IDOI)
     &                            / DBLE(NSRF_USED)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Deallocate.
C     ------------------------------------------------------------------
      DEALLOCATE( X, Y )
      DEALLOCATE( H, NX, NY, NZ )
      DEALLOCATE( MSUM, MSUM2 )
C
      DEALLOCATE( COS_INC, COS_SCAT )
      DEALLOCATE( FAC_SCAT, CR_DO )
      RETURN
      END
C     ******************************************************************
C
C
C                    Second-order local-slope approximation
C
C
C     ******************************************************************
      SUBROUTINE ROUGH_SURFACE_SOLS_MONTE_CARLO_OPENMP
     I         ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I           LXY, NXY, NSRF, NSRFSTP, RTOL_SRF,
     I           NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O           RMAT )
C     ------------------------------------------------------------------
C     Compute the radiative-transfer reflection matrix of a Gaussian
C     rough surface using the second-order local-slope expansion of the
C     Kirchhoff approximation and Monte-Carlo averaging over statistically
C     independent surface realizations.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER    NXY, NSRF, NSRFSTP, NDO
C
      REAL*8     WAVELENGTH, SIGMAH, CORRL, LXY
      REAL*8     RTOL_SRF
      COMPLEX*16 MREF
C
      REAL*8     THETAUP(NDO/2)
      REAL*8     PHIUP(NDO/2)
      REAL*8     THETADOWN(NDO/2)
      REAL*8     PHIDOWN(NDO/2)
C
      REAL*8     RMAT(4,4,NDO/2,NDO/2)
C
C     --- local integer variables ---
      INTEGER    NDO2
      INTEGER    ISRF, NSRF_USED
      INTEGER    IDOI, IDOS
      INTEGER    I, J
      INTEGER    INFO
      INTEGER    ISEED
      INTEGER    ERRORFLAG
C
C     --- convergence variables ---
      INTEGER    NCONVCHK, NSRF_LASTCHK
      REAL*8     NUMCONV, DENCONV
      REAL*8     CONV_RMAT
      REAL*8     CURAVG, OLDAVG
      LOGICAL    ENSEMBLE_CONVERGED
C
C     --- physical variables ---
      REAL*8     PI, K1
      REAL*8     DELTAA
      REAL*8     THETA_INC, PHI_INC
C
      COMPLEX*16 CI
      COMPLEX*16 FAC
C
C     --- precomputed angular quantities ---
      REAL*8, ALLOCATABLE     :: COS_INC(:)
      REAL*8, ALLOCATABLE     :: COS_SCAT(:)
      REAL*8, ALLOCATABLE     :: CR_DO(:,:)
      COMPLEX*16, ALLOCATABLE :: FAC_SCAT(:)
C
C     --- rough-surface arrays ---
      REAL*8, ALLOCATABLE :: X(:), Y(:)
      REAL*8, ALLOCATABLE :: H(:,:)
      REAL*8, ALLOCATABLE :: NX(:,:), NY(:,:), NZ(:,:)
C
C     --- Monte-Carlo accumulator ---
      REAL*8, ALLOCATABLE :: MSUM(:,:,:,:)
C
C     --- reflection matrix at previous convergence checkpoint ---
      REAL*8, ALLOCATABLE :: RMAT_OLD(:,:,:,:)
C
C     --- thread-private work arrays ---
      COMPLEX*16 R21OBS_SOLS(2,2,NDO/2)
      COMPLEX*16 ASR(2,2)
      REAL*8     MMAT(4,4)
C
      PARAMETER ( CI = (0.0D0,1.0D0) )
C     ------------------------------------------------------------------
C     Numerical constants.
C     ------------------------------------------------------------------
      PI     = DACOS(-1.0D0)
      K1     = 2.0D0*PI/WAVELENGTH
      DELTAA = LXY*LXY
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (NDO .LE. 0)
     &   STOP 'ROUGH_SURFACE_SOLS: NDO must be positive'
      IF (MOD(NDO,2) .NE. 0)
     &   STOP 'ROUGH_SURFACE_SOLS: NDO must be even'
      IF (NXY .LE. 0 .OR. MOD(NXY,2) .NE. 0)
     &   STOP 'ROUGH_SURFACE_SOLS: invalid NXY'
      IF (NSRF .LE. 0)
     &   STOP 'ROUGH_SURFACE_SOLS: NSRF must be positive'
      IF (NSRFSTP .LE. 0)
     &   STOP 'ROUGH_SURFACE_SOLS: NSRFSTP must be positive'
      IF (RTOL_SRF .LE. 0.0D0)
     &   STOP 'ROUGH_SURFACE_SOLS: invalid RTOL_SRF'
      IF (WAVELENGTH .LE. 0.0D0)
     &   STOP 'ROUGH_SURFACE_SOLS: invalid wavelength'
      IF (LXY .LE. 0.0D0)
     &   STOP 'ROUGH_SURFACE_SOLS: invalid surface area'
C
      NDO2 = NDO/2
C     ------------------------------------------------------------------
C     Allocate rough-surface arrays.
C     ------------------------------------------------------------------
      ALLOCATE( X(-NXY/2:NXY/2-1) )
      ALLOCATE( Y(-NXY/2:NXY/2-1) )
      ALLOCATE( H(-NXY/2:NXY/2-1,
     &            -NXY/2:NXY/2-1) )
      ALLOCATE( NX(-NXY/2:NXY/2-1,
     &             -NXY/2:NXY/2-1) )
      ALLOCATE( NY(-NXY/2:NXY/2-1,
     &             -NXY/2:NXY/2-1) )
      ALLOCATE( NZ(-NXY/2:NXY/2-1,
     &             -NXY/2:NXY/2-1) )
      ALLOCATE( MSUM(4,4,NDO2,NDO2) )
      ALLOCATE( RMAT_OLD(4,4,NDO2,NDO2) )
C     ------------------------------------------------------------------
C     Allocate angular quantities.
C     ------------------------------------------------------------------
      ALLOCATE( COS_INC(NDO2) )
      ALLOCATE( COS_SCAT(NDO2) )
      ALLOCATE( FAC_SCAT(NDO2) )
      ALLOCATE( CR_DO(NDO2,NDO2) )
C     ------------------------------------------------------------------
C     Initialize arrays.
C     ------------------------------------------------------------------
      MSUM     = 0.0D0
      RMAT     = 0.0D0
      RMAT_OLD = 0.0D0
C     ------------------------------------------------------------------
C     Precompute angular quantities.
C     ------------------------------------------------------------------
      DO IDOI = 1, NDO2
        COS_INC(IDOI) = DCOS(THETAUP(IDOI))
        IF (COS_INC(IDOI) .LE. 0.0D0) THEN
          WRITE(6,'(A,I6,A,1PE15.7)')
     &    'Invalid incident direction IDOI = ',IDOI,
     &    ', COS(THETA_INC) = ',COS_INC(IDOI)
          STOP 'ROUGH_SURFACE_SOLS: invalid incident direction'
        ENDIF
      ENDDO
C
      DO IDOS = 1, NDO2
        COS_SCAT(IDOS) = DCOS(THETADOWN(IDOS))
        IF (COS_SCAT(IDOS) .GE. 0.0D0) THEN
          WRITE(6,'(A,I6,A,1PE15.7)')
     &    'Invalid scattering direction IDOS = ',IDOS,
     &    ', COS(THETA_SCAT) = ',COS_SCAT(IDOS)
          STOP 'ROUGH_SURFACE_SOLS: invalid scattering direction'
        ENDIF
C
C       Far-field factor:
C
        FAC_SCAT(IDOS) = -2.0D0*PI*CI*K1*DABS(COS_SCAT(IDOS))
      ENDDO
C
C     Radiative-transfer normalization.
C
      DO IDOI = 1, NDO2
        DO IDOS = 1, NDO2
          CR_DO(IDOS,IDOI) = PI/(DELTAA*DABS(COS_SCAT(IDOS))
     &                     * COS_INC(IDOI) )
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Initial random-number seed.
C     ------------------------------------------------------------------
      ISEED = 13579
C     ------------------------------------------------------------------
C     Initialize surface-realization convergence test.
C     ------------------------------------------------------------------
      NSRF_USED          = 0
      NSRF_LASTCHK       = 0
      NCONVCHK           = 0
      CONV_RMAT          = 1.0D100
      ENSEMBLE_CONVERGED = .FALSE.
C
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     &   'Surface convergence step NSRFSTP = ',NSRFSTP
      WRITE(6,'(A,1PE16.8)')
     &   'Surface convergence RTOL_SRF     = ',RTOL_SRF
      WRITE(6,*)
C     ------------------------------------------------------------------
C                  Loop over surface realizations.
C     ------------------------------------------------------------------
      DO ISRF = 1, NSRF
C
C       Reduce formatted output. Print the first realization and every
C       convergence checkpoint.
C
C        IF (ISRF .EQ. 1 .OR.
C     &      MOD(ISRF,NSRFSTP) .EQ. 0) THEN
          WRITE(6,'(A,I8,A,I8)')
     &      'SURFACE REALIZATION ',ISRF,' OF ',NSRF
C        ENDIF
C       ----------------------------------------------------------------
C       Generate Gaussian rough surface.
C       ----------------------------------------------------------------
        CALL GENERATE_GAUSSIAN_SURFACE
     I     ( NXY, LXY, SIGMAH, CORRL, ISEED,
     O       X, Y, H, NX, NY, NZ )
C
        ERRORFLAG = 0
C       ----------------------------------------------------------------
C       Parallel loop over incident directions.
C       ----------------------------------------------------------------
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP& PRIVATE(IDOI,IDOS,I,J,INFO,
C$OMP&         THETA_INC,PHI_INC,
C$OMP&         FAC,R21OBS_SOLS,ASR,MMAT)
C$OMP& SCHEDULE(STATIC)
        DO IDOI = 1, NDO2
          THETA_INC = THETAUP(IDOI)
          PHI_INC   = PHIUP(IDOI)
C         --------------------------------------------------------------
C         Compute the second-order local-slope reflection operator for
C         all downward scattering directions.
C         --------------------------------------------------------------
          CALL SECOND_ORDER_SLOPE_REFLECTION_OPERATOR1
     I       ( NXY, X, Y, H, NX, NY, NZ,
     I         WAVELENGTH, MREF,
     I         THETA_INC, PHI_INC,
     I         NDO2, THETADOWN, PHIDOWN,
     O         R21OBS_SOLS, INFO )
C
          IF (INFO .NE. 0) THEN
C$OMP CRITICAL(SOLS_ERROR)
            WRITE(6,'(A,I6,A,I6)')
     &      'SECOND_ORDER_SLOPE_REFLECTION_OPERATOR failed, IDOI = ',
     &      IDOI, ', INFO = ',INFO
            ERRORFLAG = 1
C$OMP END CRITICAL(SOLS_ERROR)
          ELSE
C           ------------------------------------------------------------
C           Loop over scattering directions.
C           ------------------------------------------------------------
            DO IDOS = 1, NDO2
              FAC = FAC_SCAT(IDOS)
C             ----------------------------------------------------------
C             Far-field scattering reflection dyadic.
C             ----------------------------------------------------------
              DO J = 1, 2
                DO I = 1, 2
                  ASR(I,J) = FAC*R21OBS_SOLS(I,J,IDOS)
                ENDDO
              ENDDO
C             ----------------------------------------------------------
C             Mueller matrix.
C             ----------------------------------------------------------
              CALL AMPLITUDE_TO_MUELLER
     I           ( ASR,
     O             MMAT )
C             ----------------------------------------------------------
C             Monte-Carlo accumulation.
C             ----------------------------------------------------------
              DO J = 1, 4
                DO I = 1, 4
                  MSUM(I,J,IDOS,IDOI) = MSUM(I,J,IDOS,IDOI)+MMAT(I,J)
                ENDDO
              ENDDO
            ENDDO
          ENDIF
        ENDDO
C$OMP END PARALLEL DO
C
        IF (ERRORFLAG .NE. 0)
     &    STOP 'ROUGH_SURFACE_SOLS: OpenMP calculation failed'
C
        NSRF_USED = ISRF
C       ----------------------------------------------------------------
C       Convergence over surface realizations.
C       ----------------------------------------------------------------
        IF (MOD(ISRF,NSRFSTP) .EQ. 0 .AND.
     &      ISRF .GT. NSRF_LASTCHK) THEN
C
          NCONVCHK = NCONVCHK+1
          NUMCONV  = 0.0D0
          DENCONV  = 0.0D0
C         --------------------------------------------------------------
C         The angular normalization CR_DO has already been computed.
C         --------------------------------------------------------------
          DO IDOI = 1, NDO2
            DO IDOS = 1, NDO2
              DO J = 1, 4
                DO I = 1, 4
                  CURAVG = CR_DO(IDOS,IDOI)*MSUM(I,J,IDOS,IDOI)
     &                   / DBLE(ISRF)
                  IF (NCONVCHK .GT. 1) THEN
                    OLDAVG = RMAT_OLD(I,J,IDOS,IDOI)
                    NUMCONV = NUMCONV+(CURAVG-OLDAVG)**2
                    DENCONV = DENCONV+CURAVG*CURAVG
                  ENDIF
                  RMAT_OLD(I,J,IDOS,IDOI) = CURAVG
                ENDDO
              ENDDO
            ENDDO
          ENDDO
C         --------------------------------------------------------------
C         Relative L2 change of complete reflection matrix.
C         --------------------------------------------------------------
          IF (NCONVCHK .GT. 1) THEN
            IF (DENCONV .GT. 0.0D0) THEN
              CONV_RMAT = DSQRT(NUMCONV/DENCONV)
            ELSE
              CONV_RMAT = DSQRT(NUMCONV)
            ENDIF
          ELSE
            CONV_RMAT = 1.0D100
          ENDIF
C         --------------------------------------------------------------
C         Print convergence data.
C         --------------------------------------------------------------
          WRITE(6,*)
          WRITE(6,'(A)')
     &      'SURFACE-REALIZATION CONVERGENCE CHECK'
          WRITE(6,'(A,I8)')
     &      'Surface realizations = ',ISRF
C
          IF (NCONVCHK .EQ. 1) THEN
            WRITE(6,'(A)')
     &       'First checkpoint stored; no comparison yet.'
          ELSE
            WRITE(6,'(A,1PE16.8)')
     &       'Reflection-matrix relative L2 change = ',CONV_RMAT
            WRITE(6,'(A,1PE16.8)')
     &       'Required tolerance RTOL_SRF          = ',RTOL_SRF
          ENDIF
C
          NSRF_LASTCHK = ISRF
C         --------------------------------------------------------------
C         Test convergence.
C         --------------------------------------------------------------
          ENSEMBLE_CONVERGED = NCONVCHK .GT. 1 .AND.
     &                         CONV_RMAT .LE. RTOL_SRF
C
          IF (ENSEMBLE_CONVERGED) THEN
            WRITE(6,'(A)')
     &       'Surface-realization ensemble has converged.'
            WRITE(6,'(A,I8)')
     &       'Stopping after surface realizations = ',ISRF
            WRITE(6,*)
            EXIT
          ELSE IF (NCONVCHK .GT. 1) THEN
            WRITE(6,'(A)')
     &       'Surface-realization ensemble not yet converged.'
            WRITE(6,*)
          ENDIF
        ENDIF
      ENDDO
C     ------------------------------------------------------------------
C     End surface-realization loop.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     & 'Requested surface realizations = ',NSRF
      WRITE(6,'(A,I8)')
     & 'Surface realizations used      = ',NSRF_USED
C
      IF (ENSEMBLE_CONVERGED) THEN
        WRITE(6,'(A)')
     &   'Final status: surface ensemble converged.'
        WRITE(6,'(A,1PE16.8)')
     &   'Final relative L2 change = ',CONV_RMAT
      ELSE
        WRITE(6,'(A)')
     &   'Final status: maximum number of realizations reached.'
        IF (NCONVCHK .GT. 1) THEN
          WRITE(6,'(A,1PE16.8)')
     &     'Final relative L2 change = ',CONV_RMAT
          WRITE(6,'(A,1PE16.8)')
     &     'Required tolerance       = ',RTOL_SRF
        ELSE
          WRITE(6,'(A)')
     &     'No two convergence checkpoints were available.'
        ENDIF
      ENDIF
      WRITE(6,*)
C     ------------------------------------------------------------------
C     Construct final radiative-transfer reflection matrix.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP& PRIVATE(IDOI,IDOS,I,J)
C$OMP& COLLAPSE(2)
C$OMP& SCHEDULE(STATIC)
      DO IDOI = 1, NDO2
        DO IDOS = 1, NDO2
          DO J = 1, 4
            DO I = 1, 4
              RMAT(I,J,IDOS,IDOI) = CR_DO(IDOS,IDOI)
     &      * MSUM(I,J,IDOS,IDOI)/DBLE(NSRF_USED)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Deallocate.
C     ------------------------------------------------------------------
      DEALLOCATE( X, Y )
      DEALLOCATE( H, NX, NY, NZ )
      DEALLOCATE( MSUM )
      DEALLOCATE( RMAT_OLD )
      DEALLOCATE( COS_INC, COS_SCAT )
      DEALLOCATE( FAC_SCAT, CR_DO )
      RETURN
      END
C     ******************************************************************
C
C
C                        Monte-Carlo GO
C
C
C     ******************************************************************
      SUBROUTINE ROUGH_SURFACE_GO_MONTE_CARLO_OPENMP
     I         ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I           LXY, NXY, NSRF, NSRFSTP, RTOL_SRF,
     I           NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O           RMAT )
C     ------------------------------------------------------------------
C     Compute the radiative-transfer reflection matrix of a Gaussian
C     rough surface using the geometrical-optics approximation and
C     Monte-Carlo averaging over statistically independent surface
C     realizations.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER    NXY, NSRF, NSRFSTP, NDO
C
      REAL*8     WAVELENGTH, SIGMAH, CORRL, LXY
      REAL*8     RTOL_SRF
      COMPLEX*16 MREF
C
      REAL*8     THETAUP(NDO/2)
      REAL*8     PHIUP(NDO/2)
      REAL*8     THETADOWN(NDO/2)
      REAL*8     PHIDOWN(NDO/2)
C
      REAL*8     RMAT(4,4,NDO/2,NDO/2)
C
C     --- local integer variables ---
      INTEGER    NDO2
      INTEGER    ISRF, NSRF_USED
      INTEGER    IDOI, IDOS
      INTEGER    I, J
      INTEGER    INFO
      INTEGER    ISEED
      INTEGER    ERRORFLAG
C
C     --- convergence variables ---
      INTEGER    NCONVCHK, NSRF_LASTCHK
      REAL*8     NUMCONV, DENCONV
      REAL*8     CONV_RMAT
      REAL*8     CURAVG, OLDAVG
      LOGICAL    ENSEMBLE_CONVERGED
C
C     --- physical variables ---
      REAL*8     PI, K1
      REAL*8     DELTAA
      REAL*8     THETA_INC, PHI_INC
C
      COMPLEX*16 CI
      COMPLEX*16 FAC
C
C     --- precomputed angular quantities ---
      REAL*8, ALLOCATABLE     :: COS_INC(:)
      REAL*8, ALLOCATABLE     :: COS_SCAT(:)
      REAL*8, ALLOCATABLE     :: CR_DO(:,:)
      COMPLEX*16, ALLOCATABLE :: FAC_SCAT(:)
C
C     --- rough-surface arrays ---
      REAL*8, ALLOCATABLE :: X(:), Y(:)
      REAL*8, ALLOCATABLE :: H(:,:)
      REAL*8, ALLOCATABLE :: NX(:,:), NY(:,:), NZ(:,:)
C
C     --- Monte-Carlo accumulator ---
      REAL*8, ALLOCATABLE :: MSUM(:,:,:,:)
C
C     --- reflection matrix at previous convergence checkpoint ---
      REAL*8, ALLOCATABLE :: RMAT_OLD(:,:,:,:)
C
C     --- thread-private work arrays ---
      COMPLEX*16 R21OBS_GO(2,2,NDO/2)
      COMPLEX*16 ASR(2,2)
      REAL*8     MMAT(4,4)
C
      PARAMETER ( CI = (0.0D0,1.0D0) )
C     ------------------------------------------------------------------
C     Numerical constants.
C     ------------------------------------------------------------------
      PI     = DACOS(-1.0D0)
      K1     = 2.0D0*PI/WAVELENGTH
      DELTAA = LXY*LXY
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (NDO .LE. 0)
     &   STOP 'ROUGH_SURFACE_GO: NDO must be positive'
      IF (MOD(NDO,2) .NE. 0)
     &   STOP 'ROUGH_SURFACE_GO: NDO must be even'
      IF (NXY .LE. 0 .OR. MOD(NXY,2) .NE. 0)
     &   STOP 'ROUGH_SURFACE_GO: invalid NXY'
      IF (NSRF .LE. 0)
     &   STOP 'ROUGH_SURFACE_GO: NSRF must be positive'
      IF (NSRFSTP .LE. 0)
     &   STOP 'ROUGH_SURFACE_GO: NSRFSTP must be positive'
      IF (RTOL_SRF .LE. 0.0D0)
     &   STOP 'ROUGH_SURFACE_GO: invalid RTOL_SRF'
      IF (WAVELENGTH .LE. 0.0D0)
     &   STOP 'ROUGH_SURFACE_GO: invalid wavelength'
      IF (LXY .LE. 0.0D0)
     &   STOP 'ROUGH_SURFACE_GO: invalid surface area'
C
      NDO2 = NDO/2
C     ------------------------------------------------------------------
C     Allocate rough-surface arrays.
C     ------------------------------------------------------------------
      ALLOCATE( X(-NXY/2:NXY/2-1) )
      ALLOCATE( Y(-NXY/2:NXY/2-1) )
C
      ALLOCATE( H(-NXY/2:NXY/2-1,
     &            -NXY/2:NXY/2-1) )
C
      ALLOCATE( NX(-NXY/2:NXY/2-1,
     &             -NXY/2:NXY/2-1) )
      ALLOCATE( NY(-NXY/2:NXY/2-1,
     &             -NXY/2:NXY/2-1) )
      ALLOCATE( NZ(-NXY/2:NXY/2-1,
     &             -NXY/2:NXY/2-1) )
C
      ALLOCATE( MSUM(4,4,NDO2,NDO2) )
      ALLOCATE( RMAT_OLD(4,4,NDO2,NDO2) )
C     ------------------------------------------------------------------
C     Allocate angular quantities.
C     ------------------------------------------------------------------
      ALLOCATE( COS_INC(NDO2) )
      ALLOCATE( COS_SCAT(NDO2) )
      ALLOCATE( FAC_SCAT(NDO2) )
      ALLOCATE( CR_DO(NDO2,NDO2) )
C     ------------------------------------------------------------------
C     Initialize accumulators.
C     ------------------------------------------------------------------
      MSUM     = 0.0D0
      RMAT     = 0.0D0
      RMAT_OLD = 0.0D0
C     ------------------------------------------------------------------
C     Precompute angular quantities.
C     ------------------------------------------------------------------
      DO IDOI = 1, NDO2
        COS_INC(IDOI) = DCOS(THETAUP(IDOI))
        IF (COS_INC(IDOI) .LE. 0.0D0) THEN
          WRITE(6,'(A,I6,A,1PE15.7)')
     &    'Invalid incident direction IDOI = ',IDOI,
     &    ', COS(THETA_INC) = ',COS_INC(IDOI)
          STOP 'ROUGH_SURFACE_GO: invalid incident direction'
        ENDIF
      ENDDO
C
      DO IDOS = 1, NDO2
        COS_SCAT(IDOS) = DCOS(THETADOWN(IDOS))
        IF (COS_SCAT(IDOS) .GE. 0.0D0) THEN
          WRITE(6,'(A,I6,A,1PE15.7)')
     &    'Invalid scattering direction IDOS = ',IDOS,
     &    ', COS(THETA_SCAT) = ',COS_SCAT(IDOS)
          STOP 'ROUGH_SURFACE_GO: invalid scattering direction'
        ENDIF
C
C       Far-field factor:
C
        FAC_SCAT(IDOS) = -2.0D0*PI*CI*K1*DABS(COS_SCAT(IDOS))
      ENDDO
C
C     Radiative-transfer normalization.
C
      DO IDOI = 1, NDO2
        DO IDOS = 1, NDO2
          CR_DO(IDOS,IDOI) = PI/(DELTAA*DABS(COS_SCAT(IDOS))
     &                     * COS_INC(IDOI))
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Initial random-number seed.
C     ------------------------------------------------------------------
      ISEED = 13579
C     ------------------------------------------------------------------
C     Initialize surface-realization convergence test.
C     ------------------------------------------------------------------
      NSRF_USED          = 0
      NSRF_LASTCHK       = 0
      NCONVCHK           = 0
      CONV_RMAT          = 1.0D100
      ENSEMBLE_CONVERGED = .FALSE.
C
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     &   'Surface convergence step NSRFSTP = ',NSRFSTP
      WRITE(6,'(A,1PE16.8)')
     &   'Surface convergence RTOL_SRF     = ',RTOL_SRF
      WRITE(6,*)
C     ------------------------------------------------------------------
C     Loop over surface realizations.
C     ------------------------------------------------------------------
      DO ISRF = 1, NSRF
C
C       Print only the first realization and convergence checkpoints.
C
        IF (ISRF .EQ. 1 .OR.
     &      MOD(ISRF,NSRFSTP) .EQ. 0) THEN
          WRITE(6,'(A,I8,A,I8)')
     &      'SURFACE REALIZATION ',ISRF,' OF ',NSRF
        ENDIF
C       ----------------------------------------------------------------
C       Generate Gaussian rough surface.
C       ----------------------------------------------------------------
        CALL GENERATE_GAUSSIAN_SURFACE
     I     ( NXY, LXY, SIGMAH, CORRL, ISEED,
     O       X, Y, H, NX, NY, NZ )
C
        ERRORFLAG = 0
C       ----------------------------------------------------------------
C              Parallel loop over incident directions.
C       ----------------------------------------------------------------
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP& PRIVATE(IDOI,IDOS,I,J,INFO,
C$OMP&         THETA_INC,PHI_INC,
C$OMP&         FAC,R21OBS_GO,ASR,MMAT)
C$OMP& SCHEDULE(STATIC)
        DO IDOI = 1, NDO2
          THETA_INC = THETAUP(IDOI)
          PHI_INC   = PHIUP(IDOI)
C         --------------------------------------------------------------
C         Compute the geometrical-optics reflection operator for all
C         downward scattering directions.
C         --------------------------------------------------------------
          CALL GEOMETRICAL_OPTICS_REFLECTION_OPERATOR_MC1
     I       ( NXY, X, Y, H,
     I         WAVELENGTH, MREF,
     I         THETA_INC, PHI_INC,
     I         NDO2, THETADOWN, PHIDOWN,
     O         R21OBS_GO, INFO )
C
          IF (INFO .NE. 0) THEN
C$OMP CRITICAL(GO_ERROR)
            WRITE(6,'(A,I6,A,I6)')
     &      'GEOMETRICAL_OPTICS_REFLECTION_OPERATOR failed, IDOI = ',
     &      IDOI, ', INFO = ',INFO
            ERRORFLAG = 1
C$OMP END CRITICAL(GO_ERROR)
          ELSE
C           ------------------------------------------------------------
C           Loop over scattering directions.
C           ------------------------------------------------------------
            DO IDOS = 1, NDO2
              FAC = FAC_SCAT(IDOS)
C             ----------------------------------------------------------
C             Far-field scattering reflection dyadic.
C             ----------------------------------------------------------
              DO J = 1, 2
                DO I = 1, 2
                  ASR(I,J) = FAC*R21OBS_GO(I,J,IDOS)
                ENDDO
              ENDDO
C             ----------------------------------------------------------
C             Mueller matrix.
C             ----------------------------------------------------------
              CALL AMPLITUDE_TO_MUELLER
     I           ( ASR,
     O             MMAT )
C             ----------------------------------------------------------
C                       Monte-Carlo accumulation.
C             ----------------------------------------------------------
              DO J = 1, 4
                DO I = 1, 4
                  MSUM(I,J,IDOS,IDOI) = MSUM(I,J,IDOS,IDOI)
     &                                + MMAT(I,J)
                ENDDO
              ENDDO
            ENDDO
          ENDIF
        ENDDO
C$OMP END PARALLEL DO
C
        IF (ERRORFLAG .NE. 0)
     &    STOP 'ROUGH_SURFACE_GO: OpenMP calculation failed'
C
        NSRF_USED = ISRF
C       ----------------------------------------------------------------
C       Convergence over surface realizations.
C       ----------------------------------------------------------------
        IF (MOD(ISRF,NSRFSTP) .EQ. 0 .AND.
     &      ISRF .GT. NSRF_LASTCHK) THEN
          NCONVCHK = NCONVCHK+1
          NUMCONV  = 0.0D0
          DENCONV  = 0.0D0
C
C         CR_DO has already been computed for all angular pairs.
C
          DO IDOI = 1, NDO2
            DO IDOS = 1, NDO2
              DO J = 1, 4
                DO I = 1, 4
                  CURAVG = CR_DO(IDOS,IDOI) * MSUM(I,J,IDOS,IDOI)
     &                   / DBLE(ISRF)
C
                  IF (NCONVCHK .GT. 1) THEN
                    OLDAVG = RMAT_OLD(I,J,IDOS,IDOI)
                    NUMCONV = NUMCONV+(CURAVG-OLDAVG)**2
                    DENCONV = DENCONV+CURAVG*CURAVG
                  ENDIF
                  RMAT_OLD(I,J,IDOS,IDOI) = CURAVG
                ENDDO
              ENDDO
            ENDDO
          ENDDO
C         --------------------------------------------------------------
C         Relative L2 change of the complete reflection matrix.
C         --------------------------------------------------------------
          IF (NCONVCHK .GT. 1) THEN
            IF (DENCONV .GT. 0.0D0) THEN
              CONV_RMAT = DSQRT(NUMCONV/DENCONV)
            ELSE
              CONV_RMAT = DSQRT(NUMCONV)
            ENDIF
          ELSE
            CONV_RMAT = 1.0D100
          ENDIF
C         --------------------------------------------------------------
C         Print convergence data.
C         --------------------------------------------------------------
          WRITE(6,*)
          WRITE(6,'(A)')
     &      'SURFACE-REALIZATION CONVERGENCE CHECK'
          WRITE(6,'(A,I8)')
     &      'Surface realizations = ',ISRF
          IF (NCONVCHK .EQ. 1) THEN
            WRITE(6,'(A)')
     &       'First checkpoint stored; no comparison yet.'
          ELSE
            WRITE(6,'(A,1PE16.8)')
     &       'Reflection-matrix relative L2 change = ',CONV_RMAT
            WRITE(6,'(A,1PE16.8)')
     &       'Required tolerance RTOL_SRF          = ',RTOL_SRF
          ENDIF
C
          NSRF_LASTCHK = ISRF
C         --------------------------------------------------------------
C         Test convergence.
C         --------------------------------------------------------------
          ENSEMBLE_CONVERGED = NCONVCHK .GT. 1 .AND.
     &                         CONV_RMAT .LE. RTOL_SRF
          IF (ENSEMBLE_CONVERGED) THEN
            WRITE(6,'(A)')
     &       'Surface-realization ensemble has converged.'
            WRITE(6,'(A,I8)')
     &       'Stopping after surface realizations = ',ISRF
            WRITE(6,*)
            EXIT
          ELSE IF (NCONVCHK .GT. 1) THEN
            WRITE(6,'(A)')
     &       'Surface-realization ensemble not yet converged.'
            WRITE(6,*)
          ENDIF
        ENDIF
      ENDDO
C     ------------------------------------------------------------------
C     End surface-realization loop.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A,I8)')
     & 'Requested surface realizations = ',NSRF
      WRITE(6,'(A,I8)')
     & 'Surface realizations used      = ',NSRF_USED
C
      IF (ENSEMBLE_CONVERGED) THEN
        WRITE(6,'(A)')
     &   'Final status: surface ensemble converged.'
        WRITE(6,'(A,1PE16.8)')
     &   'Final relative L2 change = ',CONV_RMAT
      ELSE
        WRITE(6,'(A)')
     &   'Final status: maximum number of realizations reached.'
        IF (NCONVCHK .GT. 1) THEN
          WRITE(6,'(A,1PE16.8)')
     &     'Final relative L2 change = ',CONV_RMAT
          WRITE(6,'(A,1PE16.8)')
     &     'Required tolerance       = ',RTOL_SRF
        ELSE
          WRITE(6,'(A)')
     &     'No two convergence checkpoints were available.'
        ENDIF
      ENDIF
      WRITE(6,*)
C     ------------------------------------------------------------------
C     Construct radiative-transfer reflection matrix.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP& PRIVATE(IDOI,IDOS,I,J)
C$OMP& COLLAPSE(2)
C$OMP& SCHEDULE(STATIC)
      DO IDOI = 1, NDO2
        DO IDOS = 1, NDO2
          DO J = 1, 4
            DO I = 1, 4
              RMAT(I,J,IDOS,IDOI) = CR_DO(IDOS,IDOI)*MSUM(I,J,IDOS,IDOI)
     &                            / DBLE(NSRF_USED)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Deallocate.
C     ------------------------------------------------------------------
      DEALLOCATE( X, Y )
      DEALLOCATE( H, NX, NY, NZ )
      DEALLOCATE( MSUM )
      DEALLOCATE( RMAT_OLD )
C
      DEALLOCATE( COS_INC, COS_SCAT )
      DEALLOCATE( FAC_SCAT, CR_DO )
      RETURN
      END
C     ******************************************************************
C
C
C                    Finite-square Gaussian GO.
C
C     ******************************************************************
      SUBROUTINE ROUGH_SURFACE_GO_GAUSSIAN_OPENMP
     I         ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I           LXY, NXY,
     I           NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O           RMAT )
C     ------------------------------------------------------------------
C     Compute deterministically the radiative-transfer reflection
C     matrix of a Gaussian rough surface in the geometrical-optics
C     approximation, using the finite-square Gaussian benchmark.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER    NXY, NDO
C
      REAL*8     WAVELENGTH, SIGMAH, CORRL, LXY
      COMPLEX*16 MREF
C
      REAL*8     THETAUP(NDO/2), PHIUP(NDO/2)
      REAL*8     THETADOWN(NDO/2), PHIDOWN(NDO/2)
C
      REAL*8     RMAT(4,4,NDO/2,NDO/2)
C
C     --- local integer variables ---
      INTEGER    NDO2
      INTEGER    IDOI, IDOS
      INTEGER    I, J
C
C     --- error variables ---
      INTEGER    IERR
      INTEGER    IERR_IDOI
      INTEGER    IERR_IDOS
      INTEGER    IERR_CODE
C
C     --- constants and geometry ---
      REAL*8     PI, TOL, TOLANTI
      REAL*8     K1, DELTAA
C
      REAL*8     THETA_INC, PHI_INC
      REAL*8     THETA_SCAT, PHI_SCAT
      REAL*8     COSTHETA_INC
      REAL*8     COSTHETA_SCAT
C
      REAL*8     SHAT(3)
      REAL*8     EPHI_S(3), ETHETA_S(3)
      REAL*8     KHAT_R(3)
      REAL*8     EPHI_R(3), ETHETA_R(3)
C
      REAL*8     DVEC(3)
      REAL*8     N0(3)
      REAL*8     CROSS_SK(3)
C
      REAL*8     DNORM
      REAL*8     CROSS2
      REAL*8     DOT_SK
      REAL*8     DZ
      REAL*8     COS_LOCAL
      REAL*8     CGO
C
      REAL*8     TX, TY, TZ
      REAL*8     I2FINITE
      REAL*8     FFINITE
C
C     --- polarization quantities ---
      REAL*8     PSPHI_K
      REAL*8     PSTHETA_K
      REAL*8     PRPHI_S
      REAL*8     PRTHETA_S
C
      COMPLEX*16 ROOT_FRESNEL
      COMPLEX*16 RPERP, RPAR
      COMPLEX*16 RBAR(2,2)
C
      REAL*8     MMAT(4,4)
C
      PARAMETER ( PI = 3.1415926535897932384626433832795D0 )
      PARAMETER ( TOL     = 1.0D-12 )
      PARAMETER ( TOLANTI = 1.0D-10 )
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (NDO .LE. 0)
     &    STOP 'ROUGH_SURFACE_GO_FSQ_OMP: NDO must be positive'
      IF (MOD(NDO,2) .NE. 0)
     &    STOP 'ROUGH_SURFACE_GO_FSQ_OMP: NDO must be even'
      IF (NXY .LE. 0)
     &    STOP 'ROUGH_SURFACE_GO_FSQ_OMP: NXY must be positive'
      IF (WAVELENGTH .LE. 0.0D0)
     &    STOP 'ROUGH_SURFACE_GO_FSQ_OMP: invalid wavelength'
      IF (SIGMAH .LE. 0.0D0)
     &    STOP 'ROUGH_SURFACE_GO_FSQ_OMP: SIGMAH must be positive'
      IF (CORRL .LE. 0.0D0)
     &    STOP 'ROUGH_SURFACE_GO_FSQ_OMP: CORRL must be positive'
      IF (LXY .LE. 0.0D0)
     &    STOP 'ROUGH_SURFACE_GO_FSQ_OMP: LXY must be positive'
C
      NDO2   = NDO/2
      K1     = 2.0D0*PI/WAVELENGTH
      DELTAA = LXY*LXY
C     ------------------------------------------------------------------
C     Initialize reflection matrix.
C     ------------------------------------------------------------------
      RMAT = 0.0D0
C     ------------------------------------------------------------------
C     Initialize error status.
C     IERR_CODE:
C
C       1 : invalid incident direction
C       2 : invalid reflected direction
C       3 : degenerate incident/reflected directions
C       4 : singular geometrical-optics configuration
C       5 : invalid local incidence angle
C       6 : TZ numerically zero
C     ------------------------------------------------------------------
      IERR      = 0
      IERR_CODE = 0
      IERR_IDOI = 0
      IERR_IDOS = 0
C     ------------------------------------------------------------------
C     OpenMP parallel loop.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP& PRIVATE(IDOI,IDOS,I,J)
C$OMP& PRIVATE(THETA_INC,PHI_INC,COSTHETA_INC)
C$OMP& PRIVATE(THETA_SCAT,PHI_SCAT,COSTHETA_SCAT)
C$OMP& PRIVATE(SHAT,EPHI_S,ETHETA_S)
C$OMP& PRIVATE(KHAT_R,EPHI_R,ETHETA_R)
C$OMP& PRIVATE(DVEC,N0,CROSS_SK)
C$OMP& PRIVATE(DNORM,CROSS2,DOT_SK,DZ,COS_LOCAL,CGO)
C$OMP& PRIVATE(TX,TY,TZ,I2FINITE,FFINITE)
C$OMP& PRIVATE(PSPHI_K,PSTHETA_K,PRPHI_S,PRTHETA_S)
C$OMP& PRIVATE(ROOT_FRESNEL,RPERP,RPAR,RBAR,MMAT)
C$OMP& SCHEDULE(DYNAMIC)
C     ------------------------------------------------------------------
C     Incident directions.
C     ------------------------------------------------------------------
      DO IDOI = 1, NDO2
        THETA_INC = THETAUP(IDOI)
        PHI_INC   = PHIUP(IDOI)
        COSTHETA_INC = DCOS(THETA_INC)
C       ---------------------------------------------------------------
C       Check incident direction.
C       ---------------------------------------------------------------
        IF (COSTHETA_INC .LE. TOL) THEN
C$OMP CRITICAL (GO_GAUSS_ERROR)
          IF (IERR .EQ. 0) THEN
            IERR      = 1
            IERR_CODE = 1
            IERR_IDOI = IDOI
            IERR_IDOS = 0
          ENDIF
C$OMP END CRITICAL (GO_GAUSS_ERROR)
          CYCLE
        ENDIF
        CALL DIRECTION_POLARIZATION_BASIS
     I     ( THETA_INC, PHI_INC,
     O       SHAT, EPHI_S, ETHETA_S )
C       ----------------------------------------------------------------
C       Reflected directions.
C       ----------------------------------------------------------------
        DO IDOS = 1, NDO2
          THETA_SCAT = THETADOWN(IDOS)
          PHI_SCAT   = PHIDOWN(IDOS)
          COSTHETA_SCAT = DCOS(THETA_SCAT)
C         --------------------------------------------------------------
C         Check reflected direction.
C         --------------------------------------------------------------
          IF (-COSTHETA_SCAT .LE. TOL) THEN
C$OMP CRITICAL (GO_GAUSS_ERROR)
            IF (IERR .EQ. 0) THEN
              IERR      = 1
              IERR_CODE = 2
              IERR_IDOI = IDOI
              IERR_IDOS = IDOS
            ENDIF
C$OMP END CRITICAL (GO_GAUSS_ERROR)
            CYCLE
          ENDIF
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETA_SCAT, PHI_SCAT,
     O         KHAT_R, EPHI_R, ETHETA_R )
C         --------------------------------------------------------------
C         Difference of directions.
C         --------------------------------------------------------------
          DVEC(1) = KHAT_R(1)-SHAT(1)
          DVEC(2) = KHAT_R(2)-SHAT(2)
          DVEC(3) = KHAT_R(3)-SHAT(3)
          DNORM = DSQRT(DVEC(1)**2+DVEC(2)**2+DVEC(3)**2)
          IF (DNORM .LE. TOL) THEN
C$OMP CRITICAL (GO_GAUSS_ERROR)
            IF (IERR .EQ. 0) THEN
              IERR      = 1
              IERR_CODE = 3
              IERR_IDOI = IDOI
              IERR_IDOS = IDOS
            ENDIF
C$OMP END CRITICAL (GO_GAUSS_ERROR)
            CYCLE
          ENDIF
C         --------------------------------------------------------------
C         SHAT x KHAT_R.
C         --------------------------------------------------------------
          CROSS_SK(1) = SHAT(2)*KHAT_R(3)-SHAT(3)*KHAT_R(2)
          CROSS_SK(2) = SHAT(3)*KHAT_R(1)-SHAT(1)*KHAT_R(3)
          CROSS_SK(3) = SHAT(1)*KHAT_R(2)-SHAT(2)*KHAT_R(1)
C
          CROSS2 = CROSS_SK(1)**2 + CROSS_SK(2)**2 + CROSS_SK(3)**2
          DOT_SK = SHAT(1)*KHAT_R(1) + SHAT(2)*KHAT_R(2)
     &           + SHAT(3)*KHAT_R(3)
C
          DZ = DABS(DVEC(3))
C         --------------------------------------------------------------
C         Exact antiparallel direction.
C         --------------------------------------------------------------
          IF (CROSS2 .LE. TOL .AND.
     &        DOT_SK .LT. -1.0D0+TOLANTI) THEN
            CYCLE
          ENDIF
C         --------------------------------------------------------------
C         Any other singular geometry.
C         --------------------------------------------------------------
          IF (CROSS2 .LE. TOL .OR. DZ .LE. TOL) THEN
C$OMP CRITICAL (GO_GAUSS_ERROR)
            IF (IERR .EQ. 0) THEN
              IERR      = 1
              IERR_CODE = 4
              IERR_IDOI = IDOI
              IERR_IDOS = IDOS
            ENDIF
C$OMP END CRITICAL (GO_GAUSS_ERROR)
            CYCLE
          ENDIF
C         --------------------------------------------------------------
C         Stationary normal.
C         --------------------------------------------------------------
          N0(1) = DVEC(1)/DNORM
          N0(2) = DVEC(2)/DNORM
          N0(3) = DVEC(3)/DNORM
C
          COS_LOCAL =-(N0(1)*SHAT(1)+N0(2)*SHAT(2)+N0(3)*SHAT(3))
          IF (COS_LOCAL .LE. TOL .OR.
     &        COS_LOCAL .GT. 1.0D0+1.0D-10) THEN
C$OMP CRITICAL (GO_GAUSS_ERROR)
            IF (IERR .EQ. 0) THEN
              IERR      = 1
              IERR_CODE = 5
              IERR_IDOI = IDOI
              IERR_IDOS = IDOS
            ENDIF
C$OMP END CRITICAL (GO_GAUSS_ERROR)
            CYCLE
          ENDIF
C         --------------------------------------------------------------
C         Geometrical-optics factor CGO.
C         --------------------------------------------------------------
          CGO = DNORM*DNORM/(CROSS2*DZ)
C         --------------------------------------------------------------
C         Fresnel coefficients.
C         --------------------------------------------------------------
          ROOT_FRESNEL = CDSQRT(MREF*MREF-DCMPLX(1.0D0,0.0D0)
     &                 + DCMPLX(COS_LOCAL*COS_LOCAL,0.0D0))
          IF (DIMAG(ROOT_FRESNEL) .LT. 0.0D0)
     &        ROOT_FRESNEL = -ROOT_FRESNEL
          IF (DABS(DIMAG(ROOT_FRESNEL)) .LE. TOL .AND.
     &        DREAL(ROOT_FRESNEL) .LT. 0.0D0)
     &        ROOT_FRESNEL = -ROOT_FRESNEL
          RPERP = (DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &          / (DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
          RPAR = (MREF*MREF*DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &         / (MREF*MREF*DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
C         --------------------------------------------------------------
C         Polarization products.
C         --------------------------------------------------------------
          PSPHI_K = EPHI_S(1)*KHAT_R(1) + EPHI_S(2)*KHAT_R(2)
     &            + EPHI_S(3)*KHAT_R(3)
          PSTHETA_K = ETHETA_S(1)*KHAT_R(1) + ETHETA_S(2)*KHAT_R(2)
     &              + ETHETA_S(3)*KHAT_R(3)
          PRPHI_S = EPHI_R(1)*SHAT(1) + EPHI_R(2)*SHAT(2)
     &            + EPHI_R(3)*SHAT(3)
          PRTHETA_S = ETHETA_R(1)*SHAT(1) + ETHETA_R(2)*SHAT(2)
     &              + ETHETA_R(3)*SHAT(3)
C         --------------------------------------------------------------
C         Polarization matrix.
C         --------------------------------------------------------------
          RBAR(1,1) = RPAR *PSPHI_K  *PRPHI_S
     &              + RPERP*PSTHETA_K*PRTHETA_S
          RBAR(1,2) = RPAR *PSTHETA_K*PRPHI_S
     &              - RPERP*PSPHI_K  *PRTHETA_S
          RBAR(2,1) = RPAR *PSPHI_K  *PRTHETA_S
     &              - RPERP*PSTHETA_K*PRPHI_S
          RBAR(2,2) = RPAR *PSTHETA_K*PRTHETA_S
     &              + RPERP*PSPHI_K  *PRPHI_S
C         --------------------------------------------------------------
C         Mueller matrix.
C         --------------------------------------------------------------
          CALL AMPLITUDE_TO_MUELLER
     I       ( RBAR,
     O         MMAT )
C         --------------------------------------------------------------
C         T = K1*(SHAT-KHAT_R).
C         --------------------------------------------------------------
          TX = K1*(SHAT(1)-KHAT_R(1))
          TY = K1*(SHAT(2)-KHAT_R(2))
          TZ = K1*(SHAT(3)-KHAT_R(3))
C
          IF (DABS(TZ) .LE. TOL) THEN
C$OMP CRITICAL (GO_GAUSS_ERROR)
            IF (IERR .EQ. 0) THEN
              IERR      = 1
              IERR_CODE = 6
              IERR_IDOI = IDOI
              IERR_IDOS = IDOS
            ENDIF
C$OMP END CRITICAL (GO_GAUSS_ERROR)
            CYCLE
          ENDIF
C         --------------------------------------------------------------
C         Deterministic finite-square Gaussian benchmark.
C         --------------------------------------------------------------
          CALL FINITE_SQUARE_GAUSSIAN_I2
     I       ( NXY, LXY, SIGMAH, CORRL, TX, TY, TZ,
     O         I2FINITE )
C         --------------------------------------------------------------
C         Finite-square reflection factor.
C         --------------------------------------------------------------
          FFINITE = K1*K1*CGO*CGO*I2FINITE /(16.0D0*PI*DELTAA
     &            * DABS(COSTHETA_SCAT)*COSTHETA_INC)
C         --------------------------------------------------------------
C         Reflection-matrix elements.
C         --------------------------------------------------------------
          DO J = 1, 4
            DO I = 1, 4
              RMAT(I,J,IDOS,IDOI) = FFINITE*MMAT(I,J)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C$OMP END PARALLEL DO
C
C     ------------------------------------------------------------------
C     Process errors outside OpenMP.
C     ------------------------------------------------------------------
      IF (IERR .NE. 0) THEN
        WRITE(6,*)
        WRITE(6,'(A)')
     &  'ERROR IN ROUGH_SURFACE_GO_GAUSSIAN_OPENMP'
        WRITE(6,'(A)')
     &  '------------------------------------------'
        WRITE(6,'(A,I8)')
     &  'Incident-direction index IDOI  = ',IERR_IDOI
        IF (IERR_IDOS .GT. 0) THEN
          WRITE(6,'(A,I8)')
     &    'Reflected-direction index IDOS = ',IERR_IDOS
        ENDIF
        IF (IERR_CODE .EQ. 1) THEN
          WRITE(6,'(A)')
     &    'Invalid incident direction.'
        ELSEIF (IERR_CODE .EQ. 2) THEN
          WRITE(6,'(A)')
     &    'Invalid reflected direction.'
        ELSEIF (IERR_CODE .EQ. 3) THEN
          WRITE(6,'(A)')
     &    'Degenerate incident/reflected directions.'
        ELSEIF (IERR_CODE .EQ. 4) THEN
          WRITE(6,'(A)')
     &    'Singular geometrical-optics configuration.'
        ELSEIF (IERR_CODE .EQ. 5) THEN
          WRITE(6,'(A)')
     &    'Invalid local incidence angle.'
        ELSEIF (IERR_CODE .EQ. 6) THEN
          WRITE(6,'(A)')
     &    'TZ is numerically zero.'
        ELSE
          WRITE(6,'(A)')
     &    'Unknown error.'
        ENDIF
        STOP
      ENDIF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE FINITE_SQUARE_GAUSSIAN_I2
     I         ( N, LXY, SIGMAH, CORRL, TX, TY, TZ,
     O           I2 )
C     ------------------------------------------------------------------
C     Evaluate the deterministic finite-square Gaussian benchmark
C                         < |I_R^h|^2 >
C     for a square rough surface of side LXY and Gaussian correlation
C          C(rho) = exp(-rho^2/CORRL^2).
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER    N
      REAL*8     LXY, SIGMAH, CORRL
      REAL*8     TX, TY, TZ
      REAL*8     I2
C
C     --- local variables ---
      INTEGER    P, Q
      REAL*8     DELTA
      REAL*8     U, V
      REAL*8     OVERLAP
      REAL*8     RHO2
      REAL*8     CORR
      REAL*8     PHASE
      REAL*8     EXPO
      REAL*8     TERM
      REAL*8     SUM
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (N .LE. 0)
     &    STOP 'FINITE_SQUARE_GAUSSIAN_I2: N must be positive'
      IF (LXY .LE. 0.0D0)
     &    STOP 'FINITE_SQUARE_GAUSSIAN_I2: invalid LXY'
      IF (SIGMAH .LT. 0.0D0)
     &    STOP 'FINITE_SQUARE_GAUSSIAN_I2: invalid SIGMAH'
      IF (CORRL .LE. 0.0D0)
     &    STOP 'FINITE_SQUARE_GAUSSIAN_I2: invalid CORRL'
C     ------------------------------------------------------------------
C     Deterministic sum.
C     ------------------------------------------------------------------
      DELTA = LXY/DBLE(N)
      SUM   = 0.0D0
      DO Q = -(N-1), N-1
        V = DBLE(Q)*DELTA
        DO P = -(N-1), N-1
          U = DBLE(P)*DELTA
          OVERLAP = (LXY-DABS(U))*(LXY-DABS(V))
          RHO2 = U*U+V*V
          CORR = DEXP(-RHO2/(CORRL*CORRL))
          PHASE = TX*U+TY*V
          EXPO = -TZ*TZ*SIGMAH*SIGMAH*(1.0D0-CORR)
          TERM = OVERLAP*DCOS(PHASE)*DEXP(EXPO)
          SUM = SUM+TERM
        ENDDO
      ENDDO
C
      I2 = SUM*DELTA*DELTA
C
C     Because I2 is a nonnegative second moment, a very small negative
C     value caused only by roundoff/cancellation is clipped to zero.
C
      IF (I2 .LT. 0.0D0 .AND. DABS(I2) .LE. 1.0D-12*LXY**4) I2 = 0.0D0
C
      RETURN
      END
C     ******************************************************************
C
C
C                       Analytical/statistical GO.
C
C
C     ******************************************************************
      SUBROUTINE ROUGH_SURFACE_GO_STATISTICAL
     I         ( WAVELENGTH, MREF, SIGMAH, CORRL,
     I           NDO, THETAUP, PHIUP, THETADOWN, PHIDOWN,
     O           RMAT )
C     ------------------------------------------------------------------
C     Compute analytically the radiative-transfer reflection matrix
C     of a statistically rough Gaussian surface in the
C     geometrical-optics approximation.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- module arguments ---
      INTEGER    NDO
C
      REAL*8     WAVELENGTH, SIGMAH, CORRL
      COMPLEX*16 MREF
C
      REAL*8     THETAUP(NDO/2)
      REAL*8     PHIUP(NDO/2)
      REAL*8     THETADOWN(NDO/2)
      REAL*8     PHIDOWN(NDO/2)
C
      REAL*8     RMAT(4,4,NDO/2,NDO/2)
C
C     --- local variables ---
      INTEGER    NDO2
      INTEGER    IDOI, IDOS
      INTEGER    I, J
C
      REAL*8     PI, TOL, TOLANTI
      REAL*8     K1, S2
C
      REAL*8     THETA_INC, PHI_INC
      REAL*8     THETA_SCAT, PHI_SCAT
      REAL*8     COSTHETA_INC
      REAL*8     COSTHETA_SCAT
C
      REAL*8     SHAT(3)
      REAL*8     EPHI_S(3), ETHETA_S(3)
      REAL*8     KHAT_R(3)
      REAL*8     EPHI_R(3), ETHETA_R(3)
C
      REAL*8     DVEC(3)
      REAL*8     N0(3)
      REAL*8     CROSS_SK(3)
C
      REAL*8     DNORM
      REAL*8     CROSS2
      REAL*8     DOT_SK
      REAL*8     DZ
      REAL*8     COS_LOCAL
      REAL*8     CR
C
      REAL*8     TX, TY, TZ
      REAL*8     EXPARG
      REAL*8     FSTAT
C
      REAL*8     PSPHI_K
      REAL*8     PSTHETA_K
      REAL*8     PRPHI_S
      REAL*8     PRTHETA_S
C
      COMPLEX*16 ROOT_FRESNEL
      COMPLEX*16 RPERP, RPAR
      COMPLEX*16 RBAR(2,2)
C
      REAL*8     MMAT(4,4)
C
      PARAMETER ( PI = 3.1415926535897932384626433832795D0 )
      PARAMETER ( TOL     = 1.0D-12 )
      PARAMETER ( TOLANTI = 1.0D-10 )
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (NDO .LE. 0)
     &    STOP 'ROUGH_SURFACE_GO_STAT: NDO must be positive'
      IF (MOD(NDO,2) .NE. 0)
     &    STOP 'ROUGH_SURFACE_GO_STAT: NDO must be even'
      IF (WAVELENGTH .LE. 0.0D0)
     &    STOP 'ROUGH_SURFACE_GO_STAT: invalid wavelength'
      IF (SIGMAH .LE. 0.0D0)
     &    STOP 'ROUGH_SURFACE_GO_STAT: SIGMAH must be positive'
      IF (CORRL .LE. 0.0D0)
     &    STOP 'ROUGH_SURFACE_GO_STAT: CORRL must be positive'
      NDO2 = NDO/2
C     ------------------------------------------------------------------
C     Constants and surface statistics.
C     ------------------------------------------------------------------
      K1 = 2.0D0*PI/WAVELENGTH
C
C     Variance of one surface-slope component.
C
      S2 = 2.0D0*SIGMAH*SIGMAH/(CORRL*CORRL)
C     ------------------------------------------------------------------
C     Initialize reflection matrix.
C     ------------------------------------------------------------------
      RMAT = 0.0D0
C     ------------------------------------------------------------------
C     Incident directions.
C     ------------------------------------------------------------------
      DO IDOI = 1, NDO2
        THETA_INC = THETAUP(IDOI)
        PHI_INC   = PHIUP(IDOI)
        COSTHETA_INC = DCOS(THETA_INC)
        IF (COSTHETA_INC .LE. TOL) THEN
          WRITE(6,'(A,I6)')
     &    'ROUGH_SURFACE_GO_STAT: invalid IDOI = ',IDOI
          STOP
        ENDIF
        CALL DIRECTION_POLARIZATION_BASIS
     I     ( THETA_INC, PHI_INC,
     O       SHAT, EPHI_S, ETHETA_S )
C       ----------------------------------------------------------------
C       Reflected directions.
C       ----------------------------------------------------------------
        DO IDOS = 1, NDO2
          THETA_SCAT = THETADOWN(IDOS)
          PHI_SCAT   = PHIDOWN(IDOS)
          COSTHETA_SCAT = DCOS(THETA_SCAT)
          IF (-COSTHETA_SCAT .LE. TOL) THEN
            WRITE(6,'(A,I6)')
     &      'ROUGH_SURFACE_GO_STAT: invalid IDOS = ',IDOS
            STOP
          ENDIF
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETA_SCAT, PHI_SCAT,
     O         KHAT_R, EPHI_R, ETHETA_R )
C         --------------------------------------------------------------
C         Difference of directions.
C         --------------------------------------------------------------
          DVEC(1) = KHAT_R(1)-SHAT(1)
          DVEC(2) = KHAT_R(2)-SHAT(2)
          DVEC(3) = KHAT_R(3)-SHAT(3)
          DNORM = DSQRT(DVEC(1)**2+DVEC(2)**2+DVEC(3)**2)
          IF (DNORM .LE. TOL) THEN
            WRITE(6,'(A,2I6)')
     &      'ROUGH_SURFACE_GO_STAT: degenerate directions = ',
     &      IDOS, IDOI
            STOP
          ENDIF
C         --------------------------------------------------------------
C         SHAT x KHAT_R.
C         --------------------------------------------------------------
          CROSS_SK(1) = SHAT(2)*KHAT_R(3)-SHAT(3)*KHAT_R(2)
          CROSS_SK(2) = SHAT(3)*KHAT_R(1)-SHAT(1)*KHAT_R(3)
          CROSS_SK(3) = SHAT(1)*KHAT_R(2)-SHAT(2)*KHAT_R(1)
C
          CROSS2 = CROSS_SK(1)**2+CROSS_SK(2)**2+CROSS_SK(3)**2
          DOT_SK = SHAT(1)*KHAT_R(1)+SHAT(2)*KHAT_R(2)+SHAT(3)*KHAT_R(3)
          DZ = DABS(DVEC(3))
C         --------------------------------------------------------------
C         Exact antiparallel incident/reflected pair:
C                  KHAT_R = -SHAT.
C         --------------------------------------------------------------
          IF (CROSS2 .LE. TOL .AND.
     &        DOT_SK .LT. -1.0D0+TOLANTI) THEN
            CYCLE
          ENDIF
C
C         --- any other singular geometry remains an error ---
          IF (CROSS2 .LE. TOL .OR. DZ .LE. TOL) THEN
            WRITE(6,'(A,2I6)')
     &      'ROUGH_SURFACE_GO_STAT: singular geometry = ',
     &      IDOS, IDOI
            STOP
          ENDIF
C         --------------------------------------------------------------
C         Stationary normal.
C         --------------------------------------------------------------
          N0(1) = DVEC(1)/DNORM
          N0(2) = DVEC(2)/DNORM
          N0(3) = DVEC(3)/DNORM
C
          COS_LOCAL = -(N0(1)*SHAT(1)+N0(2)*SHAT(2)+N0(3)*SHAT(3))
          IF (COS_LOCAL .LE. TOL .OR.
     &        COS_LOCAL .GT. 1.0D0+1.0D-10) THEN
            WRITE(6,'(A,2I6)')
     &      'ROUGH_SURFACE_GO_STAT: invalid local incidence = ',
     &      IDOS, IDOI
            STOP
          ENDIF
C         --------------------------------------------------------------
C         Geometrical-optics factor CR.
C         --------------------------------------------------------------
          CR = DNORM*DNORM/(CROSS2*DZ)
C         --------------------------------------------------------------
C         Fresnel coefficients.
C         --------------------------------------------------------------
          ROOT_FRESNEL = CDSQRT(MREF*MREF-DCMPLX(1.0D0,0.0D0)
     &                 + DCMPLX(COS_LOCAL*COS_LOCAL,0.0D0))
          IF (DIMAG(ROOT_FRESNEL) .LT. 0.0D0)
     &        ROOT_FRESNEL = -ROOT_FRESNEL
          IF (DABS(DIMAG(ROOT_FRESNEL)) .LE. TOL .AND.
     &        DREAL(ROOT_FRESNEL) .LT. 0.0D0)
     &        ROOT_FRESNEL = -ROOT_FRESNEL
          RPERP = (DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &          / (DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
          RPAR = (MREF*MREF*DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &         / (MREF*MREF*DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
C         --------------------------------------------------------------
C         Polarization products.
C         --------------------------------------------------------------
          PSPHI_K = EPHI_S(1)*KHAT_R(1) + EPHI_S(2)*KHAT_R(2)
     &            + EPHI_S(3)*KHAT_R(3)
          PSTHETA_K = ETHETA_S(1)*KHAT_R(1) + ETHETA_S(2)*KHAT_R(2)
     &              + ETHETA_S(3)*KHAT_R(3)
          PRPHI_S = EPHI_R(1)*SHAT(1) + EPHI_R(2)*SHAT(2)
     &            + EPHI_R(3)*SHAT(3)
          PRTHETA_S = ETHETA_R(1)*SHAT(1) + ETHETA_R(2)*SHAT(2)
     &              + ETHETA_R(3)*SHAT(3)
C         --------------------------------------------------------------
C         Polarization matrix.
C         --------------------------------------------------------------
          RBAR(1,1) = RPAR *PSPHI_K  *PRPHI_S
     &              + RPERP*PSTHETA_K*PRTHETA_S
          RBAR(1,2) = RPAR *PSTHETA_K*PRPHI_S
     &              - RPERP*PSPHI_K  *PRTHETA_S
          RBAR(2,1) = RPAR *PSPHI_K  *PRTHETA_S
     &              - RPERP*PSTHETA_K*PRPHI_S
          RBAR(2,2) = RPAR *PSTHETA_K*PRTHETA_S
     &              + RPERP*PSPHI_K  *PRPHI_S
C         --------------------------------------------------------------
C         Mueller matrix.
C         --------------------------------------------------------------
          CALL AMPLITUDE_TO_MUELLER
     I       ( RBAR,
     O         MMAT )
C         --------------------------------------------------------------
C         T = K1*(SHAT-KHAT_R).
C         --------------------------------------------------------------
          TX = K1*(SHAT(1)-KHAT_R(1))
          TY = K1*(SHAT(2)-KHAT_R(2))
          TZ = K1*(SHAT(3)-KHAT_R(3))
          IF (DABS(TZ) .LE. TOL) THEN
            WRITE(6,'(A,2I6)')
     &      'ROUGH_SURFACE_GO_STAT: TZ = 0 for directions = ',
     &      IDOS, IDOI
            STOP
          ENDIF
C         --------------------------------------------------------------
C         Statistical exponential factor.
C         --------------------------------------------------------------
          EXPARG = -(TX*TX+TY*TY)/(2.0D0*TZ*TZ*S2)
C         --------------------------------------------------------------
C         Common statistical GO factor.
C         --------------------------------------------------------------
          FSTAT = K1*K1*CR*CR/(8.0D0*DABS(COSTHETA_SCAT)
     &          * COSTHETA_INC*TZ*TZ*S2)*DEXP(EXPARG)
C         --------------------------------------------------------------
C         Reflection-matrix elements.
C         --------------------------------------------------------------
          DO J = 1, 4
            DO I = 1, 4
              RMAT(I,J,IDOS,IDOI) = FSTAT*MMAT(I,J)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
C     ******************************************************************
C
C
C                            Mueller matrix
C
C
C     ******************************************************************
      SUBROUTINE AMPLITUDE_TO_MUELLER
     I         ( A,
     O           M )
C     ------------------------------------------------------------------
C     Compute the 4 x 4 Mueller matrix corresponding to the complex
C     electromagnetic amplitude matrix
C
C                   | A11  A12 |
C              A =  |          |
C                   | A21  A22 |.
C
C     Polarization ordering:
C
C          1 : phi
C          2 : theta.
C
C     Thus
C
C          A11 = A_phi,phi
C          A12 = A_phi,theta
C          A21 = A_theta,phi
C          A22 = A_theta,theta.
C
C     Stokes ordering:
C
C          1 : I
C          2 : Q
C          3 : U
C          4 : V.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
      COMPLEX*16 A(2,2)
      REAL*8     M(4,4)
C
      COMPLEX*16 A11, A12, A21, A22
      COMPLEX*16 C1, C2
      REAL*8     A11SQ, A12SQ, A21SQ, A22SQ
C
      A11 = A(1,1)
      A12 = A(1,2)
      A21 = A(2,1)
      A22 = A(2,2)
C
      A11SQ = DBLE(A11*DCONJG(A11))
      A12SQ = DBLE(A12*DCONJG(A12))
      A21SQ = DBLE(A21*DCONJG(A21))
      A22SQ = DBLE(A22*DCONJG(A22))
C
C     --- first row ---
      M(1,1) = 0.5D0*( A11SQ + A12SQ + A21SQ + A22SQ )
C
      M(1,2) = 0.5D0*(-A11SQ + A12SQ - A21SQ + A22SQ )
C
      C1 = A11*DCONJG(A12) + A21*DCONJG(A22)
C
      M(1,3) = -DBLE(C1)
      M(1,4) =  DIMAG(C1)
C
C     --- second row ---
      M(2,1) = 0.5D0*(-A11SQ - A12SQ + A21SQ + A22SQ )
C
      M(2,2) = 0.5D0*( A11SQ - A12SQ - A21SQ + A22SQ )
C
      C1 = A11*DCONJG(A12) - A21*DCONJG(A22)
C
      M(2,3) =  DBLE(C1)
      M(2,4) = -DIMAG(C1)
C
C     --- third row ---
      C1 = A11*DCONJG(A21) + A12*DCONJG(A22)
      M(3,1) = -DBLE(C1)
C
      C1 = A11*DCONJG(A21) - A12*DCONJG(A22)
      M(3,2) = DBLE(C1)
C
      C1 = A11*DCONJG(A22) + A12*DCONJG(A21)
      M(3,3) = DBLE(C1)
C
      C2 = A11*DCONJG(A22) - A12*DCONJG(A21)
      M(3,4) = -DIMAG(C2)
C
C     --- fourth row ---
      C1 = A11*DCONJG(A21) + A12*DCONJG(A22)
      M(4,1) = -DIMAG(C1)
C
      C1 = A11*DCONJG(A21) - A12*DCONJG(A22)
      M(4,2) = DIMAG(C1)
C
      C1 = A11*DCONJG(A22) + A12*DCONJG(A21)
      M(4,3) = DIMAG(C1)
C
      C2 = A11*DCONJG(A22) - A12*DCONJG(A21)
      M(4,4) = DBLE(C2)
C
      RETURN
      END
C     *****************************************************************
C
C
C                          Shadowing
C
C
C     *****************************************************************
      SUBROUTINE APPLY_ROUGH_SURFACE_SHADOWING
     I         ( SIGMAH, CORRL, NDO2,
     I           THETAUP, THETADOWN,
     O           RMAT )
C     ------------------------------------------------------------------
C     Apply the bidirectional shadowing correction
C     to a rough-surface radiative-transfer reflection matrix.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- input arguments ---
      INTEGER    NDO2
      REAL*8     SIGMAH, CORRL
      REAL*8     THETAUP(NDO2), THETADOWN(NDO2)
C
C     --- input/output reflection matrix ---
      REAL*8     RMAT(4,4,NDO2,NDO2)
C
C     --- local variables ---
      INTEGER    IDOI, IDOS
      INTEGER    I, J
C
      REAL*8     S2, SLOPE
      REAL*8     MU_INC, MU_SCAT
      REAL*8     LAMBDA_INC, LAMBDA_SCAT
      REAL*8     SHADOW
C
      REAL*8     TOL
      PARAMETER ( TOL = 1.0D-12 )
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (NDO2 .LE. 0) THEN
        WRITE(6,'(A,I8)')
     &   'APPLY_ROUGH_SURFACE_SHADOWING: invalid NDO2 = ',
     &    NDO2
        STOP
      ENDIF
      IF (SIGMAH .LT. 0.0D0) THEN
        WRITE(6,'(A,1PE16.8)')
     &   'APPLY_ROUGH_SURFACE_SHADOWING: invalid SIGMAH = ',
     &    SIGMAH
        STOP
      ENDIF
      IF (CORRL .LE. 0.0D0) THEN
        WRITE(6,'(A,1PE16.8)')
     &   'APPLY_ROUGH_SURFACE_SHADOWING: invalid CORRL = ',
     &    CORRL
        STOP
      ENDIF
C     ------------------------------------------------------------------
C     A perfectly smooth surface has no geometrical shadowing.
C     ------------------------------------------------------------------
      IF (SIGMAH .LE. TOL) RETURN
C     ------------------------------------------------------------------
C     Variance of one slope component.
C     ------------------------------------------------------------------
      S2 = 2.0D0*SIGMAH*SIGMAH/(CORRL*CORRL)
      SLOPE = DSQRT(S2)
C     ------------------------------------------------------------------
C     Incident ordinates.
C     ------------------------------------------------------------------
      DO IDOI = 1,NDO2
        MU_INC = DABS(DCOS(THETAUP(IDOI)))
        IF (MU_INC .LE. TOL) THEN
          WRITE(6,'(A,I8)')
     &     'APPLY_ROUGH_SURFACE_SHADOWING: grazing IDOI = ',
     &      IDOI
          STOP
        ENDIF
        CALL ROUGH_SURFACE_SHADOWING_LAMBDA
     I       ( MU_INC, SLOPE,
     O         LAMBDA_INC )
C     ------------------------------------------------------------------
C     Reflected ordinates.
C     ------------------------------------------------------------------
        DO IDOS = 1,NDO2
          MU_SCAT = DABS(DCOS(THETADOWN(IDOS)))
          IF (MU_SCAT .LE. TOL) THEN
            WRITE(6,'(A,I8)')
     &       'APPLY_ROUGH_SURFACE_SHADOWING: grazing IDOS = ',
     &        IDOS
            STOP
          ENDIF
          CALL ROUGH_SURFACE_SHADOWING_LAMBDA
     I         ( MU_SCAT, SLOPE,
     O           LAMBDA_SCAT )
C
          SHADOW = 1.0D0/(1.0D0+LAMBDA_INC+LAMBDA_SCAT)
C
C         Protect against roundoff.
C
          IF (SHADOW .LT. 0.0D0) SHADOW = 0.0D0
          IF (SHADOW .GT. 1.0D0) SHADOW = 1.0D0
C         --------------------------------------------------------------
C         Apply the same scalar masking/shadowing factor to all
C         sixteen Mueller-matrix elements.
C         --------------------------------------------------------------
          DO J = 1,4
            DO I = 1,4
              RMAT(I,J,IDOS,IDOI) =
     &          SHADOW*RMAT(I,J,IDOS,IDOI)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
C     ******************************************************************
      SUBROUTINE ROUGH_SURFACE_SHADOWING_LAMBDA
     I         ( MU, SLOPE,
     O           LAMBDA )
C     ------------------------------------------------------------------
C     Compute the one-direction masking/shadowing function
C     LAMBDA(MU) used in the bidirectional shadowing correction.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      REAL*8     MU, SLOPE, LAMBDA
C
C     --- local variables ---
      REAL*8     PI
      REAL*8     OMU2
      REAL*8     ARG
      REAL*8     TERM1
      REAL*8     TOL
C
      PARAMETER
     & ( PI = 3.1415926535897932384626433832795D0 )
      PARAMETER ( TOL = 1.0D-14 )
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (MU .LE. 0.0D0 .OR. MU .GT. 1.0D0+TOL) THEN
        WRITE(6,'(A,1PE16.8)')
     &   'ROUGH_SURFACE_SHADOWING_LAMBDA: invalid MU = ',MU
        STOP
      ENDIF
      IF (SLOPE .LE. 0.0D0) THEN
        LAMBDA = 0.0D0
        RETURN
      ENDIF
C     ------------------------------------------------------------------
C     At normal incidence MU = 1 and LAMBDA = 0.
C     Treat this limit explicitly to avoid division by zero in
C     1-MU**2.
C     ------------------------------------------------------------------
      OMU2 = 1.0D0-MU*MU
      IF (OMU2 .LE. TOL) THEN
        LAMBDA = 0.0D0
        RETURN
      ENDIF
c
      ARG = MU/(SLOPE*DSQRT(2.0D0*OMU2))
C
      IF (ARG .GT. 8.0D0) THEN
        LAMBDA = 0.0D0
        RETURN
      ENDIF
      TERM1  = DSQRT(2.0D0*OMU2/PI) *SLOPE/MU*DEXP(-ARG*ARG)
      LAMBDA = 0.5D0*(TERM1-DERFC(ARG))
C
C     LAMBDA is nonnegative.  Remove a possible tiny negative
C     roundoff value.
C
      IF (LAMBDA .LT. 0.0D0) LAMBDA = 0.0D0
      RETURN
      END
C     *****************************************************************
C
C
C                              Reciprocity
C
C
C     *****************************************************************
      SUBROUTINE CHECK_REFLECTION_MATRIX_RECIPROCITY
     I         ( METHOD, NDO2,
     I           THETAUP, PHIUP, THETADOWN, PHIDOWN,
     I           RMAT )
C     ------------------------------------------------------------------
C     Check the reciprocity relation of a radiative-transfer reflection
C     matrix stored as
C
C          RMAT(I,J,IDOS,IDOI),
C
C     where IDOI denotes an upward incident discrete ordinate and IDOS
C     a downward reflected discrete ordinate.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      CHARACTER*(*) METHOD
      INTEGER       NDO2
      REAL*8        THETAUP(NDO2), PHIUP(NDO2)
      REAL*8        THETADOWN(NDO2), PHIDOWN(NDO2)
      REAL*8        RMAT(4,4,NDO2,NDO2)
C
C     --- local arrays ---
      INTEGER       MAP_D2U(NDO2), MAP_U2D(NDO2)
      REAL*8        UPV(3,NDO2), DOWNV(3,NDO2)
      REAL*8        P4(4)
C
C     --- local variables ---
      INTEGER       IDOI, IDOS, IDOIR, IDOSR
      INTEGER       I, J, K, IBEST
      INTEGER       NMAP_D2U, NMAP_U2D
      INTEGER       NPAIR, NMISSING
      INTEGER       IW, JW, IDOSW, IDOIW, IDOSRW, IDOIRW
C
      REAL*8        MAPTOL, SMALL
      REAL*8        D2, D2MIN
      REAL*8        R1, R2, DIF, ADIF
      REAL*8        SUMREF, SUMDIF
      REAL*8        ERRL2, RMAX, ERRMAX, ERRMAXN
      REAL*8        DENLOC, RELLOC, RELMAX
      REAL*8        RW1, RW2
C
      PARAMETER ( MAPTOL = 1.0D-10 )
      PARAMETER ( SMALL  = 1.0D-30 )
C     ------------------------------------------------------------------
C     Stokes sign matrix.
C     ------------------------------------------------------------------
      P4(1) =  1.0D0
      P4(2) =  1.0D0
      P4(3) = -1.0D0
      P4(4) =  1.0D0
C     ------------------------------------------------------------------
C     Construct direction vectors.
C     ------------------------------------------------------------------
      DO K = 1, NDO2
        CALL DIRECTION_FROM_ANGLES
     I     ( THETAUP(K), PHIUP(K),
     O       UPV(1,K) )
        CALL DIRECTION_FROM_ANGLES
     I     ( THETADOWN(K), PHIDOWN(K),
     O       DOWNV(1,K) )
      ENDDO
C     ------------------------------------------------------------------
C     Map every downward direction r to the upward direction -r.
C     ------------------------------------------------------------------
      NMAP_D2U = 0
      DO IDOS = 1, NDO2
        D2MIN = 1.0D100
        IBEST = 0
        DO K = 1, NDO2
          D2 = (UPV(1,K)+DOWNV(1,IDOS))**2
     &       + (UPV(2,K)+DOWNV(2,IDOS))**2
     &       + (UPV(3,K)+DOWNV(3,IDOS))**2
          IF (D2 .LT. D2MIN) THEN
            D2MIN = D2
            IBEST = K
          ENDIF
        ENDDO
        MAP_D2U(IDOS) = 0
        IF (DSQRT(D2MIN) .LE. MAPTOL) THEN
          MAP_D2U(IDOS) = IBEST
          NMAP_D2U = NMAP_D2U+1
        ENDIF
      ENDDO
C     ------------------------------------------------------------------
C     Map every upward direction s to the downward direction -s.
C     ------------------------------------------------------------------
      NMAP_U2D = 0
      DO IDOI = 1, NDO2
        D2MIN = 1.0D100
        IBEST = 0
        DO K = 1, NDO2
          D2 = (DOWNV(1,K)+UPV(1,IDOI))**2
     &       + (DOWNV(2,K)+UPV(2,IDOI))**2
     &       + (DOWNV(3,K)+UPV(3,IDOI))**2
          IF (D2 .LT. D2MIN) THEN
            D2MIN = D2
            IBEST = K
          ENDIF
        ENDDO
        MAP_U2D(IDOI) = 0
        IF (DSQRT(D2MIN) .LE. MAPTOL) THEN
          MAP_U2D(IDOI) = IBEST
          NMAP_U2D = NMAP_U2D+1
        ENDIF
      ENDDO
C     ------------------------------------------------------------------
C     Maximum matrix magnitude.
C     ------------------------------------------------------------------
      RMAX = 0.0D0
      DO IDOI = 1, NDO2
        DO IDOS = 1, NDO2
          DO J = 1, 4
            DO I = 1, 4
              RMAX = DMAX1(RMAX,DABS(RMAT(I,J,IDOS,IDOI)))
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Reciprocity comparison.
C
C     Reciprocal indices are
C          IDOIR = map(-r) : reciprocal incident direction,
C          IDOSR = map(-s) : reciprocal reflected direction.
C     ------------------------------------------------------------------
      SUMREF  = 0.0D0
      SUMDIF  = 0.0D0
      ERRMAX  = 0.0D0
      RELMAX  = 0.0D0
      NPAIR   = 0
      NMISSING= 0
C
      IW      = 0
      JW      = 0
      IDOSW   = 0
      IDOIW   = 0
      IDOSRW  = 0
      IDOIRW  = 0
      RW1     = 0.0D0
      RW2     = 0.0D0
C
      DO IDOI = 1, NDO2
        IDOSR = MAP_U2D(IDOI)
        DO IDOS = 1, NDO2
          IDOIR = MAP_D2U(IDOS)
C
          IF (IDOIR .EQ. 0 .OR. IDOSR .EQ. 0) THEN
            NMISSING = NMISSING+1
            CYCLE
          ENDIF
C
C         Count each reciprocal pair only once.
C
          IF (IDOI .GT. IDOIR) CYCLE
          IF (IDOI .EQ. IDOIR .AND. IDOS .GT. IDOSR) CYCLE
C
          NPAIR = NPAIR+1
C
          DO J = 1, 4
            DO I = 1, 4
              R1 = RMAT(I,J,IDOS,IDOI)
              R2 = P4(I)*P4(J)*RMAT(J,I,IDOSR,IDOIR)
              DIF  = R1-R2
              ADIF = DABS(DIF)
C
C             Symmetric L2 normalization.
C
              SUMDIF = SUMDIF+DIF*DIF
              SUMREF = SUMREF+0.5D0*(R1*R1+R2*R2)
C
              IF (ADIF .GT. ERRMAX) THEN
                ERRMAX = ADIF
                IW     = I
                JW     = J
                IDOSW  = IDOS
                IDOIW  = IDOI
                IDOSRW = IDOSR
                IDOIRW = IDOIR
                RW1    = R1
                RW2    = R2
              ENDIF
C
C             Local relative error is reported only for elements that
C             are not tiny compared with the largest matrix element.
C
              DENLOC = DMAX1(DABS(R1),DABS(R2))
              IF (RMAX .GT. SMALL .AND.
     &            DENLOC .GT. 1.0D-12*RMAX) THEN
                RELLOC = ADIF/DENLOC
                RELMAX = DMAX1(RELMAX,RELLOC)
              ENDIF
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C     ------------------------------------------------------------------
C     Global errors.
C     ------------------------------------------------------------------
      IF (SUMREF .GT. SMALL) THEN
        ERRL2 = DSQRT(SUMDIF/SUMREF)
      ELSE
        ERRL2 = DSQRT(SUMDIF)
      ENDIF
C
      IF (RMAX .GT. SMALL) THEN
        ERRMAXN = ERRMAX/RMAX
      ELSE
        ERRMAXN = ERRMAX
      ENDIF
C     ------------------------------------------------------------------
C     Print report.
C     ------------------------------------------------------------------
      WRITE(6,'(/A)')
     & 'RECIPROCITY CHECK'
      WRITE(6,'(A)')
     & '-----------------'
      WRITE(6,'(A,A)')
     & 'Method                              : ',METHOD
      WRITE(6,'(A,I8,A,I8)')
     & 'Mapped down -> up antipodes         : ',NMAP_D2U,
     & ' / ',NDO2
      WRITE(6,'(A,I8,A,I8)')
     & 'Mapped up -> down antipodes         : ',NMAP_U2D,
     & ' / ',NDO2
      WRITE(6,'(A,I10)')
     & 'Unique reciprocal direction pairs  : ',NPAIR
      WRITE(6,'(A,I10)')
     & 'Ordered pairs without exact antipode: ',NMISSING
      WRITE(6,'(A,1PE16.8)')
     & 'Global relative L2 error            : ',ERRL2
      WRITE(6,'(A,1PE16.8)')
     & 'Maximum absolute error              : ',ERRMAX
      WRITE(6,'(A,1PE16.8)')
     & 'Maximum error / max|R|              : ',ERRMAXN
      WRITE(6,'(A,1PE16.8)')
     & 'Maximum local relative error        : ',RELMAX
C
      IF (IW .GT. 0) THEN
        WRITE(6,'(A,4I7)')
     &   'Worst (I,J,IDOS,IDOI)             : ',
     &    IW,JW,IDOSW,IDOIW
        WRITE(6,'(A,2I7)')
     &   'Reciprocal (IDOSR,IDOIR)          : ',
     &    IDOSRW,IDOIRW
        WRITE(6,'(A,1PE16.8)')
     &   'R_ij(r,s)                         : ',RW1
        WRITE(6,'(A,1PE16.8)')
     &   'p_i p_j R_ji(-s,-r)               : ',RW2
      ENDIF
C
      IF (NPAIR .EQ. 0) THEN
        WRITE(6,'(A)')
     &   'WARNING: no exact reciprocal DO pairs were available.'
      ELSE IF (NMAP_D2U .LT. NDO2 .OR. NMAP_U2D .LT. NDO2) THEN
        WRITE(6,'(A)')
     &   'NOTE: some antipodal directions are absent from the DO grid.'
        WRITE(6,'(A)')
     &   '      These pairs are skipped; no angular interpolation is used.'
      ENDIF
      WRITE(6,*)
C
      RETURN
      END
