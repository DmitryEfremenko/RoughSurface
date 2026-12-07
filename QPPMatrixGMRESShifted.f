C     ******************************************************************
      SUBROUTINE SOLVE_TRANSITION_OPERATOR_ONE_GMRES_MFREE_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF,
     I            K0X, K0Y,
     I            X, Y, H, NX, NY, NZ,
     I            MAXIT, MRESTART, RTOL,
     O            T21, RCOND_EST, RESMAX, INFO )
C     ------------------------------------------------------------------
C     Matrix-free restarted right-preconditioned GMRES solution of the
C     transition-operator equation for one arbitrary incident direction.
C
C     INFO:
C       INFO =   0 : successful solution
C
C       INFO = 101 : polarization 1, MAXIT reached
C       INFO = 102 : polarization 2, MAXIT reached
C
C       INFO = 111 : polarization 1, GMRES stagnation
C       INFO = 112 : polarization 2, GMRES stagnation
C
C       INFO = 121 : polarization 1, internal GMRES failure
C       INFO = 122 : polarization 2, internal GMRES failure
C
C       INFO <   0 : input, allocation, or setup failure
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- module arguments ---
      INTEGER          NXY, NFFT, MAXIT, MRESTART, INFO
      DOUBLE PRECISION LXY, K1
      DOUBLE PRECISION K0X, K0Y
      DOUBLE PRECISION RTOL
      DOUBLE PRECISION RCOND_EST, RESMAX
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
      COMPLEX*16       MREF
      COMPLEX*16       T21(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
C     --- local variables ---
      INTEGER          NH, NFH, NM, NSYS
      INTEGER          I, U, V, N, N0, IERR, ISTAT
      INTEGER          IPRECOND
C
      INTEGER          NITER1, NITER2
      INTEGER          INFOGM1, INFOGM2
C
      DOUBLE PRECISION PI, DK, WEIGHT
      DOUBLE PRECISION ATOL
      DOUBLE PRECISION RELRES1, RELRES2
      DOUBLE PRECISION K0PERP2
C
C     --- shifted Fourier-grid data ---
      DOUBLE PRECISION, ALLOCATABLE :: KX(:), KY(:)
      DOUBLE PRECISION, ALLOCATABLE ::
     &                 PHIVEC(:,:,:)
      DOUBLE PRECISION, ALLOCATABLE ::
     &                 ALPHAS(:,:), BETAS(:,:)
      COMPLEX*16, ALLOCATABLE :: KZ1A(:,:), KZ2A(:,:)
      COMPLEX*16, ALLOCATABLE ::
     &                 TH1P(:,:,:), TH2P(:,:,:)
C
C     --- block-Jacobi inverse ---
      COMPLEX*16, ALLOCATABLE :: MINV(:,:,:,:)
C
C     --- right-hand sides and solutions ---
      COMPLEX*16, ALLOCATABLE ::
     &                 B1(:), B2(:), X1(:), X2(:)
C
C     --- matrix-free surface work arrays ---
      COMPLEX*16, ALLOCATABLE ::
     &                 SA(:,:,:), SB(:,:,:)
C
      REAL*8 KZMIN, TEST
      INTEGER UMIN, VMIN
C
      COMPLEX*16, ALLOCATABLE :: TILELU(:,:,:)
      INTEGER,    ALLOCATABLE :: TILEIPIV(:,:)
C
      INTEGER NTILES
      LOGICAL PRINTOUT
C
      PARAMETER       ( PI = 3.141592653589793238462643D0 )
      PARAMETER       ( ATOL = 0.0D0 )
C     The public solver specifies RTOL only. Its RHS scales as area.
C
      PRINTOUT = .FALSE.
C     ------------------------------------------------------------------
C     Initialization.
C     ------------------------------------------------------------------
      INFO      = 0
      RCOND_EST = -1.0D0
      RESMAX    = 0.0D0
C     ------------------------------------------------------------------
C     Preconditioner selector.
C        IPRECOND = 1 : flat-surface preconditioner
C        IPRECOND = 2 : block-Jacobi preconditioner of the rough matrix
C     ------------------------------------------------------------------
      IPRECOND = 2
C
      IF (IPRECOND .NE. 1 .AND. IPRECOND .NE. 2) THEN
         WRITE(6,'(A,I8)')
     &      'Invalid preconditioner flag IPRECOND = ',IPRECOND
         INFO = -3
         RETURN
      ENDIF
C
      IF (IPRECOND .EQ. 1) THEN
         WRITE(6,'(A)')
     &      'GMRES preconditioner: FLAT-SURFACE'
      ELSE
         WRITE(6,'(A)')
     &      'GMRES preconditioner: BLOCK JACOBI (ROUGH SURFACE)'
      ENDIF
C     ------------------------------------------------------------------
C     GMRES limitation.
C     ------------------------------------------------------------------
      IF ( NFFT .GT. 64 ) THEN
         WRITE(6,'(A)')
     &      'GMRES is too time consuming for NFFT>64'
         STOP
      END IF
C
      NTILES = (NFFT/2)*(NFFT/2)
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (MOD(NXY,2) .NE. 0 .OR.
     &    MOD(NFFT,2) .NE. 0 .OR.
     &    NXY .LT. 2 .OR.
     &    NFFT .LT. 2 .OR.
     &    LXY .LE. 0.0D0 .OR.
     &    K1 .LE. 0.0D0) THEN
         INFO = -1
         RETURN
      ENDIF
C
C     The exact incident transverse wave vector must correspond to a
C     propagating incident wave in medium 1.
C
      K0PERP2 = K0X*K0X + K0Y*K0Y
      IF (K0PERP2 .GE. K1*K1) THEN
         INFO = -2
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Dimensions and quadrature.
C     ------------------------------------------------------------------
      NH   = NXY/2
      NFH  = NFFT/2
      NM   = NFFT*NFFT
      NSYS = 2*NM
C
      DK     = 2.0D0*PI/LXY
      WEIGHT = DK*DK
C     ------------------------------------------------------------------
C     Allocate arrays.
C     ------------------------------------------------------------------
      ALLOCATE(KX(-NFH:NFH-1),
     &         KY(-NFH:NFH-1),
     &         PHIVEC(3,-NFH:NFH-1,-NFH:NFH-1),
     &         KZ1A(-NFH:NFH-1,-NFH:NFH-1),
     &         KZ2A(-NFH:NFH-1,-NFH:NFH-1),
     &         TH1P(3,-NFH:NFH-1,-NFH:NFH-1),
     &         TH2P(3,-NFH:NFH-1,-NFH:NFH-1),
     &         ALPHAS(-NH:NH-1,-NH:NH-1),
     &         BETAS(-NH:NH-1,-NH:NH-1),
     &         MINV(2,2,-NFH:NFH-1,-NFH:NFH-1),
     &         B1(NSYS),
     &         B2(NSYS),
     &         X1(NSYS),
     &         X2(NSYS),
     &         SA(3,-NH:NH-1,-NH:NH-1),
     &         SB(3,-NH:NH-1,-NH:NH-1),
     &         STAT=IERR)
C
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
C
      ALLOCATE( TILELU(8,8,NTILES),
     &          TILEIPIV(8,NTILES),
     &          STAT=IERR )
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Precompute quantities which are independent of the GMRES vector.
C     ------------------------------------------------------------------
      CALL SETUP_QPP_MFREE_DATA_SHIFTED
     I   ( NXY, NFFT, LXY, K1, MREF,
     I     K0X, K0Y,
     I     NX, NY, NZ,
     O     KX, KY, PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     O     ALPHAS, BETAS, ISTAT )
      IF (ISTAT .NE. 0) THEN
         INFO = -20
         GO TO 900
      ENDIF
C
      KZMIN = 1.0D100
      UMIN  = 0
      VMIN  = 0
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            TEST = CDABS(KZ1A(U,V))/K1
            IF (TEST .LT. KZMIN) THEN
               KZMIN = TEST
               UMIN  = U
               VMIN  = V
            ENDIF
         END DO
      END DO
C
      IF ( PRINTOUT ) THEN
         WRITE(6,*)
         WRITE(6,'(A,1PE16.8)')
     &   'Minimum |KZ1|/K1       = ',KZMIN
         WRITE(6,'(A,2I8)')
     &   'At shifted mode U,V    = ',UMIN,VMIN
         WRITE(6,'(A,1PE16.8)')
     &   'KX/K1                  = ',KX(UMIN)/K1
         WRITE(6,'(A,1PE16.8)')
     &   'KY/K1                  = ',KY(VMIN)/K1
         WRITE(6,'(A,1PE16.8)')
     &   'KPERP/K1               = ',
     &   DSQRT(KX(UMIN)**2+KY(VMIN)**2)/K1
         WRITE(6,'(A,1PE24.16)')
     &   '|KZ1|/K1       = ',
     &   CDABS(KZ1A(UMIN,VMIN))/K1
         WRITE(6,'(A,1PE24.16)')
     &   '1-KPERP/K1     = ',
     &    1.0D0-DSQRT(KX(UMIN)**2+KY(VMIN)**2)/K1
         WRITE(6,*)
      END IF
C     ------------------------------------------------------------------
C     Build only the diagonal 2 x 2 blocks needed by block Jacobi.
C     ------------------------------------------------------------------
      IF (IPRECOND .EQ. 1) THEN
C
C        Flat-surface preconditioner.
C
         CALL FLAT_PRECONDITIONER_SETUP_MFREE_SHIFTED
     I      ( NFFT, LXY, K1, MREF, WEIGHT,
     I        PHIVEC, KZ1A, TH1P, TH2P,
     O        MINV, ISTAT )
      ELSE
C
C        Block-Jacobi preconditioner formed from the diagonal 2 x 2
C        blocks of the actual rough-surface shifted QPP matrix.
C
         CALL BLOCK_JACOBI_SETUP_MFREE_SHIFTED
     I      ( NXY, NFFT, LXY, K1, MREF, WEIGHT,
     I        H, ALPHAS, BETAS,
     I        PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     O        MINV, ISTAT )
      ENDIF
      IF (ISTAT .NE. 0) THEN
         INFO = -21
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Right-hand sides and initial guesses.
C     ------------------------------------------------------------------
      DO I = 1,NSYS
         B1(I) = DCMPLX(0.0D0,0.0D0)
         B2(I) = DCMPLX(0.0D0,0.0D0)
C
         X1(I) = DCMPLX(0.0D0,0.0D0)
         X2(I) = DCMPLX(0.0D0,0.0D0)
      END DO
C     ------------------------------------------------------------------
C     On the shifted Fourier grid, the exact incident direction always
C     corresponds to
C                            U = 0, V = 0.
C     ------------------------------------------------------------------
      N0 = 1 + NFH*NFFT + NFH
C
C     The quadrature-consistent discrete representation of the incident
C     delta function is
C             DELTA(U,0)*DELTA(V,0)/WEIGHT.
C
      B1(2*N0-1) = DCMPLX(1.0D0/WEIGHT,0.0D0)
      B2(2*N0  ) = DCMPLX(1.0D0/WEIGHT,0.0D0)
C     ------------------------------------------------------------------
C     First incident polarization.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'Shifted-grid matrix-free GMRES: polarization 1'
      CALL GMRES_RESTART_QPP_MFREE_SHIFTED
     I   ( NXY, NFFT, LXY, K1, MREF, WEIGHT,
     I     X, Y, H, ALPHAS, BETAS,
     I     KX, KY, PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     I     MINV, IPRECOND, B1, MRESTART, MAXIT, RTOL, ATOL,
     O     X1, SA, SB, NITER1, RELRES1, INFOGM1 )
      WRITE(6,'(A,I8)')
     &   'GMRES iterations, polarization 1 = ',NITER1
      WRITE(6,'(A,1PE14.6)')
     &   'GMRES relative residual           = ',RELRES1
C
      IF (INFOGM1 .NE. 0) THEN
         RESMAX = RELRES1
         IF (INFOGM1 .EQ. 1) THEN
            WRITE(6,*)
            WRITE(6,'(A)')
     &      'GMRES FAILURE FOR POLARIZATION 1:'
            WRITE(6,'(A)')
     &      'MAXIMUM NUMBER OF ITERATIONS REACHED.'
            INFO = 101
         ELSE IF (INFOGM1 .EQ. 2) THEN
            WRITE(6,*)
            WRITE(6,'(A)')
     &      'GMRES FAILURE FOR POLARIZATION 1:'
            WRITE(6,'(A)')
     &      'STAGNATION OF THE RELATIVE RESIDUAL.'
            INFO = 111
         ELSE
            WRITE(6,*)
            WRITE(6,'(A,I8)')
     &      'GMRES FAILURE FOR POLARIZATION 1, INFOGM = ',
     &       INFOGM1
            INFO = 121
         ENDIF
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Second incident polarization.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'Shifted-grid matrix-free GMRES: polarization 2'
      CALL GMRES_RESTART_QPP_MFREE_SHIFTED
     I   ( NXY, NFFT, LXY, K1, MREF, WEIGHT,
     I     X, Y, H, ALPHAS, BETAS,
     I     KX, KY, PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     I     MINV, IPRECOND, B2, MRESTART, MAXIT, RTOL, ATOL,
     O     X2, SA, SB, NITER2, RELRES2, INFOGM2 )
      WRITE(6,'(A,I8)')
     &   'GMRES iterations, polarization 2 = ',NITER2
      WRITE(6,'(A,1PE14.6)')
     &   'GMRES relative residual           = ',RELRES2
C
      IF (INFOGM2 .NE. 0) THEN
         RESMAX = DMAX1(RELRES1,RELRES2)
         IF (INFOGM2 .EQ. 1) THEN
            WRITE(6,*)
            WRITE(6,'(A)')
     &      'GMRES FAILURE FOR POLARIZATION 2:'
            WRITE(6,'(A)')
     &      'MAXIMUM NUMBER OF ITERATIONS REACHED.'
            INFO = 102
         ELSE IF (INFOGM2 .EQ. 2) THEN
            WRITE(6,*)
            WRITE(6,'(A)')
     &      'GMRES FAILURE FOR POLARIZATION 2:'
            WRITE(6,'(A)')
     &      'STAGNATION OF THE RELATIVE RESIDUAL.'
            INFO = 112
         ELSE
            WRITE(6,*)
            WRITE(6,'(A,I8)')
     &      'GMRES FAILURE FOR POLARIZATION 2, INFOGM = ',
     &       INFOGM2
            INFO = 122
         ENDIF
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Reconstruct T21.
C     ------------------------------------------------------------------
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            N = 1+(V+NFH)*NFFT+(U+NFH)
C
            T21(1,1,U,V) = X1(2*N-1)
            T21(2,1,U,V) = X1(2*N  )
C
            T21(1,2,U,V) = X2(2*N-1)
            T21(2,2,U,V) = X2(2*N  )
         END DO
      END DO
C     ------------------------------------------------------------------
C     Final residual.
C     ------------------------------------------------------------------
      RESMAX = DMAX1(RELRES1,RELRES2)
      INFO = 0
C     ------------------------------------------------------------------
C     Deallocate.
C     ------------------------------------------------------------------
  900 CONTINUE
C
      IF (ALLOCATED(SB))       DEALLOCATE(SB)
      IF (ALLOCATED(SA))       DEALLOCATE(SA)
      IF (ALLOCATED(X2))       DEALLOCATE(X2)
      IF (ALLOCATED(X1))       DEALLOCATE(X1)
      IF (ALLOCATED(B2))       DEALLOCATE(B2)
      IF (ALLOCATED(B1))       DEALLOCATE(B1)
      IF (ALLOCATED(MINV))     DEALLOCATE(MINV)
      IF (ALLOCATED(BETAS))    DEALLOCATE(BETAS)
      IF (ALLOCATED(ALPHAS))   DEALLOCATE(ALPHAS)
      IF (ALLOCATED(TH2P))     DEALLOCATE(TH2P)
      IF (ALLOCATED(TH1P))     DEALLOCATE(TH1P)
      IF (ALLOCATED(KZ2A))     DEALLOCATE(KZ2A)
      IF (ALLOCATED(KZ1A))     DEALLOCATE(KZ1A)
      IF (ALLOCATED(PHIVEC))   DEALLOCATE(PHIVEC)
      IF (ALLOCATED(KY))       DEALLOCATE(KY)
      IF (ALLOCATED(KX))       DEALLOCATE(KX)
      IF (ALLOCATED(TILEIPIV)) DEALLOCATE(TILEIPIV)
      IF (ALLOCATED(TILELU))   DEALLOCATE(TILELU)
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE SETUP_QPP_MFREE_DATA_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF,
     I            K0X, K0Y,
     I            NX, NY, NZ,
     O            KX, KY, PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     O            ALPHAS, BETAS, ISTAT )
C     ------------------------------------------------------------------
C     Precompute all vector-independent quantities used by the
C     matrix-free QPP operator for a shifted Fourier grid.
C     ------------------------------------------------------------------
      IMPLICIT NONE

C     --- module arguments ---
      INTEGER          NXY, NFFT, ISTAT
      DOUBLE PRECISION LXY, K1
      DOUBLE PRECISION K0X, K0Y
      COMPLEX*16       MREF
      DOUBLE PRECISION NX(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NY(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NZ(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION KX(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION KY(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION PHIVEC(3,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ1A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ2A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH1P(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH2P(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
      DOUBLE PRECISION ALPHAS(-NXY/2:NXY/2-1,
     &                        -NXY/2:NXY/2-1)
      DOUBLE PRECISION BETAS(-NXY/2:NXY/2-1,
     &                       -NXY/2:NXY/2-1)

C     --- local variables ---
      INTEGER          NH, NFH
      INTEGER          U, V, P, Q, I
      DOUBLE PRECISION PI, DK, TOL
      DOUBLE PRECISION KX1, KY1, KPERP1
      DOUBLE PRECISION PHI1(3), PHI2(3)
      COMPLEX*16       K2, KZ1, KZ2
      COMPLEX*16       THETA1P(3)
      COMPLEX*16       THETA2P(3)

      PARAMETER       ( PI = 3.141592653589793238462643D0 )
      PARAMETER       ( TOL = 1.0D-12 )
C     ------------------------------------------------------------------
C     Initialization.
C     ------------------------------------------------------------------
      ISTAT = 0
      NH    = NXY/2
      NFH   = NFFT/2

      DK = 2.0D0*PI/LXY
      K2 = MREF*DCMPLX(K1,0.0D0)
C     ------------------------------------------------------------------
C     Construct shifted grid.
C     ------------------------------------------------------------------
      DO U = -NFH,NFH-1
         KX(U) = K0X + DBLE(U)*DK
         KY(U) = K0Y + DBLE(U)*DK
      END DO
C     ------------------------------------------------------------------
C     Compute longitudinal wave numbers and polarization vectors for
C     every shifted transverse Fourier mode.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,I,KX1,KY1,KPERP1,KZ1,KZ2)
C$OMP& PRIVATE(PHI1,PHI2,THETA1P,THETA2P)
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
C           ------------------------------------------------------------
C           Physical shifted transverse wave vector:
C           ------------------------------------------------------------
            KX1 = KX(U)
            KY1 = KY(V)
            KPERP1 = DSQRT(KX1*KX1+KY1*KY1)
C           ------------------------------------------------------------
C           Longitudinal wave number in medium 1.
C           ------------------------------------------------------------
            CALL OUTGOING_SQRT
     I         ( DCMPLX(K1*K1-KPERP1*KPERP1,0.0D0),
     O           KZ1 )
C           ------------------------------------------------------------
C           Longitudinal wave number in medium 2.
C           ------------------------------------------------------------
            CALL OUTGOING_SQRT
     I         ( K2*K2
     &          -DCMPLX(KPERP1*KPERP1,0.0D0),
     O           KZ2 )
            KZ1A(U,V) = KZ1
            KZ2A(U,V) = KZ2
C           ------------------------------------------------------------
C           Polarization basis in medium 1 for k1(+).
C           ------------------------------------------------------------
            CALL SPHERICAL_BASIS_PLUS
     I         ( KX1, KY1, KPERP1,
     I           DCMPLX(K1,0.0D0), KZ1,
     O           PHI1, THETA1P )
C           ------------------------------------------------------------
C           Polarization basis in medium 2 for the upward wave.
C           ------------------------------------------------------------
            CALL SPHERICAL_BASIS_PLUS
     I         ( KX1, KY1, KPERP1,
     I           K2, KZ2,
     O           PHI2, THETA2P )
C           ------------------------------------------------------------
C           Store the quantities required by the QPP operator.
C           ------------------------------------------------------------
            DO I = 1,3
               PHIVEC(I,U,V) = PHI1(I)
               TH1P(I,U,V) = THETA1P(I)
               TH2P(I,U,V) = THETA2P(I)
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Exclude grid points at which KZ1 is numerically zero.
C     ------------------------------------------------------------------
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            IF (CDABS(KZ1A(U,V)) .LE. TOL*K1) THEN
               ISTAT = 20
               WRITE(6,'(/,A)')
     &         'ERROR: GRAZING FOURIER MODE IN MEDIUM 1.'
               WRITE(6,'(A,2I8)')
     &         '       FOURIER INDICES U,V = ',U,V
               WRITE(6,'(A,1PE14.6)')
     &         '       |KZ1(U,V)|          = ',CDABS(KZ1A(U,V))
               WRITE(6,'(A,1PE14.6)')
     &         '       TOL*K1              = ',TOL*K1
               WRITE(6,'(A)')
     &         '       KZ1 IS NUMERICALLY ZERO AT THIS GRID POINT.'
               WRITE(6,'(A)')
     &         '       THIS IS A GRAZING MODE IN MEDIUM 1.'
               WRITE(6,'(A)')
     &         '       THE Q MATRIX CONTAINS THE FACTOR 1/KZ1'
               WRITE(6,'(A)')
     &         '       AND CANNOT BE EVALUATED RELIABLY.'
               WRITE(6,'(A)')
     &         '       CHANGE LXY OR NFFT TO AVOID THIS MODE.'
               WRITE(6,'(A,I4,/)')
     &         '       RETURNING WITH ISTAT = ',ISTAT
               RETURN
            ENDIF
         END DO
      END DO
C     ------------------------------------------------------------------
C     Surface slopes.
C     ------------------------------------------------------------------
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            IF (DABS(NZ(P,Q)) .LE. TOL) THEN
               ISTAT = 21
               WRITE(6,'(/,A)')
     &         'ERROR: NUMERICALLY ZERO SURFACE NORMAL COMPONENT NZ.'
               WRITE(6,'(A,2I8)')
     &         '       SURFACE INDICES P,Q = ',P,Q
               WRITE(6,'(A,1PE14.6)')
     &         '       NX(P,Q)             = ',NX(P,Q)
               WRITE(6,'(A,1PE14.6)')
     &         '       NY(P,Q)             = ',NY(P,Q)
               WRITE(6,'(A,1PE14.6)')
     &         '       NZ(P,Q)             = ',NZ(P,Q)
               WRITE(6,'(A,1PE14.6)')
     &         '       TOL                 = ',TOL
               WRITE(6,'(A)')
     &         '       NZ IS NUMERICALLY ZERO AT THIS SURFACE POINT.'
               WRITE(6,'(A)')
     &         '       THE LOCAL SURFACE IS EFFECTIVELY VERTICAL.'
               WRITE(6,'(A)')
     &         '       THE SLOPES ALPHA=-NX/NZ AND BETA=-NY/NZ'
               WRITE(6,'(A)')
     &         '       CANNOT BE EVALUATED RELIABLY.'
               WRITE(6,'(A)')
     &         '       CHECK THE GENERATED SURFACE AND ITS NORMALS.'
               WRITE(6,'(A,I4,/)')
     &         '       RETURNING WITH ISTAT = ',ISTAT
               RETURN
            ENDIF
            ALPHAS(P,Q) = -NX(P,Q)/NZ(P,Q)
            BETAS(P,Q)  = -NY(P,Q)/NZ(P,Q)
         END DO
      END DO
      RETURN
      END
C     ******************************************************************
      SUBROUTINE GMRES_RESTART_QPP_MFREE_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF, WEIGHT,
     I            XGRID, YGRID, H, ALPHAS, BETAS,
     I            KX, KY, PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     I            MINV, IPRECOND,
     I            B, MRESTART, MAXIT, RTOL, ATOL,
     O            XSOL, SA, SB, NITER, RELRES, INFO )
C     ------------------------------------------------------------------
C     Restarted right-preconditioned GMRES for the shifted matrix-free
C     rough-surface QPP operator.
C
C     INFO:
C       INFO =   0 : convergence
C       INFO =   1 : MAXIT reached
C       INFO =   2 : stagnation of the relative residual
C       INFO = -10 : allocation failure
C       INFO = -20 : Arnoldi cycle failure
C       INFO = -30 : ZGELS failure
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- module arguments ---
      INTEGER          NXY, NFFT
      INTEGER          MRESTART, MAXIT, IPRECOND
      INTEGER          NITER, INFO
      DOUBLE PRECISION LXY, K1, WEIGHT
      DOUBLE PRECISION RTOL, ATOL, RELRES
      COMPLEX*16       MREF
      DOUBLE PRECISION XGRID(-NXY/2:NXY/2-1)
      DOUBLE PRECISION YGRID(-NXY/2:NXY/2-1)
      DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                   -NXY/2:NXY/2-1)
      DOUBLE PRECISION ALPHAS(-NXY/2:NXY/2-1,
     &                       -NXY/2:NXY/2-1)
      DOUBLE PRECISION BETAS(-NXY/2:NXY/2-1,
     &                      -NXY/2:NXY/2-1)
C
C     --- shifted Fourier-grid quantities ---
      DOUBLE PRECISION KX(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION KY(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION PHIVEC(3,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
      COMPLEX*16       KZ1A(-NFFT/2:NFFT/2-1,
     &                      -NFFT/2:NFFT/2-1)
      COMPLEX*16       KZ2A(-NFFT/2:NFFT/2-1,
     &                      -NFFT/2:NFFT/2-1)
      COMPLEX*16       TH1P(3,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
      COMPLEX*16       TH2P(3,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
C     --- inverse preconditioner blocks ---
      COMPLEX*16       MINV(2,2,-NFFT/2:NFFT/2-1,
     &                           -NFFT/2:NFFT/2-1)
C
C     --- right-hand side and solution ---
      COMPLEX*16       B(2*NFFT*NFFT)
      COMPLEX*16       XSOL(2*NFFT*NFFT)
C
C     --- matrix-free surface work arrays ---
      COMPLEX*16       SA(3,-NXY/2:NXY/2-1,
     &                     -NXY/2:NXY/2-1)
      COMPLEX*16       SB(3,-NXY/2:NXY/2-1,
     &                     -NXY/2:NXY/2-1)
C
C     --- local variables ---
      INTEGER          NSYS
      INTEGER          I, J, K, MM
      INTEGER          IERR
      INTEGER          INFO_LS
      INTEGER          LWORK
      INTEGER          NCYCLE
C
      DOUBLE PRECISION BNORM
      DOUBLE PRECISION RNORM
      DOUBLE PRECISION BETA
      DOUBLE PRECISION HNEXT
      DOUBLE PRECISION TOLABS
      DOUBLE PRECISION RELRES_OLD
      DOUBLE PRECISION RESCHANGE
      DOUBLE PRECISION STAGTOL
C
      COMPLEX*16       HIJ
      COMPLEX*16       ZDOTC
      DOUBLE PRECISION DZNRM2
C
      EXTERNAL         ZDOTC, DZNRM2
C
C     --- GMRES arrays ---
      COMPLEX*16, ALLOCATABLE :: VECV(:,:)
      COMPLEX*16, ALLOCATABLE :: VECZ(:,:)
      COMPLEX*16, ALLOCATABLE :: HESS(:,:)
      COMPLEX*16, ALLOCATABLE :: HCOPY(:,:)
      COMPLEX*16, ALLOCATABLE :: R(:)
      COMPLEX*16, ALLOCATABLE :: W(:)
      COMPLEX*16, ALLOCATABLE :: AX(:)
      COMPLEX*16, ALLOCATABLE :: RHS(:,:)
      COMPLEX*16, ALLOCATABLE :: WORK(:)
C     ------------------------------------------------------------------
C     Dimensions.
C     ------------------------------------------------------------------
      NSYS  = 2*NFFT*NFFT
      LWORK = 4*MRESTART+100
C     ------------------------------------------------------------------
C     Stagnation tolerance..
C     ------------------------------------------------------------------
      STAGTOL = 2.0D-2
C     ------------------------------------------------------------------
C     Allocate GMRES work arrays.
C     ------------------------------------------------------------------
      ALLOCATE(VECV(NSYS,MRESTART+1),
     &         VECZ(NSYS,MRESTART),
     &         HESS(MRESTART+1,MRESTART),
     &         HCOPY(MRESTART+1,MRESTART),
     &         R(NSYS),
     &         W(NSYS),
     &         AX(NSYS),
     &         RHS(MRESTART+1,1),
     &         WORK(LWORK),
     &         STAT=IERR )
      IF (IERR .NE. 0) THEN
         INFO = -10
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Initialization.
C     ------------------------------------------------------------------
      NITER      = 0
      INFO       = 0
      RELRES     = 0.0D0
      RELRES_OLD = 0.0D0
      RESCHANGE  = 0.0D0
      NCYCLE     = 0
      BNORM = DZNRM2(NSYS,B,1)
C     ------------------------------------------------------------------
C     Zero right-hand side.
C     ------------------------------------------------------------------
      IF (BNORM .EQ. 0.0D0) THEN
         DO I = 1,NSYS
            XSOL(I) = DCMPLX(0.0D0,0.0D0)
         END DO
         RELRES = 0.0D0
         GO TO 900
      ENDIF
C
C     Absolute stopping criterion.
C
      TOLABS = DMAX1(ATOL,RTOL*BNORM)
C     ------------------------------------------------------------------
C     Initial true residual:
C                          R = B-A*X.
C     ------------------------------------------------------------------
      CALL APPLY_QPP_OPERATOR_MFREE_SHIFTED
     I   ( NXY, NFFT, LXY, K1, MREF, WEIGHT,
     I     XGRID, YGRID, H, ALPHAS, BETAS,
     I     KX, KY, PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     I     XSOL,
     O     AX, SA, SB )
      DO I = 1,NSYS
         R(I) = B(I)-AX(I)
      END DO
      RNORM  = DZNRM2(NSYS,R,1)
      RELRES = RNORM/BNORM
      WRITE(6,'(A,1PE14.6)')
     & '  Initial GMRES relative residual = ',RELRES
      IF (RNORM .LE. TOLABS) GO TO 900
C     ------------------------------------------------------------------
C     Restart cycles.
C     ------------------------------------------------------------------
  100 CONTINUE
      IF (NITER .GE. MAXIT) THEN
         INFO = 1
         GO TO 900
      ENDIF
      BETA = RNORM
C     ------------------------------------------------------------------
C     First Arnoldi vector:
C                          V_1 = R/BETA.
C     ------------------------------------------------------------------
      DO I = 1,NSYS
         VECV(I,1) = R(I)/DCMPLX(BETA,0.0D0)
      END DO
C
C     Initialize Hessenberg matrix.
C
      DO J = 1,MRESTART
         DO I = 1,MRESTART+1
            HESS(I,J) = DCMPLX(0.0D0,0.0D0)
         END DO
      END DO
C
      MM = 0
C     ------------------------------------------------------------------
C     Arnoldi iteration.
C     ------------------------------------------------------------------
      DO J = 1,MRESTART
         IF (NITER .GE. MAXIT) GO TO 300
C        ---------------------------------------------------------------
C        Apply the right preconditioner:
C        ---------------------------------------------------------------
         IF (IPRECOND .EQ. 1) THEN
C
            CALL APPLY_FLAT_PRECONDITIONER_MFREE_SHIFTED
     I         ( NFFT, MINV, VECV(1,J),
     O           VECZ(1,J) )
         ELSE
            CALL APPLY_BLOCK_JACOBI_MFREE_SHIFTED
     I         ( NFFT, MINV, VECV(1,J),
     O           VECZ(1,J) )
         ENDIF
C        ---------------------------------------------------------------
C        Apply the full rough-surface operator:
C        ---------------------------------------------------------------
         CALL APPLY_QPP_OPERATOR_MFREE_SHIFTED
     I      ( NXY, NFFT, LXY, K1, MREF, WEIGHT,
     I        XGRID, YGRID, H, ALPHAS, BETAS,
     I        KX, KY, PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     I        VECZ(1,J),
     O        W, SA, SB )
         NITER = NITER+1
C        ---------------------------------------------------------------
C        Modified Gram-Schmidt orthogonalization.
C        ---------------------------------------------------------------
         DO I = 1,J
            HIJ = ZDOTC(NSYS,VECV(1,I),1,W,1)
            HESS(I,J) = HIJ
            DO K = 1,NSYS
               W(K) = W(K)-HIJ*VECV(K,I)
            END DO
         END DO
C        ---------------------------------------------------------------
C        Second MGS pass for reorthogonalization.
C        ---------------------------------------------------------------
         DO I = 1,J
            HIJ = ZDOTC(NSYS,VECV(1,I),1,W,1)
            HESS(I,J) = HESS(I,J)+HIJ
            DO K = 1,NSYS
               W(K) = W(K)-HIJ*VECV(K,I)
            END DO
         END DO
C
C        Norm of new Arnoldi vector.
C
         HNEXT = DZNRM2(NSYS,W,1)
         HESS(J+1,J) = DCMPLX(HNEXT,0.0D0)
         MM = J
C        ---------------------------------------------------------------
C        Arnoldi breakdown.
C        ---------------------------------------------------------------
         IF (HNEXT .LE. 1.0D-14) THEN
            WRITE(6,'(A,I8,A,1PE14.6)')
     &      '  Arnoldi breakdown at iteration ',NITER,
     &      ', HNEXT = ',HNEXT
            GO TO 300
         ENDIF
C
C        Next Arnoldi vector.
C
         DO K = 1,NSYS
            VECV(K,J+1) = W(K)/DCMPLX(HNEXT,0.0D0)
         END DO
      END DO
C     ------------------------------------------------------------------
C     End Arnoldi cycle.
C     ------------------------------------------------------------------
  300 CONTINUE
C
      IF (MM .LE. 0) THEN
         INFO = -20
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Construct the small least-squares system:
C     ------------------------------------------------------------------
      DO J = 1,MM
         DO I = 1,MM+1
            HCOPY(I,J) = HESS(I,J)
         END DO
      END DO
      DO I = 1,MM+1
         RHS(I,1) = DCMPLX(0.0D0,0.0D0)
      END DO
      RHS(1,1) = DCMPLX(BETA,0.0D0)
C     ------------------------------------------------------------------
C     Solve the complex least-squares problem.
C     ------------------------------------------------------------------
      CALL ZGELS
     I   ( 'N', MM+1, MM, 1,
     I     HCOPY, MRESTART+1,
     I     RHS, MRESTART+1,
     I     WORK, LWORK,
     O     INFO_LS )
      IF (INFO_LS .NE. 0) THEN
         INFO = -30
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Right-preconditioned solution update:
C     ------------------------------------------------------------------
      DO J = 1,MM
         DO I = 1,NSYS
            XSOL(I) = XSOL(I) + VECZ(I,J)*RHS(J,1)
         END DO
      END DO
C     ------------------------------------------------------------------
C     Recompute true residual:
C     ------------------------------------------------------------------
      CALL APPLY_QPP_OPERATOR_MFREE_SHIFTED
     I   ( NXY, NFFT, LXY, K1, MREF, WEIGHT,
     I     XGRID, YGRID, H, ALPHAS, BETAS,
     I     KX, KY, PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     I     XSOL,
     O     AX, SA, SB )
      DO I = 1,NSYS
         R(I) = B(I)-AX(I)
      END DO
      RNORM  = DZNRM2(NSYS,R,1)
      RELRES = RNORM/BNORM
      WRITE(6,'(A,I8,A,1PE14.6)')
     & '  GMRES iteration ',NITER,
     & '  relative residual = ',RELRES
C     ------------------------------------------------------------------
C     Convergence test.
C     ------------------------------------------------------------------
      IF (RNORM .LE. TOLABS) THEN
         INFO = 0
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Stagnation test.
C     ------------------------------------------------------------------
      IF (MM .EQ. MRESTART) THEN
         NCYCLE = NCYCLE + 1
         IF (NCYCLE .GT. 1) THEN
            RESCHANGE = DABS(RELRES-RELRES_OLD)
     &                / DMAX1(RELRES_OLD,1.0D-300)
            WRITE(6,'(A,1PE14.6)')
     &      '  Relative residual change        = ',RESCHANGE
            IF (RESCHANGE .LT. STAGTOL) THEN
               WRITE(6,*)
               WRITE(6,'(A)')
     &         '  GMRES FAILURE: STAGNATION DETECTED.'
               WRITE(6,'(A,I8)')
     &         '  Current iteration             = ',NITER
               WRITE(6,'(A,1PE14.6)')
     &         '  Previous relative residual    = ',RELRES_OLD
               WRITE(6,'(A,1PE14.6)')
     &         '  Current relative residual     = ',RELRES
               WRITE(6,'(A,1PE14.6)')
     &         '  Relative residual change      = ',RESCHANGE
               WRITE(6,'(A,1PE14.6)')
     &         '  Stagnation tolerance          = ',STAGTOL
               WRITE(6,*)
C
               INFO = 2
               GO TO 900
            ENDIF
         ENDIF
C
C        Save the true relative residual for the next restart cycle.
C
         RELRES_OLD = RELRES
      ENDIF
C     ------------------------------------------------------------------
C     Continue with a new restart cycle.
C     ------------------------------------------------------------------
      GO TO 100
C     ------------------------------------------------------------------
C     Deallocate workspace.
C     ------------------------------------------------------------------
  900 CONTINUE
C
      IF (ALLOCATED(WORK))  DEALLOCATE(WORK)
      IF (ALLOCATED(RHS))   DEALLOCATE(RHS)
      IF (ALLOCATED(AX))    DEALLOCATE(AX)
      IF (ALLOCATED(W))     DEALLOCATE(W)
      IF (ALLOCATED(R))     DEALLOCATE(R)
      IF (ALLOCATED(HCOPY)) DEALLOCATE(HCOPY)
      IF (ALLOCATED(HESS))  DEALLOCATE(HESS)
      IF (ALLOCATED(VECZ))  DEALLOCATE(VECZ)
      IF (ALLOCATED(VECV))  DEALLOCATE(VECV)
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE APPLY_QPP_OPERATOR_MFREE_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF, WEIGHT,
     I            X, Y, H, ALPHAS, BETAS,
     I            KX, KY, PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     I            XVEC,
     O            YVEC, SA, SB )
C     ------------------------------------------------------------------
C     Compute
C             YVEC = WEIGHT * QPP * XVEC
C     without constructing QPP, for a shifted Fourier grid.
C     ------------------------------------------------------------------
      IMPLICIT NONE

C     --- module arguments ---
      INTEGER          NXY, NFFT
      DOUBLE PRECISION LXY, K1, WEIGHT
      COMPLEX*16       MREF
      DOUBLE PRECISION X(-NXY/2:NXY/2-1)
      DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
      DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                   -NXY/2:NXY/2-1)
      DOUBLE PRECISION ALPHAS(-NXY/2:NXY/2-1,
     &                       -NXY/2:NXY/2-1)
      DOUBLE PRECISION BETAS(-NXY/2:NXY/2-1,
     &                      -NXY/2:NXY/2-1)

C     --- shifted Fourier-grid quantities ---
      DOUBLE PRECISION KX(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION KY(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION PHIVEC(3,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ1A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ2A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH1P(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH2P(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)

C     --- input and output vectors ---
      COMPLEX*16 XVEC(2*NFFT*NFFT)
      COMPLEX*16 YVEC(2*NFFT*NFFT)

C     --- surface work arrays ---
      COMPLEX*16 SA(3,-NXY/2:NXY/2-1,
     &                 -NXY/2:NXY/2-1)
      COMPLEX*16 SB(3,-NXY/2:NXY/2-1,
     &                 -NXY/2:NXY/2-1)

C     --- local variables ---
      INTEGER          NH, NFH
      INTEGER          P, Q
      INTEGER          U1, V1, U, V
      INTEGER          N1, N
      DOUBLE PRECISION PI, DX
      DOUBLE PRECISION G1, G2, G3
      DOUBLE PRECISION PHASEXY
      COMPLEX*16       PREF
      COMPLEX*16       EIN, EOUT, ARG
      COMPLEX*16       XX1, XX2
      COMPLEX*16       S1, S2, S3
      COMPLEX*16       T1, T2, T3
      COMPLEX*16       CAX1, CAX2, CAX3
      COMPLEX*16       CBX1, CBX2, CBX3
      COMPLEX*16       VAL1, VAL2
      COMPLEX*16       SUM1, SUM2
      COMPLEX*16       IMAGU

      PARAMETER       ( PI = 3.141592653589793238462643D0 )
C     ------------------------------------------------------------------
C     Initialization.
C     ------------------------------------------------------------------
      NH   = NXY/2
      NFH  = NFFT/2
      DX   = LXY/DBLE(NXY)
      IMAGU = DCMPLX(0.0D0,1.0D0)
C     ------------------------------------------------------------------
C     Construct the two three-component fields SA and SB on the rough
C     surface.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(P,Q,U1,V1,N1,PHASEXY,ARG,EIN,XX1,XX2)
C$OMP& PRIVATE(S1,S2,S3,T1,T2,T3)
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            S1 = DCMPLX(0.0D0,0.0D0)
            S2 = DCMPLX(0.0D0,0.0D0)
            S3 = DCMPLX(0.0D0,0.0D0)

            T1 = DCMPLX(0.0D0,0.0D0)
            T2 = DCMPLX(0.0D0,0.0D0)
            T3 = DCMPLX(0.0D0,0.0D0)
            DO V1 = -NFH,NFH-1
               DO U1 = -NFH,NFH-1
                  N1  = 1+(V1+NFH)*NFFT+(U1+NFH)
                  XX1 = XVEC(2*N1-1)
                  XX2 = XVEC(2*N1  )
C                 ------------------------------------------------------
C                 Input-mode phase on the shifted grid
C                 ------------------------------------------------------
                  PHASEXY = KX(U1)*X(P) + KY(V1)*Y(Q)
                  ARG = DCMPLX(PHASEXY,0.0D0)
     &                + KZ2A(U1,V1)*DCMPLX(H(P,Q),0.0D0)
                  EIN = CDEXP(IMAGU*ARG)
C                 ------------------------------------------------------
C                 SA contribution.
C                 ------------------------------------------------------
                  S1 = S1+EIN*(DCMPLX(PHIVEC(1,U1,V1),0.0D0)*XX1
     &               + TH2P(1,U1,V1)*XX2)
                  S2 = S2+EIN*(DCMPLX(PHIVEC(2,U1,V1),0.0D0)*XX1
     &               + TH2P(2,U1,V1)*XX2)
                  S3 = S3+EIN*(DCMPLX(PHIVEC(3,U1,V1),0.0D0)*XX1
     &               + TH2P(3,U1,V1)*XX2)
C                 ------------------------------------------------------
C                 SB contribution.
C                 ------------------------------------------------------
                  T1 = T1+EIN*(TH2P(1,U1,V1)*XX1
     &                -DCMPLX(PHIVEC(1,U1,V1),0.0D0)*XX2)

                  T2 = T2+EIN*(TH2P(2,U1,V1)*XX1
     &                -DCMPLX(PHIVEC(2,U1,V1),0.0D0)*XX2)

                  T3 = T3+EIN*(TH2P(3,U1,V1)*XX1
     &                -DCMPLX(PHIVEC(3,U1,V1),0.0D0)*XX2)
               END DO
            END DO

            SA(1,P,Q) = S1
            SA(2,P,Q) = S2
            SA(3,P,Q) = S3

            SB(1,P,Q) = T1
            SB(2,P,Q) = T2
            SB(3,P,Q) = T3
         END DO
      END DO

C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Project the surface fields onto every output Fourier mode.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,N,P,Q,G1,G2,G3,PHASEXY,ARG,EOUT,PREF)
C$OMP& PRIVATE(CAX1,CAX2,CAX3,CBX1,CBX2,CBX3)
C$OMP& PRIVATE(VAL1,VAL2,SUM1,SUM2)
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            SUM1 = DCMPLX(0.0D0,0.0D0)
            SUM2 = DCMPLX(0.0D0,0.0D0)
            DO Q = -NH,NH-1
               DO P = -NH,NH-1
                  G1 = ALPHAS(P,Q)
                  G2 = BETAS(P,Q)
                  G3 = -1.0D0
C                 ------------------------------------------------------
C                 G x SA.
C                 ------------------------------------------------------
                  CAX1 = DCMPLX(G2,0.0D0)*SA(3,P,Q)
     &                 - DCMPLX(G3,0.0D0)*SA(2,P,Q)
                  CAX2 = DCMPLX(G3,0.0D0)*SA(1,P,Q)
     &                 - DCMPLX(G1,0.0D0)*SA(3,P,Q)
                  CAX3 = DCMPLX(G1,0.0D0)*SA(2,P,Q)
     &                 - DCMPLX(G2,0.0D0)*SA(1,P,Q)
C                 ------------------------------------------------------
C                 G x SB.
C                 ------------------------------------------------------
                  CBX1 = DCMPLX(G2,0.0D0)*SB(3,P,Q)
     &                 - DCMPLX(G3,0.0D0)*SB(2,P,Q)
                  CBX2 = DCMPLX(G3,0.0D0)*SB(1,P,Q)
     &                 - DCMPLX(G1,0.0D0)*SB(3,P,Q)
                  CBX3 = DCMPLX(G1,0.0D0)*SB(2,P,Q)
     &                 - DCMPLX(G2,0.0D0)*SB(1,P,Q)
C                 ------------------------------------------------------
C                 Output polarization projection.
C                 ------------------------------------------------------
                  VAL1 = TH1P(1,U,V)*CAX1
     &                + TH1P(2,U,V)*CAX2
     &                + TH1P(3,U,V)*CAX3
     &                - MREF*(DCMPLX(PHIVEC(1,U,V),0.0D0)*CBX1
     &                + DCMPLX(PHIVEC(2,U,V),0.0D0)*CBX2
     &                + DCMPLX(PHIVEC(3,U,V),0.0D0)*CBX3)

                  VAL2 =-DCMPLX(PHIVEC(1,U,V),0.0D0)*CAX1
     &                 - DCMPLX(PHIVEC(2,U,V),0.0D0)*CAX2
     &                 - DCMPLX(PHIVEC(3,U,V),0.0D0)*CAX3
     &                 - MREF*(TH1P(1,U,V)*CBX1
     &                 + TH1P(2,U,V)*CBX2
     &                 + TH1P(3,U,V)*CBX3)
C                 ------------------------------------------------------
C                 Output-mode phase on the shifted grid:
C                 ------------------------------------------------------
                  PHASEXY = KX(U)*X(P)+KY(V)*Y(Q)
                  ARG = DCMPLX(PHASEXY,0.0D0)
     &                + KZ1A(U,V)*DCMPLX(H(P,Q),0.0D0)
                  EOUT = CDEXP(-IMAGU*ARG)
                  SUM1 = SUM1+EOUT*VAL1
                  SUM2 = SUM2+EOUT*VAL2
               END DO
            END DO
C           ------------------------------------------------------------
C           QPP normalization.
C           ------------------------------------------------------------
            PREF = DCMPLX(K1/(8.0D0*PI*PI),0.0D0)/KZ1A(U,V)
            PREF = PREF*DCMPLX(DX*DX*WEIGHT,0.0D0)
            N = 1+(V+NFH)*NFFT+(U+NFH)
            YVEC(2*N-1) = PREF*SUM1
            YVEC(2*N  ) = PREF*SUM2
         END DO
      END DO
C$OMP END PARALLEL DO

      RETURN
      END
C     ******************************************************************
      SUBROUTINE BLOCK_JACOBI_SETUP_MFREE_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF, WEIGHT,
     I            H, ALPHAS, BETAS,
     I            PHIVEC, KZ1A, KZ2A, TH1P, TH2P,
     O            MINV, INFO )
C     ------------------------------------------------------------------
C     Construct the inverse diagonal 2 x 2 blocks of
C                         A = WEIGHT * QPP
C     for the shifted Fourier grid.
C     ------------------------------------------------------------------
      IMPLICIT NONE

      INTEGER          NXY, NFFT, INFO
      DOUBLE PRECISION LXY, K1, WEIGHT
      COMPLEX*16       MREF

      DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                   -NXY/2:NXY/2-1)
      DOUBLE PRECISION ALPHAS(-NXY/2:NXY/2-1,
     &                       -NXY/2:NXY/2-1)
      DOUBLE PRECISION BETAS(-NXY/2:NXY/2-1,
     &                      -NXY/2:NXY/2-1)

      DOUBLE PRECISION PHIVEC(3,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ1A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ2A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH1P(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH2P(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)

      COMPLEX*16 MINV(2,2,-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)

      INTEGER          NH, NFH, U, V, P, Q, I, J
      DOUBLE PRECISION PI, DX, G(3), SCALE
      DOUBLE PRECISION PHI1(3), PHI2(3)
      COMPLEX*16       THETA1(3), THETA2(3)
      COMPLEX*16       GLOC(2,2), SUMQ(2,2)
      COMPLEX*16       EFAC, PHASEZ, PREF
      COMPLEX*16       A11, A12, A21, A22, DET
      COMPLEX*16       IMAGU
      LOGICAL          PRINTOUT

      PARAMETER       ( PI = 3.141592653589793238462643D0 )

      PRINTOUT = .FALSE.

      INFO  = 0
      NH    = NXY/2
      NFH   = NFFT/2
      DX    = LXY/DBLE(NXY)
      IMAGU = DCMPLX(0.0D0,1.0D0)

C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,P,Q,I,J,G,PHI1,PHI2,THETA1,THETA2)
C$OMP& PRIVATE(GLOC,SUMQ,EFAC,PHASEZ,PREF)
C$OMP& PRIVATE(A11,A12,A21,A22,DET,SCALE)
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            DO I = 1,3
               PHI1(I)   = PHIVEC(I,U,V)
               PHI2(I)   = PHIVEC(I,U,V)
               THETA1(I) = TH1P(I,U,V)
               THETA2(I) = TH2P(I,U,V)
            END DO
            DO J = 1,2
               DO I = 1,2
                  SUMQ(I,J) = DCMPLX(0.0D0,0.0D0)
               END DO
            END DO

C           For a diagonal Fourier block, U1=U and V1=V.  Therefore
C           the horizontal phase difference vanishes and only
C                (KZ2(U,V)-KZ1(U,V))*H(P,Q)
C           remains in the exponential.
C
            DO Q = -NH,NH-1
               DO P = -NH,NH-1
                  G(1) = ALPHAS(P,Q)
                  G(2) = BETAS(P,Q)
                  G(3) = -1.0D0
                  CALL LOCAL_G_MATRIX
     I               ( G, PHI1, THETA1, PHI2, THETA2, MREF,
     O                 GLOC )
                  PHASEZ = (KZ2A(U,V)-KZ1A(U,V))
     &                     *DCMPLX(H(P,Q),0.0D0)
                  EFAC = CDEXP(IMAGU*PHASEZ)
                  DO J = 1,2
                     DO I = 1,2
                        SUMQ(I,J) = SUMQ(I,J)+GLOC(I,J)*EFAC
                     END DO
                  END DO
               END DO
            END DO

            PREF = DCMPLX(K1/(8.0D0*PI*PI),0.0D0)
     &           / KZ1A(U,V)
            PREF = PREF*DCMPLX(DX*DX*WEIGHT,0.0D0)
            A11 = PREF*SUMQ(1,1)
            A12 = PREF*SUMQ(1,2)
            A21 = PREF*SUMQ(2,1)
            A22 = PREF*SUMQ(2,2)
            DET = A11*A22-A12*A21
            SCALE = DMAX1(CDABS(A11),CDABS(A12),
     &                    CDABS(A21),CDABS(A22),1.0D0)

            IF (CDABS(DET) .LE. 1.0D-14*SCALE*SCALE) THEN
C$OMP CRITICAL(BJ_SHIFTED_INFO)
               INFO = 1
C$OMP END CRITICAL(BJ_SHIFTED_INFO)
            ELSE
               MINV(1,1,U,V) =  A22/DET
               MINV(1,2,U,V) = -A12/DET
               MINV(2,1,U,V) = -A21/DET
               MINV(2,2,U,V) =  A11/DET
            ENDIF
         END DO
      END DO
C$OMP END PARALLEL DO

      IF ( PRINTOUT ) THEN
        WRITE(6,'(/,A)')
     & 'BLOCK-JACOBI ROUGH-SURFACE PRECONDITIONER'
        WRITE(6,'(A)')
     & 'Diagonal 2 x 2 blocks of shifted rough QPP were inverted.'
      END IF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE APPLY_BLOCK_JACOBI_MFREE_SHIFTED
     I          ( NFFT, MINV, X,
     O            Y )
C     ------------------------------------------------------------------
C     Apply the inverse block-Jacobi preconditioner
C                         Y = M_J^{-1} X.
C     ------------------------------------------------------------------
      IMPLICIT NONE

      INTEGER          NFFT
      COMPLEX*16 MINV(2,2,-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)
      COMPLEX*16 X(2*NFFT*NFFT), Y(2*NFFT*NFFT)

      INTEGER          NFH, U, V, N
      COMPLEX*16       X1, X2

      NFH = NFFT/2

C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,N,X1,X2)
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            N  = 1+(V+NFH)*NFFT+(U+NFH)
            X1 = X(2*N-1)
            X2 = X(2*N  )
            Y(2*N-1) = MINV(1,1,U,V)*X1
     &                 +MINV(1,2,U,V)*X2
            Y(2*N  ) = MINV(2,1,U,V)*X1
     &                 +MINV(2,2,U,V)*X2
         END DO
      END DO
C$OMP END PARALLEL DO

      RETURN
      END
C     ******************************************************************
      SUBROUTINE FLAT_PRECONDITIONER_SETUP_MFREE_SHIFTED
     I          ( NFFT, LXY, K1, MREF, WEIGHT,
     I            PHIVEC, KZ1A, TH1P, TH2P,
     O            MINV, INFO )
C     ------------------------------------------------------------------
C     Construct the exact flat-surface preconditioner for the shifted
C     matrix-free QPP operator.
C
C     INFO = 0 : successful setup.
C     INFO = 1 : at least one flat block was numerically singular.
C                Such a block is replaced by the identity.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- module arguments ---
      INTEGER          NFFT, INFO
      DOUBLE PRECISION LXY, K1, WEIGHT
      COMPLEX*16       MREF
      DOUBLE PRECISION PHIVEC(3,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
      COMPLEX*16       KZ1A(-NFFT/2:NFFT/2-1,
     &                      -NFFT/2:NFFT/2-1)
      COMPLEX*16       TH1P(3,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
      COMPLEX*16       TH2P(3,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
      COMPLEX*16       MINV(2,2,-NFFT/2:NFFT/2-1,
     &                           -NFFT/2:NFFT/2-1)
C
C     --- local variables ---
      INTEGER          NFH
      INTEGER          U, V, I
      INTEGER          NBAD
      INTEGER          UMIN, VMIN
      DOUBLE PRECISION PI
      DOUBLE PRECISION G(3)
      DOUBLE PRECISION PHI1(3), PHI2(3)
      DOUBLE PRECISION DETABS
      DOUBLE PRECISION BSCALE
      DOUBLE PRECISION RDET
      DOUBLE PRECISION RDETMIN
      DOUBLE PRECISION MINVMAX
      DOUBLE PRECISION MINVLOC
      COMPLEX*16       THETA1(3), THETA2(3)
      COMPLEX*16       GLOC(2,2)
      COMPLEX*16       PREF
      COMPLEX*16       A11, A12, A21, A22
      COMPLEX*16       DET

      PARAMETER       ( PI = 3.141592653589793238462643D0 )
C     ------------------------------------------------------------------
C     Initialization.
C     ------------------------------------------------------------------
      NFH  = NFFT/2
      INFO = 0
      NBAD = 0

      RDETMIN = 1.0D100
      MINVMAX = 0.0D0

      UMIN = 0
      VMIN = 0
C     ------------------------------------------------------------------
C     Flat-surface vector
C     ------------------------------------------------------------------
      G(1) =  0.0D0
      G(2) =  0.0D0
      G(3) = -1.0D0
C     ------------------------------------------------------------------
C     Construct and invert the independent 2 x 2 Fourier blocks.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,I,PHI1,PHI2,THETA1,THETA2,GLOC)
C$OMP& PRIVATE(PREF,A11,A12,A21,A22,DET,DETABS)
C$OMP& PRIVATE(BSCALE,RDET,MINVLOC)
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
C           -------------------------------------------------------------
C           Polarization vectors for the same transverse Fourier mode
C           in media 1 and 2.
C           -------------------------------------------------------------
            DO I = 1,3
               PHI1(I)   = PHIVEC(I,U,V)
               PHI2(I)   = PHIVEC(I,U,V)

               THETA1(I) = TH1P(I,U,V)
               THETA2(I) = TH2P(I,U,V)
            END DO
C           -------------------------------------------------------------
C           Local polarization matrix for an exactly flat surface.
C           -------------------------------------------------------------
            CALL LOCAL_G_MATRIX
     I         ( G, PHI1, THETA1,
     I           PHI2, THETA2, MREF,
     O           GLOC )
C           -------------------------------------------------------------
C           Exact flat-surface prefactor.
C           -------------------------------------------------------------
            PREF = DCMPLX(K1*LXY*LXY*WEIGHT/(8.0D0*PI*PI),0.0D0)
     &           / KZ1A(U,V)
C
C           Flat-surface 2 x 2 block.
C
            A11 = PREF*GLOC(1,1)
            A12 = PREF*GLOC(1,2)
            A21 = PREF*GLOC(2,1)
            A22 = PREF*GLOC(2,2)
C
C           Determinant.
C
            DET    = A11*A22-A12*A21
            DETABS = CDABS(DET)
C           -------------------------------------------------------------
C           Scale-independent determinant diagnostic.
C           -------------------------------------------------------------
            BSCALE = CDABS(A11)+CDABS(A12)
     &             + CDABS(A21)+CDABS(A22)
            IF (BSCALE .GT. 0.0D0) THEN
               RDET = DETABS/(BSCALE*BSCALE)
            ELSE
               RDET = 0.0D0
            ENDIF
C
C           Save global minimum normalized determinant.
C$OMP CRITICAL(FLAT_RDET)
            IF (RDET .LT. RDETMIN) THEN
               RDETMIN = RDET
               UMIN    = U
               VMIN    = V
            ENDIF
C$OMP END CRITICAL(FLAT_RDET)
C           -------------------------------------------------------------
C           Numerical singularity test.
C           -------------------------------------------------------------
            IF ((BSCALE .LE. 0.0D0) .OR.
     &          (DETABS .LE. 1.0D-14*BSCALE*BSCALE)) THEN
C
C              Use identity for an exceptional singular flat block.
C
               MINV(1,1,U,V) = DCMPLX(1.0D0,0.0D0)
               MINV(1,2,U,V) = DCMPLX(0.0D0,0.0D0)
               MINV(2,1,U,V) = DCMPLX(0.0D0,0.0D0)
               MINV(2,2,U,V) = DCMPLX(1.0D0,0.0D0)
C$OMP ATOMIC
               NBAD = NBAD+1
            ELSE
C              ----------------------------------------------------------
C              Exact inverse of the flat-surface block.
C              ----------------------------------------------------------
               MINV(1,1,U,V) =  A22/DET
               MINV(1,2,U,V) = -A12/DET

               MINV(2,1,U,V) = -A21/DET
               MINV(2,2,U,V) =  A11/DET
C
C              Maximum magnitude of an inverse entry.
C
               MINVLOC = DMAX1(CDABS(MINV(1,1,U,V)),
     &                   CDABS(MINV(1,2,U,V)),
     &                   CDABS(MINV(2,1,U,V)),
     &                   CDABS(MINV(2,2,U,V)))
C$OMP CRITICAL(FLAT_MINV)
               IF (MINVLOC .GT. MINVMAX) THEN
                  MINVMAX = MINVLOC
               ENDIF
C$OMP END CRITICAL(FLAT_MINV)
            ENDIF
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Diagnostics.
C     ------------------------------------------------------------------
      WRITE(6,'(/,A)')
     & 'FLAT-SURFACE PRECONDITIONER'
      WRITE(6,'(A)')
     & '---------------------------'

      WRITE(6,'(A,1PE16.8)')
     & 'Minimum normalized determinant = ',RDETMIN
      WRITE(6,'(A,2I8)')
     & 'Mode of minimum determinant U,V = ',UMIN,VMIN
      WRITE(6,'(A,1PE16.8)')
     & 'Maximum |MINV|                  = ',MINVMAX
      WRITE(6,'(A,I8)')
     & 'Singular flat blocks            = ',NBAD
      IF (NBAD .GT. 0) THEN
         INFO = 1
      ELSE
         INFO = 0
      ENDIF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE APPLY_FLAT_PRECONDITIONER_MFREE_SHIFTED
     I          ( NFFT, MINV, XVEC,
     O            ZVEC )
C     ------------------------------------------------------------------
C     Apply the inverse flat-surface preconditioner:
C                         Z = M_FLAT^{-1} X.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER          NFFT
      COMPLEX*16       MINV(2,2,-NFFT/2:NFFT/2-1,
     &                           -NFFT/2:NFFT/2-1)
      COMPLEX*16       XVEC(2*NFFT*NFFT)
      COMPLEX*16       ZVEC(2*NFFT*NFFT)
      INTEGER          NFH
      INTEGER          U, V, N
      COMPLEX*16       X1, X2

      NFH = NFFT/2

C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,N,X1,X2)
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
C
C           Global vector index corresponding to Fourier mode (U,V).
C
            N  = 1+(V+NFH)*NFFT+(U+NFH)
            X1 = XVEC(2*N-1)
            X2 = XVEC(2*N)
C
C           Apply the inverse 2 x 2 flat-surface block.
C
            ZVEC(2*N-1) = MINV(1,1,U,V)*X1
     &                  + MINV(1,2,U,V)*X2
            ZVEC(2*N) = MINV(2,1,U,V)*X1
     &                + MINV(2,2,U,V)*X2
         END DO
      END DO
C$OMP END PARALLEL DO
      RETURN
      END
C     ******************************************************************
      SUBROUTINE SOLVE_REFLECTION_OPERATOR_ONE_GMRES_MFREE_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF,
     I            K0X, K0Y,
     I            X, Y, H, NX, NY, NZ,
     I            MAXIT, MRESTART, RTOL,
     O            R21, RCOND_EST, RESMAX, INFO )
C     ------------------------------------------------------------------
C     Matrix-free restarted right-preconditioned GMRES solution of the
C     direct reflection-operator equation
C
C       INT Q(k2perp,k1perp) *R21(k1perp,k0perp) d^2 k1perp
C       = P(k2perp,k0perp).
C
C     INFO:
C        0 : successful solution
C
C      101 : polarization 1, MAXIT reached
C      102 : polarization 2, MAXIT reached
C
C      111 : polarization 1, GMRES stagnation
C      112 : polarization 2, GMRES stagnation
C
C      121 : polarization 1, internal GMRES failure
C      122 : polarization 2, internal GMRES failure
C
C      < 0 : input, allocation, setup, or preconditioner failure
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT, MAXIT, MRESTART, INFO
      DOUBLE PRECISION LXY, K1
      DOUBLE PRECISION K0X, K0Y
      DOUBLE PRECISION RTOL
      DOUBLE PRECISION RCOND_EST, RESMAX
      COMPLEX*16       MREF
C
      DOUBLE PRECISION X(-NXY/2:NXY/2-1)
      DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
C
      DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                   -NXY/2:NXY/2-1)
      DOUBLE PRECISION NX(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NY(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NZ(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
C
      COMPLEX*16       R21(2,2,-NFFT/2:NFFT/2-1,
     &                        -NFFT/2:NFFT/2-1)
C
C     --- local variables ---
      INTEGER          NH, NFH, NM, NSYS
      INTEGER          I, U, V, N
      INTEGER          U1, V1, N1
      INTEGER          IERR, ISTAT
C
      INTEGER          NITER1, NITER2
      INTEGER          INFOGM1, INFOGM2
C
      DOUBLE PRECISION PI, DK, WEIGHT
      DOUBLE PRECISION ATOL
      DOUBLE PRECISION RELRES1, RELRES2
      DOUBLE PRECISION K0PERP2
C
C     --- shifted Fourier-grid data ---
      DOUBLE PRECISION, ALLOCATABLE :: KX(:), KY(:)
      DOUBLE PRECISION, ALLOCATABLE :: PHIVEC(:,:,:)
      DOUBLE PRECISION, ALLOCATABLE :: ALPHAS(:,:), BETAS(:,:)
C
      COMPLEX*16, ALLOCATABLE :: KZ1A(:,:), KZ2A(:,:)
      COMPLEX*16, ALLOCATABLE :: TH1M(:,:,:), TH2M(:,:,:)
C
C     --- block-Jacobi inverse ---
      COMPLEX*16, ALLOCATABLE :: MINV(:,:,:,:)
C
C     --- P right-hand side ---
      COMPLEX*16, ALLOCATABLE :: PRHS(:,:,:,:)
C
C     --- GMRES right-hand sides and solutions ---
      COMPLEX*16, ALLOCATABLE ::
     &                 B1(:), B2(:), X1(:), X2(:)
C
C     --- matrix-free surface work arrays ---
      COMPLEX*16, ALLOCATABLE ::
     &                 SA(:,:,:), SB(:,:,:)
C
      PARAMETER       ( PI = 3.141592653589793238462643D0 )
      PARAMETER       ( ATOL = 0.0D0 )
C     The public solver specifies RTOL only. Its RHS scales as area.
C
C     ------------------------------------------------------------------
C     Initialization.
C     ------------------------------------------------------------------
      INFO      = 0
      RCOND_EST = -1.0D0
      RESMAX    = 0.0D0
C     ------------------------------------------------------------------
C     Input checks.
C     ------------------------------------------------------------------
      IF (MOD(NXY,2) .NE. 0 .OR.
     &    MOD(NFFT,2) .NE. 0 .OR.
     &    NXY .LT. 2 .OR.
     &    NFFT .LT. 2 .OR.
     &    LXY .LE. 0.0D0 .OR.
     &    K1 .LE. 0.0D0 .OR.
     &    MRESTART .LT. 1 .OR.
     &    MAXIT .LT. 1 .OR.
     &    RTOL .LE. 0.0D0) THEN
         INFO = -1
         RETURN
      ENDIF
C
C     Physical incident wave must propagate in medium 1.
C
      K0PERP2 = K0X*K0X+K0Y*K0Y
C
      IF (K0PERP2 .GE. K1*K1) THEN
         INFO = -2
         RETURN
      ENDIF
C
      NH   = NXY/2
      NFH  = NFFT/2
      NM   = NFFT*NFFT
      NSYS = 2*NM
C
      DK     = 2.0D0*PI/LXY
      WEIGHT = DK*DK
C     ------------------------------------------------------------------
C     Allocate arrays.
C     ------------------------------------------------------------------
      ALLOCATE(KX(-NFH:NFH-1),
     &         KY(-NFH:NFH-1),
     &         PHIVEC(3,-NFH:NFH-1,-NFH:NFH-1),
     &         KZ1A(-NFH:NFH-1,-NFH:NFH-1),
     &         KZ2A(-NFH:NFH-1,-NFH:NFH-1),
     &         TH1M(3,-NFH:NFH-1,-NFH:NFH-1),
     &         TH2M(3,-NFH:NFH-1,-NFH:NFH-1),
     &         ALPHAS(-NH:NH-1,-NH:NH-1),
     &         BETAS(-NH:NH-1,-NH:NH-1),
     &         MINV(2,2,-NFH:NFH-1,-NFH:NFH-1),
     &         PRHS(2,2,-NFH:NFH-1,-NFH:NFH-1),
     &         B1(NSYS), B2(NSYS),
     &         X1(NSYS), X2(NSYS),
     &         SA(3,-NH:NH-1,-NH:NH-1),
     &         SB(3,-NH:NH-1,-NH:NH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Precompute shifted-grid quantities.
C     ------------------------------------------------------------------
      CALL SETUP_Q_REFLECTION_MFREE_DATA_SHIFTED
     I   ( NXY, NFFT, LXY, K1, MREF,
     I     K0X, K0Y,
     I     NX, NY, NZ,
     O     KX, KY, PHIVEC, KZ1A, KZ2A,
     O     TH1M, TH2M,
     O     ALPHAS, BETAS, ISTAT )
C
      IF (ISTAT .NE. 0) THEN
         WRITE(6,'(A,I8)')
     &      'QREF matrix-free setup failed, ISTAT = ',ISTAT
         INFO = -20
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Compute P(k2perp,k0perp), i.e. the two actual right-hand sides.
C     ------------------------------------------------------------------
      CALL COMPUTE_P_RHS_FAST_SHIFTED
     I   ( NXY, NFFT, LXY, K1, MREF,
     I     K0X, K0Y,
     I     X, Y, H, NX, NY, NZ,
     O     PRHS, ISTAT )
C
      IF (ISTAT .NE. 0) THEN
         WRITE(6,'(A,I8)')
     &      'P right-hand-side setup failed, ISTAT = ',ISTAT
         INFO = -21
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Construct inverse diagonal 2 x 2 blocks of
C                     A = WEIGHT*QREF.
C     ------------------------------------------------------------------
      CALL BLOCK_JACOBI_SETUP_QREF_MFREE_SHIFTED
     I   ( NXY, NFFT, LXY, MREF, WEIGHT,
     I     H, ALPHAS, BETAS,
     I     PHIVEC, KZ1A, KZ2A, TH1M, TH2M,
     O     MINV, ISTAT )
C
      IF (ISTAT .NE. 0) THEN
         WRITE(6,'(A,I8)')
     &      'QREF block-Jacobi setup failed, ISTAT = ',ISTAT
         INFO = -22
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Pack the two P columns into the two GMRES right-hand sides.
C     ------------------------------------------------------------------
      DO I = 1,NSYS
         B1(I) = DCMPLX(0.0D0,0.0D0)
         B2(I) = DCMPLX(0.0D0,0.0D0)
C
         X1(I) = DCMPLX(0.0D0,0.0D0)
         X2(I) = DCMPLX(0.0D0,0.0D0)
      END DO
C
      DO V1 = -NFH,NFH-1
         DO U1 = -NFH,NFH-1
            N1 = 1+(V1+NFH)*NFFT+(U1+NFH)
C
C           Incident polarization 1.
C
            B1(2*N1-1) = PRHS(1,1,U1,V1)
            B1(2*N1  ) = PRHS(2,1,U1,V1)
C
C           Incident polarization 2.
C
            B2(2*N1-1) = PRHS(1,2,U1,V1)
            B2(2*N1  ) = PRHS(2,2,U1,V1)
         END DO
      END DO
C     ------------------------------------------------------------------
C     First incident polarization.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     & 'Direct reflection equation GMRES: polarization 1'
      CALL GMRES_RESTART_QREF_MFREE_SHIFTED
     I   ( NXY, NFFT, LXY, MREF, WEIGHT,
     I     X, Y, H, ALPHAS, BETAS,
     I     KX, KY, PHIVEC, KZ1A, KZ2A, TH1M, TH2M,
     I     MINV,
     I     B1, MRESTART, MAXIT, RTOL, ATOL,
     O     X1, SA, SB, NITER1, RELRES1, INFOGM1 )
      WRITE(6,'(A,I8)')
     & 'GMRES iterations, polarization 1 = ',NITER1
      WRITE(6,'(A,1PE14.6)')
     & 'GMRES relative residual           = ',RELRES1
      IF (INFOGM1 .NE. 0) THEN
         RESMAX = RELRES1
         IF (INFOGM1 .EQ. 1) THEN
            INFO = 101
         ELSE IF (INFOGM1 .EQ. 2) THEN
            INFO = 111
         ELSE
            INFO = 121
         ENDIF
C
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Second incident polarization.
C     ------------------------------------------------------------------
      WRITE(6,*)
      WRITE(6,'(A)')
     & 'Direct reflection equation GMRES: polarization 2'
      CALL GMRES_RESTART_QREF_MFREE_SHIFTED
     I   ( NXY, NFFT, LXY, MREF, WEIGHT,
     I     X, Y, H, ALPHAS, BETAS,
     I     KX, KY, PHIVEC, KZ1A, KZ2A, TH1M, TH2M,
     I     MINV,
     I     B2, MRESTART, MAXIT, RTOL, ATOL,
     O     X2, SA, SB, NITER2, RELRES2, INFOGM2 )
      WRITE(6,'(A,I8)')
     & 'GMRES iterations, polarization 2 = ',NITER2
      WRITE(6,'(A,1PE14.6)')
     & 'GMRES relative residual           = ',RELRES2
      IF (INFOGM2 .NE. 0) THEN
         RESMAX = DMAX1(RELRES1,RELRES2)
         IF (INFOGM2 .EQ. 1) THEN
            INFO = 102
         ELSE IF (INFOGM2 .EQ. 2) THEN
            INFO = 112
         ELSE
            INFO = 122
         ENDIF
C
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Reconstruct R21.
C     ------------------------------------------------------------------
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            N = 1+(V+NFH)*NFFT+(U+NFH)
            R21(1,1,U,V) = X1(2*N-1)
            R21(2,1,U,V) = X1(2*N  )
            R21(1,2,U,V) = X2(2*N-1)
            R21(2,2,U,V) = X2(2*N  )
         END DO
      END DO
      RESMAX = DMAX1(RELRES1,RELRES2)
      INFO   = 0
C     ------------------------------------------------------------------
C     Deallocate.
C     ------------------------------------------------------------------
  900 CONTINUE
C
      IF (ALLOCATED(SB))       DEALLOCATE(SB)
      IF (ALLOCATED(SA))       DEALLOCATE(SA)
      IF (ALLOCATED(X2))       DEALLOCATE(X2)
      IF (ALLOCATED(X1))       DEALLOCATE(X1)
      IF (ALLOCATED(B2))       DEALLOCATE(B2)
      IF (ALLOCATED(B1))       DEALLOCATE(B1)
      IF (ALLOCATED(PRHS))     DEALLOCATE(PRHS)
      IF (ALLOCATED(MINV))     DEALLOCATE(MINV)
      IF (ALLOCATED(BETAS))    DEALLOCATE(BETAS)
      IF (ALLOCATED(ALPHAS))   DEALLOCATE(ALPHAS)
      IF (ALLOCATED(TH2M))     DEALLOCATE(TH2M)
      IF (ALLOCATED(TH1M))     DEALLOCATE(TH1M)
      IF (ALLOCATED(KZ2A))     DEALLOCATE(KZ2A)
      IF (ALLOCATED(KZ1A))     DEALLOCATE(KZ1A)
      IF (ALLOCATED(PHIVEC))   DEALLOCATE(PHIVEC)
      IF (ALLOCATED(KY))       DEALLOCATE(KY)
      IF (ALLOCATED(KX))       DEALLOCATE(KX)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE GMRES_RESTART_QREF_MFREE_SHIFTED
     I          ( NXY, NFFT, LXY, MREF, WEIGHT,
     I            XGRID, YGRID, H, ALPHAS, BETAS,
     I            KX, KY, PHIVEC, KZ1A, KZ2A, TH1M, TH2M,
     I            MINV,
     I            B, MRESTART, MAXIT, RTOL, ATOL,
     O            XSOL, SA, SB, NITER, RELRES, INFO )
C     ------------------------------------------------------------------
C     Restarted right-preconditioned GMRES for
C                      A X = B,
C     where
C                      A = WEIGHT*QREF.
C
C     INFO:
C        0 : convergence
C        1 : MAXIT reached
C        2 : stagnation
C      -10 : allocation failure
C      -20 : Arnoldi-cycle failure
C      -30 : ZGELS failure
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT
      INTEGER          MRESTART, MAXIT
      INTEGER          NITER, INFO
C
      DOUBLE PRECISION LXY, WEIGHT
      DOUBLE PRECISION RTOL, ATOL, RELRES
      COMPLEX*16       MREF
C
      DOUBLE PRECISION XGRID(-NXY/2:NXY/2-1)
      DOUBLE PRECISION YGRID(-NXY/2:NXY/2-1)
C
      DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                   -NXY/2:NXY/2-1)
      DOUBLE PRECISION ALPHAS(-NXY/2:NXY/2-1,
     &                        -NXY/2:NXY/2-1)
      DOUBLE PRECISION BETAS(-NXY/2:NXY/2-1,
     &                       -NXY/2:NXY/2-1)
C
      DOUBLE PRECISION KX(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION KY(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION PHIVEC(3,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 KZ1A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ2A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH1M(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH2M(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 MINV(2,2,-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 B(2*NFFT*NFFT)
      COMPLEX*16 XSOL(2*NFFT*NFFT)
C
      COMPLEX*16 SA(3,-NXY/2:NXY/2-1,
     &                -NXY/2:NXY/2-1)
      COMPLEX*16 SB(3,-NXY/2:NXY/2-1,
     &                -NXY/2:NXY/2-1)
C
C     --- local variables ---
      INTEGER          NSYS
      INTEGER          I, J, K, MM
      INTEGER          IERR, INFO_LS
      INTEGER          LWORK
      INTEGER          NCYCLE
C
      DOUBLE PRECISION BNORM, RNORM
      DOUBLE PRECISION BETA, HNEXT
      DOUBLE PRECISION TOLABS
      DOUBLE PRECISION RELRES_OLD
      DOUBLE PRECISION RESCHANGE
      DOUBLE PRECISION STAGTOL
C
      COMPLEX*16       HIJ
      COMPLEX*16       ZDOTC
      DOUBLE PRECISION DZNRM2
C
      EXTERNAL         ZDOTC, DZNRM2
C
C     --- GMRES arrays ---
      COMPLEX*16, ALLOCATABLE :: VECV(:,:)
      COMPLEX*16, ALLOCATABLE :: VECZ(:,:)
      COMPLEX*16, ALLOCATABLE :: HESS(:,:)
      COMPLEX*16, ALLOCATABLE :: HCOPY(:,:)
      COMPLEX*16, ALLOCATABLE :: R(:)
      COMPLEX*16, ALLOCATABLE :: W(:)
      COMPLEX*16, ALLOCATABLE :: AX(:)
      COMPLEX*16, ALLOCATABLE :: RHS(:,:)
      COMPLEX*16, ALLOCATABLE :: WORK(:)
C
      NSYS  = 2*NFFT*NFFT
      LWORK = 4*MRESTART+100
C
C     Same stagnation criterion as in the transition solver.
C
      STAGTOL = 2.0D-2
C     ------------------------------------------------------------------
C     Allocate.
C     ------------------------------------------------------------------
      ALLOCATE(VECV(NSYS,MRESTART+1),
     &         VECZ(NSYS,MRESTART),
     &         HESS(MRESTART+1,MRESTART),
     &         HCOPY(MRESTART+1,MRESTART),
     &         R(NSYS),
     &         W(NSYS),
     &         AX(NSYS),
     &         RHS(MRESTART+1,1),
     &         WORK(LWORK),
     &         STAT=IERR)

      IF (IERR .NE. 0) THEN
         INFO = -10
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Initialization.
C     ------------------------------------------------------------------
      NITER      = 0
      INFO       = 0
      RELRES     = 0.0D0
      RELRES_OLD = 0.0D0
      RESCHANGE  = 0.0D0
      NCYCLE     = 0
C
      DO I = 1,NSYS
         XSOL(I) = DCMPLX(0.0D0,0.0D0)
      END DO
      BNORM = DZNRM2(NSYS,B,1)
C
      IF (BNORM .EQ. 0.0D0) THEN
         RELRES = 0.0D0
         GO TO 900
      ENDIF
      TOLABS = DMAX1(ATOL,RTOL*BNORM)
C     ------------------------------------------------------------------
C     Initial true residual:
C                       R = B-A*X.
C     ------------------------------------------------------------------
      CALL APPLY_Q_REFLECTION_OPERATOR_MFREE_SHIFTED
     I   ( NXY, NFFT, LXY, MREF, WEIGHT,
     I     XGRID, YGRID, H, ALPHAS, BETAS,
     I     KX, KY, PHIVEC, KZ1A, KZ2A,
     I     TH1M, TH2M,
     I     XSOL,
     O     AX, SA, SB )
      DO I = 1,NSYS
         R(I) = B(I)-AX(I)
      END DO
      RNORM  = DZNRM2(NSYS,R,1)
      RELRES = RNORM/BNORM
      WRITE(6,'(A,1PE14.6)')
     & '  Initial GMRES relative residual = ',RELRES
      IF (RNORM .LE. TOLABS) GO TO 900
C     ------------------------------------------------------------------
C     Restart cycles.
C     ------------------------------------------------------------------
  100 CONTINUE
C
      IF (NITER .GE. MAXIT) THEN
         INFO = 1
         GO TO 900
      ENDIF
      BETA = RNORM
C
C     First Arnoldi vector.
C
      DO I = 1,NSYS
         VECV(I,1) = R(I)/DCMPLX(BETA,0.0D0)
      END DO
C
C     Initialize Hessenberg matrix.
C
      DO J = 1,MRESTART
         DO I = 1,MRESTART+1
            HESS(I,J) = DCMPLX(0.0D0,0.0D0)
         END DO
      END DO
C
      MM = 0
C     ------------------------------------------------------------------
C     Arnoldi iteration.
C     ------------------------------------------------------------------
      DO J = 1,MRESTART
         IF (NITER .GE. MAXIT) GO TO 300
C        ---------------------------------------------------------------
C        Right preconditioner:
C        ---------------------------------------------------------------
         CALL APPLY_BLOCK_JACOBI_MFREE_SHIFTED
     I      ( NFFT, MINV, VECV(1,J),
     O        VECZ(1,J) )
C        ---------------------------------------------------------------
C        Full corrected rough-surface operator:
C        ---------------------------------------------------------------
         CALL APPLY_Q_REFLECTION_OPERATOR_MFREE_SHIFTED
     I      ( NXY, NFFT, LXY, MREF, WEIGHT,
     I        XGRID, YGRID, H, ALPHAS, BETAS,
     I        KX, KY, PHIVEC, KZ1A, KZ2A,
     I        TH1M, TH2M,
     I        VECZ(1,J),
     O        W, SA, SB )
         NITER = NITER+1
C        ---------------------------------------------------------------
C        Modified Gram-Schmidt.
C        ---------------------------------------------------------------
         DO I = 1,J
            HIJ = ZDOTC(NSYS,VECV(1,I),1,W,1)
            HESS(I,J) = HIJ
            DO K = 1,NSYS
               W(K) = W(K)-HIJ*VECV(K,I)
            END DO
         END DO
C        ---------------------------------------------------------------
C        Second MGS pass for reorthogonalization.
C        ---------------------------------------------------------------
         DO I = 1,J
            HIJ = ZDOTC(NSYS,VECV(1,I),1,W,1)
            HESS(I,J) = HESS(I,J)+HIJ
            DO K = 1,NSYS
               W(K) = W(K)-HIJ*VECV(K,I)
            END DO
         END DO
         HNEXT = DZNRM2(NSYS,W,1)
         HESS(J+1,J) = DCMPLX(HNEXT,0.0D0)
         MM = J
C
C        Arnoldi breakdown.
C
         IF (HNEXT .LE. 1.0D-14) THEN
            WRITE(6,'(A,I8,A,1PE14.6)')
     &       '  Arnoldi breakdown at iteration ',NITER,
     &       ', HNEXT = ',HNEXT
            GO TO 300
         ENDIF
C
C        Next Arnoldi vector.
C
         DO K = 1,NSYS
            VECV(K,J+1) = W(K)/DCMPLX(HNEXT,0.0D0)
         END DO
      END DO
C     ------------------------------------------------------------------
C     End Arnoldi cycle.
C     ------------------------------------------------------------------
  300 CONTINUE
C
      IF (MM .LE. 0) THEN
         INFO = -20
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Small least-squares system:
C     ------------------------------------------------------------------
      DO J = 1,MM
         DO I = 1,MM+1
            HCOPY(I,J) = HESS(I,J)
         END DO
      END DO
      DO I = 1,MM+1
         RHS(I,1) = DCMPLX(0.0D0,0.0D0)
      END DO
      RHS(1,1) = DCMPLX(BETA,0.0D0)
      CALL ZGELS
     I   ( 'N', MM+1, MM, 1,
     I     HCOPY, MRESTART+1,
     I     RHS, MRESTART+1,
     I     WORK, LWORK,
     O     INFO_LS )
      IF (INFO_LS .NE. 0) THEN
         INFO = -30
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Right-preconditioned solution update:
C     ------------------------------------------------------------------
      DO J = 1,MM
         DO I = 1,NSYS
            XSOL(I) = XSOL(I)+VECZ(I,J)*RHS(J,1)
         END DO
      END DO
C     ------------------------------------------------------------------
C     True residual:
C                         R = B-A*X.
C     ------------------------------------------------------------------
      CALL APPLY_Q_REFLECTION_OPERATOR_MFREE_SHIFTED
     I   ( NXY, NFFT, LXY, MREF, WEIGHT,
     I     XGRID, YGRID, H, ALPHAS, BETAS,
     I     KX, KY, PHIVEC, KZ1A, KZ2A,
     I     TH1M, TH2M,
     I     XSOL,
     O     AX, SA, SB )
      DO I = 1,NSYS
         R(I) = B(I)-AX(I)
      END DO
      RNORM  = DZNRM2(NSYS,R,1)
      RELRES = RNORM/BNORM
      WRITE(6,'(A,I8,A,1PE14.6)')
     & '  GMRES iteration ',NITER,
     & '  relative residual = ',RELRES
C     ------------------------------------------------------------------
C     Convergence test.
C     ------------------------------------------------------------------
      IF (RNORM .LE. TOLABS) THEN
         INFO = 0
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Stagnation test after complete restart cycles.
C     ------------------------------------------------------------------
      IF (MM .EQ. MRESTART) THEN
         NCYCLE = NCYCLE+1
         IF (NCYCLE .GT. 1) THEN
            RESCHANGE = DABS(RELRES-RELRES_OLD)
     &                / DMAX1(RELRES_OLD,1.0D-300)
            WRITE(6,'(A,1PE14.6)')
     &       '  Relative residual change        = ',RESCHANGE
            IF (RESCHANGE .LT. STAGTOL) THEN
               WRITE(6,*)
               WRITE(6,'(A)')
     &          '  GMRES FAILURE: STAGNATION DETECTED.'
               WRITE(6,'(A,I8)')
     &          '  Current iteration             = ',NITER
               WRITE(6,'(A,1PE14.6)')
     &          '  Previous relative residual    = ',RELRES_OLD
               WRITE(6,'(A,1PE14.6)')
     &          '  Current relative residual     = ',RELRES
               WRITE(6,'(A,1PE14.6)')
     &          '  Relative residual change      = ',RESCHANGE
               INFO = 2
               GO TO 900
            ENDIF
         ENDIF
         RELRES_OLD = RELRES
      ENDIF
C
      GO TO 100
C     ------------------------------------------------------------------
C     Deallocate.
C     ------------------------------------------------------------------
  900 CONTINUE
C
      IF (ALLOCATED(WORK))  DEALLOCATE(WORK)
      IF (ALLOCATED(RHS))   DEALLOCATE(RHS)
      IF (ALLOCATED(AX))    DEALLOCATE(AX)
      IF (ALLOCATED(W))     DEALLOCATE(W)
      IF (ALLOCATED(R))     DEALLOCATE(R)
      IF (ALLOCATED(HCOPY)) DEALLOCATE(HCOPY)
      IF (ALLOCATED(HESS))  DEALLOCATE(HESS)
      IF (ALLOCATED(VECZ))  DEALLOCATE(VECZ)
      IF (ALLOCATED(VECV))  DEALLOCATE(VECV)
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE BLOCK_JACOBI_SETUP_QREF_MFREE_SHIFTED
     I          ( NXY, NFFT, LXY, MREF, WEIGHT,
     I            H, ALPHAS, BETAS,
     I            PHIVEC, KZ1A, KZ2A, TH1M, TH2M,
     O            MINV, INFO )
C     ------------------------------------------------------------------
C     Construct inverse diagonal 2 x 2 blocks of
C                         A = WEIGHT*QREF
C     for the corrected direct reflection-operator equation.
C
C     INFO = 0 : successful setup
C     INFO = 1 : at least one block is numerically singular
C                and has been replaced by the identity.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT, INFO
      DOUBLE PRECISION LXY, WEIGHT
      COMPLEX*16       MREF
C
      DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                   -NXY/2:NXY/2-1)
      DOUBLE PRECISION ALPHAS(-NXY/2:NXY/2-1,
     &                        -NXY/2:NXY/2-1)
      DOUBLE PRECISION BETAS(-NXY/2:NXY/2-1,
     &                       -NXY/2:NXY/2-1)
C
      DOUBLE PRECISION PHIVEC(3,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 KZ1A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ2A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 TH1M(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH2M(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 MINV(2,2,-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)
C
C     --- local variables ---
      INTEGER          NH, NFH
      INTEGER          U, V, P, Q
      INTEGER          NBAD
C
      DOUBLE PRECISION DX
      DOUBLE PRECISION ALPHA, BETA
      DOUBLE PRECISION G(3)
      DOUBLE PRECISION PHI1(3), PHI2(3)
C
      COMPLEX*16       THETA1(3), THETA2(3)
      COMPLEX*16       QLOC(2,2)
      COMPLEX*16       BLOCK(2,2)
      COMPLEX*16       PHASE
      COMPLEX*16       CI, DELKZ
      COMPLEX*16       A11, A12, A21, A22
      COMPLEX*16       DET
C
      DOUBLE PRECISION BSCALE, DETABS
C
      CI = DCMPLX(0.0D0,1.0D0)
C
      NH  = NXY/2
      NFH = NFFT/2
      DX  = LXY/DBLE(NXY)
C
      INFO = 0
      NBAD = 0
C     ------------------------------------------------------------------
C     Each Fourier mode gives one diagonal 2 x 2 block.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,P,Q,ALPHA,BETA,G)
C$OMP& PRIVATE(PHI1,PHI2,THETA1,THETA2,QLOC,BLOCK)
C$OMP& PRIVATE(PHASE,DELKZ,A11,A12,A21,A22,DET)
C$OMP& PRIVATE(BSCALE,DETABS)
C$OMP& REDUCTION(+:NBAD)
C
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
C
C           Medium-1 reflected-wave basis k1(-).
C
            PHI1(1) = PHIVEC(1,U,V)
            PHI1(2) = PHIVEC(2,U,V)
            PHI1(3) = PHIVEC(3,U,V)
C
            THETA1(1) = TH1M(1,U,V)
            THETA1(2) = TH1M(2,U,V)
            THETA1(3) = TH1M(3,U,V)
C
C           Medium-2 downward testing-wave basis k2(-).
C
            PHI2(1) = PHIVEC(1,U,V)
            PHI2(2) = PHIVEC(2,U,V)
            PHI2(3) = PHIVEC(3,U,V)
C
            THETA2(1) = TH2M(1,U,V)
            THETA2(2) = TH2M(2,U,V)
            THETA2(3) = TH2M(3,U,V)
C
            BLOCK(1,1) = DCMPLX(0.0D0,0.0D0)
            BLOCK(1,2) = DCMPLX(0.0D0,0.0D0)
            BLOCK(2,1) = DCMPLX(0.0D0,0.0D0)
            BLOCK(2,2) = DCMPLX(0.0D0,0.0D0)
C           ------------------------------------------------------------
C           Corrected longitudinal phase:
C           ------------------------------------------------------------
            DELKZ = KZ2A(U,V)-KZ1A(U,V)
C           ------------------------------------------------------------
C           Surface integral for this diagonal block.
C           ------------------------------------------------------------
            DO Q = -NH,NH-1
               DO P = -NH,NH-1
                  ALPHA = ALPHAS(P,Q)
                  BETA  = BETAS(P,Q)
                  G(1) = ALPHA
                  G(2) = BETA
                  G(3) = -1.0D0
                  CALL LOCAL_Q_REFLECTION_MATRIX
     I               ( G, PHI1, THETA1,
     I                 PHI2, THETA2, MREF,
     O                 QLOC )
                  PHASE = CDEXP(CI*DELKZ*DCMPLX(H(P,Q),0.0D0))
                  BLOCK(1,1) = BLOCK(1,1)+QLOC(1,1)*PHASE
                  BLOCK(1,2) = BLOCK(1,2)+QLOC(1,2)*PHASE
                  BLOCK(2,1) = BLOCK(2,1)+QLOC(2,1)*PHASE
                  BLOCK(2,2) = BLOCK(2,2)+QLOC(2,2)*PHASE
               END DO
            END DO
C
C           Include surface quadrature and k-space quadrature.
C
            A11 = DCMPLX(WEIGHT*DX*DX,0.0D0)*BLOCK(1,1)
            A12 = DCMPLX(WEIGHT*DX*DX,0.0D0)*BLOCK(1,2)
            A21 = DCMPLX(WEIGHT*DX*DX,0.0D0)*BLOCK(2,1)
            A22 = DCMPLX(WEIGHT*DX*DX,0.0D0)*BLOCK(2,2)
            DET = A11*A22-A12*A21
C
            BSCALE = DMAX1(CDABS(A11),CDABS(A12),
     &               CDABS(A21),CDABS(A22))
            DETABS = CDABS(DET)
C           ------------------------------------------------------------
C           Relative singularity test.
C           ------------------------------------------------------------
            IF ((BSCALE .LE. 0.0D0) .OR.
     &          (DETABS .LE. 1.0D-14*BSCALE*BSCALE)) THEN
               MINV(1,1,U,V) = DCMPLX(1.0D0,0.0D0)
               MINV(1,2,U,V) = DCMPLX(0.0D0,0.0D0)
               MINV(2,1,U,V) = DCMPLX(0.0D0,0.0D0)
               MINV(2,2,U,V) = DCMPLX(1.0D0,0.0D0)
               NBAD = NBAD+1
            ELSE
               MINV(1,1,U,V) =  A22/DET
               MINV(1,2,U,V) = -A12/DET
               MINV(2,1,U,V) = -A21/DET
               MINV(2,2,U,V) =  A11/DET
            ENDIF
         END DO
      END DO
C$OMP END PARALLEL DO
      WRITE(6,'(/,A)')
     & 'QREF BLOCK-JACOBI PRECONDITIONER'
      WRITE(6,'(A)')
     & '-------------------------------'
      WRITE(6,'(A,I8)')
     & 'Singular diagonal blocks = ',NBAD
      IF (NBAD .GT. 0) THEN
         INFO = 1
      ELSE
         INFO = 0
      ENDIF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE SETUP_Q_REFLECTION_MFREE_DATA_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF,
     I            K0X, K0Y,
     I            NX, NY, NZ,
     O            KX, KY, PHIVEC, KZ1A, KZ2A,
     O            TH1M, TH2M,
     O            ALPHAS, BETAS, ISTAT )
C     ------------------------------------------------------------------
C     Precompute all vector-independent quantities required by the
C     matrix-free direct reflection-equation Q operator.
C
C     ISTAT:
C          0 : successful setup
C          1 : invalid dimensions or physical parameters
C          2 : incident central mode is not propagating
C         21 : invalid surface normal
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT, ISTAT
      DOUBLE PRECISION LXY, K1, K0X, K0Y
      COMPLEX*16       MREF
C
      DOUBLE PRECISION NX(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NY(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NZ(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
C
      DOUBLE PRECISION KX(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION KY(-NFFT/2:NFFT/2-1)
C
      DOUBLE PRECISION PHIVEC(3,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 KZ1A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ2A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 TH1M(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH2M(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
C
      DOUBLE PRECISION ALPHAS(-NXY/2:NXY/2-1,
     &                        -NXY/2:NXY/2-1)
      DOUBLE PRECISION BETAS(-NXY/2:NXY/2-1,
     &                       -NXY/2:NXY/2-1)
C
C     --- local variables ---
      INTEGER          NH, NFH
      INTEGER          U, V, P, Q, I
C
      DOUBLE PRECISION PI, DK, TOL
      DOUBLE PRECISION KX1, KY1, KPERP1
      DOUBLE PRECISION K0PERP2
C
      DOUBLE PRECISION PHI1(3), PHI2(3)
C
      COMPLEX*16       K2, KZ1, KZ2
      COMPLEX*16       THETA1P(3), THETA1M(3)
      COMPLEX*16       THETA2P(3), THETA2M(3)
C
      PARAMETER       ( PI = 3.141592653589793238462643D0 )
      PARAMETER       ( TOL = 1.0D-12 )
C     ------------------------------------------------------------------
C     Initialize.
C     ------------------------------------------------------------------
      ISTAT = 0
C     ------------------------------------------------------------------
C     Check input.
C     ------------------------------------------------------------------
      IF (MOD(NXY,2) .NE. 0 .OR.
     &    MOD(NFFT,2) .NE. 0 .OR.
     &    NXY .LT. 2 .OR.
     &    NFFT .LT. 2 .OR.
     &    LXY .LE. 0.0D0 .OR.
     &    K1 .LE. 0.0D0) THEN
         ISTAT = 1
         RETURN
      ENDIF
C
C     The physical incident wave must be propagating.
C
      K0PERP2 = K0X*K0X+K0Y*K0Y
      IF (K0PERP2 .GE. K1*K1) THEN
         WRITE(6,'(/,A)')
     &      'SETUP_Q_REFLECTION_MFREE_DATA_SHIFTED failed:'
         WRITE(6,'(A)')
     &      'central shifted incident mode is not propagating.'
         ISTAT = 2
         RETURN
      ENDIF
C
      NH  = NXY/2
      NFH = NFFT/2
C
      DK = 2.0D0*PI/LXY
      K2 = MREF*DCMPLX(K1,0.0D0)
C     ------------------------------------------------------------------
C     Construct shifted transverse grid.
C     ------------------------------------------------------------------
      DO U = -NFH,NFH-1
         KX(U) = K0X+DBLE(U)*DK
         KY(U) = K0Y+DBLE(U)*DK
      END DO
C     ------------------------------------------------------------------
C     Compute longitudinal wave numbers and spherical polarization
C     vectors at every shifted transverse grid point.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,I,KX1,KY1,KPERP1,KZ1,KZ2)
C$OMP& PRIVATE(PHI1,PHI2)
C$OMP& PRIVATE(THETA1P,THETA1M,THETA2P,THETA2M)
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            KX1 = KX(U)
            KY1 = KY(V)
            KPERP1 = DSQRT(KX1*KX1+KY1*KY1)
C           ------------------------------------------------------------
C           Medium-1 longitudinal wave number.
C           ------------------------------------------------------------
            CALL OUTGOING_SQRT
     I         ( DCMPLX(K1*K1-KPERP1*KPERP1,0.0D0),
     O           KZ1 )
C           ------------------------------------------------------------
C           Medium-2 longitudinal wave number.
C           ------------------------------------------------------------
            CALL OUTGOING_SQRT
     I         ( K2*K2
     &          -DCMPLX(KPERP1*KPERP1,0.0D0),
     O           KZ2 )
            KZ1A(U,V) = KZ1
            KZ2A(U,V) = KZ2
C           ------------------------------------------------------------
C           Medium-1 basis.
C           ------------------------------------------------------------
            CALL SPHERICAL_BASIS
     I         ( KX1, KY1, KPERP1,
     I           DCMPLX(K1,0.0D0), KZ1,
     O           PHI1, THETA1P, THETA1M )
C           ------------------------------------------------------------
C           Medium-2 testing basis.
C           ------------------------------------------------------------
            CALL SPHERICAL_BASIS
     I         ( KX1, KY1, KPERP1,
     I           K2, KZ2,
     O           PHI2, THETA2P, THETA2M )
C           ------------------------------------------------------------
C           PHI1 and PHI2 are identical because both media have the
C           same transverse wave-vector direction.
C           ------------------------------------------------------------
            DO I = 1,3
               PHIVEC(I,U,V) = PHI1(I)
               TH1M(I,U,V)   = THETA1M(I)
               TH2M(I,U,V)   = THETA2M(I)
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Surface slopes for the downward-normal convention.
C     ------------------------------------------------------------------
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            IF (DABS(NZ(P,Q)) .LE. TOL) THEN
               ISTAT = 21
               WRITE(6,'(/,A)')
     &          'ERROR IN SETUP_Q_REFLECTION_MFREE_DATA_SHIFTED.'
               WRITE(6,'(A,2I8)')
     &          'SURFACE INDICES P,Q = ',P,Q
               WRITE(6,'(A,1PE14.6)')
     &          'NX(P,Q)             = ',NX(P,Q)
               WRITE(6,'(A,1PE14.6)')
     &          'NY(P,Q)             = ',NY(P,Q)
               WRITE(6,'(A,1PE14.6)')
     &          'NZ(P,Q)             = ',NZ(P,Q)
               WRITE(6,'(A)')
     &          'NZ IS NUMERICALLY ZERO.'
               WRITE(6,'(A)')
     &          'ALPHA=-NX/NZ AND BETA=-NY/NZ CANNOT BE COMPUTED.'
               RETURN
            ENDIF
            ALPHAS(P,Q) = -NX(P,Q)/NZ(P,Q)
            BETAS(P,Q)  = -NY(P,Q)/NZ(P,Q)
         END DO
      END DO
      RETURN
      END
C     ******************************************************************
      SUBROUTINE APPLY_Q_REFLECTION_OPERATOR_MFREE_SHIFTED
     I          ( NXY, NFFT, LXY, MREF, WEIGHT,
     I            X, Y, H, ALPHAS, BETAS,
     I            KX, KY, PHIVEC, KZ1A, KZ2A,
     I            TH1M, TH2M,
     I            XVEC,
     O            YVEC, SA, SB )
C     ------------------------------------------------------------------
C     Compute
C              YVEC = WEIGHT * QREF * XVEC
C     without constructing QREF.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT
      DOUBLE PRECISION LXY, WEIGHT
      COMPLEX*16       MREF
C
      DOUBLE PRECISION X(-NXY/2:NXY/2-1)
      DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
C
      DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                   -NXY/2:NXY/2-1)
C
      DOUBLE PRECISION ALPHAS(-NXY/2:NXY/2-1,
     &                        -NXY/2:NXY/2-1)
      DOUBLE PRECISION BETAS(-NXY/2:NXY/2-1,
     &                       -NXY/2:NXY/2-1)
C
      DOUBLE PRECISION KX(-NFFT/2:NFFT/2-1)
      DOUBLE PRECISION KY(-NFFT/2:NFFT/2-1)
C
      DOUBLE PRECISION PHIVEC(3,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 KZ1A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
      COMPLEX*16 KZ2A(-NFFT/2:NFFT/2-1,
     &                -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 TH1M(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
      COMPLEX*16 TH2M(3,-NFFT/2:NFFT/2-1,
     &                  -NFFT/2:NFFT/2-1)
C
      COMPLEX*16 XVEC(2*NFFT*NFFT)
      COMPLEX*16 YVEC(2*NFFT*NFFT)
C
C     Surface work arrays. These are supplied by the GMRES routine
C     to avoid repeated allocation at every operator application.
C
      COMPLEX*16 SA(3,-NXY/2:NXY/2-1,
     &                -NXY/2:NXY/2-1)
      COMPLEX*16 SB(3,-NXY/2:NXY/2-1,
     &                -NXY/2:NXY/2-1)
C
C     --- local integer variables ---
      INTEGER          NH, NFH
      INTEGER          P, Q, U, V, U1, V1
      INTEGER          N, N1, L
C
C     --- local real variables ---
      DOUBLE PRECISION DX
      DOUBLE PRECISION ALPHA, BETA
      DOUBLE PRECISION PHASEXY1, PHASEXY2
C
C     --- local complex variables ---
      COMPLEX*16       CI, CZERO
      COMPLEX*16       CWEIGHT, SURFPREF
      COMPLEX*16       MINV
C
      COMPLEX*16       PHASE1, PHASE2
      COMPLEX*16       X1, X2
C
      COMPLEX*16       AVEC(3), BVEC(3)
      COMPLEX*16       CGA(3), CGB(3)
C
      COMPLEX*16       SUM1, SUM2
      COMPLEX*16       DOT1, DOT2
C
      CI    = DCMPLX(0.0D0,1.0D0)
      CZERO = DCMPLX(0.0D0,0.0D0)
C
      NH  = NXY/2
      NFH = NFFT/2
C
      DX       = LXY/DBLE(NXY)
      CWEIGHT  = DCMPLX(WEIGHT,0.0D0)
      SURFPREF = DCMPLX(DX*DX,0.0D0)
      MINV     = DCMPLX(1.0D0,0.0D0)/MREF
C     ------------------------------------------------------------------
C     Construct SA and SB at every surface point.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(P,Q,U,V,N,L,PHASEXY1,PHASE1)
C$OMP& PRIVATE(X1,X2,AVEC,BVEC)
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            DO L = 1,3
               SA(L,P,Q) = CZERO
               SB(L,P,Q) = CZERO
            END DO
            DO V = -NFH,NFH-1
               DO U = -NFH,NFH-1
C
C                 Scalar Fourier-mode number.
C
                  N = 1+(V+NFH)*NFFT+(U+NFH)
C
                  X1 = XVEC(2*N-1)
                  X2 = XVEC(2*N  )
C                 -------------------------------------------------------
C                 Reflected downward phase
C                 -------------------------------------------------------
                  PHASEXY1 = KX(U)*X(P)+KY(V)*Y(Q)
                  PHASE1 = CDEXP(CI*(DCMPLX(PHASEXY1,0.0D0)
     &                   - KZ1A(U,V)*DCMPLX(H(P,Q),0.0D0)))
C                 -------------------------------------------------------
C                 Polarization combinations.
C                 -------------------------------------------------------
                  DO L = 1,3
                     AVEC(L) = DCMPLX(PHIVEC(L,U,V),0.0D0)*X1
     &                       + TH1M(L,U,V)*X2
                     BVEC(L) = TH1M(L,U,V)*X1
     &                       - DCMPLX(PHIVEC(L,U,V),0.0D0)*X2
C
C                    WEIGHT is the k-space integration weight.
C
                     SA(L,P,Q) = SA(L,P,Q)
     &                         + CWEIGHT*AVEC(L)*PHASE1
                     SB(L,P,Q) = SB(L,P,Q)
     &                         + CWEIGHT*BVEC(L)*PHASE1
                  END DO
               END DO
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     For every testing mode (U1,V1), project the surface fields onto
C     PHI2 and THETA2(-).
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U1,V1,N1,P,Q,L)
C$OMP& PRIVATE(ALPHA,BETA,CGA,CGB)
C$OMP& PRIVATE(PHASEXY2,PHASE2,SUM1,SUM2)
C$OMP& PRIVATE(DOT1,DOT2)
      DO V1 = -NFH,NFH-1
         DO U1 = -NFH,NFH-1
            N1 = 1+(V1+NFH)*NFFT+(U1+NFH)
            SUM1 = CZERO
            SUM2 = CZERO
            DO Q = -NH,NH-1
               DO P = -NH,NH-1
                  ALPHA = ALPHAS(P,Q)
                  BETA  = BETAS(P,Q)
C                 -------------------------------------------------------
C                 G x SA, with G = (ALPHA,BETA,-1).
C                 -------------------------------------------------------
                  CGA(1) = DCMPLX(BETA,0.0D0)*SA(3,P,Q)
     &                   + SA(2,P,Q)
                  CGA(2) = -SA(1,P,Q)
     &                   - DCMPLX(ALPHA,0.0D0)*SA(3,P,Q)
                  CGA(3) = DCMPLX(ALPHA,0.0D0)*SA(2,P,Q)
     &                   - DCMPLX(BETA,0.0D0)*SA(1,P,Q)
C                 -------------------------------------------------------
C                 G x SB.
C                 -------------------------------------------------------
                  CGB(1) = DCMPLX(BETA,0.0D0)*SB(3,P,Q)
     &                   + SB(2,P,Q)
                  CGB(2) = -SB(1,P,Q)
     &                   - DCMPLX(ALPHA,0.0D0)*SB(3,P,Q)
                  CGB(3) = DCMPLX(ALPHA,0.0D0)*SB(2,P,Q)
     &                   - DCMPLX(BETA,0.0D0)*SB(1,P,Q)
C                 -------------------------------------------------------
C                 Corrected downward testing phase
C                 -------------------------------------------------------
                  PHASEXY2 = KX(U1)*X(P)+KY(V1)*Y(Q)
                  PHASE2 = CDEXP(-CI*(DCMPLX(PHASEXY2,0.0D0)
     &                   - KZ2A(U1,V1)*DCMPLX(H(P,Q),0.0D0)))
C                 -------------------------------------------------------
C                 First output polarization:
C                 -------------------------------------------------------
                  DOT1 = TH2M(1,U1,V1)*CGA(1)
     &                 + TH2M(2,U1,V1)*CGA(2)
     &                 + TH2M(3,U1,V1)*CGA(3)
                  DOT2 = DCMPLX(PHIVEC(1,U1,V1),0.0D0)*CGB(1)
     &                 + DCMPLX(PHIVEC(2,U1,V1),0.0D0)*CGB(2)
     &                 + DCMPLX(PHIVEC(3,U1,V1),0.0D0)*CGB(3)
                  SUM1 = SUM1+(-DOT1+MINV*DOT2)*PHASE2
C                 -------------------------------------------------------
C                 Second output polarization:
C                 -------------------------------------------------------
                  DOT1 = DCMPLX(PHIVEC(1,U1,V1),0.0D0)*CGA(1)
     &                 + DCMPLX(PHIVEC(2,U1,V1),0.0D0)*CGA(2)
     &                 + DCMPLX(PHIVEC(3,U1,V1),0.0D0)*CGA(3)
                  DOT2 = TH2M(1,U1,V1)*CGB(1)
     &                 + TH2M(2,U1,V1)*CGB(2)
     &                 + TH2M(3,U1,V1)*CGB(3)
                  SUM2 = SUM2+CI*(DOT1+MINV*DOT2)*PHASE2
               END DO
            END DO
C           -------------------------------------------------------------
C           Surface quadrature factor.
C           -------------------------------------------------------------
            YVEC(2*N1-1) = SURFPREF*SUM1
            YVEC(2*N1  ) = SURFPREF*SUM2
         END DO
      END DO
C$OMP END PARALLEL DO
C
      RETURN
      END
