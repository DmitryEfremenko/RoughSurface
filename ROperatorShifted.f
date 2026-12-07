C     ******************************************************************
      SUBROUTINE COMPUTE_REFLECTION_OPERATOR_AT_ANGLES_FAST_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF,
     I            K0X, K0Y,
     I            X, Y, H, NX, NY, NZ,
     I            NOBS, KXOBS, KYOBS, KZOBS,
     I            T21,
     O            R21OBS, INFO )
C     ------------------------------------------------------------------
C     Efficient exact evaluation of the reflection operator for one
C     arbitrary incident direction represented on a shifted Fourier
C     grid, at prescribed physical observation directions.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT, NOBS
      INTEGER          INFO
      DOUBLE PRECISION LXY, K1
      DOUBLE PRECISION K0X, K0Y
      COMPLEX*16       MREF
      DOUBLE PRECISION X(-NXY/2:NXY/2-1)
      DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
      DOUBLE PRECISION H(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1)
      DOUBLE PRECISION NX(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1)
      DOUBLE PRECISION NY(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1)
      DOUBLE PRECISION NZ(-NXY/2:NXY/2-1,-NXY/2:NXY/2-1)
      DOUBLE PRECISION KXOBS(NOBS), KYOBS(NOBS), KZOBS(NOBS)
      COMPLEX*16       T21(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
      COMPLEX*16       R21OBS(2,2,NOBS)
C
C     --- local integer variables ---
      INTEGER          NH, NFH
      INTEGER          P, Q, U1, V1
      INTEGER          IOBS, NU, L
      INTEGER          IERR
C
C     --- local real variables ---
      DOUBLE PRECISION PI, TOL
      DOUBLE PRECISION DX, DK, WEIGHT
      DOUBLE PRECISION ALPHA, BETA
      DOUBLE PRECISION KPERP1SQ, KPERP1
      DOUBLE PRECISION KPERP2SQ, KPERP2
      DOUBLE PRECISION K0PERP2
      DOUBLE PRECISION KTOL
      DOUBLE PRECISION DISPERR, DISPSCALE
      DOUBLE PRECISION PHASEXY1, PHASEXY2
C
C     --- local complex variables ---
      COMPLEX*16       K2, KZ1, PREF
      COMPLEX*16       PHASE1, PHASE2
      COMPLEX*16       E1, E2
      COMPLEX*16       THETA1P(3), THETA1M(3)
      DOUBLE PRECISION PHI1(3)
      COMPLEX*16       SA(3,2), SB(3,2)
      COMPLEX*16       AVEC(3), BVEC(3)
      COMPLEX*16       SUM1(2), SUM2(2)
      COMPLEX*16       DOT1, DOT2
C
C     --- precomputed integration-mode quantities ---
      DOUBLE PRECISION, ALLOCATABLE :: KX2GRID(:), KY2GRID(:)
      DOUBLE PRECISION, ALLOCATABLE :: PHI2GRID(:,:,:)
      COMPLEX*16,       ALLOCATABLE :: KZ2GRID(:,:)
      COMPLEX*16,       ALLOCATABLE :: THETA2GRID(:,:,:)
C
C     --- precomputed observation-independent surface fields ---
      COMPLEX*16, ALLOCATABLE :: CGA(:,:,:,:), CGB(:,:,:,:)
      INTEGER, ALLOCATABLE :: ISTATOBS(:)
C
      PARAMETER       ( PI =
     &  3.141592653589793238462643383279502884197D0 )
      PARAMETER       ( TOL = 1.0D-12 )
C
      INFO = 0
C
      IF (NXY .LT. 2 .OR. MOD(NXY,2) .NE. 0 .OR.
     &    NFFT .LT. 2 .OR. MOD(NFFT,2) .NE. 0 .OR.
     &    NOBS .LT. 1 .OR. LXY .LE. 0.0D0 .OR. K1 .LE. 0.0D0) THEN
         INFO = -1
         RETURN
      ENDIF
      NH  = NXY/2
      NFH = NFFT/2
C
C     The prescribed incident transverse wave vector must correspond
C     to a propagating mode in medium 1.
C
      K0PERP2 = K0X*K0X+K0Y*K0Y
      IF (K0PERP2 .GE. K1*K1) THEN
         INFO = -2
         RETURN
      ENDIF
C
      DX     = LXY/DBLE(NXY)
      DK     = 2.0D0*PI/LXY
      WEIGHT = DK*DK
      K2     = MREF*DCMPLX(K1,0.0D0)
C
C     Check surface normals once.
C
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            IF (DABS(NZ(P,Q)) .LE. TOL) THEN
               INFO = -4
               RETURN
            ENDIF
         END DO
      END DO
C
C     Verify observation wave vectors once.
C
      KTOL = 1.0D-10*DMAX1(K1*K1,1.0D0)
      DO IOBS = 1,NOBS
         KPERP1SQ = KXOBS(IOBS)*KXOBS(IOBS)
     &              +KYOBS(IOBS)*KYOBS(IOBS)
         IF (KPERP1SQ .GT. K1*K1+KTOL) THEN
            INFO = -3
            RETURN
         ENDIF
         IF (DABS(KPERP1SQ+KZOBS(IOBS)*KZOBS(IOBS)
     &            -K1*K1) .GT. 100.0D0*KTOL) THEN
            INFO = -3
            RETURN
         ENDIF
         IF (KZOBS(IOBS) .GT. TOL*K1) THEN
            INFO = -3
            RETURN
         ENDIF
      END DO
C
C     Allocate workspace.
C
      ALLOCATE(KX2GRID(-NFH:NFH-1),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         RETURN
      ENDIF
      ALLOCATE(KY2GRID(-NFH:NFH-1),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
      ALLOCATE(KZ2GRID(-NFH:NFH-1,-NFH:NFH-1),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
      ALLOCATE(PHI2GRID(3,-NFH:NFH-1,-NFH:NFH-1),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
      ALLOCATE(THETA2GRID(3,-NFH:NFH-1,-NFH:NFH-1),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
      ALLOCATE(CGA(3,2,-NH:NH-1,-NH:NH-1),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
      ALLOCATE(CGB(3,2,-NH:NH-1,-NH:NH-1),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
      ALLOCATE(ISTATOBS(NOBS),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
C
C     Precompute shifted integration-mode quantities.
C
      DO U1 = -NFH,NFH-1
         KX2GRID(U1) = K0X+DBLE(U1)*DK
      END DO
      DO V1 = -NFH,NFH-1
         KY2GRID(V1) = K0Y+DBLE(V1)*DK
      END DO
C
      DO V1 = -NFH,NFH-1
         DO U1 = -NFH,NFH-1
            KPERP2SQ = KX2GRID(U1)*KX2GRID(U1)
     &               + KY2GRID(V1)*KY2GRID(V1)
            KPERP2   = DSQRT(DMAX1(KPERP2SQ,0.0D0))
            CALL OUTGOING_SQRT
     I         ( K2*K2-DCMPLX(KPERP2SQ,0.0D0),
     O           KZ2GRID(U1,V1) )
            CALL SPHERICAL_BASIS_PLUS
     I         ( KX2GRID(U1), KY2GRID(V1), KPERP2,
     I           K2, KZ2GRID(U1,V1),
     O           PHI2GRID(1,U1,V1),
     O           THETA2GRID(1,U1,V1) )
         END DO
      END DO
C
C     Build observation-independent surface fields.
C
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(P,Q,U1,V1,NU,L,ALPHA,BETA)
C$OMP& PRIVATE(PHASEXY2,PHASE2,SA,SB,AVEC,BVEC)
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            DO NU = 1,2
               DO L = 1,3
                  SA(L,NU) = DCMPLX(0.0D0,0.0D0)
                  SB(L,NU) = DCMPLX(0.0D0,0.0D0)
               END DO
            END DO
            DO V1 = -NFH,NFH-1
               DO U1 = -NFH,NFH-1
C
C                 Input/transmitted-mode phase on the shifted grid.
C
                  PHASEXY2 = KX2GRID(U1)*X(P)
     &                     + KY2GRID(V1)*Y(Q)
                  PHASE2 = CDEXP(DCMPLX(0.0D0,1.0D0)*
     &               (DCMPLX(PHASEXY2,0.0D0)
     &               +KZ2GRID(U1,V1)*DCMPLX(H(P,Q),0.0D0)))
C
                  DO NU = 1,2
                     DO L = 1,3
                        AVEC(L) =
     &                    DCMPLX(PHI2GRID(L,U1,V1),0.0D0)
     &                    *T21(1,NU,U1,V1)
     &                    +THETA2GRID(L,U1,V1)
     &                    *T21(2,NU,U1,V1)
                        BVEC(L) =
     &                    THETA2GRID(L,U1,V1)
     &                    *T21(1,NU,U1,V1)
     &                    -DCMPLX(PHI2GRID(L,U1,V1),0.0D0)
     &                    *T21(2,NU,U1,V1)
                        SA(L,NU) = SA(L,NU)
     &                    +DCMPLX(WEIGHT,0.0D0)*AVEC(L)*PHASE2
                        SB(L,NU) = SB(L,NU)
     &                    +DCMPLX(WEIGHT,0.0D0)*BVEC(L)*PHASE2
                     END DO
                  END DO
               END DO
            END DO
C
            ALPHA = -NX(P,Q)/NZ(P,Q)
            BETA  = -NY(P,Q)/NZ(P,Q)
C
C           G=(ALPHA,BETA,-1), store G x SA and G x SB.
C
            DO NU = 1,2
               CGA(1,NU,P,Q) = DCMPLX(BETA,0.0D0)*SA(3,NU)+SA(2,NU)
               CGA(2,NU,P,Q) =-SA(1,NU)-DCMPLX(ALPHA,0.0D0)*SA(3,NU)
               CGA(3,NU,P,Q) = DCMPLX(ALPHA,0.0D0)*SA(2,NU)
     &                       - DCMPLX(BETA,0.0D0)*SA(1,NU)
C
               CGB(1,NU,P,Q) = DCMPLX(BETA,0.0D0)*SB(3,NU)+SB(2,NU)
               CGB(2,NU,P,Q) =-SB(1,NU)-DCMPLX(ALPHA,0.0D0)*SB(3,NU)
               CGB(3,NU,P,Q) = DCMPLX(ALPHA,0.0D0)*SB(2,NU)
     &                       - DCMPLX(BETA,0.0D0)*SB(1,NU)
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C
C     Compute the reflection dyadic for every observation direction.
C
      DO IOBS = 1,NOBS
         ISTATOBS(IOBS) = 0
      END DO
C
C$OMP PARALLEL DO SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IOBS,P,Q,NU,KPERP1SQ,KPERP1,KZ1)
C$OMP& PRIVATE(PHI1,THETA1P,THETA1M,DISPERR,DISPSCALE)
C$OMP& PRIVATE(PREF,PHASEXY1,PHASE1,SUM1,SUM2,DOT1,DOT2,E1,E2)
      DO IOBS = 1,NOBS
         KPERP1SQ = KXOBS(IOBS)*KXOBS(IOBS)
     &            + KYOBS(IOBS)*KYOBS(IOBS)
         KPERP1SQ = DMAX1(KPERP1SQ,0.0D0)
         KPERP1   = DSQRT(KPERP1SQ)
         CALL OUTGOING_SQRT
     I      ( DCMPLX(K1*K1-KPERP1SQ,0.0D0),
     O        KZ1 )
         IF (CDABS(KZ1) .LE. TOL*K1) THEN
            ISTATOBS(IOBS) = 20
            GO TO 700
         ENDIF
         DISPSCALE = DMAX1(K1,1.0D0)
         DISPERR = CDABS(DCMPLX(KZOBS(IOBS),0.0D0)+KZ1)
         IF (DISPERR .GT. 100.0D0*TOL*DISPSCALE) THEN
            ISTATOBS(IOBS) = 23
            GO TO 700
         ENDIF
         CALL SPHERICAL_BASIS
     I      ( KXOBS(IOBS), KYOBS(IOBS), KPERP1,
     I        DCMPLX(K1,0.0D0), KZ1,
     O        PHI1, THETA1P, THETA1M )
         PREF = DCMPLX(K1*DX*DX/(8.0D0*PI*PI),0.0D0)/KZ1
         DO NU = 1,2
            SUM1(NU) = DCMPLX(0.0D0,0.0D0)
            SUM2(NU) = DCMPLX(0.0D0,0.0D0)
         END DO
         DO Q = -NH,NH-1
            DO P = -NH,NH-1
C
C              Observation wave vector is the physical scattered
C              direction and is not shifted.
C
               PHASEXY1 = -KXOBS(IOBS)*X(P) - KYOBS(IOBS)*Y(Q)
               PHASE1 = CDEXP(DCMPLX(0.0D0,1.0D0)
     &                *( DCMPLX(PHASEXY1,0.0D0)
     &                  +KZ1*DCMPLX(H(P,Q),0.0D0)) )
               DO NU = 1,2
C
C                 THETA1M . CGA
C
                  DOT1 = THETA1M(1)*CGA(1,NU,P,Q)
     &                 + THETA1M(2)*CGA(2,NU,P,Q)
     &                 + THETA1M(3)*CGA(3,NU,P,Q)
C
C                 PHI1 . CGB
C
                  DOT2 = DCMPLX(PHI1(1),0.0D0)*CGB(1,NU,P,Q)
     &                 + DCMPLX(PHI1(2),0.0D0)*CGB(2,NU,P,Q)
     &                 + DCMPLX(PHI1(3),0.0D0)*CGB(3,NU,P,Q)
C
C                 Corrected kernel:
C
                  E1 = DOT1-MREF*DOT2
C
C                 PHI1 . CGA
C
                  DOT1 = DCMPLX(PHI1(1),0.0D0)*CGA(1,NU,P,Q)
     &                 + DCMPLX(PHI1(2),0.0D0)*CGA(2,NU,P,Q)
     &                 + DCMPLX(PHI1(3),0.0D0)*CGA(3,NU,P,Q)
C
C                 THETA1M . CGB
C
                  DOT2 = THETA1M(1)*CGB(1,NU,P,Q)
     &                 + THETA1M(2)*CGB(2,NU,P,Q)
     &                 + THETA1M(3)*CGB(3,NU,P,Q)
C
C                 Corrected kernel:
C
                  E2 = DOT1+MREF*DOT2
C
                  SUM1(NU) = SUM1(NU)+E1*PHASE1
                  SUM2(NU) = SUM2(NU)+E2*PHASE1
               END DO
            END DO
         END DO
C
C        The N-wave coefficient is -G in the field expansion.
C        Consequently, the theta-polarized row has the opposite sign
C        of the phi-polarized prefactor (see Eq. (41) of the paper).
         DO NU = 1,2
            R21OBS(1,NU,IOBS) = -PREF*SUM1(NU)
            R21OBS(2,NU,IOBS) =  PREF*SUM2(NU)
         END DO
C
  700    CONTINUE
         IF (ISTATOBS(IOBS) .NE. 0) THEN
            R21OBS(1,1,IOBS) = DCMPLX(0.0D0,0.0D0)
            R21OBS(1,2,IOBS) = DCMPLX(0.0D0,0.0D0)
            R21OBS(2,1,IOBS) = DCMPLX(0.0D0,0.0D0)
            R21OBS(2,2,IOBS) = DCMPLX(0.0D0,0.0D0)
         ENDIF
C
      END DO
C$OMP END PARALLEL DO
C
C     Inspect observation status.
C
      DO IOBS = 1,NOBS
         IF (ISTATOBS(IOBS) .NE. 0) THEN
            INFO = ISTATOBS(IOBS)
            WRITE(6,'(A,I8,A,I8)')
     &         'Shifted fast R-operator failed at IOBS = ',IOBS,
     &         ', ISTAT = ',ISTATOBS(IOBS)
            GO TO 900
         ENDIF
      END DO
C
      INFO = 0
C
  900 CONTINUE
      IF (ALLOCATED(ISTATOBS))   DEALLOCATE(ISTATOBS)
      IF (ALLOCATED(CGB))        DEALLOCATE(CGB)
      IF (ALLOCATED(CGA))        DEALLOCATE(CGA)
      IF (ALLOCATED(THETA2GRID)) DEALLOCATE(THETA2GRID)
      IF (ALLOCATED(PHI2GRID))   DEALLOCATE(PHI2GRID)
      IF (ALLOCATED(KZ2GRID))    DEALLOCATE(KZ2GRID)
      IF (ALLOCATED(KY2GRID))    DEALLOCATE(KY2GRID)
      IF (ALLOCATED(KX2GRID))    DEALLOCATE(KX2GRID)
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE COMPUTE_REFLECTION_OPERATOR_AT_ANGLES_FROM_RGRID
     I          ( NXY, NFFT, LXY, K1, MREF,
     I            K0X, K0Y,
     I            X, Y, H, NX, NY, NZ,
     I            NOBS, KXOBS, KYOBS, KZOBS,
     I            R21GRID,
     O            R21OBS, INFO )
C     ------------------------------------------------------------------
C     Evaluate the reflection operator at arbitrary physical observation
C     directions after solving the DIRECT reflection-operator equation
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT, NOBS, INFO
      DOUBLE PRECISION LXY, K1
      DOUBLE PRECISION K0X, K0Y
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
      DOUBLE PRECISION KXOBS(NOBS), KYOBS(NOBS), KZOBS(NOBS)
C
      COMPLEX*16       R21GRID(2,2,-NFFT/2:NFFT/2-1,
     &                              -NFFT/2:NFFT/2-1)
C
      COMPLEX*16       R21OBS(2,2,NOBS)
C
C     --- integer variables ---
      INTEGER          NH, NFH
      INTEGER          P, Q, U, V
      INTEGER          IOBS, NU, L
      INTEGER          IERR
C
C     --- real variables ---
      DOUBLE PRECISION PI, TOL
      DOUBLE PRECISION DX, DK, WEIGHT
      DOUBLE PRECISION ALPHA, BETA
      DOUBLE PRECISION KPERP0SQ, KPERP0
      DOUBLE PRECISION KPERP1SQ, KPERP1
      DOUBLE PRECISION KX1, KY1
      DOUBLE PRECISION KTOL
      DOUBLE PRECISION DISPERR, DISPSCALE
      DOUBLE PRECISION PHASEXY0, PHASEXY1
C
C     --- complex variables ---
      COMPLEX*16       K2, KZ0, KZ1
      COMPLEX*16       MINV
      COMPLEX*16       PREF
      COMPLEX*16       PHASE0, PHASE1
      COMPLEX*16       E0FAC, ERFAC
C
      DOUBLE PRECISION PHI0(3), PHI1(3)
      COMPLEX*16       THETA0P(3), THETA0M(3)
      COMPLEX*16       THETA1P(3), THETA1M(3)
C
      COMPLEX*16       SA(3,2), SB(3,2)
      COMPLEX*16       SUM1(2), SUM2(2)
      COMPLEX*16       DOT1, DOT2
      COMPLEX*16       E1, E2
C
C     --- precomputed reflected-grid quantities ---
      DOUBLE PRECISION, ALLOCATABLE :: KXGRID(:), KYGRID(:)
      DOUBLE PRECISION, ALLOCATABLE :: PHIGRID(:,:,:)
      COMPLEX*16,       ALLOCATABLE :: KZGRID(:,:)
      COMPLEX*16,       ALLOCATABLE :: THETAMGRID(:,:,:)
C
C     --- observation-independent surface fields ---
      COMPLEX*16, ALLOCATABLE :: CGA(:,:,:,:), CGB(:,:,:,:)
      INTEGER, ALLOCATABLE :: ISTATOBS(:)
C
      PARAMETER       ( PI =
     &  3.141592653589793238462643383279502884197D0 )
      PARAMETER       ( TOL = 1.0D-12 )
C     ------------------------------------------------------------------
C     Initialize.
C     ------------------------------------------------------------------
      INFO = 0
C
      IF (NXY .LT. 2 .OR. MOD(NXY,2) .NE. 0 .OR.
     &    NFFT .LT. 2 .OR. MOD(NFFT,2) .NE. 0 .OR.
     &    NOBS .LT. 1 .OR. LXY .LE. 0.0D0 .OR.
     &    K1 .LE. 0.0D0) THEN
         INFO = -1
         RETURN
      ENDIF
C
      NH  = NXY/2
      NFH = NFFT/2
C
      DX     = LXY/DBLE(NXY)
      DK     = 2.0D0*PI/LXY
      WEIGHT = DK*DK
C
      K2   = MREF*DCMPLX(K1,0.0D0)
      MINV = DCMPLX(1.0D0,0.0D0)/MREF
C     ------------------------------------------------------------------
C     Incident wave.
C     ------------------------------------------------------------------
      KPERP0SQ = K0X*K0X+K0Y*K0Y
      IF (KPERP0SQ .GE. K1*K1) THEN
         INFO = -2
         RETURN
      ENDIF
      KPERP0 = DSQRT(KPERP0SQ)
      CALL OUTGOING_SQRT
     I   ( DCMPLX(K1*K1-KPERP0SQ,0.0D0),
     O     KZ0 )
      CALL SPHERICAL_BASIS
     I   ( K0X, K0Y, KPERP0,
     I     DCMPLX(K1,0.0D0), KZ0,
     O     PHI0, THETA0P, THETA0M )
C     ------------------------------------------------------------------
C     Check surface normals once.
C     ------------------------------------------------------------------
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            IF (DABS(NZ(P,Q)) .LE. TOL) THEN
               INFO = -4
               RETURN
            ENDIF
         END DO
      END DO
C     ------------------------------------------------------------------
C     Verify physical observation directions.
C     ------------------------------------------------------------------
      KTOL = 1.0D-10*DMAX1(K1*K1,1.0D0)
      DO IOBS = 1,NOBS
         KPERP1SQ = KXOBS(IOBS)*KXOBS(IOBS)
     &              +KYOBS(IOBS)*KYOBS(IOBS)
         IF (KPERP1SQ .GT. K1*K1+KTOL) THEN
            INFO = -3
            RETURN
         ENDIF
         IF (DABS(KPERP1SQ+KZOBS(IOBS)*KZOBS(IOBS)
     &            -K1*K1) .GT. 100.0D0*KTOL) THEN
            INFO = -3
            RETURN
         ENDIF
         IF (KZOBS(IOBS) .GT. TOL*K1) THEN
            INFO = -3
            RETURN
         ENDIF
      END DO
C     ------------------------------------------------------------------
C     Allocate reflected-grid data and surface fields.
C     ------------------------------------------------------------------
      ALLOCATE(KXGRID(-NFH:NFH-1),
     &         KYGRID(-NFH:NFH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         RETURN
      ENDIF
C
      ALLOCATE(KZGRID(-NFH:NFH-1,-NFH:NFH-1),
     &         PHIGRID(3,-NFH:NFH-1,-NFH:NFH-1),
     &         THETAMGRID(3,-NFH:NFH-1,-NFH:NFH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
C
      ALLOCATE(CGA(3,2,-NH:NH-1,-NH:NH-1),
     &         CGB(3,2,-NH:NH-1,-NH:NH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
C
      ALLOCATE(ISTATOBS(NOBS),STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         GO TO 900
      ENDIF
C     ------------------------------------------------------------------
C     Precompute shifted reflected-mode quantities.
C     ------------------------------------------------------------------
      DO U = -NFH,NFH-1
         KXGRID(U) = K0X+DBLE(U)*DK
      END DO
C
      DO V = -NFH,NFH-1
         KYGRID(V) = K0Y+DBLE(V)*DK
      END DO
C
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            KX1 = KXGRID(U)
            KY1 = KYGRID(V)
            KPERP1SQ = KX1*KX1+KY1*KY1
            KPERP1   = DSQRT(DMAX1(KPERP1SQ,0.0D0))
            CALL OUTGOING_SQRT
     I         ( DCMPLX(K1*K1-KPERP1SQ,0.0D0),
     O           KZGRID(U,V) )
            CALL SPHERICAL_BASIS
     I         ( KX1, KY1, KPERP1,
     I           DCMPLX(K1,0.0D0), KZGRID(U,V),
     O           PHI1, THETA1P, THETA1M )
            DO L = 1,3
               PHIGRID(L,U,V)   = PHI1(L)
               THETAMGRID(L,U,V)= THETA1M(L)
            END DO
         END DO
      END DO
C     ------------------------------------------------------------------
C     Build observation-independent surface fields.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(P,Q,U,V,NU,L,ALPHA,BETA)
C$OMP& PRIVATE(PHASEXY0,PHASEXY1,PHASE0,PHASE1)
C$OMP& PRIVATE(E0FAC,ERFAC,SA,SB)
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
C           -------------------------------------------------------------
C           Initialize SA and SB with the exact incident plane wave.
C           -------------------------------------------------------------
            PHASEXY0 = K0X*X(P)+K0Y*Y(Q)
            PHASE0 = CDEXP(DCMPLX(0.0D0,1.0D0)
     &    *(DCMPLX(PHASEXY0,0.0D0)+KZ0*DCMPLX(H(P,Q),0.0D0)))
C
            DO L = 1,3
C
C              Incident polarization 1 = PHI.
C
               SA(L,1) = DCMPLX(PHI0(L),0.0D0)*PHASE0
               SB(L,1) = MINV*THETA0P(L)*PHASE0
C
C              Incident polarization 2 = THETA(+).
C
               SA(L,2) = THETA0P(L)*PHASE0
               SB(L,2) = -MINV*DCMPLX(PHI0(L),0.0D0)*PHASE0
            END DO
C           -------------------------------------------------------------
C           Add the reflected field represented by R21GRID.
C           -------------------------------------------------------------
            DO V = -NFH,NFH-1
               DO U = -NFH,NFH-1
                  PHASEXY1 = KXGRID(U)*X(P)+KYGRID(V)*Y(Q)
                  PHASE1 = CDEXP(DCMPLX(0.0D0,1.0D0)
     &                   *( DCMPLX(PHASEXY1,0.0D0)
     &                      -KZGRID(U,V)*DCMPLX(H(P,Q),0.0D0)) )
                  ERFAC = DCMPLX(WEIGHT,0.0D0)*PHASE1
                  DO NU = 1,2
                     DO L = 1,3
C
C                       Reflected electric field.
C
                        SA(L,NU) = SA(L,NU) + ERFAC
     &                           *( DCMPLX(PHIGRID(L,U,V),0.0D0)
     &                              *R21GRID(1,NU,U,V)
     &                              +THETAMGRID(L,U,V)
     &                              *R21GRID(2,NU,U,V) )
                        SB(L,NU) = SB(L,NU) + MINV*ERFAC
     &                           *( THETAMGRID(L,U,V)
     &                              *R21GRID(1,NU,U,V)
     &                              -DCMPLX(PHIGRID(L,U,V),0.0D0)
     &                              *R21GRID(2,NU,U,V) )
                     END DO
                  END DO
               END DO
            END DO
C           -------------------------------------------------------------
C           Downward-normal surface vector
C           -------------------------------------------------------------
            ALPHA = -NX(P,Q)/NZ(P,Q)
            BETA  = -NY(P,Q)/NZ(P,Q)
C
C           Store G x SA and G x SB.
C
            DO NU = 1,2
C
               CGA(1,NU,P,Q) = DCMPLX(BETA,0.0D0)*SA(3,NU)
     &                       + SA(2,NU)
               CGA(2,NU,P,Q) = -SA(1,NU)
     &                       - DCMPLX(ALPHA,0.0D0)*SA(3,NU)
               CGA(3,NU,P,Q) = DCMPLX(ALPHA,0.0D0)*SA(2,NU)
     &                       - DCMPLX(BETA,0.0D0)*SA(1,NU)
C
               CGB(1,NU,P,Q) = DCMPLX(BETA,0.0D0)*SB(3,NU)
     &                       + SB(2,NU)
               CGB(2,NU,P,Q) = -SB(1,NU)
     &                       - DCMPLX(ALPHA,0.0D0)*SB(3,NU)
               CGB(3,NU,P,Q) = DCMPLX(ALPHA,0.0D0)*SB(2,NU)
     &                       - DCMPLX(BETA,0.0D0)*SB(1,NU)
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Evaluate R21 at arbitrary physical observation directions.
C     ------------------------------------------------------------------
      DO IOBS = 1,NOBS
         ISTATOBS(IOBS) = 0
      END DO
C
C$OMP PARALLEL DO SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IOBS,P,Q,NU,KPERP1SQ,KPERP1,KZ1)
C$OMP& PRIVATE(PHI1,THETA1P,THETA1M,DISPERR,DISPSCALE)
C$OMP& PRIVATE(PREF,PHASEXY1,PHASE1,SUM1,SUM2)
C$OMP& PRIVATE(DOT1,DOT2,E1,E2)
      DO IOBS = 1,NOBS
         KPERP1SQ = KXOBS(IOBS)*KXOBS(IOBS)
     &              +KYOBS(IOBS)*KYOBS(IOBS)
         KPERP1SQ = DMAX1(KPERP1SQ,0.0D0)
         KPERP1   = DSQRT(KPERP1SQ)
         CALL OUTGOING_SQRT
     I      ( DCMPLX(K1*K1-KPERP1SQ,0.0D0),
     O        KZ1 )
         IF (CDABS(KZ1) .LE. TOL*K1) THEN
            ISTATOBS(IOBS) = 20
            GO TO 700
         ENDIF
         DISPSCALE = DMAX1(K1,1.0D0)
         DISPERR = CDABS(DCMPLX(KZOBS(IOBS),0.0D0)+KZ1)
         IF (DISPERR .GT. 100.0D0*TOL*DISPSCALE) THEN
            ISTATOBS(IOBS) = 23
            GO TO 700
         ENDIF
         CALL SPHERICAL_BASIS
     I      ( KXOBS(IOBS), KYOBS(IOBS), KPERP1,
     I        DCMPLX(K1,0.0D0), KZ1,
     O        PHI1, THETA1P, THETA1M )
         PREF = DCMPLX(K1*DX*DX/(8.0D0*PI*PI),0.0D0)/KZ1
         DO NU = 1,2
            SUM1(NU) = DCMPLX(0.0D0,0.0D0)
            SUM2(NU) = DCMPLX(0.0D0,0.0D0)
         END DO
         DO Q = -NH,NH-1
            DO P = -NH,NH-1
               PHASEXY1 = -KXOBS(IOBS)*X(P)-KYOBS(IOBS)*Y(Q)
               PHASE1 = CDEXP(DCMPLX(0.0D0,1.0D0)
     &                * (DCMPLX(PHASEXY1,0.0D0)
     &                  +KZ1*DCMPLX(H(P,Q),0.0D0)))
C
               DO NU = 1,2
C
C                 THETA1M . CGA
C
                  DOT1 = THETA1M(1)*CGA(1,NU,P,Q)
     &                 + THETA1M(2)*CGA(2,NU,P,Q)
     &                 + THETA1M(3)*CGA(3,NU,P,Q)
C
C                 PHI1 . CGB
C
                  DOT2 = DCMPLX(PHI1(1),0.0D0)*CGB(1,NU,P,Q)
     &                 + DCMPLX(PHI1(2),0.0D0)*CGB(2,NU,P,Q)
     &                 + DCMPLX(PHI1(3),0.0D0)*CGB(3,NU,P,Q)
                  E1 = DOT1-MREF*DOT2
C
C                 PHI1 . CGA
C
                  DOT1 = DCMPLX(PHI1(1),0.0D0)*CGA(1,NU,P,Q)
     &                 + DCMPLX(PHI1(2),0.0D0)*CGA(2,NU,P,Q)
     &                 + DCMPLX(PHI1(3),0.0D0)*CGA(3,NU,P,Q)
C
C                 THETA1M . CGB
C
                  DOT2 = THETA1M(1)*CGB(1,NU,P,Q)
     &                 + THETA1M(2)*CGB(2,NU,P,Q)
     &                 + THETA1M(3)*CGB(3,NU,P,Q)
                  E2 = DOT1+MREF*DOT2
C
                  SUM1(NU) = SUM1(NU)+E1*PHASE1
                  SUM2(NU) = SUM2(NU)+E2*PHASE1
               END DO
            END DO
         END DO
         DO NU = 1,2
            R21OBS(1,NU,IOBS) = -PREF*SUM1(NU)
            R21OBS(2,NU,IOBS) =  PREF*SUM2(NU)
         END DO
C
  700    CONTINUE
C
         IF (ISTATOBS(IOBS) .NE. 0) THEN
            R21OBS(1,1,IOBS) = DCMPLX(0.0D0,0.0D0)
            R21OBS(1,2,IOBS) = DCMPLX(0.0D0,0.0D0)
            R21OBS(2,1,IOBS) = DCMPLX(0.0D0,0.0D0)
            R21OBS(2,2,IOBS) = DCMPLX(0.0D0,0.0D0)
         ENDIF
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Inspect observation status.
C     ------------------------------------------------------------------
      DO IOBS = 1,NOBS
         IF (ISTATOBS(IOBS) .NE. 0) THEN
            INFO = ISTATOBS(IOBS)
            WRITE(6,'(A,I8,A,I8)')
     &       'Direct R-operator failed at IOBS = ',IOBS,
     &       ', ISTAT = ',ISTATOBS(IOBS)
            GO TO 900
         ENDIF
      END DO
C
      INFO = 0
C
  900 CONTINUE
C
      IF (ALLOCATED(ISTATOBS))   DEALLOCATE(ISTATOBS)
      IF (ALLOCATED(CGB))        DEALLOCATE(CGB)
      IF (ALLOCATED(CGA))        DEALLOCATE(CGA)
      IF (ALLOCATED(THETAMGRID)) DEALLOCATE(THETAMGRID)
      IF (ALLOCATED(PHIGRID))    DEALLOCATE(PHIGRID)
      IF (ALLOCATED(KZGRID))     DEALLOCATE(KZGRID)
      IF (ALLOCATED(KYGRID))     DEALLOCATE(KYGRID)
      IF (ALLOCATED(KXGRID))     DEALLOCATE(KXGRID)
C
      RETURN
      END
