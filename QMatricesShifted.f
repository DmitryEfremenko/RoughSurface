C     ******************************************************************
      SUBROUTINE COMPUTE_QPP_MATRIX_FAST_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF,
     I            K0X, K0Y,
     I            X, Y, H, NX, NY, NZ,
     O            QPP, ISTAT )
C     ------------------------------------------------------------------
C     Optimized exact computation of the matrix Q++ by direct surface
C     summation on the shifted Fourier grid
C
C       KX(U) = K0X + U*DK,
C       KY(V) = K0Y + V*DK,
C
C     where
C
C       DK = 2*PI/LXY.
C
C     ISTAT:
C        0 : successful computation
C        1 : NXY or NFFT is not even
C        2 : invalid dimension or physical parameter
C        3 : incident shifted mode is not propagating
C       10 : allocation failure
C       20 : grazing KZ1 Fourier mode
C       21 : invalid surface normal
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT, ISTAT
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
      COMPLEX*16 QPP(2,2,-NFFT/2:NFFT/2-1,
     &                    -NFFT/2:NFFT/2-1,
     &                    -NFFT/2:NFFT/2-1,
     &                    -NFFT/2:NFFT/2-1)
C
C     --- local integer variables ---
      INTEGER          NH, NFH
      INTEGER          I
      INTEGER          P, Q
      INTEGER          U, V, U1, V1
      INTEGER          DU, DV
      INTEGER          DMIN, DMAX
      INTEGER          IERR
C
C     --- progress-counter variables ---
      INTEGER*8        NTOTAL
      INTEGER*8        NDONE
      INTEGER*8        NDONE_LOCAL
      INTEGER*8        REPORT_STEP
      INTEGER*8        NEXT_REPORT
C
C     --- local real variables ---
      DOUBLE PRECISION PI, DX, DK, TOL
      DOUBLE PRECISION KX1, KY1, KPERP1
      DOUBLE PRECISION K0PERP2
      DOUBLE PRECISION ANGLE
      DOUBLE PRECISION ALPHA, BETA
      DOUBLE PRECISION PROGRESS
C
C     --- local complex variables ---
      COMPLEX*16       K2, KZ1, KZ2, DELKZ
      COMPLEX*16       C1, PREF
      COMPLEX*16       EZ, EFAC, EYFAC
      COMPLEX*16       CZERO, CI
C
      DOUBLE PRECISION G(3)
      DOUBLE PRECISION PHI1(3), PHI2(3)
      COMPLEX*16       THETA1P(3)
      COMPLEX*16       THETA2P(3)
C
      COMPLEX*16       GX(2,2), GY(2,2), GZ(2,2)
      COMPLEX*16       S0, SA, SB
C
C     --- allocated wave-vector arrays ---
      DOUBLE PRECISION, ALLOCATABLE :: KX(:), KY(:)
      DOUBLE PRECISION, ALLOCATABLE :: PHIVEC(:,:,:)
      COMPLEX*16,       ALLOCATABLE :: KZ1A(:,:), KZ2A(:,:)
      COMPLEX*16,       ALLOCATABLE :: TH1P(:,:,:)
      COMPLEX*16,       ALLOCATABLE :: TH2P(:,:,:)
C
C     --- precomputed surface slopes ---
      DOUBLE PRECISION, ALLOCATABLE :: ALPHAS(:,:), BETAS(:,:)
C
C     --- precomputed transverse phase factors ---
C
C       EX(P,DU) = EXP[j*DU*DK*X(P)]
C       EY(Q,DV) = EXP[j*DV*DK*Y(Q)]
C
C     DU,DV range from -(NFFT-1) to +(NFFT-1).
C
      COMPLEX*16, ALLOCATABLE :: EX(:,:), EY(:,:)
C
      PARAMETER       ( PI = 3.141592653589793238462643D0 )
      PARAMETER       ( TOL = 1.0D-12 )
C     ------------------------------------------------------------------
C     Initialize.
C     ------------------------------------------------------------------
      ISTAT = 0
      CZERO = DCMPLX(0.0D0,0.0D0)
      CI    = DCMPLX(0.0D0,1.0D0)
C     ------------------------------------------------------------------
C     Check input.
C     ------------------------------------------------------------------
      IF (MOD(NXY,2) .NE. 0 .OR. MOD(NFFT,2) .NE. 0) THEN
         ISTAT = 1
         RETURN
      ENDIF
      IF (NXY .LT. 2 .OR. NFFT .LT. 2 .OR.
     &    LXY .LE. 0.0D0 .OR. K1 .LE. 0.0D0) THEN
         ISTAT = 2
         RETURN
      ENDIF
C
C     The central shifted mode is the incident wave and must propagate
C     in medium 1.
C
      K0PERP2 = K0X*K0X+K0Y*K0Y
      IF (K0PERP2 .GE. K1*K1) THEN
         ISTAT = 3
         RETURN
      ENDIF
C
      NH   = NXY/2
      NFH  = NFFT/2
      DX   = LXY/DBLE(NXY)
      DK   = 2.0D0*PI/LXY
      K2   = MREF*DCMPLX(K1,0.0D0)
C
      DMIN = -(NFFT-1)
      DMAX =  (NFFT-1)
C     ------------------------------------------------------------------
C     Allocate arrays.
C     ------------------------------------------------------------------
      ALLOCATE(KX(-NFH:NFH-1),
     &         KY(-NFH:NFH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         ISTAT = 10
         RETURN
      ENDIF
C
      ALLOCATE(PHIVEC(3,-NFH:NFH-1,-NFH:NFH-1),
     &         KZ1A(-NFH:NFH-1,-NFH:NFH-1),
     &         KZ2A(-NFH:NFH-1,-NFH:NFH-1),
     &         TH1P(3,-NFH:NFH-1,-NFH:NFH-1),
     &         TH2P(3,-NFH:NFH-1,-NFH:NFH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         DEALLOCATE(KX,KY)
         ISTAT = 10
         RETURN
      ENDIF
C
      ALLOCATE(ALPHAS(-NH:NH-1,-NH:NH-1),
     &         BETAS (-NH:NH-1,-NH:NH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         DEALLOCATE(KX,KY,PHIVEC,KZ1A,KZ2A,TH1P,TH2P)
         ISTAT = 10
         RETURN
      ENDIF
C
      ALLOCATE(EX(-NH:NH-1,DMIN:DMAX),
     &         EY(-NH:NH-1,DMIN:DMAX),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         DEALLOCATE(ALPHAS,BETAS)
         DEALLOCATE(KX,KY,PHIVEC,KZ1A,KZ2A,TH1P,TH2P)
         ISTAT = 10
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Construct shifted transverse Fourier grid.
C     ------------------------------------------------------------------
      DO U = -NFH,NFH-1
         KX(U) = K0X+DBLE(U)*DK
         KY(U) = K0Y+DBLE(U)*DK
      END DO
C     ------------------------------------------------------------------
C     Precompute longitudinal wave numbers and polarization vectors.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,I,KX1,KY1,KPERP1,KZ1,KZ2)
C$OMP& PRIVATE(PHI1,PHI2,THETA1P,THETA2P)
C
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            KX1 = KX(U)
            KY1 = KY(V)
            KPERP1 = DSQRT(KX1*KX1+KY1*KY1)
            CALL OUTGOING_SQRT
     I         ( DCMPLX(K1*K1-KPERP1*KPERP1,0.0D0),
     O           KZ1 )
            CALL OUTGOING_SQRT
     I         ( K2*K2-DCMPLX(KPERP1*KPERP1,0.0D0),
     O           KZ2 )
            KZ1A(U,V) = KZ1
            KZ2A(U,V) = KZ2
            CALL SPHERICAL_BASIS_PLUS
     I         ( KX1, KY1, KPERP1,
     I           DCMPLX(K1,0.0D0), KZ1,
     O           PHI1, THETA1P )
            CALL SPHERICAL_BASIS_PLUS
     I         ( KX1, KY1, KPERP1, K2, KZ2,
     O           PHI2, THETA2P )
            DO I = 1,3
               PHIVEC(I,U,V) = PHI1(I)
               TH1P(I,U,V)   = THETA1P(I)
               TH2P(I,U,V)   = THETA2P(I)
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Exclude grazing modes in medium 1.
C     ------------------------------------------------------------------
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            IF (CDABS(KZ1A(U,V)) .LE. TOL*K1) THEN
               WRITE(6,'(/,A)')
     &            'COMPUTE_QPP_MATRIX_FAST_SHIFTED failed:'
               WRITE(6,'(A,2I8)')
     &            'grazing KZ1 Fourier mode U,V = ',U,V
               WRITE(6,'(A,1PE16.8)')
     &            '|KZ1| = ',CDABS(KZ1A(U,V))
               ISTAT = 20
               GO TO 900
            ENDIF
         END DO
      END DO
C     ------------------------------------------------------------------
C     Check normals and precompute slopes.
C     ------------------------------------------------------------------
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            IF (DABS(NZ(P,Q)) .LE. TOL) THEN
               WRITE(6,'(/,A)')
     &            'COMPUTE_QPP_MATRIX_FAST_SHIFTED failed:'
               WRITE(6,'(A,2I8)')
     &            'invalid surface normal at P,Q = ',P,Q
               WRITE(6,'(A,1PE16.8)')
     &            '|NZ| = ',DABS(NZ(P,Q))
               ISTAT = 21
               GO TO 900
            ENDIF
            ALPHAS(P,Q) = -NX(P,Q)/NZ(P,Q)
            BETAS(P,Q)  = -NY(P,Q)/NZ(P,Q)
         END DO
      END DO
C     ------------------------------------------------------------------
C     Precompute transverse phase factors.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(P,DU,ANGLE)
      DO DU = DMIN,DMAX
         DO P = -NH,NH-1
            ANGLE = DBLE(DU)*DK*X(P)
            EX(P,DU) = DCMPLX(DCOS(ANGLE),DSIN(ANGLE))
         END DO
      END DO
C$OMP END PARALLEL DO
C
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(Q,DV,ANGLE)
      DO DV = DMIN,DMAX
         DO Q = -NH,NH-1
            ANGLE = DBLE(DV)*DK*Y(Q)
            EY(Q,DV) = DCMPLX(DCOS(ANGLE),DSIN(ANGLE))
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Initialize progress monitor.
C     ------------------------------------------------------------------
      NTOTAL = INT(NFFT,8)*INT(NFFT,8)*
     &         INT(NFFT,8)*INT(NFFT,8)
C
      NDONE = 0
      REPORT_STEP = NTOTAL/10
      IF (REPORT_STEP .LT. 1) REPORT_STEP = 1
      NEXT_REPORT = REPORT_STEP
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'Computing shifted QPP matrix (optimized exact summation)...'
      WRITE(6,'(A,I14)')
     &   'Total Fourier-mode combinations = ',NTOTAL
      WRITE(6,'(A,F6.2,A)') 'Progress = ',0.0D0,' %'
      FLUSH(6)
C     ------------------------------------------------------------------
C     Main computation.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U1,V1,U,V,DU,DV,I,P,Q)
C$OMP& PRIVATE(KZ1,KZ2,DELKZ,C1,PREF)
C$OMP& PRIVATE(PHI1,PHI2,THETA1P,THETA2P)
C$OMP& PRIVATE(G,GX,GY,GZ)
C$OMP& PRIVATE(S0,SA,SB,EYFAC,EZ,EFAC,ALPHA,BETA)
C$OMP& PRIVATE(NDONE_LOCAL,PROGRESS)
      DO V1 = -NFH,NFH-1
         DO U1 = -NFH,NFH-1
C
            DO V = -NFH,NFH-1
               DO U = -NFH,NFH-1
C                 -------------------------------------------------------
C                 Wave-number data for this pair of modes.
C                 -------------------------------------------------------
                  KZ1   = KZ1A(U,V)
                  KZ2   = KZ2A(U1,V1)
                  DELKZ = KZ2-KZ1
C
                  C1 = DCMPLX(K1/(8.0D0*PI*PI),0.0D0)/KZ1
                  PREF = C1*DCMPLX(DX*DX,0.0D0)
C
                  DU = U1-U
                  DV = V1-V
C                 -------------------------------------------------------
C                 Load polarization bases.
C                 -------------------------------------------------------
                  DO I = 1,3
                     PHI1(I)    = PHIVEC(I,U,V)
                     THETA1P(I) = TH1P(I,U,V)
                     PHI2(I)    = PHIVEC(I,U1,V1)
                     THETA2P(I) = TH2P(I,U1,V1)
                  END DO
C                 -------------------------------------------------------
C                 Exploit exact linearity of LOCAL_G_MATRIX in G.
C                 -------------------------------------------------------
                  G(1) = 1.0D0
                  G(2) = 0.0D0
                  G(3) = 0.0D0
                  CALL LOCAL_G_MATRIX
     I               ( G, PHI1, THETA1P,
     I                 PHI2, THETA2P, MREF,
     O                 GX )
C
                  G(1) = 0.0D0
                  G(2) = 1.0D0
                  G(3) = 0.0D0
                  CALL LOCAL_G_MATRIX
     I               ( G, PHI1, THETA1P,
     I                 PHI2, THETA2P, MREF,
     O                 GY )
C
C                 Notice GZ corresponds directly to G=(0,0,-1).
C
                  G(1) = 0.0D0
                  G(2) = 0.0D0
                  G(3) = -1.0D0
                  CALL LOCAL_G_MATRIX
     I               ( G, PHI1, THETA1P,
     I                 PHI2, THETA2P, MREF,
     O                 GZ )
C                 -------------------------------------------------------
C                 Three scalar surface sums.
C                 -------------------------------------------------------
                  S0 = CZERO
                  SA = CZERO
                  SB = CZERO
                  DO Q = -NH,NH-1
                     EYFAC = EY(Q,DV)
                     DO P = -NH,NH-1
                        ALPHA = ALPHAS(P,Q)
                        BETA  = BETAS(P,Q)
C
C                       Longitudinal phase.
C
                        EZ = CDEXP(CI*DELKZ*DCMPLX(H(P,Q),0.0D0))
C
C                       Complete phase factor.
C
                        EFAC = EX(P,DU)*EYFAC*EZ
                        S0 = S0+EFAC
                        SA = SA+DCMPLX(ALPHA,0.0D0)*EFAC
                        SB = SB+DCMPLX(BETA ,0.0D0)*EFAC
                     END DO
                  END DO
C                 -------------------------------------------------------
C                 Assemble the four Q++ elements.
C                 -------------------------------------------------------
                  QPP(1,1,U,V,U1,V1) = PREF*( GX(1,1)*SA
     &                               + GY(1,1)*SB + GZ(1,1)*S0 )
                  QPP(2,1,U,V,U1,V1) = PREF*( GX(2,1)*SA
     &                               + GY(2,1)*SB + GZ(2,1)*S0 )
                  QPP(1,2,U,V,U1,V1) = PREF*( GX(1,2)*SA
     &                               + GY(1,2)*SB + GZ(1,2)*S0 )
                  QPP(2,2,U,V,U1,V1) = PREF*( GX(2,2)*SA
     &                               + GY(2,2)*SB + GZ(2,2)*S0 )
C                 -------------------------------------------------------
C                 Update progress counter.
C                 -------------------------------------------------------
C$OMP ATOMIC CAPTURE
                  NDONE = NDONE+1
                  NDONE_LOCAL = NDONE
C$OMP END ATOMIC
                  IF (NDONE_LOCAL .GE. NEXT_REPORT) THEN
C$OMP CRITICAL(QPP_MATRIX_PROGRESS)
                     IF (NDONE_LOCAL .GE. NEXT_REPORT) THEN
                        DO WHILE (NDONE_LOCAL .GE. NEXT_REPORT .AND.
     &                            NEXT_REPORT .LT. NTOTAL)
                           PROGRESS = 100.0D0*DBLE(NEXT_REPORT)
     &                              / DBLE(NTOTAL)
                           WRITE(6,'(A,F6.2,A,I14,A,I14,A)')
     &                      'Progress = ',PROGRESS,' %  (',
     &                      NEXT_REPORT,' of ',NTOTAL,')'
                           NEXT_REPORT = NEXT_REPORT+REPORT_STEP
                        END DO
                        FLUSH(6)
                     ENDIF
C$OMP END CRITICAL(QPP_MATRIX_PROGRESS)
                  ENDIF
               END DO
            END DO
         END DO
      END DO
C
C$OMP END PARALLEL DO
C
      WRITE(6,'(A,F6.2,A,I14,A,I14,A)')
     &   'Progress = ',100.0D0,' %  (',
     &   NTOTAL,' of ',NTOTAL,')'
      WRITE(6,'(A)')
     &   'Computation of shifted QPP completed.'
      WRITE(6,*)
      FLUSH(6)
C
      ISTAT = 0
C     ------------------------------------------------------------------
C     Release internal arrays.
C     ------------------------------------------------------------------
  900 CONTINUE
C
      IF (ALLOCATED(EY))     DEALLOCATE(EY)
      IF (ALLOCATED(EX))     DEALLOCATE(EX)
C
      IF (ALLOCATED(BETAS))  DEALLOCATE(BETAS)
      IF (ALLOCATED(ALPHAS)) DEALLOCATE(ALPHAS)
C
      IF (ALLOCATED(TH2P))   DEALLOCATE(TH2P)
      IF (ALLOCATED(TH1P))   DEALLOCATE(TH1P)
      IF (ALLOCATED(KZ2A))   DEALLOCATE(KZ2A)
      IF (ALLOCATED(KZ1A))   DEALLOCATE(KZ1A)
      IF (ALLOCATED(PHIVEC)) DEALLOCATE(PHIVEC)
      IF (ALLOCATED(KY))     DEALLOCATE(KY)
      IF (ALLOCATED(KX))     DEALLOCATE(KX)
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE COMPUTE_Q_REFLECTION_MATRIX_FAST_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF,
     I            K0X, K0Y,
     I            X, Y, H, NX, NY, NZ,
     O            QREF, ISTAT )
C     ------------------------------------------------------------------
C     Optimized exact computation of the Q matrix entering the direct
C     reflection-operator equation
C
C     ISTAT:
C        0 : successful computation
C        1 : NXY or NFFT is not even
C        2 : invalid dimension or physical parameter
C        3 : central incident shifted mode is not propagating
C       10 : allocation failure
C       20 : grazing KZ1 Fourier mode
C       21 : invalid surface normal
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT, ISTAT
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
      COMPLEX*16 QREF(2,2,-NFFT/2:NFFT/2-1,
     &                     -NFFT/2:NFFT/2-1,
     &                     -NFFT/2:NFFT/2-1,
     &                     -NFFT/2:NFFT/2-1)
C
C     --- integer variables ---
      INTEGER          NH, NFH
      INTEGER          I
      INTEGER          P, Q
      INTEGER          U, V, U1, V1
      INTEGER          DU, DV
      INTEGER          DMIN, DMAX
      INTEGER          IERR
C
C     --- progress variables ---
      INTEGER*8        NTOTAL
      INTEGER*8        NDONE
      INTEGER*8        NDONE_LOCAL
      INTEGER*8        REPORT_STEP
      INTEGER*8        NEXT_REPORT
C
C     --- real variables ---
      DOUBLE PRECISION PI, DX, DK, TOL
      DOUBLE PRECISION KX1, KY1, KPERP1
      DOUBLE PRECISION K0PERP2
      DOUBLE PRECISION ANGLE
      DOUBLE PRECISION ALPHA, BETA
      DOUBLE PRECISION PROGRESS
C
C     --- complex variables ---
      COMPLEX*16       K2
      COMPLEX*16       KZ1, KZ2, DELKZ
      COMPLEX*16       PREF
      COMPLEX*16       EZ, EFAC, EYFAC
      COMPLEX*16       CZERO, CI
C
      DOUBLE PRECISION G(3)
      DOUBLE PRECISION PHI1(3), PHI2(3)
      COMPLEX*16       THETA1P(3), THETA1M(3)
      COMPLEX*16       THETA2P(3), THETA2M(3)
C
      COMPLEX*16       QX(2,2), QY(2,2), QZ(2,2)
      COMPLEX*16       S0, SA, SB
C
C     --- allocated wave-vector arrays ---
      DOUBLE PRECISION, ALLOCATABLE :: KX(:), KY(:)
      DOUBLE PRECISION, ALLOCATABLE :: PHIVEC(:,:,:)
      COMPLEX*16,       ALLOCATABLE :: KZ1A(:,:), KZ2A(:,:)
      COMPLEX*16,       ALLOCATABLE :: TH1M(:,:,:)
      COMPLEX*16,       ALLOCATABLE :: TH2M(:,:,:)
C
C     --- precomputed surface slopes ---
      DOUBLE PRECISION, ALLOCATABLE :: ALPHAS(:,:), BETAS(:,:)
C
C     --- precomputed transverse phase factors ---
C
C       EX(P,DU) = EXP[j*DU*DK*X(P)]
C       EY(Q,DV) = EXP[j*DV*DK*Y(Q)]
C
      COMPLEX*16, ALLOCATABLE :: EX(:,:), EY(:,:)
C
      PARAMETER       ( PI = 3.141592653589793238462643D0 )
      PARAMETER       ( TOL = 1.0D-12 )
C     ------------------------------------------------------------------
C     Initialize.
C     ------------------------------------------------------------------
      ISTAT = 0
      CZERO = DCMPLX(0.0D0,0.0D0)
      CI    = DCMPLX(0.0D0,1.0D0)
C     ------------------------------------------------------------------
C     Check input.
C     ------------------------------------------------------------------
      IF (MOD(NXY,2) .NE. 0 .OR. MOD(NFFT,2) .NE. 0) THEN
         ISTAT = 1
         RETURN
      ENDIF
      IF (NXY .LT. 2 .OR. NFFT .LT. 2 .OR.
     &    LXY .LE. 0.0D0 .OR. K1 .LE. 0.0D0) THEN
         ISTAT = 2
         RETURN
      ENDIF
C
C     The central shifted mode is the physical incident mode.
C     It must propagate in medium 1.
C
      K0PERP2 = K0X*K0X+K0Y*K0Y
      IF (K0PERP2 .GE. K1*K1) THEN
         ISTAT = 3
         RETURN
      ENDIF
C
      NH   = NXY/2
      NFH  = NFFT/2
      DX   = LXY/DBLE(NXY)
      DK   = 2.0D0*PI/LXY
      K2   = MREF*DCMPLX(K1,0.0D0)
C
      DMIN = -(NFFT-1)
      DMAX =  (NFFT-1)
C     ------------------------------------------------------------------
C     Allocate arrays.
C     ------------------------------------------------------------------
      ALLOCATE(KX(-NFH:NFH-1),
     &         KY(-NFH:NFH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         ISTAT = 10
         RETURN
      ENDIF
C
      ALLOCATE(PHIVEC(3,-NFH:NFH-1,-NFH:NFH-1),
     &         KZ1A(-NFH:NFH-1,-NFH:NFH-1),
     &         KZ2A(-NFH:NFH-1,-NFH:NFH-1),
     &         TH1M(3,-NFH:NFH-1,-NFH:NFH-1),
     &         TH2M(3,-NFH:NFH-1,-NFH:NFH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         DEALLOCATE(KX,KY)
         ISTAT = 10
         RETURN
      ENDIF
C
      ALLOCATE(ALPHAS(-NH:NH-1,-NH:NH-1),
     &         BETAS (-NH:NH-1,-NH:NH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         DEALLOCATE(KX,KY,PHIVEC,KZ1A,KZ2A,TH1M,TH2M)
         ISTAT = 10
         RETURN
      ENDIF
C
      ALLOCATE(EX(-NH:NH-1,DMIN:DMAX),
     &         EY(-NH:NH-1,DMIN:DMAX),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         DEALLOCATE(ALPHAS,BETAS)
         DEALLOCATE(KX,KY,PHIVEC,KZ1A,KZ2A,TH1M,TH2M)
         ISTAT = 10
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Construct shifted transverse Fourier grid.
C     ------------------------------------------------------------------
      DO U = -NFH,NFH-1
         KX(U) = K0X+DBLE(U)*DK
         KY(U) = K0Y+DBLE(U)*DK
      END DO
C     ------------------------------------------------------------------
C     Precompute longitudinal wave numbers and spherical bases.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U,V,I,KX1,KY1,KPERP1,KZ1,KZ2)
C$OMP& PRIVATE(PHI1,PHI2)
C$OMP& PRIVATE(THETA1P,THETA1M,THETA2P,THETA2M)
C
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            KX1 = KX(U)
            KY1 = KY(V)
            KPERP1 = DSQRT(KX1*KX1+KY1*KY1)
            CALL OUTGOING_SQRT
     I         ( DCMPLX(K1*K1-KPERP1*KPERP1,0.0D0),
     O           KZ1 )
            CALL OUTGOING_SQRT
     I         ( K2*K2-DCMPLX(KPERP1*KPERP1,0.0D0),
     O           KZ2 )
C
            KZ1A(U,V) = KZ1
            KZ2A(U,V) = KZ2
            CALL SPHERICAL_BASIS
     I         ( KX1, KY1, KPERP1,
     I           DCMPLX(K1,0.0D0), KZ1,
     O           PHI1, THETA1P, THETA1M )
            CALL SPHERICAL_BASIS
     I         ( KX1, KY1, KPERP1,
     I           K2, KZ2,
     O           PHI2, THETA2P, THETA2M )
            DO I = 1,3
               PHIVEC(I,U,V) = PHI1(I)
               TH1M(I,U,V)   = THETA1M(I)
               TH2M(I,U,V)   = THETA2M(I)
            END DO
C
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Exclude grazing modes in medium 1.
C     ------------------------------------------------------------------
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            IF (CDABS(KZ1A(U,V)) .LE. TOL*K1) THEN
               WRITE(6,'(/,A)')
     &           'COMPUTE_Q_REFLECTION_MATRIX_FAST_SHIFTED failed:'
               WRITE(6,'(A,2I8)')
     &           'grazing KZ1 Fourier mode U,V = ',U,V
               WRITE(6,'(A,1PE16.8)')
     &           '|KZ1| = ',CDABS(KZ1A(U,V))
               ISTAT = 20
               GO TO 900
            ENDIF
         END DO
      END DO
C     ------------------------------------------------------------------
C     Check normals and precompute surface slopes.
C     ------------------------------------------------------------------
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            IF (DABS(NZ(P,Q)) .LE. TOL) THEN
               WRITE(6,'(/,A)')
     &           'COMPUTE_Q_REFLECTION_MATRIX_FAST_SHIFTED failed:'
               WRITE(6,'(A,2I8)')
     &           'invalid surface normal at P,Q = ',P,Q
               WRITE(6,'(A,1PE16.8)')
     &           '|NZ| = ',DABS(NZ(P,Q))
               ISTAT = 21
               GO TO 900
            ENDIF
            ALPHAS(P,Q) = -NX(P,Q)/NZ(P,Q)
            BETAS(P,Q)  = -NY(P,Q)/NZ(P,Q)
         END DO
      END DO
C     ------------------------------------------------------------------
C     Precompute transverse phase factors.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(P,DU,ANGLE)
      DO DU = DMIN,DMAX
         DO P = -NH,NH-1
            ANGLE = DBLE(DU)*DK*X(P)
            EX(P,DU) = DCMPLX(DCOS(ANGLE),DSIN(ANGLE))
         END DO
      END DO
C$OMP END PARALLEL DO
C
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(Q,DV,ANGLE)
      DO DV = DMIN,DMAX
         DO Q = -NH,NH-1
            ANGLE = DBLE(DV)*DK*Y(Q)
            EY(Q,DV) = DCMPLX(DCOS(ANGLE),DSIN(ANGLE))
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Initialize progress monitor.
C     ------------------------------------------------------------------
      NTOTAL = INT(NFFT,8)*INT(NFFT,8)*INT(NFFT,8)*INT(NFFT,8)
C
      NDONE = 0
      REPORT_STEP = NTOTAL/10
      IF (REPORT_STEP .LT. 1) REPORT_STEP = 1
      NEXT_REPORT = REPORT_STEP
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'Computing shifted reflection-equation Q matrix...'
      WRITE(6,'(A,I14)')
     &   'Total Fourier-mode combinations = ',NTOTAL
      WRITE(6,'(A,F6.2,A)') 'Progress = ',0.0D0,' %'
      FLUSH(6)
C     ------------------------------------------------------------------
C     Main computation.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U1,V1,U,V,DU,DV,I,P,Q)
C$OMP& PRIVATE(KZ1,KZ2,DELKZ,PREF)
C$OMP& PRIVATE(PHI1,PHI2,THETA1M,THETA2M)
C$OMP& PRIVATE(G,QX,QY,QZ)
C$OMP& PRIVATE(S0,SA,SB,EYFAC,EZ,EFAC,ALPHA,BETA)
C$OMP& PRIVATE(NDONE_LOCAL,PROGRESS)
      DO V1 = -NFH,NFH-1
         DO U1 = -NFH,NFH-1
C
            DO V = -NFH,NFH-1
               DO U = -NFH,NFH-1
C                 -------------------------------------------------------
C                 Wave-number data.
C                 -------------------------------------------------------
                  KZ1   = KZ1A(U,V)
                  KZ2   = KZ2A(U1,V1)
                  DELKZ = KZ2-KZ1
C
C                 Surface quadrature factor only.
C
                  PREF = DCMPLX(DX*DX,0.0D0)
C
                  DU = U-U1
                  DV = V-V1
C                 -------------------------------------------------------
C                 Load polarization bases.
C                 -------------------------------------------------------
                  DO I = 1,3
                     PHI1(I)    = PHIVEC(I,U,V)
                     THETA1M(I) = TH1M(I,U,V)
C
                     PHI2(I)    = PHIVEC(I,U1,V1)
                     THETA2M(I) = TH2M(I,U1,V1)
                  END DO
C                 -------------------------------------------------------
C                 Exploit exact linearity of
C                 LOCAL_Q_REFLECTION_MATRIX in G:
C                 -------------------------------------------------------
                  G(1) = 1.0D0
                  G(2) = 0.0D0
                  G(3) = 0.0D0
                  CALL LOCAL_Q_REFLECTION_MATRIX
     I               ( G, PHI1, THETA1M,
     I                 PHI2, THETA2M, MREF,
     O                 QX )
C
                  G(1) = 0.0D0
                  G(2) = 1.0D0
                  G(3) = 0.0D0
                  CALL LOCAL_Q_REFLECTION_MATRIX
     I               ( G, PHI1, THETA1M,
     I                 PHI2, THETA2M, MREF,
     O                 QY )
C
                  G(1) = 0.0D0
                  G(2) = 0.0D0
                  G(3) = -1.0D0
                  CALL LOCAL_Q_REFLECTION_MATRIX
     I               ( G, PHI1, THETA1M,
     I                 PHI2, THETA2M, MREF,
     O                 QZ )
C                 -------------------------------------------------------
C                 Three scalar surface sums.
C                 -------------------------------------------------------
                  S0 = CZERO
                  SA = CZERO
                  SB = CZERO
                  DO Q = -NH,NH-1
                     EYFAC = EY(Q,DV)
                     DO P = -NH,NH-1
                        ALPHA = ALPHAS(P,Q)
                        BETA  = BETAS(P,Q)
C
C                       Corrected longitudinal phase:
C
                        EZ = CDEXP(CI*DELKZ*DCMPLX(H(P,Q),0.0D0))
C
C                       Complete phase:
C
                        EFAC = EX(P,DU)*EYFAC*EZ
C
                        S0 = S0+EFAC
                        SA = SA+DCMPLX(ALPHA,0.0D0)*EFAC
                        SB = SB+DCMPLX(BETA ,0.0D0)*EFAC
                     END DO
                  END DO
C                 -------------------------------------------------------
C                 Assemble Q(k2perp,k1perp).
C                 -------------------------------------------------------
                  QREF(1,1,U,V,U1,V1) = PREF*( QX(1,1)*SA
     &                                + QY(1,1)*SB+QZ(1,1)*S0 )
                  QREF(2,1,U,V,U1,V1) = PREF*( QX(2,1)*SA
     &                                + QY(2,1)*SB+QZ(2,1)*S0 )
                  QREF(1,2,U,V,U1,V1) = PREF*( QX(1,2)*SA
     &                                + QY(1,2)*SB+QZ(1,2)*S0 )
                  QREF(2,2,U,V,U1,V1) = PREF*( QX(2,2)*SA
     &                                + QY(2,2)*SB+QZ(2,2)*S0 )
C                 -------------------------------------------------------
C                 Update progress counter.
C                 -------------------------------------------------------
C$OMP ATOMIC CAPTURE
                  NDONE = NDONE+1
                  NDONE_LOCAL = NDONE
C$OMP END ATOMIC
C
                  IF (NDONE_LOCAL .GE. NEXT_REPORT) THEN
C$OMP CRITICAL(QREF_MATRIX_PROGRESS)
                     IF (NDONE_LOCAL .GE. NEXT_REPORT) THEN
                        DO WHILE (NDONE_LOCAL .GE. NEXT_REPORT .AND.
     &                            NEXT_REPORT .LT. NTOTAL)
                           PROGRESS = 100.0D0*DBLE(NEXT_REPORT)
     &                              / DBLE(NTOTAL)
                           WRITE(6,'(A,F6.2,A,I14,A,I14,A)')
     &                     'Progress = ',PROGRESS,' %  (',
     &                     NEXT_REPORT,' of ',NTOTAL,')'
                           NEXT_REPORT = NEXT_REPORT+REPORT_STEP
                        END DO
                        FLUSH(6)
                     ENDIF
C$OMP END CRITICAL(QREF_MATRIX_PROGRESS)
                  ENDIF
               END DO
            END DO
         END DO
      END DO
C
C$OMP END PARALLEL DO
C
      WRITE(6,'(A,F6.2,A,I14,A,I14,A)')
     &   'Progress = ',100.0D0,' %  (',
     &   NTOTAL,' of ',NTOTAL,')'
      WRITE(6,'(A)')
     &   'Computation of shifted reflection-equation Q completed.'
      WRITE(6,*)
      FLUSH(6)
      ISTAT = 0
C     ------------------------------------------------------------------
C     Release internal arrays.
C     ------------------------------------------------------------------
  900 CONTINUE
C
      IF (ALLOCATED(EY))     DEALLOCATE(EY)
      IF (ALLOCATED(EX))     DEALLOCATE(EX)
C
      IF (ALLOCATED(BETAS))  DEALLOCATE(BETAS)
      IF (ALLOCATED(ALPHAS)) DEALLOCATE(ALPHAS)
C
      IF (ALLOCATED(TH2M))   DEALLOCATE(TH2M)
      IF (ALLOCATED(TH1M))   DEALLOCATE(TH1M)
      IF (ALLOCATED(KZ2A))   DEALLOCATE(KZ2A)
      IF (ALLOCATED(KZ1A))   DEALLOCATE(KZ1A)
      IF (ALLOCATED(PHIVEC)) DEALLOCATE(PHIVEC)
      IF (ALLOCATED(KY))     DEALLOCATE(KY)
      IF (ALLOCATED(KX))     DEALLOCATE(KX)
C
      RETURN
      END
C     ******************************************************************
      SUBROUTINE COMPUTE_P_RHS_FAST_SHIFTED
     I          ( NXY, NFFT, LXY, K1, MREF,
     I            K0X, K0Y,
     I            X, Y, H, NX, NY, NZ,
     O            PRHS, ISTAT )
C     ------------------------------------------------------------------
C     Optimized exact computation of the right-hand side P entering
C     the direct reflection-operator equation
C
C       INT Q(k2perp,k1perp) R21(k1perp,k0perp) d^2 k1perp
C        = P(k2perp,k0perp).
C
C     ISTAT:
C        0 : successful computation
C        1 : NXY or NFFT is not even
C        2 : invalid dimension or physical parameter
C        3 : incident shifted mode is not propagating
C       10 : allocation failure
C       21 : invalid surface normal
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NXY, NFFT, ISTAT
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
      COMPLEX*16 PRHS(2,2,-NFFT/2:NFFT/2-1,
     &                    -NFFT/2:NFFT/2-1)
C
C     --- integer variables ---
      INTEGER          NH, NFH
      INTEGER          I
      INTEGER          P, Q
      INTEGER          U1, V1
      INTEGER          DU, DV
      INTEGER          DMIN, DMAX
      INTEGER          IERR
C
C     --- real variables ---
      DOUBLE PRECISION PI, DX, DK, TOL
      DOUBLE PRECISION K0PERP, K0PERP2
      DOUBLE PRECISION KX2, KY2, KPERP2
      DOUBLE PRECISION ANGLE
      DOUBLE PRECISION ALPHA, BETA
C
C     --- complex variables ---
      COMPLEX*16       K2
      COMPLEX*16       KZ10, KZ2, DELKZ
      COMPLEX*16       SURFPREF
      COMPLEX*16       EZ, EFAC, EYFAC
      COMPLEX*16       CZERO, CI
C
C     --- polarization vectors ---
      DOUBLE PRECISION G(3)
      DOUBLE PRECISION PHI10(3), PHI2(3)
      COMPLEX*16       THETA10P(3), THETA10M(3)
      COMPLEX*16       THETA2P(3), THETA2M(3)
C
C     --- local matrices ---
      COMPLEX*16       PX(2,2), PY(2,2), PZ(2,2)
      COMPLEX*16       S0, SA, SB
C
C     --- shifted medium-2 arrays ---
      DOUBLE PRECISION, ALLOCATABLE :: KX(:), KY(:)
      DOUBLE PRECISION, ALLOCATABLE :: PHI2A(:,:,:)
      COMPLEX*16,       ALLOCATABLE :: KZ2A(:,:)
      COMPLEX*16,       ALLOCATABLE :: TH2M(:,:,:)
C
C     --- precomputed surface slopes ---
      DOUBLE PRECISION, ALLOCATABLE :: ALPHAS(:,:), BETAS(:,:)
C
C     --- precomputed transverse phase factors ---
C       EX(P,DU) = EXP[j*DU*DK*X(P)]
C       EY(Q,DV) = EXP[j*DV*DK*Y(Q)]
C     Only
C       DU = -U1,
C       DV = -V1
C     occur here.
C
      COMPLEX*16, ALLOCATABLE :: EX(:,:), EY(:,:)
C
      PARAMETER       ( PI = 3.141592653589793238462643D0 )
      PARAMETER       ( TOL = 1.0D-12 )
C     ------------------------------------------------------------------
C     Initialize.
C     ------------------------------------------------------------------
      ISTAT = 0
      CZERO = DCMPLX(0.0D0,0.0D0)
      CI    = DCMPLX(0.0D0,1.0D0)
C     ------------------------------------------------------------------
C     Check input.
C     ------------------------------------------------------------------
      IF (MOD(NXY,2) .NE. 0 .OR. MOD(NFFT,2) .NE. 0) THEN
         ISTAT = 1
         RETURN
      ENDIF
      IF (NXY .LT. 2 .OR. NFFT .LT. 2 .OR.
     &    LXY .LE. 0.0D0 .OR. K1 .LE. 0.0D0) THEN
         ISTAT = 2
         RETURN
      ENDIF
C
C     Physical incident transverse wave vector.
C
      K0PERP2 = K0X*K0X+K0Y*K0Y
      IF (K0PERP2 .GE. K1*K1) THEN
         WRITE(6,'(/,A)')
     &      'COMPUTE_P_RHS_FAST_SHIFTED failed:'
         WRITE(6,'(A)')
     &      'central incident shifted mode is not propagating.'
         WRITE(6,'(A,1PE16.8)')
     &      'K0PERP**2 = ',K0PERP2
         WRITE(6,'(A,1PE16.8)')
     &      'K1**2     = ',K1*K1
         ISTAT = 3
         RETURN
      ENDIF
C
      NH  = NXY/2
      NFH = NFFT/2
C
      DX = LXY/DBLE(NXY)
      DK = 2.0D0*PI/LXY
C
      K2 = MREF*DCMPLX(K1,0.0D0)
C
C     Required ranges for DU=-U1, DV=-V1.
C
      DMIN = -(NFH-1)
      DMAX =  NFH
C     ------------------------------------------------------------------
C     Incident longitudinal wave number and spherical basis.
C     ------------------------------------------------------------------
      K0PERP = DSQRT(K0PERP2)
      CALL OUTGOING_SQRT
     I   ( DCMPLX(K1*K1-K0PERP2,0.0D0),
     O     KZ10 )
C
      CALL SPHERICAL_BASIS
     I   ( K0X, K0Y, K0PERP,
     I     DCMPLX(K1,0.0D0), KZ10,
     O     PHI10, THETA10P, THETA10M )
C     ------------------------------------------------------------------
C     Allocate arrays.
C     ------------------------------------------------------------------
      ALLOCATE(KX(-NFH:NFH-1),
     &         KY(-NFH:NFH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         ISTAT = 10
         RETURN
      ENDIF
C
      ALLOCATE(PHI2A(3,-NFH:NFH-1,-NFH:NFH-1),
     &         KZ2A(-NFH:NFH-1,-NFH:NFH-1),
     &         TH2M(3,-NFH:NFH-1,-NFH:NFH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         DEALLOCATE(KX,KY)
         ISTAT = 10
         RETURN
      ENDIF
C
      ALLOCATE(ALPHAS(-NH:NH-1,-NH:NH-1),
     &         BETAS (-NH:NH-1,-NH:NH-1),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         DEALLOCATE(KX,KY,PHI2A,KZ2A,TH2M)
         ISTAT = 10
         RETURN
      ENDIF
C
      ALLOCATE(EX(-NH:NH-1,DMIN:DMAX),
     &         EY(-NH:NH-1,DMIN:DMAX),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         DEALLOCATE(ALPHAS,BETAS)
         DEALLOCATE(KX,KY,PHI2A,KZ2A,TH2M)
         ISTAT = 10
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Construct shifted transverse Fourier grid.
C     ------------------------------------------------------------------
      DO U1 = -NFH,NFH-1
         KX(U1) = K0X+DBLE(U1)*DK
         KY(U1) = K0Y+DBLE(U1)*DK
      END DO
C     ------------------------------------------------------------------
C     Precompute medium-2 longitudinal wave numbers and polarization
C     vectors.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U1,V1,I,KX2,KY2,KPERP2,KZ2)
C$OMP& PRIVATE(PHI2,THETA2P,THETA2M)
      DO V1 = -NFH,NFH-1
         DO U1 = -NFH,NFH-1
            KX2 = KX(U1)
            KY2 = KY(V1)
            KPERP2 = DSQRT(KX2*KX2+KY2*KY2)
            CALL OUTGOING_SQRT
     I         ( K2*K2-DCMPLX(KPERP2*KPERP2,0.0D0),
     O           KZ2 )
            KZ2A(U1,V1) = KZ2
            CALL SPHERICAL_BASIS
     I         ( KX2, KY2, KPERP2,
     I           K2, KZ2,
     O           PHI2, THETA2P, THETA2M )
            DO I = 1,3
               PHI2A(I,U1,V1) = PHI2(I)
               TH2M(I,U1,V1)  = THETA2M(I)
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Check normals and precompute surface slopes.
C     ------------------------------------------------------------------
      DO Q = -NH,NH-1
         DO P = -NH,NH-1
            IF (DABS(NZ(P,Q)) .LE. TOL) THEN
               WRITE(6,'(/,A)')
     &            'COMPUTE_P_RHS_FAST_SHIFTED failed:'
               WRITE(6,'(A,2I8)')
     &            'invalid surface normal at P,Q = ',P,Q
               WRITE(6,'(A,1PE16.8)')
     &            '|NZ| = ',DABS(NZ(P,Q))
               ISTAT = 21
               GO TO 900
            ENDIF
            ALPHAS(P,Q) = -NX(P,Q)/NZ(P,Q)
            BETAS(P,Q)  = -NY(P,Q)/NZ(P,Q)
         END DO
      END DO
C     ------------------------------------------------------------------
C     Precompute transverse phase factors.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(P,DU,ANGLE)
      DO DU = DMIN,DMAX
         DO P = -NH,NH-1
            ANGLE = DBLE(DU)*DK*X(P)
            EX(P,DU) = DCMPLX(DCOS(ANGLE),DSIN(ANGLE))
         END DO
      END DO
C$OMP END PARALLEL DO
C
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(Q,DV,ANGLE)
      DO DV = DMIN,DMAX
         DO Q = -NH,NH-1
            ANGLE = DBLE(DV)*DK*Y(Q)
            EY(Q,DV) = DCMPLX(DCOS(ANGLE),DSIN(ANGLE))
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Surface-integration prefactor.
C     ------------------------------------------------------------------
      SURFPREF = DCMPLX(DX*DX,0.0D0)
      WRITE(6,*)
      WRITE(6,'(A)')
     &   'Computing shifted reflection-equation P right-hand side...'
C     ------------------------------------------------------------------
C     Main calculation.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U1,V1,DU,DV,I,P,Q)
C$OMP& PRIVATE(KZ2,DELKZ,PHI2,THETA2M)
C$OMP& PRIVATE(G,PX,PY,PZ)
C$OMP& PRIVATE(S0,SA,SB,EYFAC,EZ,EFAC,ALPHA,BETA)
C
      DO V1 = -NFH,NFH-1
         DO U1 = -NFH,NFH-1
C           -------------------------------------------------------------
C           Corrected phase:
C           -------------------------------------------------------------
            KZ2   = KZ2A(U1,V1)
            DELKZ = KZ10+KZ2
C
            DU = -U1
            DV = -V1
C           -------------------------------------------------------------
C           Load downward testing polarization basis in medium 2.
C           -------------------------------------------------------------
            DO I = 1,3
               PHI2(I)    = PHI2A(I,U1,V1)
               THETA2M(I) = TH2M(I,U1,V1)
            END DO
C           -------------------------------------------------------------
C           Exploit exact linearity of LOCAL_P_REFLECTION_MATRIX in G:
C           -------------------------------------------------------------
            G(1) = 1.0D0
            G(2) = 0.0D0
            G(3) = 0.0D0
            CALL LOCAL_P_REFLECTION_MATRIX
     I         ( G, PHI10, THETA10P,
     I           PHI2, THETA2M, MREF,
     O           PX )
C
            G(1) = 0.0D0
            G(2) = 1.0D0
            G(3) = 0.0D0
            CALL LOCAL_P_REFLECTION_MATRIX
     I         ( G, PHI10, THETA10P,
     I           PHI2, THETA2M, MREF,
     O           PY )
C
            G(1) = 0.0D0
            G(2) = 0.0D0
            G(3) = -1.0D0
            CALL LOCAL_P_REFLECTION_MATRIX
     I         ( G, PHI10, THETA10P,
     I           PHI2, THETA2M, MREF,
     O           PZ )
C           -------------------------------------------------------------
C           Three scalar surface sums.
C           -------------------------------------------------------------
            S0 = CZERO
            SA = CZERO
            SB = CZERO
            DO Q = -NH,NH-1
               EYFAC = EY(Q,DV)
               DO P = -NH,NH-1
                  ALPHA = ALPHAS(P,Q)
                  BETA  = BETAS(P,Q)
C
C                 Corrected longitudinal phase:
C
                  EZ = CDEXP(CI*DELKZ*DCMPLX(H(P,Q),0.0D0))
C
C                 Complete phase:
C
                  EFAC = EX(P,DU)*EYFAC*EZ
                  S0 = S0+EFAC
                  SA = SA+DCMPLX(ALPHA,0.0D0)*EFAC
                  SB = SB+DCMPLX(BETA ,0.0D0)*EFAC
               END DO
            END DO
C           -------------------------------------------------------------
C           Assemble P(k2perp,k0perp).
C           -------------------------------------------------------------
            PRHS(1,1,U1,V1) = SURFPREF*( PX(1,1)*SA
     &                      + PY(1,1)*SB+PZ(1,1)*S0 )
            PRHS(2,1,U1,V1) = SURFPREF*( PX(2,1)*SA
     &                      + PY(2,1)*SB+PZ(2,1)*S0 )
            PRHS(1,2,U1,V1) = SURFPREF*( PX(1,2)*SA
     &                      + PY(1,2)*SB+PZ(1,2)*S0 )
            PRHS(2,2,U1,V1) = SURFPREF*( PX(2,2)*SA
     &                      + PY(2,2)*SB+PZ(2,2)*S0 )
         END DO
      END DO
C$OMP END PARALLEL DO
C
      WRITE(6,'(A)')
     &   'Computation of shifted P right-hand side completed.'
      WRITE(6,*)
      FLUSH(6)
      ISTAT = 0
C     ------------------------------------------------------------------
C     Release internal arrays.
C     ------------------------------------------------------------------
  900 CONTINUE
C
      IF (ALLOCATED(EY))     DEALLOCATE(EY)
      IF (ALLOCATED(EX))     DEALLOCATE(EX)
C
      IF (ALLOCATED(BETAS))  DEALLOCATE(BETAS)
      IF (ALLOCATED(ALPHAS)) DEALLOCATE(ALPHAS)
C
      IF (ALLOCATED(TH2M))   DEALLOCATE(TH2M)
      IF (ALLOCATED(KZ2A))   DEALLOCATE(KZ2A)
      IF (ALLOCATED(PHI2A))  DEALLOCATE(PHI2A)
      IF (ALLOCATED(KY))     DEALLOCATE(KY)
      IF (ALLOCATED(KX))     DEALLOCATE(KX)
C
      RETURN
      END
