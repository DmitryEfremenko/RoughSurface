C       ***********************************************************************
        SUBROUTINE COMPUTE_SCATTERING_ANGLES
     I           ( NFFT, LXY, LAMBDA1,
     O             PROPAGATING, THETA, PHI, COSTHETA,
     O             NPROP, THETAMIN, THETAMAX, INFO )
C       -----------------------------------------------------------------------
C       Compute the scattering angles associated with the Fourier modes.
C       -----------------------------------------------------------------------
        IMPLICIT NONE
C
        INTEGER          NFFT, NPROP, INFO
        INTEGER          U, V, NFH
        DOUBLE PRECISION LXY, LAMBDA1, THETAMIN, THETAMAX
        DOUBLE PRECISION PI, TWOPI, RATIO, RHO2, SINT, CT
        LOGICAL          PROPAGATING(-NFFT/2:NFFT/2-1,
     &                               -NFFT/2:NFFT/2-1)
        DOUBLE PRECISION THETA(-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
        DOUBLE PRECISION PHI(-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)
        DOUBLE PRECISION COSTHETA(-NFFT/2:NFFT/2-1,
     &                            -NFFT/2:NFFT/2-1)
C
        PI    = 4.D0*DATAN(1.D0)
        TWOPI = 2.D0*PI
        INFO  = 0
        NPROP = 0
        THETAMIN = 0.D0
        THETAMAX = 0.D0
C
        IF (NFFT.LE.0) THEN
           INFO = -1
           RETURN
        END IF
        IF (MOD(NFFT,2).NE.0) THEN
           INFO = -1
           RETURN
        END IF
        IF (LXY.LE.0.D0) THEN
           INFO = -2
           RETURN
        END IF
        IF (LAMBDA1.LE.0.D0) THEN
           INFO = -3
           RETURN
        END IF
C
        NFH   = NFFT/2
        RATIO = LAMBDA1/LXY
C
        DO V = -NFH,NFH-1
           DO U = -NFH,NFH-1
              RHO2 = DBLE(U*U+V*V)
              SINT = RATIO*DSQRT(RHO2)
C
              IF (SINT.LE.1.D0+1.D-13) THEN
                 PROPAGATING(U,V) = .TRUE.
                 IF (SINT.GT.1.D0) SINT = 1.D0
                 THETA(U,V) = PI-DASIN(SINT)
                 CT = DCOS(THETA(U,V))
                 COSTHETA(U,V) = CT
C
                 IF (U.EQ.0 .AND. V.EQ.0) THEN
                    PHI(U,V) = 0.D0
                 ELSE
                    PHI(U,V) = DATAN2(DBLE(V),DBLE(U))
                    IF (PHI(U,V).LT.0.D0)
     &                  PHI(U,V) = PHI(U,V)+TWOPI
                 END IF
C
                 NPROP = NPROP+1
                 IF (NPROP.EQ.1) THEN
                    THETAMIN = THETA(U,V)
                    THETAMAX = THETA(U,V)
                 ELSE
                    IF (THETA(U,V).LT.THETAMIN)
     &                  THETAMIN = THETA(U,V)
                    IF (THETA(U,V).GT.THETAMAX)
     &                  THETAMAX = THETA(U,V)
                 END IF
              ELSE
                 PROPAGATING(U,V) = .FALSE.
                 THETA(U,V)       = 0.D0
                 PHI(U,V)         = 0.D0
                 COSTHETA(U,V)    = 0.D0
              END IF
           END DO
        END DO
C
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE COMPUTE_FAR_FIELD_DYADIC_ONE
     I           ( NFFT, LXY, LAMBDA1, R21,
     O             PROPAGATING, THETA, PHI, COSTHETA,
     O             NPROP, THETAMIN, THETAMAX,
     O             ASR, INFO )
C       -----------------------------------------------------------------------
C       Compute the far-field scattering reflection dyadic for one fixed
C       incident Fourier mode.
C       -----------------------------------------------------------------------
        IMPLICIT NONE
C
        INTEGER          NFFT, NPROP, INFO
        INTEGER          U, V, MU, NU, NFH
        DOUBLE PRECISION LXY, LAMBDA1, THETAMIN, THETAMAX
        DOUBLE PRECISION PI, K1, FACR, COSTH
        LOGICAL          PROPAGATING(-NFFT/2:NFFT/2-1,
     &                               -NFFT/2:NFFT/2-1)
        DOUBLE PRECISION THETA(-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
        DOUBLE PRECISION PHI(-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)
        DOUBLE PRECISION COSTHETA(-NFFT/2:NFFT/2-1,
     &                            -NFFT/2:NFFT/2-1)
        COMPLEX*16   R21(2,2,-NFFT/2:NFFT/2-1,
     &                           -NFFT/2:NFFT/2-1)
        COMPLEX*16   ASR(2,2,-NFFT/2:NFFT/2-1,
     &                           -NFFT/2:NFFT/2-1)
        COMPLEX*16   FAC
C
        PI = 4.D0*DATAN(1.D0)
        INFO = 0
C
        CALL COMPUTE_SCATTERING_ANGLES
     I     ( NFFT, LXY, LAMBDA1,
     O       PROPAGATING, THETA, PHI, COSTHETA,
     O       NPROP, THETAMIN, THETAMAX, INFO )
        IF (INFO.NE.0) RETURN
C
        K1  = 2.D0*PI/LAMBDA1
        NFH = NFFT/2
        DO V = -NFH,NFH-1
           DO U = -NFH,NFH-1
              IF (PROPAGATING(U,V)) THEN
                 COSTH = DABS(COSTHETA(U,V))
                 FACR  = 2.D0*PI*K1*COSTH
                 FAC   = DCMPLX(0.D0,-FACR)
              ELSE
                 FAC = DCMPLX(0.D0,0.D0)
              END IF
              DO NU = 1,2
                 DO MU = 1,2
                    ASR(MU,NU,U,V) = FAC*R21(MU,NU,U,V)
                 END DO
              END DO
           END DO
        END DO
C
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE COMPUTE_FAR_FIELD_PATTERN_ONE
     I           ( NFFT, LXY, LAMBDA1, R21, ALPHAPOL,
     O             PROPAGATING, THETA, PHI, COSTHETA,
     O             NPROP, THETAMIN, THETAMAX,
     O             ASR, FR, INFO )
C       -----------------------------------------------------------------------
C       Compute the far-field dyadic and far-field pattern for one fixed
C       incident Fourier mode and one linearly polarized incident field.
C       -----------------------------------------------------------------------
        IMPLICIT NONE
C
        INTEGER          NFFT, NPROP, INFO
        INTEGER          U, V, NFH
        DOUBLE PRECISION LXY, LAMBDA1, ALPHAPOL
        DOUBLE PRECISION THETAMIN, THETAMAX
        DOUBLE PRECISION E0PHI, E0THETA
        LOGICAL          PROPAGATING(-NFFT/2:NFFT/2-1,
     &                               -NFFT/2:NFFT/2-1)
        DOUBLE PRECISION THETA(-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
        DOUBLE PRECISION PHI(-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)
        DOUBLE PRECISION COSTHETA(-NFFT/2:NFFT/2-1,
     &                            -NFFT/2:NFFT/2-1)
        COMPLEX*16   R21(2,2,-NFFT/2:NFFT/2-1,
     &                           -NFFT/2:NFFT/2-1)
        COMPLEX*16   ASR(2,2,-NFFT/2:NFFT/2-1,
     &                           -NFFT/2:NFFT/2-1)
        COMPLEX*16   FR(2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
        CALL COMPUTE_FAR_FIELD_DYADIC_ONE
     I          ( NFFT, LXY, LAMBDA1, R21,
     O            PROPAGATING, THETA, PHI, COSTHETA,
     O            NPROP, THETAMIN, THETAMAX,
     O            ASR, INFO )
        IF (INFO.NE.0) RETURN
C
        E0PHI   = DSIN(ALPHAPOL)
        E0THETA = DCOS(ALPHAPOL)
        NFH     = NFFT/2
        DO V = -NFH,NFH-1
           DO U = -NFH,NFH-1
              FR(1,U,V) = ASR(1,1,U,V)*E0PHI
     &                    +ASR(1,2,U,V)*E0THETA
              FR(2,U,V) = ASR(2,1,U,V)*E0PHI
     &                    +ASR(2,2,U,V)*E0THETA
           END DO
        END DO
C
        RETURN
        END
C     ******************************************************************
      SUBROUTINE COMPUTE_FAR_FIELD_AT_ANGLES_ONE
     I          ( K1, NOBS,
     I            THETAOBS, PHIOBS, COSTHETAOBS,
     I            R21OBS, ALPHAPOL, E0AMP,
     O            ASROBS, FROBS, INFO )
C     ------------------------------------------------------------------
C     Compute the far-field scattering reflection dyadic and the
C     far-field pattern for one fixed incident Fourier mode at a set of
C     independently prescribed observation directions.
C
C     INFO values:
C
C       INFO =  0 : successful computation
C       INFO = -1 : invalid number of observation directions
C       INFO = -2 : invalid wave number
C       INFO = -3 : invalid observation zenith angle
C       INFO = -4 : COSTHETAOBS inconsistent with THETAOBS
C       INFO = -5 : observation direction is not reflected
C       INFO = -6 : invalid observation azimuth angle
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NOBS, INFO
C
      DOUBLE PRECISION K1
      DOUBLE PRECISION ALPHAPOL
C
      DOUBLE PRECISION THETAOBS(NOBS)
      DOUBLE PRECISION PHIOBS(NOBS)
      DOUBLE PRECISION COSTHETAOBS(NOBS)
C
      COMPLEX*16       R21OBS(2,2,NOBS)
      COMPLEX*16       E0AMP
C
      COMPLEX*16       ASROBS(2,2,NOBS)
      COMPLEX*16       FROBS(2,NOBS)
C
C     --- local integer variables ---
      INTEGER          IOBS
      INTEGER          MU, NU
C
C     --- local real variables ---
      DOUBLE PRECISION PI, TWOPI
      DOUBLE PRECISION TOL
      DOUBLE PRECISION COSTH
      DOUBLE PRECISION COSTHCHECK
      DOUBLE PRECISION FACR
      DOUBLE PRECISION E0PHIR
      DOUBLE PRECISION E0THETAR
C
C     --- local complex variables ---
      COMPLEX*16       FAC
      COMPLEX*16       E0PHI
      COMPLEX*16       E0THETA
C
      PARAMETER       ( PI =
     &  3.141592653589793238462643383279502884197D0 )
      PARAMETER       ( TOL = 1.0D-12 )
C
      TWOPI = 2.0D0*PI
C     ------------------------------------------------------------------
C     Initialize outputs and status.
C     ------------------------------------------------------------------
      INFO = 0
      DO IOBS = 1,NOBS
         DO NU = 1,2
            DO MU = 1,2
               ASROBS(MU,NU,IOBS) =
     &            DCMPLX(0.0D0,0.0D0)
            END DO
         END DO
         FROBS(1,IOBS) = DCMPLX(0.0D0,0.0D0)
         FROBS(2,IOBS) = DCMPLX(0.0D0,0.0D0)
      END DO
C     ------------------------------------------------------------------
C     Check global input parameters.
C     ------------------------------------------------------------------
      IF (NOBS .LT. 1) THEN
         INFO = -1
         RETURN
      ENDIF
      IF (K1 .LE. 0.0D0) THEN
         INFO = -2
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Check the observation-angle grid.
C     ------------------------------------------------------------------
      DO IOBS = 1,NOBS
         IF (THETAOBS(IOBS) .LT. 0.5D0*PI-100.0D0*TOL
     &       .OR.
     &       THETAOBS(IOBS) .GT. PI+100.0D0*TOL) THEN
            WRITE(6,'(A,I8,A,1PE16.8)')
     &         'Invalid THETAOBS at IOBS = ',IOBS,
     &         ', THETAOBS = ',THETAOBS(IOBS)
            INFO = -3
            RETURN
         ENDIF
C
         COSTHCHECK = DCOS(THETAOBS(IOBS))
         IF (DABS(COSTHETAOBS(IOBS)-COSTHCHECK)
     &       .GT. 100.0D0*TOL) THEN
            WRITE(6,'(A,I8)')
     &         'Inconsistent COSTHETAOBS at IOBS = ',IOBS
            WRITE(6,'(A,1PE16.8)')
     &         'Supplied COSTHETAOBS = ',COSTHETAOBS(IOBS)
            WRITE(6,'(A,1PE16.8)')
     &         'COS(THETAOBS)       = ',COSTHCHECK
            INFO = -4
            RETURN
         ENDIF
C
         IF (COSTHETAOBS(IOBS) .GT. 100.0D0*TOL) THEN
            WRITE(6,'(A,I8,A,1PE16.8)')
     &         'Nonreflected direction at IOBS = ',IOBS,
     &         ', COSTHETAOBS = ',COSTHETAOBS(IOBS)
C
            INFO = -5
            RETURN
         ENDIF
C
C        PHIOBS is normally supplied in [0,2*PI). A value equal to
C        2*PI is accepted because it represents the same direction as
C        PHIOBS=0.
C
         IF (PHIOBS(IOBS) .LT. -100.0D0*TOL
     &       .OR.
     &       PHIOBS(IOBS) .GT. TWOPI+100.0D0*TOL) THEN
            WRITE(6,'(A,I8,A,1PE16.8)')
     &         'Invalid PHIOBS at IOBS = ',IOBS,
     &         ', PHIOBS = ',PHIOBS(IOBS)
            INFO = -6
            RETURN
         ENDIF
      END DO
C     ------------------------------------------------------------------
C     Construct the incident polarization vector.
C     ------------------------------------------------------------------
      E0PHIR   = DSIN(ALPHAPOL)
      E0THETAR = DCOS(ALPHAPOL)
      E0PHI    = E0AMP*DCMPLX(E0PHIR,0.0D0)
      E0THETA  = E0AMP*DCMPLX(E0THETAR,0.0D0)
C     ------------------------------------------------------------------
C     Compute the far-field dyadic and far-field pattern.
C     ------------------------------------------------------------------
      DO IOBS = 1,NOBS
C        ---------------------------------------------------------------
C        Far-field prefactor:
C          -2*PI*j*K1*ABS(COS(THETA)).
C        ---------------------------------------------------------------
         COSTH = DABS(COSTHETAOBS(IOBS))
         FACR  = 2.0D0*PI*K1*COSTH
         FAC   = DCMPLX(0.0D0,-FACR)
C        ---------------------------------------------------------------
C        Compute the scattering reflection dyadic.
C        ---------------------------------------------------------------
         DO NU = 1,2
            DO MU = 1,2
               ASROBS(MU,NU,IOBS) = FAC*R21OBS(MU,NU,IOBS)
            END DO
         END DO
C        ---------------------------------------------------------------
C        Apply the incident polarization vector.
C        ---------------------------------------------------------------
         FROBS(1,IOBS) = ASROBS(1,1,IOBS)*E0PHI
     &                 + ASROBS(1,2,IOBS)*E0THETA
         FROBS(2,IOBS) = ASROBS(2,1,IOBS)*E0PHI
     &                 + ASROBS(2,2,IOBS)*E0THETA
      END DO
      INFO = 0
      RETURN
      END
C     ***********************************************************************
      SUBROUTINE COMPUTE_FAR_FIELD_DYADIC_ALL
     I         ( NFFT, LXY, LAMBDA1, RALL,
     O           PROPAGATING, THETA, PHI, COSTHETA,
     O           NPROP, THETAMIN, THETAMAX,
     O           AALL, INFO )
C     -----------------------------------------------------------------------
C     Compute the complete far-field scattering dyadic for all scattered and
C     incident Fourier modes.
C     -----------------------------------------------------------------------
      IMPLICIT NONE
C
      INTEGER          NFFT, NPROP, INFO
      INTEGER          U, V, U0, V0, MU, NU, NFH
      DOUBLE PRECISION LXY, LAMBDA1, THETAMIN, THETAMAX
      DOUBLE PRECISION PI, K1, FACR, COSTH
      LOGICAL          PROPAGATING(-NFFT/2:NFFT/2-1,
     &                             -NFFT/2:NFFT/2-1)
      DOUBLE PRECISION THETA(-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)
      DOUBLE PRECISION PHI(-NFFT/2:NFFT/2-1,
     &                     -NFFT/2:NFFT/2-1)
      DOUBLE PRECISION COSTHETA(-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
      COMPLEX*16   RALL(2,2,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
      COMPLEX*16   AALL(2,2,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
      COMPLEX*16   FAC
C
      PI = 4.D0*DATAN(1.D0)
      INFO = 0
C
      CALL COMPUTE_SCATTERING_ANGLES
     I        ( NFFT, LXY, LAMBDA1,
     O          PROPAGATING, THETA, PHI, COSTHETA,
     O          NPROP, THETAMIN, THETAMAX, INFO )
      IF (INFO.NE.0) RETURN
C
      K1  = 2.D0*PI/LAMBDA1
      NFH = NFFT/2
      DO V0 = -NFH,NFH-1
         DO U0 = -NFH,NFH-1
            DO V = -NFH,NFH-1
               DO U = -NFH,NFH-1
                  IF (PROPAGATING(U,V)) THEN
                     COSTH = DABS(COSTHETA(U,V))
                     FACR  = 2.D0*PI*K1*COSTH
                     FAC   = DCMPLX(0.D0,-FACR)
                  ELSE
                     FAC = DCMPLX(0.D0,0.D0)
                  END IF
                  DO NU = 1,2
                     DO MU = 1,2
                        AALL(MU,NU,U,V,U0,V0) = FAC*
     &                       RALL(MU,NU,U,V,U0,V0)
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
C
      RETURN
      END
C     ***********************************************************************
      SUBROUTINE CHECK_FAR_FIELD_PATTERN
     I         ( NFFT, LXY, LAMBDA1, R21, ALPHAPOL,
     I           PROPAGATING, THETA, ASR, FR,
     O           ERR_DYADIC, ERR_PATTERN, INFO )
C     -----------------------------------------------------------------------
C     Independently verify ASR and FR by direct evaluation of their defining
C     formulas.  Errors are maximum relative errors, normalized with
C     MAX(1,|reference|).
C     -----------------------------------------------------------------------
      IMPLICIT NONE
C
      INTEGER          NFFT, INFO
      INTEGER          U, V, MU, NU, NFH
      DOUBLE PRECISION LXY, LAMBDA1, ALPHAPOL
      DOUBLE PRECISION ERR_DYADIC, ERR_PATTERN
      DOUBLE PRECISION PI, K1, FACR, DEN, ERR
      DOUBLE PRECISION E0(2)
      LOGICAL          PROPAGATING(-NFFT/2:NFFT/2-1,
     &                             -NFFT/2:NFFT/2-1)
      DOUBLE PRECISION THETA(-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)
      COMPLEX*16   R21(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
      COMPLEX*16   ASR(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
      COMPLEX*16   FR(2,-NFFT/2:NFFT/2-1,
     &                       -NFFT/2:NFFT/2-1)
      COMPLEX*16   FAC, REF, SUM
C
      PI = 4.D0*DATAN(1.D0)
      INFO = 0
      ERR_DYADIC = 0.D0
      ERR_PATTERN = 0.D0
C
      IF (LXY.LE.0.D0) THEN
         INFO = -2
         RETURN
      END IF
      IF (LAMBDA1.LE.0.D0) THEN
         INFO = -3
         RETURN
      END IF
C
      K1 = 2.D0*PI/LAMBDA1
      E0(1) = DSIN(ALPHAPOL)
      E0(2) = DCOS(ALPHAPOL)
      NFH = NFFT/2
C
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            IF (PROPAGATING(U,V)) THEN
               FACR = 2.D0*PI*K1*DABS(DCOS(THETA(U,V)))
               FAC  = DCMPLX(0.D0,-FACR)
            ELSE
               FAC = DCMPLX(0.D0,0.D0)
            END IF
C
            DO NU = 1,2
               DO MU = 1,2
                  REF = FAC*R21(MU,NU,U,V)
                  DEN = DMAX1(1.D0,CDABS(REF))
                  ERR = CDABS(ASR(MU,NU,U,V)-REF)/DEN
                  IF (ERR.GT.ERR_DYADIC) ERR_DYADIC = ERR
               END DO
            END DO
C
            DO MU = 1,2
               SUM = DCMPLX(0.D0,0.D0)
               DO NU = 1,2
                  SUM = SUM+ASR(MU,NU,U,V)*E0(NU)
               END DO
               DEN = DMAX1(1.D0,CDABS(SUM))
               ERR = CDABS(FR(MU,U,V)-SUM)/DEN
               IF (ERR.GT.ERR_PATTERN) ERR_PATTERN = ERR
            END DO
         END DO
      END DO
C
      RETURN
      END
C     ***********************************************************************
      SUBROUTINE TEST_FAR_FIELD_PATTERN( )
      IMPLICIT NONE
C
      INTEGER          NFFT, NFH, U, V, MU, NU
      INTEGER          NPROP, INFO, NFAIL
      PARAMETER       ( NFFT=32 )
      PARAMETER       ( NFH=NFFT/2 )
      DOUBLE PRECISION LXY, LAMBDA1, ALPHAPOL
      DOUBLE PRECISION THETAMIN, THETAMAX, PI, DEG
      DOUBLE PRECISION ERRD, ERRF, ERRANG, EXPECT, FACR
      LOGICAL          PROPAGATING(-NFH:NFH-1,-NFH:NFH-1)
      DOUBLE PRECISION THETA(-NFH:NFH-1,-NFH:NFH-1)
      DOUBLE PRECISION PHI(-NFH:NFH-1,-NFH:NFH-1)
      DOUBLE PRECISION COSTHETA(-NFH:NFH-1,-NFH:NFH-1)
      COMPLEX*16   R21(2,2,-NFH:NFH-1,-NFH:NFH-1)
      COMPLEX*16   ASR(2,2,-NFH:NFH-1,-NFH:NFH-1)
      COMPLEX*16   FR(2,-NFH:NFH-1,-NFH:NFH-1)
      COMPLEX*16   REF
C
      PI      = 4.D0*DATAN(1.D0)
      DEG     = 180.D0/PI
      LAMBDA1 = 0.056D0
      LXY     = 0.52D0
      ALPHAPOL = 0.37D0
      NFAIL   = 0
C
C     Construct a nontrivial synthetic reflection operator.
C
      DO V = -NFH,NFH-1
         DO U = -NFH,NFH-1
            DO NU = 1,2
               DO MU = 1,2
                  R21(MU,NU,U,V) = DCMPLX(
     &                 0.01D0*DBLE(3*MU+2*NU+U-2*V),
     &                -0.02D0*DBLE(MU-NU+2*U+V))
               END DO
            END DO
         END DO
      END DO
C
      CALL COMPUTE_FAR_FIELD_PATTERN_ONE
     I        ( NFFT, LXY, LAMBDA1, R21, ALPHAPOL,
     O          PROPAGATING, THETA, PHI, COSTHETA,
     O          NPROP, THETAMIN, THETAMAX,
     O          ASR, FR, INFO )
C
      CALL CHECK_FAR_FIELD_PATTERN
     I        ( NFFT, LXY, LAMBDA1, R21, ALPHAPOL,
     I          PROPAGATING, THETA, ASR, FR,
     O          ERRD, ERRF, INFO )
C
C     Check selected scattering angles.
C
      ERRANG = 0.D0
      EXPECT = PI-DASIN(LAMBDA1/LXY)
      ERRANG = DMAX1(ERRANG,DABS(THETA(1,0)-EXPECT))
      ERRANG = DMAX1(ERRANG,DABS(PHI(1,0)-0.D0))
      ERRANG = DMAX1(ERRANG,DABS(THETA(-1,0)-EXPECT))
      ERRANG = DMAX1(ERRANG,DABS(PHI(-1,0)-PI))
      ERRANG = DMAX1(ERRANG,DABS(THETA(0,0)-PI))
C
C     Check the exact dyadic factor for one propagating mode.
C
      FACR = 2.D0*PI*(2.D0*PI/LAMBDA1)
     &     * DABS(DCOS(THETA(1,0)))
      REF  = DCMPLX(0.D0,-FACR)*R21(1,2,1,0)
      ERRANG = DMAX1(ERRANG,CDABS(ASR(1,2,1,0)-REF))
C
C     Check that a clearly evanescent mode is set to zero.
C
      IF (PROPAGATING(NFH-1,NFH-1)) NFAIL = NFAIL+1
      IF (CDABS(ASR(1,1,NFH-1,NFH-1)).GT.1.D-14)
     &    NFAIL = NFAIL+1
      IF (CDABS(FR(1,NFH-1,NFH-1)).GT.1.D-14)
     &    NFAIL = NFAIL+1
C
      WRITE(*,*) ' '
      WRITE(*,*) 'FAR-FIELD PATTERN TEST'
      WRITE(*,*) 'INFO                         = ',INFO
      WRITE(*,*) 'Number of propagating modes  = ',NPROP
      WRITE(*,*) 'Minimum theta (degrees)       = ',THETAMIN*DEG
      WRITE(*,*) 'Maximum theta (degrees)       = ',THETAMAX*DEG
      WRITE(*,*) 'Theta( 1,0) (degrees)         = ',THETA(1,0)*DEG
      WRITE(*,*) 'Theta(-1,0) (degrees)         = ',THETA(-1,0)*DEG
      WRITE(*,*) 'Phi(-1,0) (degrees)           = ',PHI(-1,0)*DEG
      WRITE(*,*) 'Dyadic relative error         = ',ERRD
      WRITE(*,*) 'Pattern relative error        = ',ERRF
      WRITE(*,*) 'Selected-value error          = ',ERRANG
      WRITE(*,*) 'Logical test failures         = ',NFAIL
C
      IF (INFO.NE.0 .OR. ERRD.GT.1.D-13 .OR.
     &    ERRF.GT.1.D-13 .OR. ERRANG.GT.1.D-12 .OR.
     &    NFAIL.NE.0) THEN
         WRITE(*,*) 'TEST RESULT: FAILED'
      ELSE
         WRITE(*,*) 'TEST RESULT: PASSED'
      END IF
C
      RETURN
      END

C     ******************************************************************
      SUBROUTINE UPDATE_POLARIZED_CUT_MOMENTS
     I          ( NSRF, ASR, FR,
     I            AMEAN, AM2 )
C     ------------------------------------------------------------------
C     Online complex mean and real central second moment (Welford).
C     Jones order: pp, s incident/p scattered, p incident/s scattered,
C     ss.  The last two entries are the actual incident Jones field.
C     The ASR matrix is in the (phi,theta) basis and is independent
C     of the incident amplitude and polarization.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER NSRF, K
      COMPLEX*16 ASR(2,2), FR(2), AMEAN(6), A(6), DELTA
      REAL*8 AM2(6)
C
      A(1) = ASR(2,2)
      A(2) = ASR(2,1)
      A(3) = ASR(1,2)
      A(4) = ASR(1,1)
      A(5) = FR(1)
      A(6) = FR(2)
      DO K = 1,6
         DELTA = A(K)-AMEAN(K)
         AMEAN(K) = AMEAN(K)+DELTA/DBLE(NSRF)
         AM2(K) = AM2(K)+DBLE(DCONJG(DELTA)*(A(K)-AMEAN(K)))
      END DO
      RETURN
      END
C     ******************************************************************
      SUBROUTINE FAR_FIELD_AMPLITUDE_MOMENTS
     I          ( NSRF, AMEAN, AM2,
     O            MOM )
C     ------------------------------------------------------------------
C     Empirical ensemble moments, with the same divisor N as in
C     Nordam et al., Eq. (16).  The central moment avoids subtraction
C     of two nearly equal large intensities in the specular region.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER NSRF
      COMPLEX*16 AMEAN
      REAL*8 AM2, MOM(3)
C
      MOM(2) = CDABS(AMEAN)**2
      MOM(3) = DMAX1(0.0D0,AM2)/DBLE(NSRF)
      MOM(1) = MOM(2)+MOM(3)
      RETURN
      END

C     ******************************************************************
      SUBROUTINE ALIGN_FAR_FIELD_POLAR_BASIS
     I          ( K1, NOBS, K0X, K0Y, PHI0,
     I            KXOBS, KYOBS, PHIOBS,
     I            R21OBS )
C     ------------------------------------------------------------------
C     At zero transverse wavenumber SPHERICAL_BASIS uses a fixed
C     (phi,theta) basis.  Rotate its Jones matrix to the prescribed
C     azimuthal basis to agree with the approximate methods at the
C     polar directions.  Nondegenerate directions are unchanged.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER NOBS, I, J
      REAL*8 K1, K0X, K0Y, PHI0, KXOBS(NOBS), KYOBS(NOBS)
      REAL*8 PHIOBS(NOBS), TOL, CPHI, SPHI
      COMPLEX*16 R21OBS(2,2,NOBS), A, B
C
      TOL = 1.0D-12*DMAX1(1.0D0,DABS(K1))
      IF (DSQRT(K0X*K0X+K0Y*K0Y) .LE. TOL) THEN
C        Incident basis: fixed (y,x) to azimuthal (phi,theta).
         CPHI = DCOS(PHI0)
         SPHI = DSIN(PHI0)
         DO I = 1,NOBS
            DO J = 1,2
               A = R21OBS(J,1,I)
               B = R21OBS(J,2,I)
               R21OBS(J,1,I) = CPHI*A-SPHI*B
               R21OBS(J,2,I) = SPHI*A+CPHI*B
            END DO
         END DO
      ENDIF
      DO I = 1,NOBS
         IF (DSQRT(KXOBS(I)**2+KYOBS(I)**2) .LE. TOL) THEN
C           Reflected basis: fixed (y,-x) to requested (phi,theta).
            CPHI = DCOS(PHIOBS(I))
            SPHI = DSIN(PHIOBS(I))
            DO J = 1,2
               A = R21OBS(1,J,I)
               B = R21OBS(2,J,I)
               R21OBS(1,J,I) = CPHI*A+SPHI*B
               R21OBS(2,J,I) =-SPHI*A+CPHI*B
            END DO
         ENDIF
      END DO
      RETURN
      END
