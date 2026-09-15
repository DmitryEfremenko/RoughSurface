      SUBROUTINE GENERATE_GAUSSIAN_SURFACE
     I          ( NXY, LXY, SIGMAH, CORRL, ISEED,
     O            X, Y, H, NX, NY, NZ )
      IMPLICIT NONE
      INTEGER          NXY, ISEED
      DOUBLE PRECISION LXY, SIGMAH, CORRL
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

      DOUBLE PRECISION, ALLOCATABLE :: ALPHA(:,:), BETA(:,:)
      DOUBLE PRECISION, ALLOCATABLE :: A0(:,:), AX(:,:), AY(:,:)
      DOUBLE PRECISION, ALLOCATABLE :: WFFT(:)
      INTEGER,          ALLOCATABLE :: IP(:)

      INTEGER          I, J, P, Q, IC, JC, M, N
      INTEGER          LIND, LCONJ, NH, N1MAX, ISTAT
      DOUBLE PRECISION PI, TWOPI, DX, DK, KX, KY, KXT, KYT
      DOUBLE PRECISION SH, AMP, G1, G2, XR, XI, SCALE, DEN
      LOGICAL          SELF
      LOGICAL          DIRECT_FT

      PARAMETER       ( PI = 3.141592653589793238462643D0 )

      TWOPI = 2.0D0*PI
      DIRECT_FT = .TRUE.
C
C     --- check the input data ---
      IF (NXY .LT. 2) THEN
         WRITE(*,*) 'GENERATE_GAUSSIAN_SURFACE: NXY < 2'
         STOP
      ENDIF
      IF (MOD(NXY,2) .NE. 0) THEN
         WRITE(*,*) 'GENERATE_GAUSSIAN_SURFACE: NXY must be even'
         STOP
      ENDIF
      IF (LXY .LE. 0.0D0 .OR. SIGMAH .LT. 0.0D0 .OR.
     &    CORRL .LE. 0.0D0) THEN
         WRITE(*,*) 'GENERATE_GAUSSIAN_SURFACE: invalid input'
         STOP
      ENDIF
      IF (ISEED .LE. 0) ISEED = 13579

      NH    = NXY/2
      N1MAX = 2*NXY
      DX    = LXY/DBLE(NXY)
      DK    = TWOPI/LXY
C
C     --- allocate all internal arrays ---
      ALLOCATE(ALPHA(-NH:NH-1,-NH:NH-1),
     &         BETA (-NH:NH-1,-NH:NH-1), STAT=ISTAT)
      IF (ISTAT .NE. 0) THEN
         WRITE(*,*) 'Allocation failure: ALPHA, BETA'
         STOP
      ENDIF

      ALLOCATE(A0(0:2*NXY-1,0:NXY-1),
     &         AX(0:2*NXY-1,0:NXY-1),
     &         AY(0:2*NXY-1,0:NXY-1), STAT=ISTAT)
      IF (ISTAT .NE. 0) THEN
         WRITE(*,*) 'Allocation failure: A0, AX, AY'
         DEALLOCATE(ALPHA,BETA)
         STOP
      ENDIF
C
      ALLOCATE(IP(0:NXY+1),WFFT(0:2*NXY-1),STAT=ISTAT)
      IF (ISTAT .NE. 0) THEN
         WRITE(*,*) 'Allocation failure: IP, WFFT'
         DEALLOCATE(A0,AX,AY,ALPHA,BETA)
         STOP
      ENDIF
C
C     --- centered physical coordinates ---
      DO P = -NH, NH-1
         X(P) = DBLE(P)*DX
         Y(P) = DBLE(P)*DX
      END DO
C
C     --- initialize arrays and Ooura tables ---
      IP(0) = 0
      DO J = 0, NXY-1
         DO I = 0, 2*NXY-1
            A0(I,J) = 0.0D0
            AX(I,J) = 0.0D0
            AY(I,J) = 0.0D0
         END DO
      END DO
C     ------------------------------------------------------------------
C     Construct the surface-height spectrum in ordinary FFT ordering.
C     ------------------------------------------------------------------
      SCALE = DBLE(NXY)*DBLE(NXY)
      DO J = 0, NXY-1
         IF (J .LT. NH) THEN
            N = J
         ELSE
            N = J-NXY
         ENDIF
         KY = DK*DBLE(N)
         DO I = 0, NXY-1
            IF (I .LT. NH) THEN
               M = I
            ELSE
               M = I-NXY
            ENDIF
            KX = DK*DBLE(M)
            IC = MOD(NXY-I,NXY)
            JC = MOD(NXY-J,NXY)
            LIND  = I  + NXY*J
            LCONJ = IC + NXY*JC
            IF (LIND .GT. LCONJ) EXIT
            SELF = (I .EQ. IC .AND. J .EQ. JC)
            IF (I .EQ. 0 .AND. J .EQ. 0) THEN
               XR = 0.0D0
               XI = 0.0D0
            ELSE
               SH = PI*CORRL*CORRL*SIGMAH*SIGMAH*
     &              DEXP(-0.25D0*CORRL*CORRL*(KX*KX+KY*KY))
               AMP = DSQRT(SH*DK*DK/(TWOPI*TWOPI))
               CALL GAUSSIAN_PAIR(ISEED,G1,G2)
               IF (SELF) THEN
                  XR = AMP*G1
                  XI = 0.0D0
               ELSE
                  XR = AMP*G1/DSQRT(2.0D0)
                  XI = AMP*G2/DSQRT(2.0D0)
               ENDIF
            ENDIF
            IF (MOD(IABS(M+N),2) .NE. 0) THEN
               XR = -XR
               XI = -XI
            ENDIF
            A0(2*I  ,J) = SCALE*XR
            A0(2*I+1,J) = SCALE*XI
            IF (.NOT. SELF) THEN
               A0(2*IC  ,JC) =  SCALE*XR
               A0(2*IC+1,JC) = -SCALE*XI
            ENDIF
         END DO
      END DO
C     ------------------------------------------------------------------
C     Construct the spectra of ALPHA=dh/dx and BETA=dh/dy.
C     ------------------------------------------------------------------
      DO J = 0, NXY-1
         IF (J .LT. NH) THEN
            N = J
         ELSE
            N = J-NXY
         ENDIF
         KYT = DK*DBLE(N)
         IF (J .EQ. NH) KYT = 0.0D0
         DO I = 0, NXY-1
            IF (I .LT. NH) THEN
               M = I
            ELSE
               M = I-NXY
            ENDIF
            KXT = DK*DBLE(M)
            IF (I .EQ. NH) KXT = 0.0D0
            XR = A0(2*I  ,J)
            XI = A0(2*I+1,J)
            AX(2*I  ,J) = -KXT*XI
            AX(2*I+1,J) =  KXT*XR
            AY(2*I  ,J) = -KYT*XI
            AY(2*I+1,J) =  KYT*XR
         END DO
      END DO
C
C     --- inverse transforms with positive exponential ---
      IF ( DIRECT_FT ) THEN
        CALL CDFT2D_DIRECT(NXY,1,A0)
        CALL CDFT2D_DIRECT(NXY,1,AX)
        CALL CDFT2D_DIRECT(NXY,1,AY)
      ELSE
        CALL CDFT2D(N1MAX,2*NXY,NXY,1,A0,IP,WFFT)
        CALL CDFT2D(N1MAX,2*NXY,NXY,1,AX,IP,WFFT)
        CALL CDFT2D(N1MAX,2*NXY,NXY,1,AY,IP,WFFT)
      END IF
C
C     --- copy to centered physical arrays and compute unit normals ---
      SCALE = 1.0D0/(DBLE(NXY)*DBLE(NXY))
      DO J = 0, NXY-1
         Q = J-NH
         DO I = 0, NXY-1
            P = I-NH
            H(P,Q)     = SCALE*A0(2*I,J)
            ALPHA(P,Q) = SCALE*AX(2*I,J)
            BETA(P,Q)  = SCALE*AY(2*I,J)
            DEN = DSQRT(1.0D0+ALPHA(P,Q)*ALPHA(P,Q)
     &                         +BETA(P,Q)*BETA(P,Q))
            NX(P,Q) =  ALPHA(P,Q)/DEN
            NY(P,Q) =  BETA(P,Q)/DEN
            NZ(P,Q) = -1.0D0/DEN
         END DO
      END DO
C
C     --- release all internal storage ---
      DEALLOCATE(A0,AX,AY,IP,WFFT,ALPHA,BETA)

      RETURN
      END
C     *************************************************************************
      SUBROUTINE VERIFY_GAUSSIAN_SURFACE
     I          ( NXY, LXY, CORRL, H, NX, NY, NZ,
     O            HMEAN, HVAR, HRMS, SLOPE_RMS, ILAG,
     O            CORR_EST, CORR_EXACT )
C     ------------------------------------------------------------------
C     Diagnostics for one realization.  The slopes are recovered from
C           ALPHA=-NX/NZ,  BETA=-NY/NZ.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER          NXY, ILAG
      DOUBLE PRECISION LXY, CORRL
      DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                   -NXY/2:NXY/2-1)
      DOUBLE PRECISION NX(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NY(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION NZ(-NXY/2:NXY/2-1,
     &                    -NXY/2:NXY/2-1)
      DOUBLE PRECISION HMEAN, HVAR, HRMS, SLOPE_RMS
      DOUBLE PRECISION CORR_EST, CORR_EXACT

      INTEGER          P, Q, PPER, NH
      DOUBLE PRECISION DX, SUMH, SUMH2, SUMS2, SUMC, DEN
      DOUBLE PRECISION DIST, ALPHA, BETA

      NH  = NXY/2
      DX  = LXY/DBLE(NXY)
      DEN = DBLE(NXY)*DBLE(NXY)

      SUMH  = 0.0D0
      SUMH2 = 0.0D0
      SUMS2 = 0.0D0

      DO Q = -NH, NH-1
         DO P = -NH, NH-1
            SUMH  = SUMH  + H(P,Q)
            SUMH2 = SUMH2 + H(P,Q)*H(P,Q)
            IF (DABS(NZ(P,Q)) .GT. 1.0D-300) THEN
               ALPHA = -NX(P,Q)/NZ(P,Q)
               BETA  = -NY(P,Q)/NZ(P,Q)
            ELSE
               ALPHA = 0.0D0
               BETA  = 0.0D0
            ENDIF
            SUMS2 = SUMS2+ALPHA*ALPHA+BETA*BETA
         END DO
      END DO
      HMEAN = SUMH/DEN
      HVAR  = SUMH2/DEN-HMEAN*HMEAN
      IF (HVAR .LT. 0.0D0) HVAR = 0.0D0
      HRMS      = DSQRT(HVAR)
      SLOPE_RMS = DSQRT(SUMS2/DEN)

      ILAG = NINT(CORRL/DX)
      IF (ILAG .LT. 0) ILAG = 0
      IF (ILAG .GT. NH) ILAG = NH

      SUMC = 0.0D0
      DO Q = -NH, NH-1
         DO P = -NH, NH-1
            PPER = P+ILAG
            IF (PPER .GT. NH-1) PPER = PPER-NXY
            SUMC = SUMC+H(P,Q)*H(PPER,Q)
         END DO
      END DO

      IF (HVAR .GT. 0.0D0) THEN
         CORR_EST = (SUMC/DEN-HMEAN*HMEAN)/HVAR
      ELSE
         CORR_EST = 0.0D0
      ENDIF

      DIST       = DBLE(ILAG)*DX
      CORR_EXACT = DEXP(-(DIST/CORRL)**2)

      RETURN
      END
C     *************************************************************************
      SUBROUTINE GAUSSIAN_PAIR(ISEED,G1,G2)
C     ------------------------------------------------------------------
C     Two independent standard normal random variables (Box-Muller).
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER          ISEED
      DOUBLE PRECISION G1, G2, U1, U2, R, PHI, PI
      DOUBLE PRECISION PM_UNIFORM
      EXTERNAL         PM_UNIFORM
      PARAMETER       ( PI = 3.141592653589793238462643D0 )

      U1 = PM_UNIFORM(ISEED)
      U2 = PM_UNIFORM(ISEED)
      IF (U1 .LT. 1.0D-300) U1 = 1.0D-300

      R   = DSQRT(-2.0D0*DLOG(U1))
      PHI = 2.0D0*PI*U2
      G1  = R*DCOS(PHI)
      G2  = R*DSIN(PHI)

      RETURN
      END
C     *************************************************************************
      DOUBLE PRECISION FUNCTION PM_UNIFORM(ISEED)
C     ------------------------------------------------------------------
C      Park-Miller minimal-standard generator with Schrage arithmetic.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER ISEED, K
      INTEGER IA, IM, IQ, IR
      PARAMETER (IA=16807,IM=2147483647,IQ=127773,IR=2836)

      IF (ISEED .LE. 0 .OR. ISEED .GE. IM) ISEED = 13579
      K     = ISEED/IQ
      ISEED = IA*(ISEED-K*IQ)-IR*K
      IF (ISEED .LT. 0) ISEED = ISEED+IM

      PM_UNIFORM = DBLE(ISEED)/DBLE(IM)

      RETURN
      END
C     **************************************************************************
      SUBROUTINE TEST_GAUSSIAN_SURFACE( )
      IMPLICIT NONE

      INTEGER NXY, NH
      PARAMETER (NXY=32, NH=NXY/2)

      INTEGER          ISEED, ILAG
      DOUBLE PRECISION LXY, SIGMAH, CORRL
      DOUBLE PRECISION X(-NH:NH-1), Y(-NH:NH-1)
      DOUBLE PRECISION H(-NH:NH-1,-NH:NH-1)
      DOUBLE PRECISION NX(-NH:NH-1,-NH:NH-1)
      DOUBLE PRECISION NY(-NH:NH-1,-NH:NH-1)
      DOUBLE PRECISION NZ(-NH:NH-1,-NH:NH-1)
      DOUBLE PRECISION HMEAN, HVAR, HRMS, SLOPE_RMS
      DOUBLE PRECISION CORR_EST, CORR_EXACT, CORR_DISC
C     ------------------------------------------------------------------
C     Physical and numerical parameters
C     ------------------------------------------------------------------
      LXY    = 5.2D-1
      SIGMAH = 5.0D-3
      CORRL  = 1.0D-1
      ISEED  = 13579
C     ------------------------------------------------------------------
C     Generate one realization of the Gaussian rough surface
C     ------------------------------------------------------------------
      CALL GENERATE_GAUSSIAN_SURFACE
     I          ( NXY, LXY, SIGMAH, CORRL, ISEED,
     O            X, Y, H, NX, NY, NZ )
C     ------------------------------------------------------------------
C     Compute the statistical quantities of the generated realization
C
C     CORR_EST   : sample correlation obtained from the realization
C     CORR_EXACT : continuous infinite-domain Gaussian correlation
C                  exp[-r**2/CORRL**2]
C     ------------------------------------------------------------------
      CALL VERIFY_GAUSSIAN_SURFACE
     I          ( NXY, LXY, CORRL, H, NX, NY, NZ,
     O            HMEAN, HVAR, HRMS, SLOPE_RMS, ILAG,
     O            CORR_EST, CORR_EXACT )
C     ------------------------------------------------------------------
C     Compute the normalized correlation associated with the actual
C     finite discrete spectrum used by the surface generator.
C
C     The zero-frequency mode is omitted, consistently with the
C     condition HAT_H(0,0)=0.
C     ------------------------------------------------------------------
      CALL DISCRETE_GAUSSIAN_CORRELATION
     I          ( NXY, LXY, CORRL, ILAG,
     O            CORR_DISC )
C     ------------------------------------------------------------------
C     Print the results
C     ------------------------------------------------------------------
      WRITE(*, 990) X(-NH),X(NH-1),Y(-NH),Y(NH-1)
      WRITE(*,1000) HMEAN
      WRITE(*,1010) HRMS,SIGMAH
      WRITE(*,1020) SLOPE_RMS,2.0D0*SIGMAH/CORRL
      WRITE(*,*)
      WRITE(*,1030) ILAG,CORR_EST,CORR_EXACT,CORR_DISC

  990 FORMAT(' X range = ',1PE14.6,' to ',1PE14.6,/
     &       ' Y range = ',1PE14.6,' to ',1PE14.6)

 1000 FORMAT(' Mean height               = ',1PE14.6)

 1010 FORMAT(' Realized rms, target rms  = ',1PE14.6,2X,
     &                                           1PE14.6)

 1020 FORMAT(' RMS slope, theoretical    = ',1PE14.6,2X,
     &                                           1PE14.6)

 1030 FORMAT(' Correlation at lag ',I4,'   = ',1PE14.6,/
     &       ' Continuous exact          = ',1PE14.6,/
     &       ' Discrete-spectrum exact   = ',1PE14.6)

      RETURN
      END
C     ******************************************************************
      SUBROUTINE DISCRETE_GAUSSIAN_CORRELATION
     I          ( NXY, LXY, CORRL, ILAG,
     O            CORR_DISC )
C     ------------------------------------------------------------------
C     Compute the normalized correlation corresponding to the finite
C     discrete Gaussian spectrum used by the surface generator.
C     ------------------------------------------------------------------
      IMPLICIT NONE

C     --- arguments ---
      INTEGER          NXY, ILAG
      DOUBLE PRECISION LXY, CORRL, CORR_DISC

C     --- local variables ---
      INTEGER          I, J, M, N, NH
      DOUBLE PRECISION PI, TWOPI
      DOUBLE PRECISION DX, DK, DIST
      DOUBLE PRECISION KX, KY, K2
      DOUBLE PRECISION SPEC
      DOUBLE PRECISION SUM0, SUMR

      PARAMETER       ( PI =
     &                  3.1415926535897932384626433832795D0 )
C     ------------------------------------------------------------------
C     Grid parameters
C     ------------------------------------------------------------------
      TWOPI = 2.0D0*PI
      NH    = NXY/2

      DX    = LXY/DBLE(NXY)
      DK    = TWOPI/LXY
      DIST  = DBLE(ILAG)*DX
C     ------------------------------------------------------------------
C     Accumulate the zero-separation spectral sum and the spectral
C     covariance at the specified lag.
C     ------------------------------------------------------------------
      SUM0 = 0.0D0
      SUMR = 0.0D0
      DO J = 0, NXY-1
C
C        --- signed y Fourier index in ordinary FFT ordering ---
         IF (J .LT. NH) THEN
            N = J
         ELSE
            N = J-NXY
         ENDIF
         KY = DK*DBLE(N)
         DO I = 0, NXY-1
C
C           --- signed x Fourier index in ordinary FFT ordering ---
            IF (I .LT. NH) THEN
               M = I
            ELSE
               M = I-NXY
            ENDIF
            KX = DK*DBLE(M)
C
C           --- omit the zero-frequency mode ---
            IF (I .NE. 0 .OR. J .NE. 0) THEN
               K2 = KX*KX+KY*KY
C
C              S_H is proportional to
C                 EXP[-CORRL**2*K2/4].
C
               SPEC = DEXP(-0.25D0*CORRL*CORRL*K2)
               SUM0 = SUM0+SPEC
               SUMR = SUMR+SPEC*DCOS(KX*DIST)
            ENDIF
         END DO
      END DO
C     ------------------------------------------------------------------
C     Normalize the correlation
C     ------------------------------------------------------------------
      IF (SUM0 .GT. 0.0D0) THEN
         CORR_DISC = SUMR/SUM0
      ELSE
         CORR_DISC = 0.0D0
      ENDIF

      RETURN
      END
C     ***********************************************************************
      SUBROUTINE WRITE_SURFACE_HEIGHT_NORMALS
     I         ( NXY, X, Y, H, NX, NY, NZ, NORMAL_STEP,
     I           HEIGHT_FILENAME, NORMAL_FILENAME,
     O           INFO )
C     -----------------------------------------------------------------------
C     Write the Gaussian rough-surface height and a subsampled set of
C     surface normals for plotting with gnuplot.
C
C     INFO:
C        INFO = 0 : successful completion
C        INFO = 1 : error opening HEIGHT_FILENAME
C        INFO = 2 : error writing HEIGHT_FILENAME
C        INFO = 3 : error closing HEIGHT_FILENAME
C        INFO = 4 : invalid NORMAL_STEP
C        INFO = 5 : error opening NORMAL_FILENAME
C        INFO = 6 : error writing NORMAL_FILENAME
C        INFO = 7 : error closing NORMAL_FILENAME
C     -----------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- module arguments ---
      INTEGER          NXY, NORMAL_STEP, INFO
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
      CHARACTER*(*)    HEIGHT_FILENAME
      CHARACTER*(*)    NORMAL_FILENAME
C
C     --- local variables ---
      INTEGER          U, V, IOS
      INTEGER          HEIGHT_UNIT, NORMAL_UNIT
      INTEGER          UMIN, UMAX, VMIN, VMAX
C
      INFO        = 0
      HEIGHT_UNIT = 31
      NORMAL_UNIT = 32

      UMIN = -NXY/2
      UMAX =  NXY/2-1
      VMIN = -NXY/2
      VMAX =  NXY/2-1

      IF (NORMAL_STEP .LE. 0) THEN
          INFO = 4
          RETURN
      ENDIF
C     -----------------------------------------------------------------------
C     Write the complete structured height grid.
C     -----------------------------------------------------------------------
      OPEN(UNIT=HEIGHT_UNIT, FILE=HEIGHT_FILENAME,
     &     STATUS='REPLACE', FORM='FORMATTED',
     &     ACTION='WRITE', IOSTAT=IOS)
      IF (IOS .NE. 0) THEN
          INFO = 1
          RETURN
      ENDIF
      WRITE(HEIGHT_UNIT,'(A)',IOSTAT=IOS)
     &    '# Columns: x, y, H(x,y)'
      IF (IOS .NE. 0) THEN
          INFO = 2
          CLOSE(HEIGHT_UNIT)
          RETURN
      ENDIF
C
      DO V = VMIN, VMAX
          DO U = UMIN, UMAX
              WRITE(HEIGHT_UNIT,'(3(1X,ES24.16))',
     &              IOSTAT=IOS)
     &              X(U), Y(V), H(U,V)
              IF (IOS .NE. 0) THEN
                  INFO = 2
                  CLOSE(HEIGHT_UNIT)
                  RETURN
              ENDIF
          ENDDO
C
C         Blank line between successive constant-y rows.
C
          WRITE(HEIGHT_UNIT,'(A)',IOSTAT=IOS) ' '
          IF (IOS .NE. 0) THEN
              INFO = 2
              CLOSE(HEIGHT_UNIT)
              RETURN
          ENDIF
      ENDDO
      CLOSE(HEIGHT_UNIT,IOSTAT=IOS)
      IF (IOS .NE. 0) THEN
          INFO = 3
          RETURN
      ENDIF
C     -----------------------------------------------------------------------
C     Write a subsampled set of surface normals.
C     -----------------------------------------------------------------------
      OPEN(UNIT=NORMAL_UNIT, FILE=NORMAL_FILENAME,
     &     STATUS='REPLACE', FORM='FORMATTED',
     &     ACTION='WRITE', IOSTAT=IOS)
      IF (IOS .NE. 0) THEN
          INFO = 5
          RETURN
      ENDIF
      WRITE(NORMAL_UNIT,'(A)',IOSTAT=IOS)
     &    '# Columns: x, y, H(x,y), Nx, Ny, Nz'
      IF (IOS .NE. 0) THEN
          INFO = 6
          CLOSE(NORMAL_UNIT)
          RETURN
      ENDIF
      DO V = VMIN, VMAX, NORMAL_STEP
          DO U = UMIN, UMAX, NORMAL_STEP
              WRITE(NORMAL_UNIT,'(6(1X,ES24.16))',
     &              IOSTAT=IOS)
     &              X(U), Y(V), H(U,V),
     &              NX(U,V), NY(U,V), NZ(U,V)
              IF (IOS .NE. 0) THEN
                  INFO = 6
                  CLOSE(NORMAL_UNIT)
                  RETURN
              ENDIF
          ENDDO
      ENDDO
      CLOSE(NORMAL_UNIT,IOSTAT=IOS)
      IF (IOS .NE. 0) THEN
          INFO = 7
          RETURN
      ENDIF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE CDFT2D_DIRECT(NXY,ISGN,A)
C     ------------------------------------------------------------------
C     Direct separable two-dimensional complex DFT for arbitrary NXY.
C
C     A(2*I,J)   = real part
C     A(2*I+1,J) = imaginary part
C
C     ISGN = +1 : positive exponential
C     ISGN = -1 : negative exponential
C
C     No normalization is applied, matching Ooura CDFT2D.
C     Cost: O(NXY**3), rather than O(NXY**2 LOG NXY) for an FFT.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER NXY, ISGN
      DOUBLE PRECISION A(0:2*NXY-1,0:NXY-1)
      DOUBLE PRECISION, ALLOCATABLE :: B(:,:), CT(:,:), ST(:,:)
      INTEGER I,J,K,ISTAT
      DOUBLE PRECISION PI,TWOPI,ANG,SGN,XR,XI,C,S
      PARAMETER (PI=3.141592653589793238462643D0)
C
      IF (ISGN .GE. 0) THEN
         SGN = 1.0D0
      ELSE
         SGN = -1.0D0
      ENDIF
      TWOPI = 2.0D0*PI

      ALLOCATE(B(0:2*NXY-1,0:NXY-1),
     &         CT(0:NXY-1,0:NXY-1),
     &         ST(0:NXY-1,0:NXY-1),STAT=ISTAT)
      IF (ISTAT .NE. 0) THEN
         WRITE(*,*) 'CDFT2D_DIRECT: allocation failure'
         STOP
      ENDIF
C
C     --- Table exp[ISGN*j*2*pi*I*K/NXY] ---.
      DO K=0,NXY-1
         DO I=0,NXY-1
            ANG=TWOPI*DBLE(I)*DBLE(K)/DBLE(NXY)
            CT(I,K)=DCOS(ANG)
            ST(I,K)=SGN*DSIN(ANG)
         END DO
      END DO
C
C     --- Transform first index. ---
      DO J=0,NXY-1
         DO K=0,NXY-1
            XR=0.0D0
            XI=0.0D0
            DO I=0,NXY-1
               C=CT(I,K)
               S=ST(I,K)
               XR=XR+A(2*I,J)*C-A(2*I+1,J)*S
               XI=XI+A(2*I,J)*S+A(2*I+1,J)*C
            END DO
            B(2*K,J)=XR
            B(2*K+1,J)=XI
         END DO
      END DO
C
C     --- Transform second index. ---
      DO I=0,NXY-1
         DO K=0,NXY-1
            XR=0.0D0
            XI=0.0D0
            DO J=0,NXY-1
               C=CT(J,K)
               S=ST(J,K)
               XR=XR+B(2*I,J)*C-B(2*I+1,J)*S
               XI=XI+B(2*I,J)*S+B(2*I+1,J)*C
            END DO
            A(2*I,K)=XR
            A(2*I+1,K)=XI
         END DO
      END DO
      DEALLOCATE(B,CT,ST)
      RETURN
      END
