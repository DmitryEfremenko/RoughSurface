C     ******************************************************************
      SUBROUTINE SOLVE_TRANSITION_OPERATOR_ONE_OPENMP_SHIFTED
     I          ( NFFT, LXY, QPP,
     I            COMPUTE_RCOND, COMPUTE_RESIDUAL,
     O            T21, RCOND_EST, RESMAX, INFO )
C     ------------------------------------------------------------------
C     Solve the discretized transition-operator equation for one
C     arbitrary incident direction represented on a shifted Fourier
C     grid.
C
C     INFO
C          0 : successful solution
C         -1 : invalid input
C        -10 : allocation failure for main arrays
C        -11 : allocation failure for RCOND work arrays
C
C        INFO > 0 returned directly from ZGETRF when the matrix is
C        singular.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NFFT, INFO
      DOUBLE PRECISION LXY
      DOUBLE PRECISION RCOND_EST, RESMAX
      LOGICAL          COMPUTE_RCOND, COMPUTE_RESIDUAL
C
      COMPLEX*16       QPP(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
      COMPLEX*16       T21(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
C     --- local integer variables ---
      INTEGER          NFH, NM, NSYS
      INTEGER          IU, IV, IU1, IV1
      INTEGER          U, V, U1, V1
      INTEGER          N, N1
      INTEGER          IROW, ICOL
      INTEGER          IERR
      INTEGER          LWORK
C
C     --- local real variables ---
      DOUBLE PRECISION PI, DK, WEIGHT
      DOUBLE PRECISION ANORM
C
C     --- local complex variables ---
      COMPLEX*16       CWEIGHT, CZERO
C
C     --- allocated arrays ---
      COMPLEX*16       A, B
      ALLOCATABLE      A(:,:), B(:,:)
C
      COMPLEX*16       WORK
      ALLOCATABLE      WORK(:)
C
      DOUBLE PRECISION RWORK
      ALLOCATABLE      RWORK(:)
C
      INTEGER          IPIV
      ALLOCATABLE      IPIV(:)
C
      PARAMETER       ( PI =
     &   3.141592653589793238462643D0 )
C     ------------------------------------------------------------------
C     Initialize output quantities.
C     ------------------------------------------------------------------
      INFO      = 0
      RCOND_EST = -1.0D0
      RESMAX    = -1.0D0
      CZERO = DCMPLX(0.0D0,0.0D0)
C     ------------------------------------------------------------------
C     Check input parameters.
C     ------------------------------------------------------------------
      IF (MOD(NFFT,2) .NE. 0 .OR.
     &    NFFT .LT. 2 .OR.
     &    LXY .LE. 0.0D0) THEN
         INFO = -1
         RETURN
      ENDIF
C
      NFH = NFFT/2
C     ------------------------------------------------------------------
C     Define system dimensions and Fourier integration weight.
C     ------------------------------------------------------------------
      NM     = NFFT*NFFT
      NSYS   = 2*NM
C
      DK      = 2.0D0*PI/LXY
      WEIGHT  = DK*DK
      CWEIGHT = DCMPLX(WEIGHT,0.0D0)
C     ------------------------------------------------------------------
C     Allocate only the arrays always required for the direct solve.
C     ------------------------------------------------------------------
      ALLOCATE(A(NSYS,NSYS),
     &         B(NSYS,2),
     &         IPIV(NSYS),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Allocate the ZGECON work arrays only if requested.
C     ------------------------------------------------------------------
      IF (COMPUTE_RCOND) THEN
         LWORK = 2*NSYS
         ALLOCATE(WORK(LWORK),
     &            RWORK(2*NSYS),
     &            STAT=IERR)
         IF (IERR .NE. 0) THEN
            DEALLOCATE(A,B,IPIV)
            INFO = -11
            RETURN
         ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Initialize the two right-hand sides.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IROW)
      DO IROW = 1,NSYS
         B(IROW,1) = CZERO
         B(IROW,2) = CZERO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Initialize T21.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IV1,IU1,V1,U1)
      DO IV1 = 1,NFFT
         DO IU1 = 1,NFFT
            V1 = IV1-NFH-1
            U1 = IU1-NFH-1
            T21(1,1,U1,V1) = CZERO
            T21(2,1,U1,V1) = CZERO
            T21(1,2,U1,V1) = CZERO
            T21(2,2,U1,V1) = CZERO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Assemble the dense coefficient matrix
C          A = WEIGHT*QPP.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IV1,IU1,V1,U1,N1,ICOL)
C$OMP& PRIVATE(IV,IU,V,U,N,IROW)
      DO IV1 = 1,NFFT
         DO IU1 = 1,NFFT
            V1 = IV1-NFH-1
            U1 = IU1-NFH-1
C
C           Scalar mode index of the column Fourier mode.
C
            N1 = (IV1-1)*NFFT+IU1
            ICOL = 2*N1-1
C
C           Traverse all row Fourier modes.
C
            DO IV = 1,NFFT
               V = IV-NFH-1
               DO IU = 1,NFFT
                  U = IU-NFH-1
                  N    = (IV-1)*NFFT+IU
                  IROW = 2*N-1
C
C                 First incoming polarization column.
C
                  A(IROW  ,ICOL  ) = CWEIGHT*QPP(1,1,U,V,U1,V1)
                  A(IROW+1,ICOL  ) = CWEIGHT*QPP(2,1,U,V,U1,V1)
C
C                 Second incoming polarization column.
C
                  A(IROW  ,ICOL+1) = CWEIGHT*QPP(1,2,U,V,U1,V1)
                  A(IROW+1,ICOL+1) = CWEIGHT*QPP(2,2,U,V,U1,V1)
               END DO
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Assemble the two incident-polarization right-hand sides.
C     ------------------------------------------------------------------
      N = 1+NFH*NFFT+NFH
      B(2*N-1,1) = DCMPLX(1.0D0/WEIGHT,0.0D0)
      B(2*N  ,2) = DCMPLX(1.0D0/WEIGHT,0.0D0)
C     ------------------------------------------------------------------
C     Compute the one-norm of the ORIGINAL matrix only when an
C     estimate of the condition number has been requested.
C     ------------------------------------------------------------------
      IF (COMPUTE_RCOND) THEN
         CALL MATRIX_ONE_NORM_Z
     I      ( NSYS, A,
     O        ANORM )
      ENDIF
C     ------------------------------------------------------------------
C     LU factorization.
C     ------------------------------------------------------------------
      CALL ZGETRF
     I   ( NSYS, NSYS, A, NSYS,
     O     IPIV, INFO )
      IF (INFO .NE. 0) THEN
         IF (COMPUTE_RCOND) THEN
            DEALLOCATE(WORK,RWORK)
         ENDIF
         DEALLOCATE(A,B,IPIV)
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Optional reciprocal one-norm condition estimate.
C     ------------------------------------------------------------------
      IF (COMPUTE_RCOND) THEN
         CALL ZGECON
     I      ( '1', NSYS, A, NSYS, ANORM,
     O        RCOND_EST,
     W        WORK, RWORK,
     O        INFO )
         IF (INFO .NE. 0) THEN
            DEALLOCATE(WORK,RWORK)
            DEALLOCATE(A,B,IPIV)
            RETURN
         ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Solve the two polarization systems simultaneously.
C          A*X = B.
C     ------------------------------------------------------------------
      CALL ZGETRS
     I   ( 'N', NSYS, 2, A, NSYS, IPIV,
     M     B, NSYS,
     O     INFO )
      IF (INFO .NE. 0) THEN
         IF (COMPUTE_RCOND) THEN
            DEALLOCATE(WORK,RWORK)
         ENDIF
         DEALLOCATE(A,B,IPIV)
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Reconstruct the 2 by 2 transmission block belonging to every
C     shifted Fourier mode.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IV1,IU1,V1,U1,N1)
      DO IV1 = 1,NFFT
         DO IU1 = 1,NFFT
            V1 = IV1-NFH-1
            U1 = IU1-NFH-1
            N1 = (IV1-1)*NFFT+IU1
            T21(1,1,U1,V1) = B(2*N1-1,1)
            T21(2,1,U1,V1) = B(2*N1  ,1)
            T21(1,2,U1,V1) = B(2*N1-1,2)
            T21(2,2,U1,V1) = B(2*N1  ,2)
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Optional maximum relative residual.
C     ------------------------------------------------------------------
      IF (COMPUTE_RESIDUAL) THEN
         CALL CHECK_TRANSITION_RESIDUAL_ONE_SHIFTED
     I      ( NFFT, LXY, QPP, T21,
     O        RESMAX )
      ENDIF
C     ------------------------------------------------------------------
C     Release memory.
C     ------------------------------------------------------------------
      IF (COMPUTE_RCOND) THEN
         DEALLOCATE(WORK,RWORK)
      ENDIF
      DEALLOCATE(A,B,IPIV)
C
      INFO = 0
      RETURN
      END
C     ******************************************************************
      SUBROUTINE SOLVE_TRANSITION_OPERATOR_ONE_OPENMP_SHIFTED1
     I          ( NFFT, LXY, QPP,
     O            T21, RCOND_EST, RESMAX, INFO )
C     ------------------------------------------------------------------
C     Solve the discretized transition-operator equation for one
C     arbitrary incident direction represented on a shifted Fourier
C     grid.
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NFFT, INFO
      DOUBLE PRECISION LXY
      DOUBLE PRECISION RCOND_EST, RESMAX
C
      COMPLEX*16       QPP(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
      COMPLEX*16       T21(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
C     --- local integer variables ---
      INTEGER          NFH, NM, NSYS
      INTEGER          IU, IV, IU1, IV1
      INTEGER          U, V, U1, V1
      INTEGER          N, N1, IROW, ICOL
      INTEGER          MU, NU, IRHS, IERR
      INTEGER          LWORK
C
C     --- local real variables ---
      DOUBLE PRECISION PI, DK, WEIGHT
      DOUBLE PRECISION ANORM
C
C     --- local complex variables ---
      COMPLEX*16       CWEIGHT
C
C     --- allocated arrays ---
      COMPLEX*16       A, B, WORK
      ALLOCATABLE      A(:,:), B(:,:), WORK(:)
C
      DOUBLE PRECISION RWORK
      ALLOCATABLE      RWORK(:)
C
      INTEGER          IPIV
      ALLOCATABLE      IPIV(:)
C
      PARAMETER       ( PI = 3.141592653589793238462643D0 )
C     ------------------------------------------------------------------
C     Initialize output quantities.
C     ------------------------------------------------------------------
      INFO      = 0
      RCOND_EST = 0.0D0
      RESMAX    = 0.0D0
C     ------------------------------------------------------------------
C     Check the input parameters.
C     ------------------------------------------------------------------
      IF (MOD(NFFT,2) .NE. 0 .OR. NFFT .LT. 2 .OR.
     &    LXY .LE. 0.0D0) THEN
         INFO = -1
         RETURN
      ENDIF
C
      NFH = NFFT/2
C     ------------------------------------------------------------------
C     Define the system dimensions and quadrature weight.
C     ------------------------------------------------------------------
      NM     = NFFT*NFFT
      NSYS   = 2*NM
C
      DK      = 2.0D0*PI/LXY
      WEIGHT  = DK*DK
      CWEIGHT = DCMPLX(WEIGHT,0.0D0)
C
      LWORK = 2*NSYS
C     ------------------------------------------------------------------
C     Allocate the system arrays.
C     ------------------------------------------------------------------
      ALLOCATE(A(NSYS,NSYS),
     &         B(NSYS,2),
     &         IPIV(NSYS),
     &         WORK(LWORK),
     &         RWORK(2*NSYS),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Initialize the right-hand sides.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IRHS,IROW)
      DO IRHS = 1,2
         DO IROW = 1,NSYS
            B(IROW,IRHS) = DCMPLX(0.0D0,0.0D0)
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Initialize T21.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(U1,V1,MU,NU)
      DO V1 = -NFH,NFH-1
         DO U1 = -NFH,NFH-1
            DO NU = 1,2
               DO MU = 1,2
                  T21(MU,NU,U1,V1) =
     &                 DCMPLX(0.0D0,0.0D0)
               END DO
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Assemble the dense system matrix
C          A = W*QPP.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(4) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IV1,IU1,IV,IU)
C$OMP& PRIVATE(U1,V1,U,V,N1,N)
C$OMP& PRIVATE(NU,MU,ICOL,IROW)
      DO IV1 = 1,NFFT
         DO IU1 = 1,NFFT
            DO IV = 1,NFFT
               DO IU = 1,NFFT
                  V1 = IV1-NFH-1
                  U1 = IU1-NFH-1
                  V = IV-NFH-1
                  U = IU-NFH-1
                  N1 = 1+(V1+NFH)*NFFT+(U1+NFH)
                  N  = 1+(V +NFH)*NFFT+(U +NFH)
                  DO NU = 1,2
                     ICOL = 2*(N1-1)+NU
                     DO MU = 1,2
                        IROW = 2*(N-1)+MU
                        A(IROW,ICOL) = CWEIGHT*QPP(MU,NU,U,V,U1,V1)
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Assemble the two polarization right-hand sides.
C     ------------------------------------------------------------------
      N = 1+NFH*NFFT+NFH
      B(2*N-1,1) = DCMPLX(1.0D0/WEIGHT,0.0D0)
      B(2*N  ,2) = DCMPLX(1.0D0/WEIGHT,0.0D0)
C     ------------------------------------------------------------------
C     Compute the one-norm of the original coefficient matrix.
C     ------------------------------------------------------------------
      CALL MATRIX_ONE_NORM_Z
     I          ( NSYS, A,
     O            ANORM )
C     ------------------------------------------------------------------
C     Compute the LU factorization.
C     ------------------------------------------------------------------
      CALL ZGETRF(NSYS,NSYS,A,NSYS,IPIV,INFO)
      IF (INFO .NE. 0) THEN
         DEALLOCATE(A,B,IPIV,WORK,RWORK)
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Estimate the reciprocal one-norm condition number.
C     ------------------------------------------------------------------
      CALL ZGECON('1',NSYS,A,NSYS,ANORM,RCOND_EST,
     &            WORK,RWORK,INFO)
      IF (INFO .NE. 0) THEN
         DEALLOCATE(A,B,IPIV,WORK,RWORK)
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Solve for the two incident polarization states.
C     ------------------------------------------------------------------
      CALL ZGETRS('N',NSYS,2,A,NSYS,IPIV,B,NSYS,INFO)
      IF (INFO .NE. 0) THEN
         DEALLOCATE(A,B,IPIV,WORK,RWORK)
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Reconstruct the 2 by 2 transmission blocks.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IV1,IU1,V1,U1,N1)
      DO IV1 = 1,NFFT
         DO IU1 = 1,NFFT
            V1 = IV1-NFH-1
            U1 = IU1-NFH-1
            N1 = 1+(V1+NFH)*NFFT+(U1+NFH)
            T21(1,1,U1,V1) = B(2*N1-1,1)
            T21(1,2,U1,V1) = B(2*N1-1,2)
            T21(2,1,U1,V1) = B(2*N1  ,1)
            T21(2,2,U1,V1) = B(2*N1  ,2)
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Compute the maximum relative residual.
C     ------------------------------------------------------------------
      CALL CHECK_TRANSITION_RESIDUAL_ONE_SHIFTED
     I          ( NFFT, LXY, QPP, T21,
     O            RESMAX )
C     ------------------------------------------------------------------
C     Release the system arrays.
C     ------------------------------------------------------------------
      DEALLOCATE(A,B,IPIV,WORK,RWORK)
      RETURN
      END
C     ******************************************************************
      SUBROUTINE CHECK_TRANSITION_RESIDUAL_ONE_SHIFTED
     I          ( NFFT, LXY, QPP, T21,
     O            RESMAX )
C     ------------------------------------------------------------------
C     Compute the maximum relative residual of the transition equation
C     for one arbitrary incident direction represented on the shifted
C     Fourier grid.
C     ------------------------------------------------------------------
      IMPLICIT NONE

C     --- module arguments ---
      INTEGER          NFFT

      DOUBLE PRECISION LXY
      DOUBLE PRECISION RESMAX

      COMPLEX*16       QPP(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)

      COMPLEX*16       T21(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)

C     --- local integer variables ---
      INTEGER          NFH
      INTEGER          IU, IV, IU1, IV1
      INTEGER          U, V, U1, V1
      INTEGER          MU, NU, LAM

C     --- local real variables ---
      DOUBLE PRECISION PI, DK, WEIGHT
      DOUBLE PRECISION SCALE, RABS

C     --- local complex variables ---
      COMPLEX*16       SUM, RHS, RES
      PARAMETER       ( PI = 3.141592653589793238462643D0 )
C     ------------------------------------------------------------------
C                       Fourier-grid quantities.
C     ------------------------------------------------------------------
      NFH    = NFFT/2
      DK     = 2.0D0*PI/LXY
      WEIGHT = DK*DK
      RESMAX = 0.0D0

C     The natural residual scale is the magnitude of the nonzero
C     incident right-hand-side element.
c
      SCALE = 1.0D0/WEIGHT
C     ------------------------------------------------------------------
C     Loop over all output modes.
C     ------------------------------------------------------------------
      DO IV = 1,NFFT
         V = IV-NFH-1
         DO IU = 1,NFFT
            U = IU-NFH-1
            DO NU = 1,2
               DO MU = 1,2
C                 ------------------------------------------------------
C                 Compute
C                   SUM = W * SUM(U1,V1,LAM) QPP(MU,LAM,U,V,U1,V1)
C                       * T21(LAM,NU,U1,V1).
C                 ------------------------------------------------------
                  SUM = DCMPLX(0.0D0,0.0D0)
                  DO IV1 = 1,NFFT
                     V1 = IV1-NFH-1
                     DO IU1 = 1,NFFT
                        U1 = IU1-NFH-1
                        DO LAM = 1,2
                           SUM = SUM +DCMPLX(WEIGHT,0.0D0)
     &                   * QPP(MU,LAM,U,V,U1,V1)*T21(LAM,NU,U1,V1)
                        END DO
                     END DO
                  END DO
C                 ------------------------------------------------------
C                 Shifted-grid right-hand side.
C                 ------------------------------------------------------
                  RHS = DCMPLX(0.0D0,0.0D0)
                  IF (U .EQ. 0 .AND.
     &                V .EQ. 0 .AND.
     &                MU .EQ. NU) THEN
                     RHS = DCMPLX(1.0D0/WEIGHT,0.0D0)
                  ENDIF
C                 ------------------------------------------------------
C                 Residual.
C                 ------------------------------------------------------
                  RES = SUM-RHS
                  RABS = CDABS(RES)
                  IF (CDABS(SUM) .GT. SCALE) SCALE = CDABS(SUM)
                  IF (RABS .GT. RESMAX) RESMAX = RABS
               END DO
            END DO
         END DO
      END DO
C     ------------------------------------------------------------------
C     Relative residual.
C     ------------------------------------------------------------------
      IF (SCALE .GT. 0.0D0) THEN
         RESMAX = RESMAX/SCALE
      ENDIF
      RETURN
      END
C     ******************************************************************
      SUBROUTINE SOLVE_REFLECTION_OPERATOR_ONE_OPENMP_SHIFTED
     I          ( NFFT, LXY, QREF, PRHS,
     I            COMPUTE_RCOND, COMPUTE_RESIDUAL,
     O            R21, RCOND_EST, RESMAX, INFO )
C     ------------------------------------------------------------------
C     Solve the discretized direct reflection-operator equation
C       INT Q(k2perp,k1perp) *R21(k1perp,k0perp) d^2 k1perp
C       = P(k2perp,k0perp)
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NFFT, INFO
      DOUBLE PRECISION LXY
      DOUBLE PRECISION RCOND_EST, RESMAX
      LOGICAL          COMPUTE_RCOND, COMPUTE_RESIDUAL
C
      COMPLEX*16       QREF(2,2,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
C
      COMPLEX*16       PRHS(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
      COMPLEX*16       R21(2,2,-NFFT/2:NFFT/2-1,
     &                        -NFFT/2:NFFT/2-1)
C
C     --- local integer variables ---
      INTEGER          NFH, NM, NSYS
      INTEGER          IU, IV, IU1, IV1
      INTEGER          U, V, U1, V1
      INTEGER          N, N1
      INTEGER          IROW, ICOL
      INTEGER          IERR
      INTEGER          LWORK
C
C     --- local real variables ---
      DOUBLE PRECISION PI, DK, WEIGHT
      DOUBLE PRECISION ANORM
C
C     --- local complex variables ---
      COMPLEX*16       CWEIGHT, CZERO
C
C     --- allocated system arrays ---
      COMPLEX*16       A, B
      ALLOCATABLE      A(:,:), B(:,:)
C
      COMPLEX*16       WORK
      ALLOCATABLE      WORK(:)
C
      DOUBLE PRECISION RWORK
      ALLOCATABLE      RWORK(:)
C
      INTEGER          IPIV
      ALLOCATABLE      IPIV(:)
C
      PARAMETER       ( PI =
     &   3.141592653589793238462643D0 )
C     ------------------------------------------------------------------
C     Initialize.
C     ------------------------------------------------------------------
      INFO      = 0
      RCOND_EST = -1.0D0
      RESMAX    = -1.0D0
C
      CZERO = DCMPLX(0.0D0,0.0D0)
C     ------------------------------------------------------------------
C     Check input.
C     ------------------------------------------------------------------
      IF (MOD(NFFT,2) .NE. 0 .OR.
     &    NFFT .LT. 2 .OR.
     &    LXY .LE. 0.0D0) THEN
         INFO = -1
         RETURN
      ENDIF
C
      NFH = NFFT/2
C     ------------------------------------------------------------------
C     System dimensions and Fourier integration weight.
C     ------------------------------------------------------------------
      NM   = NFFT*NFFT
      NSYS = 2*NM
C
      DK      = 2.0D0*PI/LXY
      WEIGHT  = DK*DK
      CWEIGHT = DCMPLX(WEIGHT,0.0D0)
C     ------------------------------------------------------------------
C     Allocate main arrays.
C     ------------------------------------------------------------------
      ALLOCATE(A(NSYS,NSYS),
     &         B(NSYS,2),
     &         IPIV(NSYS),
     &         STAT=IERR)
      IF (IERR .NE. 0) THEN
         INFO = -10
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Allocate ZGECON work arrays only when requested.
C     ------------------------------------------------------------------
      IF (COMPUTE_RCOND) THEN
         LWORK = 2*NSYS
         ALLOCATE(WORK(LWORK),
     &            RWORK(2*NSYS),
     &            STAT=IERR)
         IF (IERR .NE. 0) THEN
            DEALLOCATE(A,B,IPIV)
            INFO = -11
            RETURN
         ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Initialize R21.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IV,IU,V,U)
      DO IV = 1,NFFT
         DO IU = 1,NFFT
            V = IV-NFH-1
            U = IU-NFH-1
            R21(1,1,U,V) = CZERO
            R21(2,1,U,V) = CZERO
            R21(1,2,U,V) = CZERO
            R21(2,2,U,V) = CZERO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Assemble the dense coefficient matrix
C        A = WEIGHT*QREF.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IV,IU,V,U,N,ICOL)
C$OMP& PRIVATE(IV1,IU1,V1,U1,N1,IROW)
      DO IV = 1,NFFT
         DO IU = 1,NFFT
C
C           Unknown reflected mode: matrix column.
C
            V = IV-NFH-1
            U = IU-NFH-1
            N    = (IV-1)*NFFT+IU
            ICOL = 2*N-1
C
C           Traverse all testing modes: matrix rows.
C
            DO IV1 = 1,NFFT
               V1 = IV1-NFH-1
               DO IU1 = 1,NFFT
                  U1 = IU1-NFH-1
                  N1   = (IV1-1)*NFFT+IU1
                  IROW = 2*N1-1
C
C                 First unknown polarization column.
C
                  A(IROW  ,ICOL  ) = CWEIGHT*QREF(1,1,U,V,U1,V1)
                  A(IROW+1,ICOL  ) = CWEIGHT*QREF(2,1,U,V,U1,V1)
C
C                 Second unknown polarization column.
C
                  A(IROW  ,ICOL+1) = CWEIGHT*QREF(1,2,U,V,U1,V1)
                  A(IROW+1,ICOL+1) = CWEIGHT*QREF(2,2,U,V,U1,V1)
               END DO
            END DO
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Assemble the two right-hand sides.
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IV1,IU1,V1,U1,N1,IROW)
      DO IV1 = 1,NFFT
         DO IU1 = 1,NFFT
            V1 = IV1-NFH-1
            U1 = IU1-NFH-1
            N1   = (IV1-1)*NFFT+IU1
            IROW = 2*N1-1
C
C           Incident polarization 1.
C
            B(IROW  ,1) = PRHS(1,1,U1,V1)
            B(IROW+1,1) = PRHS(2,1,U1,V1)
C
C           Incident polarization 2.
C
            B(IROW  ,2) = PRHS(1,2,U1,V1)
            B(IROW+1,2) = PRHS(2,2,U1,V1)
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Compute the one-norm of the ORIGINAL matrix if requested.
C     ------------------------------------------------------------------
      IF (COMPUTE_RCOND) THEN
         CALL MATRIX_ONE_NORM_Z
     I      ( NSYS, A,
     O        ANORM )
      ENDIF
C     ------------------------------------------------------------------
C     LU factorization.
C     ------------------------------------------------------------------
      CALL ZGETRF
     I   ( NSYS, NSYS, A, NSYS,
     O     IPIV, INFO )
      IF (INFO .NE. 0) THEN
         IF (COMPUTE_RCOND) THEN
            DEALLOCATE(WORK,RWORK)
         ENDIF
         DEALLOCATE(A,B,IPIV)
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Optional reciprocal one-norm condition estimate.
C     ------------------------------------------------------------------
      IF (COMPUTE_RCOND) THEN
         CALL ZGECON
     I      ( '1', NSYS, A, NSYS, ANORM,
     O        RCOND_EST,
     W        WORK, RWORK,
     O        INFO )
         IF (INFO .NE. 0) THEN
            DEALLOCATE(WORK,RWORK)
            DEALLOCATE(A,B,IPIV)
            RETURN
         ENDIF
      ENDIF
C     ------------------------------------------------------------------
C     Solve both incident polarization systems simultaneously:
C          A*X = B.
C     ------------------------------------------------------------------
      CALL ZGETRS
     I   ( 'N', NSYS, 2, A, NSYS, IPIV,
     M     B, NSYS,
     O     INFO )
      IF (INFO .NE. 0) THEN
         IF (COMPUTE_RCOND) THEN
            DEALLOCATE(WORK,RWORK)
         ENDIF
         DEALLOCATE(A,B,IPIV)
         RETURN
      ENDIF
C     ------------------------------------------------------------------
C     Reconstruct the 2 by 2 reflection block at every unknown
C     reflected Fourier mode (U,V).
C     ------------------------------------------------------------------
C$OMP PARALLEL DO COLLAPSE(2) SCHEDULE(STATIC)
C$OMP& DEFAULT(SHARED)
C$OMP& PRIVATE(IV,IU,V,U,N)
      DO IV = 1,NFFT
         DO IU = 1,NFFT
            V = IV-NFH-1
            U = IU-NFH-1
            N = (IV-1)*NFFT+IU
            R21(1,1,U,V) = B(2*N-1,1)
            R21(2,1,U,V) = B(2*N  ,1)
            R21(1,2,U,V) = B(2*N-1,2)
            R21(2,2,U,V) = B(2*N  ,2)
         END DO
      END DO
C$OMP END PARALLEL DO
C     ------------------------------------------------------------------
C     Optional maximum relative residual.
C     ------------------------------------------------------------------
      IF (COMPUTE_RESIDUAL) THEN
         CALL CHECK_REFLECTION_RESIDUAL_ONE_SHIFTED
     I      ( NFFT, LXY, QREF, PRHS, R21,
     O        RESMAX )
      ENDIF
C     ------------------------------------------------------------------
C     Release memory.
C     ------------------------------------------------------------------
      IF (COMPUTE_RCOND) THEN
         DEALLOCATE(WORK,RWORK)
      ENDIF
      DEALLOCATE(A,B,IPIV)
C
      INFO = 0
      RETURN
      END
C     ******************************************************************
      SUBROUTINE CHECK_REFLECTION_RESIDUAL_ONE_SHIFTED
     I          ( NFFT, LXY, QREF, PRHS, R21,
     O            RESMAX )
C     ------------------------------------------------------------------
C     Compute the maximum relative residual of the direct
C     reflection-operator equation
C     ------------------------------------------------------------------
      IMPLICIT NONE
C
C     --- arguments ---
      INTEGER          NFFT
      DOUBLE PRECISION LXY
      DOUBLE PRECISION RESMAX
C
      COMPLEX*16       QREF(2,2,-NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1,
     &                          -NFFT/2:NFFT/2-1)
C
      COMPLEX*16       PRHS(2,2,-NFFT/2:NFFT/2-1,
     &                         -NFFT/2:NFFT/2-1)
C
      COMPLEX*16       R21(2,2,-NFFT/2:NFFT/2-1,
     &                        -NFFT/2:NFFT/2-1)
C
C     --- integer variables ---
      INTEGER          NFH
      INTEGER          IU, IV, IU1, IV1
      INTEGER          U, V, U1, V1
      INTEGER          MU, NU, LAM
C
C     --- real variables ---
      DOUBLE PRECISION PI, DK, WEIGHT
      DOUBLE PRECISION SCALE, RABS
C
C     --- complex variables ---
      COMPLEX*16       SUM, RHS, RES
C
      PARAMETER       ( PI = 3.141592653589793238462643D0 )
C     ------------------------------------------------------------------
C     Fourier-grid quantities.
C     ------------------------------------------------------------------
      NFH = NFFT/2
C
      DK     = 2.0D0*PI/LXY
      WEIGHT = DK*DK
C
      RESMAX = 0.0D0
      SCALE  = 0.0D0
C     ------------------------------------------------------------------
C     Loop over all testing modes and polarization combinations.
C     ------------------------------------------------------------------
      DO IV1 = 1,NFFT
         V1 = IV1-NFH-1
         DO IU1 = 1,NFFT
            U1 = IU1-NFH-1
            DO NU = 1,2
               DO MU = 1,2
C                 ------------------------------------------------------
C                 Compute
C                   SUM = WEIGHT * SUM(U,V,LAM) QREF(MU,LAM,U,V,U1,V1)
C                       *R21(LAM,NU,U,V).
C                 ------------------------------------------------------
                  SUM = DCMPLX(0.0D0,0.0D0)
                  DO IV = 1,NFFT
                     V = IV-NFH-1
                     DO IU = 1,NFFT
                        U = IU-NFH-1
                        DO LAM = 1,2
                           SUM = SUM+DCMPLX(WEIGHT,0.0D0)
     &                     *QREF(MU,LAM,U,V,U1,V1)*R21(LAM,NU,U,V)
                        END DO
                     END DO
                  END DO
C                 ------------------------------------------------------
C                 Right-hand side.
C                 ------------------------------------------------------
                  RHS = PRHS(MU,NU,U1,V1)
C                 ------------------------------------------------------
C                 Residual.
C                 ------------------------------------------------------
                  RES  = SUM-RHS
                  RABS = CDABS(RES)
                  IF (CDABS(SUM) .GT. SCALE)
     &               SCALE = CDABS(SUM)
                  IF (CDABS(RHS) .GT. SCALE)
     &               SCALE = CDABS(RHS)
                  IF (RABS .GT. RESMAX)
     &               RESMAX = RABS
               END DO
            END DO
         END DO
      END DO
C     ------------------------------------------------------------------
C     Relative residual.
C     ------------------------------------------------------------------
      IF (SCALE .GT. 0.0D0) THEN
         RESMAX = RESMAX/SCALE
      ENDIF
C
      RETURN
      END
