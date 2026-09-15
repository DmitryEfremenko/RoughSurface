C     ******************************************************************
      SUBROUTINE LOCAL_G_MATRIX
     I          ( G, PHI1, THETA1, PHI2, THETA2, MREF,
     O            GLOC )
C     ------------------------------------------------------------------
C     Local polarization kernel consistent with
C       M(-r,k1(+)) = +j*PHI1*EXP(-j*k1(+).r),
C       N(-r,k1(+)) =    -THETA1*EXP(-j*k1(+).r).
C
C     Defining
C       A = (G x PHI2)   . THETA1,
C       B = (G x THETA2) . PHI1,
C       C = (G x THETA2) . THETA1,
C       D = (G x PHI2)   . PHI1,
C
C     the local matrix is
C
C                 [ A-m*B       C+m*D  ]
C       GLOC =    [                    ].
C                 [-(D+m*C)    -B+m*A  ]
C     ------------------------------------------------------------------
      IMPLICIT NONE
      DOUBLE PRECISION G(3), PHI1(3), PHI2(3)
      COMPLEX*16       THETA1(3), THETA2(3), MREF, GLOC(2,2)
      COMPLEX*16       GXPHI2(3), GXTHETA2(3)
      COMPLEX*16       AMAT, BMAT, CMAT, DMAT

      CALL CROSS_RR(G,PHI2,GXPHI2)
      CALL CROSS_RC(G,THETA2,GXTHETA2)
      CALL DOT_CC(GXPHI2,THETA1,AMAT)
      CALL DOT_CR(GXTHETA2,PHI1,BMAT)
      CALL DOT_CC(GXTHETA2,THETA1,CMAT)
      CALL DOT_CR(GXPHI2,PHI1,DMAT)

      GLOC(1,1) =  AMAT - MREF*BMAT
      GLOC(1,2) =  CMAT + MREF*DMAT
      GLOC(2,1) = -DMAT - MREF*CMAT
      GLOC(2,2) = -BMAT + MREF*AMAT

      RETURN
      END
C     ******************************************************************
      SUBROUTINE SPHERICAL_BASIS
     I          ( KX, KY, KPERP, K, KZ,
     O            PHI, THETAP, THETAM )
      IMPLICIT NONE
      DOUBLE PRECISION KX, KY, KPERP, PHI(3), TOL
      COMPLEX*16       K, KZ, THETAP(3), THETAM(3)
      PARAMETER       ( TOL = 1.0D-12 )

      IF (KPERP .GT. TOL*DMAX1(1.0D0,CDABS(K))) THEN
         PHI(1) =-KY/KPERP
         PHI(2) = KX/KPERP
         PHI(3) = 0.0D0

         THETAP(1) = (KZ/K)*DCMPLX(KX/KPERP,0.0D0)
         THETAP(2) = (KZ/K)*DCMPLX(KY/KPERP,0.0D0)
         THETAP(3) =-DCMPLX(KPERP,0.0D0)/K

         THETAM(1) =-(KZ/K)*DCMPLX(KX/KPERP,0.0D0)
         THETAM(2) =-(KZ/K)*DCMPLX(KY/KPERP,0.0D0)
         THETAM(3) =-DCMPLX(KPERP,0.0D0)/K
      ELSE
         PHI(1) = 0.0D0
         PHI(2) = 1.0D0
         PHI(3) = 0.0D0

         THETAP(1) = DCMPLX( 1.0D0,0.0D0)
         THETAP(2) = DCMPLX( 0.0D0,0.0D0)
         THETAP(3) = DCMPLX( 0.0D0,0.0D0)

         THETAM(1) = DCMPLX(-1.0D0,0.0D0)
         THETAM(2) = DCMPLX( 0.0D0,0.0D0)
         THETAM(3) = DCMPLX( 0.0D0,0.0D0)
      ENDIF

      RETURN
      END
C     ******************************************************************
      SUBROUTINE SPHERICAL_BASIS_PLUS
     I          ( KX, KY, KPERP, K, KZ,
     O            PHI, THETAP )
      IMPLICIT NONE
      DOUBLE PRECISION KX, KY, KPERP, PHI(3)
      COMPLEX*16       K, KZ, THETAP(3), THETAM(3)

      CALL SPHERICAL_BASIS
     I     ( KX, KY, KPERP, K, KZ,
     O       PHI, THETAP, THETAM )

      RETURN
      END
C     ******************************************************************
      SUBROUTINE OUTGOING_SQRT
     I          ( Z,
     O            W )
      IMPLICIT NONE
      COMPLEX*16       Z, W
      DOUBLE PRECISION TOL
      PARAMETER       ( TOL = 1.0D-12 )

      W = CDSQRT(Z)
      IF (DIMAG(W) .LT. 0.0D0) THEN
         W = -W
      ELSE IF (DABS(DIMAG(W)) .LE. TOL .AND.
     &         DBLE(W) .LT. 0.0D0) THEN
         W = -W
      ENDIF

      RETURN
      END
C     ******************************************************************
      SUBROUTINE LOCAL_P_REFLECTION_MATRIX
     I          ( G, PHI1, THETA1, PHI2M, THETA2M, MREF,
     O            PLOC )
C     ------------------------------------------------------------------
C     Local polarization matrix P_loc(+,-) for the direct
C     reflection-operator equation.
C     ------------------------------------------------------------------
      IMPLICIT NONE

C     --- arguments ---
      DOUBLE PRECISION G(3), PHI1(3), PHI2M(3)
      COMPLEX*16       THETA1(3), THETA2M(3)
      COMPLEX*16       MREF, PLOC(2,2)

C     --- local variables ---
      COMPLEX*16       GXPHI1(3), GXTHETA1(3)
      COMPLEX*16       AMAT, BMAT, CMAT, DMAT
      COMPLEX*16       MINV, CI

      CI   = DCMPLX(0.0D0,1.0D0)
      MINV = DCMPLX(1.0D0,0.0D0)/MREF

C     ------------------------------------------------------------------
C     Cross products.
C     ------------------------------------------------------------------
      CALL CROSS_RR
     I   ( G, PHI1,
     O     GXPHI1 )
      CALL CROSS_RC
     I   ( G, THETA1,
     O     GXTHETA1 )
C     ------------------------------------------------------------------
C     Scalar products.
C
C        A = (G x PHI1)   . THETA2M
C        B = (G x THETA1) . PHI2M
C        C = (G x THETA1) . THETA2M
C        D = (G x PHI1)   . PHI2M
C     ------------------------------------------------------------------
      CALL DOT_CC
     I   ( GXPHI1, THETA2M,
     O     AMAT )
      CALL DOT_CR
     I   ( GXTHETA1, PHI2M,
     O     BMAT )
      CALL DOT_CC
     I   ( GXTHETA1, THETA2M,
     O     CMAT )
      CALL DOT_CR
     I   ( GXPHI1, PHI2M,
     O     DMAT )
C     ------------------------------------------------------------------
C     Assemble P_loc(+,-).
C     ------------------------------------------------------------------
      PLOC(1,1) = AMAT - MINV*BMAT
      PLOC(1,2) = CMAT + MINV*DMAT
      PLOC(2,1) = -CI*( DMAT + MINV*CMAT )
      PLOC(2,2) =  CI*( -BMAT + MINV*AMAT )

      RETURN
      END
C     ******************************************************************
      SUBROUTINE LOCAL_Q_REFLECTION_MATRIX
     I          ( G, PHI1, THETA1, PHI2M, THETA2M, MREF,
     O            QLOC )
C     ------------------------------------------------------------------
C     Local polarization matrix Q_loc(-,-) for the direct
C     reflection-operator equation.
C     ------------------------------------------------------------------
      IMPLICIT NONE

C     --- arguments ---
      DOUBLE PRECISION G(3), PHI1(3), PHI2M(3)
      COMPLEX*16       THETA1(3), THETA2M(3)
      COMPLEX*16       MREF, QLOC(2,2)

C     --- local variables ---
      COMPLEX*16       GXPHI1(3), GXTHETA1(3)
      COMPLEX*16       AMAT, BMAT, CMAT, DMAT
      COMPLEX*16       MINV, CI

      CI   = DCMPLX(0.0D0,1.0D0)
      MINV = DCMPLX(1.0D0,0.0D0)/MREF
C     ------------------------------------------------------------------
C     Cross products.
C     ------------------------------------------------------------------
      CALL CROSS_RR
     I   ( G, PHI1,
     O     GXPHI1 )
      CALL CROSS_RC
     I   ( G, THETA1,
     O     GXTHETA1 )
C     ------------------------------------------------------------------
C     Scalar products.
C
C        A = (G x PHI1)   . THETA2M
C        B = (G x THETA1) . PHI2M
C        C = (G x THETA1) . THETA2M
C        D = (G x PHI1)   . PHI2M
C     ------------------------------------------------------------------
      CALL DOT_CC
     I   ( GXPHI1, THETA2M,
     O     AMAT )
      CALL DOT_CR
     I   ( GXTHETA1, PHI2M,
     O     BMAT )
      CALL DOT_CC
     I   ( GXTHETA1, THETA2M,
     O     CMAT )
      CALL DOT_CR
     I   ( GXPHI1, PHI2M,
     O     DMAT )
C     ------------------------------------------------------------------
C     Assemble Q_loc(-,-).
C     ------------------------------------------------------------------
      QLOC(1,1) = -AMAT + MINV*BMAT
      QLOC(1,2) = -CMAT - MINV*DMAT
      QLOC(2,1) =  CI*( DMAT + MINV*CMAT )
      QLOC(2,2) =  CI*( BMAT - MINV*AMAT )

      RETURN
      END
C     ******************************************************************
      SUBROUTINE CROSS_RR
     I          ( A, B,
     O            C )
      IMPLICIT NONE
      DOUBLE PRECISION A(3), B(3)
      COMPLEX*16       C(3)

      C(1) = DCMPLX(A(2)*B(3)-A(3)*B(2),0.0D0)
      C(2) = DCMPLX(A(3)*B(1)-A(1)*B(3),0.0D0)
      C(3) = DCMPLX(A(1)*B(2)-A(2)*B(1),0.0D0)

      RETURN
      END
C     ******************************************************************
      SUBROUTINE CROSS_RC
     I          ( A, B,
     O            C )
      IMPLICIT NONE
      DOUBLE PRECISION A(3)
      COMPLEX*16       B(3), C(3)

      C(1) = A(2)*B(3)-A(3)*B(2)
      C(2) = A(3)*B(1)-A(1)*B(3)
      C(3) = A(1)*B(2)-A(2)*B(1)

      RETURN
      END
C     ******************************************************************
      SUBROUTINE DOT_CC
     I          ( A, B,
     O            C )
      IMPLICIT NONE
      COMPLEX*16       A(3), B(3), C

      C = A(1)*B(1)+A(2)*B(2)+A(3)*B(3)

      RETURN
      END
C     ******************************************************************
      SUBROUTINE DOT_CR
     I          ( A, B,
     O            C )
      IMPLICIT NONE
      COMPLEX*16       A(3), C
      DOUBLE PRECISION B(3)

      C = A(1)*B(1)+A(2)*B(2)+A(3)*B(3)

      RETURN
      END
C     ******************************************************************
      SUBROUTINE MATRIX_ONE_NORM_Z
     I          ( N, A,
     O            ANORM )
C     ------------------------------------------------------------------
C     Compute the one-norm of a complex square matrix.
C     ------------------------------------------------------------------
      IMPLICIT NONE

      INTEGER          N, I, J
      DOUBLE PRECISION ANORM, SUM
      COMPLEX*16       A(N,N)

      ANORM = 0.0D0
      DO J = 1,N
         SUM = 0.0D0
         DO I = 1,N
            SUM = SUM+CDABS(A(I,J))
         END DO
         IF (SUM .GT. ANORM) ANORM = SUM
      END DO

      RETURN
      END
