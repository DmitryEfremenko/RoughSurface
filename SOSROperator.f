C       ***********************************************************************
        SUBROUTINE SECOND_ORDER_SLOPE_REFLECTION_OPERATOR
     I           ( NXY, X, Y, H, NX, NY, NZ,
     I             WAVELENGTH, MREL,
     I             THETA_INC, PHI_INC,
     I             NSCAT, THETA_SCAT, PHI_SCAT,
     O             R21_SOSA2, INFO )
C       -----------------------------------------------------------------------
C       Compute the second-order local-slope expansion of the Kirchhoff
C       reflection operator for one incident direction and NSCAT reflected
C       directions.
C
C       INFO:
C          INFO = 0 : successful completion
C          INFO = 1 : invalid dimensions or wavelength
C          INFO = 2 : invalid Cartesian grid spacing
C          INFO = 3 : invalid reflected direction
C          INFO = 4 : analytical derivative computation failed
C          INFO = 5 : invalid supplied surface normal
C          INFO = 6 : invalid mean-plane incidence direction
C       -----------------------------------------------------------------------
        IMPLICIT NONE

C       --- module arguments ---
        INTEGER          NXY, NSCAT, INFO
        DOUBLE PRECISION X(-NXY/2:NXY/2-1)
        DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
        DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                     -NXY/2:NXY/2-1)
        DOUBLE PRECISION NX(-NXY/2:NXY/2-1,
     &                      -NXY/2:NXY/2-1)
        DOUBLE PRECISION NY(-NXY/2:NXY/2-1,
     &                      -NXY/2:NXY/2-1)
        DOUBLE PRECISION NZ(-NXY/2:NXY/2-1,
     &                      -NXY/2:NXY/2-1)
        DOUBLE PRECISION WAVELENGTH
        COMPLEX*16       MREL
        DOUBLE PRECISION THETA_INC, PHI_INC
        DOUBLE PRECISION THETA_SCAT(NSCAT), PHI_SCAT(NSCAT)
        COMPLEX*16       R21_SOSA2(2,2,NSCAT)

C       --- local variables ---
        INTEGER          U, V, IS, I, J
        INTEGER          UMIN, UMAX, VMIN, VMAX
        INTEGER          IERR
        DOUBLE PRECISION PI, TOL
        DOUBLE PRECISION DX, DY, DAREA, K1, K1Z
        DOUBLE PRECISION SHAT(3), EPHI_S(3), ETHETA_S(3)
        DOUBLE PRECISION KHAT_R(3), EPHI_R(3), ETHETA_R(3)
        DOUBLE PRECISION ALPHA, BETA, NZLOC
        DOUBLE PRECISION PHASE_ARG
        COMPLEX*16       CI, PHASE_FACTOR
        COMPLEX*16       F00(2,2), F10(2,2), F01(2,2)
        COMPLEX*16       F20(2,2), F11(2,2), F02(2,2)
        COMPLEX*16       G00(2,2), G10(2,2), G01(2,2)
        COMPLEX*16       G20(2,2), G11(2,2), G02(2,2)
        COMPLEX*16       GPOLY(2,2), INTEGRAL(2,2)

        PARAMETER       ( PI  = 3.1415926535897932384626433832795D0 )
        PARAMETER       ( TOL = 1.0D-12 )
        PARAMETER       ( CI  = (0.0D0,1.0D0) )
C
        INFO = 0
        IF (NXY .LT. 2 .OR. NSCAT .LT. 1 .OR.
     &      WAVELENGTH .LE. 0.0D0) THEN
            INFO = 1
            RETURN
        ENDIF
C
        UMIN = -NXY/2
        UMAX =  NXY/2-1
        VMIN = -NXY/2
        VMAX =  NXY/2-1
C
        DX = X(UMIN+1)-X(UMIN)
        DY = Y(VMIN+1)-Y(VMIN)
        IF (DABS(DX) .LE. TOL .OR. DABS(DY) .LE. TOL) THEN
            INFO = 2
            RETURN
        ENDIF
C
        DAREA = DABS(DX*DY)
        K1    = 2.0D0*PI/WAVELENGTH
C
        CALL DIRECTION_POLARIZATION_BASIS
     I      ( THETA_INC, PHI_INC,
     O        SHAT, EPHI_S, ETHETA_S )
        IF (SHAT(3) .LE. TOL) THEN
            INFO = 6
            RETURN
        ENDIF
C
        DO IS = 1, NSCAT
            DO J = 1, 2
                DO I = 1, 2
                    R21_SOSA2(I,J,IS) = DCMPLX(0.0D0,0.0D0)
                    INTEGRAL(I,J)      = DCMPLX(0.0D0,0.0D0)
                END DO
            END DO
            CALL DIRECTION_POLARIZATION_BASIS
     I          ( THETA_SCAT(IS), PHI_SCAT(IS),
     O            KHAT_R, EPHI_R, ETHETA_R )
            K1Z = -K1*KHAT_R(3)
            IF (K1Z .LE. TOL) THEN
                INFO = 3
                RETURN
            ENDIF
C           ---------------------------------------------------------------
C           Compute analytically the derivatives of F_R at alpha=beta=0.
C           ---------------------------------------------------------------
            CALL SOLS_FMN_IN_BASIS
     I          ( SHAT, EPHI_S, ETHETA_S, EPHI_R, ETHETA_R, MREL,
     O            F00, F10, F01, F20, F11, F02, IERR )
            IF (IERR .NE. 0) THEN
                INFO = 4
                RETURN
            ENDIF
C           ---------------------------------------------------------------
C           Include the derivatives of the surface Jacobian
C           ---------------------------------------------------------------
            DO J = 1, 2
                DO I = 1, 2
                    G00(I,J) = F00(I,J)
                    G10(I,J) = F10(I,J)
                    G01(I,J) = F01(I,J)
                    G20(I,J) = F20(I,J) + F00(I,J)
                    G11(I,J) = F11(I,J)
                    G02(I,J) = F02(I,J) + F00(I,J)
                END DO
            END DO
C           ---------------------------------------------------------------
C           Surface integration.
C           ---------------------------------------------------------------
            DO V = VMIN, VMAX
                DO U = UMIN, UMAX
                    NZLOC = NZ(U,V)
                    IF (DABS(NZLOC) .LE. TOL) THEN
                        INFO = 5
                        RETURN
                    ENDIF
                    ALPHA = -NX(U,V)/NZLOC
                    BETA  = -NY(U,V)/NZLOC
                    PHASE_ARG = K1*( (SHAT(1)-KHAT_R(1))*X(U)
     &                              +(SHAT(2)-KHAT_R(2))*Y(V)
     &                              +(SHAT(3)-KHAT_R(3))*H(U,V) )
                    PHASE_FACTOR = CDEXP(CI*PHASE_ARG)
                    DO J = 1, 2
                        DO I = 1, 2
                            GPOLY(I,J) = G00(I,J) + ALPHA*G10(I,J)
     &                                 + BETA*G01(I,J)
     &                                 + 0.5D0*ALPHA*ALPHA*G20(I,J)
     &                                 + ALPHA*BETA*G11(I,J)
     &                                 + 0.5D0*BETA*BETA*G02(I,J)
                            INTEGRAL(I,J) = INTEGRAL(I,J)
     &                      + GPOLY(I,J)*PHASE_FACTOR*DAREA
                        END DO
                    END DO
                END DO
            END DO
            DO J = 1, 2
                DO I = 1, 2
                    R21_SOSA2(I,J,IS) = -K1*INTEGRAL(I,J)
     &                                / (8.0D0*PI*PI*K1Z)
                END DO
            END DO
        END DO
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE SECOND_ORDER_SLOPE_REFLECTION_OPERATOR1
     I           ( NXY, X, Y, H, NX, NY, NZ,
     I             WAVELENGTH, MREL,
     I             THETA_INC, PHI_INC,
     I             NSCAT, THETA_SCAT, PHI_SCAT,
     O             R21_SOSA2, INFO )
C       -----------------------------------------------------------------------
C       Compute the second-order local-slope expansion of the Kirchhoff
C       reflection operator for one incident direction and NSCAT
C       reflected directions.
C       -----------------------------------------------------------------------
        IMPLICIT NONE
C
C       --- arguments ---
        INTEGER          NXY, NSCAT, INFO
        DOUBLE PRECISION X(-NXY/2:NXY/2-1)
        DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
        DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                     -NXY/2:NXY/2-1)
        DOUBLE PRECISION NX(-NXY/2:NXY/2-1,
     &                      -NXY/2:NXY/2-1)
        DOUBLE PRECISION NY(-NXY/2:NXY/2-1,
     &                      -NXY/2:NXY/2-1)
        DOUBLE PRECISION NZ(-NXY/2:NXY/2-1,
     &                      -NXY/2:NXY/2-1)
C
        DOUBLE PRECISION WAVELENGTH
        COMPLEX*16       MREL
        DOUBLE PRECISION THETA_INC, PHI_INC
        DOUBLE PRECISION THETA_SCAT(NSCAT), PHI_SCAT(NSCAT)
        COMPLEX*16       R21_SOSA2(2,2,NSCAT)
C
C       --- local variables ---
        INTEGER          U, V, IS, I, J
        INTEGER          UMIN, UMAX, VMIN, VMAX
        INTEGER          IERR
C
        DOUBLE PRECISION PI, TOL
        DOUBLE PRECISION DX, DY, DAREA, K1
C
        DOUBLE PRECISION SHAT(3), EPHI_S(3), ETHETA_S(3)
        DOUBLE PRECISION KHAT_R(3,NSCAT)
        DOUBLE PRECISION EPHI_R(3), ETHETA_R(3)
C
        DOUBLE PRECISION K1Z(NSCAT)
        DOUBLE PRECISION TX(NSCAT), TY(NSCAT), TZ(NSCAT)
C
        DOUBLE PRECISION ALPHA, BETA, NZLOC
        DOUBLE PRECISION ALPHA2, ALPHABETA, BETA2
        DOUBLE PRECISION PHASE_ARG
        DOUBLE PRECISION CPHASE, SPHASE
        DOUBLE PRECISION XU, YV, HV
C
        COMPLEX*16       F00(2,2), F10(2,2), F01(2,2)
        COMPLEX*16       F20(2,2), F11(2,2), F02(2,2)
C
        COMPLEX*16       G00(2,2,NSCAT)
        COMPLEX*16       G10(2,2,NSCAT)
        COMPLEX*16       G01(2,2,NSCAT)
        COMPLEX*16       G20(2,2,NSCAT)
        COMPLEX*16       G11(2,2,NSCAT)
        COMPLEX*16       G02(2,2,NSCAT)
C
        COMPLEX*16       Z00, Z10, Z01
        COMPLEX*16       Z20, Z11, Z02
        COMPLEX*16       INTEGRAL
C
C       --- real and imaginary parts of the six scalar moments ---
        DOUBLE PRECISION S00R(NSCAT), S00I(NSCAT)
        DOUBLE PRECISION S10R(NSCAT), S10I(NSCAT)
        DOUBLE PRECISION S01R(NSCAT), S01I(NSCAT)
        DOUBLE PRECISION S20R(NSCAT), S20I(NSCAT)
        DOUBLE PRECISION S11R(NSCAT), S11I(NSCAT)
        DOUBLE PRECISION S02R(NSCAT), S02I(NSCAT)
C
        PARAMETER ( PI =
     &  3.1415926535897932384626433832795D0 )
        PARAMETER ( TOL = 1.0D-12 )
C       -----------------------------------------------------------------------
C       Input checks.
C       -----------------------------------------------------------------------
        INFO = 0
C
        IF (NXY .LT. 2 .OR. NSCAT .LT. 1 .OR.
     &      WAVELENGTH .LE. 0.0D0 .OR.
     &      MOD(NXY,2) .NE. 0) THEN
          INFO = 1
          RETURN
        ENDIF
C
        UMIN = -NXY/2
        UMAX =  NXY/2-1
        VMIN = -NXY/2
        VMAX =  NXY/2-1
C
        DX = X(UMIN+1)-X(UMIN)
        DY = Y(VMIN+1)-Y(VMIN)
        IF (DABS(DX) .LE. TOL .OR.
     &      DABS(DY) .LE. TOL) THEN
          INFO = 2
          RETURN
        ENDIF
C
        DAREA = DABS(DX*DY)
        K1    = 2.0D0*PI/WAVELENGTH
C       -----------------------------------------------------------------------
C       Incident direction and polarization.
C       -----------------------------------------------------------------------
        CALL DIRECTION_POLARIZATION_BASIS
     I     ( THETA_INC, PHI_INC,
     O       SHAT, EPHI_S, ETHETA_S )
        IF (SHAT(3) .LE. TOL) THEN
          INFO = 6
          RETURN
        ENDIF
C       -----------------------------------------------------------------------
C       Precompute all quantities which depend only on the incident and
C       reflected directions and the refractive index.
C       -----------------------------------------------------------------------
        DO IS = 1, NSCAT
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETA_SCAT(IS), PHI_SCAT(IS),
     O         KHAT_R(1,IS), EPHI_R, ETHETA_R )
          K1Z(IS) = -K1*KHAT_R(3,IS)
          IF (K1Z(IS) .LE. TOL) THEN
            INFO = 3
            RETURN
          ENDIF
C
C         Phase coefficients:
C
          TX(IS) = K1*(SHAT(1)-KHAT_R(1,IS))
          TY(IS) = K1*(SHAT(2)-KHAT_R(2,IS))
          TZ(IS) = K1*(SHAT(3)-KHAT_R(3,IS))
C         ---------------------------------------------------------------
C         Derivatives of F_R at ALPHA=BETA=0.
C         ---------------------------------------------------------------
          CALL SOLS_FMN_IN_BASIS
     I       ( SHAT, EPHI_S, ETHETA_S, EPHI_R, ETHETA_R, MREL,
     O         F00, F10, F01, F20, F11, F02, IERR )
          IF (IERR .NE. 0) THEN
            INFO = 4
            RETURN
          ENDIF
C         ---------------------------------------------------------------
C         Include the surface-Jacobian derivatives.
C         ---------------------------------------------------------------
          DO J = 1, 2
            DO I = 1, 2
              G00(I,J,IS) = F00(I,J)
              G10(I,J,IS) = F10(I,J)
              G01(I,J,IS) = F01(I,J)
              G20(I,J,IS) = F20(I,J)+F00(I,J)
              G11(I,J,IS) = F11(I,J)
              G02(I,J,IS) = F02(I,J)+F00(I,J)
            ENDDO
          ENDDO
C
C         Initialize the six scalar surface integrals.
C
          S00R(IS) = 0.0D0
          S00I(IS) = 0.0D0
          S10R(IS) = 0.0D0
          S10I(IS) = 0.0D0
          S01R(IS) = 0.0D0
          S01I(IS) = 0.0D0
          S20R(IS) = 0.0D0
          S20I(IS) = 0.0D0
          S11R(IS) = 0.0D0
          S11I(IS) = 0.0D0
          S02R(IS) = 0.0D0
          S02I(IS) = 0.0D0
        ENDDO
C       -----------------------------------------------------------------------
C       Surface integration.
C       -----------------------------------------------------------------------
        DO V = VMIN, VMAX
          YV = Y(V)
          DO U = UMIN, UMAX
            NZLOC = NZ(U,V)
            IF (DABS(NZLOC) .LE. TOL) THEN
              INFO = 5
              RETURN
            ENDIF
            ALPHA = -NX(U,V)/NZLOC
            BETA  = -NY(U,V)/NZLOC
            ALPHA2    = ALPHA*ALPHA
            ALPHABETA = ALPHA*BETA
            BETA2     = BETA*BETA
            XU = X(U)
            HV = H(U,V)
C$OMP SIMD
            DO IS = 1, NSCAT
              PHASE_ARG = TX(IS)*XU+TY(IS)*YV+TZ(IS)*HV
C
              CPHASE = DCOS(PHASE_ARG)
              SPHASE = DSIN(PHASE_ARG)
C
              S00R(IS) = S00R(IS)+CPHASE
              S00I(IS) = S00I(IS)+SPHASE
C
              S10R(IS) = S10R(IS)+ALPHA*CPHASE
              S10I(IS) = S10I(IS)+ALPHA*SPHASE
C
              S01R(IS) = S01R(IS)+BETA*CPHASE
              S01I(IS) = S01I(IS)+BETA*SPHASE
C
              S20R(IS) = S20R(IS)+ALPHA2*CPHASE
              S20I(IS) = S20I(IS)+ALPHA2*SPHASE
C
              S11R(IS) = S11R(IS)+ALPHABETA*CPHASE
              S11I(IS) = S11I(IS)+ALPHABETA*SPHASE
C
              S02R(IS) = S02R(IS)+BETA2*CPHASE
              S02I(IS) = S02I(IS)+BETA2*SPHASE
            ENDDO
          ENDDO
        ENDDO
C       -----------------------------------------------------------------------
C       Combine the six scalar moments with the six coefficient matrices.
C       -----------------------------------------------------------------------
        DO IS = 1, NSCAT
          Z00 = DCMPLX(S00R(IS),S00I(IS))
          Z10 = DCMPLX(S10R(IS),S10I(IS))
          Z01 = DCMPLX(S01R(IS),S01I(IS))
          Z20 = DCMPLX(S20R(IS),S20I(IS))
          Z11 = DCMPLX(S11R(IS),S11I(IS))
          Z02 = DCMPLX(S02R(IS),S02I(IS))
          DO J = 1, 2
            DO I = 1, 2
              INTEGRAL = DAREA*( G00(I,J,IS)*Z00
     &                          +G10(I,J,IS)*Z10
     &                          +G01(I,J,IS)*Z01
     &                          +0.5D0*G20(I,J,IS)*Z20
     &                          +G11(I,J,IS)*Z11
     &                          +0.5D0*G02(I,J,IS)*Z02 )
              R21_SOSA2(I,J,IS) = -K1*INTEGRAL/(8.0D0*PI*PI*K1Z(IS))
            ENDDO
          ENDDO
        ENDDO
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE COMPUTE_FMN_ANALYTICAL
     I           ( SHAT, KHAT_R, MREF,
     O             F00, F10, F01, F20, F11, F02, INFO )
C       -----------------------------------------------------------------------
C       Compute analytically the six 2 x 2 coefficient matrices
C          F00, F10, F01, F20, F11, F02
C       in the second-order slope expansion of the Kirchhoff reflection
C       kernel about ALPHA = BETA = 0:
C       -----------------------------------------------------------------------
        IMPLICIT NONE
C
C       --- module arguments ---
        DOUBLE PRECISION SHAT(3), KHAT_R(3)
        COMPLEX*16       MREF
        COMPLEX*16       F00(2,2), F10(2,2), F01(2,2)
        COMPLEX*16       F20(2,2), F11(2,2), F02(2,2)
        INTEGER          INFO
C
        DOUBLE PRECISION S(3), KR(3), SNORM, KNORM
        DOUBLE PRECISION EPHIS(3), ETHETAS(3), EPHIR(3), ETHETAR(3)
C       The direction-only interface uses fixed transverse axes at a pole.
        SNORM = NORM2(SHAT)
        KNORM = NORM2(KHAT_R)
        IF (MIN(SNORM,KNORM) .LE. 1.0D-12) THEN
          INFO = 1
          F00 = 0
          F10 = 0
          F01 = 0
          F20 = 0
          F11 = 0
          F02 = 0
          RETURN
        ENDIF
        S = SHAT/SNORM
        KR = KHAT_R/KNORM
        CALL DIRECTION_POLARIZATION_BASIS_FMN(S,EPHIS,ETHETAS)
        CALL DIRECTION_POLARIZATION_BASIS_FMN(KR,EPHIR,ETHETAR)
        CALL SOLS_FMN_IN_BASIS
     I    ( S, EPHIS, ETHETAS, EPHIR, ETHETAR, MREF,
     O      F00, F10, F01, F20, F11, F02, INFO )
        END

        SUBROUTINE SOLS_FMN_IN_BASIS
     I    ( S, EPHIS, ETHETAS, EPHIR, ETHETAR, MREF,
     O      F00, F10, F01, F20, F11, F02, INFO )
C       Differentiate the complete Kirchhoff kernel in the requested
C       incident and scattered bases. Each jet holds the value, a, b,
C       aa, ab and bb derivatives at zero slope (no factorials).
        IMPLICIT NONE
        DOUBLE PRECISION S(3), EPHIS(3), ETHETAS(3), EPHIR(3),
     &                   ETHETAR(3), N(3,6), SXN(3,6), E(3), SXE(3)
        COMPLEX*16 MREF, M2, F00(2,2), F10(2,2), F01(2,2),
     &             F20(2,2), F11(2,2), F02(2,2)
        COMPLEX*16 C(6), D(6), ONE(6), DEN_S(6), DEN_P(6), TMP(6),
     &             RS(6), RP(6), C_RATIO(6), C_PLUS(6), C_MINUS(6),
     &             EN(6), EQ(6), FACTOR(6), ALONG_V(6), ALONG_W(6),
     &             PART_V(6), PART_W(6), V(6), W(6), F(2,2,6)
        INTEGER I, J, K, INFO

        N = 0.0D0
        N(3,1) = -1.0D0
        N(1,2) = 1.0D0
        N(2,3) = 1.0D0
        N(3,4) = 1.0D0
        N(3,6) = 1.0D0
        DO K=1,6
          C(K) = -DOT_PRODUCT(S,N(:,K))
          CALL CROSS_PRODUCT_3D_FMN(S,N(1,K),SXN(1,K))
        ENDDO
        ONE = 0
        ONE(1) = 1
        M2 = MREF*MREF
        CALL CJET_MUL_FMN(C,C,TMP)
        TMP(1) = TMP(1)+M2-1.0D0
        CALL CJET_SQRT_FMN(TMP,D,INFO)
        IF (INFO .NE. 0) GOTO 900
        DEN_S = C+D
        DEN_P = M2*C+D
        CALL CJET_DIV_FMN(C-D,DEN_S,RS,INFO)
        IF (INFO .NE. 0) GOTO 900
        CALL CJET_DIV_FMN(M2*C-D,DEN_P,RP,INFO)
        IF (INFO .NE. 0) GOTO 900
C       (rs+rp)/(1-c*c) = -2*(m*m-1)/[(c+d)*(m*m*c+d)].
C       The right hand side stays regular as c approaches one.
        CALL CJET_MUL_FMN(DEN_S,DEN_P,TMP)
        CALL CJET_DIV_FMN((-2.0D0*(M2-1.0D0))*C,TMP,C_RATIO,INFO)
        IF (INFO .NE. 0) GOTO 900
        CALL CJET_MUL_FMN(C,ONE+RS,C_PLUS)
        CALL CJET_MUL_FMN(C,ONE-RS,C_MINUS)
        F = 0
        DO J=1,2
          IF (J .EQ. 1) THEN
            E = EPHIS
          ELSE
            E = ETHETAS
          ENDIF
          CALL CROSS_PRODUCT_3D_FMN(S,E,SXE)
          DO K=1,6
            EN(K) = DOT_PRODUCT(E,N(:,K))
            EQ(K) = DOT_PRODUCT(E,SXN(:,K))
          ENDDO
          CALL CJET_MUL_FMN(C_RATIO,EN,FACTOR)
          CALL CJET_MUL_FMN(ONE+RS,EQ,ALONG_V)
          CALL CJET_MUL_FMN(ONE+RP,EN,ALONG_W)
C         Write the local traces using n+c*s and s x n. Neither
C         transverse vector requires normalization at normal incidence.
          DO I=1,3
            CALL CJET_MUL_FMN(FACTOR,DCMPLX(SXN(I,:),0.0D0),PART_V)
            TMP = N(I,:)+C*S(I)
            CALL CJET_MUL_FMN(FACTOR,TMP,PART_W)
            V = -C_PLUS*SXE(I)+PART_V+ALONG_V*S(I)
            W = C_MINUS*E(I)+PART_W+ALONG_W*S(I)
            F(1,J,:) = F(1,J,:)+ETHETAR(I)*V+EPHIR(I)*W
            F(2,J,:) = F(2,J,:)+ETHETAR(I)*W-EPHIR(I)*V
          ENDDO
        ENDDO
        F00 = F(:,:,1)
        F10 = F(:,:,2)
        F01 = F(:,:,3)
        F20 = F(:,:,4)
        F11 = F(:,:,5)
        F02 = F(:,:,6)
        RETURN
  900   INFO = 3
        F00 = 0
        F10 = 0
        F01 = 0
        F20 = 0
        F11 = 0
        F02 = 0
        END
C       ***********************************************************************
        SUBROUTINE DIRECTION_POLARIZATION_BASIS_FMN
     I           ( KHAT,
     O             EPHI, ETHETA )
        IMPLICIT NONE
        DOUBLE PRECISION KHAT(3), EPHI(3), ETHETA(3)
        DOUBLE PRECISION RHO, TINY
        PARAMETER       ( TINY = 1.0D-14 )
C
        RHO = DSQRT(KHAT(1)**2 + KHAT(2)**2)
        IF (RHO .GT. TINY) THEN
          EPHI(1) = -KHAT(2)/RHO
          EPHI(2) =  KHAT(1)/RHO
          EPHI(3) =  0.0D0
          ETHETA(1) = KHAT(3)*KHAT(1)/RHO
          ETHETA(2) = KHAT(3)*KHAT(2)/RHO
          ETHETA(3) = -RHO
        ELSE
          EPHI(1) = 0.0D0
          EPHI(2) = 1.0D0
          EPHI(3) = 0.0D0
          IF (KHAT(3) .GE. 0.0D0) THEN
            ETHETA(1) = 1.0D0
          ELSE
            ETHETA(1) = -1.0D0
          END IF
          ETHETA(2) = 0.0D0
          ETHETA(3) = 0.0D0
        END IF
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CROSS_PRODUCT_3D_FMN
     I           ( A, B,
     O             C )
        IMPLICIT NONE
        DOUBLE PRECISION A(3), B(3), C(3)
        C(1) = A(2)*B(3) - A(3)*B(2)
        C(2) = A(3)*B(1) - A(1)*B(3)
        C(3) = A(1)*B(2) - A(2)*B(1)
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CJET_ADD_FMN(A,B,C)
        IMPLICIT NONE
        COMPLEX*16 A(6), B(6), C(6)
        INTEGER K
        DO K = 1, 6
          C(K) = A(K) + B(K)
        END DO
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CJET_SUB_FMN(A,B,C)
        IMPLICIT NONE
        COMPLEX*16 A(6), B(6), C(6)
        INTEGER K
        DO K = 1, 6
          C(K) = A(K) - B(K)
        END DO
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CJET_SCALE_FMN(A,S,C)
        IMPLICIT NONE
        COMPLEX*16 A(6), S, C(6)
        INTEGER K
        DO K = 1, 6
          C(K) = S*A(K)
        END DO
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CJET_MUL_FMN(A,B,C)
        IMPLICIT NONE
        COMPLEX*16 A(6), B(6), C(6)
        C(1) = A(1)*B(1)
        C(2) = A(2)*B(1) + A(1)*B(2)
        C(3) = A(3)*B(1) + A(1)*B(3)
        C(4) = A(4)*B(1) + 2.0D0*A(2)*B(2) + A(1)*B(4)
        C(5) = A(5)*B(1) + A(2)*B(3) + A(3)*B(2)
     &       + A(1)*B(5)
        C(6) = A(6)*B(1) + 2.0D0*A(3)*B(3) + A(1)*B(6)
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CJET_INV_FMN(A,B,INFO)
        IMPLICIT NONE
        COMPLEX*16 A(6), B(6), A0I
        DOUBLE PRECISION TINY
        INTEGER INFO
        PARAMETER (TINY=1.0D-28)
        INFO = 0
        IF (CDABS(A(1)) .LE. TINY) THEN
          INFO = 1
          RETURN
        END IF
        A0I = 1.0D0/A(1)
        B(1) = A0I
        B(2) = -A(2)*A0I**2
        B(3) = -A(3)*A0I**2
        B(4) = 2.0D0*A(2)*A(2)*A0I**3 - A(4)*A0I**2
        B(5) = 2.0D0*A(2)*A(3)*A0I**3 - A(5)*A0I**2
        B(6) = 2.0D0*A(3)*A(3)*A0I**3 - A(6)*A0I**2
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CJET_DIV_FMN(A,B,C,INFO)
        IMPLICIT NONE
        COMPLEX*16 A(6), B(6), C(6), BI(6)
        INTEGER INFO
        CALL CJET_INV_FMN(B,BI,INFO)
        IF (INFO .NE. 0) RETURN
        CALL CJET_MUL_FMN(A,BI,C)
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CJET_SQRT_FMN(A,B,INFO)
        IMPLICIT NONE
        COMPLEX*16 A(6), B(6)
        DOUBLE PRECISION TINY
        INTEGER INFO
        PARAMETER (TINY=1.0D-28)
        INFO = 0
        B(1) = CDSQRT(A(1))
        IF (CDABS(B(1)) .LE. TINY) THEN
          INFO = 1
          RETURN
        END IF
        B(2) = A(2)/(2.0D0*B(1))
        B(3) = A(3)/(2.0D0*B(1))
        B(4) = (A(4)-2.0D0*B(2)*B(2))/(2.0D0*B(1))
        B(5) = (A(5)-2.0D0*B(2)*B(3))/(2.0D0*B(1))
        B(6) = (A(6)-2.0D0*B(3)*B(3))/(2.0D0*B(1))
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CJET_MUL3_FMN(A,B,C,D)
        IMPLICIT NONE
        COMPLEX*16 A(6), B(6), C(6), D(6), T(6)
        CALL CJET_MUL_FMN(A,B,T)
        CALL CJET_MUL_FMN(T,C,D)
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CJET_MUL4_FMN(A,B,C,D,E)
        IMPLICIT NONE
        COMPLEX*16 A(6), B(6), C(6), D(6), E(6), T1(6), T2(6)
        CALL CJET_MUL_FMN(A,B,T1)
        CALL CJET_MUL_FMN(C,D,T2)
        CALL CJET_MUL_FMN(T1,T2,E)
        RETURN
        END
