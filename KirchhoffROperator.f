C       ***********************************************************************
        SUBROUTINE KIRCHHOFF_REFLECTION_OPERATOR
     I           ( NXY, X, Y, H, NX, NY, NZ,
     I             WAVELENGTH, MREL,
     I             THETA_INC, PHI_INC,
     I             NSCAT, THETA_SCAT, PHI_SCAT,
     O             R21, INFO )
C       -----------------------------------------------------------------------
C       Compute the Kirchhoff-approximated reflection operator R21 for
C       one incident direction and NSCAT arbitrary reflected directions.
C
C       INFO:
C          INFO = 0 : successful completion
C          INFO = 1 : invalid dimensions or wavelength
C          INFO = 2 : invalid Cartesian grid spacing
C          INFO = 3 : invalid reflected direction
C          INFO = 5 : invalid surface normal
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
        COMPLEX*16       R21(2,2,NSCAT)

C       --- local variables ---
        INTEGER          U, V, IS, MU
        INTEGER          UMIN, UMAX, VMIN, VMAX
        DOUBLE PRECISION PI, TOL
        DOUBLE PRECISION DX, DY, DAREA, K1, K1Z
        DOUBLE PRECISION SHAT(3), EPHI_S(3), ETHETA_S(3)
        DOUBLE PRECISION KHAT_R(3), EPHI_R(3), ETHETA_R(3)
        DOUBLE PRECISION NVEC(3), QHAT(3), PHAT(3), NXQ(3)
        DOUBLE PRECISION ETA_S(3)
        DOUBLE PRECISION SNORM, QNORM, NDOTS, COS_LOCAL, JAC
        DOUBLE PRECISION PHASE_ARG
        DOUBLE PRECISION ETA_DOT_P, ETA_DOT_Q
        DOUBLE PRECISION TR_DOT_Q, TR_DOT_NXQ
        DOUBLE PRECISION PR_DOT_Q, PR_DOT_NXQ
        COMPLEX*16       ROOT_FRESNEL, RPERP, RPAR
        COMPLEX*16       FPHI, FTHETA, PHASE_FACTOR
        COMPLEX*16       INTEGRAL(2,2)
        COMPLEX*16       CI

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
C
        DO IS = 1, NSCAT
            R21(1,1,IS) = DCMPLX(0.0D0,0.0D0)
            R21(1,2,IS) = DCMPLX(0.0D0,0.0D0)
            R21(2,1,IS) = DCMPLX(0.0D0,0.0D0)
            R21(2,2,IS) = DCMPLX(0.0D0,0.0D0)
            CALL DIRECTION_POLARIZATION_BASIS
     I          ( THETA_SCAT(IS), PHI_SCAT(IS),
     O            KHAT_R, EPHI_R, ETHETA_R )

            K1Z = -K1*KHAT_R(3)
            IF (K1Z .LE. TOL) THEN
                INFO = 3
                RETURN
            ENDIF
C
            INTEGRAL(1,1) = DCMPLX(0.0D0,0.0D0)
            INTEGRAL(1,2) = DCMPLX(0.0D0,0.0D0)
            INTEGRAL(2,1) = DCMPLX(0.0D0,0.0D0)
            INTEGRAL(2,2) = DCMPLX(0.0D0,0.0D0)
            DO V = VMIN, VMAX
                DO U = UMIN, UMAX
                    NVEC(1) = NX(U,V)
                    NVEC(2) = NY(U,V)
                    NVEC(3) = NZ(U,V)
                    SNORM = DSQRT(NVEC(1)**2+NVEC(2)**2+NVEC(3)**2)
                    IF (SNORM .LE. TOL) THEN
                        INFO = 5
                        RETURN
                    ENDIF
C
                    NVEC(1) = NVEC(1)/SNORM
                    NVEC(2) = NVEC(2)/SNORM
                    NVEC(3) = NVEC(3)/SNORM
                    IF (DABS(NVEC(3)) .LE. TOL) THEN
                        INFO = 5
                        RETURN
                    ENDIF
                    NDOTS = NVEC(1)*SHAT(1)+
     &                      NVEC(2)*SHAT(2)+
     &                      NVEC(3)*SHAT(3)
                    COS_LOCAL = -NDOTS
C
C                   --- local shadowing condition ---
                    IF (COS_LOCAL .LE. TOL) CYCLE

                    CALL CROSS_PRODUCT_3D
     I                  ( SHAT, NVEC,
     O                    QHAT )
                    QNORM = DSQRT(QHAT(1)**2+QHAT(2)**2+QHAT(3)**2)
                    IF (QNORM .LE. TOL) THEN
C                       At local normal incidence any transverse unit
C                       vector gives the same complete Fresnel dyadic.
                        QHAT = EPHI_S
                        QNORM = 1.0D0
                    ENDIF
                    QHAT(1) = QHAT(1)/QNORM
                    QHAT(2) = QHAT(2)/QNORM
                    QHAT(3) = QHAT(3)/QNORM
                    CALL CROSS_PRODUCT_3D
     I                  ( QHAT, SHAT,
     O                    PHAT )
                    CALL CROSS_PRODUCT_3D
     I                  ( NVEC, QHAT,
     O                    NXQ )
                    ROOT_FRESNEL = CDSQRT(MREL*MREL-DCMPLX(1.0D0,0.0D0)
     &                           + DCMPLX(COS_LOCAL*COS_LOCAL,0.0D0))
                    RPERP = (DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &                    / (DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
                    RPAR = (MREL*MREL*DCMPLX(COS_LOCAL,0.0D0)
     &                      -ROOT_FRESNEL)
     &                    /( MREL*MREL*DCMPLX(COS_LOCAL,0.0D0)
     &                     + ROOT_FRESNEL )
                    JAC = 1.0D0/DABS(NVEC(3))
                    TR_DOT_Q = ETHETA_R(1)*QHAT(1)+ ETHETA_R(2)*QHAT(2)
     &                       + ETHETA_R(3)*QHAT(3)
                    TR_DOT_NXQ = ETHETA_R(1)*NXQ(1)+ETHETA_R(2)*NXQ(2)
     &                         + ETHETA_R(3)*NXQ(3)
                    PR_DOT_Q = EPHI_R(1)*QHAT(1)+ EPHI_R(2)*QHAT(2)
     &                       + EPHI_R(3)*QHAT(3)
                    PR_DOT_NXQ = EPHI_R(1)*NXQ(1)+ EPHI_R(2)*NXQ(2)
     &                         + EPHI_R(3)*NXQ(3)
                    PHASE_ARG = K1*( (SHAT(1)-KHAT_R(1))*X(U)
     &                              +(SHAT(2)-KHAT_R(2))*Y(V)
     &                              +(SHAT(3)-KHAT_R(3))*H(U,V) )
                    PHASE_FACTOR = CDEXP(CI*PHASE_ARG)
                    DO MU = 1, 2
                        IF (MU .EQ. 1) THEN
                            ETA_S(1) = EPHI_S(1)
                            ETA_S(2) = EPHI_S(2)
                            ETA_S(3) = EPHI_S(3)
                        ELSE
                            ETA_S(1) = ETHETA_S(1)
                            ETA_S(2) = ETHETA_S(2)
                            ETA_S(3) = ETHETA_S(3)
                        ENDIF
                        ETA_DOT_P = ETA_S(1)*PHAT(1)+ ETA_S(2)*PHAT(2)
     &                            + ETA_S(3)*PHAT(3)
                        ETA_DOT_Q = ETA_S(1)*QHAT(1)+ ETA_S(2)*QHAT(2)
     &                            + ETA_S(3)*QHAT(3)
                        FPHI = (DCMPLX(1.0D0,0.0D0)-RPAR)
     &                          *NDOTS*ETA_DOT_P*TR_DOT_Q
     &                        +(DCMPLX(1.0D0,0.0D0)+RPERP)
     &                          *ETA_DOT_Q*TR_DOT_NXQ
     &                        -(DCMPLX(1.0D0,0.0D0)-RPERP)
     &                          *NDOTS*ETA_DOT_Q*PR_DOT_Q
     &                        +(DCMPLX(1.0D0,0.0D0)+RPAR)
     &                          *ETA_DOT_P*PR_DOT_NXQ
                        FTHETA = -(DCMPLX(1.0D0,0.0D0)-RPERP)
     &                             *NDOTS*ETA_DOT_Q*TR_DOT_Q
     &                           +(DCMPLX(1.0D0,0.0D0)+RPAR)
     &                             *ETA_DOT_P*TR_DOT_NXQ
     &                           -(DCMPLX(1.0D0,0.0D0)-RPAR)
     &                             *NDOTS*ETA_DOT_P*PR_DOT_Q
     &                           -(DCMPLX(1.0D0,0.0D0)+RPERP)
     &                             *ETA_DOT_Q*PR_DOT_NXQ
                        INTEGRAL(1,MU) = INTEGRAL(1,MU)
     &                                 + JAC*FPHI*PHASE_FACTOR*DAREA
                        INTEGRAL(2,MU) = INTEGRAL(2,MU)
     &                                 + JAC*FTHETA*PHASE_FACTOR*DAREA
                    END DO
                END DO
            END DO
            DO MU = 1, 2
                R21(1,MU,IS) = -K1*INTEGRAL(1,MU)/(8.0D0*PI*PI*K1Z)
                R21(2,MU,IS) = -K1*INTEGRAL(2,MU)/(8.0D0*PI*PI*K1Z)
            END DO
        END DO
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE KIRCHHOFF_REFLECTION_OPERATOR1
     I           ( NXY, X, Y, H, NX, NY, NZ,
     I             WAVELENGTH, MREL,
     I             THETA_INC, PHI_INC,
     I             NSCAT, THETA_SCAT, PHI_SCAT,
     O             R21, INFO )
C       -----------------------------------------------------------------------
C       Compute the Kirchhoff-approximated reflection operator R21 for
C       one incident direction and NSCAT arbitrary reflected directions.
C
C       INFO:
C          INFO = 0 : successful completion
C          INFO = 1 : invalid dimensions or wavelength
C          INFO = 2 : invalid Cartesian grid spacing
C          INFO = 3 : invalid reflected direction
C          INFO = 5 : invalid surface normal
C       -----------------------------------------------------------------------
        IMPLICIT NONE
C
C       --- arguments ---
        INTEGER          NXY, NSCAT, INFO
C
        DOUBLE PRECISION X(-NXY/2:NXY/2-1)
        DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
C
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
C
        DOUBLE PRECISION THETA_INC, PHI_INC
        DOUBLE PRECISION THETA_SCAT(NSCAT), PHI_SCAT(NSCAT)
C
        COMPLEX*16       R21(2,2,NSCAT)
C
C       --- local integer variables ---
        INTEGER          U, V, IS
        INTEGER          UMIN, UMAX, VMIN, VMAX
C
C       --- constants and grid variables ---
        DOUBLE PRECISION PI, TOL
        DOUBLE PRECISION DX, DY, DAREA, K1
C
C       --- incident direction and basis ---
        DOUBLE PRECISION SHAT(3)
        DOUBLE PRECISION EPHI_S(3), ETHETA_S(3)
C
C       --- reflected directions and bases ---
        DOUBLE PRECISION KHAT_R(3,NSCAT)
        DOUBLE PRECISION EPHI_R(3,NSCAT)
        DOUBLE PRECISION ETHETA_R(3,NSCAT)
C
        DOUBLE PRECISION K1Z(NSCAT)
        DOUBLE PRECISION TX(NSCAT), TY(NSCAT), TZ(NSCAT)
C
C       --- local surface geometry ---
        DOUBLE PRECISION N1, N2, N3
        DOUBLE PRECISION SNORM, NDOTS, COS_LOCAL
        DOUBLE PRECISION Q1, Q2, Q3
        DOUBLE PRECISION QNORM, QINV
        DOUBLE PRECISION P1, P2, P3
        DOUBLE PRECISION XQ1, XQ2, XQ3
        DOUBLE PRECISION JAC
C
C       --- incident polarization projections ---
        DOUBLE PRECISION EPP, EPQ
        DOUBLE PRECISION ETP, ETQ
C
C       --- reflected polarization projections ---
        DOUBLE PRECISION TRQ, TRXQ
        DOUBLE PRECISION PRQ, PRXQ
C
C       --- phase ---
        DOUBLE PRECISION PHASE_ARG
        DOUBLE PRECISION WEIGHTR
C
C       --- Fresnel quantities ---
        COMPLEX*16       MREL2
        COMPLEX*16       ROOT_FRESNEL
        COMPLEX*16       RPERP, RPAR
        COMPLEX*16       C1, C2, C3, C4
C
C       --- diffraction-integral quantities ---
        COMPLEX*16       PHASE_FACTOR
        COMPLEX*16       WEIGHT
        COMPLEX*16       FPHI, FTHETA
C
        COMPLEX*16       INT11(NSCAT), INT12(NSCAT)
        COMPLEX*16       INT21(NSCAT), INT22(NSCAT)
C
        COMPLEX*16       CONE
C
        PARAMETER ( PI =
     &  3.1415926535897932384626433832795D0 )
        PARAMETER ( TOL = 1.0D-12 )
        PARAMETER ( CONE = (1.0D0,0.0D0) )
C       -----------------------------------------------------------------------
C                              Input checks.
C       -----------------------------------------------------------------------
        INFO = 0
        IF (NXY .LT. 2 .OR. NSCAT .LT. 1 .OR.
     &      WAVELENGTH .LE. 0.0D0 .OR.
     &      MOD(NXY,2) .NE. 0) THEN
          INFO = 1
          RETURN
        ENDIF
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
        MREL2 = MREL*MREL
C       -----------------------------------------------------------------------
C                        Incident direction and basis.
C       -----------------------------------------------------------------------
        CALL DIRECTION_POLARIZATION_BASIS
     I     ( THETA_INC, PHI_INC,
     O       SHAT, EPHI_S, ETHETA_S )
C       -----------------------------------------------------------------------
C       Precompute all quantities depending only on scattering direction.
C       -----------------------------------------------------------------------
        DO IS = 1, NSCAT
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETA_SCAT(IS), PHI_SCAT(IS),
     O         KHAT_R(1,IS), EPHI_R(1,IS),
     O         ETHETA_R(1,IS) )
          K1Z(IS) = -K1*KHAT_R(3,IS)
          IF (K1Z(IS) .LE. TOL) THEN
            INFO = 3
            RETURN
          ENDIF
C
          TX(IS) = K1*(SHAT(1)-KHAT_R(1,IS))
          TY(IS) = K1*(SHAT(2)-KHAT_R(2,IS))
          TZ(IS) = K1*(SHAT(3)-KHAT_R(3,IS))
C
          INT11(IS) = DCMPLX(0.0D0,0.0D0)
          INT12(IS) = DCMPLX(0.0D0,0.0D0)
          INT21(IS) = DCMPLX(0.0D0,0.0D0)
          INT22(IS) = DCMPLX(0.0D0,0.0D0)
        ENDDO
C       -----------------------------------------------------------------------
C                        Loop over surface points.
C       -----------------------------------------------------------------------
        DO V = VMIN, VMAX
          DO U = UMIN, UMAX
C           -------------------------------------------------------------
C                          Local surface normal.
C           -------------------------------------------------------------
            N1 = NX(U,V)
            N2 = NY(U,V)
            N3 = NZ(U,V)
            SNORM = DSQRT(N1*N1+N2*N2+N3*N3)
            IF (SNORM .LE. TOL) THEN
              INFO = 5
              RETURN
            ENDIF
            N1 = N1/SNORM
            N2 = N2/SNORM
            N3 = N3/SNORM
            IF (DABS(N3) .LE. TOL) THEN
              INFO = 5
              RETURN
            ENDIF
            NDOTS = N1*SHAT(1)+N2*SHAT(2)+N3*SHAT(3)
            COS_LOCAL = -NDOTS
C
C           --- local shadowing condition ---
            IF (COS_LOCAL .LE. TOL) CYCLE
C           -------------------------------------------------------------
C                       Local polarization basis Q.
C           -------------------------------------------------------------
            Q1 = SHAT(2)*N3-SHAT(3)*N2
            Q2 = SHAT(3)*N1-SHAT(1)*N3
            Q3 = SHAT(1)*N2-SHAT(2)*N1
            QNORM = DSQRT(Q1*Q1+Q2*Q2+Q3*Q3)
            IF (QNORM .LE. TOL) THEN
              Q1 = EPHI_S(1)
              Q2 = EPHI_S(2)
              Q3 = EPHI_S(3)
              QNORM = 1.0D0
            ENDIF
            QINV = 1.0D0/QNORM
            Q1 = Q1*QINV
            Q2 = Q2*QINV
            Q3 = Q3*QINV
C
            P1 = Q2*SHAT(3)-Q3*SHAT(2)
            P2 = Q3*SHAT(1)-Q1*SHAT(3)
            P3 = Q1*SHAT(2)-Q2*SHAT(1)
C
            XQ1 = N2*Q3-N3*Q2
            XQ2 = N3*Q1-N1*Q3
            XQ3 = N1*Q2-N2*Q1
C           -------------------------------------------------------------
C                          Fresnel coefficients.
C           -------------------------------------------------------------
            ROOT_FRESNEL = CDSQRT(MREL2-CONE
     &                    +DCMPLX(COS_LOCAL*COS_LOCAL,0.0D0))
            RPERP = (DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &            / (DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
            RPAR = (MREL2*DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &           / (MREL2*DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
            JAC = 1.0D0/DABS(N3)
C           -------------------------------------------------------------
C                   Incident polarization projections.
C           -------------------------------------------------------------
            EPP = EPHI_S(1)*P1+EPHI_S(2)*P2+EPHI_S(3)*P3
            EPQ = EPHI_S(1)*Q1+EPHI_S(2)*Q2+EPHI_S(3)*Q3
C
            ETP = ETHETA_S(1)*P1+ETHETA_S(2)*P2+ETHETA_S(3)*P3
            ETQ = ETHETA_S(1)*Q1+ETHETA_S(2)*Q2+ETHETA_S(3)*Q3
C           -------------------------------------------------------------
C              Local coefficients common to all scattering directions.
C           -------------------------------------------------------------
            C1 = (CONE-RPAR)*NDOTS
            C2 =  CONE+RPERP
            C3 = (CONE-RPERP)*NDOTS
            C4 =  CONE+RPAR
C
            WEIGHTR = JAC*DAREA
C           --------------------------------------------------------------
C                     Loop over scattering directions.
C           --------------------------------------------------------------
            DO IS = 1, NSCAT
              TRQ = ETHETA_R(1,IS)*Q1+ETHETA_R(2,IS)*Q2
     &            + ETHETA_R(3,IS)*Q3
              TRXQ = ETHETA_R(1,IS)*XQ1+ETHETA_R(2,IS)*XQ2
     &             + ETHETA_R(3,IS)*XQ3
C
              PRQ  = EPHI_R(1,IS)*Q1+EPHI_R(2,IS)*Q2+EPHI_R(3,IS)*Q3
              PRXQ = EPHI_R(1,IS)*XQ1+EPHI_R(2,IS)*XQ2+EPHI_R(3,IS)*XQ3
C             -----------------------------------------------------------
C                                Phase.
C             -----------------------------------------------------------
              PHASE_ARG = TX(IS)*X(U)+TY(IS)*Y(V)+TZ(IS)*H(U,V)
              PHASE_FACTOR = DCMPLX(DCOS(PHASE_ARG),DSIN(PHASE_ARG))
              WEIGHT = WEIGHTR*PHASE_FACTOR
C             -----------------------------------------------------------
C                        Incident phi polarization.
C             -----------------------------------------------------------
              FPHI = C1*EPP*TRQ+C2*EPQ*TRXQ-C3*EPQ*PRQ+C4*EPP*PRXQ
              FTHETA =-C3*EPQ*TRQ+C4*EPP*TRXQ-C1*EPP*PRQ-C2*EPQ*PRXQ
C
              INT11(IS) = INT11(IS)+FPHI*WEIGHT
              INT21(IS) = INT21(IS)+FTHETA*WEIGHT
C             -----------------------------------------------------------
C                       Incident theta polarization.
C             -----------------------------------------------------------
              FPHI = C1*ETP*TRQ+C2*ETQ*TRXQ-C3*ETQ*PRQ+C4*ETP*PRXQ
              FTHETA =-C3*ETQ*TRQ+C4*ETP*TRXQ-C1*ETP*PRQ-C2*ETQ*PRXQ
C
              INT12(IS) = INT12(IS)+FPHI*WEIGHT
              INT22(IS) = INT22(IS)+FTHETA*WEIGHT
            ENDDO
          ENDDO
        ENDDO
C       -----------------------------------------------------------------------
C                         Reflection operator.
C       -----------------------------------------------------------------------
        DO IS = 1, NSCAT
          R21(1,1,IS) =-K1*INT11(IS)/(8.0D0*PI*PI*K1Z(IS))
          R21(1,2,IS) =-K1*INT12(IS)/(8.0D0*PI*PI*K1Z(IS))
          R21(2,1,IS) =-K1*INT21(IS)/(8.0D0*PI*PI*K1Z(IS))
          R21(2,2,IS) =-K1*INT22(IS)/(8.0D0*PI*PI*K1Z(IS))
        ENDDO
C
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE DIRECTION_POLARIZATION_BASIS
     I           ( THETA, PHI,
     O             KHAT, EPHI, ETHETA )
C       -----------------------------------------------------------------------
C       Construct the propagation direction and spherical polarization basis:
C       -----------------------------------------------------------------------
        IMPLICIT NONE

        DOUBLE PRECISION THETA, PHI
        DOUBLE PRECISION KHAT(3), EPHI(3), ETHETA(3)
        DOUBLE PRECISION ST, CT, SP, CP
C
        ST = DSIN(THETA)
        CT = DCOS(THETA)
        SP = DSIN(PHI)
        CP = DCOS(PHI)
C
        KHAT(1) = ST*CP
        KHAT(2) = ST*SP
        KHAT(3) = CT
C
        EPHI(1) = -SP
        EPHI(2) =  CP
        EPHI(3) =  0.0D0
C
        ETHETA(1) =  CT*CP
        ETHETA(2) =  CT*SP
        ETHETA(3) = -ST
C
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE CROSS_PRODUCT_3D
     I           ( A, B,
     O             C )
C       -----------------------------------------------------------------------
C       Compute C = A x B.
C       -----------------------------------------------------------------------
        IMPLICIT NONE

        DOUBLE PRECISION A(3), B(3), C(3)

        C(1) = A(2)*B(3)-A(3)*B(2)
        C(2) = A(3)*B(1)-A(1)*B(3)
        C(3) = A(1)*B(2)-A(2)*B(1)

        RETURN
        END
