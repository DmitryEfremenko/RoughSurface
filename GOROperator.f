C       ***********************************************************************
        SUBROUTINE GEOMETRICAL_OPTICS_REFLECTION_OPERATOR
     I           ( NXY, X, Y, H,
     I             WAVELENGTH, MREL,
     I             THETA_INC, PHI_INC,
     I             NSCAT, THETA_SCAT, PHI_SCAT,
     O             R21, INFO )
C       -----------------------------------------------------------------------
C       Compute the geometrical-optics approximation to the reflection
C       operator R21 for one incident direction and NSCAT arbitrary
C       reflected directions.
C
C       INFO:
C          INFO = 0 : successful completion
C          INFO = 1 : invalid dimensions or wavelength
C          INFO = 2 : invalid Cartesian grid spacing
C          INFO = 3 : invalid reflected direction
C          INFO = 4 : singular stationary-phase geometry
C          INFO = 5 : absorbing lower medium
C          INFO = 6 : invalid stationary normal or local incidence
C       -----------------------------------------------------------------------
        IMPLICIT NONE
C
C       --- module arguments ---
        INTEGER          NXY, NSCAT, INFO
        DOUBLE PRECISION X(-NXY/2:NXY/2-1)
        DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
        DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                     -NXY/2:NXY/2-1)
        DOUBLE PRECISION WAVELENGTH
        COMPLEX*16       MREL
        DOUBLE PRECISION THETA_INC, PHI_INC
        DOUBLE PRECISION THETA_SCAT(NSCAT), PHI_SCAT(NSCAT)
        COMPLEX*16       R21(2,2,NSCAT)
C
C       --- local variables ---
        INTEGER          U, V, IS
        INTEGER          UMIN, UMAX, VMIN, VMAX
        DOUBLE PRECISION PI, TOL
        DOUBLE PRECISION DX, DY, DAREA, K1, K1Z
        DOUBLE PRECISION SHAT(3), EPHI_S(3), ETHETA_S(3)
        DOUBLE PRECISION KHAT_R(3), EPHI_R(3), ETHETA_R(3)
        DOUBLE PRECISION DVEC(3), N0(3)
        DOUBLE PRECISION DNORM, DZ, COS_LOCAL
        DOUBLE PRECISION CR, PHASE_ARG
        COMPLEX*16       ROOT_FRESNEL, RPERP, RPAR
        COMPLEX*16       RBAR(2,2)
        COMPLEX*16       IH, PHASE_FACTOR, FACTOR
        COMPLEX*16       CI
C
        PARAMETER       ( PI  = 3.1415926535897932384626433832795D0 )
        PARAMETER       ( TOL = 1.0D-12 )
        PARAMETER       ( CI  = (0.0D0,1.0D0) )
C
        INFO = 0
C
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
C
        IF (DABS(DX) .LE. TOL .OR. DABS(DY) .LE. TOL) THEN
            INFO = 2
            RETURN
        ENDIF
C
        DAREA = DABS(DX*DY)
        K1    = 2.0D0*PI/WAVELENGTH
C
        CALL DIRECTION_POLARIZATION_BASIS
     I     ( THETA_INC, PHI_INC,
     O       SHAT, EPHI_S, ETHETA_S )
C
        DO IS = 1,NSCAT
            R21(1,1,IS) = DCMPLX(0.0D0,0.0D0)
            R21(1,2,IS) = DCMPLX(0.0D0,0.0D0)
            R21(2,1,IS) = DCMPLX(0.0D0,0.0D0)
            R21(2,2,IS) = DCMPLX(0.0D0,0.0D0)
            CALL DIRECTION_POLARIZATION_BASIS
     I         ( THETA_SCAT(IS), PHI_SCAT(IS),
     O           KHAT_R, EPHI_R, ETHETA_R )
            K1Z = -K1*KHAT_R(3)
            IF (K1Z .LE. TOL) THEN
                INFO = 3
                RETURN
            ENDIF
            DVEC(1) = KHAT_R(1)-SHAT(1)
            DVEC(2) = KHAT_R(2)-SHAT(2)
            DVEC(3) = KHAT_R(3)-SHAT(3)
            DNORM = DSQRT(DVEC(1)**2+DVEC(2)**2+DVEC(3)**2)
            IF (DNORM .LE. TOL) THEN
                INFO = 6
                RETURN
            ENDIF
            N0(1) = DVEC(1)/DNORM
            N0(2) = DVEC(2)/DNORM
            N0(3) = DVEC(3)/DNORM
            COS_LOCAL = -(N0(1)*SHAT(1)+N0(2)*SHAT(2)
     &                  +N0(3)*SHAT(3))
            IF (COS_LOCAL .LE. TOL .OR.
     &          COS_LOCAL .GT. 1.0D0+1.0D-10) THEN
                INFO = 6
                RETURN
            ENDIF
C
            DZ = DABS(DVEC(3))
            IF (DZ .LE. TOL) THEN
                INFO = 4
                RETURN
            ENDIF
C
            CR = DNORM*DNORM/DZ
            ROOT_FRESNEL = CDSQRT(MREL*MREL-DCMPLX(1.0D0,0.0D0)
     &                   + DCMPLX(COS_LOCAL*COS_LOCAL,0.0D0))
            RPERP = (DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &            / (DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
            RPAR = (MREL*MREL*DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &           / (MREL*MREL*DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
C
            CALL GO_REGULAR_POLARIZATION
     I       ( SHAT, KHAT_R, EPHI_S, ETHETA_S,
     I         EPHI_R, ETHETA_R, RPERP, RPAR,
     O         RBAR )
C
            IH = DCMPLX(0.0D0,0.0D0)
            DO V = VMIN,VMAX
                DO U = UMIN,UMAX
                    PHASE_ARG = K1*((SHAT(1)-KHAT_R(1))*X(U)
     &                        + (SHAT(2)-KHAT_R(2))*Y(V)
     &                        + (SHAT(3)-KHAT_R(3))*H(U,V))
                    PHASE_FACTOR = CDEXP(CI*PHASE_ARG)
                    IH = IH+PHASE_FACTOR*DAREA
                END DO
            END DO
            FACTOR = -K1*DCMPLX(CR,0.0D0)*IH/(8.0D0*PI*PI*K1Z)
            R21(1,1,IS) = FACTOR*RBAR(1,1)
            R21(1,2,IS) = FACTOR*RBAR(1,2)
            R21(2,1,IS) = FACTOR*RBAR(2,1)
            R21(2,2,IS) = FACTOR*RBAR(2,2)
        END DO
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE GEOMETRICAL_OPTICS_REFLECTION_OPERATOR_MC
     I           ( NXY, X, Y, H,
     I             WAVELENGTH, MREL,
     I             THETA_INC, PHI_INC,
     I             NSCAT, THETA_SCAT, PHI_SCAT,
     O             R21, INFO )
C       -----------------------------------------------------------------------
C       Compute the geometrical-optics approximation to the reflection
C       operator R21 for one incident direction and NSCAT arbitrary
C       reflected directions.
C
C       INFO:
C          INFO = 0 : successful completion
C          INFO = 1 : invalid dimensions or wavelength
C          INFO = 2 : invalid Cartesian grid spacing
C          INFO = 3 : invalid reflected direction
C          INFO = 4 : singular vertical stationary-phase geometry
C          INFO = 5 : absorbing lower medium
C          INFO = 6 : invalid stationary normal or local incidence
C       -----------------------------------------------------------------------
        IMPLICIT NONE
C
C       --- module arguments ---
        INTEGER          NXY, NSCAT, INFO
        DOUBLE PRECISION X(-NXY/2:NXY/2-1)
        DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
        DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                     -NXY/2:NXY/2-1)
        DOUBLE PRECISION WAVELENGTH
        COMPLEX*16       MREL
        DOUBLE PRECISION THETA_INC, PHI_INC
        DOUBLE PRECISION THETA_SCAT(NSCAT), PHI_SCAT(NSCAT)
        COMPLEX*16       R21(2,2,NSCAT)
C
C       --- local variables ---
        INTEGER          U, V, IS
        INTEGER          UMIN, UMAX, VMIN, VMAX
        DOUBLE PRECISION PI, TOL
        DOUBLE PRECISION DX, DY, DAREA, K1, K1Z
        DOUBLE PRECISION SHAT(3), EPHI_S(3), ETHETA_S(3)
        DOUBLE PRECISION KHAT_R(3), EPHI_R(3), ETHETA_R(3)
        DOUBLE PRECISION DVEC(3), N0(3)
        DOUBLE PRECISION DNORM, DZ, COS_LOCAL
        DOUBLE PRECISION CR, PHASE_ARG
        COMPLEX*16       ROOT_FRESNEL, RPERP, RPAR
        COMPLEX*16       RBAR(2,2)
        COMPLEX*16       IH, PHASE_FACTOR, FACTOR
        COMPLEX*16       CI
C
        PARAMETER       ( PI =
     &  3.1415926535897932384626433832795D0 )
        PARAMETER       ( TOL     = 1.0D-12 )
        PARAMETER       ( CI      = (0.0D0,1.0D0) )
C
        INFO = 0
C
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
C
        IF (DABS(DX) .LE. TOL .OR. DABS(DY) .LE. TOL) THEN
          INFO = 2
          RETURN
        ENDIF
C
        DAREA = DABS(DX*DY)
        K1    = 2.0D0*PI/WAVELENGTH
C       -----------------------------------------------------------------------
C       Incident direction and polarization basis.
C       -----------------------------------------------------------------------
        CALL DIRECTION_POLARIZATION_BASIS
     I     ( THETA_INC, PHI_INC,
     O       SHAT, EPHI_S, ETHETA_S )
C       ---------------------------------------------------------------------
C       Loop over scattering directions.
C       ---------------------------------------------------------------------
        DO IS = 1, NSCAT
C
C         --- initialize this scattering direction ---
          R21(1,1,IS) = DCMPLX(0.0D0,0.0D0)
          R21(1,2,IS) = DCMPLX(0.0D0,0.0D0)
          R21(2,1,IS) = DCMPLX(0.0D0,0.0D0)
          R21(2,2,IS) = DCMPLX(0.0D0,0.0D0)
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETA_SCAT(IS), PHI_SCAT(IS),
     O         KHAT_R, EPHI_R, ETHETA_R )
          K1Z = -K1*KHAT_R(3)
          IF (K1Z .LE. TOL) THEN
            INFO = 3
            RETURN
          ENDIF
C         ---------------------------------------------------------------------
C         Difference of directions.
C         ---------------------------------------------------------------------
          DVEC(1) = KHAT_R(1)-SHAT(1)
          DVEC(2) = KHAT_R(2)-SHAT(2)
          DVEC(3) = KHAT_R(3)-SHAT(3)
C
          DNORM = DSQRT(DVEC(1)**2+DVEC(2)**2+DVEC(3)**2)
          IF (DNORM .LE. TOL) THEN
            INFO = 6
            RETURN
          ENDIF
C
          N0(1) = DVEC(1)/DNORM
          N0(2) = DVEC(2)/DNORM
          N0(3) = DVEC(3)/DNORM
          COS_LOCAL = -(N0(1)*SHAT(1)+N0(2)*SHAT(2)+N0(3)*SHAT(3))
          IF (COS_LOCAL .LE. TOL .OR.
     &        COS_LOCAL .GT. 1.0D0+1.0D-10) THEN
            INFO = 6
            RETURN
          ENDIF
          DZ = DABS(DVEC(3))
C         ---------------------------------------------------------------------
C         Check the vertical direction difference:
C         ---------------------------------------------------------------------
C
C         --- singular vertical stationary-phase geometry ---
          IF (DZ .LE. TOL) THEN
            INFO = 4
            RETURN
          ENDIF
          CR = DNORM*DNORM/DZ
C         ---------------------------------------------------------------------
C         Fresnel coefficients.
C         ---------------------------------------------------------------------
          ROOT_FRESNEL = CDSQRT(MREL*MREL-DCMPLX(1.0D0,0.0D0)
     &                 + DCMPLX(COS_LOCAL*COS_LOCAL,0.0D0))
          RPERP = (DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &          / (DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
C
          RPAR =(MREL*MREL*DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &         /(MREL*MREL*DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
C         ---------------------------------------------------------------------
C         Regularized polarization matrix.
C         ---------------------------------------------------------------------
          CALL GO_REGULAR_POLARIZATION
     I       ( SHAT, KHAT_R, EPHI_S, ETHETA_S,
     I         EPHI_R, ETHETA_R, RPERP, RPAR,
     O         RBAR )
C         ---------------------------------------------------------------------
C         Surface phase integral.
C         ---------------------------------------------------------------------
          IH = DCMPLX(0.0D0,0.0D0)
          DO V = VMIN, VMAX
            DO U = UMIN, UMAX
              PHASE_ARG = K1*((SHAT(1)-KHAT_R(1))*X(U)
     &                  +(SHAT(2)-KHAT_R(2))*Y(V)
     &                  +(SHAT(3)-KHAT_R(3))*H(U,V))
              PHASE_FACTOR = CDEXP(CI*PHASE_ARG)
              IH = IH + PHASE_FACTOR*DAREA
            ENDDO
          ENDDO
C         ---------------------------------------------------------------------
C         Reflection operator.
C         ---------------------------------------------------------------------
          FACTOR = -K1*DCMPLX(CR,0.0D0)*IH/(8.0D0*PI*PI*K1Z)
C
          R21(1,1,IS) = FACTOR*RBAR(1,1)
          R21(1,2,IS) = FACTOR*RBAR(1,2)
          R21(2,1,IS) = FACTOR*RBAR(2,1)
          R21(2,2,IS) = FACTOR*RBAR(2,2)
        ENDDO
C
        RETURN
        END
C       ***********************************************************************
        SUBROUTINE GEOMETRICAL_OPTICS_REFLECTION_OPERATOR_MC1
     I           ( NXY, X, Y, H,
     I             WAVELENGTH, MREL,
     I             THETA_INC, PHI_INC,
     I             NSCAT, THETA_SCAT, PHI_SCAT,
     O             R21, INFO )
C       -----------------------------------------------------------------------
C       Compute the geometrical-optics approximation to the reflection
C       operator R21 for one incident direction and NSCAT reflected directions.
C       -----------------------------------------------------------------------
        IMPLICIT NONE
C
C       --- arguments ---
        INTEGER          NXY, NSCAT, INFO
        DOUBLE PRECISION X(-NXY/2:NXY/2-1)
        DOUBLE PRECISION Y(-NXY/2:NXY/2-1)
        DOUBLE PRECISION H(-NXY/2:NXY/2-1,
     &                     -NXY/2:NXY/2-1)
        DOUBLE PRECISION WAVELENGTH
        COMPLEX*16       MREL
        DOUBLE PRECISION THETA_INC, PHI_INC
        DOUBLE PRECISION THETA_SCAT(NSCAT), PHI_SCAT(NSCAT)
        COMPLEX*16       R21(2,2,NSCAT)
C
C       --- local variables ---
        INTEGER          U, V, IS
        INTEGER          UMIN, UMAX, VMIN, VMAX
        DOUBLE PRECISION PI, TOL
        DOUBLE PRECISION DX, DY, DAREA, K1, K1Z
        DOUBLE PRECISION SHAT(3), EPHI_S(3), ETHETA_S(3)
        DOUBLE PRECISION KHAT_R(3), EPHI_R(3), ETHETA_R(3)
        DOUBLE PRECISION DVEC(3), N0(3)
        DOUBLE PRECISION DNORM, DZ, COS_LOCAL
        DOUBLE PRECISION CR
        DOUBLE PRECISION XU, YV, HV, PHASE_ARG
        DOUBLE PRECISION CPHASE, SPHASE
        COMPLEX*16       ROOT_FRESNEL, RPERP, RPAR
        COMPLEX*16       RBAR(2,2)
        COMPLEX*16       MREL2
C
C       --- scattering-direction quantities ---
        DOUBLE PRECISION TX(NSCAT), TY(NSCAT), TZ(NSCAT)
        DOUBLE PRECISION IHR(NSCAT), IHI(NSCAT)
        LOGICAL          ACTIVE(NSCAT)
        COMPLEX*16       COEF(2,2,NSCAT)
        COMPLEX*16       IH
C
        PARAMETER       ( PI =
     &  3.1415926535897932384626433832795D0 )
        PARAMETER       ( TOL     = 1.0D-12 )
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
        MREL2 = MREL*MREL
C       -----------------------------------------------------------------------
C       Incident direction and polarization basis.
C       -----------------------------------------------------------------------
        CALL DIRECTION_POLARIZATION_BASIS
     I     ( THETA_INC, PHI_INC,
     O       SHAT, EPHI_S, ETHETA_S )
C       -----------------------------------------------------------------------
C       Precompute all quantities depending only on incident/scattering
C       directions and refractive index.
C       -----------------------------------------------------------------------
        DO IS = 1, NSCAT
          R21(1,1,IS) = DCMPLX(0.0D0,0.0D0)
          R21(1,2,IS) = DCMPLX(0.0D0,0.0D0)
          R21(2,1,IS) = DCMPLX(0.0D0,0.0D0)
          R21(2,2,IS) = DCMPLX(0.0D0,0.0D0)
C
          IHR(IS) = 0.0D0
          IHI(IS) = 0.0D0
          ACTIVE(IS) = .TRUE.
C
          CALL DIRECTION_POLARIZATION_BASIS
     I       ( THETA_SCAT(IS), PHI_SCAT(IS),
     O         KHAT_R, EPHI_R, ETHETA_R )
          K1Z = -K1*KHAT_R(3)
          IF (K1Z .LE. TOL) THEN
            INFO = 3
            RETURN
          ENDIF
C         ---------------------------------------------------------------
C         Difference of directions.
C         ---------------------------------------------------------------
          DVEC(1) = KHAT_R(1)-SHAT(1)
          DVEC(2) = KHAT_R(2)-SHAT(2)
          DVEC(3) = KHAT_R(3)-SHAT(3)
C
          DNORM = DSQRT(DVEC(1)*DVEC(1)+
     &                  DVEC(2)*DVEC(2)+
     &                  DVEC(3)*DVEC(3))
          IF (DNORM .LE. TOL) THEN
            INFO = 6
            RETURN
          ENDIF
C
          N0(1) = DVEC(1)/DNORM
          N0(2) = DVEC(2)/DNORM
          N0(3) = DVEC(3)/DNORM
          COS_LOCAL = -(N0(1)*SHAT(1)+N0(2)*SHAT(2)+N0(3)*SHAT(3))
          IF (COS_LOCAL .LE. TOL .OR.
     &        COS_LOCAL .GT. 1.0D0+1.0D-10) THEN
            INFO = 6
            RETURN
          ENDIF
          DZ = DABS(DVEC(3))
C         ---------------------------------------------------------------
C         Check the vertical stationary-phase direction difference.
C         ---------------------------------------------------------------
          IF (DZ .LE. TOL) THEN
            INFO = 4
            RETURN
          ENDIF
          CR = DNORM*DNORM/DZ
C         ---------------------------------------------------------------
C         Fresnel coefficients.
C         ---------------------------------------------------------------
          ROOT_FRESNEL = CDSQRT(MREL2-DCMPLX(1.0D0,0.0D0)
     &                 + DCMPLX(COS_LOCAL*COS_LOCAL,0.0D0))
C
          RPERP = (DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &          / (DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
C
          RPAR = (MREL2*DCMPLX(COS_LOCAL,0.0D0)-ROOT_FRESNEL)
     &         / (MREL2*DCMPLX(COS_LOCAL,0.0D0)+ROOT_FRESNEL)
C         ---------------------------------------------------------------
C         Regularized polarization matrix.
C         ---------------------------------------------------------------
          CALL GO_REGULAR_POLARIZATION
     I       ( SHAT, KHAT_R, EPHI_S, ETHETA_S,
     I         EPHI_R, ETHETA_R, RPERP, RPAR,
     O         RBAR )
C         ---------------------------------------------------------------
C         Phase coefficients and direction-dependent prefactor.
C         ---------------------------------------------------------------
          TX(IS) = K1*(SHAT(1)-KHAT_R(1))
          TY(IS) = K1*(SHAT(2)-KHAT_R(2))
          TZ(IS) = K1*(SHAT(3)-KHAT_R(3))
C
          COEF(1,1,IS) = -K1*DCMPLX(CR*DAREA,0.0D0)*RBAR(1,1)
     &                 / (8.0D0*PI*PI*K1Z)
          COEF(1,2,IS) = -K1*DCMPLX(CR*DAREA,0.0D0)*RBAR(1,2)
     &                 / (8.0D0*PI*PI*K1Z)
          COEF(2,1,IS) = -K1*DCMPLX(CR*DAREA,0.0D0)*RBAR(2,1)
     &                 / (8.0D0*PI*PI*K1Z)
          COEF(2,2,IS) = -K1*DCMPLX(CR*DAREA,0.0D0)*RBAR(2,2)
     &                 / (8.0D0*PI*PI*K1Z)
        ENDDO
C       -----------------------------------------------------------------------
C       Surface phase integrals.
C       -----------------------------------------------------------------------
        DO V = VMIN, VMAX
          YV = Y(V)
          DO U = UMIN, UMAX
            XU = X(U)
            HV = H(U,V)
C
C$OMP SIMD PRIVATE(PHASE_ARG,CPHASE,SPHASE)
            DO IS = 1, NSCAT
              IF (ACTIVE(IS)) THEN
                PHASE_ARG = TX(IS)*XU+TY(IS)*YV+TZ(IS)*HV
C
                CPHASE = DCOS(PHASE_ARG)
                SPHASE = DSIN(PHASE_ARG)
C
                IHR(IS) = IHR(IS)+CPHASE
                IHI(IS) = IHI(IS)+SPHASE
              ENDIF
            ENDDO
          ENDDO
        ENDDO
C       -----------------------------------------------------------------------
C       Reflection operator.
C       -----------------------------------------------------------------------
        DO IS = 1, NSCAT
          IF (ACTIVE(IS)) THEN
            IH = DCMPLX(IHR(IS),IHI(IS))
            R21(1,1,IS) = COEF(1,1,IS)*IH
            R21(1,2,IS) = COEF(1,2,IS)*IH
            R21(2,1,IS) = COEF(2,1,IS)*IH
            R21(2,2,IS) = COEF(2,2,IS)*IH
          ENDIF
        ENDDO
        RETURN
        END

C     ******************************************************************
      SUBROUTINE GO_REGULAR_POLARIZATION
     I         ( SHAT, KHAT_R, EPHI_S, ETHETA_S,
     I           EPHI_R, ETHETA_R, RPERP, RPAR,
     O           RBAR )
C     ------------------------------------------------------------------
C     Compute the GO polarization matrix divided by |s x r|**2.
C     The remaining scalar GO factor is |r-s|**2/abs(r_z-s_z).
C     Use unit local s and p polarization vectors instead of dividing
C     products of small direction cosines by |s x r|**2.
C     At backscattering, use the normal-incidence limit directly.
C     ------------------------------------------------------------------
      IMPLICIT NONE
      DOUBLE PRECISION SHAT(3), KHAT_R(3)
      DOUBLE PRECISION EPHI_S(3), ETHETA_S(3)
      DOUBLE PRECISION EPHI_R(3), ETHETA_R(3)
      COMPLEX*16 RPERP, RPAR, RBAR(2,2)
C
      INTEGER I, J, K
      DOUBLE PRECISION Q(3), PS(3), PR(3), QNORM
      DOUBLE PRECISION D(3), DOTSR
      DOUBLE PRECISION ES(3,2), ER(3,2)
      DOUBLE PRECISION AS(2), AR(2), BS(2), BR(2), DOTER
C
      DO K = 1,3
        ES(K,1) = EPHI_S(K)
        ES(K,2) = ETHETA_S(K)
        ER(K,1) = EPHI_R(K)
        ER(K,2) = ETHETA_R(K)
      ENDDO
C     Form s x r using the smaller of r+s and r-s to avoid
C     subtracting nearly equal products near collinear directions.
C
      DOTSR = 0.0D0
      DO K = 1,3
        DOTSR = DOTSR+SHAT(K)*KHAT_R(K)
      ENDDO
      DO K = 1,3
        IF (DOTSR .LT. 0.0D0) THEN
          D(K) = KHAT_R(K)+SHAT(K)
        ELSE
          D(K) = KHAT_R(K)-SHAT(K)
        ENDIF
      ENDDO
      Q(1) = SHAT(2)*D(3)-SHAT(3)*D(2)
      Q(2) = SHAT(3)*D(1)-SHAT(1)*D(3)
      Q(3) = SHAT(1)*D(2)-SHAT(2)*D(1)
      QNORM = DSQRT(Q(1)**2+Q(2)**2+Q(3)**2)
C     ------------------------------------------------------------------
C     For the antiparallel pair RPAR = -RPERP. The complete
C     polarization operator has a basis-independent physical limit.
C     Parallel directions have already been excluded by the caller.
C     ------------------------------------------------------------------
      IF (QNORM .LE. 1.0D-12) THEN
        DO J = 1,2
          DO I = 1,2
            DOTER = 0.0D0
            DO K = 1,3
              DOTER = DOTER+ER(K,I)*ES(K,J)
            ENDDO
            RBAR(I,J) = -RPERP*DOTER
          ENDDO
        ENDDO
        RETURN
      ENDIF
C
      DO K = 1,3
        Q(K) = Q(K)/QNORM
      ENDDO
      PS(1) = Q(2)*SHAT(3)-Q(3)*SHAT(2)
      PS(2) = Q(3)*SHAT(1)-Q(1)*SHAT(3)
      PS(3) = Q(1)*SHAT(2)-Q(2)*SHAT(1)
      PR(1) = Q(2)*KHAT_R(3)-Q(3)*KHAT_R(2)
      PR(2) = Q(3)*KHAT_R(1)-Q(1)*KHAT_R(3)
      PR(3) = Q(1)*KHAT_R(2)-Q(2)*KHAT_R(1)
C
      DO I = 1,2
        AS(I) = 0.0D0
        AR(I) = 0.0D0
        BS(I) = 0.0D0
        BR(I) = 0.0D0
        DO K = 1,3
          AS(I) = AS(I)+ES(K,I)*PS(K)
          AR(I) = AR(I)+ER(K,I)*PR(K)
          BS(I) = BS(I)+ES(K,I)*Q(K)
          BR(I) = BR(I)+ER(K,I)*Q(K)
        ENDDO
      ENDDO
      DO J = 1,2
        DO I = 1,2
          RBAR(I,J) = -RPAR*AR(I)*AS(J)-RPERP*BR(I)*BS(J)
        ENDDO
      ENDDO
      RETURN
      END
