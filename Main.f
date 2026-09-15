      PROGRAM ROUGH_SURFACE_MAIN
      IMPLICIT NONE
      INTEGER IAPPLICATION
C     ------------------------------------------------------------------
C     Select application.
C       IAPPLICATION = 1 : reflection operator
C       IAPPLICATION = 2 : reflection matrices
C     ------------------------------------------------------------------
  100 CONTINUE

      WRITE(6,*)
      WRITE(6,'(A)') 'ROUGH-SURFACE SCATTERING'
      WRITE(6,'(A)') '------------------------'
      WRITE(6,'(A)') 'Select the application:'
      WRITE(6,'(A)') '  1 - Reflection operator'
      WRITE(6,'(A)') '  2 - Reflection matrices'
      WRITE(6,*)
      WRITE(6,'(A,$)') 'Enter choice (1 or 2): '
      READ(5,*,ERR=100) IAPPLICATION
C
      IF (IAPPLICATION .EQ. 1) THEN
         CALL ROUGH_SURFACE_REFLECTION_OPERATOR_NML( )
      ELSE IF (IAPPLICATION .EQ. 2) THEN
         CALL ROUGH_SURFACE_REFLECTION_MATRICES_NML( )
      ELSE
         WRITE(6,*)
         WRITE(6,'(A)') 'Invalid choice. Please enter 1 or 2.'
         GOTO 100
      ENDIF
      END
