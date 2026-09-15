Electromagnetic Scattering by Rough Surfaces
============================================

1. Purpose
----------

This software package contains numerical implementations for
electromagnetic scattering by a two-dimensional Gaussian rough surface.

The code corresponds to the paper

    "An overview of the null-field method to electromagnetic
     scattering by rough surfaces"

by

    Alexandru Doicu, Dmitry Efremenko, and Adrian Doicu.

The software is organized in two main parts:

    Part I  - Reflection-operator / transition-operator calculations

    Part II - Discrete-ordinate Mueller reflection-matrix calculations

Part I contains the rigorous null-field formulations based on the
T-operator and R-operator methods, together with ensemble averaging,
grid-selection procedures, convergence tests, energy-conservation tests,
and selected approximate methods.

Part II computes discrete-ordinate Mueller reflection matrices and
compares representative approximate rough-surface scattering methods,
including the Kirchhoff approximation, the second-order local-slope
approximation, and geometrical optics.


2. Code organization
--------------------

The principal source files are

    ReflectionOperator.f
    ReflectionMatrix.f

The corresponding namelist input files are

    ReflectionOperatorInput.dat
    ReflectionMatricesInput.dat

The main program can select which of the two applications is executed.

The source code is written mainly in fixed-form Fortran and uses OpenMP
directives in computationally intensive routines.


# Part I: Reflection-operator / transition-operator calculations

3. Reflection-operator calculations
-----------------------------------

This part of the code computes electromagnetic scattering by a
two-dimensional Gaussian rough surface using rigorous null-field
formulations and selected approximate methods.

The implementation includes two rigorous formulations:

    TYPE_METHOD = 1
        T-operator method using ensemble averaging with a shifted
        Fourier grid for arbitrary incidence.

    TYPE_METHOD = 2
        R-operator method using ensemble averaging with a shifted
        Fourier grid for arbitrary incidence.

For each statistically independent rough-surface realization, the code
can compute the rigorous scattered field and, optionally, the Kirchhoff
and second-order local-slope (SOLS) approximations.


4. Reflection-operator source file
----------------------------------

The main source file is

    ReflectionOperator.f

The recommended namelist-driven entry point is

    ROUGH_SURFACE_REFLECTION_OPERATOR_NML

The source file also contains the corresponding non-namelist version

    ROUGH_SURFACE_REFLECTION_OPERATOR

together with routines for ensemble averaging, grid selection,
convergence tests, energy-conservation tests, and output processing.


5. Reflection-operator input file
---------------------------------

The namelist version reads

    ReflectionOperatorInput.dat

The input file contains four namelist groups:

    &PHYSICAL_PARAMETERS
    &GRID_PARAMETERS
    &SOLVER_PARAMETERS
    &ENSEMBLE_PARAMETERS

The main physical parameters are:

    TYPE_METHOD    rigorous formulation: T-operator or R-operator
    WAVELENGTH     wavelength in medium 1 [m]
    IMREF          selection of the refractive index of medium 2
    ITEST          rough-surface test case
    SIGMAH         RMS surface height [m]
    CORRL          Gaussian correlation length [m]
    THETA0         incident zenith angle [deg]
    PHI0           incident azimuth angle [deg]
    ALPHAPOL       incident polarization angle [deg]
    E0AMP          complex amplitude of the incident field
    LXY_FACTOR     lateral-domain size in wavelength units

The computational-domain size is

    LXY = LXY_FACTOR*WAVELENGTH.

For ITEST = 1, 2, or 3, predefined roughness parameters are used.
For ITEST = 4, SIGMAH and CORRL are taken directly from the input file.


6. Spatial and Fourier grids
----------------------------

The parameter IGRID controls the grid selection:

    IGRID = 1
        Use SELECT_SURFACE_GRID.

    IGRID = 2
        Use AUTO_CHOOSE_NXY_NFFT_SHIFTED.

    IGRID = 3
        Use the values NXY and NFFT specified in the input file.

NXY is the number of spatial-grid points in each lateral direction.
NFFT is the number of Fourier-grid points in each lateral direction.

An optional NFFT convergence test can be activated with

    DO_CONVERGENCE_TEST = .TRUE.


7. Linear-system solution
-------------------------

Two solution strategies are available:

    ITERATIVE_SOLVER = .FALSE.
        Assemble the system and use the direct-solver implementation.

    ITERATIVE_SOLVER = .TRUE.
        Use the matrix-free GMRES implementation.

The iterative solver is controlled by

    MAXIT
    MRESTART
    RTOL.


8. Ensemble averaging
---------------------

The Gaussian rough-surface ensemble is controlled by

    NSRF        maximum number of surface realizations
    NSRFSTP     number of realizations between convergence checks
    RTOL_SRF    relative ensemble-convergence tolerance

The code accumulates ensemble-averaged far-field quantities including

    <|F_phi|^2>,
    <|F_theta|^2>,
    <|F_phi|^2 + |F_theta|^2>.

The Kirchhoff and SOLS results can be enabled or disabled independently
with

    COMPUTE_KIRCHHOFF
    COMPUTE_SOLS.


9. Energy conservation
----------------------

For a nonabsorbing lower medium, the code contains an energy-conservation
check for two independent incident polarization states. It evaluates

    R1 + T1 = 1,
    R2 + T2 = 1,

and reports

    |1 - R1 - T1|,
    |1 - R2 - T2|.

This diagnostic is intended for a real refractive index of medium 2.


10. Reflection-operator output
------------------------------

The code writes numerical results to the directory

    Results/

Depending on the selected calculation, output may include files such as

    FarFieldObservationGrid.dat
    FarFieldObservationGridKirchhoff.dat
    FarFieldObservationGridSOLS.dat
    FarFieldObservationGridMaximumPhi.dat
    FarFieldObservationGridMaximumTheta.dat
    FarFieldObservationGridMaximumTotal.dat
    SurfaceHeight.dat
    SurfaceNormals.dat
    NXYAutoChoice.dat
    NFFTAutoChoice.dat

The far-field files contain data suitable for the accompanying gnuplot
scripts.

Make sure that the Results directory exists before running the program.


11. Reflection-operator plotting
--------------------------------

The code can call gnuplot scripts stored in

    GnuPlot/

Examples include plots of the rigorous, Kirchhoff, and SOLS far fields
and plots of the generated rough-surface height and surface normals.

gnuplot is optional for the electromagnetic computation itself, but it
is required if the plotting calls are to be used.


# Part II: Discrete-ordinate reflection-matrix calculations

12. Reflection-matrix calculations
----------------------------------

This part of the code computes discrete-ordinate Mueller reflection
matrices for electromagnetic scattering by a two-dimensional Gaussian
rough surface and compares representative approximate scattering methods.

Three representative comparison cases are implemented:

    Case 1
        Kirchhoff approximation, Monte Carlo [KA(MC)]
        versus
        second-order local-slope approximation, Monte Carlo [SOLS(MC)].

    Case 2
        Kirchhoff approximation, Monte Carlo [KA(MC)]
        versus
        geometrical optics, Monte Carlo [GO(MC)].

    Case 3
        finite-square Gaussian geometrical optics [GO_GAUSSIAN]
        versus
        analytical/statistical geometrical optics [GO_STAT].


13. Reflection-matrix source file
---------------------------------

The main source file is

    ReflectionMatrix.f

The recommended namelist-driven entry point is

    ROUGH_SURFACE_REFLECTION_MATRICES_NML

The source also contains the corresponding non-namelist version

    ROUGH_SURFACE_REFLECTION_MATRICES

and routines for angular-grid generation, reflection-matrix output,
Mueller-matrix construction, shadowing, reciprocity tests, convergence
checks, and the approximate scattering methods.


14. Reflection-matrix input file
--------------------------------

The namelist version reads

    ReflectionMatricesInput.dat

The input file contains four namelist groups:

    &PHYSICAL_PARAMETERS
    &GRID_PARAMETERS
    &ENSEMBLE_PARAMETERS
    &TEST_PARAMETERS

The physical group specifies, among other quantities,

    ICASE          approximation-comparison case
    SMALL_SLOPE    correlation-length variant for Cases 2 and 3
    WAVELENGTH     wavelength in medium 1 [m]
    LXY_FACTOR     lateral-domain size in wavelength units
    IMREF          selection of the refractive index of medium 2
    IREFCONV       reflection-matrix output convention

The computational-domain size is

    LXY = LXY_FACTOR*WAVELENGTH.


15. Rough-surface test cases
----------------------------

The roughness parameters are selected internally according to ICASE.

Case 1:

    SIGMAH = 0.1*WAVELENGTH
    CORRL  = 2.0*WAVELENGTH

Case 2:

    SIGMAH = 1.1*WAVELENGTH

    SMALL_SLOPE = .TRUE.:
        CORRL = 12.0*WAVELENGTH

    SMALL_SLOPE = .FALSE.:
        CORRL = 6.0*WAVELENGTH

Case 3:

    SIGMAH = 0.5*WAVELENGTH

    SMALL_SLOPE = .TRUE.:
        CORRL = 5.0*WAVELENGTH

    SMALL_SLOPE = .FALSE.:
        CORRL = 2.5*WAVELENGTH


16. Reflection-matrix convention
--------------------------------

The native convention, IREFCONV = 1, is

    incident field    : upward propagation
    reflected field   : downward propagation
    transmitted field : upward propagation
    surface normal    : downward

The reversed convention, IREFCONV = 2, uses

    incident field    : downward propagation
    reflected field   : upward propagation
    transmitted field : downward propagation
    surface normal    : upward

The internally computed matrices are not changed by the output
convention; the appropriate direction and polarization transformations
are applied when the matrices are written.


17. Discrete-ordinate grid
--------------------------

The angular grid is controlled by

    NMU
    THETA_MAXDO_DEG
    THETA_MAXERR_DEG

with

    NPHI = 2*NMU.

THETA_MAXDO_DEG determines the angular domain used for the discrete-
ordinate calculation and the 2-D plots.

THETA_MAXERR_DEG determines the smaller angular domain used when
computing comparison errors.

The incident direction displayed in the 2-D plots is chosen as the
discrete ordinate nearest to

    THETA_TARGET_DEG
    PHI_TARGET_DEG.


18. Spatial grid for reflection matrices
----------------------------------------

The parameter

    COMPUTE_NXY

controls the spatial-grid selection.

If

    COMPUTE_NXY = .TRUE.,

the code calls DETERMINE_NXY and enforces the minimum grid size required
for the selected test case.

If

    COMPUTE_NXY = .FALSE.,

the value NXY supplied in ReflectionMatricesInput.dat is used directly.


19. Ensemble averaging for reflection matrices
-----------------------------------------------

The Monte-Carlo calculations are controlled by

    NSRF        maximum number of rough-surface realizations
    NSRFSTP     number of realizations between convergence checks
    RTOL_SRF    relative ensemble-convergence tolerance

These parameters are used by the Monte-Carlo Kirchhoff, SOLS, and GO
calculations where applicable.


20. Diagnostic and verification switches
----------------------------------------

The input file provides switches for optional checks:

    TEST_RECIPROCITY
        Check reciprocity of the computed reflection matrices.

    TEST_METHOD_VALIDITY
        Print physical and numerical validity diagnostics.

    TEST_GO_STATISTICS
        Test the statistical GO surface integral. This is intended
        for Case 3.

    TEST_KA_GO_ONE_SURFACE
        Perform a one-surface Kirchhoff/GO diagnostic. This is intended
        for Case 2.

    TEST_CONVERGENCE_KA
        Perform an NXY convergence check for the Kirchhoff matrix.

    TEST_CONVERGENCE_SOLS
        Perform an NXY convergence check for the SOLS matrix.


21. Reflection-matrix output
----------------------------

The code writes reflection matrices and 2-D plotting data to

    Results/

Depending on ICASE, the generated files may include

    ReflectionMatrix_KA_MC.dat
    ReflectionMatrix_SOLS_MC.dat
    ReflectionMatrix_GO.dat
    ReflectionMatrix_GO_STAT.dat

and

    Reflection2D_KA_MC.dat
    Reflection2D_SOLS_MC.dat
    Reflection2D_GO_MC.dat
    Reflection2D_GO_STAT.dat

The reflection-matrix files contain the discrete-ordinate Mueller
reflection matrices. The 2-D files contain data for visualization of
selected Mueller-matrix elements.

Make sure that the Results directory exists before running the program.


22. Reflection-matrix plotting
------------------------------

The routine can invoke gnuplot scripts from

    GnuPlot/

for the Mueller-matrix elements

    R11
    R12
    R21
    R22.

The selected comparison case is passed to the plotting scripts through
the gnuplot variable ICASE.

gnuplot is optional for the numerical calculation itself but is required
if the automatic plotting calls are used.


23. Interpretation of the comparison errors
-------------------------------------------

The code computes element-wise and global relative differences between
the two methods associated with the selected case.

For GO-related comparisons, singular or nearly singular angular pairs
are excluded according to the regularity criteria implemented in the
source code. The error domain is additionally restricted by
THETA_MAXERR_DEG.


# Compilation and execution

24. Compilation
---------------

The source code is written mainly in fixed-form Fortran and uses OpenMP
directives in computationally intensive routines. The code can be
compiled with GNU Fortran (gfortran).

Two makefiles are provided:

    makefile0
    makefile1

The two makefiles differ in the treatment of the linear-algebra
routines.


makefile0
---------

This version links against the system OpenBLAS library, which provides
the required BLAS and LAPACK routines.

Compile with

    make -f makefile0 compile

The executable

    RoughSrf.x

is generated in the current directory.

In the supplied makefile, OpenBLAS is linked as

    /lib/x86_64-linux-gnu/libopenblas.so.0

If OpenBLAS is installed at a different location, this path should be
changed accordingly.


makefile1
---------

This version uses the LAPACK routines supplied with the source-code
distribution:

    Lapack1.f
    Lapack2.f90
    Lapack3.f

and therefore does not require linking against the external OpenBLAS
library.

Compile with

    make -f makefile1 compile

The executable

    RoughSrf.x

is generated in the current directory.


Both makefiles compile the main program and the source files required
for the reflection-operator and reflection-matrix calculations,
including routines for

    - construction of the Q matrices,
    - T- and R-operator calculations,
    - matrix-free GMRES solution,
    - Kirchhoff approximation,
    - second-order local-slope approximation,
    - geometrical-optics approximation,
    - generation of Gaussian rough surfaces,
    - far-field calculations,
    - and two-dimensional FFT calculations.

OpenMP support is enabled with the compiler option

    -fopenmp.

To remove object files and the executable, use

    make -f makefile0 clean

or

    make -f makefile1 clean.


25. Running the code
--------------------

Before running the program, make sure that

    ReflectionOperatorInput.dat

and

    ReflectionMatricesInput.dat

are available in the working directory as required by the selected
application, and that the directory

    Results/

exists.

For the reflection-operator calculation, the namelist-driven routine is

    CALL ROUGH_SURFACE_REFLECTION_OPERATOR_NML( )

For the reflection-matrix calculation, the namelist-driven routine is

    CALL ROUGH_SURFACE_REFLECTION_MATRICES_NML( )

The main program may be used to select which application is executed.


26. Reproducibility
-------------------

For reproducible numerical experiments, retain the namelist input file
used for each calculation together with the corresponding output files.

Important numerical parameters include

    - the selected physical test case,
    - WAVELENGTH and LXY_FACTOR,
    - SIGMAH and CORRL where applicable,
    - NXY and NFFT,
    - NMU and the angular limits,
    - NSRF, NSRFSTP, and RTOL_SRF,
    - the linear-solver tolerance,
    - the selected refractive index,
    - and the selected rigorous or approximate formulation.

Numerical results can also depend on the rough-surface realization
sequence.


27. Citation
------------

If this code is used in scientific work, please cite the corresponding
paper:

    Alexandru Doicu, Dmitry Efremenko, and Adrian Doicu,
    "An overview of the null-field method to electromagnetic
     scattering by rough surfaces."

Publication details and DOI should be added here when available.


28. License
-----------

Except for the third-party software identified below, this software is
distributed under the BSD 3-Clause License. See License.txt for details.

Third-party software:

    LAPACK
        Distributed under the LAPACK modified BSD license.
        See LicenseLAPACK.txt.

    Ooura FFT
        Copyright Takuya Ooura.
        See LicenseOoura.txt for the applicable terms.
