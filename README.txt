README - Electromagnetic Scattering by Rough Surfaces
=====================================================

1. Purpose
----------

This package accompanies "An overview of the null-field method to
electromagnetic scattering by rough surfaces" by Alexandru Doicu, Dmitry
Efremenko, and Adrian Doicu. It treats scattering by a two-dimensional
Gaussian rough surface.

Use Part I to compute the reflected far field for one prescribed incident
direction, including polarization-resolved differential reflection
coefficients (DRCs). Use Part II to compute a 4 x 4 Mueller reflection
matrix for every pair of incident and reflected discrete ordinates.


2. Code organization
--------------------

Application                Fortran driver        Namelist input file
Operator and far field     ReflectionOperator.f  ReflectionOperatorInput.dat
Mueller reflection matrix  ReflectionMatrix.f    ReflectionMatricesInput.dat

Both drivers use fixed-form Fortran with OpenMP. Inputs are read from the
working directory. Numerical results are written to Results/ and plotting
scripts are read from GnuPlot/. Sections 24 and 25 give the build and run
commands.

=======================================================================
PART I - REFLECTION-OPERATOR / TRANSITION-OPERATOR CALCULATIONS
=======================================================================

3. Reflection-operator calculations
-----------------------------------

TYPE_METHOD = 1 solves the null-field equation for the transition
operator (T). TYPE_METHOD = 2 solves for the reflection operator (R).
Both use a transverse Fourier grid shifted to the prescribed incident
wavevector. Both produce the reflected far field on the same observation
grid and on a signed angular cut in the plane of incidence.

COMPUTE_KIRCHHOFF and COMPUTE_SOLS independently enable the Kirchhoff
approximation (KA) and the second-order local-slope approximation (SOLS).
They use the same accepted surfaces and observation directions as the
null-field solution (NF). At normal incidence and at the reflected pole,
the specified azimuth defines the transverse polarization axes.


4. Reflection-operator source file
----------------------------------

ReflectionOperator.f contains the namelist driver

    ROUGH_SURFACE_REFLECTION_OPERATOR_NML

and a driver with settings supplied in the source,

    ROUGH_SURFACE_REFLECTION_OPERATOR

FarField.f converts the reflection dyadic into field amplitudes and
accumulates the polarization-resolved moments. KirchhoffROperator.f and
SOSROperator.f supply the two approximate reflection operators.


5. Reflection-operator input file
---------------------------------

ReflectionOperatorInput.dat must contain all four namelist groups in the
order shown below. The values shown are the built-in defaults. A group
may omit individual variables to use their defaults.

    &PHYSICAL_PARAMETERS
      TYPE_METHOD=1, WAVELENGTH=5.6D-2, IMREF=3, ITEST=3,
      SIGMAH=1.0D-2, CORRL=1.0D-1, THETA0=30.D0, PHI0=45.D0,
      ALPHAPOL=45.D0, E0AMP=(1.D0,0.D0), LXY_FACTOR=10.D0
    /
    &GRID_PARAMETERS
      IGRID=2, NFFT=44, NXY=88, NFFT_MAX=64, NXY_MAX=128,
      DO_CONVERGENCE_TEST=.FALSE.
    /
    &SOLVER_PARAMETERS
      ITERATIVE_SOLVER=.FALSE., MAXIT=1000, MRESTART=100, RTOL=1.D-3
    /
    &ENSEMBLE_PARAMETERS
      NSRF=10, NSRFSTP=2, RTOL_SRF=5.D-2,
      COMPUTE_KIRCHHOFF=.TRUE., COMPUTE_SOLS=.TRUE.
    /

WAVELENGTH is the wavelength in medium 1, in metres. LXY_FACTOR gives
the requested side of the square surface in wavelengths. THETA0, PHI0
and ALPHAPOL are entered in degrees for all three grid options. THETA0 is
measured from the upward vertical and must satisfy 0 <= THETA0 < 90.
In the incident (phi,theta) basis the Jones vector is

    E0AMP * (sin(ALPHAPOL), cos(ALPHAPOL)).

Thus ALPHAPOL = 0 degrees selects p (theta) and 90 degrees selects s
(phi). For the unit-polarization DRCs, see Section 10.

IMREF   Material          Relative refractive index MREF
  1     Very dry soil     1.732 + 0.010 i
  2     Medium-dry soil   3.57  + 0.25  i
  3     Wet soil          3.96  + 0.56  i
  4     Dry ice           1.775 + 0.001 i

ITEST   RMS height SIGMAH [m]       Correlation length CORRL [m]
  1     0.005                       0.10
  2     0.005                       0.08
  3     0.010                       0.10
  4     User-supplied SIGMAH        User-supplied CORRL

Cases 1 to 3 prescribe lengths in metres even when WAVELENGTH changes.
Use ITEST = 4 to specify your own lengths, including SIGMAH = 0 for a
flat surface. CORRL must be positive.


6. Spatial and Fourier grids
----------------------------

NXY counts surface samples per lateral direction. NFFT counts retained
Fourier modes per lateral direction. With k1 = 2*pi/WAVELENGTH,

    dx = LXY/NXY,                 dk = 2*pi/LXY,
    kx = k0x + u*dk,              ky = k0y + v*dk,
    k0x = k1*sin(THETA0)*cos(PHI0),  k0y = k1*sin(THETA0)*sin(PHI0).

The integer indices u and v each run from -NFFT/2 to NFFT/2-1. The
incident wave occupies (u,v) = (0,0). The requested LXY is
LXY_FACTOR*WAVELENGTH. If a retained mode is grazing, the driver tests
successively larger sides in steps of 1.D-6 times the requested side.
Use the printed accepted LXY for dx, dk, and DRC normalization.

IGRID   How the initial grids are chosen
  1     SELECT_SURFACE_GRID uses wavelength and correlation-length
        sampling and an estimated spectral bandwidth. NFFT_MAX caps
        NFFT. This rule can choose NXY larger than NXY_MAX.
  2     AUTO_CHOOSE_SHIFTED_GRID_RAD tests surface integrals on nested
        grids and the spectral tail of a selected Q-matrix row on one
        reference surface. Supply even NXY_MAX. The largest test NFFT
        is min(NFFT_MAX,NXY_MAX/2) rounded down to a multiple of four
        and must be at least 32. The chosen NXY is at least 2*NFFT.
        The driver reports when the search reaches its limit.
  3     Use the input NXY and NFFT. Both sizes must be even and at
        least 2.

DO_CONVERGENCE_TEST enables a separate test of the computed far field.
It uses the chosen T or R formulation and direct or GMRES solver on one
fixed surface. It holds the accepted LXY and the fine spatial grid
max(NXY_MAX, selected NXY) fixed while increasing NFFT from its initial
value in steps of four, including NFFT_MAX as the final candidate. The
fine grid must be even and at least 2*NFFT_MAX. Use an even NFFT_MAX
above the starting value to compare two resolutions.

The test passes when the relative L2 change of the total intensity on
the observation grid is below 1.D-3. The change in peak intensity is
also printed. The ensemble uses the returned NFFT, spatial grid and
cell size. If the test finishes without convergence, the driver prompts
for a logical value to continue with the reported sizes or stop.


7. Linear-system solution
-------------------------

ITERATIVE_SOLVER = .FALSE. assembles and solves the linear system
directly. ITERATIVE_SOLVER = .TRUE. uses matrix-free restarted GMRES
with right preconditioning for each of the two incident polarizations.

MAXIT limits the iteration count per solve. MRESTART sets the restart
length. For a nonzero right-hand side b, the GMRES stopping criterion is

    norm(b - A*x, 2) <= RTOL*norm(b, 2).

The T and R drivers set the absolute tolerance to zero. A zero
right-hand side is handled separately. RTOL controls the linear solve.
RTOL_SRF controls convergence over surface realizations.


8. Ensemble averaging
---------------------

NSRF is the maximum number of surfaces attempted. A failed rigorous
linear solve excludes that realization from all method averages. The
cut-file headers record the number accepted. The driver averages the
two component intensities and their sum over these accepted surfaces.

At each multiple of NSRFSTP accepted realizations, the driver compares
successive mean total-intensity maps. The first check supplies the
reference. Early stopping requires all of the following conditions.

    - At least ten surfaces have been accepted.
    - The relative L2 change is at most RTOL_SRF for NF and for each
      enabled approximation.
    - At exact backscatter the standard error of the rigorous mean
      total intensity, divided by that mean, is at most RTOL_SRF.

This last check applies to total intensity for the prescribed incident
polarization. The code has no separate stopping test for the incoherent
pp or ss DRCs. A run with fewer than ten accepted surfaces can still
produce cut data.


9. Energy conservation
----------------------

The T ensemble can use the transmitted and reflected propagating modes
to report Rj, Tj, and abs(1-Rj-Tj) for each incident polarization
j = 1, 2. It enables this check when abs(Im(MREF)) <= 1.D-12. All four
IMREF choices in ReflectionOperatorInput.dat are absorbing and skip the
check. To exercise it, the T ensemble can be called with a real MREF.
The R ensemble leaves this diagnostic disabled. IMREF = 5 is an option
of the separate reflection-matrix driver only.


10. Reflection-operator output
------------------------------

All files below are in Results/. In the cut filenames, M stands for T
or R according to TYPE_METHOD. The other filenames are shared by both
formulations.

FarFieldIncidencePlaneM.dat contains 361 directions and ten columns.

    1-3   Signed cut angle, reflected zenith theta, azimuth phi [deg]
    4-5   NF mean total intensity and its standard error
    6-7   KA mean total intensity and its standard error
    8-9   SOLS mean total intensity and its standard error
    10    Maximum NF mean total intensity over this cut

The signed angle is measured from the downward vertical. Its positive
branch has azimuth PHI0 and its negative branch has azimuth PHI0+180
degrees, modulo 360. The grid contains exact specular (+THETA0) and
exact backscattering (-THETA0). At normal incidence they coincide.

FarFieldPolarizedCutM.dat uses the same three angle columns. Columns
4-48 contain the following triplets. Within every triplet the order is
total, coherent, incoherent. Channel labels give incident polarization
first and scattered polarization second.

    Quantity                              NF       KA       SOLS
    Intensity for the input Jones vector   4-6      19-21    34-36
    pp DRC   (p incident, p scattered)     7-9      22-24    37-39
    sp DRC   (s incident, p scattered)    10-12     25-27    40-42
    ps DRC   (p incident, s scattered)    13-15     28-30    43-45
    ss DRC   (s incident, s scattered)    16-18     31-33    46-48

For each complex amplitude A, the coherent contribution is |mean(A)|^2.
The incoherent contribution is the mean of |A-mean(A)|^2 with divisor
N equal to the accepted count. Their sum is the total. The intensity
triplet sums both scattered field components for E0AMP and ALPHAPOL.
Each DRC uses the corresponding unit-incident Jones channel and the
factor 1/(LXY^2*cos(THETA0)), giving inverse steradians. A value of -1
marks a disabled method, or an unavailable standard error or incoherent
quantity when only one surface was accepted.

The rectangular angular maps are written separately.

    FarFieldObservationGrid.dat           NF
    FarFieldObservationGridKirchhoff.dat  KA, when enabled
    FarFieldObservationGridSOLS.dat       SOLS, when enabled

Columns 1-4 give phi [deg], theta [deg], sin(theta)*cos(phi) and
sin(theta)*sin(phi). Columns 5-7 give the phi, theta and total
intensities. Each map normalizes each quantity to its own maximum in
dB. The companion files FarFieldObservationGridData.dat,
FarFieldObservationGridKirchhoffData.dat and
FarFieldObservationGridSOLSData.dat give the same quantities in linear,
unnormalized units. Use the Data files to compare absolute levels.

    FarFieldObservationGridMaximumPhi.dat     NF phi-intensity maximum
    FarFieldObservationGridMaximumTheta.dat   NF theta-intensity maximum
    FarFieldObservationGridMaximumTotal.dat   NF total-intensity maximum
    SurfaceHeight.dat, SurfaceNormals.dat     First generated surface
    NXYAutoChoice.dat, NFFTAutoChoice.dat     IGRID = 2 diagnostics

The rigorous continuous-angle field is evaluated from surface traces
integrated over the finite square. Between Fourier-grid directions this
integral can contain a finite-window contribution, even for identical
media. This matters when using an off-grid cut as a zero-reflection test.


11. Reflection-operator plotting
--------------------------------

Both the T and R drivers call the scripts in GnuPlot/ automatically.
The surface plot is drawn once, for the first generated realization.
Each far-field map is drawn after its ensemble data have been written.
The PNG files are saved in Results/.

    Script                                   Figures
    SurfaceHeightNormalsPlot.plt             SurfaceHeightNormals.png
    FarFieldObservationGridPlot.plt          NF phi, theta and total maps
    FarFieldObservationGridKirchhoffPlot.plt KA phi, theta and total maps
    FarFieldObservationGridSOLSPlot.plt      SOLS phi, theta and total maps

The KA and SOLS scripts run only when their respective methods are
enabled. Each set of three map filenames starts with the matching
observation-grid data basename and ends in Phi.png, Theta.png or
Total.png. For example, the rigorous and Kirchhoff total maps are
FarFieldObservationGridTotal.png and
FarFieldObservationGridKirchhoffTotal.png. The supplied maps display
azimuths from 0 to 180 degrees. The T and R runs share these map and
surface filenames.

FarFieldIncidencePlanePlot.plt runs after both cut files are written.
It produces the following figures, with M replaced by T or R.

    FarFieldIncidencePlaneM.png
        Total mean intensity on the signed cut. Every curve uses
        10*log10(I/Iref), with the common NF peak from column 10.

    FarFieldIncidencePlaneMDRCBackscatterPP.png
        Incoherent theta-to-theta (pp) DRC [1/sr].
        NF, KA and SOLS use polarized-cut columns 9, 24 and 39.

    FarFieldIncidencePlaneMDRCBackscatterSS.png
        Incoherent phi-to-phi (ss) DRC [1/sr].
        NF, KA and SOLS use polarized-cut columns 18, 33 and 48.

The last two figures cover five degrees on either side of exact
backscatter, clipped to the reflected hemisphere. They require at least
two accepted realizations. To regenerate the figures from existing data,
run the following command from the project directory, substituting the
method and incident angle used for that run.

    gnuplot -e "method='R';theta0=30" GnuPlot/FarFieldIncidencePlanePlot.plt

=======================================================================
PART II - DISCRETE-ORDINATE REFLECTION-MATRIX CALCULATIONS
=======================================================================

12. Reflection-matrix calculations
----------------------------------

The matrix maps the incident Stokes vector to the reflected Stokes
vector for each pair of discrete directions. ICASE selects the methods.

    ICASE   First method                      Second method
      1     Kirchhoff Monte Carlo             SOLS Monte Carlo
      2     Kirchhoff Monte Carlo             GO Monte Carlo
      3     Finite-square Gaussian GO         Analytical/statistical GO

GO denotes geometrical optics. The two main Case 3 matrices are
deterministic. The finite-square method evaluates a Gaussian surface
average on a finite square. The statistical method uses the analytical
GO model. The driver applies rough-surface shadowing to the matrices
before comparing them and writing the outputs.


13. Reflection-matrix source file
---------------------------------

ReflectionMatrix.f contains the namelist driver

    ROUGH_SURFACE_REFLECTION_MATRICES_NML

and the driver with settings supplied in the source,

    ROUGH_SURFACE_REFLECTION_MATRICES

It also constructs the angular grid, converts scattering amplitudes to
Mueller matrices, applies shadowing and writes the output files.


14. Reflection-matrix input file
--------------------------------

ReflectionMatricesInput.dat reads the following four groups in order.
The values shown are the built-in defaults.

    &PHYSICAL_PARAMETERS
      ICASE=3, SMALL_SLOPE=.TRUE., WAVELENGTH=5.6D-2,
      LXY_FACTOR=25.D0, IMREF=1, IREFCONV=1
    /
    &GRID_PARAMETERS
      COMPUTE_NXY=.FALSE., NXY=256, NMU=16,
      THETA_MAXDO_DEG=90.D0, THETA_MAXERR_DEG=60.D0,
      THETA_TARGET_DEG=30.D0, PHI_TARGET_DEG=60.D0
    /
    &ENSEMBLE_PARAMETERS
      NSRF=500, NSRFSTP=10, RTOL_SRF=2.D-2
    /
    &TEST_PARAMETERS
      TEST_RECIPROCITY=.TRUE., TEST_METHOD_VALIDITY=.TRUE.,
      TEST_GO_STATISTICS=.FALSE., TEST_KA_GO_ONE_SURFACE=.FALSE.,
      TEST_CONVERGENCE_KA=.FALSE., TEST_CONVERGENCE_SOLS=.FALSE.
    /

WAVELENGTH is in metres and LXY = LXY_FACTOR*WAVELENGTH. IMREF values
1 to 4 are the materials listed in Section 5. This driver also accepts
IMREF = 5 for the lossless reference medium MREF = 1.5 + 0 i.


15. Rough-surface test cases
----------------------------

Here the lengths scale with WAVELENGTH. ICASE and SMALL_SLOPE determine
SIGMAH and CORRL internally.

    ICASE   SIGMAH/WAVELENGTH    CORRL/WAVELENGTH
                                 SMALL_SLOPE=.TRUE.    .FALSE.
      1            0.1                    2.0            2.0
      2            1.1                   12.0            6.0
      3            0.5                    5.0            2.5


16. Reflection-matrix convention
--------------------------------

    IREFCONV   Incident     Reflected     Transmitted    Surface normal
       1       Upward       Downward      Upward         Downward
       2       Downward     Upward        Downward       Upward

The solver works in convention 1. For convention 2, both writers use
the following incident and reflected directions.

    theta_rev = 180 degrees - theta
    phi_rev   = (phi + 180 degrees) modulo 360 degrees.

For Stokes ordering (I,Q,U,V), the full matrix transforms as
R_rev = P*R*P with P = diag(1,1,-1,-1). R11, R12, R21 and R22 retain
their signs at the corresponding reversed directions. The 2-D files
report both the selected incident direction and the scattering grid
in the requested output convention.


17. Discrete-ordinate grid
--------------------------

NMU counts the polar ordinates across both hemispheres. It must be
positive and even. The code sets NPHI = 2*NMU and permits NPHI up to
128. The azimuthal sample count varies by polar ring. THETA_MAXDO_DEG
sets the angular domain for the discrete ordinates, measured from each
hemisphere's vertical. Set 0 < THETA_MAXDO_DEG <= 90. THETA_MAXERR_DEG restricts
the domain used for the method comparison.

The ring-count lookup can round above the allocated NPHI for some even
values of NMU. For example, with NMU = 22 and THETA_MAXDO_DEG = 90, it
requests 45 azimuths on a ring with space for 44. The default NMU = 16
and the alternatives 8 and 32 fit the allocated ring sizes.

For the 2-D plots the driver selects the native upward incident ordinate
closest to (THETA_TARGET_DEG, PHI_TARGET_DEG), using squared angular
differences and periodic azimuth. Enter the target in native coordinates
for either IREFCONV. The header gives the actual ordinate after any
output transformation. The plotting grid spans the sampled polar rings.


18. Spatial grid for reflection matrices
---------------------------------------

With COMPUTE_NXY = .TRUE., DETERMINE_NXY proposes a spatial grid and
the driver raises it to the test-case minimum if necessary. The driver
prints the proposed NXY and waits for Enter. With COMPUTE_NXY = .FALSE.
it uses the supplied NXY directly. Use an even NXY for the Monte Carlo
surface generator. In Case 3, NXY sets the finite-square quadrature
resolution.


19. Ensemble averaging for reflection matrices
----------------------------------------------

For Cases 1 and 2, each Monte Carlo method samples up to NSRF surfaces,
forms the Mueller matrix for each realization, and averages the matrix
elements. Use NSRF >= 2 for these comparisons. Each method checks its
own global relative standard error at multiples of NSRFSTP and at the
last realization, once at least two surfaces are available. If M is a
sampled mean matrix element and SE(M) its estimated standard error,
the statistic is

    sqrt( sum(SE(M)^2) / sum(M^2) ).

Both sums include all matrix elements and all direction pairs.

The stopping threshold is RTOL_SRF and the minimum stopping count is
min(10,NSRF). The console reports how many surfaces each method used.
Case 3 uses NSRF for the optional GO statistics experiment.


20. Diagnostic and verification switches
----------------------------------------

    TEST_RECIPROCITY
        Checks the active shadowed matrices for reciprocity.

    TEST_METHOD_VALIDITY
        Prints physical and sampling diagnostics and waits for Enter.

    TEST_GO_STATISTICS
        In Case 3, tests the second moment of the GO surface integral
        at the specular direction for the chosen incident ordinate.
        The driver waits for Enter after the test.

    TEST_KA_GO_ONE_SURFACE
        In Case 2, runs a one-surface Kirchhoff/GO diagnostic.

    TEST_CONVERGENCE_KA
        In Cases 1 and 2, compares KA at NXY and NXY+8.

    TEST_CONVERGENCE_SOLS
        In Case 1, compares SOLS at NXY and NXY+8.

Each NXY convergence test stops the program after reporting the grid
comparison, before the usual matrix files and plots are written. If
both are enabled in Case 1, the KA test is encountered first.


21. Reflection-matrix output
----------------------------

The following pairs are written in Results/. The method header also
identifies the contents of each file.

    Case(s)  Full matrix                  2-D plot data
    1, 2     ReflectionMatrix_KA_MC.dat   Reflection2D_KA_MC.dat
    1        ReflectionMatrix_SOLS_MC.dat Reflection2D_SOLS_MC.dat
    2, 3     ReflectionMatrix_GO.dat      Reflection2D_GO_MC.dat
    3        ReflectionMatrix_GO_STAT.dat Reflection2D_GO_STAT.dat

ReflectionMatrix_GO.dat and Reflection2D_GO_MC.dat contain Monte Carlo
GO in Case 2 and deterministic finite-square Gaussian GO in Case 3.

Each full matrix file has 22 columns. Columns 1-2 give the incident and
reflected ordinate indices. Columns 3-6 give theta_inc, phi_inc,
theta_scat and phi_scat in degrees. Columns 7-22 give all 16 matrix
elements row by row, R11 through R44.

Each 2-D file has eight columns for one incident direction. They give
scattered phi and theta [deg], p = sin(theta)*cos(phi),
q = sin(theta)*sin(phi), R11, R12, R21 and R22. The writer interpolates
onto 91 polar by 181 azimuthal samples, including the periodic
azimuth endpoint. NaN marks an
excluded direction or unavailable interpolation. The driver removes the
2-D data files for methods inactive in the current case. Full matrix
files from earlier cases can remain in Results/.

A full matrix entry with a three-digit exponent can be written without an E,
for example 3.9729699518-104. When importing the data, read this as
3.9729699518E-104. The 2-D plot-data files include the E explicitly.


22. Reflection-matrix plotting
------------------------------

The driver invokes R11_2D.plt, R12_2D.plt, R21_2D.plt and R22_2D.plt
in GnuPlot/ and passes the selected ICASE. Each calculation produces
four comparisons in Results/. The driver keeps the scripts' original
filenames and saves a second copy with the case in its name. For R11
the names are

    ICASE   Current figure             Case-specific copy
      1     R11_2D_comparison.png      R11_2D_comparisonKA-SOLS.png
      2     R11_2D_comparison.png      R11_2D_comparisonKA-GO.png
      3     R11_2D_comparison.png      R11_2D_comparisonGO-GOSTAT.png

R12, R21 and R22 use the same names with the corresponding element
prefix. Running another case replaces the current figures and preserves
the copies from the other cases. To regenerate the current R11 plot
from Case 3 data, run

    gnuplot -e "ICASE=3" -p GnuPlot/R11_2D.plt


23. Interpretation of the comparison errors
------------------------------------------

The relative difference is norm(A-B,2)/norm(B,2) over the selected
direction pairs, with equal weight for each pair. B is KA(MC) in Cases
1 and 2 and GO_STAT in Case 3. The global value pools all 16 elements.
The driver prints the global value for every case and the 4 x 4 table
of element-wise errors for Case 3. An element with zero reference norm
keeps the initialized error value of zero.

Both directions must lie within THETA_MAXERR_DEG of their hemisphere's
vertical. In Cases 2 and 3 the GO regularity test also excludes pairs
with abs(khat_reflected_z - khat_incident_z) < 1.D-4. Its cross-product
threshold is zero, so exact backscatter is allowed.

=======================================================================
COMPILATION AND EXECUTION
=======================================================================

24. Compilation
---------------

The two makefiles use GNU Fortran with OpenMP and extended fixed-form
line length. Use one of the following build configurations.

    make -f makefile0 compile
        Links system BLAS/LAPACK via OpenBLAS. The distributed link
        line uses /lib/x86_64-linux-gnu/libopenblas.so.0. Adjust this
        path if your OpenBLAS installation uses a different location.

    make -f makefile1 compile
        Links the bundled Lapack1.f, Lapack2.f and Lapack3.f. If OBJS
        lists fft4f2d.o twice, remove the duplicate entry before
        building. The linker needs one copy of the FFT object.

The executable is RoughSrf.x. Keep one copy of each project source
under its makefile name. In particular, both GMRES operator solves are
in QPPMatrixGMRESShifted.f. The current GaussSrf.f selects the direct
Fourier transform for surface generation. The build also includes the
Ooura FFT routines in fft4f2d.f.

To remove object files and executables use the matching clean target,
for example, make -f makefile0 clean.


25. Running the code
--------------------

Select the desired namelist entry point in the main program.

    CALL ROUGH_SURFACE_REFLECTION_OPERATOR_NML( )
        reads ReflectionOperatorInput.dat

    CALL ROUGH_SURFACE_REFLECTION_MATRICES_NML( )
        reads ReflectionMatricesInput.dat

From the project directory, with the relevant input file in place, run

    mkdir -p Results
    ./RoughSrf.x

For figures, install gnuplot and place the scripts in GnuPlot/.
Numerical data are written before the corresponding plotting calls.
For unattended runs, see Section 6 for the optional NFFT prompt and
Sections 18 and 20 for the matrix-driver prompts. The default matrix
settings enable TEST_METHOD_VALIDITY and therefore wait for Enter.


26. Reproducibility
-------------------

Save the input file, console log and corresponding Results/ files for
each run. For T/R comparisons, use the same physical settings,
accepted LXY, grids, polarization and surface sequence. Both operator
drivers use seed 13579 + 104729*(j-1) for attempted realization j,
starting at j = 1. Record both the attempted and accepted counts. The
next operator run reuses the unsuffixed surface and angular map names.

For matrix comparisons, retain ICASE, SMALL_SLOPE, IMREF, IREFCONV,
NXY, NMU, the angular limits, the selected incident ordinate, and the
reported ensemble sizes. The filename Reflection2D_GO_MC.dat is shared
by Cases 2 and 3, so retain its method header with the data.


27. Citation
------------

Alexandru Doicu, Dmitry Efremenko, and Adrian Doicu,
"An overview of the null-field method to electromagnetic scattering by
rough surfaces."


28. License
-----------

Except for the third-party software identified below, this software is
distributed under the BSD 3-Clause License. See LICENSE for details.

LAPACK is distributed under the LAPACK modified BSD license.
See LicenseLAPACK.txt.

Ooura FFT is copyright Takuya Ooura. See LicenseOoura.txt for the
applicable terms.
