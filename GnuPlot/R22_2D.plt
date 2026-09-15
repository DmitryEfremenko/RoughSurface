# ---------------------------------------------------------------
# 2-D comparison of R22
#
#   ICASE = 1 : KA(MC)      versus SOLS(MC)
#   ICASE = 2 : KA(MC)      versus GO(MC)
#   ICASE = 3 : GO Gaussian versus GO statistical
#
# Columns:
#
#   1  phi_s   [deg]
#   2  theta_s [deg]
#   3  p
#   4  q
#   5  R11
#   6  R12
#   7  R21
#   8  R22
# ---------------------------------------------------------------

reset

set datafile missing "NaN"

# ---------------------------------------------------------------
# Default value.
# ---------------------------------------------------------------

if (!exists("ICASE")) {
    ICASE = 1
}

# ---------------------------------------------------------------
# Select methods.
# ---------------------------------------------------------------

if (ICASE == 1) {

    FILE_1 = "Results/Reflection2D_KA_MC.dat"
    FILE_2 = "Results/Reflection2D_SOLS_MC.dat"

    TITLE_1 = "Kirchhoff MC"
    TITLE_2 = "Second-order slope MC"

    CASE_TITLE = "KA / SOLS"

} else {

    if (ICASE == 2) {

        FILE_1 = "Results/Reflection2D_KA_MC.dat"
        FILE_2 = "Results/Reflection2D_GO_MC.dat"

        TITLE_1 = "Kirchhoff MC"
        TITLE_2 = "GO MC"

        CASE_TITLE = "KA / GO"

    } else {

        if (ICASE == 3) {

            FILE_1 = "Results/Reflection2D_GO_MC.dat"
            FILE_2 = "Results/Reflection2D_GO_STAT.dat"

            TITLE_1 = "GO finite-domain"
            TITLE_2 = "GO asymptotic"

            CASE_TITLE = "GO finite-domain / GO asymptotic"

        } else {

            print "Invalid ICASE = ", ICASE
            exit

        }
    }
}

# ---------------------------------------------------------------
# Common color range and common polar-angle range.
#
# Use column 2 (theta_s) together with column 8 (R22).
# Only points for which R22 is valid are included in the STATS
# calculation.  Thus THETA_MIN and THETA_MAX correspond to the
# actual polar-angle interval covered by valid reflection-matrix
# values on the Gauss-Legendre DO grid.
# ---------------------------------------------------------------

stats FILE_1 using \
    (valid(8) ? $2 : 1/0):(valid(8) ? $8 : 1/0) nooutput

THETA_MIN_1 = STATS_min_x
THETA_MAX_1 = STATS_max_x
ZMIN_1       = STATS_min_y
ZMAX_1       = STATS_max_y

stats FILE_2 using \
    (valid(8) ? $2 : 1/0):(valid(8) ? $8 : 1/0) nooutput

THETA_MIN_2 = STATS_min_x
THETA_MAX_2 = STATS_max_x
ZMIN_2       = STATS_min_y
ZMAX_2       = STATS_max_y

# ---------------------------------------------------------------
# Use the common angular interval available in both files.
# ---------------------------------------------------------------

THETA_MIN = THETA_MIN_1
if (THETA_MIN_2 > THETA_MIN) {
    THETA_MIN = THETA_MIN_2
}

THETA_MAX = THETA_MAX_1
if (THETA_MAX_2 < THETA_MAX) {
    THETA_MAX = THETA_MAX_2
}

# ---------------------------------------------------------------
# Common color range.
# ---------------------------------------------------------------

ZMIN = ZMIN_1
if (ZMIN_2 < ZMIN) {
    ZMIN = ZMIN_2
}

ZMAX = ZMAX_1
if (ZMAX_2 > ZMAX) {
    ZMAX = ZMAX_2
}

if (ZMAX <= ZMIN) {
    ZMAX = ZMIN + 1.0e-12
}

# ---------------------------------------------------------------
# Optional diagnostics.
# ---------------------------------------------------------------

# print "THETA_MIN_1 = ", THETA_MIN_1
# print "THETA_MAX_1 = ", THETA_MAX_1
# print "THETA_MIN_2 = ", THETA_MIN_2
# print "THETA_MAX_2 = ", THETA_MAX_2
# print "THETA_MIN   = ", THETA_MIN
# print "THETA_MAX   = ", THETA_MAX
# print "ZMIN        = ", ZMIN
# print "ZMAX        = ", ZMAX

# ---------------------------------------------------------------
# Terminal and output.
# ---------------------------------------------------------------

set terminal pngcairo enhanced size 1300,650 font "Arial,15"

set output "Results/R22_2D_comparison.png"

# ---------------------------------------------------------------
# Plot settings.
# ---------------------------------------------------------------

set xrange [0:360]
set yrange [THETA_MIN:THETA_MAX]

set xtics 0,90,360
set ytics 10
set format y "%.0f"

set ytics add (sprintf("%.0f",THETA_MIN) THETA_MIN)
set ytics add (sprintf("%.0f",THETA_MAX) THETA_MAX)

set xlabel "{/Symbol f}_s [deg]"

set format cb "%.2e"
set cbrange [ZMIN:ZMAX]

unset key
unset dgrid3d

set view map
set pm3d map

# ---------------------------------------------------------------
# Two-panel comparison.
#
# Use explicit screen margins instead of "multiplot layout 1,2".
# Since both panels use the same color range, only one common
# colorbox is required.  It is placed at the far right of the
# figure, leaving a clear gap between the two panels.
# ---------------------------------------------------------------

set multiplot title CASE_TITLE

# Common vertical position of both panels.
set bmargin at screen 0.14
set tmargin at screen 0.82

# ---------------------------------------------------------------
# First method.
# ---------------------------------------------------------------

set lmargin at screen 0.07
set rmargin at screen 0.43

set title TITLE_1
set ylabel '{/Symbol q}_s [deg]' offset -2,0

# Do not draw a colorbox for the first panel.
unset colorbox

splot FILE_1 using 1:2:8 with pm3d notitle

# ---------------------------------------------------------------
# Second method.
# ---------------------------------------------------------------

set lmargin at screen 0.53
set rmargin at screen 0.87

set title TITLE_2
unset ylabel

# Draw one common colorbox at the far right.
set colorbox vertical user origin 0.90,0.14 size 0.015,0.68

splot FILE_2 using 1:2:8 with pm3d notitle

unset multiplot

set output
