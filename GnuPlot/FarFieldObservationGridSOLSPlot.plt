# ---------------------------------------------------------------
# Normalized SOLS far-field maps computed directly on the
# prescribed observation-angle grid.
#
# FarFieldObservationGridSOLS.dat:
#   Regular (phi,theta) observation grid. No interpolation from the
#   native FFT grid is required.
#
# Columns:
#   1 phi [deg]
#   2 theta [deg]
#   3 p = sin(theta) cos(phi)
#   4 q = sin(theta) sin(phi)
#   5 normalized |F_R(phi)|^2   [dB]
#   6 normalized |F_R(theta)|^2 [dB]
#   7 normalized total intensity [dB]
# ---------------------------------------------------------------

reset

set datafile missing "NaN"
set terminal pngcairo enhanced size 1000,700

# The data are already given on a regular angular grid.
set pm3d map
set pm3d corners2color mean

set size ratio 0.55

# These limits correspond to the observation grid used in the main
# program. Modify them if different angular limits are selected.
set xrange [0:180]
set yrange [90.5:180]

set xlabel "{/Symbol f} [deg]"
set ylabel "{/Symbol q} [deg]"

set border linewidth 1.2
set tics out
set xtics 30
set ytics 10

set cbrange [-10:0]
set cbtics 2
set cblabel "Relative intensity [dB]"

set palette defined ( \
   -10 "#000080", \
    -8 "#0000ff", \
    -6 "#00bfff", \
    -4 "#00ff00", \
    -2 "#ffff00", \
     0 "#ff0000" )

unset key

# ---------------------------------------------------------------
# SOLS |F_R(phi)|^2
# ---------------------------------------------------------------
set title "SOLS: normalized |F_R({/Symbol f}, r-hat)|^2"
set output "Results/FarFieldObservationGridSOLSPhi.png"

splot \
"Results/FarFieldObservationGridSOLS.dat" using 1:2:5 \
   with pm3d notitle

# ---------------------------------------------------------------
# SOLS |F_R(theta)|^2
# ---------------------------------------------------------------
set title "SOLS: normalized |F_R({/Symbol q}, r-hat)|^2"
set output "Results/FarFieldObservationGridSOLSTheta.png"

splot \
"Results/FarFieldObservationGridSOLS.dat" using 1:2:6 \
   with pm3d notitle

# ---------------------------------------------------------------
# SOLS total intensity
# ---------------------------------------------------------------
set title "SOLS: normalized total far-field intensity"
set output "Results/FarFieldObservationGridSOLSTotal.png"

splot \
"Results/FarFieldObservationGridSOLS.dat" using 1:2:7 \
   with pm3d notitle

unset output
