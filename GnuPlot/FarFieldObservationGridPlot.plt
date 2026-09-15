# ---------------------------------------------------------------
# Normalized far-field maps computed directly on the prescribed
# observation-angle grid.
#
# FarFieldObservationGrid.dat:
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
#
# Maximum-location files:
#   FarFieldObservationGridMaximumPhi.dat
#   FarFieldObservationGridMaximumTheta.dat
#   FarFieldObservationGridMaximumTotal.dat
#
# Their columns are:
#   1 phi [deg]
#   2 theta [deg]
#   3 p
#   4 q
#   5 maximum linear intensity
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

# Maximum markers: a white point inside a larger black point remains
# visible over both dark and bright regions of the map.
maximum_outer_size = 2.50
maximum_inner_size = 1.40

# ---------------------------------------------------------------
# |F_R(phi)|^2
# ---------------------------------------------------------------
set title "Normalized |F_R({/Symbol f}, r-hat)|^2"
set output "Results/FarFieldObservationGridPhi.png"

splot \
"Results/FarFieldObservationGrid.dat" using 1:2:5 \
   with pm3d notitle, \
"Results/FarFieldObservationGridMaximumPhi.dat" using 1:2:(0.0) \
   with points pt 7 ps maximum_outer_size lc rgb "black" notitle, \
"Results/FarFieldObservationGridMaximumPhi.dat" using 1:2:(0.0) \
   with points pt 7 ps maximum_inner_size lc rgb "white" notitle

# ---------------------------------------------------------------
# |F_R(theta)|^2
# ---------------------------------------------------------------
set title "Normalized |F_R({/Symbol q}, r-hat)|^2"
set output "Results/FarFieldObservationGridTheta.png"

splot \
"Results/FarFieldObservationGrid.dat" using 1:2:6 \
   with pm3d notitle, \
"Results/FarFieldObservationGridMaximumTheta.dat" using 1:2:(0.0) \
   with points pt 7 ps maximum_outer_size lc rgb "black" notitle, \
"Results/FarFieldObservationGridMaximumTheta.dat" using 1:2:(0.0) \
   with points pt 7 ps maximum_inner_size lc rgb "white" notitle

# ---------------------------------------------------------------
# Total intensity
# ---------------------------------------------------------------
set title "Normalized total far-field intensity"
set output "Results/FarFieldObservationGridTotal.png"

splot \
"Results/FarFieldObservationGrid.dat" using 1:2:7 \
   with pm3d notitle, \
"Results/FarFieldObservationGridMaximumTotal.dat" using 1:2:(0.0) \
   with points pt 7 ps maximum_outer_size lc rgb "black" notitle, \
"Results/FarFieldObservationGridMaximumTotal.dat" using 1:2:(0.0) \
   with points pt 7 ps maximum_inner_size lc rgb "white" notitle

unset output
