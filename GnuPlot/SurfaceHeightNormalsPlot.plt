# ---------------------------------------------------------------
# Top-view Gaussian rough-surface height with projected surface
# normals superimposed as clearly visible arrows.
#
# SurfaceHeight.dat:
#   Columns 1: x, 2: y, 3: H(x,y)
#
# SurfaceNormals.dat:
#   Columns 1: x, 2: y, 3: H(x,y),
#           4: Nx, 5: Ny, 6: Nz
#
# The arrows show the direction of the horizontal projection
# (Nx,Ny) of each surface normal.
#
# For visibility, all nonzero projected normals are displayed with
# the same arrow length.
# ---------------------------------------------------------------

reset
set datafile missing "NaN"
set terminal pngcairo enhanced size 1000,800
set output "Results/SurfaceHeightNormals.png"

set pm3d map interpolate 0,0
set view map
set size ratio -1

set xlabel "x"
set ylabel "y"

set border linewidth 1.2
set tics out

set title "Gaussian rough-surface height and surface normals"
set cblabel "H(x,y)"

# ---------------------------------------------------------------
# Use exactly the x-y domain contained in SurfaceHeight.dat.
#
# This prevents the vectors from enlarging the automatically
# determined x- and y-ranges and removes the white space around
# the surface-height map.
# ---------------------------------------------------------------
stats "Results/SurfaceHeight.dat" using 1 nooutput
xmin = STATS_min
xmax = STATS_max

stats "Results/SurfaceHeight.dat" using 2 nooutput
ymin = STATS_min
ymax = STATS_max

set xrange [xmin:xmax]
set yrange [ymin:ymax]
set offsets 0,0,0,0

# ---------------------------------------------------------------
# Determine a symmetric color range around H = 0.
# ---------------------------------------------------------------
stats "Results/SurfaceHeight.dat" using 3 nooutput

hmin = STATS_min
hmax = STATS_max
habs = (abs(hmin) > abs(hmax)) ? abs(hmin) : abs(hmax)

set cbrange [-habs:habs]

set palette defined ( \
   -1.0 "#000080", \
   -0.5 "#00bfff", \
    0.0 "#ffffff", \
    0.5 "#ffff00", \
    1.0 "#ff0000" )

unset key

# ---------------------------------------------------------------
# Displayed arrow length in the x-y coordinate system.
#
# Increase this value for longer arrows.
# Decrease it if neighboring arrows overlap.
# ---------------------------------------------------------------
arrow_length = 0.035

normal_tolerance = 1.0e-14

# Magnitude of the horizontal normal projection.
nxy(nx,ny) = sqrt(nx*nx + ny*ny)

# Normalize the horizontal projection and give it a fixed length.
dx(nx,ny) = (nxy(nx,ny) > normal_tolerance) \
          ? arrow_length*nx/nxy(nx,ny) : 0.0

dy(nx,ny) = (nxy(nx,ny) > normal_tolerance) \
          ? arrow_length*ny/nxy(nx,ny) : 0.0

# ---------------------------------------------------------------
# Plot:
#
#   1. surface-height map;
#   2. thick white arrows;
#   3. thinner black arrows on top.
#
# The white background makes the black arrows visible over both
# dark and bright parts of the color map.
# ---------------------------------------------------------------
splot \
"Results/SurfaceHeight.dat" using 1:2:3 \
   with pm3d notitle, \
"Results/SurfaceNormals.dat" \
   using 1:2:(0.0):(dx($4,$5)):(dy($4,$5)):(0.0) \
   with vectors head filled size screen 0.012,18,45 \
   linewidth 3.5 linecolor rgb "white" notitle, \
"Results/SurfaceNormals.dat" \
   using 1:2:(0.0):(dx($4,$5)):(dy($4,$5)):(0.0) \
   with vectors head filled size screen 0.009,18,45 \
   linewidth 1.4 linecolor rgb "black" notitle

unset output
