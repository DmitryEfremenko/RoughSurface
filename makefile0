# Makefile for SHDOM and related programs in distribution

gf = gfortran -fopenmp -cpp -g -O0 -fcheck=all -Wall -Wextra \
  -Wno-compare-reals -Wno-conversion -Wno-tabs -Wno-unused-label \
  -fmax-errors=1 -fbacktrace -finit-real=snan -fno-range-check \
  -ffixed-line-length-none -std=legacy

OBJS = Main.o ReflectionOperator.o ReflectionMatrix.o \
       QMatricesAux.o QMatricesShifted.o QPPMatrixGMRESShifted.o \
       TOperatorShifted.o ROperatorShifted.o \
       KirchhoffROperator.o SOSROperator.o GOROperator.o \
       GaussSrf.o FarField.o fft4f2d.o

compile: $(OBJS)
	$(gf) -o RoughSrf.x $(OBJS) \
	/lib/x86_64-linux-gnu/libopenblas.so.0

%.o: %.f
	$(gf) -c $<

%.o: %.f90
	$(gf) -c $<

clean:
	rm -f *.x *.o
