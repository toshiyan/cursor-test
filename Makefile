FC=gfortran
FFLAGS=-O3 -std=f2008 -fimplicit-none
SRC=src/kb_kernel.f90 src/util_fft.f90 src/fft.f90 src/gridding.f90 src/main.f90
OBJ=$(SRC:.f90=.o)
BIN=gridding_demo

all: $(BIN)

$(BIN): $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ)

%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

clean:
	rm -f $(OBJ) $(BIN) image.bin U_cart.bin