# BCSDiel
#   make            optimised build
#   make debug      -O0 with run-time checks (bounds, uninitialised, FPE)
#   make clean
# BLAS/LAPACK are taken from LIBS, e.g.
#   make LIBS="-llapack -lblas"                       (default)
#   make LIBS="-L/path/with/libblas.so -llapack -lblas"
#   make FC=ifx LIBS="-qmkl=sequential"
#   make mkl         gfortran + threaded MKL (recommended for large runs): the per-q
#                    zgemm of eps_int runs on OMP_NUM_THREADS / MKL_NUM_THREADS threads

FC     ?= gfortran
ifeq ($(FC),f77)
  FC = gfortran
endif
FFLAGS ?= -O2 -g -Wall
DEBUGFLAGS = -O0 -g -Wall -fcheck=all -ffpe-trap=invalid,zero,overflow -fbacktrace
LIBS   ?= -llapack -lblas

EXE = BCSdiel

# order matters: modules before their users
SRC = modmain.f90 modrand.f90 utils.f90 elkio.f90 setup.f90 histogram.f90 \
      q0.f90 response.f90 cft.f90 sampling.f90 eps_rand.f90 bcsdiel.f90
OBJ = $(SRC:.f90=.o)

all: $(EXE)

$(EXE): $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ) $(LIBS)

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

MKLLIB ?= /opt/intel/oneapi/mkl/latest/lib
mkl:
	rm -f $(EXE)
	$(MAKE) LIBS="-L$(MKLLIB) -Wl,-rpath,$(MKLLIB) -Wl,--no-as-needed -lmkl_gf_lp64 -lmkl_gnu_thread -lmkl_core -lgomp -lpthread -lm -ldl"

debug:
	$(MAKE) clean
	$(MAKE) FFLAGS="$(DEBUGFLAGS)"

# module dependencies
utils.o:     modmain.o
elkio.o:     modmain.o utils.o
setup.o:     modmain.o modrand.o utils.o elkio.o
histogram.o: modmain.o utils.o
q0.o:        modmain.o utils.o
response.o:  modmain.o utils.o elkio.o histogram.o q0.o
sampling.o:  modmain.o modrand.o utils.o elkio.o
eps_rand.o:  modmain.o modrand.o utils.o
bcsdiel.o:   modmain.o utils.o setup.o elkio.o q0.o response.o

clean:
	rm -f *.o *.mod $(EXE)

.PHONY: all debug clean mkl
