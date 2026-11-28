BASE = $(shell /bin/pwd)
EXED = $(BASE)/$(EXECTBL)
OBJD = $(BASE)/obj
SRCD = $(BASE)/src
INCD = $(BASE)/header


#Compiler of C
CC=gcc

#Flags -I tells which directory to look for the .h files 
CFLAGS =-Wall -I$(INCD) -O3 -I /opt/local/include/libomp -L /opt/local/lib/libomp -L/opt/local/lib -I/opt/local/include

#Libraries (Math)
LIBS=-Xpreprocessor -fopenmp -lomp -lmpfr -lgmp

#GSL (gsl_sf: Legendre/hypergeometric functions in kerr-circular-comoving_C.c)
LIBS += -lgsl -lgslcblas

#Band LU for the FD preconditioner: LAPACK (dgbtrf/dgbtrs) if USE_LAPACK = 1,
#otherwise the Numerical Recipes routines bandec/banbks (no external library). Override with: make USE_LAPACK=0
#Mac: Apple Accelerate (no installation needed). Alternatives: -lopenblas (OpenBLAS), -llapack -lblas (reference LAPACK), -qmkl (Intel MKL).
#Threads of the BLAS library: VECLIB_MAXIMUM_THREADS (Accelerate), OPENBLAS_NUM_THREADS, MKL_NUM_THREADS.
#When several m-modes run in parallel (OpenMP loop in main), set them to 1 to avoid oversubscribing the cores.
USE_LAPACK = 1
LAPACK_LIBS = -framework Accelerate
ifeq ($(USE_LAPACK),1)
  CFLAGS += -DUSE_LAPACK
  LIBS   += $(LAPACK_LIBS)
endif

#Puncture and effective source for Psi4 (Barry Wardell and Sam Upton), see ExternalCodes/TeukolskyKerr_EffectiveSource/README.txt:
#the double-precision puncture and its derivatives (kerr-circular-comoving_C.c) and the double-double effective
#source O[Psi4] (dd/, C++: dd.cpp, legendre_dd.cpp and the files in dd/generated written by dd/gen_split.py).
#The generated files compile in seconds each; build in parallel with make -j8.
EFFSRCD = $(BASE)/ExternalCodes/TeukolskyKerr_EffectiveSource
DDD     = $(EFFSRCD)/dd
DDGEND  = $(DDD)/generated
CFLAGS += -I$(EFFSRCD) -I$(DDD)
CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall -I$(DDD) -I$(DDGEND)
#C++ runtime for linking with the C compiler: -lc++ (clang, Mac), -lstdc++ (gcc, Intel on Linux)
LIBS   += -lc++
EFFSRC_C   = kerr-circular-comoving_C.c
EFFSRC_CXX = dd.cpp legendre_dd.cpp $(notdir $(wildcard $(DDGEND)/*.cpp))

#set of headers .h files
DEPS = $(INCD)/$(wildcard *.h)


#set of source .c files
SRC = Puncture_EffectiveSource.c load_data.c test_routines.c hyperboloidal_functions.c parameters.c Coordinates.c IndexRoutines.c solve_equations.c derivatives.c FieldEqs.c Allocate.c get_InitialGuess.c debug.c newton.c newton_direct.c output.c Solve_PDE.c spectral_utilities.c utilities.c FuncAndJacobian.c
  
#set of object .o files
OBJS = $(SRC:.c=.o) $(EFFSRC_C:.c=.o) $(EFFSRC_CXX:.cpp=.o)

EXECTBL  = SolveODE

#rule to say that .o files depends on .c and files on DEPS. All those
#files are going to be checked on the execution for the up-to-date version


all:$(EXECTBL)


$(EXECTBL): $(OBJS)
	@echo '' 
	@echo '============ ...building the executable ============'
	@echo ''
	cd $(OBJD); $(CC) $(CFLAGS) -o ../$(EXECTBL) $(OBJS) $(LIBS)
	@echo ''
	@echo '============ ...Done! ============'


vpath %.o $(OBJD)
vpath %.c $(SRCD)
%.o:%.c $(DEPS)
	@echo '' 
	@echo '============ ...building' $*.o '============'
	@echo ''
	cd $(OBJD); $(CC) -o $@ -c $(SRCD)/$(*).c $(LIBS) $(CFLAGS)


vpath %.c $(EFFSRCD)
kerr-circular-comoving_C.o: kerr-circular-comoving_C.c $(DEPS)
	@echo '' 
	@echo '============ ...building' $@ 'from' $(EFFSRCD) '============'
	@echo ''
	cd $(OBJD); $(CC) -o $@ -c $(EFFSRCD)/kerr-circular-comoving_C.c $(CFLAGS)

vpath %.cpp $(DDD) $(DDGEND)
%.o:%.cpp
	@echo '============ ...building' $*.o '(C++, double-double) ============'
	cd $(OBJD); $(CXX) -o $@ -c $< $(CXXFLAGS)



flush:
	rm -f $(EXECTBL) *.dat fort.* $(OBJD)/*.o $(OBJD)/*.kmo $(OBJD)/*.mod $(OBJD)/*.d $(OBJD)/*.pc*

clean:
	rm -f *.dat *.yg fort.* $(OBJD)/*.o $(OBJD)/*.kmo $(OBJD)/*.mod $(OBJD)/*.d $(OBJD)/*.pc* $(SRCD)/*.o $(EXECTBL)
	rm -f *~ $(OBJD)/*~ $(SRCD)/*~ header/*~
