include ../../Makefile.in

#C++ = mpicxx_gnu
#CFLAGS = -O3 -D_MPI -I/opt/mpich-1.2.6/include #-D_DEBUG #-DNO_ARG_CHECK
#LIBS = -static -L/opt/pgi/linux86/6.0/lib -llapack -lblas -lpgftnrtl -lpgc -lgsl -lgslcblas

#PC++ = mpicxx # g++
#CFLAGS =  -O3 -D_MPI -I/opt/mpich-1.2.7-gnu/include #-DAS # -g -D_DEBUG -Wall 
#LIBS = -L/opt/intel/mkl/10.0.1.014/lib/32 -lmkl_lapack -lmkl -lguide -lgsl -pthread
#LIBS = -i-static -L/opt/pgi/linux86-64/7.0-3/lib -llapack -lblas -lpgftnrtl -lpgc -lgsl -lgslcblas -lrt

# For process CPU seconds on a diagnostic build, add -DCTQMC_CPU_TIMERS.
CTQMC_TIMER_FLAGS ?= -D_TIME
# Intel's default FP model can fold isfinite(inf) to true. The CT-HYB
# rejection bounds and inverse updates need IEEE nonfinite checks. Query the
# underlying compiler so that MPI wrappers use the same flags as direct builds.
CTQMC_FP_FLAGS := $(shell $(PC++) -dM -E -x c++ /dev/null | awk '$$2 == "__INTEL_LLVM_COMPILER" || $$2 == "__INTEL_COMPILER" { intel=1 } END { if (intel) print "-fp-model precise" }')
CFLAGS = $(PFLAGS) $(Fmpi_define) $(GSLINC) $(CTQMC_TIMER_FLAGS) $(CTQMC_FP_FLAGS) #-DAS -D_TIME #-fast -xAVX # -D_TIME #-D_LOGGING #-DAS 
LIBS = $(PLIBS)

GHEADERS = assert.h complex.h random.h sblas.h sfunction.h smesh.h sutil.h zeroin.h
QHEADERS = integrated_exchange_svd.h integrated_paired.h integrated_spike.h integrated_energy.h integrated_border_update.h integrated_boundary_update.h integrated_gap_update.h integrated_rejection.h integrated_update.h integrated_bath.h integrated_segment.h integrated_sampling.h integrated_svd.h sigma_statistics.h quartet_exchange.h quartet_exchange_impl.h quartet_gaps.h gap_pairs.h correlated_pairs.h hb1.h common.h  inout.h intervals.h local.h matrixm.h mpi.h bcast.h number.h operators.h state.h stateim.h segment.h svdfunc.h tanmesh.h timer.h

ctqmc : ctqmc.o SMatrix1.o
	$(PC++) $(CFLAGS) -o $@ ctqmc.o SMatrix1.o $(LIBS)

all : ctqmc ctqmcf

ctqmcf : ctqmcf.o SMatrix1.o
	$(PC++) $(CFLAGS) -o $@ ctqmcf.o SMatrix1.o $(LIBS)

ctqmcf.o : ctqmc.cc $(GHEADERS) $(QHEADERS) Makefile
	$(PC++) $(CFLAGS) -DAS -c -o ctqmcf.o $<

SMatrix1.o : SMatrix1.cc sfunction.h Makefile
	$(PC++) -c $(CFLAGS) SMatrix1.cc 

ctqmc.o : ctqmc.cc $(GHEADERS) $(QHEADERS) Makefile 
	$(PC++) $(CFLAGS) -c ctqmc.cc

clean :
	rm -f ctqmc.o ctqmcf.o ctqmcf ctqmc SMatrix1.o

.SUFFIXES : .cc
.cc.o:
	$(PC++) $(CFLAGS) -c $<

.SUFFIXES : .f
.f.o:
	$(F77) $(FFLAGS) -c $<
