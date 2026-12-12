# Standalone Makefile for the fat shared library:
#   benchmarks/systemsBiology/lib_cell_cycle_petab/source/bin/lib_cell_cycle_petab_bench.so
#
# Must be invoked from the lib_hpcopt/ root directory:
#   make -f benchmarks/systemsBiology/lib_cell_cycle_petab/Makefile
#
# The resulting .so statically embeds parPE, AMICI, and all Sundials /
# SuiteSparse dependencies (--whole-archive), so it is fully self-contained
# and can be deployed to cluster compute nodes without re-linking or
# installing those libraries.  HDF5, Boost, Ipopt, and MPI remain as
# external shared-library dependencies (available on every cluster node).

BENCH_SRCMK := benchmarks/systemsBiology/lib_cell_cycle_petab/source/Makefile

.PHONY: all clean veryclean

all:
	$(MAKE) -f $(BENCH_SRCMK)

clean:
	$(MAKE) -f $(BENCH_SRCMK) clean

veryclean:
	$(MAKE) -f $(BENCH_SRCMK) veryclean
