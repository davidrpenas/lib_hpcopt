#!/bin/bash

#SBATCH -t 40:00:00
#SBATCH -n 12
#SBATCH --mem-per-cpu=3G

module load gcc openmpi/4.1.1_ft3 boost/1.68.0  gsl hdf5 python jdk


export CPPFLAGS="-O3"
export CFLAGS="-O3"
# PARPE is the repository's own top-level parPE, four directories above this
# script, never a hardcoded absolute path (which would point at the tree the
# file was first copied from).
export PARPE="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")/../../../.." && pwd)/benchmarks/systemsBiology/lib_cell_cycle_petab/parPE"
export BOOST_ROOT=/opt/cesga/2020/software/Compiler/gcccore/system/boost/1.68.0
export SUNDIALS_DIR=$PARPE/deps/AMICI/ThirdParty/sundials/build/lib64/cmake/sundials
# Add the libraries to the library path
export LD_LIBRARY_PATH=$PARPE/ThirdParty/Ipopt-releases-3.13.3/ThirdParty-HSL/install/lib:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH=$PARPE/ThirdParty/Ipopt-releases-3.13.3/install/lib:$LD_LIBRARY_PATH

# IMPORTANT: PKG_CONFIG_PATH must name the lib/pkgconfig directories
export PKG_CONFIG_PATH=$PARPE/ThirdParty/Ipopt-releases-3.13.3/install/lib/pkgconfig:$PKG_CONFIG_PATH
export PKG_CONFIG_PATH=$PARPE/ThirdParty-HSL/install/lib/pkgconfig:$PKG_CONFIG_PATH

# CMAKE_PREFIX_PATH
export CMAKE_PREFIX_PATH=$PARPE/build:$PARPE/ThirdParty/Ipopt-releases-3.13.3/install:$CMAKE_PREFIX_PATH
export ParPE_INCLUDE_DIRS=$PARPE/include

echo "srun ./$1 $2 $3"
srun ./$1 $2 $3
