module load cesga/2020
module load gcc/system
module load openmpi/4.1.1_ft3
module load hdf5/1.12.1
module load boost/1.68.0
module load imkl/2021.3.0
module load python/3.9.9

# PARPE is relative to wherever this script's own copy of the repository
# lives, never a hardcoded absolute path (which would point at the tree the
# file was first copied from).
export PARPE="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)/benchmarks/systemsBiology/lib_cell_cycle_petab/parPE"

# Explicit lib paths so mpirun child processes always find them
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Compiler/gcccore/system/boost/1.68.0/lib:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Compiler/gcccore/system/gsl/2.7-imkl-2021.3.0/lib:$LD_LIBRARY_PATH
export LD_LIBRARY_PATH=$PARPE/ThirdParty/Ipopt-releases-3.13.3/install/lib:$PARPE/ThirdParty/Ipopt-releases-3.13.3/ThirdParty-HSL/install/lib:$LD_LIBRARY_PATH

export PKG_CONFIG_PATH=$PARPE/ThirdParty/Ipopt-releases-3.13.3/install/lib/pkgconfig:$PARPE/ThirdParty/Ipopt-releases-3.13.3/ThirdParty-HSL/install/lib/pkgconfig:$PKG_CONFIG_PATH

# Python 3.9.9 library path (needed for VEP pythonNLP benchmarks)
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:$LD_LIBRARY_PATH
