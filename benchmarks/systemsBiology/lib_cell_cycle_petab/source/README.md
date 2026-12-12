# SaCeSS cell_cycle_petab

# A modified version of SaCeSS to handle cell_cycle_petab problems
This repo integrates SaCeSS solver and PETab files to work with cell_cycle_petab problems. The following notes refer to how to compile and use it.

# Installation
First, install parPE because it is the place where we extract the cost function implemented in C.

https://github.com/ICB-DCM/parPE

Once you have installed it, copy the files of the patch_parpe folder in the parPE installation path.

Later, modify the SaCeSS "Makefile" with the parPE directories. In my case:

... 

PATHPARPE=/path/to/parPE 

PATHHDF5=/opt/cesga/easybuild-cesga/software/MPI/gcc/6.4.0/openmpi/2.1.1/hdf5/1.10.3 

PATHBOOST=/path/to/boost-1.74.0 

PATHIPOPT=/path/to/parPE/ThirdParty/Ipopt-releases-3.13.3/install 

PATHCERES=/path/to/parPE/ThirdParty/ceres-solver-2.0.0/build/install 

...

In our case, we also need to call the followings software modules previous to call Makefile. Our supercomputer use a module software system to manage the different versions of the programs. Thus, each module sets in the environment vars the path for a specific program. Obviously, this will change depending on the machine/infrastructure that you want to test, and maybe in your case, you need to do this manually (modifying LD_LIBRARY_PATH, PATH, ...)

$ module load gcc openmpi zlib boost python git gsl imkl openblas hdf5/1.10.3

To install SACESS+peTAB the first time:

$ make PARPE=PEtab_PL_v3_0_0 (the first time it requires time)

If you check "bin" folder:

$ bin/paralleltestbed_PEtab_PL_v3_0_0 (it is the specific executable to run PEtab_PL_v3_0_0 problem)

If you want run another benchmarks (i.e. PEtab_PL_v3_0_1) you only need to do:

$ make PARPE=PEtab_PL_v3_0_1

And you obtain another executable in bin folder:

$ bin/paralleltestbed_PEtab_PL_v3_0_1

We have integrated the following benchmarks (some of them do not work well):

make PARPE=PEtab_PL_v3_0_0 # v.3.0.0 

make PARPE=PEtab_PL_v3_0_1 # v.3.0.1 

make PARPE=PEtab_PL_v3_1_0 # v.3.1.0 

make PARPE=PEtab_PL_v3_2_0 # v.3.2.0 

make PARPE=PEtab_PL_v4_0_0 # v.4.0.0

# Configuration
Each peTAB benchmark has an input configuration file. In the folder input, there is an example for each problem:

$ input/PEtab_PL_v3_0_0_SACESS.xml

For more specific details about the configuration of SaCeSS, check the manual:

$ doc/manual/DOCUMENTATION_SACESS_SOFTWARE.pdf

# Run
$ mpirun -np 10 bin/paralleltestbed_PEtab_PL_v3_0_0 inputs/PEtab_PL_v3_0_0_SACESS.xml output/test_PEtab_PL_v3_0_0__01

To run SaCeSS + PEtab without problems, we must have all the environment variables loaded (remember this, especially when working in queue-based systems). In my case, my script to run SaCeSS is the following:

$ module load gcc openmpi zlib boost python git gsl imkl openblas hdf5/1.10.3

$ export LD_LIBRARY_PATH=/path/to/parPE/ThirdParty/Ipopt-releases-3.13.3/install/lib:$LD_LIBRARY_PATH 

$ export LD_LIBRARY_PATH=/path/to/parPE/ThirdParty/ceres-solver-2.0.0/build/install/lib64:$LD_LIBRARY_PATH 

$ export CMAKE_PREFIX_PATH=/path/to/parPE/build:$CMAKE_PREFIX_PATH 

$ export CMAKE_PREFIX_PATH=/path/to/parPE/ThirdParty/ceres-solver-2.0.0/build/install:$CMAKE_PREFIX_PATH 

$ export ParPE=/path/to/parPE/build 

$ export ParPE_INCLUDE_DIRS=/path/to/parPE/include 

$ export LD_LIBRARY_PATH=/path/to/lib_hpcopt/benchmarks/systemsBiology/lib_cell_cycle_petab/lib/misqp/gnu:$LD_LIBRARY_PATH 

$ export CMAKE_PREFIX_PATH=/path/to/parPE/ThirdParty/Ipopt-releases-3.13.3/install:$CMAKE_PREFIX_PATH

For more specific details about how SaCeSS works, check the manual:

$ doc/manual/DOCUMENTATION_SACESS_SOFTWARE.pdf