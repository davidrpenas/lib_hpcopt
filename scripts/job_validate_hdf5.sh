#!/bin/bash
#SBATCH -J hdf5_validate
#SBATCH -t 00:30:00
#SBATCH -n 3
#SBATCH --mem-per-cpu=3G
#SBATCH -o hdf5_validate_%j.out
#SBATCH -e hdf5_validate_%j.err

cd "$SLURM_SUBMIT_DIR"
source env_vars_export.sh

# BBOB noise suite, 2 runs per problem, HDF5 output enabled via the XML field
srun bin/paralleltestbed_CORE inputs/bbob_validate.xml output/validate_hdf5
