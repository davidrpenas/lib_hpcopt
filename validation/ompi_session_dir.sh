# validation/ompi_session_dir.sh -- SOURCED, never run:  . validation/ompi_session_dir.sh
#
# Puts Open MPI's session directory on node-local disk for every mpirun started
# after it, and for every MPI_Init without mpirun (a singleton), whatever TMPDIR
# says.
#
# Open MPI 4.1.1 puts the session directory under $TMPDIR unless orte_tmpdir_base
# names another place. That directory holds what the ranks map and lock inside
# MPI_Init:
#   - the PMIx data store's shared-memory and lock segments
#     (pmix_dstor_ds21_*/smlockseg-*, initial-pmix_shared-segment-0);
#   - hwloc.sm;
#   - contact.txt.
#
# On a login node the house rule puts TMPDIR on Lustre, because /tmp differs
# between the round-robin login nodes. When the node is loaded, a launch through
# Lustre now and then dies inside MPI_Init with
# "OPAL ERROR: Unreachable in file pmix3x_client.c at line 112". mpirun then gets
# SIGPIPE (rc 141), and the run writes no out/ folder.
# Measured on 2026-11-24, at load about 30, with block 1om's 3-rank hyper run:
#   - TMPDIR on Lustre:                         2 of 30 launches died;
#   - TMPDIR on Lustre plus this variable:      0 of 30;
#   - TMPDIR=/tmp:                              0 of 80.
# Two full suites with TMPDIR on Lustre each lost one mpirun this way.
# validation/TEST_SUITE.md, block 1ms, has the whole account.
#
# Only Open MPI's own directory moves. Files a script writes stay under TMPDIR.
# Open MPI removes a job's directory when the job ends normally: MPI_Finalize,
# MPI_Abort, or SIGTERM to mpirun. A SIGKILLed mpirun, or a singleton that exits
# without MPI_Finalize, leaves an entry under <base>/ompi.<host>.<uid>.
#
# Left alone:
#   - a value the caller gave orte_tmpdir_base;
#   - any of orte_local_tmpdir_base, orte_remote_tmpdir_base, orte_top_session_dir.
#     Open MPI refuses orte_tmpdir_base next to either of the first two, so every
#     launch would exit 1;
#   - a SLURM job. There TMPDIR is already the node's local scratch: on FT3 the
#     task prolog sets TMPDIR=/scratch/$SLURM_JOB_ID.
# OMPI_TMPDIR_ORIGIN says which case applied.
if [ -n "${OMPI_MCA_orte_tmpdir_base:-}" ]; then
    OMPI_TMPDIR_ORIGIN="set by the caller"
elif [ -n "${OMPI_MCA_orte_local_tmpdir_base:-}" ] || [ -n "${OMPI_MCA_orte_remote_tmpdir_base:-}" ] ||
     [ -n "${OMPI_MCA_orte_top_session_dir:-}" ]; then
    OMPI_TMPDIR_ORIGIN="left alone: the caller set orte_local_tmpdir_base, orte_remote_tmpdir_base or orte_top_session_dir"
elif [ -n "${SLURM_JOB_ID:-}" ]; then
    OMPI_TMPDIR_ORIGIN="left alone: inside SLURM job $SLURM_JOB_ID, whose TMPDIR is the node's local scratch"
elif [ -d /tmp ] && [ -w /tmp ]; then
    export OMPI_MCA_orte_tmpdir_base=/tmp
    OMPI_TMPDIR_ORIGIN="the default of validation/ompi_session_dir.sh"
else
    OMPI_TMPDIR_ORIGIN="unset: /tmp is not a writable directory here"
fi
