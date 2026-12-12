#!/bin/bash
#SBATCH -J constraints
#SBATCH -t 00:15:00
#SBATCH -n 3
#SBATCH --mem-per-cpu=6G
#SBATCH -p short
#SBATCH -o runs/constraints/%x_%A.out
#SBATCH -e runs/constraints/%x_%A.err
# runs/constraints/ must exist before sbatch: SLURM opens -o/-e before the
# script runs and cannot create the directory itself.
#
# The shipped constrained example through both local solvers.
#
# inputs/TEMPLATE_CONSTRAINTS_EXAMPLE.xml is dim 6, 4 equalities and 1
# inequality, on benchmarks/customized/example.c, declared optimum -0.388811.
# The objective is f = -x(4), so a search that never sees the constraints walks
# x(4) to its bound and reports -1: infeasible and 2.6x "better" than optimal.
# Anything at or below -0.9 means the constraints are not reaching the penalty.
#
# dhc is the template's own solver. misqp is the one that also exercises the
# two defects in RUN_MISQP: the constraints frozen at the starting point, and
# the neq/neq+1 slice of the inequality index lists.
#
# The feasibility of the reported point is checked here rather than eyeballed:
# the same five constraints as example.c, evaluated on the answer.
# Run from the repo root:  sbatch validation/job_constraints.sh
set -u
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
source env_vars_export.sh
cd "$SLURM_SUBMIT_DIR"
# Namespaced by job id: two of these running at once used to write the same
# c_$LS.xml and the same $LS.log, and the check below then parsed whichever run
# had written last.
D=runs/constraints/${SLURM_JOB_ID:-manual}
mkdir -p $D

for LS in dhc misqp; do
    CFG=$D/c_$LS.xml
    sed -E "s#<solver>[^<]*</solver>#<solver> $LS </solver>#" \
        inputs/TEMPLATE_CONSTRAINTS_EXAMPLE.xml > $CFG
    OUT=$D/r_$LS; rm -rf ${OUT}*
    echo "=================== local solver: $LS ==================="
    srun -n 3 bin/paralleltestbed_CORE $CFG $OUT/ > $D/$LS.log 2>&1
    echo "rc=$?"
    sed -n '/BEST SOLUTION/,/f(x)/p' $D/$LS.log

    python3 - "$LS" "$D" <<'PY'
import re, sys
ls = sys.argv[1]
txt = open('%s/%s.log' % (sys.argv[2], ls)).read()
m = re.search(r'BEST SOLUTION:\s*((?:\s*-?\d+\.\d+\s*)+)f\(x\)=(-?\d+\.\d+)', txt)
if not m:
    print('  no BEST SOLUTION block found'); sys.exit(0)
x = [float(v) for v in m.group(1).split()]
f = float(m.group(2))
k1 = 0.09755988; k3 = 0.0391908; k2 = 0.99*k1; k4 = 0.9*k3
g = [x[3]-x[2]+x[1]-x[0]+k4*x[3]*x[5],
     x[0]-1+k1*x[0]*x[4],
     x[1]-x[0]+k2*x[1]*x[5],
     x[2]+x[0]-1+k3*x[2]*x[4],
     x[4]**0.5 + x[5]**0.5]
print('  f          = %.6f   (declared optimum -0.388811)' % f)
for i in range(4):
    print('  equality %d = %+.3e  (must be 0)' % (i+1, g[i]))
print('  inequality = %.6f     (must be <= 4)' % g[4])
worst = max(max(abs(v) for v in g[:4]), max(0.0, g[4]-4.0))
print('  worst violation = %.3e' % worst)
print('  VERDICT:', 'FEASIBLE' if worst < 1e-4 else 'INFEASIBLE')
PY
done
