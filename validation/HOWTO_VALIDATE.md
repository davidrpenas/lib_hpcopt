# HOWTO — manually validate the derivative harness

## 1. Run the whole suite locally (login node, no allocation)
    module load cesga/2020 gcc python
    cd validation && bash tests/run_all.sh
Expect every unit file green, then `gate: PASS`, then `ALL GREEN`.

## 2. Read the report
    cat results/selfcheck/VALIDATION_REPORT.md
Each provider shows a table: point, check, max_rel, best_h, verdict.
Reference problems must be all PASS with max_rel < 1e-6.

## 3. Confirm the gate has teeth (force a failure)
    cd validation && python3 -c "from derivcheck.references import Rosenbrock, BrokenGradient; \
        from derivcheck.runner import run_provider; \
        print(run_provider(BrokenGradient(Rosenbrock(2)))['all_passed'])"
Expect `False` — the harness rejects a corrupted gradient.

## 4. Run on the queue (array, one provider per task)
    cd validation && sbatch job_derivcheck.sh
    # inspect: cat results/deriv/*/VALIDATION_REPORT.md
