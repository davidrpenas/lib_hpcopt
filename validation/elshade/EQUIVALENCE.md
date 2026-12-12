# `shade.f90` / `coshade.f90` vs eLSHADE+ (MATLAB)

**Requirement.** `src/method_module_fortran/eSS/shade.f90` must be equivalent to
`MEIGO2/src/eLSHADEplus/eLSHADEplus.m` (SuppMat_eLSHADEplus_R23JUL26, Zenodo
R22July2026, header "Last Update 09/26/2025"). That is the file
`eLSHADEplus_interface.m:248,267` actually calls.

**`elshade_kernel.m` is an orphan.** Nothing calls it; it is an older copy of the
kernel without the local-solver roulette. The first version of this document (in
Spanish, `EQUIVALENCIA.md`, superseded by this file) was written against the
orphan, which is why it reported the kernel as almost equivalent and could not
see defect S3 -- the adaptive roulette weights, the "+" of eLSHADE+, which the
orphan does not contain at all. Any future check must open `eLSHADEplus.m`.

The full mechanism-by-mechanism audit, with MATLAB and Fortran line numbers and
the ranked defect list S1-S10, is
internal note 2026-09-12-shade-vs-elshadeplus. This file records
what the state is **after phase 10** and, for each mechanism, **what pins it**.

## How a mechanism is pinned

Three levels, in decreasing strength:

- a **unit test** in `validation/`, run by `validation/run_all_tests.sh` block
  1c. Where the routine lives inside a module chain that cannot be linked into a
  unit test, the suite extracts the shipped subroutine **verbatim** with `awk`
  and compiles the test against it, so a copy cannot stay green while the
  shipped one rots;
- **`validation/elshade/compare.py`**, which compares numbers produced by the
  Fortran against numbers taken from the MATLAB source, row by row
  (`matlab_ref.txt` vs `fortran_out.txt` + the output of
  `print_fortran_values.f90`);
- **reading**, where the mechanism is one expression and there is nothing to
  run. Marked "read" below; these are the weak ones.

## Mechanism table

| # | Mechanism | State after phase 10 | Pinned by |
|---|---|---|---|
| 1 | Population size `18*nvar` | equivalent | read |
| 2 | Initial sampling | **deliberate divergence** (eSS `create_init_solutions` + `create_refset`) | read |
| 3 | Seeded Refset (`opts.Refset`) | **open**: absent here, no XML field for it | -- |
| 4 | LPSR formula | fixed, `5be47d1` `e1b05d1` `f747ea5` `b1184ee` `c58ddcc` | `test_shade_lpsr`, `compare.py` (`lpsr_*`) |
| 5 | LPSR truncation (sort, keep 1..NP) | equivalent | read |
| 6 | Memory size H | fixed to 5, `8fa4b8e` `6a978e6` `f98bdb4` (was `max(5,NP/10)` = 208 on B2) | `test_shade_sizes`, `compare.py` (`sizes_*`) |
| 7 | Memory init 0.5 | equivalent | `test_shade_success_lists` |
| 8 | Memory index write | equivalent | `compare.py` (MF/MCR rows) |
| 9 | MF update (weighted Lehmer) | equivalent | `compare.py` |
| 10 | MCR update (weighted Lehmer) | equivalent | `compare.py` |
| 11 | Terminal `MCR = -1` persists | fixed pre-phase-10, `12a4256` | `compare.py` (exact, not tolerant) |
| 12 | Memory index draw `ceil(H*rand)` | equivalent | `test_rand_index` |
| 13 | CR sampling N(MCR,0.1) | equivalent | read (RNG stream not comparable) |
| 14 | F sampling Cauchy(MF,0.1) | equivalent | read (RNG stream not comparable) |
| 15 | p-best size `max(round(0.1*NP),2)` | fixed (`round`, was `CEILING`), `8fa4b8e` | `test_shade_sizes`, `compare.py` (`sizes_*`) |
| 16 | p-best draw, no exclusion of `i` | fixed pre-phase-10 `b9c4a4f`; coshade `5313778` | `test_coshade_donors` |
| 17 | `r1` (pop only, `!= i`) | equivalent, shared `draw_donors` `32d8f1a` `32be87c` | `test_coshade_donors` |
| 18 | `r2` (pop + archive, `!= i, != r1`) | equivalent | `test_coshade_donors` |
| 19 | Mutation current-to-pbest/1 | equivalent (algebraically the same expression) | read |
| 20 | Binomial crossover | equivalent | read |
| 21 | `j_rand` over `nvar` | fixed pre-phase-10, `b9c4a4f` | `test_rand_index` |
| 22 | Bound handling (midpoint) | equivalent; applied after crossover instead of before, same result | read |
| 23 | Selection (child < parent) | equivalent | read |
| 24 | Success weights `abs(delta fpen)` | equivalent **plus** a NaN/Inf guard (deliberate) | `test_shade_success_lists` |
| 25 | Archive holds replaced parents | equivalent | `test_shade_archive` |
| 26 | Archive size `ceil(1.4*NP)` | fixed (`ceil`, was truncation), `8fa4b8e` | `test_shade_sizes`, `compare.py` (`sizes_*`) |
| 27 | Archive counter | fixed, `9cf4b5d` `06c3edb` `b1075f9` (first insert did not count; growth test `.LE.`) | `test_shade_archive` |
| 28 | Archive dedup | fixed, `9cf4b5d` `06c3edb` `da64c77` | `test_shade_archive` |
| 29 | Archive overflow policy | **deliberate divergence** (overwrite one random slot) | `test_shade_archive` |
| 30 | Population dedup (neither side does it) | equivalent | read |
| 31 | Local-search trigger `n1` | fixed: `<n1> default` no longer disables the local search (this task; `<n2>` in `76ba010`) | `test_n1_default`, `test_finish_xbest` |
| 32 | Roulette arms (dhc / nl2sol.dn2gb / skip) | fixed, `eb80419` `52b9b7d` (a configured `<solver>` wins) | `test_solver_roulette` |
| 33 | Roulette weight adaptation | fixed, `a96efef` `eb404a5` `2ca355d` `9642412` `c51bff2`; was `w1 = w2 = 1/3` constants | `test_shade_roulette`, `compare.py` (`roulette_*`) |
| 34 | LS start point, stage 1 | fixed, `3785de4` `99852c5` (ranked the childset, not the Refset) | `test_shade_ls_point` |
| 35 | LS start point, stage 2 (balance ranking) | fixed, same commits | `test_shade_ls_point` (second call on the same fixture) |
| 36 | LS re-entry / which row the result replaces | equivalent (refset row directly when the start came from the population) | `test_shade_ls_point` |
| 37 | Final refinement runs `<finish>`, gate `fin < 3` | fixed, `a0001ae` `3da5415` | `test_finish_xbest` |
| 38 | Best tracking (`<` vs `<=` on tolc) | equivalent up to the boundary case | read |
| 39 | `penalty`/`nlc` updated on success | **Fortran is correct**, MATLAB leaves them stale | read |
| 40 | Stopping criteria 1-5 | equivalent | read |
| 41 | RNG (MATLAB MT vs GSL MT19937) | unavoidable divergence | -- |
| 42 | `nrand` / `new_comb` width | fixed, `9a1e340` `0780864` (allocated over `nrand`, written over `nvar`) | read |

## Deliberate divergences

The first seven came out of the comparison with `eLSHADEplus.m`; the last four were decided during phase 10
and are each argued at the routine that implements them.

1. **`fmincon` becomes `nl2sol.dn2gb`.** There is no `fmincon` here; the
   gradient-based arm of the roulette is the closest local solver this library
   ships.
2. **MPI, HDF5 and logging plumbing** have no MATLAB counterpart.
3. **Log-space variables.** MATLAB does the transform in the interface, this
   library does it inside the evaluation.
4. **eSS-style initial population** (`create_init_solutions` with `ndiverse+5`
   and 5 stratified points, then `create_refset`), instead of the uniform draw
   of NP points that MATLAB keeps whole. Mechanism 2.
5. **NaN/Inf guards on the Lehmer weights** (a non-finite weight becomes 1e-9).
   MATLAB has no guard and would propagate the NaN into MF/MCR for the rest of
   the run. Mechanism 24.
6. **Children with `include == 0` are skipped**, a concept MATLAB does not have.
7. **`penalty` and `nlc` are updated on a successful child.** MATLAB leaves the
   parent values in place, which is a bug on its side. Mechanism 39.
8. **Sign-safe roulette improvement rate.** MATLAB computes
   `1 - abs(fbest/max(eps, fbest_before))`, whose guard collapses the
   denominator to `eps` for a *negative* `fbest_before` -- so on a negative cost
   (a log-likelihood, a BBOB function with a negative optimum: exactly the
   benchmark family shade runs) every call would score the 0.1 floor however
   well it did. Here the rate is
   `(fbest_before - fbest_after) / max(eps, abs(fbest_before))`, clipped to
   [0,1] then to [0.1,0.9]. **For positive costs the two expressions are
   algebraically identical**, which `test_shade_roulette` sweeps against the
   literal MATLAB expression; only the negative branch differs. Controller
   decision, 2026-09-12; argued in full at `shade_update_roulette_weight` in
   `common_functions.f90`.
9. **NaN demotion in the roulette.** `min(NaN, 0.9)` in MATLAB returns 0.9 and
   `max(0.9, 0.1)` keeps it, so a NaN cost would *promote* the arm to the cap.
   Here a non-finite rate is forced to 0 and the arm lands on the floor: still
   samplable, but it stops attracting the local budget on the strength of a cost
   that is not a number.
10. **Archive overflow policy.** MATLAB keeps a random subset of the archive
    when it overflows; `add_archive` overwrites one random slot. Both keep the
    bound; the distribution over what survives differs. Mechanism 29.
11. **Trim policy.** After an LPSR shrink, `trim_archive` keeps the first
    `bound` columns in insertion order. MATLAB re-draws a random subset. Same
    bound, different survivors.

## Still open

- **Mechanism 3, `opts.Refset`.** MATLAB can be seeded with a starting
  population; there is no XML field for it here. Nothing depends on it in the
  runs this library does.
- **Initial-population equivalence (mechanism 2)** is a divergence by decision,
  not by defect, but it has never been *measured*: nobody has compared the
  quality of the eSS initial refset against the MATLAB uniform draw at equal
  budget.
- **`coshade.f90`** carries the same repairs but is a cooperative kernel with no
  MATLAB counterpart. Where the two kernels
  share a routine, `run_all_tests.sh` compiles the *same* archive and
  success-list tests against both, because they have drifted apart before.
- **`shade2.f90` passes `dim_refset` to `shadebounds_` where `nvar` belongs**,
  which would overrun the buffer. The file is not in the Makefile -- it is dead
  code -- so it is not active and it is not fixed here. It is written down so
  that reactivating the file does not reintroduce the overrun silently.

## Measured effect of aligning the mutation (pre-phase-10, kept for the record)

B2_lshade, 600 s, 6 repetitions per binary, only the executable changes:

```
before    1528.8  1667.3  1751.7  1973.2  1467.4  1771.5   median 1709.5
aligned   1574.3  1672.6  1537.9  1634.4  1460.0  1473.4   median 1556.1
```

Exact Mann-Whitney: **U = 26/36, p = 0.1201, NOT significant.** The median falls
by 9 per cent but the ranges overlap. With 6 against 6 the smallest reachable p
is 0.0011, so this is **not a sample-size problem: there is no separation.**

**The changes are justified by EQUIVALENCE with the reference, not by this
number.** An earlier loose smoke test gave 1817 against 2091 and should not have
been believed: it was noise, as this table confirms.

## Running the comparison

```
module load python/3.10.8
cd validation/elshade
gfortran -O0 -o /tmp/tmu test_memory_update.f90 && /tmp/tmu   # fortran_out.txt
python3 compare.py                                           # PASS/FAIL
```

`validation/run_all_tests.sh` block 1e builds `print_fortran_values.f90` against
the real `common_functions.f90`, runs it, and feeds its output to `compare.py`
together with `fortran_out.txt`. `compare.py` exits non-zero on FAIL and the
suite aggregates that into its exit status.
