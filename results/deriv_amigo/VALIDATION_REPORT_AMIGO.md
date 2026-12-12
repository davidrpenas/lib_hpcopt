# AMIGO Derivative Validation Report (bench 0)

Convention: cost=||R||^2, gradient=2 J^T R, GN Hessian=2 J^T J.
Thresholds are the **DQ baseline** (CVODES finite-diff sensitivity, fS=NULL).
F1 target after wiring analytic amigoSensRHS_* : gradient median rel < 1e-5.
Metric = median relative error (max_rel is dominated by near-zero components
among large ones, so it is shown for context, not used as the gate).

model dim=13  m(residuals)=80

| base point | check | median_rel | max_rel | best_h | verdict |
|---|---|---|---|---|---|
| x=0.3 | gradient(2JtR) | 9.207e-03 | 1.554e+02 | 1.0e-04 | PASS |
| x=0.3 | jacobian(J) | 5.800e-04 | 5.666e+02 | 1.0e-06 | PASS |
| x=0.3 | gn_hessian symPSD | 0.000e+00 | 8.098e-06 | 0.0e+00 | PASS |
| x=0.3 | [info] GN-vs-trueHess gap | 7.218e-01 | 0.000e+00 | 1.0e-06 | PASS |
| x=0.5 | gradient(2JtR) | 7.649e-03 | 1.403e+01 | 1.0e-05 | PASS |
| x=0.5 | jacobian(J) | 7.469e-04 | 2.161e+02 | 1.0e-06 | PASS |
| x=0.5 | gn_hessian symPSD | 0.000e+00 | 1.057e-04 | 0.0e+00 | PASS |
| x=0.5 | [info] GN-vs-trueHess gap | 5.060e-01 | 0.000e+00 | 1.0e-06 | PASS |
| x=1.0 | gradient(2JtR) | 3.244e-02 | 2.072e+01 | 1.0e-04 | FAIL |
| x=1.0 | jacobian(J) | 2.810e-02 | 2.926e+02 | 1.0e-06 | FAIL |
| x=1.0 | gn_hessian symPSD | 0.000e+00 | 6.193e-04 | 0.0e+00 | PASS |
| x=1.0 | [info] GN-vs-trueHess gap | 9.936e-01 | 0.000e+00 | 1.0e-06 | PASS |

**Overall (DQ baseline): FAIL**