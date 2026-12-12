# Vendored fidesc

This directory is a copy of fidesc's library sources, made by
`tools/vendor_fidesc.sh`. Do not edit these files by hand: fix fidesc (with a
test there), copy again, and run `make clean` before the next `make`.
Suite block 1fv checks every file against the md5 table below.

- fidesc commit: 841c613ffe436e928c17cdb421e82f31dc487fde
- fidesc commit date: 2026-12-07T10:46:02+01:00
- copied: 2026-12-07T09:55:00Z
- command: tools/vendor_fidesc.sh <fidesc checkout>
- source: github.com/davidrpenas/fidesc (a separate repository of the author,
  not public when this copy was made)

| file here | file in fidesc |
| --- | --- |
| `LICENSE.scipy.txt` | `third_party/scipy/LICENSE.txt` |
| `MANIFEST.scipy` | `third_party/scipy/MANIFEST` |
| `blas.c` | `src/blas.c` |
| `bounds.c` | `src/bounds.c` |
| `brentq.c` | `third_party/scipy/brentq.c` |
| `clock.c` | `src/clock.c` |
| `eval.c` | `src/eval.c` |
| `fidesc.h` | `include/fidesc.h` |
| `fidesc_internal.h` | `src/fidesc_internal.h` |
| `hessian.c` | `src/hessian.c` |
| `hessinit.c` | `src/hessinit.c` |
| `l2spec.c` | `src/l2spec.c` |
| `lapack.c` | `src/lapack.c` |
| `loop.c` | `src/loop.c` |
| `md5.c` | `src/md5.c` |
| `optimizer.c` | `src/optimizer.c` |
| `options.c` | `src/options.c` |
| `pyops.h` | `src/pyops.h` |
| `pyops_export.c` | `src/pyops_export.c` |
| `roots.c` | `src/roots.c` |
| `stepops.c` | `src/stepops.c` |
| `steps.c` | `src/steps.c` |
| `subproblem1d.c` | `src/subproblem1d.c` |
| `subproblem_bounded.c` | `src/subproblem_bounded.c` |
| `subproblem_nd.c` | `src/subproblem_nd.c` |
| `trace.c` | `src/trace.c` |
| `trust_region.c` | `src/trust_region.c` |
| `version.c` | `src/version.c` |
| `zeros.h` | `third_party/scipy/zeros.h` |
| `../../validation/fidesc_linked_ref.json` | `harness/data/linked_ref.json` |

`brentq.c` and `zeros.h` are scipy's, vendored verbatim by fidesc (BSD-3:
`LICENSE.scipy.txt`; provenance and checksums: `MANIFEST.scipy`).

fidesc translates fides 0.8.2 (BSD-3-Clause, Copyright (c) 2020-2023, Fabian
Froehlich); its licence text is `third_party_licenses/fides-LICENSE.md`. The
comments in these files cite sections of fidesc's own design and trace
documents (`docs/specs/` of the fidesc repository, which is not public). The
files are kept exactly as copied, so that the md5 table below holds.

```md5
6506a2e1578b1a1161d9bda0b896c647  LICENSE.scipy.txt
2923e9a71b603472fc10d9fb0dff9a77  MANIFEST.scipy
b3d8f494ae7001b396e6e9c30db1e83e  blas.c
4466103f66f818199b77f5be2ba93ac1  bounds.c
ba1029cb1b54208ab89167974e30d460  brentq.c
b1d85a36839c0b4834c1dc77a0951c8f  clock.c
6e86f66472dd688c22e1a3d5cfa9d404  eval.c
8be3381522f3b3750d2f1f38aacf3394  fidesc.h
3bce517a8e947e1dbd399ce2809559e1  fidesc_internal.h
608e40c668f737d4f7a13125a65909a7  hessian.c
9506573de9970870aa886000b31a1dd3  hessinit.c
e5429858ccfc8ccf3b55fbd68f04a734  l2spec.c
42e993df7b6fe9a9bd79ba60c165613c  lapack.c
c1dde8ae9060e3374f2845728ee4727d  loop.c
66865b37adbcd62d2140ecb1ecdd3d82  md5.c
6e6de170e12124a40d676e008f5fa7b1  optimizer.c
a965c1d1b348e3b255d715ad5fb68917  options.c
df85a547754cde2f3cd6bdf4b02f0e46  pyops.h
1cc5ee1eaf68c32372ef5a311db523c3  pyops_export.c
97f780541959dd25c0be44edd057872f  roots.c
3317210134fd3c5d6fb6c619b49a20e4  stepops.c
1a0e7a8b2c545cc5c39e186150d183b8  steps.c
7eebbb5fd973bc3876d98ffa0bfc37fb  subproblem1d.c
82b2eb4f98dea43912ec27d5f6d41b52  subproblem_bounded.c
cfc5caecc2b41e3880397c06b73eaaca  subproblem_nd.c
41cce0602572154a8a2bfa7d2dcb0225  trace.c
496a2d84b4735ff0478ff377257748a7  trust_region.c
3b3600e2d45e65bd0aec2a0bebcfef27  version.c
6277978894dae234e4bc64f3cd504f76  zeros.h
5fbe47760255c2ef91c54ddab886472d  ../../validation/fidesc_linked_ref.json
```
