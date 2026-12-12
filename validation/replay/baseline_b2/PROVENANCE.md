# The May-2026 output layer, frozen for the replay

This directory is a test fixture and is never compiled into the library.
Block 1or builds `validation/replay/trace_replay.c` against it
(`build_replayers.sh`, flag `REPLAY_B2`) and replays the recorded fixtures
through it, to compare what the May-2026 output layer and this tree's write
from the same calls.

**Source.** The `lib_hpcopt/` tree inside
`lib_hpcopt.tar.gz`, an archive kept on the authors' storage
(a plain tar dated 2026-07-02); its `src/output/output.c` is dated 2026-05-12.
That `output.c` is byte-identical to `src/output/output.c.bak`,
the pre-git copy kept in the authors' working tree (`output.c` entered git only in
8f65fbc). Only the headers that `output.c`, its line reader and the replayer
include (`mpicc -M`, with and without `-DMPI2`) are kept. The benchmark
headers they reach come from this tree.

**One change since.** The line reader (`read_a_file_line_by_line.c` and its
header) is not the May-2026 one: on 2026-12-10 it was replaced, here and in
the library, by an independently written wrapper over POSIX `getline(3)` with
the same interface (`lr_init`, `next_line`, `lr_free`). The May-2026 reader
was taken from a third-party web page whose licence does not allow it in this
tree. `output.c` is unchanged, and the replay compares what `output.c` writes,
which does not depend on how the lines it reads back are fetched.

**Limitation.** This layer keeps its paths in 100-byte buffers
(`output.c:252-264`), so a root longer than 78 characters overflows them. On
2026-10-17 that turned a gantt path into `id0.csv` in the working directory.
Replays therefore run from their base directory with short relative roots,
and the replayer refuses a root longer than 60 characters.

| md5 | file |
|---|---|
| `076560bfce0eb518729d03d68265a7d1` | `include/configuration.h` |
| `d81a9362d3ff104a0798750459ca7ece` | `include/method_module/benchmark_functions_SystemBiology.h` |
| `0075762143ce64c2f9e2c070a41b55f6` | `include/method_module/common_solver_operations.h` |
| `15ab516b388a9e0930455bd2b49698f8` | `include/method_module/structure_paralleltestbed.h` |
| `c457df082af36b488cd23ffddd467357` | `include/output/read_a_file_line_by_line.h` |
| `bd7d197c81e7d8a5fbd29ea8b8dd33d9` | `include/structure_data/dynamic_list.h` |
| `14c6c9bfcd0ec2412ae1c377ed57bb93` | `output.c` |
| `661beb619c023cff3053797ee7a578b6` | `read_a_file_line_by_line.c` |
