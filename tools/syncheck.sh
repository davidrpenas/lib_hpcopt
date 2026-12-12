#!/bin/bash
# Syntax-only check of one C file with the shared tree's real include set.
# Writes nothing into the tree (-fsyntax-only produces no object).
cd "$(dirname "$0")/.." || exit 2
B=$PWD
INC="-I$B/benchmarks/systemsBiology/ -I$B/benchmarks/customized/ -I$B/benchmarks/bbob/ -I$B/benchmarks/python -I$B/benchmarks/nist/include -I$B/benchmarks/nist -I$B/benchmarks -I$B/include/ -I$B/include/input/ -I$B/include/method_module/ -I$B/include/method_module/eSS/ -I$B/include/structure_data/ -I$B/include/output/ -I$B/include/error/ -I$B/include/method_module_fortran/ -I$B/lib/misqp/gnu -I$B/lib/libxml2/include"
for f in "$@"; do
  gcc -fsyntax-only -std=gnu11 -cpp -DGNU -DMPI2 -DCORE -fcommon -DH5_USE_18_API $INC \
      $(mpicc -showme:compile 2>/dev/null) $f 2>&1 | head -30
  echo "--- $f done"
done
