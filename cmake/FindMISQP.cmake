# FindMISQP -- the user-supplied MISQP mixed-integer SQP solver.
#
# Makefile equivalent (gnu-mpi / gnu-seq blocks):
#     INC   += -I$(LIBRARY)/misqp/gnu
#     LIBS  += -L$(LIBRARY)/misqp/gnu
#     MISQP  = $(LIBRARY)/misqp/gnu/libmisqp.so
# and the link line passes $(MISQP) by path, before every object.
#
# Sets: MISQP_FOUND, MISQP_LIBRARY, MISQP_INCLUDE_DIR
# Target: MISQP::misqp (IMPORTED, SHARED)
#
# NOTE ON RPATH.  The Makefile links the .so through the *relative* path
# ./lib/misqp/gnu/libmisqp.so, and because the library carries no SONAME the
# linker copies that relative string into DT_NEEDED -- which is why the binary
# in bin/ only runs when the working directory is the repository root.  CMake
# builds out of tree and therefore links it by absolute path; the resulting
# DT_NEEDED is absolute and the binary runs from anywhere.  This is a deliberate
# difference from the Makefile, recorded in cmake/README.md.

set(MISQP_ROOT "${HPCOPT_SOURCE_ROOT}/lib/misqp/gnu")

find_library(MISQP_LIBRARY
  NAMES misqp
  PATHS "${MISQP_ROOT}"
  NO_DEFAULT_PATH
  DOC "Vendored libmisqp.so")

set(MISQP_INCLUDE_DIR "${MISQP_ROOT}" CACHE PATH "Vendored MISQP include directory")

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(MISQP
  REQUIRED_VARS MISQP_LIBRARY MISQP_INCLUDE_DIR)

if(MISQP_FOUND AND NOT TARGET MISQP::misqp)
  add_library(MISQP::misqp SHARED IMPORTED)
  set_target_properties(MISQP::misqp PROPERTIES
    IMPORTED_LOCATION "${MISQP_LIBRARY}"
    IMPORTED_NO_SONAME TRUE
    INTERFACE_INCLUDE_DIRECTORIES "${MISQP_INCLUDE_DIR}")
endif()

mark_as_advanced(MISQP_LIBRARY MISQP_INCLUDE_DIR)
