# FindHDF5Embedded -- the HDF5 1.8.12 static library embedded in the binary.
#
# There are TWO HDF5s in this build and they must not be confused:
#
#   * system HDF5 1.12.1 (module hdf5/1.12.1).  Headers come in through the
#     module CPATH -- the Makefile never writes -I for them -- and are used by
#     every .c that includes <hdf5.h> except one.  H5_USE_18_API is defined
#     project-wide so 1.12 exposes the 1.8 function signatures.
#
#   * vendored HDF5 1.8.12, benchmarks/systemsBiology/biopredynbench-main/
#     source/lib/hdf5-1.8.12.  Its libhdf5.a is linked with --whole-archive so
#     that every 1.8 symbol lands in the executable dynamic table (together with
#     -Wl,--export-dynamic on the link line): libAMIGObench.so is dlopened at
#     run time and resolves its HDF5 1.8 symbols against the main binary.
#     Dropping --whole-archive keeps the link working and breaks the dlopen.
#
# This module handles the second one.  It deliberately does NOT publish the
# 1.8.12 include directory as an INTERFACE_INCLUDE_DIRECTORIES: that would put
# -I<1.8.12> on every translation unit and the .c files that expect 1.12.1 would
# silently compile against 1.8 headers.  The one file that needs it,
# src/output/output_hdf5.c, gets it as a per-source COMPILE_OPTIONS in the
# top-level CMakeLists.txt, reproducing the Makefile rule
#
#     $(BUILDDIR)/src/output/output_hdf5.o: $(BUILDDIR)/src/output/output_hdf5.c
#         $(CC) -c $< -o $@ $(HDF5_18_INC) $(INC) ...
#
# where HDF5_18_INC comes first and therefore beats the CPATH entry for 1.12.1.
#
# Sets: HDF5Embedded_FOUND, HDF5EMBEDDED_LIBRARY, HDF5EMBEDDED_INCLUDE_DIR
# Target: HDF5::Embedded18 (INTERFACE -- carries the link fragment only)

set(HDF5EMBEDDED_ROOT
    "${HPCOPT_SOURCE_ROOT}/benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12")

find_library(HDF5EMBEDDED_LIBRARY
  NAMES hdf5
  PATHS "${HDF5EMBEDDED_ROOT}/lib"
  NO_DEFAULT_PATH
  DOC "Vendored static HDF5 1.8.12 archive")

find_path(HDF5EMBEDDED_INCLUDE_DIR
  NAMES hdf5.h
  PATHS "${HDF5EMBEDDED_ROOT}/include"
  NO_DEFAULT_PATH
  DOC "Vendored HDF5 1.8.12 include directory (per-source use only)")

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(HDF5Embedded
  REQUIRED_VARS HDF5EMBEDDED_LIBRARY HDF5EMBEDDED_INCLUDE_DIR)

if(HDF5Embedded_FOUND AND NOT TARGET HDF5::Embedded18)
  # A plain STATIC IMPORTED target that carries no --whole-archive of its own:
  # the top-level CMakeLists.txt wraps it in $<LINK_LIBRARY:WHOLE_ARCHIVE,...>.
  # Carrying the two -Wl switches here as raw INTERFACE_LINK_LIBRARIES items
  # does not survive contact with the link-line generator: CMake reorders what
  # it sees as flags, and it does -- it hoisted the whole group to the end of
  # the line and pulled the -lz that followed it inside the group.
  add_library(HDF5::Embedded18 STATIC IMPORTED)
  set_target_properties(HDF5::Embedded18 PROPERTIES
    IMPORTED_LOCATION "${HDF5EMBEDDED_LIBRARY}")
endif()

mark_as_advanced(HDF5EMBEDDED_LIBRARY HDF5EMBEDDED_INCLUDE_DIR)
