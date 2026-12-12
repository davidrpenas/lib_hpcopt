# FindFides -- the fides-cpp trust-region solver vendored inside parPE.
#
# Makefile equivalent:
#     FIDES_DIR := benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/ThirdParty/fides-cpp
#     FIDES_INC := -I$(FIDES_DIR)/include \
#                  -I$(FIDES_DIR)/build/3rd_party/src/gsl-extern/include \
#                  -I.../parPE/ThirdParty/blaze
#     FIDES_LIB := -L$(FIDES_DIR)/build/src -lfides -lspdlog -lfmt
#
# spdlog and fmt are the SYSTEM ones (spdlog 1.7.0, fmt v7), not the 1.10 copy in
# the Store: libfides.a was compiled against the system pair and mixing them
# gives undefined reference to fmt::v7::detail::vformat_to.  They are left as
# bare -lspdlog -lfmt exactly as the Makefile leaves them, so that the same
# library search path resolves them the same way.
#
# Sets: Fides_FOUND, FIDES_LIBRARY, FIDES_INCLUDE_DIRS
# Target: Fides::fides

set(FIDES_ROOT
    "${HPCOPT_SOURCE_ROOT}/benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/ThirdParty/fides-cpp")
set(FIDES_PARPE_THIRDPARTY
    "${HPCOPT_SOURCE_ROOT}/benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/ThirdParty")

find_library(FIDES_LIBRARY
  NAMES fides
  PATHS "${FIDES_ROOT}/build/src"
  NO_DEFAULT_PATH
  DOC "Vendored libfides.a")

find_path(FIDES_INCLUDE_DIR
  NAMES fides/minimize.hpp
  PATHS "${FIDES_ROOT}/include"
  NO_DEFAULT_PATH
  DOC "fides-cpp include directory")

set(FIDES_INCLUDE_DIRS
  "${FIDES_ROOT}/include"
  "${FIDES_ROOT}/build/3rd_party/src/gsl-extern/include"
  "${FIDES_PARPE_THIRDPARTY}/blaze")

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(Fides
  REQUIRED_VARS FIDES_LIBRARY FIDES_INCLUDE_DIR)

if(Fides_FOUND AND NOT TARGET Fides::fides)
  add_library(Fides::fides STATIC IMPORTED)
  set_target_properties(Fides::fides PROPERTIES
    IMPORTED_LOCATION "${FIDES_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${FIDES_INCLUDE_DIRS}"
    INTERFACE_LINK_LIBRARIES "-lspdlog;-lfmt")
endif()

mark_as_advanced(FIDES_LIBRARY FIDES_INCLUDE_DIR)
