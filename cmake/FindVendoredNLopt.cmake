# FindVendoredNLopt -- NLopt 2.x vendored under lib/nlopt.
#
# Makefile equivalent:
#     INC   += -I$(LIBRARY)/nlopt/include
#     LIBS  += -L$(LIBRARY)/nlopt/lib64
#     CLIBS += -lnlopt
#
# lib/nlopt/lib64/cmake/nlopt does ship a working, relocatable NLoptConfig.cmake
# (it recomputes _IMPORT_PREFIX from CMAKE_CURRENT_LIST_FILE), so
# find_package(NLopt CONFIG PATHS lib/nlopt/lib64/cmake/nlopt) is a valid
# alternative and was verified to be so.  A hand-written module is used instead
# only for uniformity: all four vendored libraries are then found the same way,
# through one path spelled once, and the import does not depend on a generated
# file living inside the vendored tree.  NLopt::nlopt resolves to
# libnlopt.so.0.11.1, the same file -lnlopt resolves to.
#
# Sets: VendoredNLopt_FOUND, VENDOREDNLOPT_LIBRARY, VENDOREDNLOPT_INCLUDE_DIR
# Target: Vendored::NLopt

set(VENDOREDNLOPT_ROOT "${HPCOPT_SOURCE_ROOT}/lib/nlopt")

find_library(VENDOREDNLOPT_LIBRARY
  NAMES nlopt
  PATHS "${VENDOREDNLOPT_ROOT}/lib64"
  NO_DEFAULT_PATH
  DOC "Vendored libnlopt.so")

find_path(VENDOREDNLOPT_INCLUDE_DIR
  NAMES nlopt.h
  PATHS "${VENDOREDNLOPT_ROOT}/include"
  NO_DEFAULT_PATH
  DOC "Vendored NLopt include directory")

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(VendoredNLopt
  REQUIRED_VARS VENDOREDNLOPT_LIBRARY VENDOREDNLOPT_INCLUDE_DIR)

if(VendoredNLopt_FOUND AND NOT TARGET Vendored::NLopt)
  add_library(Vendored::NLopt SHARED IMPORTED)
  set_target_properties(Vendored::NLopt PROPERTIES
    IMPORTED_LOCATION "${VENDOREDNLOPT_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${VENDOREDNLOPT_INCLUDE_DIR}")
endif()

mark_as_advanced(VENDOREDNLOPT_LIBRARY VENDOREDNLOPT_INCLUDE_DIR)
