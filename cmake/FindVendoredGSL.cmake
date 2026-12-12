# FindVendoredGSL -- GSL 1.14 vendored under lib/gsl-1.14.
#
# Makefile equivalent:
#     INC  += -I$(LIBRARY)/gsl-1.14 -I$(LIBRARY)/gsl-1.14/include \
#             -I$(LIBRARY)/gsl-1.14/include/gsl
#     LIBS += -L$(LIBRARY)/gsl-1.14/lib -lgsl
#
# All three include directories are reproduced: sources in this tree include
# both <gsl/gsl_rng.h> and, in a couple of places, the bare header name.
# Only libgsl is linked -- not libgslcblas -- because the CBLAS symbols come
# from -lopenblas on the link line.  lib/gsl-1.14/lib holds a static libgsl.a
# only, so this is a static import and its position on the link line matters.
#
# Sets: VendoredGSL_FOUND, VENDOREDGSL_LIBRARY, VENDOREDGSL_INCLUDE_DIRS
# Target: Vendored::GSL

set(VENDOREDGSL_ROOT "${HPCOPT_SOURCE_ROOT}/lib/gsl-1.14")

find_library(VENDOREDGSL_LIBRARY
  NAMES gsl
  PATHS "${VENDOREDGSL_ROOT}/lib"
  NO_DEFAULT_PATH
  DOC "Vendored libgsl.a")

find_path(VENDOREDGSL_INCLUDE_DIR
  NAMES gsl/gsl_rng.h
  PATHS "${VENDOREDGSL_ROOT}/include"
  NO_DEFAULT_PATH
  DOC "Vendored GSL include directory")

set(VENDOREDGSL_INCLUDE_DIRS
  "${VENDOREDGSL_ROOT}"
  "${VENDOREDGSL_ROOT}/include"
  "${VENDOREDGSL_ROOT}/include/gsl")

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(VendoredGSL
  REQUIRED_VARS VENDOREDGSL_LIBRARY VENDOREDGSL_INCLUDE_DIR)

if(VendoredGSL_FOUND AND NOT TARGET Vendored::GSL)
  add_library(Vendored::GSL STATIC IMPORTED)
  set_target_properties(Vendored::GSL PROPERTIES
    IMPORTED_LOCATION "${VENDOREDGSL_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${VENDOREDGSL_INCLUDE_DIRS}")
endif()

mark_as_advanced(VENDOREDGSL_LIBRARY VENDOREDGSL_INCLUDE_DIR)
