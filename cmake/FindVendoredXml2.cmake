# FindVendoredXml2 -- libxml2 2.9.1 vendored under lib/libxml2.
#
# Makefile equivalent:
#     INC  += -I$(LIBRARY)/libxml2/include
#     LIBS += -L$(LIBRARY)/libxml2/lib -lxml2
#
# The vendored copy is used, never the system one: the SBML readers were built
# against these headers.  lib/libxml2/lib holds both libxml2.so and libxml2.a;
# -lxml2 picks the shared one, and so does this module.
#
# Sets: VendoredXml2_FOUND, VENDOREDXML2_LIBRARY, VENDOREDXML2_INCLUDE_DIR
# Target: Vendored::Xml2

set(VENDOREDXML2_ROOT "${HPCOPT_SOURCE_ROOT}/lib/libxml2")

find_library(VENDOREDXML2_LIBRARY
  NAMES xml2
  PATHS "${VENDOREDXML2_ROOT}/lib"
  NO_DEFAULT_PATH
  DOC "Vendored libxml2")

find_path(VENDOREDXML2_INCLUDE_DIR
  NAMES libxml/parser.h
  PATHS "${VENDOREDXML2_ROOT}/include"
  NO_DEFAULT_PATH
  DOC "Vendored libxml2 include directory")

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(VendoredXml2
  REQUIRED_VARS VENDOREDXML2_LIBRARY VENDOREDXML2_INCLUDE_DIR)

if(VendoredXml2_FOUND AND NOT TARGET Vendored::Xml2)
  add_library(Vendored::Xml2 SHARED IMPORTED)
  set_target_properties(Vendored::Xml2 PROPERTIES
    IMPORTED_LOCATION "${VENDOREDXML2_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${VENDOREDXML2_INCLUDE_DIR}")
endif()

mark_as_advanced(VENDOREDXML2_LIBRARY VENDOREDXML2_INCLUDE_DIR)
