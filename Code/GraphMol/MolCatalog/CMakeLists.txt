
rdkit_library(MolCatalog MolCatalogEntry.cpp MolCatalogParams.cpp
              LINK_LIBRARIES GraphMol Catalogs)
target_compile_definitions(MolCatalog PRIVATE RDKIT_MOLCATALOG_BUILD)

rdkit_headers(MolCatalogEntry.h
              MolCatalog.h
              MolCatalogParams.h DEST GraphMol/MolCatalog)

rdkit_catch_test(testMolCatalog test1.cpp LINK_LIBRARIES
MolCatalog FileParsers SmilesParse DataStructs )

if(RDK_BUILD_BOOST_PYTHON_WRAPPERS)
add_subdirectory(Wrap)
endif()

if(RDK_BUILD_NANOBIND_WRAPPERS)
  add_subdirectory(nbWrap)
endif()



