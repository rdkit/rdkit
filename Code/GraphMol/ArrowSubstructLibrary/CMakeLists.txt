if(TARGET Arrow::arrow_shared)
  set(RDK_ARROW_LIBS Parquet::parquet_shared Arrow::arrow_shared)
else()
  set(RDK_ARROW_LIBS Parquet::parquet_static Arrow::arrow_static)
endif()

rdkit_library(ArrowSubstructLibrary
              ArrowSubstructLibrary.cpp
              LINK_LIBRARIES SubstructLibrary SmilesParse GraphMol DataStructs
              RDGeneral ${RDK_ARROW_LIBS})
target_compile_definitions(ArrowSubstructLibrary PRIVATE RDKIT_ARROWSUBSTRUCTLIBRARY_BUILD)

rdkit_headers(ArrowSubstructLibrary.h
              DEST GraphMol/ArrowSubstructLibrary)

if(RDK_BUILD_BOOST_PYTHON_WRAPPERS)
  add_subdirectory(Wrap)
endif()

if(RDK_BUILD_NANOBIND_WRAPPERS)
  add_subdirectory(nbWrap)
endif()

rdkit_catch_test(arrowSubstructLibraryCatchTest catch_tests.cpp
                 LINK_LIBRARIES ArrowSubstructLibrary FileParsers RDStreams)
