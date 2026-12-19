
rdkit_library(MolTransforms MolTransforms.cpp
              LINK_LIBRARIES GraphMol EigenSolvers RDGeneral )
target_compile_definitions(MolTransforms PRIVATE RDKIT_MOLTRANSFORMS_BUILD)

rdkit_headers(MolTransforms.h DEST GraphMol/MolTransforms)

rdkit_catch_test(testMolTransforms test1.cpp
           LINK_LIBRARIES MolTransforms
           FileParsers SmilesParse )

rdkit_catch_test(molTransformsTestCatch catch_tests.cpp LINK_LIBRARIES MolTransforms FileParsers)

if(RDK_BUILD_BOOST_PYTHON_WRAPPERS)
add_subdirectory(Wrap)
endif()

if(RDK_BUILD_NANOBIND_WRAPPERS)
  add_subdirectory(nbWrap)
endif()
