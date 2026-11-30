if(NOT RDK_BUILD_NORMALIZED_DESCRIPTORS OR NOT RDK_HAS_EIGEN)
  return()
endif()

rdkit_library(NormalizedDescriptors NormalizedDescriptors.cpp
  NormalizedProperties.cpp SHARED
  LINK_LIBRARIES Descriptors GraphMol RDGeneral)
target_compile_definitions(NormalizedDescriptors PRIVATE RDKIT_NORMALIZEDDESCRIPTORS_BUILD)

rdkit_headers(NormalizedDescriptors.h DEST GraphMol/NormalizedDescriptors)

rdkit_catch_test(normalizedDescriptorsTest catch_tests.cpp
  LINK_LIBRARIES NormalizedDescriptors SmilesParse)

if(RDK_BUILD_BOOST_PYTHON_WRAPPERS)
  add_subdirectory(Wrap)
endif()

if(RDK_BUILD_NANOBIND_WRAPPERS)
  add_subdirectory(nbWrap)
endif()

if(NOT RDK_INSTALL_INTREE)
  install(DIRECTORY data DESTINATION
      ${RDKit_ShareDir}/External/NormalizedDescriptors
      COMPONENT data
      )
endif(NOT RDK_INSTALL_INTREE)
