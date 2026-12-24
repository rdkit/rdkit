
rdkit_library(ElectrostaticPotential
              ElectrostaticPotential.cpp
              LINK_LIBRARIES GraphMol RDGeometryLib RDGeneral)
target_compile_definitions(ElectrostaticPotential PRIVATE RDKIT_ELECTROSTATICPOTENTIAL_BUILD)

rdkit_headers(ElectrostaticPotential.h DEST GraphMol/ElectrostaticPotential)

rdkit_catch_test(electrostaticPotentialCatchTest catch_tests.cpp
                 LINK_LIBRARIES ElectrostaticPotential SmilesParse)

if(RDK_BUILD_BOOST_PYTHON_WRAPPERS)
  add_subdirectory(Wrap)
endif()

if(RDK_BUILD_NANOBIND_WRAPPERS)
  add_subdirectory(nbWrap)
endif()
