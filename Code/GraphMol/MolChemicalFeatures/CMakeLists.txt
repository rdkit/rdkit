
rdkit_library(MolChemicalFeatures
              MolChemicalFeature.cpp MolChemicalFeatureDef.cpp 
              MolChemicalFeatureFactory.cpp FeatureParser.cpp
              LINK_LIBRARIES SubstructMatch SmilesParse GraphMol)
target_compile_definitions(MolChemicalFeatures PRIVATE RDKIT_MOLCHEMICALFEATURES_BUILD)

rdkit_headers(FeatureParser.h MolChemicalFeatureFactory.h
              MolChemicalFeatureDef.h  MolChemicalFeature.h 
              DEST GraphMol/MolChemicalFeatures)


rdkit_catch_test(testFeatures testFeatures.cpp
           LINK_LIBRARIES MolChemicalFeatures FileParsers )

if(RDK_BUILD_BOOST_PYTHON_WRAPPERS)
add_subdirectory(Wrap)
endif()

if(RDK_BUILD_NANOBIND_WRAPPERS)
  add_subdirectory(nbWrap)
endif()

