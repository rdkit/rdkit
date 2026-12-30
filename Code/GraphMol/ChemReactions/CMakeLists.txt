if(NOT RDK_USE_BOOST_SERIALIZATION)
    message("== Making EnumerateLibrary without boost Serialization support")
endif()

if(NOT MSVC AND CMAKE_CXX_COMPILER_VERSION VERSION_GREATER 5)
  if(Boost_VERSION LESS  106200)
    set_property(SOURCE Enumerate/Enumerate.cpp APPEND_STRING PROPERTY COMPILE_FLAGS " -fpermissive ")
  endif()
endif()

rdkit_library(ChemReactions
              Reaction.cpp MDLParser.cpp DaylightParser.cpp ReactionPickler.cpp
	            ReactionWriter.cpp ReactionDepict.cpp ReactionFingerprints.cpp ReactionUtils.cpp 
              MoleculeParser.cpp ReactionRunner.cpp PreprocessRxn.cpp SanitizeRxn.cpp
              PNGParser.cpp CDXMLParser.cpp
                    Enumerate/Enumerate.cpp
                    Enumerate/EnumerationPickler.cpp
                    Enumerate/EvenSamplePairs.cpp
              LINK_LIBRARIES
              FilterCatalog Fingerprints DataStructs Depictor
              FileParsers SubstructMatch ChemTransforms GraphMol)
target_compile_definitions(ChemReactions PRIVATE RDKIT_CHEMREACTIONS_BUILD)

rdkit_headers(Reaction.h
              ReactionParser.h
              ReactionPickler.h
              ReactionFingerprints.h
              ReactionUtils.h
              ReactionRunner.h
              PreprocessRxn.h
              SanitizeRxn.h
              DEST GraphMol/ChemReactions)

rdkit_headers(Enumerate/Enumerate.h
              Enumerate/EnumerateBase.h
              Enumerate/EnumerateTypes.h
              Enumerate/EnumerationPickler.h
              Enumerate/EnumerationStrategyBase.h
              Enumerate/CartesianProduct.h
              Enumerate/RandomSample.h
              Enumerate/RandomSampleAllBBs.h
              DEST GraphMol/ChemReactions/Enumerate)

rdkit_catch_test(testReaction testReaction.cpp LINK_LIBRARIES
 ChemReactions )

rdkit_catch_test(testReactionFingerprints testReactionFingerprints.cpp LINK_LIBRARIES
ChemReactions )

rdkit_catch_test(testEnumeration Enumerate/testEnumerate.cpp LINK_LIBRARIES
ChemReactions  )

rdkit_catch_test(rxnTestCatch catch_tests.cpp LINK_LIBRARIES ChemReactions )

if(RDK_BUILD_BOOST_PYTHON_WRAPPERS)
add_subdirectory(Wrap)
endif()

if(RDK_BUILD_NANOBIND_WRAPPERS)
  add_subdirectory(nbWrap)
endif()
