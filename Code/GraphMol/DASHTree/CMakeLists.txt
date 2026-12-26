if(RDK_USE_BOOST_IOSTREAMS AND NOT RDK_BIG_ENDIAN)

rdkit_library(DASHTree
              AtomFeatures.cpp DASHTree.cpp Charges.cpp
              LINK_LIBRARIES GraphMol RDGeneral)
target_compile_definitions(DASHTree PRIVATE RDKIT_DASHTREE_BUILD)

rdkit_headers(DASHTree.h DEST GraphMol/DASHTree)

# the tree the tests and GetDASHTree() use by default, too large for the repo.
# For a build without network access, turn the option off. The tests that need
# the tree then skip, and GetDASHTree() downloads the tree on first use
option(RDK_INSTALL_DASH_TREE "download the initial_test DASH tree into Data/DASHTree" ON)
set(dashTree "${RDKit_DataDir}/DASHTree/initial_test.dash")
set(dashTreeMD5 "3dc6a5c2f221e7a3be2edea1b38518b3")
# the tests use the file if it is there, so an older tree or the empty file of
# a failed download must go, whatever the option says
if(EXISTS "${dashTree}")
  file(MD5 "${dashTree}" foundMD5)
  if(NOT foundMD5 STREQUAL dashTreeMD5)
    message(STATUS "Removing ${dashTree}: its MD5 is not ${dashTreeMD5}")
    file(REMOVE "${dashTree}")
  endif()
endif()
if(RDK_INSTALL_DASH_TREE AND NOT EXISTS "${dashTree}")
  # a download that fails stops with the partial file, which no test reads
  downloadAndCheckMD5("https://raw.githubusercontent.com/MTLehner/dash-trees/v1/initial_test.dash"
                      "${dashTree}.part" "${dashTreeMD5}")
  file(RENAME "${dashTree}.part" "${dashTree}")
endif()

rdkit_catch_test(dashTreeCatchTest catch_tests.cpp
                 LINK_LIBRARIES DASHTree SmilesParse)

if(RDK_BUILD_BOOST_PYTHON_WRAPPERS)
  add_subdirectory(Wrap)
endif()

if(RDK_BUILD_NANOBIND_WRAPPERS)
  add_subdirectory(nbWrap)
endif()

else()
message("The DASHTree module needs boost::iostreams and a little-endian host, so it is not built.")
endif()
