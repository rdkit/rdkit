remove_definitions(-DRDKIT_ARROWSUBSTRUCTLIBRARY_BUILD)
rdkit_nanobind_extension(rdArrowSubstructLibrary
                         rdArrowSubstructLibrary.cpp
                         DEST Chem
                         LINK_LIBRARIES
                         ArrowSubstructLibrary)

add_pytest(pyArrowSubstructLibrary ${CMAKE_CURRENT_SOURCE_DIR}/../Wrap/testArrowSubstructLibrary.py)
