rdkit_python_extension(rdArrowSubstructLibrary
                       rdArrowSubstructLibrary.cpp
                       DEST Chem
                       LINK_LIBRARIES
                       ArrowSubstructLibrary)

add_pytest(pyArrowSubstructLibrary ${CMAKE_CURRENT_SOURCE_DIR}/testArrowSubstructLibrary.py)
