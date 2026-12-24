remove_definitions(-DRDKIT_ELECTROSTATICPOTENTIAL_BUILD)
rdkit_python_extension(rdElectrostaticPotential
                       rdElectrostaticPotential.cpp
                       DEST Chem
                       LINK_LIBRARIES ElectrostaticPotential)

add_pytest(pyElectrostaticPotential
           ${CMAKE_CURRENT_SOURCE_DIR}/testElectrostaticPotential.py)
