remove_definitions(-DRDKIT_DESCRIPTORS_BUILD)
set(wrapSources rdMolDescriptors.cpp)
list(APPEND wrapSources NormalizedDescriptors.cpp)

rdkit_nanobind_extension(rdMolDescriptors ${wrapSources}
                         DEST Chem
                         LINK_LIBRARIES Descriptors Fingerprints)

add_pytest(pyMolDescriptors ${CMAKE_CURRENT_SOURCE_DIR}/../Wrap/testMolDescriptors.py)
add_pytest(pyMolDescriptors3D ${CMAKE_CURRENT_SOURCE_DIR}/../Wrap/test3D.py)

target_compile_definitions(rdMolDescriptors PRIVATE
                             RDK_BUILD_NORMALIZED_DESCRIPTORS)
add_pytest(pyNormalizedDescriptors
             ${CMAKE_CURRENT_SOURCE_DIR}/../Wrap/testNormalizedDescriptors.py)

