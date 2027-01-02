add_executable(bench EXCLUDE_FROM_ALL bench_common.cpp
  bitops.cpp
  descriptors.cpp
  fingerprint.cpp
  meta.cpp
  mol.cpp
  molops.cpp
  pickle.cpp
  ringinfo.cpp
  smiles.cpp
  stereo.cpp
  substruct_match.cpp
  electrostatic_potential.cpp
)
target_link_libraries(bench rdkitCatch
  CIPLabeler
  DataStructs
  Descriptors
  Fingerprints
  SmilesParse
  ElectrostaticPotential  ${TBB_DEP}
)

add_executable(ringinfo_memory_bench EXCLUDE_FROM_ALL
  ringinfo_memory_bench.cpp
)
target_link_libraries(ringinfo_memory_bench SmilesParse)

add_executable(smiles_pipeline_bench EXCLUDE_FROM_ALL
  smiles_pipeline_135k_bench.cpp
)
target_link_libraries(smiles_pipeline_bench SmilesParse)

if(RDK_BUILD_ARROW_SUPPORT AND RDK_BUILD_THREADSAFE_SSS AND RDK_USE_BOOST_IOSTREAMS)
  add_executable(arrow_substruct_library_load_bench EXCLUDE_FROM_ALL
    arrow_substruct_library_load_bench.cpp
  )
  target_link_libraries(arrow_substruct_library_load_bench
    ArrowSubstructLibrary
    FileParsers
    SmilesParse
    RDStreams
  )
endif()

if(RDK_BUILD_INCHI_SUPPORT)
  target_link_libraries(bench RDInchiLib)
  target_sources(bench PRIVATE inchi.cpp)
endif(RDK_BUILD_INCHI_SUPPORT)

if(RDK_BUILD_CPP_TESTS)
  # add a fast version of the benchmarks to the default unit tests
  # to protect the benchmarks from bit-rot
  add_test(
    NAME quickbench
    COMMAND bench --benchmark-samples 1 --benchmark-warmup-time 0
  )
  
  # ctest does not automatically build test executables
  # so, like with other unit tests in this repo, we need to manually
  # build the target before running ctest. This usually gets done with
  # an `all` or an `install` build. We re-add bench to he `all` group
  # to keep it similar to the other unit tests
  set_target_properties(bench PROPERTIES EXCLUDE_FROM_ALL FALSE)
endif(RDK_BUILD_CPP_TESTS)
