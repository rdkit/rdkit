# RDKit Benchmarks

To run:

```bash
mkdir build
cd build
cmake ..
cmake --build . --target bench -j "$(nproc)"
# see `./Code/Bench/bench --help` for options
export RDBASE=".."
./Code/Bench/bench
```

## Loading an ArrowSubstructLibrary

This is a separate program since it takes a few minutes to run. It compares
building a library using a standard supplier with using a multi-threaded one. It
also shows how much time is needed to sort the molecules by number of heavy atoms
while loading them, both with and without needing a temporary file. This requires
a build with `-DRDK_BUILD_ARROW_SUPPORT=ON`:

```bash
cmake --build . --target arrow_substruct_library_load_bench -j "$(nproc)"
# arguments (all optional): repeats, maximum number of threads, input file
./Code/Bench/arrow_substruct_library_load_bench 3 8
```
