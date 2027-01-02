//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

// Measures how long it takes to build an ArrowSubstructLibrary from a gzipped
// SMILES file and how much using a MultithreadedMolSupplier helps with that.
//
// There are three ways of loading the file:
//   standard:     a normal SmilesMolSupplier, everything is done in one thread
//   mt-parse:     a multi-threaded supplier which is used like a normal one:
//   the
//                 molecules are parsed in parallel, but the main thread adds
//                 them to the library
//   mt-parse+add: the molecules are parsed in parallel and each one is added to
//                 the library by the thread which parsed it
// Comparing the last two shows how much of the improvement comes from the
// supplier itself and how much is from adding the molecules in parallel.
//
// It also measures what it costs to sort the molecules by number of heavy atoms
// while loading them. buildSortedArrowSubstructLibrary() creates a file, so
// this is compared to an unsorted load which does the same thing:
//   unsorted:     mt-parse+add, then write the library to a file and open that
//   sorted:       a sorted load where all of the data fit in the buffer
//   sorted-spill: a sorted load where the buffer is too small for the data, so
//                 a temporary file is needed. This is what happens with large
//                 data sets.
// These all use the maximum number of threads. The files are written to the
// system's temporary directory and are not explicitly synced to disk, so the
// results depend on the size of the input and the amount of free memory.
//
// The file is decompressed into memory before starting, so the results do not
// include the time required for that.

#include <GraphMol/ArrowSubstructLibrary/ArrowSubstructLibrary.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/FileParsers/MultithreadedSmilesMolSupplier.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <RDGeneral/RDLog.h>
#include <RDStreams/streams.h>

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <thread>
#include <vector>

using namespace RDKit;

namespace {

constexpr unsigned int defaultRepeats = 3;
constexpr unsigned int defaultMaxThreads = 8;
// how many times the buffer has to be written when testing sorting with a
// temporary file. This is approximate.
constexpr size_t numSpills = 10;

std::string defaultInputPath() {
  const auto *rdbase = std::getenv("RDBASE");
  if (!rdbase) {
    throw std::runtime_error("RDBASE is required to locate the default input");
  }
  return std::string(rdbase) + "/Regress/Data/znp.50k.smi.gz";
}

// The suppliers all read from memory: the standard supplier needs to be able to
// move around in its input, which isn't possible with a gzstream
std::string readFile(const std::string &path) {
  if (!std::filesystem::is_regular_file(path)) {
    throw std::runtime_error("cannot open input: " + path);
  }
  gzstream input(path);
  std::ostringstream res;
  res << input.rdbuf();
  return res.str();
}

// the file has a SMILES and a name on each line and no title line
v2::FileParsers::SmilesMolSupplierParams getParseParams() {
  v2::FileParsers::SmilesMolSupplierParams res;
  res.delimiter = " \t";
  res.titleLine = false;
  return res;
}

ArrowSubstructLibraryOptions getLibraryOptions() {
  ArrowSubstructLibraryOptions res;
  res.keyColumns = {"_Name"};
  return res;
}

ArrowSubstructLibrary makeLibrary() {
  return ArrowSubstructLibrary(getLibraryOptions());
}

v2::FileParsers::MultithreadedMolSupplier::Parameters getThreadParams(
    unsigned int numThreads) {
  v2::FileParsers::MultithreadedMolSupplier::Parameters res;
  res.numWriterThreads = numThreads;
  // larger than the default so that the threads don't wait for each other
  res.sizeInputQueue = 100;
  res.sizeOutputQueue = 100;
  return res;
}

// a directory which is removed, along with its contents, when we're done
class TempDir {
 public:
  TempDir() {
    std::random_device rd;
    d_path = std::filesystem::temp_directory_path() /
             ("rdkit_arrow_bench_" + std::to_string(rd()));
    if (!std::filesystem::create_directory(d_path)) {
      throw std::runtime_error("could not create " + d_path.string());
    }
  }
  TempDir(const TempDir &) = delete;
  TempDir &operator=(const TempDir &) = delete;
  ~TempDir() {
    std::error_code ec;
    std::filesystem::remove_all(d_path, ec);
  }
  std::string filename(const std::string &name) const {
    return (d_path / name).string();
  }

 private:
  std::filesystem::path d_path;
};

ArrowSubstructLibrary loadStandard(const std::string &text) {
  auto lib = makeLibrary();
  v2::FileParsers::SmilesMolSupplier suppl(new std::istringstream(text), true,
                                           getParseParams());
  while (!suppl.atEnd()) {
    // null for molecules which could not be parsed
    if (const auto mol = suppl.next()) {
      lib.addMol(*mol);
    }
  }
  return lib;
}

ArrowSubstructLibrary loadMultithreaded(const std::string &text,
                                        unsigned int numThreads,
                                        bool addInWorkers) {
  auto lib = makeLibrary();
  v2::FileParsers::MultithreadedSmilesMolSupplier suppl(
      new std::istringstream(text), true, getThreadParams(numThreads),
      getParseParams());
  if (addInWorkers) {
    // this is called by the thread which parsed the molecule
    suppl.setWriteCallback([&lib](RWMol &mol, const std::string &,
                                  unsigned int) { lib.addMol(mol); });
  }
  // even if there's nothing to do here we still have to empty the output queue
  while (!suppl.atEnd()) {
    const auto mol = suppl.next();
    if (mol && !addInWorkers) {
      lib.addMol(*mol);
    }
  }
  return lib;
}

ArrowSubstructLibrary loadUnsortedFile(const std::string &text,
                                       unsigned int numThreads,
                                       const std::string &filename) {
  loadMultithreaded(text, numThreads, true)
      .writeFile(filename, ArrowSubstructLibrary::FileFormat::ArrowIPC);
  return ArrowSubstructLibrary::fromFile(filename);
}

ArrowSubstructLibrary loadSorted(const std::string &text,
                                 unsigned int numThreads,
                                 const std::string &filename,
                                 size_t maxBufferSize) {
  ArrowSubstructLibrarySortParameters params;
  params.maxBufferSize = maxBufferSize;
  if (numThreads == 1) {
    params.numThreads = 1;
    v2::FileParsers::SmilesMolSupplier suppl(new std::istringstream(text), true,
                                             getParseParams());
    return buildSortedArrowSubstructLibrary(suppl, filename,
                                            getLibraryOptions(), params);
  }
  // Parsing the molecules and generating the data for the library are done by
  // different threads here. Split them up so that the total number is the same
  // as for the other methods; parsing is the faster of the two.
  const auto numParseThreads = (numThreads + 1) / 3;
  params.numThreads = static_cast<int>(numThreads - numParseThreads);
  v2::FileParsers::MultithreadedSmilesMolSupplier suppl(
      new std::istringstream(text), true, getThreadParams(numParseThreads),
      getParseParams());
  return buildSortedArrowSubstructLibrary(suppl, filename, getLibraryOptions(),
                                          params);
}

bool isSorted(const ArrowSubstructLibrary &lib) {
  return std::ranges::is_sorted(
      lib, {}, [](const auto &mol) { return mol->getNumHeavyAtoms(); });
}

struct Benchmark {
  std::string name;
  unsigned int numThreads;
  std::function<ArrowSubstructLibrary()> load;
  bool sorted = false;
  std::vector<double> seconds = {};
};

double median(std::vector<double> values) {
  std::ranges::sort(values);
  const auto mid = values.size() / 2;
  return values.size() % 2 ? values[mid] : (values[mid - 1] + values[mid]) / 2;
}

unsigned int parseCount(std::string_view text) {
  unsigned int res = 0;
  const auto end = text.data() + text.size();
  const auto [ptr, ec] = std::from_chars(text.data(), end, res);
  if (ec != std::errc() || ptr != end || !res) {
    throw std::invalid_argument("expected a positive integer, got: " +
                                std::string(text));
  }
  return res;
}

void printUsage(const char *program) {
  std::cerr
      << "Usage: " << program << " [repeats] [max threads] [input.smi.gz]\n"
      << "Times building an ArrowSubstructLibrary with and without a "
         "multi-threaded supplier\nand with and without sorting by number of "
         "heavy atoms.\n"
      << "Each line of the input has a SMILES and a name, without a title "
         "line.\n"
      << "Defaults: " << defaultRepeats << " " << defaultMaxThreads
      << " $RDBASE/Regress/Data/znp.50k.smi.gz\n";
}

// the results are compared to those of the first benchmark
void printResults(std::span<const Benchmark> benchmarks, unsigned int numMols) {
  const auto reference = median(benchmarks.front().seconds);
  std::cout << std::left << std::setw(14) << "method" << std::right
            << std::setw(8) << "threads" << std::setw(12) << "median (s)"
            << std::setw(10) << "min (s)" << std::setw(10) << "mols/s"
            << std::setw(10) << "speedup"
            << "\n"
            << std::fixed;
  for (const auto &benchmark : benchmarks) {
    const auto med = median(benchmark.seconds);
    std::cout << std::left << std::setw(14) << benchmark.name << std::right
              << std::setw(8) << benchmark.numThreads << std::setprecision(2)
              << std::setw(12) << med << std::setw(10)
              << std::ranges::min(benchmark.seconds) << std::setprecision(0)
              << std::setw(10) << numMols / med << std::setprecision(2)
              << std::setw(9) << reference / med << "x\n";
  }
}

void run(unsigned int repeats, unsigned int maxThreads,
         const std::string &path) {
  const auto text = readFile(path);

  std::vector<Benchmark> benchmarks;
  benchmarks.push_back({"standard", 1, [&] { return loadStandard(text); }});
  for (const auto addInWorkers : {false, true}) {
    for (auto numThreads = 1u; numThreads <= maxThreads; numThreads *= 2) {
      benchmarks.push_back({addInWorkers ? "mt-parse+add" : "mt-parse",
                            numThreads, [&text, numThreads, addInWorkers] {
                              return loadMultithreaded(text, numThreads,
                                                       addInWorkers);
                            }});
    }
  }

  // the ones from here on are for the sorting comparison
  const auto firstSortBenchmark = benchmarks.size();
  const TempDir dir;
  const auto filename = dir.filename("library.arrow");
  // this is set below, once we know how much data there is
  size_t spillBufferSize = 0;
  benchmarks.push_back({"unsorted", maxThreads, [&] {
                          return loadUnsortedFile(text, maxThreads, filename);
                        }});
  benchmarks.push_back({"sorted", maxThreads,
                        [&] {
                          return loadSorted(text, maxThreads, filename,
                                            std::numeric_limits<size_t>::max());
                        },
                        true});
  benchmarks.push_back(
      {"sorted-spill", maxThreads,
       [&] { return loadSorted(text, maxThreads, filename, spillBufferSize); },
       true});

  // used to make sure that all of the libraries are equivalent
  const auto query = v2::SmilesParse::MolFromSmarts("c1ccccc1C(=O)N");
  unsigned int numMols = 0;
  unsigned int numMatches = 0;

  // Do one run of everything before starting on the next repeat so that slow
  // changes in the speed of the machine affect all of the benchmarks equally
  for (auto repeat = 0u; repeat < repeats; ++repeat) {
    for (auto &benchmark : benchmarks) {
      const auto start = std::chrono::steady_clock::now();
      const auto lib = benchmark.load();
      const std::chrono::duration<double> elapsed =
          std::chrono::steady_clock::now() - start;
      benchmark.seconds.push_back(elapsed.count());

      if (!lib.size()) {
        throw std::runtime_error("no molecules read from " + path);
      }
      const auto count = lib.countMatches(*query);
      if (!numMols) {
        numMols = lib.size();
        numMatches = count;
      } else if (lib.size() != numMols || count != numMatches) {
        throw std::runtime_error("the libraries are not equivalent");
      }
      // checking this is slow, so only do it once
      if (benchmark.sorted && !repeat && !isSorted(lib)) {
        throw std::runtime_error("the library is not sorted");
      }
      if (!spillBufferSize && std::filesystem::exists(filename)) {
        spillBufferSize = std::max<size_t>(
            std::filesystem::file_size(filename) / numSpills, 1);
      }
    }
  }

  std::cout << "molecules: " << numMols << ", repeats: " << repeats
            << ", hardware threads: " << std::thread::hardware_concurrency()
            << "\n\n";
  const std::span<const Benchmark> all(benchmarks);
  printResults(all.first(firstSortBenchmark), numMols);
  std::cout << "\nthreads is the number of threads parsing molecules, the "
               "multi-threaded supplier also\nuses one to read the file. "
               "speedup is relative to the standard load.\n";

  std::cout << "\nSorting by number of heavy atoms, these all create a file:\n";
  printResults(all.subspan(firstSortBenchmark), numMols);
  std::cout
      << "\nthreads is the total number parsing and processing molecules. "
         "sorted-spill uses a\nbuffer of "
      << std::setprecision(1) << spillBufferSize / 1048576.
      << " MB and a temporary file. speedup is relative to the "
         "unsorted load.\n";
}
}  // namespace

int main(int argc, char *argv[]) {
  if (argc > 4) {
    printUsage(argv[0]);
    return 2;
  }
  try {
    const auto repeats = argc > 1 ? parseCount(argv[1]) : defaultRepeats;
    const auto maxThreads = argc > 2 ? parseCount(argv[2]) : defaultMaxThreads;
    const auto path = argc > 3 ? std::string(argv[3]) : defaultInputPath();
    // we expect a few molecules to fail, no need to hear about it every time
    boost::logging::disable_logs("rdApp.*");
    run(repeats, maxThreads, path);
  } catch (const std::invalid_argument &error) {
    std::cerr << error.what() << '\n';
    printUsage(argv[0]);
    return 2;
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
  return 0;
}
