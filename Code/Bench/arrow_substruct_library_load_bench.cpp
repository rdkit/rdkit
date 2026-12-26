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
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

using namespace RDKit;

namespace {

constexpr unsigned int defaultRepeats = 3;
constexpr unsigned int defaultMaxThreads = 8;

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

ArrowSubstructLibrary makeLibrary() {
  ArrowSubstructLibraryOptions options;
  options.keyColumns = {"_Name"};
  return ArrowSubstructLibrary(options);
}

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
  v2::FileParsers::MultithreadedMolSupplier::Parameters params;
  params.numWriterThreads = numThreads;
  // larger than the default so that the threads don't wait for each other
  params.sizeInputQueue = 100;
  params.sizeOutputQueue = 100;
  v2::FileParsers::MultithreadedSmilesMolSupplier suppl(
      new std::istringstream(text), true, params, getParseParams());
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

struct Benchmark {
  std::string name;
  unsigned int numThreads;
  std::function<ArrowSubstructLibrary()> load;
  std::vector<double> seconds;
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
         "multi-threaded supplier.\n"
      << "Each line of the input has a SMILES and a name, without a title "
         "line.\n"
      << "Defaults: " << defaultRepeats << " " << defaultMaxThreads
      << " $RDBASE/Regress/Data/znp.50k.smi.gz\n";
}

void run(unsigned int repeats, unsigned int maxThreads,
         const std::string &path) {
  const auto text = readFile(path);

  std::vector<Benchmark> benchmarks;
  benchmarks.push_back({"standard", 1, [&] { return loadStandard(text); }, {}});
  for (const auto addInWorkers : {false, true}) {
    for (auto numThreads = 1u; numThreads <= maxThreads; numThreads *= 2) {
      benchmarks.push_back({addInWorkers ? "mt-parse+add" : "mt-parse",
                            numThreads,
                            [&text, numThreads, addInWorkers] {
                              return loadMultithreaded(text, numThreads,
                                                       addInWorkers);
                            },
                            {}});
    }
  }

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
    }
  }

  const auto reference = median(benchmarks.front().seconds);
  std::cout << "molecules: " << numMols << ", repeats: " << repeats
            << ", hardware threads: " << std::thread::hardware_concurrency()
            << "\n\n"
            << std::left << std::setw(14) << "method" << std::right
            << std::setw(8) << "threads" << std::setw(12) << "median (s)"
            << std::setw(10) << "min (s)" << std::setw(10) << "mols/s"
            << std::setw(10) << "speedup" << "\n"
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
  std::cout << "\nthreads is the number of threads parsing molecules, the "
               "multi-threaded supplier also\nuses one to read the file. "
               "speedup is relative to the standard load.\n";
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
