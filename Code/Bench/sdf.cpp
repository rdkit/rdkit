#include <catch2/catch_all.hpp>
#include <filesystem>
#include <string>

#include "bench_common.hpp"

#include <GraphMol/FileParsers/MolSupplier.h>

using namespace RDKit;

TEST_CASE("SDMolSupplier", "[ctab]") {
  const auto *rdbase = std::getenv("RDBASE");
  if (!rdbase) {
    throw std::runtime_error("RDBASE is required to locate Code/Bench/data");
  }
  auto path = std::filesystem::path(rdbase) / "Code" / "Bench" / "data" /
              "mols.1000.sdf";
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("could not open dataset: " + path.string());
  }

  BENCHMARK("SDMolSupplier-sanitizing") {
    auto total_atoms = 0;
    v2::FileParsers::MolFileParserParams params;
    v2::FileParsers::SDMolSupplier sdsup(path.string(), params);
    for (auto &mol : sdsup) {
      REQUIRE(mol);
      total_atoms += mol->getNumAtoms();
    }
    return total_atoms;
  };
  BENCHMARK("SDMolSupplier-non-sanitizing") {
    auto total_atoms = 0;
    v2::FileParsers::MolFileParserParams params;
    params.sanitize = false;
    v2::FileParsers::SDMolSupplier sdsup(path.string(), params);
    for (auto &mol : sdsup) {
      REQUIRE(mol);
      total_atoms += mol->getNumAtoms();
    }
    return total_atoms;
  };
}
