//
// Copyright (C) David Cosgrove 2024.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>

#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/RDKitFPGenerator.h>
#include <GraphMol/SubstructLibrary/SubstructLibrary.h>
#include <GraphMol/SynthonSpaceSearch/SynthonSpace.h>
#include <GraphMol/SynthonSpaceSearch/SynthonSpaceHitSet.h>
#include <GraphMol/SynthonSpaceSearch/SearchResults.h>
#include <GraphMol/SynthonSpaceSearch/SynthonSpaceSearch_details.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>

#include <catch2/catch_all.hpp>

using namespace RDKit;
using namespace RDKit::SynthonSpaceSearch;

using namespace RDKit::SynthonSpaceSearch::details;

const char *rdbase = getenv("RDBASE");

TEST_CASE("Large synthon space search counts") {
  constexpr size_t roleSize = 1024;
  const std::vector<std::string> synthons = {"O=C(NC1COC1)[1*]",
                                             "O=C(Nc1c(CN[1*])cc[s]1)[2*]",
                                             "FC(Oc(cc1)cnc1[2*])F"};
  std::stringstream input;
  input << "SMILES\tsynton_id\tsynton#\treaction_id\n";
  for (size_t role = 0; role < synthons.size(); ++role) {
    for (size_t i = 0; i < roleSize; ++i) {
      input << synthons[role] << "\ta\t" << role << "\turea\n";
    }
  }

  SynthonSpace space;
  bool cancelled = false;
  space.readStream(input, cancelled);
  REQUIRE_FALSE(cancelled);
  CHECK(space.getNumProducts() == (std::uint64_t{1} << 30));

  SynthonSpaceSearchParams params;
  params.buildHits = false;
  params.similarityCutoff = 0.0;
  params.fragSimilarityAdjuster = 0.0;
  const auto query = "C"_smiles;
  const auto substructure = space.substructureSearch(*"C"_smarts, {}, params);
  CHECK(substructure.getMaxNumResults() == (std::uint64_t{3} << 30));

  const std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGen(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
  const auto similarity = space.fingerprintSearch(*query, *fpGen, params);
  CHECK(similarity.getMaxNumResults() == (std::uint64_t{3} << 30));
}

TEST_CASE("Synthon candidate counts saturate at the 64-bit limit") {
  SynthonSet reaction("large");
  for (int role = 0; role < 6; ++role) {
    reaction.addSynthon(role, nullptr, "a");
  }
  std::vector<std::vector<size_t>> candidates(6, std::vector<size_t>(2048, 0));
  const auto maximum = std::numeric_limits<std::uint64_t>::max();
  CHECK(SynthonSpaceHitSet(reaction, candidates, {}).numHits == maximum);
  candidates.back().clear();
  CHECK(SynthonSpaceHitSet(reaction, candidates, {}).numHits == 0);
  for (int role = 0; role < 6; ++role) {
    while (reaction.getSynthons()[role].size() < 2048) {
      reaction.addSynthon(role, nullptr, "a");
    }
  }
  CHECK(reaction.getNumProducts() == maximum);

  SearchResults first({}, nullptr, maximum - 1, false, false);
  SearchResults second({}, nullptr, 2, false, false);
  first.mergeResults(second);
  CHECK(first.getMaxNumResults() == maximum);
}

TEST_CASE("Pagination handles hit limits beyond signed range") {
  REQUIRE(rdbase);
  SynthonSpace space;
  bool cancelled = false;
  space.readTextFile(
      std::string(rdbase) +
          "/Code/GraphMol/SynthonSpaceSearch/data/amide_space.txt",
      cancelled);
  REQUIRE_FALSE(cancelled);
  auto query = "c1ccccc1C(=O)N1CCCC1"_smiles;
  const std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGen(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
  SynthonSpaceSearchParams params;
  params.hitStart = 1;
  params.toTryChunkSize = 1;
  params.similarityCutoff = 0.0;
  params.fragSimilarityAdjuster = 0.0;
  params.approxSimilarityAdjuster = 1.0;
  params.maxHits = -1;
  const auto expectedSimilarity =
      space.fingerprintSearch(*query, *fpGen, params);
  const auto expectedSubstructure =
      space.substructureSearch(*"C"_smarts, {}, params);
  REQUIRE_FALSE(expectedSimilarity.getHitMolecules().empty());
  REQUIRE_FALSE(expectedSubstructure.getHitMolecules().empty());

  params.maxHits = std::numeric_limits<std::int64_t>::max();
  params.timeOut = std::numeric_limits<std::uint64_t>::max();
  const auto similarity = space.fingerprintSearch(*query, *fpGen, params);
  const auto substructure = space.substructureSearch(*"C"_smarts, {}, params);
  CHECK(similarity.getHitMolecules().size() ==
        expectedSimilarity.getHitMolecules().size());
  CHECK(substructure.getHitMolecules().size() ==
        expectedSubstructure.getHitMolecules().size());
}

std::map<std::string, std::unique_ptr<ExplicitBitVect>> getFingerprints(
    const std::string &molFilename,
    std::map<std::string, std::unique_ptr<RWMol>> &mols,
    const std::unique_ptr<FingerprintGenerator<std::uint64_t>> &fpGen) {
  v2::FileParsers::SmilesMolSupplierParams fileparams;
  fileparams.titleLine = false;
  v2::FileParsers::SmilesMolSupplier suppl(molFilename, fileparams);
  std::map<std::string, std::unique_ptr<ExplicitBitVect>> fps;
  while (!suppl.atEnd()) {
    auto mol = suppl.next();
    auto fp = fpGen->getFingerprint(*mol);
    fps.insert(std::make_pair(
        mol->getProp<std::string>(common_properties::_Name), fp));
    auto molName = mol->getProp<std::string>(common_properties::_Name);
    mols.insert(std::make_pair(molName, mol.release()));
  }

  return fps;
}

std::set<std::string> bruteForceSearch(
    std::map<std::string, std::unique_ptr<ExplicitBitVect>> &fps,
    const ROMol &queryMol, const double simCutoff,
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> &fpGen) {
  const auto queryFP =
      std::unique_ptr<ExplicitBitVect>(fpGen->getFingerprint(queryMol));
  std::set<std::string> fullSmi;
  std::set<std::string> names;
  for (auto &it : fps) {
    if (auto sim = TanimotoSimilarity(*it.second, *queryFP); sim >= simCutoff) {
      names.insert(it.first);
    }
  }
  return names;
}

TEST_CASE("FP Small tests") {
  REQUIRE(rdbase);
  std::string fName(rdbase);
  std::string fullRoot(fName + "/Code/GraphMol/SynthonSpaceSearch/data/");
  std::vector<std::string> libNames{
      fullRoot + "amide_space.txt",
      fullRoot + "triazole_space.txt",
      fullRoot + "urea_space.txt",
  };

  std::vector<std::string> enumLibNames{
      fullRoot + "amide_space_enum.smi",
      fullRoot + "triazole_space_enum.smi",
      fullRoot + "urea_space_enum.smi",
  };
  std::vector<std::string> querySmis{
      "c1ccccc1C(=O)N1CCCC1",
      "CC1CCN(c2nnc(CO)n2C2CCCC2)C1",
      "C[C@@H]1CC(NC(=O)NC2COC2)CN(C(=O)c2nccnc2F)C1",
  };

  std::vector<size_t> expNumHits{2, 4, 4};

  for (size_t i = 0; i < libNames.size(); i++) {
    SynthonSpace synthonspace;
    bool cancelled = false;
    synthonspace.readTextFile(libNames[i], cancelled);
    SynthonSpaceSearchParams params;
    params.randomSeed = 1;
    params.approxSimilarityAdjuster = 0.2;
    params.numThreads = 1;
    auto queryMol = v2::SmilesParse::MolFromSmiles(querySmis[i]);
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGen(
        MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
    synthonspace.buildSynthonFingerprints(*fpGen);
    auto results = synthonspace.fingerprintSearch(*queryMol, *fpGen, params);
    CHECK(results.getHitMolecules().size() == expNumHits[i]);
    std::set<std::string> resSmis;
    for (const auto &r : results.getHitMolecules()) {
      resSmis.insert(MolToSmiles(*r));
    }

    // test with callback version
    std::set<std::string> cbSmis;
    auto cb = [&cbSmis](const std::vector<std::unique_ptr<ROMol>> &results) {
      for (const auto &r : results) {
        cbSmis.insert(MolToSmiles(*r));
      }
      return false;
    };
    synthonspace.fingerprintSearch(*queryMol, *fpGen, cb, params);
    CHECK(resSmis == cbSmis);

    // Do the enumerated library, just to check
    std::map<std::string, std::unique_ptr<RWMol>> mols;
    auto fps = getFingerprints(enumLibNames[i], mols, fpGen);
    auto names =
        bruteForceSearch(fps, *queryMol, params.similarityCutoff, fpGen);
    std::set<std::string> fullSmis;
    for (const auto &r : names) {
      fullSmis.insert(MolToSmiles(*mols[r]));
    }
    CHECK(resSmis == fullSmis);
  }
}

TEST_CASE("Direct Morgan fragment pooling preserves search results") {
  REQUIRE(rdbase);
  const std::string file =
      std::string(rdbase) +
      "/Code/GraphMol/SynthonSpaceSearch/data/urea_space.txt";
  SynthonSpace space;
  bool cancelled = false;
  space.readTextFile(file, cancelled);
  REQUIRE_FALSE(cancelled);

  // The custom generator computes the same invariants and takes the
  // canonical-SMILES preparation path.
  struct ReferenceInvariants : MorganFingerprint::MorganAtomInvGenerator {};
  ReferenceInvariants invariants;
  auto options = MorganFingerprint::MorganArguments{};
  options.d_radius = 2;
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> reference(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(options,
                                                           &invariants));
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> direct(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(options));
  REQUIRE(reference->infoString() == direct->infoString());
  space.buildSynthonFingerprints(*direct);

  const auto query = "C[C@@H]1CC(NC(=O)NC2COC2)CN(C(=O)c2nccnc2F)C1"_smiles;
  SynthonSpaceSearchParams params;
  params.randomSeed = 1;
  params.approxSimilarityAdjuster = 0.2;
  params.numThreads = 1;
  const auto expected = space.fingerprintSearch(*query, *reference, params);
  const auto actual = space.fingerprintSearch(*query, *direct, params);
  CHECK(actual.getMaxNumResults() == expected.getMaxNumResults());
  const auto &expectedHits = expected.getHitMolecules();
  const auto &actualHits = actual.getHitMolecules();
  REQUIRE(expectedHits.size() == 4);
  REQUIRE(actualHits.size() == expectedHits.size());
  for (size_t i = 0; i < actualHits.size(); ++i) {
    CHECK(actualHits[i]->getProp<std::string>(common_properties::_Name) ==
          expectedHits[i]->getProp<std::string>(common_properties::_Name));
    CHECK(actualHits[i]->getProp<double>("Similarity") ==
          expectedHits[i]->getProp<double>("Similarity"));
  }
}

TEST_CASE("FP Binary File") {
  REQUIRE(rdbase);
  std::string fName(rdbase);
  SynthonSpace synthonspace;
  std::string libName =
      fName + "/Code/GraphMol/SynthonSpaceSearch/data/idorsia_toy_space_a.spc";
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGen(
      RDKitFP::getRDKitFPGenerator<std::uint64_t>());
  SearchResults results;
  auto queryMol = "O=C(Nc1c(CNC=O)cc[s]1)c1nccnc1"_smiles;
  SynthonSpaceSearchParams params;
  double referenceBestSimilarity = -1.0;
  for (auto numThreads : std::vector<int>{1, 2, -1}) {
    synthonspace.readDBFile(libName, numThreads);
    params.numThreads = numThreads;
    CHECK_NOTHROW(
        results = synthonspace.fingerprintSearch(*queryMol, *fpGen, params));
    CHECK(results.getHitMolecules().size() == 4);
    CHECK(results.getMaxNumResults() == 420);
    REQUIRE(results.getBestHit());
    const auto bestSimilarity =
        results.getBestHit()->getProp<double>("Similarity");
    if (numThreads == 1) {
      referenceBestSimilarity = bestSimilarity;
    } else {
      CHECK(bestSimilarity == referenceBestSimilarity);
    }
    for (const auto &hit : results.getHitMolecules()) {
      CHECK(hit->getProp<double>("Similarity") <= bestSimilarity);
    }
  }

  // Make sure it rejects the wrong sort of fingerprint.
  synthonspace.readDBFile(libName);
  fpGen.reset(MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
  CHECK_THROWS(results = synthonspace.fingerprintSearch(*queryMol, *fpGen));
}

TEST_CASE("Missing exact match") {
  REQUIRE(rdbase);
  std::string fName(rdbase);
  SynthonSpace synthonspace;
  std::string libName =
      fName + "/Code/GraphMol/SynthonSpaceSearch/data/missing_hit.txt";
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGen(
      RDKitFP::getRDKitFPGenerator<std::uint64_t>());
  SearchResults results;
  auto queryMol =
      "N#Cc1ccc(C(=O)Cn2cc(-c3cn[nH]c3-c3nc4ccccc4[nH]3)nn2)s1"_smiles;
  bool cancelled = false;
  synthonspace.readTextFile(libName, cancelled);
  synthonspace.buildSynthonFingerprints(*fpGen);
  CHECK_NOTHROW(results = synthonspace.fingerprintSearch(*queryMol, *fpGen));
  CHECK(results.getHitMolecules().size() == 1);
  CHECK(results.getHitMolecules()[0]->getProp<double>("Similarity") == 1.0);
}

TEST_CASE("Hit Filters") {
  REQUIRE(rdbase);
  std::string fName(rdbase);
  SynthonSpace synthonspace;
  std::string libName =
      fName + "/Code/GraphMol/SynthonSpaceSearch/data/idorsia_toy_space_a.spc";
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGen(
      RDKitFP::getRDKitFPGenerator<std::uint64_t>());
  SearchResults results;
  auto queryMol = "CCNC(=O)Cc1cncc(CCOC2c3ccccc3CC2)c1"_smiles;
  SynthonSpaceSearchParams params;
  params.similarityCutoff = 0.45;
  synthonspace.readDBFile(libName);
  results = synthonspace.fingerprintSearch(*queryMol, *fpGen, params);
  CHECK(results.getHitMolecules().size() == 18);

  {
    SynthonSpaceSearchParams params;
    params.minHitHeavyAtoms = 28;
    params.similarityCutoff = 0.45;
    params.approxSimilarityAdjuster = 0.1;
    results = synthonspace.fingerprintSearch(*queryMol, *fpGen, params);
    CHECK(results.getHitMolecules().size() == 13);
    params.maxHitHeavyAtoms = 29;
    results = synthonspace.fingerprintSearch(*queryMol, *fpGen, params);
    CHECK(results.getHitMolecules().size() == 12);
    for (const auto &r : results.getHitMolecules()) {
      auto numHeavies = Descriptors::calcNumHeavyAtoms(*r);
      CHECK((numHeavies == 28 || numHeavies == 29));
    }
  }
  {
    SynthonSpaceSearchParams params;
    params.similarityCutoff = 0.45;
    params.minHitMolWt = 375.0;
    results = synthonspace.fingerprintSearch(*queryMol, *fpGen, params);
    CHECK(results.getHitMolecules().size() == 13);
    params.maxHitMolWt = 390.0;
    results = synthonspace.fingerprintSearch(*queryMol, *fpGen, params);
    CHECK(results.getHitMolecules().size() == 4);
    for (const auto &r : results.getHitMolecules()) {
      auto molWt = Descriptors::calcExactMW(*r);
      CHECK((molWt >= 375.0 || molWt <= 390.0));
    }
  }
  {
    SynthonSpaceSearchParams params;
    params.similarityCutoff = 0.45;
    params.approxSimilarityAdjuster = 0.2;
    params.fragSimilarityAdjuster = 0.2;
    // The brute force search for this query gives 210 hits.  It's the
    // fragSimilarityAdjuster that does the damage.  Setting it to 0.4
    // gets all the hits at the expense of pretty much a full
    // enumerated search.
    auto chiralQuery = "Cc1nccn1CCc1ccsc1COO[C@@H]1CCC[C@H](N)C1"_smiles;
    results = synthonspace.fingerprintSearch(*chiralQuery, *fpGen, params);
    CHECK(results.getHitMolecules().size() == 92);
    params.minHitChiralAtoms = 1;
    results = synthonspace.fingerprintSearch(*chiralQuery, *fpGen, params);
    CHECK(results.getHitMolecules().size() == 74);
    params.maxHitChiralAtoms = 1;
    results = synthonspace.fingerprintSearch(*chiralQuery, *fpGen, params);
    CHECK(results.getHitMolecules().size() == 17);
    for (const auto &r : results.getHitMolecules()) {
      auto numChiralAtoms = details::countChiralAtoms(*r);
      CHECK((numChiralAtoms >= 1 && numChiralAtoms <= 1));
    }
  }
}

TEST_CASE("FP Best Hit Found") {
  REQUIRE(rdbase);
  std::string fName(rdbase);
  SynthonSpace synthonspace;
  std::string libName =
      fName + "/Code/GraphMol/SynthonSpaceSearch/data/idorsia_toy_space_a.spc";
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGen(
      RDKitFP::getRDKitFPGenerator<std::uint64_t>());
  SearchResults results;
  auto queryMol = "O=C(Nc1c(CNC=O)cc[s]1)c1nccnc1"_smiles;
  SynthonSpaceSearchParams params;
  params.similarityCutoff = 0.8;
  // We need particularly generous leeway on the fragment and approx
  // similarities to get a close miss for the test.
  params.approxSimilarityAdjuster = 0.4;
  params.fragSimilarityAdjuster = 0.4;
  synthonspace.readDBFile(libName);
  CHECK_NOTHROW(results =
                    synthonspace.fingerprintSearch(*queryMol, *fpGen, params));
  CHECK(results.getHitMolecules().empty());
  auto &bestHit = results.getBestHit();
  REQUIRE(bestHit);
  CHECK_NOTHROW(bestHit->getProp<std::string>(common_properties::_Name));
  CHECK(bestHit->getProp<double>("Similarity") < 0.8);
}

unsigned int countFileLines(const std::string &filename) {
  std::ifstream ifs(filename.c_str());
  ifs.unsetf(std::ios_base::skipws);
  unsigned int numLines = std::count(std::istream_iterator<char>(ifs),
                                     std::istream_iterator<char>(), '\n');
  ifs.close();
  return numLines;
}

TEST_CASE("FP Write Possible Hits") {
  REQUIRE(rdbase);
  std::string fName(rdbase);
  SynthonSpace synthonspace;
  std::string libName =
      fName + "/Code/GraphMol/SynthonSpaceSearch/data/idorsia_toy_space_a.spc";
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGen(
      RDKitFP::getRDKitFPGenerator<std::uint64_t>());

  auto queryMol = "O=C(Nc1c(CNC=O)cc[s]1)c1nccnc1"_smiles;
  synthonspace.readDBFile(libName, 1);
  SynthonSpaceSearchParams params;
  params.numThreads = 1;
  params.possibleHitsFile = "fp_poss_hits_1.txt";
  params.writePossibleHitsAndStop = true;
  SearchResults results;
  CHECK_NOTHROW(results =
                    synthonspace.fingerprintSearch(*queryMol, *fpGen, params));
  CHECK(results.getHitMolecules().size() == 0);
  CHECK(results.getMaxNumResults() == 420);
  CHECK(countFileLines("fp_poss_hits_1.txt") == 400);

  auto newResults =
      synthonspace.fingerprintSearch(*queryMol, *fpGen, params, 0);
  // Note that there are a lot more hits here than in test "FP Binary File",
  // where the search is the same, because the default approxSimilarityAdjuster
  // of 0.1 screens loads out.  It isn't applied here.
  CHECK(newResults.getHitMolecules().size() == 92);
  CHECK_THAT(newResults.getHitMolecules()[0]->getProp<double>("Similarity"),
             Catch::Matchers::WithinAbs(0.751, 0.001));
  CHECK_THAT(newResults.getHitMolecules()[91]->getProp<double>("Similarity"),
             Catch::Matchers::WithinAbs(0.5, 0.001));
  std::remove("fp_poss_hits_1.txt");
}
