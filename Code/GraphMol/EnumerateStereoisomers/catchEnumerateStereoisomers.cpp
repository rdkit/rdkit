//
// Copyright (C) 2025 David Cosgrove and other RDKit contributors.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <ranges>
#include <unordered_set>
#include <utility>
#include <vector>

#include <GraphMol/CIPLabeler/CIPLabeler.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/EnumerateStereoisomers/EnumerateStereoisomers.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include "GraphMol/Substruct/SubstructMatch.h"

#include "RingSystemFilter.h"

#include <catch2/catch_all.hpp>

using namespace RDKit;
using namespace RDKit::EnumerateStereoisomers;

TEST_CASE("Base tests") {
  auto m1 = "BrC=CC1OC(C2)(F)C2(Cl)C1"_smiles;
  REQUIRE(m1);

  // using the patterns and/or embedding results in the same
  // stereoisomers being returned (the patterns enforce that
  // we only return viable conformers without having to generate
  // them )
  const static std::unordered_set<std::string> expected{
      R"(F[C@@]12C[C@]1(Cl)C[C@@H](/C=C/Br)O2)",
      R"(F[C@@]12C[C@]1(Cl)C[C@@H](/C=C\Br)O2)",
      R"(F[C@@]12C[C@]1(Cl)C[C@H](/C=C/Br)O2)",
      R"(F[C@@]12C[C@]1(Cl)C[C@H](/C=C\Br)O2)",
      R"(F[C@]12C[C@@]1(Cl)C[C@@H](/C=C/Br)O2)",
      R"(F[C@]12C[C@@]1(Cl)C[C@@H](/C=C\Br)O2)",
      R"(F[C@]12C[C@@]1(Cl)C[C@H](/C=C/Br)O2)",
      R"(F[C@]12C[C@@]1(Cl)C[C@H](/C=C\Br)O2)",
  };

  SECTION("Base test, no patterns") {
    // ring system patterns are enabled by default
    StereoEnumerationOptions opts;
    opts.useRingSystemFilter = false;

    StereoisomerEnumerator enu(*m1, opts);
    CHECK(enu.getStereoisomerCount() == 16);
    const static std::unordered_set<std::string> expectedNoPatterns{
        R"(F[C@@]12C[C@@]1(Cl)C[C@@H](/C=C/Br)O2)",
        R"(F[C@@]12C[C@@]1(Cl)C[C@@H](/C=C\Br)O2)",
        R"(F[C@@]12C[C@@]1(Cl)C[C@H](/C=C/Br)O2)",
        R"(F[C@@]12C[C@@]1(Cl)C[C@H](/C=C\Br)O2)",
        R"(F[C@@]12C[C@]1(Cl)C[C@@H](/C=C/Br)O2)",
        R"(F[C@@]12C[C@]1(Cl)C[C@@H](/C=C\Br)O2)",
        R"(F[C@@]12C[C@]1(Cl)C[C@H](/C=C/Br)O2)",
        R"(F[C@@]12C[C@]1(Cl)C[C@H](/C=C\Br)O2)",
        R"(F[C@]12C[C@@]1(Cl)C[C@@H](/C=C/Br)O2)",
        R"(F[C@]12C[C@@]1(Cl)C[C@@H](/C=C\Br)O2)",
        R"(F[C@]12C[C@@]1(Cl)C[C@H](/C=C/Br)O2)",
        R"(F[C@]12C[C@@]1(Cl)C[C@H](/C=C\Br)O2)",
        R"(F[C@]12C[C@]1(Cl)C[C@@H](/C=C/Br)O2)",
        R"(F[C@]12C[C@]1(Cl)C[C@@H](/C=C\Br)O2)",
        R"(F[C@]12C[C@]1(Cl)C[C@H](/C=C/Br)O2)",
        R"(F[C@]12C[C@]1(Cl)C[C@H](/C=C\Br)O2)",
    };
    std::unordered_set<std::string> got;
    while (auto isomer = enu.next()) {
      got.insert(MolToSmiles(*isomer));
    }
    CHECK(got == expectedNoPatterns);
  }

  SECTION("Base test, with ring system patterns (default cfg)") {
    StereoisomerEnumerator enu(*m1);

    // 8 of these 16 stereoisomers are geometrically impossible
    // in 3D space
    CHECK(enu.getStereoisomerCount() == 16);

    std::unordered_set<std::string> got;
    while (auto isomer = enu.next()) {
      got.insert(MolToSmiles(*isomer));
    }
    CHECK(got == expected);
  }

  SECTION("Embedding") {
    auto m1 = "BrC=CC1OC(C2)(F)C2(Cl)C1"_smiles;
    REQUIRE(m1);

    StereoEnumerationOptions opts;
    opts.tryEmbedding = true;
    opts.useRingSystemFilter = GENERATE(false, true);
    CAPTURE(opts.useRingSystemFilter);
    StereoisomerEnumerator enu1(*m1, opts);

    std::unordered_set<std::string> got;
    while (auto isomer = enu1.next()) {
      got.insert(MolToSmiles(*isomer));
    }
    CHECK(got == expected);

    // Check we get the right number even with maxIsomers.
    opts.maxIsomers = 8;
    StereoisomerEnumerator enu2(*m1, opts);
    got.clear();
    while (auto isomer = enu2.next()) {
      got.insert(MolToSmiles(*isomer));
    }
    CHECK(got == expected);

    // Check no infinite loop when maxIsomers greater than
    // possible.
    opts.maxIsomers = 1024;
    StereoisomerEnumerator enu3(*m1, opts);
    got.clear();
    while (auto isomer = enu3.next()) {
      got.insert(MolToSmiles(*isomer));
    }
    CHECK(got == expected);
  }
}

TEST_CASE("StereoisomerEnumerator is an input range") {
  STATIC_REQUIRE(std::ranges::input_range<StereoisomerEnumerator>);

  auto mol = "BrC=CC1OC(C2)(F)C2(Cl)C1"_smiles;
  REQUIRE(mol);

  StereoEnumerationOptions options;
  options.onlyUnassigned = false;
  options.randomSeed = 23;

  std::vector<std::string> expected;
  StereoisomerEnumerator consumed(*mol, options);
  while (auto isomer = consumed.next()) {
    expected.push_back(MolToSmiles(*isomer));
  }

  // Iterate using a range-based for loop
  std::vector<std::string> got;
  StereoisomerEnumerator iterated(*mol, options);
  for (const auto &isomer : iterated) {
    got.push_back(MolToSmiles(isomer));
  }
  CHECK(got == expected);

  // Same, but using std::ranges::transform instead of a for loop
  got.clear();
  StereoisomerEnumerator rangeIterated(*mol, options);
  std::ranges::transform(
      rangeIterated, std::back_inserter(got),
      [](const auto &isomer) { return MolToSmiles(isomer); });
  CHECK(got == expected);
}

TEST_CASE("Enumerated stereo survives mol block round trips of wiggly input") {
  // Each isomer resolves the stereo the wiggly bond marked as unknown, so the
  // wiggly bond has to go, or writing the isomer would mark it unknown again.
  // The input itself must be left alone.
  auto check = [](const ROMol &mol,
                  const std::unordered_set<std::string> &expected) {
    const auto before = MolToMolBlock(mol);
    StereoisomerEnumerator enumerator(mol);
    std::unordered_set<std::string> smiles;
    unsigned int count = 0;
    while (auto isomer = enumerator.next()) {
      ++count;
      const auto smi = MolToSmiles(*isomer);
      smiles.insert(smi);
      // Let the writers generate coordinates for each enumerated E/Z state.
      isomer->clearConformers();
      for (const auto &block :
           {MolToMolBlock(*isomer), MolToV3KMolBlock(*isomer)}) {
        std::unique_ptr<RWMol> reread{MolBlockToMol(block)};
        REQUIRE(reread);
        CHECK(MolToSmiles(*reread) == smi);
      }
    }
    CHECK(smiles == expected);
    CHECK(count == 2);
    CHECK(MolToMolBlock(mol) == before);
  };
  auto parse = [](const ROMol &mol) {
    std::unique_ptr<RWMol> parsed{MolBlockToMol(MolToMolBlock(mol))};
    REQUIRE(parsed);
    REQUIRE(parsed->getBondWithIdx(0)->getProp<int>(
                common_properties::_UnknownStereo) == 1);
    return parsed;
  };
  const std::unordered_set<std::string> alkeneIsomers{"C/C=C/C", R"(C/C=C\C)"};
  const std::unordered_set<std::string> centerIsomers{"C[C@](F)(Cl)Br",
                                                      "C[C@@](F)(Cl)Br"};
  auto alkene = "CC=CC |w:1.0|"_smiles;
  REQUIRE(alkene);
  auto center = "CC(F)(Cl)Br |w:1.0|"_smiles;
  REQUIRE(center);

  SECTION("double bond, from SMILES") { check(*alkene, alkeneIsomers); }
  SECTION("double bond, from a mol block") {
    check(*parse(*alkene), alkeneIsomers);
  }
  SECTION("stereocenter, from SMILES") { check(*center, centerIsomers); }
  SECTION("stereocenter, from a mol block") {
    check(*parse(*center), centerIsomers);
  }
}

TEST_CASE("Enumeration removes wiggly bonds without an enumerable center") {
  // A wiggly bond at an atom which cannot be a stereocenter marks nothing, so
  // it is not carried over to the isomers.
  auto check = [](const ROMol &mol) {
    StereoisomerEnumerator enumerator(mol);
    auto isomer = enumerator.next();
    REQUIRE(isomer);
    CHECK(!enumerator.next());
    std::unique_ptr<RWMol> reread{MolBlockToMol(MolToMolBlock(*isomer))};
    REQUIRE(reread);
    CHECK(
        !reread->getBondWithIdx(1)->hasProp(common_properties::_UnknownStereo));
  };
  auto mol = "CCO |w:1.1|"_smiles;
  REQUIRE(mol);
  SECTION("from SMILES") { check(*mol); }
  SECTION("from a mol block") {
    std::unique_ptr<RWMol> parsed{MolBlockToMol(MolToMolBlock(*mol))};
    REQUIRE(parsed);
    REQUIRE(parsed->getBondWithIdx(1)->getProp<int>(
                common_properties::_UnknownStereo) == 1);
    check(*parsed);
  }
}

TEST_CASE("Enumeration preserves the defined neighbor of a wiggly bond") {
  // The wiggly bond marks atom 1 as unknown and says nothing about the defined
  // center at its other end, atom 3. With onlyUnassigned, atom 3 must keep its
  // configuration.
  auto check = [](const ROMol &mol) {
    const auto tag = mol.getAtomWithIdx(3)->getChiralTag();
    REQUIRE(tag != Atom::CHI_UNSPECIFIED);
    StereoisomerEnumerator enumerator(mol);
    unsigned int count = 0;
    while (auto isomer = enumerator.next()) {
      ++count;
      CHECK(isomer->getAtomWithIdx(3)->getChiralTag() == tag);
    }
    CHECK(count == 2);
  };
  auto mol = "CC(F)[C@H](Cl)Br"_smiles;
  REQUIRE(mol);
  mol->getBondBetweenAtoms(1, 3)->setBondDir(Bond::UNKNOWN);
  SECTION("from SMILES") { check(*mol); }
  SECTION("from a mol block") {
    std::unique_ptr<RWMol> parsed{MolBlockToMol(MolToMolBlock(*mol))};
    REQUIRE(parsed);
    REQUIRE(parsed->getBondBetweenAtoms(1, 3)->getProp<int>(
                common_properties::_UnknownStereo) == 1);
    check(*parsed);
  }
}

TEST_CASE("Unique") {
  auto m1 = "FC(Cl)C=CC=CC(F)Cl"_smiles;
  REQUIRE(m1);
  StereoEnumerationOptions opts;
  opts.unique = true;
  StereoisomerEnumerator enu(*m1, opts);
  const static std::unordered_set<std::string> expected{
      R"(F[C@@H](Cl)/C=C/C=C/[C@@H](F)Cl)",
      R"(F[C@@H](Cl)/C=C\C=C/[C@@H](F)Cl)",
      R"(F[C@@H](Cl)/C=C\C=C\[C@@H](F)Cl)",
      R"(F[C@H](Cl)/C=C/C=C/[C@@H](F)Cl)",
      R"(F[C@H](Cl)/C=C/C=C/[C@H](F)Cl)",
      R"(F[C@H](Cl)/C=C/C=C\[C@@H](F)Cl)",
      R"(F[C@H](Cl)/C=C\C=C/[C@@H](F)Cl)",
      R"(F[C@H](Cl)/C=C\C=C/[C@H](F)Cl)",
      R"(F[C@H](Cl)/C=C\C=C\[C@@H](F)Cl)",
      R"(F[C@H](Cl)/C=C\C=C\[C@H](F)Cl)",
  };
  std::unordered_set<std::string> got;
  while (auto isomer = enu.next()) {
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got == expected);
}

TEST_CASE("Unassigned") {
  SECTION("default") {
    auto m1 = "C/C(F)=C/[C@@H](C)Cl"_smiles;
    REQUIRE(m1);

    StereoEnumerationOptions opts;
    StereoisomerEnumerator enu1(*m1, opts);

    CHECK(enu1.getStereoisomerCount() == 1);

    std::unordered_set<std::string> expected{"C/C(F)=C/[C@@H](C)Cl"};

    std::unordered_set<std::string> got;
    while (auto isomer = enu1.next()) {
      got.insert(MolToSmiles(*isomer));
      CHECK(!isomer->hasProp("_MolFileChiralFlag"));
    }
    CHECK(got == expected);
  }

  SECTION("Enumerate bond stereo only") {
    auto m4 = "CC(F)=C[C@@H](C)Cl"_smiles;
    REQUIRE(m4);

    StereoEnumerationOptions opts;
    StereoisomerEnumerator enu4(*m4, opts);

    CHECK(enu4.getStereoisomerCount() == 2);

    std::unordered_set<std::string> got;
    while (auto isomer = enu4.next()) {
      std::string prop;
      CHECK(isomer->getPropIfPresent<std::string>("_MolFileChiralFlag", prop));
      CHECK(prop == "1");
      got.insert(MolToSmiles(*isomer));
    }
    std::unordered_set<std::string> expected{
        R"(C/C(F)=C/[C@@H](C)Cl)",
        R"(C/C(F)=C\[C@@H](C)Cl)",
    };
    CHECK(got == expected);
  }

  SECTION("Unassigned only") {
    auto m2 = "BrC=C[C@H]1OC(C2)(F)C2(Cl)C1"_smiles;
    REQUIRE(m2);

    StereoEnumerationOptions opts;
    opts.useRingSystemFilter = GENERATE(false, true);
    CAPTURE(opts.useRingSystemFilter);

    StereoisomerEnumerator enu2(*m2, opts);

    CHECK(enu2.getStereoisomerCount() == 8);

    std::unordered_set<std::string> expected{
        R"(F[C@@]12C[C@]1(Cl)C[C@@H](/C=C/Br)O2)",
        R"(F[C@@]12C[C@]1(Cl)C[C@@H](/C=C\Br)O2)",
        R"(F[C@]12C[C@@]1(Cl)C[C@@H](/C=C/Br)O2)",
        R"(F[C@]12C[C@@]1(Cl)C[C@@H](/C=C\Br)O2)",
    };
    if (opts.useRingSystemFilter == false) {
      // These are geometrically impossible in 3D space.
      // Using the ring system patterns prevents them
      // from being returned (same as if we use embedding)
      expected.insert({
          R"(F[C@@]12C[C@@]1(Cl)C[C@@H](/C=C/Br)O2)",
          R"(F[C@@]12C[C@@]1(Cl)C[C@@H](/C=C\Br)O2)",
          R"(F[C@]12C[C@]1(Cl)C[C@@H](/C=C/Br)O2)",
          R"(F[C@]12C[C@]1(Cl)C[C@@H](/C=C\Br)O2)",
      });
    }
    std::unordered_set<std::string> got;
    while (auto isomer = enu2.next()) {
      got.insert(MolToSmiles(*isomer));
    }
    CHECK(got == expected);

    opts.onlyUnassigned = false;
    StereoisomerEnumerator enu3(*m2, opts);
    CHECK(enu3.getStereoisomerCount() == 16);
  }

  SECTION("no flippers") {
    // This is one of the "impossible" cases from above.
    // All stereo centers are specified and "onlyUnassigned"
    // is enabled, so no "flippers" are available
    auto m2 = R"(F[C@@]12C[C@@]1(Cl)C[C@@H](/C=C/Br)O2)"_smiles;
    REQUIRE(m2);

    StereoEnumerationOptions opts;
    opts.onlyUnassigned = true;
    opts.useRingSystemFilter = GENERATE(false, true);
    CAPTURE(opts.useRingSystemFilter);

    StereoisomerEnumerator enu2(*m2, opts);

    std::unordered_set<std::string> got;
    while (auto isomer = enu2.next()) {
      got.insert(MolToSmiles(*isomer));
    }

    CHECK(got.size() == (opts.useRingSystemFilter ? 0 : 1));

    // getStereoisomerCount() doesn't know whether stereoisomers
    // are 3D possible or not
    CHECK(enu2.getStereoisomerCount() == 1);
  }
}

TEST_CASE("Subset") {
  std::string smi("Br");
  for (int i = 0; i < 20; ++i) {
    smi += "[CH](Cl)";
  }
  smi += "F";
  auto m1 = v2::SmilesParse::MolFromSmiles(smi);
  StereoEnumerationOptions opts;
  opts.randomSeed = 1066;
  StereoisomerEnumerator enu1(*m1, opts);
  CHECK(enu1.getStereoisomerCount() == 1048576);
  const static std::unordered_set<std::string> expected1{
      R"(F[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)Br)",
      R"(F[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)Br)",
      R"(F[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)Br)",
      R"(F[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)Br)",
      R"(F[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)Br)",
  };
  std::unordered_set<std::string> got;
  for (int i = 0; i < 5; ++i) {
    auto isomer = enu1.next();
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got == expected1);

  opts.maxIsomers = 3;
  StereoisomerEnumerator enu2(*m1, opts);
  const static std::unordered_set<std::string> expected2{
      R"(F[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)Br)",
      R"(F[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)Br)",
      R"(F[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)[C@H](Cl)Br)"};
  got.clear();
  while (auto isomer = enu2.next()) {
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got == expected2);
}

TEST_CASE("EnhancedStereo") {
  const char *rdbase = getenv("RDBASE");
  REQUIRE(rdbase);
  std::string fname = std::string(rdbase) +
                      "/Code/GraphMol/FileParsers/test_data/two_centers_or.mol";
  auto m1 = v2::FileParsers::MolFromMolFile(fname);
  REQUIRE(m1);
  StereoisomerEnumerator enu1(*m1);
  const static std::unordered_set<std::string> expected{
      R"(C[C@H]([C@@H](C)F)[C@@H](C)Br)", R"(C[C@@H]([C@H](C)F)[C@@H](C)Br)"};
  std::unordered_set<std::string> got;
  while (auto isomer = enu1.next()) {
    std::string prop;
    CHECK(isomer->getPropIfPresent<std::string>("_MolFileChiralFlag", prop));
    CHECK(prop == "1");
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got == expected);
#if 0
  // Check the original was in there
  auto m2 = RWMol(*m1);
  m2.setStereoGroups(std::vector<StereoGroup>());
  auto origSmi = MolToSmiles(m2);
  auto it = got.find(origSmi);
  CHECK(it != got.end());

  // Make sure there are no extras if enumerating all
  StereoEnumerationOptions opts;
  opts.unique = false;
  opts.onlyUnassigned = false;
  got.clear();
  StereoisomerEnumerator enu2(*m1, opts);
  while (auto isomer = enu2.next()) {
    std::string prop;
    CHECK(isomer->getPropIfPresent<std::string>("_MolFileChiralFlag", prop));
    CHECK(prop == "1");
    CHECK(got.insert(MolToSmiles(*isomer)).second);
  }
  CHECK(got.size() == 8);
#endif
}

TEST_CASE("onlyStereoGroups") {
  auto base = "C[C@H](F)C[C@H](Cl)C[C@H](Br)C[C@H](I)C[CH](O)C"_smiles;
  REQUIRE(base);

  // The last chiral center in the SMILES is intentionally left unspecified.
  // It is not included in any group, so it must not be enumerated.
  const std::vector<unsigned int> centers{1, 4, 7, 10};

  std::ranges::for_each(centers, [&](auto idx) {
    REQUIRE(base->getAtomWithIdx(idx)->getChiralTag() != Atom::CHI_UNSPECIFIED);
  });

  unsigned int undefinedCenterIdx = 13;
  auto undefinedCenter = base->getAtomWithIdx(undefinedCenterIdx);
  REQUIRE(undefinedCenter->getTotalDegree() == 4);
  REQUIRE(undefinedCenter->getChiralTag() == Atom::CHI_UNSPECIFIED);

  using GroupSpec = std::pair<StereoGroupType, std::vector<unsigned int>>;
  auto molWithGroups = [&](const std::vector<GroupSpec> &groupSpecs) {
    auto mol = std::make_unique<RWMol>(*base);
    std::vector<StereoGroup> groups;
    for (const auto &[groupType, atomIndices] : groupSpecs) {
      std::vector<Atom *> atoms;
      for (auto atomIdx : atomIndices) {
        atoms.push_back(mol->getAtomWithIdx(atomIdx));
      }
      groups.emplace_back(groupType, std::move(atoms), std::vector<Bond *>{});
    }
    mol->setStereoGroups(std::move(groups));
    return mol;
  };

  auto enumerateCXSmiles = [](const ROMol &mol) {
    StereoEnumerationOptions options;
    options.onlyStereoGroups = true;
    StereoisomerEnumerator enumerator(mol, options);

    // Do not canonicalize the SMILES to preserve the atom ordering
    // from the input and make it easier to compare enumerated parities.
    SmilesWriteParams params;
    params.canonical = false;
    params.rootedAtAtom = 0;
    std::vector<std::string> results;
    while (auto isomer = enumerator.next()) {
      results.push_back(MolToCXSmiles(*isomer, params));
    }
    return results;
  };

  const std::vector<unsigned int> firstTwoTetrahedrals{centers[0], centers[1]};

  SECTION("ABS groups are preserved when there is nothing to enumerate") {
    auto mol = molWithGroups(
        {{StereoGroupType::STEREO_ABSOLUTE, firstTwoTetrahedrals}});
    const std::unordered_set<std::string> expected{
        // In this case, nothing is enumerated, because the group is absolute.
        // No flippers are detected, so we just return the original molecule
        // (including the ABS stereo group).
        "C[C@H](F)C[C@H](Cl)C[C@H](Br)C[C@H](I)CC(O)C |a:1,4|"};
    const auto gotVec = enumerateCXSmiles(*mol);
    const std::unordered_set<std::string> got(gotVec.begin(), gotVec.end());
    CHECK(gotVec.size() == 1);
    CHECK(got.size() == 1);
    CHECK(got == expected);
  }

  SECTION("AND and OR groups can each be flipped as a whole") {
    const std::unordered_set<std::string> expected{
        "C[C@H](F)C[C@H](Cl)C[C@H](Br)C[C@H](I)CC(O)C",
        "C[C@@H](F)C[C@@H](Cl)C[C@H](Br)C[C@H](I)CC(O)C"};
    for (auto groupType :
         {StereoGroupType::STEREO_AND, StereoGroupType::STEREO_OR}) {
      CAPTURE(groupType);
      auto mol = molWithGroups({{groupType, firstTwoTetrahedrals}});
      const auto gotVec = enumerateCXSmiles(*mol);
      const std::unordered_set<std::string> got(gotVec.begin(), gotVec.end());
      CHECK(gotVec.size() == 2);
      CHECK(got.size() == 2);
      CHECK(got == expected);
    }
  }

  const std::vector<unsigned int> lastAndUndefinedTetrahedrals{
      centers[3], undefinedCenterIdx};

  SECTION("undefined centers are not enumerated in absolute groups") {
    auto mol = molWithGroups(
        {{StereoGroupType::STEREO_ABSOLUTE, lastAndUndefinedTetrahedrals}});
    const std::unordered_set<std::string> expected{
        "C[C@H](F)C[C@H](Cl)C[C@H](Br)C[C@H](I)CC(O)C |a:10|"};
    const auto gotVec = enumerateCXSmiles(*mol);
    const std::unordered_set<std::string> got(gotVec.begin(), gotVec.end());
    CHECK(gotVec.size() == 1);
    CHECK(got.size() == 1);
    CHECK(got == expected);
  }

  SECTION("undefined centers are not enumerated in AND and OR groups") {
    const std::unordered_set<std::string> expected{
        "C[C@H](F)C[C@H](Cl)C[C@H](Br)C[C@H](I)CC(O)C",
        "C[C@H](F)C[C@H](Cl)C[C@H](Br)C[C@@H](I)CC(O)C"};
    for (auto groupType :
         {StereoGroupType::STEREO_AND, StereoGroupType::STEREO_OR}) {
      CAPTURE(groupType);
      auto mol = molWithGroups({{groupType, lastAndUndefinedTetrahedrals}});
      const auto gotVec = enumerateCXSmiles(*mol);
      const std::unordered_set<std::string> got(gotVec.begin(), gotVec.end());
      CHECK(gotVec.size() == 2);
      CHECK(got.size() == 2);
      CHECK(got == expected);
    }
  }

  SECTION("Multiple group types and an ungrouped center") {
    auto mol = molWithGroups(
        {{StereoGroupType::STEREO_ABSOLUTE, {centers[0]}},
         {StereoGroupType::STEREO_AND, {centers[1], centers[2]}},
         {StereoGroupType::STEREO_OR, lastAndUndefinedTetrahedrals}});
    const std::unordered_set<std::string> expected{
        "C[C@H](F)C[C@H](Cl)C[C@H](Br)C[C@H](I)CC(O)C",
        "C[C@H](F)C[C@@H](Cl)C[C@@H](Br)C[C@H](I)CC(O)C",
        "C[C@H](F)C[C@H](Cl)C[C@H](Br)C[C@@H](I)CC(O)C",
        "C[C@H](F)C[C@@H](Cl)C[C@@H](Br)C[C@@H](I)CC(O)C"};
    const auto gotVec = enumerateCXSmiles(*mol);
    const std::unordered_set<std::string> got(gotVec.begin(), gotVec.end());
    CHECK(gotVec.size() == 4);
    CHECK(got.size() == 4);
    CHECK(got == expected);
  }
}

TEST_CASE("Issue 2890") {
  auto m1 = "CC=CC"_smiles;
  m1->getBondWithIdx(1)->setStereo(Bond::BondStereo::STEREOANY);
  StereoisomerEnumerator enu1(*m1);
  std::unordered_set<std::string> got;
  while (auto isomer = enu1.next()) {
    std::string prop;
    CHECK(isomer->getPropIfPresent<std::string>("_MolFileChiralFlag", prop));
    CHECK(prop == "1");
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got.size() == 2);
}

TEST_CASE("Issue 3231") {
  // EnumerateStereochemistry should clear CIP labels.  The original test
  // uses FindMolChiralCenters but that's Python only, too.  There are only
  // so may yaks that can be shaved in one go!
  auto getCIPLabels =
      [](ROMol &mol) -> std::vector<std::pair<unsigned int, std::string>> {
    MolOps::assignStereochemistry(mol);
    CIPLabeler::assignCIPLabels(mol);
    std::vector<std::pair<unsigned int, std::string>> result;
    for (auto &si : Chirality::findPotentialStereo(mol, true, true)) {
      if (si.type == Chirality::StereoType::Atom_Tetrahedral) {
        if (si.specified == Chirality::StereoSpecified::Unspecified) {
          result.push_back(std::make_pair(si.centeredOn, "?"));
        } else {
          auto atom = mol.getAtomWithIdx(si.centeredOn);
          auto cipLabel =
              atom->getProp<std::string>(common_properties::_CIPCode);
          result.push_back(std::make_pair(si.centeredOn, cipLabel));
        }
      }
    }
    return result;
  };

  auto m1 =
      "C[C@H](OC1=C(N)N=CC(C2=CN(C3C[C@H](C)NCC3)N=C2)=C1)C4=C(Cl)C=CC(F)=C4Cl"_smiles;
  REQUIRE(m1);
  auto origLabels = getCIPLabels(*m1);
  CHECK(origLabels == std::vector<std::pair<unsigned int, std::string>>{
                          {1, "S"}, {12, "?"}, {14, "S"}});
  StereoEnumerationOptions opts;
  opts.onlyUnassigned = false;
  opts.maxIsomers = 20;
  StereoisomerEnumerator enu(*m1, opts);
  std::vector<std::vector<std::pair<unsigned int, std::string>>> chiCents;
  while (auto isomer = enu.next()) {
    chiCents.push_back(getCIPLabels(*isomer));
  }
  std::ranges::sort(chiCents);
  chiCents.erase(std::unique(chiCents.begin(), chiCents.end()), chiCents.end());

  std::vector<std::vector<std::pair<unsigned int, std::string>>> expCents{
      {{1, "R"}, {12, "R"}, {14, "R"}}, {{1, "R"}, {12, "R"}, {14, "S"}},
      {{1, "R"}, {12, "S"}, {14, "R"}}, {{1, "R"}, {12, "S"}, {14, "S"}},
      {{1, "S"}, {12, "R"}, {14, "R"}}, {{1, "S"}, {12, "R"}, {14, "S"}},
      {{1, "S"}, {12, "S"}, {14, "R"}}, {{1, "S"}, {12, "S"}, {14, "S"}}};
  CHECK(chiCents.size() == expCents.size());
}

TEST_CASE("Issue 3505") {
  auto m1 = "CCC(C)Br"_smiles;
  REQUIRE(m1);
  StereoisomerEnumerator enu1(*m1);
  int count = 0;
  while (auto isomer = enu1.next()) {
    std::string prop;
    CHECK(isomer->getPropIfPresent<std::string>("_MolFileChiralFlag", prop));
    CHECK(prop == "1");
    auto at = isomer->getAtomWithIdx(2);
    CHECK((at->getChiralTag() == Atom::ChiralType::CHI_TETRAHEDRAL_CW ||
           at->getChiralTag() == Atom::ChiralType::CHI_TETRAHEDRAL_CCW));
    CHECK(at->hasProp("_ChiralityPossible"));
    ++count;
  }
  CHECK(count == 2);
}

TEST_CASE("Either or Double Stereo") {
  const char *rdbase = getenv("RDBASE");
  REQUIRE(rdbase);
  std::string fname = std::string(rdbase) +
                      "/Code/GraphMol/FileParsers/test_data/simple_either.mol";
  auto m1 = v2::FileParsers::MolFromMolFile(fname);
  REQUIRE(m1);
  StereoisomerEnumerator enu1(*m1);
  std::unordered_set<std::string> got;
  while (auto isomer = enu1.next()) {
    std::string prop;
    CHECK(isomer->getPropIfPresent<std::string>("_MolFileChiralFlag", prop));
    CHECK(prop == "1");
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got == std::unordered_set<std::string>{R"(C/C=C/C)", R"(C/C=C\C)"});
}

TEST_CASE("Embed many chirals") {
  std::string smi("C1");
  for (int i = 0; i < 40; ++i) {
    smi += "C(Cl)(Br)";
  }
  smi += "C1";
  auto m1 = v2::SmilesParse::MolFromSmiles(smi);
  REQUIRE(m1);
  StereoEnumerationOptions opts;
  opts.maxIsomers = 2;
  opts.tryEmbedding = true;
  StereoisomerEnumerator enu1(*m1, opts);
  std::unordered_set<std::string> got;
  while (auto isomer = enu1.next()) {
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got.size() == 2);
}

TEST_CASE("Issue 6405") {
  auto m1 = "O[C@H](Br)[C@H](F)C |&1:1,3|"_smiles;
  REQUIRE(m1);
  StereoisomerEnumerator enu1(*m1);
  while (auto isomer = enu1.next()) {
    std::string prop;
    CHECK(isomer->getPropIfPresent<std::string>("_MolFileChiralFlag", prop));
    CHECK(prop == "1");
    CHECK(isomer->getStereoGroups().empty());
  }
}

TEST_CASE("Issue 7516") {
  auto m1 = "CC1CC(C)C1"_smiles;
  REQUIRE(m1);
  StereoisomerEnumerator enu1(*m1);
  std::unordered_set<std::string> got;
  while (auto isomer = enu1.next()) {
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got == std::unordered_set<std::string>{R"(C[C@H]1C[C@@H](C)C1)",
                                               R"(C[C@H]1C[C@H](C)C1)"});

  auto m2 = "COC(=O)C1CC(NC(N)=O)C1"_smiles;
  REQUIRE(m2);
  StereoisomerEnumerator enu2(*m2);
  got.clear();
  while (auto isomer = enu2.next()) {
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got.size() == 2);

  auto m3 = "O=C(NC1CC2[NH+](C(C1)CC2)Cc3ccccc3)N"_smiles;
  REQUIRE(m2);

  // This issue was reported before we added the ring system
  // patterns, which suppress some invalid conformers here
  StereoEnumerationOptions opts;
  opts.useRingSystemFilter = false;

  StereoisomerEnumerator enu3(*m3, opts);
  got.clear();
  while (auto isomer = enu3.next()) {
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got.size() == 8);
}

TEST_CASE("Issue 7608") {
  auto m1 = "N=C(N1CCC1)NCCOc2ccc(C(F)(F)F)cc2"_smiles;
  REQUIRE(m1);
  StereoisomerEnumerator enu1(*m1);
  std::unordered_set<std::string> got;
  while (auto isomer = enu1.next()) {
    got.insert(MolToSmiles(*isomer));
  }
  CHECK(got.size() == 1);
}

TEST_CASE("Atropisomers") {
  auto m1 = "CC1=CC=CC(I)=C1N1C(C)=CC=C1Br |wD:7.7,wU:8.9|"_smiles;
  REQUIRE(m1);
  StereoEnumerationOptions opts;
  opts.onlyUnassigned = false;
  StereoisomerEnumerator enu1(*m1, opts);
  std::unordered_set<std::string> got;
  while (auto isomer = enu1.next()) {
    got.insert(MolToCXSmiles(*isomer, SmilesWriteParams(),
                             SmilesWrite::CXSmilesFields::CX_ALL_BUT_COORDS));
  }
  CHECK(got.size() == 2);

  auto m2 =
      "C1=C(C2=CCCCCCCCCCC2)CCC1 |(-1.71835,-1.22732,;-1.61655,-0.232318,;-0.751953,0.270082,;-0.754753,1.27008,;0.109847,1.77248,;0.977247,1.27488,;1.84185,1.77728,;2.70925,1.27968,;2.71205,0.279682,;1.84745,-0.222718,;1.85025,-1.22272,;0.985647,-1.72512,;0.118247,-1.22752,;0.115447,-0.227518,;-2.53135,0.171882,;-3.19835,-0.573118,;-2.69595,-1.43772,),wU:1.14|"_smiles;
  REQUIRE(m1);
  StereoisomerEnumerator enu2(*m2, opts);
  got.clear();
  while (auto isomer = enu2.next()) {
    got.insert(MolToCXSmiles(*isomer, SmilesWriteParams(),
                             SmilesWrite::CXSmilesFields::CX_ALL_BUT_COORDS));
  }
  CHECK(got.size() == 4);

  {
    auto m = R"CTAB(
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 20 21 0 0 0
M  V30 BEGIN ATOM
M  V30 1 N -0.024300 -1.051200 0.000000 0
M  V30 2 C 0.690200 -1.463700 0.000000 0
M  V30 3 O 0.690200 -2.288700 0.000000 0
M  V30 4 N 1.404500 -1.051200 0.000000 0
M  V30 5 C 2.119100 -1.463700 0.000000 0
M  V30 6 C 2.119100 -2.288700 0.000000 0
M  V30 7 C 1.404500 -2.701200 0.000000 0
M  V30 8 C 2.833500 -2.701200 0.000000 0
M  V30 9 C 3.547900 -2.288700 0.000000 0
M  V30 10 N 3.547900 -1.463700 0.000000 0
M  V30 11 C 2.833600 -1.051200 0.000000 0
M  V30 12 C 3.363800 -0.419100 0.000000 0
M  V30 13 C 4.176300 -0.562300 0.000000 0
M  V30 14 C 3.081600 0.356100 0.000000 0
M  V30 15 C 1.404500 -0.226000 0.000000 0
M  V30 16 N 2.155300 0.191900 0.000000 0
M  V30 17 C 2.161900 1.051300 0.000000 0
M  V30 18 C 1.417800 1.480900 0.000000 0
M  V30 19 C 0.676800 1.045500 0.000000 0
M  V30 20 C 0.690200 0.186400 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 2 2 3
M  V30 3 1 4 2
M  V30 4 1 4 5
M  V30 5 2 5 6
M  V30 6 1 6 7
M  V30 7 1 6 8
M  V30 8 2 8 9
M  V30 9 1 9 10
M  V30 10 2 10 11
M  V30 11 1 11 12
M  V30 12 1 12 13
M  V30 13 1 12 14
M  V30 14 1 4 15
M  V30 15 2 15 16
M  V30 16 1 16 17
M  V30 17 2 17 18
M  V30 18 1 18 19
M  V30 19 2 19 20
M  V30 20 1 5 11 CFG=1
M  V30 21 1 20 15
M  V30 END BOND
M  V30 END CTAB
M  END)CTAB"_ctab;
    REQUIRE(m);
    StereoEnumerationOptions opts;
    opts.onlyUnassigned = false;
    StereoisomerEnumerator enu1(*m, opts);
    std::unordered_set<std::string> got;
    while (auto isomer = enu1.next()) {
      got.insert(MolToCXSmiles(*isomer, SmilesWriteParams(),
                               SmilesWrite::CXSmilesFields::CX_ALL_BUT_COORDS));
    }
    CHECK(got.size() == 2);
  }
}

TEST_CASE("wiggly bonds and EnumerateStereoisomers") {
  SECTION("as reported (bonds)") {
    auto m1 = "CC=CC |w:1.0|"_smiles;
    REQUIRE(m1);
    StereoEnumerationOptions opts;
    opts.onlyUnassigned = false;
    StereoisomerEnumerator enu1(*m1, opts);
    std::vector<std::string> got;
    while (auto isomer = enu1.next()) {
      got.push_back(MolToSmiles(*isomer));
    }
    CHECK(got.size() == 2);
    CHECK(std::find(got.begin(), got.end(), "C/C=C/C") != got.end());
    CHECK(std::find(got.begin(), got.end(), "C/C=C\\C") != got.end());
  }
  SECTION("chiral centers") {
    auto m1 = "CC(F)(Cl)(Br) |w:1.0|"_smiles;
    REQUIRE(m1);
    StereoEnumerationOptions opts;
    opts.onlyUnassigned = false;
    StereoisomerEnumerator enu1(*m1, opts);
    std::vector<std::string> got;
    while (auto isomer = enu1.next()) {
      got.push_back(MolToSmiles(*isomer));
    }
    CHECK(got.size() == 2);
    CHECK(std::find(got.begin(), got.end(), "C[C@](F)(Cl)Br") != got.end());
    CHECK(std::find(got.begin(), got.end(), "C[C@@](F)(Cl)Br") != got.end());
  }
}

TEST_CASE("do not use non-structural information in unification") {
  auto m = "FC1CC2CCC(C1)C2"_smiles;
  REQUIRE(m);

  auto countStereoisomers = [](const auto &mol) {
    StereoisomerEnumerator enu(mol);
    unsigned int count = 0;
    while (auto isomer = enu.next()) {
      ++count;
    }
    return count;
  };

  auto countWithNoProps = countStereoisomers(*m);

  SECTION("random atom properties") {
    auto m2 = ROMol(*m);
    for (auto at : m2.atoms()) {
      at->setProp("mapped_index", at->getIdx());
    }

    auto countWithProp = countStereoisomers(m2);

    CHECK(countWithNoProps == countWithProp);
  }

  SECTION("atom labels") {
    auto m2 = ROMol(*m);
    for (auto at : m2.atoms()) {
      at->setProp(common_properties::atomLabel, at->getIdx());
    }

    auto countWithProp = countStereoisomers(m2);

    CHECK(countWithNoProps == countWithProp);
  }

  SECTION("mol values") {
    auto m2 = ROMol(*m);
    for (auto at : m2.atoms()) {
      at->setProp(common_properties::molFileValue, at->getIdx());
    }

    auto countWithProp = countStereoisomers(m2);

    CHECK(countWithNoProps == countWithProp);
  }
}

TEST_CASE("Ring system patterns") {
  const auto enumerate = [](const ROMol &mol, bool useRingSystemFilter) {
    StereoEnumerationOptions opts;
    opts.useRingSystemFilter = useRingSystemFilter;

    StereoisomerEnumerator enu(mol, opts);
    std::vector<std::string> result;
    while (auto isomer = enu.next()) {
      result.push_back(MolToSmiles(*isomer));
    }
    return result;
  };

  const auto checkResults = [&enumerate](const ROMol &pattern,
                                         const char *smiles,
                                         const char *expected) {
    auto mol = v2::SmilesParse::MolFromSmiles(smiles);
    REQUIRE(mol);

    // The expected mol must exactly match the pattern
    REQUIRE((mol->getNumAtoms() == pattern.getNumAtoms() &&
             !SubstructMatch(*mol, pattern).empty()));

    const auto noPatterns = enumerate(*mol, false);
    const auto withPatterns = enumerate(*mol, true);

    REQUIRE(!noPatterns.empty());
    REQUIRE(!withPatterns.empty());

    // This one is obvious: since we are just filtering,
    // we must have the same or more structures when we are not filtering
    // (adamantane and 2,2,2-bicyclooctane canonicalize into a single SMILES,
    // so we don't get more structures for those)
    CHECK(noPatterns.size() >= withPatterns.size());

    // the "expected" isomers were generated with "tryEmbed=true"
    // (this is slow, so we don't want the test to do it each time).
    CHECK(withPatterns.size() == 1);
    CHECK(withPatterns.front() == expected);
  };

  static const auto &patterns = getRingSystemFilterPatterns();

  SECTION("Norbornane") {
    checkResults(patterns[0].first, "C1CC2CCC1C2", "C1C[C@H]2CC[C@@H]1C2");
  }

  SECTION("adamantane") {
    checkResults(patterns[1].first, "C1C2CC3CC1CC(C2)C3", "C1C2CC3CC1CC(C2)C3");
  }

  SECTION("C5_O") {
    checkResults(patterns[2].first, "C1CC2CC2C1", "C1C[C@@H]2C[C@@H]2C1");
  }

  SECTION("321-bicyclooctane") {
    checkResults(patterns[3].first, "C1CC2CCC(C1)C2",
                 "C1C[C@@H]2CC[C@H](C1)C2");
  }

  SECTION("14-bicyclohept-1,4-dione") {
    checkResults(patterns[4].first, "[CH]1CC[CH]C2CC12",
                 "[CH]1CC[CH][C@H]2C[C@@H]12");
  }

  SECTION("2,2,2-bicyclooctane") {
    checkResults(patterns[5].first, "C1CC2CCC1CC2", "C1CC2CCC1CC2");
  }

  SECTION("2,2,3-bicyclononane") {
    checkResults(patterns[6].first, "C1CC2CCC(C1)CC2",
                 "C1C[C@H]2CC[C@@H](C1)CC2");
  }

  SECTION("1,1,3-bicycloheptane") {
    checkResults(patterns[7].first, "C1CC2CC(C1)C2", "C1C[C@H]2C[C@@H](C1)C2");
  }

  SECTION("misc_3") {
    checkResults(patterns[8].first, "C1C2CC3CC4CC3CC2CC14",
                 "C1[C@H]2C[C@H]3C[C@@H]4C[C@H]3C[C@H]2C[C@H]14");
  }

  SECTION("misc_4") {
    checkResults(patterns[9].first, "C1CC2C3CCC2CC1C3",
                 "C1C[C@H]2[C@@H]3CC[C@H]2C[C@H]1C3");
  }

  REQUIRE(patterns.size() == 10);
}

TEST_CASE(
    "GitHub Issue #9964: StereoisomerEnumerator may return mols with incorrect wedge/dash bonds") {
  auto m = R"CTAB(
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 6 5 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.000000 0.000000 0.000000 0
M  V30 2 C 1.299038 0.750000 0.000000 0
M  V30 3 N 1.299038 2.250000 0.000000 0
M  V30 4 C 2.598076 -0.000000 0.000000 0
M  V30 5 C 3.897114 0.750000 0.000000 0
M  V30 6 O 2.598076 -1.500000 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 2 1 CFG=1
M  V30 2 1 2 3
M  V30 3 1 2 4
M  V30 4 1 4 5 CFG=1
M  V30 5 1 4 6
M  V30 END BOND
M  V30 END CTAB
M  END
    )CTAB"_ctab;
  REQUIRE(m);

  // Input has no wedges, but has mol bond cfg properties
  for (auto idx : {0, 3}) {
    CAPTURE(idx);
    auto b = m->getBondWithIdx(idx);
    REQUIRE(b->getBondDir() == Bond::NONE);
    REQUIRE(b->hasProp(common_properties::_MolFileBondCfg));
    REQUIRE(b->getBeginAtom()->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW);
  }

  unsigned int isomersSeen = 0;
  std::unordered_set<std::string> smiles;
  StereoEnumerationOptions opts;
  opts.onlyUnassigned = false;
  for (auto isomer : StereoisomerEnumerator(*m, opts)) {
    ++isomersSeen;

    // Roundtrip through MolBlock: exporting to mol block will
    // honor the wedge/dash bond directions
    auto m2 = v2::FileParsers::MolFromMolBlock(MolToMolBlock(isomer));
    smiles.insert(MolToSmiles(*m2));
  }
  REQUIRE(isomersSeen == 4);

  // Check that the isomers are still different after roundtripping
  // through MolBlock
  REQUIRE(smiles.size() == 4);
}

TEST_CASE("the conformers of the input molecule are not kept") {
  StereoEnumerationOptions opts;
  opts.tryEmbedding = true;
  opts.onlyUnassigned = false;

  auto checkIsomers = [&opts](const ROMol &mol) {
    StereoisomerEnumerator enu(mol, opts);
    std::unordered_set<std::string> got;
    while (auto isomer = enu.next()) {
      REQUIRE(isomer->getNumConformers() == 1);
      CHECK(isomer->getConformer().is3D());

      // the coordinates need to have the same stereochemistry as the isomer
      auto smiles = MolToSmiles(*isomer);
      RWMol fromCoords(*isomer);
      MolOps::assignStereochemistryFrom3D(fromCoords);
      CHECK(MolToSmiles(fromCoords) == smiles);
      got.insert(smiles);
    }
    CHECK(got ==
          std::unordered_set<std::string>{"C[C@H](F)Cl", "C[C@@H](F)Cl"});
  };

  SECTION("3D input") {
    auto mol = R"CTAB(
     RDKit          3D

  4  3  0  0  0  0  0  0  0  0999 V2000
   -1.2000    0.3000   -0.2000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.1000   -0.3000    0.3000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.2000   -1.6000   -0.1000 F   0  0  0  0  0  0  0  0  0  0  0  0
    1.4000    0.6000   -0.3000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
  2  4  1  0
M  END)CTAB"_ctab;
    REQUIRE(mol);
    REQUIRE(mol->getConformer().is3D());
    checkIsomers(*mol);
  }
  SECTION("2D input") {
    auto mol = "C[C@H](F)Cl |(-1.3,-0.25,;0,0.5,;0,2,;1.3,-0.25,)|"_smiles;
    REQUIRE(mol);
    REQUIRE(mol->getNumConformers() == 1);
    REQUIRE(!mol->getConformer().is3D());
    checkIsomers(*mol);
  }
  SECTION("multiple conformers in the input") {
    auto mol = "C[C@H](F)Cl |(-1.3,-0.25,;0,0.5,;0,2,;1.3,-0.25,)|"_smiles;
    REQUIRE(mol);
    mol->addConformer(new Conformer(mol->getConformer()), true);
    REQUIRE(mol->getNumConformers() == 2);
    checkIsomers(*mol);
  }
  SECTION("no conformer in the input") {
    auto mol = "C[C@H](F)Cl"_smiles;
    REQUIRE(mol);
    checkIsomers(*mol);
  }
  SECTION("without tryEmbedding") {
    auto mol = "C[C@H](F)Cl |(-1.3,-0.25,;0,0.5,;0,2,;1.3,-0.25,)|"_smiles;
    REQUIRE(mol);
    mol->addConformer(new Conformer(mol->getConformer()), true);
    opts.tryEmbedding = false;
    StereoisomerEnumerator enu(*mol, opts);
    unsigned int nIsomers = 0;
    while (auto isomer = enu.next()) {
      ++nIsomers;
      CHECK(isomer->getNumConformers() == 0);
    }
    CHECK(nIsomers == 2);
    // the input molecule is not modified
    CHECK(mol->getNumConformers() == 2);
  }
}

TEST_CASE("the conformers are kept if there is nothing to enumerate") {
  StereoEnumerationOptions opts;
  opts.tryEmbedding = GENERATE(true, false);
  CAPTURE(opts.tryEmbedding);

  auto checkConformersKept = [&opts](const ROMol &mol) {
    StereoisomerEnumerator enu(mol, opts);
    REQUIRE(enu.getStereoisomerCount() == 1);
    auto isomer = enu.next();
    REQUIRE(isomer);
    CHECK(MolToSmiles(*isomer) == MolToSmiles(mol));
    REQUIRE(isomer->getNumConformers() == mol.getNumConformers());
    auto expected = mol.beginConformers();
    for (auto conf = isomer->beginConformers(); conf != isomer->endConformers();
         ++conf, ++expected) {
      CHECK((*conf)->getId() == (*expected)->getId());
      CHECK((*conf)->is3D() == (*expected)->is3D());
      for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        CHECK(((*conf)->getAtomPos(i) - (*expected)->getAtomPos(i)).length() <
              1e-4);
      }
    }
    CHECK(!enu.next());
  };

  SECTION("no stereo") {
    auto mol = R"CTAB(
     RDKit          3D

  3  2  0  0  0  0  0  0  0  0999 V2000
   11.2000    5.3000   -0.2000 C   0  0  0  0  0  0  0  0  0  0  0  0
   12.5000    4.7000    0.3000 C   0  0  0  0  0  0  0  0  0  0  0  0
   12.6000    3.4000   -0.1000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END)CTAB"_ctab;
    REQUIRE(mol);
    REQUIRE(mol->getConformer().is3D());
    checkConformersKept(*mol);
  }
  SECTION("all stereo assigned") {
    auto mol = R"CTAB(
     RDKit          3D

  4  3  0  0  0  0  0  0  0  0999 V2000
   -1.2000    0.3000   -0.2000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.1000   -0.3000    0.3000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.2000   -1.6000   -0.1000 F   0  0  0  0  0  0  0  0  0  0  0  0
    1.4000    0.6000   -0.3000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
  2  4  1  0
M  END)CTAB"_ctab;
    REQUIRE(mol);
    REQUIRE(mol->getConformer().is3D());
    REQUIRE(mol->getAtomWithIdx(1)->getChiralTag() != Atom::CHI_UNSPECIFIED);
    checkConformersKept(*mol);
  }
  SECTION("multiple conformers") {
    auto mol = "CCO |(-1.3,-0.25,;0,0.5,;1.3,-0.25,)|"_smiles;
    REQUIRE(mol);
    auto *conf = new Conformer(mol->getConformer());
    conf->setAtomPos(2, RDGeom::Point3D(0, 2, 0));
    mol->addConformer(conf, true);
    REQUIRE(mol->getNumConformers() == 2);
    checkConformersKept(*mol);
  }
  SECTION("no conformer in the input") {
    auto mol = "CCO"_smiles;
    REQUIRE(mol);
    StereoisomerEnumerator enu(*mol, opts);
    auto isomer = enu.next();
    REQUIRE(isomer);
    if (opts.tryEmbedding) {
      REQUIRE(isomer->getNumConformers() == 1);
      CHECK(isomer->getConformer().is3D());
    } else {
      CHECK(isomer->getNumConformers() == 0);
    }
  }
}
