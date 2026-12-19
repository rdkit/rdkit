//
//  Copyright (C) 2019-2025 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// Tests of substructure searching
//

#include <catch2/catch_all.hpp>

#include <tuple>
#include <utility>

#ifdef RDK_TEST_MULTITHREADED
#include <csignal>
#include <thread>
#include <chrono>
#endif

#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/Substruct/SubstructDetails.h>

#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/MolPickler.h>

using namespace RDKit;
typedef std::tuple<std::string, std::string, size_t> matchCase;

class _IsSubstructOf : public Catch::Matchers::MatcherBase<const ROMol &> {
  ROMol const *m_mol;
  SubstructMatchParameters m_ps;

 public:
  _IsSubstructOf(const ROMol &m) : m_mol(&m) {}

  _IsSubstructOf(const ROMol &m, SubstructMatchParameters ps)
      : m_mol(&m), m_ps(std::move(ps)) {}

  bool match(const ROMol &query) const override {
    return !SubstructMatch(*m_mol, query, m_ps).empty();
  }

  std::string describe() const override {
    std::ostringstream ss;
    ss << "is not a substructure of " << MolToCXSmiles(*m_mol);
    return ss.str();
  }
};

static _IsSubstructOf IsSubstructOf(const ROMol &m,
                                    const SubstructMatchParameters &ps) {
  return _IsSubstructOf(m, ps);
}

static _IsSubstructOf IsSubstructOf(const ROMol &m) {
  return _IsSubstructOf(m);
}

namespace Catch {
// ""_smiles returns an RWMol.
template <>
struct StringMaker<RDKit::RWMol> {
  static std::string convert(RDKit::RWMol const &m) { return MolToCXSmiles(m); }
};
}  // namespace Catch

TEST_CASE("substructure parameters", "[substruct]") {
  SECTION("chirality") {
    auto mol1 = "CCC[C@@H]1CN(CCC)CCN1"_smiles;
    auto mol2 = "CCC[C@H]1CN(CCC)CCN1"_smiles;
    REQUIRE(mol1);
    REQUIRE(mol2);

    SubstructMatchParameters ps;
    // default is to ignore chirality:
    CHECK(SubstructMatch(*mol1, *mol2, ps).size() == 1);
    CHECK(SubstructMatch(*mol1, *mol1, ps).size() == 1);

    ps.useChirality = true;
    CHECK_THAT(*mol2, !IsSubstructOf(*mol1, ps));
    CHECK(SubstructMatch(*mol1, *mol1, ps).size() == 1);
  }
  SECTION("conjugated matching aromaticity 1") {
    auto mol1 = "C1=COC=C1"_smiles;
    REQUIRE(mol1);
    RWMol mol2(*mol1);
    MolOps::Kekulize(mol2);
    SubstructMatchParameters ps;
    CHECK(SubstructMatch(*mol1, mol2, ps).size() == 0);
    CHECK(SubstructMatch(mol2, *mol1, ps).size() == 0);

    ps.aromaticMatchesConjugated = true;
    CHECK(SubstructMatch(*mol1, mol2, ps).size() == 1);
    CHECK(SubstructMatch(mol2, *mol1, ps).size() == 1);
  }
  SECTION("conjugated matching aromaticity 2") {
    auto mol1 = "c1ccccc1"_smiles;
    REQUIRE(mol1);
    RWMol mol2(*mol1);
    MolOps::Kekulize(mol2);
    SubstructMatchParameters ps;
    CHECK_THAT(mol2, !IsSubstructOf(*mol1));
    CHECK_THAT(*mol1, !IsSubstructOf(mol2));

    ps.aromaticMatchesConjugated = true;
    CHECK(SubstructMatch(*mol1, mol2, ps).size() == 1);
    CHECK(SubstructMatch(mol2, *mol1, ps).size() == 1);
  }

  SECTION("conjugated matching aromaticity bulk") {
    std::vector<matchCase> examples;
    examples.push_back(
        std::make_tuple(std::string("c1ccccc1"), std::string("C1CCCCC1"), 0));
    examples.push_back(
        std::make_tuple(std::string("C1CCCCC1"), std::string("c1ccccc1"), 0));
    examples.push_back(std::make_tuple(std::string("O=C1C=CC(=O)C=C1"),
                                       std::string("c1ccccc1"), 1));
    SubstructMatchParameters ps;
    ps.aromaticMatchesConjugated = true;
    for (const auto &example : examples) {
      // std::cerr << "   " << std::get<0>(example) << " - "
      //           << std::get<1>(example) << std::endl;
      std::unique_ptr<RWMol> m1(SmilesToMol(std::get<0>(example)));
      REQUIRE(m1);
      std::unique_ptr<RWMol> m2(SmilesToMol(std::get<1>(example)));
      CHECK(SubstructMatch(*m1, *m2, ps).size() == std::get<2>(example));
    }
  }
  SECTION("looping") {
    auto mol1 = "CC(=O)C(=O)C(=O)"_smiles;
    auto mol2 = "C=O"_smiles;
    REQUIRE(mol1);
    REQUIRE(mol2);
    for (auto match : SubstructMatch(*mol1, *mol2)) {
      CHECK(match.size() == 2);
    }
  }

  SECTION("atom properties") {
    std::vector<matchCase> examples;
    examples.push_back(
        std::make_tuple(std::string("CCCCCCCCC"), std::string("CCC"), 7));
    examples.push_back(
        std::make_tuple(std::string("CCCCCCCCC |atomProp:0.test_prop.1|"),
                        std::string("CCC |atomProp:0.test_prop.1|"), 1));
    examples.push_back(
        std::make_tuple(std::string("CCCCCCCCC |atomProp:0.test_prop.1|"),
                        std::string("CCC"), 6));
    examples.push_back(
        std::make_tuple(std::string("CCCCCCCCC"),
                        std::string("CCC |atomProp:0.test_prop.1|"), 0));
    examples.push_back(
        std::make_tuple(std::string("CCCCCCCCC |atomProp:0.test_prop.1|"),
                        std::string("CCC |atomProp:0.test_prop.2|"), 0));
    SubstructMatchParameters ps;
    ps.atomProperties = {"test_prop"};
    for (const auto &example : examples) {
      std::unique_ptr<RWMol> m1(SmilesToMol(std::get<0>(example)));
      REQUIRE(m1);
      std::unique_ptr<RWMol> m2(SmilesToMol(std::get<1>(example)));
      REQUIRE(m2);
      CHECK(SubstructMatch(*m1, *m2, ps).size() == std::get<2>(example));
    }
  }

  SECTION("bond properties") {
    std::unique_ptr<RWMol> m(SmilesToMol("CCCCCCCCC"));
    std::unique_ptr<RWMol> m_with_prop(SmilesToMol("CCCCCCCCC"));
    m_with_prop->getBondWithIdx(0)->setProp("test_prop", "1");

    std::unique_ptr<RWMol> q(SmilesToMol("CCC"));
    std::unique_ptr<RWMol> q_with_prop(SmilesToMol("CCC"));
    std::unique_ptr<RWMol> q_with_prop2(SmilesToMol("CCC"));
    q_with_prop->getBondWithIdx(0)->setProp("test_prop", "1");
    q_with_prop2->getBondWithIdx(0)->setProp("test_prop", "2");

    SubstructMatchParameters ps;
    ps.bondProperties = {"test_prop"};
    CHECK(SubstructMatch(*m, *q, ps).size() == 7);
    CHECK(SubstructMatch(*m_with_prop, *q_with_prop, ps).size() == 1);
    CHECK(SubstructMatch(*m_with_prop, *q_with_prop2, ps).size() == 0);
    CHECK(SubstructMatch(*m_with_prop, *q, ps).size() == 6);
    CHECK(SubstructMatch(*m, *q_with_prop, ps).size() == 0);

    // now check with bond and atom properties
    m_with_prop->getAtomWithIdx(0)->setProp("test_prop", "1");
    q_with_prop->getAtomWithIdx(0)->setProp("test_prop", "1");

    ps.atomProperties = {"test_prop"};
    CHECK(SubstructMatch(*m_with_prop, *q_with_prop, ps).size() == 1);
    CHECK(SubstructMatch(*m_with_prop, *q_with_prop2, ps).size() == 0);
    CHECK(SubstructMatch(*m_with_prop, *q, ps).size() == 6);
    CHECK(SubstructMatch(*m, *q_with_prop, ps).size() == 0);

    // Currently, a property set as an int will match to a property
    // set as a different type if they cast to the same value
    // TODO: Ensure property types are the same in substructure matching
    q_with_prop->getBondWithIdx(0)->clearProp("test_prop");
    q_with_prop->getBondWithIdx(0)->setProp<int>("test_prop", 1);
    CHECK(SubstructMatch(*m_with_prop, *q_with_prop, ps).size() == 1);
  }
}

namespace {
bool no_match(const ROMol &mol, const std::span<const unsigned int> &ids) {
  RDUNUSED_PARAM(mol);
  RDUNUSED_PARAM(ids);
  return false;
}
bool always_match(const ROMol &mol, const std::span<const unsigned int> &ids) {
  RDUNUSED_PARAM(mol);
  RDUNUSED_PARAM(ids);
  return true;
}
bool bigger(const ROMol &mol, const std::span<const unsigned int> &ids) {
  RDUNUSED_PARAM(mol);
  return std::accumulate(ids.begin(), ids.end(), 0) > 5;
}
}  // namespace
TEST_CASE("providing a final match function", "[substruct]") {
  SECTION("basics") {
    auto mol1 = "CCOC"_smiles;
    auto mol2 = "CCO"_smiles;
    REQUIRE(mol1);
    REQUIRE(mol2);
    SubstructMatchParameters ps;
    CHECK(SubstructMatch(*mol1, *mol2, ps).size() == 1);
    ps.extraFinalCheck = &no_match;
    CHECK(SubstructMatch(*mol1, *mol2, ps).size() == 0);
    ps.extraFinalCheck = &always_match;
    CHECK(SubstructMatch(*mol1, *mol2, ps).size() == 1);
  }
  SECTION("test 2") {
    auto mol1 = "CCOCC"_smiles;
    auto mol2 = "CCO"_smiles;
    REQUIRE(mol1);
    REQUIRE(mol2);
    SubstructMatchParameters ps;
    CHECK(SubstructMatch(*mol1, *mol2, ps).size() == 2);
    ps.extraFinalCheck = &bigger;
    CHECK(SubstructMatch(*mol1, *mol2, ps).size() == 1);
  }
}

TEST_CASE("Enhanced stereochemistry", "[substruct][StereoGroup]") {
  // Chirality specifications.
  // 1. An achiral molecule: CC(O)C(CC)F means unknown/all stereoisomers
  // 2. A chiral molecule: C[C@H](O)[C@H](CC)F means 1 stereoisomer
  // 3. A chiral molecule with an AND specifier: C[C@H](O)[C@H](CC)F |a1:1,3|
  // means both stereoisomers
  // 4. A chiral molecule with an OR specifier: C[C@H](O)[C@H](CC)F |o1:1,3|
  // means one of the two stereoisomers
  auto mol_achiral = "CC(O)C(CC)F"_smiles;
  auto mol_chiral = "C[C@H](O)[C@H](CC)F"_smiles;
  auto mol_and = "C[C@H](O)[C@H](CC)F |&1:1,3|"_smiles;
  auto mol_or = "C[C@H](O)[C@H](CC)F |o1:1,3|"_smiles;
  auto mol_absolute = "C[C@H](O)[C@H](CC)F |a:1,3|"_smiles;
  auto diastereomer = "C[C@H](O)[C@@H](CC)F"_smiles;

  SubstructMatchParameters ps;
  ps.useChirality = true;
  ps.useEnhancedStereo = true;

  SECTION("achiral search matches anything") {
    CHECK_THAT(*mol_achiral, IsSubstructOf(*mol_chiral, ps));
    CHECK_THAT(*mol_achiral, IsSubstructOf(*mol_and, ps));
    CHECK_THAT(*mol_achiral, IsSubstructOf(*mol_or, ps));
    CHECK_THAT(*mol_achiral, IsSubstructOf(*mol_absolute, ps));
    CHECK_THAT(*mol_achiral, IsSubstructOf(*diastereomer, ps));
  }
  SECTION("chiral molecule is a substructure of AND or OR") {
    CHECK_THAT(*mol_chiral, !IsSubstructOf(*mol_achiral, ps));
    CHECK_THAT(*mol_chiral, IsSubstructOf(*mol_and, ps));
    CHECK_THAT(*mol_chiral, IsSubstructOf(*mol_or, ps));
    CHECK_THAT(*mol_chiral, !IsSubstructOf(*diastereomer, ps));
    CHECK_THAT(*mol_absolute, !IsSubstructOf(*mol_achiral, ps));
    CHECK_THAT(*mol_absolute, IsSubstructOf(*mol_and, ps));
    CHECK_THAT(*mol_absolute, IsSubstructOf(*mol_or, ps));
    CHECK_THAT(*mol_absolute, !IsSubstructOf(*diastereomer, ps));
  }
  SECTION("AND query only matches AND") {
    // because it means BOTH, and only AND includes both.
    CHECK_THAT(*mol_and, !IsSubstructOf(*mol_or, ps));
    CHECK_THAT(*mol_and, IsSubstructOf(*mol_and, ps));
    CHECK_THAT(*mol_and, !IsSubstructOf(*mol_absolute, ps));
    CHECK_THAT(*mol_and, !IsSubstructOf(*mol_chiral, ps));
    CHECK_THAT(*mol_and, !IsSubstructOf(*mol_achiral, ps));
  }
  SECTION("An OR query matches AND and OR") {
    // because AND is both, so it's a superset of the molecules described in
    // the OR
    CHECK_THAT(*mol_or, !IsSubstructOf(*mol_chiral, ps));
    CHECK_THAT(*mol_or, !IsSubstructOf(*mol_absolute, ps));
    CHECK_THAT(*mol_or, !IsSubstructOf(*diastereomer, ps));
    CHECK_THAT(*mol_or, IsSubstructOf(*mol_or, ps));
    CHECK_THAT(*mol_or, IsSubstructOf(*mol_and, ps));
  }
  SECTION("AND and OR match their enantiomer") {
    // This is, like, the point of And/Or
    auto enantiomer = "C[C@@H](O)[C@@H](CC)F"_smiles;
    CHECK_THAT(*enantiomer, IsSubstructOf(*mol_and, ps));
    CHECK_THAT(*enantiomer, IsSubstructOf(*mol_or, ps));
  }
  SECTION("But not some arbitrary diastereomer") {
    CHECK_THAT(*diastereomer, !IsSubstructOf(*mol_and, ps));
    CHECK_THAT(*diastereomer, !IsSubstructOf(*mol_or, ps));
  }
  SECTION("Mixed stereo groups include single stereo groups") {
    auto mol_mixed_or = "C[C@H](O)[C@H](CC)F |o1:1,o2:3|"_smiles;
    CHECK_THAT(*mol_mixed_or, !IsSubstructOf(*mol_or, ps));
    // OR refers to two of the 4 molecules that mol_mixed_or
    CHECK_THAT(*mol_or, IsSubstructOf(*mol_mixed_or, ps));

    auto mol_mixed_or2 = "C[C@H](O)[C@@H](CC)F |o1:1,o2:3|"_smiles;
    CHECK_THAT(*mol_mixed_or2, !IsSubstructOf(*mol_or, ps));
    CHECK_THAT(*mol_or, IsSubstructOf(*mol_mixed_or2, ps));

    // I'm not sure about these ones, but they should be symmetric:
    auto mol_mixed_or_and_abs = "C[C@H](O)[C@H](CC)F |o1:1|"_smiles;
    CHECK_THAT(*mol_mixed_or_and_abs, !IsSubstructOf(*mol_or, ps));
    CHECK_THAT(*mol_or, !IsSubstructOf(*mol_mixed_or_and_abs, ps));

    auto mol_mixed_or_and_abs2 = "C[C@@H](O)[C@H](CC)F |o1:1|"_smiles;
    CHECK_THAT(*mol_mixed_or_and_abs2, !IsSubstructOf(*mol_or, ps));
    CHECK_THAT(*mol_or, !IsSubstructOf(*mol_mixed_or_and_abs, ps));
  }
  SECTION("It's OK to match part of a stereo group, though") {
    auto mol_and_long = "F[C@@H](O)C[C@@H](CC)F |&1:1,3|"_smiles;
    auto mol_and_partial = "F[C@@H](O)C |&1:1|"_smiles;
    auto mol_or_long = "F[C@@H](O)C[C@@H](CC)F |o1:1,3|"_smiles;
    auto mol_or_partial = "F[C@@H](O)C |o1:1|"_smiles;

    CHECK_THAT(*mol_and_partial, IsSubstructOf(*mol_and_long, ps));
    CHECK_THAT(*mol_or_partial, IsSubstructOf(*mol_or_long, ps));
    CHECK_THAT(*mol_or_partial, IsSubstructOf(*mol_and_long, ps));
    CHECK_THAT(*mol_and_partial, !IsSubstructOf(*mol_or_long, ps));
  }
}

TEST_CASE("Github #4138: empty query produces non-empty results",
          "[substruct][bug]") {
  auto mol = "C1CCCCO1"_smiles;
  auto emol = ""_smiles;
  auto qry = "C"_smarts;
  auto eqry = ""_smarts;
  REQUIRE(mol);
  REQUIRE(qry);
  SECTION("empty query") {
    {
      auto matches = SubstructMatch(*mol, *eqry);
      CHECK(matches.empty());
    }
    {
      std::vector<MatchVectType> matches;
      CHECK(!SubstructMatch(*mol, *eqry, matches));
      CHECK(matches.empty());
    }
    {
      MatchVectType match;
      CHECK(!SubstructMatch(*mol, *eqry, match));
      CHECK(match.empty());
    }
  }
  SECTION("empty mol") {
    {
      auto matches = SubstructMatch(*emol, *qry);
      CHECK(matches.empty());
    }
    {
      std::vector<MatchVectType> matches;
      CHECK(!SubstructMatch(*emol, *qry, matches));
      CHECK(matches.empty());
    }
    {
      MatchVectType match;
      CHECK(!SubstructMatch(*emol, *qry, match));
      CHECK(match.empty());
    }
  }
}

TEST_CASE("Github #4558: GetSubstructMatches() loops at 43690 iterations",
          "[substruct][bug]") {
  // We need LOTS of water molecules here.
  auto num_mols = 22000u;
  std::stringstream smi;
  for (auto i = 1u; i < num_mols; ++i) {
    smi << "[H]O[H].";
  }
  smi << "[H]O[H]";  // last one (notice we started at 1)

  int debug = 0;
  bool sanitize = false;  // don't sanitize, it takes too long.
  std::unique_ptr<ROMol> mol(SmilesToMol(smi.str(), debug, sanitize));
  REQUIRE(mol);

  auto qry = "[H]O[H]"_smarts;

  SubstructMatchParameters ps;
  ps.uniquify = false;           // don't uniquify, it takes too long.
  ps.maxMatches = 3 * num_mols;  // exceed the numer of matches we expect

  auto matches = SubstructMatch(*mol, *qry, ps);
  CHECK(matches.size() == num_mols * 2);
}

TEST_CASE(
    "Github #888: GetSubstructMatches uniquify and maxMatches don't work well together ") {
  SECTION("Basics") {
    auto m = "CCCCCC"_smiles;
    auto q = "CC"_smarts;
    REQUIRE(m);
    REQUIRE(q);
    SubstructMatchParameters ps;
    ps.uniquify = false;
    ps.maxMatches = 4;
    auto matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == 4);

    ps.uniquify = true;
    matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == 4);

    ps.useChirality = true;
    matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == 4);
  }
  SECTION("interaction with chirality") {
    auto m = "C/C=C/C=C/C=C\\C=C/C=C/C"_smiles;
    auto q = "C/C=C/C"_smarts;
    REQUIRE(m);
    REQUIRE(q);
    SubstructMatchParameters ps;
    ps.uniquify = false;
    ps.maxMatches = 2;
    auto matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == 2);

    ps.uniquify = true;
    matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == 2);

    ps.useChirality = true;
    matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == 2);

    ps.maxMatches = 1000;
    matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == 3);
  }
  SECTION("interactions with recursive SMARTS") {
    {
      auto m = "N#CC#N"_smiles;
      REQUIRE(m);
      auto q = "[!$(*#*)]"_smarts;
      REQUIRE(q);
      SubstructMatchParameters ps;
      ps.uniquify = true;
      ps.maxMatches = 1;
      auto matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.empty());
    }
    {
      auto m = "N#CC#N"_smiles;
      REQUIRE(m);
      auto q = "[$(*#*)&!D1]"_smarts;
      REQUIRE(q);
      SubstructMatchParameters ps;
      ps.uniquify = true;
      auto matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.size() == 2);
    }
    {
      auto m = "N#CCC#N"_smiles;
      REQUIRE(m);
      auto q = "[!$(*#*)&!D1]-&!@[!$(*#*)&!D1]"_smarts;
      REQUIRE(q);
      SubstructMatchParameters ps;
      auto matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.empty());
    }
  }
}

TEST_CASE("Github #6017: add maxRecursiveMatches to SubstructMatchParameters") {
  SECTION("Basics") {
    auto m = "OCC(O)C(O)C(O)C(O)CO"_smiles;
    auto q = "[$(CO)][$(CO)]"_smarts;
    REQUIRE(m);
    REQUIRE(q);
    SubstructMatchParameters ps;
    ps.uniquify = true;
    {
      auto matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.size() == 5);
    }

    // if maxRecursiveMatches isn't larger than maxMatches this will fail
    ps.maxMatches = 3;
    {
      auto matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.size() == 3);
    }
  }
  SECTION("maxMatches larger than maxRecursiveMatches") {
    auto m = "OCC(O)C(O)C(O)C(O)CO"_smiles;
    auto q = "[$(CO)]C"_smarts;
    REQUIRE(m);
    REQUIRE(q);
    SubstructMatchParameters ps;
    ps.uniquify = true;
    ps.maxMatches = 3;
    ps.maxRecursiveMatches = 2;
    {
      auto matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.size() == 3);
    }
  }
}

TEST_CASE(
    "GitHub Issue #6983: SubstructMatch maxRecursiveMatches is not being honored",
    "[bug][substruct]") {
  constexpr unsigned num_atoms = 1005;
  std::string smiles;
  smiles.reserve(num_atoms * 2);

  // 'smiles' already contains 1 O, so start from 1
  // so we end up with 'num_atoms' water mols
  smiles += "O";
  for (unsigned i = 1; i < num_atoms; ++i) {
    smiles += ".O";
  }
  std::unique_ptr<RWMol> m(SmilesToMol(smiles));
  auto q = "[$(O)]"_smarts;
  REQUIRE(m);
  REQUIRE(q);

  SubstructMatchParameters ps;
  ps.maxMatches = num_atoms * 2;
  ps.maxRecursiveMatches = ps.maxMatches;
  {
    auto matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == num_atoms);
  }
}

TEST_CASE("pickling HasPropWithValue queries") {
  SubstructMatchParameters ps;
  SECTION("basics int") {
    auto mol = "CC"_smarts;
    auto target = "CC"_smiles;
    REQUIRE(mol);
    REQUIRE(target);

    RWMol mol2(*mol);
    RWMol mol3(*mol);

    mol->getAtomWithIdx(0)->expandQuery(makePropQuery<Atom, int>("foo", 1, 1));
    mol->getBondWithIdx(0)->expandQuery(makePropQuery<Bond, int>("bar", 1, 0));

    mol2.getAtomWithIdx(0)->expandQuery(makePropQuery<Atom, int>("foo", 1, 0));
    mol2.getBondWithIdx(0)->expandQuery(makePropQuery<Bond, int>("bar", 1, 0));
    mol3.getAtomWithIdx(0)->expandQuery(makePropQuery<Atom, int>("foo", 2, 0));
    mol3.getBondWithIdx(0)->expandQuery(makePropQuery<Bond, int>("bar", 2, 0));

    CHECK(SubstructMatch(*target, *mol, ps).size() == 0);
    CHECK(SubstructMatch(*target, mol2, ps).size() == 0);
    CHECK(SubstructMatch(*target, mol3, ps).size() == 0);
    target->getAtomWithIdx(0)->setProp<int>("foo", 2);
    target->getBondWithIdx(0)->setProp<int>("bar", 1);
    CHECK(SubstructMatch(*target, *mol, ps).size() == 1);
    CHECK(SubstructMatch(*target, mol2, ps).size() == 0);
    CHECK(SubstructMatch(*target, mol3, ps).size() == 0);

    {
      std::string pkl;
      MolPickler::pickleMol(*mol, pkl);
      RWMol pklmol(pkl);
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      CHECK(SubstructMatch(*target, pklmol, ps).size() == 1);
      // make sure we are idempotent in pickling
      CHECK(SubstructMatch(*target, *mol, ps).size() == 1);
    }
    {
      std::string pkl;
      MolPickler::pickleMol(mol2, pkl);
      RWMol pklmol(pkl);
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      CHECK(SubstructMatch(*target, pklmol, ps).size() == 0);
      // make sure we are idempotent in pickling
      CHECK(SubstructMatch(*target, mol2, ps).size() == 0);
    }
    {
      std::string pkl;
      MolPickler::pickleMol(mol3, pkl);
      RWMol pklmol(pkl);
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      CHECK(SubstructMatch(*target, pklmol, ps).size() == 0);
      // make sure we are idempotent in pickling
      CHECK(SubstructMatch(*target, mol3, ps).size() == 0);
    }
  }
  SECTION("basics string") {
    auto mol = "CC"_smarts;
    auto target = "CC"_smiles;
    REQUIRE(mol);
    REQUIRE(target);

    RWMol mol2(*mol);
    RWMol mol3(*mol);

    mol->getAtomWithIdx(0)->expandQuery(
        makePropQuery<Atom, std::string>("foo", "asdfs"));
    mol->getBondWithIdx(0)->expandQuery(
        makePropQuery<Bond, std::string>("bar", "dsafasdf"));

    mol2.getAtomWithIdx(0)->expandQuery(
        makePropQuery<Atom, std::string>("foo", "asdfs"));
    mol2.getBondWithIdx(0)->expandQuery(
        makePropQuery<Bond, std::string>("bar", "dsa"));
    mol3.getAtomWithIdx(0)->expandQuery(
        makePropQuery<Atom, std::string>("foo", "asd"));
    mol3.getBondWithIdx(0)->expandQuery(
        makePropQuery<Bond, std::string>("bar", "dsafasdf"));

    CHECK(SubstructMatch(*target, *mol, ps).size() == 0);
    CHECK(SubstructMatch(*target, mol2, ps).size() == 0);
    CHECK(SubstructMatch(*target, mol3, ps).size() == 0);
    target->getAtomWithIdx(0)->setProp<std::string>("foo", "asdfs");
    target->getBondWithIdx(0)->setProp<std::string>("bar", "dsafasdf");
    CHECK(SubstructMatch(*target, *mol, ps).size() == 1);
    CHECK(SubstructMatch(*target, mol2, ps).size() == 0);
    CHECK(SubstructMatch(*target, mol3, ps).size() == 0);

    {
      std::string pkl;
      MolPickler::pickleMol(*mol, pkl);
      RWMol pklmol(pkl);
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      REQUIRE(pklmol.getBondWithIdx(0)->hasQuery());
      CHECK(SubstructMatch(*target, pklmol, ps).size() == 1);
      // make sure we are idempotent in pickling
      CHECK(SubstructMatch(*target, *mol, ps).size() == 1);
    }
    {
      std::string pkl;
      MolPickler::pickleMol(mol2, pkl);
      RWMol pklmol(pkl);
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      REQUIRE(pklmol.getBondWithIdx(0)->hasQuery());
      CHECK(SubstructMatch(*target, pklmol, ps).size() == 0);
      // make sure we are idempotent in pickling
      CHECK(SubstructMatch(*target, mol2, ps).size() == 0);
    }
    {
      std::string pkl;
      MolPickler::pickleMol(mol3, pkl);
      RWMol pklmol(pkl);
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      REQUIRE(pklmol.getBondWithIdx(0)->hasQuery());
      CHECK(SubstructMatch(*target, pklmol, ps).size() == 0);
      // make sure we are idempotent in pickling
      CHECK(SubstructMatch(*target, mol3, ps).size() == 0);
    }
  }
  SECTION("basics EBV") {
    auto mol = "CC"_smarts;
    auto target = "CC"_smiles;
    REQUIRE(mol);
    REQUIRE(target);

    ExplicitBitVect bv(10);
    bv.setBit(0);
    bv.setBit(2);
    bv.setBit(3);
    bv.setBit(5);
    bv.setBit(7);
    bv.setBit(9);

    RWMol mol2(*mol);
    RWMol mol3(*mol);

    mol->getAtomWithIdx(0)->expandQuery(
        makePropQuery<Atom, ExplicitBitVect>("foo", bv, 0.0));
    mol->getBondWithIdx(0)->expandQuery(
        makePropQuery<Bond, ExplicitBitVect>("bar", bv, 0.0));
    ExplicitBitVect bv2(bv);
    bv2.unsetBit(9);
    mol2.getAtomWithIdx(0)->expandQuery(
        makePropQuery<Atom, ExplicitBitVect>("foo", bv2, 0.0));
    mol3.getBondWithIdx(0)->expandQuery(
        makePropQuery<Bond, ExplicitBitVect>("bar", bv2, 0.0));

    CHECK(SubstructMatch(*target, *mol, ps).size() == 0);
    CHECK(SubstructMatch(*target, mol2, ps).size() == 0);
    CHECK(SubstructMatch(*target, mol3, ps).size() == 0);

    target->getAtomWithIdx(0)->setProp<ExplicitBitVect>("foo", bv);
    target->getBondWithIdx(0)->setProp<ExplicitBitVect>("bar", bv);
    CHECK(SubstructMatch(*target, *mol, ps).size() == 1);
    CHECK(SubstructMatch(*target, mol2, ps).size() == 0);
    CHECK(SubstructMatch(*target, mol3, ps).size() == 0);
    {
      std::string pkl;
      MolPickler::pickleMol(*mol, pkl);
      RWMol pklmol(pkl);
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      REQUIRE(pklmol.getBondWithIdx(0)->hasQuery());
      CHECK(SubstructMatch(*target, pklmol, ps).size() == 1);
      // make sure we are idempotent in pickling
      CHECK(SubstructMatch(*target, *mol, ps).size() == 1);
    }
    {
      std::string pkl;
      MolPickler::pickleMol(mol2, pkl);
      RWMol pklmol(pkl);
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      REQUIRE(pklmol.getBondWithIdx(0)->hasQuery());
      CHECK(SubstructMatch(*target, pklmol, ps).size() == 0);
      // make sure we are idempotent in pickling
      CHECK(SubstructMatch(*target, mol2, ps).size() == 0);
    }
    {
      std::string pkl;
      MolPickler::pickleMol(mol3, pkl);
      RWMol pklmol(pkl);
      REQUIRE(pklmol.getAtomWithIdx(0)->hasQuery());
      REQUIRE(pklmol.getBondWithIdx(0)->hasQuery());
      CHECK(SubstructMatch(*target, pklmol, ps).size() == 0);
      // make sure we are idempotent in pickling
      CHECK(SubstructMatch(*target, mol3, ps).size() == 0);
    }
  }
}

TEST_CASE("specified query matches unspecified atom") {
  SECTION("atom basics") {
    auto q = "F[C@](Cl)(Br)C"_smarts;
    REQUIRE(q);

    auto m1 = "F[C@](Cl)(Br)C"_smiles;
    REQUIRE(m1);
    auto m2 = "FC(Cl)(Br)C"_smiles;
    REQUIRE(m2);
    auto m3 = "F[C@@](Cl)(Br)C"_smiles;
    REQUIRE(m3);

    SubstructMatchParameters ps;
    ps.useChirality = true;
    CHECK(SubstructMatch(*m1, *q, ps).size() == 1);
    CHECK(SubstructMatch(*m2, *q, ps).empty());
    CHECK(SubstructMatch(*m3, *q, ps).empty());

    ps.specifiedStereoQueryMatchesUnspecified = true;
    CHECK(SubstructMatch(*m1, *q, ps).size() == 1);
    CHECK(SubstructMatch(*m2, *q, ps).size() == 1);
    CHECK(SubstructMatch(*m3, *q, ps).empty());
  }
  SECTION("bond basics") {
    auto q = "F/C=C/Br"_smarts;
    REQUIRE(q);

    auto m1 = "F/C=C/Br"_smiles;
    REQUIRE(m1);
    auto m2 = "FC=CBr"_smiles;
    REQUIRE(m2);
    auto m3 = "F/C=C\\Br"_smiles;
    REQUIRE(m3);

    SubstructMatchParameters ps;
    ps.useChirality = true;
    CHECK(SubstructMatch(*m1, *q, ps).size() == 1);
    CHECK(SubstructMatch(*m2, *q, ps).empty());
    CHECK(SubstructMatch(*m3, *q, ps).empty());

    ps.specifiedStereoQueryMatchesUnspecified = true;
    CHECK(SubstructMatch(*m1, *q, ps).size() == 1);
    CHECK(SubstructMatch(*m2, *q, ps).size() == 1);
    CHECK(SubstructMatch(*m3, *q, ps).empty());
  }
}

TEST_CASE(
    "Github 8162: conjugated triple bonds match aromatic bonds with aromaticMatchesConjugated") {
  SECTION("as reported") {
    auto qry = R"CTAB(ACS Document 1996
  ChemDraw01092510212D

  0  0  0     0  0              0 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 4 3 0 0 0
M  V30 BEGIN ATOM
M  V30 1 N 0.357236 0.412500 0.000000 0
M  V30 2 C 1.071707 0.000000 0.000000 0
M  V30 3 C -0.357236 0.000000 0.000000 0
M  V30 4 N -1.071707 -0.412500 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 1 3
M  V30 3 3 3 4
M  V30 END BOND
M  V30 END CTAB
M  END)CTAB"_ctab;
    REQUIRE(qry);
    auto mol = "CN1C=NC=C1"_smiles;
    REQUIRE(mol);
    SubstructMatchParameters ps;
    ps.aromaticMatchesConjugated = true;
    CHECK(SubstructMatch(*mol, *qry, ps).empty());
  }

  SECTION("details") {
    auto m_triple = "C#N"_smiles;
    REQUIRE(m_triple);
    m_triple->getBondWithIdx(0)->setIsConjugated(true);
    auto m_double = "C=N"_smiles;
    REQUIRE(m_double);
    m_double->getBondWithIdx(0)->setIsConjugated(true);
    auto m_single = "CN"_smiles;
    REQUIRE(m_single);
    m_single->getBondWithIdx(0)->setIsConjugated(true);
    auto m_aromatic = "CN"_smiles;
    REQUIRE(m_aromatic);
    m_aromatic->getBondWithIdx(0)->setBondType(Bond::AROMATIC);
    m_aromatic->getBondWithIdx(0)->setIsAromatic(true);
    m_aromatic->getBondWithIdx(0)->setIsConjugated(true);

    SubstructMatchParameters ps;
    ps.aromaticMatchesConjugated = true;
    CHECK(SubstructMatch(*m_triple, *m_aromatic, ps).empty());
    CHECK(SubstructMatch(*m_aromatic, *m_triple, ps).empty());

    CHECK(SubstructMatch(*m_double, *m_aromatic, ps).size() == 1);
    CHECK(SubstructMatch(*m_aromatic, *m_double, ps).size() == 1);
    CHECK(SubstructMatch(*m_single, *m_aromatic, ps).size() == 1);
    CHECK(SubstructMatch(*m_aromatic, *m_single, ps).size() == 1);
  }
}

TEST_CASE("Github #7295", "CIS/TRANS in aromatic ring") {
  SECTION("Smart CIS/TRANS bonds should match single or aromatic") {
    SubstructMatchParameters ps;

    auto query =
        "[O:1]=[c:2]1/[c:3](=[C:4]/[c:5]2:[c:10]:[c:9]:[c:8]:[c:7]:[c:6]:2):[s:11]:[c:12]2:[n:13]:1-[N:14]-[C:15]-[N:20]-[N:21]=2"_smarts;
    auto mol =
        "[O:1]=[c:2]1/[c:3](=[CH:4]/[c:5]2[cH:6][cH:7][cH:8][cH:9][cH:10]2)[s:11][c:12]2[n:13]1[NH:14][C:15]1([CH2:16][CH2:17][CH2:18][CH2:19]1)[NH:20][N:21]=2"_smiles;
    CHECK(SubstructMatch(*mol, *query, ps).size() == 1);
    ps.useChirality = true;
    CHECK(SubstructMatch(*mol, *query, ps).size() == 1);
    auto mol2 =
        "[O:1]=[c:2]1\\[c:3](=[CH:4]/[c:5]2[cH:6][cH:7][cH:8][cH:9][cH:10]2)[s:11][c:12]2[n:13]1[NH:14][C:15]1([CH2:16][CH2:17][CH2:18][CH2:19]1)[NH:20][N:21]=2"_smiles;
    CHECK(SubstructMatch(*mol2, *query, ps).size() == 0);
  }
}

TEST_CASE(
    "Github #8485: Allow single/double bonds to match aromatic in substructure search") {
  SECTION("basics") {
    auto m = "C1=CC=CC=C1"_smiles;
    REQUIRE(m);
    SubstructMatchParameters ps;
    ps.aromaticMatchesSingleOrDouble = true;

    {
      auto q = "[#6]:[#6]"_smarts;
      REQUIRE(q);
      CHECK(!SubstructMatch(*m, *q).empty());
      CHECK(!SubstructMatch(*m, *q, ps).empty());
    }
    {
      auto q = "C-C"_smiles;
      REQUIRE(q);
      CHECK(SubstructMatch(*m, *q).empty());
      CHECK(!SubstructMatch(*m, *q, ps).empty());
    }
    {
      auto q = "C=C"_smiles;
      REQUIRE(q);
      CHECK(SubstructMatch(*m, *q).empty());
      CHECK(!SubstructMatch(*m, *q, ps).empty());
    }
  }
  SECTION("as reported") {
    auto m = "C1=CC2=C(OC1=O)C(=CC=C2)C(=O)O"_smiles;
    REQUIRE(m);
    auto q = "CC(=O)OC1=CC=CC=C1C(=O)O"_smiles;
    REQUIRE(q);
    SubstructMatchParameters ps;
    ps.aromaticMatchesSingleOrDouble = true;
    CHECK(SubstructMatch(*m, *q).empty());
    CHECK(!SubstructMatch(*m, *q, ps).empty());
  }
  SECTION("symmetry") {
    auto m1 = "C1=CC=CC=C1"_smiles;
    REQUIRE(m1);
    auto m2 = "C1CCCCC1"_smiles;
    REQUIRE(m2);
    CHECK(SubstructMatch(*m1, *m2).empty());
    CHECK(SubstructMatch(*m2, *m1).empty());
    SubstructMatchParameters ps;
    ps.aromaticMatchesSingleOrDouble = true;
    CHECK(!SubstructMatch(*m1, *m2, ps).empty());
    CHECK(!SubstructMatch(*m2, *m1, ps).empty());
  }
}

TEST_CASE("extra atom and bond queries") {
  SECTION("basics") {
    auto m = "CCCC"_smiles;
    REQUIRE(m);
    m->getAtomWithIdx(1)->setFlags(0x3);
    m->getAtomWithIdx(2)->setFlags(0x5);
    m->getBondWithIdx(1)->setFlags(0x7);

    auto q = "CC"_smiles;
    REQUIRE(q);
    q->getAtomWithIdx(0)->setFlags(0x5);
    q->getAtomWithIdx(1)->setFlags(0x3);
    q->getBondWithIdx(0)->setFlags(0x7);

    SubstructMatchParameters ps;
    auto matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == 3);

    {
      SubstructMatchParameters ps;
      auto atomQuery = [](const Atom &queryAtom,
                          const Atom &targetAtom) -> bool {
        return queryAtom.getFlags() == targetAtom.getFlags();
      };
      ps.extraAtomCheck = atomQuery;
      auto matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.size() == 1);
      CHECK(matches[0][0].second == 2);
      CHECK(matches[0][1].second == 1);
    }
    {
      SubstructMatchParameters ps;
      auto bondQuery = [](const Bond &query, const Bond &target) -> bool {
        return query.getFlags() == target.getFlags();
      };
      ps.extraBondCheck = bondQuery;
      auto matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.size() == 1);
      CHECK(matches[0][0].second == 1);
      CHECK(matches[0][1].second == 2);
    }
  }
  SECTION("extra atom and bond checks override defaults") {
    auto m = "CCCC"_smiles;
    REQUIRE(m);
    m->getAtomWithIdx(1)->setFlags(0x3);
    m->getAtomWithIdx(2)->setFlags(0x5);
    m->getBondWithIdx(1)->setFlags(0x7);

    auto q = "O=C"_smiles;
    REQUIRE(q);
    q->getAtomWithIdx(0)->setFlags(0x5);
    q->getAtomWithIdx(1)->setFlags(0x3);
    q->getBondWithIdx(0)->setFlags(0x7);

    SubstructMatchParameters ps;
    auto matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.empty());

    auto atomQuery = [](const Atom &queryAtom, const Atom &targetAtom) -> bool {
      return queryAtom.getFlags() == targetAtom.getFlags();
    };
    auto bondQuery = [](const Bond &query, const Bond &target) -> bool {
      return query.getFlags() == target.getFlags();
    };
    ps.extraAtomCheck = atomQuery;
    ps.extraBondCheck = bondQuery;
    matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.empty());
    ps.extraAtomCheckOverridesDefaultCheck = true;
    ps.extraBondCheckOverridesDefaultCheck = true;
    matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.size() == 1);
    CHECK(matches[0][0].second == 2);
    CHECK(matches[0][1].second == 1);

    // either of the options by themselves does not work:
    ps.extraAtomCheckOverridesDefaultCheck = false;
    matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.empty());

    ps.extraAtomCheckOverridesDefaultCheck = true;
    ps.extraBondCheckOverridesDefaultCheck = false;
    matches = SubstructMatch(*m, *q, ps);
    CHECK(matches.empty());
  }

  SECTION("3D") {
    auto m = "CCCC |(0,0,0;1,0,0;2,0,0;3,0,0)|"_smiles;
    REQUIRE(m);
    auto q = "CC |(3,0,0;2,0,0)|"_smiles;
    REQUIRE(q);
    {
      SubstructMatchParameters ps;
      auto atomQuery = [](const Atom &queryAtom,
                          const Atom &targetAtom) -> bool {
        auto qconf = queryAtom.getOwningMol().getConformer();
        auto tconf = targetAtom.getOwningMol().getConformer();
        auto qpos = qconf.getAtomPos(queryAtom.getIdx());
        auto tpos = tconf.getAtomPos(targetAtom.getIdx());
        auto dist = (qpos - tpos).length();
        return dist < 0.1;
      };
      auto matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.size() == 3);

      ps.extraAtomCheck = atomQuery;
      matches = SubstructMatch(*m, *q, ps);
      CHECK(matches.size() == 1);
      CHECK(matches[0][0].second == 3);
      CHECK(matches[0][1].second == 2);
    }
  }
  SECTION("AtomCoordsMatchFunctor") {
    auto m = "CCCC |(0,0,0;1,0,0;2,0,0;3,0,0)|"_smiles;
    REQUIRE(m);
    auto q = "CC |(3,0,0.1;2,0,0)|"_smiles;
    REQUIRE(q);
    SubstructMatchParameters ps;
    AtomCoordsMatchFunctor atomQuery;
    // I "<heart>" C++ syntax
    ps.extraAtomCheck =
        std::bind(&AtomCoordsMatchFunctor::operator(), &atomQuery,
                  std::placeholders::_1, std::placeholders::_2);
    {
      auto matches = SubstructMatch(*m, *q, ps);
      REQUIRE(matches.empty());
    }
    atomQuery.d_tol2 = 0.15 * 0.15;
    {
      auto matches = SubstructMatch(*m, *q, ps);
      REQUIRE(matches.size() == 1);
      CHECK(matches[0][0].second == 3);
      CHECK(matches[0][1].second == 2);
    }
    {
      ROMol mcp(*m);
      mcp.clearConformers();
      auto matches = SubstructMatch(mcp, *q, ps);
      CHECK(matches.empty());
    }
    {
      ROMol qcp(*q);
      qcp.clearConformers();
      auto matches = SubstructMatch(*m, qcp, ps);
      CHECK(matches.empty());
    }
    {
      ROMol mcp(*m);
      mcp.clearConformers();
      ROMol qcp(*q);
      qcp.clearConformers();
      auto matches = SubstructMatch(mcp, qcp, ps);
      CHECK(matches.empty());
    }
    {
      // specifying conformer ID on the molecule
      ROMol mcp(*m);
      Conformer *conf = new Conformer(mcp.getConformer());
      mcp.getConformer().getAtomPos(3).z += 10;
      auto cid = mcp.addConformer(conf, true);
      auto matches = SubstructMatch(mcp, *q, ps);
      CHECK(matches.empty());

      SubstructMatchParameters ps2;
      AtomCoordsMatchFunctor atomQuery2(cid, -1, .15);
      ps2.extraAtomCheck =
          std::bind(&AtomCoordsMatchFunctor::operator(), &atomQuery2,
                    std::placeholders::_1, std::placeholders::_2);
      matches = SubstructMatch(mcp, *q, ps2);
      REQUIRE(matches.size() == 1);
      CHECK(matches[0][0].second == 3);
      CHECK(matches[0][1].second == 2);
    }
    {
      // specifying conformer ID on the query
      ROMol qcp(*q);
      Conformer *conf = new Conformer(qcp.getConformer());
      qcp.getConformer().getAtomPos(0).z += 10;
      auto cid = qcp.addConformer(conf, true);
      auto matches = SubstructMatch(*m, qcp, ps);
      CHECK(matches.empty());

      SubstructMatchParameters ps2;
      AtomCoordsMatchFunctor atomQuery2(-1, cid, .15);
      ps2.extraAtomCheck =
          std::bind(&AtomCoordsMatchFunctor::operator(), &atomQuery2,
                    std::placeholders::_1, std::placeholders::_2);
      matches = SubstructMatch(*m, qcp, ps2);
      REQUIRE(matches.size() == 1);
      CHECK(matches[0][0].second == 3);
      CHECK(matches[0][1].second == 2);
    }
  }
}
TEST_CASE("quick return when the query has more atoms than the molecule") {
  SECTION("basics") {
    SubstructMatchParameters ps;
    bool touched = false;
    auto atomQuery = [&touched](const Atom &, const Atom &) -> bool {
      touched = true;
      return true;
    };
    ps.extraAtomCheck = atomQuery;
    auto mol = "CC"_smiles;
    REQUIRE(mol);
    auto qry = "CCC"_smarts;
    REQUIRE(qry);
    auto matches = SubstructMatch(*mol, *qry, ps);
    CHECK(matches.empty());
    CHECK(!touched);
  }
}

#ifdef RDK_TEST_MULTITHREADED
TEST_CASE("Test early termination of Substructure Matching") {
  constexpr const char *molBlock = R"(
     RDKit          3D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 38 37 0 0 1
M  V30 BEGIN ATOM
M  V30 1 O -8.024222 -0.715013 -1.425119 0
M  V30 2 C -8.103944 2.094831 3.935276 0
M  V30 3 C -7.855502 5.047772 3.862929 0
M  V30 4 N -8.022501 3.875095 3.016789 0
M  V30 5 C -8.285463 4.220999 1.630734 0
M  V30 6 H -7.696213 4.758063 4.910916 0
M  V30 7 H -6.986720 5.654843 3.558860 0
M  V30 8 H -8.741671 5.704396 3.841010 0
M  V30 9 H -8.409979 3.312855 1.033695 0
M  V30 10 H -9.200918 4.829527 1.523497 0
M  V30 11 H -7.459384 4.805200 1.191633 0
M  V30 12 C -5.244756 2.507112 5.180590 0
M  V30 13 N -6.403091 1.673744 4.911170 0
M  V30 14 C -6.258602 0.324076 5.437228 0
M  V30 15 H -5.397909 3.515043 4.781177 0
M  V30 16 H -5.048413 2.598612 6.262184 0
M  V30 17 H -4.329306 2.101112 4.718062 0
M  V30 18 H -7.142759 -0.286087 5.203700 0
M  V30 19 H -5.386809 -0.196867 5.007543 0
M  V30 20 H -6.140076 0.318047 6.533595 0
M  V30 21 C -7.533190 -0.221904 2.013029 0
M  V30 22 N -8.527885 0.696166 2.548649 0
M  V30 23 C -9.877789 0.334620 2.146322 0
M  V30 24 H -6.526208 0.060613 2.341771 0
M  V30 25 H -7.709596 -1.262759 2.337075 0
M  V30 26 H -7.533190 -0.221904 0.910653 0
M  V30 27 H -10.608744 1.041371 2.555060 0
M  V30 28 H -9.988912 0.338721 1.049135 0
M  V30 29 H -10.161435 -0.671969 2.499294 0
M  V30 30 C -9.660315 1.664325 6.607604 0
M  V30 31 N -9.643847 2.175405 5.247830 0
M  V30 32 C -10.887882 2.843906 4.901017 0
M  V30 33 H -8.719010 1.155320 6.842548 0
M  V30 34 H -9.794663 2.468761 7.351980 0
M  V30 35 H -10.479173 0.941165 6.764630 0
M  V30 36 H -10.839119 3.258557 3.886413 0
M  V30 37 H -11.750360 2.156219 4.937816 0
M  V30 38 H -11.111989 3.682293 5.583119 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 4 2
M  V30 2 1 4 3
M  V30 3 1 5 4
M  V30 4 1 6 3
M  V30 5 1 7 3
M  V30 6 1 8 3
M  V30 7 1 9 5
M  V30 8 1 10 5
M  V30 9 1 11 5
M  V30 10 1 13 2
M  V30 11 1 13 12
M  V30 12 1 14 13
M  V30 13 1 15 12
M  V30 14 1 16 12
M  V30 15 1 17 12
M  V30 16 1 18 14
M  V30 17 1 19 14
M  V30 18 1 20 14
M  V30 19 1 22 2
M  V30 20 1 22 21
M  V30 21 1 23 22
M  V30 22 1 24 21
M  V30 23 1 25 21
M  V30 24 9 1 26
M  V30 25 1 26 21
M  V30 26 1 27 23
M  V30 27 1 28 23
M  V30 28 1 29 23
M  V30 29 1 31 2
M  V30 30 1 31 30
M  V30 31 1 32 31
M  V30 32 1 33 30
M  V30 33 1 34 30
M  V30 34 1 35 30
M  V30 35 1 36 32
M  V30 36 1 37 32
M  V30 37 1 38 32
M  V30 END BOND
M  V30 END CTAB
M  END
)";

  v2::FileParsers::MolFileParserParams params{.sanitize = false};
  auto mol = v2::FileParsers::MolFromMolBlock(molBlock, params);
  REQUIRE(mol);

  using namespace std::chrono_literals;

  // create one thread for SubstructMatch...
  std::thread cgThread([&mol]() {
    // this search takes ~8 seconds on my desktop, so it should
    // be long enough to allow the interrupt thread to do its thing
    SubstructMatch(*mol, *mol);
  });
  // ... then another one to raise SIGINT
  std::thread interruptThread([]() {
    // sleep for a bit to allow for a few iterations, then
    // trigger the interrupt signal
    std::this_thread::sleep_for(100ms);
    std::raise(SIGINT);
  });
  cgThread.join();
  interruptThread.join();
}
#endif

TEST_CASE("recursive matcher and query initialization") {
  auto mol = "CC=C"_smiles;
  REQUIRE(mol);
  auto qry = "[C;!$(C=C)]C"_smarts;
  REQUIRE(qry);
  CHECK(hasUninitializedRecursiveQuery(*qry->getAtomWithIdx(0)));
  CHECK(!hasUninitializedRecursiveQuery(*qry->getAtomWithIdx(1)));
  CHECK(!hasRecursiveQuery(*qry->getAtomWithIdx(1)));
  SECTION("basics") {
    // do the substructure match
    SubstructMatchParameters ps;
    auto matches = SubstructMatch(*mol, *qry, ps);
    CHECK(matches.size() == 1);
    // the recursive query should now be initialized
    CHECK(!hasUninitializedRecursiveQuery(*qry->getAtomWithIdx(0)));
  }
  SECTION("MatchSubqueries initializes the recursive query") {
    // call MatchSubqueries directly, which should initialize the recursive
    // query
    SubstructMatchParameters ps;
    detail::SUBQUERY_MAP subqueryMap;
    std::vector<RecursiveStructureQuery *> lockedQueries;
    detail::MatchSubqueries(*mol, qry->getAtomWithIdx(0)->getQuery(), ps,
                            subqueryMap, lockedQueries);
    // the recursive query should now be initialized
    CHECK(!hasUninitializedRecursiveQuery(*qry->getAtomWithIdx(0)));
  }
}
TEST_CASE("SubstructMatchParameters JSON round trip") {
  SECTION("generic matchers and atom/bond properties survive") {
    SubstructMatchParameters ps;
    ps.useChirality = true;
    ps.useGenericMatchers = true;
    ps.atomProperties = {"atomLabel", "molFileValue"};
    ps.bondProperties = {"bondProp"};
    ps.maxMatches = 7;
    auto json = substructMatchParamsToJSON(ps);

    SubstructMatchParameters ps2;
    updateSubstructMatchParamsFromJSON(ps2, json);
    CHECK(ps2.useChirality);
    CHECK(ps2.useGenericMatchers);
    CHECK(ps2.atomProperties == ps.atomProperties);
    CHECK(ps2.bondProperties == ps.bondProperties);
    CHECK(ps2.maxMatches == 7);
  }
  SECTION("missing keys leave the current values alone") {
    SubstructMatchParameters ps;
    ps.useGenericMatchers = true;
    ps.atomProperties = {"atomLabel"};
    updateSubstructMatchParamsFromJSON(ps, R"JSON({"maxMatches": 5})JSON");
    CHECK(ps.useGenericMatchers);
    CHECK(ps.atomProperties == std::vector<std::string>{"atomLabel"});
    CHECK(ps.maxMatches == 5);
  }
  SECTION("an empty array clears the properties") {
    SubstructMatchParameters ps;
    ps.atomProperties = {"atomLabel"};
    updateSubstructMatchParamsFromJSON(ps, R"JSON({"atomProperties": []})JSON");
    CHECK(ps.atomProperties.empty());
  }
  SECTION("default parameters still round trip") {
    SubstructMatchParameters ps;
    SubstructMatchParameters ps2;
    ps2.atomProperties = {"stale"};
    ps2.useGenericMatchers = true;
    updateSubstructMatchParamsFromJSON(ps2, substructMatchParamsToJSON(ps));
    CHECK(!ps2.useGenericMatchers);
    // an empty vector is not written, so it can't clear an existing value
    CHECK(ps2.atomProperties == std::vector<std::string>{"stale"});
  }
}
