//
//  Copyright (C) 2025 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <catch2/catch_all.hpp>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/test_fixtures.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/Substruct/SubstructMatch.h>

using namespace RDKit;

TEST_CASE("Github #8424: direction on aromatic bonds in SMARTS") {
  SECTION("simplified") {
    auto m = "C/N=c1/[nH]cc(Br)nc1"_smiles;
    REQUIRE(m);
    auto smarts = MolToSmarts(*m);
    CHECK(smarts == "[#6]/[#7]=[#6]1/[#7]:[#6]:[#6](-[#35]):[#7]:[#6]:1");
  }
  SECTION("as reported") {
    auto m =
        "CN1C(=O)CN(c2cc(C3CC3)cn3cc(CC(=O)N/N=c4\\cnc(Br)c[nH]4)nc23)C1=O"_smiles;
    REQUIRE(m);
    auto smarts = MolToSmarts(*m);
    // should have slashes in both directions
    CHECK(smarts.find("/") != std::string::npos);
    CHECK(smarts.find("\\") != std::string::npos);
  }
}

TEST_CASE("repeated explicit H counts and charges") {
  SECTION("h counts") {
    std::vector<std::string> smartses = {
        "[N&H3&H0]",
        "[N&H0&H3]",
    };
    for (const auto &smarts : smartses) {
      INFO(smarts);
      auto m = v2::SmilesParse::MolFromSmarts(smarts);
      REQUIRE(m);
      CHECK(m->getAtomWithIdx(0)->getNoImplicit());
      CHECK(m->getAtomWithIdx(0)->getNumExplicitHs() == 0);
    }
  }
  SECTION("charges") {
    std::vector<std::string> smartses = {"[N&+&+0]", "[N&+0&+2]"};
    for (const auto &smarts : smartses) {
      INFO(smarts);
      auto m = v2::SmilesParse::MolFromSmarts(smarts);
      REQUIRE(m);
      CHECK(m->getAtomWithIdx(0)->getFormalCharge() == 0);
    }
  }
}

TEST_CASE("implicit Hs from SMILES should not make it into SMARTS") {
  SECTION("aromatic N") {
    auto m = "c1ccc[nH]1"_smiles;
    REQUIRE(m);
    auto smarts = MolToSmarts(*m);
    CHECK(smarts == "[#6]1:[#6]:[#6]:[#6]:[#7]:1");
  }
  SECTION("chirality") {
    // as of this writing, we still keep Hs in the SMARTS for chiral centers.
    //   it's inconsistent to do so, but we have explicitly punted on fixing
    //   this for now.
    auto m = "C[C@H](N)F"_smiles;
    REQUIRE(m);
    auto smarts = MolToSmarts(*m);
    CHECK(smarts == "[#6]-[#6@H](-[#7])-[#9]");
  }
}

void checkMatches(const std::string &smarts, const std::string &smiles,
                  unsigned int nMatches, unsigned int lenFirst,
                  bool addHs = false) {
  // utility function that will find the matches between a smarts and smiles
  // if they match the expected values
  //  smarts : smarts string
  //  smiles : smiles string
  //  nMatches : expected number of matches
  //  lenFirst : length of the first match
  //
  // Return the list of all matches just in case want to do additional testing
  INFO(smarts + " " + smiles);
  auto matcher = v2::SmilesParse::MolFromSmarts(smarts);
  REQUIRE(matcher);
  // we will at the same time test the serialization:
  std::string pickle;
  MolPickler::pickleMol(*matcher, pickle);
  ROMol matcher2(pickle);

  auto mol = v2::SmilesParse::MolFromSmiles(smiles);
  REQUIRE(mol);
  if (addHs) {
    MolOps::addHs(*mol);
  }
  MolOps::findSSSR(*mol);

  MatchVectType mV;
  auto matches = SubstructMatch(*mol, *matcher, mV);
  CHECK(matches);
  CHECK(mV.size() == lenFirst);
  std::vector<MatchVectType> mVV;
  auto uniquify = true;
  auto matchCount = SubstructMatch(*mol, *matcher, mVV, uniquify);
  CHECK(matchCount == nMatches);
  CHECK(mVV[0].size() == lenFirst);

  matches = SubstructMatch(*mol, matcher2, mV);
  CHECK(matches);
  CHECK(mV.size() == lenFirst);
  matchCount = SubstructMatch(*mol, matcher2, mVV, true);
  CHECK(matchCount == nMatches);
  CHECK(mVV[0].size() == lenFirst);
}

TEST_CASE("k SMARTS extensions") {
  SECTION("parsing and writing") {
    auto q = "[k4]"_smarts;
    REQUIRE(q);
    auto smarts = MolToSmarts(*q);
    CHECK(smarts == "[k4]");
  }
  SECTION("matching") {
    auto m = "C1CC2N1CCCCCC2"_smiles;
    REQUIRE(m);
    auto k4 = "[k4]"_smarts;
    REQUIRE(k4);
    std::vector<MatchVectType> matches;
    CHECK(SubstructMatch(*m, *k4, matches));
    CHECK(matches.size() == 4);
    auto q4 = "[r4]"_smarts;
    REQUIRE(q4);
    CHECK(SubstructMatch(*m, *q4, matches));
    CHECK(matches.size() == 4);
    auto k8 = "[k8]"_smarts;
    REQUIRE(k8);
    CHECK(SubstructMatch(*m, *k8, matches));
    CHECK(matches.size() == 8);
    auto q8 = "[r8]"_smarts;
    REQUIRE(q8);
    CHECK(SubstructMatch(*m, *q8, matches));
    CHECK(matches.size() == 6);
  }
  SECTION("ranges") {
    std::string smiles = "C1CC2N1CCCCCC2C";
    std::vector<std::pair<std::string, size_t>> smartses = {
        {"[r{4-5}]", 4},  {"[k{4-5}]", 4},  {"[k{4-}]", 10}, {"[r{4-}]", 10},
        {"[k{-5}]", 4},   {"[k{8-}]", 8},   {"[r{8-}]", 6},  {"[r{4-8}]", 10},
        {"[!r{4-5}]", 7}, {"[!k{4-5}]", 7}, {"[!k{4-}]", 1}, {"[!r{4-}]", 1},
        {"[!k{-5}]", 7},  {"[!k{8-}]", 3},  {"[!r{8-}]", 5}, {"[!r{4-8}]", 1},
        {"[k]", 10},      {"[r]", 10},      {"[!k]", 1},     {"[!r]", 1},
    };
    for (const auto &[sma, val] : smartses) {
      checkMatches(sma, smiles, val, 1);
    }
  }
}

TEST_CASE("Github #9247: chirality lost inside recursive SMARTS") {
  auto m = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"_smiles;
  REQUIRE(m);

  SECTION("non-recursive pattern matches with chirality") {
    auto patt = "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"_smarts;
    REQUIRE(patt);
    MatchVectType mv;
    CHECK(SubstructMatch(*m, *patt, mv, true, true));
  }
  SECTION("equivalent recursive pattern should also match with chirality") {
    auto patt = "[$(OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O)]"_smarts;
    REQUIRE(patt);
    MatchVectType mv;
    CHECK(SubstructMatch(*m, *patt, mv, true, true));
  }
}

TEST_CASE("@{n} SMARTS bond ring count") {
  SECTION("parsing and writing") {
    auto q = "*@{0}*"_smarts;
    REQUIRE(q);
    CHECK(MolToSmarts(*q) == "*@{0}*");

    auto q2 = "*!@*"_smarts;
    REQUIRE(q2);
    CHECK(MolToSmarts(*q2) == "*!@*");

    auto q3 = "*@{2}*"_smarts;
    REQUIRE(q3);
    CHECK(MolToSmarts(*q3) == "*@{2}*");

    auto q4 = "*@{2-}*"_smarts;
    REQUIRE(q4);
    CHECK(MolToSmarts(*q4) == "*@{2-}*");

    auto q5 = "*@{-2}*"_smarts;
    REQUIRE(q5);
    CHECK(MolToSmarts(*q5) == "*@{-2}*");

    auto q6 = "*@{1-3}*"_smarts;
    REQUIRE(q6);
    CHECK(MolToSmarts(*q6) == "*@{1-3}*");
  }

  SECTION("matching") {
    auto naph = "c1ccc2ccccc2c1"_smiles;
    REQUIRE(naph);
    auto q = "*@{2}*"_smarts;
    REQUIRE(q);
    std::vector<MatchVectType> matches;
    CHECK(SubstructMatch(*naph, *q, matches));
    CHECK(matches.size() == 1);

    auto bip = "c1ccc2c(c1)c1ccccc12"_smiles;
    REQUIRE(bip);
    auto q2 = "*@{2}*"_smarts;
    REQUIRE(q2);
    matches.clear();
    CHECK(SubstructMatch(*bip, *q2, matches));
    CHECK(matches.size() == 2);

    auto cub = "C12C3C4C1C5C2C3C45"_smiles;
    REQUIRE(cub);
    auto q3 = "*@{2}*"_smarts;
    REQUIRE(q3);
    matches.clear();
    CHECK(SubstructMatch(*cub, *q3, matches));
    CHECK(matches.size() == 12);

    auto cyc = "C1CCCCC1"_smiles;
    REQUIRE(cyc);
    auto q4 = "*@{1}*"_smarts;
    REQUIRE(q4);
    matches.clear();
    CHECK(SubstructMatch(*cyc, *q4, matches));
    CHECK(matches.size() == 6);

    auto eth = "CC"_smiles;
    REQUIRE(eth);
    auto q5 = "*@{0}*"_smarts;
    REQUIRE(q5);
    matches.clear();
    CHECK(SubstructMatch(*eth, *q5, matches));
    CHECK(matches.size() == 1);
  }

  SECTION("ranges") {
    std::string smiles = "c1ccc2ccccc2c1";
    std::vector<std::pair<std::string, size_t>> smartses = {
        {"*@{1}*", 10},  {"*@{2}*", 1},   {"*@{2-}*", 1},  {"*@{1-2}*", 11},
        {"*@{-1}*", 10}, {"*@{-2}*", 11}, {"*!@{2}*", 10},
    };
    for (const auto &[sma, val] : smartses) {
      checkMatches(sma, smiles, val, 2);
    }
  }

  SECTION("composite bond range round-trip") {
    // @{1-2} combined with another bond primitive must not trigger an invalid
    // static_cast. The composite-bond path in _recurseBondSmarts passes the
    // raw QUERYBOND_QUERY * to getBondSmartsSimple, which does its own
    // dynamic_cast to BOND_RANGE_QUERY.
    auto q = "*@{1-2}&-*"_smarts;
    REQUIRE(q);
    CHECK(MolToSmarts(*q) == "*@{1-2}&-*");

    // Test less and greater forms in composite bonds too
    auto q2 = "*@{-2}&-*"_smarts;
    REQUIRE(q2);
    CHECK(MolToSmarts(*q2) == "*@{-2}&-*");

    auto q3 = "*@{3-}&-*"_smarts;
    REQUIRE(q3);
    CHECK(MolToSmarts(*q3) == "*@{3-}&-*");
  }

  SECTION("bond range query-query matching") {
    SubstructMatchParameters params;
    params.useQueryQueryMatches = true;

    // Same range matches itself
    auto q1 = "*@{1-2}*"_smarts;
    REQUIRE(q1);
    auto q2 = "*@{1-2}*"_smarts;
    REQUIRE(q2);
    auto qb1 = static_cast<QueryBond *>(q1->getBondWithIdx(0));
    auto qb2 = static_cast<QueryBond *>(q2->getBondWithIdx(0));
    CHECK(qb1->QueryMatch(qb2));

    // Different ranges do not match
    auto q3 = "*@{3-4}*"_smarts;
    REQUIRE(q3);
    auto qb3 = static_cast<QueryBond *>(q3->getBondWithIdx(0));
    CHECK(!qb1->QueryMatch(qb3));

    auto qEq = "*@{2}*"_smarts;
    REQUIRE(qEq);
    auto qRange = "*@{1-3}*"_smarts;
    REQUIRE(qRange);
    auto qbEq = static_cast<QueryBond *>(qEq->getBondWithIdx(0));
    auto qbRange = static_cast<QueryBond *>(qRange->getBondWithIdx(0));
    CHECK(!qbEq->QueryMatch(qbRange));
    CHECK(!qbRange->QueryMatch(qbEq));

    auto qG1 = "*@{2-}*"_smarts;
    REQUIRE(qG1);
    auto qL1 = "*@{-2}*"_smarts;
    REQUIRE(qL1);
    auto qbG1 = static_cast<QueryBond *>(qG1->getBondWithIdx(0));
    auto qbL1 = static_cast<QueryBond *>(qL1->getBondWithIdx(0));
    CHECK(qbG1->QueryMatch(qbL1));
  }
}

TEST_CASE("Github #10022: double-bond stereo inside recursive SMARTS") {
  auto fumaric = "OC(=O)/C=C/C(=O)O"_smiles;
  auto maleic = R"(OC(=O)/C=C\C(=O)O)"_smiles;
  REQUIRE(fumaric);
  REQUIRE(maleic);

  SubstructMatchParameters params;
  params.useChirality = true;

  SECTION("simple E and Z recursive patterns") {
    auto qE = "[$(OC(=O)/C=C/C(=O)O)]"_smarts;
    auto qZ = R"([$(OC(=O)/C=C\C(=O)O)])"_smarts;
    REQUIRE(qE);
    REQUIRE(qZ);
    CHECK(!SubstructMatch(*fumaric, *qE, params).empty());
    CHECK(SubstructMatch(*maleic, *qE, params).empty());
    CHECK(SubstructMatch(*fumaric, *qZ, params).empty());
    CHECK(!SubstructMatch(*maleic, *qZ, params).empty());
  }

  SECTION("nested and boolean-combined recursive patterns") {
    auto qNested = "[$(O[$(C(=O)/C=C/C(=O)O)])]"_smarts;
    auto qNeg = R"([OH1;!$(OC(=O)/C=C\C(=O)O)])"_smarts;
    REQUIRE(qNested);
    REQUIRE(qNeg);
    CHECK(!SubstructMatch(*fumaric, *qNested, params).empty());
    CHECK(SubstructMatch(*maleic, *qNested, params).empty());
    CHECK(!SubstructMatch(*fumaric, *qNeg, params).empty());
    CHECK(SubstructMatch(*maleic, *qNeg, params).empty());
  }

  SECTION("mergeHs with recursive double-bond stereo") {
    v2::SmilesParse::SmartsParserParams sp;
    sp.mergeHs = true;
    auto qMerged =
        v2::SmilesParse::MolFromSmarts("[$(F/C([H])=C([H])/F)]", sp);
    REQUIRE(qMerged);
    auto transDifluoro = "F/C=C/F"_smiles;
    auto cisDifluoro = R"(F/C=C\F)"_smiles;
    REQUIRE(transDifluoro);
    REQUIRE(cisDifluoro);
    CHECK(!SubstructMatch(*transDifluoro, *qMerged, params).empty());
    CHECK(SubstructMatch(*cisDifluoro, *qMerged, params).empty());
  }

  SECTION("AtomFromSmarts with recursive double-bond stereo") {
    std::unique_ptr<Atom> qAtom(
        v2::SmilesParse::AtomFromSmarts("[$(OC(=O)/C=C/C(=O)O)]"));
    REQUIRE(qAtom);
    RWMol qMol;
    qMol.addAtom(qAtom.release(), true, true);
    CHECK(!SubstructMatch(*fumaric, qMol, params).empty());
    CHECK(SubstructMatch(*maleic, qMol, params).empty());
  }
}
