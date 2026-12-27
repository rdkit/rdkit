//
// Copyright (C) David Cosgrove and other RDKit contributors 2026.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.

#include <algorithm>
#include <limits>
#include <set>

#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>

#include "FMCS.h"
#include "SubstructMatchCustom.h"

#include <catch2/catch_all.hpp>

using namespace RDKit;

TEST_CASE("Github9034") {
  std::vector<ROMOL_SPTR> mols;
  const char *smi[] = {
      "C1CCCCC1",
      "C1CCCC1",
  };

  for (auto &i : smi) {
    mols.emplace_back(v2::SmilesParse::MolFromSmiles(i));
  }
  MCSParameters p;
  p.Verbose = true;
  p.StoreAll = true;
  auto res = findMCS(mols, &p);
  // The bug was a crash caused by p.Verbose = true.  So the real test
  // is whether this completes correctly, but check a few things.
  CHECK(res.DegenerateSmartsQueryMolDict.size() == 4);
  for (const auto &r : res.DegenerateSmartsQueryMolDict) {
    CHECK(r.second->getNumAtoms() == 5);
  }
}
TEST_CASE("MaxMatchSteps") {
  std::vector<ROMOL_SPTR> mols;
  for (const auto *smi : {"CC(C)Cc1ccc(cc1)C(C)C(=O)NCCc1ccc2ccccc2c1",
                          "CC(C)Cc1ccc(cc1)C(C)C(=O)OCCc1ccc2ncccc2c1"}) {
    mols.emplace_back(v2::SmilesParse::MolFromSmiles(smi));
  }
  unsigned int steps = 0;
  MCSParameters p;
  p.ProgressCallbackUserData = &steps;
  p.ProgressCallback = [](const MCSProgressData &stat, const MCSParameters &,
                          void *userData) {
    *static_cast<unsigned int *>(userData) = stat.MatchSteps;
    return true;
  };
  const auto full = findMCS(mols, &p);
  CHECK(!full.Canceled);
  const auto numNeeded = steps;
  REQUIRE(numNeeded > 1000);

  SECTION("every limit gives a reproducible partial or full result") {
    for (unsigned int limit = 1; limit < numNeeded; limit += numNeeded / 37) {
      INFO(limit);
      p.MaxMatchSteps = limit;
      steps = 0;
      const auto res1 = findMCS(mols, &p);
      const auto steps1 = steps;
      const auto res2 = findMCS(mols, &p);
      CHECK(res1.Canceled);
      CHECK(res1.NumBonds > 0);
      CHECK(res1.NumBonds <= full.NumBonds);
      CHECK(res1.SmartsString == res2.SmartsString);
      CHECK(steps1 == steps);
    }
  }
  SECTION("a small limit gives a partial result") {
    p.MaxMatchSteps = 100;
    const auto res = findMCS(mols, &p);
    CHECK(res.Canceled);
    CHECK(res.NumBonds < full.NumBonds);
  }
  SECTION("a large limit does not change the result") {
    p.MaxMatchSteps = 2 * numNeeded;
    const auto res = findMCS(mols, &p);
    CHECK(!res.Canceled);
    CHECK(res.SmartsString == full.SmartsString);
  }
  SECTION("JSON") {
    MCSParameters jp;
    parseMCSParametersJSON(R"({"MaxMatchSteps": 100})", &jp);
    CHECK(jp.MaxMatchSteps == 100);
    CHECK(findMCS(mols, &jp).Canceled);
  }
}

TEST_CASE("MaxMatchSteps: the MCS found depends on the limit") {
  const auto sildenafil =
      "CCCc1nn(C)c2c1nc([nH]c2=O)-c1cc(ccc1OCC)S(=O)(=O)N1CCN(C)CC1";
  const auto vardenafil =
      "CCCc1nc(C)c2c(=O)[nH]c(-c3cc(S(=O)(=O)N4CCN(CC)CC4)ccc3OCC)nn12";
  std::vector<ROMOL_SPTR> mols;
  for (const auto *smi : {sildenafil, vardenafil}) {
    mols.emplace_back(v2::SmilesParse::MolFromSmiles(smi));
  }

  struct Expected {
    unsigned int limit;
    unsigned int numAtoms;
    unsigned int numBonds;
    bool canceled;
  };
  // these are exact values: they must not depend on the machine
  const std::vector<Expected> expected{
      {100, 2, 1, true},      {400, 4, 3, true},     {640, 6, 5, true},
      {3000, 13, 12, true},   {10000, 16, 15, true}, {50000, 27, 28, true},
      {200000, 30, 31, false}};
  std::set<std::string> smarts;
  for (const auto &e : expected) {
    INFO(e.limit);
    MCSParameters p;
    p.MaxMatchSteps = e.limit;
    const auto res = findMCS(mols, &p);
    CHECK(res.NumAtoms == e.numAtoms);
    CHECK(res.NumBonds == e.numBonds);
    CHECK(res.Canceled == e.canceled);
    smarts.insert(res.SmartsString);
    // a partial result is still a common substructure
    REQUIRE(res.QueryMol);
    for (const auto &mol : mols) {
      MatchVectType match;
      CHECK(SubstructMatch(*mol, *res.QueryMol, match));
    }
  }
  CHECK(smarts.size() == expected.size());
}

namespace {
struct StepLog {
  std::vector<unsigned int> steps;  // MatchSteps at each progress callback
};

bool logSteps(const MCSProgressData &stat, const MCSParameters &,
              void *userData) {
  static_cast<StepLog *>(userData)->steps.push_back(stat.MatchSteps);
  return true;
}

std::vector<ROMOL_SPTR> toMols(const std::vector<std::string> &smiles) {
  std::vector<ROMOL_SPTR> res;
  for (const auto &smi : smiles) {
    res.emplace_back(v2::SmilesParse::MolFromSmiles(smi));
  }
  return res;
}

struct Scenario {
  std::string name;
  std::vector<std::string> smiles;
  MCSParameters params;
  unsigned int minMatches;  // number of molecules which must contain the MCS
};

bool acceptAll(const ROMol &, const ROMol &,
               const std::vector<std::pair<int, int>> &,
               const std::vector<std::pair<int, int>> &,
               const MCSParameters *) {
  return true;
}

std::vector<Scenario> scenarios() {
  const std::string sildenafil =
      "CCCc1nn(C)c2c1nc([nH]c2=O)-c1cc(ccc1OCC)S(=O)(=O)N1CCN(C)CC1";
  const std::string vardenafil =
      "CCCc1nc(C)c2c(=O)[nH]c(-c3cc(S(=O)(=O)N4CCN(CC)CC4)ccc3OCC)nn12";
  const std::string imatinib =
      "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1";
  const std::string nilotinib =
      "Cc1ccc(C(=O)Nc2cc(C(F)(F)F)cc(-n3cnc(C)c3)c2)cc1Nc1nccc(-c2cccnc2)n1";

  std::vector<Scenario> res;
  res.push_back({"default", {sildenafil, vardenafil}, {}, 2});

  Scenario rings{"CompleteRingsOnly", {imatinib, nilotinib}, {}, 2};
  rings.params.BondCompareParameters.CompleteRingsOnly = true;
  res.push_back(rings);

  Scenario threshold{
      "Threshold", {sildenafil, vardenafil, imatinib, nilotinib}, {}, 2};
  threshold.params.Threshold = 0.5;
  res.push_back(threshold);

  Scenario any{"CompareAny", {imatinib, sildenafil}, {}, 2};
  any.params.AtomTyper = MCSAtomCompareAny;
  any.params.BondTyper = MCSBondCompareAny;
  res.push_back(any);

  Scenario accept = threshold;
  accept.name = "ShouldAcceptMCS";
  accept.params.ShouldAcceptMCS = acceptAll;
  res.push_back(accept);
  return res;
}
}  // namespace

TEST_CASE("MaxMatchSteps: boundary of the limit") {
  for (const auto &scenario : scenarios()) {
    INFO(scenario.name);
    const auto mols = toMols(scenario.smiles);
    StepLog log;
    auto p = scenario.params;
    p.ProgressCallback = logSteps;
    p.ProgressCallbackUserData = &log;
    const auto full = findMCS(mols, &p);
    REQUIRE(!full.Canceled);
    const auto total = log.steps.back();

    p.MaxMatchSteps = total;
    const auto enough = findMCS(mols, &p);
    CHECK(!enough.Canceled);
    CHECK(enough.SmartsString == full.SmartsString);

    p.MaxMatchSteps = total - 1;
    CHECK(findMCS(mols, &p).Canceled);
  }
}

TEST_CASE("MaxMatchSteps: partial results are valid") {
  for (const auto &scenario : scenarios()) {
    INFO(scenario.name);
    const auto mols = toMols(scenario.smiles);
    unsigned int lastNumBonds = 0;
    bool completed = false;
    for (unsigned int limit = 16; !completed; limit *= 2) {
      INFO(limit);
      auto p = scenario.params;
      p.MaxMatchSteps = limit;
      const auto res = findMCS(mols, &p);
      completed = !res.Canceled;

      CHECK(findMCS(mols, &p).SmartsString == res.SmartsString);
      // more steps never give a smaller result
      CHECK(res.NumBonds >= lastNumBonds);
      lastNumBonds = res.NumBonds;

      REQUIRE(res.QueryMol);
      const auto numMatched =
          std::count_if(mols.begin(), mols.end(), [&res](const auto &mol) {
            MatchVectType match;
            return SubstructMatch(*mol, *res.QueryMol, match);
          });
      CHECK(numMatched >= scenario.minMatches);

      if (p.BondCompareParameters.CompleteRingsOnly) {
        // a ring bond of a molecule must not be matched by a chain bond of the
        // MCS, which is what a partly matched ring would look like
        RWMol query(*res.QueryMol);
        MolOps::findSSSR(query);
        for (const auto &mol : mols) {
          MatchVectType match;
          REQUIRE(SubstructMatch(*mol, query, match));
          std::vector<int> molIdx(query.getNumAtoms());
          for (const auto &[queryAtom, molAtom] : match) {
            molIdx[queryAtom] = molAtom;
          }
          for (const auto bond : query.bonds()) {
            const auto molBond = mol->getBondBetweenAtoms(
                molIdx[bond->getBeginAtomIdx()], molIdx[bond->getEndAtomIdx()]);
            REQUIRE(molBond);
            CHECK((query.getRingInfo()->numBondRings(bond->getIdx()) > 0) ==
                  (mol->getRingInfo()->numBondRings(molBond->getIdx()) > 0));
          }
        }
      }
    }
  }
}

TEST_CASE("MaxMatchSteps: stops between two progress callbacks") {
  // what a ProgressCallback cannot do: it is only called between growing steps
  for (const auto &scenario : scenarios()) {
    INFO(scenario.name);
    const auto mols = toMols(scenario.smiles);
    StepLog log;
    auto p = scenario.params;
    p.ProgressCallback = logSteps;
    p.ProgressCallbackUserData = &log;
    findMCS(mols, &p);

    // the longest stretch of work without a callback
    unsigned int start = 0;
    unsigned int length = 0;
    for (size_t i = 1; i < log.steps.size(); ++i) {
      if (log.steps[i] - log.steps[i - 1] > length) {
        start = log.steps[i - 1];
        length = log.steps[i] - start;
      }
    }
    REQUIRE(length > 1);

    p.MaxMatchSteps = start + length / 2;
    log.steps.clear();
    const auto res = findMCS(mols, &p);
    CHECK(res.Canceled);
    REQUIRE(!log.steps.empty());
    CHECK(log.steps.back() == p.MaxMatchSteps);
  }
}

TEST_CASE("MaxMatchSteps: a single growing step which does not end") {
  // Timeout cannot stop this search for minutes, but MaxMatchSteps can.
  const std::string arm = "C(C(C)(C)C)(C(C)(C)C)C(C)(C)C";
  const auto smiles = "C(" + arm + ")(" + arm + ")(" + arm + ")" + arm;
  auto modified = smiles;
  modified.back() = 'O';
  const auto mols = toMols({smiles, modified});
  REQUIRE(mols[0]->getNumAtoms() == 53);

  StepLog log;
  MCSParameters p;
  p.ProgressCallback = logSteps;
  p.ProgressCallbackUserData = &log;
  p.MaxMatchSteps = 1000000;
  const auto res = findMCS(mols, &p);
  CHECK(res.Canceled);
  CHECK(res.NumBonds == 25);
  REQUIRE(res.QueryMol);
  for (const auto &mol : mols) {
    MatchVectType match;
    CHECK(SubstructMatch(*mol, *res.QueryMol, match));
  }
  // almost all of the work is done without a single callback
  REQUIRE(log.steps.size() >= 2);
  CHECK(log.steps.back() == p.MaxMatchSteps);
  CHECK(log.steps[log.steps.size() - 2] < 1000);
}

TEST_CASE("MaxMatchSteps: matching the InitialSeed is limited too") {
  const auto mols = toMols(
      {"CCCc1nn(C)c2c1nc([nH]c2=O)-c1cc(ccc1OCC)S(=O)(=O)N1CCN(C)CC1",
       "CCCc1nc(C)c2c(=O)[nH]c(-c3cc(S(=O)(=O)N4CCN(CC)CC4)ccc3OCC)nn12"});
  MCSParameters p;
  p.InitialSeed = "c1ccc(cc1)S(=O)(=O)N1CCNCC1";
  const unsigned int seedBonds = 16;
  const auto full = findMCS(mols, &p);
  REQUIRE(!full.Canceled);
  REQUIRE(full.NumBonds > seedBonds);

  p.MaxMatchSteps = 1;
  const auto tiny = findMCS(mols, &p);
  CHECK(tiny.Canceled);
  // the seed could not be matched, so only a single bond is left
  CHECK(tiny.NumBonds == 1);
  CHECK(!tiny.SmartsString.empty());

  unsigned int lastNumBonds = 0;
  bool completed = false;
  for (unsigned int limit = 1; !completed; limit += 1 + limit / 8) {
    INFO(limit);
    p.MaxMatchSteps = limit;
    const auto res = findMCS(mols, &p);
    completed = !res.Canceled;
    CHECK(res.NumBonds >= lastNumBonds);
    lastNumBonds = res.NumBonds;
    REQUIRE(res.QueryMol);
    for (const auto &mol : mols) {
      MatchVectType match;
      CHECK(SubstructMatch(*mol, *res.QueryMol, match));
    }
  }
  CHECK(lastNumBonds == full.NumBonds);
}

TEST_CASE("MaxMatchSteps: the matches for ShouldAcceptMCS are counted") {
  const auto all = scenarios();
  const auto &scenario = all.back();
  REQUIRE(scenario.name == "ShouldAcceptMCS");
  const auto mols = toMols(scenario.smiles);
  StepLog log;
  auto p = scenario.params;
  p.ProgressCallback = logSteps;
  p.ProgressCallbackUserData = &log;
  findMCS(mols, &p);
  const auto withCheck = log.steps.back();

  log.steps.clear();
  p.ShouldAcceptMCS = nullptr;
  findMCS(mols, &p);
  // accepting everything does not change the search, but each check needs a
  // match of its own
  CHECK(withCheck > log.steps.back());
}

namespace {
// all carbon square grid: matching a ring of odd size against it takes
// practically forever
ROMOL_SPTR squareGrid(unsigned int side) {
  auto grid = boost::make_shared<RWMol>();
  for (unsigned int i = 0; i < side * side; ++i) {
    grid->addAtom(new Atom(6), false, true);
  }
  for (unsigned int i = 0; i < side * side; ++i) {
    if (i % side + 1 < side) {
      grid->addBond(i, i + 1, Bond::SINGLE);
    }
    if (i + side < side * side) {
      grid->addBond(i, i + side, Bond::SINGLE);
    }
  }
  MolOps::sanitizeMol(*grid);
  return grid;
}
}  // namespace

TEST_CASE("MaxMatchSteps: generating the result is limited too") {
  // Matching the odd-sized ring against the grid practically never ends.
  const std::string ring = "C1" + std::string(21, 'C') + "C1";
  auto mols = toMols({ring, ring});
  mols.push_back(squareGrid(8));

  MCSParameters p;
  p.Threshold = 0.5;
  p.MaxMatchSteps = 1000000;
  // the diagnostic output of Verbose must not match without a limit either
  p.Verbose = GENERATE(false, true);
  const auto res = findMCS(mols, &p);
  CHECK(res.NumAtoms == 23);
  CHECK(res.NumBonds == 23);
  // the SMARTS may lack alternatives from the molecule which was given up
  CHECK(res.Canceled);
  REQUIRE(res.QueryMol);
  for (unsigned int i = 0; i < 2; ++i) {
    MatchVectType match;
    CHECK(SubstructMatch(*mols[i], *res.QueryMol, match));
  }
}

TEST_CASE("MaxMatchSteps: switching the query molecule is limited too") {
  // With Threshold < 1 the grid becomes the query, which the search never had to
  // look at before. If the limit stops working, this test hangs.
  const std::string ring = "C1" + std::string(21, 'C') + "C1";
  auto mols = toMols({ring, ring});
  mols.push_back(squareGrid(8));
  mols.push_back(toMols({std::string(130, 'C')}).front());

  MCSParameters p;
  p.Threshold = 0.5;
  p.MaxMatchSteps = 1000000;
  const auto res = findMCS(mols, &p);
  CHECK(res.Canceled);
  // a path through all atoms of the grid, which is also part of the chain, is
  // larger than the ring found first
  CHECK(res.NumBonds == 63);
  REQUIRE(res.QueryMol);
  MatchVectType match;
  CHECK(SubstructMatch(*mols.back(), *res.QueryMol, match));
}

TEST_CASE("MaxMatchSteps: a matched InitialSeed is kept") {
  // The seed fits the first molecule in two places. The limit is reached after
  // the first one has been matched, so growing never starts and the result is
  // made from the initial seeds again, which needs an allowance of its own.
  const auto mols =
      toMols({"c1ccccc1CCc1ccccc1", "c1ccccc1COCc1ccccc1"});
  MCSParameters p;
  p.InitialSeed = "c1ccccc1C";
  p.MaxMatchSteps = 10;
  const auto res = findMCS(mols, &p);
  CHECK(res.Canceled);
  CHECK(res.NumBonds == 7);
}

TEST_CASE("MaxMatchSteps: the number of steps of a search") {
  // Pins down what is counted, including the incremental matching, which is too
  // cheap to show in any other way. A change of the search order or of what a
  // step is changes this value, and with it the results obtained for a given
  // limit.
  const auto mols = toMols(
      {"CCCc1nn(C)c2c1nc([nH]c2=O)-c1cc(ccc1OCC)S(=O)(=O)N1CCN(C)CC1",
       "CCCc1nc(C)c2c(=O)[nH]c(-c3cc(S(=O)(=O)N4CCN(CC)CC4)ccc3OCC)nn12"});
  StepLog log;
  MCSParameters p;
  p.ProgressCallback = logSteps;
  p.ProgressCallbackUserData = &log;
  findMCS(mols, &p);
  CHECK(log.steps.back() == 79673);
}

TEST_CASE("MaxMatchSteps: StoreAll keeps an MCS which is an initial seed") {
  const auto mols = toMols({"CCCC", "CCCC"});
  MCSParameters p;
  p.StoreAll = true;
  p.InitialSeed = "CCC";
  p.MaxMatchSteps = 1;
  const auto res = findMCS(mols, &p);
  CHECK(res.Canceled);
  REQUIRE(res.NumBonds > 0);
  REQUIRE(res.DegenerateSmartsQueryMolDict.size() == 1);
  const auto &query = res.DegenerateSmartsQueryMolDict.begin()->second;
  CHECK(query->getNumBonds() == res.NumBonds);
}

namespace {
bool rejectAllMatches(const std::uint32_t[], const std::uint32_t[],
                      const ROMol &, const FMCS::Graph &, const ROMol &,
                      const FMCS::Graph &, const MCSParameters *) {
  return false;
}

// a complete binary tree of nitrogen atoms, which contains a chain in many ways
std::string nitrogenTree(unsigned int depth) {
  if (!depth) {
    return "N";
  }
  const auto branch = nitrogenTree(depth - 1);
  return "N(" + branch + ")" + branch;
}
}  // namespace

TEST_CASE("MaxMatchSteps: an InitialSeed result can always be described") {
  // The InitialSeed is found twice in the query. If the limit is reached while
  // matching the second one, the first one is only found again in the caches,
  // so it has no mapping to describe the MCS with.
  const auto mols = toMols({std::string(15, 'C'), nitrogenTree(7)});
  MCSParameters p;
  p.AtomTyper = MCSAtomCompareAny;
  p.InitialSeed = std::string(14, 'C');
  // so that matching the nitrogen tree again takes too many steps
  p.FinalMatchChecker = rejectAllMatches;
  for (unsigned int limit = 1; limit <= 1000; ++limit) {
    INFO(limit);
    p.MaxMatchSteps = limit;
    const auto res = findMCS(mols, &p);
    if (res.NumBonds) {
      REQUIRE(res.QueryMol);
      for (const auto &mol : mols) {
        MatchVectType match;
        REQUIRE(SubstructMatch(*mol, *res.QueryMol, match));
      }
    }
  }
}

TEST_CASE("the FinalMatchChecker is applied to the MCS which is returned") {
  const auto mols = toMols({"CCCCCC", "NNNNNNNN"});
  MCSParameters p;
  p.AtomTyper = MCSAtomCompareAny;
  p.FinalMatchChecker = rejectAllMatches;
  // the InitialSeed is matched without the check and then cannot grow
  for (const auto *seed : {"", "CCCCCC"}) {
    INFO(seed);
    p.InitialSeed = seed;
    for (unsigned int limit : {0, 100000}) {
      INFO(limit);
      p.MaxMatchSteps = limit;
      const auto res = findMCS(mols, &p);
      // no match passes the check
      CHECK(res.NumBonds == 0);
      CHECK(!res.Canceled);
    }
  }
}

TEST_CASE("MaxMatchSteps: CompleteRingsOnly keeps a chain bond") {
  // the first seeds are ring bonds, which are no result on their own
  const auto mols = toMols({"c1ccccc1CCCC", "c1ccccc1CCCC"});
  MCSParameters p;
  p.BondCompareParameters.CompleteRingsOnly = true;
  for (unsigned int limit : {1, 5, 20, 100}) {
    INFO(limit);
    p.MaxMatchSteps = limit;
    const auto res = findMCS(mols, &p);
    CHECK(res.Canceled);
    CHECK(res.NumBonds > 0);
    REQUIRE(res.QueryMol);
    for (const auto &mol : mols) {
      MatchVectType match;
      CHECK(SubstructMatch(*mol, *res.QueryMol, match));
    }
  }
}

TEST_CASE("an InitialSeed rejected by the final match check is ignored") {
  const auto mols =
      toMols({"C[C@H](N)C(=O)NCCCCCC", "C[C@@H](N)C(=O)NCCCCCC"});
  for (unsigned int limit : {0, 1000000}) {
    INFO(limit);
    MCSParameters p;
    p.AtomCompareParameters.MatchChiralTag = true;
    p.MaxMatchSteps = limit;
    const auto expected = findMCS(mols, &p);
    REQUIRE(expected.NumBonds == 10);

    p.InitialSeed = "CC(N)C(=O)N";
    const auto res = findMCS(mols, &p);
    CHECK(!res.Canceled);
    CHECK(res.NumBonds == expected.NumBonds);
    CHECK(res.SmartsString == expected.SmartsString);

    // a seed which passes the check is still used: growing it gives a smaller
    // MCS than the search without a seed
    p.InitialSeed = "C(=O)NCC";
    CHECK(findMCS(mols, &p).NumBonds == 8);
  }
}

TEST_CASE("MaxMatchSteps: combinations of new bonds are counted") {
  // The InitialSeed is the chain of quaternary atoms, which has 16 outgoing
  // bonds. Adding all of them leads to the MCS. The other 2^16 combinations are
  // too small, so they are skipped without matching anything.
  std::string smiles = "CC(C)(C)";
  std::string seed = "[CH0]";
  for (unsigned int i = 0; i < 6; ++i) {
    smiles += "C(C)(C)";
    seed += "[CH0]";
  }
  const auto mols = toMols({smiles + "CCCO", smiles + "CCCN"});
  StepLog log;
  MCSParameters p;
  p.InitialSeed = seed;
  p.ProgressCallback = logSteps;
  p.ProgressCallbackUserData = &log;
  const auto full = findMCS(mols, &p);
  CHECK(!full.Canceled);
  CHECK(full.NumBonds == mols[0]->getNumBonds() - 1);
  REQUIRE(!log.steps.empty());
  CHECK(log.steps.back() > (1U << 16));

  p.MaxMatchSteps = 20000;
  const auto res = findMCS(mols, &p);
  CHECK(res.Canceled);
  CHECK(res.NumBonds == full.NumBonds);
}

TEST_CASE("Threshold and StoreAll: every MCS matches enough molecules") {
  // what has been found for one query molecule is not valid for the next one
  const auto mols =
      toMols({"C[2CH2][3CH2]C", "[2CH2]CC[2CH2][3CH2][3CH2]", "C[3CH2]CC"});
  MCSParameters p;
  p.AtomTyper = MCSAtomCompareIsotopes;
  p.Threshold = 0.5;
  p.StoreAll = true;
  for (unsigned int limit : {0, 1000000}) {
    INFO(limit);
    p.MaxMatchSteps = limit;
    const auto res = findMCS(mols, &p);
    CHECK(!res.Canceled);
    CHECK(res.NumBonds == 2);
    CHECK(!res.DegenerateSmartsQueryMolDict.empty());
    for (const auto &[smarts, query] : res.DegenerateSmartsQueryMolDict) {
      INFO(smarts);
      const auto numMatched =
          std::count_if(mols.begin(), mols.end(), [&query](const auto &mol) {
            MatchVectType match;
            return SubstructMatch(*mol, *query, match);
          });
      CHECK(numMatched >= 2);
    }
  }
}

TEST_CASE("MaxMatchSteps: finding the InitialSeed in the query is limited") {
  // Matching the odd-sized ring against the grid practically never ends. If the
  // limit stops working, this test hangs.
  const std::vector<ROMOL_SPTR> mols{squareGrid(8), squareGrid(8)};
  const std::string ring = "C1" + std::string(21, 'C') + "C1";
  // a recursive query is matched separately, before the seed itself
  for (const auto &seed : {ring, "[$(" + ring + ")]C"}) {
    INFO(seed);
    for (unsigned int limit : {1, 100000}) {
      INFO(limit);
      MCSParameters p;
      p.InitialSeed = seed;
      p.MaxMatchSteps = limit;
      const auto res = findMCS(mols, &p);
      CHECK(res.Canceled);
      // there is no seed, so only a single bond is left
      CHECK(res.NumBonds == 1);
      REQUIRE(res.QueryMol);
      for (const auto &mol : mols) {
        MatchVectType match;
        CHECK(SubstructMatch(*mol, *res.QueryMol, match));
      }
    }
  }
}

namespace {
bool rejectNitrogen(const std::uint32_t[], const std::uint32_t[], const ROMol &,
                    const FMCS::Graph &, const ROMol &target,
                    const FMCS::Graph &, const MCSParameters *) {
  return target.getAtomWithIdx(0)->getAtomicNum() != 7;
}
}  // namespace

TEST_CASE("MaxMatchSteps: a rejected molecule does not change the SMARTS") {
  // The InitialSeed is matched to the nitrogen tree without the check. Matching
  // it again with the check takes too many steps, but the last molecule is
  // enough for the threshold.
  const std::string chain(14, 'C');
  const auto mols = toMols({chain, nitrogenTree(7), std::string(300, 'C')});
  MCSParameters p;
  p.AtomTyper = MCSAtomCompareAny;
  p.Threshold = 0.5;
  p.InitialSeed = chain;
  p.FinalMatchChecker = rejectNitrogen;
  p.MaxMatchSteps = 10000;
  const auto res = findMCS(mols, &p);
  CHECK(res.NumBonds == 13);
  CHECK(res.SmartsString.find("#7") == std::string::npos);
  CHECK(res.Canceled);
}

namespace {
// a molecule only matches others which are at least as large
bool compareElementsAndSize(const MCSAtomCompareParameters &, const ROMol &mol1,
                            unsigned int atom1, const ROMol &mol2,
                            unsigned int atom2, void *) {
  return mol1.getNumAtoms() <= mol2.getNumAtoms() &&
         mol1.getAtomWithIdx(atom1)->getAtomicNum() ==
             mol2.getAtomWithIdx(atom2)->getAtomicNum();
}
}  // namespace

TEST_CASE("MaxMatchSteps: switching the query molecule takes no steps") {
  // The MCS, a ring of three atoms, is found with few steps. The grid is the
  // last query, but it matches nothing. Looking for the ring in it would take
  // about 300 steps.
  auto mols = toMols({"C1CC1", "C1CC1"});
  mols.push_back(squareGrid(5));
  mols.push_back(toMols({std::string(100, 'N')}).front());
  MCSParameters p;
  p.AtomTyper = compareElementsAndSize;
  p.Threshold = 0.5;
  p.MaxMatchSteps = 100;
  const auto res = findMCS(mols, &p);
  CHECK(res.NumBonds == 3);
  CHECK(!res.Canceled);
}

TEST_CASE("MaxMatchSteps: the number of steps does not wrap around") {
  const auto maxCount = std::numeric_limits<unsigned int>::max();
  FMCS::MatchStepCounter counter;
  counter.Count = maxCount - 1;
  CHECK(counter.step());
  CHECK(counter.Count == maxCount);
  // there is no limit, so the search goes on
  CHECK(counter.step());
  CHECK(counter.Count == maxCount);
  CHECK(!counter.Refused);

  counter.Limit = maxCount;
  counter.Enforce = true;
  CHECK(!counter.step());
  CHECK(counter.Refused);
}
