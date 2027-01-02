//
//  Copyright (C) 2022-2025 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <algorithm>
#include <numeric>

#include <catch2/catch_all.hpp>

#include <RDGeneral/RDLog.h>
#include <GraphMol/RDKitBase.h>
#include <RDGeneral/test.h>
#include <GraphMol/Fingerprints/AtomPairs.h>
#include <GraphMol/Fingerprints/MorganFingerprints.h>
#include <GraphMol/Fingerprints/Fingerprints.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Fingerprints/AtomPairGenerator.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/RDKitFPGenerator.h>
#include <GraphMol/Fingerprints/TopologicalTorsionGenerator.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/FingerprintUtil.h>

#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/FileParsers/FileParsers.h>

using namespace RDKit;

TEST_CASE("includeRedundantEnvironments") {
  auto mol = "CC(=O)O"_smiles;
  REQUIRE(mol);
  SECTION("basics") {
    std::unique_ptr<FingerprintGenerator<std::uint32_t>> fpgen{
        MorganFingerprint::getMorganGenerator<std::uint32_t>(2)};
    REQUIRE(fpgen);
    {
      std::unique_ptr<SparseIntVect<std::uint32_t>> fp{
          fpgen->getCountFingerprint(*mol)};
      REQUIRE(fp);
      CHECK(fp->getTotalVal() == 8);
    }
    // turn on inclusion of redundant bits
    dynamic_cast<MorganFingerprint::MorganArguments *>(fpgen->getOptions())
        ->df_includeRedundantEnvironments = true;
    {
      std::unique_ptr<SparseIntVect<std::uint32_t>> fp{
          fpgen->getCountFingerprint(*mol)};
      REQUIRE(fp);
      CHECK(fp->getTotalVal() == 12);
    }
  }
}

TEST_CASE(
    "github #5838: FP count simulation is not accounted for when additional output is requested") {
  SECTION("as reported") {
    auto m = "OCCCCCCN"_smiles;
    REQUIRE(m);

    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpgen(
        TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>());
    REQUIRE(fpgen);
    CHECK(fpgen->getOptions()->df_countSimulation);
    {
      AdditionalOutput ao;
      ao.allocateBitPaths();
      ao.allocateAtomToBits();
      ao.allocateAtomCounts();
      FingerprintFuncArguments args;
      args.additionalOutput = &ao;
      std::unique_ptr<ExplicitBitVect> fp{fpgen->getFingerprint(*m, args)};
      REQUIRE(fp);
      CHECK(fp->getNumOnBits() == ao.bitPaths->size());
      std::vector<int> obl;
      fp->getOnBits(obl);
      for (const auto bid : obl) {
        INFO(bid);
        CHECK(ao.bitPaths->find(bid) != ao.bitPaths->end());
      }
      std::vector<unsigned int> atomCounts{1, 2, 3, 4, 4, 3, 2, 1};
      CHECK(*ao.atomCounts == atomCounts);
      std::vector<std::vector<std::uint64_t>> atomToBits = {{0},
                                                            {0, 284, 285},
                                                            {0, 284, 285},
                                                            {0, 284, 285},
                                                            {284, 285, 384},
                                                            {284, 285, 384},
                                                            {284, 285, 384},
                                                            {384}};
      CHECK(*ao.atomToBits == atomToBits);
    }
    {
      AdditionalOutput ao;
      ao.allocateBitPaths();
      ao.allocateAtomToBits();
      ao.allocateAtomCounts();
      FingerprintFuncArguments args;
      args.additionalOutput = &ao;
      std::unique_ptr<SparseBitVect> fp{fpgen->getSparseFingerprint(*m, args)};
      REQUIRE(fp);
      CHECK(fp->getNumOnBits() == ao.bitPaths->size());
      std::vector<int> obl;
      fp->getOnBits(obl);
      for (const auto bid : obl) {
        INFO(bid);
        CHECK(ao.bitPaths->find(bid) != ao.bitPaths->end());
      }
      std::vector<unsigned int> atomCounts{1, 2, 3, 4, 4, 3, 2, 1};
      CHECK(*ao.atomCounts == atomCounts);
      std::vector<std::vector<std::uint64_t>> atomToBits = {
          {1046732804},
          {1046732804, 1046733088, 1046733089},
          {1046732804, 1046733088, 1046733089},
          {1046732804, 1046733088, 1046733089},
          {1046733088, 1046733089, 1046733188},
          {1046733088, 1046733089, 1046733188},
          {1046733088, 1046733089, 1046733188},
          {1046733188}};
      CHECK(*ao.atomToBits == atomToBits);
    }
  }
  SECTION("morgan") {
    auto m = "OCCCCCCN"_smiles;
    REQUIRE(m);

    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpgen(
        MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
    REQUIRE(fpgen);
    fpgen->getOptions()->df_countSimulation = true;
    {
      AdditionalOutput ao;
      ao.allocateBitInfoMap();
      ao.allocateAtomToBits();
      ao.allocateAtomCounts();
      FingerprintFuncArguments args;
      args.additionalOutput = &ao;
      std::unique_ptr<ExplicitBitVect> fp{fpgen->getFingerprint(*m, args)};
      REQUIRE(fp);
      CHECK(fp->getNumOnBits() == ao.bitInfoMap->size());
      std::vector<int> obl;
      fp->getOnBits(obl);
      for (const auto bid : obl) {
        INFO(bid);
        CHECK(ao.bitInfoMap->find(bid) != ao.bitInfoMap->end());
      }
      std::vector<unsigned int> atomCounts{2, 3, 3, 3, 3, 3, 3, 2};
      CHECK(*ao.atomCounts == atomCounts);
      std::vector<std::vector<std::uint64_t>> atomToBits = {
          {888, 1180},
          {320, 321, 322, 424, 1892},
          {116, 320, 321, 322, 1500, 1501, 1502},
          {320, 321, 322, 476, 477, 1500, 1501, 1502},
          {320, 321, 322, 476, 477, 1500, 1501, 1502},
          {232, 320, 321, 322, 1500, 1501, 1502},
          {320, 321, 322, 1216, 1972},
          {588, 1876},
      };
      CHECK(*ao.atomToBits == atomToBits);
    }
    {
      AdditionalOutput ao;
      ao.allocateBitInfoMap();
      ao.allocateAtomToBits();
      ao.allocateAtomCounts();
      FingerprintFuncArguments args;
      args.additionalOutput = &ao;
      std::unique_ptr<SparseBitVect> fp{fpgen->getSparseFingerprint(*m, args)};
      REQUIRE(fp);
      CHECK(fp->getNumOnBits() == ao.bitInfoMap->size());
      std::vector<int> obl;
      fp->getOnBits(obl);
      // there's an unfortunate bit of information loss happening here
      // due to the fact that the SparseBitVect uses ints, so we have to
      // do this test backwards:
      for (const auto &pr : *ao.bitInfoMap) {
        INFO(pr.first);
        CHECK(std::find(obl.begin(), obl.end(), (int)(pr.first)) != obl.end());
      }
      // for (auto i = 0u; i < m->getNumAtoms(); ++i) {
      //   std::cerr << " {";
      //   std::copy(ao.atomToBits->at(i).begin(), ao.atomToBits->at(i).end(),
      //             std::ostream_iterator<std::uint64_t>(std::cerr, ", "));
      //   std::cerr << " }," << std::endl;
      // }
      std::vector<unsigned int> atomCounts{2, 3, 3, 3, 3, 3, 3, 2};
      CHECK(*ao.atomCounts == atomCounts);
      std::vector<std::vector<std::uint64_t>> atomToBits = {
          {1845699452, 3458649244},
          {391602504, 391602505, 391602506, 3018396076, 3209717616},
          {391602504, 391602505, 391602506, 1746877920, 1746877921, 1746877922,
           3245328504},
          {391602504, 391602505, 391602506, 647852508, 647852509, 1746877920,
           1746877921, 1746877922},
          {391602504, 391602505, 391602506, 647852508, 647852509, 1746877920,
           1746877921, 1746877922},
          {391602504, 391602505, 391602506, 1746877920, 1746877921, 1746877922,
           4225765616},
          {10672060, 391602504, 391602505, 391602506, 3149364416},
          {1781206876, 3391828556}};
      CHECK(*ao.atomToBits == atomToBits);
    }
  }
}

TEST_CASE("numBitsPerFeature") {
  auto mol = "CC(=O)O"_smiles;
  REQUIRE(mol);
  SECTION("basics") {
    std::unique_ptr<FingerprintGenerator<std::uint32_t>> fpgen{
        MorganFingerprint::getMorganGenerator<std::uint32_t>(2)};
    REQUIRE(fpgen);
    {
      std::unique_ptr<SparseIntVect<std::uint32_t>> fp{
          fpgen->getCountFingerprint(*mol)};
      REQUIRE(fp);
      CHECK(fp->getTotalVal() == 8);
    }
    // turn on multiple bits per feature:
    fpgen->getOptions()->d_numBitsPerFeature = 2;
    {
      std::unique_ptr<SparseIntVect<std::uint32_t>> fp{
          fpgen->getCountFingerprint(*mol)};
      REQUIRE(fp);
      CHECK(fp->getTotalVal() == 16);
    }
    CHECK(fpgen->infoString().find("bitsPerFeature=2") != std::string::npos);
  }
}

TEST_CASE("multithreaded fp generation") {
  std::vector<std::string> smis = {"CC1CCC1", "CCC1CCC1", "CCCC1CCC1",
                                   "CCCC1CC(O)C1", "CCCC1CC(CO)C1"};
  std::vector<std::unique_ptr<ROMol>> ov;
  std::vector<const ROMol *> mols;
  for (const auto &smi : smis) {
    ov.emplace_back(SmilesToMol(smi));
    REQUIRE(ov.back());
    mols.push_back(ov.back().get());
  }
  for (auto i = 0u; i < 6; ++i) {
    auto n = mols.size();
    for (auto j = 0u; j < n; ++j) {
      mols.push_back(mols[j]);
    }
  }
  std::unique_ptr<FingerprintGenerator<std::uint32_t>> fpgen{
      MorganFingerprint::getMorganGenerator<std::uint32_t>(2)};
  REQUIRE(fpgen);
  SECTION("getFingerprints") {
    std::vector<std::unique_ptr<ExplicitBitVect>> ovs;
    FingerprintFuncArguments args;
    for (const auto mp : mols) {
      ovs.emplace_back(fpgen->getFingerprint(*mp, args));
    }
    mols.push_back(nullptr);  // make sure we handle this properly
    auto mtvs1 = fpgen->getFingerprints(mols, 1);
    CHECK(mtvs1.size() == ovs.size() + 1);
    for (auto fpi = 0u; fpi < ovs.size(); ++fpi) {
      CHECK(*ovs[fpi] == *mtvs1[fpi]);
    }
    CHECK(mtvs1.back().get() == nullptr);
#ifdef RDK_BUILD_THREADSAFE_SSS
    auto mtvs4 = fpgen->getFingerprints(mols, 4);
    CHECK(mtvs4.size() == ovs.size() + 1);
    for (auto fpi = 0u; fpi < ovs.size(); ++fpi) {
      CHECK(*ovs[fpi] == *mtvs4[fpi]);
    }
    CHECK(mtvs4.back().get() == nullptr);
#endif
  }
  SECTION("getSparseFingerprints") {
    std::vector<std::unique_ptr<SparseBitVect>> ovs;
    FingerprintFuncArguments args;
    for (const auto mp : mols) {
      ovs.emplace_back(fpgen->getSparseFingerprint(*mp, args));
    }
    mols.push_back(nullptr);  // make sure we handle this properly
    auto mtvs1 = fpgen->getSparseFingerprints(mols, 1);
    CHECK(mtvs1.size() == ovs.size() + 1);
    for (auto fpi = 0u; fpi < ovs.size(); ++fpi) {
      CHECK(*ovs[fpi] == *mtvs1[fpi]);
    }
    CHECK(mtvs1.back().get() == nullptr);
#ifdef RDK_BUILD_THREADSAFE_SSS
    auto mtvs4 = fpgen->getSparseFingerprints(mols, 4);
    CHECK(mtvs4.size() == ovs.size() + 1);
    for (auto fpi = 0u; fpi < ovs.size(); ++fpi) {
      CHECK(*ovs[fpi] == *mtvs4[fpi]);
    }
    CHECK(mtvs4.back().get() == nullptr);
#endif
  }
  SECTION("getCountFingerprints") {
    std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>> ovs;
    FingerprintFuncArguments args;
    for (const auto mp : mols) {
      ovs.emplace_back(fpgen->getCountFingerprint(*mp, args));
    }
    mols.push_back(nullptr);  // make sure we handle this properly
    auto mtvs1 = fpgen->getCountFingerprints(mols, 1);
    CHECK(mtvs1.size() == ovs.size() + 1);
    for (auto fpi = 0u; fpi < ovs.size(); ++fpi) {
      CHECK(*ovs[fpi] == *mtvs1[fpi]);
    }
    CHECK(mtvs1.back().get() == nullptr);
#ifdef RDK_BUILD_THREADSAFE_SSS
    auto mtvs4 = fpgen->getCountFingerprints(mols, 4);
    CHECK(mtvs4.size() == ovs.size() + 1);
    for (auto fpi = 0u; fpi < ovs.size(); ++fpi) {
      CHECK(*ovs[fpi] == *mtvs4[fpi]);
    }
    CHECK(mtvs4.back().get() == nullptr);
#endif
  }
  SECTION("getSparseCountFingerprints") {
    std::vector<std::unique_ptr<SparseIntVect<std::uint32_t>>> ovs;
    FingerprintFuncArguments args;
    for (const auto mp : mols) {
      ovs.emplace_back(fpgen->getSparseCountFingerprint(*mp, args));
    }
    mols.push_back(nullptr);  // make sure we handle this properly
    auto mtvs1 = fpgen->getSparseCountFingerprints(mols, 1);
    CHECK(mtvs1.size() == ovs.size() + 1);
    for (auto fpi = 0u; fpi < ovs.size(); ++fpi) {
      CHECK(*ovs[fpi] == *mtvs1[fpi]);
    }
    CHECK(mtvs1.back().get() == nullptr);
#ifdef RDK_BUILD_THREADSAFE_SSS
    auto mtvs4 = fpgen->getSparseCountFingerprints(mols, 4);
    CHECK(mtvs4.size() == ovs.size() + 1);
    for (auto fpi = 0u; fpi < ovs.size(); ++fpi) {
      CHECK(*ovs[fpi] == *mtvs4[fpi]);
    }
    CHECK(mtvs4.back().get() == nullptr);
#endif
  }
}

TEST_CASE("countBounds edge cases") {
  auto mol = "CC"_smiles;
  REQUIRE(mol);
  SECTION("just zeros") {
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGenerator(
        MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
    REQUIRE(fpGenerator);
    fpGenerator->getOptions()->df_countSimulation = true;
    fpGenerator->getOptions()->d_countBounds = {0, 0, 0, 0};
    std::unique_ptr<ExplicitBitVect> fp(fpGenerator->getFingerprint(*mol));
    REQUIRE(fp);
    CHECK(fp->getNumBits() == 2048);
  }
  SECTION("empty bounds") {
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGenerator(
        MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
    REQUIRE(fpGenerator);
    fpGenerator->getOptions()->df_countSimulation = true;
    fpGenerator->getOptions()->d_countBounds.clear();
    REQUIRE_THROWS_AS(fpGenerator->getFingerprint(*mol), ValueErrorException);
  }
  SECTION("really big") {
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGenerator(
        MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
    REQUIRE(fpGenerator);
    fpGenerator->getOptions()->df_countSimulation = true;
    fpGenerator->getOptions()->d_countBounds =
        std::vector<unsigned int>((1 << 11) + 1, 0);
    REQUIRE_THROWS_AS(fpGenerator->getFingerprint(*mol), ValueErrorException);
  }
  SECTION("edge case") {
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGenerator(
        MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
    REQUIRE(fpGenerator);
    fpGenerator->getOptions()->df_countSimulation = true;
    fpGenerator->getOptions()->d_countBounds =
        std::vector<unsigned int>(2047, 0);
    std::unique_ptr<ExplicitBitVect> fp(fpGenerator->getFingerprint(*mol));
    REQUIRE(fp);
    CHECK(fp->getNumBits() == 2048);
  }
}

TEST_CASE("Github #7986: Morgan fingerprints, chirality, and radius") {
  // chiral, not obvious until radius 2:
  auto mol1 = "FC[C@H](F)CCl.FC[C@@H](F)CCl"_smiles;
  REQUIRE(mol1);
  // not chiral, but flagged as being so:
  auto mol2 = "FC[C@H](F)CF.FC[C@@H](F)CF"_smiles;
  REQUIRE(mol2);
  // set bogus chirality tags
  mol2->getAtomWithIdx(2)->setChiralTag(Atom::CHI_TETRAHEDRAL_CW);
  mol2->getAtomWithIdx(8)->setChiralTag(Atom::CHI_TETRAHEDRAL_CCW);

  MorganFingerprint::MorganArguments args;
  args.df_includeChirality = true;
  args.df_includeRedundantEnvironments = true;

  SECTION("radius=1") {
    args.d_radius = 1;
    std::unique_ptr<FingerprintGenerator<std::uint32_t>> fpGenerator(
        MorganFingerprint::getMorganGenerator<std::uint32_t>(args));
    REQUIRE(fpGenerator);
    AdditionalOutput ao;
    ao.allocateBitInfoMap();
    ao.allocateAtomToBits();

    FingerprintFuncArguments fargs;
    fargs.additionalOutput = &ao;

    std::unique_ptr<SparseIntVect<std::uint32_t>> fp(
        fpGenerator->getSparseCountFingerprint(*mol1, fargs));
    REQUIRE(fp);
    // the actual chiral centers... we don't see these with radius=1:
    CHECK(ao.atomToBits->at(2) == ao.atomToBits->at(8));
    // neighboring atoms, these are always the same
    CHECK(ao.atomToBits->at(4) == ao.atomToBits->at(10));
  }
  SECTION("radius=2") {
    args.d_radius = 2;
    std::unique_ptr<FingerprintGenerator<std::uint32_t>> fpGenerator(
        MorganFingerprint::getMorganGenerator<std::uint32_t>(args));
    REQUIRE(fpGenerator);
    AdditionalOutput ao;
    ao.allocateBitInfoMap();
    ao.allocateAtomToBits();

    FingerprintFuncArguments fargs;
    fargs.additionalOutput = &ao;

    std::unique_ptr<SparseIntVect<std::uint32_t>> fp(
        fpGenerator->getSparseCountFingerprint(*mol1, fargs));
    REQUIRE(fp);
    // the actual chiral centers... now we see them:
    CHECK(ao.atomToBits->at(2) != ao.atomToBits->at(8));
    // neighboring atoms, these are always the same
    CHECK(ao.atomToBits->at(4) == ao.atomToBits->at(10));

    fp = fpGenerator->getSparseCountFingerprint(*mol2, fargs);
    REQUIRE(fp);
    // no chirality here, so we should see the same bits:
    CHECK(ao.atomToBits->at(2) == ao.atomToBits->at(8));
    CHECK(ao.atomToBits->at(4) == ao.atomToBits->at(10));
  }
}

TEST_CASE("github #6679: suspicious value for atom pair code calculation") {
  SECTION("invariants") {
    std::vector<std::pair<std::string, UINT_VECT>> data = {
        {"C[I]", {33, 449}},  {"C[Te]", {33, 417}}, {"C[Sb]", {33, 385}},
        {"C[Sn]", {33, 481}}, {"C[Xe]", {33, 481}}, {"C[Li]", {33, 481}},
    };
    auto invg = AtomPair::AtomPairAtomInvGenerator();
    for (const auto &pr : data) {
      auto mol = v2::SmilesParse::MolFromSmiles(pr.first);
      REQUIRE(mol);
      std::unique_ptr<UINT_VECT> invs{invg.getAtomInvariants(*mol)};
      INFO(pr.first);
      CHECK(*invs == pr.second);
    }
  }
  SECTION("fingerprints") {
    std::vector<std::pair<std::string, unsigned int>> data = {
        {"C[I]", 7918328},  {"C[Te]", 7918456}, {"C[Sb]", 7918584},
        {"C[Sn]", 7918200}, {"C[Xe]", 7918200}, {"C[Li]", 7918200},
    };
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpg{
        AtomPair::getAtomPairGenerator<std::uint64_t>()};
    for (const auto &pr : data) {
      auto mol = v2::SmilesParse::MolFromSmiles(pr.first);
      REQUIRE(mol);
      std::unique_ptr<SparseBitVect> fp{fpg->getSparseFingerprint(*mol)};
      INFO(pr.first);
      CHECK(fp->getNumOnBits() == 1);
      CHECK((*fp)[pr.second]);
    }
  }
}

TEST_CASE("atomsPerBit") {
  auto mol = "c1ccccn1"_smiles;
  REQUIRE(mol);
  AdditionalOutput ao;
  ao.allocateAtomsPerBit();
  REQUIRE(ao.atomsPerBit);
  FingerprintFuncArguments args;
  args.additionalOutput = &ao;
  SECTION("Morgan") {
    unsigned radius = 2;
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpg(
        MorganFingerprint::getMorganGenerator<std::uint64_t>(radius));
    REQUIRE(fpg);
    auto fp = fpg->getFingerprint(*mol, args);
    auto &apb = *ao.atomsPerBit;
    REQUIRE(apb.size() == fp->getNumOnBits());
    REQUIRE(apb[378].size() == 1);
    CHECK(apb[378][0] == std::vector<int>({5}));
    REQUIRE(apb[1155].size() == 2);
    CHECK(apb[1155][0] == std::vector<int>({3, 1, 2, 4, 5}));
  }
  SECTION("RDKit") {
    unsigned minPath = 1;
    unsigned maxPath = 5;
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpg(
        RDKitFP::getRDKitFPGenerator<std::uint64_t>(minPath, maxPath));
    REQUIRE(fpg);
    auto fp = fpg->getFingerprint(*mol, args);
    auto &apb = *ao.atomsPerBit;
    REQUIRE(apb.size() == fp->getNumOnBits());
    REQUIRE(apb[104].size() == 2);
    REQUIRE(apb[104][0] == std::vector<int>({0, 1, 2, 4, 5}));
  }
  SECTION("AP") {
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpg(
        AtomPair::getAtomPairGenerator<std::uint64_t>());
    REQUIRE(fpg);
    auto fp = fpg->getFingerprint(*mol, args);
    auto &apb = *ao.atomsPerBit;
    REQUIRE(apb.size() == fp->getNumOnBits());
    REQUIRE(apb[1244].size() == 4);
    CHECK(apb[1244][0] == std::vector<int>({0, 2}));
  }
  SECTION("TT") {
    std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpg(
        TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>());
    REQUIRE(fpg);
    auto fp = fpg->getFingerprint(*mol, args);
    auto &apb = *ao.atomsPerBit;
    REQUIRE(apb.size() == fp->getNumOnBits());
    REQUIRE(apb[140].size() == 2);
    REQUIRE(apb[140][0] == std::vector<int>({2, 1, 0, 5}));
  }
}

TEST_CASE("RDKit fingerprinter and ignoreAtoms") {
  auto mol = "CCO"_smiles;
  REQUIRE(mol);
  RDKitFP::RDKitFPArguments args;
  args.d_numBitsPerFeature = 1;
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpg{
      RDKitFP::getRDKitFPGenerator<std::uint64_t>(args)};
  REQUIRE(fpg);
  std::unique_ptr<SparseBitVect> fp1{fpg->getSparseFingerprint(*mol)};
  CHECK(fp1->getNumOnBits() == 3);
  std::vector<std::uint32_t> ignoreAtoms = {2};
  RDKit::FingerprintFuncArguments funcArgs;
  funcArgs.ignoreAtoms = &ignoreAtoms;
  std::unique_ptr<SparseBitVect> fp2{
      fpg->getSparseFingerprint(*mol, funcArgs)};
  CHECK(fp2->getNumOnBits() == 1);
  std::vector<int> obl;
  fp2->getOnBits(obl);
  REQUIRE(obl.size() == 1);
  CHECK((*fp1)[obl[0]] == 1);
  // make sure we continue to ignore the atoms even if they are fromAtoms
  funcArgs.fromAtoms = &ignoreAtoms;
  std::unique_ptr<SparseBitVect> fp3{
      fpg->getSparseFingerprint(*mol, funcArgs)};
  CHECK(fp3->getNumOnBits() == 0);
}

TEST_CASE("Morgan feature invariants take at most 32 patterns") {
  using Catch::Matchers::ContainsSubstring;
  auto mol = "OCCN"_smiles;
  REQUIRE(mol);
  std::vector<std::unique_ptr<ROMol>> owned;
  std::vector<const ROMol *> patterns;
  for (unsigned int i = 0; i < 32; ++i) {
    owned.emplace_back(SmartsToMol("[OX2]"));
    REQUIRE(owned.back());
    patterns.push_back(owned.back().get());
  }
  std::vector<std::uint32_t> invars(mol->getNumAtoms());

  SECTION("32 patterns fill the invariant") {
    MorganFingerprints::getFeatureInvariants(*mol, invars, &patterns);
    CHECK(invars[0] == 0xffffffffu);
    CHECK(invars[3] == 0u);
  }
  SECTION("33 are rejected") {
    owned.emplace_back(SmartsToMol("[OX2]"));
    patterns.push_back(owned.back().get());
    CHECK_THROWS_WITH(
        MorganFingerprints::getFeatureInvariants(*mol, invars, &patterns),
        ContainsSubstring("getFeatureInvariants() takes at most 32"));
    CHECK_THROWS_WITH(
        MorganFingerprint::MorganFeatureAtomInvGenerator(&patterns),
        ContainsSubstring("MorganFeatureAtomInvGenerator takes at most 32"));
  }
  SECTION("a null pattern is rejected") {
    patterns[1] = nullptr;
    CHECK_THROWS_WITH(
        MorganFingerprints::getFeatureInvariants(*mol, invars, &patterns),
        ContainsSubstring("getFeatureInvariants() got a null pattern"));
    CHECK_THROWS_WITH(
        MorganFingerprint::MorganFeatureAtomInvGenerator(&patterns),
        ContainsSubstring("MorganFeatureAtomInvGenerator got a null pattern"));
  }
}

TEST_CASE("Morgan feature patterns are checked when read from JSON") {
  using Catch::Matchers::ContainsSubstring;
  auto pattern = "[OX2]"_smarts;
  REQUIRE(pattern);
  std::vector<const ROMol *> patterns(32, pattern.get());
  MorganFingerprint::MorganFeatureAtomInvGenerator atomInvGen(&patterns);
  MorganFingerprint::MorganArguments args;
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpGenerator(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(args, &atomInvGen));
  REQUIRE(fpGenerator);
  auto json = generatorToJSON(*fpGenerator);
  const std::string arrayStart = R"("patternSMARTS":[)";
  auto arrayPos = json.find(arrayStart);
  REQUIRE(arrayPos != std::string::npos);
  arrayPos += arrayStart.size();
  REQUIRE(generatorFromJSON(json));

  SECTION("33 patterns") {
    json.insert(arrayPos, R"("[OX2]",)");
    CHECK_THROWS_WITH(
        generatorFromJSON(json),
        ContainsSubstring("MorganFeatureAtomInvGenerator takes at most 32"));
  }
  SECTION("a pattern that does not parse") {
    // Replace the first pattern rather than adding one, so the count stays
    // within the limit.
    auto end = json.find(',', arrayPos);
    REQUIRE(end != std::string::npos);
    json.replace(arrayPos, end - arrayPos, R"("C(")");
    CHECK_THROWS_WITH(generatorFromJSON(json),
                      ContainsSubstring("could not parse pattern SMARTS C("));
  }
}

namespace {
using MorganEnvironments = std::vector<std::pair<unsigned int, unsigned int>>;

// returns the (radius, atom) pairs that set bits, sorted
MorganEnvironments getMorganEnvironments(const ROMol &mol,
                                         unsigned int radius) {
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpgen(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(radius));
  AdditionalOutput ao;
  ao.allocateBitInfoMap();
  FingerprintFuncArguments args;
  args.additionalOutput = &ao;
  fpgen->getSparseCountFingerprint(mol, args);
  MorganEnvironments res;
  for (const auto &[bitId, environments] : *ao.bitInfoMap) {
    for (const auto &[atomIdx, layer] : environments) {
      res.emplace_back(layer, atomIdx);
    }
  }
  std::sort(res.begin(), res.end());
  return res;
}
}  // namespace

TEST_CASE("Morgan environments of molecules with unusual sizes") {
  SECTION("no bonds") {
    auto mol = "[Na+].[Cl-]"_smiles;
    REQUIRE(mol);
    CHECK(getMorganEnvironments(*mol, 2) == MorganEnvironments{{0, 0}, {0, 1}});
    CHECK(getMorganEnvironments(ROMol(), 2).empty());
  }
  SECTION("an atom without bonds next to one with bonds") {
    auto mol = "O.CC"_smiles;
    REQUIRE(mol);
    CHECK(getMorganEnvironments(*mol, 2) ==
          MorganEnvironments{{0, 0}, {0, 1}, {0, 2}, {1, 1}});
  }
  SECTION("more than 8 neighbors") {
    auto mol = "F[U](F)(F)(F)(F)(F)(F)(F)(F)F"_smiles;
    REQUIRE(mol);
    REQUIRE(mol->getAtomWithIdx(1)->getDegree() == 10);
    MorganEnvironments expected;
    for (auto layer : {0u, 1u}) {
      for (auto i = 0u; i < mol->getNumAtoms(); ++i) {
        expected.emplace_back(layer, i);
      }
    }
    CHECK(getMorganEnvironments(*mol, 3) == expected);
  }
  SECTION("chains") {
    // around 64 and 128 bonds
    auto nAtoms = GENERATE(64u, 65u, 66u, 128u, 129u, 130u);
    CAPTURE(nAtoms);
    std::unique_ptr<ROMol> mol(SmilesToMol(std::string(nAtoms, 'C')));
    REQUIRE(mol);
    REQUIRE(mol->getNumBonds() == nAtoms - 1);
    // An atom is out once its environment reaches the end of the chain: its
    // neighbor further in had the same bonds one layer earlier.
    MorganEnvironments expected;
    for (auto i = 0u; i < nAtoms; ++i) {
      expected.emplace_back(0, i);
    }
    for (auto layer = 1u; layer <= 5; ++layer) {
      for (auto i = layer - 1; i <= nAtoms - layer; ++i) {
        expected.emplace_back(layer, i);
      }
    }
    CHECK(getMorganEnvironments(*mol, 5) == expected);
  }
  SECTION("macrocycles") {
    // The environments of all atoms become equal when they cover the ring, and
    // the one with the smallest bit id and atom index is used.
    const unsigned int nAtoms = 130;
    std::unique_ptr<ROMol> mol(
        SmilesToMol("C1" + std::string(nAtoms - 2, 'C') + "C1"));
    REQUIRE(mol);
    REQUIRE(mol->getNumBonds() == nAtoms);
    MorganEnvironments expected;
    for (auto layer = 0u; layer < nAtoms / 2; ++layer) {
      for (auto i = 0u; i < nAtoms; ++i) {
        expected.emplace_back(layer, i);
      }
    }
    expected.emplace_back(nAtoms / 2, 0);
    CHECK(getMorganEnvironments(*mol, nAtoms) == expected);
  }
}

TEST_CASE("Morgan environments are ordered by their bonds") {
  const unsigned int nAtoms = 130;
  std::unique_ptr<ROMol> mol(SmilesToMol(std::string(nAtoms, 'C')));
  REQUIRE(mol);
  // The atoms that are more than one bond from an end of the chain set the same
  // bit in the first layer.
  std::vector<std::pair<std::uint32_t, std::uint32_t>> expected;
  for (auto i = 2u; i < nAtoms - 2; ++i) {
    expected.emplace_back(i, 1);
  }
  SECTION("bonds in the order of the atoms") {}
  SECTION("bonds in the opposite order") {
    std::vector<unsigned int> order(nAtoms);
    std::iota(order.rbegin(), order.rend(), 0);
    mol.reset(MolOps::renumberAtoms(*mol, order));
    REQUIRE(mol->getBondWithIdx(0)->getBeginAtomIdx() == nAtoms - 1);
    std::reverse(expected.begin(), expected.end());
  }
  std::unique_ptr<FingerprintGenerator<std::uint64_t>> fpgen(
      MorganFingerprint::getMorganGenerator<std::uint64_t>(1));
  AdditionalOutput ao;
  ao.allocateBitInfoMap();
  FingerprintFuncArguments args;
  args.additionalOutput = &ao;
  fpgen->getSparseCountFingerprint(*mol, args);
  unsigned int numFound = 0;
  for (const auto &[bitId, environments] : *ao.bitInfoMap) {
    if (environments.size() == expected.size() && environments[0].second == 1) {
      CHECK(environments == expected);
      ++numFound;
    }
  }
  CHECK(numFound == 1);
}

TEST_CASE("bits match counts without count simulation") {
  auto mol = "C[C@H](F)c1ccc(CC(=O)N2CCOCC2)cc1"_smiles;
  REQUIRE(mol);
  using Generator = std::unique_ptr<FingerprintGenerator<std::uint64_t>>;
  std::vector<Generator> fpgens;
  fpgens.emplace_back(MorganFingerprint::getMorganGenerator<std::uint64_t>(2));
  fpgens.emplace_back(RDKitFP::getRDKitFPGenerator<std::uint64_t>());
  fpgens.emplace_back(AtomPair::getAtomPairGenerator<std::uint64_t>());
  fpgens.emplace_back(
      TopologicalTorsion::getTopologicalTorsionGenerator<std::uint64_t>());
  auto numBitsPerFeature = GENERATE(1u, 3u);
  auto fpSize = GENERATE(64u, 2048u);
  for (auto &fpgen : fpgens) {
    fpgen->getOptions()->df_countSimulation = false;
    fpgen->getOptions()->d_numBitsPerFeature = numBitsPerFeature;
    fpgen->getOptions()->d_fpSize = fpSize;
    CAPTURE(fpgen->infoString());

    AdditionalOutput bitOutput;
    AdditionalOutput countOutput;
    for (auto *ao : {&bitOutput, &countOutput}) {
      ao->allocateAtomToBits();
      ao->allocateAtomCounts();
      ao->allocateBitInfoMap();
      ao->allocateBitPaths();
    }
    FingerprintFuncArguments args;
    args.additionalOutput = &bitOutput;
    auto bits = fpgen->getFingerprint(*mol, args);
    args.additionalOutput = &countOutput;
    auto counts = fpgen->getCountFingerprint(*mol, args);

    IntVect expected;
    for (const auto &[bitId, count] : counts->getNonzeroElements()) {
      expected.push_back(bitId);
    }
    IntVect onBits;
    bits->getOnBits(onBits);
    CHECK(onBits == expected);
    CHECK(bits->getNumOnBits() == expected.size());
    CHECK(*bitOutput.atomToBits == *countOutput.atomToBits);
    CHECK(*bitOutput.atomCounts == *countOutput.atomCounts);
    CHECK(*bitOutput.bitInfoMap == *countOutput.bitInfoMap);
    CHECK(*bitOutput.bitPaths == *countOutput.bitPaths);
  }
}
