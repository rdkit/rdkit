//
// Copyright (C) David Cosgrove and other RDKit contributors 2026.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.

#include <GraphMol/SmilesParse/SmilesParse.h>

#include "FMCS.h"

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

TEST_CASE("GitHub #9922: ring fusion MCS on symmetrized-SSSR polycycles") {
  SECTION("Identical paracyclophane and bridged/polycyclic molecules") {
    const std::vector<std::string> smilesList = {
        "n1cc2ccc1CCNCCCSCCCC2",            // #9922 pyridinophane
        "C1CC2CCC1CC2",                     // bicyclo[2.2.2]octane
        "C1C2CC3CC1CC(C2)C3",               // adamantane
        "C12C3C4C1C5C2C3C45",               // cubane
        "c1cc2ccc3ccc4ccc5ccc6ccc1c7c2c3c4c5c67",  // coronene
    };
    for (const auto &smi : smilesList) {
      CAPTURE(smi);
      ROMOL_SPTR mol(v2::SmilesParse::MolFromSmiles(smi));
      REQUIRE(mol);
      std::vector<ROMOL_SPTR> mols{mol, ROMOL_SPTR(new ROMol(*mol))};

      for (auto ringComp :
           {IgnoreRingFusion, PermissiveRingFusion, StrictRingFusion}) {
        for (bool ringOnly : {false, true}) {
          for (bool completeRings : {false, true}) {
            CAPTURE(static_cast<int>(ringComp), ringOnly, completeRings);
            MCSParameters p;
            p.MaximizeBonds = true;
            p.Timeout = 60;
            p.AtomCompareParameters.RingMatchesRingOnly = ringOnly;
            p.AtomCompareParameters.CompleteRingsOnly = completeRings;
            p.BondCompareParameters.RingMatchesRingOnly = ringOnly;
            p.BondCompareParameters.CompleteRingsOnly = completeRings;
            p.BondCompareParameters.MatchFusedRings =
                (ringComp != IgnoreRingFusion);
            p.BondCompareParameters.MatchFusedRingsStrict =
                (ringComp == StrictRingFusion);
            auto res = findMCS(mols, &p);
            CHECK_FALSE(res.Canceled);
            CHECK(res.NumAtoms == mol->getNumAtoms());
            CHECK(res.NumBonds == mol->getNumBonds());
          }
        }
      }
    }
  }

  SECTION(
      "StrictRingFusion still preserves partial ring and rejects envelopes") {
    // Pyridinophane vs its O-analog shares the intact pyridine ring + chains
    ROMOL_SPTR mS(v2::SmilesParse::MolFromSmiles("n1cc2ccc1CCNCCCSCCCC2"));
    ROMOL_SPTR mO(v2::SmilesParse::MolFromSmiles("n1cc2ccc1CCNCCCOCCCC2"));
    REQUIRE(mS);
    REQUIRE(mO);
    {
      MCSParameters p;
      p.BondCompareParameters.MatchFusedRings = true;
      p.BondCompareParameters.MatchFusedRingsStrict = true;
      auto res = findMCS({mS, mO}, &p);
      CHECK(res.NumAtoms == 16);
      CHECK(res.NumBonds == 16);
    }
    {
      MCSParameters p;
      p.BondCompareParameters.CompleteRingsOnly = true;
      p.BondCompareParameters.MatchFusedRings = true;
      p.BondCompareParameters.MatchFusedRingsStrict = true;
      auto res = findMCS({mS, mO}, &p);
      CHECK(res.NumAtoms == 6);
      CHECK(res.NumBonds == 6);
    }

    // Coronene vs benzo[ghi]perylene (5 of 6 outer rings intact)
    ROMOL_SPTR coronene(v2::SmilesParse::MolFromSmiles(
        "c1cc2ccc3ccc4ccc5ccc6ccc1c7c2c3c4c5c67"));
    ROMOL_SPTR benzoperylene(v2::SmilesParse::MolFromSmiles(
        "c1cc2ccc3ccc4ccc5cccc6c(c1)c2c3c4c56"));
    REQUIRE(coronene);
    REQUIRE(benzoperylene);
    {
      MCSParameters p;
      p.BondCompareParameters.CompleteRingsOnly = true;
      p.AtomCompareParameters.CompleteRingsOnly = true;
      p.BondCompareParameters.MatchFusedRings = true;
      p.BondCompareParameters.MatchFusedRingsStrict = true;
      auto res = findMCS({coronene, benzoperylene}, &p);
      CHECK(res.NumAtoms == benzoperylene->getNumAtoms());
      CHECK(res.NumBonds == benzoperylene->getNumBonds());
    }

    // Bridged bicyclo[3.2.1]octane vs cycloheptane: outer 7-ring envelope is
    // allowed under PermissiveRingFusion, rejected under StrictRingFusion
    ROMOL_SPTR bicyclo321(v2::SmilesParse::MolFromSmiles("C1CC2CCC(C1)C2"));
    ROMOL_SPTR cycloheptane(v2::SmilesParse::MolFromSmiles("C1CCCCCC1"));
    REQUIRE(bicyclo321);
    REQUIRE(cycloheptane);
    {
      MCSParameters p;
      p.BondCompareParameters.CompleteRingsOnly = true;
      p.BondCompareParameters.MatchFusedRings = true;
      auto resPerm = findMCS({bicyclo321, cycloheptane}, &p);
      CHECK(resPerm.NumAtoms == 7);
      CHECK(resPerm.NumBonds == 7);

      p.BondCompareParameters.MatchFusedRingsStrict = true;
      auto resStrict = findMCS({bicyclo321, cycloheptane}, &p);
      CHECK(resStrict.NumAtoms == 0);
      CHECK(resStrict.NumBonds == 0);
    }

    // All-fused cubane cage vs cyclohexane: 6-bond chair envelope across
    // incomplete 4-membered faces is allowed under PermissiveRingFusion,
    // rejected under StrictRingFusion; cubane vs cyclobutane still matches
    // an intact 4-membered face, and cyclohexyl-cubane still matches
    // cyclohexane via its true 6-membered ring
    ROMOL_SPTR cubane(v2::SmilesParse::MolFromSmiles("C12C3C4C1C5C2C3C45"));
    ROMOL_SPTR cyclohexane(v2::SmilesParse::MolFromSmiles("C1CCCCC1"));
    ROMOL_SPTR cyclobutane(v2::SmilesParse::MolFromSmiles("C1CCC1"));
    ROMOL_SPTR bicyclo222(v2::SmilesParse::MolFromSmiles("C1CC2CCC1CC2"));
    ROMOL_SPTR cyclohexylCubane(
        v2::SmilesParse::MolFromSmiles("C1CCCCC1C23C4C5C2C6C3C4C56"));
    REQUIRE(cubane);
    REQUIRE(cyclohexane);
    REQUIRE(cyclobutane);
    REQUIRE(bicyclo222);
    REQUIRE(cyclohexylCubane);
    {
      MCSParameters p;
      p.BondCompareParameters.CompleteRingsOnly = true;
      p.BondCompareParameters.MatchFusedRings = true;
      auto resPerm = findMCS({cubane, cyclohexane}, &p);
      CHECK(resPerm.NumAtoms == 6);
      CHECK(resPerm.NumBonds == 6);

      p.BondCompareParameters.MatchFusedRingsStrict = true;
      auto resStrict = findMCS({cubane, cyclohexane}, &p);
      CHECK(resStrict.NumAtoms == 0);
      CHECK(resStrict.NumBonds == 0);

      // Without CompleteRingsOnly, strict fusion rejects the 6-bond closed
      // envelope cycle while permitting a 5-bond open chain
      p.BondCompareParameters.CompleteRingsOnly = false;
      auto resStrictOpen = findMCS({cubane, cyclohexane}, &p);
      CHECK(resStrictOpen.NumAtoms == 6);
      CHECK(resStrictOpen.NumBonds == 5);
    }
    {
      MCSParameters p;
      p.BondCompareParameters.CompleteRingsOnly = true;
      p.BondCompareParameters.MatchFusedRings = true;
      p.BondCompareParameters.MatchFusedRingsStrict = true;
      auto resFace = findMCS({cubane, cyclobutane}, &p);
      CHECK(resFace.NumAtoms == 4);
      CHECK(resFace.NumBonds == 4);

      auto resCageVsBridged = findMCS({cubane, bicyclo222}, &p);
      CHECK(resCageVsBridged.NumAtoms == 0);
      CHECK(resCageVsBridged.NumBonds == 0);

      auto resSubst = findMCS({cyclohexylCubane, cyclohexane}, &p);
      CHECK(resSubst.NumAtoms == 6);
      CHECK(resSubst.NumBonds == 6);
    }

    // Substituted cubanes where Stage 0 all-bonds expansion fails at the
    // substituted vertex still find the intact 12-bond cubane core
    ROMOL_SPTR fCubane(v2::SmilesParse::MolFromSmiles("FC12C3C4C1C5C2C3C45"));
    ROMOL_SPTR clCubane(
        v2::SmilesParse::MolFromSmiles("ClC12C3C4C1C5C2C3C45"));
    REQUIRE(fCubane);
    REQUIRE(clCubane);
    {
      MCSParameters p;
      p.BondCompareParameters.CompleteRingsOnly = true;
      p.BondCompareParameters.MatchFusedRings = true;
      p.BondCompareParameters.MatchFusedRingsStrict = true;
      auto res = findMCS({fCubane, clCubane}, &p);
      CHECK(res.NumAtoms == 8);
      CHECK(res.NumBonds == 12);
    }

    // Eta6-iron-benzene complexes with zero-order and dative coordination
    // bonds: non-ring coordination bonds must not form spurious cycles
    for (auto coordBondType : {Bond::ZERO, Bond::DATIVE}) {
      auto feBenzene = std::make_shared<RWMol>();
      feBenzene->addAtom(new Atom(26), true, true);
      for (int i = 0; i < 6; ++i) {
        feBenzene->addAtom(new Atom(6), true, true);
      }
      for (int i = 1; i <= 6; ++i) {
        feBenzene->addBond(i, (i % 6) + 1, Bond::AROMATIC);
        feBenzene->addBond(i, 0, coordBondType);
      }
      MolOps::sanitizeMol(*feBenzene);
      ROMOL_SPTR copy1(new ROMol(*feBenzene));
      ROMOL_SPTR copy2(new ROMol(*feBenzene));
      for (auto strict : {false, true}) {
        for (bool completeRings : {false, true}) {
          MCSParameters p;
          p.BondCompareParameters.CompleteRingsOnly = completeRings;
          p.BondCompareParameters.MatchFusedRings = true;
          p.BondCompareParameters.MatchFusedRingsStrict = strict;
          auto res = findMCS({copy1, copy2}, &p);
          CHECK(res.NumAtoms == 7);
          CHECK(res.NumBonds == 12);
        }
      }
    }

    // Inputs prepared manually with unsymmetrized MolOps::findSSSR() (5 of 6
    // faces on cubane) must still match identically without mutating RingInfo
    {
      v2::SmilesParse::SmilesParserParams ps;
      ps.sanitize = false;
      auto raw1 = v2::SmilesParse::MolFromSmiles("C12C3C4C1C5C2C3C45", ps);
      REQUIRE(raw1);
      raw1->updatePropertyCache();
      MolOps::findSSSR(*raw1);
      ROMOL_SPTR sssrCubane1(raw1.release());
      ROMOL_SPTR sssrCubaneCopy(new ROMol(*sssrCubane1));
      std::unique_ptr<ROMol> renum(
          MolOps::renumberAtoms(*sssrCubane1, {5, 6, 7, 4, 1, 2, 3, 0}));
      renum->getRingInfo()->reset();
      MolOps::findSSSR(*renum);
      ROMOL_SPTR sssrCubanePerm(renum.release());
      REQUIRE(sssrCubane1->getRingInfo()->numRings() == 5);
      REQUIRE(!sssrCubane1->getRingInfo()->isSymmSssr());
      REQUIRE(sssrCubanePerm->getRingInfo()->numRings() == 5);
      REQUIRE(!sssrCubanePerm->getRingInfo()->isSymmSssr());

      for (const auto &other : {sssrCubaneCopy, sssrCubanePerm}) {
        for (auto strict : {false, true}) {
          for (bool completeRings : {false, true}) {
            MCSParameters p;
            p.BondCompareParameters.CompleteRingsOnly = completeRings;
            p.BondCompareParameters.MatchFusedRings = true;
            p.BondCompareParameters.MatchFusedRingsStrict = strict;
            auto res = findMCS({sssrCubane1, other}, &p);
            CHECK(res.NumAtoms == 8);
            CHECK(res.NumBonds == 12);
          }
        }
      }
      {
        MCSParameters p;
        p.BondCompareParameters.CompleteRingsOnly = true;
        p.BondCompareParameters.MatchFusedRings = true;
        p.BondCompareParameters.MatchFusedRingsStrict = true;
        auto res = findMCS({sssrCubane1, cyclohexane}, &p);
        CHECK(res.NumAtoms == 0);
        CHECK(res.NumBonds == 0);
      }
      CHECK(sssrCubane1->getRingInfo()->numRings() == 5);
      CHECK(!sssrCubane1->getRingInfo()->isSymmSssr());
      CHECK(sssrCubanePerm->getRingInfo()->numRings() == 5);
      CHECK(!sssrCubanePerm->getRingInfo()->isSymmSssr());
    }
  }
}
