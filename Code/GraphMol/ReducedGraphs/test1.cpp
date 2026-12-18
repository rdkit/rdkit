//
//  Copyright (C) 2013 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <catch2/catch_all.hpp>
#include <RDGeneral/test.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/ReducedGraphs/ReducedGraphs.h>
#include <DataStructs/ExplicitBitVect.h>

#include <RDGeneral/RDLog.h>

#include <memory>
#include <string>

using namespace RDKit;

void test1() {
  ;
  {
    std::string smi = "c1ccccc1CCO";
    ROMol *m1 = SmilesToMol(smi);
    REQUIRE(m1);

    RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m1);
    std::cerr << *fp << std::endl;

    delete fp;
    delete m1;
  }

  {
    std::string smi = "c1cnccc1CCO";
    ROMol *m1 = SmilesToMol(smi);
    REQUIRE(m1);

    RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m1);
    std::cerr << *fp << std::endl;

    delete fp;
    delete m1;
  }

  {
    std::string smi = "OCCC1=CC2=C(C=CC=C2)C=C1";
    ROMol *m1 = SmilesToMol(smi);
    REQUIRE(m1);

    RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m1);
    std::cerr << *fp << std::endl;

    delete fp;
    delete m1;
  }

  {
    std::string smi = "OCCC1=CC2=C(C=CC=C2)N=C1";
    ROMol *m1 = SmilesToMol(smi);
    REQUIRE(m1);

    RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m1);
    std::cerr << *fp << std::endl;

    delete fp;
    delete m1;
  }
  {
    std::string smi = "OCCC1=CC2=C(CCCC2)N=C1";
    ROMol *m1 = SmilesToMol(smi);
    REQUIRE(m1);

    RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m1);
    std::cerr << *fp << std::endl;

    delete fp;
    delete m1;
  }
  {
    std::string smi = "OCCc1ccc(CC(C)C)cc1";
    ROMol *m1 = SmilesToMol(smi);
    REQUIRE(m1);

    RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m1);
    std::cerr << *fp << std::endl;

    delete fp;
    delete m1;
  }
  {
    std::string smi = "OCCC1CCC(CC(C)C)CC1";
    ROMol *m1 = SmilesToMol(smi);
    REQUIRE(m1);

    RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m1);
    std::cerr << *fp << std::endl;

    delete fp;
    delete m1;
  }
  {
    std::string smi = "OCCC1=CCC(CC(C)C)CC1";
    ROMol *m1 = SmilesToMol(smi);
    REQUIRE(m1);

    RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m1);
    std::cerr << *fp << std::endl;

    delete fp;
    delete m1;
  }
  {
    std::string smi = "OCCC1=CCC(CC(C)C)C=C1";
    ROMol *m1 = SmilesToMol(smi);
    REQUIRE(m1);

    RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m1);
    std::cerr << *fp << std::endl;

    delete fp;
    delete m1;
  }

  ;
}

void test2() {
  ;
  {
    std::string smi1 = "c1ccccc1CCO";
    std::string smi2 = "C1=CC=CCC1CCO";
    ROMol *m1 = SmilesToMol(smi1);
    REQUIRE(m1);
    ROMol *m2 = SmilesToMol(smi2);
    REQUIRE(m2);

    RDNumeric::DoubleVector *fp1 = ReducedGraphs::getErGFingerprint(*m1);
    RDNumeric::DoubleVector *fp2 = ReducedGraphs::getErGFingerprint(*m2);

    CHECK_THAT(RDNumeric::TanimotoSimilarity(*fp1, *fp2), Catch::Matchers::WithinAbs(1.0, 0.001));

    delete fp1;
    delete fp2;
    delete m1;
    delete m2;
  }
  {
    std::string smi1 = "c1ccccc1CCO";
    std::string smi2 = "C1CC=CCC1CCO";
    ROMol *m1 = SmilesToMol(smi1);
    REQUIRE(m1);
    ROMol *m2 = SmilesToMol(smi2);
    REQUIRE(m2);

    RDNumeric::DoubleVector *fp1 = ReducedGraphs::getErGFingerprint(*m1);
    RDNumeric::DoubleVector *fp2 = ReducedGraphs::getErGFingerprint(*m2);

    CHECK_THAT(RDNumeric::TanimotoSimilarity(*fp1, *fp2),
               !Catch::Matchers::WithinAbs(1.0, 0.001));

    delete fp1;
    delete fp2;
    delete m1;
    delete m2;
  }

  ;
}

void testCanRetrieveProp() {
  ;
  auto m = "OCCc1ccccc1"_smiles;
  std::vector<std::vector<int>> expected{{0, 1}, {}, {}, {}, {5}};
  std::vector<std::vector<int>> res;
  std::unique_ptr<ROMol> mrg(
      ReducedGraphs::generateMolExtendedReducedGraph(*m));
  for (const auto atom : mrg->atoms()) {
    std::vector<int> atomTypes;
    CHECK((atom->getPropIfPresent("_ErGAtomTypes", atomTypes)));
    res.push_back(atomTypes);
  }
  CHECK(res == expected);
  ;
}

void testGithub8201() {
  ;
  const auto m = "c4ccc(C(CCCCCCCCCCC(c1ccccc1)C2CCNCC2)C3CCNCC3)cc4"_smiles;
  REQUIRE(m);
  RDNumeric::DoubleVector *fp = ReducedGraphs::getErGFingerprint(*m);
  CHECK(fp->size() == 315);
  CHECK((*fp)[314] == 1.0);
  ;
  delete fp;
}

void testCachedDistanceMatrix() {
  ;
  std::string smi = "C=C/C(C)=C/C[C@H]1OC1(C)C";
  std::unique_ptr<ROMol> fresh(SmilesToMol(smi));
  std::unique_ptr<ROMol> cached(SmilesToMol(smi));
  REQUIRE(fresh);
  REQUIRE(cached);
  // populate the molecule-level computed distance-matrix cache:
  MolOps::getDistanceMat(*cached);
  std::unique_ptr<RDNumeric::DoubleVector> fp1(
      ReducedGraphs::getErGFingerprint(*fresh));
  std::unique_ptr<RDNumeric::DoubleVector> fp2(
      ReducedGraphs::getErGFingerprint(*cached));
  CHECK(fp1->size() == fp2->size());
  for (unsigned int i = 0; i < fp1->size(); ++i) {
    CHECK((*fp1)[i] == (*fp2)[i]);
  }
}

TEST_CASE("ReducedGraphs test1") {
  RDLog::InitLogs();
  test1();
  test2();
  testCanRetrieveProp();
  testGithub8201();
  testCachedDistanceMatrix();
}
