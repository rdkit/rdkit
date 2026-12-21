//
//  Copyright (C) 2008-2021 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//
//  Created by Greg Landrum, July 2008
//

//
//  Expected test results here correspond to v1.0 of the open-source
//  avalontoolkit
//

#include <RDGeneral/test.h>
#include <RDGeneral/RDLog.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <RDGeneral/Invariant.h>
#include <DataStructs/ExplicitBitVect.h>
#include <DataStructs/BitOps.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <fstream>
#include <cstdio>
#include "AvalonTools.h"

#include <string>

using namespace RDKit;

void test1() {
  BOOST_LOG(rdInfoLog) << "testing canonical smiles generation" << std::endl;

  {
    ROMol *m = static_cast<ROMol *>(SmilesToMol("c1ccccc1"));
    TEST_ASSERT(m);
    std::string smi = AvalonTools::getCanonSmiles(*m);
    TEST_ASSERT(smi == "c1ccccc1");
    delete m;
  }
  {
    ROMol *m = static_cast<ROMol *>(SmilesToMol("c1cccnc1"));
    TEST_ASSERT(m);
    std::string smi = AvalonTools::getCanonSmiles(*m);
    TEST_ASSERT(smi == "c1ccncc1");
    delete m;
  }
  {
    ROMol *m = static_cast<ROMol *>(SmilesToMol("n1ccccc1"));
    TEST_ASSERT(m);
    std::string smi = AvalonTools::getCanonSmiles(*m);
    TEST_ASSERT(smi == "c1ccncc1");
    delete m;
  }
  {
    std::string smi = AvalonTools::getCanonSmiles("n1ccccc1", true);
    TEST_ASSERT(smi == "c1ccncc1");
  }
  {
    std::string smi = AvalonTools::getCanonSmiles("c1cccnc1", true);
    TEST_ASSERT(smi == "c1ccncc1");
  }

  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}
void test2() {
  BOOST_LOG(rdInfoLog) << "testing coordinate generation" << std::endl;

#if 1
  {
    RWMol *m = SmilesToMol("c1cccnc1");
    TEST_ASSERT(m);
    unsigned int confId = AvalonTools::set2DCoords(*m);
    TEST_ASSERT(m->getNumConformers() == 1);
    TEST_ASSERT(confId == 0);
    delete m;
  }
#endif
  {
    std::string molb = AvalonTools::set2DCoords("c1cccnc1", true);
    TEST_ASSERT(molb != "");
  }

  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void test3() {
  BOOST_LOG(rdInfoLog) << "testing fingerprint generation" << std::endl;

  {
    ROMol *m = static_cast<ROMol *>(SmilesToMol("c1ccccn1"));
    TEST_ASSERT(m);
    ExplicitBitVect bv(512);
    AvalonTools::getAvalonFP(*m, bv, 512, false, true, 0x00006FFF);
    BOOST_LOG(rdInfoLog) << "c1ccccn1 " << bv.getNumOnBits() << std::endl;
    TEST_ASSERT(bv.getNumOnBits() == 18);
    delete m;
  }
  {
    ROMol *m = static_cast<ROMol *>(SmilesToMol("c1ccccc1"));
    TEST_ASSERT(m);
    ExplicitBitVect bv(512);
    AvalonTools::getAvalonFP(*m, bv, 512, false, true, 0x006FFF);
    BOOST_LOG(rdInfoLog) << "c1ccccn1 " << bv.getNumOnBits() << std::endl;
    TEST_ASSERT(bv.getNumOnBits() == 6);
    delete m;
  }
  {
    ROMol *m = static_cast<ROMol *>(SmilesToMol("c1nnccc1"));
    TEST_ASSERT(m);
    ExplicitBitVect bv(512);
    AvalonTools::getAvalonFP(*m, bv, 512, false, true, 0x006FFF);
    BOOST_LOG(rdInfoLog) << "c1nnccc1 " << bv.getNumOnBits() << std::endl;
    TEST_ASSERT(bv.getNumOnBits() == 28);
    delete m;
  }
  {
    ROMol *m = static_cast<ROMol *>(SmilesToMol("c1ncncc1"));
    TEST_ASSERT(m);
    ExplicitBitVect bv(512);
    AvalonTools::getAvalonFP(*m, bv, 512, false, true, 0x006FFF);
    BOOST_LOG(rdInfoLog) << "c1ncncc1 " << bv.getNumOnBits() << std::endl;
    TEST_ASSERT(bv.getNumOnBits() == 25);
    delete m;
  }
  {
    ExplicitBitVect bv(512);
    AvalonTools::getAvalonFP("c1cccnc1", true, bv, 512, false, true, 0x006FFF);
    BOOST_LOG(rdInfoLog) << "c1cccnc1 " << bv.getNumOnBits() << std::endl;
    TEST_ASSERT(bv.getNumOnBits() == 18);
  }
  {
    ExplicitBitVect bv(512);
    AvalonTools::getAvalonFP("c1ccccc1", true, bv, 512, false, true, 0x006FFF);
    BOOST_LOG(rdInfoLog) << "c1ccccc1 " << bv.getNumOnBits() << std::endl;
    TEST_ASSERT(bv.getNumOnBits() == 6);
  }

  {
    ROMol *m = static_cast<ROMol *>(SmilesToMol("c1cccnc1"));
    TEST_ASSERT(m);
    ExplicitBitVect bv(1024);
    AvalonTools::getAvalonFP(*m, bv, 1024, false, true, 0x006FFF);
    BOOST_LOG(rdInfoLog) << "c1cccnc1 " << bv.getNumOnBits() << std::endl;
    TEST_ASSERT(bv.getNumOnBits() == 19);
    delete m;
  }
  {
    ExplicitBitVect bv(2048);
    AvalonTools::getAvalonFP("c1cocc1", true, bv, 2048, false, true, 0x006FFF);
    BOOST_LOG(rdInfoLog) << "c1cocc1 " << bv.getNumOnBits() << std::endl;
    TEST_ASSERT(bv.getNumOnBits() == 53);
  }
  {
    ExplicitBitVect bv(2048);
    AvalonTools::getAvalonFP("C1=COC=C1", true, bv, 2048, false, true,
                             0x006FFF);
    BOOST_LOG(rdInfoLog) << "C1=COC=C1 " << bv.getNumOnBits() << std::endl;
    TEST_ASSERT(bv.getNumOnBits() == 53);
  }

  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testGitHub1062() {
  BOOST_LOG(rdInfoLog) << "testing GitHub issue #1062:  pyAvalonTools not "
                          "preserving the stereochemistry of double bonds when "
                          "computing 2D coordinates"
                       << std::endl;
  {
    std::string s0 = "C/C=C\\C";
    ROMol *m1 = SmilesToMol(s0);
    auto s1 = MolToSmiles(*m1);
    AvalonTools::set2DCoords(*m1);
    std::string mb = MolToMolBlock(*m1);
    ROMol *m2 = MolBlockToMol(mb);
    std::string s2 = MolToSmiles(*m2);
    delete m1;
    delete m2;
    TEST_ASSERT(s1 == s2);
  }
  {
    // repeat the test with an input smiles that is not canonical
    // to verify that the implementation is not sensitive to the
    // ordering of atoms
    std::string s0 = "C/C=C(F)\\C";
    ROMol *m1 = SmilesToMol(s0);
    auto s1 = MolToSmiles(*m1);
    TEST_ASSERT(s1 != s0);
    AvalonTools::set2DCoords(*m1);
    std::string mb = MolToMolBlock(*m1);
    ROMol *m2 = MolBlockToMol(mb);
    std::string s2 = MolToSmiles(*m2);
    delete m1;
    delete m2;
    TEST_ASSERT(s1 == s2);
  }
}

void testRDK151() {
  BOOST_LOG(rdInfoLog) << "testing Jira issue RDK-151:  pyAvalonTools not "
                          "generating chiral smiles from molecules"
                       << std::endl;

  {
    std::string tSmi = "C[C@H](F)Cl";
    auto *m = static_cast<ROMol *>(SmilesToMol(tSmi));
    TEST_ASSERT(m);
    std::string smi = AvalonTools::getCanonSmiles(tSmi, true);
    CHECK_INVARIANT(smi == tSmi, smi + "!=" + tSmi);
    smi = AvalonTools::getCanonSmiles(*m);
    CHECK_INVARIANT(smi == tSmi, smi + "!=" + tSmi);

    delete m;
  }

  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testSmilesFailures() {
  BOOST_LOG(rdInfoLog) << "testing handling of bad smiles strings" << std::endl;

  {
    std::string tSmi = "C1C";
    std::string smi = AvalonTools::getCanonSmiles(tSmi, true);
    CHECK_INVARIANT(smi == "", smi);
  }

  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testSubstructFps() {
  BOOST_LOG(rdInfoLog) << "testing substructure fingerprints " << std::endl;
  {
    ExplicitBitVect bv1(512), bv2(512);
    AvalonTools::getAvalonFP("c1ccccc1", true, bv1, 512, true, true,
                             AvalonTools::avalonSSSBits);
    AvalonTools::getAvalonFP("c1ccccc1C(F)(F)F", true, bv2, 512);
    TEST_ASSERT((bv1 & bv2) == bv1);
    AvalonTools::getAvalonFP("c1ccccc1C(F)(F)F", true, bv1, 512);
    TEST_ASSERT((bv1 & bv2) == bv1);
    AvalonTools::getAvalonFP("c1cccc(C)c1C(F)(F)F", true, bv2, 512);
    TEST_ASSERT((bv1 & bv2) == bv1);
  }
  {
    ExplicitBitVect bv1(512), bv2(512);
    AvalonTools::getAvalonFP("c1ccccc1O", true, bv1, 512, true, true,
                             AvalonTools::avalonSSSBits);
    AvalonTools::getAvalonFP("c1ccccc1OC", true, bv2, 512);
    TEST_ASSERT((bv1 & bv2) == bv1);
  }
  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testStruChk() {
  BOOST_LOG(rdInfoLog) << "testing structure checking " << std::endl;
  {
    int errs = 0;
    RDKit::ROMOL_SPTR m = AvalonTools::checkMol(errs, "c1ccccc1", true);
    TEST_ASSERT(errs == 0);
    m = AvalonTools::checkMol(errs, "c1c(R)cccc1C1(CC-C(C)C1)C", true);
    TEST_ASSERT(errs != 0);
  }
  {
    int errs = 0;
    std::string res;
    boost::tie(res, errs) = AvalonTools::checkMolString("c1ccccc1", true);
    TEST_ASSERT(errs == 0);
    TEST_ASSERT(res != "");
    boost::tie(res, errs) =
        AvalonTools::checkMolString("c1c(R)cccc1C1(CC-C(C)C1)C", true);
    TEST_ASSERT(errs == 1);
    TEST_ASSERT(res == "");
  }
  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testBadMolfile() {
  BOOST_LOG(rdInfoLog) << "testing handling bad molecules " << std::endl;
  // some tests around dealing with bad mol blocks
  {
    std::string molb =
        "SNAP007157A\n\
  MACCS-II3194121345\n\
\n\
0    0  0  0  0";
    std::string smi = AvalonTools::getCanonSmiles(molb, false);
    CHECK_INVARIANT(smi == "", smi);

    ExplicitBitVect bv(1024);
    AvalonTools::getAvalonFP(molb, false, bv, 1024);
    TEST_ASSERT(bv.getNumOnBits() == 0);

    std::string oMolb;
    AvalonTools::set2DCoords(molb, false);
    CHECK_INVARIANT(oMolb == "", oMolb);
  }
}

void testSmilesSegFault() {
  BOOST_LOG(rdInfoLog)
      << "testing a canonical smiles case that led to seg faults " << std::endl;
  // some tests around dealing with bad mol blocks
  {
    std::string inSmi(1024, 'C');
    std::string smi = AvalonTools::getCanonSmiles(inSmi, true);
    TEST_ASSERT(smi == inSmi);
  }
  {
    std::string inSmi(1534, 'C');
    std::string smi = AvalonTools::getCanonSmiles(inSmi, true);
    TEST_ASSERT(smi == inSmi);
  }
  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testGithub336() {
  BOOST_LOG(rdInfoLog) << "testing github issue 336: bad canonical smiles for "
                          "conjugated double bonds"
                       << std::endl;
  // some tests around dealing with bad mol blocks
  {
    std::string pathName = getenv("RDBASE");
    pathName += "/External/AvalonTools/test_data/";
    std::ifstream ins((pathName + "EZ_test.2.sdf").c_str());
    std::string mb((std::istreambuf_iterator<char>(ins)),
                   std::istreambuf_iterator<char>());
    ROMol *m = MolBlockToMol(mb);
    TEST_ASSERT(m);
    TEST_ASSERT(m->getNumAtoms() == 17);

    std::string smi1 = AvalonTools::getCanonSmiles(mb, false);
    std::string smi2 = AvalonTools::getCanonSmiles(*m);
    std::cerr << "smi1: " << smi1 << std::endl;
    std::cerr << "smi2: " << smi2 << std::endl;
    TEST_ASSERT(smi1 == smi2);
    delete m;
  }

  {
    std::string pathName = getenv("RDBASE");
    pathName += "/External/AvalonTools/test_data/";
    std::ifstream ins((pathName + "heterocycle.mol").c_str());
    std::string mb((std::istreambuf_iterator<char>(ins)),
                   std::istreambuf_iterator<char>());
    RWMol *m = MolBlockToMol(mb, false);
    TEST_ASSERT(m);
    TEST_ASSERT(m->getNumAtoms() == 6);
    m->updatePropertyCache();
    MolOps::cleanUp(*m);
    MolOps::setAromaticity(*m);

    std::string smi1 = AvalonTools::getCanonSmiles(mb, false);
    std::string smi2 = AvalonTools::getCanonSmiles(*m);
    std::cerr << "smi1: " << smi1 << std::endl;
    std::cerr << "smi2: " << smi2 << std::endl;
    TEST_ASSERT(smi1 == smi2);
    TEST_ASSERT(smi1 == "CC1C=NNC=1");
    delete m;
  }

  {
    std::string pathName = getenv("RDBASE");
    pathName += "/External/AvalonTools/test_data/";
    std::ifstream ins((pathName + "heterocycle2.mol").c_str());
    std::string mb((std::istreambuf_iterator<char>(ins)),
                   std::istreambuf_iterator<char>());
    RWMol *m = MolBlockToMol(mb, false);
    TEST_ASSERT(m);
    TEST_ASSERT(m->getNumAtoms() == 11);
    m->updatePropertyCache();
    MolOps::cleanUp(*m);
    MolOps::setAromaticity(*m);

    std::string smi1 = AvalonTools::getCanonSmiles(mb, false);
    std::string smi2 = AvalonTools::getCanonSmiles(*m);
    std::cerr << "smi1: " << smi1 << std::endl;
    std::cerr << "smi2: " << smi2 << std::endl;
    TEST_ASSERT(smi1 == smi2);
    TEST_ASSERT(smi1 == "CN2C=CC1=CC(=O)NC=C12");
    delete m;
  }

  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testCountFps() {
  BOOST_LOG(rdInfoLog) << "testing substructure fingerprints " << std::endl;
  {
    SparseIntVect<boost::uint32_t> cv1(5000), cv2(5000);
    AvalonTools::getAvalonCountFP("c1ccccc1", true, cv1, 5000);
    AvalonTools::getAvalonCountFP("c1ccccc1.c1ccccc1", true, cv2, 5000);
    for (unsigned int i = 0; i < cv1.size(); ++i) {
      if (cv1[i] && (cv2[i] != 2 * cv1[i])) {
        std::cerr << "  mismatch: " << i << " " << cv1[i] << " " << cv2[i]
                  << std::endl;
      }
    }
    for (unsigned int i = 0; i < cv1.size(); ++i) {
      TEST_ASSERT(!cv1[i] || (cv2[i] == 2 * cv1[i]));
    }
  }
  {
    ROMol *m1 = static_cast<ROMol *>(SmilesToMol("c1ccccc1"));
    TEST_ASSERT(m1);
    ROMol *m2 = static_cast<ROMol *>(SmilesToMol("c1ccccc1.c1ccccc1"));
    TEST_ASSERT(m2);

    SparseIntVect<boost::uint32_t> cv1(5000), cv2(5000);
    AvalonTools::getAvalonCountFP(*m1, cv1, 5000);
    AvalonTools::getAvalonCountFP(*m2, cv2, 5000);
    for (unsigned int i = 0; i < cv1.size(); ++i) {
      if (cv1[i] && (cv2[i] != 2 * cv1[i])) {
        std::cerr << "  mismatch: " << i << " " << cv1[i] << " " << cv2[i]
                  << std::endl;
      }
    }
    for (unsigned int i = 0; i < cv1.size(); ++i) {
      TEST_ASSERT(!cv1[i] || (cv2[i] == 2 * cv1[i]));
    }
    delete m1;
    delete m2;
  }
  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testInitStruChk() {
  BOOST_LOG(rdInfoLog) << "testing init struchk " << std::endl;
  {
    std::string pathName = getenv("RDBASE");
    pathName += "/Data/struchk/";
    std::string struchk_init =
        "-tm\n"
        "-ta " +
        pathName + std::string("checkfgs.trn\n") +
        "-tm\n"
        "-or\n"
        "-ca " +
        pathName + std::string("checkfgs.chk\n") +
        "-cc\n"
        "-cl 3\n"
        "-cs\n"
        "-cn 999\n"
        "-l " +
#ifdef _WIN32
        std::getenv("TEMP") +
#endif
        std::string(std::tmpnam(nullptr)) + std::string("\n");
    int errs = AvalonTools::initCheckMol(struchk_init);
    TEST_ASSERT(!errs);
    RDKit::ROMOL_SPTR m = AvalonTools::checkMol(errs, "c1ccccc1", true);
    AvalonTools::closeCheckMolFiles();
    TEST_ASSERT(errs == 0);
  }
  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testGithub4075() {
  BOOST_LOG(rdInfoLog) << "testing Github #4075: AvalonTools.Generate2DCoords "
                          "results in an assert violation"
                       << std::endl;
  {
    auto mol = "Cl[C@H](C)CCC(F)Cl"_smiles;
    TEST_ASSERT(mol);
    AvalonTools::set2DCoords(*mol);
    TEST_ASSERT(mol->getNumConformers() == 1);
    std::unique_ptr<ROMol> newMol(MolBlockToMol(MolToMolBlock(*mol)));
    TEST_ASSERT(newMol);
    TEST_ASSERT(MolToSmiles(*newMol) == MolToSmiles(*mol));
  }
  {
    auto mol = "Cl[C@H](C)C([C@H](O)I)C[C@H](F)Cl"_smiles;
    TEST_ASSERT(mol);
    AvalonTools::set2DCoords(*mol);
    TEST_ASSERT(mol->getNumConformers() == 1);
    std::unique_ptr<ROMol> newMol(MolBlockToMol(MolToMolBlock(*mol)));
    TEST_ASSERT(newMol);
    TEST_ASSERT(MolToSmiles(*newMol) == MolToSmiles(*mol));
  }
  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testGithub4330() {
  BOOST_LOG(rdInfoLog) << "testing Github #4330: AvalonTools::set2DCoords "
                          "failing for molecules which have Hs"
                       << std::endl;
  {
    auto mol = "F[C@H](OOF)Br"_smiles;
    TEST_ASSERT(mol);
    AvalonTools::set2DCoords(*mol);
    TEST_ASSERT(mol->getNumConformers() == 1);
    MolOps::addHs(*mol);
    AvalonTools::set2DCoords(*mol);
    TEST_ASSERT(mol->getNumConformers() == 1);
  }
  {  // example with the explicit Hs already in the graph
    SmilesParserParams params;
    params.removeHs = false;
    std::unique_ptr<RWMol> mol(SmilesToMol("F[C@]([H])(OOF)Br", params));
    TEST_ASSERT(mol);
    TEST_ASSERT(mol->getNumAtoms() == 7);
    AvalonTools::set2DCoords(*mol);
    TEST_ASSERT(mol->getNumConformers() == 1);
  }
  {
    auto mol = "CC"_smiles;
    TEST_ASSERT(mol);
    AvalonTools::set2DCoords(*mol);
    TEST_ASSERT(mol->getNumConformers() == 1);
    MolOps::addHs(*mol);
    AvalonTools::set2DCoords(*mol);
    TEST_ASSERT(mol->getNumConformers() == 1);
  }
  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testNoAtomCTAB() {
  BOOST_LOG(rdInfoLog) << "testing CTAB with no atoms" << std::endl;
  std::string data =
      "NullMol\r\n  ChemDraw04291110502D\r\n\r\n  0  0  0  0  0  0  0  0  0  0999 V2000\r\nM  END";
  bool isSmiles = false;
  int flags = 0x01 | 0x02 | 0x20;
  auto res = AvalonTools::getCanonSmiles(data, isSmiles, flags);
  TEST_ASSERT(res.empty());
}

void testBigMoleculeNoNewlineInInitString() {
  BOOST_LOG(rdInfoLog) << "testing molecule with >150 atoms when "
                          "init string has no newline"
                       << std::endl;
  std::string pathName = getenv("RDBASE");
  pathName += "/Data/struchk/";
  std::stringstream struchk_init;
  struchk_init << "-ta " << pathName << "checkfgs.trn\n"
               << "-tm\n"
                  "-or\n"
                  "-ca "
               << pathName << "checkfgs.chk\n"
               << "-cc\n"
                  "-cl 3\n"
                  "-cs\n"
                  "-cn 999";
  int errs = AvalonTools::initCheckMol(struchk_init.str());
  TEST_ASSERT(!errs);
  std::string bigMol =
      "CC(C)CC(C(=O)NC(CCSC)C(=O)NC(CC(=O)N)C(=O)NC(C(C)O)C(=O)O)NC(=O)C(CC1=CNC2=CC=CC=C21)NC(=O)C(CCC(=O)N)NC(=O)C(C(C)C)NC(=O)C(CC3=CC=CC=C3)NC(=O)C(CC(=O)O)NC(=O)C(CCC(=O)N)NC(=O)C(C)NC(=O)C(CCCNC(=N)N)NC(=O)C(CCCNC(=N)N)NC(=O)C(CO)NC(=O)C(CC(=O)O)NC(=O)C(CC(C)C)NC(=O)C(CC4=CC=C(C=C4)O)NC(=O)C(CCCCN)NC(=O)C(CO)NC(=O)C(CC5=CC=C(C=C5)O)NC(=O)C(CC(=O)O)NC(=O)C(CO)NC(=O)C(C(C)O)NC(=O)C(CC6=CC=CC=C6)NC(=O)C(C(C)O)NC(=O)CNC(=O)C(CCC(=O)N)NC(=O)C(CO)NC(=O)C(CC7=CN=CN7)N";
  RDKit::ROMOL_SPTR m = AvalonTools::checkMol(errs, bigMol, true);
  AvalonTools::closeCheckMolFiles();
  TEST_ASSERT(errs == 0);
}

void testCrashOnCtabMisalignment() {
  BOOST_LOG(rdInfoLog) << "testing crash on CTAB bond table misalignment"
                       << std::endl;
  std::string pathName = getenv("RDBASE");
  pathName += "/Data/struchk/";
  std::stringstream struchk_init;
  struchk_init << "-ta " << pathName << "checkfgs.trn\n"
               << "-tm\n"
                  "-or\n"
                  "-ca "
               << pathName << "checkfgs.chk\n"
               << "-cc\n"
                  "-cl 3\n"
                  "-cs\n"
                  "-cn 999";
  int errs = AvalonTools::initCheckMol(struchk_init.str());
  TEST_ASSERT(!errs);
  std::string ctab = R"CTAB(
     RDKit          2D

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
 1  2  1  0
  2  3  1  0
M  END
)CTAB";
  auto res = AvalonTools::checkMolString(ctab, false);
  AvalonTools::closeCheckMolFiles();
  TEST_ASSERT(!res.second);
  TEST_ASSERT(res.first.find("  1  2  1  0  0  0  0") != std::string::npos);
}

void testCrashOnBondAtomIdxOutOfBounds() {
  BOOST_LOG(rdInfoLog)
      << "testing crash on CTAB bond table atom idx out of bounds" << std::endl;
  std::string pathName = getenv("RDBASE");
  pathName += "/Data/struchk/";
  std::stringstream struchk_init;
  struchk_init << "-ta " << pathName << "checkfgs.trn\n"
               << "-tm\n"
                  "-or\n"
                  "-ca "
               << pathName << "checkfgs.chk\n"
               << "-cc\n"
                  "-cl 3\n"
                  "-cs\n"
                  "-cn 999";
  int errs = AvalonTools::initCheckMol(struchk_init.str());
  TEST_ASSERT(!errs);
  std::string ctab = R"CTAB(
     RDKit          2D

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
 10 20  1  0
  2  3  1  0
M  END
)CTAB";
  auto res = AvalonTools::checkMolString(ctab, false);
  AvalonTools::closeCheckMolFiles();
  TEST_ASSERT(res.second);
}

//
// Tests documenting how aromaticity is handled when Avalon fingerprints are
// used for substructure screening.
//
// What the Avalon toolkit does (see getFp() in AvalonTools.cpp and
// CountFingerprintPatterns() in ssmatch.c):
//
//  - Molecules (isQuery=false) are fingerprinted twice and the bits are
//    OR'd together:
//      1. with the Avalon aromaticity model (PerceiveAromaticBonds()): only
//         rings of size 4n+2 in which every atom carries exactly one in-ring
//         double (or aromatic) bond become aromatic. Benzene and pyridine are
//         aromatic, furan, pyrrole, thiophene, imidazole, etc. are not.
//      2. with the Daylight-like model (PerceiveDYAromaticity()): five
//         membered heteroaromatics are aromatic as well.
//  - Queries (isQuery=true) are only fingerprinted once, using the Avalon
//    model. Hydrogen counts are only taken from explicit H atoms and the
//    similarity-only feature bits (0xF00000) are not set.
//  - The ROMol overloads in AvalonTools hand the molecule to the toolkit as a
//    Kekule mol block, so the toolkit does its own perception. If the input
//    already contains aromatic bonds (bond type 4 in a mol block) both
//    models leave those bonds aromatic.
//
// So the screen works as long as the query's (Avalon-model) features are
// present in the target under one of the two models. That breaks down for
// five membered heteroaromatics fused to a benzene ring: in the target the
// benzene ring is aromatic under the Avalon model, which makes the shared
// bond aromatic, while the five ring stays Kekule. A Kekule furan query
// therefore has path features which are not present in benzofuran under
// either model.
//
namespace {
// feature flags from ssmatch.h
constexpr unsigned int USE_RING_PATTERN = 0x000001;
constexpr unsigned int USE_ATOM_SYMBOL_PATH = 0x000004;
constexpr unsigned int USE_ATOM_CLASS_PATH = 0x000008;
constexpr unsigned int USE_HCOUNT_PATH = 0x000040;
constexpr unsigned int USE_HCOUNT_CLASS_PATH = 0x000080;
constexpr unsigned int USE_HCOUNT_PAIR = 0x000100;
constexpr unsigned int USE_BOND_PATH = 0x000200;
constexpr unsigned int USE_FEATURE_PAIRS = 0x004000;
constexpr unsigned int USE_NON_SSS_BITS = 0xF00000;

constexpr unsigned int aromFPSize = 512;

std::unique_ptr<RWMol> aromMol(const std::string &smi) {
  std::unique_ptr<RWMol> res(SmilesToMol(smi));
  TEST_ASSERT(res);
  return res;
}

// fingerprint using the ROMol API: the toolkit gets a Kekule mol block
ExplicitBitVect aromFP(const std::string &smi, bool isQuery,
                       unsigned int flags = AvalonTools::avalonSSSBits) {
  auto m = aromMol(smi);
  ExplicitBitVect res(aromFPSize);
  AvalonTools::getAvalonFP(*m, res, aromFPSize, isQuery, true, flags);
  return res;
}

// fingerprint using a mol block which keeps RDKit's aromatic bonds (type 4)
ExplicitBitVect aromBondFP(const std::string &smi, bool isQuery,
                           unsigned int flags = AvalonTools::avalonSSSBits) {
  auto m = aromMol(smi);
  const bool includeStereo = true;
  const int confId = -1;
  const bool kekulize = false;
  auto mb = MolToMolBlock(*m, includeStereo, confId, kekulize);
  ExplicitBitVect res(aromFPSize);
  AvalonTools::getAvalonFP(mb, false, res, aromFPSize, isQuery, true, flags);
  return res;
}

bool rdkitMatches(const std::string &query, const std::string &target) {
  auto q = aromMol(query);
  auto t = aromMol(target);
  MatchVectType mv;
  return SubstructMatch(*t, *q, mv);
}

// true if every bit set in the query fingerprint is set in the target
bool passesScreen(const ExplicitBitVect &queryFP,
                  const ExplicitBitVect &targetFP) {
  return AllProbeBitsMatch(queryFP, targetFP);
}
}  // namespace

void testAromaticityModels() {
  BOOST_LOG(rdInfoLog)
      << "testing the two aromaticity models used for molecule fingerprints"
      << std::endl;

  // Rings that are aromatic in the Avalon model: the Kekule input is
  // perceived as aromatic, so it does not matter whether the toolkit gets
  // Kekule or aromatic bonds.
  for (const auto smi : {"c1ccccc1", "Cc1ccccc1", "Cc1ccncc1"}) {
    TEST_ASSERT(aromFP(smi, false) == aromBondFP(smi, false));
    TEST_ASSERT(aromFP(smi, true) == aromBondFP(smi, true));
  }

  // Five membered heteroaromatics are only aromatic in the Daylight-like
  // model. From a Kekule input the molecule fingerprint contains the
  // Kekule features (Avalon model) *and* the aromatic features (Daylight
  // model). From an aromatic input both passes see aromatic bonds, so only the
  // aromatic features are there.
  for (const auto smi :
       {"Cc1ccoc1", "Cc1cc[nH]c1", "Cc1ncc[nH]1", "c1ccoc1"}) {
    auto kekFP = aromFP(smi, false);
    auto aromaticFP = aromBondFP(smi, false);
    TEST_ASSERT(kekFP != aromaticFP);
    TEST_ASSERT(passesScreen(aromaticFP, kekFP));
    TEST_ASSERT(kekFP.getNumOnBits() > aromaticFP.getNumOnBits());
  }
  // Thiophene is an exception: with aromatic bonds in the input the toolkit
  // assigns a different implicit H count to the S, so the features which
  // use H counts change as well and the aromatic-input fingerprint is no
  // longer a subset.
  {
    const std::string smi = "Cc1ccsc1";
    TEST_ASSERT(aromFP(smi, false).getNumOnBits() >
                aromBondFP(smi, false).getNumOnBits());
    TEST_ASSERT(!passesScreen(aromBondFP(smi, false), aromFP(smi, false)));
    TEST_ASSERT(!passesScreen(aromBondFP(smi, false, USE_HCOUNT_PAIR),
                              aromFP(smi, false, USE_HCOUNT_PAIR)));
    // without the H count features it's fine
    const auto noHFlags = AvalonTools::avalonSSSBits &
                          ~(USE_HCOUNT_PATH | USE_HCOUNT_CLASS_PATH |
                            USE_HCOUNT_PAIR);
    TEST_ASSERT(passesScreen(aromBondFP(smi, false, noHFlags),
                             aromFP(smi, false, noHFlags)));
  }

  // Queries only use the Avalon model, so a Kekule furan query contains
  // Kekule features, an aromatic furan query has aromatic features. The two
  // query fingerprints are quite different and the aromatic one has fewer
  // bits.
  {
    auto kekQ = aromFP("c1ccoc1", true);
    auto aromQ = aromBondFP("c1ccoc1", true);
    TEST_ASSERT(kekQ.getNumOnBits() == 32);
    TEST_ASSERT(aromQ.getNumOnBits() == 15);
    TEST_ASSERT(!passesScreen(kekQ, aromQ));
  }

  // the SMILES-string API gives the same result as the ROMol API
  for (const auto smi : {"c1ccoc1", "c1ccc2occc2c1", "Cc1cc[nH]c1"}) {
    for (bool isQuery : {true, false}) {
      ExplicitBitVect fromString(aromFPSize);
      AvalonTools::getAvalonFP(smi, true, fromString, aromFPSize, isQuery);
      TEST_ASSERT(fromString == aromFP(smi, isQuery));
    }
  }
  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testAromaticityAndScreening() {
  BOOST_LOG(rdInfoLog)
      << "testing the impact of aromaticity on substructure screening"
      << std::endl;

  // These are all fine: either the query ring is aromatic in the Avalon
  // model (six rings), or the target ring is not fused to an Avalon-aromatic
  // ring, so the target fingerprint has the Kekule features from the first
  // pass.
  const std::vector<std::pair<std::string, std::string>> goodPairs = {
      {"c1ccccc1", "Cc1ccccc1"},
      {"c1ccncc1", "c1ccc2ncccc2c1"},          // pyridine in quinoline
      {"c1ccccc1", "c1ccc2[nH]ccc2c1"},        // benzene in indole
      {"c1ccccc1", "c1ccc2occc2c1"},           // benzene in benzofuran
      {"c1ccoc1", "Cc1ccoc1"},                 // furan in 3-methylfuran
      {"c1ccoc1", "c1ccccc1-c1ccoc1"},         // furan in 3-phenylfuran
      {"c1ccoc1", "C1CCc2occc2C1"},            // furan in tetrahydrobenzofuran
      {"c1cc[nH]c1", "C1CCc2[nH]ccc2C1"},      // pyrrole in tetrahydroindole
      {"c1ccc2occc2c1", "Cc1ccc2occc2c1"},     // benzofuran in methyl-
      {"O=c1cccc[nH]1", "CN1C=CC=CC1=O"},      // 2-pyridone in N-methyl
  };
  for (const auto &[query, target] : goodPairs) {
    TEST_ASSERT(rdkitMatches(query, target));
    TEST_ASSERT(passesScreen(aromFP(query, true), aromFP(target, false)));
  }

  // Five membered heteroaromatics fused to a benzene ring: RDKit finds the
  // substructure match but the fingerprint screen rejects the molecule
  // (a false negative), no matter whether the query fingerprint is generated
  // in query mode or not and no matter how the query is written.
  const std::vector<std::pair<std::string, std::string>> badPairs = {
      {"c1ccoc1", "c1ccc2occc2c1"},                // furan in benzofuran
      {"C1=COC=C1", "c1ccc2occc2c1"},              // ... written Kekule
      {"c1cc[nH]c1", "c1ccc2[nH]ccc2c1"},          // pyrrole in indole
      {"c1ccsc1", "c1ccc2sccc2c1"},                // thiophene in benzothioph.
      {"c1ncc[nH]1", "c1ccc2[nH]cnc2c1"},          // imidazole in benzimidazole
      {"c1cc[nH]c1", "c1ccc2c(c1)[nH]c1ccccc12"},  // pyrrole in carbazole
      {"c1ccoc1", "c1ccc2c(c1)oc1ccccc12"},        // furan in dibenzofuran
  };
  for (const auto &[query, target] : badPairs) {
    TEST_ASSERT(rdkitMatches(query, target));
    auto targetFP = aromFP(target, false);
    TEST_ASSERT(!passesScreen(aromFP(query, true), targetFP));
    TEST_ASSERT(!passesScreen(aromFP(query, false), targetFP));
  }

  // The problem is caused by the path features, which include the bond
  // types along the path. Features which don't look at bond types are fine.
  {
    const std::string query = "c1ccoc1";
    const std::string target = "c1ccc2occc2c1";
    for (auto flag :
         {USE_ATOM_SYMBOL_PATH, USE_ATOM_CLASS_PATH, USE_BOND_PATH}) {
      TEST_ASSERT(!passesScreen(aromFP(query, true, flag),
                                aromFP(target, false, flag)));
    }
    for (unsigned int flag = 1; flag <= USE_FEATURE_PAIRS; flag <<= 1) {
      if (flag == USE_ATOM_SYMBOL_PATH || flag == USE_ATOM_CLASS_PATH ||
          flag == USE_BOND_PATH) {
        continue;
      }
      TEST_ASSERT(passesScreen(aromFP(query, true, flag),
                               aromFP(target, false, flag)));
    }
    // the screen does work using only the ring features
    TEST_ASSERT(passesScreen(aromFP(query, true, USE_RING_PATTERN),
                             aromFP(target, false, USE_RING_PATTERN)));
  }

  // A workaround: generate the query fingerprint from a mol block which
  // keeps the aromatic bonds. The query then only has aromatic features,
  // which are present in the target from the Daylight-model pass. The price
  // is a less selective screen: the query sets fewer bits.
  // (RDKit perceives "C1=COC=C1" as aromatic, so it is also fine here)
  for (const auto &[query, target] : badPairs) {
    TEST_ASSERT(passesScreen(aromBondFP(query, true), aromFP(target, false)));
    TEST_ASSERT(aromBondFP(query, true).getNumOnBits() <
                aromFP(query, true).getNumOnBits());
  }
  for (const auto &[query, target] : goodPairs) {
    TEST_ASSERT(passesScreen(aromBondFP(query, true), aromFP(target, false)));
  }

  // But the query and the target need to be generated from the same kind of
  // input: if the target fingerprint is generated from aromatic bonds, it
  // does not have the Kekule features of five membered heteroaromatics, so a
  // Kekule query no longer matches even simple cases.
  TEST_ASSERT(passesScreen(aromFP("c1ccoc1", true), aromFP("Cc1ccoc1", false)));
  TEST_ASSERT(
      !passesScreen(aromFP("c1ccoc1", true), aromBondFP("Cc1ccoc1", false)));
  TEST_ASSERT(
      passesScreen(aromBondFP("c1ccoc1", true), aromBondFP("Cc1ccoc1", false)));
  // with benzene there's no difference
  TEST_ASSERT(
      passesScreen(aromFP("c1ccccc1", true), aromBondFP("Cc1ccccc1", false)));

  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

void testQueryFingerprintOptions() {
  BOOST_LOG(rdInfoLog) << "testing the impact of isQuery and bitFlags on "
                          "substructure screening"
                       << std::endl;

  // isQuery=false for a query: the hydrogen counts are computed from
  // the valences, so substituting an H in the target gives a false negative.
  // In query mode hydrogen counts only come from explicit H atoms.
  const std::vector<std::pair<std::string, std::string>> hPairs = {
      {"O=c1cccc[nH]1", "CN1C=CC=CC1=O"},  // 2-pyridone in N-methyl-pyridone
      {"c1cn[nH]c1", "Cc1cn[nH]c1"},       // pyrazole in 4-methylpyrazole
      {"c1ncc[nH]1", "Cc1ncc[nH]1"},       // imidazole in 4-methylimidazole
  };
  for (const auto &[query, target] : hPairs) {
    TEST_ASSERT(rdkitMatches(query, target));
    auto targetFP = aromFP(target, false);
    TEST_ASSERT(passesScreen(aromFP(query, true), targetFP));
    TEST_ASSERT(!passesScreen(aromFP(query, false), targetFP));
    // the hydrogen pair feature is one of those that causes the problem
    TEST_ASSERT(!passesScreen(aromFP(query, false, USE_HCOUNT_PAIR),
                              aromFP(target, false, USE_HCOUNT_PAIR)));
    TEST_ASSERT(passesScreen(aromFP(query, true, USE_HCOUNT_PAIR),
                             aromFP(target, false, USE_HCOUNT_PAIR)));
  }

  // For a molecule, the query fingerprint is a subset of the molecule
  // fingerprint and has fewer bits.
  for (const auto smi : {"c1ccccc1", "c1ccoc1", "c1ccc2occc2c1",
                         "O=c1cccc[nH]1", "CC(=O)Oc1ccccc1C(=O)O"}) {
    auto qFP = aromFP(smi, true);
    auto mFP = aromFP(smi, false);
    TEST_ASSERT(passesScreen(qFP, mFP));
    TEST_ASSERT(qFP.getNumOnBits() < mFP.getNumOnBits());
  }

  // The similarity-only bits (avalonSimilarityBits sets these in addition to
  // the SSS bits) are never set in query mode, so they don't break screening
  // if they are used for the query. They are set for molecules.
  for (const auto &[query, target] :
       std::vector<std::pair<std::string, std::string>>{
           {"c1ccccc1", "c1ccc(cc1)-c1ccccc1"},
           {"c1ccoc1", "Cc1ccoc1"},
           {"C1CCCCC1", "C1CCCCC1C1CCCCC1"}}) {
    TEST_ASSERT(aromFP(query, true, USE_NON_SSS_BITS).getNumOnBits() == 0);
    TEST_ASSERT(aromFP(query, false, USE_NON_SSS_BITS).getNumOnBits() > 0);
    TEST_ASSERT(aromFP(target, false, USE_NON_SSS_BITS).getNumOnBits() > 0);
    TEST_ASSERT(aromFP(query, true, AvalonTools::avalonSimilarityBits) ==
                aromFP(query, true, AvalonTools::avalonSSSBits));
    TEST_ASSERT(
        passesScreen(aromFP(query, true, AvalonTools::avalonSimilarityBits),
                     aromFP(target, false, AvalonTools::avalonSimilarityBits)));
  }

  BOOST_LOG(rdInfoLog) << "done" << std::endl;
}

int main() {
  RDLog::InitLogs();
#if 1
  test1();
  test2();
  test3();
  testGitHub1062();
  testRDK151();
  testSmilesFailures();
  testSubstructFps();
  testStruChk();
  testBadMolfile();
  testSmilesSegFault();
  testGithub336();
  testCountFps();
  testInitStruChk();
#endif
  testGithub4075();
  testGithub4330();
  testNoAtomCTAB();
  testBigMoleculeNoNewlineInInitString();
  testCrashOnCtabMisalignment();
  testCrashOnBondAtomIdxOutOfBounds();
  testAromaticityModels();
  testAromaticityAndScreening();
  testQueryFingerprintOptions();

  return 0;
}
