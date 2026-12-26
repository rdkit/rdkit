//
//  Copyright (C) 2006-2020 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>
#include <RDGeneral/utils.h>
#include <GraphMol/RDKitBase.h>
#include <string>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/ChemTransforms/ChemTransforms.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <RDGeneral/Exceptions.h>

using namespace RDKit;

TEST_CASE("testDeleteSubstruct", "[ChemTransforms]") {
  ROMol *mol1 = nullptr, *mol2 = nullptr, *matcher1 = nullptr,
        *matcher2 = nullptr, *matcher3 = nullptr;
  std::string smi, sma;

  // a lot of the seemingly repetitive stuff is here for Issue96
  smi = "CCC(=O).C=O";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  CHECK(mol1->getNumAtoms() == 6);
  sma = "C=O";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = deleteSubstructs(*mol1, *matcher1, 0);
  delete mol1;
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 2);
  mol1 = deleteSubstructs(*mol2, *matcher1, 0);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 2);
  delete matcher1;
  delete mol1;
  delete mol2;

  sma = "[Cl;H1&X1,-]";
  matcher1 = SmartsToMol(sma);
  sma = "[Na+]";
  matcher2 = SmartsToMol(sma);
  sma = "[O;H2,H1&-,X0&-2]";
  matcher3 = SmartsToMol(sma);
  mol1 = SmilesToMol("CCO.Cl");
  REQUIRE(mol1);
  CHECK(mol1->getNumAtoms() == 4);
  mol2 = deleteSubstructs(*mol1, *matcher1, true);
  delete mol1;
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 3);
  mol1 = deleteSubstructs(*mol2, *matcher2, true);
  delete mol1;
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 3);
  mol1 = deleteSubstructs(*mol2, *matcher3, true);
  delete mol1;
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 3);
  delete mol2;
  delete matcher3;

  mol1 = SmilesToMol("CC(=O)[O-].[Na+]");
  REQUIRE(mol1);
  CHECK(mol1->getNumAtoms() == 5);

  delete matcher1;
  matcher1 = SmartsToMol("[Cl;H1&X1,-]");
  delete matcher2;
  matcher2 = SmartsToMol("[Na+]");

  mol2 = deleteSubstructs(*mol1, *matcher1, true);
  delete mol1;
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 5);
  mol1 = deleteSubstructs(*mol2, *matcher2, true);
  delete mol2;
  REQUIRE(mol1);
  CHECK(mol1->getNumAtoms() == 4);
  mol2 = deleteSubstructs(*mol1, *matcher1, true);
  REQUIRE(mol1);
  CHECK(mol1->getNumAtoms() == 4);
  delete mol2;
  delete mol1;
  delete matcher1;
  delete matcher2;

  // test chirality
  smi = "CCO[C@H](N)(P)";
  mol1 = SmilesToMol(smi);
  matcher1 = SmartsToMol("O[C@H](N)(P)");
  mol2 = deleteSubstructs(*mol1, *matcher1, false, true);
  std::string smi1 = MolToSmiles(*mol2, true);
  std::cerr << "1 smi: " << smi1 << std::endl;
  CHECK(smi1 == "CC");
  delete mol2;

  // still matches with non-chiral
  mol2 = deleteSubstructs(*mol1, *matcher1, false, false);
  smi1 = MolToSmiles(*mol2, true);
  std::cerr << "1 smi: " << smi1 << std::endl;
  CHECK(smi1 == "CC");
  delete mol2;
  delete matcher1;

  matcher1 = SmartsToMol("O[C@@H](N)(P)");
  mol2 = deleteSubstructs(*mol1, *matcher1, false, true);
  smi1 = MolToSmiles(*mol2, true);
  std::cerr << "2 smi: " << smi1 << std::endl;
  CHECK(smi1 == "CCO[C@H](N)P");
  delete mol2;

  // still matches with non-chiral
  mol2 = deleteSubstructs(*mol1, *matcher1, false, false);
  smi1 = MolToSmiles(*mol2, true);
  std::cerr << "2 smi: " << smi1 << std::endl;
  CHECK(smi1 == "CC");
  delete mol2;
  delete mol1;
  delete matcher1;
}

TEST_CASE("testReplaceSubstructs", "[ChemTransforms]") {
  ROMol *mol1 = nullptr, *matcher1 = nullptr, *frag = nullptr;
  std::string smi, sma;
  std::vector<ROMOL_SPTR> vect;

  smi = "CCCC";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);

  sma = "C(=O)O";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);

  smi = "N";
  frag = SmilesToMol(smi);
  REQUIRE(frag);

  vect = replaceSubstructs(*mol1, *matcher1, *frag);
  REQUIRE(vect.size() == 1);
  CHECK(mol1->getNumAtoms() == 4);
  CHECK(vect[0]->getNumAtoms() == 4);

  delete mol1;
  smi = "CCCC(=O)O";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  vect = replaceSubstructs(*mol1, *matcher1, *frag);
  REQUIRE(vect.size() == 1);
  CHECK(mol1->getNumAtoms() == 6);
  CHECK(vect[0]->getNumAtoms() == 4);

  vect = replaceSubstructs(*mol1, *matcher1, *frag, true);
  REQUIRE(vect.size() == 1);
  CHECK(mol1->getNumAtoms() == 6);
  CHECK(vect[0]->getNumAtoms() == 4);

  delete mol1;
  smi = "OC(=O)CCCC(=O)O";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  vect = replaceSubstructs(*mol1, *matcher1, *frag);
  REQUIRE(vect.size() == 2);
  CHECK(mol1->getNumAtoms() == 9);
  CHECK(vect[0]->getNumAtoms() == 7);
  CHECK(vect[1]->getNumAtoms() == 7);

  // use replaceAll when a single replacement is available:
  vect = replaceSubstructs(*mol1, *matcher1, *frag, true);
  REQUIRE(vect.size() == 1);
  CHECK(mol1->getNumAtoms() == 9);
  CHECK(vect[0]->getNumAtoms() == 5);

  delete matcher1;
  sma = "C=O";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);

  delete mol1;
  smi = "CC(=O)C";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  vect = replaceSubstructs(*mol1, *matcher1, *frag);
  REQUIRE(vect.size() == 1);
  CHECK(mol1->getNumAtoms() == 4);
  CHECK(vect[0]->getNumAtoms() == 3);

  delete mol1;
  smi = "C1C(=O)C1";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  vect = replaceSubstructs(*mol1, *matcher1, *frag);
  REQUIRE(vect.size() == 1);
  CHECK(mol1->getNumAtoms() == 4);
  CHECK(vect[0]->getNumAtoms() == 3);
  CHECK(vect[0]->getNumBonds() == 3);

  // test chirality
  delete mol1;
  delete matcher1;
  sma = "P([C@H](N)O)";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);

  // test stereo matching
  smi = "CCP([C@H](N)O)CC";
  mol1 = SmilesToMol(smi);
  vect = replaceSubstructs(*mol1, *matcher1, *frag, false, 0, true);
  REQUIRE(vect.size() == 1);
  std::string smi1 = MolToSmiles(*vect[0], true);
  CHECK(smi1 == "CCNCC");

  // should also match when matching non-chiral
  vect = replaceSubstructs(*mol1, *matcher1, *frag, false, 0, false);
  REQUIRE(vect.size() == 1);
  smi1 = MolToSmiles(*vect[0], true);
  CHECK(smi1 == "CCNCC");
  delete mol1;

  smi = "CCP([C@@H](N)O)CC";
  mol1 = SmilesToMol(smi);
  vect = replaceSubstructs(*mol1, *matcher1, *frag, false, 0, true);
  REQUIRE(vect.size() == 1);
  smi1 = MolToSmiles(*vect[0], true);
  std::cerr << "replaceSub smi1:" << smi1 << std::endl;
  ;
  // no change
  CHECK(smi1 == "CCP(CC)[C@@H](N)O");

  // should also match when matching non-chiral
  vect = replaceSubstructs(*mol1, *matcher1, *frag, false, 0, false);
  REQUIRE(vect.size() == 1);
  smi1 = MolToSmiles(*vect[0], true);
  std::cerr << "replaceSub smi1:" << smi1 << std::endl;
  delete mol1;
  delete frag;
  delete matcher1;

  // no change
  CHECK(smi1 == "CCNCC");
}

TEST_CASE("testReplaceSubstructs2", "[ChemTransforms]") {
  {
    std::string smi = "CCC(=O)O";
    ROMol *mol1 = SmilesToMol(smi);
    REQUIRE(mol1);

    std::string sma = "[$(O-C(=O))]";
    ROMol *matcher1 = SmartsToMol(sma);
    REQUIRE(matcher1);

    std::string repl = "NC";
    ROMol *frag = SmilesToMol(repl);
    REQUIRE(frag);

    std::vector<ROMOL_SPTR> vect = replaceSubstructs(*mol1, *matcher1, *frag);
    REQUIRE(vect.size() == 1);
    CHECK(mol1->getNumAtoms() == 5);

    CHECK(vect[0]->getNumAtoms() == 6);
    std::string csmi1 = MolToSmiles(*vect[0], true);

    repl = "CN";
    delete frag;
    frag = SmilesToMol(repl);
    REQUIRE(frag);
    vect = replaceSubstructs(*mol1, *matcher1, *frag, true, 1);
    REQUIRE(vect.size() == 1);
    CHECK(mol1->getNumAtoms() == 5);
    CHECK(vect[0]->getNumAtoms() == 6);
    std::string csmi2 = MolToSmiles(*vect[0], true);
    CHECK(csmi2 == csmi1);
    delete mol1;
    delete frag;
    delete matcher1;
  }
}

TEST_CASE("testReplaceSidechains", "[ChemTransforms]") {
  ROMol *mol1 = nullptr, *mol2 = nullptr, *matcher1 = nullptr;
  std::string smi, sma;

  smi = "ClC1CC(F)C1";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);

  sma = "C1CCC1";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);

  mol2 = replaceSidechains(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 6);
  delete mol2;
  delete mol1;

  smi = "ClC1C(F)C1";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceSidechains(*mol1, *matcher1);
  CHECK(!mol2);
  delete mol1;
  delete mol2;

  delete matcher1;
  sma = "C=O";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);

  smi = "CC=O";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceSidechains(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 3);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*]C=O");
  delete mol1;
  delete mol2;

  smi = "CC(C)=O";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceSidechains(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 4);
  smi = MolToSmiles(*mol2, true);
  // there's no way to guarantee the order here:
  CHECK((smi == "[1*]C([2*])=O" || smi == "[2*]C([1*])=O"));

  delete mol1;
  delete mol2;
  delete matcher1;

  sma = "P([C@H](N)O)";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  smi = "CCP([C@H](N)O)CC";
  mol1 = SmilesToMol(smi);
  mol2 = replaceSidechains(*mol1, *matcher1, true);
  REQUIRE(mol2);
  smi = MolToSmiles(*mol2, true);
  std::cerr << "sidechains chiral=true smi1;;; " << smi << std::endl;
  delete mol2;

  mol2 = replaceSidechains(*mol1, *matcher1, true);
  REQUIRE(mol2);
  smi = MolToSmiles(*mol2, true);
  std::cerr << "sidechains chiral=false smi1;;; " << smi << std::endl;

  delete mol1;
  delete mol2;
  delete matcher1;
}

TEST_CASE("testReplaceCore", "[ChemTransforms]") {
  ROMol *mol1 = nullptr, *mol2 = nullptr, *matcher1 = nullptr;
  std::string smi, sma;

  smi = "ClC1CC(F)C1";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "C1CC1";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  CHECK(!mol2);
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "ClC1CC(F)C1";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "C1CCC1";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 4);
  smi = MolToSmiles(*mol2, true);
  // there's no way to guarantee the order here:
  CHECK((smi == "[1*]Cl.[2*]F" || smi == "[2*]Cl.[1*]F"));
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "CCC=O";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "C=O";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 3);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*]CC");
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "C1C(=O)CC1";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "C=O";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 5);
  smi = MolToSmiles(*mol2, true);
  // there's no way to guarantee the order here:
  CHECK((smi == "[1*]CCC[2*]" || smi == "[1*]CCC[2*]"));
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "CNC";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "N";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 4);
  smi = MolToSmiles(*mol2, true);
  // there's no way to guarantee the order here:
  CHECK((smi == "[1*]C.[2*]C" || smi == "[2*]C.[1*]C"));
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "OC1CCC1";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "[CH2][CH2][CH2]";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  smi = MolToSmiles(*mol2, true);
  CHECK(mol2->getNumAtoms() == 4);
  smi = MolToSmiles(*mol2, true);
  // there's no way to guarantee the order here:
  CHECK((smi == "[2*]C([1*])O" || smi == "[1*]C([2*])O"));
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "C/C=C/CN/C=C/O";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "N";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 9);
  smi = MolToSmiles(*mol2, true);
  // there's no way to guarantee the order here:
  CHECK((smi == "[1*]C/C=C/C.[2*]/C=C/O" || smi == "[1*]/C=C/O.[2*]C/C=C/C"));
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "C[C@](F)(Cl)N";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "N";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 5);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@@](C)(F)Cl");
  delete mol1;
  delete mol2;

  smi = "C[C@](F)(N)Cl";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 5);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@](C)(F)Cl");
  delete mol1;
  delete mol2;

  smi = "N[C@](C)(F)Cl";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 5);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@](C)(F)Cl");
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "C[C@@](F)(Cl)N";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "N";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 5);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@](C)(F)Cl");
  delete mol1;
  delete mol2;

  smi = "C[C@@](F)(N)Cl";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 5);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@@](C)(F)Cl");
  smi = "C[C@@](N)(Cl)F";
  delete mol1;
  delete mol2;

  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 5);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@@](C)(F)Cl");
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "C[C@H](F)N";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "N";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 4);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@H](C)F");
  delete mol1;
  delete mol2;

  smi = "C[C@H](N)F";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 4);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@@H](C)F");
  delete mol1;
  delete mol2;

  smi = "N[C@H](C)F";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 4);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@H](C)F");
  delete mol1;
  delete mol2;

  smi = "F[C@H](C)N";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 4);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@@H](C)F");
  delete mol1;
  delete mol2;

  smi = "N[C@H]1CCCO1";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 6);
  smi = MolToSmiles(*mol2, true);
  CHECK(smi == "[1*][C@H]1CCCO1");
  delete mol1;
  delete mol2;
  delete matcher1;

  smi = "ClC1CC(F)C1";
  mol1 = SmilesToMol(smi);
  REQUIRE(mol1);
  sma = "*C1CC(*)C1";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);
  mol2 = replaceCore(*mol1, *matcher1, false);
  REQUIRE(mol2);
  smi = MolToSmiles(*mol2, true);
  CHECK(mol2->getNumAtoms() == 4);
  smi = MolToSmiles(*mol2, true);
  // there's no way to guarantee the order here:
  CHECK((smi == "[1*]F.[2*]Cl" || smi == "[1*]Cl.[2*]F"));

  delete mol1;
  delete mol2;
  delete matcher1;
}

struct CoreTest {
  const char *smiles;
  const char *smarts;
  bool replaceDummies;
  bool labelByIndex;
  bool requireDummyMatch;
  bool useChirality;
  const char *expected;
};

TEST_CASE("testReplaceCore2", "[ChemTransforms]") {
  const CoreTest tests[] = {
      {"C1O[C@@]1(OC)NC", "C1O[C@]1(*)*", false, false, false, false,
       "[1*]OC.[2*]NC"},
      {"C1O[C@@]1(OC)NC", "C1O[C@]1(*)*", false, false, false, true,
       "[1*]NC.[2*]OC"},
      {"C1O[C@@]1(OC)NC", "C1O[C@]1(*)*", false, true, false, false,
       "[3*]OC.[4*]NC"},
      {"C1O[C@@]1(OC)NC", "C1O[C@]1(*)*", false, true, false, true,
       "[3*]NC.[4*]OC"},
      {"C1O[C@@]1(OC)NC", "C1O[C@]1(*)*", true, false, false, false,
       "[1*]C.[2*]C"},
      {"C1O[C@@]1(OC)NC", "C1O[C@]1(*)*", true, false, false, true,
       "[1*]C.[2*]C"},
      {"C1O[C@@]1(OC)NC", "C1O[C@]1(*)*", true, true, false, false,
       "[3*]C.[4*]C"},
      {"C1O[C@@]1(OC)NC", "C1O[C@]1(*)*", true, true, false, true,
       "[3*]C.[4*]C"},

      {"C1O[C@]1(OC)NC", "C1O[C@]1(*)*", false, false, false, false,
       "[1*]OC.[2*]NC"},
      {"C1O[C@]1(OC)NC", "C1O[C@]1(*)*", false, false, false, true,
       "[1*]OC.[2*]NC"},
      {"C1O[C@]1(OC)NC", "C1O[C@]1(*)*", false, true, false, false,
       "[3*]OC.[4*]NC"},
      {"C1O[C@]1(OC)NC", "C1O[C@]1(*)*", false, true, false, true,
       "[3*]OC.[4*]NC"},

      {"C1O[C@]1(OC)NC", "C1O[C@]1(*)*", true, false, false, false,
       "[1*]C.[2*]C"},
      {"C1O[C@]1(OC)NC", "C1O[C@]1(*)*", true, false, false, true,
       "[1*]C.[2*]C"},
      {"C1O[C@]1(OC)NC", "C1O[C@]1(*)*", true, true, false, false,
       "[3*]C.[4*]C"},
      {"C1O[C@]1(OC)NC", "C1O[C@]1(*)*", true, true, false, true,
       "[3*]C.[4*]C"},

      {"C1O[C@@]1(OC)NCC", "C1O[C@]1(*)*", true, false, false, false,
       "[1*]C.[2*]CC"},
      {"C1O[C@@]1(OC)NCC", "C1O[C@]1(*)*", true, false, false, true,
       "[1*]CC.[2*]C"},

      {"C1O[C@@]1(OC)NCC", "C1O[C@]1(*)*", true, true, false, false,
       "[3*]C.[4*]CC"},
      {"C1O[C@@]1(OC)NCC", "C1O[C@]1(*)*", true, true, false, true,
       "[3*]CC.[4*]C"},

      {"C1O[C@]1(OC)NCC", "C1O[C@]1(*)*", true, false, false, false,
       "[1*]C.[2*]CC"},
      {"C1O[C@]1(OC)NCC", "C1O[C@]1(*)*", true, false, false, true,
       "[1*]C.[2*]CC"},
      {"C1O[C@]1(OC)NCC", "C1O[C@]1(*)*", true, true, false, false,
       "[3*]C.[4*]CC"},
      {"C1O[C@]1(OC)NCC", "C1O[C@]1(*)*", true, true, false, true,
       "[3*]C.[4*]CC"},

      {"CNOC", "CONC", false, true, false, false, ""},
      {"PCNOCS", "CONC", false, true, false, false, "*S.[3*]P"},
      {"PCNOCS", "CONC", false, false, false, false, "[1*]S.[2*]P"},

      {"PCONCS", "CONC", false, true, false, false, "*P.[3*]S"},
      {"PCONCS", "CONC", false, false, false, false, "[1*]P.[2*]S"}

  };
  size_t num_tests = sizeof(tests) / sizeof(CoreTest);
  for (size_t i = 0; i < num_tests; ++i) {
    ROMOL_SPTR mol(SmilesToMol(tests[i].smiles));
    ROMOL_SPTR smarts(SmartsToMol(tests[i].smarts));
    REQUIRE(mol);
    REQUIRE(smarts);
    ROMOL_SPTR res(replaceCore(*mol.get(), *smarts.get(),
                               tests[i].replaceDummies, tests[i].labelByIndex,
                               tests[i].requireDummyMatch,
                               tests[i].useChirality));
    if (tests[i].expected) {
      REQUIRE(res.get());
      std::string smi = MolToSmiles(*res.get(), true);
      if (smi != tests[i].expected) {
        std::cerr << i << " " << tests[i].smiles << " " << tests[i].smarts
                  << " " << (int)tests[i].replaceDummies << " "
                  << (int)tests[i].labelByIndex << " "
                  << (int)tests[i].requireDummyMatch << " "
                  << (int)tests[i].useChirality
                  << " expected:" << tests[i].expected << " got => " << smi
                  << std::endl;
      }
      CHECK(smi == tests[i].expected);
    } else {
      CHECK(!res.get());
    }

    MatchVectType matchV;

    // do the substructure matching and get the atoms that match the query
    const bool recursionPossible = true;
    bool matchFound = SubstructMatch(*mol.get(), *smarts.get(), matchV,
                                     recursionPossible, tests[i].useChirality);
    REQUIRE(matchFound);
    res = ROMOL_SPTR(replaceCore(*mol.get(), *smarts.get(), matchV,
                                 tests[i].replaceDummies, tests[i].labelByIndex,
                                 tests[i].requireDummyMatch));

    if (tests[i].expected) {
      REQUIRE(res.get());
      std::string smi = MolToSmiles(*res.get(), true);
      if (smi != tests[i].expected) {
        std::cerr << i << " " << tests[i].smiles << " " << tests[i].smarts
                  << " " << (int)tests[i].replaceDummies << " "
                  << (int)tests[i].labelByIndex << " "
                  << (int)tests[i].requireDummyMatch << " "
                  << (int)tests[i].useChirality
                  << " expected:" << tests[i].expected << " got => " << smi
                  << std::endl;
      }
      CHECK(smi == tests[i].expected);
    } else {
      CHECK(!res.get());
    }
  }
}

TEST_CASE("testReplaceCoreLabels", "[ChemTransforms]") {
  {
    std::string sma = "n1cocc1";
    ROMol *matcher = SmartsToMol(sma);
    REQUIRE(matcher);

    std::string smi = "n1c(CC)oc(C)c1";
    ROMol *mol1 = SmilesToMol(smi);
    REQUIRE(mol1);

    ROMol *mol2 = replaceCore(*mol1, *matcher, true, true);
    REQUIRE(mol2);
    CHECK(mol2->getNumAtoms() == 5);
    smi = MolToSmiles(*mol2, true);
    CHECK(smi == "[1*]CC.[3*]C");

    delete mol1;
    delete mol2;
    delete matcher;
  }

  {
    std::string sma = "n1cocc1";
    ROMol *matcher = SmartsToMol(sma);
    REQUIRE(matcher);

    std::string smi = "n1c(C)oc(CC)c1";
    ROMol *mol1 = SmilesToMol(smi);
    REQUIRE(mol1);

    ROMol *mol2 = replaceCore(*mol1, *matcher, true, true);
    REQUIRE(mol2);
    smi = MolToSmiles(*mol2, true);
    CHECK(smi == "[1*]C.[3*]CC");

    delete mol1;
    delete mol2;
    delete matcher;
  }

  {
    std::string sma = "n1cocc1";
    ROMol *matcher = SmartsToMol(sma);
    REQUIRE(matcher);

    std::string smi = "CCC1=C(OC)N=C(C)O1";
    ROMol *mol1 = SmilesToMol(smi);
    REQUIRE(mol1);

    ROMol *mol2 = replaceCore(*mol1, *matcher, true, true);
    REQUIRE(mol2);
    smi = MolToSmiles(*mol2, true);
    CHECK(smi == "[1*]C.[3*]CC.[4*]OC");

    delete mol1;
    delete mol2;
    delete matcher;
  }

  {
    std::string sma = "n1cocc1";
    ROMol *matcher = SmartsToMol(sma);
    REQUIRE(matcher);

    std::string smi = "C1=C(OC)N=CO1";
    ROMol *mol1 = SmilesToMol(smi);
    REQUIRE(mol1);

    ROMol *mol2 = replaceCore(*mol1, *matcher, true, true);
    REQUIRE(mol2);
    smi = MolToSmiles(*mol2, true);
    CHECK(smi == "[4*]OC");

    delete mol1;
    delete mol2;
    delete matcher;
  }
}

TEST_CASE("testReplaceCoreCrash", "[ChemTransforms]") {
  ROMol *mol1 = nullptr, *mol2 = nullptr, *matcher1 = nullptr;
  std::string smi, sma;

  std::string pathName = getenv("RDBASE");
  pathName += "/Code/GraphMol/ChemTransforms/testData/oldcrash.mol";
  mol1 = MolFileToMol(pathName);
  REQUIRE(mol1);

  sma = "N";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);

  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 6);
  smi = MolToSmiles(*mol2, true);
  delete mol1;
  delete mol2;
  delete matcher1;

  // there's no way to guarantee the order here:
  CHECK((smi == "[1*]CC.[2*]CC" || smi == "[2*]CC.[1*]CC"));
}

TEST_CASE("testReplaceCorePositions", "[ChemTransforms]") {
  ROMol *mol1 = nullptr, *mol2 = nullptr, *matcher1 = nullptr;
  std::string smi, sma;

  std::string pathName = getenv("RDBASE");
  pathName += "/Code/GraphMol/ChemTransforms/testData/core_location.mol";
  mol1 = MolFileToMol(pathName);
  REQUIRE(mol1);
  CHECK(mol1->getNumAtoms() == 8);

  sma = "c1ccccc1";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);

  mol2 = replaceCore(*mol1, *matcher1);
  REQUIRE(mol2);
  CHECK(mol2->getNumAtoms() == 4);

  RDGeom::Point3D op, np;
  op = mol1->getConformer().getAtomPos(6);
  np = mol2->getConformer().getAtomPos(0);
  CHECK(op.x == Catch::Approx(np.x).margin(1e-4));
  CHECK(op.y == Catch::Approx(np.y).margin(1e-4));
  CHECK(op.z == Catch::Approx(np.z).margin(1e-4));
  op = mol1->getConformer().getAtomPos(7);
  np = mol2->getConformer().getAtomPos(1);
  CHECK(op.x == Catch::Approx(np.x).margin(1e-4));
  CHECK(op.y == Catch::Approx(np.y).margin(1e-4));
  CHECK(op.z == Catch::Approx(np.z).margin(1e-4));
  op = mol1->getConformer().getAtomPos(0);
  np = mol2->getConformer().getAtomPos(2);
  CHECK(op.x == Catch::Approx(np.x).margin(1e-4));
  CHECK(op.y == Catch::Approx(np.y).margin(1e-4));
  CHECK(op.z == Catch::Approx(np.z).margin(1e-4));
  op = mol1->getConformer().getAtomPos(4);
  np = mol2->getConformer().getAtomPos(3);
  CHECK(op.x == Catch::Approx(np.x).margin(1e-4));
  CHECK(op.y == Catch::Approx(np.y).margin(1e-4));
  CHECK(op.z == Catch::Approx(np.z).margin(1e-4));
  delete mol1;
  delete mol2;
  delete matcher1;
}

TEST_CASE("testReplaceCoreMatchVectMultipleMappingToCore", "[ChemTransforms]") {
  std::unique_ptr<RWMol> core, mol;

  // 2 dummies in core map to single N in molecule
  core = "C1([*:1])C([*:2])CC1"_smiles;
  mol = "C1CC2NC12"_smiles;
  MatchVectType mapping{{0, 4}, {1, 3}, {2, 2}, {3, 3}, {4, 1}, {5, 0}};

  ROMOL_SPTR result(replaceCore(*mol.get(), *core.get(), mapping, false));
  std::string smi = MolToSmiles(*result.get(), true);
  CHECK("[1*]N[2*]" == smi);

  // 3 dummies in core map to single N in molecule
  core = "C1([*:1])C([*:2])C([*:3])C1"_smiles;
  mol = "C1C2C3N2C13"_smiles;
  mapping.assign({{0, 4}, {1, 3}, {2, 2}, {3, 3}, {4, 1}, {5, 3}, {6, 0}});
  result.reset(replaceCore(*mol.get(), *core.get(), mapping, false));
  smi = MolToSmiles(*result.get(), true);
  CHECK("[1*]N([2*])[3*]" == smi);
}

TEST_CASE("testReplaceCoreMatchVect", "[ChemTransforms]") {
  std::map<std::string, int> expected;
  expected["[1*]N.[2*]O.[3*]P"] = 1;
  expected["[1*]N.[2*]P.[3*]O"] = 1;
  expected["[1*]O.[2*]N.[3*]P"] = 1;
  expected["[1*]O.[2*]P.[3*]N"] = 1;
  expected["[1*]P.[2*]N.[3*]O"] = 1;
  expected["[1*]P.[2*]O.[3*]N"] = 1;

  const char *smiles = "NC1C(O)C1P";
  const char *smarts = "*C1C(*)C1*";
  ROMOL_SPTR mol(SmilesToMol(smiles));
  ROMOL_SPTR query(SmartsToMol(smarts));

  std::vector<MatchVectType> matches;
  const bool uniquify = false;
  unsigned int matchCount =
      SubstructMatch(*mol.get(), *query.get(), matches, uniquify);
  CHECK(matchCount);

  std::map<std::string, int> results;
  const bool replaceDummies = false;
  for (unsigned int i = 0; i < matchCount; ++i) {
    ROMOL_SPTR res(
        replaceCore(*mol.get(), *query.get(), matches[i], replaceDummies));
    std::string smi = MolToSmiles(*res.get(), true);
    results[smi] = results[smi] + 1;
  }

  CHECK(expected == results);

  {
    MatchVectType fake;
    fake.push_back(std::make_pair(1, 100));
    CHECK_THROWS(replaceCore(*mol.get(), *query.get(), fake, replaceDummies));
  }

  {
    MatchVectType fake;
    fake.push_back(std::make_pair(100, 1));
    CHECK_THROWS(replaceCore(*mol.get(), *query.get(), fake, replaceDummies));
  }

  {
    MatchVectType fake;
    fake.push_back(std::make_pair(1, -10));
    CHECK_THROWS(replaceCore(*mol.get(), *query.get(), fake, replaceDummies));
  }

  {
    MatchVectType fake;
    fake.push_back(std::make_pair(-10, 1));
    CHECK_THROWS(replaceCore(*mol.get(), *query.get(), fake, replaceDummies));
  }
}

TEST_CASE("testMurckoDecomp", "[ChemTransforms]") {
  const char *testMolecules[][2] = {
      {"C1CC1CCC1CC(C)C1", "C1CC1CCC1CCC1"},
      {"CC1CCC1", "C1CCC1"},
      {"NCNCC2CC2C1CC1O", "C1CC1C1CC1"},
      {"OC2C(C)C21C(N)C1C", "C2CC12CC1"},  // Spiro
      {"C1CC1C(=O)OC", "C1CC1"},           // Carbonyl outside scaffold
      {"C1CC1C=C", "C1CC1"},               // Double bond outside scaffold
      {"C1CC1C=CC1CC1C=CNNCO", "C1CC1C=CC1CC1"},  // Double bond in scaffold
      {"CC1CC1C(N)C1C(N)C1", "C1CC1CC1CC1"},
      {"C1CC1S(=O)C1CC1C=CNNCO", "C1CC1S(=O)C1CC1"},  // S=O group in scaffold
      {"O=SCNC1CC1S(=O)C1CC1C=CNNCO",
       "C1CC1S(=O)C1CC1"},  // S=O group outside scaffold
      {"C1CC1S(=O)(=O)C1CC1C=CNNCO",
       "C1CC1S(=O)(=O)C1CC1"},  // SO2 group in scaffold
      {"O=S(CNCNC)(=O)CNC1CC1S(=O)(=O)C1CC1C=CNNCO",
       "C1CC1S(=O)(=O)C1CC1"},                    // SO2 group outside scaffold
      {"C1CC1C=NO", "C1CC1"},                     // Hydroxamide
      {"C1CC1C(C(C)C)=NC1CC1", "C1CC1C=NC1CC1"},  // Hydroxamide
      {"C1CC1C#N", "C1CC1"},                      // Cyano group
      {"C1CC1C#CNC", "C1CC1"},                    // Acetylene group
      {"O=C1N(C)C(=O)N1C#CNC", "O=C1NC(=O)N1"},   // Acetylene group
      {"[O-][N+](=O)c1cc(ccc1Cl)NS(=O)(=O)Cc2ccccc2",
       "c1ccccc1NS(=O)(=O)Cc2ccccc2"},
      {"Cn1cccc1", "c1ccc[nH]1"},
      {"C1CC1[CH](C)C1CC1", "C1CC1CC1CC1"},
      {"CC(C)c1c(Cl)cc(F)c(Nc2ccc(C)cc2CC(=O)O)c1F", "c1ccc(Nc2ccccc2)cc1"},
      {"C1CC1C[C@](Cl)(F)C1CCC1", "C1CC1CCC1CCC1"},
      {"C1CC1.C1CC1", "C1CC1.C1CC1"},  // this was a crash at one point
      {"CCC", ""},
      {"EOS", "EOS"}};
  unsigned int i = 0;
  while (1) {
    std::string smi = testMolecules[i][0];
    std::string tgt = testMolecules[i][1];
    ++i;
    if (smi == "EOS") {
      break;
    }
    ROMol *mol = SmilesToMol(smi);
    ROMol *nMol = MurckoDecompose(*mol);
    REQUIRE(nMol);
    delete mol;
    if (tgt != "") {
      CHECK(nMol->getNumAtoms());
      MolOps::sanitizeMol(static_cast<RWMol &>(*nMol));
      smi = MolToSmiles(*nMol, true);
      mol = SmilesToMol(tgt);
      REQUIRE(mol);
      tgt = MolToSmiles(*mol, true);
      delete mol;
      CHECK(smi == tgt);
    } else {
      CHECK(nMol->getNumAtoms() == 0);
    }
    delete nMol;
  }
}

TEST_CASE("testReplaceCoreRequireDummies", "[ChemTransforms]") {
  {
    std::string sma = "n1c(*)oc(*)c1";
    ROMol *matcher = SmartsToMol(sma);
    REQUIRE(matcher);

    std::string smi = "n1c(CC)oc(C)c1";
    ROMol *mol1 = SmilesToMol(smi);
    REQUIRE(mol1);

    bool replaceDummies = false;
    bool labelByIndex = true;
    bool requireDummyMatch = false;
    ROMol *mol2 = replaceCore(*mol1, *matcher, replaceDummies, labelByIndex,
                              requireDummyMatch);
    REQUIRE(mol2);
    CHECK(mol2->getNumAtoms() == 5);
    smi = MolToSmiles(*mol2, true);
    // If dummies existed and were replaced
    //  use THEIR atom indices
    CHECK(smi == "[2*]CC.[5*]C");

    delete mol1;
    delete mol2;

    smi = "n1c(CC)oc(C)c1C";
    mol1 = SmilesToMol(smi);
    REQUIRE(mol1);

    replaceDummies = false;
    labelByIndex = true;
    requireDummyMatch = true;
    mol2 = replaceCore(*mol1, *matcher, replaceDummies, labelByIndex,
                       requireDummyMatch);

    CHECK(!mol2);
    delete mol1;

    smi = "n1c(CC)occ1C";
    mol1 = SmilesToMol(smi);
    REQUIRE(mol1);

    replaceDummies = false;
    labelByIndex = true;
    requireDummyMatch = true;
    mol2 = replaceCore(*mol1, *matcher, replaceDummies, labelByIndex,
                       requireDummyMatch);

    CHECK(!mol2);
    delete mol1;

    delete matcher;
  }
}

TEST_CASE("testIssue3453144", "[ChemTransforms]") {
  ROMol *mol1 = nullptr, *matcher1 = nullptr, *replacement = nullptr;
  std::string smi, sma;

  std::string pathName = getenv("RDBASE");
  pathName += "/Code/GraphMol/ChemTransforms/testData/ethanol.mol";
  mol1 = MolFileToMol(pathName);
  REQUIRE(mol1);
  CHECK(mol1->getNumAtoms() == 3);

  sma = "O";
  matcher1 = SmartsToMol(sma);
  REQUIRE(matcher1);

  smi = "N";
  replacement = SmilesToMol(smi);
  REQUIRE(replacement);

  std::vector<ROMOL_SPTR> rs;
  rs = replaceSubstructs(*mol1, *matcher1, *replacement);
  REQUIRE(rs.size() == 1);

  CHECK(rs[0]->getNumAtoms() == 3);
  CHECK(rs[0]->getAtomWithIdx(2)->getAtomicNum() == 7);

  CHECK(rs[0]->getNumConformers() == mol1->getNumConformers());

  RDGeom::Point3D op, np;
  op = mol1->getConformer().getAtomPos(0);
  np = rs[0]->getConformer().getAtomPos(0);
  CHECK(op.x == Catch::Approx(np.x).margin(1e-4));
  CHECK(op.y == Catch::Approx(np.y).margin(1e-4));
  CHECK(op.z == Catch::Approx(np.z).margin(1e-4));
  op = mol1->getConformer().getAtomPos(1);
  np = rs[0]->getConformer().getAtomPos(1);
  CHECK(op.x == Catch::Approx(np.x).margin(1e-4));
  CHECK(op.y == Catch::Approx(np.y).margin(1e-4));
  CHECK(op.z == Catch::Approx(np.z).margin(1e-4));
  delete mol1;
  delete matcher1;
  delete replacement;
}

TEST_CASE("testIssue3537675", "[ChemTransforms]") {
  std::string smi, sma;

  {
    std::string smi = "c1cccp1C";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    ROMol *nMol = MurckoDecompose(*mol);
    REQUIRE(nMol);
    CHECK(nMol->getAtomWithIdx(4)->getNumExplicitHs());
    delete mol;
    delete nMol;
  }
  {
    std::string smi = "c1cccn1C";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    ROMol *nMol = MurckoDecompose(*mol);
    REQUIRE(nMol);
    CHECK(nMol->getAtomWithIdx(4)->getNumExplicitHs());
    delete mol;
    delete nMol;
  }
}

TEST_CASE("testCombineMols", "[ChemTransforms]") {
  {
    std::string smi1 = "C1CCC1";
    std::string smi2 = "C1CC1";
    ROMol *mol1 = SmilesToMol(smi1);
    ROMol *mol2 = SmilesToMol(smi2);
    REQUIRE(mol1);
    REQUIRE(mol2);

    ROMol *mol3 = combineMols(*mol1, *mol2);
    REQUIRE(mol3);
    CHECK(mol3->getNumAtoms() == (mol1->getNumAtoms() + mol2->getNumAtoms()));
    MolOps::findSSSR(*mol3);
    CHECK(mol3->getRingInfo()->numRings() == 2);
    delete mol1;
    delete mol2;
    delete mol3;
  }
  {
    std::string pathName = getenv("RDBASE");
    pathName += "/Code/GraphMol/ChemTransforms/testData/ethanol.mol";
    ROMol *mol1 = MolFileToMol(pathName);
    REQUIRE(mol1);
    ROMol *mol2 = MolFileToMol(pathName);
    REQUIRE(mol2);
    CHECK(mol1->getNumAtoms() == 3);
    CHECK(mol2->getNumAtoms() == 3);
    ROMol *mol3 = combineMols(*mol1, *mol2);
    REQUIRE(mol3);
    CHECK(mol3->getNumAtoms() == (mol1->getNumAtoms() + mol2->getNumAtoms()));
    REQUIRE(mol3->getNumConformers() == 1);
    CHECK(mol3->getConformer().getAtomPos(0).x ==
          Catch::Approx(mol3->getConformer().getAtomPos(3).x)
              .epsilon(0)
              .margin(1e-4));
    CHECK(mol3->getConformer().getAtomPos(0).y ==
          Catch::Approx(mol3->getConformer().getAtomPos(3).y)
              .epsilon(0)
              .margin(1e-4));
    CHECK(mol3->getConformer().getAtomPos(0).z ==
          Catch::Approx(mol3->getConformer().getAtomPos(3).z)
              .epsilon(0)
              .margin(1e-4));

    delete mol3;
    mol3 = combineMols(*mol1, *mol2, RDGeom::Point3D(1, 0, 0));
    REQUIRE(mol3);
    CHECK(mol3->getNumAtoms() == (mol1->getNumAtoms() + mol2->getNumAtoms()));
    REQUIRE(mol3->getNumConformers() == 1);
    CHECK(mol3->getConformer().getAtomPos(0).x !=
          Catch::Approx(mol3->getConformer().getAtomPos(3).x)
              .epsilon(0)
              .margin(1e-4));
    CHECK(mol3->getConformer().getAtomPos(0).y ==
          Catch::Approx(mol3->getConformer().getAtomPos(3).y)
              .epsilon(0)
              .margin(1e-4));
    CHECK(mol3->getConformer().getAtomPos(0).z ==
          Catch::Approx(mol3->getConformer().getAtomPos(3).z)
              .epsilon(0)
              .margin(1e-4));
    delete mol1;
    delete mol2;
    delete mol3;
  }
}

TEST_CASE("testAddRecursiveQueries", "[ChemTransforms]") {
  {
    std::string smi1 = "CC";
    ROMol *mol1 = SmilesToMol(smi1);

    std::string smi2 = "CO";
    ROMOL_SPTR q1(SmilesToMol(smi2));
    std::map<std::string, ROMOL_SPTR> mp;
    mp["foo"] = q1;

    CHECK(!mol1->getAtomWithIdx(0)->hasQuery());
    addRecursiveQueries(*mol1, mp, "replaceme");
    CHECK(!mol1->getAtomWithIdx(0)->hasQuery());
    mol1->getAtomWithIdx(0)->setProp("replaceme", "foo");
    addRecursiveQueries(*mol1, mp, "replaceme");
    REQUIRE(mol1->getAtomWithIdx(0)->hasQuery());
    CHECK(mol1->getAtomWithIdx(0)->getQuery()->getDescription() == "AtomAnd");
    CHECK(!mol1->getAtomWithIdx(1)->hasQuery());

    mol1->getAtomWithIdx(0)->setProp("replaceme", "bar");
    bool ok = false;
    try {
      addRecursiveQueries(*mol1, mp, "replaceme");
    } catch (KeyErrorException &) {
      ok = true;
    }
    CHECK(ok);
    delete mol1;
  }

  {
    std::string smi1 = "CC";
    ROMol *mol1 = SmilesToMol(smi1);

    std::string smi2 = "CO";
    ROMOL_SPTR q1(SmilesToMol(smi2));
    std::map<std::string, ROMOL_SPTR> mp;
    mp["foo"] = q1;

    std::vector<std::pair<unsigned int, std::string>> labels;

    mol1->getAtomWithIdx(0)->setProp("replaceme", "foo");
    addRecursiveQueries(*mol1, mp, "replaceme", &labels);
    CHECK(mol1->getAtomWithIdx(0)->hasQuery());
    CHECK(labels.size() == 1);

    delete mol1;
  }

  {
    std::string smi1 = "CC";
    ROMol *mol1 = SmilesToMol(smi1);

    std::string smi2 = "CO";
    ROMOL_SPTR q1(SmilesToMol(smi2));
    std::map<std::string, ROMOL_SPTR> mp;
    mp["foo"] = q1;

    smi2 = "OC";
    ROMOL_SPTR q2(SmilesToMol(smi2));
    mp["bar"] = q2;

    std::vector<std::pair<unsigned int, std::string>> labels;

    mol1->getAtomWithIdx(0)->setProp("replaceme", "foo");
    mol1->getAtomWithIdx(1)->setProp("replaceme", "bar");
    addRecursiveQueries(*mol1, mp, "replaceme", &labels);
    REQUIRE(mol1->getAtomWithIdx(0)->hasQuery());
    REQUIRE(mol1->getAtomWithIdx(1)->hasQuery());
    CHECK(mol1->getAtomWithIdx(0)->getQuery()->getDescription() == "AtomAnd");
    CHECK(mol1->getAtomWithIdx(1)->getQuery()->getDescription() == "AtomAnd");
    CHECK(labels.size() == 2);

    delete mol1;
  }

  {
    std::string smi1 = "CC";
    ROMol *mol1 = SmilesToMol(smi1);

    std::string smi2 = "CO";
    ROMOL_SPTR q1(SmilesToMol(smi2));
    std::map<std::string, ROMOL_SPTR> mp;
    mp["foo"] = q1;

    smi2 = "CN";
    ROMOL_SPTR q2(SmilesToMol(smi2));
    mp["bar"] = q2;

    mol1->getAtomWithIdx(0)->setProp("replaceme", "foo,bar");
    addRecursiveQueries(*mol1, mp, "replaceme");
    REQUIRE(mol1->getAtomWithIdx(0)->hasQuery());
    CHECK(!mol1->getAtomWithIdx(1)->hasQuery());
    CHECK(mol1->getAtomWithIdx(0)->getQuery()->getDescription() == "AtomAnd");

    MatchVectType mv;
    std::string msmi = "CCC";
    ROMol *mmol = SmilesToMol(msmi);
    REQUIRE(mmol);
    CHECK(!SubstructMatch(*mmol, *mol1, mv));
    delete mmol;

    msmi = "CCO";
    mmol = SmilesToMol(msmi);
    REQUIRE(mmol);
    CHECK(SubstructMatch(*mmol, *mol1, mv));
    delete mmol;

    msmi = "CCN";
    mmol = SmilesToMol(msmi);
    REQUIRE(mmol);
    CHECK(SubstructMatch(*mmol, *mol1, mv));
    delete mmol;

    delete mol1;
  }

  // Tests smarts as props
  {
    std::string smi1 = "CC";
    ROMol *mol1 = SmilesToMol(smi1);

    std::map<std::string, ROMOL_SPTR> mp;
    mol1->getAtomWithIdx(0)->setProp("replaceme", "CO");
    addRecursiveQueries(*mol1, mp, "replaceme");
    REQUIRE(mol1->getAtomWithIdx(0)->hasQuery());
    CHECK(!mol1->getAtomWithIdx(1)->hasQuery());
    CHECK(mol1->getAtomWithIdx(0)->getQuery()->getDescription() == "AtomAnd");

    MatchVectType mv;
    std::string msmi = "CCC";
    ROMol *mmol = SmilesToMol(msmi);
    REQUIRE(mmol);
    CHECK(!SubstructMatch(*mmol, *mol1, mv));
    delete mmol;

    msmi = "CCO";
    mmol = SmilesToMol(msmi);
    REQUIRE(mmol);
    CHECK(SubstructMatch(*mmol, *mol1, mv));
    delete mmol;

    delete mol1;
  }
}

TEST_CASE("testParseQueryDefFile", "[ChemTransforms]") {
  {
    std::string pathName = getenv("RDBASE");
    pathName += "/Code/GraphMol/ChemTransforms/testData/query_file1.txt";
    std::map<std::string, ROMOL_SPTR> qdefs;
    parseQueryDefFile(pathName, qdefs, false);
    CHECK(!qdefs.empty());
    CHECK(qdefs.size() == 7);
    REQUIRE(qdefs.find("AcidChloride") != qdefs.end());
    CHECK(qdefs.find("AcideChloride") == qdefs.end());
    CHECK(qdefs.find("AcidChloride.Aliphatic") != qdefs.end());
    CHECK(qdefs.find("CarboxylicAcid.AlphaAmino") != qdefs.end());

    std::string msmi = "CCC(=O)Cl";
    ROMol *mmol = SmilesToMol(msmi);
    REQUIRE(mmol);
    REQUIRE(qdefs["AcidChloride"]);
    MatchVectType mv;
    CHECK(SubstructMatch(*mmol, *(qdefs["AcidChloride"]), mv));
    delete mmol;
  }
  {
    std::string pathName = getenv("RDBASE");
    pathName += "/Code/GraphMol/ChemTransforms/testData/query_file2.txt";
    std::map<std::string, ROMOL_SPTR> qdefs;
    parseQueryDefFile(pathName, qdefs);
    CHECK(qdefs.empty());
  }
  /*{
    std::string pathName = getenv("RDBASE");
    pathName += "/Code/GraphMol/ChemTransforms/testData/query_file1.txt";
    std::map<std::string, ROMOL_SPTR> qdefs;
    parseQueryDefFile(pathName, qdefs);
    CHECK(!qdefs.empty());
    CHECK(qdefs.size()==7);
    CHECK(qdefs.find("acidchloride")!=qdefs.end());
    CHECK(qdefs.find("AcidChloride")==qdefs.end());
  }*/
}

TEST_CASE("testIssue275", "[ChemTransforms]") {
  {
    std::string smi = "CCCCC[C@H]1CC[C@H](C(=O)O)CC1";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    ROMol *nMol = MurckoDecompose(*mol);
    smi = MolToSmiles(*nMol, true);
    CHECK(smi == "C1CCCCC1");
    delete mol;
    delete nMol;
  }

  {
    std::string smi = "CCCCC[C@H]1CC[C@H](C(=O)O)CC1";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    ROMol *nMol = MurckoDecompose(*mol);
    smi = MolToSmiles(*nMol, false);
    CHECK(smi == "C1CCCCC1");
    delete mol;
    delete nMol;
  }
}

TEST_CASE("testFragmentOnBonds", "[ChemTransforms]") {
  {
    std::string smi = "OCCCN";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 5);
    unsigned int indices[] = {0, 3};
    std::vector<unsigned int> bindices(
        indices, indices + (sizeof(indices) / sizeof(indices[0])));
    ROMol *nmol = MolFragmenter::fragmentOnBonds(*mol, bindices, false);
    REQUIRE(nmol);
    CHECK(nmol->getNumAtoms() == 5);
    delete mol;
    delete nmol;
  }
  {
    std::string smi = "OCCCN";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 5);
    unsigned int indices[] = {0, 1};
    std::vector<unsigned int> bindices(
        indices, indices + (sizeof(indices) / sizeof(indices[0])));
    std::vector<unsigned int> cutsPerAtom(mol->getNumAtoms());
    ROMol *nmol = MolFragmenter::fragmentOnBonds(*mol, bindices, false, nullptr,
                                                 nullptr, &cutsPerAtom);
    REQUIRE(nmol);
    CHECK(nmol->getNumAtoms() == 5);
    REQUIRE(cutsPerAtom.size() >= 4);
    CHECK(cutsPerAtom[0] == 1);
    CHECK(cutsPerAtom[1] == 2);
    CHECK(cutsPerAtom[2] == 1);
    CHECK(cutsPerAtom[3] == 0);
    delete mol;
    delete nmol;
  }
  {
    std::string smi = "OCCCN";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 5);
    CHECK(mol->getBondBetweenAtoms(0, 1));
    CHECK(mol->getBondBetweenAtoms(3, 4));
    unsigned int indices[] = {0, 3};
    std::vector<unsigned int> bindices(
        indices, indices + (sizeof(indices) / sizeof(indices[0])));
    ROMol *nmol = MolFragmenter::fragmentOnBonds(*mol, bindices);
    REQUIRE(nmol);
    CHECK(nmol->getNumAtoms() == 9);
    CHECK(!nmol->getBondBetweenAtoms(0, 1));
    CHECK(!nmol->getBondBetweenAtoms(3, 4));
    CHECK(nmol->getAtomWithIdx(5)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(5)->getIsotope() == 0);
    CHECK(nmol->getBondBetweenAtoms(1, 5));
    CHECK(nmol->getAtomWithIdx(6)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(6)->getIsotope() == 1);
    CHECK(nmol->getBondBetweenAtoms(0, 6));

    CHECK(nmol->getAtomWithIdx(7)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(7)->getIsotope() == 3);
    CHECK(nmol->getBondBetweenAtoms(4, 7));
    CHECK(nmol->getAtomWithIdx(8)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(8)->getIsotope() == 4);
    CHECK(nmol->getBondBetweenAtoms(3, 8));
    delete mol;
    delete nmol;
  }
  {
    std::string smi = "OCCCN";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 5);
    CHECK(mol->getBondBetweenAtoms(0, 1));
    CHECK(mol->getBondBetweenAtoms(3, 4));
    unsigned int indices[] = {0, 3};
    std::vector<unsigned int> bindices(
        indices, indices + (sizeof(indices) / sizeof(indices[0])));
    std::vector<std::pair<unsigned int, unsigned int>> dummyLabels(2);
    dummyLabels[0] = std::make_pair(10, 11);
    dummyLabels[1] = std::make_pair(100, 110);
    ROMol *nmol =
        MolFragmenter::fragmentOnBonds(*mol, bindices, true, &dummyLabels);
    REQUIRE(nmol);
    CHECK(nmol->getNumAtoms() == 9);
    CHECK(!nmol->getBondBetweenAtoms(0, 1));
    CHECK(!nmol->getBondBetweenAtoms(3, 4));
    CHECK(nmol->getAtomWithIdx(5)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(5)->getIsotope() == 10);
    CHECK(nmol->getBondBetweenAtoms(1, 5));
    CHECK(nmol->getAtomWithIdx(6)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(6)->getIsotope() == 11);
    CHECK(nmol->getBondBetweenAtoms(0, 6));

    CHECK(nmol->getAtomWithIdx(7)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(7)->getIsotope() == 100);
    CHECK(nmol->getBondBetweenAtoms(4, 7));
    CHECK(nmol->getAtomWithIdx(8)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(8)->getIsotope() == 110);
    CHECK(nmol->getBondBetweenAtoms(3, 8));
    delete mol;
    delete nmol;
  }
}

TEST_CASE("testFragmentOnBRICSBonds", "[ChemTransforms]") {
  {
    std::string smi = "c1ccccc1OC";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 8);
    CHECK(mol->getBondBetweenAtoms(5, 6));
    CHECK(mol->getBondBetweenAtoms(6, 7));

    std::vector<MolFragmenter::FragmenterBondType> fbts;
    MolFragmenter::constructBRICSBondTypes(fbts);
    ROMol *nmol = MolFragmenter::fragmentOnBonds(*mol, fbts);
    REQUIRE(nmol);

    CHECK(nmol->getNumAtoms() == 10);
    CHECK(!nmol->getBondBetweenAtoms(5, 6));
    CHECK(nmol->getBondBetweenAtoms(6, 7));

    smi = MolToSmiles(*nmol, true);
    CHECK(smi == "[16*]c1ccccc1.[3*]OC");

    CHECK(nmol->getAtomWithIdx(8)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(8)->getIsotope() == 3);
    CHECK(nmol->getBondBetweenAtoms(6, 8));
    CHECK(nmol->getAtomWithIdx(9)->getAtomicNum() == 0);
    CHECK(nmol->getAtomWithIdx(9)->getIsotope() == 16);
    CHECK(nmol->getBondBetweenAtoms(5, 9));

    delete mol;
    delete nmol;
  }

  {
    std::string smi = "c1ccccc1";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 6);

    std::vector<MolFragmenter::FragmenterBondType> fbts;
    MolFragmenter::constructBRICSBondTypes(fbts);
    ROMol *nmol = MolFragmenter::fragmentOnBonds(*mol, fbts);
    REQUIRE(nmol);

    CHECK(nmol->getNumAtoms() == 6);

    smi = MolToSmiles(*nmol, true);
    CHECK(smi == "c1ccccc1");

    delete mol;
    delete nmol;
  }

  {
    std::string smi = "OC(C)=CC";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 5);

    std::vector<MolFragmenter::FragmenterBondType> fbts;
    MolFragmenter::constructBRICSBondTypes(fbts);
    ROMol *nmol = MolFragmenter::fragmentOnBonds(*mol, fbts);
    REQUIRE(nmol);

    CHECK(nmol->getNumAtoms() == 7);

    smi = MolToSmiles(*nmol, true);
    CHECK(smi == "[7*]=C(C)O.[7*]=CC");

    delete mol;
    delete nmol;
  }

  {
    std::string smi = "c1ccccc1OC";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 8);
    ROMol *nmol = MolFragmenter::fragmentOnBRICSBonds(*mol);
    REQUIRE(nmol);
    CHECK(nmol->getNumAtoms() == 10);
    smi = MolToSmiles(*nmol, true);
    CHECK(smi == "[16*]c1ccccc1.[3*]OC");

    delete mol;
    delete nmol;
  }
  {
    std::string smi = "OC(C)=CC";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 5);

    ROMol *nmol = MolFragmenter::fragmentOnBRICSBonds(*mol);
    REQUIRE(nmol);

    CHECK(nmol->getNumAtoms() == 7);
    smi = MolToSmiles(*nmol, true);
    CHECK(smi == "[7*]=C(C)O.[7*]=CC");

    delete mol;
    delete nmol;
  }

  {
    std::string smi = "CCCOCCC(=O)c1ccccc1";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 14);

    ROMol *nmol = MolFragmenter::fragmentOnBRICSBonds(*mol);
    REQUIRE(nmol);

    CHECK(nmol->getNumAtoms() == 20);
    smi = MolToSmiles(*nmol, true);
    CHECK(smi == "[16*]c1ccccc1.[3*]O[3*].[4*]CCC.[4*]CCC([6*])=O");
    MolOps::sanitizeMol(static_cast<RWMol &>(*nmol));
    smi = MolToSmiles(*nmol, true);
    CHECK(smi == "[16*]c1ccccc1.[3*]O[3*].[4*]CCC.[4*]CCC([6*])=O");

    delete mol;
    delete nmol;
  }

  {
    std::string smi = "Cl.CC(=O)O[C@]1(c2ccccc2)CCN(C)[C@H]2CCCC[C@@H]21";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 22);
    ROMol *nmol = MolFragmenter::fragmentOnBRICSBonds(*mol);
    REQUIRE(nmol);

    CHECK(nmol->getNumAtoms() == 28);
    smi = MolToSmiles(*nmol, true);
    // std::cerr<<smi<<std::endl;
    CHECK(smi ==
          "Cl.[1*]C(C)=O.[15*]C1([15*])CCN(C)[C@H]2CCCC[C@@H]21.[16*]"
          "c1ccccc1.[3*]O[3*]");
    MolOps::sanitizeMol(static_cast<RWMol &>(*nmol));
    smi = MolToSmiles(*nmol, true);
    CHECK(smi ==
          "Cl.[1*]C(C)=O.[15*]C1([15*])CCN(C)[C@H]2CCCC[C@@H]21.[16*]"
          "c1ccccc1.[3*]O[3*]");

    delete mol;
    delete nmol;
  }
}

TEST_CASE("testFragmentOnSomeBonds", "[ChemTransforms]") {
  {
    std::string smi = "OCCCCN";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms());
    unsigned int indices[] = {0, 2, 4};
    std::vector<unsigned int> bindices(
        indices, indices + (sizeof(indices) / sizeof(indices[0])));
    std::vector<ROMOL_SPTR> frags;
    MolFragmenter::fragmentOnSomeBonds(*mol, bindices, frags, 2);
    REQUIRE(frags.size() == 3);
    std::vector<std::vector<int>> fragMap;

    CHECK(MolOps::getMolFrags(*frags[0], fragMap) == 3);
    REQUIRE(fragMap.size() == 3);
    CHECK(fragMap[0].size() == 2);
    CHECK(fragMap[1].size() == 4);
    CHECK(fragMap[2].size() == 4);

    CHECK(MolOps::getMolFrags(*frags[1], fragMap) == 3);
    REQUIRE(fragMap.size() == 3);
    CHECK(fragMap[0].size() == 2);
    CHECK(fragMap[1].size() == 6);
    CHECK(fragMap[2].size() == 2);

    CHECK(MolOps::getMolFrags(*frags[2], fragMap) == 3);
    REQUIRE(fragMap.size() == 3);
    CHECK(fragMap[0].size() == 4);
    CHECK(fragMap[1].size() == 4);
    CHECK(fragMap[2].size() == 2);

    delete mol;
  }

  {
    std::string smi = "OCCCCN";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms());
    unsigned int indices[] = {0, 2, 4};
    std::vector<unsigned int> bindices(
        indices, indices + (sizeof(indices) / sizeof(indices[0])));
    std::vector<ROMOL_SPTR> frags;
    std::vector<std::vector<unsigned int>> cpa;
    MolFragmenter::fragmentOnSomeBonds(*mol, bindices, frags, 2, false, nullptr,
                                       nullptr, &cpa);
    CHECK(frags.size() == 3);
    REQUIRE(cpa.size() == 3);
    CHECK(cpa[0].size() == mol->getNumAtoms());
    CHECK(cpa[1].size() == mol->getNumAtoms());
    CHECK(cpa[2].size() == mol->getNumAtoms());

    delete mol;
  }
}

TEST_CASE("testGithubIssue429", "[ChemTransforms]") {
  {
    std::string smi = "c1cccn1CC1CC1";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms());
    unsigned int indices[] = {4, 5};
    std::vector<unsigned int> bindices(
        indices, indices + (sizeof(indices) / sizeof(indices[0])));
    std::vector<ROMOL_SPTR> frags;
    MolFragmenter::fragmentOnSomeBonds(*mol, bindices, frags, 1, false);
    CHECK(frags.size() == 2);
    std::vector<std::vector<int>> fragMap;

    for (auto romol : frags) {
      auto *rwmol = (RWMol *)(romol.get());
      MolOps::sanitizeMol(*rwmol);
    }

    // we actually changed fragmentOnBonds(), check that too:
    auto *nmol = (RWMol *)MolFragmenter::fragmentOnBonds(*mol, bindices, false);
    MolOps::sanitizeMol(*nmol);
    delete nmol;

    delete mol;
  }
}
TEST_CASE("testGithubIssue430", "[ChemTransforms]") {
  {
    std::string smi = "c1cccn1CC1CC1";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms());
    std::vector<unsigned int> bindices;
    std::vector<ROMOL_SPTR> frags;
    MolFragmenter::fragmentOnSomeBonds(*mol, bindices, frags, 1, false);
    CHECK(frags.size() == 0);
    delete mol;
  }

  {
    std::string smi = "c1cccn1CC1CC1";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms());
    unsigned int indices[] = {4, 5};
    std::vector<unsigned int> bindices(
        indices, indices + (sizeof(indices) / sizeof(indices[0])));
    std::vector<ROMOL_SPTR> frags;
    MolFragmenter::fragmentOnSomeBonds(*mol, bindices, frags, 0, false);
    CHECK(frags.size() == 0);
    delete mol;
  }
}

TEST_CASE("testGithubIssue511", "[ChemTransforms]") {
  {  // start with an example with no ring bonds... just to dodge that
     // complication
    std::string smi = "CO[C@](CC)(C)N";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 7);
    std::vector<unsigned int> bindices;
    bindices.push_back(1);
    ROMol *frags = MolFragmenter::fragmentOnBonds(*mol, bindices, true);
    REQUIRE(frags);
    CHECK(frags->getNumAtoms() == 9);

    std::string csmi1 = MolToSmiles(*mol, true);
    // std::cerr << csmi1 << std::endl;

    CHECK(csmi1 == "CC[C@@](C)(N)OC");
    std::string csmi2 = MolToSmiles(*frags, true);
    // std::cerr << csmi2 << std::endl;
    CHECK(csmi2 == "[1*][C@](C)(N)CC.[2*]OC");

    delete mol;
    delete frags;
  }

  {  // Steve's original bug report
    std::string smi = "CO[C@]1(C)NCC1";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 7);
    std::vector<unsigned int> bindices;
    bindices.push_back(1);
    ROMol *frags = MolFragmenter::fragmentOnBonds(*mol, bindices, true);
    REQUIRE(frags);
    CHECK(frags->getNumAtoms() == 9);

    std::string csmi1 = MolToSmiles(*mol, true);
    CHECK(csmi1 == "CO[C@@]1(C)CCN1");
    std::string csmi2 = MolToSmiles(*frags, true);
    // std::cerr << csmi2 << std::endl;
    CHECK(csmi2 == "[1*][C@@]1(C)CCN1.[2*]OC");

    delete mol;
    delete frags;
  }

  {  // further complicated by adding stereochem on both sides
    std::string smi = "C[C@](O)(F)[C@@]1(C)CCN1";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 9);
    std::vector<unsigned int> bindices;
    bindices.push_back(3);
    ROMol *frags = MolFragmenter::fragmentOnBonds(*mol, bindices, true);
    REQUIRE(frags);
    CHECK(frags->getNumAtoms() == 11);

    std::string csmi1 = MolToSmiles(*mol, true);
    // std::cerr << csmi1 << std::endl;
    CHECK(csmi1 == "C[C@](O)(F)[C@@]1(C)CCN1");
    std::string csmi2 = MolToSmiles(*frags, true);
    // std::cerr << csmi2 << std::endl;
    CHECK(csmi2 == "[1*][C@@]1(C)CCN1.[4*][C@@](C)(O)F");

    delete mol;
    delete frags;
  }
}

TEST_CASE("testGithub1734", "[ChemTransforms]") {
  {  // no implicit H on chiral center
    std::string smi = "c1ccccc1[C@]([I])(C)NC";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 11);
    ROMol *nmol = MolFragmenter::fragmentOnBRICSBonds(*mol);
    REQUIRE(nmol);
    CHECK(nmol->getNumAtoms() == 15);
    smi = MolToSmiles(*nmol, true);
    CHECK(smi == "[16*]c1ccccc1.[4*][C@]([8*])(C)I.[5*]NC");
    delete mol;
    delete nmol;
  }
  {  // The original example
    std::string smi = "c1ccccc1[C@H](C)NC";
    RWMol *mol = SmilesToMol(smi);
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 10);
    ROMol *nmol = MolFragmenter::fragmentOnBRICSBonds(*mol);
    REQUIRE(nmol);
    CHECK(nmol->getNumAtoms() == 14);
    smi = MolToSmiles(*nmol, true);
    CHECK(smi == "[16*]c1ccccc1.[4*][C@H]([8*])C.[5*]NC");
    delete mol;
    delete nmol;
  }
}

TEST_CASE("testGithub3206", "[ChemTransforms]") {
  {
    auto mol1 = "CC"_smiles;

    std::map<std::string, ROMOL_SPTR> mp;
    mp["foo"] = ROMOL_SPTR(SmilesToMol("CO"));
    mp["bar"] = ROMOL_SPTR(SmilesToMol("CN"));
    mp["baz"] = ROMOL_SPTR(SmilesToMol("CF"));

    CHECK(!mol1->getAtomWithIdx(0)->hasQuery());
    addRecursiveQueries(*mol1, mp, "replaceme");
    CHECK(!mol1->getAtomWithIdx(0)->hasQuery());
    mol1->getAtomWithIdx(0)->setProp("replaceme", "foo,bar,baz");
    addRecursiveQueries(*mol1, mp, "replaceme");
    REQUIRE(mol1->getAtomWithIdx(0)->hasQuery());
    CHECK(mol1->getAtomWithIdx(0)->getQuery()->getDescription() == "AtomAnd");
    CHECK(!mol1->getAtomWithIdx(1)->hasQuery());

    auto sma = MolToSmarts(*mol1);
    CHECK(sma == "[#6;$([#6]-[#8]),$([#6]-[#7]),$([#6]-[#9])]-[#6]");
  }
}

TEST_CASE("testGithub4019", "[ChemTransforms]") {
  {
    auto mol = "c1ncccc1n1ccc2ccccc12"_smiles;
    ROMOL_SPTR core(SmartsToMol("n1ccc2ccccc12"));
    ROMOL_SPTR molNoSidechain(replaceSidechains(*mol, *core));
    bool hasDummy = false;
    for (auto a : molNoSidechain->atoms()) {
      if (a->getAtomicNum() == 0) {
        hasDummy = true;
        CHECK(!a->getIsAromatic());
        a->setAtomicNum(1);
        a->setIsotope(0);
      }
    }
    CHECK(hasDummy);
    molNoSidechain.reset(MolOps::removeHs(*molNoSidechain));
    CHECK(MolToSmiles(*molNoSidechain) == "c1ccc2[nH]ccc2c1");
  }
  {
    auto mol = "c1ccc2[nH]ccc2c1"_smiles;
    ROMOL_SPTR core(SmartsToMol("c1ccccc1"));
    ROMOL_SPTR molNoSidechain(replaceSidechains(*mol, *core));
    unsigned int nDummies = 0;
    for (auto a : molNoSidechain->atoms()) {
      if (a->getAtomicNum() == 0) {
        ++nDummies;
        CHECK(!a->getIsAromatic());
        CHECK(!a->getNumExplicitHs());
      }
    }
    CHECK(nDummies == 2);
    for (auto b : molNoSidechain->bonds()) {
      if (b->getBeginAtom()->getAtomicNum() == 0 ||
          b->getEndAtom()->getAtomicNum() == 0) {
        CHECK(!b->getIsAromatic());
        CHECK(b->getBondType() == Bond::SINGLE);
      }
    }
  }
  {
    auto mol = "c1ccccc1C1CC1"_smiles;
    ROMOL_SPTR core(SmartsToMol("c1ccccc1C"));
    ROMOL_SPTR molNoSidechain(replaceSidechains(*mol, *core));
    std::vector<unsigned int> dummies;
    for (auto a : molNoSidechain->atoms()) {
      if (a->getAtomicNum() == 0) {
        dummies.push_back(a->getIdx());
        CHECK(!a->getIsAromatic());
        CHECK(!a->getNumExplicitHs());
      }
    }
    REQUIRE(dummies.size() == 2);
    CHECK(
        !molNoSidechain->getBondBetweenAtoms(dummies.front(), dummies.back()));
  }
}
