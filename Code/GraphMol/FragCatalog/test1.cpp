//
//  Copyright (C) 2003-2006 Rational Discovery LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>
#include <RDGeneral/test.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RDKitQueries.h>
#include <RDGeneral/RDLog.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>

#include "FragCatGenerator.h"

#include "FragCatalogEntry.h"
#include "FragCatParams.h"
#include "FragCatalogUtils.h"
#include "FragFPGenerator.h"
#include <cstdlib>
#include <fstream>

#include <GraphMol/Subgraphs/SubgraphUtils.h>
#include <GraphMol/Subgraphs/Subgraphs.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <RDGeneral/types.h>
#include <RDGeneral/FileParseException.h>
#include <DataStructs/BitVects.h>

using namespace RDKit;

void testMols(std::vector<std::unique_ptr<ROMol>> &mols, FragFPGenerator &fpGen,
              FragCatalog &fcat) {
  int nDone = 0;
  for (auto &&mi : mols) {
    ExplicitBitVect *fp = fpGen.getFPForMol(*mi, fcat);
    switch (nDone) {
      case 0:
        CHECK(fp->getNumOnBits() == 3);
        CHECK((*fp)[0]);
        CHECK((*fp)[1]);
        CHECK((*fp)[2]);
        break;
      case 1:
        CHECK(fp->getNumOnBits() == 2);
        CHECK((*fp)[1]);
        CHECK((*fp)[3]);
        break;
      case 2:
        CHECK(fp->getNumOnBits() == 3);
        CHECK((*fp)[1]);
        CHECK((*fp)[4]);
        CHECK((*fp)[5]);
        break;
      case 3:
        CHECK(fp->getNumOnBits() == 3);
        CHECK((*fp)[1]);
        CHECK((*fp)[6]);
        CHECK((*fp)[7]);
        break;
      case 4:
        CHECK(fp->getNumOnBits() == 2);
        CHECK((*fp)[0]);
        CHECK((*fp)[8]);
        break;
      case 5:
        CHECK(fp->getNumOnBits() == 3);
        CHECK((*fp)[0]);
        CHECK((*fp)[6]);
        CHECK((*fp)[9]);
        break;
      case 6:
        CHECK(fp->getNumOnBits() == 5);
        CHECK((*fp)[0]);
        CHECK((*fp)[1]);
        CHECK((*fp)[2]);
        CHECK((*fp)[3]);
        CHECK((*fp)[10]);
        break;
    }
    delete fp;
    nDone += 1;
  }
}

void test1() {
  std::string rdbase = getenv("RDBASE");
  std::string fname = rdbase + "/Code/GraphMol/FragCatalog/test_data/mols.smi";
  std::string fgrpFile =
      rdbase + "/Code/GraphMol/FragCatalog/test_data/funcGroups.txt";
  SmilesMolSupplier suppl(fname, " ", 0, 1, false);

  auto *fparams = new FragCatParams(1, 6, fgrpFile, 1.0e-8);
  CHECK(fparams->getNumFuncGroups() == 15);
  FragCatalog fcat(fparams);
  FragCatGenerator catGen;

  std::vector<std::unique_ptr<ROMol>> mols;
  unsigned int nDone = 0;
  ROMol *m = suppl.next();
  while (m) {
    mols.push_back(std::unique_ptr<ROMol>(m));
    nDone += 1;
    catGen.addFragsFromMol(*m, &fcat);
    try {
      m = suppl.next();
    } catch (FileParseException &) {
      m = nullptr;
    }
  }
  CHECK(mols.size() == 16);
  CHECK(nDone == 16);
  int nents = fcat.getNumEntries();
  std::cerr << " " << nents << std::endl;
  CHECK(nents == 21);
  FragFPGenerator fpGen;

  ;
  testMols(mols, fpGen, fcat);
  ;

  //----------------------------------------------------------
  //  SERIALIZATION TESTS
  //----------------------------------------------------------

  // make sure we can pickle and unpickle parameter objects:
  FragCatParams newParams;
  std::string pickle = fparams->Serialize();
  newParams.initFromString(pickle);
  CHECK(newParams.getLowerFragLength() == fparams->getLowerFragLength());
  CHECK(newParams.getUpperFragLength() == fparams->getUpperFragLength());
  CHECK(newParams.getTolerance() == fparams->getTolerance());
  CHECK(newParams.getNumFuncGroups() == fparams->getNumFuncGroups());

  // make sure we can pickle and unpickle catalog entries:
  const FragCatalogEntry *fpEntry = fcat.getEntryWithIdx(0);
  auto *fpEntry2 = new FragCatalogEntry();
  fpEntry2->initFromString(fpEntry->Serialize());
  CHECK(fpEntry->getDescription() == fpEntry2->getDescription());
  CHECK(fpEntry->getOrder() == fpEntry2->getOrder());
  CHECK(fpEntry->getBitId() == fpEntry2->getBitId());
  CHECK((fpEntry2->match(fpEntry, 1e-8)));
  CHECK((fpEntry->match(fpEntry2, 1e-8)));
  delete fpEntry2;

  // test catalogs' initFromString:
  FragCatalog fcat2;
  fcat2.initFromString(fcat.Serialize());
  CHECK(fcat2.getNumEntries() == fcat.getNumEntries());
  ;
  testMols(mols, fpGen, fcat2);
  ;

  // and the pickle ctor:
  FragCatalog *fcat3 = new FragCatalog(fcat.Serialize());
  CHECK(fcat3->getNumEntries() == fcat.getNumEntries());
  ;
  testMols(mols, fpGen, *fcat3);
  ;

  //----------------------------------------------------------
  // test issue 115
  //----------------------------------------------------------
  ;
  delete fparams;
  fparams = new FragCatParams(3, 3, fgrpFile, 1.0e-8);
  CHECK(fparams->getNumFuncGroups() == 15);
  delete fcat3;
  fcat3 = new FragCatalog(fparams);
  suppl.reset();
  nDone = 0;
  while (!suppl.atEnd()) {
    nDone++;
    ROMol *m = suppl.next();
    catGen.addFragsFromMol(*m, fcat3);
    delete m;
  }
  CHECK(nDone == suppl.length());
  CHECK(fcat3->getNumEntries() == 21);
  CHECK(fcat3->getFPLength() == 10);
  for (unsigned int i = 0; i < fcat3->getFPLength(); i++) {
    CHECK(fcat3->getEntryWithBitId(i)->getOrder() == 3);
  }
  ;

  //----------------------------------------------------------
  // test issue 117
  //----------------------------------------------------------
  ;
  delete fparams;
  fparams = new FragCatParams(1, 2, fgrpFile, 1.0e-8);
  delete fcat3;
  fcat3 = new FragCatalog(fparams);
  ROMol *tmpMol = SmilesToMol("OC(N)CO");
  REQUIRE(tmpMol);
  catGen.addFragsFromMol(*tmpMol, fcat3);
  CHECK(fcat3->getNumEntries() == 1);
  // std::cout << fcat3->getEntryWithBitId(0)->getDescription() << std::endl;
  CHECK(fcat3->getEntryWithBitId(0)->getDescription() ==
              "C(<-O>)<-N>C<-O>");
  ;

  delete tmpMol;
  delete fparams;
  delete fcat3;
}

void testIssue294() {
  ;
  std::string rdbase = getenv("RDBASE");
  std::string fname = rdbase + "/Code/GraphMol/FragCatalog/test_data/mols.smi";
  std::string fgrpFile =
      rdbase + "/Code/GraphMol/FragCatalog/test_data/funcGroups.txt";
  SmilesMolSupplier suppl(fname, " ", 0, 1, false);

  auto *fparams = new FragCatParams(1, 6, fgrpFile, 1.0e-8);
  FragCatalog fcat(fparams);
  FragCatGenerator catGen;

  std::vector<std::unique_ptr<ROMol>> mols;
  ROMol *m = suppl.next();
  while (m) {
    mols.push_back(std::unique_ptr<ROMol>(m));
    catGen.addFragsFromMol(*m, &fcat);
    try {
      m = suppl.next();
    } catch (FileParseException &) {
      m = nullptr;
    }
  }
  int nents = fcat.getNumEntries();
  CHECK(nents == 21);
  FragFPGenerator fpGen;

  for (unsigned int i = 0; i < 200; i++) {
    for (auto &&mi : mols) {
      ExplicitBitVect *fp = fpGen.getFPForMol(*mi, fcat);
      delete fp;
    }
  }
  delete fparams;
  ;
}

void testWhiteSpaceInSmarts() {
  ;

  std::vector<std::string> data(
      {"          ",    // whitespace only
       "          \n",  // whitespace plus new line
       " //   initial space plus comment\nfluorine\t[F]\n"});

  std::vector<size_t> reference_sizes({0, 0, 1});

  auto reference = reference_sizes.cbegin();
  for (const auto &smarts : data) {
    std::istringstream input(smarts);
    auto groups = readFuncGroups(input);
    CHECK(groups.size() == *reference);
    ++reference;
  }
  ;
}

void testFragmentWithoutSmarts() {
  ;

  std::vector<std::string> data(
      {"//   Name	SMARTS\nnonsense\n",
       "//   Name	SMARTS\nnonsense no new line",
       "//   Name	SMARTS\nnonsense with tab\t\n"});

  for (const auto &smarts : data) {
    bool ok = false;
    std::istringstream input(smarts);
    RDKit::MOL_SPTR_VECT groups;
    try {
      groups = readFuncGroups(input);
    } catch (const Invar::Invariant &) {
      ok = true;
    }
    CHECK(ok);
    CHECK(groups.empty());
  }
  ;
}

TEST_CASE("FragCatalog test1") {

  RDLog::InitLogs();
  test1();
  testIssue294();
  testWhiteSpaceInSmarts();
  testFragmentWithoutSmarts();
}
