//
//  Copyright (C) 2006-2021 Greg Landrum
//
#include <catch2/catch_all.hpp>
#include <RDGeneral/test.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RDKitQueries.h>
#include <RDGeneral/RDLog.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>

#include "MolCatalog.h"
#include "MolCatalogEntry.h"
#include "MolCatalogParams.h"

#include <cstdlib>
#include <fstream>

#include <GraphMol/FileParsers/MolSupplier.h>
#include <RDGeneral/types.h>
#include <RDGeneral/FileParseException.h>
#include <DataStructs/BitVects.h>

using namespace RDKit;

void test1() {
  ;

  // MolCatalogParams are currently unused, so testing is easy:
  auto *mparams = new MolCatalogParams();
  std::string pkl = mparams->Serialize();
  CHECK(pkl.empty());

  auto *mcat = new MolCatalog(mparams);
  delete mparams;

  CHECK(mcat->getNumEntries() == 0);
  CHECK(mcat->getFPLength() == 0);

  MolCatalogEntry *entry;
  std::string smi;
  RWMol *mol;

  mol = SmilesToMol("c1ccc(O)cc1C(=O)O");
  entry = new MolCatalogEntry(mol);
  CHECK(entry->getMol() == mol);
  entry->setDescription("top");
  CHECK(entry->getDescription() == "top");
  entry->setOrder(0);
  CHECK(entry->getOrder() == 0);

  mcat->addEntry(entry);
  CHECK(mcat->getNumEntries() == 1);
  CHECK(mcat->getFPLength() == 1);
  CHECK(mcat->getEntryWithBitId(0) == entry);

  mol = SmilesToMol("O");
  entry = new MolCatalogEntry(mol);
  entry->setDescription("child1");
  entry->setOrder(1);
  mcat->addEntry(entry);

  mol = SmilesToMol("C(=O)O");
  entry = new MolCatalogEntry(mol);
  entry->setDescription("child2");
  entry->setOrder(1);
  mcat->addEntry(entry);

  CHECK(mcat->getNumEntries() == 3);
  CHECK(mcat->getFPLength() == 3);

  CHECK(mcat->getEntryWithIdx(mcat->getIdOfEntryWithBitId(0))->getBitId() == 0);
  CHECK(mcat->getEntryWithIdx(mcat->getIdOfEntryWithBitId(2))->getBitId() == 2);
  CHECK(mcat->getEntryWithBitId(0)->getMol()->getNumAtoms() == 10);
  CHECK(mcat->getEntryWithBitId(1)->getMol()->getNumAtoms() == 1);
  CHECK(mcat->getEntryWithBitId(2)->getMol()->getNumAtoms() == 3);

  CHECK(mcat->getDownEntryList(0).size() == 0);
  CHECK(mcat->getDownEntryList(1).size() == 0);
  CHECK(mcat->getDownEntryList(2).size() == 0);

  CHECK(mcat->getEntriesOfOrder(0).size() == 1);
  CHECK(mcat->getEntriesOfOrder(1).size() == 2);
  CHECK(mcat->getEntriesOfOrder(2).size() == 0);

  mcat->addEdge(0, 1);
  mcat->addEdge(0, 2);

  CHECK(mcat->getDownEntryList(0).size() == 2);
  CHECK(mcat->getDownEntryList(1).size() == 0);
  CHECK(mcat->getDownEntryList(2).size() == 0);

  CHECK(mcat->getEntriesOfOrder(0).size() == 1);
  CHECK(mcat->getEntriesOfOrder(1).size() == 2);
  CHECK(mcat->getEntriesOfOrder(2).size() == 0);

  pkl = mcat->Serialize();
  delete mcat;

  mcat = new MolCatalog(pkl);
  CHECK(mcat->getNumEntries() == 3);
  CHECK(mcat->getFPLength() == 3);
  CHECK(mcat->getDownEntryList(0).size() == 2);
  CHECK(mcat->getDownEntryList(1).size() == 0);
  CHECK(mcat->getDownEntryList(2).size() == 0);

  CHECK(mcat->getEntriesOfOrder(0).size() == 1);
  CHECK(mcat->getEntriesOfOrder(1).size() == 2);
  CHECK(mcat->getEntriesOfOrder(2).size() == 0);

  CHECK(mcat->getEntryWithBitId(0)->getMol()->getNumAtoms() == 10);
  CHECK(mcat->getEntryWithBitId(1)->getMol()->getNumAtoms() == 1);
  CHECK(mcat->getEntryWithBitId(2)->getMol()->getNumAtoms() == 3);

  delete mcat;

  ;
}

TEST_CASE("MolCatalog test1") {

  RDLog::InitLogs();
  test1();
}
