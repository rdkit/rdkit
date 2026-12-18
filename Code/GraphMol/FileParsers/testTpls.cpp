//
//  Copyright (C) 2007 Greg Landrum
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <catch2/catch_all.hpp>
#include <RDGeneral/RDLog.h>
#include <GraphMol/RDKitBase.h>
#include "FileParsers.h"
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>

#include <string>

using namespace RDKit;

void test1() {

  std::string rdbase = getenv("RDBASE");
  std::string fName = rdbase + "/Code/GraphMol/FileParsers/test_data/cmpd2.tpl";
  RWMol *m;
  Conformer conf;
  std::string propVal;

  m = TPLFileToMol(fName);
  REQUIRE(m);
  CHECK(m->getNumAtoms() == 12);
  CHECK(m->getNumBonds() == 12);
  CHECK(m->getNumConformers() == 2);
  CHECK(m->hasProp(common_properties::_Name));
  m->getProp(common_properties::_Name, propVal);
  CHECK(propVal == "compound 2");
  CHECK(m->hasProp("Conf_1_Name"));
  m->getProp("Conf_1_Name", propVal);
  CHECK(propVal == "conf 1");

  conf = m->getConformer(0);
  CHECK_THAT(conf.getAtomPos(0).x, Catch::Matchers::WithinAbs(-1.02, 1e-4));
  CHECK_THAT(conf.getAtomPos(0).y, Catch::Matchers::WithinAbs(0.96, 1e-4));
  CHECK_THAT(conf.getAtomPos(0).z, Catch::Matchers::WithinAbs(-0.04, 1e-4));

  conf = m->getConformer(1);
  CHECK_THAT(conf.getAtomPos(0).x, Catch::Matchers::WithinAbs(-2.02, 1e-4));
  CHECK_THAT(conf.getAtomPos(0).y, Catch::Matchers::WithinAbs(0.96, 1e-4));
  CHECK_THAT(conf.getAtomPos(0).z, Catch::Matchers::WithinAbs(-0.04, 1e-4));

  delete m;
  m = TPLFileToMol(fName, true, true);
  REQUIRE(m);
  CHECK(m->getNumAtoms() == 12);
  CHECK(m->getNumBonds() == 12);
  CHECK(m->getNumConformers() == 1);
  conf = m->getConformer(0);
  CHECK_THAT(conf.getAtomPos(0).x, Catch::Matchers::WithinAbs(-1.02, 1e-4));
  CHECK_THAT(conf.getAtomPos(0).y, Catch::Matchers::WithinAbs(0.96, 1e-4));
  CHECK_THAT(conf.getAtomPos(0).z, Catch::Matchers::WithinAbs(-0.04, 1e-4));

  delete m;
}

void test2() {

  std::string rdbase = getenv("RDBASE");
  std::string fName = rdbase + "/Code/GraphMol/FileParsers/test_data/cmpd1.tpl";
  RWMol *m, *m2;
  Conformer conf;
  std::string propVal;

  m = TPLFileToMol(fName, true, true);
  REQUIRE(m);
  CHECK(m->getNumAtoms() == 18);
  CHECK(m->getNumBonds() == 18);
  CHECK(m->getNumConformers() == 9);
  CHECK(m->hasProp(common_properties::_Name));
  m->getProp(common_properties::_Name, propVal);
  CHECK(propVal == "compound 1");
  CHECK(m->hasProp("Conf_1_Name"));
  m->getProp("Conf_1_Name", propVal);
  CHECK(propVal == "conf9");

  std::stringstream strm;
  strm << MolToTPLText(*m, "TPLCharge");

  unsigned int line;
  m2 = TPLDataStreamToMol(&strm, line);
  REQUIRE(m2);
  CHECK(m2->getNumAtoms() == 18);
  CHECK(m2->getNumBonds() == 18);
  CHECK(m2->getNumConformers() == 9);
  CHECK(m2->hasProp(common_properties::_Name));
  m2->getProp(common_properties::_Name, propVal);
  CHECK(propVal == "compound 1");
  CHECK(m2->hasProp("Conf_1_Name"));
  m2->getProp("Conf_1_Name", propVal);
  CHECK(propVal == "conformer_1");

  std::stringstream strm2;
  strm2 << MolToTPLText(*m, "TPLCharge", true);

  delete m2;
  m2 = TPLDataStreamToMol(&strm2, line, true, true);
  REQUIRE(m2);
  CHECK(m2->getNumAtoms() == 18);
  CHECK(m2->getNumBonds() == 18);
  CHECK(m2->getNumConformers() == 8);
  CHECK(m2->hasProp(common_properties::_Name));
  m2->getProp(common_properties::_Name, propVal);
  CHECK(propVal == "compound 1");
  CHECK(m2->hasProp("Conf_1_Name"));
  m2->getProp("Conf_1_Name", propVal);
  CHECK(propVal == "conformer_1");

  delete m;
  delete m2;
}

TEST_CASE("TPL parsing and writing") {
  RDLog::InitLogs();
  test1();
  test2();
}
