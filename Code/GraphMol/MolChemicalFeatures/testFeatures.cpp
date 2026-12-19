//
//  Copyright (C) 2004-2006 Rational Discovery LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>
#include <RDGeneral/test.h>
#include <fstream>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDLog.h>
#include <RDGeneral/utils.h>
#include <RDGeneral/StreamOps.h>

#include <sstream>
#include <boost/shared_ptr.hpp>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>

#include <GraphMol/MolChemicalFeatures/MolChemicalFeature.h>
#include <GraphMol/MolChemicalFeatures/MolChemicalFeatureDef.h>
#include <GraphMol/MolChemicalFeatures/MolChemicalFeatureFactory.h>
#include <GraphMol/MolChemicalFeatures/FeatureParser.h>

using namespace RDKit;

void test1() {
  ;
  ;

  std::string inLine;
  std::map<std::string, std::string> atomTypeDefs;
  atomTypeDefs.clear();
  bool ok;

  inLine = "AtomType donor [N,O]";
  Local::parseAtomType(inLine, atomTypeDefs, 0);
  CHECK(atomTypeDefs.count("{donor}"));
  CHECK(!atomTypeDefs.count("{unsaturatedDonor}"));
  CHECK((atomTypeDefs["{donor}"] == "$([N,O])"));

  // check robustness to whitespace as we expand:
  inLine = " AtomType donor\t[S]";
  Local::parseAtomType(inLine, atomTypeDefs, 0);
  CHECK(atomTypeDefs.count("{donor}"));
  CHECK(!atomTypeDefs.count("{unsaturatedDonor}"));
  CHECK((atomTypeDefs["{donor}"] == "$([N,O,$([S])])"));

  inLine = "AtomType !donor [NH0]";
  Local::parseAtomType(inLine, atomTypeDefs, 0);
  CHECK(atomTypeDefs.count("{donor}"));
  CHECK(!atomTypeDefs.count("{unsaturatedDonor}"));
  CHECK((atomTypeDefs["{donor}"] == "$([!$([NH0]);N,O,$([S])])"));

  inLine = "AtomType unsaturatedDonor [$([{donor}]!-[*])]";
  Local::parseAtomType(inLine, atomTypeDefs, 0);
  CHECK(atomTypeDefs.count("{donor}"));
  CHECK(atomTypeDefs.count("{unsaturatedDonor}"));
  CHECK((atomTypeDefs["{donor}"] == "$([!$([NH0]);N,O,$([S])])"));
  CHECK((atomTypeDefs["{unsaturatedDonor}"] ==
              "$([$([$([!$([NH0]);N,O,$([S])])]!-[*])])"));

  ok = false;
  try {
    inLine = "";
    Local::parseAtomType(inLine, atomTypeDefs, 0);
  } catch (FeatureFileParseException &fpe) {
    ok = true;
    CHECK(fpe.lineNo() == 0);
  }
  CHECK(ok);

  ok = false;
  try {
    inLine = "AtomTyped donor [N,O]";
    Local::parseAtomType(inLine, atomTypeDefs, 0);
  } catch (FeatureFileParseException &fpe) {
    ok = true;
    CHECK(fpe.lineNo() == 0);
  }
  CHECK(ok);

  ok = false;
  try {
    inLine = "AtomType";
    Local::parseAtomType(inLine, atomTypeDefs, 0);
  } catch (FeatureFileParseException &fpe) {
    ok = true;
    CHECK(fpe.lineNo() == 0);
  }
  CHECK(ok);

  ok = false;
  try {
    inLine = "AtomType donor";
    Local::parseAtomType(inLine, atomTypeDefs, 0);
  } catch (FeatureFileParseException &fpe) {
    ok = true;
    CHECK(fpe.lineNo() == 0);
  }
  CHECK(ok);

  ok = false;
  try {
    inLine = "AtomType donor [N,O";
    Local::parseAtomType(inLine, atomTypeDefs, 0);
  } catch (FeatureFileParseException &fpe) {
    ok = true;
    CHECK(fpe.lineNo() == 0);
  }
  CHECK(ok);

  ;
}

void test2() {
  ;
  ;

  std::string inText, inLine;
  std::istringstream ss;
  MolChemicalFeatureDef *featDef;
  bool ok;

  std::map<std::string, std::string> atomTypeDefs;
  atomTypeDefs["{donor}"] = "$([O,N])";

  inText =
      "DefineFeature HDonor1 [O,N]\n"
      "  Family HDONOR\n"
      "  Weights 1.0\n"
      "EndFeature\n";
  ss.clear();
  ss.str(inText);
  inLine = RDKit::getLine(ss);
  unsigned int tmpLine = 2;
  featDef = Local::parseFeatureDef(ss, inLine, tmpLine, atomTypeDefs);
  REQUIRE(featDef);
  CHECK(featDef->getFamily() == "HDONOR");
  CHECK(featDef->getType() == "HDonor1");
  CHECK((featDef->getSmarts() == "[O,N]"));
  CHECK(featDef->getNumWeights() == 1);
  CHECK_THAT(*featDef->beginWeights(), Catch::Matchers::WithinAbs(1.0, 1e-4));
  delete featDef;

  inText =
      "DefineFeature HDonor1 [{donor}]\n"
      "  Family HDONOR\n"
      "  Weights 2.0\n"
      "EndFeature\n";
  ss.clear();
  ss.str(inText);
  inLine = RDKit::getLine(ss);
  featDef = Local::parseFeatureDef(ss, inLine, tmpLine, atomTypeDefs);
  REQUIRE(featDef);
  CHECK(featDef->getFamily() == "HDONOR");
  CHECK(featDef->getType() == "HDonor1");
  CHECK((featDef->getSmarts() == "[$([O,N])]"));
  CHECK(featDef->getNumWeights() == 1);
  CHECK_THAT(*featDef->beginWeights(), Catch::Matchers::WithinAbs(1.0, 1e-4));
  delete featDef;

  inText =
      "DefineFeature HDonorPair [{donor}][{donor}]\n"
      "  Family HDONOR\n"
      "  Weights 1.0,1\n"
      "EndFeature\n";
  ss.clear();
  ss.str(inText);
  inLine = RDKit::getLine(ss);
  featDef = Local::parseFeatureDef(ss, inLine, tmpLine, atomTypeDefs);
  REQUIRE(featDef);
  CHECK(featDef->getFamily() == "HDONOR");
  CHECK(featDef->getType() == "HDonorPair");
  CHECK((featDef->getSmarts() == "[$([O,N])][$([O,N])]"));
  CHECK(featDef->getNumWeights() == 2);
  CHECK_THAT(*featDef->beginWeights(), Catch::Matchers::WithinAbs(0.5, 1e-4));
  CHECK_THAT(*++(featDef->beginWeights()), Catch::Matchers::WithinAbs(0.5, 1e-4));
  delete featDef;

  ok = false;
  inText =
      "DefineFeature HDonor1 [{donor}]\n"
      "  Family HDONOR\n"
      "  Weights 1.0\n";
  ss.clear();
  ss.str(inText);
  inLine = RDKit::getLine(ss);
  try {
    featDef = Local::parseFeatureDef(ss, inLine, tmpLine, atomTypeDefs);
  } catch (FeatureFileParseException &) {
    ok = true;
  }
  CHECK(ok);

  ok = false;
  inText =
      "DefineFeature HDonor1 [{donor}]\n"
      "EndFeature\n";
  ss.clear();
  ss.str(inText);
  inLine = RDKit::getLine(ss);
  try {
    featDef = Local::parseFeatureDef(ss, inLine, tmpLine, atomTypeDefs);
  } catch (FeatureFileParseException &) {
    ok = true;
  }
  CHECK(ok);

  ;
}

void test3() {
  ;
  ;

  // std::string pathName=getenv("RDBASE");
  // pathName +=
  // "/Code/GraphMol/MolChemicalFeatures/test_data/smallsample.feats";
  std::string inText, inLine;
  std::istringstream ss;
  int res;
  MolChemicalFeatureDef::CollectionType featureDefs;

  inText =
      "AtomType donor [N,O]\n"
      "AtomType !donor [H0]\n"
      "DefineFeature HDonor1 [{donor}]\n"
      "  Family HBondDonor\n"
      "  Weights 1.0\n"
      "EndFeature\n";
  res = parseFeatureData(inText, featureDefs);
  CHECK(!res);
  CHECK(featureDefs.size() == 1);
  CHECK(((*featureDefs.begin())->getSmarts() == "[$([!$([H0]);N,O])]"));

  ;
}

void test4() {
  ;
  ;

  ROMol *testMol;
  MatchVectType mv;
  std::string inText;
  int res;
  MolChemicalFeatureDef::CollectionType featureDefs;
  MolChemicalFeatureDef::CollectionType::const_iterator featDefIt;
  MolChemicalFeatureDef::CollectionType::value_type featDef;

  inText =
      "DefineFeature HDonor1 [N,O;!H0]\n"
      "  Family HBondDonor\n"
      "  Weights 1.0\n"
      "EndFeature\n"
      "DefineFeature HAcceptor1 [N,O]\n"
      "  Family HAcceptor\n"
      "  Weights 1.0\n"
      "EndFeature\n";
  res = parseFeatureData(inText, featureDefs);
  CHECK(!res);
  CHECK(featureDefs.size() == 2);
  featDefIt = featureDefs.begin();
  featDef = *featDefIt;
  CHECK((featDef->getSmarts() == "[N,O;!H0]"));
  CHECK(featDef->getPattern());
  CHECK(featDef->getPattern()->getNumAtoms() == 1);
  CHECK(featDef->getNumWeights() == 1);

  featDef = *(++featureDefs.begin());
  CHECK((featDef->getSmarts() == "[N,O]"));
  CHECK(featDef->getPattern());
  CHECK(featDef->getPattern()->getNumAtoms() == 1);
  CHECK(featDef->getNumWeights() == 1);

  testMol = SmilesToMol("COCN");
  REQUIRE(testMol);
  featDef = *featureDefs.begin();
  CHECK((SubstructMatch(*testMol, *featDef->getPattern(), mv)));
  CHECK(mv.size() == 1);
  CHECK(mv[0].first == 0);
  CHECK(mv[0].second == 3);
  featDef = *(++featureDefs.begin());
  CHECK((SubstructMatch(*testMol, *featDef->getPattern(), mv)));
  CHECK(mv.size() == 1);
  CHECK(mv[0].first == 0);
  CHECK((mv[0].second == 1 || mv[0].second == 3));
  delete testMol;

  ;
}

void test5() {
  ;
  ;

  ROMol *testMol;
  MatchVectType mv;
  std::string inText;
  FeatSPtrList featSPtrs;
  boost::shared_ptr<MolChemicalFeature> featSPtr;

  MolChemicalFeatureFactory *factory;

  MolChemicalFeatureDef::CollectionType::value_type featDef;

  inText =
      "DefineFeature HDonor1 [N,O;!H0]\n"
      "  Family HBondDonor\n"
      "  Weights 1.0\n"
      "EndFeature\n"
      "DefineFeature HAcceptor1 [N,O]\n"
      "  Family HBondAcceptor\n"
      "  Weights 1.0\n"
      "EndFeature\n";

  factory = buildFeatureFactory(inText);
  REQUIRE(factory);
  CHECK(factory->getNumFeatureDefs() == 2);

  testMol = SmilesToMol("COCN");
  REQUIRE(testMol);
  featDef = *factory->beginFeatureDefs();
  CHECK((SubstructMatch(*testMol, *featDef->getPattern(), mv)));
  ;
  CHECK(mv.size() == 1);
  CHECK(mv[0].first == 0);
  CHECK(mv[0].second == 3);
  featDef = *(++factory->beginFeatureDefs());
  CHECK((SubstructMatch(*testMol, *featDef->getPattern(), mv)));
  ;
  CHECK(mv.size() == 1);
  CHECK(mv[0].first == 0);
  CHECK((mv[0].second == 1 || mv[0].second == 3));

  // Test using the factory to find features:
  featSPtrs = factory->getFeaturesForMol(*testMol);
  ;
  CHECK(featSPtrs.size() == 3);
  featSPtr = *featSPtrs.begin();
  CHECK(featSPtr->getFamily() == "HBondDonor");
  CHECK(featSPtr->getType() == "HDonor1");
  featSPtr = *(++featSPtrs.begin());
  CHECK(featSPtr->getFamily() == "HBondAcceptor");
  CHECK(featSPtr->getType() == "HAcceptor1");
  featSPtr = *(++featSPtrs.begin());
  CHECK(featSPtr->getFamily() == "HBondAcceptor");
  CHECK(featSPtr->getType() == "HAcceptor1");

  // Test limiting stuff with includeOnly
  featSPtrs = factory->getFeaturesForMol(*testMol, "HBondAcceptor");
  ;
  CHECK(featSPtrs.size() == 2);
  featSPtr = *featSPtrs.begin();
  CHECK(featSPtr->getFamily() == "HBondAcceptor");
  CHECK(featSPtr->getType() == "HAcceptor1");
  featSPtr = *(++featSPtrs.begin());
  CHECK(featSPtr->getFamily() == "HBondAcceptor");
  CHECK(featSPtr->getType() == "HAcceptor1");

  featSPtrs = factory->getFeaturesForMol(*testMol, "HBondDonor");
  ;
  CHECK(featSPtrs.size() == 1);
  featSPtr = *featSPtrs.begin();
  CHECK(featSPtr->getFamily() == "HBondDonor");
  CHECK(featSPtr->getType() == "HDonor1");

  featSPtrs = factory->getFeaturesForMol(*testMol, "NotPresent");
  ;
  CHECK(featSPtrs.size() == 0);

  delete testMol;
  delete factory;

  ;
}

void test6() {
  ;
  ;

  ROMol *testMol;
  Conformer *conf;
  std::string inText;
  FeatSPtrList featSPtrs;
  boost::shared_ptr<MolChemicalFeature> featSPtr;

  MolChemicalFeatureFactory *factory;

  MolChemicalFeatureDef::CollectionType::value_type featDef;

  inText =
      "DefineFeature HDonor1 [N,O;!H0]\n"
      "  Family HBondDonor\n"
      "  Weights 1.0\n"
      "EndFeature\n"
      "DefineFeature Carboxyl1 C(=O)[O;H1,-]\n"
      "  Family ZnBinder\n"
      "  Weights 1.0,1.0,1.0\n"
      "EndFeature\n";

  factory = buildFeatureFactory(inText);
  REQUIRE(factory);
  CHECK(factory->getNumFeatureDefs() == 2);

  testMol = SmilesToMol("C(=O)O");
  REQUIRE(testMol);
  conf = new Conformer(3);
  testMol->addConformer(conf);
  conf->setAtomPos(0, RDGeom::Point3D(0, 0, 0.0));
  conf->setAtomPos(1, RDGeom::Point3D(1.2, 0, 0.0));
  conf->setAtomPos(2, RDGeom::Point3D(0, 1.5, 0.0));

  featSPtrs = factory->getFeaturesForMol(*testMol);
  CHECK(featSPtrs.size() == 2);
  featSPtr = *featSPtrs.begin();
  CHECK(featSPtr->getFamily() == "HBondDonor");
  CHECK(featSPtr->getType() == "HDonor1");
  CHECK_THAT(featSPtr->getPos().x, Catch::Matchers::WithinAbs(0.0, 1e-4));
  CHECK_THAT(featSPtr->getPos().y, Catch::Matchers::WithinAbs(1.5, 1e-4));
  CHECK_THAT(featSPtr->getPos().z, Catch::Matchers::WithinAbs(0.0, 1e-4));

  featSPtr = *(++featSPtrs.begin());
  CHECK(featSPtr->getFamily() == "ZnBinder");
  CHECK(featSPtr->getType() == "Carboxyl1");
  CHECK_THAT(featSPtr->getPos().x, Catch::Matchers::WithinAbs(0.4, 1e-4));
  CHECK_THAT(featSPtr->getPos().y, Catch::Matchers::WithinAbs(0.5, 1e-4));
  CHECK_THAT(featSPtr->getPos().z, Catch::Matchers::WithinAbs(0.0, 1e-4));
  delete testMol;

  delete factory;

  ;
}

void test7() {
  ;
  ;

  std::string rdbase = getenv("RDBASE");
  std::string fName =
      rdbase + "/Code/GraphMol/MolChemicalFeatures/test_data/featDef.txt";

  MolChemicalFeatureFactory *factory;
  MolChemicalFeatureDef::CollectionType::const_iterator featDefIt;
  MolChemicalFeatureDef::CollectionType::value_type featDef;

  std::ifstream inStream(fName.c_str());
  CHECK(inStream.is_open());

  auto &instrm = static_cast<std::istream &>(inStream);
  factory = buildFeatureFactory(instrm);
  REQUIRE(factory);
  CHECK(factory->getNumFeatureDefs() == 2);
  featDefIt = factory->beginFeatureDefs();
  featDef = *featDefIt;
  CHECK(featDef->getFamily() == "HBondDonor");

  featDefIt++;
  featDef = *featDefIt;
  CHECK(featDefIt != factory->endFeatureDefs());
  CHECK(featDef->getFamily() == "HBondAcceptor");

  featDefIt++;
  CHECK(featDefIt == factory->endFeatureDefs());

  delete (factory);

  ;
}

void testIssue224() {
  ;
  ;

  std::string inText, inLine;
  std::istringstream ss;
  MolChemicalFeatureDef *featDef;

  std::map<std::string, std::string> atomTypeDefs;
  atomTypeDefs["{donor}"] = "$([O,N])";

  inText =
      "\n"
      "DefineFeature HDonor1 [O,N]\n"
      "  Family HDONOR\n"
      "  Weights 1.0\n"
      "EndFeature\n";
  ss.clear();
  ss.str(inText);
  inLine = RDKit::getLine(ss);
  unsigned int tmpLine = 2;
  featDef = Local::parseFeatureDef(ss, inLine, tmpLine, atomTypeDefs);
  REQUIRE(featDef);
  CHECK(featDef->getFamily() == "HDONOR");
  CHECK(featDef->getType() == "HDonor1");
  CHECK((featDef->getSmarts() == "[O,N]"));
  CHECK(featDef->getNumWeights() == 1);
  CHECK_THAT(*featDef->beginWeights(), Catch::Matchers::WithinAbs(1.0, 1e-4));
  delete featDef;

  inText =
      "\n"
      "# comment, ignore me\n"
      "DefineFeature HDonor1 [O,N]\n"
      " \n"
      "  Family HDONOR\n"
      " \n"
      "# comment, ignore me\n"
      "  Weights 1.0\n"
      "# comment, ignore me\n"
      "EndFeature\n";
  ss.clear();
  ss.str(inText);
  inLine = RDKit::getLine(ss);
  featDef = Local::parseFeatureDef(ss, inLine, tmpLine, atomTypeDefs);
  REQUIRE(featDef);
  CHECK(featDef->getFamily() == "HDONOR");
  CHECK(featDef->getType() == "HDonor1");
  CHECK((featDef->getSmarts() == "[O,N]"));
  CHECK(featDef->getNumWeights() == 1);
  CHECK_THAT(*featDef->beginWeights(), Catch::Matchers::WithinAbs(1.0, 1e-4));
  delete featDef;

  // repeat those tests using some continuation lines
  // (Issue 346):
  inText =
      "\n"
      "# comment, ignore me\n"
      "DefineFeature HDonor1 \\\n"
      "  [O,N]\n"
      "  Family HDONOR\n"
      " \n"
      "# comment, ignore me\n"
      "  Weights 1.0\n"
      "# comment, ignore me\n"
      "EndFeature\n";
  ss.clear();
  ss.str(inText);
  inLine = RDKit::getLine(ss);
  featDef = Local::parseFeatureDef(ss, inLine, tmpLine, atomTypeDefs);
  REQUIRE(featDef);
  CHECK(featDef->getFamily() == "HDONOR");
  CHECK(featDef->getType() == "HDonor1");
  CHECK((featDef->getSmarts() == "[O,N]"));
  CHECK(featDef->getNumWeights() == 1);
  CHECK_THAT(*featDef->beginWeights(), Catch::Matchers::WithinAbs(1.0, 1e-4));
  delete featDef;

  inText =
      "\n"
      "# comment, ignore me\n"
      "DefineFeature HDonor1 \\\n"
      "# comment, ignore me\n"
      "  [O,N]\n"
      "  Family \\\n"
      "\tHDONOR\n"
      "# comment, ignore me\n"
      "  Weights \\\n"
      "1.0\n"
      "# comment, ignore me\n"
      "EndFeature\n";
  ss.clear();
  ss.str(inText);
  inLine = RDKit::getLine(ss);
  featDef = Local::parseFeatureDef(ss, inLine, tmpLine, atomTypeDefs);
  REQUIRE(featDef);
  CHECK(featDef->getFamily() == "HDONOR");
  CHECK(featDef->getType() == "HDonor1");
  CHECK((featDef->getSmarts() == "[O,N]"));
  CHECK(featDef->getNumWeights() == 1);
  CHECK_THAT(*featDef->beginWeights(), Catch::Matchers::WithinAbs(1.0, 1e-4));
  delete featDef;

  ;
}

void testIssue225() {
  ;
  ;

  MatchVectType mv;
  std::string inText;
  int res;
  MolChemicalFeatureDef::CollectionType featureDefs;
  MolChemicalFeatureDef::CollectionType::const_iterator featDefIt;
  MolChemicalFeatureDef::CollectionType::value_type featDef;

  inText =
      "DefineFeature HDonor1 [N,O;!H0]\n"
      "  Family HBondDonor\n"
      "  Weights 1.0\n"
      "EndFeature\n"
      "\n"
      "DefineFeature HAcceptor1 [N,O]\n"
      "  Family HAcceptor\n"
      "  Weights 1.0\n"
      "EndFeature\n";
  res = parseFeatureData(inText, featureDefs);
  CHECK(!res);
  CHECK(featureDefs.size() == 2);
  featDefIt = featureDefs.begin();
  featDef = *featDefIt;
  CHECK((featDef->getSmarts() == "[N,O;!H0]"));
  CHECK(featDef->getPattern());
  CHECK(featDef->getPattern()->getNumAtoms() == 1);
  CHECK(featDef->getNumWeights() == 1);

  featDef = *(++featureDefs.begin());
  CHECK((featDef->getSmarts() == "[N,O]"));
  CHECK(featDef->getPattern());
  CHECK(featDef->getPattern()->getNumAtoms() == 1);
  CHECK(featDef->getNumWeights() == 1);

  ;
}

void testIssue346() {
  ;
  ;

  std::string rdbase = getenv("RDBASE");
  std::string fName =
      rdbase + "/Code/GraphMol/MolChemicalFeatures/test_data/featDef2.txt";

  MolChemicalFeatureFactory *factory;
  MolChemicalFeatureDef::CollectionType::const_iterator featDefIt;
  MolChemicalFeatureDef::CollectionType::value_type featDef;

  std::ifstream inStream(fName.c_str());
  CHECK(inStream.is_open());

  auto &instrm = static_cast<std::istream &>(inStream);
  factory = buildFeatureFactory(instrm);
  REQUIRE(factory);
  CHECK(factory->getNumFeatureDefs() == 2);
  featDefIt = factory->beginFeatureDefs();
  featDef = *featDefIt;
  CHECK(featDef->getFamily() == "HBondDonor");

  featDefIt++;
  featDef = *featDefIt;
  CHECK(featDefIt != factory->endFeatureDefs());
  CHECK(featDef->getFamily() == "HBondAcceptor");

  featDefIt++;
  CHECK(featDefIt == factory->endFeatureDefs());

  delete (factory);

  ;
}

void testIssue347() {
  ;
  ;

  ROMol *testMol;
  MolChemicalFeatureFactory *factory;
  MolChemicalFeatureDef::CollectionType::const_iterator featDefIt;
  MolChemicalFeatureDef::CollectionType::value_type featDef;
  FeatSPtrList featSPtrs;
  boost::shared_ptr<MolChemicalFeature> featSPtr;

  std::string fdef;

  fdef =
      "DefineFeature CTriplet [C][C][C]\n"
      "  Family LumpedHydrophobe\n"
      "  Weights 1.0,1.0,1.0\n"
      "EndFeature\n"
      "DefineFeature CPair [C][C]\n"
      "  Family LumpedHydrophobe\n"
      "  Weights 1.0,1.0\n"
      "EndFeature\n";
  factory = buildFeatureFactory(fdef);
  REQUIRE(factory);
  CHECK(factory->getNumFeatureDefs() == 2);
  featDefIt = factory->beginFeatureDefs();
  featDef = *featDefIt;
  CHECK(featDef->getFamily() == "LumpedHydrophobe");

  featDefIt++;
  featDef = *featDefIt;
  CHECK(featDef->getFamily() == "LumpedHydrophobe");

  featDefIt++;
  CHECK(featDefIt == factory->endFeatureDefs());

  testMol = SmilesToMol("CCC");
  REQUIRE(testMol);
  featSPtrs = factory->getFeaturesForMol(*testMol);
  CHECK(featSPtrs.size() == 1);
  featSPtr = *featSPtrs.begin();
  CHECK(featSPtr->getFamily() == "LumpedHydrophobe");
  CHECK(featSPtr->getType() == "CTriplet");

  delete factory;
  // now reverse the order and we should get two matches:
  fdef =
      "DefineFeature CPair [C][C]\n"
      "  Family LumpedHydrophobe\n"
      "  Weights 1.0,1.0\n"
      "EndFeature\n"
      "DefineFeature CTriplet [C][C][C]\n"
      "  Family LumpedHydrophobe\n"
      "  Weights 1.0,1.0,1.0\n"
      "EndFeature\n";
  factory = buildFeatureFactory(fdef);
  REQUIRE(factory);
  CHECK(factory->getNumFeatureDefs() == 2);
  featDefIt = factory->beginFeatureDefs();
  featDef = *featDefIt;
  CHECK(featDef->getFamily() == "LumpedHydrophobe");

  featDefIt++;
  featDef = *featDefIt;
  CHECK(featDef->getFamily() == "LumpedHydrophobe");

  featDefIt++;
  CHECK(featDefIt == factory->endFeatureDefs());
  featSPtrs = factory->getFeaturesForMol(*testMol);
  CHECK(featSPtrs.size() == 3);

  featSPtr = *featSPtrs.begin();
  CHECK(featSPtr->getFamily() == "LumpedHydrophobe");
  CHECK(featSPtr->getType() == "CPair");

  featSPtr = *(++featSPtrs.begin());
  CHECK(featSPtr->getFamily() == "LumpedHydrophobe");
  CHECK(featSPtr->getType() == "CPair");

  featSPtr = *(++ ++featSPtrs.begin());
  CHECK(featSPtr->getFamily() == "LumpedHydrophobe");
  CHECK(featSPtr->getType() == "CTriplet");

  delete factory;
  delete testMol;

  ;
}

void testIssue348() {
  ;
  ;

  MatchVectType mv;
  std::string inText;
  int res;
  (void)res;  // unused in any test
  MolChemicalFeatureDef::CollectionType featureDefs;
  MolChemicalFeatureDef::CollectionType::const_iterator featDefIt;
  MolChemicalFeatureDef::CollectionType::value_type featDef;

  inText =
      "DefineFeature CTriplet \\\n"
      "[C][C][C]\n"
      "  Family LumpedHydrophobe\n"
      "  Weights 1.0,1.0,1.0\n"
      "EndFeature\n"
      "DefineFeature CTriplet [C[C]\n"
      "  Family LumpedHydrophobe\n"
      "  Weights 1.0,1.0\n"
      "EndFeature\n";

  bool ok;
  try {
    res = parseFeatureData(inText, featureDefs);
    ok = false;
  } catch (FeatureFileParseException &fpe) {
    ok = true;
    CHECK(fpe.lineNo() == 6);
  }
  CHECK(ok);
}

void testNestedAtomTypes() {
  ;
  ;

  MatchVectType mv;
  std::string inText;
  int res;
  MolChemicalFeatureDef::CollectionType featureDefs;
  MolChemicalFeatureDef::CollectionType::const_iterator featDefIt;
  MolChemicalFeatureDef::CollectionType::value_type featDef;

  inText =
      "AtomType Carbon_NonPolar [C;!$(C=[O,N,P,S]);!$(C#N)]\n"
      "AtomType Hphobe [{Carbon_NonPolar},c]\n"
      "AtomType RingHphobe [{Hphobe};R]\n"
      "DefineFeature HP1 [{RingHphobe}]\n"
      "  Family Hydrophobe\n"
      "  Weights 1.0\n"
      "EndFeature\n";

  res = parseFeatureData(inText, featureDefs);
  CHECK(!res);
  CHECK(featureDefs.size() == 1);
  std::cerr << (*featureDefs.begin())->getSmarts() << std::endl;
}

void testGithub252() {
  ;
  ;
  ;

  ROMol *testMol;
  MolChemicalFeatureFactory *factory;
  FeatSPtrList featSPtrs;
  boost::shared_ptr<MolChemicalFeature> featSPtr;

  std::string fdef =
      "DefineFeature CTriplet [C][C][C]\n"
      "  Family LumpedHydrophobe\n"
      "  Weights 1.0,1.0,1.0\n"
      "EndFeature\n"
      "DefineFeature CPair [C][C]\n"
      "  Family LumpedHydrophobe\n"
      "  Weights 1.0,1.0\n"
      "EndFeature\n";
  factory = buildFeatureFactory(fdef);
  REQUIRE(factory);
  CHECK(factory->getNumFeatureDefs() == 2);
  testMol = SmilesToMol("CCC");
  REQUIRE(testMol);
  featSPtrs = factory->getFeaturesForMol(*testMol);
  CHECK(featSPtrs.size() == 1);
  featSPtr = *featSPtrs.begin();
  CHECK(featSPtr->getFamily() == "LumpedHydrophobe");
  bool ok = false;
  try {
    featSPtr->getPos();
  } catch (const Invar::Invariant &) {
    ok = true;
  }

  delete factory;
  delete testMol;

  CHECK(ok);
  ;
}

void testGithub2077() {
  ;
  ;

  ROMol *testMol;
  Conformer *conf;
  std::string inText;
  FeatSPtrList featSPtrs;
  boost::shared_ptr<MolChemicalFeature> featSPtr;

  MolChemicalFeatureFactory *factory;

  MolChemicalFeatureDef::CollectionType::value_type featDef;

  inText =
      "DefineFeature HDonor1 [N,O;!H0]\n"
      "  Family HBondDonor\n"
      "  Weights 1.0\n"
      "EndFeature\n"
      "DefineFeature Carboxyl1 C(=O)[O;H1,-]\n"
      "  Family ZnBinder\n"
      "  Weights 1.0,1.0,1.0\n"
      "EndFeature\n";

  factory = buildFeatureFactory(inText);
  REQUIRE(factory);
  CHECK(factory->getNumFeatureDefs() == 2);

  testMol = SmilesToMol("C(=O)O");
  REQUIRE(testMol);
  conf = new Conformer(3);
  testMol->addConformer(conf, true);
  conf->setAtomPos(0, RDGeom::Point3D(0, 0, 0.0));
  conf->setAtomPos(1, RDGeom::Point3D(1.2, 0, 0.0));
  conf->setAtomPos(2, RDGeom::Point3D(0, 1.5, 0.0));

  conf = new Conformer(3);
  testMol->addConformer(conf, true);
  conf->setAtomPos(0, RDGeom::Point3D(1, 0, 0.0));
  conf->setAtomPos(1, RDGeom::Point3D(2.2, 0, 0.0));
  conf->setAtomPos(2, RDGeom::Point3D(1, 1.5, 0.0));

  {
    featSPtrs = factory->getFeaturesForMol(*testMol);
    CHECK(featSPtrs.size() == 2);
    featSPtr = *featSPtrs.begin();
    CHECK(featSPtr->getActiveConformer() == -1);
    CHECK(featSPtr->getFamily() == "HBondDonor");
    CHECK(featSPtr->getType() == "HDonor1");
    CHECK_THAT(featSPtr->getPos().x, Catch::Matchers::WithinAbs(0.0, 1e-4));
    CHECK_THAT(featSPtr->getPos().y, Catch::Matchers::WithinAbs(1.5, 1e-4));
    CHECK_THAT(featSPtr->getPos().z, Catch::Matchers::WithinAbs(0.0, 1e-4));
  }
  {
    featSPtrs = factory->getFeaturesForMol(*testMol, "", 1);
    CHECK(featSPtrs.size() == 2);
    featSPtr = *featSPtrs.begin();
    CHECK(featSPtr->getActiveConformer() == 1);
    CHECK(featSPtr->getFamily() == "HBondDonor");
    CHECK(featSPtr->getType() == "HDonor1");
    CHECK_THAT(featSPtr->getPos().x, Catch::Matchers::WithinAbs(1.0, 1e-4));
    CHECK_THAT(featSPtr->getPos().y, Catch::Matchers::WithinAbs(1.5, 1e-4));
    CHECK_THAT(featSPtr->getPos().z, Catch::Matchers::WithinAbs(0.0, 1e-4));
  }
  delete testMol;

  delete factory;

  ;
}
//-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
//
//-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
TEST_CASE("MolChemicalFeatures testFeatures") {

  RDLog::InitLogs();
#if 1
  test1();
  test2();
  test3();
  test4();
  test5();
  test6();
  test7();
  testIssue224();
  testIssue225();
  testIssue346();
  testIssue347();
  testIssue348();
#endif
  testNestedAtomTypes();
  testGithub252();
  testGithub2077();
}
