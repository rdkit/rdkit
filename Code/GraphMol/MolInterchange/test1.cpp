//
//  Copyright (C) 2018-2025 Greg Landrum and other RDKit contributors
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>
#include <RDGeneral/test.h>
#include <GraphMol/test_fixtures.h>
#include <RDGeneral/RDLog.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/MolInterchange/MolInterchange.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <RDGeneral/FileParseException.h>
#include <RDGeneral/BadFileException.h>
#include <RDGeneral/LocaleSwitcher.h>
#include <clocale>
#include <cstdlib>
#include <chrono>

#include <string>
#include <fstream>

using namespace RDKit;

void test1() {
  ;

  std::string rdbase = getenv("RDBASE");
  {
    std::string fName =
        rdbase + "/Code/GraphMol/MolInterchange/test_data/test1.json";
    std::ifstream inStream(fName);
    if (!inStream || (inStream.bad())) {
      std::ostringstream errout;
      errout << "Bad input file " << fName;
      throw BadFileException(errout.str());
    }

    auto mols = MolInterchange::JSONDataStreamToMols(&inStream);
    CHECK(mols.size() == 1);
    auto m = mols[0].get();
    REQUIRE(m);
    // m->debugMol(std::cerr);
    CHECK(m->getNumAtoms() == 15);
    CHECK(m->getNumBonds() == 15);
    CHECK(m->getAtomWithIdx(0)->getIsAromatic());
    CHECK(m->getAtomWithIdx(13)->getFormalCharge() == 1);
    CHECK(m->getAtomWithIdx(12)->getChiralTag() ==
                Atom::CHI_TETRAHEDRAL_CCW);
    CHECK((m->getBondBetweenAtoms(10, 11)));
    CHECK((m->getBondBetweenAtoms(10, 11)->getBondType() == Bond::DOUBLE));
    CHECK((m->getBondBetweenAtoms(10, 11)->getStereo() == Bond::STEREOCIS));
    CHECK((m->getBondBetweenAtoms(0, 1)));
    CHECK((m->getBondBetweenAtoms(0, 1)->getIsAromatic()));
    CHECK(m->getNumConformers() == 0);
    CHECK(m->getProp<std::string>(common_properties::_Name) ==
                std::string("example 1"));
    CHECK(m->hasProp("prop1"));
    CHECK(m->getProp<int>("prop1") == 1);
    CHECK(m->hasProp("prop2"));
    CHECK_THAT(m->getProp<double>("prop2"), Catch::Matchers::WithinAbs(3.14, 1e-4));
    CHECK(m->hasProp("prop3"));
    CHECK(m->getProp<std::string>("prop3") == "foo");
    CHECK(m->getRingInfo()->isInitialized());
    CHECK(m->getRingInfo()->atomRings().size() == 1);
    CHECK(m->getRingInfo()->atomRings()[0].size() == 6);
  }
  {
    std::string fName =
        rdbase + "/Code/GraphMol/MolInterchange/test_data/test2.json";
    std::ifstream inStream(fName);
    if (!inStream || (inStream.bad())) {
      std::ostringstream errout;
      errout << "Bad input file " << fName;
      throw BadFileException(errout.str());
    }

    auto mols = MolInterchange::JSONDataStreamToMols(&inStream);
    CHECK(mols.size() == 1);
    auto m = mols[0].get();
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 6);
    CHECK(m->getNumBonds() == 5);
    CHECK(m->getAtomWithIdx(1)->getChiralTag() ==
                Atom::CHI_TETRAHEDRAL_CW);
    CHECK(m->getNumConformers() == 2);
    CHECK(!m->getConformer(0).is3D());
    CHECK(m->getConformer(1).is3D());
    CHECK(m->getProp<std::string>(common_properties::_Name) ==
                std::string("example 2"));
    CHECK(m->getAtomWithIdx(1)->getIsotope() == 0);
    CHECK(m->getAtomWithIdx(2)->getIsotope() == 35);
    CHECK(m->getAtomWithIdx(0)->hasProp(common_properties::_GasteigerCharge));
    CHECK_THAT(m->getAtomWithIdx(0)->getProp<double>(
                        common_properties::_GasteigerCharge), Catch::Matchers::WithinAbs(-0.352, 1e-4));
  }

  {
    std::string json =
        "{\"commonchem\": {\"version\": 10 },"
        " \"defaults\": {\"atom\": {\"chg\": 0, \"impHs\": 0, "
        "\"stereo\": \"unspecified\", \"nrad\": 0, \"z\": 6}, "
        "\"bond\": {\"bo\": 1, \"stereo\": \"unspecified\", "
        "\"stereoAtoms\": []}}, \"molecules\": [{\"name\": \"no name\", "
        "\"atoms\": [{\"z\": 6, \"impHs\": 2}, {\"z\": 8}, {\"z\": 26}], "
        "\"bonds\": [{\"atoms\": [0, 1], \"bo\": 2}, {\"atoms\": [1, 2], "
        "\"bo\": 0}], \"extensions\": [{\"formatVersion\": 1, "
        "\"name\": \"rdkitRepresentation\", \"formatVersion\": 1,"
        "\"toolkitVersion\": \"2018.03.1.dev1\", "
        "\"aromaticAtoms\": [], \"aromaticBonds\": [], \"cipRanks\": [0, 1, "
        "2], \"cipCodes\": [], \"atomRings\": []}]}]}";
    auto mols = MolInterchange::JSONDataToMols(json);
    CHECK(mols.size() == 1);
    auto m = mols[0].get();
    REQUIRE(m);
    CHECK((m->getBondBetweenAtoms(1, 2)));
    CHECK((m->getBondBetweenAtoms(1, 2)->getBondType() == Bond::ZERO));
  }

  {
    std::string json =
        "{\"commonchem\":{\"version\":10 },"
        "\"defaults\":{\"atom\":{\"z\":6,\"impHs\":3,\"chg\":0,\"nRad\":0,"
        "\"isotope\":0,"
        "\"stereo\":\"unspecified\"},\"bond\":{\"bo\":1,\"stereo\":"
        "\"unspecified\"}},"
        "\"molecules\":[{\"name\":\"mol1 "
        "name\",\"atoms\":[{},{}],\"bonds\":[{\"bo\":1, \"atoms\":[0, 1]}]}]}";
    auto mols = MolInterchange::JSONDataToMols(json);
    CHECK(mols.size() == 1);
    auto m = mols[0].get();
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 2);
    CHECK((m->getBondBetweenAtoms(0, 1)));
  }

  ;
}

void roundtripSmi(const char *smi) {
  std::unique_ptr<RWMol> mol(SmilesToMol(smi));
  REQUIRE(mol);
  mol->setProp("_Name", "test mol");
  auto json = MolInterchange::MolToJSONData(*mol);
  std::cerr << json << std::endl;
  std::string smi1 = MolToSmiles(*mol);
  auto newMols = MolInterchange::JSONDataToMols(json);
  CHECK(newMols.size() == 1);
  std::string smi2 = MolToSmiles(*newMols[0]);
  if (smi1 != smi2) {
    mol->debugMol(std::cerr);
    newMols[0]->debugMol(std::cerr);
    std::cerr << "smi1: " << smi1 << std::endl;
    std::cerr << "smi2: " << smi2 << std::endl;
  }
  CHECK(smi1 == smi2);
}

void test2() {
  ;
  {
    std::unique_ptr<RWMol> mol(SmilesToMol("CC"));
    REQUIRE(mol);
    mol->setProp("_Name", "mol1 name");
    auto json = MolInterchange::MolToJSONData(*mol);
    std::cerr << json << std::endl;
  }
  roundtripSmi("F[C@@](Cl)(O)C");
  roundtripSmi("c1ccccc1");
  roundtripSmi("CCC1=C(N)C=C(C)N=C1");
  ;
}

void test3() {
  ;
  std::string rdbase = getenv("RDBASE");
  {
    std::string fName =
        rdbase + "/Code/GraphMol/MolInterchange/test_data/test2.json";
    std::ifstream inStream(fName);
    auto mols = MolInterchange::JSONDataStreamToMols(&inStream);
    CHECK(mols.size() == 1);
    CHECK(mols[0]->getNumConformers() == 2);
    CHECK(!mols[0]->getConformer(0).is3D());
    CHECK(mols[0]->getConformer(1).is3D());
    std::string json = MolInterchange::MolToJSONData(*mols[0]);
    std::cerr << json << std::endl;
    CHECK(json.find("conformers") != std::string::npos);
    auto newMols = MolInterchange::JSONDataToMols(json);
    CHECK(newMols.size() == 1);
    CHECK(newMols[0]->getNumConformers() == 2);
    CHECK(!newMols[0]->getConformer(0).is3D());
    CHECK(newMols[0]->getConformer(1).is3D());
  }
  ;
}

void test4() {
  ;
  {
    std::unique_ptr<RWMol> mol(SmilesToMol("CC"));
    REQUIRE(mol);
    mol->setProp("foo_string", "bar");
    mol->setProp("foo_int", 1);
    mol->setProp("foo_double", 1.2);
    auto json = MolInterchange::MolToJSONData(*mol);
    std::cerr << json << std::endl;
    CHECK(json.find("foo_string") != std::string::npos);
    CHECK(json.find("foo_int") != std::string::npos);
    CHECK(json.find("foo_double") != std::string::npos);
    auto newMols = MolInterchange::JSONDataToMols(json);
    CHECK(newMols.size() == 1);
    CHECK(newMols[0]->hasProp("foo_string"));
    CHECK(newMols[0]->getProp<std::string>("foo_string") == "bar");
    CHECK(newMols[0]->hasProp("foo_int"));
    CHECK(newMols[0]->getProp<int>("foo_int") == 1);
    CHECK(newMols[0]->hasProp("foo_double"));
    CHECK(newMols[0]->getProp<double>("foo_double") == 1.2);
  }
  ;
}

void test5() {
  ;

  {
    std::unique_ptr<RWMol> mol(SmilesToMol("CO"));
    REQUIRE(mol);
    mol->getAtomWithIdx(0)->setProp(common_properties::_GasteigerCharge, 0.5);
    mol->getAtomWithIdx(1)->setProp(common_properties::_GasteigerCharge, -0.5);

    auto json = MolInterchange::MolToJSONData(*mol);
    std::cerr << json << std::endl;
    CHECK(json.find("partialCharges") != std::string::npos);
    auto newMols = MolInterchange::JSONDataToMols(json);
    CHECK(newMols.size() == 1);
    CHECK(newMols[0]->getAtomWithIdx(0)->hasProp(
        common_properties::_GasteigerCharge));
    CHECK_THAT(newMols[0]->getAtomWithIdx(0)->getProp<double>(
                        common_properties::_GasteigerCharge), Catch::Matchers::WithinAbs(0.5, 1e-4));
    CHECK(newMols[0]->getAtomWithIdx(1)->hasProp(
        common_properties::_GasteigerCharge));
    CHECK_THAT(newMols[0]->getAtomWithIdx(1)->getProp<double>(
                        common_properties::_GasteigerCharge), Catch::Matchers::WithinAbs(-0.5, 1e-4));
  }
}

void benchmarking() {
  ;
  std::string rdbase = getenv("RDBASE");
  {
    std::string fName =
        rdbase + "/Code/GraphMol/MolInterchange/test_data/znp.50k.smi";
    SmilesMolSupplier suppl(fName);
    std::vector<RWMol *> mols;
    auto smir_t1 = std::chrono::system_clock::now();
    while (mols.size() < 20000) {
      mols.push_back(static_cast<RWMol *>(suppl.next()));
    }
    auto smir_t2 = std::chrono::system_clock::now();
    std::cerr << "construction of " << mols.size() << " took "
              << std::chrono::duration<double>(smir_t2 - smir_t1).count()
              << std::endl;
    for (auto &m : mols) {
      MolOps::Kekulize(*m);
    }
    auto jsonw_t1 = std::chrono::system_clock::now();
    auto json = MolInterchange::MolsToJSONData(mols);
    auto jsonw_t2 = std::chrono::system_clock::now();
    std::cerr << "json generation took "
              << std::chrono::duration<double>(jsonw_t2 - jsonw_t1).count()
              << std::endl;

    auto jsonr_t1 = std::chrono::system_clock::now();
    auto newms = MolInterchange::JSONDataToMols(json);
    auto jsonr_t2 = std::chrono::system_clock::now();
    std::cerr << "json parsing took "
              << std::chrono::duration<double>(jsonr_t2 - jsonr_t1).count()
              << std::endl;
    newms.clear();

    auto pklw_t1 = std::chrono::system_clock::now();
    std::vector<std::string> pkls;
    pkls.reserve(mols.size());
    for (const auto &mol : mols) {
      std::string pkl;
      MolPickler::pickleMol(*mol, pkl);
      pkls.push_back(pkl);
    }
    auto pklw_t2 = std::chrono::system_clock::now();
    std::cerr << "pickle generation took "
              << std::chrono::duration<double>(pklw_t2 - pklw_t1).count()
              << std::endl;

    auto pklr_t1 = std::chrono::system_clock::now();
    for (const auto &pkl : pkls) {
      ROMol m;
      MolPickler::molFromPickle(pkl, m);
    }
    auto pklr_t2 = std::chrono::system_clock::now();
    std::cerr << "pickle parsing took "
              << std::chrono::duration<double>(pklr_t2 - pklr_t1).count()
              << std::endl;

    for (auto &m : mols) {
      delete m;
    }
  }
  ;
}

void test6() {
  ;
  std::string rdbase = getenv("RDBASE");
  std::string fName =
      rdbase + "/Code/GraphMol/MolInterchange/test_data/test3.json";
  std::ifstream inStream(fName);
  if (!inStream || (inStream.bad())) {
    std::ostringstream errout;
    errout << "Bad input file " << fName;
    throw BadFileException(errout.str());
  }
  const std::string jsond(std::istreambuf_iterator<char>(inStream), {});
  {
    MolInterchange::JSONParseParameters ps;
    auto mols = MolInterchange::JSONDataToMols(jsond, ps);
    CHECK(mols.size() == 1);
    auto m = mols[0].get();
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 6);
    CHECK(m->getNumBonds() == 5);
    CHECK(m->getNumConformers() == 2);
    CHECK(m->getProp<std::string>(common_properties::_Name) ==
                std::string("example 2"));
    CHECK(m->hasProp("prop3"));
    CHECK(m->getAtomWithIdx(0)->hasProp(common_properties::_GasteigerCharge));
  }
  {
    MolInterchange::JSONParseParameters ps;
    ps.parseConformers = false;
    auto mols = MolInterchange::JSONDataToMols(jsond, ps);
    CHECK(mols.size() == 1);
    auto m = mols[0].get();
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 6);
    CHECK(m->getNumBonds() == 5);
    CHECK(m->getNumConformers() == 0);
    CHECK(m->getProp<std::string>(common_properties::_Name) ==
                std::string("example 2"));
    CHECK(m->hasProp("prop3"));
    CHECK(m->getAtomWithIdx(0)->hasProp(common_properties::_GasteigerCharge));
  }
  {
    MolInterchange::JSONParseParameters ps;
    ps.parseConformers = false;
    ps.parseProperties = false;
    auto mols = MolInterchange::JSONDataToMols(jsond, ps);
    CHECK(mols.size() == 1);
    auto m = mols[0].get();
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 6);
    CHECK(m->getNumBonds() == 5);
    CHECK(m->getNumConformers() == 0);
    CHECK(m->getProp<std::string>(common_properties::_Name) ==
                std::string("example 2"));  // we always parse the name
    CHECK(!m->hasProp("prop3"));
    CHECK(m->getAtomWithIdx(0)->hasProp(common_properties::_GasteigerCharge));
  }
  {
    MolInterchange::JSONParseParameters ps;
    ps.parseProperties = false;
    auto mols = MolInterchange::JSONDataToMols(jsond, ps);
    CHECK(mols.size() == 1);
    auto m = mols[0].get();
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 6);
    CHECK(m->getNumBonds() == 5);
    CHECK(m->getNumConformers() == 2);
    CHECK(m->getProp<std::string>(common_properties::_Name) ==
                std::string("example 2"));  // we always parse the name
    CHECK(!m->hasProp("prop3"));
    CHECK(m->getAtomWithIdx(0)->hasProp(common_properties::_GasteigerCharge));
  }
  ;
}

void testGithub2046() {
  ;
  roundtripSmi("C1CCO[C@H]1F");
  {
    // this test only makes sense when we are using legacy stereo
    UseLegacyStereoPerceptionFixture lf(true);
    std::unique_ptr<RWMol> mol(SmilesToMol("C1CCO[C@H]1F"));
    REQUIRE(mol);
    mol->setProp("_Name", "mol1 name");
    auto jsond = MolInterchange::MolToJSONData(*mol);
    auto mols = MolInterchange::JSONDataToMols(jsond);
    CHECK(mols[0]->getAtomWithIdx(3)->getProp<unsigned int>(
                    RDKit::common_properties::_CIPRank) > 0);
  }
  ;
}

void testEitherStereo() {
  ;
  {
    auto mol = "CC=CC/C=C/C"_smiles;
    REQUIRE(mol);
    mol->getBondWithIdx(1)->setStereo(Bond::STEREOANY);
    auto jsond = MolInterchange::MolToJSONData(*mol);
    auto mols = MolInterchange::JSONDataToMols(jsond);
    CHECK(mols[0]->getBondWithIdx(1)->getStereo() == Bond::STEREOANY);
  }
  {
    auto mol = "CC=CC"_smiles;
    REQUIRE(mol);
    mol->getBondWithIdx(1)->setStereo(Bond::STEREOANY);
    auto jsond = MolInterchange::MolToJSONData(*mol);
    auto mols = MolInterchange::JSONDataToMols(jsond);
    CHECK(mols[0]->getBondWithIdx(1)->getStereo() == Bond::STEREOANY);
  }
  ;
}

void RunTests() {
  test1();
  test2();
  test3();
  test4();
  test5();
  test6();
  testGithub2046();
  testEitherStereo();

  // benchmarking();
}

TEST_CASE("MolInterchange test1") {
  RDLog::InitLogs();
  RunTests();  // run with C locale
}
