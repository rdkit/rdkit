//
//  Copyright (C) 2004-2018 Greg Landrum and Rational Discovery LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <catch2/catch_all.hpp>
#include <fstream>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/trim.hpp>
#include <boost/lexical_cast.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <RDGeneral/Invariant.h>
#include <RDGeneral/utils.h>
#include <RDGeneral/StreamOps.h>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolSupplier.h>

#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/Descriptors/Crippen.h>
#include <GraphMol/Descriptors/Property.h>

#include <GraphMol/PeriodicTable.h>
#include <GraphMol/atomic_data.h>
#include <GraphMol/Descriptors/USRDescriptor.h>

#include <DataStructs/BitVects.h>
#include <DataStructs/BitOps.h>
using namespace RDKit;
using namespace RDKit::Descriptors;

TEST_CASE("test1", "[Descriptors]") {
  const CrippenParamCollection *params = CrippenParamCollection::getParams();
  REQUIRE(params);

  CrippenParams p = *(params->begin());
  CHECK(p.idx == 0);
  CHECK(p.label == "C1");
  CHECK(p.smarts == "[CH4]");
}

TEST_CASE("test2", "[Descriptors]") {
  ROMol *mol;
  double logp, mr;

  mol = SmilesToMol("C");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(0.6361).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(6.7310).epsilon(0).margin(1e-4));
  // check singleton functions
  CHECK(calcClogP(*mol) == logp);
  CHECK(calcMR(*mol) == mr);
  // check that caching works:
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(0.6361).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(6.7310).epsilon(0).margin(1e-4));
  calcCrippenDescriptors(*mol, logp, mr, true, true);
  CHECK(logp == Catch::Approx(0.6361).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(6.7310).epsilon(0).margin(1e-4));

  // check that things work when we don't add Hs:
  calcCrippenDescriptors(*mol, logp, mr, false, true);
  CHECK(logp == Catch::Approx(0.1441).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(2.503).epsilon(0).margin(1e-4));
  delete mol;

  mol = SmilesToMol("C=C");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr, true);
  CHECK(logp == Catch::Approx(0.8022).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(11.2540).epsilon(0).margin(1e-4));
  delete mol;

  mol = SmilesToMol("C#C");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(0.2494).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(9.8900).epsilon(0).margin(1e-4));
  delete mol;

  mol = SmilesToMol("CO");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(-0.3915).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(8.1428).epsilon(0).margin(1e-4));
  delete mol;

  mol = SmilesToMol("C=O");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(-0.1849).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(7.121).epsilon(0).margin(1e-4));
  delete mol;

  mol = SmilesToMol("C#[O+]");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(0.0059).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(5.6315).epsilon(0).margin(1e-4));
  delete mol;

  mol = SmilesToMol("C(C)(C)C");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(1.6623).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(20.512).epsilon(0).margin(1e-4));
  delete mol;

  mol = SmilesToMol("C(C)(C)(C)O");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(0.7772).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(21.9718).epsilon(0).margin(1e-4));
  delete mol;
}

TEST_CASE("testIssue262", "[Descriptors]") {
  ROMol *mol, *mol2;
  RWMol *mol3;
  std::string pkl;
  double rlogp, rmr, logp, mr;

  mol = SmilesToMol("c1ncccc1");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, rlogp, rmr);

  MolPickler::pickleMol(*mol, pkl);

  mol2 = new ROMol(pkl);
  REQUIRE(mol2);
  calcCrippenDescriptors(*mol2, logp, mr);
  CHECK(logp == Catch::Approx(rlogp).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(rmr).epsilon(0).margin(1e-4));

  mol3 = new RWMol();
  REQUIRE(mol3);
  MolPickler::molFromPickle(pkl, mol3);

  calcCrippenDescriptors(*mol3, logp, mr);
  CHECK(logp == Catch::Approx(rlogp).epsilon(0).margin(1e-4));
  CHECK(mr == Catch::Approx(rmr).epsilon(0).margin(1e-4));

  delete mol;
  delete mol2;
  delete mol3;
}

TEST_CASE("test3", "[Descriptors]") {
  ROMol *mol, *mol2;
  double amw;

  mol = SmilesToMol("C");
  REQUIRE(mol);
  amw = calcAMW(*mol);
  CHECK(amw == Catch::Approx(16.043).epsilon(0).margin(.001));
  amw = calcAMW(*mol, true);
  CHECK(amw == Catch::Approx(12.011).epsilon(0).margin(.001));
  mol2 = MolOps::addHs(*mol);
  amw = calcAMW(*mol2);
  CHECK(amw == Catch::Approx(16.043).epsilon(0).margin(.001));
  amw = calcAMW(*mol2, true);
  CHECK(amw == Catch::Approx(12.011).epsilon(0).margin(.001));
  delete mol;
  delete mol2;

  mol = SmilesToMol("[CH4]");
  REQUIRE(mol);
  amw = calcAMW(*mol);
  CHECK(amw == Catch::Approx(16.043).epsilon(0).margin(.001));
  amw = calcAMW(*mol, true);
  CHECK(amw == Catch::Approx(12.011).epsilon(0).margin(.001));
  delete mol;

  mol = SmilesToMol("C[2H]");
  REQUIRE(mol);
  amw = calcAMW(*mol);
  delete mol;

  CHECK(amw == Catch::Approx(17.0).epsilon(0).margin(.1));
}

TEST_CASE("test3a", "[Descriptors]") {
  ROMol *mol, *mol2;
  double mw;

  mol = SmilesToMol("C");
  REQUIRE(mol);
  mw = calcExactMW(*mol);
  CHECK(mw == Catch::Approx(16.031).epsilon(0).margin(.001));
  mw = calcExactMW(*mol, true);
  CHECK(mw == Catch::Approx(12.000).epsilon(0).margin(.001));
  mol2 = MolOps::addHs(*mol);
  mw = calcExactMW(*mol2);
  CHECK(mw == Catch::Approx(16.031).epsilon(0).margin(.001));
  mw = calcExactMW(*mol2, true);
  CHECK(mw == Catch::Approx(12.000).epsilon(0).margin(.001));
  delete mol;
  delete mol2;

  mol = SmilesToMol("[CH4]");
  REQUIRE(mol);
  mw = calcExactMW(*mol);
  CHECK(mw == Catch::Approx(16.031).epsilon(0).margin(.001));
  mw = calcExactMW(*mol, true);
  CHECK(mw == Catch::Approx(12.000).epsilon(0).margin(.001));
  delete mol;

  mol = SmilesToMol("C[2H]");
  REQUIRE(mol);
  mw = calcExactMW(*mol);
  CHECK(mw == Catch::Approx(17.037).epsilon(0).margin(.001));
  mw = calcExactMW(*mol, true);
  CHECK(mw == Catch::Approx(12.000).epsilon(0).margin(.001));
  delete mol;

  mol = SmilesToMol("Cl");
  REQUIRE(mol);
  mw = calcAMW(*mol);
  CHECK(mw == Catch::Approx(35.453 + 1.008).epsilon(0).margin(.001));
  mw = calcExactMW(*mol);
  CHECK(mw == Catch::Approx(34.9688 + 1.0078).epsilon(0).margin(.001));
  delete mol;

  mol = SmilesToMol("[35ClH]");
  REQUIRE(mol);
  mw = calcAMW(*mol);
  CHECK(mw == Catch::Approx(34.9688 + 1.008).epsilon(0).margin(.001));
  mw = calcExactMW(*mol);
  CHECK(mw == Catch::Approx(34.9688 + 1.0078).epsilon(0).margin(.001));
  delete mol;

  mol = SmilesToMol("[36ClH]");
  REQUIRE(mol);
  mw = calcAMW(*mol);
  CHECK(mw == Catch::Approx(35.9683 + 1.008).epsilon(0).margin(.001));
  mw = calcExactMW(*mol);
  CHECK(mw == Catch::Approx(35.9683 + 1.0078).epsilon(0).margin(.001));
  delete mol;
}

TEST_CASE("testLabute", "[Descriptors]") {
  ROMol *mol;
  double asa;

  mol = SmilesToMol("CO");
  asa = calcLabuteASA(*mol);
  CHECK(asa == Catch::Approx(13.5335).epsilon(0).margin(.0001));
  asa = calcLabuteASA(*mol);
  CHECK(asa == Catch::Approx(13.5335).epsilon(0).margin(.0001));
  asa = calcLabuteASA(*mol, true, true);
  CHECK(asa == Catch::Approx(13.5335).epsilon(0).margin(.0001));

  delete mol;
  mol = SmilesToMol("OC(=O)c1ccncc1C(=O)O");
  asa = calcLabuteASA(*mol);
  CHECK(asa == Catch::Approx(67.2924).epsilon(0).margin(.0001));

  delete mol;
  mol = SmilesToMol("C1CCC(c2cccnc2)NC1");
  asa = calcLabuteASA(*mol);
  CHECK(asa == Catch::Approx(73.0198).epsilon(0).margin(.0001));

  delete mol;
}

TEST_CASE("testTPSA", "[Descriptors]") {
  std::string fName = getenv("RDBASE");
  fName += "/Data/NCI/first_200.tpsa.csv";
  std::ifstream inf(fName.c_str());
  CHECK((inf && !inf.bad()));

  while (!inf.eof()) {
    std::string inl = getLine(inf);
    boost::trim(inl);
    if (inl.size() == 0 || inl[0] == '#') {
      continue;
    }
    std::vector<std::string> tokens;
    boost::split(tokens, inl, boost::is_any_of(","));
    if (tokens.size() != 2) {
      continue;
    }
    std::string smiles = tokens[0];
    auto oTPSA = boost::lexical_cast<double>(tokens[1]);
    ROMol *mol = SmilesToMol(smiles);
    REQUIRE(mol);
    double nTPSA = calcTPSA(*mol);
    if (nTPSA != Catch::Approx(oTPSA).epsilon(0).margin(.0001)) {
      std::cerr << " TPSA ERR: " << smiles << " " << oTPSA << " " << nTPSA
                << std::endl;
      std::vector<double> contribs(mol->getNumAtoms());
      getTPSAAtomContribs(*mol, contribs);
      for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
        std::cerr << "\t" << i << "\t" << contribs[i] << std::endl;
      }
    }
    CHECK(nTPSA == Catch::Approx(oTPSA).epsilon(0).margin(.0001));

    // make sure that adding Hs doesn't affect the value
    // (this was issue 1969745)
    ROMol *mol2 = MolOps::addHs(*mol);
    double hTPSA = calcTPSA(*mol2);
    CHECK(nTPSA == Catch::Approx(hTPSA).epsilon(0).margin(.0001));

    delete mol2;
    delete mol;
  }
}

const std::string NonStrictRotProp = "NUM_ROTATABLEBONDS_O";
const std::string StrictRotProp = "NUM_ROTATABLEBONDS";

TEST_CASE("testLipinski1", "[Descriptors]") {
  std::string fName = getenv("RDBASE");
  fName += "/Data/NCI/first_200.props.sdf";
  SDMolSupplier suppl(fName);
  int idx = -1;
  // Figure out which rotatable bond version we are using
  std::string rot_prop = StrictRotProp;
  {
    const bool sanitize = true;
    ROMol *test_mol =
        SmilesToMol("CC(C)(C)c1cc(O)c(cc1O)C(C)(C)C", 0, sanitize);
    if (calcNumRotatableBonds(*test_mol) == 2) {
      rot_prop = NonStrictRotProp;
    }
    delete test_mol;
  }
  while (!suppl.atEnd()) {
    ROMol *mol = nullptr;
    ++idx;
    try {
      mol = suppl.next();
    } catch (...) {
      continue;
    }
    if (!mol) {
      continue;
    }

    unsigned int oVal, nVal;
    std::string foo;

    mol->getProp("NUM_HACCEPTORS", foo);
    oVal = boost::lexical_cast<unsigned int>(foo);
    nVal = calcNumHBA(*mol);
    if (oVal != nVal) {
      std::cerr << "  failed: " << idx << " " << oVal << " " << nVal
                << std::endl;
    }
    CHECK(oVal == nVal);

    mol->getProp("NUM_HDONORS", foo);
    oVal = boost::lexical_cast<unsigned int>(foo);
    nVal = calcNumHBD(*mol);
    if (oVal != nVal) {
      std::cerr << "  failed: " << idx << " " << oVal << " " << nVal
                << std::endl;
    }
    CHECK(oVal == nVal);

    mol->getProp("NUM_LIPINSKIHDONORS", foo);
    oVal = boost::lexical_cast<unsigned int>(foo);
    nVal = calcLipinskiHBD(*mol);
    if (oVal != nVal) {
      std::cerr << "  failed: " << idx << " " << oVal << " " << nVal
                << std::endl;
    }
    CHECK(oVal == nVal);

    mol->getProp("NUM_LIPINSKIHACCEPTORS", foo);
    oVal = boost::lexical_cast<unsigned int>(foo);
    nVal = calcLipinskiHBA(*mol);
    if (oVal != nVal) {
      std::cerr << "  failed: " << idx << " " << oVal << " " << nVal
                << std::endl;
    }
    CHECK(oVal == nVal);

    mol->getProp("NUM_RINGS", foo);
    oVal = boost::lexical_cast<unsigned int>(foo);
    nVal = calcNumRings(*mol);
    if (oVal != nVal) {
      std::cerr << "  failed: " << idx << " " << oVal << " " << nVal
                << std::endl;
    }
    CHECK(oVal == nVal);

    mol->getProp("NUM_HETEROATOMS", foo);
    oVal = boost::lexical_cast<unsigned int>(foo);
    nVal = calcNumHeteroatoms(*mol);
    if (oVal != nVal) {
      std::cerr << "  failed: " << idx << " " << oVal << " " << nVal
                << std::endl;
    }
    CHECK(oVal == nVal);

    mol->getProp(rot_prop, foo);
    oVal = boost::lexical_cast<unsigned int>(foo);
    nVal = calcNumRotatableBonds(*mol);
    if (oVal != nVal) {
      std::cerr << "  failed: " << idx << " " << oVal << " " << nVal
                << " using stored sd prop " << rot_prop << std::endl;
    }
    CHECK(oVal == nVal);

    mol->getProp(NonStrictRotProp, foo);
    oVal = boost::lexical_cast<unsigned int>(foo);
    nVal = calcNumRotatableBonds(*mol, NonStrict);
    if (oVal != nVal) {
      std::cerr << "  failed: " << idx << " " << oVal << " " << nVal
                << " using stored sd prop " << rot_prop << std::endl;
    }
    CHECK(oVal == nVal);

    mol->getProp(StrictRotProp, foo);
    oVal = boost::lexical_cast<unsigned int>(foo);
    nVal = calcNumRotatableBonds(*mol, Strict);
    if (oVal != nVal) {
      std::cerr << "  failed: " << idx << " " << oVal << " " << nVal
                << " using stored sd prop " << rot_prop << std::endl;
    }
    CHECK(oVal == nVal);

    delete mol;
  }
}

TEST_CASE("testVSADescriptors", "[Descriptors]") {
  {
    ROMol *mol;
    std::vector<double> vals;

    mol = SmilesToMol("CO");
    vals = calcSlogP_VSA(*mol);
    CHECK(vals.size() == 12);
    for (unsigned int i = 0; i < vals.size(); ++i) {
      switch (i) {
        case 1:
          CHECK(vals[i] == Catch::Approx(12.216).epsilon(0).margin(.001));
          break;
        default:
          CHECK(vals[i] == Catch::Approx(0).epsilon(0).margin(.001));
      }
    }
    delete mol;

    mol = SmilesToMol("CCO");
    vals = calcSlogP_VSA(*mol);
    CHECK(vals.size() == 12);
    for (unsigned int i = 0; i < vals.size(); ++i) {
      switch (i) {
        case 1:
          CHECK(vals[i] == Catch::Approx(11.713).epsilon(0).margin(.001));
          break;
        case 4:
          CHECK(vals[i] == Catch::Approx(6.924).epsilon(0).margin(.001));
          break;
        default:
          CHECK(vals[i] == Catch::Approx(0).epsilon(0).margin(.001));
      }
    }
    delete mol;

    mol = SmilesToMol("Fc1ccccc1");
    vals = calcSlogP_VSA(*mol);
    CHECK(vals.size() == 12);
    for (unsigned int i = 0; i < vals.size(); ++i) {
      switch (i) {
        case 3:
          CHECK(vals[i] == Catch::Approx(5.817).epsilon(0).margin(.001));
          break;
        case 5:
          CHECK(vals[i] == Catch::Approx(30.332).epsilon(0).margin(.001));
          break;
        case 9:
          CHECK(vals[i] == Catch::Approx(4.390).epsilon(0).margin(.001));
          break;
        default:
          CHECK(vals[i] == Catch::Approx(0).epsilon(0).margin(.001));
      }
    }
    delete mol;
  }

  {
    ROMol *mol;
    std::vector<double> vals;

    mol = SmilesToMol("CO");
    vals = calcSMR_VSA(*mol);
    CHECK(vals.size() == 10);
    for (unsigned int i = 0; i < vals.size(); ++i) {
      switch (i) {
        case 0:
          CHECK(vals[i] == Catch::Approx(5.106).epsilon(0).margin(.001));
          break;
        case 5:
          CHECK(vals[i] == Catch::Approx(7.110).epsilon(0).margin(.001));
          break;
        default:
          CHECK(vals[i] == Catch::Approx(0).epsilon(0).margin(.001));
      }
    }
    delete mol;

    mol = SmilesToMol("CCO");
    vals = calcSMR_VSA(*mol);
    CHECK(vals.size() == 10);
    for (unsigned int i = 0; i < vals.size(); ++i) {
      switch (i) {
        case 0:
          CHECK(vals[i] == Catch::Approx(5.106).epsilon(0).margin(.001));
          break;
        case 4:
          CHECK(vals[i] == Catch::Approx(6.924).epsilon(0).margin(.001));
          break;
        case 5:
          CHECK(vals[i] == Catch::Approx(6.607).epsilon(0).margin(.001));
          break;
        default:
          CHECK(vals[i] == Catch::Approx(0).epsilon(0).margin(.001));
      }
    }
    delete mol;
  }

  {
    ROMol *mol;
    std::vector<double> vals;

    mol = SmilesToMol("CO");
    vals = calcPEOE_VSA(*mol);
    CHECK(vals.size() == 14);
    for (unsigned int i = 0; i < vals.size(); ++i) {
      switch (i) {
        case 0:
          CHECK(vals[i] == Catch::Approx(5.106).epsilon(0).margin(.001));
          break;
        case 7:
          CHECK(vals[i] == Catch::Approx(7.110).epsilon(0).margin(.001));
          break;
        default:
          CHECK(vals[i] == Catch::Approx(0).epsilon(0).margin(.001));
      }
    }
    delete mol;

    mol = SmilesToMol("CCO");
    vals = calcPEOE_VSA(*mol);
    CHECK(vals.size() == 14);
    for (unsigned int i = 0; i < vals.size(); ++i) {
      switch (i) {
        case 0:
          CHECK(vals[i] == Catch::Approx(5.106).epsilon(0).margin(.001));
          break;
        case 6:
          CHECK(vals[i] == Catch::Approx(6.924).epsilon(0).margin(.001));
          break;
        case 7:
          CHECK(vals[i] == Catch::Approx(6.607).epsilon(0).margin(.001));
          break;
        default:
          CHECK(vals[i] == Catch::Approx(0).epsilon(0).margin(.001));
      }
    }
    delete mol;
  }
}

TEST_CASE("testMolFormula", "[Descriptors]") {
  ROMol *mol, *mol2;
  std::string formula;

  mol = SmilesToMol("C");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CH4");
  mol2 = MolOps::addHs(*mol);
  formula = calcMolFormula(*mol2);
  CHECK(formula == "CH4");
  delete mol;
  delete mol2;

  mol = SmilesToMol("[CH4]");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CH4");
  delete mol;

  mol = SmilesToMol("CO");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CH4O");
  mol2 = MolOps::addHs(*mol);
  formula = calcMolFormula(*mol2);
  CHECK(formula == "CH4O");
  delete mol;
  delete mol2;

  mol = SmilesToMol("C(=O)N");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CH3NO");
  mol2 = MolOps::addHs(*mol);
  formula = calcMolFormula(*mol2);
  CHECK(formula == "CH3NO");
  delete mol;
  delete mol2;

  mol = SmilesToMol("C(=O)=O");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CO2");
  delete mol;

  mol = SmilesToMol("C(=O)[O-]");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CHO2-");
  delete mol;

  mol = SmilesToMol("C([O-])[O-]");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CH2O2-2");
  delete mol;

  mol = SmilesToMol("C([NH3+])[O-]");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CH5NO");
  delete mol;

  mol = SmilesToMol("C([NH3+])O");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CH6NO+");
  delete mol;

  mol = SmilesToMol("C([NH3+])[NH3+]");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CH8N2+2");
  delete mol;

  // H isotope tests
  mol = SmilesToMol("[2H]C([3H])O");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "CH4O");
  formula = calcMolFormula(*mol, true);
  CHECK(formula == "CH2DTO");
  formula = calcMolFormula(*mol, true, false);
  CHECK(formula == "CH2[2H][3H]O");
  delete mol;

  // isotope test
  mol = SmilesToMol("[13CH3]C([2H])O");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "C2H6O");
  formula = calcMolFormula(*mol, true);
  CHECK(formula == "C[13C]H5DO");
  formula = calcMolFormula(*mol, true, false);
  CHECK(formula == "C[13C]H5[2H]O");
  delete mol;

  // isotope test
  mol = SmilesToMol("[13CH3]C[13CH2]C");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "C4H10");
  formula = calcMolFormula(*mol, true);
  CHECK(formula == "C2[13C]2H10");
  formula = calcMolFormula(*mol, true, false);
  CHECK(formula == "C2[13C]2H10");
  delete mol;

  // order test
  mol = SmilesToMol("[13CH3]C[13CH2]CB(O)O[2H]");
  REQUIRE(mol);
  formula = calcMolFormula(*mol);
  CHECK(formula == "C4H11BO2");
  formula = calcMolFormula(*mol, true);
  CHECK(formula == "C2[13C]2H10DBO2");
  formula = calcMolFormula(*mol, true, false);
  CHECK(formula == "C2[13C]2H10[2H]BO2");
  delete mol;
}

TEST_CASE("testIssue3415534", "[Descriptors]") {
  {
    ROMol *mol = SmilesToMol("CN");
    REQUIRE(mol);
    int nHBD = calcLipinskiHBD(*mol);
    CHECK(nHBD == 2);
    delete mol;
  }
  {
    ROMol *mol = SmilesToMol("CNC");
    REQUIRE(mol);
    int nHBD = calcLipinskiHBD(*mol);
    CHECK(nHBD == 1);
    delete mol;
  }
  {
    ROMol *mol = SmilesToMol("C[NH3+]");
    REQUIRE(mol);
    int nHBD = calcLipinskiHBD(*mol);
    CHECK(nHBD == 3);
    delete mol;
  }
  {
    ROMol *mol = SmilesToMol("CO");
    REQUIRE(mol);
    int nHBD = calcLipinskiHBD(*mol);
    CHECK(nHBD == 1);
    delete mol;
  }
  {
    ROMol *mol = SmilesToMol("C[OH2+]");
    REQUIRE(mol);
    int nHBD = calcLipinskiHBD(*mol);
    CHECK(nHBD == 2);
    delete mol;
  }
  {
    ROMol *mol = SmilesToMol("COC");
    REQUIRE(mol);
    int nHBD = calcLipinskiHBD(*mol);
    CHECK(nHBD == 0);
    delete mol;
  }
}

TEST_CASE("testIssue3433771", "[Descriptors]") {
  ROMol *mol;
  double logp, mr;

  mol = SmilesToMol("O=C(NC)n1cccc1");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(0.6756).epsilon(0).margin(.001));

  delete mol;
  mol = SmilesToMol("O=C(n1cccc1)n1cccc1");
  REQUIRE(mol);
  calcCrippenDescriptors(*mol, logp, mr);
  CHECK(logp == Catch::Approx(1.806).epsilon(0).margin(.001));
  delete mol;
}

#ifdef RDK_TEST_MULTITHREADED
namespace {
void runblock(const std::vector<ROMol *> &mols, unsigned int count,
              unsigned int idx) {
  for (unsigned int j = 0; j < 1000; j++) {
    for (unsigned int i = 0; i < mols.size(); ++i) {
      if (i % count != idx) {
        continue;
      }
      ROMol *mol = mols[i];
      int nHBD = calcNumHBD(*mol);
      int nHBA = calcNumHBA(*mol);

      int oVal;
      std::string foo;
      mol->getProp("NUM_HACCEPTORS", foo);
      oVal = boost::lexical_cast<int>(foo);
      CHECK(oVal == nHBA);
      mol->getProp("NUM_HDONORS", foo);
      oVal = boost::lexical_cast<unsigned int>(foo);
      CHECK(oVal == nHBD);

      unsigned int nAmide = calcNumAmideBonds(*mol);
      (void)nAmide;
      double logp, mr;
      calcCrippenDescriptors(*mol, logp, mr);
    }
  }
};
}  // namespace
#include <thread>
#include <future>
TEST_CASE("testMultiThread", "[Descriptors]") {
  std::string fName = getenv("RDBASE");
  fName += "/Data/NCI/first_200.props.sdf";
  SDMolSupplier suppl(fName);
  std::cerr << "reading molecules" << std::endl;
  std::vector<ROMol *> mols;
  while (!suppl.atEnd() && mols.size() < 100) {
    ROMol *mol = nullptr;
    try {
      mol = suppl.next();
    } catch (...) {
      continue;
    }
    if (!mol) {
      continue;
    }
    mols.push_back(mol);
  }
  std::vector<std::future<void>> tg;

  std::cerr << "processing" << std::endl;
  unsigned int count = 4;
  for (unsigned int i = 0; i < count; ++i) {
    std::cerr << " launch :" << i << std::endl;
    std::cerr.flush();
    tg.emplace_back(std::async(std::launch::async, runblock, mols, count, i));
  }
  for (auto &fut : tg) {
    fut.get();
  }
  for (auto &mol : mols) {
    delete mol;
  }
}
#else
TEST_CASE("testMultiThread", "[Descriptors]") {}
#endif
TEST_CASE("testCrippenContribs", "[Descriptors]") {
  {
    ROMol *mol;
    mol = SmilesToMol("n1ccccc1CO");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());
    std::vector<unsigned int> ts(mol->getNumAtoms());
    std::vector<std::string> ls(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true, &ts, &ls);
    CHECK(ts[0] == 59);
    CHECK(ts[1] == 25);
    CHECK(ts[2] == 25);
    CHECK(ts[3] == 25);
    CHECK(ts[4] == 25);
    CHECK(ts[5] == 28);
    CHECK(ts[6] == 17);
    CHECK(ts[7] == 69);

    CHECK(ls[0] == "N11");
    CHECK(ls[7] == "O2");
    delete mol;
  }
}

TEST_CASE("testIssue252", "[Descriptors]") {
  {
    ROMol *mol;
    mol = SmilesToMol("O=[N+]([O-])C");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(0.0335).epsilon(0).margin(.001));
    CHECK(logp[1] == Catch::Approx(-0.3396).epsilon(0).margin(.001));
    CHECK(logp[2] == Catch::Approx(0.0335).epsilon(0).margin(.001));
    CHECK(logp[3] == Catch::Approx(-0.2035).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("CP");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.2035).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(C)P");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.2035).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(C)(C)P");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.2051).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(C)(C)(C)P");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.2051).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(=C)c1ccccc1");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(0.264).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(=C)(C)c1ccccc1");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(0.264).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C=C");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(0.1551).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("O=S");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.3339).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("S=O");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.0024).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(Cl)C");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.2035).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(Cl)(Cl)C");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.2051).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(Cl)(Cl)(Cl)C");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.2051).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(Cl)c1ccccc1");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.0516).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(Cl)(Cl)c1ccccc1");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(0.1193).epsilon(0).margin(.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("C(Cl)(Cl)(Cl)c1ccccc1");
    REQUIRE(mol);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());

    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[0] == Catch::Approx(-0.0967).epsilon(0).margin(.001));
    delete mol;
  }
}

TEST_CASE("testChiVs", "[Descriptors]") {
  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "CCCl",     "CCBr",     "CCI",
                           "EOS"};
    double ddata[] = {4.828, 4.992, 4.992, 5.155, 5.207, 4.276,
                      4.439, 4.654, 3.834, 2.841, 3.671, 4.242};
    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi0v(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }
  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "EOS"};

    double ddata[] = {2.914, 2.808, 2.770, 2.643, 2.561,
                      2.523, 2.489, 2.284, 2.134};
    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi1v(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }
  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "EOS"};

    double ddata[] = {1.707, 1.922, 2.183, 2.488, 2.914,
                      1.431, 1.470, 2.166, 1.336};

    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi2v(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }

  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "EOS"};

    double ddata[] = {0.957, 1.394, 0.866, 1.333, 1.061,
                      0.762, 0.943, 0.865, 0.756};

    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi3v(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }

  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "EOS"};

    double ddata[] = {0.500, 0.289, 0.577, 0.000, 0.000,
                      0.362, 0.289, 0.000, 0.428};

    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi4v(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }
}

TEST_CASE("testChiNs", "[Descriptors]") {
  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "CCCl",     "CCBr",     "CCI",
                           "EOS"};
    double ddata[] = {4.828, 4.992, 4.992, 5.155, 5.207, 4.276,
                      4.439, 4.654, 3.834, 2.085, 2.085, 2.085};
    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi0n(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }
  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "C=S",      "EOS"};

    double ddata[] = {2.914, 2.808, 2.770, 2.643, 2.561,
                      2.523, 2.489, 2.284, 2.134, 0.289};
    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi1n(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }
  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "EOS"};

    double ddata[] = {1.707, 1.922, 2.183, 2.488, 2.914,
                      1.431, 1.470, 2.166, 1.336};

    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi2n(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }

  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "EOS"};

    double ddata[] = {0.957, 1.394, 0.866, 1.333, 1.061,
                      0.762, 0.943, 0.865, 0.756};

    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi3n(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }

  {
    std::string sdata[] = {"CCCCCC",     "CCC(C)CC", "CC(C)CCC", "CC(C)C(C)C",
                           "CC(C)(C)CC", "CCCCCO",   "CCC(O)CC", "CC(O)(C)CC",
                           "c1ccccc1O",  "EOS"};

    double ddata[] = {0.500, 0.289, 0.577, 0.000, 0.000,
                      0.362, 0.289, 0.000, 0.428};

    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcChi4n(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }
}

TEST_CASE("testHallKierAlpha", "[Descriptors]") {
  {
    std::string sdata[] = {"C=O",
                           "CCC1(CC)C(=O)NC(=O)N(C)C1=O",
                           "OCC(O)C(O)C(O)C(O)CO",
                           "OCC1OC(O)C(O)C(O)C1O",
                           "Fc1c[nH]c(=O)[nH]c1=O",
                           "OC1CNC(C(=O)O)C1",
                           "CCCc1[nH]c(=S)[nH]c(=O)c1",
                           "CN(CCCl)CCCl",
                           "CBr",
                           "CI",
                           "EOS"};
    double ddata[] = {
        -0.3300, -1.3900, -0.2400, -0.2400, -1.3900,
        -0.6100, -0.9000, 0.5400,  0.480,   0.730,
    };
    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcHallKierAlpha(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }
}

TEST_CASE("testKappa1", "[Descriptors]") {
  {
    std::string sdata[] = {
        "C12CC2C3CC13",      "C1CCC12CC2",        "C1CCCCC1",          "CCCCCC",
        "CCC(C)C1CCC(C)CC1", "CC(C)CC1CCC(C)CC1", "CC(C)C1CCC(C)CCC1", "EOS"};
    double ddata[] = {2.344, 3.061, 4.167, 6.000, 9.091, 9.091, 9.091};
    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      ROMol *mol;
      mol = SmilesToMol(sdata[idx]);
      REQUIRE(mol);
      double v = calcKappa1(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
      delete mol;
    }
  }
}

TEST_CASE("testKappa2", "[Descriptors]") {
  {
    std::string sdata[] = {"[C+2](C)(C)(C)(C)(C)C",
                           "[C+](C)(C)(C)(C)(CC)",
                           "C(C)(C)(C)(CCC)",
                           "CC(C)CCCC",
                           "CCCCCCC",
                           "CCCCCC",
                           "CCCCCCC",
                           "C1CCCC1",
                           "C1CCCC1C",
                           "C1CCCCC1",
                           "C1CCCCCC1",
                           "CCCCC",
                           "CC=CCCC",
                           "C1=CN=CN1",
                           "c1ccccc1",
                           "c1cnccc1",
                           "n1ccncc1",
                           "CCCCF",
                           "CCCCCl",
                           "CCCCBr",
                           "CCC(C)C1CCC(C)CC1",
                           "CC(C)CC1CCC(C)CC1",
                           "CC(C)C1CCC(C)CCC1",
                           "EOS"};
    double ddata[] = {0.667000, 1.240000, 2.344400, 4.167000, 6.000000,
                      5.000000, 6.000000, 1.440000, 1.633000, 2.222000,
                      3.061000, 4.000000, 4.740000, 0.884000, 1.606000,
                      1.552000, 1.500000, 3.930000, 4.290000, 4.480000,
                      4.133000, 4.133000, 4.133000};
    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      v2::SmilesParse::SmilesParserParams ps;
      ps.sanitize = false;
      auto mol = v2::SmilesParse::MolFromSmiles(sdata[idx], ps);
      REQUIRE(mol);
      // we have some structures with unhappy valences, so be careful about the
      // sanitization:
      mol->updatePropertyCache(false);
      unsigned int opThatFailed;
      MolOps::sanitizeMol(*mol, opThatFailed,
                          MolOps::SANITIZE_ALL ^ MolOps::SANITIZE_PROPERTIES);
      double v = calcKappa2(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
    }
  }
}
TEST_CASE("testKappa3", "[Descriptors]") {
  {
    std::string sdata[] = {
        "C[C+](C)(C)(C)C(C)(C)C", "CCC(C)C(C)(C)(CC)", "CCC(C)CC(C)CC",
        "CC(C)CCC(C)CC",          "CC(C)CCCC(C)C",     "CCC(C)C1CCC(C)CC1",
        "CC(C)CC1CCC(C)CC1",      "CC(C)C1CCC(C)CCC1", "EOS"};
    double ddata[] = {2.000000, 2.380000, 4.500000, 5.878000,
                      8.000000, 2.500000, 3.265000, 2.844000};
    unsigned int idx = 0;
    while (sdata[idx] != "EOS") {
      v2::SmilesParse::SmilesParserParams ps;
      ps.sanitize = false;
      auto mol = v2::SmilesParse::MolFromSmiles(sdata[idx], ps);
      REQUIRE(mol);
      // we have some structures with unhappy valences, so be careful about the
      // sanitization:
      mol->updatePropertyCache(false);
      unsigned int opThatFailed;
      MolOps::sanitizeMol(*mol, opThatFailed,
                          MolOps::SANITIZE_ALL ^ MolOps::SANITIZE_PROPERTIES);
      double v = calcKappa3(*mol);
      CHECK(v == Catch::Approx(ddata[idx]).epsilon(0).margin(0.002));
      ++idx;
    }
  }
}

TEST_CASE("testRingDescriptors", "[Descriptors]") {
  std::string fName = getenv("RDBASE");
  fName += "/Code/GraphMol/Descriptors/test_data/aid466.trunc.sdf";
  SDMolSupplier suppl(fName);
  while (!suppl.atEnd()) {
    ROMol *mol = suppl.next();
    REQUIRE(mol);
    unsigned int iv;
    mol->getProp("NumRings", iv);
    CHECK(iv == calcNumRings(*mol));
    mol->getProp("NumAromaticRings", iv);
    CHECK(iv == calcNumAromaticRings(*mol));
    mol->getProp("NumSaturatedRings", iv);
    CHECK(iv == calcNumSaturatedRings(*mol));
    mol->getProp("NumAromaticHeterocycles", iv);
    CHECK(iv == calcNumAromaticHeterocycles(*mol));
    mol->getProp("NumAromaticCarbocycles", iv);
    CHECK(iv == calcNumAromaticCarbocycles(*mol));
    mol->getProp("NumSaturatedHeterocycles", iv);
    CHECK(iv == calcNumSaturatedHeterocycles(*mol));
    mol->getProp("NumSaturatedCarbocycles", iv);
    CHECK(iv == calcNumSaturatedCarbocycles(*mol));
    mol->getProp("NumAliphaticRings", iv);
    CHECK(iv == calcNumAliphaticRings(*mol));
    mol->getProp("NumAliphaticHeterocycles", iv);
    CHECK(iv == calcNumAliphaticHeterocycles(*mol));
    mol->getProp("NumAliphaticCarbocycles", iv);
    CHECK(iv == calcNumAliphaticCarbocycles(*mol));
    mol->getProp("NumHeterocycles", iv);
    CHECK(iv == calcNumHeterocycles(*mol));

    delete mol;
  }
}

TEST_CASE("testMiscCountDescriptors", "[Descriptors]") {
  {
    ROMol *mol;
    mol = SmilesToMol("OCCO");
    CHECK(calcFractionCSP3(*mol) ==
          Catch::Approx(1.0).epsilon(0).margin(0.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("OO");
    CHECK(calcFractionCSP3(*mol) ==
          Catch::Approx(0.0).epsilon(0).margin(0.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("OC=CO");
    CHECK(calcFractionCSP3(*mol) ==
          Catch::Approx(0.0).epsilon(0).margin(0.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("CCC=C");
    CHECK(calcFractionCSP3(*mol) ==
          Catch::Approx(0.5).epsilon(0).margin(0.001));
    delete mol;
  }
}

TEST_CASE("testMQNs", "[Descriptors]") {
  {
    unsigned int tgt[42] = {98, 0,  4,  0, 0,  1,  0,  3,  9, 5, 4, 124, 29, 3,
                            0,  66, 35, 0, 25, 30, 21, 2,  2, 0, 0, 6,   12, 6,
                            0,  70, 26, 0, 0,  0,  2,  16, 0, 0, 0, 0,   10, 5};
    // Figure out which rotatable bond version we are using
    //  and update the test accordingly
    {
      const bool sanitize = true;
      ROMol *test_mol =
          SmilesToMol("CC(C)(C)c1cc(O)c(cc1O)C(C)(C)C", 0, sanitize);
      if (calcNumRotatableBonds(*test_mol) == 2) {
        tgt[18] = 26;
      }
      delete test_mol;
    }
    std::vector<unsigned int> accum(42, 0);

    std::string fName = getenv("RDBASE");
    fName += "/Code/GraphMol/Descriptors/test_data/aid466.trunc.sdf";
    SDMolSupplier suppl(fName);
    while (!suppl.atEnd()) {
      ROMol *mol = suppl.next();
      REQUIRE(mol);
      std::vector<unsigned int> v = calcMQNs(*mol);
      CHECK(v.size() == 42);
      for (unsigned int i = 0; i < 42; ++i) {
        accum[i] += v[i];
      }
      delete mol;
    }
    for (unsigned int i = 0; i < 42; ++i) {
      if (accum[i] != tgt[i]) {
        std::cerr << " !! " << i << " " << accum[i] << "!=" << tgt[i]
                  << std::endl;
      }
      CHECK(accum[i] == tgt[i]);
    }
  }
  {  // github #623
    ROMol *mol;
    mol = SmilesToMol("CC*");
    REQUIRE(mol);
    std::vector<unsigned int> v = calcMQNs(*mol);
    CHECK(v[11] == 2);
    delete mol;
  }
  {  // github #623
    ROMol *mol;
    mol = SmilesToMol("[2H][2H]");
    REQUIRE(mol);
    std::vector<unsigned int> v = calcMQNs(*mol);
    CHECK(v[11] == 0);
    delete mol;
  }
}

TEST_CASE("testGitHubIssue56", "[Descriptors]") {
  {
    ROMol *mol;
    mol = SmilesToMol("[H+]");
    double mw;
    mw = calcAMW(*mol);
    CHECK(mw == Catch::Approx(1.008).epsilon(0).margin(0.001));
    mw = calcExactMW(*mol);
    CHECK(mw == Catch::Approx(1.0078).epsilon(0).margin(0.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("[2H+]");
    double mw;
    mw = calcAMW(*mol);
    CHECK(mw == Catch::Approx(2.014).epsilon(0).margin(0.001));
    mw = calcExactMW(*mol);
    CHECK(mw == Catch::Approx(2.014).epsilon(0).margin(0.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("[H]");
    double mw;
    mw = calcAMW(*mol);
    CHECK(mw == Catch::Approx(1.008).epsilon(0).margin(0.001));
    mw = calcExactMW(*mol);
    CHECK(mw == Catch::Approx(1.0078).epsilon(0).margin(0.001));
    delete mol;
  }
  {
    ROMol *mol;
    mol = SmilesToMol("[2H]");
    double mw;
    mw = calcAMW(*mol);
    CHECK(mw == Catch::Approx(2.014).epsilon(0).margin(0.001));
    mw = calcExactMW(*mol);
    CHECK(mw == Catch::Approx(2.014).epsilon(0).margin(0.001));
    delete mol;
  }
}

TEST_CASE("testGitHubIssue92", "[Descriptors]") {
  {
    RWMol *mol;
    mol = SmilesToMol("c1cccn1[H]", 0, 0);
    REQUIRE(mol);
    MolOps::sanitizeMol(*mol);
    CHECK(mol->getNumAtoms() == 6);
    std::vector<double> logp(mol->getNumAtoms());
    std::vector<double> mr(mol->getNumAtoms());
    getCrippenAtomContribs(*mol, logp, mr, true);
    CHECK(logp[5] == Catch::Approx(0.2142).epsilon(0).margin(.001));
    delete mol;
  }
}

TEST_CASE("testGitHubIssue463", "[Descriptors]") {
  {  // start with the hall-kier delta values:
    RWMol *mol;
    mol = SmilesToMol("O=C(Nc1nccs1)NC(C1CC1)C");
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 14);
    unsigned int order[] = {0, 11, 8, 7, 2, 4, 5, 13, 10, 12, 9, 3, 1, 6};
    std::vector<unsigned int> nVect(
        order, order + sizeof(order) / sizeof(unsigned int));
    ROMol *nm = MolOps::renumberAtoms(*mol, nVect);
    REQUIRE(nm);

    std::vector<double> hkds(mol->getNumAtoms());
    Descriptors::detail::hkDeltas(*mol, hkds, true);
    std::vector<double> nhkds(mol->getNumAtoms());
    Descriptors::detail::hkDeltas(*nm, nhkds, true);

    for (unsigned int j = 0; j < mol->getNumAtoms(); ++j) {
      CHECK(hkds[nVect[j]] == Catch::Approx(nhkds[j]).epsilon(0).margin(1e-4));
    }

    delete mol;
    delete nm;
  }

  {  // now chiNv values, where the problem was reported:

    RWMol *mol;
    mol = SmilesToMol("O=C(Nc1nccs1)NC(C1CC1)C");
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 14);
    unsigned int order[] = {0, 11, 8, 7, 2, 4, 5, 13, 10, 12, 9, 3, 1, 6};
    std::vector<unsigned int> nVect(
        order, order + sizeof(order) / sizeof(unsigned int));
    ROMol *nm = MolOps::renumberAtoms(*mol, nVect);
    REQUIRE(nm);

    double cv = calcChi3v(*mol);
    double ncv = calcChi3v(*nm);

    CHECK(cv == Catch::Approx(ncv).epsilon(0).margin(1e-4));

    delete mol;
    delete nm;
  }

  {  // now chiNn values, where the problem was reported:

    RWMol *mol;
    mol = SmilesToMol("O=C(Nc1nccs1)NC(C1CC1)C");
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 14);
    unsigned int order[] = {0, 11, 8, 7, 2, 4, 5, 13, 10, 12, 9, 3, 1, 6};
    std::vector<unsigned int> nVect(
        order, order + sizeof(order) / sizeof(unsigned int));
    ROMol *nm = MolOps::renumberAtoms(*mol, nVect);
    REQUIRE(nm);

    double cv = calcChi3n(*mol);
    double ncv = calcChi3n(*nm);

    CHECK(cv == Catch::Approx(ncv).epsilon(0).margin(1e-4));

    delete mol;
    delete nm;
  }

  {  // the root cause was handling of rings
    RWMol *mol;
    mol = SmilesToMol("C1CC1");
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 3);
    std::vector<double> hkds(mol->getNumAtoms());
    Descriptors::detail::hkDeltas(*mol, hkds, true);

    double cv = calcChi3v(*mol);
    CHECK(hkds[0] == Catch::Approx(hkds[1]).epsilon(0).margin(1e-4));
    CHECK(hkds[1] == Catch::Approx(hkds[2]).epsilon(0).margin(1e-4));
    CHECK(cv ==
          Catch::Approx(hkds[0] * hkds[0] * hkds[0]).epsilon(0).margin(1e-4));

    delete mol;
  }
}

TEST_CASE("testSpiroAndBridgeheads", "[Descriptors]") {
  {
    RWMol *mol;
    mol = SmilesToMol("C1CC2CCC1CC2");
    REQUIRE(mol);

    unsigned int nSpiro = Descriptors::calcNumSpiroAtoms(*mol);
    CHECK(nSpiro == 0);

    unsigned int nBridgehead = Descriptors::calcNumBridgeheadAtoms(*mol);
    CHECK(nBridgehead == 2);

    delete mol;
  }

  {
    RWMol *mol;
    mol = SmilesToMol("C1CCC2(C1)CC1CCC2CC1");
    REQUIRE(mol);

    unsigned int nSpiro = Descriptors::calcNumSpiroAtoms(*mol);
    CHECK(nSpiro == 1);

    unsigned int nBridgehead = Descriptors::calcNumBridgeheadAtoms(*mol);
    CHECK(nBridgehead == 2);

    delete mol;
  }

  {
    RWMol *mol;
    mol = SmilesToMol("CC1(C)CC2(C)CCC1(C)CC2");
    REQUIRE(mol);

    unsigned int nSpiro = Descriptors::calcNumSpiroAtoms(*mol);
    CHECK(nSpiro == 0);

    unsigned int nBridgehead = Descriptors::calcNumBridgeheadAtoms(*mol);
    CHECK(nBridgehead == 2);

    delete mol;
  }

  {  // test the atoms parameter
    RWMol *mol;
    mol = SmilesToMol("C1CCC2(C1)CC1CCC2CC1");
    REQUIRE(mol);

    std::vector<unsigned int> atoms;

    unsigned int nSpiro = Descriptors::calcNumSpiroAtoms(*mol, &atoms);
    CHECK(nSpiro == 1);
    CHECK(atoms.size() == nSpiro);
    CHECK(std::find(atoms.begin(), atoms.end(), 3) != atoms.end());

    // make sure that calling calcNumBridgeheadAtoms with a pre-existing atoms
    // vector clears it and fills it correctly
    unsigned int nBridgehead =
        Descriptors::calcNumBridgeheadAtoms(*mol, &atoms);
    CHECK(nBridgehead == 2);
    CHECK(atoms.size() == nBridgehead);
    CHECK(std::find(atoms.begin(), atoms.end(), 9) != atoms.end());
    CHECK(std::find(atoms.begin(), atoms.end(), 6) != atoms.end());

    delete mol;
  }
}

TEST_CASE("testGitHubIssue694", "[Descriptors]") {
  {
    ROMol *mol = SmilesToMol("[35Cl]");
    REQUIRE(mol);
    double mw = calcExactMW(*mol);
    CHECK(mw ==
          Catch::Approx(PeriodicTable::getTable()->getMassForIsotope(17, 35))
              .epsilon(0)
              .margin(.000001));
    delete mol;
    mol = SmilesToMol("[35Cl-]");
    REQUIRE(mol);
    mw = calcExactMW(*mol);
    CHECK(mw ==
          Catch::Approx(PeriodicTable::getTable()->getMassForIsotope(17, 35) +
                        constants::electronMass)
              .epsilon(0)
              .margin(.000001));
    delete mol;
    mol = SmilesToMol("[35Cl+]");
    REQUIRE(mol);
    mw = calcExactMW(*mol);
    CHECK(mw ==
          Catch::Approx(PeriodicTable::getTable()->getMassForIsotope(17, 35) -
                        constants::electronMass)
              .epsilon(0)
              .margin(.000001));
    delete mol;
    mol = SmilesToMol("[35Cl+2]");
    REQUIRE(mol);
    mw = calcExactMW(*mol);
    CHECK(mw ==
          Catch::Approx(PeriodicTable::getTable()->getMassForIsotope(17, 35) -
                        2 * constants::electronMass)
              .epsilon(0)
              .margin(.000001));
    delete mol;
  }
}

TEST_CASE("testProperties", "[Descriptors]") {
  {
    std::vector<std::string> all_names = Properties::getAvailableProperties();

    Properties sink;
    std::vector<std::string> names = sink.getPropertyNames();

    CHECK(names == all_names);

    RWMol *mol;
    mol = SmilesToMol("C1CCC2(C1)CC1CCC2CC1");
    std::vector<double> props = sink.computeProperties(*mol);

    std::vector<double> res;
    for (const auto &prop : all_names) {
      std::vector<std::string> props;
      props.push_back(prop);
      Properties property(props);
      std::vector<double> computedProps = property.computeProperties(*mol);
      CHECK(computedProps.size() == 1);
      res.push_back(computedProps[0]);
    }

    CHECK(props == res);
    delete mol;
  }
  {
    std::vector<std::string> names;
    names.emplace_back("NumSpiroAtoms");
    names.emplace_back("NumBridgeheadAtoms");
    Properties sink(names);
    std::vector<std::string> sink_names = sink.getPropertyNames();
    CHECK(names == sink_names);
    std::vector<double> res;
    res.push_back(1.);
    res.push_back(2.);

    RWMol *mol;
    mol = SmilesToMol("C1CCC2(C1)CC1CCC2CC1");
    REQUIRE(mol);
    // Test annotation as well
    std::vector<double> props = sink.computeProperties(*mol, true);

    CHECK(props == res);
    CHECK(mol->getProp<double>("NumSpiroAtoms") == 1.);
    CHECK(mol->getProp<double>("NumBridgeheadAtoms") == 2.);
    delete mol;

    mol = SmilesToMol("C1CCC2(C1)CC1CCC2CC1");
    REQUIRE(mol);
    // Test annotation as well
    sink.annotateProperties(*mol);
    CHECK(mol->getProp<double>("NumSpiroAtoms") == 1.);
    CHECK(mol->getProp<double>("NumBridgeheadAtoms") == 2.);
    delete mol;
  }

  {
    try {
      std::vector<std::string> names;
      names.emplace_back("FakeName");
      Properties sink(names);
      CHECK(0);  // should throw
    } catch (KeyErrorException &) {
    }
  }
}

TEST_CASE("testPropertyQueries", "[Descriptors]") {
  RWMol *mol;
  mol = SmilesToMol("C1CCC2(C1)CC1CCC2CC1");
  {
    PROP_RANGE_QUERY *query = makePropertyRangeQuery("exactmw", 50, 300);
    CHECK(query->Match(*mol));
    delete query;
  }
  {
    PROP_RANGE_QUERY *query = makePropertyRangeQuery("exactmw", 1000, 10300);
    CHECK(!query->Match(*mol));
    delete query;
  }

  {
    auto pq = std::unique_ptr<PROP_EQUALS_QUERY>(
        makePropertyQuery<PROP_EQUALS_QUERY>("exactmw", calcExactMW(*mol)));
    CHECK(pq->Match(*mol));

    pq = std::unique_ptr<PROP_EQUALS_QUERY>(
        makePropertyQuery<PROP_EQUALS_QUERY>("NumHBA", calcNumHBA(*mol)));
    CHECK(pq->Match(*mol));

    pq =
        std::unique_ptr<PROP_EQUALS_QUERY>(makePropertyQuery<PROP_EQUALS_QUERY>(
            "lipinskiHBA", calcLipinskiHBA(*mol)));
    CHECK(pq->Match(*mol));
  }
  delete mol;
}

TEST_CASE("testStereoCounting", "[Descriptors]") {
  const bool debugParse = false;
  const bool sanitize = false;
  ROMol *m = SmilesToMol("NC(C)(F)C(=O)O", debugParse, sanitize);
  CHECK(!m->hasProp(common_properties::_StereochemDone));

  std::vector<std::string> names;
  names.emplace_back("NumAtomStereoCenters");
  names.emplace_back("NumUnspecifiedAtomStereoCenters");
  Properties prop(names);

  // the stereo perception is done automatically:
  std::vector<double> res = prop.computeProperties(*m);
  CHECK(res[0] == 1);
  CHECK(res[1] == 1);

  delete m;
  m = SmilesToMol("NC(C)(F)C(=O)O", sanitize);
  res = prop.computeProperties(*m);
  CHECK(res[0] == 1);
  CHECK(res[1] == 1);
  delete m;
}

TEST_CASE("testUSRDescriptor", "[Descriptors]") {
  std::vector<double> descriptor(12);

  // no conformers
  ROMol *mol = SmilesToMol("C1CCCCC1");
  bool ok = false;
  try {
    USR(*mol, descriptor);
  } catch (ConformerException &) {
    ok = true;
  }
  delete mol;
  CHECK(ok);

  // number of atoms < 3
  mol = SmilesToMol("CC");
  ok = false;
  try {
    USR(*mol, descriptor);
  } catch (ValueErrorException &) {
    ok = true;
  }
  delete mol;
  CHECK(ok);

  // DESCRIPTOR
  // comparing to results produced by Adrian Schreyer's code
  // http://hg.adrianschreyer.eu/usrcat/src/70e075d93cd25370e7ef93301d0e28d49a0851c2/usrcat/geometry.py?at=default
  double refValues[12] = {2.37938524,  0.62181927, -0.89089872, 2.63773456,
                          1.1577952,   -0.6937349, 3.38248245,  1.59816952,
                          -0.72933115, 3.38248245, 1.59816952,  -0.72933115};
  std::vector<double> refUSR(refValues,
                             refValues + sizeof(refValues) / sizeof(double));
  std::string rdbase = getenv("RDBASE");
  std::string fname1 =
      rdbase + "/Code/GraphMol/Descriptors/test_data/cyclohexane.mol";
  mol = MolFileToMol(fname1, true, false, true);
  std::vector<double> myUSR(12);
  USR(*mol, myUSR);
  for (unsigned int i = 0; i < myUSR.size(); ++i) {
    CHECK(myUSR[i] == Catch::Approx(refUSR[i]).epsilon(0).margin(1e-4));
  }
  delete mol;
}

void testUSRScore() {
  // SCORE
  // descriptors and reference score from JCC (2007), 28, 1711-1723.
  double m1[12] = {4.44, 2.98,  1.04,   4.55, 4.70,  0.23,
                   8.30, 16.69, -22.97, 7.37, 15.64, 0.51};
  double m2[12] = {4.39, 3.11,  1.36,   4.50, 4.44,  0.09,
                   8.34, 16.78, -23.20, 7.15, 16.52, 0.13};
  std::vector<double> d1(m1, m1 + sizeof(m1) / sizeof(double));
  std::vector<double> d2(m2, m2 + sizeof(m2) / sizeof(double));
  std::vector<double> weights(1, 1.0);
  CHECK(calcUSRScore(d1, d2, weights) ==
        Catch::Approx(0.812).epsilon(0).margin(0.001));
}

void testUSRCATDescriptor() {
  std::vector<double> descriptor(12);

  // no conformers
  ROMol *mol = SmilesToMol("C1CCCCC1");
  bool ok = false;
  try {
    USR(*mol, descriptor);
  } catch (ConformerException &) {
    ok = true;
  }
  CHECK(ok);

  // number of atoms < 3
  mol = SmilesToMol("CC");
  ok = false;
  try {
    USR(*mol, descriptor);
  } catch (ValueErrorException &) {
    ok = true;
  }
  CHECK(ok);

  // DESCRIPTOR
  // comparing to results produced by Adrian Schreyer's code
  // http://hg.adrianschreyer.eu/usrcat/src/70e075d93cd2?at=default
  double refValues[60] = {
      2.37938524, 0.62181927, -0.89089872, 2.63773456, 1.1577952,  -0.6937349,
      3.38248245, 1.59816952, -0.72933115, 3.38248245, 1.59816952, -0.72933115,
      1.50000000, 0.00000000, -0.77827171, 1.86602540, 1.00893468, -0.89059233,
      3.02358914, 1.02718486, -0.64081261, 3.02358914, 1.02718486, -0.64081261,
      0.00000000, 0.00000000, 0.00000000,  0.00000000, 0.00000000, 0.00000000,
      0.00000000, 0.00000000, 0.00000000,  0.00000000, 0.00000000, 0.00000000,
      0.00000000, 0.00000000, 0.00000000,  0.00000000, 0.00000000, 0.00000000,
      0.00000000, 0.00000000, 0.00000000,  0.00000000, 0.00000000, 0.00000000,
      0.00000000, 0.00000000, 0.00000000,  0.00000000, 0.00000000, 0.00000000,
      0.00000000, 0.00000000, 0.00000000,  0.00000000, 0.00000000, 0.00000000};

  std::vector<double> refUSR(refValues,
                             refValues + sizeof(refValues) / sizeof(double));
  std::string rdbase = getenv("RDBASE");
  std::string fname1 =
      rdbase + "/Code/GraphMol/Descriptors/test_data/cyclohexane.mol";
  mol = MolFileToMol(fname1, true, false, true);
  std::vector<std::vector<unsigned int>> atomIds;
  std::vector<double> myUSR(12);
  USRCAT(*mol, myUSR, atomIds);
  for (unsigned int i = 0; i < myUSR.size(); ++i) {
    CHECK(myUSR[i] == Catch::Approx(refUSR[i]).epsilon(0).margin(1e-4));
  }

  atomIds.resize(4);
  unsigned int h[6] = {0, 1, 2, 3, 4, 5};
  std::vector<unsigned int> hydrophobic(h,
                                        h + sizeof(h) / sizeof(unsigned int));
  atomIds[0] = hydrophobic;
  USRCAT(*mol, myUSR, atomIds);
  for (unsigned int i = 0; i < myUSR.size(); ++i) {
    CHECK(myUSR[i] == Catch::Approx(refUSR[i]).epsilon(0).margin(1e-4));
  }
}

TEST_CASE("testGithub1702", "[Descriptors]") {
  std::vector<double> descriptor(12);

  ROMol *mol = SmilesToMol("C1CCCCC1");
  std::vector<double> dvals;
  AUTOCORR2D(*mol, dvals);
  CHECK(dvals.size() == 192);
  delete mol;
}

TEST_CASE("testGithub1973", "[Descriptors]") {
  {
    // Some examples from the original publication, including the non S and P
    // values calculated with RDKit (which match what's in table 3 of the
    // original publication) and then values with S and P contributions added by
    // hand.
    std::vector<std::string> smiles = {
        "Cc1ccccc1N1C(=O)c2cc(S(N)(=O)=O)c(Cl)cc2NC1C", "O=C(O)P(=O)(O)O",
        "O=C(O)c1cc(N=Nc2ccc(S(=O)(=O)Nc3ccccn3)cc2)ccc1O"};
    std::vector<double> orig_tpsa = {92.50, 94.83, 141.31};
    std::vector<double> new_tpsa = {100.88, 104.64, 149.69};
    for (unsigned int i = 0; i < smiles.size(); ++i) {
      std::unique_ptr<ROMol> mol(SmilesToMol(smiles[i]));
      REQUIRE(mol);
      auto oTPSA = calcTPSA(*mol);
      CHECK(oTPSA == Catch::Approx(orig_tpsa[i]).epsilon(0).margin(0.01));
      auto nTPSA = calcTPSA(*mol, true, true);
      // std::cerr << smiles[i] << " " << new_tpsa[i] << " " << nTPSA <<
      // std::endl;
      CHECK(nTPSA == Catch::Approx(new_tpsa[i]).epsilon(0).margin(0.01));
    }
  }
  {
    // Some examples constructed by hand
    std::vector<std::string> smiles = {"c1ccccc1S", "c1cscc1",    "CC(=S)C",
                                       "CSC",       "CS(=O)C",    "CP(C)C",
                                       "CP=O",      "CP(C)(C)=O", "C[PH](C)=O"};
    std::vector<double> orig_tpsa = {0,   0,     0,     0,    17.07,
                                     0.0, 17.07, 17.07, 17.07};
    std::vector<double> new_tpsa = {38.8,  28.24, 32.09, 25.30, 36.28,
                                    13.59, 51.21, 26.88, 40.54};
    for (unsigned int i = 0; i < smiles.size(); ++i) {
      std::unique_ptr<ROMol> mol(SmilesToMol(smiles[i]));
      REQUIRE(mol);
      auto oTPSA = calcTPSA(*mol);
      CHECK(oTPSA == Catch::Approx(orig_tpsa[i]).epsilon(0).margin(0.01));
      auto nTPSA = calcTPSA(*mol, true, true);
      // std::cerr << smiles[i] << " " << new_tpsa[i] << " " << nTPSA <<
      // std::endl;
      CHECK(nTPSA == Catch::Approx(new_tpsa[i]).epsilon(0).margin(0.01));
    }
  }
}

TEST_CASE("testGithub2948", "[Descriptors]") {
  {
    ROMol m;
    auto asa = calcLabuteASA(m);
    CHECK(asa == Catch::Approx(0).epsilon(0).margin(0.0001));
  }
}

TEST_CASE("testGithub8997", "[Descriptors]") {
  {
    auto m = "c1cccn1C"_smiles;
    REQUIRE(m);
    CHECK(calcNumHBA(*m) == 0);
  }
  {
    auto m = "c1cccc(=O)n1C"_smiles;
    REQUIRE(m);
    CHECK(calcNumHBA(*m) == 1);
  }
}

//-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
//
//-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
