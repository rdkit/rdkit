//
//  Copyright (C) 2016 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#ifdef _MSC_VER
// disable warnings about getenv in visual C++
#define _CRT_SECURE_NO_WARNINGS
#endif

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
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolSupplier.h>

#include <GraphMol/Descriptors/MolDescriptors3D.h>

using namespace RDKit;
using namespace RDKit::Descriptors;

bool compare(const std::string &inm, double ref, double val,
             double tol = 1e-3) {
  if (fabs(ref - val) > tol) {
    std::cerr << "value mismatch: " << inm << " " << ref << " " << val
              << std::endl;
  }
  return fabs(ref - val) < tol;
}

TEST_CASE("testPMI1", "[Descriptors]") {
  std::string pathName = getenv("RDBASE");
  std::string sdfName =
      pathName + "/Code/GraphMol/Descriptors/test_data/PBF_egfr.sdf";

  RDKit::SDMolSupplier reader(sdfName, true, false);
  std::string fName =
      pathName + "/Code/GraphMol/Descriptors/test_data/PMI_egfr.out";
  std::ifstream instrm(fName.c_str());
  while (!reader.atEnd()) {
    RDKit::ROMol *m = reader.next();
    REQUIRE(m);
    RDKit::ROMol mcpy(*m);
    std::string nm;
    m->getProp("_Name", nm);
    std::string inm;
    instrm >> inm;
    CHECK(inm == nm);
    double val;
    double pmi1_m, pmi2_m, pmi3_m, pmi1_nom, pmi2_nom, pmi3_nom;
    instrm >> pmi1_m;
    instrm >> pmi2_m;
    instrm >> pmi3_m;
    instrm >> pmi1_nom;
    instrm >> pmi2_nom;
    instrm >> pmi3_nom;

    val = RDKit::Descriptors::PMI1(*m);
    CHECK(compare(inm, pmi1_m, val));
    val = RDKit::Descriptors::PMI2(*m);
    CHECK(compare(inm, pmi2_m, val));
    val = RDKit::Descriptors::PMI3(*m);
    CHECK(compare(inm, pmi3_m, val));

    val = RDKit::Descriptors::PMI1(*m, -1, false);
    CHECK(compare(inm, pmi1_nom, val));
    val = RDKit::Descriptors::PMI2(*m, -1, false);
    CHECK(compare(inm, pmi2_nom, val));
    val = RDKit::Descriptors::PMI3(*m, -1, false);
    CHECK(compare(inm, pmi3_nom, val));

    // now try doing it in the reverse order to make sure caching doesn't
    // screw up.
    val = RDKit::Descriptors::PMI1(mcpy, -1, false);
    CHECK(compare(inm, pmi1_nom, val));
    val = RDKit::Descriptors::PMI2(mcpy, -1, false);
    CHECK(compare(inm, pmi2_nom, val));
    val = RDKit::Descriptors::PMI3(mcpy, -1, false);
    CHECK(compare(inm, pmi3_nom, val));
    val = RDKit::Descriptors::PMI1(mcpy);
    CHECK(compare(inm, pmi1_m, val));
    val = RDKit::Descriptors::PMI2(mcpy);
    CHECK(compare(inm, pmi2_m, val));
    val = RDKit::Descriptors::PMI3(mcpy);
    CHECK(compare(inm, pmi3_m, val));

    delete m;
  }
}

TEST_CASE("testPMIEdges", "[Descriptors]") {
  {
    std::string pathName = getenv("RDBASE");
    std::string sdfName =
        pathName + "/Code/GraphMol/Descriptors/test_data/linear.mol";

    RDKit::ROMol *m = MolFileToMol(sdfName);
    REQUIRE(m);
    double val;

    val = RDKit::Descriptors::PMI1(*m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::PMI2(*m);
    CHECK(fabs(val) >= 10);
    val = RDKit::Descriptors::PMI3(*m);
    CHECK(val >= 10);
    CHECK(RDKit::Descriptors::PMI3(*m) - RDKit::Descriptors::PMI2(*m) < 1e-2);

    delete m;
  }
  {
    std::string pathName = getenv("RDBASE");
    std::string sdfName =
        pathName + "/Code/GraphMol/Descriptors/test_data/linear_2atom.mol";

    RDKit::ROMol *m = MolFileToMol(sdfName);
    REQUIRE(m);
    double val;

    val = RDKit::Descriptors::PMI1(*m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::PMI2(*m);
    CHECK(fabs(val) >= 1);
    val = RDKit::Descriptors::PMI3(*m);
    CHECK(val >= 1);
    CHECK(RDKit::Descriptors::PMI3(*m) - RDKit::Descriptors::PMI2(*m) < 1e-2);

    delete m;
  }
  {
    std::string pathName = getenv("RDBASE");
    std::string sdfName =
        pathName + "/Code/GraphMol/Descriptors/test_data/planar.mol";

    RDKit::ROMol *m = MolFileToMol(sdfName);
    REQUIRE(m);

    CHECK(RDKit::Descriptors::PMI2(*m) - RDKit::Descriptors::PMI1(*m) < 1e-2);
    CHECK(RDKit::Descriptors::PMI3(*m) - RDKit::Descriptors::PMI1(*m) > 10);
    delete m;
  }
  {
    std::string pathName = getenv("RDBASE");
    std::string sdfName =
        pathName + "/Code/GraphMol/Descriptors/test_data/planar_3atom.mol";

    RDKit::ROMol *m = MolFileToMol(sdfName);
    REQUIRE(m);

    CHECK(RDKit::Descriptors::PMI2(*m) - RDKit::Descriptors::PMI1(*m) < 1e-2);
    CHECK(RDKit::Descriptors::PMI3(*m) - RDKit::Descriptors::PMI1(*m) > 1);
    delete m;
  }

  {
    RDKit::RWMol m;
    bool updateLabel = true;
    bool takeOwnership = true;
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addConformer(new RDKit::Conformer(m.getNumAtoms()));
    double val = RDKit::Descriptors::PMI1(m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::PMI2(m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::PMI3(m);
    CHECK(fabs(val) < 1e-4);
  }
}

TEST_CASE("testPMI2", "[Descriptors]") {
  std::string pathName = getenv("RDBASE");
  std::string sdfName =
      pathName + "/Code/GraphMol/Descriptors/test_data/pmi.sdf";

  RDKit::SDMolSupplier reader(sdfName, true, false);
  while (!reader.atEnd()) {
    RDKit::ROMol *mnoh = reader.next();
    REQUIRE(mnoh);
    bool explicitOnly = false, addCoords = true;
    RDKit::ROMol *m = MolOps::addHs(*mnoh, explicitOnly, addCoords);
    delete mnoh;
    double pmi1 = RDKit::Descriptors::PMI1(*m);
    double pmi2 = RDKit::Descriptors::PMI2(*m);
    double pmi3 = RDKit::Descriptors::PMI3(*m);

    double npr1 = RDKit::Descriptors::NPR1(*m);
    double npr2 = RDKit::Descriptors::NPR2(*m);

    // tolerances are coarse because the reference values come from MOE
    // and the placement of Hs is not identical
    CHECK(compare("pmi1", m->getProp<double>("pmi1"), pmi1, pmi1 / 100));
    CHECK(compare("pmi2", m->getProp<double>("pmi2"), pmi2, pmi2 / 100));
    CHECK(compare("pmi3", m->getProp<double>("pmi3"), pmi3, pmi3 / 100));

    CHECK(compare("npr1", m->getProp<double>("npr1"), npr1, npr1 / 100));
    CHECK(compare("npr2", m->getProp<double>("npr2"), npr2, npr2 / 100));
    delete m;
  }
}

TEST_CASE("testNPR1", "[Descriptors]") {
  std::string pathName = getenv("RDBASE");
  std::string sdfName =
      pathName + "/Code/GraphMol/Descriptors/test_data/PBF_egfr.sdf";
  RDKit::SDMolSupplier reader(sdfName, true, false);

  while (!reader.atEnd()) {
    RDKit::ROMol *m = reader.next();
    REQUIRE(m);
    RDKit::ROMol mcpy(*m);
    std::string nm;
    m->getProp("_Name", nm);

    double val;
    double pmi1_m, pmi2_m, pmi3_m, pmi1_nom, pmi2_nom, pmi3_nom;
    pmi1_m = RDKit::Descriptors::PMI1(*m);
    pmi2_m = RDKit::Descriptors::PMI2(*m);
    pmi3_m = RDKit::Descriptors::PMI3(*m);
    pmi1_nom = RDKit::Descriptors::PMI1(*m, -1, false);
    pmi2_nom = RDKit::Descriptors::PMI2(*m, -1, false);
    pmi3_nom = RDKit::Descriptors::PMI3(*m, -1, false);

    val = RDKit::Descriptors::NPR1(*m);
    compare(nm, pmi1_m / pmi3_m, val);
    val = RDKit::Descriptors::NPR2(*m);
    compare(nm, pmi2_m / pmi3_m, val);

    val = RDKit::Descriptors::NPR1(*m, -1, false);
    compare(nm, pmi1_nom / pmi3_nom, val);
    val = RDKit::Descriptors::NPR2(*m, -1, false);
    compare(nm, pmi2_nom / pmi3_nom, val);

    delete m;
  }
}

TEST_CASE("testNPREdges", "[Descriptors]") {
  {
    std::string pathName = getenv("RDBASE");
    std::string sdfName =
        pathName + "/Code/GraphMol/Descriptors/test_data/linear.mol";

    RDKit::ROMol *m = MolFileToMol(sdfName);
    REQUIRE(m);
    double val;

    val = RDKit::Descriptors::NPR1(*m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::NPR2(*m);
    CHECK(fabs(val - 1) < 1e-4);

    delete m;
  }
  {
    std::string pathName = getenv("RDBASE");
    std::string sdfName =
        pathName + "/Code/GraphMol/Descriptors/test_data/linear_2atom.mol";

    RDKit::ROMol *m = MolFileToMol(sdfName);
    REQUIRE(m);
    double val;

    val = RDKit::Descriptors::NPR1(*m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::NPR2(*m);
    CHECK(fabs(val - 1) < 1e-4);

    delete m;
  }
  {
    std::string pathName = getenv("RDBASE");
    std::string sdfName =
        pathName + "/Code/GraphMol/Descriptors/test_data/planar.mol";

    RDKit::ROMol *m = MolFileToMol(sdfName);
    REQUIRE(m);
    double val;

    val = RDKit::Descriptors::NPR1(*m);
    CHECK(fabs(val - 0.5) < 1e-4);
    val = RDKit::Descriptors::NPR2(*m);
    CHECK(fabs(val - 0.5) < 1e-4);

    delete m;
  }
  {
    std::string pathName = getenv("RDBASE");
    std::string sdfName =
        pathName + "/Code/GraphMol/Descriptors/test_data/planar_3atom.mol";

    RDKit::ROMol *m = MolFileToMol(sdfName);
    REQUIRE(m);
    double val;

    val = RDKit::Descriptors::NPR1(*m);
    CHECK(fabs(val - 0.5) < 1e-4);
    val = RDKit::Descriptors::NPR2(*m);
    CHECK(fabs(val - 0.5) < 1e-4);

    delete m;
  }
  {
    RDKit::RWMol m;
    bool updateLabel = true;
    bool takeOwnership = true;
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addConformer(new RDKit::Conformer(m.getNumAtoms()));
    double val = RDKit::Descriptors::NPR1(m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::NPR2(m);
    CHECK(fabs(val) < 1e-4);
  }
}

TEST_CASE("test3DVals", "[Descriptors]") {
  std::string rdbase = getenv("RDBASE");
  {  // a disc (benzene)
    std::string fName =
        rdbase + "/Code/GraphMol/MolTransforms/test_data/github1262_1.mol";
    RWMol *m = MolFileToMol(fName, true, false);
    REQUIRE(m);
    double val;

    val = RDKit::Descriptors::radiusOfGyration(*m);
    CHECK(fabs(val - 1.511) < 1e-2);
    val = RDKit::Descriptors::eccentricity(*m);
    CHECK(fabs(val - 0.866) < 1e-2);
    val = RDKit::Descriptors::asphericity(*m);
    CHECK(fabs(val - 0.25) < 1e-2);
    val = RDKit::Descriptors::spherocityIndex(*m);
    CHECK(fabs(val) < 1e-2);

    delete m;
  }
  {  // a rod (dimethyl acetylene)
    std::string fName =
        rdbase + "/Code/GraphMol/MolTransforms/test_data/github1262_2.mol";
    RWMol *m = MolFileToMol(fName, true, false);
    REQUIRE(m);
    double val;

    val = RDKit::Descriptors::radiusOfGyration(*m);
    CHECK(fabs(val - 1.686) < 1e-2);
    val = RDKit::Descriptors::eccentricity(*m);
    CHECK(fabs(val - 1.0) < 1e-2);
    val = RDKit::Descriptors::asphericity(*m);
    CHECK(fabs(val - 0.875) < 1e-2);
    val = RDKit::Descriptors::spherocityIndex(*m);
    // nothing really precise to say here
    CHECK(((0 < val) && (val < 0.25)));

    delete m;
  }
  {  // adamantane
    std::string fName =
        rdbase + "/Code/GraphMol/MolTransforms/test_data/github1262_3.mol";
    RWMol *m = MolFileToMol(fName, true, false);
    REQUIRE(m);
    double val;

    val = RDKit::Descriptors::radiusOfGyration(*m);
    CHECK(fabs(val - 1.827) < 1e-2);
    val = RDKit::Descriptors::eccentricity(*m);
    CHECK(fabs(val) < 1e-2);
    val = RDKit::Descriptors::asphericity(*m);
    CHECK(fabs(val) < 1e-2);
    val = RDKit::Descriptors::spherocityIndex(*m);
    CHECK(fabs(val - 1) < 1e-2);

    delete m;
  }
}

TEST_CASE("test3DEdges", "[Descriptors]") {
  {  // octahedron
    RDKit::RWMol m;
    bool updateLabel = true;
    bool takeOwnership = true;
    m.addAtom(new RDKit::Atom(1), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(1), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(1), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(1), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(1), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(1), updateLabel, takeOwnership);
    m.addConformer(new RDKit::Conformer(m.getNumAtoms()));
    m.getConformer().setAtomPos(0, RDGeom::Point3D(1, 0, 0));
    m.getConformer().setAtomPos(1, RDGeom::Point3D(-1, 0, 0));
    m.getConformer().setAtomPos(2, RDGeom::Point3D(0, 1, 0));
    m.getConformer().setAtomPos(3, RDGeom::Point3D(0, -1, 0));
    m.getConformer().setAtomPos(4, RDGeom::Point3D(0, 0, 1));
    m.getConformer().setAtomPos(5, RDGeom::Point3D(0, 0, -1));
    double val;
    val = RDKit::Descriptors::radiusOfGyration(m);
    CHECK(fabs(val) > 0.1);
    val = RDKit::Descriptors::eccentricity(m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::asphericity(m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::spherocityIndex(m);
    CHECK(fabs(1. - val) < 1e-4);
  }

  {
    RDKit::RWMol m;
    bool updateLabel = true;
    bool takeOwnership = true;
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addAtom(new RDKit::Atom(6), updateLabel, takeOwnership);
    m.addConformer(new RDKit::Conformer(m.getNumAtoms()));
    double val;
    val = RDKit::Descriptors::radiusOfGyration(m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::inertialShapeFactor(m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::eccentricity(m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::asphericity(m);
    CHECK(fabs(val) < 1e-4);
    val = RDKit::Descriptors::spherocityIndex(m);
    CHECK(fabs(val) < 1e-4);
  }
}

TEST_CASE("testInertialShapeFactor", "[Descriptors]") {
  {
    std::string pathName = getenv("RDBASE");
    std::string sdfName =
        pathName + "/Code/GraphMol/Descriptors/test_data/doravirine.mol";
    bool sanitize = true, removeHs = false;
    std::unique_ptr<RDKit::ROMol> m(MolFileToMol(sdfName, sanitize, removeHs));
    REQUIRE(m);

    auto pmi1 = RDKit::Descriptors::PMI1(*m);
    auto pmi2 = RDKit::Descriptors::PMI2(*m);
    auto pmi3 = RDKit::Descriptors::PMI3(*m);
    auto isf = RDKit::Descriptors::inertialShapeFactor(*m);
    CHECK(isf == Catch::Approx(pmi2 / (pmi1 * pmi3)).epsilon(0).margin(1e-4));
  }
}

//-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
//
//-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*-*
