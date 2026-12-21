//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <catch2/catch_all.hpp>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/ElectrostaticPotential/ElectrostaticPotential.h>
#include <RDGeneral/Exceptions.h>

#include <cmath>
#include <memory>
#include <vector>

using namespace RDKit;
using namespace RDKit::ElectrostaticPotential;
using RDGeom::Point3D;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {
constexpr double bohr = 0.529177210903;

// a molecule with one conformer holding the given atom positions
std::unique_ptr<RWMol> molWithCoords(const std::string &smiles,
                                     const std::vector<Point3D> &coords) {
  SmilesParserParams ps;
  ps.removeHs = false;
  std::unique_ptr<RWMol> mol(SmilesToMol(smiles, ps));
  REQUIRE(mol);
  REQUIRE(mol->getNumAtoms() == coords.size());
  auto *conf = new Conformer(mol->getNumAtoms());
  for (unsigned int i = 0; i < coords.size(); ++i) {
    conf->setAtomPos(i, coords[i]);
  }
  conf->set3D(true);
  mol->addConformer(conf, true);
  return mol;
}

// straightforward reference implementation, in atomic units
std::vector<double> referenceESP(const std::vector<Point3D> &atomPos,
                                 const std::vector<double> &charges,
                                 const std::vector<Point3D> &points) {
  std::vector<double> res;
  for (const auto &pt : points) {
    double v = 0.0;
    for (unsigned int i = 0; i < atomPos.size(); ++i) {
      v += charges[i] / ((pt - atomPos[i]).length() / bohr);
    }
    res.push_back(v);
  }
  return res;
}
}  // namespace

TEST_CASE("single point charge") {
  auto mol = molWithCoords("[Na+]", {Point3D(0, 0, 0)});
  std::vector<double> charges{1.0};

  SECTION("atomic units") {
    // one bohr from a unit charge the potential is 1 Hartree/e
    std::vector<Point3D> points{Point3D(bohr, 0, 0), Point3D(0, 0, -2 * bohr)};
    auto esp = computeESP(*mol, charges, points);
    REQUIRE(esp.size() == 2);
    CHECK_THAT(esp[0], WithinRel(1.0, 1e-12));
    CHECK_THAT(esp[1], WithinRel(0.5, 1e-12));
  }
  SECTION("kcal/mol") {
    // the familiar electrostatic constant: 332.0637 kcal A/(mol e^2)
    std::vector<Point3D> points{Point3D(0, 1.0, 0)};
    auto esp = computeESP(*mol, charges, points, -1, ESPUnits::KcalPerMol);
    REQUIRE(esp.size() == 1);
    CHECK_THAT(esp[0], WithinRel(332.0637, 1e-6));
  }
  SECTION("volts") {
    // e/(4 pi eps0) = 14.399645 V A
    std::vector<Point3D> points{Point3D(0, 0, 2.0)};
    auto esp = computeESP(*mol, charges, points, -1, ESPUnits::Volts);
    REQUIRE(esp.size() == 1);
    CHECK_THAT(esp[0], WithinRel(14.399645 / 2.0, 1e-6));
  }
  SECTION("charge sign and scaling") {
    std::vector<Point3D> points{Point3D(bohr, 0, 0)};
    auto esp = computeESP(*mol, std::vector<double>{-0.25}, points);
    REQUIRE(esp.size() == 1);
    CHECK_THAT(esp[0], WithinRel(-0.25, 1e-12));
  }
}

TEST_CASE("dipole") {
  // charges +q and -q 2 A apart along x
  auto mol = molWithCoords("[Na+].[Cl-]", {Point3D(-1, 0, 0), Point3D(1, 0, 0)});
  std::vector<double> charges{0.5, -0.5};
  std::vector<Point3D> points{
      Point3D(0, 0, 0),   Point3D(0, 3, 0),  Point3D(0, -1, 4),  // bisector
      Point3D(-3, 0, 0),  Point3D(3, 0, 0),                      // on axis
      Point3D(-2, 1, 0.5), Point3D(2, 1, 0.5)};
  auto esp = computeESP(*mol, charges, points);
  REQUIRE(esp.size() == points.size());
  // the potential vanishes on the perpendicular bisector plane
  CHECK_THAT(esp[0], WithinAbs(0.0, 1e-12));
  CHECK_THAT(esp[1], WithinAbs(0.0, 1e-12));
  CHECK_THAT(esp[2], WithinAbs(0.0, 1e-12));
  // and is antisymmetric through it
  CHECK(esp[3] > 0.0);
  CHECK_THAT(esp[3], WithinRel(-esp[4], 1e-12));
  CHECK_THAT(esp[5], WithinRel(-esp[6], 1e-12));
  // on axis at x=-3: 0.5/2 - 0.5/4 (A) -> atomic units
  CHECK_THAT(esp[3], WithinRel((0.5 / 2.0 - 0.5 / 4.0) * bohr, 1e-12));
}

TEST_CASE("water with surface points") {
  std::vector<Point3D> atomPos{Point3D(0.0, 0.0, 0.1173),
                               Point3D(0.0, 0.7572, -0.4692),
                               Point3D(0.0, -0.7572, -0.4692)};
  auto mol = molWithCoords("O([H])[H]", atomPos);
  REQUIRE(mol->getNumAtoms() == 3);
  std::vector<double> charges{-0.834, 0.417, 0.417};

  // points on a sphere of radius 3 A around the oxygen
  std::vector<Point3D> points;
  for (int i = 0; i < 12; ++i) {
    for (int j = 1; j < 6; ++j) {
      double phi = 2.0 * M_PI * i / 12;
      double theta = M_PI * j / 6;
      points.emplace_back(3.0 * std::sin(theta) * std::cos(phi),
                          3.0 * std::sin(theta) * std::sin(phi),
                          0.1173 + 3.0 * std::cos(theta));
    }
  }
  auto ref = referenceESP(atomPos, charges, points);
  auto esp = computeESP(*mol, charges, points);
  REQUIRE(esp.size() == points.size());
  for (unsigned int i = 0; i < esp.size(); ++i) {
    CHECK_THAT(esp[i], WithinRel(ref[i], 1e-12));
  }
  // the oxygen side is negative, the hydrogen side positive
  auto sides = computeESP(*mol, charges,
                          {Point3D(0, 0, 2.0), Point3D(0, 0, -2.0)});
  CHECK(sides[0] < 0.0);
  CHECK(sides[1] > 0.0);

  SECTION("multithreading gives the same results") {
    for (int numThreads : {2, 3, 7, 0, 1000}) {
      auto mtEsp =
          computeESP(*mol, charges, points, -1, ESPUnits::AtomicUnits,
                     numThreads);
      REQUIRE(mtEsp.size() == esp.size());
      for (unsigned int i = 0; i < esp.size(); ++i) {
        CHECK(mtEsp[i] == esp[i]);
      }
    }
  }
}

TEST_CASE("conformer selection") {
  auto mol = molWithCoords("[Na+]", {Point3D(0, 0, 0)});
  auto *conf2 = new Conformer(1);
  conf2->setAtomPos(0, Point3D(bohr, 0, 0));
  conf2->setId(5);
  mol->addConformer(conf2, false);

  std::vector<double> charges{1.0};
  std::vector<Point3D> points{Point3D(2 * bohr, 0, 0)};
  auto esp0 = computeESP(*mol, charges, points, 0);
  auto esp5 = computeESP(*mol, charges, points, 5);
  CHECK_THAT(esp0[0], WithinRel(0.5, 1e-12));
  CHECK_THAT(esp5[0], WithinRel(1.0, 1e-12));
  CHECK_THROWS_AS(computeESP(*mol, charges, points, 3), ConformerException);
}

TEST_CASE("edge cases") {
  auto mol = molWithCoords("[Na+].[Cl-]", {Point3D(-1, 0, 0), Point3D(1, 0, 0)});

  SECTION("no points") {
    auto esp = computeESP(*mol, {1.0, -1.0}, {});
    CHECK(esp.empty());
  }
  SECTION("wrong number of charges") {
    std::vector<Point3D> points{Point3D(0, 0, 0)};
    CHECK_THROWS_AS(computeESP(*mol, {1.0}, points), ValueErrorException);
    CHECK_THROWS_AS(computeESP(*mol, {1.0, 0.0, 0.0}, points),
                    ValueErrorException);
  }
  SECTION("no conformer") {
    std::unique_ptr<RWMol> noConf(SmilesToMol("CC"));
    REQUIRE(noConf);
    CHECK_THROWS_AS(computeESP(*noConf, {0.1, -0.1}, {Point3D(0, 0, 0)}),
                    ConformerException);
  }
  SECTION("point on an uncharged atom") {
    auto esp =
        computeESP(*mol, {0.0, -1.0}, {Point3D(-1, 0, 0)}, -1,
                   ESPUnits::KcalPerMol);
    REQUIRE(esp.size() == 1);
    CHECK(std::isfinite(esp[0]));
    CHECK_THAT(esp[0], WithinRel(-332.0637 / 2.0, 1e-6));
  }
  SECTION("point on a charged atom") {
    auto esp = computeESP(*mol, {1.0, -1.0}, {Point3D(-1, 0, 0)});
    REQUIRE(esp.size() == 1);
    CHECK(std::isinf(esp[0]));
    CHECK(esp[0] > 0.0);
  }
}
