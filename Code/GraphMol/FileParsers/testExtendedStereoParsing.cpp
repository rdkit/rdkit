//
//  Copyright (C) 2018 T5 Informatics GmbH
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/RDLog.h>
#include <catch2/catch_all.hpp>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/StereoGroup.h>
#include "FileParsers.h"
#include <GraphMol/FileParsers/MolFileStereochem.h>
#include <RDGeneral/FileParseException.h>
#include <RDGeneral/BadFileException.h>
#include <clocale>
#include <cstdlib>

#include <string>
#include <fstream>
#include <memory>

using namespace RDKit;

std::unique_ptr<RWMol> readTestFile(const std::string &baseName) {
  std::string rdbase = getenv("RDBASE");
  std::string fName =
      rdbase + "/Code/GraphMol/FileParsers/test_data/" + baseName;
  auto m = MolFileToMol(fName);
  return std::unique_ptr<RWMol>(m);
}

void testOr() {

  auto m = readTestFile("two_centers_or.mol");
  REQUIRE(m.get());
  CHECK(m->getNumAtoms() == 8);

  auto stereo_groups = m->getStereoGroups();
  CHECK(stereo_groups.size() == 2);
  CHECK(stereo_groups[0].getGroupType() ==
              RDKit::StereoGroupType::STEREO_ABSOLUTE);
  CHECK(stereo_groups[0].getReadId() == 0u);
  CHECK(stereo_groups[0].getWriteId() == 0u);
  CHECK(stereo_groups[0].getAtoms().size() == 1u);
  CHECK(stereo_groups[1].getGroupType() ==
              RDKit::StereoGroupType::STEREO_OR);
  CHECK(stereo_groups[1].getReadId() == 1u);
  CHECK(stereo_groups[1].getWriteId() == 0u);
  CHECK(stereo_groups[1].getAtoms().size() == 2u);

  forwardStereoGroupIds(*m);
  stereo_groups = m->getStereoGroups();
  CHECK(stereo_groups[0].getWriteId() == 0u);
  CHECK(stereo_groups[1].getWriteId() == 1u);

}

void testAnd() {

  auto m = readTestFile("two_centers_and.mol");
  REQUIRE(m.get());
  CHECK(m->getNumAtoms() == 8);

  auto stereo_groups = m->getStereoGroups();
  CHECK(stereo_groups.size() == 2);
  CHECK(stereo_groups[0].getGroupType() ==
              RDKit::StereoGroupType::STEREO_ABSOLUTE);
  CHECK(stereo_groups[0].getReadId() == 0u);
  CHECK(stereo_groups[1].getGroupType() ==
              RDKit::StereoGroupType::STEREO_AND);
  CHECK(stereo_groups[1].getReadId() == 1u);

  forwardStereoGroupIds(*m);
  stereo_groups = m->getStereoGroups();
  CHECK(stereo_groups[0].getWriteId() == 0u);
  CHECK(stereo_groups[1].getWriteId() == 1u);

}

void testWrite() {

  auto m0 = readTestFile("two_centers_and.mol");
  REQUIRE(m0.get());
  std::string block = RDKit::MolToMolBlock(*m0);
  auto m1 = RDKit::MolBlockToMol(block);

  // Check that the extended stereo information has the same extended stereo
  // types and same atoms marked for extended stereo.
  auto stereo_groups0 = m0->getStereoGroups();
  auto stereo_groups1 = m1->getStereoGroups();
  CHECK(stereo_groups0.size() == stereo_groups1.size());

  for (unsigned i = 0u; i < 2; ++i) {
    CHECK(stereo_groups0[i].getGroupType() ==
                stereo_groups1[i].getGroupType());
    CHECK(stereo_groups0[i].getAtoms().size() ==
                stereo_groups1[i].getAtoms().size());
    for (auto &&atom0 = stereo_groups0[i].getAtoms().begin(),
              atom1 = stereo_groups1[i].getAtoms().begin();
         atom0 != stereo_groups0[i].getAtoms().end(); ++atom0, ++atom1) {
      CHECK((*atom0)->getIdx() == (*atom1)->getIdx());
    }
  }
  delete (m1);

}

TEST_CASE("Extended stereo parsing") {
  testOr();
  testAnd();
  testWrite();
}
