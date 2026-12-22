//
//  Copyright (c) 2025 Glysade Inc and other RDkit contributors
//  All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above
//       copyright notice, this list of conditions and the following
//       disclaimer in the documentation and/or other materials provided
//       with the distribution.
//     * Neither the name of Novartis Institutes for BioMedical Research Inc.
//       nor the names of its contributors may be used to endorse or promote
//       products derived from this software without specific prior written
//       permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//

#include "chemdraw.h"
#include <catch2/catch_all.hpp>
#include "RDGeneral/test.h"
#include <RDGeneral/Invariant.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <RDGeneral/FileParseException.h>
#include <boost/algorithm/string.hpp>
#include <RDGeneral/BadFileException.h>
#include <GraphMol/SmilesParse/CanonicalizeStereoGroups.h>

using namespace RDKit;
using namespace RDKit::v2;

TEST_CASE("Round TRIP") {
  std::string path =
      std::string(getenv("RDBASE")) + "/Code/GraphMol/test_data/";
  std::string code_path = std::string(getenv("RDBASE"));

  // Eventually this catch test is to see if round tripping mol 3d -> chemdraw
  // returns
  //  reasonable coords, however chemdraw seems to forget about the original
  //  scale
  //   and converts to pixel drawing coords, so this test is kind of meaningless
  SECTION("3D structs") {
    auto fname =
        code_path + "/Code/GraphMol/FileParsers/test_data/Issue3514824.mol";
    auto mol = MolFileToMol(fname);
    REQUIRE(mol);
    auto &conf = mol->getConformer(0);
    for (auto bond : mol->bonds()) {
      auto p1 = conf.getAtomPos(bond->getBeginAtomIdx());
      auto p2 = conf.getAtomPos(bond->getEndAtomIdx());
      auto length = (p1 - p2).length();
      std::cerr << bond->getIdx() << " : " << length << std::endl;
      ;
    }
    std::cerr << "----------" << std::endl;
    {
      auto fname2 =
          code_path + "/Code/GraphMol/FileParsers/test_data/Issue3514824.cdxml";
      auto mols = MolsFromChemDrawFile(fname2);
      auto &conf2 = mols[0]->getConformer(0);
      for (auto bond : mols[0]->bonds()) {
        auto p1 = conf2.getAtomPos(bond->getBeginAtomIdx());
        auto p2 = conf2.getAtomPos(bond->getEndAtomIdx());
        auto length = (p1 - p2).length();
        std::cerr << bond->getIdx() << " : " << length << std::endl;
      }
    }
    std::cerr << "----------" << std::endl;
    {
      auto cdx = MolToChemDrawBlock(*mol);
      auto mols = MolsFromChemDrawBlock(cdx);
      auto &conf2 = mols[0]->getConformer(0);
      for (auto bond : mols[0]->bonds()) {
        auto p1 = conf2.getAtomPos(bond->getBeginAtomIdx());
        auto p2 = conf2.getAtomPos(bond->getEndAtomIdx());
        auto length = (p1 - p2).length();
        std::cerr << bond->getIdx() << " : " << length << std::endl;
      }
    }
    delete mol;
  }
}

namespace {
std::unique_ptr<RWMol> readMolFileWithHs(const std::string &fname) {
  FileParsers::MolFileParserParams ps;
  ps.removeHs = false;
  return FileParsers::MolFromMolFile(fname, ps);
}

// Compares two conformers of the same molecule (same atom order) using their
// interatomic distances, which ignores rotation, translation and the page
// placement ChemDraw applies. Returns {scale, shape}:
//  scale is the least-squares error
// shape the largest remaining distance error
std::pair<double, double> compareGeometry(const ROMol &mol, const ROMol &ref) {
  REQUIRE(mol.getNumAtoms() == ref.getNumAtoms());
  const auto &c1 = mol.getConformer();
  const auto &c2 = ref.getConformer();
  std::vector<std::pair<double, double>> dists;
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    REQUIRE(mol.getAtomWithIdx(i)->getAtomicNum() ==
            ref.getAtomWithIdx(i)->getAtomicNum());
    for (unsigned int j = i + 1; j < mol.getNumAtoms(); ++j) {
      dists.emplace_back((c1.getAtomPos(i) - c1.getAtomPos(j)).length(),
                         (c2.getAtomPos(i) - c2.getAtomPos(j)).length());
    }
  }
  double num = 0.0, den = 0.0;
  for (const auto &[d1, d2] : dists) {
    num += d1 * d2;
    den += d1 * d1;
  }
  const double scale = num / den;
  double shape = 0.0;
  for (const auto &[d1, d2] : dists) {
    shape = std::max(shape, std::abs(scale * d1 - d2));
  }
  return {scale, shape};
}
}  // namespace

TEST_CASE("ChemDraw 3D coordinates") {
  const std::string stereoPath =
      std::string(getenv("RDBASE")) + "/External/ChemDraw/test_data/stereo/";
  // stereoN-3d.mol: RDKit-embedded 3D structure
  // stereoN-3d.cdxml: that file opened and saved by ChemDraw 23.1
  // stereoN-3d-roundtrip.mol: the CDXML exported to MOL by ChemDraw
  // stereo1-3d-bond-length-scaled.cdxml: the drawing scaled up in ChemDraw,
  //   which scales the stored 3D coordinates too
  // In each CDXML one atom has z == 0 and ChemDraw omits its xyz attribute.
  const ChemDrawParserParams keepHs(true, false, CDXFormat::AUTO);
  const std::vector<std::pair<std::string, std::string>> cases{
      {"stereo1-3d.cdxml", "stereo1-3d.mol"},
      {"stereo1-3d-bond-length-scaled.cdxml", "stereo1-3d.mol"},
      {"stereo2-3d.cdxml", "stereo2-3d.mol"},
      {"stereo3-3d.cdxml", "stereo3-3d.mol"},
  };

  for (const auto &[cdxml, molfile] : cases) {
    SECTION("stereo is not mirrored: " + cdxml) {
      auto ref = FileParsers::MolFromMolFile(stereoPath + molfile);
      REQUIRE(ref);
      auto mols = MolsFromChemDrawFile(stereoPath + cdxml);
      REQUIRE(mols.size() == 1);
      REQUIRE(mols[0]->getNumConformers() == 1);
      CHECK(mols[0]->getConformer().is3D());
      CHECK(MolToSmiles(*mols[0]) == MolToSmiles(*ref));
    }
    SECTION("geometry and Angstrom scale are recovered: " + cdxml) {
      auto ref = readMolFileWithHs(stereoPath + molfile);
      REQUIRE(ref);
      auto mols = MolsFromChemDrawFile(stereoPath + cdxml, keepHs);
      REQUIRE(mols.size() == 1);
      auto [scale, shape] = compareGeometry(*mols[0], *ref);
      // the scale comes from a fit to covalent radii, so it is approximate
      CHECK_THAT(scale, Catch::Matchers::WithinAbs(1.0, 0.05));
      // a z == 0 atom read without its z, or a missing atom, would show here
      CHECK(shape < 0.01);
    }
  }

  for (const auto stem : {"stereo1", "stereo2", "stereo3"}) {
    SECTION(std::string("write/read round trip: ") + stem) {
      auto mol = readMolFileWithHs(stereoPath + stem + "-3d.mol");
      REQUIRE(mol);
      for (auto format : {CDXFormat::CDXML, CDXFormat::CDX}) {
        auto block = MolToChemDrawBlock(*mol, format);
        auto mols = MolsFromChemDrawBlock(
            block, ChemDrawParserParams(true, false, format));
        REQUIRE(mols.size() == 1);
        CHECK(mols[0]->getConformer().is3D());
        CHECK(MolToSmiles(*mols[0]) == MolToSmiles(*mol));
        auto [scale, shape] = compareGeometry(*mols[0], *mol);
        CHECK_THAT(scale, Catch::Matchers::WithinAbs(1.0, 0.05));
        CHECK(shape < 0.01);
      }
    }
  }

  SECTION("Issue3514824: 3D CDXML saved by ChemDraw is not mirrored") {
    const std::string fileParsersPath =
        std::string(getenv("RDBASE")) + "/Code/GraphMol/FileParsers/test_data/";
    auto ref =
        FileParsers::MolFromMolFile(fileParsersPath + "Issue3514824.mol");
    REQUIRE(ref);
    auto mols = MolsFromChemDrawFile(fileParsersPath + "Issue3514824.cdxml");
    REQUIRE(mols.size() == 1);
    CHECK(MolToSmiles(*mols[0]) == MolToSmiles(*ref));
  }
}
