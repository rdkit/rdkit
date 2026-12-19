//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <RDGeneral/test.h>
#include <catch2/catch_all.hpp>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <RDGeneral/FileParseException.h>
#include "MarvinParser.h"

using namespace RDKit;

TEST_CASE("bonds with the wrong number of atomRefs2", "[mrv]") {
  std::string prefix =
      R"MRV(<cml><MDocument><MChemicalStruct><molecule molID="m1"><atomArray>)MRV"
      R"MRV(<atom id="a1" elementType="C" x2="0" y2="0"/>)MRV"
      R"MRV(<atom id="a2" elementType="C" x2="1" y2="0"/>)MRV"
      R"MRV(</atomArray><bondArray>)MRV";
  std::string suffix =
      R"MRV(</bondArray></molecule></MChemicalStruct></MDocument></cml>)MRV";

  SECTION("two atom refs is fine") {
    auto mol = v2::MarvinParser::MolFromMrvBlock(
        prefix + R"MRV(<bond id="b1" atomRefs2="a1 a2" order="1"/>)MRV" +
        suffix);
    REQUIRE(mol);
    CHECK(mol->getNumBonds() == 1);
  }
  SECTION("one atom ref") {
    CHECK_THROWS_AS(
        v2::MarvinParser::MolFromMrvBlock(
            prefix + R"MRV(<bond id="b1" atomRefs2="a1" order="1"/>)MRV" +
            suffix),
        FileParseException);
  }
  SECTION("no atomRefs2 attribute") {
    CHECK_THROWS_AS(v2::MarvinParser::MolFromMrvBlock(
                        prefix + R"MRV(<bond id="b1" order="1"/>)MRV" + suffix),
                    FileParseException);
  }
  SECTION("three atom refs") {
    CHECK_THROWS_AS(
        v2::MarvinParser::MolFromMrvBlock(
            prefix + R"MRV(<bond id="b1" atomRefs2="a1 a2 a1" order="1"/>)MRV" +
            suffix),
        FileParseException);
  }
}
