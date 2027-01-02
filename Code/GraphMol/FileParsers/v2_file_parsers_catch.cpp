//
//  Copyright (C) 2024 Greg Landrum and other RDKit contributors
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <sstream>
#include <string>

#include "RDGeneral/test.h"
#include <catch2/catch_all.hpp>
#include <RDGeneral/FileParseException.h>
#include <RDGeneral/Invariant.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/FileParsers/MolWriters.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>

using namespace RDKit;

using namespace RDKit::v2::FileParsers;

TEST_CASE("expandAttachmentPoints") {
  SECTION("basics") {
    std::string mb = R"CTAB(
  Mrv2211 02082417032D          

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C -4.7083 3.25 0 0
M  V30 2 O -3.3747 4.02 0 0 ATTCHPT=1
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 END CTAB
M  END
)CTAB";
    auto mol{MolFromMolBlock(mb)};
    REQUIRE(mol);
    CHECK(mol->getNumAtoms() == 2);
    MolFileParserParams ps;
    ps.expandAttachmentPoints = true;
    auto mol2{MolFromMolBlock(mb, ps)};
    REQUIRE(mol2);
    CHECK(mol2->getNumAtoms() == 3);
    SmilesWriteParams sps;
    CHECK(MolToCXSmiles(*mol2, sps,
                        SmilesWrite::CXSmilesFields::CX_ALL_BUT_COORDS) ==
          "*OC |$_AP1;;$|");
    // verify coords too
    CHECK(MolToCXSmiles(*mol2) ==
          "*OC |(-2.50869,4.52002,;-3.3747,4.02,;-4.7083,3.25,),$_AP1;;$|");
  }
}

TEST_CASE("empty column names in SmilesMolSupplier") {
  std::string rdbase = getenv("RDBASE");

  std::string fName =
      rdbase + "/Code/GraphMol/FileParsers/test_data/s1p_chembldoc89753.txt";
  SmilesMolSupplierParams params;
  params.delimiter = ",";
  params.smilesColumn = 9;
  params.nameColumn = 10;
  v2::FileParsers::SmilesMolSupplier suppl(fName, params);
  auto mol = suppl.next();
  REQUIRE(mol);
  CHECK(mol->hasProp("_Name"));
  CHECK(mol->hasProp("Column_0"));
}

TEST_CASE("claimed atom counts do not size parser allocations") {
  // The counts lines of these truncated inputs claim 100M atoms. The
  // parsers used to size conformers/index vectors from that claim
  // before reading any atom line, forcing multi-GB allocations from
  // a few dozen input bytes. They should now fail on the missing
  // atom lines without allocating in proportion to the claim.
  SECTION("xyz") {
    CHECK_THROWS_AS(MolFromXYZBlock("100000000\ncomment\n"),
                    FileParseException);
  }
  SECTION("mol2") {
    const std::string block =
        "@<TRIPOS>MOLECULE\n"
        "poc\n"
        "100000000 0\n"
        "SMALL\n"
        "NO_CHARGES\n"
        "@<TRIPOS>ATOM\n";
    Mol2ParserParams ps;
    ps.sanitize = false;
    CHECK_THROWS_AS(MolFromMol2Block(block, ps), FileParseException);
  }
  SECTION("v3000 mol block") {
    const std::string block =
        "\n"
        "  Mrv2014 01010000002D\n"
        "\n"
        "  0  0  0     0  0            999 V3000\n"
        "M  V30 BEGIN CTAB\n"
        "M  V30 COUNTS 100000000 0 0 0 0\n"
        // Truncate right after BEGIN ATOM: with END ATOM present the
        // parser would read it as the first of the claimed atom lines
        // and fail with an Invariant (element "ATOM"), not a
        // FileParseException.
        "M  V30 BEGIN ATOM\n";
    MolFileParserParams ps;
    ps.sanitize = false;
    CHECK_THROWS_AS(MolFromMolBlock(block, ps), FileParseException);
  }
  SECTION("tpl") {
    std::istringstream in("format\ncomment\n100000000 0\n");
    unsigned int line = 0;
    TPLParserParams ps;
    ps.sanitize = false;
    CHECK_THROWS_AS(MolFromTPLDataStream(in, line, ps), FileParseException);
  }
  SECTION("valid inputs still get full conformers") {
    auto xyz = MolFromXYZBlock(
        "5\nmethane\n"
        "C 0 0 0\n"
        "H 0.63 0.63 0.63\n"
        "H -0.63 -0.63 0.63\n"
        "H -0.63 0.63 -0.63\n"
        "H 0.63 -0.63 -0.63\n");
    REQUIRE(xyz);
    CHECK(xyz->getNumAtoms() == 5);
    CHECK(xyz->getConformer().getNumAtoms() == 5);
    CHECK(xyz->getConformer().getAtomPos(1).x == Catch::Approx(0.63));

    MolFileParserParams ps;
    ps.sanitize = false;
    auto v3000 = MolFromMolBlock(
        "\n"
        "  Mrv2014 01010000002D\n"
        "\n"
        "  0  0  0     0  0            999 V3000\n"
        "M  V30 BEGIN CTAB\n"
        "M  V30 COUNTS 2 1 0 0 0\n"
        "M  V30 BEGIN ATOM\n"
        "M  V30 1 C -4.7083 3.25 0 0\n"
        "M  V30 2 O -3.3747 4.02 0 0\n"
        "M  V30 END ATOM\n"
        "M  V30 BEGIN BOND\n"
        "M  V30 1 1 1 2\n"
        "M  V30 END BOND\n"
        "M  V30 END CTAB\n"
        "M  END\n",
        ps);
    REQUIRE(v3000);
    CHECK(v3000->getNumAtoms() == 2);
    CHECK(v3000->getConformer().getNumAtoms() == 2);
    CHECK(v3000->getConformer().getAtomPos(0).x ==
          Catch::Approx(-4.7083));

    Mol2ParserParams mps;
    mps.sanitize = false;
    mps.removeHs = false;
    auto mol2 = MolFromMol2Block(
        "@<TRIPOS>MOLECULE\n"
        "methane\n"
        "5 4\n"
        "SMALL\n"
        "NO_CHARGES\n"
        "@<TRIPOS>ATOM\n"
        "1 C 0.000 0.000 0.000 C.3\n"
        "2 H 0.630 0.630 0.630 H\n"
        "3 H -0.630 -0.630 0.630 H\n"
        "4 H -0.630 0.630 -0.630 H\n"
        "5 H 0.630 -0.630 -0.630 H\n"
        "@<TRIPOS>BOND\n"
        "1 1 2 1\n"
        "2 1 3 1\n"
        "3 1 4 1\n"
        "4 1 5 1\n",
        mps);
    REQUIRE(mol2);
    CHECK(mol2->getNumAtoms() == 5);
    CHECK(mol2->getNumBonds() == 4);
    CHECK(mol2->getConformer().getNumAtoms() == 5);
    CHECK(mol2->getConformer().getAtomPos(1).x == Catch::Approx(0.63));
  }
}
