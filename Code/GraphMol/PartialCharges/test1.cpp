//
//  Copyright (C) 2015 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//

// std bits
#include <catch2/catch_all.hpp>
#include <RDGeneral/test.h>

// RD bits
#include <GraphMol/RDKitBase.h>
#include "GasteigerCharges.h"
#include "GasteigerParams.h"

#include <GraphMol/SmilesParse/SmilesParse.h>

using namespace RDKit;

void testGitHubIssue485() {
  ;
  ;

  {
    std::string smi = "CC.S(F)(F)(F)(F)(F)F";
    ROMol *mol = SmilesToMol(smi);
    std::vector<double> charges(mol->getNumAtoms(), 0);
    computeGasteigerCharges(*mol, charges, 12, true);
    CHECK(charges[0] == charges[0]);  // test for nan
    CHECK(charges[2] == charges[2]);  // test for nan

    delete mol;
  }
  {
    std::string smi = "CCS(F)(F)(F)(F)F";
    ROMol *mol = SmilesToMol(smi);
    std::vector<double> charges(mol->getNumAtoms(), 0);
    computeGasteigerCharges(*mol, charges, 12, true);
    CHECK(charges[0] == charges[0]);  // test for nan
    CHECK(charges[2] == charges[2]);  // test for nan

    delete mol;
  }
  ;
}

TEST_CASE("PartialCharges test1") {
  testGitHubIssue485();
}
