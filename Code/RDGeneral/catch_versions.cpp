//
//  Copyright (C) 2026 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>

#include "versions.h"

TEST_CASE("GitHub #10076: RDKIT_VERSION is substituted by CMake",
          "[RDGeneral][versions]") {
  // Extra spaces in @RDKit_Year @ and friends stop CMake from substituting
  // the version tokens, and this expression then fails to compile.
  constexpr int version = RDKIT_VERSION;
  const int year = version / 1000;
  const int month = (version % 1000) / 10;
  const int revision = version % 10;

  CHECK(version > 0);
  CHECK(year >= 2018);
  CHECK(month >= 1);
  CHECK(month <= 12);
  CHECK(revision >= 0);
  CHECK(version == RDKIT_VERSION_CHECK(year, month, revision));
}
