//
//  Copyright (C) 2026 Brian Kelley
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>

#include <locale>
#include <sstream>
#include <string>

#include "LocaleSwitcher.h"

using RDKit::Utils::LocaleSwitcher;

namespace {
// a decimal comma and a thousands separator between every digit, so that
// numbers written with it can't be read back with the classic locale
struct CommaNumpunct : std::numpunct<char> {
  char do_decimal_point() const override { return ','; }
  char do_thousands_sep() const override { return '.'; }
  std::string do_grouping() const override { return "\1"; }
};
const std::locale &commaLocale() {
  static const std::locale loc(std::locale::classic(), new CommaNumpunct);
  return loc;
}
}  // namespace

TEST_CASE("LocaleSwitcher switches streams") {
  SECTION("writing") {
    std::ostringstream os;
    os.imbue(commaLocale());
    os << 0.25 << " " << 12;
    CHECK(os.str() == "0,25 1.2");
    os.str("");
    {
      LocaleSwitcher ls(os);
      CHECK(os.getloc() == std::locale::classic());
      os << 0.25 << " " << 12;
      CHECK(os.str() == "0.25 12");
    }
    // the stream's own locale is back
    CHECK(os.getloc() == commaLocale());
    os.str("");
    os << 0.25;
    CHECK(os.str() == "0,25");
  }
  SECTION("reading") {
    std::istringstream is("0.25");
    is.imbue(commaLocale());
    double d = 0.0;
    {
      LocaleSwitcher ls(is);
      is >> d;
    }
    CHECK(d == 0.25);
    CHECK(is.getloc() == commaLocale());
  }
  SECTION("nesting") {
    std::ostringstream os;
    os.imbue(commaLocale());
    {
      LocaleSwitcher outer(os);
      {
        LocaleSwitcher inner(os);
        os << 0.5;
      }
      // still classic until the outer switcher goes
      CHECK(os.getloc() == std::locale::classic());
      os << " " << 0.5;
    }
    CHECK(os.str() == "0.5 0.5");
    CHECK(os.getloc() == commaLocale());
  }
}
