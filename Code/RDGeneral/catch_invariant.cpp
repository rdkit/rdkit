//
//  Copyright (C) 2027 RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <functional>
#include <sstream>
#include <string>
#include <catch2/catch_all.hpp>
#include "Invariant.h"

namespace {
// Runs a check that fails on the given line of this file, and compares its
// error and what it logs with what is expected.
void checkFailure(const std::function<void()> &check, int line,
                  const std::string &prefix, const std::string &message,
                  const std::string &expression) {
  std::stringstream log;
  const bool wasEnabled = rdErrorLog->df_enabled;
  rdErrorLog->df_enabled = true;
  rdErrorLog->SetTee(log);
  bool thrown = false;
  try {
    check();
  } catch (const Invar::Invariant &error) {
    thrown = true;
    CHECK(error.what() == message);
    CHECK(error.getExpression() == expression);
    CHECK(error.getFile() == std::string(__FILE__));
    CHECK(error.getLine() == line);
    // A stack trace follows the description in builds that have one, and it
    // depends on where toString is called.
    const std::string description =
        prefix + "\n" + message + "\nViolation occurred on line " +
        std::to_string(line) + " in file " + __FILE__ +
        "\nFailed Expression: " + expression + "\n";
    CHECK(error.toString().starts_with(description));
    CHECK(log.str().find("\n\n****\n" + description) != std::string::npos);
    CHECK(log.str().ends_with("****\n\n"));
  }
  rdErrorLog->ClearTee();
  rdErrorLog->df_enabled = wasEnabled;
  CHECK(thrown);
}
}  // namespace

TEST_CASE("failed checks log and throw an Invariant") {
  const unsigned int index = 5;
  const size_t size = 3;
  const double value = 1.5;
  const std::string text = "a std::string";

  // clang-format off
  checkFailure([&]() { CHECK_INVARIANT(index < size, "bad") }, __LINE__, "Invariant Violation", "bad", "index < size");
  checkFailure([&]() { PRECONDITION(index < size, "bad") }, __LINE__, "Pre-condition Violation", "bad", "index < size");
  checkFailure([&]() { PRECONDITION(index < size, text + "!") }, __LINE__, "Pre-condition Violation", "a std::string!", "index < size");
  checkFailure([&]() { POSTCONDITION(index < size, "bad") }, __LINE__, "Post-condition Violation", "bad", "index < size");
  checkFailure([&]() { URANGE_CHECK(index, size) }, __LINE__, "Range Error", "index", "5 < 3");
  checkFailure([&]() { RANGE_CHECK(0, value, 1.0 + 0.25) }, __LINE__, "Range Error", "value", "0 <= 1.5 <= 1.25");
  checkFailure([&]() { TEST_ASSERT(index < size) }, __LINE__, "Test Assert", "Expression Failed: ", "index < size");
  checkFailure([&]() { UNDER_CONSTRUCTION("name") }, __LINE__, "Incomplete Code", "This routine is still under development", "name");
  // clang-format on
}

TEST_CASE("checks that pass evaluate their condition once") {
  int count = 0;
  CHECK_INVARIANT(++count, "bad");
  PRECONDITION(++count, "bad");
  POSTCONDITION(++count, "bad");
  TEST_ASSERT(++count);
  CHECK(count == 4);
  const unsigned int index = 2;
  URANGE_CHECK(index, 3);
  RANGE_CHECK(2, index, 2);
}
