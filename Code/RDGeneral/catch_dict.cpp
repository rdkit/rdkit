//
//  Copyright (C) 2021-2026 Greg Landrum
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <string>
#include <catch2/catch_all.hpp>
#include "Dict.h"
#include "RDProps.h"
#include "Exceptions.h"
using namespace std::string_literals;

TEST_CASE("Dict move semantics") {
  RDKit::Dict d1;
  d1.setVal("foo"s, 1);
  d1.setVal("bar"s, "yep");
  SECTION("move constructor") {
    CHECK(d1.hasVal("foo"s));
    CHECK(d1.hasVal("bar"s));
    CHECK(d1.getVal<std::string>("bar"s) == "yep"s);
    auto d2 = std::move(d1);
    CHECK(d2.hasVal("foo"s));
    CHECK(d2.hasVal("bar"s));
    CHECK(d2.getVal<std::string>("bar"s) == "yep"s);
    CHECK(!d1.hasVal("foo"s));
    CHECK(!d1.hasVal("bar"s));
  }
  SECTION("move assignment") {
    CHECK(d1.hasVal("foo"s));
    CHECK(d1.hasVal("bar"s));
    CHECK(d1.getVal<std::string>("bar"s) == "yep"s);
    RDKit::Dict d2;
    d2 = std::move(d1);
    CHECK(d2.hasVal("foo"s));
    CHECK(d2.hasVal("bar"s));
    CHECK(d2.getVal<std::string>("bar"s) == "yep"s);
    CHECK(!d1.hasVal("foo"s));
    CHECK(!d1.hasVal("bar"s));
  }
}

TEST_CASE("RDProps move semantics") {
  RDKit::RDProps d1;
  d1.setProp("foo"s, 1);
  d1.setProp("bar"s, "yep");
  SECTION("move constructor") {
    CHECK(d1.hasProp("foo"s));
    CHECK(d1.hasProp("bar"s));
    CHECK(d1.getProp<std::string>("bar"s) == "yep"s);
    auto d2 = std::move(d1);
    CHECK(d2.hasProp("foo"s));
    CHECK(d2.hasProp("bar"s));
    CHECK(d2.getProp<std::string>("bar"s) == "yep"s);
    CHECK(!d1.hasProp("foo"s));
    CHECK(!d1.hasProp("bar"s));
  }
  SECTION("move assignment") {
    CHECK(d1.hasProp("foo"s));
    CHECK(d1.hasProp("bar"s));
    CHECK(d1.getProp<std::string>("bar"s) == "yep"s);
    RDKit::RDProps d2;
    d2 = std::move(d1);
    CHECK(d2.hasProp("foo"s));
    CHECK(d2.hasProp("bar"s));
    CHECK(d2.getProp<std::string>("bar"s) == "yep"s);
    CHECK(!d1.hasProp("foo"s));
    CHECK(!d1.hasProp("bar"s));
  }
}
TEST_CASE("github #9068: properties with empty names") {
  RDKit::RDProps props;
  SECTION("setProp with empty key") {
    CHECK_THROWS_AS(props.setProp("", 1), ValueErrorException);
  }
  SECTION("getProp with empty key") {
    CHECK_THROWS_AS(props.getProp<int>(""), KeyErrorException);
  }
  SECTION("hasProp with empty key") { CHECK(!props.hasProp("")); }
  SECTION("clearProp with empty key") { CHECK_NOTHROW(props.clearProp("")); }
}
TEST_CASE("github #9068: dicts with empty keys") {
  RDKit::Dict dict;
  SECTION("setVal with empty key") {
    CHECK_THROWS_AS(dict.setVal("", 1), ValueErrorException);
  }
  SECTION("getVal with empty key") {
    CHECK_THROWS_AS(dict.getVal<int>(""), KeyErrorException);
  }
  SECTION("hasVal with empty key") { CHECK(!dict.hasVal("")); }
  SECTION("clearVal with empty key") { CHECK_NOTHROW(dict.clearVal("")); }
}

TEST_CASE("Computed flags follow dictionary entries") {
  RDKit::RDProps props;
  props.setProp("rank", 1, true);
  props.setProp("_private", "keep");
  props.setProp("_cache", RDKit::STR_VECT{"a", "b"}, true);
  props.setProp("name", "test");
  CHECK(props.getDict().size() == 4);
  CHECK(props.getPropList(false, true) == RDKit::STR_VECT{"rank", "name"});
  CHECK(props.getPropList(true, false) == RDKit::STR_VECT{"_private", "name"});
  CHECK(props.getPropList(false, false) == RDKit::STR_VECT{"name"});

  SECTION("Replacing a value keeps its flag until the key is erased") {
    props.setProp("rank", "new value");
    props.setProp("name", 2, true);
    props.getDict().setVal("name", 3);
    props.clearComputedProps();
    CHECK(props.getPropList() == RDKit::STR_VECT{"_private"});
  }
  SECTION("Erasing a key allows its reuse") {
    props.getDict().clearVal("rank");
    props.setProp("rank", 2);
    props.clearProp("_cache");
    props.setProp("_cache", 3);
    props.clearComputedProps();
    CHECK(props.getProp<int>("rank") == 2);
    CHECK(props.getProp<int>("_cache") == 3);
  }
  SECTION("Deep copies and merges retain the flags of surviving entries") {
    auto copy = props;
    RDKit::RDProps merged;
    merged.setProp("other", 1, true);
    merged.setProp("_cache", 2);
    merged.updateProps(copy, true);
    merged.clearComputedProps();
    CHECK(merged.getPropList() == RDKit::STR_VECT{"_private", "name"});
    CHECK(merged.getProp<std::string>("name") == "test");
    CHECK(props.getProp<RDKit::STR_VECT>("_cache") ==
          RDKit::STR_VECT{"a", "b"});
  }
}

TEST_CASE("Merging properties preserves computed flags from either side") {
  RDKit::RDProps dst, src;
  dst.setProp("x", 1, true);
  src.setProp("x", 2);
  SECTION("Plain source overwrites a computed value") {
    dst.updateProps(src, true);
    CHECK(dst.getProp<int>("x") == 2);
    dst.clearComputedProps();
    CHECK_FALSE(dst.hasProp("x"));
  }
  SECTION("Flags are independent of the other keys being merged") {
    dst.setProp("y", 3);
    src.setProp("y", "new", true);
    dst.setProp("both", 4, true);
    src.setProp("both", 5, true);
    dst.setProp("plain", 6);
    src.setProp("plain", 7);
    dst.updateProps(src, true);
    CHECK(dst.getProp<std::string>("y") == "new");
    CHECK(dst.getProp<int>("both") == 5);
    CHECK(dst.getPropList(true, false) == RDKit::STR_VECT{"plain"});
    dst.clearComputedProps();
    CHECK(dst.getPropList() == RDKit::STR_VECT{"plain"});
    CHECK(dst.getProp<int>("plain") == 7);
  }
  SECTION("Replacing the whole dictionary takes the source flags") {
    dst.updateProps(src, false);
    dst.clearComputedProps();
    CHECK(dst.getProp<int>("x") == 2);
  }
}
