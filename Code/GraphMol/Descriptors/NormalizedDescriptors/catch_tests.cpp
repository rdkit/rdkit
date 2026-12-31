//
//  Copyright (C) 2026 Brian Kelley
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <locale>
#include <memory>
#include <sstream>
#include <string>

#include <GraphMol/ROMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Descriptors/Property.h>
#include <RDGeneral/Exceptions.h>
#include "NormalizedDescriptors.h"

using namespace RDKit::NormalizedDescriptors;
using Catch::Matchers::WithinAbs;

TEST_CASE("CumulativeHistogram lookup") {
  CumulativeHistogram table({0.0, 2.0, 4.0, 8.0}, {0.1, 0.5, 0.7, 0.9});
  SECTION("values at an edge take that bin") {
    CHECK(table.normalize(0.0) == 0.1);
    CHECK(table.normalize(2.0) == 0.5);
    CHECK(table.normalize(8.0) == 0.9);
  }
  SECTION("values between edges take the next bin, without interpolation") {
    CHECK(table.normalize(1.0) == 0.5);
    CHECK(table.normalize(3.0) == 0.7);
    CHECK(table(6.0) == 0.9);
  }
  SECTION("values outside the edges") {
    CHECK(table.normalize(-5.0) == 0.1);
    CHECK(table.normalize(8.5) == 1.0);
    CHECK(table.normalize(1e6) == 1.0);
  }
  SECTION("non-finite values") {
    CHECK(table.normalize(std::numeric_limits<double>::quiet_NaN()) == 0.0);
    CHECK(table.normalize(std::numeric_limits<double>::infinity()) == 1.0);
    CHECK(table.normalize(-std::numeric_limits<double>::infinity()) == 0.1);
  }
  SECTION("fractions are not clipped") {
    CumulativeHistogram bad({0.0, 1.0}, {-0.5, 1.5});
    CHECK(bad.normalize(0.0) == -0.5);
    CHECK(bad.normalize(1.0) == 1.5);
  }
  SECTION("single bin table") {
    CumulativeHistogram single({0.0}, {0.42});
    CHECK(single.normalize(-1.0) == 0.42);
    CHECK(single.normalize(0.0) == 0.42);
    CHECK(single.normalize(12.0) == 1.0);
  }
  SECTION("invalid tables") {
    CHECK_THROWS_AS(CumulativeHistogram({}, {}), ValueErrorException);
    CHECK_THROWS_AS(CumulativeHistogram({0.0, 1.0}, {0.0}),
                    ValueErrorException);
    CHECK_THROWS_AS(CumulativeHistogram({1.0, 0.0}, {0.0, 1.0}),
                    ValueErrorException);
  }
}

TEST_CASE("HistogramSet") {
  std::string text = R"TXT(# a comment
histogram foo 3 1.2.0
0 0.2
# comments are allowed between bins
5 0.5

10 1
histogram bar 2 1.0.0
-1 0.25
1 0.75
)TXT";
  HistogramSet tables;
  std::istringstream inStream(text);
  tables.loadFromStream(inStream);
  REQUIRE(tables.size() == 2);
  CHECK(tables.getNames() == std::vector<std::string>{"foo", "bar"});
  CHECK(tables.hasTable("foo"));
  CHECK(tables.normalize("foo", 2.5) == 0.5);
  CHECK(tables.normalize("bar", 0.0) == 0.75);

  SECTION("descriptor versions") {
    CHECK(tables.getVersion("foo") == "1.2.0");
    CHECK(tables.getVersion("bar") == "1.0.0");
    CHECK(tables.getVersion(0) == "1.2.0");
    CHECK_THROWS_AS(tables.getVersion("baz"), KeyErrorException);
    CHECK_THROWS_AS(tables.getVersion(2), IndexErrorException);
    // the version is required
    CHECK_THROWS_AS(tables.addTable("baz", CumulativeHistogram({0}, {1.0}), ""),
                    ValueErrorException);
    CHECK(!tables.hasTable("baz"));
    // replacing a table replaces its version
    tables.addTable("bar", CumulativeHistogram({0}, {1.0}), "2.0.0");
    CHECK(tables.getVersion("bar") == "2.0.0");
    // a failed load leaves the versions alone too
    std::istringstream bad(
        "histogram bar 1 3.0.0\n0 0.5\nhistogram qux 2 1.0.0\n");
    CHECK_THROWS_AS(tables.loadFromStream(bad), ValueErrorException);
    CHECK(tables.getVersion("bar") == "2.0.0");
  }

  SECTION("index-based access") {
    CHECK(tables.getTableIndex("foo") == 0);
    CHECK(tables.getTableIndex("bar") == 1);
    CHECK(tables.getTableIndex("baz") == -1);
    CHECK(tables.getTable(1).get() == tables.getTable("bar").get());
    CHECK(tables.normalize(0, 2.5) == 0.5);
    CHECK_THROWS_AS(tables.getTable(2), IndexErrorException);
    CHECK_THROWS_AS(tables.normalize(2, 1.0), IndexErrorException);
    // replacing a table keeps its index
    tables.addTable("foo", CumulativeHistogram({0, 1}, {0.3, 0.6}), "1.2.0");
    CHECK(tables.getTableIndex("foo") == 0);
    CHECK(tables.size() == 2);
    CHECK(tables.normalize(0, 0.5) == 0.6);
  }
  SECTION("test shared_ptr tables") {
    HistogramSet copy(tables);
    CHECK(copy.getTable("bar") == tables.getTable("bar"));
    copy.addTable("bar", CumulativeHistogram({0}, {0.9}), "1.0.0");
    CHECK(tables.normalize("bar", 0.0) == 0.75);
    CHECK(copy.normalize("bar", 0.0) == 0.9);
    CHECK_THROWS_AS(
        tables.addTable("nul", HistogramSet::SharedTable(), "1.0.0"),
        ValueErrorException);
    CHECK_THROWS_AS(tables.getTable("baz"), KeyErrorException);
    CHECK_THROWS_AS(tables.getTable(1000), IndexErrorException);
  }
  SECTION("a failed load leaves the set unchanged") {
    std::istringstream bad(
        "histogram baz 1 1.0.0\n0 0.5\nhistogram qux 2 1.0.0\n0 0\n");
    CHECK_THROWS_AS(tables.loadFromStream(bad), ValueErrorException);
    CHECK(tables.size() == 2);
    CHECK(!tables.hasTable("baz"));
  }
  SECTION("missing descriptors normalize to 0") {
    CHECK(!tables.hasTable("baz"));
    CHECK(tables.normalize("baz", 1.0) == 0.0);
    CHECK_THROWS_AS(tables.getTable("baz"), KeyErrorException);
  }
  SECTION("round trip") {
    std::ostringstream outStream;
    tables.writeToStream(outStream);
    HistogramSet tables2;
    std::istringstream inStream2(outStream.str());
    tables2.loadFromStream(inStream2);
    REQUIRE(tables2.getNames() == tables.getNames());
    for (const auto &name : tables.getNames()) {
      CHECK(tables2.getTable(name)->getEdges() ==
            tables.getTable(name)->getEdges());
      CHECK(tables2.getTable(name)->getFractions() ==
            tables.getTable(name)->getFractions());
      CHECK(tables2.getVersion(name) == tables.getVersion(name));
    }
    CHECK(outStream.str().find("histogram foo 3 1.2.0\n") != std::string::npos);
    CHECK(outStream.str().find("histogram bar 2 1.0.0\n") != std::string::npos);
  }
  SECTION("writing ignores the stream's locale") {
    // a decimal comma and a thousands separator between every digit
    struct CommaNumpunct : std::numpunct<char> {
      char do_decimal_point() const override { return ','; }
      char do_thousands_sep() const override { return '.'; }
      std::string do_grouping() const override { return "\1"; }
    };
    const std::locale commaLocale(std::locale::classic(), new CommaNumpunct);
    std::ostringstream outStream;
    outStream.imbue(commaLocale);
    outStream.precision(3);
    tables.writeToStream(outStream);
    const auto text = outStream.str();
    CHECK(text.find("\n10 1\n") != std::string::npos);
    CHECK(text.find("\n-1 0.25\n") != std::string::npos);
    CHECK(text.find(',') == std::string::npos);
    // the stream's own settings are restored
    CHECK(outStream.getloc() == commaLocale);
    CHECK(outStream.precision() == 3);
    HistogramSet tables2;
    std::istringstream inStream2(text);
    tables2.loadFromStream(inStream2);
    REQUIRE(tables2.getNames() == tables.getNames());
    for (const auto &name : tables.getNames()) {
      CHECK(tables2.getTable(name)->getEdges() ==
            tables.getTable(name)->getEdges());
      CHECK(tables2.getTable(name)->getFractions() ==
            tables.getTable(name)->getFractions());
    }
  }
  SECTION("malformed input") {
    for (const auto &bad : {
             "foo 1\n0 0",                      // missing keyword
             "descriptor foo norm 0 1 1\n0 0",  // fitted-table header
             "histogram foo",                   // short header
             "histogram foo 1\n0 0",            // no version
             "histogram foo 0 1.0",             // no bins
             "histogram foo 2 1.0\n0 0",        // too few bins
             "histogram foo 1 1.0\n0 0 1",      // extra field
             "histogram foo 1 1.0\na 0",        // bad number
             "histogram foo 1 1.0 x\n0 0",      // extra header field
             "histogram foo 2 1.0\n1 0\n0 1",   // unsorted edges
         }) {
      INFO(bad);
      HistogramSet badTables;
      std::istringstream badStream(bad);
      CHECK_THROWS_AS(badTables.loadFromStream(badStream), ValueErrorException);
    }
  }
}

TEST_CASE("default tables") {
  const auto &tables = getDefaultTables();
  CHECK(tables.size() == getNormalizedDescriptorNames().size());
  // descriptastorus' lookup, bins[bisect(bins, (v,))][1], done in python on
  // the bins in data/normalized_descriptor_histograms.txt
  struct {
    const char *name;
    double value;
    double expected;
  } refs[] = {
      {"MolLogP", 2.5, 0.41491414914149144},
      {"MolLogP", -100.0, 1.000010000100001e-05},
      {"MolLogP", 1000.0, 1.0},
      {"NumHDonors", 0.0, 0.5559955599555996},
      {"NumHDonors", 2.0, 0.8983289832898329},
      {"ExactMolWt", 350.1, 0.3968139681396814},
      {"TPSA", 75.3, 0.5750257502575026},
      {"fr_benzene", 1.0, 0.5149551495514955},
      {"qed", 0.6, 0.5613356133561336},
      {"VSA_EState1", 0.0, 0.27320273202732026},
  };
  for (const auto &ref : refs) {
    INFO(ref.name << " " << ref.value);
    CHECK(tables.normalize(ref.name, ref.value) == ref.expected);
  }
}

namespace {
std::vector<std::string> splitTabs(const std::string &line) {
  std::vector<std::string> res;
  std::istringstream ss(line);
  std::string field;
  while (std::getline(ss, field, '\t')) {
    res.push_back(field);
  }
  return res;
}

const std::string referenceFile =
    "/Code/GraphMol/Descriptors/NormalizedDescriptors/test_data/"
    "reference_descriptors.tsv";

// the reference file: a line of descriptor versions, a header line and a
// line of values per molecule, tab separated, each starting with one extra
// field (the smiles)
struct ReferenceFile {
  std::vector<std::string> versions;
  std::vector<std::string> names;
  std::vector<std::vector<std::string>> rows;
};

ReferenceFile readReferenceFile() {
  const char *rdbase = std::getenv("RDBASE");
  REQUIRE(rdbase);
  std::ifstream inStream(std::string(rdbase) + referenceFile);
  REQUIRE(inStream);
  ReferenceFile res;
  std::string line;
  REQUIRE(std::getline(inStream, line));
  res.versions = splitTabs(line);
  REQUIRE(res.versions.front() == "#version");
  res.versions.erase(res.versions.begin());
  REQUIRE(std::getline(inStream, line));
  res.names = splitTabs(line);
  REQUIRE(res.names.size() == res.versions.size() + 1);
  res.names.erase(res.names.begin());
  while (std::getline(inStream, line)) {
    res.rows.push_back(splitTabs(line));
    REQUIRE(res.rows.back().size() == res.names.size() + 1);
  }
  return res;
}
}  // namespace

TEST_CASE("calcNormalizedDescriptors matches rdkit.Chem.Descriptors") {
  const auto &names = getNormalizedDescriptorNames();
  REQUIRE(names.size() == 217);
  CHECK(names.front() == "MaxAbsEStateIndex");
  CHECK(names.back() == "fr_urea");

  const auto reference = readReferenceFile();
  REQUIRE(reference.names == names);

  const auto &tables = getDefaultTables();
  NormalizedProperties props;
  REQUIRE(props.getPropertyNames() == names);
  const auto versions = props.getPropertyVersions();
  unsigned int nMols = 0;
  for (const auto &fields : reference.rows) {
    std::unique_ptr<RDKit::ROMol> mol(RDKit::SmilesToMol(fields[0]));
    REQUIRE(mol);
    ++nMols;
    auto raw = calcDescriptorValues(*mol);
    auto normalized = calcNormalizedDescriptors(*mol);
    REQUIRE(raw.size() == names.size());
    REQUIRE(normalized.size() == names.size());
    CHECK(props.computeProperties(*mol) == normalized);
    CHECK(calcNormalizedDescriptors(*mol, tables) == normalized);
    for (size_t i = 0; i < names.size(); ++i) {
      INFO(fields[0] << " " << names[i]);
      double expected = std::stod(fields[i + 1]);
      double tol = 1e-4 * std::max(1.0, std::fabs(expected));
      if (std::isnan(expected) ? !std::isnan(raw[i])
                               : !(std::fabs(raw[i] - expected) <= tol)) {
        // a descriptor whose values change needs a new version
        if (versions[i] == reference.versions[i]) {
          FAIL_CHECK(names[i] << " is " << raw[i] << " instead of " << expected
                              << " but still has version " << versions[i]
                              << ". If the change is intended, bump the "
                                 "descriptor's version and regenerate "
                              << referenceFile);
        } else {
          FAIL_CHECK(names[i] << " is " << raw[i] << " instead of " << expected
                              << ". Its version changed from "
                              << reference.versions[i] << " to " << versions[i]
                              << ", regenerate " << referenceFile
                              << " and rebuild its histogram");
        }
      }
      CHECK(normalized[i] == tables.normalize(names[i], raw[i]));
      CHECK(normalized[i] >= 0.0);
      CHECK(normalized[i] <= 1.0);
    }
  }
  CHECK(nMols == 10);
}

TEST_CASE("descriptor versions are up to date") {
  NormalizedProperties props;
  const auto &names = props.getPropertyNames();
  const auto versions = props.getPropertyVersions();
  REQUIRE(versions.size() == names.size());
  for (size_t i = 0; i < names.size(); ++i) {
    CHECK(versions[i] ==
          RDKit::Descriptors::Properties::getProperty(getPropertyName(names[i]))
              ->getVersion());
  }

  SECTION("the reference values") {
    const auto reference = readReferenceFile();
    REQUIRE(reference.names == names);
    for (size_t i = 0; i < names.size(); ++i) {
      INFO(names[i] << " has version " << versions[i] << " but "
                    << referenceFile << " was made with version "
                    << reference.versions[i]
                    << ": regenerate it with test_data/make_reference.py");
      CHECK(reference.versions[i] == versions[i]);
    }
  }
  SECTION("the default tables") {
    const auto &tableVersions = props.getTableVersions();
    REQUIRE(tableVersions.size() == names.size());
    for (size_t i = 0; i < names.size(); ++i) {
      INFO(names[i] << " has version " << versions[i]
                    << " but its histogram in " << getDefaultTablePath()
                    << " was made with version '" << tableVersions[i]
                    << "': rebuild it (see tools/README.md)");
      CHECK(getDefaultTables().hasTable(names[i]));
      CHECK(tableVersions[i] == versions[i]);
    }
    CHECK(props.getOutdatedTables().empty());
  }
}

TEST_CASE("NormalizedProperties") {
  const auto &names = getNormalizedDescriptorNames();
  std::unique_ptr<RDKit::ROMol> mol(RDKit::SmilesToMol("c1ccccc1C(=O)O"));
  REQUIRE(mol);

  SECTION("descriptors come from the property registry") {
    CHECK(getPropertyName("ExactMolWt") == "exactmw");
    CHECK(getPropertyName("qed") == "qed");
    NormalizedProperties props;
    auto propNames = props.getPropertyNames();
    REQUIRE(propNames.size() == names.size());
    for (size_t i = 0; i < names.size(); ++i) {
      CHECK(propNames[i] == names[i]);
    }
    // each one is registered on its own, so it can be used on its own
    auto available = RDKit::Descriptors::Properties::getAvailableProperties();
    auto raw = props.computeRawProperties(*mol);
    for (size_t i = 0; i < names.size(); ++i) {
      INFO(names[i]);
      auto propName = getPropertyName(propNames[i]);
      CHECK(std::find(available.begin(), available.end(), propName) !=
            available.end());
      auto single =
          (*RDKit::Descriptors::Properties::getProperty(propName))(*mol);
      CHECK_THAT(single, WithinAbs(raw[i], 1e-12));
    }
  }
  SECTION("a subset, with other tables") {
    HistogramSet tables;
    tables.addTable("ExactMolWt", CumulativeHistogram({0, 200}, {0.25, 0.5}),
                    "1.0.0");
    NormalizedProperties props({"ExactMolWt", "NumHDonors"}, tables);
    // the properties keep their tables when the set changes or goes away
    tables.addTable("ExactMolWt", CumulativeHistogram({0}, {0.99}), "1.0.0");
    tables = HistogramSet();
    CHECK(props.getPropertyNames() ==
          std::vector<std::string>{"ExactMolWt", "NumHDonors"});
    auto raw = props.computeRawProperties(*mol);
    CHECK_THAT(raw[0], WithinAbs(122.0368, 1e-4));
    CHECK(raw[1] == 1.0);
    // NumHDonors has no table, so it gets the failure value
    CHECK(props.computeProperties(*mol) == std::vector<double>{0.5, 0.0});
    props.computeProperties(*mol, true);
    CHECK(mol->getProp<double>("ExactMolWt") == 0.5);
  }
  SECTION("batches are normalized too") {
    std::unique_ptr<RDKit::ROMol> mol2(RDKit::SmilesToMol("CCO"));
    REQUIRE(mol2);
    NormalizedProperties props(getNormalizedDescriptorNames(),
                               getDefaultTables());
    std::vector<const RDKit::ROMol *> mols{mol.get(), nullptr, mol2.get()};
    for (int numThreads : {1, 2}) {
      auto rows = props.computePropertiesForMols(mols, numThreads);
      REQUIRE(rows.size() == 3);
      CHECK(rows[0] == props.computeProperties(*mol));
      CHECK(std::isnan(rows[1][0]));
      CHECK(rows[2] == props.computeProperties(*mol2));
    }
  }
  SECTION("table versions") {
    const auto current =
        RDKit::Descriptors::Properties::getProperty("exactmw")->getVersion();
    HistogramSet tables;
    tables.addTable("ExactMolWt", CumulativeHistogram({0}, {0.5}), "0.0.1");
    tables.addTable(
        "TPSA", CumulativeHistogram({0}, {0.5}),
        RDKit::Descriptors::Properties::getProperty("tpsa")->getVersion());
    NormalizedProperties props({"ExactMolWt", "TPSA", "qed"}, tables);
    CHECK(props.getPropertyVersions()[0] == current);
    CHECK(props.getTableVersions() ==
          std::vector<std::string>{"0.0.1", tables.getVersion("TPSA"), ""});
    // qed has no table, so it isn't outdated
    CHECK(props.getOutdatedTables() == std::vector<std::string>{"ExactMolWt"});
  }
  SECTION("unknown names") {
    CHECK_THROWS_AS(
        NormalizedProperties({"NotADescriptor"}, getDefaultTables()),
        KeyErrorException);
  }
}

TEST_CASE("Properties failures") {
  struct Failing : public RDKit::Descriptors::PropertyFunctor {
    Failing() : PropertyFunctor("AlwaysFails", "1.0.0") {}
    double operator()(const RDKit::ROMol &) const override {
      throw ValueErrorException("failed");
    }
  };
  RDKit::Descriptors::Properties::registerProperty(new Failing());
  std::unique_ptr<RDKit::ROMol> mol(RDKit::SmilesToMol("CCO"));
  REQUIRE(mol);
  RDKit::Descriptors::Properties props({"AlwaysFails", "NumHeavyAtoms"});
  auto res = props.computeProperties(*mol);
  CHECK(std::isnan(res[0]));
  CHECK(res[1] == 3.0);

  NormalizedProperties nprops({"AlwaysFails", "NumHDonors"},
                              getDefaultTables());
  auto raw = nprops.computeRawProperties(*mol);
  CHECK(std::isnan(raw[0]));
  CHECK(nprops.computeProperties(*mol)[0] == 0.0);
}
