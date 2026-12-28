//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>

#include <DataStructs/BitOps.h>
#include <GraphMol/ArrowSubstructLibrary/ArrowSubstructLibrary.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/FileParsers/MultithreadedSmilesMolSupplier.h>
#include <GraphMol/MolBundle.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/TautomerQuery/TautomerQuery.h>
#include <RDGeneral/BadFileException.h>
#include <RDStreams/streams.h>

#include <arrow/array.h>
#include <arrow/builder.h>
#include <arrow/io/file.h>
#include <arrow/table.h>
#include <arrow/type.h>
#include <arrow/util/key_value_metadata.h>
#include <parquet/arrow/reader.h>
#include <parquet/file_reader.h>
#include <parquet/metadata.h>

#include <algorithm>
#include <atomic>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <ranges>
#include <set>
#include <sstream>
#include <thread>

using namespace RDKit;
using Options = ArrowSubstructLibraryOptions;
using MolFormat = Options::MolFormat;
using FingerprintType = Options::FingerprintType;
using FileFormat = ArrowSubstructLibrary::FileFormat;

namespace {
const std::vector<std::unique_ptr<ROMol>> &getMols() {
  static const auto mols = []() {
    std::vector<std::unique_ptr<ROMol>> res;
    const std::string fname =
        std::string(getenv("RDBASE")) + "/Data/NCI/first_200.props.sdf";
    SDMolSupplier suppl(fname);
    while (!suppl.atEnd()) {
      std::unique_ptr<ROMol> mol(suppl.next());
      if (mol) {
        res.push_back(std::move(mol));
      }
    }
    return res;
  }();
  return mols;
}

const std::vector<std::string> querySmarts = {
    "CCCCOC", "c1ccccc1", "[#6]-[#7]", "[r5]", "C(=O)[OH]", "[Cl,Br]", "[U]"};

std::string tempFilename(const std::string &name) {
  return (std::filesystem::temp_directory_path() / name).string();
}

template <typename Builder, typename T>
std::shared_ptr<arrow::Array> makeArray(const std::vector<T> &vals) {
  Builder builder;
  REQUIRE(builder.AppendValues(vals).ok());
  return builder.Finish().ValueOrDie();
}
}  // namespace

TEST_CASE("results agree with SubstructLibrary") {
  const auto molFormat = GENERATE(MolFormat::Pickle, MolFormat::TrustedSmiles);
  const auto fpType = GENERATE(FingerprintType::None, FingerprintType::Pattern,
                               FingerprintType::TautomerPattern);
  // small batches so that we have some complete ones as well as rows which are
  // in the write buffer; numBits which are not a multiple of 8 or 64
  const auto batchSize = GENERATE(1u, 32u, 65536u);
  const auto numBits = GENERATE(2048u, 1003u);

  Options options;
  options.molFormat = molFormat;
  options.fingerprintType = fpType;
  options.batchSize = batchSize;
  options.numBits = numBits;
  ArrowSubstructLibrary lib(options);

  boost::shared_ptr<MolHolderBase> molHolder;
  if (molFormat == MolFormat::Pickle) {
    molHolder.reset(new CachedMolHolder);
  } else {
    molHolder.reset(new CachedTrustedSmilesMolHolder);
  }
  boost::shared_ptr<FPHolderBase> fpHolder;
  if (fpType == FingerprintType::Pattern) {
    fpHolder.reset(new PatternHolder(numBits));
  } else if (fpType == FingerprintType::TautomerPattern) {
    fpHolder.reset(new TautomerPatternHolder(numBits));
  }
  SubstructLibrary reference(molHolder, fpHolder);

  for (const auto &mol : getMols()) {
    CHECK(lib.addMol(*mol) == reference.addMol(*mol));
  }
  REQUIRE(lib.size() == getMols().size());

  for (auto i = 0u; i < lib.size(); ++i) {
    CHECK(MolToSmiles(*lib.getMol(i)) == MolToSmiles(*reference.getMol(i)));
    if (fpHolder) {
      CHECK(*lib.getFingerprint(i) == fpHolder->getFingerprint(i));
    }
  }
  if (!fpHolder) {
    CHECK_THROWS_AS(lib.getFingerprint(0), ValueErrorException);
  }

  const SubstructMatchParameters params;
  unsigned int totalMatches = 0;
  for (const auto &smarts : querySmarts) {
    CAPTURE(smarts);
    std::unique_ptr<ROMol> query(SmartsToMol(smarts));
    REQUIRE(query);
    for (const auto numThreads : {1, 4}) {
      const auto expected = reference.getMatches(*query, params, numThreads);
      totalMatches += expected.size();
      CHECK(lib.getMatches(*query, params, numThreads) == expected);
      CHECK(lib.countMatches(*query, params, numThreads) == expected.size());
      CHECK(lib.hasMatch(*query, params, numThreads) == !expected.empty());
      CHECK(lib.getMatches(*query, 20, 120, params, numThreads) ==
            reference.getMatches(*query, 20, 120, params, numThreads));
      CHECK(lib.getMatches(*query, params, numThreads, 5) ==
            reference.getMatches(*query, params, numThreads, 5));
    }
  }
  CHECK(totalMatches > 0);

  // the other query types
  MolBundle bundle;
  bundle.addMol(boost::shared_ptr<ROMol>(SmartsToMol("CCCCOC")));
  bundle.addMol(boost::shared_ptr<ROMol>(SmartsToMol("[Cl,Br]")));
  const auto bundleMatches = reference.getMatches(bundle, params, 1);
  CHECK(!bundleMatches.empty());
  CHECK(lib.getMatches(bundle, params, 1) == bundleMatches);

  std::unique_ptr<RWMol> tautMol(SmilesToMol("Cc1ccccc1O"));
  REQUIRE(tautMol);
  std::unique_ptr<TautomerQuery> tautQuery(TautomerQuery::fromMol(*tautMol));
  {
    // suppress warnings about tautomer fingerprints
    boost::logging::disable_logs("rdApp.warning");
    const auto tautMatches = reference.getMatches(*tautQuery, params, 1);
    CHECK(!tautMatches.empty());
    CHECK(lib.getMatches(*tautQuery, params, 1) == tautMatches);
    const ExtendedQueryMol xqm(std::make_unique<TautomerQuery>(*tautQuery));
    CHECK(lib.getMatches(xqm, params, 1) == tautMatches);
  }
}

TEST_CASE("fingerprints are used and stored as binary text") {
  Options options;
  options.batchSize = 2;
  ArrowSubstructLibrary lib(options);
  auto m1 = "c1ccccc1O"_smiles;
  auto m2 = "CCO"_smiles;
  auto m3 = "c1ccccc1N"_smiles;
  lib.addMol(*m1);
  lib.addMol(*m2);
  lib.addMol(*m3);
  auto table = lib.getTable();
  REQUIRE(table->num_columns() == 2);

  const PatternHolder holder;
  for (auto i = 0u; i < lib.size(); ++i) {
    std::unique_ptr<ExplicitBitVect> fp(holder.makeFingerprint(*lib.getMol(i)));
    auto scalar = table->column(1)->GetScalar(i).ValueOrDie();
    CHECK(std::static_pointer_cast<arrow::BaseBinaryScalar>(scalar)
              ->value->ToString() == BitVectToBinaryText(*fp));
  }

  // replace the fingerprints with ones which can't match anything. If the
  // fingerprints are being used we will no longer get results
  auto fpType = table->schema()->field(1)->type();
  arrow::FixedSizeBinaryBuilder builder(fpType);
  const std::string empty(256, '\0');
  for (auto i = 0u; i < 3; ++i) {
    REQUIRE(builder.Append(empty).ok());
  }
  auto zeros =
      std::make_shared<arrow::ChunkedArray>(builder.Finish().ValueOrDie());
  // note that this also gives us columns which are chunked differently
  auto ntable =
      table->SetColumn(1, table->schema()->field(1), zeros).ValueOrDie();
  ArrowSubstructLibrary nlib(ntable);
  auto query = "c1ccccc1"_smarts;
  CHECK(lib.getMatches(*query) == std::vector<unsigned int>{0, 2});
  CHECK(nlib.size() == 3);
  CHECK(nlib.getMatches(*query).empty());
}

TEST_CASE("schema") {
  Options options;
  options.keyColumns = {"_Name", "id"};
  SECTION("pickles") {
    ArrowSubstructLibrary lib(options);
    const auto schema = lib.getSchema();
    CHECK(schema->field_names() ==
          std::vector<std::string>{"mol", "pattern_fp", "_Name", "id"});
    CHECK(schema->field(0)->type()->Equals(arrow::binary()));
    CHECK(schema->field(1)->type()->Equals(arrow::fixed_size_binary(256)));
    CHECK(schema->field(2)->type()->Equals(arrow::utf8()));
    CHECK(schema->field(3)->type()->Equals(arrow::utf8()));
    // an empty library still produces a usable table
    auto table = lib.getTable();
    CHECK(table->num_rows() == 0);
    CHECK(table->schema()->Equals(*schema, true));
    CHECK(ArrowSubstructLibrary(table).size() == 0);
  }
  SECTION("trusted smiles, no fingerprints") {
    options.molFormat = MolFormat::TrustedSmiles;
    options.fingerprintType = FingerprintType::None;
    options.molColumn = "smiles";
    ArrowSubstructLibrary lib(options);
    const auto schema = lib.getSchema();
    CHECK(schema->field_names() ==
          std::vector<std::string>{"smiles", "_Name", "id"});
    CHECK(schema->field(0)->type()->Equals(arrow::utf8()));
    auto mol = "OCC"_smiles;
    lib.addMol(*mol);
    CHECK(lib.getMolData(0) == "CCO");
  }
  SECTION("bad options") {
    options.keyColumns = {"id", "id"};
    CHECK_THROWS_AS(ArrowSubstructLibrary(options), ValueErrorException);
    options.keyColumns = {"mol"};
    CHECK_THROWS_AS(ArrowSubstructLibrary(options), ValueErrorException);
    options.keyColumns = {""};
    CHECK_THROWS_AS(ArrowSubstructLibrary(options), ValueErrorException);
    options.keyColumns = {};
    options.numBits = 0;
    CHECK_THROWS_AS(ArrowSubstructLibrary(options), ValueErrorException);
    options.numBits = 2048;
    options.batchSize = 0;
    CHECK_THROWS_AS(ArrowSubstructLibrary(options), ValueErrorException);
  }
}

TEST_CASE("keys") {
  Options options;
  options.keyColumns = {"_Name", "id"};
  options.batchSize = 2;  // the third molecule ends up in the write buffer
  ArrowSubstructLibrary lib(options);
  auto m1 = "CCO"_smiles;
  m1->setProp("_Name", "mol1");
  m1->setProp("id", 17);  // values are converted to strings
  auto m2 = "CCN"_smiles;
  m2->setProp("_Name", "");  // empty is not the same as null
  auto m3 = "CCOC"_smiles;
  m3->setProp("id", "third");
  lib.addMol(*m1);
  lib.addMol(*m2);
  lib.addMol(*m3);

  auto validate = [](const ArrowSubstructLibrary &tlib) {
    using Keys = std::vector<std::optional<std::string>>;
    CHECK(tlib.getKeys({0, 1, 2}) == Keys{"mol1", "", std::nullopt});
    CHECK(tlib.getKeys({2, 0, 1}, "id") == Keys{"third", "17", std::nullopt});
    CHECK(tlib.getKey(0) == "mol1");
    CHECK(tlib.getKey(0, "id") == "17");
    auto query = "CO"_smarts;
    CHECK(tlib.getKeys(tlib.getMatches(*query), "id") == Keys{"17", "third"});
    CHECK_THROWS_AS(tlib.getKey(0, "bogus"), KeyErrorException);
    CHECK_THROWS_AS(tlib.getKey(3), IndexErrorException);
  };
  validate(lib);
  validate(ArrowSubstructLibrary(lib.getTable()));

  // no key columns
  ArrowSubstructLibrary nokeys;
  nokeys.addMol(*m1);
  CHECK_THROWS_AS(nokeys.getKey(0), KeyErrorException);
}

TEST_CASE("round tripping") {
  Options options;
  options.molFormat = GENERATE(MolFormat::Pickle, MolFormat::TrustedSmiles);
  options.fingerprintType =
      GENERATE(FingerprintType::None, FingerprintType::Pattern,
               FingerprintType::TautomerPattern);
  options.numBits = 1003;
  options.keyColumns = {"_Name", "missing"};
  options.batchSize = 64;
  ArrowSubstructLibrary lib(options);
  for (const auto &mol : getMols()) {
    lib.addMol(*mol);
  }
  auto query = "[#6]-[#7]"_smarts;
  const auto expected = lib.getMatches(*query);
  REQUIRE(!expected.empty());

  auto validate = [&](ArrowSubstructLibrary &tlib) {
    CHECK(tlib.size() == lib.size());
    CHECK(tlib.getOptions().molFormat == options.molFormat);
    CHECK(tlib.getOptions().fingerprintType == options.fingerprintType);
    if (options.fingerprintType != FingerprintType::None) {
      CHECK(tlib.getOptions().numBits == options.numBits);
    }
    CHECK(tlib.getOptions().keyColumns == options.keyColumns);
    CHECK(tlib.getTable()->Equals(*lib.getTable(), true));
    CHECK(tlib.getMatches(*query) == expected);
    CHECK(tlib.getKeys(expected) == lib.getKeys(expected));

    // we can still add molecules
    auto mol = "CCCN"_smiles;
    mol->setProp("_Name", "extra");
    CHECK(tlib.addMol(*mol) == lib.size());
    CHECK(tlib.size() == lib.size() + 1);
    CHECK(tlib.getKey(lib.size()) == "extra");
    auto extended = expected;
    extended.push_back(lib.size());
    CHECK(tlib.getMatches(*query) == extended);
  };

  SECTION("table") {
    ArrowSubstructLibrary tlib(lib.getTable());
    validate(tlib);
  }
  SECTION("serialize") {
    // Parquet is the default
    CHECK(lib.serialize().starts_with("PAR1"));
    for (const auto format : {FileFormat::Parquet, FileFormat::ArrowIPC}) {
      const auto data = lib.serialize(format);
      CHECK(data.starts_with("PAR1") == (format == FileFormat::Parquet));
      ArrowSubstructLibrary tlib(data);
      validate(tlib);
    }
  }
  SECTION("move") {
    ArrowSubstructLibrary source(lib.getTable());
    ArrowSubstructLibrary tlib(std::move(source));
    validate(tlib);
    ArrowSubstructLibrary other;
    other = std::move(tlib);
    CHECK(other.size() == lib.size() + 1);
  }
  SECTION("file") {
    // use a separate directory so that we can check for leftover files
    const std::filesystem::path dir =
        tempFilename("arrow_substruct_library_roundtrip");
    std::filesystem::remove_all(dir);
    std::filesystem::create_directory(dir);
    const auto fname = (dir / "library.data").string();
    // the names of the temporary files aren't predictable, so this is not used
    const auto otherFile = fname + ".tmp";
    std::ofstream(otherFile) << "other";
    const auto format = GENERATE(FileFormat::Parquet, FileFormat::ArrowIPC);
    for (const auto memoryMap : {true, false}) {
      lib.writeFile(fname, format);
      auto tlib = ArrowSubstructLibrary::fromFile(fname, memoryMap);
      validate(tlib);
      // overwrite the file we're currently using
      tlib.writeFile(fname, format);
      CHECK(tlib.getMatches(*query).size() == expected.size() + 1);
      auto tlib2 = ArrowSubstructLibrary::fromFile(fname, memoryMap);
      CHECK(tlib2.getTable()->Equals(*tlib.getTable(), true));
      // just the library and the other file
      CHECK(std::distance(std::filesystem::directory_iterator(dir),
                          std::filesystem::directory_iterator()) == 2);
      std::string contents;
      std::ifstream(otherFile) >> contents;
      CHECK(contents == "other");
    }
    std::filesystem::remove_all(dir);
  }
}

TEST_CASE("parquet") {
  Options options;
  options.keyColumns = {"_Name", "vendor.id"};
  options.molColumn = "the.mol";
  ArrowSubstructLibrary lib(options);
  const auto fname = tempFilename("arrow_substruct_library_parquet.parquet");
  SECTION("schema") {
    auto mol = "CCO"_smiles;
    mol->setProp("vendor.id", "id1");
    lib.addMol(*mol);
    lib.writeFile(fname);

    // read the file without using our code
    auto input = arrow::io::ReadableFile::Open(fname).ValueOrDie();
    auto reader = parquet::arrow::OpenFile(input, arrow::default_memory_pool())
                      .ValueOrDie();
    auto table = reader->ReadTable().ValueOrDie();
    CHECK(table->schema()->field_names() == lib.getSchema()->field_names());
    for (auto i = 0; i < table->num_columns(); ++i) {
      CHECK(table->field(i)->type()->Equals(lib.getSchema()->field(i)->type()));
    }
    CHECK(ArrowSubstructLibrary(table).getKey(0, "vendor.id") == "id1");

    // "." in column names shouldn't cause the settings to be ignored
    const auto metadata = reader->parquet_reader()->metadata();
    const auto rowGroup = metadata->RowGroup(0);
    for (auto i = 0; i < 2; ++i) {
      CHECK(!rowGroup->ColumnChunk(i)->is_stats_set());
      CHECK(!rowGroup->ColumnChunk(i)->has_dictionary_page());
    }
    CHECK(rowGroup->ColumnChunk(3)->is_stats_set());
  }
  SECTION("empty library") {
    lib.writeFile(fname);
    auto lib2 = ArrowSubstructLibrary::fromFile(fname);
    CHECK(lib2.size() == 0);
    CHECK(lib2.getSchema()->Equals(*lib.getSchema(), true));
    CHECK(ArrowSubstructLibrary(lib.serialize()).size() == 0);
  }
  SECTION("damaged data") {
    auto mol = "CCO"_smiles;
    lib.addMol(*mol);
    const auto data = lib.serialize();
    CHECK_THROWS_AS(ArrowSubstructLibrary(data.substr(0, data.size() / 2)),
                    ValueErrorException);
    CHECK_THROWS_AS(ArrowSubstructLibrary(std::string("PAR1")),
                    ValueErrorException);
    for (const std::string &contents :
         {std::string(), std::string("PA"), std::string("PAR1"),
          std::string("something else"), data.substr(0, data.size() / 2)}) {
      std::ofstream(fname, std::ios::binary) << contents;
      CHECK_THROWS_AS(ArrowSubstructLibrary::fromFile(fname), BadFileException);
    }
  }
  std::filesystem::remove(fname);
}

TEST_CASE("molecules can be modified") {
  Options options;
  options.molFormat = GENERATE(MolFormat::Pickle, MolFormat::TrustedSmiles);
  ArrowSubstructLibrary lib(options);
  auto mol = "CCO"_smiles;
  lib.addMol(*mol);
  std::shared_ptr<RWMol> res = lib.getMol(0);
  res->removeAtom(2u);
  CHECK(MolToSmiles(*res) == "CC");
  // that doesn't change the library
  CHECK(MolToSmiles(*lib.getMol(0)) == "CCO");
}

static_assert(std::random_access_iterator<ArrowSubstructLibrary::iterator>);
static_assert(std::ranges::random_access_range<ArrowSubstructLibrary>);
static_assert(std::ranges::random_access_range<const ArrowSubstructLibrary>);
static_assert(std::ranges::sized_range<ArrowSubstructLibrary>);
static_assert(std::ranges::common_range<ArrowSubstructLibrary>);
static_assert(std::ranges::viewable_range<ArrowSubstructLibrary>);

TEST_CASE("indexing and iteration") {
  Options options;
  options.molFormat = GENERATE(MolFormat::Pickle, MolFormat::TrustedSmiles);
  options.batchSize = 2;  // the last molecule is in the write buffer
  ArrowSubstructLibrary lib(options);
  const std::vector<std::string> smiles = {"C", "CC", "CCC", "CCCC", "CCCCC"};
  for (const auto &smi : smiles) {
    std::unique_ptr<RWMol> mol(SmilesToMol(smi));
    lib.addMol(*mol);
  }
  auto toSmiles = [](const auto &mol) { return MolToSmiles(*mol); };
  auto numAtoms = [](const auto &mol) { return mol->getNumAtoms(); };

  SECTION("operator[]") {
    std::shared_ptr<RWMol> mol = lib[4];
    CHECK(toSmiles(mol) == "CCCCC");
    CHECK_THROWS_AS(lib[5], IndexErrorException);
  }
  SECTION("range-based for") {
    std::vector<std::string> found;
    for (const auto &mol : lib) {
      found.push_back(toSmiles(mol));
    }
    CHECK(found == smiles);
    for (const auto &mol : ArrowSubstructLibrary()) {
      FAIL("empty library should not have molecules: " << toSmiles(mol));
    }
  }
  SECTION("algorithms") {
    CHECK(std::ranges::count_if(lib, [](const auto &mol) {
            return mol->getNumAtoms() > 2;
          }) == 3);
    CHECK(std::ranges::distance(lib) == 5);
    const auto pos = std::ranges::find(lib, 3u, numAtoms);
    REQUIRE(pos != lib.end());
    CHECK(pos - lib.begin() == 2);
    CHECK(std::ranges::find(lib, 30u, numAtoms) == lib.end());
    // needs random access in order to be efficient
    CHECK(std::ranges::lower_bound(lib, 4u, {}, numAtoms) - lib.begin() == 3);
    std::vector<std::string> found;
    std::ranges::transform(lib, std::back_inserter(found), toSmiles);
    CHECK(found == smiles);
    // pre-C++20
    CHECK(std::count_if(lib.begin(), lib.end(), [](const auto &mol) {
            return mol->getNumAtoms() > 2;
          }) == 3);
    const std::vector<std::shared_ptr<RWMol>> mols(lib.begin(), lib.end());
    CHECK(mols.size() == 5);
  }
  SECTION("views") {
    std::vector<std::string> found;
    for (const auto &smi : lib | std::views::reverse | std::views::drop(1) |
                               std::views::take(2) |
                               std::views::transform(toSmiles)) {
      found.push_back(smi);
    }
    CHECK(found == std::vector<std::string>{"CCCC", "CCC"});
    // temporary libraries
    found.clear();
    for (const auto &smi : ArrowSubstructLibrary(lib.getTable()) |
                               std::views::transform(toSmiles)) {
      found.push_back(smi);
    }
    CHECK(found == smiles);
  }
  SECTION("iterator operations") {
    auto it = lib.begin();
    CHECK(toSmiles(it[2]) == "CCC");
    CHECK(toSmiles(*(it + 1)) == "CC");
    CHECK(toSmiles(*(1 + it)) == "CC");
    CHECK(toSmiles(*it++) == "C");
    CHECK(toSmiles(*it) == "CC");
    CHECK(toSmiles(*++it) == "CCC");
    CHECK(toSmiles(*it--) == "CCC");
    CHECK(toSmiles(*--it) == "C");
    CHECK(it == lib.begin());
    CHECK(it < lib.end());
    it += 5;
    CHECK(it == lib.end());
    CHECK(toSmiles(*(it - 1)) == "CCCCC");
    CHECK_THROWS_AS(*it, IndexErrorException);
    CHECK_THROWS_AS(*(lib.begin() - 1), IndexErrorException);

    // iterators survive the library being modified or moved
    lib.addMol(*lib[0]);
    CHECK(toSmiles(*it) == "C");
    const auto other = std::move(lib);
    CHECK(toSmiles(*it) == "C");
    CHECK(++it == other.end());
  }
}

TEST_CASE("tables are snapshots") {
  Options options;
  options.batchSize = 2;
  ArrowSubstructLibrary lib(options);
  auto mol = "CCO"_smiles;
  for (auto i = 0u; i < 5; ++i) {
    lib.addMol(*mol);
    auto table = lib.getTable();
    CHECK(table->num_rows() == i + 1);
    CHECK(table->ValidateFull().ok());
    lib.addMol(*mol);
    CHECK(table->num_rows() == i + 1);
    lib = ArrowSubstructLibrary(table);
  }
}

TEST_CASE("tables from other sources") {
  const std::vector<std::string> smiles = {"CCO", "c1ccccc1", "CCN"};
  const PatternHolder holder(512);
  arrow::FixedSizeBinaryBuilder fpBuilder(arrow::fixed_size_binary(64));
  for (const auto &smi : smiles) {
    std::unique_ptr<RWMol> mol(SmilesToMol(smi));
    std::unique_ptr<ExplicitBitVect> fp(holder.makeFingerprint(*mol));
    REQUIRE(fpBuilder.Append(BitVectToBinaryText(*fp)).ok());
  }
  auto smilesArray = makeArray<arrow::StringBuilder>(smiles);
  auto fpArray = fpBuilder.Finish().ValueOrDie();
  auto idArray = makeArray<arrow::StringBuilder>(
      std::vector<std::string>{"id1", "id2", "id3"});
  auto numArray = makeArray<arrow::Int64Builder>(std::vector<int64_t>{1, 2, 3});
  // n.b. not in the order that the library uses
  auto table =
      arrow::Table::Make(arrow::schema({arrow::field("num", arrow::int64()),
                                        arrow::field("id", arrow::utf8()),
                                        arrow::field("fps", fpArray->type()),
                                        arrow::field("smi", arrow::utf8())}),
                         {numArray, idArray, fpArray, smilesArray});

  Options options;
  options.molFormat = MolFormat::TrustedSmiles;
  options.numBits = 512;
  options.keyColumns = {"id"};
  options.molColumn = "smi";
  options.fingerprintColumn = "fps";
  SECTION("basics") {
    ArrowSubstructLibrary lib(table, options);
    CHECK(lib.size() == 3);
    auto query = "CC"_smarts;
    const auto matches = lib.getMatches(*query);
    CHECK(matches == std::vector<unsigned int>{0, 2});
    CHECK(lib.getKeys(matches) ==
          std::vector<std::optional<std::string>>{"id1", "id3"});
    // the resulting table has metadata
    CHECK(ArrowSubstructLibrary(lib.getTable()).getMatches(*query) == matches);
  }
  SECTION("sliced") {
    ArrowSubstructLibrary lib(table->Slice(1), options);
    CHECK(lib.size() == 2);
    CHECK(lib.getKey(0) == "id2");
    CHECK(lib.getMolData(1) == "CCN");
    auto query = "CC"_smarts;
    CHECK(lib.getMatches(*query) == std::vector<unsigned int>{1});
  }
  SECTION("errors") {
    CHECK_THROWS_AS(
        ArrowSubstructLibrary(std::shared_ptr<arrow::Table>(), options),
        ValueErrorException);
    // no metadata
    CHECK_THROWS_AS(ArrowSubstructLibrary(table), ValueErrorException);
    // missing column
    auto bad = options;
    bad.keyColumns = {"bogus"};
    CHECK_THROWS_AS(ArrowSubstructLibrary(table, bad), ValueErrorException);
    // wrong types
    bad = options;
    bad.keyColumns = {"num"};
    CHECK_THROWS_AS(ArrowSubstructLibrary(table, bad), ValueErrorException);
    bad = options;
    bad.molFormat = MolFormat::Pickle;
    CHECK_THROWS_AS(ArrowSubstructLibrary(table, bad), ValueErrorException);
    bad = options;
    bad.numBits = 2048;
    CHECK_THROWS_AS(ArrowSubstructLibrary(table, bad), ValueErrorException);
    // null molecules
    arrow::StringBuilder builder;
    REQUIRE(builder.AppendValues({"CCO", "CCN"}).ok());
    REQUIRE(builder.AppendNull().ok());
    auto withNull = table
                        ->SetColumn(3, table->schema()->field(3),
                                    std::make_shared<arrow::ChunkedArray>(
                                        builder.Finish().ValueOrDie()))
                        .ValueOrDie();
    CHECK_THROWS_AS(ArrowSubstructLibrary(withNull, options),
                    ValueErrorException);
  }
  SECTION("unsupported version") {
    auto good = ArrowSubstructLibrary(table, options).getTable();
    auto metadata = good->schema()->metadata()->Copy();
    REQUIRE(metadata->Set("rdkit.substructlibrary.version", "2").ok());
    CHECK_THROWS_AS(
        ArrowSubstructLibrary(good->ReplaceSchemaMetadata(metadata)),
        ValueErrorException);
  }
}

TEST_CASE("other errors") {
  ArrowSubstructLibrary lib;
  auto mol = "CCO"_smiles;
  lib.addMol(*mol);
  CHECK_THROWS_AS(lib.getMol(1), IndexErrorException);
  CHECK_THROWS_AS(lib.getFingerprint(1), IndexErrorException);
  CHECK_THROWS_AS(ArrowSubstructLibrary(std::string("not arrow")),
                  ValueErrorException);
  CHECK_THROWS_AS(ArrowSubstructLibrary::fromFile("/does/not/exist.arrow"),
                  BadFileException);
  CHECK_THROWS_AS(lib.writeFile("/does/not/exist.arrow"), BadFileException);
}

TEST_CASE("multi-threaded population") {
  Options options;
  options.molFormat = GENERATE(MolFormat::Pickle, MolFormat::TrustedSmiles);
  options.fingerprintType =
      GENERATE(FingerprintType::Pattern, FingerprintType::TautomerPattern);
  options.keyColumns = {"key"};
  options.batchSize = 64;  // make sure that we create a lot of batches
  ArrowSubstructLibrary lib(options);

  constexpr unsigned int numCopies = 5;
  const auto numMols = static_cast<unsigned int>(getMols().size());
  std::vector<std::unique_ptr<ROMol>> mols;
  for (auto i = 0u; i < numCopies * numMols; ++i) {
    mols.push_back(std::make_unique<ROMol>(*getMols()[i % numMols]));
    mols.back()->setProp("key", std::to_string(i));
  }
  auto query = "[#6]-[#7]"_smarts;
  const SubstructMatchParameters params;
  unsigned int expectedCount = 0;
  for (const auto &mol : mols) {
    expectedCount += SubstructMatch(*mol, *query).empty() ? 0 : 1;
  }

  // Catch2 assertions are not thread safe, so just collect results here
  constexpr unsigned int numWriters = 4;
  std::vector<unsigned int> indices(mols.size());
  std::atomic<unsigned int> nextMol = 0;
  std::atomic<bool> done = false;
  std::atomic<unsigned int> numErrors = 0;
  std::vector<std::thread> writers;
  for (auto i = 0u; i < numWriters; ++i) {
    writers.emplace_back([&]() {
      try {
        for (auto which = nextMol++; which < mols.size(); which = nextMol++) {
          indices[which] = lib.addMol(*mols[which]);
        }
      } catch (...) {
        ++numErrors;
      }
    });
  }
  // use the library while it's being populated
  std::vector<std::thread> readers;
  readers.emplace_back([&]() {
    try {
      unsigned int lastCount = 0;
      while (!done) {
        if (lib.size() == 0) {
          std::this_thread::yield();
          continue;
        }
        const auto count = lib.countMatches(*query, params, 2);
        if (count < lastCount || count > expectedCount) {
          ++numErrors;
        }
        lastCount = count;
      }
    } catch (...) {
      ++numErrors;
    }
  });
  readers.emplace_back([&]() {
    try {
      while (!done) {
        if (const auto size = lib.size()) {
          const auto key = lib.getKey(size - 1);
          if (!key ||
              lib.getMol(size - 1)->getNumAtoms() !=
                  mols[std::stoul(*key)]->getNumAtoms() ||
              lib.getFingerprint(size - 1)->getNumBits() != options.numBits ||
              lib.getTable()->num_rows() < size) {
            ++numErrors;
          }
        }
        std::this_thread::yield();
      }
    } catch (...) {
      ++numErrors;
    }
  });
  for (auto &thread : writers) {
    thread.join();
  }
  done = true;
  for (auto &thread : readers) {
    thread.join();
  }
  CHECK(numErrors == 0);

  REQUIRE(lib.size() == mols.size());
  CHECK(lib.getTable()->ValidateFull().ok());
  auto sorted = indices;
  std::ranges::sort(sorted);
  CHECK(std::ranges::adjacent_find(sorted) == sorted.end());
  CHECK(sorted.back() == mols.size() - 1);

  // the columns need to be consistent with each other
  ArrowSubstructLibrary reference(options);
  for (const auto &mol : mols) {
    reference.addMol(*mol);
  }
  bool ok = true;
  for (auto i = 0u; i < mols.size(); ++i) {
    ok = ok && lib.getKey(indices[i]) == std::to_string(i) &&
         lib.getMolData(indices[i]) == reference.getMolData(i) &&
         *lib.getFingerprint(indices[i]) == *reference.getFingerprint(i);
  }
  CHECK(ok);
  CHECK(lib.countMatches(*query) == expectedCount);
}

#if defined(RDK_BUILD_THREADSAFE_SSS) && defined(RDK_USE_BOOST_IOSTREAMS)
// This demonstrates an efficient way to build a library from a large file: a
// MultithreadedMolSupplier parses the molecules in a set of worker threads and
// each molecule is added to the library by the thread which parsed it. This way
// the parsing, the fingerprint generation, and the serialization of the
// molecules are all done in parallel.
// This is skipped by default since it increases the runtime significantly.
TEST_CASE("populate from a multi-threaded supplier", "[.]") {
  const std::string fname =
      std::string(getenv("RDBASE")) + "/Regress/Data/znp.50k.smi.gz";

  // ----------------
  // Start by reading the raw contents of the file so that we have something to
  // compare to. Each line has a SMILES and a name, separated by a space. There
  // is no title line.
  std::vector<std::pair<std::string, std::string>> records;
  {
    gzstream inStream(fname);
    std::string smiles;
    std::string name;
    while (inStream >> smiles >> name) {
      records.emplace_back(smiles, name);
    }
  }
  REQUIRE(records.size() == 50000);

  // ----------------
  // Set up the library. Since molecules are added by multiple threads, their
  // order in the library will not be the same as their order in the file. We
  // use two key columns to keep track of what each row is:
  //   - the name of the molecule. This is set by the supplier.
  //   - the number of the record in the file. We set this ourselves, below.
  //     This is needed because the names in this file are not unique.
  const std::string recordIdProp = "record_id";
  Options options;
  options.keyColumns = {"_Name", recordIdProp};
  ArrowSubstructLibrary lib(options);

  // ----------------
  // Set up the supplier
  v2::FileParsers::SmilesMolSupplierParams parseParams;
  parseParams.delimiter = " ";
  parseParams.titleLine = false;

  v2::FileParsers::MultithreadedMolSupplier::Parameters threadParams;
  // "writer" here refers to writing to the supplier's output queue: these are
  // the threads which parse the molecules
  threadParams.numWriterThreads = 4;
  // larger queues than the default so that the threads spend less time waiting
  // for each other
  threadParams.sizeInputQueue = 100;
  threadParams.sizeOutputQueue = 100;

  // the supplier takes ownership of the stream
  constexpr bool takeOwnership = true;
  v2::FileParsers::MultithreadedSmilesMolSupplier suppl(
      new gzstream(fname), takeOwnership, threadParams, parseParams);

  // The write callback is called from the worker threads for each molecule
  // which was successfully parsed. This is where the library is populated, so
  // addMol() will be called by multiple threads at the same time. It isn't
  // called for records which can't be parsed.
  //
  // This needs to be set before the first call to next(), since that is what
  // starts the threads.
  suppl.setWriteCallback([&lib, &recordIdProp](RWMol &mol, const std::string &,
                                               unsigned int recordId) {
    mol.setProp(recordIdProp, recordId);
    lib.addMol(mol);
  });

  // ----------------
  // Run the supplier. The molecules are already in the library by the time
  // they get here, so there is nothing to do with them. We still need to take
  // them out of the output queue though: the worker threads stop when that is
  // full.
  //
  // next() returns null for records which could not be processed and, possibly,
  // when it reaches the end of the file.
  unsigned int numMols = 0;
  while (!suppl.atEnd()) {
    if (suppl.next()) {
      ++numMols;
    }
  }

  // ----------------
  // Every record should have made it into the library exactly once. The only
  // exception is a molecule which has a C atom with five bonds.
  const size_t badRecord = 45796;
  REQUIRE(records[badRecord].second == "ZINC12660006");
  CHECK(numMols == records.size() - 1);
  REQUIRE(lib.size() == records.size() - 1);

  std::vector<unsigned int> rows(lib.size());
  std::iota(rows.begin(), rows.end(), 0u);
  const auto names = lib.getKeys(rows, "_Name");
  const auto recordIds = lib.getKeys(rows, recordIdProp);

  // rowForRecord[i] will be the row of the library which has the i'th record
  constexpr auto notFound = std::numeric_limits<unsigned int>::max();
  std::vector<unsigned int> rowForRecord(records.size(), notFound);
  // there are a lot of rows here, so count the problems instead of using a
  // CHECK() for each of them
  unsigned int numProblems = 0;
  for (const auto row : rows) {
    REQUIRE(recordIds[row]);
    // the record IDs from the supplier start at 1
    const auto record = std::stoul(*recordIds[row]) - 1;
    REQUIRE(record < records.size());
    if (rowForRecord[record] != notFound ||
        names[row] != records[record].second) {
      ++numProblems;
    }
    rowForRecord[record] = row;
  }
  CHECK(numProblems == 0);
  // no duplicates and one row fewer than there are records means that exactly
  // one record is missing
  CHECK(rowForRecord[badRecord] == notFound);

  // ----------------
  // Make sure that the contents of the rows are correct: the molecule and the
  // fingerprint need to be the ones for that record, and the search needs to
  // return the row if (and only if) the molecule matches the query. Processing
  // all of the records again in a single thread would be slow, so only look at
  // some of them.
  const auto query = "c1ccccc1C(=O)N"_smarts;
  REQUIRE(query);
  const auto matches = lib.getMatches(*query);
  CHECK(!matches.empty());
  CHECK(matches.size() < lib.size());
  // results are sorted, so we can do a binary search below
  REQUIRE(std::ranges::is_sorted(matches));

  const PatternHolder fpGenerator(options.numBits);
  for (size_t record = 0; record < records.size(); record += 250) {
    CAPTURE(record, records[record].first);
    const auto row = rowForRecord[record];
    std::unique_ptr<RWMol> expected(SmilesToMol(records[record].first));
    REQUIRE(expected);
    CHECK(MolToSmiles(*lib[row]) == MolToSmiles(*expected));

    std::unique_ptr<ExplicitBitVect> fp(fpGenerator.makeFingerprint(*expected));
    CHECK(*lib.getFingerprint(row) == *fp);

    CHECK(std::ranges::binary_search(matches, row) ==
          !SubstructMatch(*expected, *query).empty());
  }
}
#endif

TEST_CASE("search order") {
  ArrowSubstructLibrary lib;
  for (const auto smi : {"CCO", "CCN", "CCC", "CCCl"}) {
    std::unique_ptr<RWMol> mol(SmilesToMol(smi));
    lib.addMol(*mol);
  }
  auto query = "CC"_smarts;
  lib.setSearchOrder({3, 1, 0, 2});
  for (const auto numThreads : {1, 2}) {
    CHECK(lib.getMatches(*query, SubstructMatchParameters(), numThreads) ==
          std::vector<unsigned int>{3, 1, 0, 2});
  }
  CHECK_THROWS_AS(lib.setSearchOrder({4}), IndexErrorException);
}

TEST_CASE("sorting by number of heavy atoms") {
  // use our own directory so that we can check for left over files
  const std::filesystem::path dir = tempFilename("rdkit_arrow_sort_test");
  std::filesystem::remove_all(dir);
  std::filesystem::create_directories(dir / "tmp");
  const auto filename = (dir / "sorted.arrow").string();
  auto numFiles = [](const std::filesystem::path &path) {
    return std::distance(std::filesystem::directory_iterator(path),
                         std::filesystem::directory_iterator());
  };

  const auto &mols = getMols();
  auto makeSource = [&mols](size_t numToFail) {
    return [&mols, numToFail,
            idx = size_t{0}](std::shared_ptr<const ROMol> &mol) mutable {
      if (idx == mols.size()) {
        return false;
      }
      if (idx == numToFail) {
        throw std::runtime_error("source failed");
      }
      auto res = std::make_shared<ROMol>(*mols[idx]);
      res->setProp("idx", idx);
      // the first molecule doesn't have this
      if (idx) {
        res->setProp("maybe", "val" + std::to_string(idx));
      }
      mol = std::move(res);
      ++idx;
      return true;
    };
  };
  constexpr auto neverFail = std::numeric_limits<size_t>::max();

  Options options;
  options.keyColumns = {"idx", "maybe"};
  ArrowSubstructLibrarySortParameters params;
  params.tempDir = (dir / "tmp").string();

  // the order we expect
  std::vector<unsigned int> order(mols.size());
  std::iota(order.begin(), order.end(), 0u);
  std::ranges::stable_sort(
      order, {}, [&mols](auto i) { return mols[i]->getNumHeavyAtoms(); });
  REQUIRE(!std::ranges::is_sorted(order));

  SECTION("results") {
    options.molFormat = GENERATE(MolFormat::Pickle, MolFormat::TrustedSmiles);
    options.fingerprintType =
        GENERATE(FingerprintType::None, FingerprintType::Pattern);
    options.batchSize = GENERATE(1u, 7u, 65536u);
    // every row is written separately, multiple rows at a time, all in memory
    params.maxBufferSize = GENERATE(size_t{1}, size_t{20000}, size_t{1} << 30);
    params.numThreads = GENERATE(1, 4);
    CAPTURE(options.batchSize, params.maxBufferSize, params.numThreads);

    ArrowSubstructLibrary reference(options);
    for (const auto idx : order) {
      ROMol mol(*mols[idx]);
      mol.setProp("idx", idx);
      if (idx) {
        mol.setProp("maybe", "val" + std::to_string(idx));
      }
      reference.addMol(mol);
    }

    const auto lib = buildSortedArrowSubstructLibrary(
        makeSource(neverFail), filename, options, params);
    CHECK(numFiles(dir / "tmp") == 0);
    CHECK(numFiles(dir) == 2);  // the output and the tmp directory
    // this ignores differences in how the rows are split into batches
    CHECK(lib.getTable()->Equals(*reference.getTable()));
    CHECK(lib.getSchema()->Equals(*reference.getSchema(), true));
    for (const auto &smarts : querySmarts) {
      std::unique_ptr<RWMol> query(SmartsToMol(smarts));
      CHECK(lib.getMatches(*query) == reference.getMatches(*query));
    }
    const auto numBatches = lib.getTable()->column(0)->num_chunks();
    if (params.maxBufferSize == size_t{1} << 30) {
      CHECK(numBatches ==
            static_cast<int>((mols.size() + options.batchSize - 1) /
                             options.batchSize));
    }
  }

  SECTION("suppliers") {
    const auto sdf =
        std::string(getenv("RDBASE")) + "/Data/NCI/first_200.props.sdf";
    options.keyColumns = {"SMILES"};
    std::vector<std::optional<std::string>> expected;
    for (const auto idx : order) {
      expected.emplace_back(mols[idx]->getProp<std::string>("SMILES"));
    }
    // make sure that this is actually testing the order
    REQUIRE(std::set(expected.begin(), expected.end()).size() > 150);
    auto checkOrder = [&](const auto &lib) {
      std::vector<unsigned int> rows(lib.size());
      std::iota(rows.begin(), rows.end(), 0u);
      CHECK(lib.getKeys(rows) == expected);
    };
    {
      SDMolSupplier suppl(sdf);
      checkOrder(
          buildSortedArrowSubstructLibrary(suppl, filename, options, params));
    }
    {
      v2::FileParsers::SDMolSupplier suppl(sdf);
      checkOrder(
          buildSortedArrowSubstructLibrary(suppl, filename, options, params));
    }
  }

#ifdef RDK_BUILD_THREADSAFE_SSS
  SECTION("multi-threaded supplier, records which can't be parsed") {
    std::string smiles;
    for (auto i = 0; i < 500; ++i) {
      smiles += std::string(1 + (i * 7) % 20, 'C') + " " + std::to_string(i) +
                (i % 10 ? "\n" : "\nnot_smiles bad\n");
    }
    v2::FileParsers::SmilesMolSupplierParams parseParams;
    parseParams.titleLine = false;
    v2::FileParsers::MultithreadedMolSupplier::Parameters threadParams;
    threadParams.numWriterThreads = 3;
    v2::FileParsers::MultithreadedSmilesMolSupplier suppl(
        new std::istringstream(smiles), true, threadParams, parseParams);
    params.maxBufferSize = 10000;
    const auto lib =
        buildSortedArrowSubstructLibrary(suppl, filename, options, params);
    REQUIRE(lib.size() == 500);
    CHECK(std::ranges::is_sorted(
        lib, {}, [](const auto &mol) { return mol->getNumHeavyAtoms(); }));
  }
#endif

  SECTION("only heavy atoms count") {
    options.keyColumns.clear();
    std::vector<std::string> smiles{"CC", "[H]C([H])([H])[H]", "CCC"};
    auto lib = buildSortedArrowSubstructLibrary(
        [&smiles, idx = size_t{0}](std::shared_ptr<const ROMol> &mol) mutable {
          if (idx == smiles.size()) {
            return false;
          }
          v2::SmilesParse::SmilesParserParams ps;
          ps.removeHs = false;
          mol = v2::SmilesParse::MolFromSmiles(smiles[idx++], ps);
          return true;
        },
        filename, options, params);
    REQUIRE(lib.size() == 3);
    CHECK(lib[0]->getNumAtoms() == 5);
    CHECK(lib[1]->getNumAtoms() == 2);
    // we can still add molecules
    CHECK(lib.addMol(*"C"_smiles) == 3);
    CHECK(lib.size() == 4);
  }

  SECTION("no molecules") {
    const auto lib = buildSortedArrowSubstructLibrary(
        [](std::shared_ptr<const ROMol> &) { return false; }, filename, options,
        params);
    CHECK(lib.size() == 0);
    CHECK(lib.getOptions().keyColumns == options.keyColumns);
  }

  SECTION("replacing the file used by another library") {
    auto lib = buildSortedArrowSubstructLibrary(makeSource(neverFail), filename,
                                                options, params);
    const auto smiles = MolToSmiles(*lib[0]);
    const auto lib2 = buildSortedArrowSubstructLibrary(
        [first = true](std::shared_ptr<const ROMol> &mol) mutable {
          mol.reset(SmilesToMol("CCCCCCCCCCCCCCCCO"));
          return std::exchange(first, false);
        },
        filename, options, params);
    CHECK(lib2.size() == 1);
    CHECK(lib.size() == mols.size());
    CHECK(MolToSmiles(*lib[0]) == smiles);
  }

  SECTION("errors") {
    params.maxBufferSize = GENERATE(size_t{1}, size_t{1} << 30);
    params.numThreads = GENERATE(1, 4);
    {
      std::ofstream existing(filename);
      existing << "original";
    }
    // it should be possible to have used the temporary file before failing
    CHECK_THROWS_AS(buildSortedArrowSubstructLibrary(makeSource(150), filename,
                                                     options, params),
                    std::runtime_error);
    // problems in the worker threads
    CHECK_THROWS(buildSortedArrowSubstructLibrary(
        [idx = 0](std::shared_ptr<const ROMol> &mol) mutable {
          mol = v2::SmilesParse::MolFromSmiles("CCO");
          if (++idx == 150) {
            // can't be converted to a string
            auto bad = std::make_shared<ROMol>(*mol);
            bad->setProp("idx", std::vector<std::shared_ptr<int>>());
            mol = bad;
          }
          return idx <= 200;
        },
        filename, options, params));
    CHECK(numFiles(dir / "tmp") == 0);
    CHECK(numFiles(dir) == 2);
    std::ifstream existing(filename);
    std::string contents;
    existing >> contents;
    CHECK(contents == "original");

    // problems with the output should be found before reading anything
    auto shouldNotBeCalled = [](std::shared_ptr<const ROMol> &) -> bool {
      throw std::logic_error("source was used");
    };
    CHECK_THROWS_AS(
        buildSortedArrowSubstructLibrary(
            shouldNotBeCalled, (dir / "missing" / "lib.arrow").string(),
            options, params),
        BadFileException);
    if (params.maxBufferSize == 1) {
      params.tempDir = (dir / "missing").string();
      CHECK_THROWS_AS(buildSortedArrowSubstructLibrary(
                          makeSource(neverFail), filename, options, params),
                      BadFileException);
      CHECK(numFiles(dir) == 2);
    }
  }
  std::filesystem::remove_all(dir);
}
