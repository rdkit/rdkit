//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "ArrowSubstructLibrary.h"

#include <DataStructs/BitOps.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <RDGeneral/BadFileException.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/Invariant.h>
#include <RDGeneral/RDThreads.h>

#include <arrow/array.h>
#include <arrow/array/concatenate.h>
#include <arrow/builder.h>
#include <arrow/io/file.h>
#include <arrow/io/memory.h>
#include <arrow/ipc/reader.h>
#include <arrow/ipc/writer.h>
#include <arrow/record_batch.h>
#include <arrow/result.h>
#include <arrow/table.h>
#include <arrow/type.h>
#include <arrow/util/compression.h>
#include <arrow/util/key_value_metadata.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <parquet/properties.h>
#include <parquet/schema.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <deque>
#include <filesystem>
#include <future>
#include <limits>
#include <map>
#include <mutex>
#include <random>
#include <shared_mutex>
#include <set>
#include <sstream>
#include <string_view>
#include <system_error>

namespace RDKit {

using Options = ArrowSubstructLibraryOptions;

namespace {
// ---------------------------
// metadata. The schema has the information about the library as a whole and
// each field is labelled with its role
const std::string versionKey = "rdkit.substructlibrary.version";
const std::string molFormatKey = "rdkit.substructlibrary.mol_format";
const std::string fpTypeKey = "rdkit.substructlibrary.fingerprint_type";
const std::string numBitsKey = "rdkit.substructlibrary.fingerprint_num_bits";
const std::string roleKey = "rdkit.substructlibrary.role";

constexpr unsigned int currentVersion = 1;

const std::string pickleFormat = "pickle";
const std::string trustedSmilesFormat = "trusted_smiles";

const std::string noFp = "none";
const std::string patternFp = "pattern";
const std::string tautomerPatternFp = "tautomer_pattern";

const std::string molRole = "mol";
const std::string fpRole = "fingerprint";
const std::string keyRole = "key";

void check(const arrow::Status &status) {
  if (!status.ok()) {
    throw ValueErrorException("Arrow error: " + status.ToString());
  }
}
template <typename T>
T check(arrow::Result<T> result) {
  check(result.status());
  return std::move(result).ValueUnsafe();
}
void checkFile(const arrow::Status &status, const std::string &filename) {
  if (!status.ok()) {
    throw BadFileException("Problems with file " + filename + ": " +
                           status.ToString());
  }
}
template <typename T>
T checkFile(arrow::Result<T> result, const std::string &filename) {
  checkFile(result.status(), filename);
  return std::move(result).ValueUnsafe();
}

bool hasFingerprints(const Options &options) {
  return options.fingerprintType != Options::FingerprintType::None;
}

unsigned int numFpBytes(const Options &options) {
  return options.numBits / 8 + (options.numBits % 8 ? 1 : 0);
}

void validateOptions(const Options &options) {
  if (!options.batchSize) {
    throw ValueErrorException("batchSize must be positive");
  }
  if (hasFingerprints(options) && !options.numBits) {
    throw ValueErrorException("numBits must be positive");
  }
  std::vector<std::string> names{options.molColumn};
  if (hasFingerprints(options)) {
    names.push_back(options.fingerprintColumn);
  }
  names.insert(names.end(), options.keyColumns.begin(),
               options.keyColumns.end());
  std::set<std::string> seen;
  for (const auto &name : names) {
    if (name.empty()) {
      throw ValueErrorException("column names cannot be empty");
    }
    if (!seen.insert(name).second) {
      throw ValueErrorException("duplicate column name: " + name);
    }
  }
}

std::shared_ptr<arrow::Schema> makeSchema(const Options &options) {
  auto roleMetadata = [](const std::string &role) {
    return arrow::key_value_metadata({roleKey}, {role});
  };
  const bool isPickle = options.molFormat == Options::MolFormat::Pickle;
  arrow::FieldVector fields{arrow::field(
      options.molColumn, isPickle ? arrow::binary() : arrow::utf8(), false,
      roleMetadata(molRole))};
  std::vector<std::string> keys{versionKey, molFormatKey, fpTypeKey};
  std::vector<std::string> values{std::to_string(currentVersion),
                                  isPickle ? pickleFormat : trustedSmilesFormat,
                                  noFp};
  if (hasFingerprints(options)) {
    fields.push_back(
        arrow::field(options.fingerprintColumn,
                     arrow::fixed_size_binary(rdcast<int>(numFpBytes(options))),
                     false, roleMetadata(fpRole)));
    values.back() = options.fingerprintType == Options::FingerprintType::Pattern
                        ? patternFp
                        : tautomerPatternFp;
    keys.push_back(numBitsKey);
    values.push_back(std::to_string(options.numBits));
  }
  for (const auto &key : options.keyColumns) {
    fields.push_back(
        arrow::field(key, arrow::utf8(), true, roleMetadata(keyRole)));
  }
  return arrow::schema(std::move(fields),
                       arrow::key_value_metadata(keys, values));
}

unsigned int parseUnsigned(const std::string &text, const std::string &what) {
  unsigned int res = 0;
  const auto end = text.data() + text.size();
  const auto [ptr, ec] = std::from_chars(text.data(), end, res);
  if (ec != std::errc() || ptr != end) {
    throw ValueErrorException("bad value for " + what + ": " + text);
  }
  return res;
}

// reconstruct the options from the metadata in the schema
Options optionsFromSchema(const arrow::Schema &schema) {
  const auto metadata = schema.metadata();
  auto getValue = [&metadata](const std::string &key) -> std::string {
    if (!metadata || !metadata->Contains(key)) {
      throw ValueErrorException(
          "Arrow schema does not have the RDKit metadata field " + key +
          ". Please provide ArrowSubstructLibraryOptions to use this table.");
    }
    return check(metadata->Get(key));
  };
  const auto version = parseUnsigned(getValue(versionKey), versionKey);
  if (!version || version > currentVersion) {
    throw ValueErrorException("unsupported ArrowSubstructLibrary version: " +
                              std::to_string(version));
  }

  Options options;
  const auto molFormat = getValue(molFormatKey);
  if (molFormat == pickleFormat) {
    options.molFormat = Options::MolFormat::Pickle;
  } else if (molFormat == trustedSmilesFormat) {
    options.molFormat = Options::MolFormat::TrustedSmiles;
  } else {
    throw ValueErrorException("unrecognized molecule format: " + molFormat);
  }
  const auto fpType = getValue(fpTypeKey);
  if (fpType == noFp) {
    options.fingerprintType = Options::FingerprintType::None;
  } else if (fpType == patternFp) {
    options.fingerprintType = Options::FingerprintType::Pattern;
  } else if (fpType == tautomerPatternFp) {
    options.fingerprintType = Options::FingerprintType::TautomerPattern;
  } else {
    throw ValueErrorException("unrecognized fingerprint type: " + fpType);
  }
  if (hasFingerprints(options)) {
    options.numBits = parseUnsigned(getValue(numBitsKey), numBitsKey);
  }

  unsigned int numMolColumns = 0;
  unsigned int numFpColumns = 0;
  for (const auto &field : schema.fields()) {
    if (!field->metadata() || !field->metadata()->Contains(roleKey)) {
      continue;
    }
    const auto role = check(field->metadata()->Get(roleKey));
    if (role == molRole) {
      options.molColumn = field->name();
      ++numMolColumns;
    } else if (role == fpRole) {
      options.fingerprintColumn = field->name();
      ++numFpColumns;
    } else if (role == keyRole) {
      options.keyColumns.push_back(field->name());
    }
  }
  if (numMolColumns != 1 ||
      numFpColumns != (hasFingerprints(options) ? 1u : 0u)) {
    throw ValueErrorException(
        "could not identify the molecule and fingerprint columns from the "
        "metadata in the Arrow schema");
  }
  return options;
}

const std::shared_ptr<arrow::Table> &checkTable(
    const std::shared_ptr<arrow::Table> &table) {
  if (!table) {
    throw ValueErrorException("no Arrow table provided");
  }
  return table;
}

}  // namespace

namespace detail {

//! The contents of a library
/*!
   Most of the data are in (immutable) Arrow RecordBatches. Rows which haven't
   been converted to a batch yet are in the write buffer.

   Copying this is inexpensive since the data are shared. The rows which are
   included in a copy are never modified afterwards: blocks in the write buffer
   have a fixed size, new rows are only added after the existing ones, and
   blocks are not reused. This means that a copy can be used without any locking
   while new molecules are being added to the original.
*/
struct ArrowSubstructContents {
  struct Batch {
    std::shared_ptr<arrow::RecordBatch> batch;
    unsigned int start;  // index of the first row
    // typed pointers to the columns of the batch.
    // n.b. StringArray is derived from BinaryArray
    const arrow::BinaryArray *mols = nullptr;
    const arrow::FixedSizeBinaryArray *fps = nullptr;
    std::vector<const arrow::StringArray *> keys;
  };
  struct Row {
    std::string mol;
    std::string fp;
    std::vector<std::optional<std::string>> keys;

    size_t numBytes() const {
      auto res = mol.size() + fp.size();
      for (const auto &key : keys) {
        res += key ? key->size() : 0;
      }
      return res;
    }
  };
  static constexpr unsigned int blockSize = 1024;
  using Block = std::array<Row, blockSize>;

  std::vector<std::shared_ptr<const Batch>> batches;
  unsigned int numBatched = 0;                  // number of rows in the batches
  std::vector<std::shared_ptr<Block>> pending;  // the write buffer
  unsigned int size = 0;                        // total number of rows

  const Row &pendingRow(unsigned int row) const {
    return (*pending[row / blockSize])[row % blockSize];
  }

  // the views returned here are valid for as long as this object exists
  std::string_view molData(unsigned int idx) const {
    const auto [batch, row] = locate(idx);
    return batch ? batch->mols->GetView(row)
                 : std::string_view(pendingRow(row).mol);
  }
  std::string_view fpData(unsigned int idx) const {
    const auto [batch, row] = locate(idx);
    return batch ? batch->fps->GetView(row)
                 : std::string_view(pendingRow(row).fp);
  }
  std::optional<std::string> key(unsigned int idx, size_t column) const {
    const auto [batch, row] = locate(idx);
    if (!batch) {
      return pendingRow(row).keys[column];
    }
    const auto &keys = *batch->keys[column];
    if (keys.IsNull(row)) {
      return std::nullopt;
    }
    return keys.GetString(row);
  }

 private:
  // returns the batch containing a row and the index of the row in that batch.
  // The batch is null if the row is in the write buffer
  std::pair<const Batch *, unsigned int> locate(unsigned int idx) const {
    if (idx >= size) {
      throw IndexErrorException(idx);
    }
    if (idx >= numBatched) {
      return {nullptr, idx - numBatched};
    }
    const auto next = std::upper_bound(
        batches.begin(), batches.end(), idx,
        [](unsigned int val, const auto &batch) { return val < batch->start; });
    const auto &batch = *std::prev(next);
    return {batch.get(), idx - batch->start};
  }
};

//! Manages the contents of a library, all of the functions are thread safe
class ArrowSubstructStore {
 public:
  using Contents = ArrowSubstructContents;

  explicit ArrowSubstructStore(const Options &options) : d_options(options) {
    validateOptions(d_options);
    d_schema = makeSchema(d_options);
    if (d_options.fingerprintType == Options::FingerprintType::Pattern) {
      d_fpGenerator = std::make_unique<PatternHolder>(d_options.numBits);
    } else if (hasFingerprints(d_options)) {
      d_fpGenerator =
          std::make_unique<TautomerPatternHolder>(d_options.numBits);
    }
  }

  ArrowSubstructStore(const arrow::Table &table, const Options &options)
      : ArrowSubstructStore(options) {
    // get the columns we need, in the order we need them
    arrow::ChunkedArrayVector columns;
    for (const auto &field : d_schema->fields()) {
      const auto indices = table.schema()->GetAllFieldIndices(field->name());
      if (indices.size() != 1) {
        throw ValueErrorException(
            (indices.empty() ? "column not found in Arrow table: "
                             : "column name is not unique in Arrow table: ") +
            field->name());
      }
      const auto &column = table.column(indices[0]);
      if (!column->type()->Equals(*field->type())) {
        throw ValueErrorException("column " + field->name() + " has type " +
                                  column->type()->ToString() + ", expected " +
                                  field->type()->ToString());
      }
      if (!field->nullable() && column->null_count()) {
        throw ValueErrorException("column " + field->name() +
                                  " contains null values");
      }
      columns.push_back(column);
    }
    auto selected =
        arrow::Table::Make(d_schema, std::move(columns), table.num_rows());
    check(selected->Validate());
    // this takes care of columns which aren't all chunked the same way
    arrow::TableBatchReader reader(*selected);
    for (auto &batch : check(reader.ToRecordBatches())) {
      checkSize(batch->num_rows());
      d_contents.size += static_cast<unsigned int>(batch->num_rows());
      addBatch(std::move(batch));
    }
  }

  const Options &options() const { return d_options; }
  const std::shared_ptr<arrow::Schema> &schema() const { return d_schema; }
  unsigned int size() const {
    const std::shared_lock lock(d_mutex);
    return d_contents.size;
  }

  //! returns a copy of the current contents, see above for what this means
  std::shared_ptr<const Contents> contents() const {
    const std::shared_lock lock(d_mutex);
    return std::make_shared<const Contents>(d_contents);
  }

  std::string molData(unsigned int idx) const {
    const std::shared_lock lock(d_mutex);
    return std::string(d_contents.molData(idx));
  }
  std::string fpData(unsigned int idx) const {
    const std::shared_lock lock(d_mutex);
    return std::string(d_contents.fpData(idx));
  }
  std::optional<std::string> key(unsigned int idx, size_t column) const {
    const std::shared_lock lock(d_mutex);
    return d_contents.key(idx, column);
  }

  void setSearchOrder(const std::vector<unsigned int> &order) {
    const std::unique_lock lock(d_mutex);
    for (const auto idx : order) {
      if (idx >= d_contents.size) {
        throw IndexErrorException(idx);
      }
    }
    d_searchOrder = order;
  }
  std::vector<unsigned int> searchOrder() const {
    const std::shared_lock lock(d_mutex);
    return d_searchOrder;
  }

  std::unique_ptr<RWMol> molFromData(const std::string &data) const {
    if (d_options.molFormat == Options::MolFormat::Pickle) {
      return std::make_unique<RWMol>(data);
    }
    // this needs to stay in sync with CachedTrustedSmilesMolHolder
    std::unique_ptr<RWMol> res(SmilesToMol(data, 0, false));
    if (res) {
      res->updatePropertyCache();
    }
    return res;
  }

  //! Arrow uses 32bit offsets for binary and utf8 arrays, so the amount of data
  //! in a single batch is limited to 2GB. Stay well below that.
  static constexpr size_t maxBatchBytes = size_t{1} << 30;

  //! generates the data for a molecule, this is the slow part of adding one
  Contents::Row makeRow(const ROMol &mol) const {
    Contents::Row row;
    if (d_options.molFormat == Options::MolFormat::Pickle) {
      MolPickler::pickleMol(mol, row.mol);
    } else {
      row.mol = MolToSmiles(mol);
    }
    if (d_fpGenerator) {
      std::unique_ptr<ExplicitBitVect> fp(d_fpGenerator->makeFingerprint(mol));
      row.fp = BitVectToBinaryText(*fp);
    }
    for (const auto &column : d_options.keyColumns) {
      std::string value;
      if (mol.getPropIfPresent(column, value)) {
        row.keys.emplace_back(std::move(value));
      } else {
        row.keys.emplace_back(std::nullopt);
      }
    }
    return row;
  }

  //! creates a batch from numRows rows. getRow is called with the index of a
  //! row and returns a reference to it
  template <typename GetRow>
  std::shared_ptr<arrow::RecordBatch> makeBatch(int64_t numRows,
                                                GetRow getRow) const {
    arrow::ArrayVector columns;

    // append is called with the builder and each of the rows
    auto addColumn = [&](auto &&builder, auto append) {
      check(builder.Reserve(numRows));
      for (int64_t i = 0; i < numRows; ++i) {
        check(append(builder, getRow(i)));
      }
      columns.push_back(check(builder.Finish()));
    };
    auto appendMol = [](auto &builder, const Contents::Row &row) {
      return builder.Append(row.mol);
    };
    if (d_options.molFormat == Options::MolFormat::Pickle) {
      addColumn(arrow::BinaryBuilder(), appendMol);
    } else {
      addColumn(arrow::StringBuilder(), appendMol);
    }
    if (hasFingerprints(d_options)) {
      addColumn(arrow::FixedSizeBinaryBuilder(d_schema->field(1)->type()),
                [](auto &builder, const Contents::Row &row) {
                  return builder.Append(row.fp);
                });
    }
    for (size_t which = 0; which < d_options.keyColumns.size(); ++which) {
      addColumn(arrow::StringBuilder(),
                [which](auto &builder, const Contents::Row &row) {
                  const auto &key = row.keys[which];
                  return key ? builder.Append(*key) : builder.AppendNull();
                });
    }
    return arrow::RecordBatch::Make(d_schema, numRows, std::move(columns));
  }

  unsigned int addMol(const ROMol &mol) {
    // do all of the slow work before acquiring the lock
    auto row = makeRow(mol);
    const auto numBytes = row.numBytes();

    const std::unique_lock lock(d_mutex);
    checkSize(1);
    if (d_pendingBytes && d_pendingBytes + numBytes > maxBatchBytes) {
      flush();
    }
    const auto pendingIdx = d_contents.size - d_contents.numBatched;
    if (pendingIdx / Contents::blockSize == d_contents.pending.size()) {
      d_contents.pending.push_back(std::make_shared<Contents::Block>());
    }
    (*d_contents.pending.back())[pendingIdx % Contents::blockSize] =
        std::move(row);
    d_pendingBytes += numBytes;
    const auto idx = d_contents.size++;
    if (pendingIdx + 1 >= d_options.batchSize) {
      flush();
    }
    return idx;
  }

  std::shared_ptr<arrow::Table> table() const {
    const auto current = contents();
    arrow::RecordBatchVector batches;
    batches.reserve(current->batches.size() + 1);
    for (const auto &batch : current->batches) {
      batches.push_back(batch->batch);
    }
    if (current->size > current->numBatched) {
      batches.push_back(pendingToBatch(*current));
    }
    return check(arrow::Table::FromRecordBatches(d_schema, batches));
  }

 private:
  void checkSize(int64_t numToAdd) const {
    if (numToAdd >
        static_cast<int64_t>(std::numeric_limits<unsigned int>::max() -
                             d_contents.size)) {
      throw ValueErrorException("too many rows for an ArrowSubstructLibrary");
    }
  }

  void addBatch(std::shared_ptr<arrow::RecordBatch> recordBatch) {
    const auto numRows = recordBatch->num_rows();
    if (!numRows) {
      return;
    }
    Contents::Batch batch;
    batch.start = d_contents.numBatched;
    // the types have already been checked
    int column = 0;
    batch.mols = static_cast<const arrow::BinaryArray *>(
        recordBatch->column(column++).get());
    batch.fps = nullptr;
    if (hasFingerprints(d_options)) {
      batch.fps = static_cast<const arrow::FixedSizeBinaryArray *>(
          recordBatch->column(column++).get());
    }
    while (column < recordBatch->num_columns()) {
      batch.keys.push_back(static_cast<const arrow::StringArray *>(
          recordBatch->column(column++).get()));
    }
    batch.batch = std::move(recordBatch);
    d_contents.batches.push_back(
        std::make_shared<const Contents::Batch>(std::move(batch)));
    d_contents.numBatched += static_cast<unsigned int>(numRows);
  }

  std::shared_ptr<arrow::RecordBatch> pendingToBatch(
      const Contents &contents) const {
    return makeBatch(contents.size - contents.numBatched,
                     [&contents](int64_t i) -> const Contents::Row & {
                       return contents.pendingRow(static_cast<unsigned int>(i));
                     });
  }

  void flush() {
    addBatch(pendingToBatch(d_contents));
    d_contents.pending.clear();
    d_pendingBytes = 0;
  }

  Options d_options;
  std::shared_ptr<arrow::Schema> d_schema;
  std::unique_ptr<const FPHolderBase> d_fpGenerator;

  mutable std::shared_mutex d_mutex;  // protects everything below here
  Contents d_contents;
  size_t d_pendingBytes = 0;  // amount of data in the write buffer
  std::vector<unsigned int> d_searchOrder;
};
}  // namespace detail

namespace {
using Store = detail::ArrowSubstructStore;
using Contents = detail::ArrowSubstructContents;

// ---------------------------
// Views of the contents of a library for use with the SubstructLibrary search
// code. They are never made available outside of this file and are only used
// for searching.
class ArrowMolHolder : public MolHolderBase {
 public:
  ArrowMolHolder(std::shared_ptr<const Contents> contents,
                 std::shared_ptr<const Store> store)
      : d_contents(std::move(contents)), d_store(std::move(store)) {}
  unsigned int addMol(const ROMol &) override {
    throw ValueErrorException(
        "molecules must be added using ArrowSubstructLibrary");
  }
  boost::shared_ptr<ROMol> getMol(unsigned int idx) const override {
    return boost::shared_ptr<ROMol>(
        d_store->molFromData(std::string(d_contents->molData(idx))).release());
  }
  unsigned int size() const override { return d_contents->size; }

 private:
  std::shared_ptr<const Contents> d_contents;
  std::shared_ptr<const Store> d_store;
};

// Base is either PatternHolder or TautomerPatternHolder. Deriving from those
// classes means that the search code recognizes the fingerprint type
template <class Base>
class ArrowFPHolder : public Base {
 public:
  ArrowFPHolder(std::shared_ptr<const Contents> contents, unsigned int numBits)
      : Base(numBits), d_contents(std::move(contents)) {}
  unsigned int size() const override { return d_contents->size; }
  std::function<bool(unsigned int)> makeFilter(
      const ExplicitBitVect &query) const override {
    // convert the query once so that we can directly compare it to the stored
    // data without having to construct bit vectors
    return [contents = d_contents.get(),
            queryText = BitVectToBinaryText(query)](unsigned int idx) {
      return CalcBitmapAllProbeBitsMatch(
          reinterpret_cast<const unsigned char *>(queryText.data()),
          reinterpret_cast<const unsigned char *>(contents->fpData(idx).data()),
          rdcast<unsigned int>(queryText.size()));
    };
  }

 private:
  std::shared_ptr<const Contents> d_contents;
};

size_t findKeyColumn(const Options &options, const std::string &column) {
  const auto &columns = options.keyColumns;
  if (column.empty() && !columns.empty()) {
    return 0;
  }
  const auto pos = std::find(columns.begin(), columns.end(), column);
  if (pos == columns.end()) {
    throw KeyErrorException(column);
  }
  return pos - columns.begin();
}

// ---------------------------
// I/O
using FileFormat = ArrowSubstructLibrary::FileFormat;

// Parquet files start (and end) with this
constexpr std::string_view parquetMagic = "PAR1";

arrow::Status writeParquet(
    const arrow::Table &table, const Options &options,
    const std::shared_ptr<arrow::io::OutputStream> &output) {
  parquet::WriterProperties::Builder builder;
  // not every build of Arrow supports every type of compression
  for (const auto codec :
       {arrow::Compression::ZSTD, arrow::Compression::SNAPPY}) {
    if (arrow::util::Codec::IsAvailable(codec)) {
      builder.compression(codec);
      break;
    }
  }
  // neither dictionaries nor min/max values are useful for these columns
  std::vector<std::string> columns{options.molColumn};
  if (hasFingerprints(options)) {
    columns.push_back(options.fingerprintColumn);
  }
  for (const auto &column : columns) {
    // n.b. a plain string would be split at any "."s in the name
    const auto path = std::make_shared<parquet::schema::ColumnPath>(
        std::vector<std::string>{column});
    builder.disable_dictionary(path);
    builder.disable_statistics(path);
  }
  // storing the Arrow schema ensures that we get the same column types back
  const auto arrowProperties =
      parquet::ArrowWriterProperties::Builder().store_schema()->build();
  return parquet::arrow::WriteTable(table, arrow::default_memory_pool(), output,
                                    parquet::DEFAULT_MAX_ROW_GROUP_LENGTH,
                                    builder.build(), arrowProperties);
}

arrow::Result<std::shared_ptr<arrow::Table>> readParquet(
    const std::shared_ptr<arrow::io::RandomAccessFile> &input) {
  ARROW_ASSIGN_OR_RAISE(auto reader, parquet::arrow::OpenFile(
                                         input, arrow::default_memory_pool()));
  reader->set_use_threads(true);
  return reader->ReadTable();
}

arrow::Result<std::shared_ptr<arrow::Table>> readIPCStream(
    const std::shared_ptr<arrow::io::InputStream> &input) {
  ARROW_ASSIGN_OR_RAISE(auto reader,
                        arrow::ipc::RecordBatchStreamReader::Open(input));
  return reader->ToTable();
}

arrow::Result<std::shared_ptr<arrow::Table>> readIPCFile(
    const std::shared_ptr<arrow::io::RandomAccessFile> &input) {
  ARROW_ASSIGN_OR_RAISE(auto reader,
                        arrow::ipc::RecordBatchFileReader::Open(input));
  return reader->ToTable();
}

std::shared_ptr<arrow::Table> tableFromString(const std::string &data) {
  // the arrays keep a reference to the buffer, so it needs to own its data
  auto input = std::make_shared<arrow::io::BufferReader>(
      arrow::Buffer::FromString(data));
  return check(data.starts_with(parquetMagic) ? readParquet(input)
                                              : readIPCStream(input));
}

std::shared_ptr<arrow::Table> tableFromFile(const std::string &filename,
                                            bool memoryMap) {
  auto file = checkFile(arrow::io::ReadableFile::Open(filename), filename);
  const auto start = checkFile(file->ReadAt(0, parquetMagic.size()), filename);
  if (std::string_view(*start) == parquetMagic) {
    return checkFile(readParquet(file), filename);
  }
  if (memoryMap) {
    return checkFile(
        readIPCFile(checkFile(arrow::io::MemoryMappedFile::Open(
                                  filename, arrow::io::FileMode::READ),
                              filename)),
        filename);
  }
  return checkFile(readIPCFile(file), filename);
}

//! Removes a file when it goes out of scope
class FileRemover {
 public:
  explicit FileRemover(std::string filename)
      : d_filename(std::move(filename)) {}
  FileRemover(const FileRemover &) = delete;
  FileRemover &operator=(const FileRemover &) = delete;
  ~FileRemover() {
    if (!d_filename.empty()) {
      std::error_code ec;
      std::filesystem::remove(d_filename, ec);
    }
  }
  void release() { d_filename.clear(); }

 private:
  std::string d_filename;
};

//! Returns a randomized name for a temporary file used when writing filename
/*!
  The file is in the same directory as filename if tempDir is empty.
*/
std::string getTempFilename(const std::string &filename,
                            const std::string &suffix,
                            const std::string &tempDir = "") {
  const std::filesystem::path path(filename);
  // the directory may be shared, so avoid collisions with other writers
  std::random_device rd;
  std::ostringstream name;
  name << path.filename().string() << "." << std::hex << rd() << rd() << suffix;
  const auto dir =
      tempDir.empty() ? path.parent_path() : std::filesystem::path(tempDir);
  return (dir / name.str()).string();
}

//! Calls write() with an output stream and then replaces filename with the
//! results. An existing file is not modified if there are problems.
/*!
  A library may be using a memory map of the file which is being written.
  Overwriting that would pull the rug out from under it, so write to a temporary
  file and move that into place when finished.
*/
template <typename Write>
void writeAndReplace(const std::string &filename, Write write) {
  const auto tmpName = getTempFilename(filename, ".tmp");
  auto output = checkFile(arrow::io::FileOutputStream::Open(tmpName), tmpName);
  FileRemover remover(tmpName);
  std::string error;
  try {
    auto status = write(output);
    if (status.ok()) {
      status = output->Close();
    }
    if (!status.ok()) {
      error = status.ToString();
    }
  } catch (...) {
    // open files can't be removed on every platform
    output.reset();
    throw;
  }
  output.reset();
  if (error.empty()) {
    std::error_code ec;
    std::filesystem::rename(tmpName, filename, ec);
    if (!ec) {
      remover.release();
      return;
    }
    error = ec.message();
  }
  throw BadFileException("Problems writing file " + filename + ": " + error);
}

// ---------------------------
// Sorting

//! Combines batches so that the ones which are written have the right size
class BatchCombiner {
 public:
  BatchCombiner(arrow::ipc::RecordBatchWriter &writer, int64_t maxRows,
                size_t maxBytes, const std::string &filename)
      : d_writer(writer),
        d_maxRows(maxRows),
        d_maxBytes(maxBytes),
        d_filename(filename) {}

  void add(const std::shared_ptr<arrow::RecordBatch> &batch) {
    int64_t start = 0;
    while (start < batch->num_rows()) {
      auto slice = batch->Slice(start, d_maxRows - d_numRows);
      const auto numBytes = getNumBytes(*slice);
      if (d_numBytes && d_numBytes + numBytes > d_maxBytes) {
        flush();
        continue;  // there is now space for more rows
      }
      start += slice->num_rows();
      d_numRows += slice->num_rows();
      d_numBytes += numBytes;
      d_batches.push_back(std::move(slice));
      if (d_numRows >= d_maxRows) {
        flush();
      }
    }
  }

  void flush() {
    if (d_batches.empty()) {
      return;
    }
    auto batch = d_batches.front();
    if (d_batches.size() > 1) {
      arrow::ArrayVector columns;
      for (auto i = 0; i < batch->num_columns(); ++i) {
        arrow::ArrayVector pieces;
        for (const auto &piece : d_batches) {
          pieces.push_back(piece->column(i));
        }
        columns.push_back(check(arrow::Concatenate(pieces)));
      }
      batch = arrow::RecordBatch::Make(batch->schema(), d_numRows,
                                       std::move(columns));
    }
    checkFile(d_writer.WriteRecordBatch(*batch), d_filename);
    d_batches.clear();
    d_numRows = 0;
    d_numBytes = 0;
  }

 private:
  static size_t getNumBytes(const arrow::RecordBatch &batch) {
    int64_t res = 0;
    for (const auto &column : batch.columns()) {
      if (const auto *fps =
              dynamic_cast<const arrow::FixedSizeBinaryArray *>(column.get())) {
        res += fps->length() * fps->byte_width();
      } else {
        res += static_cast<const arrow::BinaryArray &>(*column)
                   .total_values_length();
      }
    }
    return static_cast<size_t>(res);
  }

  arrow::ipc::RecordBatchWriter &d_writer;
  int64_t d_maxRows;
  size_t d_maxBytes;
  std::string d_filename;

  arrow::RecordBatchVector d_batches;
  int64_t d_numRows = 0;
  size_t d_numBytes = 0;
};

//! Sorts rows by the number of heavy atoms using a limited amount of memory
/*!
  Rows are collected in a buffer. Each time that is full it is sorted and
  written to a temporary file. There are only a limited number of different
  values for the number of heavy atoms, so we make sure that every batch in that
  file only has rows with the same value and keep track of which batches belong
  to each value. The sorted output can then be generated by simply reading the
  batches in the right order, there's no need to merge anything.
*/
class HeavyAtomSorter {
 public:
  struct Item {
    unsigned int numHeavyAtoms;
    Contents::Row row;
  };

  HeavyAtomSorter(const Store &store, size_t maxBufferSize,
                  std::string tempFilename)
      : d_store(store),
        d_maxBufferSize(maxBufferSize),
        d_maxBatchBytes(std::min(maxBufferSize, Store::maxBatchBytes)),
        d_tempFilename(std::move(tempFilename)) {}

  void add(Item item) {
    d_bufferSize += item.row.numBytes() + sizeof(Item) +
                    item.row.keys.capacity() * sizeof(item.row.keys[0]);
    d_buffer.push_back(std::move(item));
    if (d_bufferSize > d_maxBufferSize) {
      spill();
    }
  }

  //! writes all of the rows, in order. This can only be called once.
  void write(arrow::ipc::RecordBatchWriter &writer,
             const std::string &filename) {
    if (d_batchesForCount.empty()) {
      // everything fit in memory
      sortBuffer();
      forEachBlock(false, [&](auto, const auto &batch) {
        checkFile(writer.WriteRecordBatch(*batch), filename);
      });
      return;
    }
    spill();
    std::vector<Item>().swap(d_buffer);
    checkFile(d_tempWriter->Close(), d_tempFilename);
    checkFile(d_tempOutput->Close(), d_tempFilename);

    // this isn't memory mapped since we only need to read each batch once
    const auto input = checkFile(arrow::io::ReadableFile::Open(d_tempFilename),
                                 d_tempFilename);
    const auto reader = checkFile(
        arrow::ipc::RecordBatchFileReader::Open(input), d_tempFilename);
    BatchCombiner combiner(writer, d_store.options().batchSize, d_maxBatchBytes,
                           filename);
    for (const auto &[numHeavyAtoms, batches] : d_batchesForCount) {
      for (const auto which : batches) {
        combiner.add(checkFile(reader->ReadRecordBatch(which), d_tempFilename));
      }
    }
    combiner.flush();
  }

 private:
  void sortBuffer() {
    // stable, so that molecules with the same size stay in the input order
    std::ranges::stable_sort(d_buffer, {}, &Item::numHeavyAtoms);
  }

  //! splits the (sorted) buffer into batches and calls func with the number of
  //! heavy atoms in the first row and the batch for each of them
  template <typename Func>
  void forEachBlock(bool splitByCount, Func func) const {
    size_t start = 0;
    while (start < d_buffer.size()) {
      const auto numHeavyAtoms = d_buffer[start].numHeavyAtoms;
      auto numBytes = d_buffer[start].row.numBytes();
      auto end = start + 1;
      for (;
           end < d_buffer.size() && end - start < d_store.options().batchSize &&
           (!splitByCount || d_buffer[end].numHeavyAtoms == numHeavyAtoms);
           ++end) {
        numBytes += d_buffer[end].row.numBytes();
        if (numBytes > d_maxBatchBytes) {
          break;
        }
      }
      func(numHeavyAtoms,
           d_store.makeBatch(static_cast<int64_t>(end - start),
                             [&](int64_t i) -> const Contents::Row & {
                               return d_buffer[start + i].row;
                             }));
      start = end;
    }
  }

  void spill() {
    if (!d_tempWriter) {
      d_tempOutput = checkFile(
          arrow::io::FileOutputStream::Open(d_tempFilename), d_tempFilename);
      d_tempRemover = std::make_unique<FileRemover>(d_tempFilename);
      d_tempWriter =
          checkFile(arrow::ipc::MakeFileWriter(d_tempOutput, d_store.schema()),
                    d_tempFilename);
    }
    sortBuffer();
    forEachBlock(true, [this](auto numHeavyAtoms, const auto &batch) {
      checkFile(d_tempWriter->WriteRecordBatch(*batch), d_tempFilename);
      d_batchesForCount[numHeavyAtoms].push_back(d_numTempBatches++);
    });
    d_buffer.clear();
    d_bufferSize = 0;
  }

  const Store &d_store;
  size_t d_maxBufferSize;
  size_t d_maxBatchBytes;
  std::string d_tempFilename;

  std::vector<Item> d_buffer;
  size_t d_bufferSize = 0;

  // the batches in the temporary file for each number of heavy atoms
  std::map<unsigned int, std::vector<int>> d_batchesForCount;
  int d_numTempBatches = 0;
  // the order matters here: the file needs to be closed before it is removed
  std::unique_ptr<FileRemover> d_tempRemover;
  std::shared_ptr<arrow::io::OutputStream> d_tempOutput;
  std::shared_ptr<arrow::ipc::RecordBatchWriter> d_tempWriter;
};
}  // namespace

ArrowSubstructLibrary::ArrowSubstructLibrary(std::shared_ptr<Store> store)
    : d_store(std::move(store)) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(const Options &options)
    : ArrowSubstructLibrary(std::make_shared<Store>(options)) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(
    const std::shared_ptr<arrow::Table> &table)
    : ArrowSubstructLibrary(table,
                            optionsFromSchema(*checkTable(table)->schema())) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(
    const std::shared_ptr<arrow::Table> &table, const Options &options)
    : ArrowSubstructLibrary(
          std::make_shared<Store>(*checkTable(table), options)) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(const std::string &data)
    : ArrowSubstructLibrary(tableFromString(data)) {}

ArrowSubstructLibrary::ArrowSubstructLibrary(
    ArrowSubstructLibrary &&) noexcept = default;
ArrowSubstructLibrary &ArrowSubstructLibrary::operator=(
    ArrowSubstructLibrary &&) noexcept = default;
ArrowSubstructLibrary::~ArrowSubstructLibrary() = default;

ArrowSubstructLibrary ArrowSubstructLibrary::fromFile(
    const std::string &filename, bool memoryMap) {
  return ArrowSubstructLibrary(tableFromFile(filename, memoryMap));
}

unsigned int ArrowSubstructLibrary::addMol(const ROMol &mol) {
  return d_store->addMol(mol);
}

std::shared_ptr<RWMol> ArrowSubstructLibrary::getMol(unsigned int idx) const {
  return d_store->molFromData(d_store->molData(idx));
}

std::shared_ptr<RWMol> ArrowSubstructLibrary::const_iterator::operator*()
    const {
  PRECONDITION(dp_store, "iterator does not belong to a library");
  if (d_idx < 0 || d_idx >= static_cast<difference_type>(dp_store->size())) {
    throw IndexErrorException(static_cast<int>(d_idx));
  }
  return dp_store->molFromData(
      dp_store->molData(static_cast<unsigned int>(d_idx)));
}

std::string ArrowSubstructLibrary::getMolData(unsigned int idx) const {
  return d_store->molData(idx);
}

std::unique_ptr<ExplicitBitVect> ArrowSubstructLibrary::getFingerprint(
    unsigned int idx) const {
  if (!hasFingerprints(getOptions())) {
    throw ValueErrorException("library does not have fingerprints");
  }
  const auto text = d_store->fpData(idx);
  auto res = std::make_unique<ExplicitBitVect>(getOptions().numBits);
  UpdateBitVectFromBinaryText(*res, text);
  return res;
}

std::optional<std::string> ArrowSubstructLibrary::getKey(
    unsigned int idx, const std::string &column) const {
  const auto which = findKeyColumn(getOptions(), column);
  return d_store->key(idx, which);
}

std::vector<std::optional<std::string>> ArrowSubstructLibrary::getKeys(
    const std::vector<unsigned int> &indices, const std::string &column) const {
  const auto which = findKeyColumn(getOptions(), column);
  std::vector<std::optional<std::string>> res;
  res.reserve(indices.size());
  const auto contents = d_store->contents();
  for (const auto idx : indices) {
    res.push_back(contents->key(idx, which));
  }
  return res;
}

SubstructLibrary ArrowSubstructLibrary::getSearcher() const {
  const auto contents = d_store->contents();
  const auto &options = getOptions();
  boost::shared_ptr<MolHolderBase> mols(new ArrowMolHolder(contents, d_store));
  boost::shared_ptr<FPHolderBase> fps;
  switch (options.fingerprintType) {
    case Options::FingerprintType::None:
      break;
    case Options::FingerprintType::Pattern:
      fps.reset(new ArrowFPHolder<PatternHolder>(contents, options.numBits));
      break;
    case Options::FingerprintType::TautomerPattern:
      fps.reset(
          new ArrowFPHolder<TautomerPatternHolder>(contents, options.numBits));
      break;
  }
  SubstructLibrary res(mols, fps);
  // the order may have been changed after we got the contents, so it could
  // refer to molecules which were added since then
  auto order = d_store->searchOrder();
  std::erase_if(order, [&contents](auto idx) { return idx >= contents->size; });
  res.setSearchOrder(order);
  return res;
}

void ArrowSubstructLibrary::setSearchOrder(
    const std::vector<unsigned int> &order) {
  d_store->setSearchOrder(order);
}

std::vector<unsigned int> ArrowSubstructLibrary::getSearchOrder() const {
  return d_store->searchOrder();
}

unsigned int ArrowSubstructLibrary::size() const { return d_store->size(); }

const Options &ArrowSubstructLibrary::getOptions() const {
  return d_store->options();
}

std::shared_ptr<arrow::Schema> ArrowSubstructLibrary::getSchema() const {
  return d_store->schema();
}

std::shared_ptr<arrow::Table> ArrowSubstructLibrary::getTable() const {
  return d_store->table();
}

void ArrowSubstructLibrary::writeFile(const std::string &filename,
                                      FileFormat format) const {
  const auto table = getTable();
  writeAndReplace(filename,
                  [&](const std::shared_ptr<arrow::io::OutputStream> &output)
                      -> arrow::Status {
                    if (format == FileFormat::Parquet) {
                      return writeParquet(*table, getOptions(), output);
                    }
                    ARROW_ASSIGN_OR_RAISE(
                        auto writer,
                        arrow::ipc::MakeFileWriter(output, table->schema()));
                    ARROW_RETURN_NOT_OK(writer->WriteTable(*table));
                    return writer->Close();
                  });
}

std::string ArrowSubstructLibrary::serialize(FileFormat format) const {
  const auto table = getTable();
  auto output = check(arrow::io::BufferOutputStream::Create());
  if (format == FileFormat::Parquet) {
    check(writeParquet(*table, getOptions(), output));
  } else {
    auto writer = check(arrow::ipc::MakeStreamWriter(output, table->schema()));
    check(writer->WriteTable(*table));
    check(writer->Close());
  }
  return check(output->Finish())->ToString();
}

ArrowSubstructLibrary buildSortedArrowSubstructLibrary(
    const ArrowSubstructLibraryMolSource &source, const std::string &filename,
    const Options &options, const ArrowSubstructLibrarySortParameters &params) {
  PRECONDITION(source, "no source provided");
  // Molecules are handed to the worker threads in chunks. The number of atoms
  // is also limited so that sets of very large molecules don't need too much
  // memory
  constexpr size_t maxChunkMols = 100;
  constexpr size_t maxChunkAtoms = 10000;
  using Chunk = std::vector<std::shared_ptr<const ROMol>>;
  using Items = std::vector<HeavyAtomSorter::Item>;

  const Store store(options);

  bool atEnd = false;
  auto readChunk = [&source, &atEnd]() {
    Chunk res;
    size_t numAtoms = 0;
    std::shared_ptr<const ROMol> mol;
    while (!atEnd && res.size() < maxChunkMols && numAtoms < maxChunkAtoms) {
      mol.reset();
      if (!source(mol)) {
        atEnd = true;
      } else if (mol) {
        numAtoms += mol->getNumAtoms();
        res.push_back(std::move(mol));
      }
    }
    return res;
  };
  auto processChunk = [&store](Chunk &chunk) {
    Items res;
    res.reserve(chunk.size());
    for (auto &mol : chunk) {
      res.push_back({mol->getNumHeavyAtoms(), store.makeRow(*mol)});
      mol.reset();  // no longer needed
    }
    return res;
  };

  // creating the output file first means that we find out about any problems
  // with that before doing all of the work
  writeAndReplace(
      filename,
      [&](const std::shared_ptr<arrow::io::OutputStream> &output)
          -> arrow::Status {
        HeavyAtomSorter sorter(
            store, params.maxBufferSize,
            getTempFilename(filename, ".sort.tmp", params.tempDir));
        size_t numRows = 0;

        // The results are collected in the same order that the chunks were
        // read, so the output does not depend on the number of threads
        const auto numThreads = getNumThreadsToUse(params.numThreads);
        const auto policy =
            numThreads > 1 ? std::launch::async : std::launch::deferred;
        std::deque<std::future<Items>> pending;
        auto finishChunk = [&]() {
          auto items = pending.front().get();
          pending.pop_front();
          numRows += items.size();
          if (numRows > std::numeric_limits<unsigned int>::max()) {
            throw ValueErrorException(
                "too many rows for an ArrowSubstructLibrary");
          }
          for (auto &item : items) {
            sorter.add(std::move(item));
          }
        };
        for (auto chunk = readChunk(); !chunk.empty(); chunk = readChunk()) {
          if (pending.size() >= numThreads) {
            finishChunk();
          }
          pending.push_back(std::async(
              policy, [&processChunk, chunk = std::move(chunk)]() mutable {
                return processChunk(chunk);
              }));
        }
        while (!pending.empty()) {
          finishChunk();
        }

        ARROW_ASSIGN_OR_RAISE(
            auto writer, arrow::ipc::MakeFileWriter(output, store.schema()));
        sorter.write(*writer, filename);
        return writer->Close();
      });
  return ArrowSubstructLibrary::fromFile(filename);
}

}  // namespace RDKit
