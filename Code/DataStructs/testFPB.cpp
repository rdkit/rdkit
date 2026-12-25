//
//  Copyright (C) 2016-2025 Greg Landrum and other RDKit contributors
//
//  @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>
#include <cstring>
#include <fstream>
#include <sstream>
#include <RDGeneral/utils.h>
#include <DataStructs/ExplicitBitVect.h>
#include <DataStructs/FPBReader.h>
#include <cstdint>
#include <memory>
#include <vector>

using namespace RDKit;

void _basicsTest(FPBReader &fps) {
  fps.init();
  REQUIRE(fps.length() == 100);
  REQUIRE(fps.nBits() == 2048);

  {  // pop counts
    std::pair<unsigned int, unsigned int> offsets;
    offsets = fps.getFPIdsInCountRange(17, 17);
    REQUIRE(offsets.first == 0);
    REQUIRE(offsets.second == 1);
    offsets = fps.getFPIdsInCountRange(60, 65);
    REQUIRE(offsets.first == 96);
    REQUIRE(offsets.second == 100);
    offsets = fps.getFPIdsInCountRange(160, 165);
    REQUIRE(offsets.first == 100);
    REQUIRE(offsets.second == 100);
  }
  {  // get* version
    std::string nm = fps.getId(0);
    REQUIRE(nm == "ZINC00902219");
    boost::shared_ptr<ExplicitBitVect> fp = fps.getFP(0);
    REQUIRE(fp);
    REQUIRE(fp->getNumBits() == 2048);
    REQUIRE(fp->getNumOnBits() == 17);
    unsigned int obs[17] = {1,   80,  183, 222,  227,  231,  482,  650, 807,
                            811, 831, 888, 1335, 1411, 1664, 1820, 1917};
    for (unsigned int i = 0; i < fp->getNumOnBits(); ++i) {
      REQUIRE(fp->getBit(obs[i]));
    }
  }
  {  // operator[] version
    std::pair<boost::shared_ptr<ExplicitBitVect>, std::string> tpl = fps[0];
    boost::shared_ptr<ExplicitBitVect> fp = tpl.first;
    REQUIRE(fp);
    REQUIRE(fp->getNumBits() == 2048);
    REQUIRE(fp->getNumOnBits() == 17);
    unsigned int obs[17] = {1,   80,  183, 222,  227,  231,  482,  650, 807,
                            811, 831, 888, 1335, 1411, 1664, 1820, 1917};
    for (unsigned int i = 0; i < fp->getNumOnBits(); ++i) {
      REQUIRE(fp->getBit(obs[i]));
    }
    REQUIRE(tpl.second == "ZINC00902219");
  }
  {  // test another fp
    boost::shared_ptr<ExplicitBitVect> fp = fps.getFP(3);
    REQUIRE(fp);
    REQUIRE(fp->getNumBits() == 2048);
    REQUIRE(fp->getNumOnBits() == 20);
    unsigned int obs[20] = {1,   8,    80,   95,   222,  227, 457,
                            482, 650,  680,  715,  807,  831, 845,
                            888, 1226, 1556, 1711, 1917, 1982};
    for (unsigned int i = 0; i < fp->getNumOnBits(); ++i) {
      REQUIRE(fp->getBit(obs[i]));
    }
    std::string nm = fps.getId(3);
    REQUIRE(nm == "ZINC04803506");
  }
}

TEST_CASE("FPBReader Basics") {
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename);
    _basicsTest(fps);
    fps.cleanup();  // make sure this doesn't cause problems
  }
}

TEST_CASE("Lazy FPBReader Basics") {
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename, true);
    _basicsTest(fps);
    fps.cleanup();  // make sure this doesn't cause problems
  }
}

TEST_CASE("FPBReader Tanimoto") {
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename);
    fps.init();
    REQUIRE(fps.length() == 100);
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      REQUIRE(feq(fps.getTanimoto(0, bytes), 1.0));
      REQUIRE(feq(fps.getTanimoto(1, bytes), 0.3703));
    }
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(1);
      REQUIRE(bytes);
      REQUIRE(feq(fps.getTanimoto(1, bytes), 1.0));
      REQUIRE(feq(fps.getTanimoto(0, bytes), 0.3703));
      REQUIRE(feq(fps.getTanimoto(2, bytes), 1.0));
      REQUIRE(feq(fps.getTanimoto(5, bytes), 0.2903));
    }
  }
}

TEST_CASE("FPBReader Tanimoto Neighbors") {
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename);
    fps.init();
    REQUIRE(fps.length() == 100);
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTanimotoNeighbors(bytes);
      REQUIRE(nbrs.size() == 1);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
    }
    {  // with a threshold
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTanimotoNeighbors(bytes, 0.30);
      REQUIRE(nbrs.size() == 5);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
      REQUIRE(feq(nbrs[1].first, 0.3703));
      REQUIRE(nbrs[1].second == 1);
    }
    {  // with a threshold, no screen
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTanimotoNeighbors(bytes, 0.30, false);
      REQUIRE(nbrs.size() == 5);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
      REQUIRE(feq(nbrs[1].first, 0.3703));
      REQUIRE(nbrs[1].second == 1);
    }
    {  // with a threshold
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(95);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTanimotoNeighbors(bytes, 0.30);
      REQUIRE(nbrs.size() == 2);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 95);
      REQUIRE(feq(nbrs[1].first, 0.4125));
      REQUIRE(nbrs[1].second == 89);
    }
  }
}

TEST_CASE("Lazy FPBReader Basics 2") {
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename, true);
    fps.init();
    REQUIRE(fps.length() == 100);
    REQUIRE(fps.nBits() == 2048);

    {  // pop counts
      std::pair<unsigned int, unsigned int> offsets;
      offsets = fps.getFPIdsInCountRange(17, 17);
      REQUIRE(offsets.first == 0);
      REQUIRE(offsets.second == 1);
      offsets = fps.getFPIdsInCountRange(60, 65);
      REQUIRE(offsets.first == 96);
      REQUIRE(offsets.second == 100);
      offsets = fps.getFPIdsInCountRange(160, 165);
      REQUIRE(offsets.first == 100);
      REQUIRE(offsets.second == 100);
    }
    {  // get* version
      std::string nm = fps.getId(0);
      REQUIRE(nm == "ZINC00902219");
      boost::shared_ptr<ExplicitBitVect> fp = fps.getFP(0);
      REQUIRE(fp);
      REQUIRE(fp->getNumBits() == 2048);
      REQUIRE(fp->getNumOnBits() == 17);
      unsigned int obs[17] = {1,   80,  183, 222,  227,  231,  482,  650, 807,
                              811, 831, 888, 1335, 1411, 1664, 1820, 1917};
      for (unsigned int i = 0; i < fp->getNumOnBits(); ++i) {
        REQUIRE(fp->getBit(obs[i]));
      }
    }
    {  // operator[] version
      std::pair<boost::shared_ptr<ExplicitBitVect>, std::string> tpl = fps[0];
      boost::shared_ptr<ExplicitBitVect> fp = tpl.first;
      REQUIRE(fp);
      REQUIRE(fp->getNumBits() == 2048);
      REQUIRE(fp->getNumOnBits() == 17);
      unsigned int obs[17] = {1,   80,  183, 222,  227,  231,  482,  650, 807,
                              811, 831, 888, 1335, 1411, 1664, 1820, 1917};
      for (unsigned int i = 0; i < fp->getNumOnBits(); ++i) {
        REQUIRE(fp->getBit(obs[i]));
      }
      REQUIRE(tpl.second == "ZINC00902219");
    }
    {  // test another fp
      boost::shared_ptr<ExplicitBitVect> fp = fps.getFP(3);
      REQUIRE(fp);
      REQUIRE(fp->getNumBits() == 2048);
      REQUIRE(fp->getNumOnBits() == 20);
      unsigned int obs[20] = {1,   8,    80,   95,   222,  227, 457,
                              482, 650,  680,  715,  807,  831, 845,
                              888, 1226, 1556, 1711, 1917, 1982};
      for (unsigned int i = 0; i < fp->getNumOnBits(); ++i) {
        REQUIRE(fp->getBit(obs[i]));
      }
      std::string nm = fps.getId(3);
      REQUIRE(nm == "ZINC04803506");
    }
  }
}

TEST_CASE("Lazy FPBReader Tanimoto") {
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename, true);
    fps.init();
    REQUIRE(fps.length() == 100);
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      REQUIRE(feq(fps.getTanimoto(0, bytes), 1.0));
      REQUIRE(feq(fps.getTanimoto(1, bytes), 0.3703));
    }
    {
      boost::shared_ptr<ExplicitBitVect> ebv = fps.getFP(0);
      REQUIRE(ebv);
      REQUIRE(feq(fps.getTanimoto(0, *ebv.get()), 1.0));
      REQUIRE(feq(fps.getTanimoto(1, *ebv.get()), 0.3703));
    }
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(1);
      REQUIRE(bytes);
      REQUIRE(feq(fps.getTanimoto(1, bytes), 1.0));
      REQUIRE(feq(fps.getTanimoto(0, bytes), 0.3703));
      REQUIRE(feq(fps.getTanimoto(2, bytes), 1.0));
      REQUIRE(feq(fps.getTanimoto(5, bytes), 0.2903));
    }
  }
}

TEST_CASE("Lazy FPBReader Tanimoto Neighbors") {
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename, true);
    fps.init();
    REQUIRE(fps.length() == 100);
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTanimotoNeighbors(bytes);
      REQUIRE(nbrs.size() == 1);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
    }
    {  // with a threshold
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTanimotoNeighbors(bytes, 0.30);
      REQUIRE(nbrs.size() == 5);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
      REQUIRE(feq(nbrs[1].first, 0.3703));
      REQUIRE(nbrs[1].second == 1);
    }
    {  // with a threshold
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(95);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTanimotoNeighbors(bytes, 0.30);
      REQUIRE(nbrs.size() == 2);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 95);
      REQUIRE(feq(nbrs[1].first, 0.4125));
      REQUIRE(nbrs[1].second == 89);
    }
    {  // ebv with a threshold
      boost::shared_ptr<ExplicitBitVect> ebv = fps.getFP(95);
      REQUIRE(ebv);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTanimotoNeighbors(*ebv.get(), 0.30);
      REQUIRE(nbrs.size() == 2);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 95);
      REQUIRE(feq(nbrs[1].first, 0.4125));
      REQUIRE(nbrs[1].second == 89);
    }
  }
}

// need forward declarations of some of the detail functions (doesn't make sense
// to include these in a public interface and there aren't enough of them to
// make it worth adding a detail header)
namespace RDKit {
namespace detail {
boost::dynamic_bitset<> *bytesToBitset(const std::uint8_t *fpData,
                                       std::uint32_t nBits);
std::uint8_t *bitsetToBytes(const boost::dynamic_bitset<> &bitset);
}  // namespace detail
}  // namespace RDKit
TEST_CASE("Bitset Details") {
  BOOST_LOG(rdInfoLog)
      << "-----------------------\n Testing some internal bitset details"
      << std::endl;
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {  // test round-tripping bytes -> dynamic_bitest -> bytes
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename, true);
    fps.init();
    REQUIRE(fps.length() == 100);
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);

      // -------------------
      // start with bytes -> a bitset
      boost::dynamic_bitset<> *dbs =
          RDKit::detail::bytesToBitset(bytes.get(), fps.nBits());
      REQUIRE(dbs);
      REQUIRE(dbs->size() == fps.nBits());
      REQUIRE(dbs->count() == 17);

      unsigned int obs[17] = {1,   80,  183, 222,  227,  231,  482,  650, 807,
                              811, 831, 888, 1335, 1411, 1664, 1820, 1917};
      for (unsigned int i = 0; i < dbs->count(); ++i) {
        REQUIRE((*dbs)[obs[i]]);
      }

      // -------------------
      // and now go the other way
      std::uint8_t *newBytes = RDKit::detail::bitsetToBytes(*dbs);
      REQUIRE(newBytes);
      for (unsigned int i = 0; i < fps.nBits() / 8; ++i) {
        REQUIRE(newBytes[i] == bytes[i]);
      }

      delete dbs;
      delete[] newBytes;
    }
  }
}

TEST_CASE("Bitset conversions with a non-multiple of 64 bits") {
  // MACCS-sized fingerprints have 21 bytes, which is not a whole number of
  // 64-bit blocks.
  const std::uint32_t nBits = 168;
  std::uint8_t bytes[nBits / 8] = {};
  const std::vector<unsigned int> onBits = {0, 7, 63, 64, 127, 128, 160, 167};
  for (auto bit : onBits) {
    bytes[bit / 8] |= 1u << (bit % 8);
  }

  std::unique_ptr<boost::dynamic_bitset<>> dbs(
      RDKit::detail::bytesToBitset(bytes, nBits));
  REQUIRE(dbs);
  CHECK(dbs->size() == nBits);
  CHECK(dbs->count() == onBits.size());
  for (auto bit : onBits) {
    CHECK((*dbs)[bit]);
  }

  std::unique_ptr<std::uint8_t[]> roundTrip(
      RDKit::detail::bitsetToBytes(*dbs));
  for (unsigned int i = 0; i < nBits / 8; ++i) {
    CHECK(roundTrip[i] == bytes[i]);
  }
}

TEST_CASE("FPBReader Contains") {
  BOOST_LOG(rdInfoLog)
      << "-----------------------\n Testing FPBReader contains search"
      << std::endl;
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename);
    fps.init();
    REQUIRE(fps.length() == 100);
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<unsigned int> nbrs = fps.getContainingNeighbors(bytes);
      REQUIRE(nbrs.size() == 1);
      REQUIRE(nbrs[0] == 0);
    }
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(1);
      REQUIRE(bytes);
      std::vector<unsigned int> nbrs = fps.getContainingNeighbors(bytes);
      REQUIRE(nbrs.size() == 4);
      REQUIRE(nbrs[0] == 1);
      REQUIRE(nbrs[1] == 2);
      REQUIRE(nbrs[2] == 3);
      REQUIRE(nbrs[3] == 4);
    }
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(16);
      REQUIRE(bytes);
      std::vector<unsigned int> nbrs = fps.getContainingNeighbors(bytes);
      REQUIRE(nbrs.size() == 2);
      REQUIRE(nbrs[0] == 16);
      REQUIRE(nbrs[1] == 17);
    }
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(87);
      REQUIRE(bytes);
      std::vector<unsigned int> nbrs = fps.getContainingNeighbors(bytes);
      REQUIRE(nbrs.size() == 4);
      REQUIRE(nbrs[0] == 85);
      REQUIRE(nbrs[1] == 86);
      REQUIRE(nbrs[2] == 87);
      REQUIRE(nbrs[3] == 88);
    }
    {
      boost::shared_ptr<ExplicitBitVect> ebv = fps.getFP(87);
      REQUIRE(ebv);
      std::vector<unsigned int> nbrs = fps.getContainingNeighbors(*ebv.get());
      REQUIRE(nbrs.size() == 4);
      REQUIRE(nbrs[0] == 85);
      REQUIRE(nbrs[1] == 86);
      REQUIRE(nbrs[2] == 87);
      REQUIRE(nbrs[3] == 88);
    }
  }
}

TEST_CASE("FPBReader Tversky") {
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename);
    fps.init();
    REQUIRE(fps.length() == 100);
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      REQUIRE(feq(fps.getTversky(0, bytes, 1., 1.), 1.0));
      REQUIRE(feq(fps.getTversky(1, bytes, 1., 1.), 0.3703));
    }
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(1);
      REQUIRE(bytes);
      REQUIRE(feq(fps.getTversky(1, bytes, 1., 1.), 1.0));
      REQUIRE(feq(fps.getTversky(0, bytes, 1., 1.), 0.3703));
      REQUIRE(feq(fps.getTversky(2, bytes, 1, 1.), 1.0));
      REQUIRE(feq(fps.getTversky(5, bytes, 1., 1.), 0.2903));
    }
  }
}

TEST_CASE("FPBReader Tversky Neighbors") {
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    FPBReader fps(filename);
    fps.init();
    REQUIRE(fps.length() == 100);
    {
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTverskyNeighbors(bytes, 1., 1.);
      REQUIRE(nbrs.size() == 1);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
    }
    {  // with a threshold
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTverskyNeighbors(bytes, 1., 1., 0.3);
      REQUIRE(nbrs.size() == 5);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
      REQUIRE(feq(nbrs[1].first, 0.3703));
      REQUIRE(nbrs[1].second == 1);
    }
    {  // with a threshold, asymmetric
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTverskyNeighbors(bytes, 1., 0.5, 0.3);
      REQUIRE(nbrs.size() == 5);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
      REQUIRE(feq(nbrs[1].first, 0.4255));
      REQUIRE(nbrs[1].second == 1);
    }
    {  // with a threshold,  no screen
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTverskyNeighbors(bytes, 1., 1., 0.3, false);
      REQUIRE(nbrs.size() == 5);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
      REQUIRE(feq(nbrs[1].first, 0.3703));
      REQUIRE(nbrs[1].second == 1);
    }
    {  // with a threshold, asymmetric, no screen
      boost::shared_array<std::uint8_t> bytes = fps.getBytes(0);
      REQUIRE(bytes);
      std::vector<std::pair<double, unsigned int>> nbrs =
          fps.getTverskyNeighbors(bytes, 1., 0.5, 0.3, false);
      REQUIRE(nbrs.size() == 5);
      REQUIRE(feq(nbrs[0].first, 1.));
      REQUIRE(nbrs[0].second == 0);
      REQUIRE(feq(nbrs[1].first, 0.4255));
      REQUIRE(nbrs[1].second == 1);
    }
  }
}

TEST_CASE("Github Issue 1118") {
  BOOST_LOG(rdInfoLog) << "-----------------------\n Testing github issue "
                          "1118: deleting non-initialized FPBReader causes seg "
                          "fault"
                       << std::endl;
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/";
  {
    std::string filename = pathName + "zim.head100.fpb";
    auto *fps = new FPBReader(filename);
    delete fps;
  }
  {
    auto *fps = new FPBReader();
    delete fps;
  }
  {
    std::string filename = pathName + "zim.head100.fpb";
    std::ifstream ifs(filename.c_str());
    auto *fps = new FPBReader(&ifs, false);
    delete fps;
  }
  BOOST_LOG(rdInfoLog) << "Finished" << std::endl;
}

namespace {
// zim.head100.fpb with the location of its FPID chunk. The file is 8 bytes of
// magic followed by repeated <uint64 size><4 byte name><size bytes> chunks.
struct FPIDChunk {
  std::string data;
  size_t header = 0;       // position of the chunk's size field
  size_t body = 0;         // position of num4ByteElements
  std::uint64_t size = 0;  // number of bytes in the chunk body
};

std::uint32_t readU32(const std::string &d, size_t p) {
  std::uint32_t v = 0;
  memcpy(&v, d.data() + p, 4);
  return v;
}
void writeU32(std::string &d, size_t p, std::uint32_t v) {
  memcpy(&d[p], &v, 4);
}
std::string packU64(std::uint64_t v) {
  return std::string(reinterpret_cast<const char *>(&v), 8);
}

FPIDChunk loadFPIDChunk() {
  FPIDChunk res;
  std::string pathName = getenv("RDBASE");
  pathName += "/Code/DataStructs/testData/zim.head100.fpb";
  std::ifstream ifs(pathName.c_str(), std::ios_base::binary);
  res.data.assign((std::istreambuf_iterator<char>(ifs)),
                  std::istreambuf_iterator<char>());
  REQUIRE(res.data.size() > 16);
  size_t p = 8;
  while (p + 12 <= res.data.size()) {
    std::uint64_t sz = 0;
    memcpy(&sz, res.data.data() + p, 8);
    std::string nm = res.data.substr(p + 8, 4);
    if (nm == "FPID") {
      res.header = p;
      res.body = p + 12;
      res.size = sz;
      break;
    }
    if (nm == "FEND") {
      break;
    }
    p += 12 + sz;
  }
  REQUIRE(res.body != 0);
  return res;
}

// replaces the FPID chunk with one holding newBody
std::string replaceFPIDChunk(const FPIDChunk &chunk,
                             const std::string &newBody) {
  return chunk.data.substr(0, chunk.header) + packU64(newBody.size()) + "FPID" +
         newBody + chunk.data.substr(chunk.body + chunk.size);
}
}  // namespace

TEST_CASE("truncated FPID offset table does not read out of bounds") {
  // a crafted .fpb with a bogus element count in the FPID chunk used to make
  // the identifier offset pointer run off the start of the chunk buffer, so
  // getId() read out of bounds (confirmed with ASan). See the read path in
  // detail::extractId / extractIds.
  FPIDChunk chunk = loadFPIDChunk();
  SECTION("offset table larger than the chunk") {
    writeU32(chunk.data, chunk.body, 0x40000000);
    for (bool lazy : {false, true}) {
      std::istringstream iss(chunk.data, std::ios_base::binary);
      FPBReader fps(&iss, false, lazy);
      REQUIRE_THROWS_AS(fps.init(), BadFileException);
    }
  }
  SECTION("chunk shorter than its two count fields") {
    std::string data = replaceFPIDChunk(chunk, std::string(4, '\0'));
    for (bool lazy : {false, true}) {
      std::istringstream iss(data, std::ios_base::binary);
      FPBReader fps(&iss, false, lazy);
      REQUIRE_THROWS_AS(fps.init(), BadFileException);
    }
  }
}

TEST_CASE("FPID record offsets outside the chunk are rejected") {
  FPIDChunk chunk = loadFPIDChunk();
  std::uint32_t num4 = readU32(chunk.data, chunk.body);
  std::uint32_t num8 = readU32(chunk.data, chunk.body + 4);
  REQUIRE(num4 == 100);
  REQUIRE(num8 == 0);
  // offset i of the table is the start of id i; offset i+1 is its end
  size_t table = chunk.body + chunk.size - (num4 + 1) * 4;
  SECTION("end offset past the end of the chunk") {
    writeU32(chunk.data, table + 4, chunk.size + 1);
    for (bool lazy : {false, true}) {
      std::istringstream iss(chunk.data, std::ios_base::binary);
      FPBReader fps(&iss, false, lazy);
      fps.init();
      REQUIRE_THROWS_AS(fps.getId(0), BadFileException);
      REQUIRE(fps.getId(3) == "ZINC04803506");
    }
  }
  SECTION("end offset before the start offset") {
    writeU32(chunk.data, table + 8, 0);
    for (bool lazy : {false, true}) {
      std::istringstream iss(chunk.data, std::ios_base::binary);
      FPBReader fps(&iss, false, lazy);
      fps.init();
      REQUIRE_THROWS_AS(fps.getId(1), BadFileException);
      REQUIRE(fps.getId(0) == "ZINC00902219");
    }
  }
}

TEST_CASE("FPID chunk with 8 byte offsets") {
  // the 8 byte offsets follow the (num4ByteElements + 1) 4 byte ones; rewrite
  // the table of the test file so that part of it uses 8 byte offsets and
  // check that the ids still come back unchanged.
  FPIDChunk chunk = loadFPIDChunk();
  std::uint32_t num4 = readU32(chunk.data, chunk.body);
  REQUIRE(num4 == 100);
  REQUIRE(readU32(chunk.data, chunk.body + 4) == 0);
  size_t table = chunk.body + chunk.size - (num4 + 1) * 4;
  std::string idData =
      chunk.data.substr(chunk.body + 8, table - chunk.body - 8);

  std::vector<std::string> expected;
  {
    std::istringstream iss(chunk.data, std::ios_base::binary);
    FPBReader fps(&iss, false, false);
    fps.init();
    for (unsigned int i = 0; i < num4; ++i) {
      expected.push_back(fps.getId(i));
    }
  }

  for (std::uint32_t new4 : {0u, 50u}) {
    std::uint32_t new8 = num4 - new4;
    std::string body;
    body.append(reinterpret_cast<const char *>(&new4), 4);
    body.append(reinterpret_cast<const char *>(&new8), 4);
    body += idData;
    for (std::uint32_t i = 0; i <= num4; ++i) {
      std::uint32_t off = readU32(chunk.data, table + i * 4);
      if (i <= new4) {
        body.append(reinterpret_cast<const char *>(&off), 4);
      } else {
        body += packU64(off);
      }
    }
    std::string data = replaceFPIDChunk(chunk, body);
    for (bool lazy : {false, true}) {
      std::istringstream iss(data, std::ios_base::binary);
      FPBReader fps(&iss, false, lazy);
      fps.init();
      for (unsigned int i = 0; i < num4; ++i) {
        CHECK(fps.getId(i) == expected[i]);
      }
      REQUIRE_THROWS_AS(fps.getId(num4), ValueErrorException);
    }
  }
}
