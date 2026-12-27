#include <catch2/catch_all.hpp>

#include <cstdint>
#include <string>
#include <vector>

#include "bench_common.hpp"

#include <DataStructs/BitOps.h>
#include <DataStructs/ExplicitBitVect.h>

namespace {
constexpr unsigned int numBytes = 256;  // 2048 bit fingerprints
constexpr unsigned int numFps = 1000;

// A set of contiguous fingerprints which starts `offset` bytes past an 8 byte
// boundary
class Bitmaps {
 public:
  explicit Bitmaps(unsigned int offset)
      : d_storage((numFps * numBytes) / sizeof(std::uint64_t) + 1),
        d_offset(offset) {
    REQUIRE(offset < sizeof(std::uint64_t));
  }
  unsigned char *operator[](unsigned int idx) {
    return reinterpret_cast<unsigned char *>(d_storage.data()) + d_offset +
           idx * numBytes;
  }

 private:
  std::vector<std::uint64_t> d_storage;
  unsigned int d_offset;
};

// ANDing random values gives a bit density of 1/8
unsigned char randomByte(std::uint64_t idx) {
  return static_cast<unsigned char>(bench_common::nth_random(3 * idx) &
                                    bench_common::nth_random(3 * idx + 1) &
                                    bench_common::nth_random(3 * idx + 2));
}
}  // namespace

TEST_CASE("CalcBitmap operations", "[bitops]") {
  // 0: aligned data, 1: unaligned data
  const auto offset = GENERATE(0u, 1u);
  const std::string suffix = offset ? " (unaligned)" : " (aligned)";

  Bitmaps queries(offset);
  auto *query = queries[0];
  for (auto i = 0u; i < numBytes; ++i) {
    query[i] = randomByte(i);
  }
  Bitmaps fps(offset);
  // every one of these contains all of the query's bits, so screening cannot
  // stop early
  Bitmaps supersets(offset);
  for (auto i = 0u; i < numFps; ++i) {
    for (auto j = 0u; j < numBytes; ++j) {
      fps[i][j] = randomByte((i + 1) * numBytes + j);
      supersets[i][j] = fps[i][j] | query[j];
    }
  }

  BENCHMARK("CalcBitmapPopcount" + suffix) {
    auto sum = 0u;
    for (auto i = 0u; i < numFps; ++i) {
      sum += CalcBitmapPopcount(fps[i], numBytes);
    }
    return sum;
  };

  BENCHMARK("CalcBitmapTanimoto" + suffix) {
    auto sum = 0.0;
    for (auto i = 0u; i < numFps; ++i) {
      sum += CalcBitmapTanimoto(query, fps[i], numBytes);
    }
    return sum;
  };

  BENCHMARK("CalcBitmapDice" + suffix) {
    auto sum = 0.0;
    for (auto i = 0u; i < numFps; ++i) {
      sum += CalcBitmapDice(query, fps[i], numBytes);
    }
    return sum;
  };

  BENCHMARK("CalcBitmapTversky" + suffix) {
    auto sum = 0.0;
    for (auto i = 0u; i < numFps; ++i) {
      sum += CalcBitmapTversky(query, fps[i], numBytes, 0.9, 0.1);
    }
    return sum;
  };

  BENCHMARK("CalcBitmapAllProbeBitsMatch, match" + suffix) {
    auto sum = 0u;
    for (auto i = 0u; i < numFps; ++i) {
      sum += CalcBitmapAllProbeBitsMatch(query, supersets[i], numBytes);
    }
    return sum;
  };

  BENCHMARK("CalcBitmapAllProbeBitsMatch, no match" + suffix) {
    auto sum = 0u;
    for (auto i = 0u; i < numFps; ++i) {
      sum += CalcBitmapAllProbeBitsMatch(query, fps[i], numBytes);
    }
    return sum;
  };
}

// these use the bitmap operations internally
TEST_CASE("ExplicitBitVect similarity", "[bitops]") {
  auto makeFingerprint = [](unsigned int which) {
    ExplicitBitVect res(numBytes * 8);
    for (auto i = 0u; i < numBytes; ++i) {
      const auto byte = randomByte(which * numBytes + i);
      for (auto bit = 0u; bit < 8; ++bit) {
        if (byte & (1u << bit)) {
          res.setBit(i * 8 + bit);
        }
      }
    }
    return res;
  };
  const auto query = makeFingerprint(0);
  std::vector<ExplicitBitVect> fps;
  fps.reserve(numFps);
  for (auto i = 0u; i < numFps; ++i) {
    fps.push_back(makeFingerprint(i + 1));
  }

  BENCHMARK("NumOnBitsInCommon") {
    auto sum = 0;
    for (const auto &fp : fps) {
      sum += NumOnBitsInCommon(query, fp);
    }
    return sum;
  };

  BENCHMARK("TanimotoSimilarity") {
    auto sum = 0.0;
    for (const auto &fp : fps) {
      sum += TanimotoSimilarity(query, fp);
    }
    return sum;
  };
}
