//
//  Copyright (C) 2019
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <catch2/catch_all.hpp>
#include <RDGeneral/types.h>
#include <RDGeneral/test.h>
#include <DataStructs/ExplicitBitVect.h>
#include <DataStructs/BitOps.h>
#include <ML/Cluster/Murtagh/HcDriver.h>
#include <SimDivPickers/HierarchicalClusterPicker.h>
#include <SimDivPickers/LeaderPicker.h>

#include <algorithm>
#include <cstdint>
#include <fstream>

template <typename T>
class BVFunctor {
 public:
  BVFunctor(const T &obj) : d_obj(obj) {}
  ~BVFunctor() = default;
  double operator()(unsigned int i, unsigned int j) {
    double res = 1. - TanimotoSimilarity(*d_obj[i], *d_obj[j]);
    return res;
  }
  const T &d_obj;
};

TEST_CASE(
    "Leader Picker basics"
    "[LeaderPicker]") {
  std::string rdbase = getenv("RDBASE");
  std::string fName =
      rdbase + "/Code/SimDivPickers/Wrap/test_data/chembl_cyps.head.fps";
  std::ifstream inf(fName);
  std::string fpsText;
  std::getline(inf, fpsText);
  std::vector<std::unique_ptr<ExplicitBitVect>> fps;
  while (!inf.eof() && !fpsText.empty()) {
    fps.emplace_back(new ExplicitBitVect(fpsText.size() * 4));
    UpdateBitVectFromFPSText(*fps.back(), fpsText);
    std::getline(inf, fpsText);
  };
  REQUIRE(fps.size() == 1000);
  BVFunctor<std::vector<std::unique_ptr<ExplicitBitVect>>> bvf(fps);
  RDPickers::LeaderPicker pkr;
  SECTION("basics1") {
    double threshold = 0.8;
    auto res = pkr.lazyPick(bvf, fps.size(), 0, threshold);
    CHECK(res.size() == 146);
    for (unsigned i = 0; i < res.size(); ++i) {
      for (unsigned j = 0; j < i; ++j) {
        CHECK(bvf(res[i], res[j]) >= threshold);
      }
    }
  }
  SECTION("basics2") {
    double threshold = 0.9;
    auto res = pkr.lazyPick(bvf, fps.size(), 0, threshold);
    CHECK(res.size() == 14);
    for (unsigned i = 0; i < res.size(); ++i) {
      for (unsigned j = 0; j < i; ++j) {
        CHECK(bvf(res[i], res[j]) >= threshold);
      }
    }
  }
#ifdef RDK_BUILD_THREADSAFE_SSS
  SECTION("basics multithreaded") {
    double threshold = 0.8;
    RDKit::INT_VECT firstPicks;
    int nThreads = 0;  // use max available
    auto res =
        pkr.lazyPick(bvf, fps.size(), 0, firstPicks, threshold, nThreads);
    CHECK(res.size() == 146);
    for (unsigned i = 0; i < res.size(); ++i) {
      for (unsigned j = 0; j < i; ++j) {
        CHECK(bvf(res[i], res[j]) >= threshold);
      }
    }
  }
#endif
}

TEST_CASE("HierarchicalClusterPicker Murtagh driver",
          "[HierarchicalClusterPicker]") {
  // 6 points in 3 tight pairs along a line: {0.0, 0.1}, {10.0, 10.1}, {25.0, 25.2}
  const double coords[6] = {0.0, 0.1, 10.0, 10.1, 25.0, 25.2};
  const auto buildLowerTri = [&]() {
    std::vector<double> distMat;
    for (unsigned int i = 1; i < 6; ++i) {
      for (unsigned int j = 0; j < i; ++j) {
        const double d = coords[i] - coords[j];
        distMat.push_back(d * d);
      }
    }
    return distMat;
  };

  for (auto method :
       {RDPickers::HierarchicalClusterPicker::WARD,
        RDPickers::HierarchicalClusterPicker::SLINK,
        RDPickers::HierarchicalClusterPicker::CLINK,
        RDPickers::HierarchicalClusterPicker::UPGMA}) {
    RDPickers::HierarchicalClusterPicker picker(method);
    auto d1 = buildLowerTri();
    auto clusters = picker.cluster(d1.data(), 6, 3);
    REQUIRE(clusters.size() == 3);
    for (auto &cls : clusters) {
      std::sort(cls.begin(), cls.end());
      REQUIRE(cls.size() == 2);
      CHECK(cls[0] % 2 == 0);
      CHECK(cls[1] == cls[0] + 1);
    }

    auto d2 = buildLowerTri();
    auto picks = picker.pick(d2.data(), 6, 3);
    REQUIRE(picks.size() == 3);
    std::sort(picks.begin(), picks.end());
    CHECK(picks[0] / 2 == 0);
    CHECK(picks[1] / 2 == 1);
    CHECK(picks[2] / 2 == 2);
  }

  SECTION("single-point degenerate input and 32-bit f2c pair-count bounds") {
    RDPickers::HierarchicalClusterPicker picker(
        RDPickers::HierarchicalClusterPicker::WARD);
    double dummy = 0.0;
    auto singleCluster = picker.cluster(&dummy, 1, 1);
    REQUIRE(singleCluster.size() == 1);
    CHECK(singleCluster[0] == RDKit::INT_VECT{0});

    CHECK(RDKit::Murtagh::checkedPairCount<std::int32_t>(0) == 0);
    CHECK(RDKit::Murtagh::checkedPairCount<std::int32_t>(1) == 0);
    if constexpr (sizeof(std::size_t) >= 8) {
      CHECK(RDKit::Murtagh::checkedPairCount<std::int32_t>(65536) ==
            2147450880);
      CHECK_THROWS_AS(RDKit::Murtagh::checkedPairCount<std::int32_t>(65537),
                      Invar::Invariant);
    } else {
      CHECK(RDKit::Murtagh::checkedPairCount<std::int32_t>(32768) == 536854528);
      CHECK_THROWS_AS(RDKit::Murtagh::checkedPairCount<std::int32_t>(32769),
                      Invar::Invariant);
    }
    CHECK_THROWS_AS(RDKit::Murtagh::checkedPairCount<std::int32_t>(-1),
                    Invar::Invariant);
  }
}
