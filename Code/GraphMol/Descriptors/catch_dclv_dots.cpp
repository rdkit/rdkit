//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
// heavy lifting of the code generation done with github copilot

#include <catch2/catch_all.hpp>

#include "DCLV_dots.h"
#include "DCLV_dots_1280.h"
#include "DCLV_dots_5120.h"

#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <vector>

namespace {
using RDGeom::Point3D;
using Face = std::array<Point3D, 3>;

Point3D unit(Point3D p) {
  p.normalize();
  return p;
}

std::vector<Face> icosahedron() {
  const auto phi = (1.0 + std::sqrt(5.0)) / 2.0;
  std::vector<Point3D> vertices;
  for (const auto a : {-1.0, 1.0}) {
    for (const auto b : {-1.0, 1.0}) {
      vertices.push_back(unit({0, a * phi, b}));
      vertices.push_back(unit({a * phi, b, 0}));
      vertices.push_back(unit({a, 0, b * phi}));
    }
  }
  const auto edgeLengthSq = (vertices[0] - vertices[3]).lengthSq();
  std::vector<Face> faces;
  for (size_t i = 0; i < vertices.size(); ++i) {
    for (size_t j = i + 1; j < vertices.size(); ++j) {
      for (size_t k = j + 1; k < vertices.size(); ++k) {
        if (std::abs((vertices[i] - vertices[j]).lengthSq() - edgeLengthSq) <
                1e-10 &&
            std::abs((vertices[j] - vertices[k]).lengthSq() - edgeLengthSq) <
                1e-10 &&
            std::abs((vertices[k] - vertices[i]).lengthSq() - edgeLengthSq) <
                1e-10) {
          faces.push_back({vertices[i], vertices[j], vertices[k]});
        }
      }
    }
  }
  return faces;
}

std::vector<Face> subdivide(const std::vector<Face> &faces) {
  std::vector<Face> result;
  result.reserve(faces.size() * 4);
  for (const auto &f : faces) {
    const auto ab = unit(f[0] + f[1]);
    const auto bc = unit(f[1] + f[2]);
    const auto ca = unit(f[2] + f[0]);
    result.push_back({f[0], ab, ca});
    result.push_back({f[1], bc, ab});
    result.push_back({f[2], ca, bc});
    result.push_back({ab, bc, ca});
  }
  return result;
}

template <size_t N>
void checkDots(const Point3D (&dots)[N], const std::vector<Face> &faces,
               double tolerance) {
  REQUIRE(N == faces.size());
  std::vector<Point3D> expected;
  expected.reserve(faces.size());
  for (const auto &f : faces) {
    expected.push_back(unit(f[0] + f[1] + f[2]));
  }
  std::vector<bool> matched(expected.size(), false);
  for (size_t i = 0; i < N; ++i) {
    INFO("dot index: " << i);
    CHECK_THAT(dots[i].length(), Catch::Matchers::WithinAbs(1.0, tolerance));
    auto best = std::numeric_limits<double>::max();
    size_t bestIdx = expected.size();
    for (size_t j = 0; j < expected.size(); ++j) {
      const auto dist = (dots[i] - expected[j]).lengthSq();
      if (dist < best) {
        best = dist;
        bestIdx = j;
      }
    }
    REQUIRE(best < tolerance * tolerance);
    REQUIRE_FALSE(matched[bestIdx]);
    matched[bestIdx] = true;
  }
}

double faceArea(const std::vector<Face> &faces) {
  double result = 0.0;
  for (const auto &face : faces) {
    result +=
        (face[1] - face[0]).crossProduct(face[2] - face[0]).length() / 2.0;
  }
  return result;
}
}  // namespace

TEST_CASE("DCLV subdivided icosahedron dots", "[DCLV]") {
  namespace dense = RDKit::Descriptors::DCLV5120;
  auto faces = icosahedron();
  REQUIRE(faces.size() == 20);
  faces = subdivide(subdivide(faces));

  SECTION("320 dots") {
    REQUIRE(std::size(RDKit::Descriptors::DCLV320::standardDots) == 320);
    checkDots(RDKit::Descriptors::DCLV320::standardDots, faces, 1e-6);
    const auto surfaceArea = faceArea(faces);
    CHECK_THAT(surfaceArea,
               Catch::Matchers::WithinAbs(
                   RDKit::Descriptors::DCLV320::standardArea, 5e-5));
    CHECK_THAT(
        surfaceArea / std::size(RDKit::Descriptors::DCLV320::standardDots),
        Catch::Matchers::WithinAbs(RDKit::Descriptors::DCLV320::dotArea, 1e-7));
  }

  SECTION("1280 dots") {
    namespace medium = RDKit::Descriptors::DCLV1280;
    faces = subdivide(faces);
    REQUIRE(std::size(medium::standardDots) == 1280);
    REQUIRE(medium::numDots == std::size(medium::standardDots));
    checkDots(medium::standardDots, faces, 1e-10);
    const auto surfaceArea = faceArea(faces);
    CHECK_THAT(surfaceArea,
               Catch::Matchers::WithinAbs(medium::standardArea, 1e-12));
    CHECK_THAT(medium::dotArea * std::size(medium::standardDots),
               Catch::Matchers::WithinAbs(surfaceArea, 1e-12));
  }

  SECTION("5120 dots") {
    faces = subdivide(subdivide(faces));
    REQUIRE(std::size(dense::standardDots) == 5120);
    REQUIRE(dense::numDots == std::size(dense::standardDots));
    checkDots(dense::standardDots, faces, 1e-10);
    const auto surfaceArea = faceArea(faces);
    CHECK_THAT(surfaceArea,
               Catch::Matchers::WithinAbs(dense::standardArea, 1e-12));
    CHECK_THAT(dense::dotArea * std::size(dense::standardDots),
               Catch::Matchers::WithinAbs(surfaceArea, 1e-12));
  }
}
