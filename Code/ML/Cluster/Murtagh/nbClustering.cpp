//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <cstdlib>
#include <memory>

#include <RDGeneral/Invariant.h>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "HcDriver.h"

typedef double real;

namespace nb = nanobind;
using namespace nb::literals;

//
// Rather than deal with any nonsense like trying to get
// the distance matrix built properly on the f2c side of things
// (thus drowning in the waves of f2c hate), we'll generate
// the distance matrix on our own here and then call distdriver_
//
static void clusterit(const real *dataP, long n, long m, long iopt, long *ia,
                      long *ib, real *crit) {
  PRECONDITION(m >= 0, "point dimension must be non-negative");
  long len = RDKit::Murtagh::checkedPairCount(n);
  const auto totalCoords =
      static_cast<std::uint64_t>(n) * static_cast<std::uint64_t>(m);
  CHECK_INVARIANT(
      totalCoords <= std::numeric_limits<std::size_t>::max() / sizeof(real),
      "input array size exceeds addressable memory");
  const auto allocLen = len > 0 ? static_cast<std::size_t>(len) : 1;
  std::unique_ptr<real, decltype(&std::free)> dists(
      static_cast<real *>(std::calloc(allocLen, sizeof(real))), &std::free);
  CHECK_INVARIANT(dists != nullptr, "failed to allocate memory");

  std::size_t pos = 0;
  const auto un = static_cast<std::size_t>(n);
  const auto um = static_cast<std::size_t>(m);
  for (std::size_t i = 1; i < un; i++) {
    const std::size_t iTab = i * um;
    for (std::size_t j = 0; j < i; j++) {
      const std::size_t jTab = j * um;
      for (std::size_t k = 0; k < um; k++) {
        const double tmp = dataP[iTab + k] - dataP[jTab + k];
        dists.get()[pos] += tmp * tmp;
      }
      pos++;
    }
  }
  const int rc = distdriver_(&n, &len, dists.get(), &iopt, ia, ib, crit);
  CHECK_INVARIANT(rc == 0, "failed to allocate memory");
  (void)rc;
};

static nb::tuple Clustering_MurtaghCluster(
    nb::ndarray<nb::numpy, const double, nb::ndim<2>, nb::c_contig> data,
    int nPts, int sz, int option) {
  PRECONDITION(nPts > 0, "nPts must be positive");
  PRECONDITION(sz >= 0, "sz must be non-negative");
  CHECK_INVARIANT(data.shape(0) == static_cast<std::size_t>(nPts),
                  "data row count does not match nPts");
  CHECK_INVARIANT(data.shape(1) == static_cast<std::size_t>(sz),
                  "data column count does not match sz");
  RDKit::Murtagh::checkedPairCount(nPts);

  const auto count = static_cast<std::size_t>(nPts);
  std::unique_ptr<long, decltype(&std::free)> ia(
      static_cast<long *>(std::calloc(count, sizeof(long))), &std::free);
  std::unique_ptr<long, decltype(&std::free)> ib(
      static_cast<long *>(std::calloc(count, sizeof(long))), &std::free);
  std::unique_ptr<real, decltype(&std::free)> crit(
      static_cast<real *>(std::calloc(count, sizeof(real))), &std::free);
  CHECK_INVARIANT(ia && ib && crit, "failed to allocate memory");

  clusterit(data.data(), static_cast<long>(nPts), static_cast<long>(sz),
            static_cast<long>(option), ia.get(), ib.get(), crit.get());

  nb::list res;

  auto *iaPtr = ia.release();
  nb::capsule iaOwner(iaPtr, [](void *p) noexcept { std::free(p); });
  res.append(nb::ndarray<nb::numpy, long, nb::ndim<1>>(iaPtr, {count}, iaOwner));

  auto *ibPtr = ib.release();
  nb::capsule ibOwner(ibPtr, [](void *p) noexcept { std::free(p); });
  res.append(nb::ndarray<nb::numpy, long, nb::ndim<1>>(ibPtr, {count}, ibOwner));

  auto *critPtr = crit.release();
  nb::capsule critOwner(critPtr, [](void *p) noexcept { std::free(p); });
  res.append(
      nb::ndarray<nb::numpy, double, nb::ndim<1>>(critPtr, {count}, critOwner));

  return nb::tuple(res);
}

void distclusterit(real *dists, long n, long iopt, long *ia, long *ib,
                   real *crit) {
  long len = RDKit::Murtagh::checkedPairCount(n);
  const int rc = distdriver_(&n, &len, dists, &iopt, ia, ib, crit);
  CHECK_INVARIANT(rc == 0, "failed to allocate memory");
  (void)rc;
};

static nb::tuple Clustering_MurtaghDistCluster(
    nb::ndarray<nb::numpy, const double, nb::ndim<1>, nb::c_contig> data,
    int nPts, int option) {
  PRECONDITION(nPts > 0, "nPts must be positive");
  const long len = RDKit::Murtagh::checkedPairCount(nPts);
  CHECK_INVARIANT(data.shape(0) > 0, "distance matrix must not be empty");
  CHECK_INVARIANT(data.shape(0) >= static_cast<std::size_t>(len),
                  "distance matrix is smaller than nPts*(nPts-1)/2");

  const auto count = static_cast<std::size_t>(nPts);
  std::unique_ptr<long, decltype(&std::free)> ia(
      static_cast<long *>(std::calloc(count, sizeof(long))), &std::free);
  std::unique_ptr<long, decltype(&std::free)> ib(
      static_cast<long *>(std::calloc(count, sizeof(long))), &std::free);
  std::unique_ptr<real, decltype(&std::free)> crit(
      static_cast<real *>(std::calloc(count, sizeof(real))), &std::free);
  CHECK_INVARIANT(ia && ib && crit, "failed to allocate memory");

  distclusterit(const_cast<real *>(data.data()), static_cast<long>(nPts),
                static_cast<long>(option), ia.get(), ib.get(), crit.get());

  nb::list res;

  auto *iaPtr = ia.release();
  nb::capsule iaOwner(iaPtr, [](void *p) noexcept { std::free(p); });
  res.append(nb::ndarray<nb::numpy, long, nb::ndim<1>>(iaPtr, {count}, iaOwner));

  auto *ibPtr = ib.release();
  nb::capsule ibOwner(ibPtr, [](void *p) noexcept { std::free(p); });
  res.append(nb::ndarray<nb::numpy, long, nb::ndim<1>>(ibPtr, {count}, ibOwner));

  auto *critPtr = crit.release();
  nb::capsule critOwner(critPtr, [](void *p) noexcept { std::free(p); });
  res.append(
      nb::ndarray<nb::numpy, double, nb::ndim<1>>(critPtr, {count}, critOwner));

  return nb::tuple(res);
}

NB_MODULE(Clustering, m) {
  m.def("MurtaghCluster", Clustering_MurtaghCluster, "data"_a, "nPts"_a, "sz"_a,
        "option"_a,
        R"DOC(Cluster points using Murtagh's hierarchical clustering algorithm.

ARGUMENTS:
  - data: 2D NumPy array of point coordinates
  - nPts: number of points in the array
  - sz: number of coordinate values per point
  - option: clustering option passed to the underlying driver

RETURNS:
  - tuple of three 1D NumPy arrays containing the cluster results
)DOC");
  m.def("MurtaghDistCluster", Clustering_MurtaghDistCluster, "data"_a, "nPts"_a,
        "option"_a,
        R"DOC(Cluster using a precomputed condensed distance matrix.

ARGUMENTS:
  - data: 1D NumPy array containing the lower triangle of the distance matrix
  - nPts: number of points in the array
  - option: clustering option passed to the underlying driver

RETURNS:
  - tuple of three 1D NumPy arrays containing the cluster results
)DOC");
}
