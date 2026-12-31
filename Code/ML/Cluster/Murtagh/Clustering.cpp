//
//  Copyright (C) 2002-2010 Greg Landrum and Rational Discovery LLC
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#define PY_ARRAY_UNIQUE_SYMBOL Py_Array_API_Clustering

#include <RDBoost/Wrap.h>

namespace python = boost::python;

#include <cstdlib>
#include <memory>

#include <RDBoost/import_array.h>
#include "HcDriver.h"

typedef double real;

//
// Rather than deal with any nonsense like trying to get
// the distance matrix built properly on the f2c side of things
// (thus drowning in the waves of f2c hate), we'll generate
// the distance matrix on our own here and then call distdriver_
//
static void clusterit(const real *dataP, long int n, long int m, long int iopt,
                      long int *ia, long int *ib, real *crit) {
  PRECONDITION(m >= 0, "point dimension must be non-negative");
  long int len = RDKit::Murtagh::checkedPairCount(n);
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

static void capsule_cleanup(PyObject *capsule) {
  void *ptr = PyCapsule_GetPointer(capsule, nullptr);
  std::free(ptr);
}

static PyObject *makeOwnedArray(void *ptr, npy_intp n, int typenum) {
  PyObject *cap = PyCapsule_New(ptr, nullptr, capsule_cleanup);
  if (!cap) {
    std::free(ptr);
    python::throw_error_already_set();
  }
  PyObject *arr = PyArray_SimpleNewFromData(1, &n, typenum, ptr);
  if (!arr) {
    Py_DECREF(cap);
    python::throw_error_already_set();
  }
  if (PyArray_SetBaseObject(reinterpret_cast<PyArrayObject *>(arr), cap) < 0) {
    Py_DECREF(arr);
    python::throw_error_already_set();
  }
  return arr;
}

static PyObject *Clustering_MurtaghCluster(python::object data, int nPts,
                                           int sz, int option) {
  PRECONDITION(nPts > 0, "nPts must be positive");
  PRECONDITION(sz >= 0, "sz must be non-negative");
  PyArrayObject *dataContig = nullptr;
  if (PyArray_Check(data.ptr())) {
    dataContig = reinterpret_cast<PyArrayObject *>(
        PyArray_ContiguousFromObject(data.ptr(), NPY_DOUBLE, 2, 2));
    if (!dataContig) {
      python::throw_error_already_set();
    }
  } else {
    throw_value_error("PyArray_Type expected as input");
    return nullptr;
  }

  python::handle<> dataOwner(reinterpret_cast<PyObject *>(dataContig));
  CHECK_INVARIANT(PyArray_DIM(dataContig, 0) >= nPts,
                  "data row count is smaller than nPts");
  CHECK_INVARIANT(PyArray_DIM(dataContig, 1) >= sz,
                  "data column count is smaller than sz");
  RDKit::Murtagh::checkedPairCount(nPts);

  const auto count = static_cast<std::size_t>(nPts);
  std::unique_ptr<long int, decltype(&std::free)> ia(
      static_cast<long int *>(std::calloc(count, sizeof(long int))),
      &std::free);
  std::unique_ptr<long int, decltype(&std::free)> ib(
      static_cast<long int *>(std::calloc(count, sizeof(long int))),
      &std::free);
  std::unique_ptr<real, decltype(&std::free)> crit(
      static_cast<real *>(std::calloc(count, sizeof(real))), &std::free);
  CHECK_INVARIANT(ia && ib && crit, "failed to allocate memory");

  clusterit(static_cast<const real *>(PyArray_DATA(dataContig)), nPts, sz,
            option, ia.get(), ib.get(), crit.get());

  python::handle<> res(PyTuple_New(3));
  const auto dim = static_cast<npy_intp>(nPts);
  PyTuple_SetItem(res.get(), 0, makeOwnedArray(ia.release(), dim, NPY_LONG));
  PyTuple_SetItem(res.get(), 1, makeOwnedArray(ib.release(), dim, NPY_LONG));
  PyTuple_SetItem(res.get(), 2,
                  makeOwnedArray(crit.release(), dim, NPY_DOUBLE));
  return python::incref(res.get());
};

void distclusterit(real *dists, long int n, long int iopt, long int *ia,
                   long int *ib, real *crit) {
  long int len = RDKit::Murtagh::checkedPairCount(n);
  const int rc = distdriver_(&n, &len, dists, &iopt, ia, ib, crit);
  CHECK_INVARIANT(rc == 0, "failed to allocate memory");
  (void)rc;
};

static PyObject *Clustering_MurtaghDistCluster(python::object data, int nPts,
                                               int option) {
  PRECONDITION(nPts > 0, "nPts must be positive");
  PyArrayObject *dataContig = nullptr;
  if (PyArray_Check(data.ptr())) {
    dataContig = reinterpret_cast<PyArrayObject *>(
        PyArray_ContiguousFromObject(data.ptr(), NPY_DOUBLE, 1, 1));
    if (!dataContig) {
      python::throw_error_already_set();
    }
  } else {
    throw_value_error("PyArray_Type expected as input");
    return nullptr;
  }

  python::handle<> dataOwner(reinterpret_cast<PyObject *>(dataContig));
  const long int len = RDKit::Murtagh::checkedPairCount(nPts);
  CHECK_INVARIANT(
      static_cast<std::uint64_t>(PyArray_DIM(dataContig, 0)) >=
          static_cast<std::uint64_t>(len),
      "distance matrix is smaller than nPts*(nPts-1)/2");

  const auto count = static_cast<std::size_t>(nPts);
  std::unique_ptr<long int, decltype(&std::free)> ia(
      static_cast<long int *>(std::calloc(count, sizeof(long int))),
      &std::free);
  std::unique_ptr<long int, decltype(&std::free)> ib(
      static_cast<long int *>(std::calloc(count, sizeof(long int))),
      &std::free);
  std::unique_ptr<real, decltype(&std::free)> crit(
      static_cast<real *>(std::calloc(count, sizeof(real))), &std::free);
  CHECK_INVARIANT(ia && ib && crit, "failed to allocate memory");

  distclusterit(static_cast<real *>(PyArray_DATA(dataContig)), nPts, option,
                ia.get(), ib.get(), crit.get());

  python::handle<> res(PyTuple_New(3));
  const auto dim = static_cast<npy_intp>(nPts);
  PyTuple_SetItem(res.get(), 0, makeOwnedArray(ia.release(), dim, NPY_LONG));
  PyTuple_SetItem(res.get(), 1, makeOwnedArray(ib.release(), dim, NPY_LONG));
  PyTuple_SetItem(res.get(), 2,
                  makeOwnedArray(crit.release(), dim, NPY_DOUBLE));
  return python::incref(res.get());
};

BOOST_PYTHON_MODULE(Clustering) {
  rdkit_import_array();

  python::def("MurtaghCluster", Clustering_MurtaghCluster,
              (python::arg("data"), python::arg("nPts"), python::arg("sz"),
               python::arg("option")),
              "TODO: provide docstring");
  python::def("MurtaghDistCluster", Clustering_MurtaghDistCluster,
              (python::arg("data"), python::arg("nPts"), python::arg("option")),
              "TODO: provide docstring");
}
