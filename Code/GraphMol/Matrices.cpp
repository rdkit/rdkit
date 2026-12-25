//
//  Copyright (C) 2003-2008 Greg Landrum and Rational Discovery LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/ROMol.h>
#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/BondIterators.h>
#include <GraphMol/MolOps.h>
#include <memory>
#include <boost/shared_array.hpp>
#include <algorithm>
#include <cstring>
#include <limits>
#include <new>
#include <utility>

namespace RDKit {

const int LOCAL_INF = (int)1e8;

// local utility namespace
namespace {
/* ----------------------------------------------

This implements the Floyd-Warshall all-pairs-shortest-paths
algorithm as described on pg 564 of the White Book (Cormen, Leiserson, Rivest)

Arguments:
adjMat: the adjacency matrix.  This is overwritten with the shortest
paths, should be dim x dim
dim: the size of adjMat
pathMat: the path matrix, should be dim x dim

-----------------------------------------------*/
template <class T>
std::size_t checkedSquareSize(std::size_t dim) {
  if (dim > 0 &&
      (dim > std::numeric_limits<std::size_t>::max() / dim ||
       dim * dim > std::numeric_limits<std::size_t>::max() / sizeof(T))) {
    throw std::bad_array_new_length();
  }
  return dim * dim;
}

template <class T>
void FloydWarshall(int dim, T *adjMat, int *pathMat) {
  if (dim < 0) {
    throw std::bad_array_new_length();
  }
  const auto n = static_cast<std::size_t>(dim);
  const auto n2 = checkedSquareSize<T>(n);
  checkedSquareSize<int>(n);

  std::unique_ptr<T[]> currD(new T[n2]);
  std::unique_ptr<int[]> currP(new int[n2]);
  std::unique_ptr<T[]> lastD(new T[n2]);
  std::unique_ptr<int[]> lastP(new int[n2]);

  memcpy(static_cast<void *>(lastD.get()), static_cast<void *>(adjMat),
         n2 * sizeof(T));

  // initialize the paths
  for (std::size_t i = 0; i < n; i++) {
    const std::size_t itab = i * n;
    for (std::size_t j = 0; j < n; j++) {
      if (i == j || adjMat[itab + j] == LOCAL_INF) {
        pathMat[itab + j] = -1;
      } else {
        pathMat[itab + j] = static_cast<int>(i);
      }
    }
  }
  memcpy(static_cast<void *>(lastP.get()), static_cast<void *>(pathMat),
         n2 * sizeof(int));

  for (std::size_t k = 0; k < n; k++) {
    const std::size_t ktab = k * n;
    for (std::size_t i = 0; i < n; i++) {
      const std::size_t itab = i * n;
      for (std::size_t j = 0; j < n; j++) {
        T v1 = lastD[itab + j];
        T v2 = lastD[itab + k] + lastD[ktab + j];
        if (v1 <= v2) {
          currD[itab + j] = v1;
          currP[itab + j] = lastP[itab + j];
        } else {
          currD[itab + j] = v2;
          currP[itab + j] = lastP[ktab + j];
        }
      }
    }
    std::swap(currD, lastD);
    std::swap(currP, lastP);
  }
  memcpy(static_cast<void *>(adjMat), static_cast<void *>(lastD.get()),
         n2 * sizeof(T));
  memcpy(static_cast<void *>(pathMat), static_cast<void *>(lastP.get()),
         n2 * sizeof(int));
}

template <class T>
void FloydWarshall(int dim, T *adjMat, int *pathMat,
                   const std::vector<int> &activeAtoms) {
  if (dim < 0) {
    throw std::bad_array_new_length();
  }
  const auto n = static_cast<std::size_t>(dim);
  const auto n2 = checkedSquareSize<T>(n);
  checkedSquareSize<int>(n);

  std::unique_ptr<T[]> currD(new T[n2]);
  std::unique_ptr<int[]> currP(new int[n2]);
  std::unique_ptr<T[]> lastD(new T[n2]);
  std::unique_ptr<int[]> lastP(new int[n2]);

  memcpy(static_cast<void *>(lastD.get()), static_cast<void *>(adjMat),
         n2 * sizeof(T));

  // initialize the paths
  for (auto ai : activeAtoms) {
    const std::size_t itab = static_cast<std::size_t>(ai) * n;
    for (int activeAtom : activeAtoms) {
      const auto aj = static_cast<std::size_t>(activeAtom);
      if (ai == activeAtom || adjMat[itab + aj] == LOCAL_INF) {
        pathMat[itab + aj] = -1;
      } else {
        pathMat[itab + aj] = ai;
      }
    }
  }
  memcpy(static_cast<void *>(lastP.get()), static_cast<void *>(pathMat),
         n2 * sizeof(int));

  for (auto ak : activeAtoms) {
    const std::size_t ktab = static_cast<std::size_t>(ak) * n;
    for (auto ai : activeAtoms) {
      const std::size_t itab = static_cast<std::size_t>(ai) * n;
      for (int activeAtom : activeAtoms) {
        const auto aj = static_cast<std::size_t>(activeAtom);
        T v1 = lastD[itab + aj];
        T v2 = lastD[itab + static_cast<std::size_t>(ak)] + lastD[ktab + aj];
        if (v1 <= v2) {
          currD[itab + aj] = v1;
          currP[itab + aj] = lastP[itab + aj];
        } else {
          currD[itab + aj] = v2;
          currP[itab + aj] = lastP[ktab + aj];
        }
      }
    }
    std::swap(currD, lastD);
    std::swap(currP, lastP);
  }
  memcpy(static_cast<void *>(adjMat), static_cast<void *>(lastD.get()),
         n2 * sizeof(T));
  memcpy(static_cast<void *>(pathMat), static_cast<void *>(lastP.get()),
         n2 * sizeof(int));
}
}  // namespace

namespace MolOps {
double *getDistanceMat(const ROMol &mol, bool useBO, bool useAtomWts,
                       bool force, const char *propNamePrefix) {
  std::string propName;
  boost::shared_array<double> sptr;
  if (propNamePrefix) {
    propName = propNamePrefix;
  } else {
    propName = "";
  }
  propName += "DistanceMatrix";
  // make sure we don't use the nonBO cache for the BO matrix and vice versa:
  if (useBO) {
    propName += "BO";
  }
  if (useAtomWts) {
    propName += "AtomWts";
  }
  if (!force && mol.hasProp(propName)) {
    mol.getProp(propName, sptr);
    return sptr.get();
  }
  const unsigned int numAtoms = mol.getNumAtoms();
  if (numAtoms > static_cast<unsigned int>(std::numeric_limits<int>::max())) {
    throw std::bad_array_new_length();
  }
  const auto nAts = static_cast<std::size_t>(numAtoms);
  const auto n2 = checkedSquareSize<double>(nAts);
  checkedSquareSize<int>(nAts);
  std::unique_ptr<double[]> dMatHolder(new double[n2]);
  auto *dMat = dMatHolder.get();
  // initialize off diagonals to LOCAL_INF and diagonals to 0
  std::fill(dMat, dMat + n2, static_cast<double>(LOCAL_INF));
  for (std::size_t i = 0; i < nAts; i++) {
    dMat[i * nAts + i] = 0.0;
  }

  ROMol::EDGE_ITER firstB, lastB;
  boost::tie(firstB, lastB) = mol.getEdges();
  while (firstB != lastB) {
    const Bond *bond = mol[*firstB];
    const std::size_t i = bond->getBeginAtomIdx();
    const std::size_t j = bond->getEndAtomIdx();
    double contrib;
    if (useBO) {
      if (!bond->getIsAromatic()) {
        contrib = 1. / bond->getBondTypeAsDouble();
      } else {
        contrib = 2. / 3.;
      }
    } else {
      contrib = 1.0;
    }
    dMat[i * nAts + j] = contrib;
    dMat[j * nAts + i] = contrib;
    ++firstB;
  }

  std::unique_ptr<int[]> pathMatHolder(new int[n2]);
  auto *pathMat = pathMatHolder.get();
  memset(static_cast<void *>(pathMat), 0, n2 * sizeof(int));
  FloydWarshall(static_cast<int>(numAtoms), dMat, pathMat);

  if (useAtomWts) {
    for (std::size_t i = 0; i < nAts; i++) {
      int anum = mol.getAtomWithIdx(static_cast<unsigned int>(i))->getAtomicNum();
      dMat[i * nAts + i] = 6.0 / anum;
    }
  }
  sptr.reset(dMatHolder.release());
  mol.setProp(propName, sptr, true);
  boost::shared_array<int> iSptr(pathMatHolder.release());
  mol.setProp(propName + "_Paths", iSptr, true);

  return dMat;
};

double *getDistanceMat(const ROMol &mol, const std::vector<int> &activeAtoms,
                       const std::vector<const Bond *> &bonds, bool useBO,
                       bool useAtomWts) {
  if (activeAtoms.size() >
      static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    throw std::bad_array_new_length();
  }
  const auto nAts = activeAtoms.size();
  const auto n2 = checkedSquareSize<double>(nAts);
  checkedSquareSize<int>(nAts);

  std::unique_ptr<double[]> dMatHolder(new double[n2]);
  auto *dMat = dMatHolder.get();
  // initialize off diagonals to LOCAL_INF and diagonals to 0
  std::fill(dMat, dMat + n2, static_cast<double>(LOCAL_INF));
  for (std::size_t i = 0; i < nAts; i++) {
    dMat[i * nAts + i] = 0.0;
  }

  for (auto bond : bonds) {
    const auto i = static_cast<std::size_t>(
        std::find(activeAtoms.begin(), activeAtoms.end(),
                  static_cast<int>(bond->getBeginAtomIdx())) -
        activeAtoms.begin());
    const auto j = static_cast<std::size_t>(
        std::find(activeAtoms.begin(), activeAtoms.end(),
                  static_cast<int>(bond->getEndAtomIdx())) -
        activeAtoms.begin());
    double contrib;
    if (useBO) {
      if (!bond->getIsAromatic()) {
        contrib = 1. / bond->getBondTypeAsDouble();
      } else {
        contrib = 2. / 3.;
      }
    } else {
      contrib = 1.0;
    }
    dMat[i * nAts + j] = contrib;
    dMat[j * nAts + i] = contrib;
  }

  std::unique_ptr<int[]> pathMatHolder(new int[n2]);
  memset(static_cast<void *>(pathMatHolder.get()), 0, n2 * sizeof(int));
  FloydWarshall(static_cast<int>(nAts), dMat, pathMatHolder.get());
  pathMatHolder.reset();

  if (useAtomWts) {
    for (std::size_t i = 0; i < nAts; i++) {
      int anum = mol.getAtomWithIdx(activeAtoms[i])->getAtomicNum();
      dMat[i * nAts + i] = 6.0 / anum;
    }
  }
  return dMatHolder.release();
};

// NOTE: do *not* delete results
double *getAdjacencyMatrix(const ROMol &mol, bool useBO, int emptyVal,
                           bool force, const char *propNamePrefix,
                           const boost::dynamic_bitset<> *bondsToUse) {
  std::string propName;
  boost::shared_array<double> sptr;
  if (propNamePrefix) {
    propName = propNamePrefix;
  } else {
    propName = "";
  }
  propName += "AdjacencyMatrix";
  if (useBO) {
    propName += "BO";
  }
  if (emptyVal != 0) {
    propName += "_emptyVal" + std::to_string(emptyVal);
  }
  if (bondsToUse) {
    // boost::to_string writes exactly one '0' or '1' per bit, size()
    // characters in all, so the key is canonical: bitsets with the same
    // size and bits share a key, and any other two bitsets do not.
    std::string bondBits;
    boost::to_string(*bondsToUse, bondBits);
    propName += "_bonds" + bondBits;
  }
  if (!force && mol.hasProp(propName)) {
    mol.getProp(propName, sptr);
    return sptr.get();
  }

  const auto nAts = static_cast<std::size_t>(mol.getNumAtoms());
  const auto n2 = checkedSquareSize<double>(nAts);
  std::unique_ptr<double[]> resHolder(new double[n2]);
  auto *res = resHolder.get();
  std::fill(res, res + n2, static_cast<double>(emptyVal));

  for (const auto bond : mol.bonds()) {
    if (bondsToUse && !(*bondsToUse)[bond->getIdx()]) {
      continue;
    }
    if (!useBO) {
      const std::size_t beg = bond->getBeginAtomIdx();
      const std::size_t end = bond->getEndAtomIdx();
      res[beg * nAts + end] = 1;
      res[end * nAts + beg] = 1;
    } else {
      const unsigned int begIdx = bond->getBeginAtomIdx();
      const unsigned int endIdx = bond->getEndAtomIdx();
      Atom const *beg = mol.getAtomWithIdx(begIdx);
      Atom const *end = mol.getAtomWithIdx(endIdx);
      const auto bIdx = static_cast<std::size_t>(begIdx);
      const auto eIdx = static_cast<std::size_t>(endIdx);
      res[bIdx * nAts + eIdx] = bond->getValenceContrib(beg);
      res[eIdx * nAts + bIdx] = bond->getValenceContrib(end);
    }
  }
  sptr.reset(resHolder.release());
  mol.setProp(propName, sptr, true);

  return res;
};

INT_LIST getShortestPath(const ROMol &mol, int aid1, int aid2) {
  int nats = mol.getNumAtoms();
  RANGE_CHECK(0, aid1, nats - 1);
  RANGE_CHECK(0, aid2, nats - 1);
  CHECK_INVARIANT(aid1 != aid2, "");

  INT_VECT pred(nats, -1);  // set all atoms to unprocessed state
  pred[aid1] = -2;          // marks begin
  pred[aid2] = -3;          // marks end

  std::deque<int> bfsQ;

  bfsQ.push_back(aid1);
  bool done = false;
  ROMol::ADJ_ITER nbrIdx, endNbrs;
  while ((!done) && (bfsQ.size() > 0)) {
    int curAid = bfsQ.front();
    boost::tie(nbrIdx, endNbrs) =
        mol.getAtomNeighbors(mol.getAtomWithIdx(curAid));
    while (!done && nbrIdx != endNbrs) {
      switch (pred[*nbrIdx]) {
        case -1:
          pred[*nbrIdx] = curAid;
          bfsQ.push_back(rdcast<int>(*nbrIdx));
          break;
        case -3:  // end found
          pred[*nbrIdx] = curAid;
          done = true;
          break;
        default:  // already processed (or begin)
          break;
      }
      ++nbrIdx;
    }
    bfsQ.pop_front();
  }

  INT_LIST res;
  if (done) {
    done = false;
    int prev = aid2;
    res.push_back(aid2);
    while (!done) {
      prev = pred[prev];
      if (prev != aid1) {
        res.push_front(prev);
      } else {
        done = true;
      }
    }
    res.push_front(aid1);
  }
  return res;
}

double *get3DDistanceMat(const ROMol &mol, int confId, bool useAtomWts,
                         bool force, const char *propNamePrefix) {
  const Conformer &conf = mol.getConformer(confId);
  std::string propName;
  boost::shared_array<double> sptr;
  if (propNamePrefix) {
    propName = propNamePrefix;
  } else {
    propName = "_";
  }
  if (propName != "") {
    propName += "3DDistanceMatrix_Conf" + std::to_string(conf.getId());
    if (useAtomWts) {
      propName += "_AtomWeights";
    }
    if (!force && mol.hasProp(propName)) {
      mol.getProp(propName, sptr);
      return sptr.get();
    }
  }

  const auto nAts = static_cast<std::size_t>(mol.getNumAtoms());
  const auto n2 = checkedSquareSize<double>(nAts);
  std::unique_ptr<double[]> dMatHolder(new double[n2]);
  auto *dMat = dMatHolder.get();

  for (std::size_t i = 0; i < nAts; ++i) {
    const auto ui = static_cast<unsigned int>(i);
    if (useAtomWts) {
      dMat[i * nAts + i] = 6.0 / mol.getAtomWithIdx(ui)->getAtomicNum();
    } else {
      dMat[i * nAts + i] = 0.0;
    }
    for (std::size_t j = i + 1; j < nAts; ++j) {
      double dist =
          (conf.getAtomPos(ui) - conf.getAtomPos(static_cast<unsigned int>(j)))
              .length();
      dMat[i * nAts + j] = dist;
      dMat[j * nAts + i] = dist;
    }
  }

  if (propName != "") {
    sptr.reset(dMatHolder.release());
    mol.setProp(propName, sptr, true);
    return dMat;
  }
  return dMatHolder.release();
}
}  // end of namespace MolOps
}  // end of namespace RDKit
