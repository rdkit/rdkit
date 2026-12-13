//
//  Copyright (C) 2007-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/optional.h>
#include <nanobind/trampoline.h>
#include <nanobind/ndarray.h>

#include <RDBoost/Wrap_nb.h>
#include <RDBoost/boost_shared_ptr.h>
#include <RDBoost/python_capsule_nb.h>
#include <GraphMol/Atom.h>
#include <GraphMol/GraphMol.h>

#include <RDGeneral/RDLog.h>

#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/Descriptors/AtomFeat.h>
#include <GraphMol/Descriptors/OxidationNumbers.h>
#include <GraphMol/Descriptors/SAScore.h>
#include <GraphMol/Fingerprints/AtomPairs.h>
#include <GraphMol/Fingerprints/MorganFingerprints.h>
#include <GraphMol/Fingerprints/MACCS.h>
#include <GraphMol/Descriptors/DCLV.h>
#include <DataStructs/BitVects.h>

#include <GraphMol/Descriptors/USRDescriptor.h>

#ifdef RDK_HAS_EIGEN3
#include <GraphMol/Descriptors/BCUT.h>
#endif

#ifdef RDK_BUILD_DESCRIPTORS3D
#include <GraphMol/Descriptors/MolDescriptors3D.h>
#endif

#ifdef RDK_BUILD_OSMORDRED_SUPPORT
#include <GraphMol/Descriptors/Osmordred.h>
#endif

#include <RDGeneral/Exceptions.h>

#include <boost/dynamic_bitset.hpp>
#include <algorithm>
#include <memory>
#include <optional>
#include <ranges>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;

struct AtomPairsParameters {};

namespace {

static std::string nanobindInternalsKeyName;

nb::dict getBuiltinsDict() {
  // PyEval_GetBuiltins only gets the builtins for the current thread,
// which may not be the main thread.
#if defined(PYPY_VERSION)
  PyObject *dict = PyEval_GetBuiltins();
#else
  PyObject *dict = PyInterpreterState_GetDict(PyInterpreterState_Get());
#endif
  return nb::borrow<nb::dict>(dict);
}

void getNanobindInternalsKeyName() {
  if (!nanobindInternalsKeyName.empty()) {
    return;
  }
  auto builtins = getBuiltinsDict();
  if (!builtins.is_valid()) {
    return;
  }

  std::string keyStr;
  for (const auto &key : builtins.keys()) {
    if (nb::try_cast<std::string>(key, keyStr) &&
        keyStr.starts_with("__nb_internals_")) {
      nanobindInternalsKeyName = std::move(keyStr);
      return;
    }
  }
}

bool isNanobindFinalized() {
  // If something goes wrong, and we can't tell,
  // then assume nanobind is still there
  if (nanobindInternalsKeyName.empty()) {
    return false;
  }
  auto builtins = getBuiltinsDict();
  if (!builtins.is_valid()) {
    return false;
  }

  // We've seen the internals key before, so if we can't
  // see it anymore, then nanobind has been finalized.
  return !builtins.contains(nanobindInternalsKeyName);
}

std::vector<unsigned int> atomPairTypes(
    RDKit::AtomPairs::atomNumberTypes,
    RDKit::AtomPairs::atomNumberTypes +
        sizeof(RDKit::AtomPairs::atomNumberTypes) / sizeof(unsigned int));

std::pair<std::vector<double>, double> computeASAContribs(
    const RDKit::ROMol &mol, bool includeHs = true, bool force = false) {
  std::vector<double> contribs(mol.getNumAtoms());
  double hContrib = 0.0;
  RDKit::Descriptors::getLabuteAtomContribs(mol, contribs, hContrib, includeHs,
                                            force);
  return std::make_pair(contribs, hContrib);
}

std::vector<double> computeTPSAContribs(const RDKit::ROMol &mol, bool force,
                                        bool includeSandP) {
  std::vector<double> contribs(mol.getNumAtoms());
  RDKit::Descriptors::getTPSAAtomContribs(mol, contribs, force, includeSandP);
  return contribs;
}

std::vector<std::pair<double, double>> computeCrippenContribs(
    const RDKit::ROMol &mol, bool force = false,
    nb::object atomTypes = nb::none(), nb::object atomTypeLabels = nb::none()) {
  std::optional<std::vector<unsigned int>> tAtomTypes;
  std::optional<std::vector<std::string>> tAtomTypeLabels;

  if (!atomTypes.is_none()) {
    auto atList = nb::cast<nb::list>(atomTypes);
    auto n = nb::len(atList);
    if (n != 0) {
      if (n != mol.getNumAtoms()) {
        throw ValueErrorException(
            "if atomTypes vector is provided, it must be as long as the number "
            "of atoms");
      }
      tAtomTypes.emplace(mol.getNumAtoms(), 0u);
    }
  }
  if (!atomTypeLabels.is_none()) {
    auto atLabelList = nb::cast<nb::list>(atomTypeLabels);
    auto n = nb::len(atLabelList);
    if (n != 0) {
      if (n != mol.getNumAtoms()) {
        throw ValueErrorException(
            "if atomTypeLabels vector is provided, it must be as long as the "
            "number of atoms");
      }
      tAtomTypeLabels.emplace(mol.getNumAtoms(), "");
    }
  }

  std::vector<double> logpContribs(mol.getNumAtoms());
  std::vector<double> mrContribs(mol.getNumAtoms());

  RDKit::Descriptors::getCrippenAtomContribs(
      mol, logpContribs, mrContribs, force,
      tAtomTypes ? &(*tAtomTypes) : nullptr,
      tAtomTypeLabels ? &(*tAtomTypeLabels) : nullptr);

  if (tAtomTypes) {
    auto atList = nb::cast<nb::list>(atomTypes);
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
      atList[i] = nb::int_((*tAtomTypes)[i]);
    }
  }
  if (tAtomTypeLabels) {
    auto atLabelList = nb::cast<nb::list>(atomTypeLabels);
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
      atLabelList[i] = nb::str((*tAtomTypeLabels)[i].c_str());
    }
  }

  std::vector<std::pair<double, double>> pycontribs;
  pycontribs.reserve(mol.getNumAtoms());
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    pycontribs.emplace_back(logpContribs[i], mrContribs[i]);
  }
  return pycontribs;
}

std::pair<double, double> calcCrippenDescriptors(const RDKit::ROMol &mol,
                                                 bool includeHs = true,
                                                 bool force = false) {
  double logp, mr;
  RDKit::Descriptors::calcCrippenDescriptors(mol, logp, mr, includeHs, force);
  return std::make_pair(logp, mr);
}

#ifdef RDK_BUILD_DESCRIPTORS3D

std::vector<std::vector<double>> calcCoulombMat(const RDKit::ROMol &mol,
                                                int confId) {
  std::vector<std::vector<double>> results;
  RDKit::Descriptors::CoulombMat(mol, results, confId);
  return results;
}

std::vector<double> calcEEMcharges(RDKit::ROMol &mol, int confId) {
  std::vector<double> res;
  RDKit::Descriptors::EEM(mol, res, confId);
  return res;
}

std::vector<double> calcWHIMs(const RDKit::ROMol &mol, int confId,
                              double thresh,
                              const std::string CustomAtomProperty) {
  std::vector<double> res;
  RDKit::Descriptors::WHIM(mol, res, confId, thresh, CustomAtomProperty);
  return res;
}

std::vector<double> calcGETAWAYs(const RDKit::ROMol &mol, int confId,
                                 double precision,
                                 const std::string CustomAtomProperty) {
  std::vector<double> res;
  RDKit::Descriptors::GETAWAY(mol, res, confId, precision, CustomAtomProperty);
  return res;
}

std::vector<double> calcRDFs(const RDKit::ROMol &mol, int confId,
                             const std::string CustomAtomProperty) {
  std::vector<double> res;
  RDKit::Descriptors::RDF(mol, res, confId, CustomAtomProperty);
  return res;
}

std::vector<double> calcMORSEs(const RDKit::ROMol &mol, int confId,
                               const std::string CustomAtomProperty) {
  std::vector<double> res;
  RDKit::Descriptors::MORSE(mol, res, confId, CustomAtomProperty);
  return res;
}

std::vector<double> calcAUTOCORR3Ds(const RDKit::ROMol &mol, int confId,
                                    const std::string CustomAtomProperty) {
  std::vector<double> res;
  RDKit::Descriptors::AUTOCORR3D(mol, res, confId, CustomAtomProperty);
  return res;
}

std::vector<double> calcAUTOCORR2Ds(const RDKit::ROMol &mol,
                                    const std::string CustomAtomProperty) {
  std::vector<double> res;
  RDKit::Descriptors::AUTOCORR2D(mol, res, CustomAtomProperty);
  return res;
}

#endif

RDKit::SparseIntVect<std::int32_t> *GetAtomPairFingerprint(
    const RDKit::ROMol &mol, unsigned int minLength, unsigned int maxLength,
    nb::object fromAtoms, nb::object ignoreAtoms, nb::object atomInvariants,
    bool includeChirality, bool use2D, int confId) {
  std::unique_ptr<std::vector<std::uint32_t>> fvect =
      pythonObjectToVect(fromAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> ivect =
      pythonObjectToVect(ignoreAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> invvect = pythonObjectToVect(
      atomInvariants,
      static_cast<unsigned int>(1 << RDKit::AtomPairs::codeSize));
  RDKit::SparseIntVect<std::int32_t> *res;
  res = RDKit::AtomPairs::getAtomPairFingerprint(
      mol, minLength, maxLength, fvect.get(), ivect.get(), invvect.get(),
      includeChirality, use2D, confId);
  return res;
}

RDKit::SparseIntVect<std::int32_t> *GetHashedAtomPairFingerprint(
    const RDKit::ROMol &mol, unsigned int nBits, unsigned int minLength,
    unsigned int maxLength, nb::object fromAtoms, nb::object ignoreAtoms,
    nb::object atomInvariants, bool includeChirality, bool use2D, int confId) {
  std::unique_ptr<std::vector<std::uint32_t>> fvect =
      fromAtoms.is_none() ? nullptr
                          : pythonObjectToVect(fromAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> ivect =
      ignoreAtoms.is_none()
          ? nullptr
          : pythonObjectToVect(ignoreAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> invvect =
      atomInvariants.is_none()
          ? nullptr
          : pythonObjectToVect(
                atomInvariants,
                static_cast<unsigned int>(1 << RDKit::AtomPairs::codeSize));
  RDKit::SparseIntVect<std::int32_t> *res;
  res = RDKit::AtomPairs::getHashedAtomPairFingerprint(
      mol, nBits, minLength, maxLength, fvect.get(), ivect.get(), invvect.get(),
      includeChirality, use2D, confId);
  return res;
}

RDKit::SparseIntVect<boost::int64_t> *GetTopologicalTorsionFingerprint(
    const RDKit::ROMol &mol, unsigned int targetSize, nb::object fromAtoms,
    nb::object ignoreAtoms, nb::object atomInvariants, bool includeChirality) {
  std::unique_ptr<std::vector<std::uint32_t>> fvect =
      fromAtoms.is_none() ? nullptr
                          : pythonObjectToVect(fromAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> ivect =
      ignoreAtoms.is_none()
          ? nullptr
          : pythonObjectToVect(ignoreAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> invvect =
      atomInvariants.is_none()
          ? nullptr
          : pythonObjectToVect(
                atomInvariants,
                static_cast<unsigned int>(1 << RDKit::AtomPairs::codeSize));
  if (targetSize * RDKit::AtomPairs::codeSize > 64) {
    std::ostringstream errout;
    errout << "Maximum supported topological torsion path length is "
           << 64 / RDKit::AtomPairs::codeSize << std::endl;
    throw ValueErrorException(errout.str());
  }

  RDKit::SparseIntVect<boost::int64_t> *res;
  res = RDKit::AtomPairs::getTopologicalTorsionFingerprint(
      mol, targetSize, fvect.get(), ivect.get(), invvect.get(),
      includeChirality);
  return res;
}

RDKit::SparseIntVect<boost::int64_t> *GetHashedTopologicalTorsionFingerprint(
    const RDKit::ROMol &mol, unsigned int nBits, unsigned int targetSize,
    nb::object fromAtoms, nb::object ignoreAtoms, nb::object atomInvariants,
    bool includeChirality) {
  std::unique_ptr<std::vector<std::uint32_t>> fvect =
      fromAtoms.is_none() ? nullptr
                          : pythonObjectToVect(fromAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> ivect =
      ignoreAtoms.is_none()
          ? nullptr
          : pythonObjectToVect(ignoreAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> invvect =
      atomInvariants.is_none()
          ? nullptr
          : pythonObjectToVect(
                atomInvariants,
                static_cast<unsigned int>(1 << RDKit::AtomPairs::codeSize));
  RDKit::SparseIntVect<boost::int64_t> *res;
  res = RDKit::AtomPairs::getHashedTopologicalTorsionFingerprint(
      mol, nBits, targetSize, fvect.get(), ivect.get(), invvect.get(),
      includeChirality);
  return res;
}

ExplicitBitVect *GetHashedTopologicalTorsionFingerprintAsBitVect(
    const RDKit::ROMol &mol, unsigned int nBits, unsigned int targetSize,
    nb::object fromAtoms, nb::object ignoreAtoms, nb::object atomInvariants,
    unsigned int nBitsPerEntry, bool includeChirality) {
  std::unique_ptr<std::vector<std::uint32_t>> fvect =
      fromAtoms.is_none() ? nullptr
                          : pythonObjectToVect(fromAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> ivect =
      ignoreAtoms.is_none()
          ? nullptr
          : pythonObjectToVect(ignoreAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> invvect =
      atomInvariants.is_none()
          ? nullptr
          : pythonObjectToVect(
                atomInvariants,
                static_cast<unsigned int>(1 << RDKit::AtomPairs::codeSize));
  ExplicitBitVect *res;
  res = RDKit::AtomPairs::getHashedTopologicalTorsionFingerprintAsBitVect(
      mol, nBits, targetSize, fvect.get(), ivect.get(), invvect.get(),
      nBitsPerEntry, includeChirality);
  return res;
}

ExplicitBitVect *GetHashedAtomPairFingerprintAsBitVect(
    const RDKit::ROMol &mol, unsigned int nBits, unsigned int minLength,
    unsigned int maxLength, nb::object fromAtoms, nb::object ignoreAtoms,
    nb::object atomInvariants, unsigned int nBitsPerEntry,
    bool includeChirality, bool use2D, int confId) {
  std::unique_ptr<std::vector<std::uint32_t>> fvect =
      fromAtoms.is_none() ? nullptr
                          : pythonObjectToVect(fromAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> ivect =
      ignoreAtoms.is_none()
          ? nullptr
          : pythonObjectToVect(ignoreAtoms, mol.getNumAtoms());
  std::unique_ptr<std::vector<std::uint32_t>> invvect =
      atomInvariants.is_none()
          ? nullptr
          : pythonObjectToVect(
                atomInvariants,
                static_cast<unsigned int>(1 << RDKit::AtomPairs::codeSize));
  ExplicitBitVect *res;
  res = RDKit::AtomPairs::getHashedAtomPairFingerprintAsBitVect(
      mol, nBits, minLength, maxLength, fvect.get(), ivect.get(), invvect.get(),
      nBitsPerEntry, includeChirality, use2D, confId);
  return res;
}

double kappaHelper(double (*fn)(const RDKit::ROMol &, std::vector<double> *),
                   const RDKit::ROMol &mol, nb::object atomContribs) {
  std::optional<std::vector<double>> lContribs;
  if (!atomContribs.is_none()) {
    auto acl = nb::cast<nb::list>(atomContribs);
    if (nb::len(acl) != mol.getNumAtoms()) {
      throw ValueErrorException(
          "length of atomContribs list != number of atoms");
    }
    lContribs.emplace(mol.getNumAtoms());
  }
  double res = fn(mol, lContribs ? &(*lContribs) : nullptr);
  if (lContribs) {
    auto acl = nb::cast<nb::list>(atomContribs);
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
      acl[i] = nb::float_((*lContribs)[i]);
    }
  }
  return res;
}

double hkAlphaHelper(const RDKit::ROMol &mol, nb::object atomContribs) {
  return kappaHelper(RDKit::Descriptors::calcHallKierAlpha, mol, atomContribs);
}

[[deprecated(
    "please use MorganGenerator")]] RDKit::SparseIntVect<std::uint32_t> *
MorganFingerprintHelper(const RDKit::ROMol &mol, unsigned int radius, int nBits,
                        nb::object invariants, nb::object fromAtoms,
                        bool useChirality, bool useBondTypes, bool useFeatures,
                        bool useCounts, nb::object bitInfo,
                        bool includeRedundantEnvironments) {
  RDLog::deprecationWarning("please use MorganGenerator");
  std::vector<boost::uint32_t> *invars = nullptr;
  bool haveInvars = false;
  if (!invariants.is_none()) {
    unsigned int nInvar = nb::len(invariants);
    if (nInvar) {
      haveInvars = true;
      if (nInvar != mol.getNumAtoms()) {
        throw ValueErrorException(
            "length of invariant vector != number of atoms");
      }
      invars = new std::vector<std::uint32_t>(mol.getNumAtoms());
      for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        (*invars)[i] = nb::cast<std::uint32_t>(invariants[i]);
      }
    }
  }
  if (!haveInvars && useFeatures) {
    invars = new std::vector<std::uint32_t>(mol.getNumAtoms());
    RDKit::MorganFingerprints::getFeatureInvariants(mol, *invars);
  }
  std::vector<std::uint32_t> *froms = nullptr;
  if (!fromAtoms.is_none()) {
    unsigned int nFrom = nb::len(fromAtoms);
    if (nFrom) {
      froms = new std::vector<std::uint32_t>();
      for (unsigned int i = 0; i < nFrom; ++i) {
        froms->push_back(nb::cast<std::uint32_t>(fromAtoms[i]));
      }
    }
  }
  RDKit::MorganFingerprints::BitInfoMap *bitInfoMap = nullptr;
  if (!bitInfo.is_none()) {
    bitInfoMap = new RDKit::MorganFingerprints::BitInfoMap();
  }
  RDKit::SparseIntVect<std::uint32_t> *res;
  if (nBits < 0) {
    res = RDKit::MorganFingerprints::getFingerprint(
        mol, static_cast<unsigned int>(radius), invars, froms, useChirality,
        useBondTypes, useCounts, false, bitInfoMap,
        includeRedundantEnvironments);
  } else {
    res = RDKit::MorganFingerprints::getHashedFingerprint(
        mol, static_cast<unsigned int>(radius),
        static_cast<unsigned int>(nBits), invars, froms, useChirality,
        useBondTypes, false, bitInfoMap, includeRedundantEnvironments);
  }
  if (bitInfoMap) {
    bitInfo.attr("clear")();
    nb::dict biDict = nb::cast<nb::dict>(bitInfo);
    for (RDKit::MorganFingerprints::BitInfoMap::const_iterator iter =
             bitInfoMap->begin();
         iter != bitInfoMap->end(); ++iter) {
      const std::vector<std::pair<std::uint32_t, std::uint32_t>> &v =
          iter->second;
      nb::list localL;
      for (const auto &vIt : v) {
        localL.append(nb::make_tuple(vIt.first, vIt.second));
      }
      biDict[nb::int_(iter->first)] = nb::tuple(localL);
    }
    delete bitInfoMap;
  }
  delete invars;
  delete froms;
  return res;
}

#ifdef RDK_HAS_EIGEN3
std::vector<double> BCUT(const RDKit::ROMol &mol,
			 const RDKit::Descriptors::BCUTOptions &opts) {
  return RDKit::Descriptors::BCUT2D(mol, opts);
}

std::pair<double, double> BCUT_atomprops(const RDKit::ROMol &mol,
				    const std::string &atomprops,
				    const RDKit::Descriptors::BCUTOptions &opts) {
    return RDKit::Descriptors::BCUT2D(mol, atomprops, opts);
}

std::pair<double, double> BCUT2D_list(const RDKit::ROMol &m,
                                      nb::list atomprops,
				      const RDKit::Descriptors::BCUTOptions &opts) {
  std::vector<double> dvec;
  for (size_t i = 0; i < nb::len(atomprops); ++i) {
    dvec.push_back(nb::cast<double>(atomprops[i]));
  }
  return RDKit::Descriptors::BCUT2D(m, dvec, opts);
}

std::pair<double, double> BCUT2D_tuple(const RDKit::ROMol &m,
                                       nb::tuple atomprops,
				       const RDKit::Descriptors::BCUTOptions &opts) {
  std::vector<double> dvec;
  for (size_t i = 0; i < nb::len(atomprops); ++i) {
    dvec.push_back(nb::cast<double>(atomprops[i]));
  }
  return RDKit::Descriptors::BCUT2D(m, dvec, opts);
}
#endif

RDKit::SparseIntVect<std::uint32_t> *GetMorganFingerprint(
    const RDKit::ROMol &mol, unsigned int radius, nb::object invariants,
    nb::object fromAtoms, bool useChirality, bool useBondTypes,
    bool useFeatures, bool useCounts, nb::object bitInfo,
    bool includeRedundantEnvironments) {
  return MorganFingerprintHelper(
      mol, radius, -1, invariants, fromAtoms, useChirality, useBondTypes,
      useFeatures, useCounts, bitInfo, includeRedundantEnvironments);
}

RDKit::SparseIntVect<std::uint32_t> *GetHashedMorganFingerprint(
    const RDKit::ROMol &mol, unsigned int radius, unsigned int nBits,
    nb::object invariants, nb::object fromAtoms, bool useChirality,
    bool useBondTypes, bool useFeatures, nb::object bitInfo,
    bool includeRedundantEnvironments) {
  return MorganFingerprintHelper(mol, radius, nBits, invariants, fromAtoms,
                                 useChirality, useBondTypes, useFeatures, true,
                                 bitInfo, includeRedundantEnvironments);
}

[[deprecated("please use MorganGenerator")]] ExplicitBitVect *
GetMorganFingerprintBV(const RDKit::ROMol &mol, unsigned int radius,
                       unsigned int nBits, nb::object invariants,
                       nb::object fromAtoms, bool useChirality,
                       bool useBondTypes, bool useFeatures, nb::object bitInfo,
                       bool includeRedundantEnvironments) {
  RDLog::deprecationWarning("please use MorganGenerator");
  std::vector<boost::uint32_t> *invars = nullptr;
  bool haveInvars = false;
  if (!invariants.is_none()) {
    unsigned int nInvar = nb::len(invariants);
    if (nInvar) {
      haveInvars = true;
      if (nInvar != mol.getNumAtoms()) {
        throw ValueErrorException(
            "length of invariant vector != number of atoms");
      }
      invars = new std::vector<std::uint32_t>(mol.getNumAtoms());
      for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        (*invars)[i] = nb::cast<std::uint32_t>(invariants[i]);
      }
    }
  }
  if (!haveInvars && useFeatures) {
    invars = new std::vector<std::uint32_t>(mol.getNumAtoms());
    RDKit::MorganFingerprints::getFeatureInvariants(mol, *invars);
  }

  std::unique_ptr<std::vector<std::uint32_t>> froms =
      fromAtoms.is_none() ? nullptr
                          : pythonObjectToVect(fromAtoms, mol.getNumAtoms());
  RDKit::MorganFingerprints::BitInfoMap *bitInfoMap = nullptr;
  if (!bitInfo.is_none()) {
    bitInfoMap = new RDKit::MorganFingerprints::BitInfoMap();
  }
  ExplicitBitVect *res;
  res = RDKit::MorganFingerprints::getFingerprintAsBitVect(
      mol, radius, nBits, invars, froms.get(), useChirality, useBondTypes,
      false, bitInfoMap, includeRedundantEnvironments);
  if (bitInfoMap) {
    nb::dict biDict = nb::cast<nb::dict>(bitInfo);
    biDict.clear();
    for (RDKit::MorganFingerprints::BitInfoMap::const_iterator iter =
             bitInfoMap->begin();
         iter != bitInfoMap->end(); ++iter) {
      const std::vector<std::pair<std::uint32_t, std::uint32_t>> &v =
          iter->second;
      nb::list localL;
      for (const auto &vIt : v) {
        localL.append(nb::make_tuple(vIt.first, vIt.second));
      }
      biDict[nb::int_(iter->first)] = nb::tuple(localL);
    }
    delete bitInfoMap;
  }
  delete invars;
  return res;
}

std::vector<double> GetAtomFeatures(const RDKit::ROMol &mol, int atomid,
                                    bool addchiral) {
  std::vector<double> res;
  RDKit::Descriptors::AtomFeatVect(mol, res, atomid, addchiral);
  return res;
}

std::vector<unsigned int> GetConnectivityInvariants(
    const RDKit::ROMol &mol, bool includeRingMembership) {
  std::vector<std::uint32_t> invars(mol.getNumAtoms());
  RDKit::MorganFingerprints::getConnectivityInvariants(mol, invars,
                                                       includeRingMembership);
  return invars;
}

std::vector<unsigned int> GetFeatureInvariants(const RDKit::ROMol &mol) {
  std::vector<std::uint32_t> invars(mol.getNumAtoms());
  RDKit::MorganFingerprints::getFeatureInvariants(mol, invars);
  return invars;
}

std::vector<double> GetUSR(const RDKit::ROMol &mol, int confId) {
  if (mol.getNumConformers() == 0) {
    throw ValueErrorException("no conformers");
  }
  if (mol.getNumAtoms() < 3) {
    throw ValueErrorException("too few atoms (minimum three)");
  }
  std::vector<double> descriptor(12);
  RDKit::Descriptors::USR(mol, descriptor, confId);
  return descriptor;
}

nb::list GetUSRDistributions(nb::object coords, nb::object points) {
  unsigned int numCoords = nb::len(coords);
  if (numCoords == 0) {
    throw ValueErrorException("no coordinates");
  }
  RDGeom::Point3DConstPtrVect c(numCoords);
  for (unsigned int i = 0; i < numCoords; ++i) {
    auto *pt = new RDGeom::Point3D;
    *pt = nb::cast<RDGeom::Point3D>(coords[i]);
    c[i] = pt;
  }
  std::vector<RDGeom::Point3D> pts(4);
  std::vector<std::vector<double>> distances(4);
  RDKit::Descriptors::calcUSRDistributions(c, distances, pts);
  if (!points.is_none()) {
    nb::list tmpPts = nb::cast<nb::list>(points);
    for (const auto &p : pts) {
      tmpPts.append(p);
    }
  }
  nb::list pyDist;
  for (const auto &dist : distances) {
    nb::list pytmp;
    for (const auto d : dist) {
      pytmp.append(d);
    }
    pyDist.append(pytmp);
  }
  for (const auto *pt : c) {
    delete pt;
  }
  return pyDist;
}

nb::list GetUSRDistributionsFromPoints(nb::object coords, nb::object points) {
  unsigned int numCoords = nb::len(coords);
  unsigned int numPts = nb::len(points);
  if (numCoords == 0) {
    throw ValueErrorException("no coordinates");
  }
  RDGeom::Point3DConstPtrVect c(numCoords);
  for (unsigned int i = 0; i < numCoords; ++i) {
    c[i] = nb::cast<RDGeom::Point3D *>(coords[i]);
  }
  std::vector<RDGeom::Point3D> p(numPts);
  if (numPts == 0) {
    throw ValueErrorException("no points");
  }
  for (unsigned int i = 0; i < numPts; ++i) {
    p[i] = nb::cast<RDGeom::Point3D>(points[i]);
  }
  std::vector<std::vector<double>> distances(numPts);
  RDKit::Descriptors::calcUSRDistributionsFromPoints(c, p, distances);
  nb::list pyDist;
  for (const auto &dist : distances) {
    nb::list pytmp;
    for (const auto d : dist) {
      pytmp.append(d);
    }
    pyDist.append(pytmp);
  }
  return pyDist;
}

std::vector<double> GetUSRFromDistributions(nb::object distances) {
  unsigned int numDist = nb::len(distances);
  if (numDist == 0) {
    throw ValueErrorException("no distances");
  }
  std::vector<std::vector<double>> dist(numDist);
  for (unsigned int i = 0; i < numDist; ++i) {
    nb::object inner = distances[i];
    unsigned int numPts = nb::len(inner);
    if (numPts == 0) {
      throw ValueErrorException("distances missing");
    }
    std::vector<double> tmpDist(numPts);
    for (unsigned int j = 0; j < numPts; ++j) {
      tmpDist[j] = nb::cast<double>(inner[j]);
    }
    dist[i] = tmpDist;
  }
  std::vector<double> descriptor(12);
  RDKit::Descriptors::calcUSRFromDistributions(dist, descriptor);
  return descriptor;
}

double GetUSRScore(nb::object descriptor1, nb::object descriptor2,
                   nb::object weights) {
  unsigned int numElements = nb::len(descriptor1);
  if (numElements != nb::len(descriptor2)) {
    throw ValueErrorException("descriptors must have the same length");
  }
  unsigned int numWeights = numElements / 12;
  unsigned int numPyWeights = nb::len(weights);
  std::vector<double> w(numWeights, 1.0);
  if ((numPyWeights > 0) && (numPyWeights != numWeights)) {
    throw ValueErrorException("number of weights is not correct");
  } else if (numPyWeights == numWeights) {
    for (unsigned int i = 0; i < numWeights; ++i) {
      w[i] = nb::cast<double>(weights[i]);
    }
  }
  std::vector<double> d1(numElements);
  std::vector<double> d2(numElements);
  for (unsigned int i = 0; i < numElements; ++i) {
    d1[i] = nb::cast<double>(descriptor1[i]);
    d2[i] = nb::cast<double>(descriptor2[i]);
  }
  return RDKit::Descriptors::calcUSRScore(d1, d2, w);
}

std::vector<double> GetUSRCAT(const RDKit::ROMol &mol,
                              nb::object atomSelections, int confId) {
  if (mol.getNumConformers() == 0) {
    throw ValueErrorException("no conformers");
  }
  if (mol.getNumAtoms() < 3) {
    throw ValueErrorException("too few atoms (minimum three)");
  }

  std::vector<std::vector<unsigned int>> atomIds;
  unsigned int sizeDescriptor = 60;
  if (!atomSelections.is_none()) {
    unsigned int numSel = nb::len(atomSelections);
    if (numSel == 0) {
      throw ValueErrorException("empty atom selections");
    }
    atomIds.resize(numSel);
    for (unsigned int i = 0; i < numSel; ++i) {
      nb::object inner = atomSelections[i];
      unsigned int numPts = nb::len(inner);
      std::vector<unsigned int> tmpIds(numPts);
      for (unsigned int j = 0; j < numPts; ++j) {
        tmpIds[j] = nb::cast<unsigned int>(inner[j]) - 1;
      }
      atomIds[i] = tmpIds;
    }
    sizeDescriptor = 12 * (numSel + 1);
  }
  std::vector<double> descriptor(sizeDescriptor);
  RDKit::Descriptors::USRCAT(mol, descriptor, atomIds, confId);
  return descriptor;
}

std::vector<double> CalcSlogPVSA(const RDKit::ROMol &mol, nb::object bins,
                                 bool force) {
  std::vector<double> *lbins = nullptr;
  if (!bins.is_none()) {
    unsigned int nBins = nb::len(bins);
    if (nBins) {
      lbins = new std::vector<double>(nBins, 0.0);
      for (unsigned int i = 0; i < nBins; ++i) {
        (*lbins)[i] = nb::cast<double>(bins[i]);
      }
    }
  }
  std::vector<double> res;
  res = RDKit::Descriptors::calcSlogP_VSA(mol, lbins, force);
  delete lbins;
  return res;
}

std::vector<double> CalcSMRVSA(const RDKit::ROMol &mol, nb::object bins,
                               bool force) {
  std::vector<double> *lbins = nullptr;
  if (!bins.is_none()) {
    unsigned int nBins = nb::len(bins);
    if (nBins) {
      lbins = new std::vector<double>(nBins, 0.0);
      for (unsigned int i = 0; i < nBins; ++i) {
        (*lbins)[i] = nb::cast<double>(bins[i]);
      }
    }
  }
  std::vector<double> res;
  res = RDKit::Descriptors::calcSMR_VSA(mol, lbins, force);
  delete lbins;
  return res;
}

std::vector<double> CalcPEOEVSA(const RDKit::ROMol &mol, nb::object bins,
                                bool force) {
  std::vector<double> *lbins = nullptr;
  if (!bins.is_none()) {
    unsigned int nBins = nb::len(bins);
    if (nBins) {
      lbins = new std::vector<double>(nBins, 0.0);
      for (unsigned int i = 0; i < nBins; ++i) {
        (*lbins)[i] = nb::cast<double>(bins[i]);
      }
    }
  }
  std::vector<double> res;
  res = RDKit::Descriptors::calcPEOE_VSA(mol, lbins, force);
  delete lbins;
  return res;
}

std::vector<double> CalcCustomPropVSA(const RDKit::ROMol &mol,
                                      const std::string customPropName,
                                      nb::list bins, bool force) {
  unsigned int nBins = nb::len(bins);
  std::vector<double> lbins(nBins, 0.0);
  for (unsigned int i = 0; i < nBins; ++i) {
    lbins[i] = nb::cast<double>(bins[i]);
  }
  return RDKit::Descriptors::calcCustomProp_VSA(mol, customPropName, lbins,
                                                force);
}

std::vector<unsigned int> CalcMQNs(const RDKit::ROMol &mol, bool force) {
  return RDKit::Descriptors::calcMQNs(mol, force);
}

unsigned int numSpiroAtoms(const RDKit::ROMol &mol, nb::object pyatoms) {
  std::vector<unsigned int> ats;
  unsigned int res = RDKit::Descriptors::calcNumSpiroAtoms(
      mol, !pyatoms.is_none() ? &ats : nullptr);
  if (!pyatoms.is_none()) {
    nb::list pyres = nb::cast<nb::list>(pyatoms);
    for (const auto d : ats) {
      pyres.append(d);
    }
  }
  return res;
}

unsigned int numBridgeheadAtoms(const RDKit::ROMol &mol, nb::object pyatoms) {
  std::vector<unsigned int> ats;
  unsigned int res = RDKit::Descriptors::calcNumBridgeheadAtoms(
      mol, !pyatoms.is_none() ? &ats : nullptr);
  if (!pyatoms.is_none()) {
    nb::list pyres = nb::cast<nb::list>(pyatoms);
    for (const auto d : ats) {
      pyres.append(d);
    }
  }
  return res;
}

// Python-callable property functor that delegates __call__ to a Python callback
struct PythonPropertyFunctor : public RDKit::Descriptors::PropertyFunctor {
  NB_TRAMPOLINE(RDKit::Descriptors::PropertyFunctor, 1);

  double operator()(const RDKit::ROMol &mol) const override {
    NB_OVERRIDE_NAME("__call__", operator(), mol);
  }

  // exceptions from Python callbacks must reach the caller
  RDKit::Descriptors::PropertyFailureMode failureMode() const override {
    return RDKit::Descriptors::PropertyFailureMode::THROW;
  }
};

// The Python callbacks need the GIL and their exceptions must be restored on
// the calling thread, so batches containing them are not run on workers
bool hasPythonProperties(const RDKit::Descriptors::Properties &props) {
  const auto &functors = props.getProperties();
  return std::any_of(functors.begin(), functors.end(), [](const auto &f) {
    return dynamic_cast<const PythonPropertyFunctor *>(f.get()) != nullptr;
  });
}

const char *computePropertiesForMolsDoc =
    R"DOC(Compute the properties for a sequence of molecules.

  ARGUMENTS:
    - mols: an iterable of molecules. None entries are allowed and produce
      a row of NaNs.
    - numThreads: the number of threads to use, only has an effect if the
      RDKit was built with multi-thread support. If this is zero, the max
      supported by the system will be used. If it is negative, that number
      is subtracted from the max supported by the system.
      Python-defined properties are always computed on the calling thread.

  RETURNS:
    a numpy array of floats with shape (len(mols), len(GetPropertyNames())).
    Row i contains the values ComputeProperties(mols[i]) returns. Values that
    cannot be computed are NaN; exceptions raised by Python-defined
    properties are propagated.
)DOC";

template <typename PropsT = RDKit::Descriptors::Properties>
nb::ndarray<nb::numpy, double, nb::ndim<2>> computePropertiesForMolsHelper(
    const PropsT &self, nb::object pymols, int numThreads) {
  // keep the Python objects alive while the C++ work runs without the GIL
  std::vector<nb::object> keepAlive;
  std::vector<const RDKit::ROMol *> mols;
  for (nb::handle item : pymols) {
    keepAlive.push_back(nb::borrow<nb::object>(item));
    if (item.is_none()) {
      mols.push_back(nullptr);
      continue;
    }
    const RDKit::ROMol *mol = nullptr;
    if (!nb::try_cast(item, mol)) {
      throw nb::type_error("mols should be an iterable of Mol objects");
    }
    mols.push_back(mol);
  }

  std::vector<std::vector<double>> rows;
  const size_t nRows = mols.size();
  const size_t nCols = self.getPropertyNames().size();
  if (hasPythonProperties(self)) {
    // Python callbacks need the GIL, so there's no benefit to threading
    rows = self.computePropertiesForMols(mols, 1);
  } else {
    nb::gil_scoped_release release;
    rows = self.computePropertiesForMols(mols, numThreads);
  }
  std::unique_ptr<double[]> buf(new double[nRows * nCols]);
  for (size_t i = 0; i < nRows; ++i) {
    std::copy_n(rows[i].begin(), nCols, buf.get() + i * nCols);
  }
  double *data = buf.release();
  nb::capsule owner(
      data, [](void *p) noexcept { delete[] reinterpret_cast<double *>(p); });
  return nb::ndarray<nb::numpy, double, nb::ndim<2>>(data, {nRows, nCols},
                                                     owner);
}

int registerPropertyHelper(
    boost::shared_ptr<RDKit::Descriptors::PropertyFunctor> ppf) {
  getNanobindInternalsKeyName();

  namespace rdkDesc = RDKit::Descriptors;

  // Set up pruning of Python functions for when Python shuts down.
  // This needs to be done only once.
  constexpr const char *capsuleName = "__rdkit_DescPropRegistry__";
  if (getCapsulePtr(capsuleName) == nullptr) {
    auto cleanUpFn = [](void *ptr) noexcept {
      using propFtor_t = boost::shared_ptr<rdkDesc::PropertyFunctor>;
      auto registry = static_cast<std::vector<propFtor_t> *>(ptr);
      std::erase_if(*registry, [](const auto &propFunc) {
        return nb::find(propFunc).is_valid();
      });

      // DO NOT delete p: it's a static object owned by the C++ code.
    };

    nb::capsule regCapsule(&rdkDesc::Properties::registry, cleanUpFn);
    installCapsule(regCapsule, capsuleName);
  }

  auto res = RDKit::Descriptors::Properties::registerProperty(ppf);
  return res;
}

#ifdef RDK_BUILD_OSMORDRED_SUPPORT
// CalcOsmordred(list) accepts either all SMILES strings or all molecules
std::vector<std::vector<double>> calcOsmordredBatchHelper(
    nb::object items, int nJobs,
    const RDKit::Descriptors::Osmordred::OsmordredOptions &opts) {
  namespace osm = RDKit::Descriptors::Osmordred;
  std::vector<nb::object> keepAlive;
  for (nb::handle item : items) {
    keepAlive.push_back(nb::borrow<nb::object>(item));
  }
  if (keepAlive.empty()) {
    return {};
  }
  if (nb::isinstance<nb::str>(keepAlive.front())) {
    std::vector<std::string> smiles;
    smiles.reserve(keepAlive.size());
    for (const auto &item : keepAlive) {
      if (!nb::isinstance<nb::str>(item)) {
        throw nb::type_error(
            "CalcOsmordred batch input must contain all strings or all "
            "molecules");
      }
      smiles.push_back(nb::cast<std::string>(item));
    }
    nb::gil_scoped_release release;
    return osm::calcOsmordred(smiles, nJobs, opts);
  }
  std::vector<const RDKit::ROMol *> mols;
  mols.reserve(keepAlive.size());
  for (const auto &item : keepAlive) {
    const RDKit::ROMol *mol = nullptr;
    if (item.is_none() || !nb::try_cast(item, mol) || mol == nullptr) {
      if (mols.empty()) {
        throw nb::type_error(
            "CalcOsmordred batch input must be a list of strings or RDKit "
            "molecules");
      }
      throw nb::type_error(
          "CalcOsmordred batch input must contain all strings or all "
          "molecules");
    }
    mols.push_back(mol);
  }
  nb::gil_scoped_release release;
  return osm::calcOsmordred(mols, nJobs, opts);
}
#endif

// Convert nb::object of atom indices to boost::dynamic_bitset
boost::dynamic_bitset<> objectToDynBitset(
    const nb::object &obj, boost::dynamic_bitset<>::size_type maxV) {
  boost::dynamic_bitset<> res(maxV);
  if (!obj.is_none()) {
    for (auto item : obj) {
      auto idx = nb::cast<boost::dynamic_bitset<>::size_type>(item);
      if (idx < maxV) {
        res.set(idx);
      }
    }
  }
  return res;
}

double getPartialSurfaceAreaHelper(
    RDKit::Descriptors::DoubleCubicLatticeVolume &self,
    const nb::object &atomIdxs) {
  unsigned int numAtoms = self.mol.getNumAtoms();
  auto atoms = objectToDynBitset(atomIdxs, numAtoms);

  if (atoms.empty()) {
    throw ValueErrorException(
        "No atom indices supplied for Partial Surface Area");
  }

  return self.getPartialSurfaceArea(atoms);
}

double getPartialVolumeHelper(
    RDKit::Descriptors::DoubleCubicLatticeVolume &self,
    const nb::object &atomIdxs) {
  unsigned int numAtoms = self.mol.getNumAtoms();
  auto atoms = objectToDynBitset(atomIdxs, numAtoms);
  if (atoms.empty()) {
    throw ValueErrorException(
        "No atom indices supplied for Partial Surface Area");
  }

  return self.getPartialVolume(atoms);
}

nb::dict getSurfacePointsHelper(
    RDKit::Descriptors::DoubleCubicLatticeVolume &self, bool allPoints) {
  const std::map<unsigned int, std::vector<RDGeom::Point3D>> &points =
      self.getSurfacePoints(allPoints);
  nb::dict surfacePoints;

  for (const auto &it : points) {
    nb::list points3D;
    for (const auto &p : it.second) {
      points3D.append(p);
    }
    surfacePoints[nb::int_(it.first)] = points3D;
  }
  return surfacePoints;
}

// wrappers for the descriptors ported from python
std::vector<double> CalcEState_VSAHelper(
    const RDKit::ROMol &mol, std::optional<std::vector<double>> bins) {
  return RDKit::Descriptors::calcEState_VSA(mol, bins ? &*bins : nullptr);
}

std::vector<double> CalcVSA_EStateHelper(
    const RDKit::ROMol &mol, std::optional<std::vector<double>> bins) {
  return RDKit::Descriptors::calcVSA_EState(mol, bins ? &*bins : nullptr);
}

nb::tuple QEDPropertiesToTuple(const RDKit::Descriptors::QEDProperties &p) {
  return nb::make_tuple(p.MW, p.ALOGP, p.HBA, p.HBD, p.PSA, p.ROTB, p.AROM,
                        p.ALERTS);
}

RDKit::Descriptors::QEDProperties vectToQEDProperties(
    const std::vector<double> &v) {
  if (v.size() != 8) {
    throw ValueErrorException("QED properties and weights have 8 values");
  }
  RDKit::Descriptors::QEDProperties res;
  res.MW = v[0];
  res.ALOGP = v[1];
  res.HBA = v[2];
  res.HBD = v[3];
  res.PSA = v[4];
  res.ROTB = v[5];
  res.AROM = v[6];
  res.ALERTS = v[7];
  return res;
}

double CalcQEDHelper(const RDKit::ROMol &mol,
                     std::optional<std::vector<double>> weights,
                     std::optional<std::vector<double>> qedProperties) {
  auto w = weights ? vectToQEDProperties(*weights)
                   : RDKit::Descriptors::QEDWeightsMean;
  if (!qedProperties) {
    return RDKit::Descriptors::calcQED(mol, w);
  }
  return RDKit::Descriptors::calcQED(vectToQEDProperties(*qedProperties), w);
}

using DistMatArray =
    nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;

// returns the data of an optional (nAtoms, nAtoms) distance matrix, or
// nullptr when none was given
const double *distMatData(const RDKit::ROMol &mol,
                          const std::optional<DistMatArray> &dMat) {
  if (!dMat) {
    return nullptr;
  }
  if (dMat->shape(0) != mol.getNumAtoms() ||
      dMat->shape(1) != mol.getNumAtoms()) {
    throw ValueErrorException(
        "the distance matrix must have shape (nAtoms, nAtoms)");
  }
  return dMat->data();
}

}  // namespace

NB_MODULE(rdMolDescriptors, m) {
  m.doc() = "Module containing functions to compute molecular descriptors";

  nb::class_<AtomPairsParameters>(m, "AtomPairsParameters")
      .def_prop_ro_static(
          "version",
          [](nb::object) {
            return std::string(RDKit::AtomPairs::atomPairsVersion);
          })
      .def_prop_ro_static(
          "numTypeBits",
          [](nb::object) { return RDKit::AtomPairs::numTypeBits; })
      .def_prop_ro_static(
          "numPiBits", [](nb::object) { return RDKit::AtomPairs::numPiBits; })
      .def_prop_ro_static(
          "numBranchBits",
          [](nb::object) { return RDKit::AtomPairs::numBranchBits; })
      .def_prop_ro_static(
          "numChiralBits",
          [](nb::object) { return RDKit::AtomPairs::numChiralBits; })
      .def_prop_ro_static("codeSize",
                          [](nb::object) { return RDKit::AtomPairs::codeSize; })
      .def_prop_ro_static("atomTypes", [](nb::object) { return atomPairTypes; })
      .def_prop_ro_static(
          "numPathBits",
          [](nb::object) { return RDKit::AtomPairs::numPathBits; })
      .def_prop_ro_static("numAtomPairFingerprintBits",
                          [](nb::object) {
                            return RDKit::AtomPairs::numAtomPairFingerprintBits;
                          })
      .def("__setattr__", &safeSetattr);

  m.def("GetAtomPairAtomCode", RDKit::AtomPairs::getAtomCode, "atom"_a,
        "branchSubtract"_a = 0, "includeChirality"_a = false,
        "Returns the atom code (hash) for an atom");

  m.def(
      "GetAtomPairCode", RDKit::AtomPairs::getAtomPairCode, "atom1Code"_a,
      "atom2Code"_a, "distance"_a, "includeChirality"_a = false,
      R"DOC(Returns the atom-pair code (hash) for a pair of atoms separated by a
certain number of bonds)DOC");

  m.def(
      "GetAtomPairFingerprint", GetAtomPairFingerprint, "mol"_a,
      "minLength"_a = 1,
      "maxLength"_a = (unsigned int)(RDKit::AtomPairs::maxPathLen - 1),
      "fromAtoms"_a = nb::none(), "ignoreAtoms"_a = nb::none(),
      "atomInvariants"_a = nb::none(), "includeChirality"_a = false,
      "use2D"_a = true, "confId"_a = -1,
      "Returns the atom-pair fingerprint for a molecule as an IntSparseIntVect",
      nb::rv_policy::take_ownership);

  m.def(
      "GetHashedAtomPairFingerprint", GetHashedAtomPairFingerprint, "mol"_a,
      "nBits"_a = 2048, "minLength"_a = 1,
      "maxLength"_a = (unsigned int)(RDKit::AtomPairs::maxPathLen - 1),
      "fromAtoms"_a = nb::none(), "ignoreAtoms"_a = nb::none(),
      "atomInvariants"_a = nb::none(), "includeChirality"_a = false,
      "use2D"_a = true, "confId"_a = -1,
      "Returns the hashed atom-pair fingerprint for a molecule as an IntSparseIntVect",
      nb::rv_policy::take_ownership);

  m.def(
      "GetHashedAtomPairFingerprintAsBitVect",
      GetHashedAtomPairFingerprintAsBitVect, "mol"_a, "nBits"_a = 2048,
      "minLength"_a = 1,
      "maxLength"_a = (unsigned int)(RDKit::AtomPairs::maxPathLen - 1),
      "fromAtoms"_a = nb::none(), "ignoreAtoms"_a = nb::none(),
      "atomInvariants"_a = nb::none(), "nBitsPerEntry"_a = 4,
      "includeChirality"_a = false, "use2D"_a = true, "confId"_a = -1,
      "Returns the atom-pair fingerprint for a molecule as an ExplicitBitVect",
      nb::rv_policy::take_ownership);

  m.def("GetTopologicalTorsionFingerprint", GetTopologicalTorsionFingerprint,
        "mol"_a, "targetSize"_a = 4, "fromAtoms"_a = nb::none(),
        "ignoreAtoms"_a = nb::none(), "atomInvariants"_a = nb::none(),
        "includeChirality"_a = false,
        "Returns the topological-torsion fingerprint for a molecule as a "
        "LongIntSparseIntVect",
        nb::rv_policy::take_ownership);

  m.def("GetHashedTopologicalTorsionFingerprint",
        GetHashedTopologicalTorsionFingerprint, "mol"_a, "nBits"_a = 2048,
        "targetSize"_a = 4, "fromAtoms"_a = nb::none(),
        "ignoreAtoms"_a = nb::none(), "atomInvariants"_a = nb::none(),
        "includeChirality"_a = false,
        "Returns the hashed topological-torsion fingerprint for a molecule as "
        "a LongIntSparseIntVect",
        nb::rv_policy::take_ownership);

  m.def("GetHashedTopologicalTorsionFingerprintAsBitVect",
        GetHashedTopologicalTorsionFingerprintAsBitVect, "mol"_a,
        "nBits"_a = 2048, "targetSize"_a = 4, "fromAtoms"_a = nb::none(),
        "ignoreAtoms"_a = nb::none(), "atomInvariants"_a = nb::none(),
        "nBitsPerEntry"_a = 4, "includeChirality"_a = false,
        "Returns the topological-torsion fingerprint for a molecule as an "
        "ExplicitBitVect",
        nb::rv_policy::take_ownership);

  m.def("GetMorganFingerprint", GetMorganFingerprint, "mol"_a, "radius"_a,
        "invariants"_a = nb::none(), "fromAtoms"_a = nb::none(),
        "useChirality"_a = false, "useBondTypes"_a = true,
        "useFeatures"_a = false, "useCounts"_a = true, "bitInfo"_a = nb::none(),
        "includeRedundantEnvironments"_a = false,
        "Returns a Morgan fingerprint for a molecule",
        nb::rv_policy::take_ownership);

  m.def("GetHashedMorganFingerprint", GetHashedMorganFingerprint, "mol"_a,
        "radius"_a, "nBits"_a = 2048, "invariants"_a = nb::none(),
        "fromAtoms"_a = nb::none(), "useChirality"_a = false,
        "useBondTypes"_a = true, "useFeatures"_a = false,
        "bitInfo"_a = nb::none(), "includeRedundantEnvironments"_a = false,
        "Returns a hashed Morgan fingerprint for a molecule",
        nb::rv_policy::take_ownership);

  m.def("GetMorganFingerprintAsBitVect", GetMorganFingerprintBV, "mol"_a,
        "radius"_a, "nBits"_a = 2048, "invariants"_a = nb::none(),
        "fromAtoms"_a = nb::none(), "useChirality"_a = false,
        "useBondTypes"_a = true, "useFeatures"_a = false,
        "bitInfo"_a = nb::none(), "includeRedundantEnvironments"_a = false,
        "Returns a Morgan fingerprint for a molecule as a bit vector",
        nb::rv_policy::take_ownership);

  m.attr("_MorganFingerprint_version") =
      RDKit::MorganFingerprints::morganFingerprintVersion;

  m.def("GetConnectivityInvariants", GetConnectivityInvariants, "mol"_a,
        "includeRingMembership"_a = true,
        "Returns connectivity invariants (ECFP-like) for a molecule.");
  m.attr("_ConnectivityInvariants_version") =
      RDKit::MorganFingerprints::morganConnectivityInvariantVersion;

  m.def("GetFeatureInvariants", GetFeatureInvariants, "mol"_a,
        "Returns feature invariants (FCFP-like) for a molecule.");
  m.attr("_FeatureInvariants_version") =
      RDKit::MorganFingerprints::morganFeatureInvariantVersion;

  // USR descriptor
  m.def("GetUSR", GetUSR, "mol"_a, "confId"_a = -1,
        "Returns a USR descriptor for one conformer of a molecule");

  m.def("GetUSRDistributions", GetUSRDistributions, "coords"_a,
        "points"_a = nb::none(),
        "Returns the four USR distance distributions for a set of coordinates");

  m.def(
      "GetUSRDistributionsFromPoints", GetUSRDistributionsFromPoints,
      "coords"_a, "points"_a,
      "Returns the USR distance distributions for a set of coordinates and points");

  m.def("GetUSRFromDistributions", GetUSRFromDistributions, "distances"_a,
        "Returns the USR descriptor from a set of distance distributions");

  m.def("GetUSRScore", GetUSRScore, "descriptor1"_a, "descriptor2"_a,
        "weights"_a = nb::list(),
        "Returns the USR score for two USR or USRCAT descriptors");

  m.def("GetUSRCAT", GetUSRCAT, "mol"_a, "atomSelections"_a = nb::none(),
        "confId"_a = -1,
        "Returns a USRCAT descriptor for one conformer of a molecule");

  m.def("_CalcCrippenContribs", computeCrippenContribs, "mol"_a,
        "force"_a = false, "atomTypes"_a = nb::none(),
        "atomTypeLabels"_a = nb::none(),
        R"DOC(returns (as a list of 2-tuples) the contributions of each atom to
the Wildman-Cripppen logp and mr value)DOC");

  m.def("CalcCrippenDescriptors", calcCrippenDescriptors, "mol"_a,
        "includeHs"_a = true, "force"_a = false,
        "returns a 2-tuple with the Wildman-Crippen logp,mr values");
  m.attr("_CalcCrippenDescriptors_version") =
      RDKit::Descriptors::crippenVersion;

  m.def("CalcLabuteASA", RDKit::Descriptors::calcLabuteASA, "mol"_a,
        "includeHs"_a = true, "force"_a = false,
        "returns the Labute ASA value for a molecule");
  m.attr("_CalcLabuteASA_version") = RDKit::Descriptors::labuteASAVersion;

  m.def("_CalcLabuteASAContribs", computeASAContribs, "mol"_a,
        "includeHs"_a = true, "force"_a = false,
        "returns a list of atomic contributions to the Labute ASA");

  m.def("CalcTPSA", RDKit::Descriptors::calcTPSA, "mol"_a, "force"_a = false,
        "includeSandP"_a = false, "returns the TPSA value for a molecule");
  m.attr("_CalcTPSA_version") = RDKit::Descriptors::tpsaVersion;

  m.def("_CalcTPSAContribs", computeTPSAContribs, "mol"_a, "force"_a = false,
        "includeSandP"_a = false,
        "returns a list of atomic contributions to the TPSA");

  m.def("_CalcMolWt", RDKit::Descriptors::calcAMW, "mol"_a,
        "onlyHeavy"_a = false, "returns the molecule's molecular weight");
  m.attr("_CalcMolWt_version") = "1.0.0";

  m.def("CalcExactMolWt", RDKit::Descriptors::calcExactMW, "mol"_a,
        "onlyHeavy"_a = false, "returns the molecule's exact molecular weight");
  m.attr("_CalcExactMolWt_version") = "1.0.0";

  m.def("CalcMolFormula", RDKit::Descriptors::calcMolFormula, "mol"_a,
        "separateIsotopes"_a = false, "abbreviateHIsotopes"_a = true,
        "returns the molecule's formula");
  m.attr("_CalcMolFormula_version") = "1.3.0";

  m.def("CalcNumLipinskiHBD", RDKit::Descriptors::calcLipinskiHBD, "mol"_a,
        "returns the number of Lipinski H-bond donors for a molecule");
  m.attr("_CalcNumLipinskiHBD_version") =
      RDKit::Descriptors::lipinskiHBDVersion;

  m.def("CalcNumLipinskiHBA", RDKit::Descriptors::calcLipinskiHBA, "mol"_a,
        "returns the number of Lipinski H-bond acceptors for a molecule");
  m.attr("_CalcNumLipinskiHBA_version") =
      RDKit::Descriptors::lipinskiHBAVersion;

  m.def("CalcNumHBD", RDKit::Descriptors::calcNumHBD, "mol"_a,
        "returns the number of H-bond donors for a molecule");
  m.attr("_CalcNumHBD_version") = RDKit::Descriptors::NumHBDVersion;

  m.def("CalcNumHBA", RDKit::Descriptors::calcNumHBA, "mol"_a,
        "returns the number of H-bond acceptors for a molecule");
  m.attr("_CalcNumHBA_version") = RDKit::Descriptors::NumHBAVersion;

  // exposes NumRotatableBondsOptions enum
  nb::enum_<RDKit::Descriptors::NumRotatableBondsOptions>(
      m, "NumRotatableBondsOptions",
      R"DOC(Options for generating rotatable bonds
NonStrict - standard loose definitions
Strict - stricter definition excluding amides, esters, etc
StrictLinkages - adds rotors between rotatable bonds
Default - Current RDKit default)DOC")
      .value("NonStrict", RDKit::Descriptors::NonStrict)
      .value("Strict", RDKit::Descriptors::Strict)
      .value("StrictLinkages", RDKit::Descriptors::StrictLinkages)
      .value("Default", RDKit::Descriptors::Default);

#ifdef RDK_USE_STRICT_ROTOR_DEFINITION
  std::string calcNumRotatableBondsDoc =
      R"DOC(returns the number of rotatable bonds for a molecule.
strict = NumRotatableBondsOptions.NonStrict - Simple rotatable bond definition.
strict = NumRotatableBondsOptions.Strict - (default) does not count things like
         amide or ester bonds
strict = NumRotatableBondsOptions.StrictLinkages - handles linkages between ring
   systems.
   - Single bonds between aliphatic ring Cs are always rotatable. This
     means that the central bond in CC1CCCC(C)C1-C1C(C)CCCC1C is now
     considered rotatable; it was not before
   - Heteroatoms in the linked rings no longer affect whether or not
     the linking bond is rotatable
   - the linking bond in systems like Cc1cccc(C)c1-c1c(C)cccc1 is now
      considered non-rotatable)DOC";
#else
  std::string calcNumRotatableBondsDoc =
      R"DOC(returns the number of rotatable bonds for a molecule.
strict = NumRotatableBondsOptions.NonStrict - (default) Simple rotatable bond definition.
strict = NumRotatableBondsOptions.Strict - does not count things like
         amide or ester bonds
strict = NumRotatableBondsOptions.StrictLinkages - handles linkages between ring
   systems.
   - Single bonds between aliphatic ring Cs are always rotatable. This
     means that the central bond in CC1CCCC(C)C1-C1C(C)CCCC1C is now
     considered rotatable; it was not before
   - Heteroatoms in the linked rings no longer affect whether or not
     the linking bond is rotatable
   - the linking bond in systems like Cc1cccc(C)c1-c1c(C)cccc1 is now
      considered non-rotatable)DOC";
#endif

  m.def("CalcNumRotatableBonds",
        (unsigned int (*)(const RDKit::ROMol &,
                          bool))RDKit::Descriptors::calcNumRotatableBonds,
        "mol"_a, "strict"_a, calcNumRotatableBondsDoc.c_str());

  m.def("CalcNumRotatableBonds",
        (unsigned int (*)(const RDKit::ROMol &,
                          RDKit::Descriptors::NumRotatableBondsOptions))
            RDKit::Descriptors::calcNumRotatableBonds,
        "mol"_a, "strict"_a = RDKit::Descriptors::Default,
        calcNumRotatableBondsDoc.c_str());
  m.attr("_CalcNumRotatableBonds_version") =
      RDKit::Descriptors::NumRotatableBondsVersion;

  m.def("CalcNumRings", RDKit::Descriptors::calcNumRings, "mol"_a,
        "returns the number of rings for a molecule");
  m.attr("_CalcNumRings_version") = RDKit::Descriptors::NumRingsVersion;

  m.def("CalcNumAromaticRings", RDKit::Descriptors::calcNumAromaticRings,
        "mol"_a, "returns the number of aromatic rings for a molecule");
  m.attr("_CalcNumAromaticRings_version") =
      RDKit::Descriptors::NumAromaticRingsVersion;

  m.def("CalcNumSaturatedRings", RDKit::Descriptors::calcNumSaturatedRings,
        "mol"_a, "returns the number of saturated rings for a molecule");
  m.attr("_CalcNumSaturatedRings_version") =
      RDKit::Descriptors::NumSaturatedRingsVersion;

  m.def("CalcNumHeterocycles", RDKit::Descriptors::calcNumHeterocycles, "mol"_a,
        "returns the number of heterocycles for a molecule");
  m.attr("_CalcNumHeterocycles_version") =
      RDKit::Descriptors::NumHeterocyclesVersion;

  m.def("CalcNumAromaticHeterocycles",
        RDKit::Descriptors::calcNumAromaticHeterocycles, "mol"_a,
        "returns the number of aromatic heterocycles for a molecule");
  m.attr("_CalcNumAromaticHeterocycles_version") =
      RDKit::Descriptors::NumAromaticHeterocyclesVersion;

  m.def("CalcNumAromaticCarbocycles",
        RDKit::Descriptors::calcNumAromaticCarbocycles, "mol"_a,
        "returns the number of aromatic carbocycles for a molecule");
  m.attr("_CalcNumAromaticCarbocycles_version") =
      RDKit::Descriptors::NumAromaticCarbocyclesVersion;

  m.def("CalcNumSaturatedHeterocycles",
        RDKit::Descriptors::calcNumSaturatedHeterocycles, "mol"_a,
        "returns the number of saturated heterocycles for a molecule");
  m.attr("_CalcNumSaturatedHeterocycles_version") =
      RDKit::Descriptors::NumSaturatedHeterocyclesVersion;

  m.def("CalcNumSaturatedCarbocycles",
        RDKit::Descriptors::calcNumSaturatedCarbocycles, "mol"_a,
        "returns the number of saturated carbocycles for a molecule");
  m.attr("_CalcNumSaturatedCarbocycles_version") =
      RDKit::Descriptors::NumSaturatedCarbocyclesVersion;

  m.def("CalcNumAliphaticRings", RDKit::Descriptors::calcNumAliphaticRings,
        "mol"_a,
        "returns the number of aliphatic (containing at least one non-aromatic "
        "bond) rings for a molecule");
  m.attr("_CalcNumAliphaticRings_version") =
      RDKit::Descriptors::NumAliphaticRingsVersion;

  m.def("CalcNumAliphaticHeterocycles",
        RDKit::Descriptors::calcNumAliphaticHeterocycles, "mol"_a,
        "returns the number of aliphatic (containing at least one non-aromatic "
        "bond) heterocycles for a molecule");
  m.attr("_CalcNumAliphaticHeterocycles_version") =
      RDKit::Descriptors::NumAliphaticHeterocyclesVersion;

  m.def("CalcNumAliphaticCarbocycles",
        RDKit::Descriptors::calcNumAliphaticCarbocycles, "mol"_a,
        "returns the number of aliphatic (containing at least one non-aromatic "
        "bond) carbocycles for a molecule");
  m.attr("_CalcNumAliphaticCarbocycles_version") =
      RDKit::Descriptors::NumAliphaticCarbocyclesVersion;

  m.def("CalcNumHeavyAtoms", RDKit::Descriptors::calcNumHeavyAtoms, "mol"_a,
        "returns the number of heavy atoms for a molecule");
  m.attr("_CalcNumHeavyAtoms_version") =
      RDKit::Descriptors::NumHeavyAtomsVersion;

  m.def("CalcNumAtoms", RDKit::Descriptors::calcNumAtoms, "mol"_a,
        "returns the total number of atoms for a molecule");
  m.attr("_CalcNumAtoms_version") = RDKit::Descriptors::NumAtomsVersion;

  m.def("CalcNumHeteroatoms", RDKit::Descriptors::calcNumHeteroatoms, "mol"_a,
        "returns the number of heteroatoms for a molecule");
  m.attr("_CalcNumHeteroatoms_version") =
      RDKit::Descriptors::NumHeteroatomsVersion;

  m.def("CalcNumAmideBonds", RDKit::Descriptors::calcNumAmideBonds, "mol"_a,
        "returns the number of amide bonds in a molecule");
  m.attr("_CalcNumAmideBonds_version") =
      RDKit::Descriptors::NumAmideBondsVersion;

  m.def("CalcFractionCSP3", RDKit::Descriptors::calcFractionCSP3, "mol"_a,
        "returns the fraction of C atoms that are SP3 hybridized");
  m.attr("_CalcFractionCSP3_version") = RDKit::Descriptors::FractionCSP3Version;

  m.def("SlogP_VSA_", CalcSlogPVSA, "mol"_a, "bins"_a = nb::none(),
        "force"_a = false,
        "returns the SlogP VSA contributions for a molecule");

  m.def("SMR_VSA_", CalcSMRVSA, "mol"_a, "bins"_a = nb::none(),
        "force"_a = false, "returns the SMR VSA contributions for a molecule");

  m.def("PEOE_VSA_", CalcPEOEVSA, "mol"_a, "bins"_a = nb::none(),
        "force"_a = false, "returns the PEOE VSA contributions for a molecule");

  m.def(
      "CustomProp_VSA_", CalcCustomPropVSA, "mol"_a, "customPropName"_a,
      "bins"_a, "force"_a = false,
      "returns the VSA contributions based on a custom property for a molecule");

  m.def("MQNs_", CalcMQNs, "mol"_a, "force"_a = false,
        "returns the MQN descriptors for a molecule");

  m.def("CalcChiNv", RDKit::Descriptors::calcChiNv, "mol"_a, "n"_a,
        "force"_a = false,
        "From equations (5),(9) and (10) of Rev. Comp. Chem. vol 2, 367-422, "
        "(1991)");
  m.attr("_CalcChiNv_version") = RDKit::Descriptors::chiNvVersion;

  m.def("CalcChi0v", RDKit::Descriptors::calcChi0v, "mol"_a, "force"_a = false,
        "From equations (5),(9) and (10) of Rev. Comp. Chem. vol 2, 367-422, "
        "(1991)");
  m.attr("_CalcChi0v_version") = RDKit::Descriptors::chi0vVersion;

  m.def("CalcChi1v", RDKit::Descriptors::calcChi1v, "mol"_a, "force"_a = false,
        "From equations (5),(9) and (10) of Rev. Comp. Chem. vol 2, 367-422, "
        "(1991)");
  m.attr("_CalcChi1v_version") = RDKit::Descriptors::chi1vVersion;

  m.def("CalcChi2v", RDKit::Descriptors::calcChi2v, "mol"_a, "force"_a = false,
        "From equations (5),(9) and (10) of Rev. Comp. Chem. vol 2, 367-422, "
        "(1991)");
  m.attr("_CalcChi2v_version") = RDKit::Descriptors::chi2vVersion;

  m.def("CalcChi3v", RDKit::Descriptors::calcChi3v, "mol"_a, "force"_a = false,
        "From equations (5),(9) and (10) of Rev. Comp. Chem. vol 2, 367-422, "
        "(1991)");
  m.attr("_CalcChi3v_version") = RDKit::Descriptors::chi3vVersion;

  m.def("CalcChi4v", RDKit::Descriptors::calcChi4v, "mol"_a, "force"_a = false,
        "From equations (5),(9) and (10) of Rev. Comp. Chem. vol 2, 367-422, "
        "(1991)");
  m.attr("_CalcChi4v_version") = RDKit::Descriptors::chi4vVersion;

  m.def("CalcChiNn", RDKit::Descriptors::calcChiNn, "mol"_a, "n"_a,
        "force"_a = false,
        "Similar to ChiXv, but uses uses nVal instead of valence. This makes "
        "a big difference after we get out of the first row.");
  m.attr("_CalcChiNn_version") = RDKit::Descriptors::chiNnVersion;

  m.def("CalcChi0n", RDKit::Descriptors::calcChi0n, "mol"_a, "force"_a = false,
        "Similar to ChiXv, but uses uses nVal instead of valence. This makes "
        "a big difference after we get out of the first row.");
  m.attr("_CalcChi0n_version") = RDKit::Descriptors::chi0nVersion;

  m.def("CalcChi1n", RDKit::Descriptors::calcChi1n, "mol"_a, "force"_a = false,
        "Similar to ChiXv, but uses uses nVal instead of valence. This makes "
        "a big difference after we get out of the first row.");
  m.attr("_CalcChi1n_version") = RDKit::Descriptors::chi1nVersion;

  m.def("CalcChi2n", RDKit::Descriptors::calcChi2n, "mol"_a, "force"_a = false,
        "Similar to ChiXv, but uses uses nVal instead of valence. This makes "
        "a big difference after we get out of the first row.");
  m.attr("_CalcChi2n_version") = RDKit::Descriptors::chi2nVersion;

  m.def("CalcChi3n", RDKit::Descriptors::calcChi3n, "mol"_a, "force"_a = false,
        "Similar to ChiXv, but uses uses nVal instead of valence. This makes "
        "a big difference after we get out of the first row.");
  m.attr("_CalcChi3n_version") = RDKit::Descriptors::chi3nVersion;

  m.def("CalcChi4n", RDKit::Descriptors::calcChi4n, "mol"_a, "force"_a = false,
        "Similar to ChiXv, but uses uses nVal instead of valence. This makes "
        "a big difference after we get out of the first row.");
  m.attr("_CalcChi4n_version") = RDKit::Descriptors::chi4nVersion;

  m.def("CalcHallKierAlpha", hkAlphaHelper, "mol"_a,
        "atomContribs"_a = nb::none(),
        R"DOC(From equation (58) of Rev. Comp. Chem. vol 2, 367-422, (1991).
NOTE: Because hybridization is used to calculate this, results may
differ from other implementations which have different conventions for
assigning hybridization)DOC");
  m.attr("_CalcHallKierAlpha_version") =
      RDKit::Descriptors::hallKierAlphaVersion;

  m.def(
      "CalcKappa1", RDKit::Descriptors::calcKappa1, "mol"_a,
      R"DOC(From equations (58) and (59) of Rev. Comp. Chem. vol 2, 367-422, (1991)
NOTE: Because hybridization is used to calculate this, results may
differ from other implementations which have different conventions for
assigning hybridization)DOC");
  m.attr("_CalcKappa1_version") = RDKit::Descriptors::kappa1Version;

  m.def(
      "CalcKappa2", RDKit::Descriptors::calcKappa2, "mol"_a,
      R"DOC(From equations (58) and (60) of Rev. Comp. Chem. vol 2, 367-422, (1991)
NOTE: Because hybridization is used to calculate this, results may
differ from other implementations which have different conventions for
assigning hybridization)DOC");
  m.attr("_CalcKappa2_version") = RDKit::Descriptors::kappa2Version;

  m.def(
      "CalcKappa3", RDKit::Descriptors::calcKappa3, "mol"_a,
      R"DOC(From equations (58), (61) and (62) of Rev. Comp. Chem. vol 2, 367-422, (1991)
NOTE: Because hybridization is used to calculate this, results may
differ from other implementations which have different conventions for
assigning hybridization)DOC");
  m.attr("_CalcKappa3_version") = RDKit::Descriptors::kappa3Version;

  m.def(
      "CalcPhi", RDKit::Descriptors::calcPhi, "mol"_a,
      "From Quantitative Structure-Activity Relationships 8, 221-224 (1989). "
      "NOTE: Because hybridization is used to calculate this, results may "
      "differ from other implementations which have different conventions for "
      "assigning hybridization");
  m.attr("_CalcPhi_version") = RDKit::Descriptors::PhiVersion;

  m.def("GetMACCSKeysFingerprint",
        RDKit::MACCSFingerprints::getFingerprintAsBitVect, "mol"_a,
        "Returns the MACCS keys for a molecule as an ExplicitBitVect",
        nb::rv_policy::take_ownership);

  m.attr("_GetAtomFeatures_version") = RDKit::Descriptors::AtomFeatVersion;
  m.def("GetAtomFeatures", GetAtomFeatures, "mol"_a, "atomid"_a,
        "addchiral"_a = false, "Returns the Atom Features vector");

  m.attr("_CalcNumSpiroAtoms_version") =
      RDKit::Descriptors::NumSpiroAtomsVersion;
  m.def("CalcNumSpiroAtoms", numSpiroAtoms, "mol"_a, "atoms"_a = nb::none(),
        "Returns the number of spiro atoms (atoms shared between rings that "
        "share exactly one atom)");

  m.attr("_CalcNumBridgeheadAtoms_version") =
      RDKit::Descriptors::NumBridgeheadAtomsVersion;
  m.def("CalcNumBridgeheadAtoms", numBridgeheadAtoms, "mol"_a,
        "atoms"_a = nb::none(),
        "Returns the number of bridgehead atoms (atoms shared between rings "
        "that share at least two bonds)");

  m.def("CalcSAScore",
        static_cast<double (*)(const RDKit::ROMol &)>(
            RDKit::Descriptors::calcSAScore),
        "mol"_a,
        "Returns the synthetic accessibility score of Ertl and Schuffenhauer, "
        "from 1 (easy to make) to 10 (hard to make).\n\n"
        "Stereocenters are counted with the new stereo perception, so results "
        "differ from Contrib/SA_Score/sascorer.py where the two perceptions "
        "disagree.");

  m.attr("_CalcNumAtomStereoCenters_version") =
      RDKit::Descriptors::NumAtomStereoCentersVersion;
  m.def("CalcNumAtomStereoCenters", RDKit::Descriptors::numAtomStereoCenters,
        "mol"_a,
        "Returns the total number of atomic stereocenters (specified and "
        "unspecified)");

  m.attr("_CalcNumUnspecifiedAtomStereoCenters_version") =
      RDKit::Descriptors::NumUnspecifiedAtomStereoCentersVersion;
  m.def("CalcNumUnspecifiedAtomStereoCenters",
        RDKit::Descriptors::numUnspecifiedAtomStereoCenters, "mol"_a,
        "Returns the number of unspecified atomic stereocenters");

  nb::class_<RDKit::Descriptors::Properties>(
      m, "Properties",
      R"DOC(Property computation and registry system.  To compute all registered properties:
mol = Chem.MolFromSmiles('c1ccccc1')
properties = rdMolDescriptors.Properties()
for name, value in zip(properties.GetPropertyNames(), properties.ComputeProperties(mol)):
  print(name, value)

To compute a subset
properties = rdMolDescriptors.Properties(['exactmw', 'lipinskiHBA'])
for name, value in zip(properties.GetPropertyNames(), properties.ComputeProperties(mol)):
  print(name, value)

To compute properties for many molecules at once (returns a numpy array with one row per molecule)
values = properties.ComputeProperties(mols, numThreads=4))DOC")
      .def(nb::init<>())
      .def(nb::init<const std::vector<std::string> &>(), "propNames"_a)
      .def("GetPropertyNames",
           &RDKit::Descriptors::Properties::getPropertyNames,
           "Return the property names computed by this instance")
      .def(
          "SetTimeout", &RDKit::Descriptors::Properties::setTimeout,
          "seconds"_a,
          "Set a time limit, in seconds, for computing one molecule's properties. The time is checked after each property; a molecule over the limit gives a row of NaN.")
      .def("ClearTimeout", &RDKit::Descriptors::Properties::clearTimeout,
           "Remove the time limit")
      .def("HasTimeout", &RDKit::Descriptors::Properties::hasTimeout,
           "Return whether a time limit is set")
      .def("GetTimeout", &RDKit::Descriptors::Properties::getTimeout,
           "Return the time limit in seconds, or a negative value if there "
           "is none")
      .def("ComputeProperties",
           &RDKit::Descriptors::Properties::computeProperties, "mol"_a,
           "annotateMol"_a = false,
           "Return a list of computed properties, if annotateMol==True, "
           "annotate the molecule with the computed properties.")
      .def("ComputeProperties", &computePropertiesForMolsHelper<>, "mols"_a,
           "numThreads"_a = 1, computePropertiesForMolsDoc)
      .def("ComputePropertiesForMols", &computePropertiesForMolsHelper<>,
           "mols"_a, "numThreads"_a = 1, computePropertiesForMolsDoc)
      .def("AnnotateProperties",
           &RDKit::Descriptors::Properties::annotateProperties, "mol"_a,
           "Annotate the molecule with the computed properties.  These "
           "properties will be available as SDData or from mol.GetProp(prop)")
      .def_static("GetAvailableProperties",
                  &RDKit::Descriptors::Properties::getAvailableProperties,
                  "Return all available property names that can be computed")
      .def_static(
          "GetProperty",
          [](const std::string &name) -> RDKit::Descriptors::PropertyFunctor * {
            return RDKit::Descriptors::Properties::getProperty(name).get();
          },
          "propName"_a, nb::rv_policy::reference,
          "Return the named property if it exists")
      .def_static("RegisterProperty", &registerPropertyHelper,
                  "propertyFunctor"_a,
                  "Register a new property object (not thread safe)");

  nb::class_<RDKit::Descriptors::PropertyFunctor, PythonPropertyFunctor>(
      m, "PythonPropertyFunctor", nb::is_weak_referenceable())
      .def(nb::init<std::string, std::string>(), "name"_a, "version"_a)
      .def("__call__", &RDKit::Descriptors::PropertyFunctor::operator(),
           "mol"_a, "Compute the property for the specified molecule")
      .def("GetName", &RDKit::Descriptors::PropertyFunctor::getName,
           "Return the name of the property to calculate")
      .def("GetVersion", &RDKit::Descriptors::PropertyFunctor::getVersion,
           "Return the version of the calculated property");

  nb::class_<Queries::RangeQuery<double, RDKit::ROMol const &, true>>(
      m, "PropertyRangeQuery",
      "Property Range Query for a molecule.  Match(mol) -> true if in range")
      .def("Match",
           &Queries::RangeQuery<double, RDKit::ROMol const &, true>::Match,
           "what"_a);

  m.def(
      "MakePropertyRangeQuery", RDKit::Descriptors::makePropertyRangeQuery,
      "name"_a, "min"_a, "max"_a,
      R"DOC(Generates a Range property for the specified property, between min and max
query = MakePropertyRangeQuery('exactmw', 0, 500)
query.Match( mol ))DOC",
      nb::rv_policy::take_ownership);

  nb::class_<RDKit::Descriptors::DoubleCubicLatticeVolume>(
      m, "DoubleCubicLatticeVolume",
      "Class for the Double Cubic Lattice Volume method")
      .def(nb::init<const RDKit::ROMol &, bool, bool, double, int>(), "mol"_a,
           "isProtein"_a = false, "includeLigand"_a = true,
           "probeRadius"_a = 1.4, "confId"_a = -1)
      .def(
          "__init__",
          [](RDKit::Descriptors::DoubleCubicLatticeVolume *self,
             const RDKit::ROMol &mol, const nb::list &radii, bool isProtein,
             bool includeLigand, double probeRadius, int confId) {
            std::vector<double> radiiAsVector;
            radiiAsVector.reserve(mol.getNumAtoms());
            pythonObjectToVect<double>(nb::cast<nb::object>(radii),
                                       radiiAsVector);
            new (self) RDKit::Descriptors::DoubleCubicLatticeVolume(
                mol, std::move(radiiAsVector), isProtein, includeLigand,
                probeRadius, confId);
          },
          "mol"_a, "radii"_a, "isProtein"_a = false, "includeLigand"_a = true,
          "probeRadius"_a = 1.4, "confId"_a = -1,
          R"DOC(ARGUMENTS:
   - mol: molecule or protein under consideration
   - radii: radii for atoms of input mol (get using GetPeriodicTable or provide custom list)
   - isProtein: flag to indicate if the input is a protein (default=False, free ligand).
   - includeLigand: flag to include or exclude a bound ligand when input is a protein (default=True)
   - probeRadius: radius of the solvent probe (default=1.2)
   - confId: conformer ID to consider (default=-1))DOC")
      .def("GetSurfaceArea",
           &RDKit::Descriptors::DoubleCubicLatticeVolume::getSurfaceArea,
           "Get the Surface Area of the Molecule or Protein")
      .def("GetAtomSurfaceArea",
           &RDKit::Descriptors::DoubleCubicLatticeVolume::getAtomSurfaceArea,
           "atom_idx"_a, "Get the surface area of atom with atom_idx")
      .def("GetPolarSurfaceArea",
           &RDKit::Descriptors::DoubleCubicLatticeVolume::getPolarSurfaceArea,
           "includeSandP"_a = false, "includeHs"_a = false,
           "Get the Polar Surface Area of the Molecule or Protein")
      .def("GetPartialSurfaceArea", &getPartialSurfaceAreaHelper,
           "atomIndices"_a,
           "Get the Partial Surface Area of the Molecule or Protein for "
           "specified subset of atoms")
      .def(
          "GetSurfacePoints", &getSurfacePointsHelper, "allPoints"_a = false,
          "Get the set of points representing the surface. If allPoints is True, returns all surface points; otherwise, returns the standard surface points. ")
      .def("GetVolume",
           &RDKit::Descriptors::DoubleCubicLatticeVolume::getVolume,
           "Get the Total Volume of the Molecule or Protein")
      .def("GetVDWVolume",
           &RDKit::Descriptors::DoubleCubicLatticeVolume::getVDWVolume,
           "Get the van der Waals Volume of the Molecule or Protein")
      .def(
          "GetAtomVolume",
          &RDKit::Descriptors::DoubleCubicLatticeVolume::getAtomVolume,
          "atomIdx"_a, "solventRadius"_a,
          "Get the volume atom of atom_idx with volume for specified Probe Radius")
      .def("GetPolarVolume",
           &RDKit::Descriptors::DoubleCubicLatticeVolume::getPolarVolume,
           "includeSandP"_a = false, "includeHs"_a = false,
           "Get the Polar Volume of the Molecule or Protein")
      .def("GetPartialVolume", &getPartialVolumeHelper, "atomIdx"_a,
           "Get the Partial Volume of the Molecule or Protein for specified "
           "subset of atoms")
      .def("GetCompactness",
           &RDKit::Descriptors::DoubleCubicLatticeVolume::getCompactness,
           "Get the Compactness of the Protein")
      .def("GetPackingDensity",
           &RDKit::Descriptors::DoubleCubicLatticeVolume::getPackingDensity,
           "Get the PackingDensity of the Protein");

#ifdef RDK_BUILD_DESCRIPTORS3D
  m.attr("_CalcCoulombMat_version") = RDKit::Descriptors::CoulombMatVersion;
  m.def("CalcCoulombMat", calcCoulombMat, "mol"_a, "confId"_a = -1,
        "Returns severals Coulomb randomized matrices");

  m.attr("_CalcEMMcharges_version") = RDKit::Descriptors::EEMVersion;
  m.def("CalcEEMcharges", calcEEMcharges, "mol"_a, "confId"_a = -1,
        "Returns EEM atomic partial charges");

  m.attr("_CalcWHIM_version") = RDKit::Descriptors::WHIMVersion;
  m.def("CalcWHIM", calcWHIMs, "mol"_a, "confId"_a = -1, "thresh"_a = 0.001,
        "CustomAtomProperty"_a = "", "Returns the WHIM descriptors vector");

  m.attr("_CalcGETAWAY_version") = RDKit::Descriptors::GETAWAYVersion;
  m.def("CalcGETAWAY", calcGETAWAYs, "mol"_a, "confId"_a = -1,
        "precision"_a = 2, "CustomAtomProperty"_a = "",
        "Returns the GETAWAY descriptors vector");

  m.attr("_CalcRDF_version") = RDKit::Descriptors::RDFVersion;
  m.def("CalcRDF", calcRDFs, "mol"_a, "confId"_a = -1,
        "CustomAtomProperty"_a = "",
        "Returns radial distribution fonction descriptors (RDF)");

  m.attr("_CalcMORSE_version") = RDKit::Descriptors::MORSEVersion;
  m.def("CalcMORSE", calcMORSEs, "mol"_a, "confId"_a = -1,
        "CustomAtomProperty"_a = "",
        "Returns Molecule Representation of Structures based on Electron "
        "diffraction descriptors");

  m.attr("_CalcAUTOCORR3D_version") = RDKit::Descriptors::AUTOCORR3DVersion;
  m.def("CalcAUTOCORR3D", calcAUTOCORR3Ds, "mol"_a, "confId"_a = -1,
        "CustomAtomProperty"_a = "",
        "Returns 3D Autocorrelation descriptors vector");

  m.attr("_CalcPBF_version") = RDKit::Descriptors::PBFVersion;
  m.def("CalcPBF", RDKit::Descriptors::PBF, "mol"_a, "confId"_a = -1,
        "Returns the PBF (plane of best fit) descriptor "
        "(https://doi.org/10.1021/ci300293f)");

  m.attr("_CalcNPR1_version") = RDKit::Descriptors::NPR1Version;
  m.def("CalcNPR1", RDKit::Descriptors::NPR1, "mol"_a, "confId"_a = -1,
        "useAtomicMasses"_a = true, "force"_a = true, "");

  m.attr("_CalcNPR2_version") = RDKit::Descriptors::NPR2Version;
  m.def("CalcNPR2", RDKit::Descriptors::NPR2, "mol"_a, "confId"_a = -1,
        "useAtomicMasses"_a = true, "force"_a = true, "");

  m.attr("_CalcPMI1_version") = RDKit::Descriptors::PMI1Version;
  m.def("CalcPMI1", RDKit::Descriptors::PMI1, "mol"_a, "confId"_a = -1,
        "useAtomicMasses"_a = true, "force"_a = true, "");

  m.attr("_CalcPMI2_version") = RDKit::Descriptors::PMI2Version;
  m.def("CalcPMI2", RDKit::Descriptors::PMI2, "mol"_a, "confId"_a = -1,
        "useAtomicMasses"_a = true, "force"_a = true, "");

  m.attr("_CalcPMI3_version") = RDKit::Descriptors::PMI3Version;
  m.def("CalcPMI3", RDKit::Descriptors::PMI3, "mol"_a, "confId"_a = -1,
        "useAtomicMasses"_a = true, "force"_a = true, "");

  m.attr("_CalcRadiusOfGyration_version") =
      RDKit::Descriptors::radiusOfGyrationVersion;
  m.def("CalcRadiusOfGyration", RDKit::Descriptors::radiusOfGyration, "mol"_a,
        "confId"_a = -1, "useAtomicMasses"_a = true, "force"_a = true, "");

  m.attr("_CalcInertialShapeFactor_version") =
      RDKit::Descriptors::inertialShapeFactorVersion;
  m.def("CalcInertialShapeFactor", RDKit::Descriptors::inertialShapeFactor,
        "mol"_a, "confId"_a = -1, "useAtomicMasses"_a = true, "force"_a = true,
        "");

  m.attr("_CalcEccentricity_version") = RDKit::Descriptors::eccentricityVersion;
  m.def("CalcEccentricity", RDKit::Descriptors::eccentricity, "mol"_a,
        "confId"_a = -1, "useAtomicMasses"_a = true, "force"_a = true, "");

  m.attr("_CalcAsphericity_version") = RDKit::Descriptors::asphericityVersion;
  m.def("CalcAsphericity", RDKit::Descriptors::asphericity, "mol"_a,
        "confId"_a = -1, "useAtomicMasses"_a = true, "force"_a = true, "");

  m.attr("_CalcSpherocityIndex_version") =
      RDKit::Descriptors::spherocityIndexVersion;
  m.def("CalcSpherocityIndex", RDKit::Descriptors::spherocityIndex, "mol"_a,
        "confId"_a = -1, "force"_a = true, "");

  m.attr("_CalcAUTOCORR2D_version") = RDKit::Descriptors::AUTOCORR2DVersion;
  m.def("CalcAUTOCORR2D", calcAUTOCORR2Ds, "mol"_a, "CustomAtomProperty"_a = "",
        "Returns 2D Autocorrelation descriptors vector");
#endif

  nb::class_<RDKit::Descriptors::EStates>(m, "EStates",R"DOC(Holds the maximum and minimum EState and absolute EState indices [Hall, Mohney and Kier].)DOC")
    .def(nb::init<>())
    .def_ro("maxEState", &RDKit::Descriptors::EStates::maxEState,
	    "Maximum EState index")
    .def_ro("minEState", &RDKit::Descriptors::EStates::minEState,
	    "Minimum EState index")
    .def_ro("maxAbsEState", &RDKit::Descriptors::EStates::maxAbsEState,
	    "Maximum Absolute EState index")
    .def_ro("minAbsEState", &RDKit::Descriptors::EStates::minAbsEState,
	    "Minimum Absolute EState index")
    ;
  m.def("CalcEStates", RDKit::Descriptors::calcEStates, "mol"_a,
        "Returns the maximum and minimum EState and absolute EState indices for the molecule (Hall, Mohney and Kier, "
        "JCICS 31, 76-81 (1991))");
      
  // descriptors ported from python
  m.def("CalcEStateIndices", RDKit::Descriptors::calcEStateIndices, "mol"_a,
        "Returns the EState indices of the atoms (Hall, Mohney and Kier, "
        "JCICS 31, 76-81 (1991))");
  m.attr("_CalcEStateIndices_version") =
      RDKit::Descriptors::EStateIndicesVersion;
  m.def("CalcMaxEStateIndex", RDKit::Descriptors::calcMaxEStateIndex, "mol"_a,
        "Returns the largest EState index");
  m.attr("_CalcMaxEStateIndex_version") =
      RDKit::Descriptors::MaxEStateIndexVersion;
  m.def("CalcMinEStateIndex", RDKit::Descriptors::calcMinEStateIndex, "mol"_a,
        "Returns the smallest EState index");
  m.attr("_CalcMinEStateIndex_version") =
      RDKit::Descriptors::MinEStateIndexVersion;
  m.def("CalcMaxAbsEStateIndex", RDKit::Descriptors::calcMaxAbsEStateIndex,
        "mol"_a, "Returns the largest absolute EState index");
  m.attr("_CalcMaxAbsEStateIndex_version") =
      RDKit::Descriptors::MaxAbsEStateIndexVersion;
  m.def("CalcMinAbsEStateIndex", RDKit::Descriptors::calcMinAbsEStateIndex,
        "mol"_a, "Returns the smallest absolute EState index");
  m.attr("_CalcMinAbsEStateIndex_version") =
      RDKit::Descriptors::MinAbsEStateIndexVersion;
  m.def("CalcEState_VSA", CalcEState_VSAHelper, "mol"_a, "bins"_a = nb::none(),
        "Returns the EState_VSA descriptors: the VSA contributions of the "
        "atoms binned by EState index (bins defaults to the EState_VSA bins)");
  m.attr("_CalcEState_VSA_version") = RDKit::Descriptors::EState_VSAVersion;
  m.def("CalcVSA_EState", CalcVSA_EStateHelper, "mol"_a, "bins"_a = nb::none(),
        "Returns the VSA_EState descriptors: the EState indices of the atoms "
        "binned by VSA contribution (bins defaults to the VSA_EState bins)");
  m.attr("_CalcVSA_EState_version") = RDKit::Descriptors::VSA_EStateVersion;

  m.def("CalcChi0", RDKit::Descriptors::calcChi0, "mol"_a,
        "From equations (1),(9) and (10) of Rev. Comp. Chem. vol 2, 367-422, "
        "(1991)");
  m.attr("_CalcChi0_version") = RDKit::Descriptors::chi0Version;
  m.def("CalcChi1", RDKit::Descriptors::calcChi1, "mol"_a,
        "From equations (1),(11) and (12) of Rev. Comp. Chem. vol 2, "
        "367-422, (1991)");
  m.attr("_CalcChi1_version") = RDKit::Descriptors::chi1Version;
  m.def(
      "CalcBalabanJ",
      [](const RDKit::ROMol &mol, const std::optional<DistMatArray> &dMat) {
        return RDKit::Descriptors::calcBalabanJ(mol, distMatData(mol, dMat));
      },
      "mol"_a, "dMat"_a = nb::none(),
      "Returns Balaban's J value (Chem. Phys. Lett. vol 89, 399-404, "
      "(1982)). dMat is an optional (nAtoms, nAtoms) distance matrix to use "
      "instead of the bond-order weighted one");
  m.attr("_CalcBalabanJ_version") = RDKit::Descriptors::balabanJVersion;
  m.def("CalcBalabanJUnweighted", RDKit::Descriptors::calcBalabanJUnweighted,
        "mol"_a,
        "Returns Balaban's J value (Chem. Phys. Lett. vol 89, 399-404, "
        "(1982)). using an unweighted bond matrix");
  m.attr("_CalcBalabanJUnweighted_version") =
      RDKit::Descriptors::balabanJUnweightedVersion;
  m.def(
      "CalcBertzCT",
      [](const RDKit::ROMol &mol, unsigned int cutoff,
         const std::optional<DistMatArray> &dMat) {
        return RDKit::Descriptors::calcBertzCT(mol, cutoff,
                                               distMatData(mol, dMat));
      },
      "mol"_a, "cutoff"_a = 100, "dMat"_a = nb::none(),
      "Returns Bertz's complexity index (J. Am. Chem. Soc., vol 103, "
      "3599-3601 (1981)). dMat is an optional (nAtoms, nAtoms) distance "
      "matrix used to assign the symmetry classes instead of the bond-order "
      "weighted one");
  m.attr("_CalcBertzCT_version") = RDKit::Descriptors::bertzCTVersion;
#ifdef RDK_HAS_EIGEN3
  m.def(
      "CalcIpc",
      [](const RDKit::ROMol &mol, bool avg,
         const std::optional<DistMatArray> &dMat) {
        return RDKit::Descriptors::calcIpc(mol, avg, distMatData(mol, dMat));
      },
      "mol"_a, "avg"_a = false, "dMat"_a = nb::none(),
      "Returns the information content of the coefficients of the "
      "characteristic polynomial of the adjacency matrix (Eq 6 of Bonchev "
      "& Trinajstic, J. Chem. Phys. vol 67, 4517-4533 (1977)); with avg, "
      "divided by the total population. dMat is an optional (nAtoms, "
      "nAtoms) distance matrix; the adjacency matrix is taken from its "
      "entries equal to 1");
  m.attr("_CalcIpc_version") = RDKit::Descriptors::ipcVersion;
  m.def(
      "CalcAvgIpc",
      [](const RDKit::ROMol &mol, const std::optional<DistMatArray> &dMat) {
        return RDKit::Descriptors::calcAvgIpc(mol, distMatData(mol, dMat));
      },
      "mol"_a, "dMat"_a = nb::none(),
      "Returns the average information content (Eq 7 of Bonchev & "
      "Trinajstic). dMat is as for CalcIpc");
  m.attr("_CalcAvgIpc_version") = RDKit::Descriptors::avgIpcVersion;
#endif
  
  m.def("CalcHeavyAtomMolWt", RDKit::Descriptors::calcHeavyAtomMolWt, "mol"_a,
        "Returns the average molecular weight ignoring hydrogens");
  m.attr("_CalcHeavyAtomMolWt_version") =
      RDKit::Descriptors::HeavyAtomMolWtVersion;
  m.def("CalcNumValenceElectrons", RDKit::Descriptors::calcNumValenceElectrons,
        "mol"_a, "Returns the number of valence electrons");
  m.attr("_CalcNumValenceElectrons_version") =
      RDKit::Descriptors::NumValenceElectronsVersion;
  m.def("CalcNumRadicalElectrons", RDKit::Descriptors::calcNumRadicalElectrons,
        "mol"_a, "Returns the number of radical electrons");
  m.attr("_CalcNumRadicalElectrons_version") =
      RDKit::Descriptors::NumRadicalElectronsVersion;

  nb::class_<RDKit::Descriptors::PartialCharges>(m, "PartialCharges",
						 "Computes max and min of Gasteiger partial charges and absolute partial charges")
    .def(nb::init<>())
    
    .def_ro("maxPartialCharge", &RDKit::Descriptors::PartialCharges::maxPartialCharge,
	    "Maximum partial charge")
    .def_ro("minPartialCharge", &RDKit::Descriptors::PartialCharges::minPartialCharge,
	    "Minimum partial charge")
    .def_ro("maxAbsPartialCharge", &RDKit::Descriptors::PartialCharges::maxAbsPartialCharge,
	    "Maximum Absolute partial charge")
    .def_ro("minAbsPartialCharge", &RDKit::Descriptors::PartialCharges::minAbsPartialCharge,
	    "Minimum Absolute partial charge")
    ;

  m.def("CalcPartialCharges", RDKit::Descriptors::calcPartialCharges,
	"mol"_a,
	"Returns Computes max and min of Gasteiger partial charges and absolute partial charges"
	"molecule with no atoms return -500 for max and 500 for minimum charges");

  m.def("CalcMaxPartialCharge", RDKit::Descriptors::calcMaxPartialCharge,
        "mol"_a,
        "Returns the largest Gasteiger partial charge (-500 for a molecule "
        "with no atoms)");
  m.attr("_CalcMaxPartialCharge_version") =
      RDKit::Descriptors::MaxPartialChargeVersion;
  m.def("CalcMinPartialCharge", RDKit::Descriptors::calcMinPartialCharge,
        "mol"_a,
        "Returns the smallest Gasteiger partial charge (500 for a molecule "
        "with no atoms)");
  m.attr("_CalcMinPartialCharge_version") =
      RDKit::Descriptors::MinPartialChargeVersion;
  m.def("CalcMaxAbsPartialCharge", RDKit::Descriptors::calcMaxAbsPartialCharge,
        "mol"_a, "Returns the largest absolute Gasteiger partial charge");
  m.attr("_CalcMaxAbsPartialCharge_version") =
      RDKit::Descriptors::MaxAbsPartialChargeVersion;
  m.def("CalcMinAbsPartialCharge", RDKit::Descriptors::calcMinAbsPartialCharge,
        "mol"_a, "Returns the smallest absolute Gasteiger partial charge");
  m.attr("_CalcMinAbsPartialCharge_version") =
      RDKit::Descriptors::MinAbsPartialChargeVersion;
  m.def("CalcFpDensityMorgan", RDKit::Descriptors::calcFpDensityMorgan, "mol"_a,
        "radius"_a,
        "Returns the number of distinct Morgan count fingerprint elements of "
        "the given radius per heavy atom");
  m.attr("_CalcFpDensityMorgan_version") =
      RDKit::Descriptors::FpDensityMorganVersion;

  m.def(
      "GetFragmentDescriptorNames",
      []() {
        return nb::tuple(
            nb::cast(RDKit::Descriptors::getFragmentDescriptorNames()));
      },
      "Returns the names of the fragment descriptors (fr_*), in the order "
      "used by CalcFragmentDescriptors");
  m.def(
      "GetFragmentDescriptorSmarts",
      []() {
        return nb::tuple(
            nb::cast(RDKit::Descriptors::getFragmentDescriptorSmarts()));
      },
      "Returns the SMARTS of the fragment descriptors, in the order of "
      "GetFragmentDescriptorNames");
  m.def(
      "GetFragmentDescriptorDescriptions",
      []() {
        return nb::tuple(
            nb::cast(RDKit::Descriptors::getFragmentDescriptorDescriptions()));
      },
      "Returns the descriptions of the fragment descriptors, in the order of "
      "GetFragmentDescriptorNames");
  m.def("CalcFragmentDescriptors", RDKit::Descriptors::calcFragmentDescriptors,
        "mol"_a, "countUnique"_a = true,
        "Returns the number of matches of each fragment pattern, in the "
        "order of GetFragmentDescriptorNames. Only unique matches are "
        "counted unless countUnique is false");
  m.def("CalcFragmentDescriptor", RDKit::Descriptors::calcFragmentDescriptor,
        "mol"_a, "name"_a, "countUnique"_a = true,
        "Returns the number of matches of one fragment pattern, e.g. "
        "'fr_benzene'. Only unique matches are counted unless countUnique "
        "is false");
  m.attr("_CalcFragmentDescriptors_version") =
      RDKit::Descriptors::FragmentDescriptorsVersion;

  m.def(
      "CalcQEDProperties",
      [](const RDKit::ROMol &mol) {
        return QEDPropertiesToTuple(RDKit::Descriptors::calcQEDProperties(mol));
      },
      "mol"_a,
      "Returns the properties used by QED: (MW, ALOGP, HBA, HBD, PSA, ROTB, "
      "AROM, ALERTS)");
  m.def("CalcQED", CalcQEDHelper, "mol"_a, "weights"_a = nb::none(),
        "qedProperties"_a = nb::none(),
        "Returns the QED (quantitative estimate of drug-likeness) of a "
        "molecule. weights (8 values, in the order of CalcQEDProperties) "
        "defaults to the mean weights; if qedProperties is given it is used "
        "instead of calculating the properties of mol");
  m.attr("_CalcQED_version") = RDKit::Descriptors::QEDVersion;

  m.def("CalcSPS", RDKit::Descriptors::calcSPS, "mol"_a, "normalize"_a = true,
        "Returns the spacial score (SPS) of a molecule, normalized by the "
        "number of heavy atoms unless normalize is false");
  m.attr("_CalcSPS_version") = RDKit::Descriptors::SPSVersion;

#ifdef RDK_HAS_EIGEN3
  m.attr("_BCUT2D_version") = RDKit::Descriptors::BCUT2DVersion;
  // exposes NumRotatableBondsOptions enum
  nb::enum_<RDKit::Descriptors::BCUTOptions>(
      m, "BCUTOptions",
      R"DOC(Options for generating BCUT descriptors.
BURDEN_MATRIX is the original, PERLMAN_MATRIX is from the Perlman paper)DOC")
      .value("PERLMAN_MATRIX", RDKit::Descriptors::BCUTOptions::PERLMAN_MATRIX)
      .value("BURDEN_MATRIX", RDKit::Descriptors::BCUTOptions::BURDEN_MATRIX);

  m.def(
      "BCUT2D", BCUT, "mol"_a, "opts"_a=RDKit::Descriptors::BCUTOptions(),
      R"DOC(Implements BCUT descriptors From J. Chem. Inf. Comput. Sci., Vol. 39, No. 1, 1999
Diagonal elements are (currently) atomic mass, gasteiger charge,
crippen logP and crippen MRReturns the 2D BCUT2D descriptors vector as described in
returns [mass eigen value high, mass eigen value low,
         gasteiger charge eigenvalue high, gasteiger charge low,
         crippen lowgp  eigenvalue high, crippen lowgp  low,
         crippen mr eigenvalue high, crippen mr low])DOC");

  m.def(
      "BCUT2D", BCUT2D_list, "mol"_a, "atom_props"_a,
      "opts"_a=RDKit::Descriptors::BCUTOptions(),
      R"DOC(Returns a 2D BCUT (eigen value hi, eigenvalue low) given the molecule
and the specified atom props
 atom_props must be a list or tuple of floats equal in
size to the number of atoms in mol)DOC");

  m.def(
      "BCUT2D", BCUT2D_tuple, "mol"_a, "atom_props"_a,
      "opts"_a=RDKit::Descriptors::BCUTOptions(),
      R"DOC(Returns a 2D BCUT (eigen value hi, eigenvalue low) given the molecule
and the specified atom props
 atom_props must be a list or tuple of floats equal in
size to the number of atoms in mol)DOC");

  m.def("BCUT2D", BCUT_atomprops, "mol"_a, "atom_propname"_a,
	"opts"_a=RDKit::Descriptors::BCUTOptions(),
        R"DOC(Returns a 2D BCUT (eigen value high, eigen value low) given the
molecule and the specified atom prop name
atom_propname must exist on each atom and be convertible to a float)DOC");
#endif

  m.def("CalcOxidationNumbers", RDKit::Descriptors::calcOxidationNumbers,
        "mol"_a,
        "Adds the oxidation number/state to the atoms of a molecule as"
        " property OxidationNumber on each atom.  Use Pauling"
        " electronegativities."
        "  This is experimental code, still under development.");

  m.def("HasOsmordredSupport", []() {
#ifdef RDK_BUILD_OSMORDRED_SUPPORT
    return true;
#else
    return false;
#endif
  },
        "Returns True if the RDKit is compiled with osmordred support, False "
        "otherwise.\nIf False, none of the osmordred functions are available.");

#ifdef RDK_BUILD_OSMORDRED_SUPPORT
  // Osmordred descriptors
  m.def("CalcABCIndex", RDKit::Descriptors::Osmordred::calcABCIndex, "mol"_a,
        "CalcABCIndex function\n");
  m.def("CalcAcidBase", RDKit::Descriptors::Osmordred::calcAcidBase, "mol"_a,
        "CalcAcidBase function\n");
  m.def("CalcAromatic", RDKit::Descriptors::Osmordred::calcAromatic, "mol"_a,
        "CalcAromatic function\n");
  m.def("CalcAtomCount", RDKit::Descriptors::Osmordred::calcAtomCounts, "mol"_a,
        "CalcAtomCounts function\n");
  m.def("CalcBondCount", RDKit::Descriptors::Osmordred::calcBondCounts, "mol"_a,
        "CalcBondCounts function\n");
  m.def("CalcVertexAdjacencyInformation", RDKit::Descriptors::Osmordred::calcVertexAdjacencyInformation, "mol"_a,
        "CalcVertexAdjacencyInformation function\n");
  m.def("CalcWeight", RDKit::Descriptors::Osmordred::calcWeight, "mol"_a,
        "CalcWeight function\n");
  m.def("CalcWienerIndex", RDKit::Descriptors::Osmordred::calcWienerIndex, "mol"_a,
        "CalcWienerIndex function\n");
  m.def("CalcVdwVolumeABC", RDKit::Descriptors::Osmordred::calcVdwVolumeABC, "mol"_a,
        "CalcVdwVolumeABC function\n");
  m.def("CalcTopoPSA", RDKit::Descriptors::Osmordred::calcTopoPSA, "mol"_a,
        "CalcTopoPSA function\n");
  m.def("CalcSLogP", RDKit::Descriptors::Osmordred::calcSLogP, "mol"_a,
        "CalcSLogP function\n");
  m.def("CalcHydrogenBond", RDKit::Descriptors::Osmordred::calcHydrogenBond, "mol"_a,
        "CalcHydrogenBond function\n");
  m.def("CalcLogS", RDKit::Descriptors::Osmordred::calcLogS, "mol"_a,
        "CalcLogS function\n");
  m.def("CalcLipinski", RDKit::Descriptors::Osmordred::calcLipinskiGhose, "mol"_a,
        "CalcLipinskiGhose function\n");
  m.def("CalcMcGowanVolume", RDKit::Descriptors::Osmordred::calcMcGowanVolume, "mol"_a,
        "CalcMcGowanVolume function\n");
  m.def("CalcPolarizability", RDKit::Descriptors::Osmordred::calcPolarizability, "mol"_a,
        "CalcPolarizability function\n");
  m.def("CalcRotatableBond", RDKit::Descriptors::Osmordred::calcRotatableBond, "mol"_a,
        "CalcRotatableBond function\n");
  m.def("CalcFragmentComplexity", RDKit::Descriptors::Osmordred::calcFragmentComplexity, "mol"_a,
        "CalcFragmentComplexity function\n");
  m.def("CalcConstitutional", RDKit::Descriptors::Osmordred::calcConstitutional, "mol"_a,
        "CalcConstitutional function\n");
  m.def("CalcTopologicalIndex", RDKit::Descriptors::Osmordred::calcTopologicalIndex, "mol"_a,
        "CalcTopologicalIndex function\n");
  m.def("CalcDetourMatrixEigen", RDKit::Descriptors::Osmordred::calcDetourMatrixDescs, "mol"_a,
        "CalcDetourMatrixDescs function\n");
  m.def("CalcDetourMatrix", RDKit::Descriptors::Osmordred::calcDetourMatrixDescsL, "mol"_a,
        "CalcDetourMatrixDescsL function\n");
  m.def("CalcDistanceMatrixEigen", RDKit::Descriptors::Osmordred::calcDistMatrixDescs, "mol"_a,
        "CalcDistMatrixDescs function\n");
  m.def("CalcDistanceMatrix", RDKit::Descriptors::Osmordred::calcDistMatrixDescsL, "mol"_a,
        "CalcDistMatrixDescsL function\n");
  m.def("CalcAdjacencyMatrixEigen", RDKit::Descriptors::Osmordred::calcAdjMatrixDescs, "mol"_a,
        "CalcAdjMatrixDescs function\n");
  m.def("CalcAdjacencyMatrix", RDKit::Descriptors::Osmordred::calcAdjMatrixDescsL, "mol"_a,
        "CalcAdjMatrixDescsL function\n");
  m.def("CalcCarbonTypes", RDKit::Descriptors::Osmordred::calcCarbonTypes, "mol"_a,
        "CalcCarbonTypes function\n");
  m.def("CalcEccentricConnectivityIndex", RDKit::Descriptors::Osmordred::calcEccentricConnectivityIndex, "mol"_a,
        "CalcEccentricConnectivityIndex function\n");
  m.def("CalcBaryszMatrix", RDKit::Descriptors::Osmordred::calcBaryszMatrixDescsL, "mol"_a,
        "CalcBaryszMatrixDescsL function\n");
  m.def("CalcBaryszMatrixEigen", RDKit::Descriptors::Osmordred::calcBaryszMatrixDescs, "mol"_a,
        "CalcBaryszMatrixDescs function\n");
  m.def("CalcZagrebIndex", RDKit::Descriptors::Osmordred::calcZagrebIndex, "mol"_a,
        "CalcZagrebIndex function\n");
  m.def("CalcMoeType", RDKit::Descriptors::Osmordred::calcMoeType, "mol"_a,
        "CalcMoeType function\n");
  m.def("CalcMolecularDistanceEdge", RDKit::Descriptors::Osmordred::calcMolecularDistanceEdgeDescs, "mol"_a,
        "CalcMolecularDistanceEdgeDescs function\n");
  m.def("CalcEState", RDKit::Descriptors::Osmordred::calcEStateDescs, "mol"_a,
        "extended"_a = false, "CalcEStateDescs function\n");
  m.def("CalcWalkCount", RDKit::Descriptors::Osmordred::calcWalkCounts, "mol"_a,
        "CalcWalkCounts function\n");
  m.def("CalcTopologicalCharge", RDKit::Descriptors::Osmordred::calcTopologicalChargeDescs, "mol"_a,
        "CalcTopologicalChargeDescs function\n");
  m.def("CalcChi", RDKit::Descriptors::Osmordred::calcAllChiDescriptors, "mol"_a,
        "CalcAllChiDescriptors function\n");
  m.def("CalcPathCount", RDKit::Descriptors::Osmordred::calcPathCount, "mol"_a,
        "CalcPathCount function\n");
  m.def("CalcKappaShapeIndex", RDKit::Descriptors::Osmordred::calcKappaShapeIndex, "mol"_a,
        "CalcKappaShapeIndex function\n");
  m.def("CalcRingDescriptors", RDKit::Descriptors::Osmordred::calcRingDescriptors, "mol"_a,
        "CalcRingCount function\n");
  m.def("CalcMolecularId", RDKit::Descriptors::Osmordred::calcMolecularId, "mol"_a,
        "CalcMolecularId function\n");
  m.def("CalcBCUT", RDKit::Descriptors::Osmordred::calcBCUTs, "mol"_a,
        "CalcBCUTs function\n");
  m.def("CalcAutocorrelation", RDKit::Descriptors::Osmordred::calcAutoCorrelation, "mol"_a,
        "CalcAutoCorrelation function\n");
  m.def("CalcFramework", RDKit::Descriptors::Osmordred::calcFramework, "mol"_a,
        "CalcFramework function\n");
  m.def("CalcExtendedTopochemicalAtom", RDKit::Descriptors::Osmordred::calcExtendedTopochemicalAtom, "mol"_a,
        "CalcExtendedTopochemicalAtom function\n");
  m.def("CalcChipath", RDKit::Descriptors::Osmordred::calcChipath, "mol"_a,
        "CalcChipath function\n");
  m.def("CalcChichain", RDKit::Descriptors::Osmordred::calcChichain, "mol"_a,
        "CalcChichain function\n");
  m.def("CalcChicluster", RDKit::Descriptors::Osmordred::calcChicluster, "mol"_a,
        "CalcChicluster function\n");
  m.def("CalcChipathcluster", RDKit::Descriptors::Osmordred::calcChipathcluster, "mol"_a,
        "CalcChipathcluster function\n");
  m.def("CalcAcidicGroupCount", RDKit::Descriptors::Osmordred::calcAcidicGroupCount, "mol"_a,
        "CalcAcidicGroupCount function\n");
  m.def("CalcBasicGroupCount", RDKit::Descriptors::Osmordred::calcBasicGroupCount, "mol"_a,
        "CalcBasicGroupCount function\n");
  m.def("CalcCountAromaticAtoms", RDKit::Descriptors::Osmordred::countAromaticAtoms, "mol"_a,
        "CalcCountAromaticAtoms function");
  m.def("CalcCountAromaticBonds", RDKit::Descriptors::Osmordred::countAromaticBonds, "mol"_a,
        "CalcCountAromaticBonds function");
  m.def("CalcBEState", RDKit::Descriptors::Osmordred::calcBEStateDescs, "mol"_a,
        "CalcBEStateDescs function\n");
  m.def("CalcHEState", RDKit::Descriptors::Osmordred::calcHEStateDescs, "mol"_a,
        "CalcHEStateDescs function\n");
  m.def("CalcAlphaKappaShapeIndex", RDKit::Descriptors::Osmordred::calcAlphaKappaShapeIndex, "mol"_a,
        "CalcAlphaKappaShapeIndex function\n");
  m.def("CalcAbrahams", RDKit::Descriptors::Osmordred::calcAbrahams, "mol"_a,
        "CalcAbrahams function\n");
  m.def("CalcPol", RDKit::Descriptors::Osmordred::calcPol, "mol"_a,
        "CalcPol function\n");
  m.def("CalcMR", RDKit::Descriptors::Osmordred::calcMR, "mol"_a,
        "CalcMR function\n");
  m.def("CalcFlexibility", RDKit::Descriptors::Osmordred::calcFlexibility, "mol"_a,
        "CalcFlexibility function\n");
  m.def("CalcSchultz", RDKit::Descriptors::Osmordred::calcSchultz, "mol"_a,
        "CalcSchultz function\n");
  m.def("CalcRNCGRPCG", RDKit::Descriptors::Osmordred::calcRNCG_RPCG, "mol"_a,
        "CalcRNCG_RPCG function\n");
  m.def("CalcAZV", RDKit::Descriptors::Osmordred::calcAZV, "mol"_a,
        "CalcAZV function\n");
  m.def("CalcASV", RDKit::Descriptors::Osmordred::calcASV, "mol"_a,
        "CalcASV function\n");
  m.def("CalcDSV", RDKit::Descriptors::Osmordred::calcDSV, "mol"_a,
        "CalcDSV function\n");
  m.def("CalcAZS", RDKit::Descriptors::Osmordred::calcAZS, "mol"_a,
        "CalcAZS function\n");
  m.def("CalcASZ", RDKit::Descriptors::Osmordred::calcASZ, "mol"_a,
        "CalcASZ function\n");
  m.def("CalcDN2S", RDKit::Descriptors::Osmordred::calcDN2S, "mol"_a,
        "CalcDN2S function\n");
  m.def("CalcDN2I", RDKit::Descriptors::Osmordred::calcDN2I, "mol"_a,
        "CalcDN2I function\n");
  m.def("CalcASI", RDKit::Descriptors::Osmordred::calcASI, "mol"_a,
        "CalcASI function\n");
  m.def("CalcDSI", RDKit::Descriptors::Osmordred::calcDSI, "mol"_a,
        "CalcDSI function\n");
  m.def("CalcASN", RDKit::Descriptors::Osmordred::calcASN, "mol"_a,
        "CalcASN function\n");
  m.def("CalcDSN", RDKit::Descriptors::Osmordred::calcDSN, "mol"_a,
        "CalcDSN function\n");
  m.def("CalcDN2N", RDKit::Descriptors::Osmordred::calcDN2N, "mol"_a,
        "CalcDN2N function\n");
  m.def("CalcANS", RDKit::Descriptors::Osmordred::calcANS, "mol"_a,
        "CalcANS function\n");
  m.def("CalcANV", RDKit::Descriptors::Osmordred::calcANV, "mol"_a,
        "CalcANV function\n");
  m.def("CalcAZN", RDKit::Descriptors::Osmordred::calcAZN, "mol"_a,
        "CalcAZN function\n");
  m.def("CalcANZ", RDKit::Descriptors::Osmordred::calcANZ, "mol"_a,
        "CalcANZ function\n");
  m.def("CalcANI", RDKit::Descriptors::Osmordred::calcANI, "mol"_a,
        "CalcANI function\n");
  m.def("CalcDSZ", RDKit::Descriptors::Osmordred::calcDSZ, "mol"_a,
        "CalcDSZ function\n");
  m.def("CalcANN", RDKit::Descriptors::Osmordred::calcANN, "mol"_a,
        "CalcANN function\n");
  m.def("CalcDN2Z", RDKit::Descriptors::Osmordred::calcDN2Z, "mol"_a,
        "CalcDN2Z function\n");
  m.def("CalcANMat", RDKit::Descriptors::Osmordred::calcANMat, "mol"_a,
        "CalcANMat function\n");
  m.def("CalcAZMat", RDKit::Descriptors::Osmordred::calcAZMat, "mol"_a,
        "CalcAZMat function\n");
  m.def("CalcASMat", RDKit::Descriptors::Osmordred::calcASMat, "mol"_a,
        "CalcASMat function\n");
  m.def("CalcDSMat", RDKit::Descriptors::Osmordred::calcDSMat, "mol"_a,
        "CalcDSMat function\n");
  m.def("CalcDN2Mat", RDKit::Descriptors::Osmordred::calcDN2Mat, "mol"_a,
        "CalcDN2Mat function\n");
  m.def("CalcFrags", RDKit::Descriptors::Osmordred::calcFrags, "mol"_a,
        "CalcFrags function\n");
  m.def("CalcAddFeatures", RDKit::Descriptors::Osmordred::calcAddFeatures, "mol"_a,
        "CalcAddFeatures function\n");

  nb::enum_<RDKit::Descriptors::Osmordred::ICKeyFlavor>(
      m, "ICKeyFlavor",
      "Which equivalence key the InformationContent descriptors use.\n"
      "  BASAK    - the NATIVE criterion: what Basak defined and what his own "
      "software POLLY computes (88.0% of 2466 reference values). Default.\n"
      "  EXTENDED - the native key plus neighbour degree, added for mordred "
      "parity. Native in neither direction: 66.1%, worse than BASAK, and "
      "still not mordred. Kept for reproducing older osmordred numbers.\n"
      "  MORDRED  - the ENFORCED criterion: mordred's later reinterpretation, "
      "a stricter atom-identity rule Basak did not specify and POLLY does not "
      "produce (49.8%).\n"
      "v2's key was markedly closer to Basak than mordred is. MORDRED is a "
      "different algorithm, not a key tweak: it kekulizes and compares "
      "root-to-leaf path codes, so it is the slow path. Use it to reproduce "
      "mordred, not for speed.")
      .value("BASAK", RDKit::Descriptors::Osmordred::ICKeyFlavor::BASAK)
      .value("EXTENDED", RDKit::Descriptors::Osmordred::ICKeyFlavor::EXTENDED)
      .value("MORDRED", RDKit::Descriptors::Osmordred::ICKeyFlavor::MORDRED);

  nb::enum_<RDKit::Descriptors::Osmordred::ICAromaticHandling>(
      m, "ICAromaticHandling",
      "How aromatic bonds are encoded in the equivalence key.\n"
      "  DISTINCT  - aromatic bonds get their own code (88.0%, default)\n"
      "  KEKULIZED - kekulize first, integer bond orders (82.9%)")
      .value("DISTINCT",
             RDKit::Descriptors::Osmordred::ICAromaticHandling::DISTINCT)
      .value("KEKULIZED",
             RDKit::Descriptors::Osmordred::ICAromaticHandling::KEKULIZED);

  nb::enum_<RDKit::Descriptors::Osmordred::ICVertexLabel>(
      m, "ICVertexLabel",
      "Which per-atom label the equivalence key is built from.\n"
      "  DEGREE  - graph degree in the hydrogen-filled graph (88.0%, "
      "default)\n"
      "  VALENCY - Basak's (element, valency) as written in the 1983 paper "
      "(87.8%).\n"
      "With this key the two are near-equivalent; DEGREE is the default "
      "because it is marginally ahead and is the existing behaviour.")
      .value("DEGREE", RDKit::Descriptors::Osmordred::ICVertexLabel::DEGREE)
      .value("VALENCY", RDKit::Descriptors::Osmordred::ICVertexLabel::VALENCY);

  nb::class_<RDKit::Descriptors::Osmordred::InformationContentOptions>(
      m, "InformationContentOptions",
      "Options for CalcInformationContent. Default-constructed, this "
      "reproduces Basak/POLLY as closely as osmordred currently can.\n\n"
      "Residual disagreement is concentrated where RDKit's graph breaks a "
      "symmetry the molecule has: plain molecules 92.3%, tautomer-ambiguous "
      "88.2%, resonance-asymmetric (nitro/carboxylate/sulfonate) 33.3%. "
      "RDKit writes nitro as [N+](=O)[O-], so its two equivalent oxygens get "
      "different keys. equalizeDelocalizedBonds is a partial mitigation "
      "(33.3% -> 40.3%); it is off by default because it does not close the "
      "gap and it changes the descriptor's meaning.")
      .def(nb::init<>())
      .def_rw("keyFlavor", &RDKit::Descriptors::Osmordred::
                               InformationContentOptions::keyFlavor)
      .def_rw("aromaticHandling", &RDKit::Descriptors::Osmordred::
                                      InformationContentOptions::aromaticHandling)
      .def_rw("vertexLabel", &RDKit::Descriptors::Osmordred::
                                 InformationContentOptions::vertexLabel)
      .def_rw("equalizeDelocalizedBonds",
              &RDKit::Descriptors::Osmordred::InformationContentOptions::
                  equalizeDelocalizedBonds)
      .def_rw("maxradius", &RDKit::Descriptors::Osmordred::
                               InformationContentOptions::maxradius);

  m.def("CalcInformationContent",
        RDKit::Descriptors::Osmordred::calcInformationContent, "mol"_a,
        "opts"_a = RDKit::Descriptors::Osmordred::InformationContentOptions(),
        "Basak neighbourhood-complexity indices. Returns 7*(opts.maxradius+1) "
        "values: IC, TIC, SIC, BIC, CIC, MIC, ZMIC, each r=0..opts.maxradius.\n");

  nb::class_<RDKit::Descriptors::Osmordred::OsmordredOptions>(
      m, "OsmordredOptions", "Osmordred calculation options.")
      .def(nb::init<>())
      .def_rw("icOptions",
              &RDKit::Descriptors::Osmordred::OsmordredOptions::icOptions,
              "Options for calculating information content.")
      .def_rw("timeout",
              &RDKit::Descriptors::Osmordred::OsmordredOptions::timeout,
              "Per molecule limit for calculation. Note, if a single "
              "descriptor takes longer than timeout, that individual "
              "calculation will not be halted.")
      .def("IsValid", &RDKit::Descriptors::Osmordred::OsmordredOptions::isValid,
           "Return whether the options can be used to calculate the full "
           "osmordred descriptor set (icOptions.maxradius must be 5).");

  nb::class_<RDKit::Descriptors::Osmordred::OsmordredProperties,
             RDKit::Descriptors::Properties>(
      m, "OsmordredProperties",
      R"DOC(Computes the full osmordred descriptor set as a Properties object.

Property names are in GetOsmordredDescriptorNames() order. A molecule that
fails, or that takes longer than the time limit, gives a row of NaN.
The time limit starts at opts.timeout and can be changed with SetTimeout().

props = rdMolDescriptors.OsmordredProperties()
values = props.ComputeProperties(mol)
matrix = props.ComputeProperties(mols, numThreads=4))DOC")
      .def(nb::init<const RDKit::Descriptors::Osmordred::OsmordredOptions &>(),
           "opts"_a = RDKit::Descriptors::Osmordred::OsmordredOptions())
      .def("GetOptions",
           &RDKit::Descriptors::Osmordred::OsmordredProperties::getOptions,
           nb::rv_policy::copy,
           "Return a copy of the osmordred options used for computation");

  m.attr("_OsmordredVersion") = RDKit::Descriptors::Osmordred::osmordredVersion;

  m.def("CalcOsmordred",
        nb::overload_cast<const RDKit::ROMol &,
                          const RDKit::Descriptors::Osmordred::OsmordredOptions
                              &>(RDKit::Descriptors::Osmordred::calcOsmordred),
        "mol"_a, "opts"_a = RDKit::Descriptors::Osmordred::OsmordredOptions(),
        nb::call_guard<nb::gil_scoped_release>(),
        "Compute Osmordred descriptors with timeout protection (default 60 "
        "seconds).\n"
        "Returns a vector of NaN if computation exceeds the timeout.\n");

  m.def("CalcOsmordred", &calcOsmordredBatchHelper, "mols"_a, "n_jobs"_a = 0,
        "opts"_a = RDKit::Descriptors::Osmordred::OsmordredOptions(),
        "BATCH: Compute all Osmordred descriptors for multiple molecules (or "
        "smiles) in parallel.\n"
        "Each molecule is subject to opts.timeout - returns NaN if exceeded.\n"
        "Returns a list of descriptor lists (one per molecule).\n");

  m.def("GetOsmordredDescriptorNames",
        RDKit::Descriptors::Osmordred::getOsmordredDescriptorNames,
        "Get descriptor names in the same order as CalcOsmordred returns "
        "values.\n");
  m.def("GetNumOsmordredDescriptors",
        RDKit::Descriptors::Osmordred::getNumOsmordredDescriptors,
        "Return the number of values CalcOsmordred returns.\n");
#endif  // RDK_BUILD_OSMORDRED_SUPPORT
}
