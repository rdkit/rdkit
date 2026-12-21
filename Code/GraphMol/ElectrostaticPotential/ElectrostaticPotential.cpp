//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//  Electrostatic potential of a set of atomic point charges, evaluated with
//  Coulomb's law:
//     https://en.wikipedia.org/wiki/Electric_potential#Electric_potential_due_to_a_point_charge
//  This is the point-charge model of the molecular ESP used in, e.g.:
//     U. C. Singh, P. A. Kollman, J. Comput. Chem. 5, 129-145 (1984).
//     https://doi.org/10.1002/jcc.540050204
//

#include "ElectrostaticPotential.h"

#include <GraphMol/ROMol.h>
#include <GraphMol/Conformer.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/RDThreads.h>

#include <algorithm>
#include <cmath>
#include <string>

#ifdef RDK_BUILD_THREADSAFE_SSS
#include <thread>
#endif

namespace RDKit {
namespace ElectrostaticPotential {

namespace {
// CODATA 2018 values, https://physics.nist.gov/cuu/Constants/
constexpr double bohrInAngstrom = 0.529177210903;
constexpr double hartreeInKcalPerMol = 627.5094740631;
constexpr double hartreeInEV = 27.211386245988;

// The potential is accumulated as sum(q_i / r_i) with r in Angstrom, in units
// of e/Angstrom. This returns the factor that converts that to the requested
// units: in atomic units it is 1/r_bohr = bohrInAngstrom / r_angstrom
double unitPrefactor(ESPUnits units) {
  switch (units) {
    case ESPUnits::AtomicUnits:
      return bohrInAngstrom;
    case ESPUnits::KcalPerMol:
      return bohrInAngstrom * hartreeInKcalPerMol;
    case ESPUnits::Volts:
      return bohrInAngstrom * hartreeInEV;
  }
  throw ValueErrorException("unrecognized ESP units");
}

struct ChargeSite {
  double x;
  double y;
  double z;
  double q;
};

void evaluateRange(const std::vector<ChargeSite> &sites,
                   const std::vector<RDGeom::Point3D> &points,
                   double prefactor, size_t begin, size_t end,
                   std::vector<double> &res) {
  for (auto pi = begin; pi < end; ++pi) {
    const auto &pt = points[pi];
    double v = 0.0;
    for (const auto &site : sites) {
      const double dx = pt.x - site.x;
      const double dy = pt.y - site.y;
      const double dz = pt.z - site.z;
      v += site.q / std::sqrt(dx * dx + dy * dy + dz * dz);
    }
    res[pi] = prefactor * v;
  }
}
}  // namespace

std::vector<double> computeESP(const ROMol &mol,
                               const std::vector<double> &charges,
                               const std::vector<RDGeom::Point3D> &points,
                               int confId, ESPUnits units, int numThreads) {
  if (charges.size() != mol.getNumAtoms()) {
    throw ValueErrorException(
        "number of charges (" + std::to_string(charges.size()) +
        ") does not match the number of atoms (" +
        std::to_string(mol.getNumAtoms()) + ")");
  }
  const auto prefactor = unitPrefactor(units);
  const auto &conf = mol.getConformer(confId);

  // collect the charged atoms into a compact array for the inner loop
  std::vector<ChargeSite> sites;
  sites.reserve(charges.size());
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    if (charges[i] == 0.0) {
      continue;
    }
    const auto &pos = conf.getAtomPos(i);
    sites.push_back({pos.x, pos.y, pos.z, charges[i]});
  }

  std::vector<double> res(points.size(), 0.0);
  if (points.empty()) {
    return res;
  }

  auto nThreads = static_cast<size_t>(getNumThreadsToUse(numThreads));
  nThreads = std::min(nThreads, points.size());
#ifdef RDK_BUILD_THREADSAFE_SSS
  if (nThreads > 1) {
    std::vector<std::thread> threads;
    threads.reserve(nThreads);
    const auto blockSize = (points.size() + nThreads - 1) / nThreads;
    for (size_t ti = 0; ti < nThreads; ++ti) {
      const auto begin = ti * blockSize;
      const auto end = std::min(points.size(), begin + blockSize);
      if (begin >= end) {
        break;
      }
      threads.emplace_back(evaluateRange, std::cref(sites), std::cref(points),
                           prefactor, begin, end, std::ref(res));
    }
    for (auto &thread : threads) {
      thread.join();
    }
    return res;
  }
#endif
  evaluateRange(sites, points, prefactor, 0, points.size(), res);
  return res;
}

}  // namespace ElectrostaticPotential
}  // namespace RDKit
