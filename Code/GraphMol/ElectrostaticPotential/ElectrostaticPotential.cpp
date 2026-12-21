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

#include <algorithm>
#include <cmath>
#include <string>
#include <execution>

namespace RDKit {
namespace ElectrostaticPotential {

namespace {
// CODATA 2018 values, https://physics.nist.gov/cuu/Constants/
constexpr double bohrInAngstrom = 0.529177210903;

struct ChargeSite {
  double x;
  double y;
  double z;
  double q;
};
}  // namespace

std::vector<double> computeESP(const ROMol &mol,
                               const std::vector<double> &charges,
                               const std::vector<RDGeom::Point3D> &points,
                               int confId) {
  if (charges.size() != mol.getNumAtoms()) {
    throw ValueErrorException("number of charges (" +
                              std::to_string(charges.size()) +
                              ") does not match the number of atoms (" +
                              std::to_string(mol.getNumAtoms()) + ")");
  }
  constexpr double prefactor = bohrInAngstrom;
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
  // note that this can be easily, and effectively, parallelized using
  // std::execution::par
  std::transform(points.begin(), points.end(), res.begin(),
                 [&sites, prefactor](const auto &pt) {
                   double v = 0.0;
                   for (const auto &site : sites) {
                     const double dx = pt.x - site.x;
                     const double dy = pt.y - site.y;
                     const double dz = pt.z - site.z;
                     v += site.q / std::sqrt(dx * dx + dy * dy + dz * dz);
                   }
                   return prefactor * v;
                 });
  return res;
}

}  // namespace ElectrostaticPotential
}  // namespace RDKit
