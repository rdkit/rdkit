//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include <RDBoost/Wrap_nb.h>
#include <GraphMol/GraphMol.h>
#include <GraphMol/ElectrostaticPotential/ElectrostaticPotential.h>
#include <Geometry/point.h>

#include <cstring>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;
using namespace RDKit::ElectrostaticPotential;

namespace {

// points can be Point3D objects or (x, y, z) sequences, so a list of tuples
// or an Nx3 numpy array work too
std::vector<RDGeom::Point3D> pythonToPoints(const nb::object &points) {
  if (points.is_none() || !nb::isinstance<nb::sequence>(points)) {
    throw ValueErrorException("points argument must be a sequence");
  }
  std::vector<RDGeom::Point3D> res;
  res.reserve(nb::len(points));
  for (auto item : points) {
    RDGeom::Point3D pt;
    if (nb::try_cast<RDGeom::Point3D>(item, pt)) {
      res.push_back(pt);
      continue;
    }
    if (!nb::isinstance<nb::sequence>(item) || nb::len(item) != 3) {
      throw ValueErrorException(
          "all elements of points must be Point3D objects or x,y,z sequences");
    }
    auto xyz = nb::cast<nb::sequence>(item);
    res.emplace_back(nb::cast<double>(xyz[0]), nb::cast<double>(xyz[1]),
                     nb::cast<double>(xyz[2]));
  }
  return res;
}

nb::ndarray<nb::numpy, double, nb::ndim<1>> computeESPHelper(
    const RDKit::ROMol &mol, const nb::object &charges,
    const nb::object &points, int confId, ESPUnits units, int numThreads) {
  std::vector<double> chargeVect;
  pythonObjectToVect(charges, chargeVect);
  auto pts = pythonToPoints(points);
  std::vector<double> esp;
  {
    NOGIL gil;
    esp = computeESP(mol, chargeVect, pts, confId, units, numThreads);
  }
  const size_t n = esp.size();
  auto *data = new double[n];
  if (n) {
    std::memcpy(data, esp.data(), n * sizeof(double));
  }
  nb::capsule owner(data, [](void *p) noexcept {
    delete[] reinterpret_cast<double *>(p);
  });
  return nb::ndarray<nb::numpy, double, nb::ndim<1>>(data, {n}, owner);
}

}  // namespace

NB_MODULE(rdElectrostaticPotential, m) {
  m.doc() =
      "Module containing functions to compute the electrostatic potential of "
      "a molecule from atomic partial charges";

  nb::enum_<ESPUnits>(m, "ESPUnits")
      .value("AtomicUnits", ESPUnits::AtomicUnits)
      .value("KcalPerMol", ESPUnits::KcalPerMol)
      .value("Volts", ESPUnits::Volts)
      .export_values();

  m.def("ComputeESP", &computeESPHelper, "mol"_a, "charges"_a, "points"_a.none(),
        "confId"_a = -1, "units"_a = ESPUnits::AtomicUnits,
        "numThreads"_a = 1,
        R"DOC(Computes the electrostatic potential (ESP) of a molecule at a set of points.

The ESP is evaluated with Coulomb's law for the atomic point charges in vacuum:

    V(r) = 1/(4 pi eps0) * sum_i q_i / |r - R_i|

References:
  - https://en.wikipedia.org/wiki/Electric_potential#Electric_potential_due_to_a_point_charge
  - U. C. Singh, P. A. Kollman, J. Comput. Chem. 5, 129-145 (1984).
    https://doi.org/10.1002/jcc.540050204

ARGUMENTS:
  - mol: the molecule. It must have a conformer, with coordinates in Angstrom.
  - charges: the partial charges (in e), one per atom of the molecule
  - points: the points (in Angstrom) at which the ESP is evaluated. These can
    be Point3D objects or (x, y, z) sequences, e.g. an Nx3 numpy array.
  - confId: the conformer to use (defaults to -1)
  - units: the units of the results (defaults to ESPUnits.AtomicUnits,
    i.e. Hartree/e). The other options are ESPUnits.KcalPerMol (kcal/(mol e))
    and ESPUnits.Volts.
  - numThreads: the number of threads to use. Values <= 0 mean all
    available threads less abs(numThreads). (defaults to 1)

RETURNS: a numpy array with the ESP at each of the points

Atoms with a charge of exactly zero do not contribute. A point that coincides
with an atom that has a non-zero charge has an infinite potential.
)DOC");
}
