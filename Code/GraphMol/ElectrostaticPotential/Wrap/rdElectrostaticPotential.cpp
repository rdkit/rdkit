//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#define PY_ARRAY_UNIQUE_SYMBOL rdelectrostaticpotential_array_API
#include <RDBoost/python.h>
#include <RDBoost/boost_numpy.h>

#include <RDBoost/Wrap.h>
#include <GraphMol/GraphMol.h>
#include <RDBoost/import_array.h>

#include <GraphMol/ElectrostaticPotential/ElectrostaticPotential.h>
#include <Geometry/point.h>

#include <cstring>
#include <vector>

namespace python = boost::python;
using namespace RDKit::ElectrostaticPotential;

namespace {

// points can be Point3D objects or (x, y, z) sequences, so a list of tuples
// or an Nx3 numpy array work too
std::vector<RDGeom::Point3D> pythonToPoints(const python::object &points) {
  if (points.is_none() || !PySequence_Check(points.ptr())) {
    throw_value_error("points argument must be a sequence");
  }
  const auto n = python::len(points);
  std::vector<RDGeom::Point3D> res;
  res.reserve(n);
  for (decltype(python::len(points)) i = 0; i < n; ++i) {
    python::object item = points[i];
    python::extract<RDGeom::Point3D> asPoint(item);
    if (asPoint.check()) {
      res.push_back(asPoint());
      continue;
    }
    if (!PySequence_Check(item.ptr()) || python::len(item) != 3) {
      throw_value_error(
          "all elements of points must be Point3D objects or x,y,z sequences");
    }
    res.emplace_back(python::extract<double>(item[0])(),
                     python::extract<double>(item[1])(),
                     python::extract<double>(item[2])());
  }
  return res;
}

PyObject *computeESPHelper(const RDKit::ROMol &mol,
                           const python::object &charges,
                           const python::object &points, int confId,
                           ESPUnits units, int numThreads) {
  std::vector<double> chargeVect;
  pythonObjectToVect(charges, chargeVect);
  auto pts = pythonToPoints(points);
  std::vector<double> esp;
  {
    NOGIL gil;
    esp = computeESP(mol, chargeVect, pts, confId, units, numThreads);
  }
  npy_intp dim = esp.size();
  auto *res = (PyArrayObject *)PyArray_SimpleNew(1, &dim, NPY_DOUBLE);
  if (dim) {
    std::memcpy(PyArray_DATA(res), esp.data(), esp.size() * sizeof(double));
  }
  return PyArray_Return(res);
}

}  // namespace

BOOST_PYTHON_MODULE(rdElectrostaticPotential) {
  python::scope().attr("__doc__") =
      "Module containing functions to compute the electrostatic potential of "
      "a molecule from atomic partial charges";

  rdkit_import_array();

  python::enum_<ESPUnits>("ESPUnits")
      .value("AtomicUnits", ESPUnits::AtomicUnits)
      .value("KcalPerMol", ESPUnits::KcalPerMol)
      .value("Volts", ESPUnits::Volts)
      .export_values();

  std::string docString =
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
)DOC";
  python::def("ComputeESP", computeESPHelper,
              (python::arg("mol"), python::arg("charges"),
               python::arg("points"), python::arg("confId") = -1,
               python::arg("units") = ESPUnits::AtomicUnits,
               python::arg("numThreads") = 1),
              docString.c_str());
}
