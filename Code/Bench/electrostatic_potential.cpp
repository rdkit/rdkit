#include <catch2/catch_all.hpp>
#include <string>
#include <vector>
#include <istream>
#include <filesystem>

#include "bench_common.hpp"

#include <Geometry/point.h>
using RDGeom::Point3D;
#include <GraphMol/ROMol.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/ElectrostaticPotential/ElectrostaticPotential.h>

using namespace RDKit;

namespace bench_esp {
TEST_CASE("basic ESP calculation") {
  std::unique_ptr<RWMol> mol(SmilesToMol(
      "[H]OC(=O)C([H])([H])O[H] |(2.67562,0.0945669,0.0668144;1.77518,-0.386824,0.203563;0.574206,0.315402,0.213508;0.51071,1.5656,0.0584222;-0.661838,-0.514838,0.422958;-0.609933,-0.970434,1.45095;-0.655476,-1.34926,-0.305818;-1.81293,0.236602,0.422438;-1.79554,1.00919,-0.192264)|"));
  REQUIRE(mol);

  constexpr int numDoubles = 6;
  for (auto i = 0; i < numDoubles; ++i) {
    RWMol molCopy(*mol);
    // shift the molecule along the z axis by 6*(i+1)
    for (auto j = 0u; j < molCopy.getNumAtoms(); ++j) {
      auto pos = molCopy.getConformer().getAtomPos(j);
      pos.z += 6.0 * (i + 1);
      molCopy.getConformer().setAtomPos(j, pos);
    }
    mol->insertMol(molCopy);
  }

  std::vector<double> charges(mol->getNumAtoms());
  std::fill(charges.begin(), charges.end(), 0.1);
  for (auto i = 0u; i < charges.size(); ++i) {
    if (i % 2) {
      charges[i] *= -1;
    }
  }

  // generate points on a spherical surface of radius 1 around each atom in
  // the molecule
  std::vector<Point3D> points;
  for (auto i = 0u; i < mol->getNumAtoms(); ++i) {
    auto pos = mol->getConformer().getAtomPos(i);
    constexpr int numPoints = 300;
    for (int j = 0; j < numPoints; ++j) {
      double theta = 2 * M_PI * j / numPoints;
      double phi = M_PI * j / numPoints;
      double x = pos.x + std::sin(phi) * std::cos(theta);
      double y = pos.y + std::sin(phi) * std::sin(theta);
      double z = pos.z + std::cos(phi);
      points.push_back(Point3D(x, y, z));
    }
  }

  BENCHMARK("compute ESP") {
    auto esp = ElectrostaticPotential::computeESP(*mol, charges, points);
    REQUIRE(esp.size() == points.size());
  };
}
}  // namespace bench_esp
