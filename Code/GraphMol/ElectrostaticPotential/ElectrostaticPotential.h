//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/export.h>
#ifndef RD_ELECTROSTATICPOTENTIAL_H
#define RD_ELECTROSTATICPOTENTIAL_H

#include <vector>
#include <Geometry/point.h>

namespace RDKit {
class ROMol;

namespace ElectrostaticPotential {

//! Units for the values returned by computeESP()
enum class ESPUnits {
  AtomicUnits,  //!< Hartree/e (distances converted to bohr)
  KcalPerMol,   //!< kcal/(mol e)
  Volts,        //!< V, i.e. eV/e
};

//! Computes the electrostatic potential (ESP) of a set of point charges
//! located at the positions of a molecule's atoms, evaluated at each of a set
//! of points (for example points on a molecular surface).
/*!
  The ESP is evaluated with Coulomb's law for a collection of point charges
  in vacuum:

  \f[
     V(\mathbf{r}) = \frac{1}{4 \pi \epsilon_0}
                     \sum_{i=1}^{N} \frac{q_i}{|\mathbf{r} - \mathbf{R}_i|}
  \f]

  where \f$q_i\f$ is the partial charge on atom \f$i\f$ and \f$\mathbf{R}_i\f$
  is the position of that atom. This is the point-charge model of the
  molecular ESP used, for example, in fitting ESP-derived partial charges:
    - Coulomb's law of the electric potential of a point charge:
      https://en.wikipedia.org/wiki/Electric_potential#Electric_potential_due_to_a_point_charge
    - U. C. Singh, P. A. Kollman, "An approach to computing electrostatic
      charges for molecules", J. Comput. Chem. 5, 129-145 (1984).
      https://doi.org/10.1002/jcc.540050204

  The conversion factors use the CODATA 2018 values of the physical
  constants (https://physics.nist.gov/cuu/Constants/).

  \param mol      the molecule. It must have a conformer; the coordinates are
                  taken to be in Angstrom.
  \param charges  the partial charges (in units of the elementary charge),
                  one per atom of \c mol
  \param points   the points (in Angstrom) at which the ESP is evaluated
  \param confId   the conformer of \c mol to use
  \param units    the units of the results
  \param numThreads  the number of threads to use. Values <= 0 are interpreted
                  as "use all available threads less abs(numThreads)".
                  This is ignored if the RDKit was built without thread support.

  \return a vector with the ESP at each of the \c points

  Notes:
   - Atoms with a charge of exactly zero do not contribute. A point that
     coincides with the position of an atom that has a non-zero charge has an
     infinite potential.
   - A ValueErrorException is thrown if the number of charges does not match
     the number of atoms in the molecule.
*/
RDKIT_ELECTROSTATICPOTENTIAL_EXPORT std::vector<double> computeESP(
    const ROMol &mol, const std::vector<double> &charges,
    const std::vector<RDGeom::Point3D> &points, int confId = -1,
    ESPUnits units = ESPUnits::AtomicUnits, int numThreads = 1);

}  // namespace ElectrostaticPotential
}  // namespace RDKit
#endif
