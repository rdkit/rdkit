//  Copyright (c) 2025, Guillaume Godin Osmo Labs, PBC’s and others
//  All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above
//       copyright notice, this list of conditions and the following
//       disclaimer in the documentation and/or other materials provided
//       with the distribution.
//     * Neither the name of Novartis Institutes for BioMedical Research Inc.
//       nor the names of its contributors may be used to endorse or promote
//       products derived from this software without specific prior written
//       permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
#include <RDGeneral/export.h>

#ifndef _OSMORDRED_H
#define _OSMORDRED_H

#include <GraphMol/ROMol.h>
#include <GraphMol/Descriptors/Property.h>
#include <string>
#include <vector>

namespace RDKit {
namespace Descriptors {
namespace Osmordred {

//! Which equivalence key the InformationContent descriptors use.
/*!
  Measured against POLLY -- the program Basak's own group wrote and used --
  on 411 molecules x r=0..5 (2466 values), tolerance 0.0015:

    BASAK     88.0%      (this is what osmordred v2 did)
    EXTENDED  66.1%      (osmordred v3; added the neighbour degree)
    mordred   49.8%      (for reference; not reachable from here)

  So v2's key was substantially closer to Basak than the mordred package is,
  and v3 moved away from Basak rather than towards it. The difference is the
  neighbour DEGREE: Basak labels a vertex by (element, valency), and in a
  hydrogen-filled graph an sp2 carbon has degree 3 but valency 4, so keying on
  degree splits atoms Basak keeps together. On Basak's own worked example
  (2-butenol, Roy/Basak/Harriss/Magnuson 1983, Table 1) BASAK reproduces
  IC1 = 2.0349 with the partition [1,1,1,1,2,7]; EXTENDED gives 2.4997 and
  [1,1,1,1,2,2,5], which is mordred's answer.
*/
enum class ICKeyFlavor {
  //! NATIVE criterion: what Basak defined and what his own software (POLLY)
  //! computes. 88.0% agreement with POLLY over 2466 values. The default.
  BASAK,
  //! The native key with the neighbour degree folded in, added "for Mordred
  //! parity". Native in neither direction: 66.1%, worse than BASAK, and it
  //! still does not reproduce mordred. Kept only to reproduce older osmordred
  //! numbers.
  EXTENDED,
  //! ENFORCED criterion: the mordred package's later reinterpretation, a
  //! stricter atom-identity rule Basak did not specify and POLLY does not
  //! produce. 49.8% agreement with POLLY. Use it to reproduce mordred.
  MORDRED,
};

/*!
  MORDRED is a different algorithm, not a tweak to the key above. mordred
  kekulizes, treats order 0 as a plain atomic-number grouping, and for order
  r >= 1 compares the sorted multiset of complete root-to-leaf PATH codes of a
  BFS tree rebuilt per atom -- where BASAK/EXTENDED compare a flat multiset of
  one-step edge descriptors over the newly reached shell.

  It exists for reproducibility, not speed: path codes carry ~16x more key data
  than the flat key and that grows superlinearly with radius, so MORDRED is and
  will remain the slow path.

  Verified to reproduce the mordred package exactly (0 mismatches over 894
  values) and to pass every entry of
  test_data/mordred_references/InformationContent.yaml (0 of 344).
*/

//! How aromatic bonds are encoded in the equivalence key.
/*!
  DISTINCT scores 88.0% against POLLY, KEKULIZED 82.9%, so DISTINCT is the
  default. KEKULIZED is exposed because POLLY predates aromatic bond types and
  it is a reasonable thing to want to test, not because it scores better.
*/
enum class ICAromaticHandling {
  DISTINCT,   //!< aromatic bonds get their own bond code (default)
  KEKULIZED,  //!< kekulize first and use integer bond orders
};

//! Which per-atom label the equivalence key is built from.
/*!
  Basak's paper defines a vertex as (element, valency) (p.746), so VALENCY is
  the literal reading of the text. Measured against POLLY with this key the two
  are near-equivalent: DEGREE 88.0%, VALENCY 87.8% of 2466 values. DEGREE is
  the default only because it is marginally ahead and is the existing
  behaviour, not because valency is wrong.

  (An earlier revision of this comment quoted 83.2% for VALENCY. That figure
  came from a path-code reconstruction of the paper's condition (iii), which is
  a different algorithm from this key, and did not belong here.)
*/
enum class ICVertexLabel {
  DEGREE,   //!< graph degree in the hydrogen-filled graph (default)
  VALENCY,  //!< Basak's (element, valency) as written in the paper
};

//! Options for the InformationContent family (IC/TIC/SIC/BIC/CIC/MIC/ZMIC).
/*!
  Default-constructed, this reproduces Basak/POLLY as closely as osmordred
  currently can (88.0% of 2466 reference values).

  The residual disagreement is concentrated where RDKit's graph breaks a
  symmetry the molecule actually has:

    plain molecules                                      92.3%
    tautomer-ambiguous                                   88.2%
    resonance-asymmetric (nitro, carboxylate, sulfonate) 33.3%

  RDKit writes a nitro group as [N+](=O)[O-], so its two chemically equivalent
  oxygens take different canonical ranks and get different keys; every nitro
  molecule in the reference set disagrees with POLLY at one or more orders,
  always by over-splitting. equalizeDelocalizedBonds is a partial mitigation --
  it gives one bond code to every bond inside a nitro/carboxylate/sulfonate
  group, which lifts those molecules from 33.3% to 40.3%. It is OFF by default
  because it does not close the gap and it changes the descriptor's meaning;
  note also that every nitro molecule in the reference set is also aromatic, so
  the two effects cannot be separated on the data available.
*/
struct RDKIT_DESCRIPTORS_EXPORT InformationContentOptions {
  ICKeyFlavor keyFlavor = ICKeyFlavor::BASAK;
  ICAromaticHandling aromaticHandling = ICAromaticHandling::DISTINCT;
  ICVertexLabel vertexLabel = ICVertexLabel::DEGREE;
  //! give one bond code to every bond inside a delocalized group; see above
  bool equalizeDelocalizedBonds = false;
  int maxradius = 5;
};

// v2.0: Control function to check if Gasteiger parameters exist for all atoms
// Returns true if all atoms have parameters for their specific environment,
// false otherwise Use this BEFORE calling any function that uses Gasteiger
// charges to avoid crashes
RDKIT_DESCRIPTORS_EXPORT bool checkGasteigerParameters(const ROMol &mol);

// v2.0: Filter function to check if a molecule is too large (will cause hangs)
// Returns true if molecule has >10 rings OR >200 heavy atoms
// Use this to filter out overly complex molecules before descriptor calculation
RDKIT_DESCRIPTORS_EXPORT bool isMoleculeTooLarge(const ROMol &mol);

// Group 1 + 2: Basic physchem + counts/rules
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcABCIndex(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<int> calcAcidBase(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<int> calcAromatic(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<int> calcAtomCounts(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<int> calcBondCounts(const ROMol &mol);

//! calcWeight reeturns ExactMW and Average MW per atom
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcWeight(const ROMol &mol);

RDKIT_DESCRIPTORS_EXPORT double calcVdwVolumeABC(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcTopoPSA(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcSLogP(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcHydrogenBond(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcLogS(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<int> calcLipinskiGhose(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcMcGowanVolume(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcPolarizability(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcRotatableBond(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcFragmentComplexity(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcConstitutional(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAddFeatures(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT int calcAcidicGroupCount(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT int calcBasicGroupCount(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT int countAromaticAtoms(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT int countAromaticBonds(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAbrahams(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcPol(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcMR(const ROMol &mol);

// Group 3: Topological indices/connectivity/shape
RDKIT_DESCRIPTORS_EXPORT double calcBertzCT(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcVertexAdjacencyInformation(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcWienerIndex(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcTopologicalIndex(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcCarbonTypes(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcEccentricConnectivityIndex(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcZagrebIndex(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcMolecularDistanceEdgeDescs(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcWalkCounts(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcTopologicalChargeDescs(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAllChiDescriptors(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcPathCount(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcKappaShapeIndex(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAlphaKappaShapeIndex(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcFlexibility(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcSchultz(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcRNCG_RPCG(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<int> calcRingDescriptors(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcMolecularId(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT double calcFramework(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcExtendedTopochemicalAtom(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcChipath(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcChichain(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcChicluster(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcChipathcluster(
    const ROMol &mol);
//! InformationContent (IC/TIC/SIC/BIC/CIC/MIC/ZMIC), Basak's neighbourhood
//! complexity indices.
/*!
  \param mol        the molecule of interest
  \param options    see InformationContentOptions; the default reproduces
                    Basak/POLLY

  \return 7 * (maxradius + 1) values, in blocks: IC, TIC, SIC, BIC, CIC, MIC,
          ZMIC, each running r = 0..maxradius. Hydrogens are added internally,
          so pass the molecule without explicit Hs.
*/
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcInformationContent(
    const ROMol &mol,
    const InformationContentOptions &options = InformationContentOptions());

// Group 4: Matrix/autocorr/EState/fragments
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDetourMatrixDescs(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDetourMatrixDescsL(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDistMatrixDescs(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDistMatrixDescsL(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAdjMatrixDescs(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAdjMatrixDescsL(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcBaryszMatrixDescsL(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcBaryszMatrixDescs(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcMoeType(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcEStateDescs(
    const ROMol &mol, bool extended = false);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcBEStateDescs(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcHEStateDescs(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcBCUTs(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAutoCorrelation(
    const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcANMat(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAZMat(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcASMat(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDSMat(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDN2Mat(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAZV(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcASV(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDSV(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAZS(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcASZ(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDN2S(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDN2I(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcASI(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDSI(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcASN(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDSN(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDN2N(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcANS(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcANV(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAZN(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcANZ(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcANI(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDSZ(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcANN(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcDN2Z(const ROMol &mol);
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcFrags(const ROMol &mol);

struct RDKIT_DESCRIPTORS_EXPORT OsmordredOptions {
  InformationContentOptions icOptions;
  int timeout = 60;      // !< Time to spend (in seconds) on a single molecule
  bool isValid() const;  // !< are the options valid for calculating descriptors
};

//! Calculate Osmordred Properties
/*!
  Calcualtes properties in order of getOsmordredDescriptorNames()

  A molecule that fails, or that takes longer than the time limit, gives a
  row of NaN; std::bad_alloc is rethrown.

  See Properties::setTimeout which is initialized from OsmordredOptions::timeout.
*/
class RDKIT_DESCRIPTORS_EXPORT OsmordredProperties : public Properties {
 public:
  explicit OsmordredProperties(
      const OsmordredOptions &opts = OsmordredOptions());

  //! computes the full descriptor set for \c mol.
  std::vector<double> computeProperties(const RDKit::ROMol &mol,
                                        bool annotate = false) const override;
  //! computes the full descriptor set for \c all mols.
  std::vector<std::vector<double>> computePropertiesForMols(
      const std::vector<const RDKit::ROMol *> &mols, int numThreads = 1) const;

  //! Return the osmordred options used for cmoputation
  const OsmordredOptions &getOptions() const { return d_opts; }

 private:
  OsmordredOptions d_opts;
};

//! version of the osmordred property functors
const std::string osmordredVersion = "1.0.0";

//! Return the property functors for Osmordred Calculations
//! getOsmordredDescriptorNames() order, built on first use.
/*!
  These are independent of the registered properties and are intended
  to be used standalone.
*/
RDKIT_DESCRIPTORS_EXPORT const std::vector<boost::shared_ptr<PropertyFunctor>> &
getOsmordredProperties();
//! the osmordred property functor called \c name, or null if there is none
RDKIT_DESCRIPTORS_EXPORT boost::shared_ptr<PropertyFunctor>
getOsmordredProperty(const std::string &name);

RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcOsmordred(
    const ROMol &mol, const OsmordredOptions &opts = OsmordredOptions());

// Calculated osmordred from smiles, convenience function
RDKIT_DESCRIPTORS_EXPORT std::vector<std::vector<double>> calcOsmordred(
    const std::vector<std::string> &smiles_list, int n_jobs = 0,
    const OsmordredOptions &opts = OsmordredOptions());

// Batch from mol objects
RDKIT_DESCRIPTORS_EXPORT std::vector<std::vector<double>> calcOsmordred(
    const std::vector<const ROMol *> &mols, int n_jobs = 0,
    const OsmordredOptions &opts = OsmordredOptions());

// Return the names of the calculated descriptors
RDKIT_DESCRIPTORS_EXPORT std::vector<std::string> getOsmordredDescriptorNames();
RDKIT_DESCRIPTORS_EXPORT unsigned int getNumOsmordredDescriptors();

}  // namespace Osmordred
}  // namespace Descriptors
}  // namespace RDKit

#endif  //_DESCRIPTORS_H
