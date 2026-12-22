//
//  Copyright (c) 2023, Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//
#include <RDGeneral/export.h>
#ifndef XQMOL_H_MAY2023
#define XQMOL_H_MAY2023

#include <variant>
#include <memory>
#include <string>
#include <vector>
#include <RDGeneral/BoostStartInclude.h>
#include <boost/core/noncopyable.hpp>
#include <RDGeneral/BoostEndInclude.h>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/MolBundle.h>
#include <GraphMol/TautomerQuery/TautomerQuery.h>
#include <GraphMol/Substruct/SubstructMatch.h>

namespace RDKit {
namespace GeneralizedSubstruct {

//! The SubstructMatchParameters used by default when searching with an
//! ExtendedQueryMol
//! In addition to the normal defaults, the following are set:
//!  .useChirality = true
//!  .useEnhancedStereo = true
//!  .useGenericMatchers = true
//!  .atomProperties{"atomLabel"}
RDKIT_GENERALIZEDSUBSTRUCT_EXPORT extern const SubstructMatchParameters
    defaultSubstructMatchParameters;

//! The AdjustQueryParameters used by default when creating an
//! ExtendedQueryMol
//! The normal defaults are replaced with only:
//!  .makeDummiesQueries = true
//!  .aromatizeIfPossible = true
RDKIT_GENERALIZEDSUBSTRUCT_EXPORT extern const MolOps::AdjustQueryParameters
    defaultAdjustQueryParameters;

struct RDKIT_GENERALIZEDSUBSTRUCT_EXPORT ExtendedQueryMol {
  enum ExtendedQueryMolTypes : unsigned char {
    XQM_MOL = 1,
    XQM_MOLBUNDLE = 2,
    XQM_TAUTOMERQUERY = 3,
    XQM_TAUTOMERBUNDLE = 4
  };
  using RWMol_T = std::unique_ptr<RWMol>;
  using MolBundle_T = std::unique_ptr<MolBundle>;
  using TautomerQuery_T = std::unique_ptr<TautomerQuery>;
  using TautomerBundle_T =
      std::unique_ptr<std::vector<std::unique_ptr<TautomerQuery>>>;
  using ContainedType =
      std::variant<RWMol_T, MolBundle_T, TautomerQuery_T, TautomerBundle_T>;
  ExtendedQueryMol(std::unique_ptr<RWMol> mol) : xqmol(std::move(mol)) {}
  ExtendedQueryMol(std::unique_ptr<MolBundle> bundle)
      : xqmol(std::move(bundle)) {}
  ExtendedQueryMol(std::unique_ptr<TautomerQuery> tq) : xqmol(std::move(tq)) {}

  ExtendedQueryMol(
      std::unique_ptr<std::vector<std::unique_ptr<TautomerQuery>>> tqs)
      : xqmol(std::move(tqs)) {}
  ExtendedQueryMol(const ExtendedQueryMol &other) { initFromOther(other); }
  ExtendedQueryMol &operator=(const ExtendedQueryMol &other) {
    if (this == &other) {
      return *this;
    }
    initFromOther(other);
    return *this;
  }

  ExtendedQueryMol(ExtendedQueryMol &&o) noexcept : xqmol(std::move(o.xqmol)) {}
  ExtendedQueryMol(const std::string &text, bool isJSON = false);

  void initFromBinary(const std::string &pkl);
  void initFromJSON(const std::string &text);
  void initFromOther(const ExtendedQueryMol &other);

  ContainedType xqmol;

  std::string toBinary() const;
  std::string toJSON() const;

  // Query fingerprint
  std::unique_ptr<ExplicitBitVect> patternFingerprintQuery(
      unsigned int fpSize = 2048U) const;
};

//! Parameters controlling how a query molecule is converted into an
//! ExtendedQueryMol
/*!
  The defaults:
    - convert generic group labels (e.g. ARY) into generic queries
    - enumerate features like Link Nodes, SRUs and variable attachment points
    - run adjustQueryProperties() with defaultAdjustQueryParameters
    - convert the results into TautomerQueries

  Each step is optional
*/
struct ExtendedQueryMolParams {
  bool doEnumeration{true};  //! Enumerates features link Link Nodes and SRUs
  bool doTautomers{true};    //! Converts everything into tautomer queries
  bool setGenericQueriesFromProps{
      true};  //! Converts generic labels (ARYL) into queries

  bool adjustQueryProperties{true};  //! Adjust the query properties, see
                                     //! MolOps::AdjustQueryParameters
  MolOps::AdjustQueryParameters adjustQueryParameters{
      defaultAdjustQueryParameters};
};

//! Creates an ExtendedQueryMol from the input molecule
/*!
  This takes a query molecule and, conceptually, performs the following steps to
  produce an ExtendedQueryMol:

    1. Converts generic group labels (e.g. ARY) into generic queries
    2. Enumerates features like Link Nodes, SRUs and variable attachment points
    3. Runs adjustQueryProperties()
    4. Converts everything into TautomerQueries

  Each step is optional and controlled by \c extendedQueryMolParams.

  The results of searching with the ExtendedQueryMol using SubstructMatch() or
  hasSubstructMatch() with their default parameters
  (defaultSubstructMatchParameters) are correct for generic groups and
  enhanced stereo.

    \param mol the molecule to start with
    \param extendedQueryMolParams the parameters controlling the conversion
    \return The new ExtendedQueryMol

*/
RDKIT_GENERALIZEDSUBSTRUCT_EXPORT ExtendedQueryMol createExtendedQueryMol(
    const ROMol &mol,
    const ExtendedQueryMolParams &extendedQueryMolParams = {});

//! Creates an ExtendedQueryMol from the input molecule
/*!
  This takes a query molecule and, conceptually, performs the following steps to
  produce an ExtendedQueryMol:

    1. Converts generic group labels (e.g. ARY) into generic queries
    2. Enumerates features like Link Nodes, SRUs and variable attachment points
    3. Runs adjustQueryProperties()
    4. Converts everything into TautomerQueries

  Each step except the first is optional. The defaults are the same as those
  of ExtendedQueryMolParams.

    \param mol the molecule to start with
    \param doEnumeration  enumerate features like Link Nodes and SRUs
    \param doTautomers generate TautomerQueries
    \param adjustQueryProperties call adjustQueryProperties on each of the
       results
    \param params  AdjustQueryParameters object controlling the operation of
       adjustQueryProperties

    \return The new ExtendedQueryMol

*/
RDKIT_GENERALIZEDSUBSTRUCT_EXPORT ExtendedQueryMol createExtendedQueryMol(
    const RWMol &mol, bool doEnumeration = true, bool doTautomers = true,
    bool adjustQueryProperties = true,
    const MolOps::AdjustQueryParameters &params = defaultAdjustQueryParameters);

//! does a substructure search with an ExtendedQueryMol
/*!
  The default parameters (defaultSubstructMatchParameters) use chirality,
  enhanced stereo, and generic groups. If you provide your own parameters,
  set useGenericMatchers and atomProperties={"atomLabel"} for generic groups
  to be matched correctly.
*/
RDKIT_GENERALIZEDSUBSTRUCT_EXPORT std::vector<MatchVectType> SubstructMatch(
    const ROMol &mol, const ExtendedQueryMol &query,
    const SubstructMatchParameters &params = defaultSubstructMatchParameters);

//! Fingerprints a target molecule
RDKIT_GENERALIZEDSUBSTRUCT_EXPORT std::unique_ptr<ExplicitBitVect>
patternFingerprintTargetMol(const ROMol &mol, unsigned int fpSize = 2048U);

//! checks if a molecule has a match to an ExtendedQueryMol
/*!
  See SubstructMatch() for a description of the default parameters.
*/
inline bool hasSubstructMatch(
    const ROMol &mol, const ExtendedQueryMol &query,
    const SubstructMatchParameters &params = defaultSubstructMatchParameters) {
  SubstructMatchParameters lparams = params;
  lparams.maxMatches = 1;
  return !SubstructMatch(mol, query, lparams).empty();
}

}  // namespace GeneralizedSubstruct
}  // namespace RDKit
#endif
