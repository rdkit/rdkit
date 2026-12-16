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
  ExtendedQueryMol(std::unique_ptr<RWMol> mol,
                   const SubstructMatchParameters &substructParams = {})
      : xqmol(std::move(mol)), substructParams(substructParams) {}
  ExtendedQueryMol(std::unique_ptr<MolBundle> bundle,
                   const SubstructMatchParameters &substructParams = {})
      : xqmol(std::move(bundle)), substructParams(substructParams) {}
  ExtendedQueryMol(std::unique_ptr<TautomerQuery> tq,
                   const SubstructMatchParameters &substructParams = {})
      : xqmol(std::move(tq)), substructParams(substructParams) {}
  ExtendedQueryMol(
      std::unique_ptr<std::vector<std::unique_ptr<TautomerQuery>>> tqs,
      const SubstructMatchParameters &substructParams = {})
      : xqmol(std::move(tqs)), substructParams(substructParams) {}
  ExtendedQueryMol(const ExtendedQueryMol &other) { initFromOther(other); }
  ExtendedQueryMol &operator=(const ExtendedQueryMol &other) {
    if (this == &other) {
      return *this;
    }
    initFromOther(other);
    return *this;
  }

  ExtendedQueryMol(ExtendedQueryMol &&o) noexcept
      : xqmol(std::move(o.xqmol)), substructParams(o.substructParams) {}
  ExtendedQueryMol(const std::string &text, bool isJSON = false);

  void initFromBinary(const std::string &pkl);
  void initFromJSON(const std::string &text);
  void initFromOther(const ExtendedQueryMol &other);

  ContainedType xqmol;
  SubstructMatchParameters substructParams{};

  std::string toBinary() const;
  std::string toJSON() const;

  // Query fingerprint
  std::unique_ptr<ExplicitBitVect> patternFingerprintQuery(
      unsigned int fpSize = 2048U) const;

  std::vector<MatchVectType> SubstructMatch(const ROMol &mol) const;
  // !override the default extended query mol substruct params
  std::vector<MatchVectType> SubstructMatch(
      const ROMol &mol, const SubstructMatchParameters &params) const;

  bool hasSubstructMatch(const ROMol &mol) const;
  // !override the default extended query mol substruct params
  bool hasSubstructMatch(const ROMol &mol,
                         const SubstructMatchParameters &params) const;
};

/*!
  This defines how a query molecule, conceptually, is converted into an
  ExtendedQueryMol

    1. Enumerates features like Link Nodes and SRUs
    2. Converts everything into TautomerQueries
    3. Runs adjustQueryProperties()
    4. Sets up Generic Queries if present
    5. Generates a default SubstructMatchParameters for matching all relevant
       features - gneric queries and enhanced stereo chemistry.


  Each step is optional
*/
struct ExtendedQueryMolParams {
  bool doEnumeration{true};  //! Enumerates features link Link Nodes and SRUs
  bool doTautomers{true};    //! Converts everything into tautomer queries
  bool setGenericQueriesFromProps{
      true};  //! Converts generic labels (ARYL) into queries

  bool adjustQueryProperties =
      false;  //! Adjust the query properties, see MolOps::AdjustQueryParameters
  MolOps::AdjustQueryParameters params = {};

  SubstructMatchParameters
      substructParams;  //! Sets up the default substructure params for extended
                        //! molecules, these can be overridden but the defaults
                        //! ensure proper searches

  ExtendedQueryMolParams() {
    substructParams.useChirality = true;
    substructParams.useEnhancedStereo = true;
    if (setGenericQueriesFromProps) {
      substructParams.useGenericMatchers = true;
      substructParams.atomProperties = std::vector<std::string>{"atomLabel"};
      adjustQueryProperties = true;  // turn dummies into queries
      params = MolOps::AdjustQueryParameters::noAdjustments();
      params.makeDummiesQueries = true;
    }
  }
};

//! Creates an ExtendedQueryMol from the input molecule
/*!
  This takes a query molecule and, conceptually, performs the following steps to
  produce an ExtendedQueryMol:

    1. Enumerates features like Link Nodes and SRUs
    2. Converts everything into TautomerQueries
    3. Runs adjustQueryProperties()


  Each step is optional

    \param ExtendedQueryMolParams extended query mol paramters defining the
  search
    \return The new ExtendedQueryMol

*/
RDKIT_GENERALIZEDSUBSTRUCT_EXPORT ExtendedQueryMol createExtendedQueryMol(
    const ROMol &mol, const ExtendedQueryMolParams &extendedQueryMolParams);

inline RDKIT_GENERALIZEDSUBSTRUCT_EXPORT ExtendedQueryMol
createDefaultExtendedQueryMol(const ROMol &mol) {
  ExtendedQueryMolParams params = {};
  return createExtendedQueryMol(mol, params);
}

//! Creates an ExtendedQueryMol from the input molecule
/*!
  This takes a query molecule and, conceptually, performs the following steps to
  produce an ExtendedQueryMol:

    1. Enumerates features like Link Nodes and SRUs
    2. Converts everything into TautomerQueries
    3. Runs adjustQueryProperties()

  Each step is optional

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
    bool adjustQueryProperties = false,
    MolOps::AdjustQueryParameters params = {});

//! does a substructure search with an ExtendedQueryMol
RDKIT_GENERALIZEDSUBSTRUCT_EXPORT std::vector<MatchVectType> SubstructMatch(
    const ROMol &mol, const ExtendedQueryMol &query,
    const SubstructMatchParameters &params = SubstructMatchParameters());

//! Fingerprints a target molecule
RDKIT_GENERALIZEDSUBSTRUCT_EXPORT std::unique_ptr<ExplicitBitVect>
patternFingerprintTargetMol(const ROMol &mol, unsigned int fpSize = 2048U);

//! checks if a molecule has a match to an ExtendedQueryMol
inline bool hasSubstructMatch(
    const ROMol &mol, const ExtendedQueryMol &query,
    const SubstructMatchParameters &params = SubstructMatchParameters()) {
  SubstructMatchParameters lparams = params;
  lparams.maxMatches = 1;
  return !SubstructMatch(mol, query, lparams).empty();
}

// C++ parse rules are weird...
inline std::vector<MatchVectType> ExtendedQueryMol::SubstructMatch(
    const ROMol &mol) const {
  return GeneralizedSubstruct::SubstructMatch(mol, *this, substructParams);
}

inline std::vector<MatchVectType> ExtendedQueryMol::SubstructMatch(
    const ROMol &mol, const SubstructMatchParameters &params) const {
  return GeneralizedSubstruct::SubstructMatch(mol, *this, params);
}

inline bool ExtendedQueryMol::hasSubstructMatch(const ROMol &mol) const {
  return GeneralizedSubstruct::hasSubstructMatch(mol, *this, substructParams);
}

inline bool ExtendedQueryMol::hasSubstructMatch(
    const ROMol &mol, const SubstructMatchParameters &params) const {
  return GeneralizedSubstruct::hasSubstructMatch(mol, *this, params);
}

}  // namespace GeneralizedSubstruct
}  // namespace RDKit
#endif
