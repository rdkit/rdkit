//
//  Copyright (C) 2018-2025 Boran Adas and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/Fingerprints/FingerprintGenerator.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/hash/hash.hpp>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/Substruct/SubstructMatch.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/dynamic_bitset.hpp>
#include <RDGeneral/BoostEndInclude.h>
#include <tuple>
#include <algorithm>
#include <bit>
#include <memory>

#include <GraphMol/Fingerprints/FingerprintUtil.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/CIPLabeler/CIPLabeler.h>

#include <RDGeneral/BoostStartInclude.h>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit {
namespace MorganFingerprint {

using namespace MorganFingerprints;

MorganAtomInvGenerator::MorganAtomInvGenerator(const bool includeRingMembership)
    : df_includeRingMembership(includeRingMembership) {}

std::vector<std::uint32_t> *MorganAtomInvGenerator::getAtomInvariants(
    const ROMol &mol) const {
  unsigned int nAtoms = mol.getNumAtoms();
  std::unique_ptr<std::vector<std::uint32_t>> atomInvariants(
      new std::vector<std::uint32_t>(nAtoms));
  getConnectivityInvariants(mol, *atomInvariants, df_includeRingMembership);
  return atomInvariants.release();
}

std::string MorganAtomInvGenerator::infoString() const {
  return "MorganInvariantGenerator includeRingMembership=" +
         std::to_string(df_includeRingMembership);
}
void MorganAtomInvGenerator::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganAtomInvGenerator");
  pt.put("includeRingMembership", df_includeRingMembership);
  AtomInvariantsGenerator::toJSON(pt);
}
void MorganAtomInvGenerator::fromJSON(const boost::property_tree::ptree &pt) {
  df_includeRingMembership =
      pt.get<bool>("includeRingMembership", df_includeRingMembership);
  AtomInvariantsGenerator::fromJSON(pt);
}

MorganAtomInvGenerator *MorganAtomInvGenerator::clone() const {
  return new MorganAtomInvGenerator(df_includeRingMembership);
}

namespace {
// getFeatureInvariants() checks this too, but only once the generator is used.
void checkFeaturePatternCount(std::size_t count) {
  if (count > maxFeatureInvariantPatterns) {
    throw ValueErrorException("MorganFeatureAtomInvGenerator takes at most " +
                              std::to_string(maxFeatureInvariantPatterns) +
                              " patterns");
  }
}
}  // namespace

MorganFeatureAtomInvGenerator::MorganFeatureAtomInvGenerator(
    const std::vector<const ROMol *> *patterns) {
  if (patterns) {
    checkFeaturePatternCount(patterns->size());
    if (std::find(patterns->begin(), patterns->end(), nullptr) !=
        patterns->end()) {
      throw ValueErrorException(
          "MorganFeatureAtomInvGenerator got a null pattern");
    }
    dp_patterns = new std::vector<const ROMol *>;
    dp_patterns->reserve(patterns->size());
    for (auto pattern : *patterns) {
      dp_patterns->push_back(new ROMol(*pattern));
    }
  }
}

void MorganFeatureAtomInvGenerator::cleanUpPatterns() {
  if (dp_patterns) {
    for (auto mol : *dp_patterns) {
      delete mol;
    }
    delete dp_patterns;
    dp_patterns = nullptr;
  }
}

MorganFeatureAtomInvGenerator::~MorganFeatureAtomInvGenerator() {
  cleanUpPatterns();
}

std::string MorganFeatureAtomInvGenerator::infoString() const {
  return "MorganFeatureInvariantGenerator";
}
void MorganFeatureAtomInvGenerator::toJSON(
    boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganFeatureAtomInvGenerator");
  if (dp_patterns) {
    boost::property_tree::ptree patternsNode;
    for (const auto &pattern : *dp_patterns) {
      boost::property_tree::ptree patternNode;
      std::string smarts = MolToSmarts(*pattern);
      patternNode.put("", smarts);
      patternsNode.push_back(std::make_pair("", patternNode));
    }
    pt.add_child("patternSMARTS", patternsNode);
  }
  AtomInvariantsGenerator::toJSON(pt);
}
void MorganFeatureAtomInvGenerator::fromJSON(
    const boost::property_tree::ptree &pt) {
  if (pt.get_child_optional("patternSMARTS")) {
    // A pattern dropped here would move every later one to another bit.
    std::vector<std::unique_ptr<ROMol>> patterns;
    for (const auto &patternNode : pt.get_child("patternSMARTS")) {
      std::string smarts = patternNode.second.get_value<std::string>();
      patterns.emplace_back(SmartsToMol(smarts));
      if (!patterns.back()) {
        throw ValueErrorException(
            "MorganFeatureAtomInvGenerator could not parse pattern SMARTS " +
            smarts);
      }
    }
    checkFeaturePatternCount(patterns.size());
    cleanUpPatterns();
    dp_patterns = new std::vector<const ROMol *>();
    dp_patterns->reserve(patterns.size());
    for (auto &pattern : patterns) {
      dp_patterns->push_back(pattern.release());
    }
  }
  AtomInvariantsGenerator::fromJSON(pt);
}

MorganFeatureAtomInvGenerator *MorganFeatureAtomInvGenerator::clone() const {
  return new MorganFeatureAtomInvGenerator(dp_patterns);
}

std::vector<std::uint32_t> *MorganFeatureAtomInvGenerator::getAtomInvariants(
    const ROMol &mol) const {
  unsigned int nAtoms = mol.getNumAtoms();
  std::vector<std::uint32_t> *result = new std::vector<std::uint32_t>(nAtoms);

  getFeatureInvariants(mol, *result, dp_patterns);
  return result;
}

MorganBondInvGenerator::MorganBondInvGenerator(const bool useBondTypes,
                                               const bool useChirality)
    : df_useBondTypes(useBondTypes), df_useChirality(useChirality) {}

std::vector<std::uint32_t> *MorganBondInvGenerator::getBondInvariants(
    const ROMol &mol) const {
  std::vector<std::uint32_t> *result =
      new std::vector<std::uint32_t>(mol.getNumBonds());
  for (const auto bond : mol.bonds()) {
    int32_t bondInvariant = 1;
    if (df_useBondTypes) {
      if (!df_useChirality || bond->getBondType() != Bond::DOUBLE ||
          bond->getStereo() == Bond::STEREONONE) {
        bondInvariant = static_cast<int32_t>(bond->getBondType());
      } else {
        auto bondStereo = static_cast<int32_t>(bond->getStereo());
        if (!Chirality::getUseLegacyStereoPerception()) {
          // if we aren't using legacy stereo, we need to compute the CIP
          // codes
          if (!mol.hasProp(common_properties::_CIPComputed)) {
            CIPLabeler::assignCIPLabels(const_cast<ROMol &>(mol));
          }

          // for backwards compatibility, if we are E or Z, set those,
          // otherwise just use whatever the bondStereo is set to.
          std::string cipCode;
          if (bond->getPropIfPresent(common_properties::_CIPCode, cipCode)) {
            if (cipCode == "E") {
              bondStereo = static_cast<int32_t>(Bond::STEREOE);
            } else if (cipCode == "Z") {
              bondStereo = static_cast<int32_t>(Bond::STEREOZ);
            }
          }
        }
        const int32_t stereoOffset = 100;
        const int32_t bondTypeOffset = 10;
        bondInvariant =
            stereoOffset +
            bondTypeOffset * static_cast<int32_t>(bond->getBondType()) +
            bondStereo;
      }
    }
    (*result)[bond->getIdx()] = static_cast<int32_t>(bondInvariant);
  }
  return result;
}

std::string MorganBondInvGenerator::infoString() const {
  return "MorganInvariantGenerator useBondTypes=" +
         std::to_string(df_useBondTypes) +
         " useChirality=" + std::to_string(df_useChirality);
}
void MorganBondInvGenerator::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganBondInvGenerator");
  pt.put("useBondTypes", df_useBondTypes);
  pt.put("useChirality", df_useChirality);
  BondInvariantsGenerator::toJSON(pt);
}
void MorganBondInvGenerator::fromJSON(const boost::property_tree::ptree &pt) {
  df_useBondTypes = pt.get<bool>("useBondTypes", df_useBondTypes);
  df_useChirality = pt.get<bool>("useChirality", df_useChirality);
  BondInvariantsGenerator::fromJSON(pt);
}

MorganBondInvGenerator *MorganBondInvGenerator::clone() const {
  return new MorganBondInvGenerator(df_useBondTypes, df_useChirality);
}

template <typename OutputType>
OutputType MorganEnvGenerator<OutputType>::getResultSize() const {
  return std::numeric_limits<OutputType>::max();
}

std::string MorganArguments::infoString() const {
  return "MorganArguments onlyNonzeroInvariants=" +
         std::to_string(df_onlyNonzeroInvariants) +
         " radius=" + std::to_string(d_radius);
}
void MorganArguments::toJSON(boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganArguments");
  pt.put("onlyNonzeroInvariants", df_onlyNonzeroInvariants);
  pt.put("radius", d_radius);
  FingerprintArguments::toJSON(pt);
}
void MorganArguments::fromJSON(const boost::property_tree::ptree &pt) {
  d_radius = pt.get<std::uint32_t>("radius", d_radius);
  df_onlyNonzeroInvariants =
      pt.get<bool>("onlyNonzeroInvariants", df_onlyNonzeroInvariants);
  FingerprintArguments::fromJSON(pt);
}

template <typename OutputType>
void MorganAtomEnv<OutputType>::updateAdditionalOutput(
    AdditionalOutput *additionalOutput, std::uint64_t bitId) const {
  PRECONDITION(additionalOutput, "bad output pointer");
  PRECONDITION(d_mol, "bad mol pointer");
  if (additionalOutput->bitInfoMap) {
    (*additionalOutput->bitInfoMap)[bitId].emplace_back(d_atomId, d_layer);
  }
  if (additionalOutput->atomCounts) {
    (*additionalOutput->atomCounts)[d_atomId]++;
  }
  if (additionalOutput->atomToBits) {
    (*additionalOutput->atomToBits)[d_atomId].push_back(bitId);
  }
  if (additionalOutput->atomsPerBit) {
    std::vector<int> atomsInvolved;
    atomsInvolved.push_back(d_atomId);
    if (d_layer > 0) {
      const auto dm = MolOps::getDistanceMat(*d_mol);
      for (unsigned int i = 0; i < d_mol->getNumAtoms(); ++i) {
        if (static_cast<unsigned int>(dm[d_atomId * d_mol->getNumAtoms() + i] +
                                      .1) <= d_layer &&
            i != d_atomId) {
          atomsInvolved.push_back(i);
        }
      }
    }
    (*additionalOutput->atomsPerBit)[bitId].push_back(std::move(atomsInvolved));
  }
}

template <typename OutputType>
OutputType MorganAtomEnv<OutputType>::getBitId(
    FingerprintArguments *,              // arguments
    const std::vector<std::uint32_t> *,  // atomInvariants
    const std::vector<std::uint32_t> *,  // bondInvariants
    AdditionalOutput *,                  // additional Output
    const bool,                          // hashResults
    const std::uint64_t                  // fpSize
) const {
  return d_code;
}  // namespace MorganFingerprint

namespace {
// A hash set of neighborhoods with open addressing. A neighborhood is a set of
// bonds: numWords 64-bit words with one bit per bond.
class NeighborhoodSet {
 public:
  // the set can hold up to maxSize neighborhoods
  NeighborhoodSet(size_t numWords, size_t maxSize)
      : d_numWords(numWords), d_slots(std::bit_ceil(2 * maxSize + 1)) {}

  bool contains(const std::uint64_t *neighborhood) const {
    return d_slots[findSlot(neighborhood)] != 0;
  }

  void insert(const std::uint64_t *neighborhood) {
    auto &slot = d_slots[findSlot(neighborhood)];
    if (!slot) {
      d_words.insert(d_words.end(), neighborhood, neighborhood + d_numWords);
      slot = ++d_size;
    }
  }

 private:
  // returns the slot of the neighborhood, or the empty one to put it in
  size_t findSlot(const std::uint64_t *neighborhood) const {
    std::uint64_t hash = 0;
    for (size_t i = 0; i < d_numWords; ++i) {
      hash = (hash ^ neighborhood[i]) * 0x9E3779B97F4A7C15;
      hash ^= hash >> 32;
    }
    // more than half of the slots are empty, so this always ends
    const size_t mask = d_slots.size() - 1;
    size_t slot = hash & mask;
    while (d_slots[slot] &&
           !std::equal(neighborhood, neighborhood + d_numWords,
                       d_words.data() + (d_slots[slot] - 1) * d_numWords)) {
      slot = (slot + 1) & mask;
    }
    return slot;
  }

  size_t d_numWords;
  std::uint32_t d_size = 0;
  // the neighborhoods, one after another
  std::vector<std::uint64_t> d_words;
  // the position in d_words of the neighborhood in each slot, counted from 1,
  // or 0 if the slot is empty
  std::vector<std::uint32_t> d_slots;
};
}  // namespace

template <typename OutputType>
std::vector<AtomEnvironment<OutputType> *>
MorganEnvGenerator<OutputType>::getEnvironments(
    const ROMol &mol, FingerprintArguments *arguments,
    const std::vector<std::uint32_t> *fromAtoms,
    const std::vector<std::uint32_t> *,  // ignoreAtoms
    const int,                           // confId
    const AdditionalOutput *,            // additionalOutput
    const std::vector<std::uint32_t> *atomInvariants,
    const std::vector<std::uint32_t> *bondInvariants,
    const bool  // hashResults
) const {
  PRECONDITION(atomInvariants && (atomInvariants->size() >= mol.getNumAtoms()),
               "bad atom invariants size");
  PRECONDITION(bondInvariants && (bondInvariants->size() >= mol.getNumBonds()),
               "bad bond invariants size");
  auto *morganArguments = dynamic_cast<MorganArguments *>(arguments);
  PRECONDITION(morganArguments, "bad arguments type");

  unsigned int nAtoms = mol.getNumAtoms();
  const unsigned int maxNumResults = (morganArguments->d_radius + 1) * nAtoms;

  std::vector<AtomEnvironment<OutputType> *> result =
      std::vector<AtomEnvironment<OutputType> *>();
  result.reserve(maxNumResults);

  // if we are using chirality, we need to make sure the atoms have R/S labels
  if (morganArguments->df_includeChirality &&
      !Chirality::getUseLegacyStereoPerception() &&
      !mol.hasProp(common_properties::_CIPComputed)) {
    CIPLabeler::assignCIPLabels(const_cast<ROMol &>(mol));
  }

  std::vector<OutputType> currentInvariants(atomInvariants->size());
  std::copy(atomInvariants->begin(), atomInvariants->end(),
            currentInvariants.begin());
  // will hold bit ids calculated this round to be used as invariants next
  // round
  std::vector<OutputType> nextLayerInvariants(nAtoms);

  // will hold up to date invariants of neighboring atoms with bond
  // types, these invariants hold information from atoms around radius
  // as big as current layer around the current atom
  std::vector<std::pair<int32_t, uint32_t>> neighborhoodInvariants;
  // Max number of neighbors expected.
  neighborhoodInvariants.reserve(8);

  boost::dynamic_bitset<> includeAtoms(nAtoms);
  if (fromAtoms) {
    for (auto idx : *fromAtoms) {
      includeAtoms.set(idx, 1);
    }
  } else {
    includeAtoms.set();
  }

  boost::dynamic_bitset<> chiralAtoms(nAtoms);

  // the number of 64-bit words in a neighborhood, which has one bit per bond
  const size_t numWords = (mol.getNumBonds() + 63) / 64;
  // these are the neighborhoods that have already been added
  // to the fingerprint. An atom adds at most one per layer, and each of them
  // has more bonds than the one before.
  NeighborhoodSet neighborhoods(
      numWords,
      size_t(nAtoms) * std::min(morganArguments->d_radius, mol.getNumBonds()));
  // these are the environments around each atom, one after another:
  std::vector<std::uint64_t> atomNeighborhoods(nAtoms * numWords);
  // holds bonds in the environment (neighborhood) for the current layer for
  // each atom, starts with the immediate neighbors of atoms and expands
  // with every iteration
  std::vector<std::uint64_t> roundAtomNeighborhoods = atomNeighborhoods;
  boost::dynamic_bitset<> deadAtoms(nAtoms);

  // if df_onlyNonzeroInvariants is set order the atoms to make sure atoms
  // with zero invariants are processed last so that in case of duplicate
  // environments atoms with non-zero invariants are used
  std::vector<unsigned int> atomOrder(nAtoms);
  if (morganArguments->df_onlyNonzeroInvariants) {
    std::vector<std::pair<int32_t, uint32_t>> ordering;
    for (unsigned int i = 0; i < nAtoms; ++i) {
      if (!currentInvariants[i]) {
        ordering.emplace_back(1, i);
      } else {
        ordering.emplace_back(0, i);
      }
    }
    std::sort(ordering.begin(), ordering.end());
    for (unsigned int i = 0; i < nAtoms; ++i) {
      atomOrder[i] = ordering[i].second;
    }
  } else {
    for (unsigned int i = 0; i < nAtoms; ++i) {
      atomOrder[i] = i;
    }
  }

  // add the round 0 invariants to the result
  for (unsigned int i = 0; i < nAtoms; ++i) {
    if (includeAtoms[i]) {
      if (!morganArguments->df_onlyNonzeroInvariants || currentInvariants[i]) {
        result.push_back(
            new MorganAtomEnv<OutputType>(currentInvariants[i], i, 0, &mol));
      }
    }
  }

  // the atoms with a neighborhood in the current layer
  std::vector<unsigned int> atomsThisRound;
  atomsThisRound.reserve(nAtoms);

  // now do our subsequent rounds:
  for (unsigned int layer = 0; layer < morganArguments->d_radius; ++layer) {
    atomsThisRound.clear();
    for (auto atomIdx : atomOrder) {
      // skip atoms which will not generate unique environments
      // (neighborhoods) anymore
      if (!deadAtoms[atomIdx]) {
        const Atom *tAtom = mol.getAtomWithIdx(atomIdx);
        if (!tAtom->getDegree()) {
          deadAtoms.set(atomIdx, 1);
          continue;
        }

        ROMol::OEDGE_ITER beg, end;
        boost::tie(beg, end) = mol.getAtomBonds(tAtom);

        // add up to date invariants of neighbors
        // This should keep capacity, so reallocation only triggers if we
        // haven't seen a molecule of this size.
        neighborhoodInvariants.clear();

        auto *neighborhood = &roundAtomNeighborhoods[atomIdx * numWords];
        while (beg != end) {
          const Bond *bond = mol[*beg];
          neighborhood[bond->getIdx() / 64] |= std::uint64_t(1)
                                               << (bond->getIdx() % 64);

          unsigned int oIdx = bond->getOtherAtomIdx(atomIdx);
          const auto *otherNeighborhood = &atomNeighborhoods[oIdx * numWords];
          for (size_t i = 0; i < numWords; ++i) {
            neighborhood[i] |= otherNeighborhood[i];
          }

          auto bt = static_cast<int32_t>((*bondInvariants)[bond->getIdx()]);
          neighborhoodInvariants.push_back(
              std::make_pair(bt, currentInvariants[oIdx]));

          ++beg;
        }

        // sort the neighbor list:
        std::sort(neighborhoodInvariants.begin(), neighborhoodInvariants.end());
        // and now calculate the new invariant and test if the atom is newly
        // "chiral"
        std::uint32_t invar = layer;
        gboost::hash_combine(invar, currentInvariants[atomIdx]);
        bool looksChiral = (tAtom->getChiralTag() != Atom::CHI_UNSPECIFIED);
        for (std::vector<std::pair<int32_t, uint32_t>>::const_iterator it =
                 neighborhoodInvariants.begin();
             it != neighborhoodInvariants.end(); ++it) {
          // add the contribution to the new invariant:
          gboost::hash_combine(invar, *it);

          // check our "chirality":
          if (morganArguments->df_includeChirality && looksChiral &&
              !chiralAtoms[atomIdx]) {
            if (it->first != static_cast<int32_t>(Bond::SINGLE)) {
              looksChiral = false;
            } else if (it != neighborhoodInvariants.begin() &&
                       it->second == (it - 1)->second) {
              looksChiral = false;
            }
          }
        }

        if (morganArguments->df_includeChirality && looksChiral) {
          chiralAtoms[atomIdx] = 1;
          // add an extra value to the invariant to reflect chirality:
          std::string cip = "";
          tAtom->getPropIfPresent(common_properties::_CIPCode, cip);
          if (cip == "R") {
            gboost::hash_combine(invar, 3);
          } else if (cip == "S") {
            gboost::hash_combine(invar, 2);
          } else {
            gboost::hash_combine(invar, 1);
          }
        }

        // this rounds bit id will be next rounds atom invariant, so we save
        // it here
        nextLayerInvariants[atomIdx] = static_cast<OutputType>(invar);

        atomsThisRound.push_back(atomIdx);
      }
    }

    // order the atoms by neighborhood, bit id, and atom id. The last word of a
    // neighborhood is the most significant one.
    std::sort(atomsThisRound.begin(), atomsThisRound.end(),
              [&](unsigned int a, unsigned int b) {
                const auto *aWords = &roundAtomNeighborhoods[a * numWords];
                const auto *bWords = &roundAtomNeighborhoods[b * numWords];
                for (size_t i = numWords; i-- > 0;) {
                  if (aWords[i] != bWords[i]) {
                    return aWords[i] < bWords[i];
                  }
                }
                return std::tie(nextLayerInvariants[a], a) <
                       std::tie(nextLayerInvariants[b], b);
              });
    for (auto atomIdx : atomsThisRound) {
      const auto *neighborhood = &roundAtomNeighborhoods[atomIdx * numWords];
      // if we haven't seen this exact environment before, add it to the
      // result
      if (morganArguments->df_includeRedundantEnvironments ||
          !neighborhoods.contains(neighborhood)) {
        if (!morganArguments->df_onlyNonzeroInvariants ||
            (*atomInvariants)[atomIdx]) {
          if (includeAtoms[atomIdx]) {
            result.push_back(new MorganAtomEnv<OutputType>(
                nextLayerInvariants[atomIdx], atomIdx, layer + 1, &mol));
            neighborhoods.insert(neighborhood);
          }
        }
      } else {
        // we have seen this exact environment before, this atom
        // is now out of consideration:
        deadAtoms[atomIdx] = 1;
      }
    }

    // the invariants from this round become the next round invariants:
    currentInvariants.swap(nextLayerInvariants);
    std::fill(nextLayerInvariants.begin(), nextLayerInvariants.end(), 0);

    // this rounds calculated neighbors will be next rounds initial neighbors,
    // so the radius can grow every iteration
    atomNeighborhoods = roundAtomNeighborhoods;
  }

  return result;
}

template <typename OutputType>
std::string MorganEnvGenerator<OutputType>::infoString() const {
  return "MorganEnvironmentGenerator";
}
template <typename OutputType>
void MorganEnvGenerator<OutputType>::toJSON(
    boost::property_tree::ptree &pt) const {
  pt.put("type", "MorganEnvGenerator");
  AtomEnvironmentGenerator<OutputType>::toJSON(pt);
}

template <typename OutputType>
void MorganEnvGenerator<OutputType>::fromJSON(
    const boost::property_tree::ptree &pt) {
  AtomEnvironmentGenerator<OutputType>::fromJSON(pt);
}

template <typename OutputType>
FingerprintGenerator<OutputType> *getMorganGenerator(
    const MorganArguments &args,
    AtomInvariantsGenerator *atomInvariantsGenerator,
    BondInvariantsGenerator *bondInvariantsGenerator, bool ownsAtomInvGen,
    bool ownsBondInvGen) {
  AtomEnvironmentGenerator<OutputType> *morganEnvGenerator =
      new MorganEnvGenerator<OutputType>();

  bool ownsAtomInvGenerator = ownsAtomInvGen;
  if (!atomInvariantsGenerator) {
    atomInvariantsGenerator = new MorganAtomInvGenerator();
    ownsAtomInvGenerator = true;
  }

  bool ownsBondInvGenerator = ownsBondInvGen;
  if (!bondInvariantsGenerator) {
    bondInvariantsGenerator = new MorganBondInvGenerator(
        args.df_useBondTypes, args.df_includeChirality);
    ownsBondInvGenerator = true;
  }

  return new FingerprintGenerator<OutputType>(
      morganEnvGenerator, new MorganArguments(args), atomInvariantsGenerator,
      bondInvariantsGenerator, ownsAtomInvGenerator, ownsBondInvGenerator);
}

template <typename OutputType>
FingerprintGenerator<OutputType> *getMorganGenerator(
    unsigned int radius, bool countSimulation, bool includeChirality,
    bool useBondTypes, bool onlyNonzeroInvariants,
    bool includeRedundantEnvironments,
    AtomInvariantsGenerator *atomInvariantsGenerator,
    BondInvariantsGenerator *bondInvariantsGenerator, std::uint32_t fpSize,
    std::vector<std::uint32_t> countBounds, bool ownsAtomInvGen,
    bool ownsBondInvGen) {
  MorganArguments arguments(radius, countSimulation, includeChirality,
                            onlyNonzeroInvariants, countBounds, fpSize,
                            includeRedundantEnvironments, useBondTypes);

  return getMorganGenerator<OutputType>(arguments, atomInvariantsGenerator,
                                        bondInvariantsGenerator, ownsAtomInvGen,
                                        ownsBondInvGen);
}

template RDKIT_FINGERPRINTS_EXPORT FingerprintGenerator<std::uint32_t>
    *getMorganGenerator(const MorganArguments &, AtomInvariantsGenerator *,
                        BondInvariantsGenerator *, bool, bool);
template RDKIT_FINGERPRINTS_EXPORT FingerprintGenerator<std::uint64_t>
    *getMorganGenerator(const MorganArguments &, AtomInvariantsGenerator *,
                        BondInvariantsGenerator *, bool, bool);

template RDKIT_FINGERPRINTS_EXPORT FingerprintGenerator<std::uint32_t> *
getMorganGenerator(unsigned int radius, bool countSimulation,
                   bool includeChirality, bool useBondTypes,
                   bool onlyNonzeroInvariants,
                   bool includeRedundantEnvironments,
                   AtomInvariantsGenerator *atomInvariantsGenerator,
                   BondInvariantsGenerator *bondInvariantsGenerator,
                   std::uint32_t fpSize, std::vector<std::uint32_t> countBounds,
                   bool ownsAtomInvGen, bool ownsBondInvGen);

template RDKIT_FINGERPRINTS_EXPORT FingerprintGenerator<std::uint64_t> *
getMorganGenerator(unsigned int radius, bool countSimulation,
                   bool includeChirality, bool useBondTypes,
                   bool onlyNonzeroInvariants,
                   bool includeRedundantEnvironments,
                   AtomInvariantsGenerator *atomInvariantsGenerator,
                   BondInvariantsGenerator *bondInvariantsGenerator,
                   std::uint32_t fpSize, std::vector<std::uint32_t> countBounds,
                   bool ownsAtomInvGen, bool ownsBondInvGen);

}  // namespace MorganFingerprint
}  // namespace RDKit
