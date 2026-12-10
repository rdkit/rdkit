//
// Copyright (C) David Cosgrove 2024.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

// This file declares an abstract base class for searching a synthon
// space.  Concrete base classes include SynthonSpaceSubstructureSearcher
// and SynthonSpaceFingerprintSearcher.

#ifndef SYNTHONSPACESEARCHER_H
#define SYNTHONSPACESEARCHER_H

#include <atomic>
#include <chrono>
#include <functional>
#include <mutex>
#include <random>
#include <unordered_set>

#include <RDGeneral/export.h>
#include <GraphMol/ROMol.h>
#include <GraphMol/SynthonSpaceSearch/SynthonSpace.h>
#include <GraphMol/SynthonSpaceSearch/SynthonSpaceHitSet.h>
#include <GraphMol/SynthonSpaceSearch/SearchResults.h>

using Clock = std::chrono::steady_clock;
using TimePoint = std::chrono::time_point<Clock>;

namespace RDKit {

namespace SynthonSpaceSearch {

// Abstract base class for searching the SynthonSpace.
class SynthonSpaceSearcher {
 public:
  SynthonSpaceSearcher() = delete;
  SynthonSpaceSearcher(const ROMol &query,
                       const SynthonSpaceSearchParams &params,
                       SynthonSpace *space);
  SynthonSpaceSearcher(const SynthonSpaceSearcher &other) = delete;
  SynthonSpaceSearcher(SynthonSpaceSearcher &&other) = delete;
  SynthonSpaceSearcher &operator=(const SynthonSpaceSearcher &other) = delete;
  SynthonSpaceSearcher &operator=(SynthonSpaceSearcher &&other) = delete;

  virtual ~SynthonSpaceSearcher() = default;

  SearchResults search(ThreadMode threadMode);
  void search(const SearchResultCallback &cb, ThreadMode threadMode);
  // Take the contents of d_params.possibleHitsFile between the
  // given lines, build them, check against the query and return
  // any that match.
  SearchResults checkPossibleHits(std::uint64_t startLine,
                                  std::uint64_t finishLine);
  // Check until maxNewHits distinct names outside excludedNames are found.
  SearchResults checkPossibleHits(
      std::uint64_t startLine, std::uint64_t finishLine,
      const std::unordered_set<std::string> &excludedNames,
      std::uint64_t maxNewHits);

  SynthonSpace *getSpace() const { return d_space; }
  const ROMol &getQuery() const { return d_query; }
  const SynthonSpaceSearchParams &getParams() const { return d_params; }

  // Do the search of this fragSet against the SynthonSet in the
  // appropriate way, for example by substructure or fingerprint
  // similarity.
  virtual std::vector<std::unique_ptr<SynthonSpaceHitSet>> searchFragSet(
      const std::vector<std::shared_ptr<ROMol>> &fragSet,
      const SynthonSet &reaction) const = 0;

  // Make the hit, constructed from a specific combination of
  // synthons in the hitset, and verify that it matches the
  // query in the appropriate way.  There'll be 1 entry in synthNums
  // for each synthon list in the hitset.  Returns an empty pointer
  // if the hit isn't accepted for whatever reason.
  std::unique_ptr<ROMol> buildAndVerifyHit(
      const SynthonSpaceHitSet *hitset, const std::vector<size_t> &synthNums);

  // Checks that the given molecule is definitely a hit according to
  // the derived class' criteria.  This function checks the chiralAtomCount
  // if appropriate, which required a non-const ROMol.  Some derived classes
  // will also update d_bestHitFound.
  virtual bool verifyHit(ROMol &mol, const std::string &,
                         const std::vector<const std::string *> &);

 protected:
  // Build the hit, as used by buildAndVerifyHit.  Fills in the synthon
  // names, assuming the vector is already the correct size.
  virtual std::unique_ptr<ROMol> buildHit(
      const SynthonSpaceHitSet *hitset, const std::vector<size_t> &synthNums,
      std::vector<const std::string *> &synthNames) const;

  // Compute an approximate similarity between the hit and query.  It's used
  // to sort the possible hits in descending approximate similarity to try
  // and get the most similar hits to the top of the list.  It will probably
  // be the same one as used in quickVerify, if appropriate.
  virtual double approxSimilarity(
      const SynthonSpaceHitSet *hitset,
      const std::vector<size_t> &synthNums) const = 0;

  // Do a check against number of heavy atoms etc. if options call for it
  // which can be done without having to build the full molecule from the
  // synthons. Some of the search methods (fingerprints, for example) can do
  // additional quick checks on whether this set of synthons can match the query
  // without building the full molecule.
  virtual bool quickVerify(const SynthonSpaceHitSet *hitset,
                           const std::vector<size_t> &synthNums) const;

  // If the similarity found is greater than d_bestSimilarity, replace
  // d_bestHitFound with a copy of possBest and update d_bestSimilarity.
  void updateBestHitSoFar(const ROMol &possBest, double sim);
  double getBestSimilaritySoFar() const {
    std::lock_guard lock{d_bestHitsMutex};
    return d_bestSimilarity;
  }

  void makeHitsFromToTry(
      const std::vector<
          std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>> &toTry,
      const TimePoint *endTime, std::vector<std::unique_ptr<ROMol>> &results,
      std::atomic<std::int64_t> &numHitsFound,
      std::uint64_t &numPossHitsWritten);

  // Passed to details::splitMolecule to determine how the fragment
  // sets are uniquified.
  FragSetUniquifyMode d_fragSetUniquifyMode{FragSetUniquifyMode::BySmiles};

 private:
  std::unique_ptr<std::mt19937> d_randGen;

  const ROMol d_query;
  const SynthonSpaceSearchParams d_params;
  SynthonSpace *d_space;
  std::unique_ptr<ROMol> d_bestHitFound;
  double d_bestSimilarity{0.0};

  // This for updating d_bestHitFound and d_bestSimilarity
  mutable std::mutex d_bestHitsMutex;

  // Generally, the search needs the query fragmented into no more than
  // the largest number synthon sets in any reaction.  Substructure search
  // needs more than that, sometimes.
  virtual unsigned int getNumQueryFragmentsRequired();
  // Some of the search methods might need extra setup of the fragment
  // sets.  The FingerprintSearcher, for example, needs fingerprints
  // for all the fragments.  The SubstructureSearcher needs connector
  // regions and information about them.
  virtual bool extraSearchSetup(
      std::vector<std::vector<std::shared_ptr<ROMol>>> &, const TimePoint *) {
    return true;
  }

  std::vector<std::unique_ptr<SynthonSpaceHitSet>> assembleHitSets(
      const TimePoint *endTime, bool &timedOut, std::uint64_t &totHits,
      ThreadMode threadMode);

  std::vector<std::unique_ptr<SynthonSpaceHitSet>> doTheSearch(
      std::vector<std::vector<std::shared_ptr<ROMol>>> &fragSets,
      const TimePoint *endTime, bool &timedOut, std::uint64_t &totHits,
      ThreadMode threadMode);

  // Build the molecules from the synthons identified in hitsets.
  // Checks that all the results produced match the
  // query.  Duplicates by name are not returned,
  // but duplicate SMILES from different reactions will be.
  // Hitsets will be re-ordered on exit.
  void buildHits(std::vector<std::unique_ptr<SynthonSpaceHitSet>> &hitsets,
                 const TimePoint *endTime, bool &timedOut,
                 std::vector<std::unique_ptr<ROMol>> &results);
  void buildAllHits(
      const std::vector<std::unique_ptr<SynthonSpaceHitSet>> &hitsets,
      const TimePoint *endTime, bool &timedOut,
      std::vector<std::unique_ptr<ROMol>> &results);
  void sortToTryByApproxSimilarity(
      std::vector<std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>>
          &toTry) const;
  virtual void processToTrySet(
      std::vector<std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>>
          &toTry,
      const TimePoint *endTime, std::vector<std::unique_ptr<ROMol>> &results,
      std::atomic<std::int64_t> &numHitsFound,
      std::uint64_t &numPossHitsWritten);

  // get the subset of synthons for the given reaction to use for this
  // enumeration.
  std::vector<std::vector<ROMol *>> getSynthonsToUse(
      const std::vector<boost::dynamic_bitset<>> &synthonsToUse,
      const std::string &reaction_id) const;
};

}  // namespace SynthonSpaceSearch
}  // namespace RDKit
#endif  // SYNTHONSPACESEARCHER_H
