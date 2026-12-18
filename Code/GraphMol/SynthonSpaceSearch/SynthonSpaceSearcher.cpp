//
// Copyright (C) David Cosgrove 2024.
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <atomic>
#include <future>
#include <random>
#include <thread>
#include <boost/algorithm/string.hpp>
#include <boost/random/discrete_distribution.hpp>
#include <boost/unordered/unordered_flat_set.hpp>

#include <GraphMol/Chirality.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/CIPLabeler/Descriptor.h>
#include <GraphMol/ChemTransforms/ChemTransforms.h>
#include <GraphMol/FileParsers/FileWriters.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/SynthonSpaceSearch/ProgressBar.h>
#include <GraphMol/SynthonSpaceSearch/SynthonSpaceSearch_details.h>
#include <GraphMol/SynthonSpaceSearch/SynthonSpaceSearcher.h>
#include <RDGeneral/ControlCHandler.h>
#include <RDGeneral/RDThreads.h>

namespace RDKit::SynthonSpaceSearch {

SynthonSpaceSearcher::SynthonSpaceSearcher(
    const ROMol &query, const SynthonSpaceSearchParams &params,
    SynthonSpace *space)
    : d_query(query), d_params(params), d_space(space) {
  if (d_params.maxHits < -1 || d_params.hitStart < 0) {
    throw std::invalid_argument("Invalid maxHits or hitStart.");
  }
  if (d_params.randomSample && d_params.maxHits == -1) {
    throw std::runtime_error(
        "Random sample is incompatible with maxHits of -1.");
  }
  if (d_params.randomSample) {
    if (!d_randGen) {
      if (d_params.randomSeed == -1) {
        std::random_device rd;
        d_randGen = std::make_unique<std::mt19937>(rd());
      } else {
        d_randGen = std::make_unique<std::mt19937>(d_params.randomSeed);
      }
    }
  }
  // For the fragmentation, it is often useful to be able to keep track of the
  // original indices.
  for (const auto atom : getQuery().atoms()) {
    atom->setProp<unsigned int>("ORIG_IDX", atom->getIdx());
  }
  for (const auto bond : getQuery().bonds()) {
    bond->setProp<unsigned int>("ORIG_IDX", bond->getIdx());
  }
}

SearchResults SynthonSpaceSearcher::search(const ThreadMode threadMode) {
  ControlCHandler::reset();
  std::vector<std::unique_ptr<ROMol>> results;
  const TimePoint *endTime = nullptr;
  TimePoint endTimePt;
  if (d_params.timeOut > 0) {
    const auto now = Clock::now();
    const auto remaining =
        std::chrono::duration_cast<std::chrono::seconds>(TimePoint::max() - now)
            .count();
    endTimePt = d_params.timeOut > static_cast<std::uint64_t>(remaining)
                    ? TimePoint::max()
                    : now + std::chrono::seconds(d_params.timeOut);
    endTime = &endTimePt;
  }
  bool timedOut = false;
  std::uint64_t totHits = 0;
  auto allHits = assembleHitSets(endTime, timedOut, totHits, threadMode);
  if (!timedOut && !ControlCHandler::getGotSignal() && d_params.buildHits) {
    buildHits(allHits, endTime, timedOut, results);
  }
  timedOut = timedOut || details::checkTimeOut(endTime);
  return SearchResults{std::move(results), std::move(d_bestHitFound), totHits,
                       timedOut, ControlCHandler::getGotSignal()};
}

void SynthonSpaceSearcher::search(const SearchResultCallback &cb,
                                  const ThreadMode threadMode) {
  bool timedOut = false;
  const TimePoint *endTime = nullptr;
  std::uint64_t totHits = 0;
  auto allHits = assembleHitSets(endTime, timedOut, totHits, threadMode);
  std::sort(allHits.begin(), allHits.end(),
            [](const auto &hs1, const auto &hs2) -> bool {
              if (hs1->d_reaction->getId() == hs2->d_reaction->getId()) {
                return hs1->numHits < hs2->numHits;
              }
              return hs1->d_reaction->getId() < hs2->d_reaction->getId();
            });

  // from buildAllhits
  std::vector<std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>> toTry;
  bool stop = false;  // set by callback
  std::atomic<std::int64_t> numHitsFound = 0;
  std::uint64_t numPossHitsFound = 0;
  // Each hitset contains possible hits from a single SynthonSet.
  for (const auto &hitset : allHits) {
    // Set up the stepper to move through the synthons.
    std::vector<size_t> numSynthons;
    numSynthons.reserve(hitset->synthonsToUse.size());
    for (auto &stu : hitset->synthonsToUse) {
      numSynthons.push_back(stu.size());
    }
    details::Stepper stepper(numSynthons);

    const auto &reaction = getSpace()->getReaction(hitset->d_reaction->getId());
    std::vector<size_t> theseSynthNums(reaction->getSynthons().size(), 0);
    // process the synthons
    while (stepper.d_currState[0] != numSynthons[0]) {
      toTry.emplace_back(hitset.get(), stepper.d_currState);
      if (toTry.size() == d_params.toTryChunkSize) {
        std::vector<std::unique_ptr<ROMol>> partResults;
        processToTrySet(toTry, endTime, partResults, numHitsFound,
                        numPossHitsFound);
        stop = cb(partResults);
        toTry.clear();
        if (stop ||
            (d_params.maxHits != -1 && numHitsFound >= d_params.maxHits)) {
          break;
        }
      }
      stepper.step();
    }
    if (stop || (d_params.maxHits != -1 && numHitsFound >= d_params.maxHits)) {
      break;
    }
  }

  // Do any remaining.
  if ((d_params.maxHits == -1 || numHitsFound < d_params.maxHits) && !stop &&
      !toTry.empty()) {
    std::vector<std::unique_ptr<ROMol>> partResults;
    processToTrySet(toTry, endTime, partResults, numHitsFound,
                    numPossHitsFound);
    cb(partResults);
  }
}

namespace {
std::vector<std::pair<std::string, std::string>> readPossHitsLines(
    const std::string &possHitsFile, const std::uint64_t startLine,
    std::uint64_t finishLine) {
  std::vector<std::pair<std::string, std::string>> retLines;
  if (finishLine != std::numeric_limits<std::uint64_t>::max()) {
    retLines.reserve(finishLine - startLine);
  }
  std::ifstream ifs(possHitsFile.c_str());
  if (!ifs) {
    BOOST_LOG(rdErrorLog) << "Possible hits file " << possHitsFile
                          << " not found, so no results generated."
                          << std::endl;
    return retLines;
  }
  std::string smiles, name, wholeLine;
  for (std::uint64_t i = 0; i < startLine; ++i) {
    std::getline(ifs, wholeLine);
  }
  for (std::uint64_t i = startLine; i < finishLine; ++i) {
    if (!std::getline(ifs, wholeLine)) {
      break;
    }
    if (wholeLine.empty()) {
      continue;
    }
    std::vector<std::string> lineBits;
    boost::split(lineBits, wholeLine, boost::is_any_of("\t "),
                 boost::token_compress_on);
    if (lineBits.empty()) {
      continue;
    }
    if (lineBits.size() == 1) {
      lineBits.push_back("");
    }
    retLines.push_back(std::make_pair(lineBits[0], lineBits[1]));
  }
  return retLines;
}

void dismantleName(const std::string &name, std::string &rxnId,
                   std::vector<std::string> &synthNames,
                   std::vector<const std::string *> &synthNamesPtrs) {
  boost::split(synthNames, name, boost::is_any_of(";"));
  if (synthNames.empty()) {
    rxnId = "InvalidName";
    BOOST_LOG(rdWarningLog) << "Invalid product name " << name << std::endl;
    return;
  }
  rxnId = synthNames.back();
  synthNames.pop_back();
  synthNamesPtrs.resize(synthNames.size());
  std::ranges::transform(
      synthNames, synthNamesPtrs.begin(),
      [](const std::string &sn) -> const std::string * { return &sn; });
}

void checkPossibleHitsPart(
    const std::vector<std::pair<std::string, std::string>> &checkLines,
    std::atomic<std::int64_t> &mostRecentLine, SynthonSpaceSearcher *searcher,
    std::vector<std::unique_ptr<ROMol>> &allResultMols,
    std::unique_ptr<ProgressBar> &pbar) {
  const std::int64_t lastLine = checkLines.size();
  MolzipParams mzparams;
  mzparams.label = MolzipLabel::Isotope;
  mzparams.alignCoordinates = false;

  while (true) {
    const std::int64_t nextLine = ++mostRecentLine;
    if (nextLine >= lastLine) {
      break;
    }
    auto &[smiles, name] = checkLines[nextLine];
    auto mol = v2::SmilesParse::MolFromSmiles(smiles);
    std::unique_ptr<ROMol> prod;
    try {
      prod = molzip(*mol, mzparams);
      MolOps::sanitizeMol(*static_cast<RWMol *>(prod.get()));
    } catch (std::exception &e) {
      std::cout << "Failed to zip " << MolToSmiles(*mol) << " for " << name
                << " because " << std::endl
                << e.what() << std::endl;
      continue;
    }
    prod->setProp<std::string>(common_properties::_Name, name);
    // Verify hit needs a dismantled name
    std::string rxnId;
    std::vector<std::string> synthNames;
    std::vector<const std::string *> synthNamePtrs;
    dismantleName(name, rxnId, synthNames, synthNamePtrs);
    if (searcher->verifyHit(*prod, rxnId, synthNamePtrs)) {
      allResultMols[nextLine] = std::move(prod);
    }
    if (pbar) {
      pbar->increment();
    }
  }
}

void sortHits(std::vector<std::unique_ptr<ROMol>> &hits) {
  if (!hits.empty() && hits.front()->hasProp("Similarity")) {
    std::sort(hits.begin(), hits.end(),
              [](const std::unique_ptr<ROMol> &lhs,
                 const std::unique_ptr<ROMol> &rhs) {
                const auto lsim = lhs->getProp<double>("Similarity");
                const auto rsim = rhs->getProp<double>("Similarity");
                if (lsim == rsim) {
                  return lhs->getNumAtoms() < rhs->getNumAtoms();
                }
                return lsim > rsim;
              });
  }
}
}  // namespace

SearchResults SynthonSpaceSearcher::checkPossibleHits(
    std::uint64_t startLine, std::uint64_t finishLine) {
  if (getParams().possibleHitsFile.empty()) {
    BOOST_LOG(rdWarningLog)
        << "No possible hits file given, so no results generated." << std::endl;
    return SearchResults();
  }
  auto checkLines =
      readPossHitsLines(getParams().possibleHitsFile, startLine, finishLine);
  if (checkLines.empty()) {
    return SearchResults();
  }
  std::vector<std::unique_ptr<ROMol>> resultMols(checkLines.size());
  std::atomic<std::int64_t> mostRecentLine = -1;
  const unsigned int numThreads = getNumThreadsToUse(getParams().numThreads);
  std::unique_ptr<ProgressBar> pbar;
  if (getParams().useProgressBar) {
    std::cout << "\nBuilding and checking " << checkLines.size()
              << " potential hits." << std::endl;
    pbar.reset(new ProgressBar(getParams().useProgressBar, checkLines.size()));
  }
  if (numThreads > 1) {
    std::vector<std::future<void>> tg;
    for (unsigned int i = 0; i < numThreads; ++i) {
      tg.emplace_back(std::async(std::launch::async, checkPossibleHitsPart,
                                 std::ref(checkLines), std::ref(mostRecentLine),
                                 this, std::ref(resultMols), std::ref(pbar)));
    }
    for (auto &fut : tg) {
      fut.get();
    }
  } else {
    checkPossibleHitsPart(checkLines, mostRecentLine, this, resultMols, pbar);
  }

  resultMols.erase(std::remove_if(resultMols.begin(), resultMols.end(),
                                  [](const std::unique_ptr<ROMol> &r) {
                                    return !static_cast<bool>(r);
                                  }),
                   resultMols.end());
  sortHits(resultMols);

  return SearchResults{std::move(resultMols), std::move(d_bestHitFound),
                       checkLines.size(), false,
                       ControlCHandler::getGotSignal()};
}

SearchResults SynthonSpaceSearcher::checkPossibleHits(
    std::uint64_t startLine, std::uint64_t finishLine,
    const std::unordered_set<std::string> &excludedNames,
    std::uint64_t maxNewHits) {
  if (getParams().possibleHitsFile.empty() || !maxNewHits) {
    return SearchResults();
  }
  const auto checkLines =
      readPossHitsLines(getParams().possibleHitsFile, startLine, finishLine);
  auto seen = excludedNames;
  std::vector<std::unique_ptr<ROMol>> results;
  const unsigned int numThreads = getNumThreadsToUse(getParams().numThreads);
  std::unique_ptr<ProgressBar> pbar;
  if (getParams().useProgressBar && !checkLines.empty()) {
    std::cout << "\nBuilding and checking up to " << checkLines.size()
              << " potential hits." << std::endl;
    pbar.reset(new ProgressBar(true, checkLines.size()));
  }
  // Batches preserve input order and allow parallel verification. Grow batches
  // for selective queries to avoid launching a new set of workers every 64
  // rows, while bounding extra work after enough unique hits have been found.
  size_t batchSize = 64;
  for (size_t begin = 0; begin < checkLines.size() &&
                         results.size() < maxNewHits &&
                         !ControlCHandler::getGotSignal();) {
    const auto end = begin + std::min(batchSize, checkLines.size() - begin);
    std::vector<std::pair<std::string, std::string>> batch(
        checkLines.begin() + begin, checkLines.begin() + end);
    std::vector<std::unique_ptr<ROMol>> batchResults(batch.size());
    std::atomic<std::int64_t> mostRecentLine = -1;
    if (numThreads > 1) {
      std::vector<std::future<void>> futures;
      for (unsigned int i = 0; i < std::min<size_t>(numThreads, batch.size());
           ++i) {
        futures.emplace_back(
            std::async(std::launch::async, checkPossibleHitsPart,
                       std::ref(batch), std::ref(mostRecentLine), this,
                       std::ref(batchResults), std::ref(pbar)));
      }
      for (auto &future : futures) {
        future.get();
      }
    } else {
      checkPossibleHitsPart(batch, mostRecentLine, this, batchResults, pbar);
    }
    for (auto &mol : batchResults) {
      if (mol &&
          seen.insert(mol->getProp<std::string>(common_properties::_Name))
              .second) {
        results.push_back(std::move(mol));
        if (results.size() >= maxNewHits) {
          break;
        }
      }
    }
    begin = end;
    batchSize = std::min<size_t>(batchSize * 2, 8192);
  }
  return SearchResults{std::move(results), std::move(d_bestHitFound),
                       checkLines.size(), false,
                       ControlCHandler::getGotSignal()};
}

std::unique_ptr<ROMol> SynthonSpaceSearcher::buildHit(
    const SynthonSpaceHitSet *hitset, const std::vector<size_t> &synthNums,
    std::vector<const std::string *> &synthNames) const {
  std::vector<const ROMol *> synths(synthNums.size());
  for (size_t i = 0; i < synthNums.size(); i++) {
    synths[i] =
        hitset->synthonsToUse[i][synthNums[i]].second->getOrigMol().get();
    synthNames[i] = &hitset->synthonsToUse[i][synthNums[i]].first;
  }
  return details::buildProduct(synths);
}

std::unique_ptr<ROMol> SynthonSpaceSearcher::buildAndVerifyHit(
    const SynthonSpaceHitSet *hitset, const std::vector<size_t> &synthNums) {
  std::unique_ptr<ROMol> prod;
  if (!quickVerify(hitset, synthNums)) {
    return prod;
  }
  std::vector<const std::string *> synthNames(synthNums.size());
  prod = buildHit(hitset, synthNums, synthNames);
  if (!prod) {
    return prod;
  }

  // Do a final check of the whole thing.  It can happen that the
  // fragments match synthons but the final product doesn't match.
  // A key example is when the 2 synthons come together to form an
  // aromatic ring.  For substructure searching, an aliphatic query
  // can match the aliphatic synthon so they are selected as a hit,
  // but the final aromatic ring isn't a match.
  // E.g. Cc1cccc(C(=O)N[1*])c1N=[2*] and c1ccoc1C(=[2*])[1*]
  // making Cc1cccc2c(=O)[nH]c(-c3ccco3)nc12.  The query c1ccc(CN)o1
  // when split is a match to the synthons (c1ccc(C[1*])o1 and [1*]N)
  // but the product the hydroxyquinazoline is aromatic, at least in
  // the RDKit model so the N in the query doesn't match.
  if (!verifyHit(*prod, hitset->d_reaction->getId(), synthNames)) {
    prod.reset();
  }
  return prod;
}

namespace {

void searchReactionPart(
    const std::vector<std::vector<std::shared_ptr<ROMol>>> &fragments,
    const TimePoint *endTime, std::atomic<std::int64_t> &mostRecentFrag,
    const SynthonSpaceSearcher *searcher, const SynthonSet &reaction,
    std::vector<std::vector<std::unique_ptr<SynthonSpaceHitSet>>> &allSetHits,
    std::unique_ptr<ProgressBar> &pbar) {
  bool timedOut = false;
  int numTries = 1;

  const std::int64_t lastFrag = fragments.size();
  while (true) {
    const std::int64_t nextFrag = ++mostRecentFrag;
    if (nextFrag >= lastFrag) {
      break;
    }
    --numTries;
    if (!numTries) {
      timedOut = details::checkTimeOut(endTime);
      numTries = 100;
    }
    if (timedOut) {
      break;
    }
    allSetHits[nextFrag] =
        searcher->searchFragSet(fragments[nextFrag], reaction);
    if (pbar) {
      pbar->increment();
    }
  }
}

std::vector<std::unique_ptr<SynthonSpaceHitSet>> searchReaction(
    SynthonSpaceSearcher *searcher, const SynthonSet &reaction,
    const TimePoint *endTime, const unsigned numThreads,
    std::vector<std::vector<std::shared_ptr<ROMol>>> &fragments,
    std::unique_ptr<ProgressBar> &pbar) {
  std::vector<std::unique_ptr<SynthonSpaceHitSet>> hits;
  std::vector<std::vector<std::unique_ptr<SynthonSpaceHitSet>>> allSetHits(
      fragments.size());
  std::atomic<std::int64_t> mostRecentFrag = -1;
  if (numThreads > 1) {
    std::vector<std::thread> threads;
    for (unsigned int i = 0u;
         i < std::min(static_cast<size_t>(numThreads), fragments.size()); ++i) {
      threads.push_back(std::thread(searchReactionPart, std::ref(fragments),
                                    endTime, std::ref(mostRecentFrag), searcher,
                                    std::ref(reaction), std::ref(allSetHits),
                                    std::ref(pbar)));
    }
    for (auto &t : threads) {
      t.join();
    }
  } else {
    searchReactionPart(fragments, endTime, mostRecentFrag, searcher, reaction,
                       allSetHits, pbar);
  }
  for (auto &ash : allSetHits) {
    hits.insert(hits.end(), std::make_move_iterator(ash.begin()),
                std::make_move_iterator(ash.end()));
  }

  return hits;
}

void processReactions(
    SynthonSpaceSearcher *searcher,
    const std::vector<std::string> &reactionNames,
    std::vector<std::vector<std::shared_ptr<ROMol>>> &fragments,
    const TimePoint *endTime, std::atomic<std::int64_t> &mostRecentReaction,
    const std::int64_t lastReaction,
    std::vector<std::vector<std::unique_ptr<SynthonSpaceHitSet>>> &reactionHits,
    std::unique_ptr<ProgressBar> &pbar) {
  bool timedOut = false;

  while (true) {
    const std::int64_t thisR = ++mostRecentReaction;
    if (thisR > lastReaction) {
      break;
    }
    timedOut = details::checkTimeOut(endTime);
    if (timedOut) {
      break;
    }
    const auto &reaction =
        searcher->getSpace()->getReaction(reactionNames[thisR]);
    auto theseHits =
        searchReaction(searcher, *reaction, endTime, 1, fragments, pbar);
    reactionHits[thisR] = std::move(theseHits);
  }
}
}  // namespace

unsigned int SynthonSpaceSearcher::getNumQueryFragmentsRequired() {
  return getSpace()->getMaxNumSynthons();
}

std::vector<std::unique_ptr<SynthonSpaceHitSet>>
SynthonSpaceSearcher::assembleHitSets(const TimePoint *endTime, bool &timedOut,
                                      std::uint64_t &totHits,
                                      const ThreadMode threadMode) {
  std::vector<std::unique_ptr<ROMol>> results;
  auto fragments = details::splitMolecule(
      d_query, getNumQueryFragmentsRequired(), d_params.maxNumFragSets, endTime,
      d_params.numThreads, d_fragSetUniquifyMode, timedOut);
  if (timedOut || ControlCHandler::getGotSignal()) {
    return {};
  }
  if (!extraSearchSetup(fragments, endTime) ||
      ControlCHandler::getGotSignal()) {
    return {};
  }
  return doTheSearch(fragments, endTime, timedOut, totHits, threadMode);
}

std::vector<std::unique_ptr<SynthonSpaceHitSet>>
SynthonSpaceSearcher::doTheSearch(
    std::vector<std::vector<std::shared_ptr<ROMol>>> &fragSets,
    const TimePoint *endTime, bool &timedOut, std::uint64_t &totHits,
    const ThreadMode threadMode) {
  auto reactionNames = getSpace()->getReactionNames();
  std::vector<std::vector<std::unique_ptr<SynthonSpaceHitSet>>> reactionHits;
  if (threadMode == ThreadMode::ThreadFragments) {
    const unsigned int numThreads = getNumThreadsToUse(getParams().numThreads);
    // Do the reactions one at a time, parallelising the fragSet searches.
    // For the slower searches, this minimises the amount of time that
    // threads are left idle.  ThreadReactions runs the risk of 1 thread
    // doing all the work if all the hits come from 1 reaction.
    std::unique_ptr<ProgressBar> pbar;
    if (getParams().useProgressBar) {
      std::cout << "\nSearching fragment sets" << std::endl;
      pbar.reset(new ProgressBar(getParams().useProgressBar,
                                 reactionNames.size() * fragSets.size()));
    }
    for (const auto &reactionName : reactionNames) {
      const auto &reaction = getSpace()->getReaction(reactionName);
      reactionHits.push_back(
          searchReaction(this, *reaction, endTime, numThreads, fragSets, pbar));
    }
    if (pbar) {
      std::cout << std::endl;
    }
  } else {
    // Parallelise at the reaction level - each thread does all the fragSets
    // for a reaction in one go.  This is quicker for substructure searches.
    std::int64_t lastReaction = reactionNames.size() - 1;
    std::atomic<std::int64_t> mostRecentReaction = -1;
    reactionHits.resize(reactionNames.size());
    std::unique_ptr<ProgressBar> pbar;
    if (const auto numThreads = getNumThreadsToUse(d_params.numThreads);
        numThreads > 1) {
      std::vector<std::thread> threads;
      for (unsigned int i = 0u;
           i < std::min(static_cast<size_t>(numThreads), reactionNames.size());
           ++i) {
        threads.push_back(std::thread(
            processReactions, this, std::ref(reactionNames), std::ref(fragSets),
            endTime, std::ref(mostRecentReaction), lastReaction,
            std::ref(reactionHits), std::ref(pbar)));
      }
      for (auto &t : threads) {
        t.join();
      }
    } else {
      processReactions(this, reactionNames, fragSets, endTime,
                       mostRecentReaction, lastReaction, reactionHits, pbar);
    }
  }

  std::vector<std::unique_ptr<SynthonSpaceHitSet>> allHits;
  totHits = 0;
  constexpr auto maxCount = std::numeric_limits<std::uint64_t>::max();
  for (auto &hits : reactionHits) {
    for (const auto &hit : hits) {
      totHits += std::min(hit->numHits, maxCount - totHits);
    }
    allHits.insert(allHits.end(), std::make_move_iterator(hits.begin()),
                   std::make_move_iterator(hits.end()));
  }
  timedOut = details::checkTimeOut(endTime);
  return allHits;
}

bool SynthonSpaceSearcher::quickVerify(
    const SynthonSpaceHitSet *hitset,
    const std::vector<size_t> &synthNums) const {
  if (getParams().minHitHeavyAtoms || getParams().maxHitHeavyAtoms > -1) {
    unsigned int numHeavyAtoms = 0;
    for (unsigned int i = 0; i < synthNums.size(); ++i) {
      numHeavyAtoms +=
          hitset->synthonsToUse[i][synthNums[i]].second->getNumHeavyAtoms();
    }
    if (numHeavyAtoms < getParams().minHitHeavyAtoms ||
        (getParams().maxHitHeavyAtoms > -1 &&
         std::cmp_greater(numHeavyAtoms, getParams().maxHitHeavyAtoms))) {
      return false;
    }
  }
  if (getParams().minHitMolWt > 0.0 || getParams().maxHitMolWt > -1.0) {
    double molWt = 0.0;
    for (unsigned int i = 0; i < synthNums.size(); ++i) {
      molWt += hitset->synthonsToUse[i][synthNums[i]].second->getMolWt();
    }
    if (molWt < getParams().minHitMolWt ||
        (getParams().maxHitMolWt > 0.0 && molWt > getParams().maxHitMolWt)) {
      return false;
    }
  }
  if (getParams().minHitChiralAtoms || getParams().maxHitChiralAtoms > -1) {
    unsigned int numChiralAtoms = 0;
    unsigned int numExcDummies = 0;
    for (unsigned int i = 0; i < synthNums.size(); ++i) {
      numChiralAtoms +=
          hitset->synthonsToUse[i][synthNums[i]].second->getNumChiralAtoms();
      numExcDummies += hitset->synthonsToUse[i][synthNums[i]]
                           .second->getNumChiralAtomsExcDummies();
    }
    // numChiralAtoms is the upper bound on the number of chiral atoms in
    // the hit, numExcDummies the lower bound.
    if (numChiralAtoms < getParams().minHitChiralAtoms ||
        (getParams().maxHitChiralAtoms > -1 &&
         std::cmp_greater(numExcDummies, getParams().maxHitChiralAtoms))) {
      return false;
    }
  }
  return true;
}

void SynthonSpaceSearcher::updateBestHitSoFar(const ROMol &possBest,
                                              const double sim) {
  // Readers and the comparison must use the same mutex as the update. A
  // preliminary unlocked comparison races with other search workers.
  std::lock_guard lock{d_bestHitsMutex};
  if (sim > d_bestSimilarity) {
    d_bestSimilarity = sim;
    d_bestHitFound.reset(new ROMol(possBest));
    d_bestHitFound->setProp<double>("Similarity", sim);
  }
}

// It's conceivable that building the full molecule has changed the
// chiral atom count.
bool SynthonSpaceSearcher::verifyHit(ROMol &mol, const std::string &,
                                     const std::vector<const std::string *> &) {
  if (getParams().minHitChiralAtoms || getParams().maxHitChiralAtoms) {
    auto numChiralAtoms = details::countChiralAtoms(mol);
    if (numChiralAtoms < getParams().minHitChiralAtoms ||
        (getParams().maxHitChiralAtoms > -1 &&
         std::cmp_greater(numChiralAtoms, getParams().maxHitChiralAtoms))) {
      return false;
    }
  }
  return true;
}

namespace {
bool wroteEnoughPossibleHits(const SynthonSpaceSearchParams &params,
                             const std::uint64_t numPossHitsWritten) {
  if (!params.writePossibleHitsAndStop) {
    return false;
  }
  return numPossHitsWritten >= params.maxPossibleHitsToWrite;
}
}  // namespace

void SynthonSpaceSearcher::buildHits(
    std::vector<std::unique_ptr<SynthonSpaceHitSet>> &hitsets,
    const TimePoint *endTime, bool &timedOut,
    std::vector<std::unique_ptr<ROMol>> &results) {
  if (hitsets.empty()) {
    return;
  }
  if (d_params.randomSample) {
    std::shuffle(hitsets.begin(), hitsets.end(), *d_randGen);
  } else {
    std::sort(hitsets.begin(), hitsets.end(),
              [](const auto &hs1, const auto &hs2) -> bool {
                if (hs1->d_reaction->getId() == hs2->d_reaction->getId()) {
                  return hs1->numHits < hs2->numHits;
                }
                return hs1->d_reaction->getId() < hs2->d_reaction->getId();
              });
  }
  buildAllHits(hitsets, endTime, timedOut, results);
}

void SynthonSpaceSearcher::buildAllHits(
    const std::vector<std::unique_ptr<SynthonSpaceHitSet>> &hitsets,
    const TimePoint *endTime, bool &timedOut,
    std::vector<std::unique_ptr<ROMol>> &results) {
  // toTry is the synthon numbers for a particular set of synthons
  // in the SynthonSet that will be zipped together to form a possible
  // hit molecule.  It will possibly hold possibilities from multiple
  // SynthonSets, and when there are enough to be worth processing,
  // they will be built into molecules, verified and accepted or
  // rejected as hits.
  std::vector<std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>> toTry;
  bool enoughHits = false;

  if (hitsets.empty()) {
    BOOST_LOG(rdWarningLog) << "No possible synthon matches." << std::endl;
    return;
  }

  if (!getParams().possibleHitsFile.empty()) {
    // The file will be appended to, so clear it out at the start.
    std::ofstream ofs(getParams().possibleHitsFile);
    ofs.close();
  }

  // Each hitset contains possible hits from a single SynthonSet.
  std::atomic<std::int64_t> numHitsFound = 0;
  const std::int64_t maxHits = getParams().maxHits;
  const std::int64_t hitStart = getParams().hitStart;
  const auto requestedHits = maxHits == -1
                                 ? std::numeric_limits<std::uint64_t>::max()
                                 : static_cast<std::uint64_t>(maxHits) +
                                       static_cast<std::uint64_t>(hitStart);
  std::uint64_t numPossHitsWritten = 0;
  for (const auto &hitset : hitsets) {
    // Set up the stepper to move through the synthons.
    std::vector<size_t> numSynthons;
    numSynthons.reserve(hitset->synthonsToUse.size());
    for (auto &stu : hitset->synthonsToUse) {
      numSynthons.push_back(stu.size());
    }
    details::Stepper stepper(numSynthons);

    // process the synthons
    while (stepper.d_currState[0] != numSynthons[0]) {
      toTry.emplace_back(hitset.get(), stepper.d_currState);
      if (toTry.size() == d_params.toTryChunkSize) {
        std::vector<std::unique_ptr<ROMol>> partResults;
        processToTrySet(toTry, endTime, partResults, numHitsFound,
                        numPossHitsWritten);
        results.insert(results.end(),
                       std::make_move_iterator(partResults.begin()),
                       std::make_move_iterator(partResults.end()));
        partResults.clear();
        enoughHits =
            (maxHits != -1 &&
             std::cmp_greater_equal(numHitsFound.load(), requestedHits)) ||
            wroteEnoughPossibleHits(d_params, numPossHitsWritten);
        timedOut = details::checkTimeOut(endTime);
        toTry.clear();
        if (enoughHits || timedOut || ControlCHandler::getGotSignal()) {
          break;
        }
      }
      stepper.step();
    }
    if (enoughHits || timedOut || ControlCHandler::getGotSignal()) {
      break;
    }
  }

  // Do any remaining.
  if (!enoughHits && !timedOut && !toTry.empty()) {
    processToTrySet(toTry, endTime, results, numHitsFound, numPossHitsWritten);
  }

  sortHits(results);
  // The multi-threaded versions might produce more hits than requested.
  if (d_params.maxHits != -1 &&
      std::cmp_greater(results.size(), requestedHits)) {
    results.erase(results.begin() + static_cast<size_t>(requestedHits),
                  results.end());
  }

  // Now get rid of any hits before d_params.hitStart.  It seems wasteful to
  // do it like this, but until a hit has been through verifyHit there's
  // no way of knowing whether it should be kept plus the threading makes it
  // very complicated to do otherwise.
  if (d_params.hitStart) {
    if (std::cmp_less(d_params.hitStart, results.size())) {
      std::for_each(results.begin(), results.begin() + d_params.hitStart,
                    [](std::unique_ptr<ROMol> &m) { m.reset(); });
      results.erase(std::remove_if(results.begin(), results.end(),
                                   [](const std::unique_ptr<ROMol> &r) {
                                     return !static_cast<bool>(r);
                                   }),
                    results.end());
    } else {
      results.clear();
    }
  }
}

namespace {
void processPartHitsFromDetails(
    const std::vector<
        std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>> &toTry,
    const TimePoint *endTime, std::vector<std::unique_ptr<ROMol>> &results,
    SynthonSpaceSearcher *searcher, std::atomic<std::int64_t> &mostRecentTry,
    const std::int64_t lastTry, std::unique_ptr<ProgressBar> &pbar,
    std::atomic<std::int64_t> &numHitsFound) {
  std::uint64_t numTries = 1;
  const std::int64_t maxHits = searcher->getParams().maxHits;
  const std::int64_t hitStart = searcher->getParams().hitStart;
  const auto requestedHits = maxHits == -1
                                 ? std::numeric_limits<std::uint64_t>::max()
                                 : static_cast<std::uint64_t>(maxHits) +
                                       static_cast<std::uint64_t>(hitStart);
  while (true) {
    const std::int64_t thisTry = ++mostRecentTry;
    if (thisTry > lastTry) {
      break;
    }
    if (auto prod = searcher->buildAndVerifyHit(toTry[thisTry].first,
                                                toTry[thisTry].second)) {
      results[thisTry] = std::move(prod);
      ++numHitsFound;
      if (maxHits != -1 &&
          std::cmp_greater_equal(numHitsFound.load(), requestedHits)) {
        break;
      }
    }
    // Don't check the time every go, as it's quite expensive.
    --numTries;
    if (!numTries) {
      numTries = 100;
      if (details::checkTimeOut(endTime)) {
        break;
      }
    }
    if (pbar) {
      pbar->increment();
    }
    if (ControlCHandler::getGotSignal()) {
      break;
    }
  }
}

void writePossibleHits(
    const std::string &possHitsFile,
    const std::vector<
        std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>> &toTry,
    const std::uint64_t maxToWrite, std::uint64_t &numPossHitsWritten) {
  // Find out how big the file is so far
  if (numPossHitsWritten >= maxToWrite) {
    return;
  }

  std::ofstream outs(possHitsFile.c_str(), std::ios::app);
  std::vector<const std::string *> synthNames;
  for (const auto &[hitset, synthNums] : toTry) {
    synthNames.resize(synthNums.size());
    for (size_t i = 0; i < synthNums.size(); i++) {
      outs << hitset->synthonsToUse[i][synthNums[i]].second->getSmiles();
      if (synthNums.size() > 1 && i < synthNums.size() - 1) {
        outs << ".";
      }
      synthNames[i] = &hitset->synthonsToUse[i][synthNums[i]].first;
    }
    outs << " "
         << details::buildProductName(hitset->d_reaction->getId(), synthNames)
         << std::endl;
    if (++numPossHitsWritten == maxToWrite) {
      break;
    }
  }
}

}  // namespace

void SynthonSpaceSearcher::makeHitsFromToTry(
    const std::vector<
        std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>> &toTry,
    const TimePoint *endTime, std::vector<std::unique_ptr<ROMol>> &results,
    std::atomic<std::int64_t> &numHitsFound,
    std::uint64_t &numPossHitsWritten) {
  results.resize(toTry.size());
  std::int64_t lastTry = toTry.size() - 1;
  std::atomic<std::int64_t> mostRecentTry = -1;
  std::unique_ptr<ProgressBar> pbar;
  if (getParams().useProgressBar) {
    std::cout << "\nBuilding and checking " << toTry.size()
              << " potential hits." << std::endl;
    pbar.reset(new ProgressBar(getParams().useProgressBar, toTry.size()));
  }
  if (!getParams().possibleHitsFile.empty()) {
    writePossibleHits(getParams().possibleHitsFile, toTry,
                      getParams().maxPossibleHitsToWrite, numPossHitsWritten);
  }

  if (!getParams().writePossibleHitsAndStop) {
    // This assumes that each chunk of the toTry list will take roughly the
    // same amount of time to process.  To a first approximation, that's
    // probably reasonable.  Some entries in toTry will fail quickVerify
    // so the more time-consuming construction of the hit and final
    // check in verifyHit won't be needed, so the chunks won't take exactly
    // equal time. It can always be re-visited if the threads run for very
    // different lengths of time in an average search.
    if (const auto numThreads = getNumThreadsToUse(d_params.numThreads);
        numThreads > 1) {
      std::vector<std::thread> threads;
      for (unsigned int i = 0U; i < numThreads; ++i) {
        threads.push_back(
            std::thread(processPartHitsFromDetails, std::ref(toTry), endTime,
                        std::ref(results), this, std::ref(mostRecentTry),
                        lastTry, std::ref(pbar), std::ref(numHitsFound)));
      }
      for (auto &t : threads) {
        t.join();
      }
    } else {
      processPartHitsFromDetails(toTry, endTime, results, this, mostRecentTry,
                                 lastTry, pbar, numHitsFound);
    }
    if (pbar) {
      std::cout << std::endl;
    }
  }

  // Take out any gaps in the results set, where products didn't make the grade.
  results.erase(std::remove_if(results.begin(), results.end(),
                               [](const std::unique_ptr<ROMol> &r) {
                                 return !static_cast<bool>(r);
                               }),
                results.end());
}

void SynthonSpaceSearcher::sortToTryByApproxSimilarity(
    std::vector<std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>>
        &toTry) const {
  std::vector<std::pair<size_t, double>> tmp;
  // toTry will always have something in it at this point.
  tmp.reserve(toTry.size());
  for (size_t i = 0; i < toTry.size(); i++) {
    tmp.emplace_back(i, approxSimilarity(toTry[i].first, toTry[i].second));
  }
  std::sort(tmp.begin(), tmp.end(),
            [](const auto &lhs, const auto &rhs) -> bool {
              return lhs.second > rhs.second;
            });
  BOOST_LOG(rdInfoLog) << "Best approx similarity : " << tmp.front().second
                       << " and worst : " << tmp.back().second << std::endl;
  std::vector<std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>>
      newToTry;
  newToTry.reserve(tmp.size());
  std::transform(tmp.begin(), tmp.end(), back_inserter(newToTry),
                 [&](const auto &p) -> auto { return toTry[p.first]; });
  toTry = newToTry;
}

void SynthonSpaceSearcher::processToTrySet(
    std::vector<std::pair<const SynthonSpaceHitSet *, std::vector<size_t>>>
        &toTry,
    const TimePoint *endTime, std::vector<std::unique_ptr<ROMol>> &results,
    std::atomic<std::int64_t> &numHitsFound,
    std::uint64_t &numPossHitsWritten) {
  // There are possibly duplicate entries in toTry, because 2
  // different fragmentations might produce overlapping synthon lists in
  // the same reaction. The duplicates need to be removed.
  details::uniquifyToTry(toTry);

  if (d_params.randomSample) {
    std::shuffle(toTry.begin(), toTry.end(), *d_randGen);
  } else {
    sortToTryByApproxSimilarity(toTry);
  }
  makeHitsFromToTry(toTry, endTime, results, numHitsFound, numPossHitsWritten);
}
}  // namespace RDKit::SynthonSpaceSearch
