//
//  Copyright (C) 2014 Novartis Institutes for BioMedical Research
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <list>
#include <algorithm>
#include <cmath>
#include "../MolOps.h"
#include "../QueryAtom.h"
#include "../QueryBond.h"
#include "../SmilesParse/SmilesWrite.h"
#include "../SmilesParse/SmartsWrite.h"
#include "../SmilesParse/SmilesParse.h"
#include "../Substruct/SubstructMatch.h"
#include "SubstructMatchCustom.h"
#include "MaximumCommonSubgraph.h"
#include <RDGeneral/BoostStartInclude.h>
#include <boost/graph/adjacency_list.hpp>
#include <boost/dynamic_bitset.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit {
namespace FMCS {

struct LabelDefinition {
  unsigned int ItemIndex;  // item with this label value
  unsigned int Value;
  LabelDefinition() : ItemIndex(NotSet), Value(NotSet) {}
  LabelDefinition(unsigned int i, unsigned int value)
      : ItemIndex(i), Value(value) {}
};

MaximumCommonSubgraph::MaximumCommonSubgraph(const MCSParameters *params) {
  Parameters = detail::MCSParametersInternal(params);
  if (!Parameters.ProgressCallback) {
    Parameters.ProgressCallback = MCSProgressCallbackTimeout;
    Parameters.ProgressCallbackUserData = &To;
  }
  if (Parameters.AtomCompareParameters.MatchChiralTag) {
    Parameters.BondCompareParameters.MatchStereo = true;
  }
  QueryMoleculeMatchedBonds = 0;
  QueryMoleculeMatchedAtoms = 0;
  QueryMoleculeSingleMatchedAtom = nullptr;
  To = nanoClock();
}

static bool molPtr_NumBondLess(
    const ROMol *l,
    const ROMol *r) {  // need for sorting the source molecules by size
  return l->getNumBonds() < r->getNumBonds();
}

void MaximumCommonSubgraph::init(size_t startIdx) {
  QueryMolecule = Molecules.at(startIdx);

  Targets.clear();
#ifdef FAST_SUBSTRUCT_CACHE
  QueryAtomLabels.clear();
  QueryBondLabels.clear();
  QueryAtomMatchTable.clear();
  QueryBondMatchTable.clear();
#endif
#ifdef DUP_SUBSTRUCT_CACHE
  DuplicateCache.clear();
#endif

  size_t nq = 0;
#ifdef FAST_SUBSTRUCT_CACHE
  // fill out match tables
  nq = QueryMolecule->getNumAtoms();
  QueryAtomMatchTable.resize(nq, nq);
  for (size_t aj = 0; aj < nq; aj++) {
    for (size_t ai = 0; ai < nq; ai++) {
      QueryAtomMatchTable.set(
          ai, aj,
          Parameters.AtomTyper(Parameters.AtomCompareParameters, *QueryMolecule,
                               ai, *QueryMolecule, aj,
                               Parameters.CompareFunctionsUserData));
    }
  }
  nq = QueryMolecule->getNumBonds();
  QueryBondMatchTable.resize(nq, nq);
  for (size_t aj = 0; aj < nq; aj++) {
    for (size_t ai = 0; ai < nq; ai++) {
      QueryBondMatchTable.set(
          ai, aj,
          Parameters.BondTyper(Parameters.BondCompareParameters, *QueryMolecule,
                               ai, *QueryMolecule, aj,
                               Parameters.CompareFunctionsUserData));
    }
  }
  // Compute label values based on current functor and parameters for code
  // Morgan correct computation.
  unsigned int currentLabelValue = 1;
  std::vector<LabelDefinition> labels;
  nq = QueryMolecule->getNumAtoms();
  QueryAtomLabels.resize(nq, NotSet);
  for (size_t ai = 0; ai < nq; ++ai) {
    if (MCSAtomCompareAny ==
        Parameters.AtomTyper) {  // predefined functor without atom compare
                                 // parameters
      QueryAtomLabels[ai] = 1;
    } else {
      const auto atom = QueryMolecule->getAtomWithIdx(ai);
      if (MCSAtomCompareElements ==
          Parameters.AtomTyper) {  // predefined functor without atom compare
                                   // parameters
        QueryAtomLabels[ai] = atom->getAtomicNum() |
                              (Parameters.AtomCompareParameters.MatchValences
                                   ? (atom->getTotalValence() >> 8)
                                   : 0);
      } else if (MCSAtomCompareIsotopes ==
                 Parameters.AtomTyper) {  // predefined functor without atom
                                          // compare parameters
        QueryAtomLabels[ai] = atom->getAtomicNum() | (atom->getIsotope() >> 8) |
                              (Parameters.AtomCompareParameters.MatchValences
                                   ? (atom->getTotalValence() >> 16)
                                   : 0);
      } else {  // custom user defined functor
        QueryAtomLabels[ai] = NotSet;
        for (auto &label : labels) {
          if (Parameters.AtomTyper(
                  Parameters.AtomCompareParameters, *QueryMolecule,
                  label.ItemIndex, *QueryMolecule, ai,
                  Parameters.CompareFunctionsUserData)) {  // equal items
            QueryAtomLabels[ai] = label.Value;
            break;
          }
        }
        if (NotSet ==
            QueryAtomLabels.at(ai)) {  // not found -> create new label
          QueryAtomLabels[ai] = ++currentLabelValue;
          labels.emplace_back(ai, currentLabelValue);
        }
      }
    }
  }
  labels.clear();
  currentLabelValue = 1;
  nq = QueryMolecule->getNumBonds();
  QueryBondLabels.resize(nq, NotSet);
  for (size_t aj = 0; aj < nq; ++aj) {
    const Bond *bond = QueryMolecule->getBondWithIdx(aj);
    unsigned ring = 0;
    if (!Parameters.CompareFunctionsUserData &&
        (Parameters.BondCompareParameters.CompleteRingsOnly ||
         Parameters.BondCompareParameters.RingMatchesRingOnly)) {
      // is bond in ring
      ring = QueryMolecule->getRingInfo()->numBondRings(aj) ? 0 : 1;
    }
    if (MCSBondCompareAny == Parameters.BondTyper) {
      QueryBondLabels[aj] = 1 | (ring >> 8);
    } else if (MCSBondCompareOrderExact == Parameters.BondTyper) {
      QueryBondLabels[aj] = (bond->getBondType() + 1) | (ring >> 8);
    } else if (MCSBondCompareOrder == Parameters.BondTyper) {
      auto order = bond->getBondType();
      if (Bond::AROMATIC == order ||
          Bond::ONEANDAHALF == order) {  // ignore Aromatization
        order = Bond::SINGLE;
      } else if (Bond::TWOANDAHALF == order) {
        order = Bond::DOUBLE;
      } else if (Bond::THREEANDAHALF == order) {
        order = Bond::TRIPLE;
      } else if (Bond::FOURANDAHALF == order) {
        order = Bond::QUADRUPLE;
      } else if (Bond::FIVEANDAHALF == order) {
        order = Bond::QUINTUPLE;
      }
      QueryBondLabels[aj] = (order + 1) | (ring >> 8);
    } else {  // custom user defined functor
      QueryBondLabels[aj] = NotSet;
      for (const auto &label : labels) {
        if (Parameters.BondTyper(
                Parameters.BondCompareParameters, *QueryMolecule,
                label.ItemIndex, *QueryMolecule, aj,
                Parameters
                    .CompareFunctionsUserData)) {  // equal bonds + ring ...
          QueryBondLabels[aj] = label.Value;
          break;
        }
      }
      if (NotSet == QueryBondLabels.at(aj)) {  // not found -> create new label
        QueryBondLabels[aj] = ++currentLabelValue;
        labels.emplace_back(aj, currentLabelValue);
      }
    }
  }
#endif
  Targets.resize(Molecules.size() - 1);
  size_t i = 0;
  for (auto it = Molecules.begin() + 1; it != Molecules.end(); it++, i++) {
    Targets[i].Molecule = *it;
    // build Target Topology ADD ATOMs
    for (const auto &a : Targets.at(i).Molecule->atoms()) {
      Targets[i].Topology.addAtom(a->getIdx());
    }
    // build Target Topology ADD BONDs
    for (const auto &b : Targets.at(i).Molecule->bonds()) {
      auto ii = b->getBeginAtomIdx();
      auto jj = b->getEndAtomIdx();
      Targets[i].Topology.addBond(b->getIdx(), ii, jj);
    }

    // fill out match tables
    size_t nq = QueryMolecule->getNumAtoms();
    size_t nt = Targets.at(i).Molecule->getNumAtoms();
    Targets[i].AtomMatchTable.resize(nq, nt);

    for (size_t aj = 0; aj < nt; aj++) {
      for (size_t ai = 0; ai < nq; ai++) {
        Targets[i].AtomMatchTable.set(
            ai, aj,
            Parameters.AtomTyper(Parameters.AtomCompareParameters,
                                 *QueryMolecule, ai, *Targets.at(i).Molecule,
                                 aj, Parameters.CompareFunctionsUserData));
      }
    }
    nq = QueryMolecule->getNumBonds();
    nt = Targets.at(i).Molecule->getNumBonds();
    Targets[i].BondMatchTable.resize(nq, nt);
    for (size_t aj = 0; aj < nt; aj++) {
      for (size_t ai = 0; ai < nq; ai++) {
        Targets[i].BondMatchTable.set(
            ai, aj,
            Parameters.BondTyper(Parameters.BondCompareParameters,
                                 *QueryMolecule, ai, *Targets.at(i).Molecule,
                                 aj, Parameters.CompareFunctionsUserData));
      }
    }
  }
}

struct WeightedBond {
  const Bond *BondPtr{nullptr};
  unsigned int Weight{0};
  WeightedBond() {}
  WeightedBond(const Bond *bond) : BondPtr(bond), Weight(0) {
    const auto ringInfo = bond->getOwningMol().getRingInfo();
    // score ((bond.is_in_ring + atom1.is_in_ring + atom2.is_in_ring)
    if (ringInfo->numBondRings(bond->getIdx())) {
      ++Weight;
    }
    if (ringInfo->numAtomRings(bond->getBeginAtomIdx())) {
      ++Weight;
    }
    if (ringInfo->numAtomRings(bond->getEndAtomIdx())) {
      ++Weight;
    }
  }
  bool operator<(const WeightedBond &r) {
    return Weight >= r.Weight;  // sort in Z-A order (Rings first)
  }
};

void MaximumCommonSubgraph::makeInitialSeeds() {
  // build a set of initial seeds as "all" single bonds from query
  // molecule
  boost::dynamic_bitset<> excludedBonds(QueryMolecule->getNumBonds());

  Seeds.clear();
  QueryMoleculeMatchedBonds = 0;
  QueryMoleculeMatchedAtoms = 0;
  QueryMoleculeSingleMatchedAtom = nullptr;
  if (!Parameters.InitialSeed.empty()) {  // make user defined seed
    std::unique_ptr<const ROMol> initialSeedMolecule(
        static_cast<const ROMol *>(SmartsToMol(Parameters.InitialSeed)));
    // make a set of of seed as indices and pointers to current query
    // molecule items based on matching results
    std::vector<MatchVectType> matching_substructs;
    SubstructMatch(*QueryMolecule, *initialSeedMolecule, matching_substructs);
    // loop throw all fragments of Query matched to initial seed
    for (const auto &ms : matching_substructs) {
      Seed seed;
      seed.setStoreAllDegenerateMCS(Parameters.StoreAll);
      seed.ExcludedBonds = excludedBonds;
      seed.MatchResult.resize(Targets.size());
#ifdef VERBOSE_STATISTICS_ON
      {
        ++VerboseStatistics.Seed;
        ++VerboseStatistics.InitialSeed;
      }
#endif
      // add all matched atoms of the matched query fragment
      std::map<unsigned int, unsigned int> initialSeedToQueryAtom;
      for (const auto &msb : ms) {
        unsigned int qai = msb.second;
        unsigned int sai = msb.first;
        seed.addAtom(QueryMolecule->getAtomWithIdx(qai));
        initialSeedToQueryAtom[sai] = qai;
      }
      // add all bonds (existed in initial seed !!!) between all matched
      // atoms in query
      for (const auto &msb : ms) {
        const auto atom = initialSeedMolecule->getAtomWithIdx(msb.first);
        for (const auto &nbri : boost::make_iterator_range(
                 initialSeedMolecule->getAtomBonds(atom))) {
          const auto initialBond = (*initialSeedMolecule)[nbri];
          unsigned int qai1 =
              initialSeedToQueryAtom.at(initialBond->getBeginAtomIdx());
          unsigned int qai2 =
              initialSeedToQueryAtom.at(initialBond->getEndAtomIdx());

          const auto b = QueryMolecule->getBondBetweenAtoms(qai1, qai2);
          CHECK_INVARIANT(b, "bond must not be NULL");
          if (!seed.ExcludedBonds.test(b->getIdx())) {
            seed.addBond(b);
            seed.ExcludedBonds.set(b->getIdx());
          }
        }
      }
      seed.computeRemainingSize(*QueryMolecule);

      if (checkIfMatchAndAppend(seed)) {
        QueryMoleculeMatchedBonds = seed.getNumBonds();
      }
    }
    if (Seeds.empty()) {
      BOOST_LOG(rdWarningLog)
          << "The provided InitialSeed is not an MCS and will be ignored"
          << std::endl;
    }
  }
  if (Seeds.empty()) {  // create a set of seeds from each query bond
    // R1 additional performance OPTIMISATION
    // if(Parameters.BondCompareParameters.CompleteRingsOnly)
    // disable all mismatched rings, and do not generate initial seeds
    // from such disabled bonds
    //  for(  rings .....) for(i......)
    //   if(mismatched) excludedBonds[i.......] = true;
    std::vector<WeightedBond> wbVec;
    wbVec.reserve(QueryMolecule->getNumBonds());
    for (const auto &bond : QueryMolecule->bonds()) {
      wbVec.emplace_back(bond);
    }

    for (const auto &wb : wbVec) {
      // R1 additional performance OPTIMISATION
      // if(excludedBonds[(*bi)->getIdx()])
      //    continue;
      Seed seed;
      seed.setStoreAllDegenerateMCS(Parameters.StoreAll);
      seed.MatchResult.resize(Targets.size());

#ifdef VERBOSE_STATISTICS_ON
      {
        ++VerboseStatistics.Seed;
        ++VerboseStatistics.InitialSeed;
      }
#endif
      seed.addAtom(wb.BondPtr->getBeginAtom());
      seed.addAtom(wb.BondPtr->getEndAtom());
      seed.ExcludedBonds = excludedBonds;  // all bonds from first to current
      seed.addBond(wb.BondPtr);
      excludedBonds.set(wb.BondPtr->getIdx());

      seed.computeRemainingSize(*QueryMolecule);

      if (checkIfMatchAndAppend(seed)) {
        ++QueryMoleculeMatchedBonds;
      } else {
        // optionally remove all such bonds from all targets TOPOLOGY
        // where it exists.
        //..........

        // disable (mark as already processed) mismatched bond in all
        // seeds
        for (auto &Seed : Seeds) {
          Seed.ExcludedBonds.set(wb.BondPtr->getIdx());
        }

#ifdef VERBOSE_STATISTICS_ON
        ++VerboseStatistics.MismatchedInitialSeed;
#endif
      }
    }
  }
  auto nq = QueryMolecule->getNumAtoms();
  MatchVectType singleAtomPairMatch(1);
  MatchVectType emptyBondPairMatch;
  for (size_t i = 0; i < nq; i++) {  // all query's atoms
    const auto queryMolAtom = QueryMolecule->getAtomWithIdx(i);
    bool isQueryMolAtomInRing = queryIsAtomInRing(queryMolAtom);
    unsigned int matched = 0;
    const Atom *candQueryMoleculeSingleMatchedAtom = nullptr;
    for (const auto &tag : Targets) {
      auto nt = tag.Molecule->getNumAtoms();
      for (size_t aj = 0; aj < nt; aj++) {
        if (tag.AtomMatchTable.at(i, aj)) {
          const auto targetMolAtom = tag.Molecule->getAtomWithIdx(aj);
          bool isTargetMolAtomInRing = queryIsAtomInRing(targetMolAtom);
          ++matched;
          if (!(Parameters.BondCompareParameters.CompleteRingsOnly &&
                (isQueryMolAtomInRing || isTargetMolAtomInRing))) {
            bool shouldAccept = !Parameters.ShouldAcceptMCS;
            if (!shouldAccept) {
              singleAtomPairMatch[0] = std::make_pair(i, aj);
              shouldAccept = Parameters.ShouldAcceptMCS(
                  *QueryMolecule, *tag.Molecule, singleAtomPairMatch,
                  emptyBondPairMatch, &Parameters);
            }
            if (shouldAccept) {
              candQueryMoleculeSingleMatchedAtom = queryMolAtom;
            }
          }
          break;
        }
      }
    }
    if (matched && matched >= ThresholdCount) {
      ++QueryMoleculeMatchedAtoms;
      if (candQueryMoleculeSingleMatchedAtom) {
        if (!QueryMoleculeSingleMatchedAtom) {
          QueryMoleculeSingleMatchedAtom = candQueryMoleculeSingleMatchedAtom;
        } else {
          QueryMoleculeSingleMatchedAtom =
              (std::max)(candQueryMoleculeSingleMatchedAtom,
                         QueryMoleculeSingleMatchedAtom,
                         [](const Atom *a, const Atom *b) {
                           if (a->getDegree() != b->getDegree()) {
                             return (a->getDegree() < b->getDegree());
                           } else if (a->getFormalCharge() !=
                                      b->getFormalCharge()) {
                             return (a->getFormalCharge() <
                                     b->getFormalCharge());
                           } else if (a->getAtomicNum() != b->getAtomicNum()) {
                             return (a->getAtomicNum() < b->getAtomicNum());
                           }
                           return (a->getIdx() < b->getIdx());
                         });
        }
      }
    }
  }
}

// Returns whether a bond should be treated as covalent/ring-forming when
// building an auxiliary topology graph for symmetrized SSSR perception.
// Zero-order, hydrogen, and dative coordination bonds (for example, metal-arene
// spokes in eta6 complexes) are excluded unless the molecule's existing
// RingInfo already recorded that bond as part of a ring, preventing spurious
// 3-membered metal-ligand-ligand cycles.
bool isBondRingEligible(const Bond *b, const RingInfo *ri) {
  const auto bt = b->getBondType();
  if (bt == Bond::ZERO || bt == Bond::HYDROGEN || isDative(bt)) {
    return ri && ri->isInitialized() && ri->numBondRings(b->getIdx()) > 0;
  }
  return true;
}

// Populates `out` with a symmetrized SSSR (`MolOps::symmetrizeSSSR`) for `mol`
// without mutating `mol` itself (which is passed as `const ROMol &` throughout
// FMCS). If a caller initialized `mol` with an unsymmetrized `findSSSR()` (for
// example, 5 of the 6 faces of cubane, dependent on atom numbering), raw
// `mol.getRingInfo()` omits symmetry-equivalent faces and makes ring-closure
// and ring-fusion checks depend on input atom order. We construct a lightweight
// carbon-only graph with identical atom/bond indices (marking non-ring
// coordination bonds as `Bond::ZERO`) and copy out its symmetrized `RingInfo`.
void buildSymmetrizedRingInfo(const ROMol &mol, RingInfo &out) {
  const auto *origRi = mol.getRingInfo();
  RWMol topoMol;
  const auto nAtoms = mol.getNumAtoms();
  for (unsigned int ai = 0; ai < nAtoms; ++ai) {
    topoMol.addAtom(new Atom(6), false, true);
  }
  const auto nBonds = mol.getNumBonds();
  for (unsigned int bi = 0; bi < nBonds; ++bi) {
    const auto *b = mol.getBondWithIdx(bi);
    const auto bt =
        isBondRingEligible(b, origRi) ? Bond::SINGLE : Bond::ZERO;
    topoMol.addBond(b->getBeginAtomIdx(), b->getEndAtomIdx(), bt);
  }
  MolOps::symmetrizeSSSR(topoMol);
  out = *topoMol.getRingInfo();
}

// Returns a pointer to a symmetrized `RingInfo` for `mol`:
//   1. If `mol.getRingInfo()` is already symmetrized (standard RDKit
//      sanitization) or has no rings, returns it directly with zero copies.
//   2. Otherwise looks up the precomputed entry in
//      `MCSParametersInternal::SymmetrizedRingInfo` (populated once per input
//      molecule at the start of `MaximumCommonSubgraph::find()`).
//   3. If `p` is a plain `MCSParameters` rather than `MCSParametersInternal`,
//      computes the symmetrized `RingInfo` into caller-owned `ownedFallback`.
const RingInfo *getSymmetrizedRingInfo(const ROMol &mol,
                                       const MCSParameters *p,
                                       RingInfo &ownedFallback) {
  const auto *ri = mol.getRingInfo();
  if (!ri || !ri->isInitialized() || !ri->numRings() || ri->isSymmSssr()) {
    return ri;
  }
  const auto *ip = dynamic_cast<const detail::MCSParametersInternal *>(p);
  if (ip) {
    const auto it = ip->SymmetrizedRingInfo.find(&mol);
    if (it != ip->SymmetrizedRingInfo.end()) {
      return &it->second;
    }
  }
  buildSymmetrizedRingInfo(mol, ownedFallback);
  return &ownedFallback;
}

namespace {

// Implements `BondCompareParameters.CompleteRingsOnly` (and, when
// `noLoneRingAtoms` is true, `AtomCompareParameters.CompleteRingsOnly`) for a
// candidate seed fragment `fs`.
//
// Why a graph-cycle check is used instead of counting SSSR ring memberships:
// In bridged, macrocyclic-bridged (paracyclophanes), and polycyclic cage
// systems (bicyclo[2.2.2]octane, adamantane, cubane, coronene), every ring bond
// can belong to two or more symmetrized-SSSR rings (`numBondRings(bi) > 1`).
// Checking closure ring-by-ring via non-fused SSSR bonds fails when a valid
// closed ring shares all of its bonds with adjacent rings that are only
// partially present in the MCS (for example, benzo[ghi]perylene inside
// coronene, or the pyridine ring of a pyridinophane).
//
// Algorithm:
//   1. Form the subgraph of `fs` containing only bonds that are ring bonds in
//      the owning molecule (`ri->numBondRings(b->getIdx()) > 0`).
//   2. Run Tarjan's DFS bridge-finding (`disc` / `low` timestamps) in O(V + E)
//      time to flag every cut-edge (`isBridge[ei]`, where `low[v] > disc[u]`).
//   3. A ring bond lies on at least one closed simple cycle within `fs` if and
//      only if it is NOT a bridge in this ring-bond subgraph. If any included
//      ring bond is a bridge, the fragment contains an unclosed ring stub and
//      is rejected.
//   4. When `noLoneRingAtoms` is true, every fragment atom that is a ring atom
//      in the owning molecule must also be incident to at least one closed
//      cycle bond (`atomInCycle`), rejecting ring atoms attached solely through
//      acyclic substituents.
bool checkIfRingsAreClosed(const Seed &fs, bool noLoneRingAtoms,
                           const MCSParameters &p) {
  if (fs.MoleculeFragment.Bonds.empty() && fs.MoleculeFragment.Atoms.empty()) {
    return true;
  }
  const auto &om = fs.MoleculeFragment.Atoms.front()->getOwningMol();
  RingInfo fallbackRi;
  const auto ri = getSymmetrizedRingInfo(om, &p, fallbackRi);
  if (!ri->numRings()) {
    return true;
  }

  const size_t nV = fs.MoleculeFragment.Atoms.size();
  const size_t nE = fs.MoleculeFragment.Bonds.size();
  std::vector<int> atomToLocal(om.getNumAtoms(), -1);
  for (size_t i = 0; i < nV; ++i) {
    atomToLocal[fs.MoleculeFragment.Atoms[i]->getIdx()] = static_cast<int>(i);
  }

  std::vector<std::vector<std::pair<size_t, size_t>>> adj(nV);
  for (size_t ei = 0; ei < nE; ++ei) {
    const auto *b = fs.MoleculeFragment.Bonds[ei];
    const int u = atomToLocal[b->getBeginAtomIdx()];
    const int v = atomToLocal[b->getEndAtomIdx()];
    if (u < 0 || v < 0) {
      return false;
    }
    if (!ri->numBondRings(b->getIdx())) {
      continue;
    }
    adj[u].emplace_back(static_cast<size_t>(v), ei);
    adj[v].emplace_back(static_cast<size_t>(u), ei);
  }

  std::vector<int> disc(nV, -1);
  std::vector<int> low(nV, -1);
  boost::dynamic_bitset<> isBridge(nE);
  int timer = 0;
  auto dfs = [&](auto &self, size_t u, size_t parentEdge) -> void {
    disc[u] = low[u] = timer++;
    for (const auto &[v, ei] : adj[u]) {
      if (ei == parentEdge) {
        continue;
      }
      if (disc[v] < 0) {
        self(self, v, ei);
        low[u] = std::min(low[u], low[v]);
        if (low[v] > disc[u]) {
          isBridge.set(ei);
        }
      } else {
        low[u] = std::min(low[u], disc[v]);
      }
    }
  };
  for (size_t u = 0; u < nV; ++u) {
    if (disc[u] < 0) {
      dfs(dfs, u, nE);
    }
  }

  boost::dynamic_bitset<> atomInCycle(nV);
  for (size_t ei = 0; ei < nE; ++ei) {
    const auto *b = fs.MoleculeFragment.Bonds[ei];
    if (!ri->numBondRings(b->getIdx())) {
      continue;
    }
    if (isBridge.test(ei)) {
      return false;
    }
    atomInCycle.set(
        static_cast<size_t>(atomToLocal[b->getBeginAtomIdx()]));
    atomInCycle.set(static_cast<size_t>(atomToLocal[b->getEndAtomIdx()]));
  }

  if (noLoneRingAtoms) {
    for (size_t u = 0; u < nV; ++u) {
      if (ri->numAtomRings(fs.MoleculeFragment.Atoms[u]->getIdx()) > 0 &&
          !atomInCycle.test(u)) {
        return false;
      }
    }
  }
  return true;
}

// Each inner vector stores one ring of a fragment's symmetrized SSSR as a list
// of `(localBeginAtomIdx, localEndAtomIdx)` bond endpoint pairs (`0 .. nV-1`).
using CycleAtomPairs =
    std::vector<std::vector<std::pair<unsigned int, unsigned int>>>;

// Extracts the symmetrized-SSSR cycle basis of a candidate MCS fragment given
// by `(atoms, bonds)`.
//
// Fast path: counts ring-eligible edges (`nRingEligible`) and connected
// components (`numComps`) on the local vertex set `0 .. nV-1`. By the circuit
// rank formula (`cyclomaticNumber = E - V + C`), if `nRingEligible + numComps
// <= nV` the fragment is a forest with zero cycles, so we return immediately
// without constructing an `RWMol`.
//
// Otherwise builds a lightweight carbon-only topological molecule for the
// fragment, runs `MolOps::symmetrizeSSSR`, and records each basis ring as local
// atom-index pairs so those cycles can be tested against the query and target
// molecules' own symmetrized-SSSR ring sets.
CycleAtomPairs extractFragmentSSSRCycles(
    const std::vector<const Atom *> &atoms,
    const std::vector<const Bond *> &bonds) {
  CycleAtomPairs cycles;
  const size_t nV = atoms.size();
  const size_t nE = bonds.size();
  if (nV == 0 || nE == 0) {
    return cycles;
  }
  const auto &om = atoms.front()->getOwningMol();
  const auto *omRi = om.getRingInfo();
  std::vector<int> atomToLocal(om.getNumAtoms(), -1);
  for (size_t i = 0; i < nV; ++i) {
    atomToLocal[atoms[i]->getIdx()] = static_cast<int>(i);
  }
  std::vector<std::vector<size_t>> adj(nV);
  size_t nRingEligible = 0;
  for (const auto *b : bonds) {
    const int u = atomToLocal[b->getBeginAtomIdx()];
    const int v = atomToLocal[b->getEndAtomIdx()];
    if (u < 0 || v < 0) {
      return cycles;
    }
    if (!isBondRingEligible(b, omRi)) {
      continue;
    }
    ++nRingEligible;
    adj[static_cast<size_t>(u)].push_back(static_cast<size_t>(v));
    adj[static_cast<size_t>(v)].push_back(static_cast<size_t>(u));
  }
  size_t numComps = 0;
  std::vector<unsigned char> vis(nV, 0);
  std::vector<size_t> stack;
  for (size_t i = 0; i < nV; ++i) {
    if (vis[i]) {
      continue;
    }
    ++numComps;
    vis[i] = 1;
    stack.push_back(i);
    while (!stack.empty()) {
      const size_t u = stack.back();
      stack.pop_back();
      for (const size_t v : adj[u]) {
        if (!vis[v]) {
          vis[v] = 1;
          stack.push_back(v);
        }
      }
    }
  }
  if (nRingEligible + numComps <= nV) {
    return cycles;
  }

  RWMol fragMol;
  for (size_t i = 0; i < nV; ++i) {
    fragMol.addAtom(new Atom(6), false, true);
  }
  for (const auto *b : bonds) {
    if (!isBondRingEligible(b, omRi)) {
      continue;
    }
    const auto u =
        static_cast<unsigned int>(atomToLocal[b->getBeginAtomIdx()]);
    const auto v = static_cast<unsigned int>(atomToLocal[b->getEndAtomIdx()]);
    fragMol.addBond(u, v, Bond::SINGLE);
  }
  MolOps::symmetrizeSSSR(fragMol);
  const auto *fragRi = fragMol.getRingInfo();
  if (!fragRi || !fragRi->numRings()) {
    return cycles;
  }
  cycles.reserve(fragRi->numRings());
  for (const auto &bondRing : fragRi->bondRings()) {
    std::vector<std::pair<unsigned int, unsigned int>> cycle;
    cycle.reserve(bondRing.size());
    for (const int bi : bondRing) {
      const auto *fb = fragMol.getBondWithIdx(static_cast<unsigned int>(bi));
      cycle.emplace_back(fb->getBeginAtomIdx(), fb->getEndAtomIdx());
    }
    cycles.push_back(std::move(cycle));
  }
  return cycles;
}

// Checks whether every basis cycle in `cycles` (extracted from a candidate MCS
// fragment) maps via `fragToMolAtom` onto a genuine single ring of the exact
// same size in `mol`'s symmetrized SSSR, rather than an "envelope" cycle
// tracing around the perimeter of two or more fused/bridged rings.
//
// Example: a 6-membered cyclohexane ring embedded into cubane (six 4-membered
// faces) or bicyclo[3.2.1]octane (bridged 6- and 5-membered rings with a 7-bond
// outer envelope). In the 6-bond fragment, the 6-cycle is an SSSR ring, whereas
// in cubane no 6-membered SSSR ring exists (the 6 bonds span incomplete
// 4-membered faces), so `areCyclesSSSRRings` returns `false`.
bool areCyclesSSSRRings(const CycleAtomPairs &cycles, const ROMol &mol,
                        const std::vector<unsigned int> &fragToMolAtom,
                        const MCSParameters *p) {
  if (cycles.empty()) {
    return true;
  }
  RingInfo fallbackRi;
  const auto *ri = getSymmetrizedRingInfo(mol, p, fallbackRi);
  if (!ri || !ri->isInitialized() || !ri->numRings()) {
    return true;
  }
  const auto &molBondRings = ri->bondRings();
  for (const auto &cycle : cycles) {
    const auto *b0 = mol.getBondBetweenAtoms(
        fragToMolAtom[cycle.front().first],
        fragToMolAtom[cycle.front().second]);
    if (!b0) {
      return false;
    }
    bool foundRing = false;
    for (const int ringIdx : ri->bondMembers(b0->getIdx())) {
      if (molBondRings.at(ringIdx).size() != cycle.size()) {
        continue;
      }
      bool allInRing = true;
      for (size_t k = 1; k < cycle.size(); ++k) {
        const auto *bk = mol.getBondBetweenAtoms(
            fragToMolAtom[cycle[k].first], fragToMolAtom[cycle[k].second]);
        if (!bk) {
          return false;
        }
        const auto &members = ri->bondMembers(bk->getIdx());
        if (std::find(members.begin(), members.end(), ringIdx) ==
            members.end()) {
          allInRing = false;
          break;
        }
      }
      if (allInRing) {
        foundRing = true;
        break;
      }
    }
    if (!foundRing) {
      return false;
    }
  }
  return true;
}

// Wrapper around `MCSParameters` used to chain `areCyclesSSSRRings` onto a
// substructure search's `FinalMatchChecker` without losing the original
// checker (`ringFusionCheck`, chirality check, or user callback).
struct RingFusionCycleCheckParams : public MCSParameters {
  RingFusionCycleCheckParams(const MCSParameters *p) : MCSParameters(p) {}
  const CycleAtomPairs *cycles = nullptr;
  const MCSParameters *origParams = nullptr;
};

// `FinalMatchChecker` callback installed when target embeddings must reject
// peripheral envelope cycles: first delegates to `origParams->FinalMatchChecker`
// (such as `ringFusionCheck`), then builds the `frag -> target` atom map for
// the current VF2 match `(c1, c2)` and verifies `areCyclesSSSRRings` in `mol2`.
bool finalMatchWithCycleFusionCheck(const std::uint32_t c1[],
                                    const std::uint32_t c2[],
                                    const ROMol &mol1,
                                    const FMCS::Graph &query,
                                    const ROMol &mol2,
                                    const FMCS::Graph &target,
                                    const MCSParameters *p) {
  const auto *rp = static_cast<const RingFusionCycleCheckParams *>(p);
  if (rp->origParams->FinalMatchChecker &&
      !rp->origParams->FinalMatchChecker(c1, c2, mol1, query, mol2, target,
                                         rp->origParams)) {
    return false;
  }
  const auto nV = static_cast<unsigned int>(boost::num_vertices(query));
  std::vector<unsigned int> fragToTargetAtom(nV);
  for (unsigned int k = 0; k < nV; ++k) {
    fragToTargetAtom[c1[k]] = target[c2[k]];
  }
  return areCyclesSSSRRings(*rp->cycles, mol2, fragToTargetAtom,
                            rp->origParams);
}

// Configures cycle-level ring-fusion enforcement for a candidate fragment
// `(atoms, bonds)` drawn from `query`, complementing bond-count-based
// `ringFusionCheck` on all-fused polycycles (where every ring bond has
// `numBondRings > 1` so missing fused bonds alone cannot distinguish a true
// face from a multi-face envelope such as a 6-cycle inside cubane):
//
//   - IgnoreRingFusion (neither `MatchFusedRings` nor `MatchFusedRingsStrict`):
//     no cycle check is needed (`effectiveParams = &p`, returns `true`).
//   - StrictRingFusion (`MatchFusedRingsStrict == true`):
//     every fragment SSSR cycle must be a true SSSR ring in BOTH `query` and
//     every matched target. If `query` itself fails (`!queryHonors`), returns
//     `false` immediately; otherwise wraps `effectiveParams` with
//     `finalMatchWithCycleFusionCheck` to enforce the same on targets.
//   - PermissiveRingFusion (`MatchFusedRings && !MatchFusedRingsStrict`):
//     a true SSSR ring in one molecule is allowed to match a multi-ring
//     envelope in the other (for example, cyclohexane matching a 6-bond path
//     around cubane, or cycloheptane matching bicyclo[3.2.1]octane), but two
//     envelopes must not match each other (for example, cubane vs
//     bicyclo[2.2.2]octane). Thus if `queryHonors` is already `true`, targets
//     need no extra cycle filter; if `!queryHonors` (the fragment is an
//     envelope in `query`), `finalMatchWithCycleFusionCheck` requires the
//     matched target to supply true SSSR rings.
bool prepareCycleFusionMatchParams(
    const std::vector<const Atom *> &atoms,
    const std::vector<const Bond *> &bonds, const ROMol &query,
    const MCSParameters &p, CycleAtomPairs &cycles,
    RingFusionCycleCheckParams &checkParams,
    const MCSParameters *&effectiveParams) {
  effectiveParams = &p;
  if (!(p.BondCompareParameters.MatchFusedRings ||
        p.BondCompareParameters.MatchFusedRingsStrict)) {
    return true;
  }
  cycles = extractFragmentSSSRCycles(atoms, bonds);
  if (cycles.empty()) {
    return true;
  }
  std::vector<unsigned int> fragToQueryAtom(atoms.size());
  for (size_t i = 0; i < atoms.size(); ++i) {
    fragToQueryAtom[i] = atoms[i]->getIdx();
  }
  const bool queryHonors =
      areCyclesSSSRRings(cycles, query, fragToQueryAtom, &p);
  if (p.BondCompareParameters.MatchFusedRingsStrict && !queryHonors) {
    return false;
  }
  if (p.BondCompareParameters.MatchFusedRingsStrict || !queryHonors) {
    checkParams = RingFusionCycleCheckParams(&p);
    checkParams.cycles = &cycles;
    checkParams.origParams = &p;
    checkParams.FinalMatchChecker = &finalMatchWithCycleFusionCheck;
    effectiveParams = &checkParams;
  }
  return true;
}

// Verifies during seed growth (`growSeeds()`) that a candidate MCS fragment `f`
// still embeds into at least `thresholdCount` targets once cycle-level
// ring-fusion constraints (`prepareCycleFusionMatchParams`) are applied. When
// `effectiveParams == &p`, existing seed matching has already verified the
// fragment so this returns `true` without redundant substructure searches.
bool checkIfRingsHonorFusion(const FMCS::MolFragment &f, const ROMol &query,
                             const std::vector<Target> &targets,
                             unsigned int thresholdCount,
                             const MCSParameters &p) {
  CycleAtomPairs cycles;
  RingFusionCycleCheckParams checkParams(&p);
  const MCSParameters *effectiveParams = &p;
  if (!prepareCycleFusionMatchParams(f.Atoms, f.Bonds, query, p, cycles,
                                     checkParams, effectiveParams)) {
    return false;
  }
  if (effectiveParams == &p) {
    return true;
  }
  Seed seed;
  seed.ExcludedBonds.resize(query.getNumBonds(), false);
  for (const auto &atom : f.Atoms) {
    seed.addAtom(atom);
  }
  for (const auto &bond : f.Bonds) {
    seed.addBond(bond);
  }
  unsigned int matchedTargets = 0;
  for (const auto &target : targets) {
    if (SubstructMatchCustomTable(
            target.Topology, *target.Molecule, seed.Topology, query,
            target.AtomMatchTable, target.BondMatchTable, effectiveParams,
            nullptr)) {
      if (++matchedTargets >= thresholdCount) {
        return true;
      }
    }
  }
  return false;
}

bool checkIfShouldAcceptMCS(const FMCS::MolFragment &f, const ROMol &query,
                            const std::vector<Target> &targets,
                            const MCSParameters &p) {
  if (!p.ShouldAcceptMCS || f.Bonds.empty()) {
    return true;
  }
  Seed seed;  // result MCS
  seed.ExcludedBonds.resize(query.getNumBonds(), false);

  for (const auto &atom : f.Atoms) {
    seed.addAtom(atom);
  }
  for (const auto &bond : f.Bonds) {
    seed.addBond(bond);
  }
  CycleAtomPairs cycles;
  RingFusionCycleCheckParams checkParams(&p);
  const MCSParameters *effectiveParams = &p;
  if (!prepareCycleFusionMatchParams(f.Atoms, f.Bonds, query, p, cycles,
                                     checkParams, effectiveParams)) {
    return false;
  }
  for (const auto &target : targets) {
    match_V_t match;
    bool targetMatched = SubstructMatchCustomTable(
        target.Topology, *target.Molecule, seed.Topology, query,
        target.AtomMatchTable, target.BondMatchTable, effectiveParams, &match);
    // it is OK to skip non-matches here as threshold could be < 1.0;
    // we only want to triage matches
    if (!targetMatched) {
      continue;
    }
    MatchVectType atomPairMatch;
    atomPairMatch.reserve(match.size());
    std::vector<unsigned int> queryToTargetAtomIdx(query.getNumAtoms(), NotSet);
    for (const auto &m : match) {
      auto queryAtomIdx = seed.Topology[m.first];
      auto targetAtomIdx = target.Topology[m.second];
      atomPairMatch.emplace_back(queryAtomIdx, targetAtomIdx);
      queryToTargetAtomIdx[queryAtomIdx] = targetAtomIdx;
    }
    MatchVectType bondPairMatch;
    auto numMcsBonds = boost::num_edges(seed.Topology);
    bondPairMatch.reserve(numMcsBonds);
    for (const auto &it :
         boost::make_iterator_range(boost::edges(seed.Topology))) {
      int queryBeginAtomIdx = seed.Topology[boost::source(it, seed.Topology)];
      int queryEndAtomIdx = seed.Topology[boost::target(it, seed.Topology)];
      const auto queryBond =
          query.getBondBetweenAtoms(queryBeginAtomIdx, queryEndAtomIdx);
      CHECK_INVARIANT(queryBond, "");
      const auto targetBeginAtomIdx =
          queryToTargetAtomIdx.at(queryBeginAtomIdx);
      CHECK_INVARIANT(targetBeginAtomIdx != NotSet, "");
      const auto targetEndAtomIdx = queryToTargetAtomIdx.at(queryEndAtomIdx);
      CHECK_INVARIANT(targetEndAtomIdx != NotSet, "");
      const auto targetBond = target.Molecule->getBondBetweenAtoms(
          targetBeginAtomIdx, targetEndAtomIdx);
      CHECK_INVARIANT(targetBond, "");
      bondPairMatch.emplace_back(queryBond->getIdx(), targetBond->getIdx());
    }
    if (!p.ShouldAcceptMCS(query, *target.Molecule, atomPairMatch,
                           bondPairMatch, &p)) {
      return false;
    }
  }
  return true;
}

}  // namespace
bool MaximumCommonSubgraph::growSeeds() {
  bool mcsFound = false;
  bool canceled = false;
  // Find MCS -- SDF Seed growing OPTIMISATION (it works in 3 times
  // faster)
  while (!Seeds.empty()) {
    if (getMaxNumberBonds() == QueryMoleculeMatchedBonds) {  // MCS == Query
      break;
    }
#ifdef VERBOSE_STATISTICS_ON
    VerboseStatistics.TotalSteps++;
#endif
    auto si = Seeds.begin();

    si->grow(*this);
    {
      const Seed &fs = Seeds.front();
      // bigger substructure found
      if (fs.CopyComplete) {
        bool possibleMCS = false;
        if (!Parameters.MaximizeBonds) {
          possibleMCS = (fs.getNumAtoms() > getMaxNumberAtoms() ||
                         (fs.getNumAtoms() == getMaxNumberAtoms() &&
                          fs.getNumBonds() > getMaxNumberBonds()));
        } else {
          possibleMCS = (fs.getNumBonds() > getMaxNumberBonds() ||
                         (fs.getNumBonds() == getMaxNumberBonds() &&
                          fs.getNumAtoms() > getMaxNumberAtoms()));
        }
        bool isDegenerateMCS = (fs.getNumBonds() == getMaxNumberBonds() &&
                                fs.getNumAtoms() == getMaxNumberAtoms());
        if (!possibleMCS && Parameters.StoreAll) {
          possibleMCS = isDegenerateMCS;
        }
        // #945: test here to see if the MCS actually has all rings closed
        if (possibleMCS && Parameters.BondCompareParameters.CompleteRingsOnly) {
          possibleMCS = checkIfRingsAreClosed(
              fs, Parameters.AtomCompareParameters.CompleteRingsOnly,
              Parameters);
        }
        if (possibleMCS) {
          possibleMCS = checkIfRingsHonorFusion(
              fs.MoleculeFragment, *QueryMolecule, Targets, ThresholdCount,
              Parameters);
        }
        if (possibleMCS) {
          possibleMCS = checkIfShouldAcceptMCS(
              fs.MoleculeFragment, *QueryMolecule, Targets, Parameters);
        }
        if (possibleMCS) {
          mcsFound = true;
#ifdef VERBOSE_STATISTICS_ON
          VerboseStatistics.MCSFoundStep = VerboseStatistics.TotalSteps;
          VerboseStatistics.MCSFoundTime = nanoClock();
#endif
          McsIdx.Atoms = fs.MoleculeFragment.Atoms;
          McsIdx.Bonds = fs.MoleculeFragment.Bonds;
          if (Parameters.Verbose) {
            std::cout << VerboseStatistics.TotalSteps
                      << " Seeds:" << Seeds.size() << " MCS "
                      << McsIdx.Atoms.size() << " atoms, "
                      << McsIdx.Bonds.size() << " bonds";
            printf(" for %.4lf seconds. bond[0]=%u\n",
                   double(VerboseStatistics.MCSFoundTime - To) / 1000000.,
                   McsIdx.Bonds.front()->getIdx());
          }
          if (Parameters.StoreAll) {
            if (!isDegenerateMCS) {
              DegenerateMcsMap.clear();
            }
            std::vector<unsigned int> key(McsIdx.Bonds.size());
            std::transform(McsIdx.Bonds.begin(), McsIdx.Bonds.end(),
                           key.begin(),
                           [](const auto bond) { return bond->getIdx(); });
            std::sort(key.begin(), key.end());
            MCS value(McsIdx);
            value.QueryMolecule = QueryMolecule;
            value.Targets = Targets;
            DegenerateMcsMap[key] = value;
          }
        }
      }
    }
    if (NotSet == si->GrowingStage) {  // finished
      Seeds.erase(si);
    }
    if (Parameters.ProgressCallback) {
      Stat.NumAtoms = getMaxNumberAtoms();
      Stat.NumBonds = getMaxNumberBonds();
      if (!Parameters.ProgressCallback(Stat, Parameters,
                                       Parameters.ProgressCallbackUserData)) {
        canceled = true;
        break;
      }
    }
  }

  if (mcsFound) {  // postponed copy of current set of molecules for
                   // threshold < 1.
    McsIdx.QueryMolecule = QueryMolecule;
    McsIdx.Targets = Targets;
  }
  return !canceled;
}  // namespace FMCS

struct AtomMatch {  // for each seed atom (matched)
  unsigned int QueryAtomIdx;
  unsigned int TargetAtomIdx;
  AtomMatch() : QueryAtomIdx(NotSet), TargetAtomIdx(NotSet) {}
};
typedef std::vector<AtomMatch> AtomMatchSet;

std::pair<std::string, ROMOL_SPTR>
MaximumCommonSubgraph::generateResultSMARTSAndQueryMol(
    const MCS &mcsIdx) const {
  // match the result MCS with all targets to check if it is exact match
  // or template
  Seed seed;  // result MCS
  seed.setStoreAllDegenerateMCS(Parameters.StoreAll);
  seed.ExcludedBonds.resize(mcsIdx.QueryMolecule->getNumBonds(), false);
  std::vector<AtomMatchSet> atomMatchResult(mcsIdx.Targets.size());
  std::vector<unsigned int> atomIdxMap(mcsIdx.QueryMolecule->getNumAtoms());
  std::vector<std::map<unsigned int, const Bond *>> bondMatchSet(
      mcsIdx.Bonds.size());  // key is unique BondType
  std::vector<std::map<unsigned int, const Atom *>> atomMatchSet(
      mcsIdx.Atoms.size());  // key is unique atomic number

  for (const auto &atom : mcsIdx.Atoms) {
    atomIdxMap[atom->getIdx()] = seed.getNumAtoms();
    seed.addAtom(atom);
  }
  for (const auto &bond : mcsIdx.Bonds) {
    seed.addBond(bond);
  }

  std::vector<unsigned int> matchedTargetIndices;
  if (!mcsIdx.Bonds.empty()) {
    CycleAtomPairs cycles;
    RingFusionCycleCheckParams checkParams(&Parameters);
    const MCSParameters *effectiveParams = &Parameters;
    prepareCycleFusionMatchParams(mcsIdx.Atoms, mcsIdx.Bonds,
                                  *mcsIdx.QueryMolecule, Parameters, cycles,
                                  checkParams, effectiveParams);
    for (const auto &tag : mcsIdx.Targets) {
      match_V_t match;  // THERE IS NO Bonds match INFO !!!!
      bool target_matched = SubstructMatchCustomTable(
          tag.Topology, *tag.Molecule, seed.Topology, *QueryMolecule,
          tag.AtomMatchTable, tag.BondMatchTable, effectiveParams, &match);
      if (!target_matched) {
        continue;
      }
      unsigned int itarget = &tag - &mcsIdx.Targets.front();
      matchedTargetIndices.push_back(itarget);
      atomMatchResult.at(itarget).resize(seed.getNumAtoms());
      for (const auto &m : match) {
        const auto ai = m.first;  // SeedAtomIdx
        atomMatchResult.at(itarget).at(ai).QueryAtomIdx =
            seed.Topology[m.first];
        atomMatchResult.at(itarget).at(ai).TargetAtomIdx =
            tag.Topology[m.second];
        const auto ta = tag.Molecule->getAtomWithIdx(tag.Topology[m.second]);
        if (ta->getAtomicNum() !=
            seed.MoleculeFragment.Atoms.at(ai)->getAtomicNum()) {
          atomMatchSet[ai][ta->getAtomicNum()] = ta;  // add
        }
      }
      // AND BUILD BOND MATCH INFO
      for (const auto &bond : mcsIdx.Bonds) {
        const auto bi = &bond - &mcsIdx.Bonds.front();
        const auto i = atomIdxMap.at(bond->getBeginAtomIdx());
        const auto j = atomIdxMap.at(bond->getEndAtomIdx());
        const auto ti = atomMatchResult.at(itarget).at(i).TargetAtomIdx;
        const auto tj = atomMatchResult.at(itarget).at(j).TargetAtomIdx;
        const auto tb = tag.Molecule->getBondBetweenAtoms(ti, tj);
        if (tb && bond->getBondType() != tb->getBondType()) {
          bondMatchSet[bi][tb->getBondType()] = tb;  // add
        }
      }
    }
  }

  // Generate result's SMARTS

  // create molecule from MCS for MolToSmarts()
  auto mol = new RWMol();
  ROMOL_SPTR molSptr(mol);
  RingInfo fallbackRi;
  const auto ri =
      getSymmetrizedRingInfo(*mcsIdx.QueryMolecule, &Parameters, fallbackRi);
  boost::dynamic_bitset<> mcsRingIsComplete;
  bool needAtomRingQueries =
      (Parameters.AtomCompareParameters.RingMatchesRingOnly ||
       Parameters.BondCompareParameters.MatchFusedRingsStrict);
  if (needAtomRingQueries) {
    mcsRingIsComplete.resize(ri->numRings(), true);
    boost::dynamic_bitset<> queryBondInMcs(mcsIdx.QueryMolecule->getNumBonds());
    for (const auto &bond : mcsIdx.Bonds) {
      queryBondInMcs.set(bond->getIdx());
    }
    const auto bondRings = ri->bondRings();
    for (size_t ringIdx = 0; ringIdx < bondRings.size(); ++ringIdx) {
      const auto bondRing = bondRings[ringIdx];
      for (const auto &bondIdx : bondRing) {
        if (!queryBondInMcs.test(bondIdx)) {
          mcsRingIsComplete.reset(ringIdx);
          break;
        }
      }
    }
  }
  for (const auto &atom : mcsIdx.Atoms) {
    auto queryAtomIdx = atom->getIdx();
    auto numAtomRings = ri->numAtomRings(queryAtomIdx);
    QueryAtom a;
    const auto ai = &atom - &mcsIdx.Atoms.front();
    if (Parameters.AtomTyper == MCSAtomCompareIsotopes ||
        Parameters.AtomCompareParameters
            .MatchIsotope) {  // do '[0*]-[0*]-[13*]' for CC[13NH2]
      a.setQuery(makeAtomIsotopeQuery(static_cast<int>(atom->getIsotope())));
    } else {
      // generate [#6] instead of C or c !
      a.setQuery(makeAtomNumQuery(atom->getAtomicNum()));
      // for all atomMatchSet[ai] items add atom query to template like
      // [#6,#17,#9, ... ]
      for (const auto &am : atomMatchSet.at(ai)) {
        a.expandQuery(makeAtomNumQuery(am.second->getAtomicNum()),
                      Queries::COMPOSITE_OR);
        if (Parameters.AtomCompareParameters.MatchChiralTag &&
            (am.second->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW ||
             am.second->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW)) {
          a.setChiralTag(am.second->getChiralTag());
        }
      }
    }
    if (needAtomRingQueries) {
      const auto &ringIndicesAtomIsMemberOf = ri->atomMembers(queryAtomIdx);
      auto numCompleteRings = std::count_if(
          ringIndicesAtomIsMemberOf.begin(), ringIndicesAtomIsMemberOf.end(),
          [&mcsRingIsComplete](const auto &ringIdx) {
            return mcsRingIsComplete.test(ringIdx);
          });
      if (Parameters.AtomCompareParameters.RingMatchesRingOnly &&
          !numCompleteRings) {
        auto q = makeAtomInRingQuery();
        q->setNegation(!numAtomRings);
        a.expandQuery(q, Queries::COMPOSITE_AND, true);
      } else if (Parameters.BondCompareParameters.MatchFusedRingsStrict &&
                 numAtomRings == 1 && numCompleteRings == 1) {
        auto ringSize =
            ri->atomRings().at(ringIndicesAtomIsMemberOf.front()).size();
        auto q = new ATOM_OR_QUERY;
        q->setDescription("AtomOr");
        q->addChild(QueryAtom::QUERYATOM_QUERY::CHILD_TYPE(
            makeAtomMinRingSizeQuery(ringSize)));
        auto q2 = makeAtomInNRingsQuery(1);
        q2->setNegation(true);
        q->addChild(QueryAtom::QUERYATOM_QUERY::CHILD_TYPE(q2));
        a.expandQuery(q, Queries::COMPOSITE_AND, true);
      }
    }
    mol->addAtom(&a, true, false);
  }
  for (const auto &bond : mcsIdx.Bonds) {
    QueryBond b;
    const auto bi = &bond - &mcsIdx.Bonds.front();
    const auto beginAtomIdx = atomIdxMap.at(bond->getBeginAtomIdx());
    const auto endAtomIdx = atomIdxMap.at(bond->getEndAtomIdx());
    b.setBeginAtomIdx(beginAtomIdx);
    b.setEndAtomIdx(endAtomIdx);
    b.setQuery(makeBondOrderEqualsQuery(bond->getBondType()));
    // add OR template if need
    for (const auto &bm : bondMatchSet.at(bi)) {
      b.expandQuery(makeBondOrderEqualsQuery(bm.second->getBondType()),
                    Queries::COMPOSITE_OR);
      if (Parameters.BondCompareParameters.MatchStereo &&
          bm.second->getStereo() > Bond::STEREOANY) {
        b.setStereo(bm.second->getStereo());
      }
    }
    if (Parameters.BondCompareParameters.RingMatchesRingOnly ||
        Parameters.BondCompareParameters.MatchFusedRingsStrict) {
      const auto numBondRings = ri->numBondRings(bond->getIdx());
      auto q = makeBondIsInRingQuery();
      q->setNegation(!numBondRings);
      b.expandQuery(q, Queries::COMPOSITE_AND, true);
    }
    mol->addBond(&b, false);
  }
  return std::make_pair(MolToSmarts(*mol, true), molSptr);
}

bool MaximumCommonSubgraph::createSeedFromMCS(size_t newQueryTarget,
                                              Seed &newSeed) {
  Seed mcs;
  mcs.setStoreAllDegenerateMCS(Parameters.StoreAll);
  mcs.ExcludedBonds.resize(McsIdx.QueryMolecule->getNumBonds(), false);
  std::vector<unsigned int> mcsAtomIdxMap(McsIdx.QueryMolecule->getNumAtoms());

  for (const auto &atom : McsIdx.Atoms) {
    mcsAtomIdxMap[atom->getIdx()] = mcs.addAtom(atom);
  }
  for (const auto &bond : McsIdx.Bonds) {
    mcs.addBond(bond);
  }

  const Target &newQuery = McsIdx.Targets.at(newQueryTarget);

  CycleAtomPairs cycles;
  RingFusionCycleCheckParams checkParams(&Parameters);
  const MCSParameters *effectiveParams = &Parameters;
  if (!prepareCycleFusionMatchParams(McsIdx.Atoms, McsIdx.Bonds,
                                     *McsIdx.QueryMolecule, Parameters, cycles,
                                     checkParams, effectiveParams)) {
    return false;
  }
  match_V_t match;
  bool target_matched = SubstructMatchCustomTable(
      newQuery.Topology, *newQuery.Molecule, mcs.Topology,
      *McsIdx.QueryMolecule, newQuery.AtomMatchTable, newQuery.BondMatchTable,
      effectiveParams, &match);
  if (!target_matched) {
    return false;
  }

  AtomMatchSet atomMatchResult(mcs.getNumAtoms());

  newSeed.ExcludedBonds.resize(newQuery.Molecule->getNumBonds(), false);

  for (const auto &m : match) {
    unsigned int ai = m.first;  // SeedAtomIdx in mcs seed
    atomMatchResult[ai].QueryAtomIdx = mcs.Topology[m.first];
    atomMatchResult[ai].TargetAtomIdx = newQuery.Topology[m.second];
    const auto ta =
        newQuery.Molecule->getAtomWithIdx(newQuery.Topology[m.second]);
    newSeed.addAtom(ta);
  }

  for (const auto &bond : McsIdx.Bonds) {
    unsigned int i = mcsAtomIdxMap.at(bond->getBeginAtomIdx());
    unsigned int j = mcsAtomIdxMap.at(bond->getEndAtomIdx());
    unsigned int ti = atomMatchResult.at(i).TargetAtomIdx;
    unsigned int tj = atomMatchResult.at(j).TargetAtomIdx;
    const auto tb = newQuery.Molecule->getBondBetweenAtoms(ti, tj);
    CHECK_INVARIANT(tb, "tb most not be NULL");
    newSeed.addBond(tb);
  }
  newSeed.computeRemainingSize(*newQuery.Molecule);
  return true;
}

MCSResult MaximumCommonSubgraph::find(const std::vector<ROMOL_SPTR> &src_mols) {
  clear();
  MCSResult res;

  if (src_mols.size() < 2) {
    throw std::runtime_error(
        "FMCS. Invalid argument. mols.size() must be at least 2");
  }
  if (Parameters.Threshold > 1.0) {
    throw std::runtime_error(
        "FMCS. Invalid argument. Parameter Threshold must be 1.0 or "
        "less.");
  }

  // minimal required number of matched targets:
  // at least one target, max all targets
  ThresholdCount = static_cast<unsigned int>(std::min(
      static_cast<int>(src_mols.size()) - 1,
      std::max(1, static_cast<int>(ceil(static_cast<double>(src_mols.size()) *
                                        Parameters.Threshold)) -
                      1)));

  // AtomCompareParameters.CompleteRingsOnly implies
  // BondCompareParameters.CompleteRingsOnly
  if (Parameters.AtomCompareParameters.CompleteRingsOnly) {
    Parameters.BondCompareParameters.CompleteRingsOnly = true;
  }

  // Selecting CompleteRingsOnly option also enables
  // --ring-matches-ring-only. ring--ring and chain bonds only match chain
  // bonds.
  if (Parameters.BondCompareParameters.CompleteRingsOnly) {
    Parameters.BondCompareParameters.RingMatchesRingOnly = true;
  }
  if (Parameters.AtomCompareParameters.CompleteRingsOnly) {
    Parameters.AtomCompareParameters.RingMatchesRingOnly = true;
  }

  unsigned int i = 0;
  boost::dynamic_bitset<> faked_ring_info(src_mols.size());
  for (const auto &src_mol : src_mols) {
    Molecules.push_back(src_mol.get());
    auto *ri = Molecules.back()->getRingInfo();
    if (!ri->isInitialized()) {
      ri->initialize();  // but do not fill out !!!
      faked_ring_info.set(i);
    } else if (ri->numRings() > 0 && !ri->isSymmSssr()) {
      buildSymmetrizedRingInfo(
          *Molecules.back(),
          Parameters.SymmetrizedRingInfo[Molecules.back()]);
    }
    ++i;
  }

  // sort source set of molecules by their 'size' and assume the smallest
  // molecule as a query
  std::stable_sort(Molecules.begin(), Molecules.end(), molPtr_NumBondLess);
  size_t startIdx = 0;
  size_t endIdx = Molecules.size() - ThresholdCount;
  while (startIdx < endIdx && !Molecules.at(startIdx)->getNumAtoms()) {
    ++startIdx;
  }
  bool areSeedsEmpty = false;
  for (size_t i = startIdx; i < endIdx && !areSeedsEmpty && !res.Canceled;
       ++i) {
    init(startIdx);
    if (Targets.empty()) {
      break;
    }
    MCSFinalMatchCheckFunction tff = Parameters.FinalMatchChecker;
    // skip final match check for initial seed to allow future growing
    Parameters.FinalMatchChecker = nullptr;
    makeInitialSeeds();
    Parameters.FinalMatchChecker = tff;  // restore final functor

    if (Parameters.Verbose) {
      std::cout << "Query " << MolToSmiles(*QueryMolecule) << " "
                << QueryMolecule->getNumAtoms() << "("
                << QueryMoleculeMatchedAtoms << ") atoms, "
                << QueryMolecule->getNumBonds() << "("
                << QueryMoleculeMatchedBonds << ") bonds\n";
    }

    areSeedsEmpty = Seeds.empty();
    res.Canceled = !(areSeedsEmpty || growSeeds());
    // verify what MCS is equal to one of initial seed for chirality match
    if (getMaxNumberBonds() == 0) {
      McsIdx = MCS();      // clear
      makeInitialSeeds();  // check all possible initial seeds
      areSeedsEmpty = Seeds.empty();
      if (!areSeedsEmpty) {
        const Seed &fs = Seeds.front();
        if ((1 == getMaxNumberBonds() ||
             !(Parameters.BondCompareParameters.CompleteRingsOnly &&
               fs.MoleculeFragment.Bonds.size() == 1 &&
               queryIsBondInRing(fs.MoleculeFragment.Bonds.front()))) &&
            checkIfShouldAcceptMCS(fs.MoleculeFragment, *QueryMolecule, Targets,
                                   Parameters)) {
          McsIdx.QueryMolecule = QueryMolecule;
          McsIdx.Targets = Targets;
          McsIdx.Atoms = fs.MoleculeFragment.Atoms;
          McsIdx.Bonds = fs.MoleculeFragment.Bonds;
        }
      }
      if (!McsIdx.QueryMolecule && QueryMoleculeSingleMatchedAtom) {
        McsIdx.QueryMolecule = QueryMolecule;
        McsIdx.Targets = Targets;
        McsIdx.Atoms =
            std::vector<const Atom *>{QueryMoleculeSingleMatchedAtom};
        McsIdx.Bonds = std::vector<const Bond *>();
      }
    } else if (i + 1 < endIdx) {
      Seed seed;
      if (createSeedFromMCS(i, seed)) {  // MCS is matched with new query
        Seeds.push_back(seed);
      }
      std::swap(
          Molecules.at(startIdx),
          Molecules.at(i + 1));  // change query molecule for threshold < 1.
    }
  }

  res.NumAtoms = getMaxNumberAtoms();
  if (!res.NumAtoms && QueryMoleculeSingleMatchedAtom) {
    res.NumAtoms = 1;
  }
  res.NumBonds = getMaxNumberBonds();

  if (res.NumBonds > 0 || QueryMoleculeSingleMatchedAtom) {
    if (!Parameters.StoreAll) {
      auto smartsQueryMolPair = generateResultSMARTSAndQueryMol(McsIdx);
      res.SmartsString = std::move(smartsQueryMolPair.first);
      res.QueryMol = std::move(smartsQueryMolPair.second);
    } else {
      std::transform(DegenerateMcsMap.begin(), DegenerateMcsMap.end(),
                     std::inserter(res.DegenerateSmartsQueryMolDict,
                                   res.DegenerateSmartsQueryMolDict.end()),
                     [this](const auto &pair) {
                       return generateResultSMARTSAndQueryMol(pair.second);
                     });
    }
  }

#ifdef VERBOSE_STATISTICS_ON
  if (Parameters.Verbose && res.NumAtoms > 0) {
    for (const auto &tag : Targets) {
      unsigned int itarget = &tag - &Targets.front();
      MatchVectType match;

      bool target_matched =
          res.QueryMol && SubstructMatch(*tag.Molecule, *res.QueryMol, match)
              ? true
              : false;
      if (!target_matched) {
        std::cout << "Target " << itarget + 1
                  << (target_matched ? " matched " : " MISMATCHED ")
                  << MolToSmiles(*tag.Molecule) << "\n";
      }
    }

    std::cout << "STATISTICS:\n";
    std::cout << "Total Growing Steps  = " << VerboseStatistics.TotalSteps
              << ", MCS found on " << VerboseStatistics.MCSFoundStep << " step";
    if (VerboseStatistics.MCSFoundTime - To > 0) {
      printf(", for %.4lf seconds\n",
             double(VerboseStatistics.MCSFoundTime - To) / 1000000.);
    } else {
      std::cout << ", for less than 1 second\n";
    }
    std::cout << "Initial   Seeds      = " << VerboseStatistics.InitialSeed
              << ",  Mismatched " << VerboseStatistics.MismatchedInitialSeed
              << "\n";
    std::cout << "Inspected Seeds      = " << VerboseStatistics.Seed << "\n";
    std::cout << "Rejected by BestSize = "
              << VerboseStatistics.RemainingSizeRejected << "\n";
    std::cout << "IndividualBondExcluded   = "
              << VerboseStatistics.IndividualBondExcluded << "\n";
#ifdef EXCLUDE_WRONG_COMPOSITION
    std::cout << "Rejected by WrongComposition = "
              << VerboseStatistics.WrongCompositionRejected << " [ "
              << VerboseStatistics.WrongCompositionDetected << " Detected ]\n";
#endif
    std::cout << "MatchCheck Seeds     = " << VerboseStatistics.SeedCheck
              << "\n";
    std::cout  //<< "\n"
        << "     MatchCalls = " << VerboseStatistics.MatchCall << "\n"
        << "     MatchFound = " << VerboseStatistics.MatchCallTrue << "\n";
    std::cout << " fastMatchCalls = " << VerboseStatistics.FastMatchCall << "\n"
              << " fastMatchFound = " << VerboseStatistics.FastMatchCallTrue
              << "\n";
    std::cout << " slowMatchCalls = "
              << VerboseStatistics.MatchCall -
                     VerboseStatistics.FastMatchCallTrue
              << "\n"
              << " slowMatchFound = " << VerboseStatistics.SlowMatchCallTrue
              << "\n";

#ifdef VERBOSE_STATISTICS_FASTCALLS_ON
    std::cout << "AtomFunctorCalls = " << VerboseStatistics.AtomFunctorCalls
              << "\n";
    std::cout << "BondCompareCalls = " << VerboseStatistics.BondCompareCalls
              << "\n";
#endif
    std::cout << "  DupCacheFound = " << VerboseStatistics.DupCacheFound
              << "   " << VerboseStatistics.DupCacheFoundMatch << " matched, "
              << VerboseStatistics.DupCacheFound -
                     VerboseStatistics.DupCacheFoundMatch
              << " mismatched\n";
#ifdef FAST_SUBSTRUCT_CACHE
    std::cout << "HashCache size  = " << HashCache.keyssize() << " keys\n";
    std::cout << "HashCache size  = " << HashCache.fullsize() << " entries\n";
    std::cout << "FindHashInCache = " << VerboseStatistics.FindHashInCache
              << "\n";
    std::cout << "HashFoundInCache= " << VerboseStatistics.HashKeyFoundInCache
              << "\n";
    std::cout << "ExactMatchCalls = " << VerboseStatistics.ExactMatchCall
              << "\n"
              << "ExactMatchFound = " << VerboseStatistics.ExactMatchCallTrue
              << "\n";
#endif
  }
#endif

  auto pos = faked_ring_info.find_first();
  while (pos != boost::dynamic_bitset<>::npos) {
    src_mols[pos]->getRingInfo()->reset();
    pos = faked_ring_info.find_next(pos);
  }

  clear();
  return res;
}

bool MaximumCommonSubgraph::checkIfMatchAndAppend(Seed &seed) {
#ifdef VERBOSE_STATISTICS_ON
  ++VerboseStatistics.SeedCheck;
#endif
#ifdef FAST_SUBSTRUCT_CACHE
  SubstructureCache::HashKey cacheKey;
  SubstructureCache::TIndexEntry *cacheEntry = nullptr;
#endif

  bool foundInCache = false;
  bool foundInDupCache = false;

  {
#ifdef DUP_SUBSTRUCT_CACHE
    if (DuplicateCache.find(seed.DupCacheKey, foundInCache)) {
// duplicate found. skip match() but store both seeds, because they will grow by
// different paths !!!
#ifdef VERBOSE_STATISTICS_ON
      VerboseStatistics.DupCacheFound++;
      VerboseStatistics.DupCacheFoundMatch += foundInCache ? 1 : 0;
#endif
      if (!foundInCache) {  // mismatched !!!
        return false;
      }
    }
    foundInDupCache = foundInCache;
#endif
#ifdef FAST_SUBSTRUCT_CACHE
    if (!foundInCache) {
#ifdef VERBOSE_STATISTICS_ON
      ++VerboseStatistics.FindHashInCache;
#endif
      cacheEntry =
          HashCache.find(seed, QueryAtomLabels, QueryBondLabels, cacheKey);
      if (cacheEntry) {  // possibly found. check for hash collision
#ifdef VERBOSE_STATISTICS_ON
        ++VerboseStatistics.HashKeyFoundInCache;
#endif
        // check hash collisions (time +3%):
        for (const auto &g : *cacheEntry) {
          if (g.m_vertices.size() != seed.getNumAtoms() ||
              g.m_edges.size() != seed.getNumBonds()) {
            continue;
          }
#ifdef VERBOSE_STATISTICS_ON
          ++VerboseStatistics.ExactMatchCall;
#endif
          // EXACT MATCH
          foundInCache = SubstructMatchCustomTable(
              g, *QueryMolecule, seed.Topology, *QueryMolecule,
              QueryAtomMatchTable, QueryBondMatchTable, &Parameters);
#ifdef VERBOSE_STATISTICS_ON
          if (foundInCache) {
            ++VerboseStatistics.ExactMatchCallTrue;
          } else {
            break;
          }
#endif
        }
      }
    }
#endif
  }
  bool found = foundInCache;

  if (!found) {
    found = match(seed);
  }

  Seed *newSeed = nullptr;

  {
    if (found) {  // Store new generated seed, if found in cache or in
                  // all(- threshold) targets
      newSeed = &Seeds.add(seed);
      newSeed->CopyComplete = false;

#ifdef DUP_SUBSTRUCT_CACHE
      if (!foundInDupCache &&
          seed.getNumBonds() >= 3) {  // only seed with a ring
                                      // can be duplicated -
                                      // do not store very
                                      // small seed in cache
        DuplicateCache.add(seed.DupCacheKey, true);
      }
#endif
#ifdef FAST_SUBSTRUCT_CACHE
      if (!foundInCache) {
        HashCache.add(seed, cacheKey, cacheEntry);
      }
#endif
    } else {
#ifdef DUP_SUBSTRUCT_CACHE
      if (seed.getNumBonds() > 3) {
        DuplicateCache.add(seed.DupCacheKey,
                           false);  // opt. cache mismatched duplicates too
      }
#endif
    }
  }
  if (newSeed) {
    *newSeed = seed;  // non-blocking copy for MULTI_THREAD and best CPU
                      // utilization
  }

  return found;  // new matched seed has been actually added
}

bool MaximumCommonSubgraph::match(Seed &seed) {
  unsigned int max_miss = Targets.size() - ThresholdCount;
  unsigned int missing = 0;
  unsigned int passed = 0;

  for (const auto &tag : Targets) {
    unsigned int itarget = &tag - &Targets.front();
#ifdef VERBOSE_STATISTICS_ON
    {
      ++VerboseStatistics.MatchCall;
    }
#endif
    bool target_matched = false;
    if (!seed.MatchResult.empty() && !seed.MatchResult.at(itarget).empty()) {
      target_matched = matchIncrementalFast(seed, itarget);
    }
    if (!target_matched) {  // slow full match
      match_V_t match;      // THERE IS NO Bonds match INFO !!!!
      target_matched = SubstructMatchCustomTable(
          tag.Topology, *tag.Molecule, seed.Topology, *QueryMolecule,
          tag.AtomMatchTable, tag.BondMatchTable, &Parameters, &match);
      // save current match info
      if (target_matched) {
        if (seed.MatchResult.empty()) {
          seed.MatchResult.resize(Targets.size());
        }
        seed.MatchResult[itarget].init(seed, match, *QueryMolecule, tag);
      } else if (!seed.MatchResult.empty()) {
        seed.MatchResult[itarget].clear();  //.Empty = true; // == fast clear();
      }
#ifdef VERBOSE_STATISTICS_ON
      if (target_matched) {
        ++VerboseStatistics.SlowMatchCallTrue;
      }
#endif
    }

    if (target_matched) {
      if (++passed >= ThresholdCount) {  // it's enough
        break;
      }
    } else {  // mismatched
      if (++missing > max_miss) {
        break;
      }
    }
  }
  if (missing <= max_miss) {
#ifdef VERBOSE_STATISTICS_ON
    ++VerboseStatistics.MatchCallTrue;
#endif
    return true;
  }
  return false;
}

// call it for each target, if failed perform full match check
bool MaximumCommonSubgraph::matchIncrementalFast(Seed &seed,
                                                 unsigned int itarget) {
// use and update results of previous match stored in the seed
#ifdef VERBOSE_STATISTICS_ON
  {
    ++VerboseStatistics.FastMatchCall;
  }
#endif
  const auto &target = Targets.at(itarget);
  auto &match = seed.MatchResult.at(itarget);
  if (match.empty()) {
    return false;
  }
  /*
  // CHIRALITY: FinalMatchCheck:
  if(Parameters.AtomCompareParameters.MatchChiralTag ||
  Parameters.FinalMatchChecker) {   // TEMP
          match.clear();
          return false;
  }
  */
  bool matched = false;
  for (unsigned int newBondSeedIdx = match.MatchedBondSize;
       newBondSeedIdx < seed.getNumBonds(); newBondSeedIdx++) {
    matched = false;
    bool atomAdded = false;
    const auto newBond = seed.MoleculeFragment.Bonds.at(newBondSeedIdx);
    unsigned int newBondQueryIdx = newBond->getIdx();

    // seed's index of atom from which new bond was added
    unsigned int newBondSourceAtomSeedIdx;
    // seed's index of atom on other end of the bond
    unsigned int newBondOtherAtomSeedIdx;
    unsigned int i =
        seed.MoleculeFragment.SeedAtomIdxMap.at(newBond->getBeginAtomIdx());
    unsigned int j =
        seed.MoleculeFragment.SeedAtomIdxMap.at(newBond->getEndAtomIdx());
    if (i >= match.MatchedAtomSize) {
      // this is new atom in the seed
      newBondSourceAtomSeedIdx = j;
      newBondOtherAtomSeedIdx = i;
    } else {
      newBondSourceAtomSeedIdx = i;
      newBondOtherAtomSeedIdx = j;
    }
    unsigned int newBondOtherAtomQueryIdx =
        seed.MoleculeFragment.Atoms.at(newBondOtherAtomSeedIdx)->getIdx();
    unsigned int newBondSourceAtomQueryIdx =
        seed.MoleculeFragment.Atoms.at(newBondSourceAtomSeedIdx)->getIdx();
    // matched to newBondSourceAtomSeedIdx
    unsigned int newBondSourceAtomTargetIdx =
        match.TargetAtomIdx.at(newBondSourceAtomQueryIdx);
    const Bond *tb = nullptr;
    unsigned int newBondOtherAtomTargetIdx = NotSet;

    if (newBondOtherAtomSeedIdx < match.MatchedAtomSize) {
      // new bond between old atoms - both are
      // matched to exact atoms in the target
      newBondOtherAtomTargetIdx =
          match.TargetAtomIdx.at(newBondOtherAtomQueryIdx);
      // target bond between Source and Other atom
      tb = target.Molecule->getBondBetweenAtoms(newBondSourceAtomTargetIdx,
                                                newBondOtherAtomTargetIdx);
      if (tb) {
        // bond exists, check match with query molecule
        unsigned int tbi = tb->getIdx();
        unsigned int qbi =
            seed.MoleculeFragment.Bonds.at(newBondSeedIdx)->getIdx();
        if (!match.VisitedTargetBonds.test(tbi)) {
          // false if target bond is already matched
          matched = target.BondMatchTable.at(qbi, tbi);
        }
      }
    } else {
      // enumerate all bonds from source atom in the target
      const auto atom =
          target.Molecule->getAtomWithIdx(newBondSourceAtomTargetIdx);
      for (const auto &nbri :
           boost::make_iterator_range(target.Molecule->getAtomBonds(atom))) {
        tb = (*target.Molecule)[nbri];
        if (match.VisitedTargetBonds.test(tb->getIdx())) {
          continue;
        }
        newBondOtherAtomTargetIdx = tb->getBeginAtomIdx();
        if (newBondSourceAtomTargetIdx == newBondOtherAtomTargetIdx) {
          newBondOtherAtomTargetIdx = tb->getEndAtomIdx();
        }
        if (match.VisitedTargetAtoms.test(newBondOtherAtomTargetIdx)) {
          continue;
        }
        // check OtherAtom and bond
        matched = target.AtomMatchTable.at(newBondOtherAtomQueryIdx,
                                           newBondOtherAtomTargetIdx) &&
                  target.BondMatchTable.at(
                      seed.MoleculeFragment.Bonds.at(newBondSeedIdx)->getIdx(),
                      tb->getIdx());
        if (matched) {
          atomAdded = true;
          break;
        }
      }
    }

    if (matched) {      // update match history
      if (atomAdded) {  // new atom has been added
        match.MatchedAtomSize++;
        match.TargetAtomIdx[newBondOtherAtomQueryIdx] =
            newBondOtherAtomTargetIdx;
        match.VisitedTargetAtoms.set(newBondOtherAtomTargetIdx);
      }
      match.MatchedBondSize++;
      match.TargetBondIdx[newBondQueryIdx] = tb->getIdx();
      match.VisitedTargetBonds.set(tb->getIdx());
    } else {
      match.clear();
      return false;
    }
  }

  if (match.MatchedAtomSize != seed.getNumAtoms() ||
      match.MatchedBondSize !=
          seed.getNumBonds()) {  // number of unique items !!!
    match.clear();
    return false;
  }
  // CHIRALITY: FinalMatchCheck
  if (matched && Parameters.FinalMatchChecker) {
    std::vector<std::uint32_t> c1;
    c1.reserve(seed.getNumAtoms());
    std::vector<std::uint32_t> c2;
    c2.reserve(target.Molecule->getNumAtoms());
    for (unsigned int si = 0; si < seed.getNumAtoms(); ++si) {
      // index in the seed topology
      c1.push_back(si);
      c2.push_back(match.TargetAtomIdx.at(seed.Topology[si]));
    }
    matched = Parameters.FinalMatchChecker(c1.data(), c2.data(), *QueryMolecule,
                                           seed.Topology, *target.Molecule,
                                           target.Topology,
                                           &Parameters);  // check CHIRALITY
    if (!matched) {
      match.clear();
    }
  }
#ifdef VERBOSE_STATISTICS_ON
  if (matched) {
#ifdef MULTI_THREAD
    Guard statlock(StatisticsMutex);
#endif
    ++VerboseStatistics.FastMatchCallTrue;
  }
#endif
  return matched;
}
}  // namespace FMCS
}  // namespace RDKit
