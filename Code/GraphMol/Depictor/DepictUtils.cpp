//
//  Copyright (C) 2003-2025 greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/types.h>
#include <cmath>
#include <Geometry/point.h>
#include "DepictUtils.h"
#include <RDGeneral/Invariant.h>
#include <GraphMol/Chirality.h>
#include <algorithm>
#include <functional>
#include <utility>
#include <boost/dynamic_bitset.hpp>

namespace {
static const char *FORMER_NBR_INDICES = "__formerNbrIndices";
static const char *FORMER_IDX = "__formerIdx";
}  // end anonymous namespace

namespace RDDepict {
double BOND_LEN = 1.5;
double COLLISION_THRES = 0.70;
double BOND_THRES = 0.50;
double ANGLE_OPEN = 0.1222;  // that is about 7 deg
unsigned int MAX_COLL_ITERS = 15;
double HETEROATOM_COLL_SCALE = 1.3;
unsigned int NUM_BONDS_FLIPS = 3;

// Path angle expansion parameters
double ANGLE_EXPANSION_INCREMENT = 0.0873;  // 5 degrees per step
double MAX_ANGLE_EXPANSION = 3. * ANGLE_EXPANSION_INCREMENT;
unsigned int MAX_ANGLE_EXPANSION_ITERS = 20;
  
std::uint64_t getAtomDepictRank(const RDKit::Atom *at) {
  const int maxAtNum = 1000;
  const int maxDeg = 100;
  int anum = at->getAtomicNum();
  anum = anum == 1 ? maxAtNum : anum;  // favor non-hydrogen atoms
  int deg = at->getDegree();
  std::vector<std::pair<unsigned int, unsigned int>> neighbors;
  neighbors.reserve(deg);
  for (const auto nbr : at->getOwningMol().atomNeighbors(at)) {
    neighbors.emplace_back(nbr->getAtomicNum(), nbr->getDegree());
  }
  std::sort(neighbors.begin(), neighbors.end());
  // Hash the sorted local environment so atom order does not affect this
  // tie breaker. Keep element and degree as the primary ordering criteria.
  const auto neighborHash =
      gboost::hash_range(neighbors.begin(), neighbors.end());
  constexpr std::uint64_t hashBits = 16;
  return ((static_cast<std::uint64_t>(maxDeg * anum + deg) << hashBits) |
          (neighborHash & ((1u << hashBits) - 1)));
}

RDGeom::INT_POINT2D_MAP embedRing(const RDKit::INT_VECT &ring) {
  // The process here is very straight forward
  // we take the center of the ring to lies at the origin put the first
  // point at the origin and then sweep
  // anticlockwise so by an angle A = 360/n for the next point
  // the length of the arm (l) we want to sweep is easy to compute given the
  // bond length (b) we want to use for each bond in the ring (for now
  // we will assume that this bond length is the same for all bonds in the ring
  //  l = b/sqrt(2*(1 - cos(A))
  // the above formula derives from the triangle formula, where side 'c' is
  // given
  // in terms of sides 'a' and 'b' as
  // c = a^2 + b^2 - 2.a.b.cos(A)
  // where A is the angle between a and b

  // compute the sweep angle
  unsigned int na = ring.size();
  double ang = 2 * M_PI / na;

  // compute the arm length
  double al = BOND_LEN / (sqrt(2 * (1 - cos(ang))));

  RDGeom::INT_POINT2D_MAP res;

  for (unsigned int i = 0; i < na; ++i) {
    auto x = al * cos(i * ang);
    auto y = al * sin(i * ang);
    RDGeom::Point2D loc(x, y);
    res[ring[i]] = loc;
  }

  return res;
}

void transformPoints(RDGeom::INT_POINT2D_MAP &nringCor,
                     const RDGeom::Transform2D &trans) {
  std::for_each(nringCor.begin(), nringCor.end(),
                [&trans](auto &elem) { trans.TransformPoint(elem.second); });
}

RDGeom::Point2D computeBisectPoint(const RDGeom::Point2D &rcr, double ang,
                                   const RDGeom::Point2D &nb1,
                                   const RDGeom::Point2D &nb2) {
  RDGeom::Point2D cloc = nb1;
  cloc += nb2;
  cloc *= 0.5;
  if (ang > M_PI) {
    // invert the cloc
    cloc -= rcr;
    cloc *= -1.0;
    cloc += rcr;
  }
  return cloc;
}

RDGeom::Point2D reflectPoint(const RDGeom::Point2D &point,
                             const RDGeom::Point2D &loc1,
                             const RDGeom::Point2D &loc2) {
  RDGeom::Point2D org(0.0, 0.0);
  RDGeom::Point2D xaxis(1.0, 0.0);
  RDGeom::Point2D cent = (loc1 + loc2);
  cent *= 0.5;

  RDGeom::Transform2D trans;
  trans.SetTransform(org, xaxis, cent, loc1);

  /// reverse transform
  RDGeom::Transform2D itrans;
  itrans.SetTransform(cent, loc1, org, xaxis);

  RDGeom::INT_POINT2D_MAP_I nci;
  RDGeom::Point2D res;
  res = point;
  trans.TransformPoint(res);
  res.y = -res.y;
  itrans.TransformPoint(res);
  return res;
}

void reflectPoints(RDGeom::INT_POINT2D_MAP &coordMap,
                   const RDGeom::Point2D &loc1, const RDGeom::Point2D &loc2) {
  std::for_each(coordMap.begin(), coordMap.end(), [&loc1, &loc2](auto &elem) {
    reflectPoint(elem.second, loc1, loc2);
  });
}

namespace {
int findPlacedNbr(unsigned int aid, const RDKit::INT_VECT &nbrs,
                  const RDKit::ROMol &mol) {
  // Find the already-placed neighbor, i.e. atom A from setNbrOrder()'s header
  // comment. The remaining neighbors are the atoms still to be arranged.
  int ref = -1;
  for (auto anbr : mol.atomNeighbors(mol.getAtomWithIdx(aid))) {
    if (std::find(nbrs.begin(), nbrs.end(), static_cast<int>(anbr->getIdx())) ==
        nbrs.end()) {
      ref = anbr->getIdx();
    }
  }
  return ref;
}

unsigned int countBranchSize(unsigned int centerAtomIdx,
                             unsigned int branchAtomIdx,
                             const RDKit::ROMol &mol) {
  // Count every atom reachable through the branch without crossing back
  // through the center. This deliberately includes rings because degree-4
  // ordering is about visual footprint, not just acyclic chain depth.
  boost::dynamic_bitset<> visited(mol.getNumAtoms());
  visited.set(centerAtomIdx);
  RDKit::INT_VECT stack{static_cast<int>(branchAtomIdx)};
  unsigned int branchSize = 0;

  while (!stack.empty()) {
    auto current = stack.back();
    stack.pop_back();
    if (visited[current]) {
      continue;
    }
    visited.set(current);
    ++branchSize;
    for (const auto nextNbr : mol.atomNeighbors(mol.getAtomWithIdx(current))) {
      auto nextIdx = nextNbr->getIdx();
      if (!visited[nextIdx]) {
        stack.push_back(nextIdx);
      }
    }
  }
  return branchSize;
}

RDKit::INT_VECT arrangeNbrsAroundPlacedNbr(int ref, RDKit::INT_VECT thold,
                                           unsigned int resSize) {
  // we should be here unless we have more than 3 atoms to worry about
  CHECK_INVARIANT(thold.size() > 3, "");

  // This preserves the historical degree-4 slot assignment: after sorting,
  // the two highest-priority substituents land opposite each other, while the
  // remaining substituents are placed in the two 90-degree side slots.
  unsigned int ln = thold.size();
  int tint = thold[ln - 3];
  thold[ln - 3] = thold[ln - 2];
  thold[ln - 2] = tint;

  // go clock wise along the list from this position for the arranged neighbor
  // list
  RDKit::INT_VECT res;
  res.reserve(thold.size());
  auto pos = std::find(thold.begin(), thold.end(), ref);
  if (pos != thold.end()) {
    res.insert(res.end(), pos + 1, thold.end());
  }
  if (pos != thold.begin()) {
    res.insert(res.end(), thold.begin(), pos);
  }

  POSTCONDITION(res.size() == resSize, "");
  return res;
}

RDKit::INT_VECT setNbrOrderImpl(unsigned int aid, const RDKit::INT_VECT &nbrs,
                                const RDKit::ROMol &mol,
                                bool useBranchSize) {
  PRECONDITION(aid < mol.getNumAtoms(), "");
  int ref = findPlacedNbr(aid, nbrs, mol);
  RDKit::INT_VECT thold = nbrs;
  if (ref >= 0) {
    thold.push_back(ref);
  }

  thold = rankAtomsByRank(mol, thold);

  if (useBranchSize) {
    std::map<int, unsigned int> branchSizes;
    for (auto nbr : nbrs) {
      branchSizes[nbr] = countBranchSize(aid, nbr, mol);
    }
    // The already-placed branch may be large even when every new substituent
    // is terminal. In that case, keep the rank-based placement of the new
    // atoms instead of moving the placed neighbor to a different slot.
    const auto hasExtendedBranch = std::any_of(
        nbrs.begin(), nbrs.end(),
        [&branchSizes](auto nbr) { return branchSizes.at(nbr) > 1; });
    if (hasExtendedBranch) {
      if (ref >= 0) {
        branchSizes[ref] = countBranchSize(aid, ref, mol);
      }
      // Keep atom ranks as the stable tie-break for extended branches.
      std::stable_sort(thold.begin(), thold.end(),
                       [&branchSizes](auto nbr1, auto nbr2) {
                         return branchSizes.at(nbr1) < branchSizes.at(nbr2);
                       });
    }
  }

  return arrangeNbrsAroundPlacedNbr(ref, thold, nbrs.size());
}
}  // namespace

RDKit::INT_VECT setNbrOrder(unsigned int aid, const RDKit::INT_VECT &nbrs,
                            const RDKit::ROMol &mol) {
  return setNbrOrderImpl(aid, nbrs, mol, false);
}

RDKit::INT_VECT setNbrOrderByBranchSize(unsigned int aid,
                                        const RDKit::INT_VECT &nbrs,
                                        const RDKit::ROMol &mol) {
  return setNbrOrderImpl(aid, nbrs, mol, true);
}

int pickFirstRingToEmbed(const RDKit::ROMol &mol,
                         const RDKit::VECT_INT_VECT &fusedRings) {
  // Start with the ring with the fewest substituents, then the largest ring.
  // For ties, prefer the ring with higher-ranked atom environments. Equal
  // rank signatures still retain ring discovery order.
  int res = -1;
  unsigned int maxSize = 0;
  std::vector<std::uint64_t> bestRanks;
  int subs, minsubs = static_cast<int>(1e8);
  int cnt = 0;
  for (const auto &fusedRing : fusedRings) {
    subs = 0;
    std::vector<std::uint64_t> ranks;
    ranks.reserve(fusedRing.size());
    for (auto rii : fusedRing) {
      const auto atom = mol.getAtomWithIdx(rii);
      if (atom->getDegree() > 2) {
        ++subs;
      }
      ranks.push_back(getAtomDepictRank(atom));
    }
    std::sort(ranks.begin(), ranks.end(), std::greater<>{});
    if (subs < minsubs ||
        (subs == minsubs &&
         (fusedRing.size() > maxSize ||
          (fusedRing.size() == maxSize && ranks > bestRanks)))) {
      res = cnt;
      minsubs = subs;
      maxSize = fusedRing.size();
      bestRanks = std::move(ranks);
    }
    cnt++;
  }
  return res;
}

RDKit::VECT_INT_VECT findCoreRings(const RDKit::VECT_INT_VECT &fusedRings,
                                   RDKit::INT_VECT &coreRingsIds,
                                   const RDKit::ROMol &mol) {
  // simplify the fused rings to a set of core rings by iteratively removing
  // rings that share only one or two consecutive atoms. These
  // are trivial to embed after the core rings have been embedded and will make
  // template matching more powerful since it will not be affected by the side
  // rings

  boost::dynamic_bitset<> removedRings(fusedRings.size());
  bool removedARing = false;
  do {
    removedARing = false;
    for (unsigned int currRingId = 0; currRingId < fusedRings.size();
         currRingId++) {
      if (removedRings[currRingId] || removedARing) {
        continue;
      }
      auto nIntersectingAtoms = 0u;
      int aid1 = -1;
      int aid2 = -1;
      for (unsigned int otherRingId = 0; otherRingId < fusedRings.size();
           otherRingId++) {
        if (currRingId == otherRingId || removedRings[otherRingId]) {
          continue;
        }
        RDKit::INT_VECT commmonAtoms;
        RDKit::Intersect(fusedRings[currRingId], fusedRings[otherRingId],
                         commmonAtoms);
        for (auto rii : commmonAtoms) {
          if (rii != aid1 && rii != aid2) {
            ++nIntersectingAtoms;
            if (aid1 == -1) {
              aid1 = rii;
            } else {
              aid2 = rii;
            }
            if (nIntersectingAtoms == 2) {
              break;
            }
          }
        }
      }
      // note that the set of rings is not SSSR because we use symmetrizeSSSR,
      // so we cannot force a check for only one fused ring. Instead we make
      // sure that this ring shares only one atom or one bond (two consecutive
      // atoms)
      if (nIntersectingAtoms == 1 ||
          (nIntersectingAtoms == 2 &&
           mol.getBondBetweenAtoms(aid1, aid2) != nullptr)) {
        removedRings[currRingId] = true;
        removedARing = true;
      }
    }
  } while (removedARing);
  RDKit::VECT_INT_VECT res;
  for (unsigned int currRingId = 0; currRingId < fusedRings.size();
       currRingId++) {
    if (!removedRings[currRingId]) {
      res.push_back(fusedRings[currRingId]);
      coreRingsIds.push_back(currRingId);
    }
  }
  return res;
}

RDKit::INT_VECT findNextRingToEmbed(const RDKit::INT_VECT &doneRings,
                                    const RDKit::VECT_INT_VECT &fusedRings,
                                    int &nextId) {
  // REVIEW: We are changing this after Issue166
  // Originally the ring that have maximum number of atoms in common with the
  // atoms
  // that have already been embedded will be the ring that will get embedded.
  // But
  // if we can find a ring with two atoms in common with the embedded atoms, we
  // will choose that first before systems with more than 2 atoms in common.
  // Cases with two atoms in common are in general flat systems to start with
  // and can be embedded cleanly. when there are more than 2 atoms in common,
  // these are most likely bridged systems, which are screwed up anyway, might
  // as well screw them up later if we do not have a system with two rings in
  // common then we will return the ring with max, common atoms
  PRECONDITION(doneRings.size() > 0, "");
  PRECONDITION(fusedRings.size() > 1, "");

  RDKit::INT_VECT commonAtoms, res, doneAtoms, notDone;
  for (int i = 0; i < rdcast<int>(fusedRings.size()); i++) {
    if (std::find(doneRings.begin(), doneRings.end(), i) == doneRings.end()) {
      notDone.push_back(i);
    }
  }

  RDKit::Union(fusedRings, doneAtoms, &notDone);

  int maxCommonAtoms = 0;

  int currRingId = 0;
  for (const auto &fusedRing : fusedRings) {
    if (std::find(doneRings.begin(), doneRings.end(), currRingId) !=
        doneRings.end()) {
      currRingId++;
      continue;
    }
    commonAtoms.clear();
    int numCommonAtoms = 0;
    for (auto rii : fusedRing) {
      if (std::find(doneAtoms.begin(), doneAtoms.end(), (rii)) !=
          doneAtoms.end()) {
        commonAtoms.push_back(rii);
        numCommonAtoms++;
      }
    }
    if (numCommonAtoms == 2) {
      // if we found a ring with two atoms in common get out
      nextId = currRingId;
      return commonAtoms;  // FIX: this causes the rendering to be non-canonical
    }
    if (numCommonAtoms > maxCommonAtoms) {
      maxCommonAtoms = numCommonAtoms;
      nextId = currRingId;
      res = commonAtoms;
    }
    ++currRingId;
  }
  // here is an additional constrain we will put on the common atoms it is quite
  // likely that the common atoms form a chain (it is possible we can construct
  // some weird cases where this does not hold true - but for now we will assume
  // this is true. However the IDs in the res may not be in the order of going
  // from one end of the chain to the other -
  //  here is an example C1CCC(CC12)CCC2
  // - two rings here with three atoms in common
  // let ring1:(0,1,2,3,4,5) be a ring that is already embedded, then let
  // ring2:(4,3,6,7,8,5) be the ring that we found to be the next ring we should
  // embed. The commonAtoms are (4,3,5) - note that they will be in this order
  // since the rings are always traversed in order. Now we would like these
  // common atoms to be returned in the order (5,4,3) - then we have a
  // continuous chain, we can do this by simply looking at the original ring
  // order (4,3,6,7,8,5) and observing that 5 need to come to the front

  // find out how many atoms from the end we need to move to the front
  unsigned int cmnLst = 0;
  unsigned int nCmn = res.size();
  for (unsigned int i = 0; i < nCmn; i++) {
    if (res[i] == fusedRings[nextId][i]) {
      cmnLst++;
    } else {
      break;
    }
  }
  // now do the moving if we have to
  if ((cmnLst > 0) && (cmnLst < res.size())) {
    RDKit::INT_VECT tempV = res;

    for (unsigned int i = cmnLst; i < nCmn; i++) {
      res[i - cmnLst] = tempV[i];
    }
    unsigned int nMov = nCmn - cmnLst;
    for (unsigned int i = 0; i < cmnLst; i++) {
      res[nMov + i] = tempV[i];
    }
  }

  POSTCONDITION(res.size() > 0, "");
  return res;
}

RDKit::INT_VECT getAllRotatableBonds(const RDKit::ROMol &mol) {
  RDKit::INT_VECT res;
  for (const auto bond : mol.bonds()) {
    int bid = bond->getIdx();
    if ((bond->getStereo() <= RDKit::Bond::STEREOANY) &&
        (!(mol.getRingInfo()->numBondRings(bid)))) {
      res.push_back(bid);
    }
  }
  return res;
}

RDKit::INT_VECT getRotatableBonds(const RDKit::ROMol &mol, unsigned int aid1,
                                  unsigned int aid2) {
  PRECONDITION(aid1 < mol.getNumAtoms(), "");
  PRECONDITION(aid2 < mol.getNumAtoms(), "");

  RDKit::INT_LIST path = RDKit::MolOps::getShortestPath(mol, aid1, aid2);
  RDKit::INT_VECT res;
  if (path.size() >= 4) {
    // remove the first atom (aid1) and last atom (aid2)
    CHECK_INVARIANT(static_cast<unsigned int>(path.front()) == aid1,
                    "bad first element");
    path.pop_front();
    CHECK_INVARIANT(static_cast<unsigned int>(path.back()) == aid2,
                    "bad last element");
    path.pop_back();

    auto pid = path.front();
    for (auto aid : path) {
      if (aid == pid) {
        continue;
      }
      const RDKit::Bond *bond = mol.getBondBetweenAtoms(pid, aid);
      int bid = bond->getIdx();
      if ((bond->getStereo() <= RDKit::Bond::STEREOANY) &&
          (!(mol.getRingInfo()->numBondRings(bid)))) {
        res.push_back(bid);
      }
      pid = aid;
    }
  }
  return res;
}

bool isSpiroCenter(unsigned int aid, const RDKit::ROMol *mol) {
  PRECONDITION(mol, "");
  PRECONDITION(aid < mol->getNumAtoms(), "");

  // Cheap check first: spiro center should have exactly 4 neighbors
  unsigned int degree = mol->getAtomWithIdx(aid)->getDegree();
  if (degree != 4) {
    return false;
  }

  const auto ringInfo = mol->getRingInfo();
  const auto ringIndices = ringInfo->atomMembers(aid);
  if (ringIndices.size() != 2) {
    return false;
  }

  // Get the two rings containing this atom
  const auto atomRings = ringInfo->atomRings();
  const auto ring1Members = atomRings[ringIndices[0]];
  const auto ring2Members = atomRings[ringIndices[1]];

  // Use dynamic_bitset for efficient set operations
  boost::dynamic_bitset<> ring1(mol->getNumAtoms());
  boost::dynamic_bitset<> ring2(mol->getNumAtoms());

  for (auto idx : ring1Members) {
    ring1.set(idx);
  }
  for (auto idx : ring2Members) {
    ring2.set(idx);
  }

  // Check that the two rings share ONLY this atom (spiro)
  boost::dynamic_bitset<> shared = ring1 & ring2;
  if (shared.count() != 1) {
    // Rings share more than just this atom - not a spiro
    return false;
  }

  // Verify that each ring has exactly 2 neighbors of the spiro atom
  int ring1_neighbors = 0;
  int ring2_neighbors = 0;

  for (auto nbr : mol->atomNeighbors(mol->getAtomWithIdx(aid))) {
    unsigned int nbrIdx = nbr->getIdx();
    bool in_ring1 = ring1.test(nbrIdx);
    bool in_ring2 = ring2.test(nbrIdx);

    if (in_ring1 && !in_ring2) {
      ring1_neighbors++;
    } else if (in_ring2 && !in_ring1) {
      ring2_neighbors++;
    } else {
      // Neighbor is in both rings or neither - not a spiro
      return false;
    }
  }

  if (ring1_neighbors != 2 || ring2_neighbors != 2) {
    return false;
  }

  return true;
}

RDKit::INT_VECT getSpiroCenters(const RDKit::ROMol &mol, unsigned int aid1,
                                unsigned int aid2) {
  PRECONDITION(aid1 < mol.getNumAtoms(), "");
  PRECONDITION(aid2 < mol.getNumAtoms(), "");

  RDKit::INT_LIST path = RDKit::MolOps::getShortestPath(mol, aid1, aid2);
  RDKit::INT_VECT res;

  for (auto aid : path) {
    if (isSpiroCenter(aid, &mol)) {
      res.push_back(aid);
    }
  }

  return res;
}

void getNbrAtomAndBondIds(unsigned int aid, const RDKit::ROMol *mol,
                          RDKit::INT_VECT &aids, RDKit::INT_VECT &bids) {
  CHECK_INVARIANT(mol, "");
  unsigned int na = mol->getNumAtoms();
  URANGE_CHECK(aid, na);

  for (auto nbr : mol->atomNeighbors(mol->getAtomWithIdx(aid))) {
    auto bi = mol->getBondBetweenAtoms(aid, nbr->getIdx())->getIdx();
    aids.push_back(nbr->getIdx());
    bids.push_back(bi);
  }
}

// find pairs of bonds that can be permuted at a non-ring degree 4
// node. This function will return only those pairs that cannot be
// permuted by flipping a rotatable bond
//
//       D
//       |
//       b3
//       |
//  A-b1-B-b2-C
//       |
//       b4
//       |
//       E
// For example in the above situation on the pairs (b1, b3) and (b1, b4) will be
// returned
// All other permutations can be achieved via a rotatable bond flip.
INT_PAIR_VECT findBondsPairsToPermuteDeg4(const RDGeom::Point2D &center,
                                          const RDKit::INT_VECT &nbrBids,
                                          const VECT_C_POINT &nbrLocs) {
  INT_PAIR_VECT res;

  // make sure there are four of them
  CHECK_INVARIANT(nbrBids.size() == 4, "");
  CHECK_INVARIANT(nbrLocs.size() == 4, "");

  std::vector<RDGeom::Point2D> nbrPts;
  nbrPts.reserve(nbrLocs.size());
  for (const auto &nloc : nbrLocs) {
    RDGeom::Point2D v = (*nloc) - center;
    nbrPts.push_back(v);
  }

  // now find the lay out of the bonds and return the bonds that are 90deg to
  // the
  // the bond to the first neighbor; i.e. we want to find b3 and b4 in the above
  // picture
  double dp1 = nbrPts[0].dotProduct(nbrPts[1]);
  if (fabs(dp1) < 1.e-3) {
    // the first two vectors are perpendicular to each other. We now have b1
    // and b3 we need to find b4
    INT_PAIR p1(nbrBids[0], nbrBids[1]);
    res.push_back(p1);

    double dp2 = nbrPts[0].dotProduct(nbrPts[2]);
    if (fabs(dp2) < 1.e-3) {
      // now we found b4 as well return the results
      INT_PAIR p2(nbrBids[0], nbrBids[2]);
      res.push_back(p2);
    } else {
      // bids[0] and bids[2] are opposite to each other and we know bids[1] is
      // perpendicular to bids[0]. So bids[3] is also perpendicular to bids[0]
      INT_PAIR p2(nbrBids[0], nbrBids[3]);
      res.push_back(p2);
    }
    return res;
  } else {
    // bids[0] and bids[1] are opposite to each other, so bids[2] and bids[3]
    // must
    // be perpendicular to bids[0]
    INT_PAIR p1(nbrBids[0], nbrBids[2]);
    res.push_back(p1);
    INT_PAIR p2(nbrBids[0], nbrBids[3]);
    res.push_back(p2);
    return res;
  }
}

template <class T>
T rankAtomsByRank(const RDKit::ROMol &mol, const T &commAtms, bool ascending) {
  const auto natms = commAtms.size();
  std::vector<std::pair<std::uint64_t, unsigned int>> rankAid;
  rankAid.reserve(natms);
  for (const auto aid : commAtms) {
    unsigned int rank = aid;
    const auto at = mol.getAtomWithIdx(aid);
    // we try for a pseudo-canonical ordering in order to always get the same
    // coords for the same molecule.
    if (!at->getPropIfPresent(RDKit::common_properties::_CIPRank, rank)) {
      // _CIPRank, assigned by the legacy stereochem code, is not set,
      //  check for _ChiralAtomRank, assigned by the new stereochem code.
      if (at->getPropIfPresent(RDKit::common_properties::_ChiralAtomRank,
                               rank)) {
        // the ordering of the CIP ranks and chiral atom ranks are (roughly)
        // inverted, so reverse this one to be consistent with the old
        // _CIPRank-driven behavior
        rank = mol.getNumAtoms() - rank;
      }
      rankAid.emplace_back(
          static_cast<std::uint64_t>(rank) +
              static_cast<std::uint64_t>(mol.getNumAtoms()) *
                  getAtomDepictRank(at),
          aid);
    } else {
      rankAid.emplace_back(rank, aid);
    }
  }
  if (ascending) {
    std::stable_sort(rankAid.begin(), rankAid.end(),
                     [](const auto &e1, const auto &e2) { return e1 < e2; });
  } else {
    std::stable_sort(rankAid.begin(), rankAid.end(),
                     [](const auto &e1, const auto &e2) { return e1 > e2; });
  }
  T res;
  std::for_each(rankAid.begin(), rankAid.end(),
                [&res](const auto &elem) { res.push_back(elem.second); });
  return res;
}

template RDKit::INT_VECT rankAtomsByRank(const RDKit::ROMol &mol,
                                         const RDKit::INT_VECT &commAtms,
                                         bool ascending);
template RDKit::INT_DEQUE rankAtomsByRank(const RDKit::ROMol &mol,
                                          const RDKit::INT_DEQUE &commAtms,
                                          bool ascending);
template RDKit::INT_LIST rankAtomsByRank(const RDKit::ROMol &mol,
                                         const RDKit::INT_LIST &commAtms,
                                         bool ascending);

namespace {
unsigned int computeAcyclicBranchDepth(unsigned int currentAtom,
                                       boost::dynamic_bitset<> &visited,
                                       const RDKit::ROMol &mol) {
  // Stop at ring atoms - they're already embedded as templates
  if (mol.getRingInfo()->numAtomRings(currentAtom) > 0) {
    return 0;
  }

  visited.set(currentAtom);

  unsigned int maxChildDepth = 0;
  const auto *atom = mol.getAtomWithIdx(currentAtom);
  for (const auto *nbr : mol.atomNeighbors(atom)) {
    unsigned int nbrIdx = nbr->getIdx();
    if (!visited[nbrIdx]) {
      maxChildDepth = std::max(
          maxChildDepth, computeAcyclicBranchDepth(nbrIdx, visited, mol));
    }
  }

  return 1 + maxChildDepth;
}
}  // namespace

BRANCH_DEPTH_MAP computeBranchDepths(const RDKit::ROMol &mol) {
  BRANCH_DEPTH_MAP depthMap;
  unsigned int numAtoms = mol.getNumAtoms();

  for (unsigned int atomIdx = 0; atomIdx < numAtoms; ++atomIdx) {
    const auto *atom = mol.getAtomWithIdx(atomIdx);

    // For each neighbor, compute the longest acyclic path in that direction.
    for (const auto *nbr : mol.atomNeighbors(atom)) {
      unsigned int nbrIdx = nbr->getIdx();

      boost::dynamic_bitset<> visited(numAtoms);
      visited.set(atomIdx);  // Don't backtrack through current atom

      unsigned int depth = computeAcyclicBranchDepth(nbrIdx, visited, mol);
      depthMap[std::make_pair(atomIdx, nbrIdx)] = depth;
    }
  }

  return depthMap;
}

bool hasTerminalRGroupOrQueryHydrogen(const RDKit::ROMol &mol) {
  // we do not need the allowRGroups logic if there are no
  // terminal dummy atoms
  auto atoms = mol.atoms();
  return std::any_of(atoms.begin(), atoms.end(),
                     RDKit::isAtomTerminalRGroupOrQueryHydrogen);
}

std::unique_ptr<RDKit::RWMol> prepareTemplateForRGroups(
    RDKit::RWMol &templateMol) {
  auto queryParams = RDKit::MolOps::AdjustQueryParameters::noAdjustments();
  queryParams.adjustSingleBondsToDegreeOneNeighbors = true;
  queryParams.adjustSingleBondsBetweenAromaticAtoms = true;
  RDKit::MolOps::adjustQueryProperties(templateMol, &queryParams);
  std::map<unsigned int, unsigned int> removedIdxToNbrIdx;
  std::unique_ptr<RDKit::RWMol> reducedTemplateMol;
  for (const auto &bond : templateMol.bonds()) {
    int atomIdxToRemove = -1;
    int nbrIdx = -1;
    auto beginAtom = bond->getBeginAtom();
    auto endAtom = bond->getEndAtom();
    if (RDKit::isAtomTerminalRGroupOrQueryHydrogen(beginAtom) &&
        endAtom->hasQuery()) {
      atomIdxToRemove = beginAtom->getIdx();
      nbrIdx = endAtom->getIdx();
    } else if (RDKit::isAtomTerminalRGroupOrQueryHydrogen(endAtom) &&
               beginAtom->hasQuery()) {
      atomIdxToRemove = endAtom->getIdx();
      nbrIdx = beginAtom->getIdx();
    }
    if (atomIdxToRemove != -1) {
      removedIdxToNbrIdx[atomIdxToRemove] = nbrIdx;
    }
  }
  if (!removedIdxToNbrIdx.empty()) {
    reducedTemplateMol.reset(new RDKit::RWMol(templateMol));
    for (auto reducedTemplateAtom : reducedTemplateMol->atoms()) {
      auto formerIdx = reducedTemplateAtom->getIdx();
      reducedTemplateAtom->setProp(FORMER_IDX, formerIdx);
      auto it = removedIdxToNbrIdx.find(formerIdx);
      if (it != removedIdxToNbrIdx.end()) {
        auto otherAtom = reducedTemplateMol->getAtomWithIdx(it->second);
        std::vector<unsigned int> formerNbrIndices;
        otherAtom->getPropIfPresent(FORMER_NBR_INDICES, formerNbrIndices);
        formerNbrIndices.push_back(formerIdx);
        otherAtom->setProp(FORMER_NBR_INDICES, formerNbrIndices);
      }
    }
    reducedTemplateMol->beginBatchEdit();
    for (const auto &pair : removedIdxToNbrIdx) {
      reducedTemplateMol->removeAtom(
          reducedTemplateMol->getAtomWithIdx(pair.first));
    }
    reducedTemplateMol->commitBatchEdit();
  }
  return reducedTemplateMol;
}

void reducedToFullMatches(const RDKit::ROMol &reducedQuery,
                          const RDKit::ROMol &molHs,
                          std::vector<RDKit::MatchVectType> &matches) {
  boost::dynamic_bitset<> molHsMatches(molHs.getNumAtoms());
  for (auto &match : matches) {
    molHsMatches.reset();
    for (const auto &pair : match) {
      molHsMatches.set(pair.second);
    }
    RDKit::MatchVectType newMatch;
    for (auto pairIt = match.begin(); pairIt != match.end(); ++pairIt) {
      const auto reducedQueryAtom = reducedQuery.getAtomWithIdx(pairIt->first);
      const auto molAtom = molHs.getAtomWithIdx(pairIt->second);
      unsigned int formerIdx;
      reducedQueryAtom->getProp(FORMER_IDX, formerIdx);
      pairIt->first = formerIdx;
      std::vector<unsigned int> formerNbrIndices;
      reducedQueryAtom->getPropIfPresent(FORMER_NBR_INDICES, formerNbrIndices);
      for (const auto &molNbr : molHs.atomNeighbors(molAtom)) {
        if (formerNbrIndices.empty()) {
          break;
        }
        auto molNbrIdx = molNbr->getIdx();
        if (!molHsMatches.test(molNbrIdx)) {
          auto formerNbrIdx = formerNbrIndices.back();
          formerNbrIndices.pop_back();
          newMatch.emplace_back(formerNbrIdx, molNbrIdx);
        }
      }
    }
    auto matchSize = match.size();
    match.resize(matchSize + newMatch.size());
    std::move(newMatch.begin(), newMatch.end(), match.begin() + matchSize);
  }
}

bool invertWedgingIfMolHasFlipped(RDKit::ROMol &mol,
                                  const RDGeom::Transform3D &trans) {
  constexpr double FLIP_THRESHOLD = -0.99;
  auto zRot = trans.getVal(2, 2);
  bool shouldFlip = zRot < FLIP_THRESHOLD;
  if (shouldFlip) {
    RDKit::Chirality::invertMolBlockWedgingInfo(mol);
  }
  return shouldFlip;
}
}  // namespace RDDepict
