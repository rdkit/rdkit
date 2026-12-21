//
//  Copyright (C) 2026 ETH Zurich
//  Created by: Katharina Buchthal
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "JointRing.h"
#include "RDGeneral/types.h"
#include "ROMol.h"

namespace RDKit {
std::vector<JointRingConstraint> collectJRConstraints(const ROMol &mol) {
  std::vector<JointRingConstraint> jrToAtomIdx;
  auto transfer = [&jrToAtomIdx](const auto &b, const auto value,
                                 const bool exclude = false) {
    for (const auto idx : b) {
      if (idx >= jrToAtomIdx.size()) {
        jrToAtomIdx.resize(idx + 1u);
      }
      if (exclude) {
        jrToAtomIdx[idx].excluded.emplace_back(value);
      } else {
        jrToAtomIdx[idx].joint.emplace_back(value);
      }
    }
  };
  for (const auto *atom : mol.atoms()) {
    JointRingIds jrIndices;
    if (!atom->getPropIfPresent(common_properties::_CXJointRingIDs,
                                jrIndices)) {
      continue;
    }
    transfer(jrIndices.joint, atom->getIdx());
    transfer(jrIndices.excluded, atom->getIdx(), true);
  }
  return jrToAtomIdx;
}
}  // namespace RDKit