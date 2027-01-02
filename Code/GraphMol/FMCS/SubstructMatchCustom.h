//
//  Copyright (C) 2014 Novartis Institutes for BioMedical Research
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/export.h>
#pragma once
#include <limits>
#include <vector>
#include "FMCS.h"
#include "Graph.h"
#include "MatchTable.h"

namespace RDKit {
namespace FMCS {
typedef std::vector<
    std::pair<FMCS::Graph::vertex_descriptor, FMCS::Graph::vertex_descriptor>>
    match_V_t;
const unsigned int NotSet = std::numeric_limits<unsigned int>::max();

// deterministic measure of the work done by substructure matching
struct MatchStepCounter {
  unsigned int Count = 0;
  unsigned int Limit = 0;  // 0: no limit
  bool Enforce = false;    // if false, steps are counted but never refused
  bool Refused = false;    // set once a step has been refused

  bool exhausted() const { return Enforce && Limit && Count >= Limit; }
  bool step() {
    if (exhausted()) {
      Refused = true;
      return false;
    }
    if (Count < std::numeric_limits<unsigned int>::max()) {
      ++Count;  // does not wrap around in a long search without a limit
    }
    return true;
  }
};

RDKIT_FMCS_EXPORT bool SubstructMatchCustomTable(
    const FMCS::Graph &target, const ROMol &target_mol,
    const FMCS::Graph &query,
    const ROMol &querySrc  // seed and full source query molecules
    ,
    const MatchTable &atomMatchTable, const MatchTable &bondMatchTable,
    const MCSParameters *parameters = nullptr  // for final checker (CHIRALITY)
    ,
    match_V_t *match = nullptr,
    MatchStepCounter *counter = nullptr  // may interrupt the match
);

RDKIT_FMCS_EXPORT bool SubstructMatchCustom(
    const FMCS::Graph &target, const ROMol &mol, const FMCS::Graph &query,
    const ROMol &querySrc  // seed and full source query molecules
    ,
    MCSAtomCompareFunction atomCompare, MCSBondCompareFunction bondCompare,
    MCSFinalMatchCheckFunction finalCompare,
    const MCSAtomCompareParameters &acp, const MCSBondCompareParameters &bcp,
    void *user_data, match_V_t *match = nullptr);
}  // namespace FMCS
}  // namespace RDKit
