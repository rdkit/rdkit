//
//  Copyright (c) 2022 Brian P Kelley
//  All rights reserved.
//
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "CDXMLParser.h"
#include <GraphMol/RDKitBase.h>
#include <GraphMol/RWMol.h>

#ifndef RDK_BUILD_CHEMDRAW_SUPPORT
#include <boost/property_tree/xml_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <algorithm>
#include <GraphMol/MolOps.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/ChemTransforms/MolFragmenter.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <RDGeneral/BadFileException.h>
#include <fstream>
#include <sstream>
#include <GraphMol/FileParsers/MolFileStereochem.h>
#include <RDGeneral/FileParseException.h>

using boost::property_tree::ptree;
namespace RDKit {

namespace {
const std::string NEEDS_FUSE("CDXML_NEEDS_FUSE");
const std::string CDXML_FRAG_ID("CDXML_FRAG_ID");
const std::string FUSE_LABEL("CDXML_NODE_ID");
const std::string CDX_SCHEME_ID("CDX_SCHEME_ID");
const std::string CDX_STEP_ID("CDX_STEP_ID");
const std::string CDX_REAGENT_ID("CDX_REAGENT_ID");
const std::string CDX_PRODUCT_ID("CDX_PRODUCT_ID");
const std::string CDX_AGENT_ID("CDX_AGENT_ID");
const std::string CDX_ATOM_POS("CDX_ATOM_POS");
const std::string CDX_ATOM_ID("_CDX_ATOM_ID");
const std::string CDX_BOND_ID("_CDX_BOND_ID");
const std::string CDX_BOND_ORDERING("CDX_BOND_ORDERING");

constexpr double RDKIT_DEPICT_BONDLENGTH = 1.5;

//! ChemDraw stores 3D coordinates in drawing space: flipped y and z
//!  from the RDKit.  ChemDraw's own MOL export uses
//!     mol = (x, -y, -z) / 19.698
//!  but the stored scale changes when the drawing is scaled, so the scale is
//!  fit per molecule (getChemDraw3DAngstromsPerPoint) and 19.698 is only the
//!  fallback when there are no usable bonds.
constexpr double CHEMDRAW_3D_POINTS_PER_ANGSTROM = 19.698;

struct BondInfo {
  enum class QueryType {
    None,
    Any,
    SingleOrDouble,
    SingleOrAromatic,
    DoubleOrAromatic,
  };
  enum class TopologyType {
    None,
    Ring,
    Chain
  };

  int bond_id = -1;
  int start = -1;
  int end = -1;
  Bond::BondType order;
  std::string display;
  QueryType queryType = QueryType::None;
  TopologyType topology = TopologyType::None;
  Bond::BondType getBondType() { return order; }
  bool validate(const std::map<unsigned int, Atom *> &ids,
                unsigned int num_atoms) const {
    auto s = ids.find(start);
    auto e = ids.find(end);
    if (s == ids.end() || e == ids.end()) {
      return false;
    }
    auto st = s->second->getIdx();
    auto et = e->second->getIdx();

    return (st < num_atoms && et < num_atoms && st != et);
  }
};

struct StereoGroupInfo {
  int sgroup = -1;
  bool conflictingSgroupTypes = false;
  StereoGroupType grouptype;
  std::vector<Atom *> atoms;
};

struct SchemeInfo {
  int scheme_id;
  int step_id;
  std::vector<unsigned int> ReactionStepProducts;
  std::vector<unsigned int> ReactionStepReactants;
  std::vector<unsigned int> ReactionStepObjectsAboveArrow;
  std::vector<unsigned int> ReactionStepObjectsBelowArrow;
  std::vector<unsigned int> ReactionStepAtomMap;
};

unsigned int get_fuse_label(Atom *atm) {
  // return atm->getAtomMapNum(); easier debugging
  unsigned int label = 0;  // default is no label
  atm->getPropIfPresent<unsigned int>(FUSE_LABEL, label);
  return label;
}

void set_fuse_label(Atom *atm, unsigned int idx) {
  // atm->setAtomMapNum(idx); //for debugging
  if (idx) {
    atm->setProp<unsigned int>(FUSE_LABEL, idx);
  } else {
    atm->clearProp(FUSE_LABEL);
  }
}

template <typename Q>
Atom *addquery(Q *qry, std::string symbol, RWMol &mol, unsigned int idx) {
  PRECONDITION(qry, "bad query");
  auto *atm = mol.getAtomWithIdx(idx);
  auto qa = std::make_unique<QueryAtom>(*atm);
  qa->setQuery(qry);
  qa->setNoImplicit(true);
  mol.replaceAtom(idx, qa.get());
  Atom *res = mol.getAtomWithIdx(idx);
  if (symbol != "") {
    res->setProp(common_properties::atomLabel, symbol);
  }
  return res;
}

bool isRQueryLabel(const std::string &label) {
  return !label.empty() && label[0] == 'R';
}

bool isAnyNonHydrogenQueryLabel(const std::string &label) {
  return label == "A" || label == "a";
}

bool isWildcardQueryLabel(const std::string &label) {
  return label == "*" || isRQueryLabel(label);
}

enum class AtomUnsaturationConstraint {
  None,
  MustBeAbsent,
  MustBePresent
};

constexpr auto CDXML_FREE_SITES_PROP = "_cdxmlFreeSites";
constexpr auto CDXML_RING_BOND_COUNT_AS_DRAWN_PROP =
    "_cdxmlRingBondCountAsDrawn";
constexpr auto CDXML_LINK_NODE_MIN_REP_PROP = "_cdxmlLinkNodeMinRep";
constexpr auto CDXML_LINK_NODE_MAX_REP_PROP = "_cdxmlLinkNodeMaxRep";
constexpr auto CDXML_VARIABLE_ATTACHMENT_ENDPOINTS_PROP =
    "_cdxmlVariableAttachmentEndpoints";

void applyAtomQueryRestrictions(
    RWMol &mol, Atom *&atom, const v2::CDXMLParser::CDXMLParserParams &params,
    bool restrictImplicitHydrogens, int ringBondCount,
    bool ringBondCountAtLeast, int substituentCount, int maxSubstituentCount,
    AtomUnsaturationConstraint unsaturation) {
  if (!params.parseQueries) {
    return;
  }
  if (!restrictImplicitHydrogens && ringBondCount < 0 &&
      !ringBondCountAtLeast && substituentCount < 0 &&
      maxSubstituentCount < 0 &&
      unsaturation == AtomUnsaturationConstraint::None) {
    return;
  }

  auto *queryAtom =
      static_cast<QueryAtom *>(QueryOps::replaceAtomWithQueryAtom(&mol, atom));
  queryAtom->setNoImplicit(true);

  if (restrictImplicitHydrogens) {
    queryAtom->expandQuery(makeAtomImplicitHCountQuery(0));
  }
  if (ringBondCount >= 0) {
    queryAtom->expandQuery(makeAtomRingBondCountQuery(ringBondCount));
  } else if (ringBondCountAtLeast) {
    queryAtom->expandQuery(makeAtomRingBondCountQuery<ATOM_LESSEQUAL_QUERY>(
        4, "less_AtomRingBondCount"));
  }
  if (substituentCount >= 0) {
    queryAtom->expandQuery(makeAtomExplicitDegreeQuery(substituentCount));
  }
  if (maxSubstituentCount >= 0) {
    queryAtom->expandQuery(makeAtomRangeQuery(0, maxSubstituentCount, false,
                                              false, queryAtomExplicitDegree,
                                              "range_AtomExplicitDegree"));
  }
  if (unsaturation != AtomUnsaturationConstraint::None) {
    auto *unsaturationQuery = makeAtomUnsaturatedQuery();
    if (unsaturation == AtomUnsaturationConstraint::MustBeAbsent) {
      unsaturationQuery->setNegation(true);
    }
    queryAtom->expandQuery(unsaturationQuery);
  }

  atom = queryAtom;
}

void applyDeferredFreeSitesQueryRestrictions(
    RWMol &mol, const v2::CDXMLParser::CDXMLParserParams &params) {
  if (!params.parseQueries) {
    return;
  }

  for (auto atom : mol.atoms()) {
    if (!atom->hasProp(CDXML_FREE_SITES_PROP)) {
      continue;
    }

    int freeSites = 0;
    atom->getProp(CDXML_FREE_SITES_PROP, freeSites);
    const auto minDegree = static_cast<int>(atom->getDegree());
    auto *queryAtom = static_cast<QueryAtom *>(
        QueryOps::replaceAtomWithQueryAtom(&mol, atom));
    queryAtom->setNoImplicit(true);
    queryAtom->expandQuery(makeAtomRangeQuery(
        minDegree, minDegree + freeSites, false, false, queryAtomExplicitDegree,
        "range_AtomExplicitDegree"));
    queryAtom->clearProp(CDXML_FREE_SITES_PROP);
  }
}

void applyDeferredRingBondCountAsDrawnQueryRestrictions(
    RWMol &mol, const v2::CDXMLParser::CDXMLParserParams &params) {
  if (!params.parseQueries) {
    return;
  }

  bool hasDeferredRingBondCount = false;
  for (auto atom : mol.atoms()) {
    if (atom->hasProp(CDXML_RING_BOND_COUNT_AS_DRAWN_PROP)) {
      hasDeferredRingBondCount = true;
      break;
    }
  }
  if (!hasDeferredRingBondCount) {
    return;
  }

  MolOps::fastFindRings(mol);
  for (auto atom : mol.atoms()) {
    if (!atom->hasProp(CDXML_RING_BOND_COUNT_AS_DRAWN_PROP)) {
      continue;
    }

    auto ringBondCount = 0;
    for (const auto bond : mol.atomBonds(atom)) {
      if (bond->getOwningMol().getRingInfo()->numBondRings(bond->getIdx())) {
        ++ringBondCount;
      }
    }
    auto *queryAtom = static_cast<QueryAtom *>(
        QueryOps::replaceAtomWithQueryAtom(&mol, atom));
    queryAtom->setNoImplicit(true);
    queryAtom->expandQuery(makeAtomRingBondCountQuery(ringBondCount));
    queryAtom->clearProp(CDXML_RING_BOND_COUNT_AS_DRAWN_PROP);
  }
}

void applyDeferredLinkNodeProperties(RWMol &mol) {
  std::string linkNodes;
  for (auto atom : mol.atoms()) {
    if (!atom->hasProp(CDXML_LINK_NODE_MIN_REP_PROP) ||
        !atom->hasProp(CDXML_LINK_NODE_MAX_REP_PROP)) {
      continue;
    }

    int minRep = 0;
    int maxRep = 0;
    atom->getProp(CDXML_LINK_NODE_MIN_REP_PROP, minRep);
    atom->getProp(CDXML_LINK_NODE_MAX_REP_PROP, maxRep);
    atom->clearProp(CDXML_LINK_NODE_MIN_REP_PROP);
    atom->clearProp(CDXML_LINK_NODE_MAX_REP_PROP);
    if (minRep <= 0 || maxRep < minRep) {
      BOOST_LOG(rdWarningLog) << "Invalid LinkNode repeat range on atom "
                              << atom->getIdx() << std::endl;
      continue;
    }

    std::vector<unsigned int> neighborIdxs;
    neighborIdxs.reserve(atom->getDegree());
    for (const auto neighbor : mol.atomNeighbors(atom)) {
      neighborIdxs.push_back(neighbor->getIdx());
    }
    if (neighborIdxs.size() != 2) {
      BOOST_LOG(rdWarningLog)
          << "Only LinkNodes with exactly two neighbors are supported on atom "
          << atom->getIdx() << std::endl;
      continue;
    }
    if (neighborIdxs[0] > neighborIdxs[1]) {
      std::swap(neighborIdxs[0], neighborIdxs[1]);
    }

    if (!linkNodes.empty()) {
      linkNodes += "|";
    }
    linkNodes += std::to_string(minRep) + " " + std::to_string(maxRep) + " 2 " +
                 std::to_string(atom->getIdx() + 1) + " " +
                 std::to_string(neighborIdxs[0] + 1) + " " +
                 std::to_string(atom->getIdx() + 1) + " " +
                 std::to_string(neighborIdxs[1] + 1);
  }
  if (!linkNodes.empty()) {
    std::string existing;
    if (mol.getPropIfPresent(common_properties::molFileLinkNodes, existing) &&
        !existing.empty()) {
      linkNodes = existing + "|" + linkNodes;
    }
    mol.setProp(common_properties::molFileLinkNodes, linkNodes);
  }
}

void applyDeferredVariableAttachmentProperties(RWMol &mol) {
  std::map<unsigned int, unsigned int> atomIdToIdx;
  for (auto atom : mol.atoms()) {
    unsigned int atomId = 0;
    if (atom->getPropIfPresent(CDX_ATOM_ID, atomId)) {
      atomIdToIdx[atomId] = atom->getIdx();
    }
  }

  for (auto atom : mol.atoms()) {
    if (!atom->hasProp(CDXML_VARIABLE_ATTACHMENT_ENDPOINTS_PROP)) {
      continue;
    }

    std::vector<unsigned int> attachmentIds;
    atom->getProp(CDXML_VARIABLE_ATTACHMENT_ENDPOINTS_PROP, attachmentIds);
    atom->clearProp(CDXML_VARIABLE_ATTACHMENT_ENDPOINTS_PROP);
    if (attachmentIds.empty()) {
      continue;
    }
    if (atom->getDegree() != 1) {
      BOOST_LOG(rdWarningLog) << "Only attachment-point nodes with a single "
                                 "substituent bond are supported on atom "
                              << atom->getIdx() << std::endl;
      continue;
    }

    auto bond = *mol.atomBonds(atom).begin();
    std::string endPoints = "(" + std::to_string(attachmentIds.size());
    bool missingAttachment = false;
    for (auto attachmentId : attachmentIds) {
      auto mappedIdx = atomIdToIdx.find(attachmentId);
      if (mappedIdx == atomIdToIdx.end()) {
        BOOST_LOG(rdWarningLog) << "Attachment endpoint " << attachmentId
                                << " not found in molecule" << std::endl;
        missingAttachment = true;
        break;
      }
      endPoints += " " + std::to_string(mappedIdx->second + 1);
    }
    if (missingAttachment) {
      continue;
    }
    endPoints += ")";
    bond->setProp(common_properties::_MolFileBondEndPts, endPoints);
    bond->setProp(common_properties::_MolFileBondAttach, "ANY");
  }
}

struct FragmentReplacement {
  int label = -1;
  Atom *replacement_atom = nullptr;
  std::vector<Atom *> fragment_atoms;

  bool replace(RWMol &mol) {
    if (!replacement_atom) {
      return true;
    }

    auto bond_ordering =
        replacement_atom->getProp<std::vector<int>>(CDX_BOND_ORDERING);
    std::vector<Bond *> replacement_bonds(
        mol.atomBonds(replacement_atom).begin(),
        mol.atomBonds(replacement_atom).end());

    std::vector<Bond *> xbonds;
    for (auto bond : replacement_bonds) {
      unsigned bond_id = 0;
      if (!bond->getPropIfPresent<unsigned>(CDX_BOND_ID, bond_id)) {
        BOOST_LOG(rdWarningLog)
            << "bond missing internal CDX BOND id, can't attach fragment at "
               "bond"
            << std::endl;
        return false;
      }
      auto it = std::find(bond_ordering.begin(), bond_ordering.end(), bond_id);
      if (it == bond_ordering.end()) {
        return false;
      }

      auto pos = std::distance(bond_ordering.begin(), it);
      if (pos < 0 || static_cast<size_t>(pos) >= fragment_atoms.size()) {
        BOOST_LOG(rdWarningLog)
            << "bond ordering and number of atoms in "
               "fragment mismatch, can't attach fragment at "
               "bond:"
            << bond_id << std::endl;
        return false;
      }

      auto &xatom = fragment_atoms[pos];
      xbonds.assign(mol.atomBonds(xatom).begin(), mol.atomBonds(xatom).end());
      for (auto xbond : xbonds) {
        if (bond->getBeginAtom() == replacement_atom) {
          mol.addBond(xbond->getOtherAtom(xatom), bond->getEndAtom(),
                      bond->getBondType());
        } else {
          mol.addBond(bond->getBeginAtom(), xbond->getOtherAtom(xatom),
                      bond->getBondType());
        }
      }
    }

    mol.removeAtom(replacement_atom);
    for (auto atom : fragment_atoms) {
      mol.removeAtom(atom);
    }
    return true;
  }
};

bool replaceFragments(RWMol &mol) {
  std::map<int, FragmentReplacement> replacements;

  for (auto atom : mol.atoms()) {
    auto label = static_cast<int>(get_fuse_label(atom));
    if (!label) {
      continue;
    }
    if (atom->hasProp(CDX_BOND_ORDERING)) {
      auto &frag = replacements[label];
      frag.label = label;
      frag.replacement_atom = atom;
    } else {
      auto &frag = replacements[label];
      frag.fragment_atoms.push_back(atom);
    }
  }

  bool success = true;
  mol.beginBatchEdit();
  for (auto &replacement : replacements) {
    if (!replacement.second.replace(mol)) {
      success = false;
      break;
    }
  }
  mol.commitBatchEdit();
  return success;
}

void clearInternalCDXProps(std::vector<std::unique_ptr<RWMol>> &mols) {
  for (auto &mol : mols) {
    for (auto atom : mol->atoms()) {
      atom->clearProp(CDX_ATOM_ID);
      atom->clearProp(CDX_BOND_ORDERING);
    }
    for (auto bond : mol->bonds()) {
      bond->clearProp(CDX_BOND_ID);
    }
  }
}

template <class T>
std::vector<T> to_vec(const std::string &s) {
  std::vector<T> n;
  std::stringstream ss(s);
  std::copy(std::istream_iterator<T>(ss), std::istream_iterator<T>(),
            std::back_inserter(n));
  return n;
}

void scaleBonds(const ROMol &mol, Conformer &conf, double targetBondLength,
                double bondLength) {
  double avg_bond_length = 0.0;
  if (bondLength < 0) {
    // If we don't have a bond length for any reason, just scale the avgerage
    // bond length
    for (auto &bond : mol.bonds()) {
      avg_bond_length += (conf.getAtomPos(bond->getBeginAtomIdx()) -
                          conf.getAtomPos(bond->getEndAtomIdx()))
                             .length();
    }
    avg_bond_length /= mol.getNumBonds();
  } else {
    avg_bond_length = bondLength;
  }

  if (avg_bond_length > 0) {
    double scale = targetBondLength / avg_bond_length;
    for (auto &pos : conf.getPositions()) {
      pos *= scale;
    }
  }
}

//! Returns the factor converting ChemDraw 3D drawing coordinates in conf to
//! Angstroms:
//!  Returns 0.0 if no bond can be used.

double getChemDraw3DAngstromsPerPoint(const ROMol &mol, const Conformer &conf) {
  const auto *table = PeriodicTable::getTable();
  double num = 0.0;
  double den = 0.0;
  for (const auto bond : mol.bonds()) {
    const auto anum1 = bond->getBeginAtom()->getAtomicNum();
    const auto anum2 = bond->getEndAtom()->getAtomicNum();
    if (!anum1 || !anum2) {
      continue;
    }
    const double expected =
        table->getRcovalent(anum1) + table->getRcovalent(anum2);
    const double actual = (conf.getAtomPos(bond->getBeginAtomIdx()) -
                           conf.getAtomPos(bond->getEndAtomIdx()))
                              .length();
    if (expected <= 0.0 || actual <= 0.0) {
      continue;
    }
    num += actual * expected;
    den += actual * actual;
  }
  return den > 0.0 ? num / den : 0.0;
}
bool parse_fragment(RWMol &mol, ptree &frag,
                    std::map<unsigned int, Atom *> &ids, int &missing_frag_id,
                    const v2::CDXMLParser::CDXMLParserParams &params,
                    int external_attachment = -1) {
  // XXX Need to put the fragid on the molecule so we can properly make
  // reactions

  int frag_id = frag.get<int>("<xmlattr>.id", -1);
  if (frag_id == -1) {
    // ChemDraw simply assigns a new one
    BOOST_LOG(rdWarningLog)
        << "Invalid or missing fragment id from CDXML fragment, assigning new one..."
        << std::endl;
    frag_id = missing_frag_id;
    missing_frag_id--;
  }
  mol.setProp(CDXML_FRAG_ID, frag_id);
  // for atom in frag
  int atom_id = -1;
  std::vector<BondInfo> bonds;
  std::map<std::pair<int, StereoGroupType>, StereoGroupInfo> sgroups;

  // nodetypes =
  // https://www.cambridgesoft.com/services/documentation/sdk/chemdraw/cdx/properties/Node_Type.htm
  bool skip_fragment =
      false;  // is there an irrecoverable error for this fragment
  for (auto &node : frag) {
    if (node.first == "n") {  // atom node
      int elemno = 6;         // default to carbon
      int num_hydrogens = 0;
      int charge = 0;
      int atommap = 0;
      int mergeparent = -1;
      int rgroup_num = -1;
      int isotope = 0;
      int sgroup = -1;
      bool explicitHs = false;
      StereoGroupType grouptype = StereoGroupType::STEREO_ABSOLUTE;
      std::string query_label;
      std::vector<int> bond_ordering;
      std::vector<int> elementlist;
      std::vector<double> atom_coords;
      std::vector<double> atom_coords_3d;
      std::string nodetype = "";
      std::string generic_nickname;
      bool negative_elementlist = false;
      bool restrict_implicit_hydrogens = false;
      int ring_bond_count = -1;
      bool ring_bond_count_at_least = false;
      bool ring_bond_count_as_drawn = false;
      int substituent_count = -1;
      int max_substituent_count = -1;
      int free_sites = -1;
      int link_count_low = -1;
      int link_count_high = -1;
      std::vector<unsigned int> variable_attachment_ids;
      bool restrict_rxn_change = false;
      int rxn_stereo = 0;
      AtomUnsaturationConstraint unsaturation =
          AtomUnsaturationConstraint::None;
      for (auto &attr : node.second.get_child("<xmlattr>")) {
        try {
          if (attr.first == "id") {
            atom_id = stoi(attr.second.data());
            if (ids.find(atom_id) != ids.end()) {
              BOOST_LOG(rdErrorLog) << "Warning, duplicated atom id " << atom_id
                                    << " skipping fragment" << std::endl;
              skip_fragment = true;
              break;
            }
          } else if (attr.first == "Element") {
            elemno = stoi(attr.second.data());
          } else if (attr.first == "NumHydrogens") {
            num_hydrogens = stoi(attr.second.data());
            explicitHs = true;
          } else if (attr.first == "Charge") {
            charge = stoi(attr.second.data());
          } else if (attr.first == "Isotope") {
            isotope = stoi(attr.second.data());
          } else if (attr.first == "NodeType") {
            nodetype = attr.second.data();
            if (nodetype == "Nickname" || nodetype == "Fragment") {
              elemno = 0;
              atommap = atom_id;
            } else if (nodetype == "ExternalConnectionPoint") {
              if (external_attachment <= 0) {
                BOOST_LOG(rdErrorLog)
                    << "External Connection Point is not set skipping fragment";
                skip_fragment = true;
                break;
              }
              elemno = 0;
              atommap = external_attachment;
              mergeparent = external_attachment;
            } else if (nodetype == "GenericNickname") {
              // RGroups for example?
              for (auto &tnode : node.second) {
                if (tnode.first == "t") {
                  for (auto &snode : tnode.second) {
                    if (snode.first == "s") {
                      auto s = snode.second.data();
                      if (s.size()) {
                        if (isRQueryLabel(s)) {
                          if (s.size() > 1) {
                            rgroup_num = stoi(s.substr(1));
                          }
                          elemno = 0;
                          query_label =
                              generic_nickname.empty() ? "R" : generic_nickname;
                        } else if (isAnyNonHydrogenQueryLabel(s)) {
                          query_label = s;
                          elemno = 0;
                        } else if (s == "Q") {
                          query_label = s;
                          elemno = 0;
                        } else if (s == "X") {
                          query_label = s;
                          elemno = 0;
                        } else if (s == "M") {
                          query_label = s;
                          elemno = 0;
                        } else if (s == "MH") {
                          query_label = s;
                          elemno = 0;
                        } else if (s == "*") {
                          query_label = s;
                          elemno = 0;
                        }
                      }
                      break;
                    }
                  }
                  break;
                }
              }
            } else if (nodetype == "ElementList") {
              query_label = "ElementList";
            } else if (nodetype == "LinkNode") {
              link_count_low = 1;
              link_count_high = 1;
            } else if ((nodetype == "VariableAttachment" ||
                        nodetype == "MultiAttachment") &&
                       params.parseQueries) {
              elemno = 0;
            }
          } else if (attr.first == "GenericNickname") {
            generic_nickname = attr.second.data();
          } else if (attr.first == "LinkCountLow") {
            link_count_low = stoi(attr.second.data());
          } else if (attr.first == "LinkCountHigh") {
            link_count_high = stoi(attr.second.data());
          } else if (attr.first == "Attachments" &&
                     (nodetype == "VariableAttachment" ||
                      nodetype == "MultiAttachment") &&
                     params.parseQueries) {
            variable_attachment_ids = to_vec<unsigned int>(attr.second.data());
          } else if (attr.first == "BondOrdering") {
            bond_ordering = to_vec<int>(attr.second.data());
          } else if (attr.first == "ElementList") {
            auto elementListText = attr.second.data();
            if (elementListText.rfind("NOT ", 0) == 0) {
              negative_elementlist = true;
              elementListText = elementListText.substr(4);
            }
            elementlist = to_vec<int>(elementListText);

          } else if (attr.first == "ImplicitHydrogens") {
            auto value = attr.second.data();
            restrict_implicit_hydrogens = value == "yes" || value == "true";

          } else if (attr.first == "RingBondCount") {
            auto value = attr.second.data();
            if (value == "NoRingBonds") {
              ring_bond_count = 0;
            } else if (value == "SimpleRing") {
              ring_bond_count = 2;
            } else if (value == "Fusion") {
              ring_bond_count = 3;
            } else if (value == "SpiroOrHigher") {
              ring_bond_count_at_least = true;
            } else if (value == "AsDrawn") {
              ring_bond_count_as_drawn = true;
            } else if (value != "Unspecified") {
              BOOST_LOG(rdWarningLog) << "Unhandled RingBondCount query value "
                                      << value << " ignoring" << std::endl;
            }

          } else if (attr.first == "UnsaturatedBonds") {
            auto value = attr.second.data();
            if (value == "MustBePresent") {
              unsaturation = AtomUnsaturationConstraint::MustBePresent;
            } else if (value == "MustBeAbsent") {
              unsaturation = AtomUnsaturationConstraint::MustBeAbsent;
            } else if (value != "Unspecified") {
              BOOST_LOG(rdWarningLog)
                  << "Unhandled UnsaturatedBonds query value " << value
                  << " ignoring" << std::endl;
            }

          } else if (attr.first == "SubstituentsExactly") {
            substituent_count = stoi(attr.second.data());

          } else if (attr.first == "SubstituentsUpTo") {
            max_substituent_count = stoi(attr.second.data());

          } else if (attr.first == "FreeSites") {
            free_sites = stoi(attr.second.data());

          } else if (attr.first == "RxnChange") {
            auto value = attr.second.data();
            restrict_rxn_change =
                value == "yes" || value == "true" || value == "1";

          } else if (attr.first == "RxnStereo") {
            auto value = attr.second.data();
            if (value == "Inversion") {
              rxn_stereo = 1;
            } else if (value == "Retention") {
              rxn_stereo = 2;
            } else if (value != "Unspecified") {
              BOOST_LOG(rdWarningLog) << "Unhandled RxnStereo query value "
                                      << value << " ignoring" << std::endl;
            }

          } else if (attr.first == "p") {
            atom_coords = to_vec<double>(attr.second.data());
          } else if (attr.first == "xyz") {
            atom_coords_3d = to_vec<double>(attr.second.data());
          } else if (attr.first == "EnhancedStereoGroupNum") {
            sgroup = stoi(attr.second.data());
          } else if (attr.first == "EnhancedStereoType") {
            auto stereo_type = attr.second.data();
            if (stereo_type == "And") {
              grouptype = StereoGroupType::STEREO_AND;
            } else if (stereo_type == "Or") {
              grouptype = StereoGroupType::STEREO_OR;
            } else if (stereo_type == "Absolute") {
              grouptype = StereoGroupType::STEREO_ABSOLUTE;
            } else {
              BOOST_LOG(rdWarningLog)
                  << "Unhandled enhanced stereo type " << stereo_type
                  << " ignoring" << std::endl;
            }
          }
        } catch (...) {
          BOOST_LOG(rdErrorLog)
              << "Failed to parse XML fragment " << frag_id
              << " node: " << node.first << " attribute: " << attr.first << ": "
              << attr.second.data() << std::endl;
          return false;
        }
      }
      if (nodetype == "GenericNickname" && query_label.empty() &&
          generic_nickname.size()) {
        if (isRQueryLabel(generic_nickname)) {
          if (generic_nickname.size() > 1) {
            rgroup_num = stoi(generic_nickname.substr(1));
          }
          query_label = generic_nickname;
          elemno = 0;
        } else if (isAnyNonHydrogenQueryLabel(generic_nickname) ||
                   generic_nickname == "Q" || generic_nickname == "X" ||
                   generic_nickname == "M" || generic_nickname == "MH" ||
                   generic_nickname == "*") {
          query_label = generic_nickname;
          elemno = 0;
        }
      }
      // add the atom
      CHECK_INVARIANT(atom_id != -1, "Uninitialized atom id in cdxml.");
      Atom *rd_atom = new Atom(elemno);
      rd_atom->setFormalCharge(charge);
      rd_atom->setNumExplicitHs(num_hydrogens);
      rd_atom->setNoImplicit(explicitHs);

      rd_atom->setIsotope(isotope);
      if (rgroup_num >= 0) {
        rd_atom->setAtomMapNum(rgroup_num);
      }
      set_fuse_label(rd_atom, atommap);
      if (!bond_ordering.empty()) {
        // This node may be completely replaced by the fragment
        // i.e. [*:1]C[*:1].C[*:1]C => CCC
        rd_atom->setProp<std::vector<int>>(CDX_BOND_ORDERING, bond_ordering);
      }
      if (mergeparent > 0) {
        rd_atom->setProp<int>("MergeParent", mergeparent);
      }

      rd_atom->setProp<std::vector<double>>(
          CDX_ATOM_POS,
          atom_coords_3d.size() == 3 ? atom_coords_3d : atom_coords);
      rd_atom->setProp<unsigned int>(CDX_ATOM_ID, atom_id);

      const bool updateLabels = true;
      const bool takeOwnership = true;
      auto idx = mol.addAtom(rd_atom, updateLabels, takeOwnership);
      if (query_label.size()) {
        if (isWildcardQueryLabel(query_label)) {
          rd_atom = addquery(makeAtomNullQuery(), query_label, mol, idx);
        } else if (isAnyNonHydrogenQueryLabel(query_label)) {
          rd_atom = addquery(makeAAtomQuery(), query_label, mol, idx);
        } else if (query_label == "Q") {
          rd_atom = addquery(makeQAtomQuery(), query_label, mol, idx);
        } else if (query_label == "X") {
          rd_atom = addquery(makeXAtomQuery(), query_label, mol, idx);
        } else if (query_label == "M") {
          rd_atom = addquery(makeMAtomQuery(), query_label, mol, idx);
        } else if (query_label == "MH") {
          rd_atom = addquery(makeMHAtomQuery(), query_label, mol, idx);
        } else if (query_label == "ElementList") {
          if (!elementlist.size()) {
            BOOST_LOG(rdWarningLog)
                << "ElementList is empty, ignoring..." << std::endl;
          } else {
            auto *q = new ATOM_OR_QUERY;
            q->setDescription("AtomOr");
            for (auto atNum : elementlist) {
              q->addChild(QueryAtom::QUERYATOM_QUERY::CHILD_TYPE(
                  makeAtomNumQuery(atNum)));
            }
            q->setNegation(negative_elementlist);
            rd_atom = addquery(q, query_label, mol, idx);
            rd_atom->setAtomicNum(elementlist.front());
          }
        } else {
          rd_atom->setProp(common_properties::atomLabel, query_label);
        }
      }
      applyAtomQueryRestrictions(mol, rd_atom, params,
                                 restrict_implicit_hydrogens, ring_bond_count,
                                 ring_bond_count_at_least, substituent_count,
                                 max_substituent_count, unsaturation);
      if (ring_bond_count_as_drawn) {
        rd_atom->setProp(CDXML_RING_BOND_COUNT_AS_DRAWN_PROP, 1);
      }
      if (free_sites >= 0) {
        rd_atom->setProp(CDXML_FREE_SITES_PROP, free_sites);
      }
      if (link_count_low > 0 && link_count_high >= link_count_low) {
        rd_atom->setProp(CDXML_LINK_NODE_MIN_REP_PROP, link_count_low);
        rd_atom->setProp(CDXML_LINK_NODE_MAX_REP_PROP, link_count_high);
      }
      if (!variable_attachment_ids.empty()) {
        rd_atom->setProp(CDXML_VARIABLE_ATTACHMENT_ENDPOINTS_PROP,
                         variable_attachment_ids);
      }
      if (params.parseQueries && restrict_rxn_change) {
        rd_atom->setProp(common_properties::molRxnExactChange, 1);
      }
      if (params.parseQueries && rxn_stereo) {
        rd_atom->setProp(common_properties::molInversionFlag, rxn_stereo);
      }
      if (sgroup != -1) {
        auto key = std::make_pair(sgroup, grouptype);
        auto &stereo = sgroups[key];
        stereo.sgroup = sgroup;
        stereo.grouptype = grouptype;
        stereo.atoms.push_back(rd_atom);
      }
      ids[atom_id] = rd_atom;  // The mol has ownership so this can't leak
      if (nodetype == "Nickname" || nodetype == "Fragment") {
        for (auto &fragment : node.second) {
          if (fragment.first == "fragment") {
            if (!parse_fragment(mol, fragment.second, ids, missing_frag_id,
                                params, atom_id)) {
              skip_fragment = true;
              break;
            }
            mol.setProp<bool>(NEEDS_FUSE, true);
            // might need to reset to OUR frag_id since parse_fragment will set
            //  it to the fragments
            mol.setProp(CDXML_FRAG_ID, frag_id);
          }
        }
      }
    } else if (node.first == "b") {  // bond
      int bond_id = -1;
      int start_atom = -1;
      int end_atom = -1;
      Bond::BondType order = Bond::SINGLE;
      std::string display;
      BondInfo::QueryType queryType = BondInfo::QueryType::None;
      BondInfo::TopologyType topology = BondInfo::TopologyType::None;
      for (auto &attr : node.second.get_child("<xmlattr>")) {
        try {
          if (attr.first == "id") {
            bond_id = stoi(attr.second.data());
          } else if (attr.first == "B") {
            start_atom = stoi(attr.second.data());
          } else if (attr.first == "E") {
            end_atom = stoi(attr.second.data());
          } else if (attr.first == "Order") {
            const auto orderText = attr.second.data();
            const auto orderTokens = to_vec<std::string>(orderText);
            if (orderTokens.size() == 1 && orderText == "1.5") {
              order = Bond::BondType::AROMATIC;
            } else if (orderTokens.size() == 1 && orderText == "any") {
              order = Bond::BondType::UNSPECIFIED;
              queryType = BondInfo::QueryType::Any;
            } else if (orderTokens.size() == 1 && orderText == "dative") {
              order = Bond::BondType::DATIVE;
            } else if (orderTokens.size() == 1 &&
                       (orderText == "hydrogen" || orderText == "Hydrogen")) {
              order = Bond::BondType::HYDROGEN;
            } else if (orderTokens.size() == 2 &&
                       ((orderTokens[0] == "1" && orderTokens[1] == "2") ||
                        (orderTokens[0] == "2" && orderTokens[1] == "1"))) {
              order = Bond::BondType::SINGLE;
              queryType = BondInfo::QueryType::SingleOrDouble;
            } else if (orderTokens.size() == 2 &&
                       ((orderTokens[0] == "1" &&
                         (orderTokens[1] == "1.5" || orderTokens[1] == "4")) ||
                        (orderTokens[1] == "1" &&
                         (orderTokens[0] == "1.5" || orderTokens[0] == "4")))) {
              order = Bond::BondType::SINGLE;
              queryType = BondInfo::QueryType::SingleOrAromatic;
            } else if (orderTokens.size() == 2 &&
                       ((orderTokens[0] == "2" &&
                         (orderTokens[1] == "1.5" || orderTokens[1] == "4")) ||
                        (orderTokens[1] == "2" &&
                         (orderTokens[0] == "1.5" || orderTokens[0] == "4")))) {
              order = Bond::BondType::DOUBLE;
              queryType = BondInfo::QueryType::DoubleOrAromatic;
            } else {
              int bond_order = stoi(orderText);

              switch (bond_order) {
                case 1:
                  order = Bond::BondType::SINGLE;
                  break;
                case 2:
                  order = Bond::BondType::DOUBLE;
                  break;
                case 3:
                  order = Bond::BondType::TRIPLE;
                  break;
                case 4:
                  order = Bond::BondType::QUADRUPLE;
                  break;
                default:
                  throw std::invalid_argument("Unhandled bond order");
              }
            }
          } else if (attr.first == "Topology") {
            if (attr.second.data() == "Ring") {
              topology = BondInfo::TopologyType::Ring;
            } else if (attr.second.data() == "Chain") {
              topology = BondInfo::TopologyType::Chain;
            } else if (attr.second.data() != "RingOrChain" &&
                       attr.second.data() != "Unspecified") {
              throw std::invalid_argument("Unhandled bond topology");
            }
          } else if (attr.first ==
                     "Display") {  // gets wedge/hash stuff and probably more
            display = attr.second.data();
          }
        } catch (...) {
          BOOST_LOG(rdErrorLog)
              << "Failed to parse XML fragment " << frag_id
              << " node: " << node.first << " attribute: " << attr.first << ": "
              << attr.second.data() << std::endl;
          return false;
        }
      }
      // CHECK_INVARIANT(start_atom>=0 && end_atom>=0 && start_atom != end_atom,
      // "Bad bond in CDXML");
      BondInfo bond{bond_id, start_atom, end_atom, order,
                    display, queryType,  topology};
      if (!bond.validate(ids, mol.getNumAtoms())) {
        BOOST_LOG(rdErrorLog) << "Bad bond in CDXML skipping fragment "
                              << frag_id << "..." << std::endl;
        ;
        skip_fragment =
            true;  // ChemDraw doesn't skip, it just ignores bad bonds...
        break;
      } else {
        bonds.push_back(bond);
      }
      // end if atom or bond
    }
  }  // for node

  // add bonds
  if (!skip_fragment) {
    for (auto &bond : bonds) {
      bool swap = false;
      if (bond.display == "WedgeEnd") {
        swap = true;
        bond.display = "WedgeBegin";
      }
      if (bond.display == "WedgedHashEnd") {
        swap = true;
        bond.display = "WedgedHashBegin";
      }

      auto startIdx = ids[bond.start]->getIdx();
      auto endIdx = ids[bond.end]->getIdx();
      if (swap) {
        std::swap(startIdx, endIdx);
      }
      unsigned bondIdx = 0;
      std::unique_ptr<QueryBond> qb;
      switch (bond.queryType) {
        case BondInfo::QueryType::Any:
          qb = std::make_unique<QueryBond>(bond.getBondType());
          qb->setQuery(makeBondNullQuery());
          break;
        case BondInfo::QueryType::SingleOrDouble:
          qb = std::make_unique<QueryBond>(bond.getBondType());
          qb->setQuery(makeSingleOrDoubleBondQuery());
          break;
        case BondInfo::QueryType::SingleOrAromatic:
          qb = std::make_unique<QueryBond>(bond.getBondType());
          qb->setQuery(makeSingleOrAromaticBondQuery());
          break;
        case BondInfo::QueryType::DoubleOrAromatic:
          qb = std::make_unique<QueryBond>(bond.getBondType());
          qb->setQuery(makeDoubleOrAromaticBondQuery());
          break;
        case BondInfo::QueryType::None:
          break;
      }
      if (bond.topology != BondInfo::TopologyType::None) {
        if (!qb) {
          qb = std::make_unique<QueryBond>(bond.getBondType());
        }
        auto *topologyQuery = makeBondIsInRingQuery();
        if (bond.topology == BondInfo::TopologyType::Chain) {
          topologyQuery->setNegation(true);
        }
        qb->expandQuery(topologyQuery);
      }

      if (qb) {
        qb->setBeginAtomIdx(startIdx);
        qb->setEndAtomIdx(endIdx);
        bondIdx = mol.addBond(qb.release(), true) - 1;
      } else {
        bondIdx = mol.addBond(startIdx, endIdx, bond.getBondType()) - 1;
      }
      Bond *bnd = mol.getBondWithIdx(bondIdx);
      if (bond.order == Bond::BondType::AROMATIC) {
        bnd->setIsAromatic(true);
        ids[bond.end]->setIsAromatic(true);
        ids[bond.start]->setIsAromatic(true);
      }
      bnd->setProp(CDX_BOND_ID, bond.bond_id);
      if (bond.display == "WedgeBegin") {
        bnd->setBondDir(Bond::BondDir::BEGINWEDGE);
        bnd->setProp(common_properties::_MolFileBondCfg, 1);
      } else if (bond.display == "WedgedHashBegin") {
        bnd->setBondDir(Bond::BondDir::BEGINDASH);
        bnd->setProp(common_properties::_MolFileBondCfg, 3);
      } else if (bond.display == "Wavy") {
        switch (bond.getBondType()) {
          case Bond::BondType::SINGLE:
            bnd->setBondDir(Bond::BondDir::UNKNOWN);
            bnd->setProp(common_properties::_MolFileBondCfg, 2);
            break;
          case Bond::BondType::DOUBLE:
            bnd->setBondDir(Bond::BondDir::EITHERDOUBLE);
            bnd->setStereo(Bond::STEREOANY);
            break;
          default:
            BOOST_LOG(rdWarningLog)
                << "ignoring Wavy bond set on a non double bond id: "
                << bond.bond_id << std::endl;
        }
      }
    }

    applyDeferredRingBondCountAsDrawnQueryRestrictions(mol, params);
    applyDeferredFreeSitesQueryRestrictions(mol, params);
    applyDeferredLinkNodeProperties(mol);
    applyDeferredVariableAttachmentProperties(mol);
  }

  // Add the stereo groups
  if (!sgroups.empty()) {
    std::vector<StereoGroup> stereo_groups;
    for (auto &sgroup : sgroups) {
      unsigned gId = 0;
      if (sgroup.second.grouptype != StereoGroupType::STEREO_ABSOLUTE &&
          sgroup.second.sgroup > 0) {
        gId = sgroup.second.sgroup;
      }
      std::vector<Bond *> newBonds;
      stereo_groups.emplace_back(sgroup.second.grouptype, sgroup.second.atoms,
                                 newBonds, gId);
    }
    mol.setStereoGroups(std::move(stereo_groups));
  }
  return !skip_fragment;
}

void set_reaction_data(
    std::string type, std::string prop, SchemeInfo &scheme,
    const std::vector<unsigned int> &frag_ids,
    const std::map<unsigned int, size_t> &fragments,
    std::map<unsigned int, std::vector<int>> &grouped_fragments,
    const std::vector<std::unique_ptr<RWMol>> &mols) {
  unsigned int reagent_idx = 0;
  for (auto idx : frag_ids) {
    auto iter = grouped_fragments.find(idx);
    if (iter == grouped_fragments.end()) {
      BOOST_LOG(rdWarningLog)
          << "CDXMLParser: Schema " << scheme.scheme_id << " step "
          << scheme.step_id << " " << type << " reaction fragment " << idx
          << " not found in document." << std::endl;
      continue;
    }
    for (auto reaction_fragment_id : iter->second) {
      auto fragment = fragments.find(reaction_fragment_id);
      if (fragment == fragments.end()) {
        BOOST_LOG(rdWarningLog)
            << "CDXMLParser: Schema " << scheme.scheme_id << " step "
            << scheme.step_id << " " << type << " fragment " << idx
            << " not found in document." << std::endl;
        continue;
      }
      auto &mol = mols[fragment->second];
      mol->setProp(CDX_SCHEME_ID, scheme.scheme_id);
      mol->setProp(CDX_STEP_ID, scheme.step_id);
      mol->setProp(prop, reagent_idx);
    }
    reagent_idx += 1;
  }
}

// The parsing of fragments needed to be moved to a recursive function since
// they may be
//  embedded further in the documentation, i.e. a group may hold multiple
//  fragments
//
// Additionally, a grouped_fragments map is included to group fragments together
// for the purposes of reactions.
//
// Ungrouped fragments will end up as vectors of size 1 in the grouped_fragement
// list. The reaction schemes in the CDXML docs appear to use the fragment id
// for ungrouped fragments and the grouped id for grouped fragments, so the
// grouped_fragments holds both for ease of bookkeeping.
template <class T>
void visit_children(
    T &node, std::map<unsigned int, Atom *> &ids,
    std::vector<std::unique_ptr<RWMol>>
        &mols,  // All molecules found in the doc
    std::map<unsigned int, size_t>
        &fragment_lookup,  // fragment.id->molecule index
    std::map<unsigned int, std::vector<int>>
        &grouped_fragments,            // grouped.id -> [fragment.id]
    std::vector<SchemeInfo> &schemes,  // reaction schemes found
    int &missing_frag_id,  // if we don't have a fragment id, start at -1 and
                           // decrement
    double bondLength,  // bond length of the document for assigning coordinates
    const v2::CDXMLParser::CDXMLParserParams &params,  // parser parameters
    int group_id = -1) {  // current group id for this set of subnodes
  MolzipParams molzip_params;
  molzip_params.label = MolzipLabel::AtomProperty;
  molzip_params.atomProperty = FUSE_LABEL;
  molzip_params.enforceValenceRules = false;
  for (auto &frag : node.second) {
    if (frag.first == "fragment") {  // chemical matter
      std::unique_ptr<RWMol> mol = std::make_unique<RWMol>();
      if (!parse_fragment(*mol, frag.second, ids, missing_frag_id, params)) {
        continue;
      }
      unsigned int frag_id = mol->getProp<int>(CDXML_FRAG_ID);
      fragment_lookup[frag_id] = mols.size();
      if (group_id != -1) {
        grouped_fragments[group_id].push_back(frag_id);
      } else {
        grouped_fragments[frag_id].push_back(frag_id);
      }
      if (mol->hasProp(NEEDS_FUSE)) {
        mol->clearProp(NEEDS_FUSE);
        std::unique_ptr<ROMol> fused;
        try {
          if (replaceFragments(*mol)) {
            fused = molzip(*mol, molzip_params);
          } else {
            BOOST_LOG(rdWarningLog)
                << "Failed replacement of fragment skipping... " << frag_id
                << std::endl;
            continue;
          }
        } catch (Invar::Invariant &) {
          BOOST_LOG(rdWarningLog) << "Failed fusion of fragment skipping... "
                                  << frag_id << std::endl;
          // perhaps have an option to extract all fragments?
          // mols.push_back(std::move(mol));
          continue;
        }
        fused->setProp<int>(CDXML_FRAG_ID, static_cast<int>(frag_id));
        mols.emplace_back(static_cast<RWMol *>(fused.release()));
      } else {
        mols.push_back(std::move(mol));
      }
      RWMol *res = mols.back().get();
      auto conf = std::make_unique<Conformer>(res->getNumAtoms());
      conf->set3D(false);

      bool hasConf = false;
      bool is3D = false;
      for (const auto atm : res->atoms()) {
        std::vector<double> coord;
        if (atm->getPropIfPresent(CDX_ATOM_POS, coord) && coord.size() == 3) {
          is3D = true;
          break;
        }
      }
      for (auto &atm : res->atoms()) {
        RDGeom::Point3D p{0.0, 0.0, 0.0};

        if (atm->hasProp(CDX_ATOM_POS)) {
          hasConf = true;
          const std::vector<double> coord =
              atm->getProp<std::vector<double>>(CDX_ATOM_POS);

          if (is3D && coord.size() >= 2) {
            // need to flip y and z for the chemdraw drawing space.
            // ChemDraw omits xyz for atoms with z == 0. Points here, scaled
            // to Angstroms below.
            p.x = coord[0];
            p.y = -coord[1];
            p.z = coord.size() == 3 ? -coord[2] : 0.0;
          } else if (coord.size() == 2) {
            p.x = coord[0];
            p.y = -1 * coord[1];  // CDXML uses an inverted coordinate
            // system, so we need to reverse that
            p.z = 0.0;
          }
        }
        conf->setAtomPos(atm->getIdx(), p);
        atm->clearProp(CDX_ATOM_POS);
      }

      if (hasConf) {
        if (is3D) {
          double scale = getChemDraw3DAngstromsPerPoint(*res, *conf);
          if (scale <= 0.0) {
            scale = 1.0 / CHEMDRAW_3D_POINTS_PER_ANGSTROM;
          }
          for (auto &pos : conf->getPositions()) {
            pos *= scale;
          }
          conf->set3D(true);
          auto confidx = res->addConformer(conf.release());
          res->updatePropertyCache(false);
          MolOps::assignChiralTypesFrom3D(*res, confidx, true);
        } else {
          scaleBonds(*res, *conf, RDKIT_DEPICT_BONDLENGTH, bondLength);
          auto confidx = res->addConformer(conf.release());
          DetectAtomStereoChemistry(*res, &res->getConformer(confidx));
        }
      }

      // now that atom stereochem has been perceived, the wedging
      // information is no longer needed, so we clear
      // single bond dir flags:
      MolOps::clearSingleBondDirFlags(*res);

      if (params.sanitize) {
        try {
          if (params.removeHs) {
            // Bond stereo detection must happen before H removal, or
            // else we might be removing stereogenic H atoms in double
            // bonds (e.g. imines). But before we run stereo detection,
            // we need to run mol cleanup so don't have trouble with
            // e.g. nitro groups. Sadly, this a;; means we will find
            // run both cleanup and ring finding twice (a fast find
            // rings in bond stereo detection, and another in
            // sanitization's SSSR symmetrization).
            unsigned int failedOp = 0;
            MolOps::sanitizeMol(*res, failedOp, MolOps::SANITIZE_CLEANUP);
            MolOps::detectBondStereochemistry(*res);
            if (params.parseQueries && MolOps::hasQueryHs(*res).first) {
              MolOps::mergeQueryHs(*res);
            }
            MolOps::removeHs(*res);
          } else {
            MolOps::sanitizeMol(*res);
            MolOps::detectBondStereochemistry(*res);
          }
        } catch (...) {
          BOOST_LOG(rdWarningLog)
              << "CDXMLParser: failed sanitizing skipping fragment " << frag_id
              << std::endl;
          mols.pop_back();
          continue;
        }
        MolOps::assignStereochemistry(*res, true, true, true);
      } else {
        MolOps::detectBondStereochemistry(*res);
      }
    } else if (frag.first == "scheme") {  // get the reaction info
      int scheme_id = frag.second.template get<int>("<xmlattr>.id", -1);
      for (auto &node : frag.second) {
        if (node.first == "step") {
          auto step_id = node.second.template get<int>("<xmlattr>.id", -1);
          SchemeInfo scheme;
          scheme.scheme_id = scheme_id;
          scheme.step_id = step_id;
          for (auto &attrib : node.second.get_child("<xmlattr>")) {
            if (attrib.first == "ReactionStepProducts") {
              scheme.ReactionStepProducts =
                  to_vec<unsigned int>(attrib.second.data());
            } else if (attrib.first == "ReactionStepReactants") {
              scheme.ReactionStepReactants =
                  to_vec<unsigned int>(attrib.second.data());
            } else if (attrib.first == "ReactionStepObjectsAboveArrow") {
              scheme.ReactionStepObjectsAboveArrow =
                  to_vec<unsigned int>(attrib.second.data());
            } else if (attrib.first == "ReactionStepObjectsBelowArrow") {
              scheme.ReactionStepObjectsBelowArrow =
                  to_vec<unsigned int>(attrib.second.data());
            } else if (attrib.first == "ReactionStepAtomMap") {
              scheme.ReactionStepAtomMap =
                  to_vec<unsigned int>(attrib.second.data());
            }
          }
          schemes.push_back(std::move(scheme));
        }
      }
    } else {
      if (frag.first == "group") {
        group_id = frag.second.template get<int>("<xmlattr>.id");
      }
      visit_children(frag, ids, mols, fragment_lookup, grouped_fragments,
                     schemes, missing_frag_id, bondLength, params, group_id);
    }
  }
}
}  // namespace

namespace v2 {
namespace CDXMLParser {
bool hasChemDrawCDXSupport() { return false; }

std::vector<std::unique_ptr<RWMol>> MolsFromCDXMLDataStream(
    std::istream &inStream, const CDXMLParserParams &params) {
  // populate tree structure pt
  if (params.format == CDXMLFormat::CDX) {
    throw FileParseException(
        "Full ChemDraw support is not enabled, cannot parse CDX files");
  }

  using boost::property_tree::ptree;
  ptree pt;
  try {
    read_xml(inStream, pt);
  } catch (boost::property_tree::ptree_error &e) {
    auto xml = dynamic_cast<boost::property_tree::file_parser_error *>(&e);
    if (xml != nullptr) {
      auto msg = std::string(xml->message()) +
                 " at line: " + boost::lexical_cast<std::string>(xml->line());
      throw FileParseException(msg);
    }

    throw FileParseException(e.what());
  }
  std::map<unsigned int, Atom *>
      ids;  // atom.id to atom in fragment (used for linkages)
  std::vector<std::unique_ptr<RWMol>> mols;  // All molecules found in the doc
  std::map<unsigned int, size_t>
      fragment_lookup;  // fragment.id->molecule index
  std::map<unsigned int, std::vector<int>>
      grouped_fragments;            // grouped.id -> [fragment.id]
  std::vector<SchemeInfo> schemes;  // reaction schemes found

  int missing_frag_id = -1;
  for (auto &cdxml : pt) {
    if (cdxml.first == "CDXML") {
      double bondLength = cdxml.second.get<double>("<xmlattr>.BondLength");
      for (auto &node : cdxml.second) {
        if (node.first == "page") {
          visit_children(node, ids, mols, fragment_lookup, grouped_fragments,
                         schemes, missing_frag_id, bondLength, params);
        }
      }
    }
    // Apply schemes
    if (schemes.size()) {
      std::map<unsigned int, size_t> fragments;
      std::map<unsigned int, size_t> agents;
      std::map<unsigned int, size_t> products;
      std::map<unsigned int, Atom *> atoms;
      size_t mol_idx = 0;
      for (auto &mol : mols) {
        auto idx = mol->getProp<unsigned int>(CDXML_FRAG_ID);
        fragments[idx] = mol_idx++;
        for (auto &atom : mol->atoms()) {
          unsigned int idx = atom->getProp<unsigned int>(CDX_ATOM_ID);
          atoms[idx] = atom;
        }
      }

      for (auto &scheme : schemes) {
        // Set the molecule properties
        set_reaction_data("ReactionStepReactants", CDX_REAGENT_ID, scheme,
                          scheme.ReactionStepReactants, fragments,
                          grouped_fragments, mols);
        set_reaction_data("ReactionStepProducts", CDX_PRODUCT_ID, scheme,
                          scheme.ReactionStepProducts, fragments,
                          grouped_fragments, mols);
        auto agents = scheme.ReactionStepObjectsAboveArrow;
        agents.insert(agents.end(),
                      scheme.ReactionStepObjectsBelowArrow.begin(),
                      scheme.ReactionStepObjectsBelowArrow.end());
        set_reaction_data("ReactionStepAgents", CDX_AGENT_ID, scheme, agents,
                          fragments, grouped_fragments, mols);
        // Set the Atom Maps
        int sz = scheme.ReactionStepAtomMap.size();
        if (sz % 2) {
          BOOST_LOG(rdWarningLog)
              << "CDXMLParser: Schema " << scheme.scheme_id << " step "
              << scheme.step_id
              << " ReactionStepAtomMap has odd number of entries, skipping schema..."
              << std::endl;
          continue;
        }
        CHECK_INVARIANT(sz % 2 == 0, "bad size");
        for (int i = 0; i < sz / 2; ++i) {
          unsigned int idx1 = scheme.ReactionStepAtomMap[i * 2];
          unsigned int idx2 = scheme.ReactionStepAtomMap[i * 2 + 1];
          if (atoms.find(idx1) != atoms.end()) {
            atoms[idx1]->setAtomMapNum(i + 1);
          } else {
            BOOST_LOG(rdWarningLog)
                << "CDXMLParser: Schema " << scheme.scheme_id << " step "
                << scheme.step_id
                << " ReactionStepAtomMap cannot find atom with node id " << idx1
                << "skipping schema..." << std::endl;
          }
          if (atoms.find(idx2) != atoms.end()) {
            atoms[idx2]->setAtomMapNum(i + 1);
          } else {
            // XXX log error
            BOOST_LOG(rdWarningLog)
                << "CDXMLParser: Schema " << scheme.scheme_id << " step "
                << scheme.step_id
                << " ReactionStepAtomMap cannot find atom with node id " << idx2
                << " skipping schema..." << std::endl;
          }
        }
      }
    }
  }

  // what do we do with the reaction schemes here???
  clearInternalCDXProps(mols);
  return mols;
}

std::vector<std::unique_ptr<RWMol>> MolsFromCDXMLFile(
    const std::string &fileName, const CDXMLParserParams &params) {
  std::ifstream ifs(fileName);
  if (!ifs || ifs.bad()) {
    std::ostringstream errout;
    errout << "Bad input file " << fileName;
    throw BadFileException(errout.str());
  }
  return MolsFromCDXMLDataStream(ifs, params);
}

std::vector<std::unique_ptr<RWMol>> MolsFromCDXML(
    const std::string &cdxml, const CDXMLParserParams &params) {
  std::stringstream iss(cdxml);
  return MolsFromCDXMLDataStream(iss, params);
}

RDKIT_FILEPARSERS_EXPORT std::string MolToCDXMLBlock(const ROMol &,
                                                     CDXMLFormat) {
  std::ostringstream errout;
  errout << "RDKit build withoutChemDraw writing support. ";
  throw FileParseException(errout.str());
  return "";
}

}  // namespace CDXMLParser
}  // namespace v2
}  // namespace RDKit
#else
#include <ChemDraw/chemdraw.h>
#include <RDGeneral/BadFileException.h>
#include <filesystem>  // For std::filesystem::path
#include <algorithm>   // For std::transform
#include <cctype>      // For std::tolower

namespace RDKit {

namespace v2 {
namespace CDXMLParser {
bool hasChemDrawCDXSupport() { return true; }

std::vector<std::unique_ptr<RWMol>> MolsFromCDXMLDataStream(
    std::istream &inStream, const CDXMLParserParams &params) {
  // populate tree structure pt
  ChemDrawParserParams chemdraw_params;
  chemdraw_params.sanitize = params.sanitize;
  chemdraw_params.removeHs = params.removeHs;
  chemdraw_params.parseQueries = params.parseQueries;
  chemdraw_params.strictQueryParsing = params.strictQueryParsing;
  switch (params.format) {
    case CDXMLFormat::CDX: {
      chemdraw_params.format = CDXFormat::CDX;
      break;
    }
    case CDXMLFormat::CDXML: {
      chemdraw_params.format = CDXFormat::CDXML;
      break;
    }
    case CDXMLFormat::Auto: {
      chemdraw_params.format = CDXFormat::AUTO;
      break;
    }
  }

  return MolsFromChemDrawDataStream(inStream, chemdraw_params);
}

std::vector<std::unique_ptr<RWMol>> MolsFromCDXMLFile(
    const std::string &fileName, const CDXMLParserParams &params) {
  std::ifstream ifs(fileName, std::ios::binary);
  if (!ifs || ifs.bad()) {
    std::ostringstream errout;
    errout << "Bad inxput file " << fileName;
    throw BadFileException(errout.str());
  }

  try {
    return MolsFromCDXMLDataStream(ifs, params);
  } catch (const std::exception &ex) {
    std::ostringstream errout;
    errout << "Bad input file " << fileName << " " << ex.what();

    throw FileParseException(errout.str());
  }
}

std::vector<std::unique_ptr<RWMol>> MolsFromCDXML(
    const std::string &cdxml, const CDXMLParserParams &params) {
  std::stringstream iss(cdxml);
  return MolsFromCDXMLDataStream(iss, params);
}

std::string MolToCDXMLBlock(const ROMol &mol, CDXMLFormat format) {
  CDXFormat cdx_format = CDXFormat::CDXML;

  if (format == CDXMLFormat::CDX) {
    cdx_format = CDXFormat::CDX;
  }

  return MolToChemDrawBlock(mol, cdx_format);
}
}  // namespace CDXMLParser
}  // namespace v2
}  // namespace RDKit
#endif
