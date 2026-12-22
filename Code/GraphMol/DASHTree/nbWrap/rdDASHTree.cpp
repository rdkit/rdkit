//
//  Copyright (C) 2026 Marc Lehner and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <RDBoost/Wrap_nb.h>
#include <GraphMol/GraphMol.h>
#include <GraphMol/DASHTree/DASHTree.h>

#include <string>
#include <vector>

using namespace RDKit;
using namespace nb::literals;

namespace {

nb::tuple featureToPython(const DASH::AtomFeature &feature) {
  return nb::make_tuple(feature.atomicNum, feature.degree, feature.formalCharge,
                        static_cast<bool>(feature.conjugated), feature.numHs);
}

//! borrows the molecules a python list holds. None becomes a null entry.
std::vector<const ROMol *> molsFromPython(const nb::list &mols) {
  std::vector<const ROMol *> res;
  for (nb::handle item : mols) {
    res.push_back(item.is_none() ? nullptr : nb::cast<const ROMol *>(item));
  }
  return res;
}

const char *moduleDoc =
    R"DOC(Module for DASH: per-atom properties and partial charges from a
Dynamic Attention-based Substructure Hierarchy.

DASHTree(path) opens a .dash container. rdkit.Chem.DASHTree has
GetDASHTree() and the convert and prune tools.

NOTE: This functionality is experimental and the API and/or results may change in future releases.

References:
  M. Lehner et al., J. Chem. Inf. Model. 2023, 63, 6014 https://doi.org/10.1021/acs.jcim.3c00800
  M. Lehner et al., J. Chem. Phys. 2024, 161, 074103 https://doi.org/10.1063/5.0218154
)DOC";

}  // namespace

NB_MODULE(rdDASHTree, m) {
  m.doc() = moduleDoc;

  nb::enum_<DASH::Normalization>(m, "Normalization")
      .value("NONE", DASH::Normalization::NONE)
      .value("SYMMETRIC", DASH::Normalization::SYMMETRIC)
      .value("STD_WEIGHTED", DASH::Normalization::STD_WEIGHTED);

  nb::class_<DASH::DASHParams>(
      m, "DASHParams", "Controls how a subgraph match descends into the tree.")
      .def(nb::init<>())
      .def_rw("maxDepth", &DASH::DASHParams::maxDepth,
              "maximum number of tree levels to descend (default 16)")
      .def_rw("attentionThreshold", &DASH::DASHParams::attentionThreshold,
              "stop once the attention accumulated over the descent exceeds "
              "this (default 10.0)")
      .def_rw("attentionIncrementThreshold",
              &DASH::DASHParams::attentionIncrementThreshold,
              "stop once a single step contributes less attention than this "
              "(default 0.0)")
      .def_rw("legacyTieBreaking", &DASH::DASHParams::legacyTieBreaking,
              "where several atoms fit the next node, take the first in "
              "atom order, as the DASH-tree python package does. The result "
              "then depends on the atom order. By default, the descent "
              "follows each of them until the tree distinguishes them "
              "(default False)")
      .def("__setattr__", &safeSetattr);

  nb::class_<DASH::NormalizationOptions>(
      m, "NormalizationOptions",
      "Controls a normalized assignment. Partial charges are the usual case.")
      .def(nb::init<>())
      .def_rw("valueProperty", &DASH::NormalizationOptions::valueProperty,
              "property column that holds the values (default 'result')")
      .def_rw("stdProperty", &DASH::NormalizationOptions::stdProperty,
              "property column that holds their standard deviations (default "
              "'std'). STD_WEIGHTED needs it. The others only report it")
      .def_rw("normalization", &DASH::NormalizationOptions::normalization,
              "a Normalization (default STD_WEIGHTED)")
      .def_rw("defaultStdValue", &DASH::NormalizationOptions::defaultStdValue,
              "substituted for a stored deviation that is absent or not "
              "positive (default 0.1)")
      .def_rw("params", &DASH::NormalizationOptions::params,
              "the DASHParams that control the match")
      .def("__setattr__", &safeSetattr);

  nb::class_<DASH::DASHTreeNode>(m, "DASHTreeNode",
                                 R"DOC(One node of a DASH tree.

A node describes itself relative to its parent.
GetAtomFeatureIndex returns the atom-feature class of the atom it adds
to the matched substructure. GetConAtom returns the position in that
substructure of the atom it attaches to. GetConType returns the bond
descriptor between them: 1, 2, 3 for the bond order, 4 for a
conjugated bond. A branch root, and the heavy-atom child of a hydrogen
root, attach to nothing. For them, GetConAtom and GetConType return
-1.

A node is a sequence of its children: len(node), node[i] and
'for child in node' all work.

Nodes read straight from the mapped file. The tree they came from
stays alive for as long as one of its nodes exists.
)DOC")
      .def("GetBranch", &DASH::DASHTreeNode::getBranch,
           "Returns the branch the node belongs to.")
      .def("GetId", &DASH::DASHTreeNode::getId,
           "Returns the node's id within its branch, as GetAtomNodePath "
           "reports it.")
      .def("GetAtomFeatureIndex", &DASH::DASHTreeNode::getAtomFeatureIndex,
           "Returns the atom-feature class of the atom this node adds.")
      .def("GetConAtom", &DASH::DASHTreeNode::getConAtom,
           "Returns the position of the substructure atom this node attaches "
           "to,\n-1 for none.")
      .def("GetConType", &DASH::DASHTreeNode::getConType,
           "Returns the bond descriptor of that attachment, -1 for none.")
      .def("GetNumChildren", &DASH::DASHTreeNode::getNumChildren,
           "Returns how many children the node has.")
      .def("GetChild", &DASH::DASHTreeNode::getChild, "i"_a,
           nb::keep_alive<0, 1>(),
           "Returns the i-th child. Raises IndexError unless i is below\n"
           "GetNumChildren().")
      .def("__len__", &DASH::DASHTreeNode::getNumChildren,
           "Returns the number of children.")
      .def(
          "__getitem__",
          [](const DASH::DASHTreeNode &self, int i) {
            const int n = static_cast<int>(self.getNumChildren());
            const int index = i < 0 ? i + n : i;
            if (index < 0 || index >= n) {
              throw IndexErrorException(i);
            }
            return self.getChild(static_cast<unsigned int>(index));
          },
          "i"_a, nb::keep_alive<0, 1>(),
          "Returns the i-th child. A negative i counts from the end. Raises IndexError for an i past the end, which ends a for-loop over the node.")
      .def("GetAttention", &DASH::DASHTreeNode::getAttention,
           "Returns the attention weight the tree assigned to this node.")
      .def("IsStopNode", &DASH::DASHTreeNode::isStopNode,
           "Returns whether a descent at the default threshold stops here.")
      .def(
          "GetValue", &DASH::DASHTreeNode::getValue, "property"_a,
          R"DOC(Returns the value of a property at this node, NaN if it carries none.

Raises ValueError if the property was not resolved.)DOC");

  nb::class_<DASH::DASHTree>(m, "DASHTree", "A memory-mapped DASH tree.")
      .def(
          "__init__",
          [](DASH::DASHTree *self, const std::string &filename,
             nb::object properties) {
            std::vector<std::string> names;
            pythonObjectToVect<std::string>(properties, names);
            new (self) DASH::DASHTree(filename, names);
          },
          "filename"_a, "properties"_a = nb::none(),
          R"DOC(Maps a '.dash' container.

  ARGUMENTS:
    - filename: path to the container
    - properties: the property columns to resolve. None or an empty
      sequence means every column in the file
)DOC")

      .def("GetNumBranches", &DASH::DASHTree::getNumBranches,
           "Returns the number of atom-feature branches in the file.")
      .def("GetNumNodes", &DASH::DASHTree::getNumNodes,
           "Returns the total number of tree nodes in the file.")
      .def("GetFilename", &DASH::DASHTree::getFilename,
           "Returns the path the tree was mapped from.")
      .def("GetPropertyNames", &DASH::DASHTree::getPropertyNames,
           "Returns the property columns that were resolved.")
      .def(
          "GetAvailablePropertyNames",
          &DASH::DASHTree::getAvailablePropertyNames,
          "Returns every property column the file holds, whether or not it was resolved at construction.")
      .def(
          "GetAtomNodePath",
          [](const DASH::DASHTree &self, const ROMol &mol, unsigned int atomIdx,
             const DASH::DASHParams &params) {
            return self.getAtomNodePath(mol, atomIdx, params);
          },
          "mol"_a, "atomIdx"_a, "params"_a = DASH::DASHParams(),
          "Returns the nodes the match for one atom descended through: the branch index followed by the node ids of the descent.")
      .def(
          "GetMatchedSubstructure",
          [](const DASH::DASHTree &self, const ROMol &mol, unsigned int atomIdx,
             const DASH::DASHParams &params) {
            return nb::tuple(
                nb::cast(self.getMatchedSubstructure(mol, atomIdx, params)));
          },
          "mol"_a, "atomIdx"_a, "params"_a = DASH::DASHParams(),
          R"DOC(Returns the atom indices a match covers, as a tuple in the order the descent added them.

With path = GetAtomNodePath(mol, atomIdx, params), entry i is the atom that GetNode(path[0], path[i + 1]) matched,
and the position a node's GetConAtom refers to. A hydrogen is matched through its heavy neighbour. 
For a hydrogen, entry i is the atom of path[i + 2], and the hydrogen itself is not in the tuple.\n")DOC")

      .def("GetRoot", &DASH::DASHTree::getRoot, "branch"_a,
           nb::keep_alive<0, 1>(), "Returns the root node of a branch.")
      .def(
          "GetNode", &DASH::DASHTree::getNode, "branch"_a, "nodeId"_a,
          nb::keep_alive<0, 1>(),
          "Returns a node by branch and id, in the numbering GetAtomNodePath reports: GetNode(path[0], path[k]) is the k-th node of a match")

      .def("GetAtomProperty", &DASH::DASHTree::getAtomProperty, "mol"_a,
           "atomIdx"_a, "property"_a, "params"_a = DASH::DASHParams(),
           R"DOC(Returns the value of a property for one atom.

The deepest node of the match that carries a value gives
the result. Where the deepest nodes have none, a shallower,
more general substructure gives it. 

Returns NaN if no node on the path carries one.)DOC")
      .def(
          "GetMolProperty",
          [](const DASH::DASHTree &self, const ROMol &mol,
             const std::string &property, const DASH::DASHParams &params,
             bool throwOnFailure) {
            return self.getMolProperty(mol, property, params, throwOnFailure);
          },
          "mol"_a, "property"_a, "params"_a = DASH::DASHParams(),
          "throwOnFailure"_a = true,
          "Returns the value of a property for every atom of a molecule.\n")
      .def(
          "GetNormalizedMolProperty",
          [](const DASH::DASHTree &self, const ROMol &mol, double target,
             const DASH::NormalizationOptions &options, bool throwOnFailure) {
            return self.getNormalizedMolProperty(mol, target, options,
                                                 throwOnFailure);
          },
          "mol"_a, "target"_a, "options"_a = DASH::NormalizationOptions(),
          "throwOnFailure"_a = true,
          "Returns the value of options.valueProperty for every atom, adjusted so the values sum to target.")
      .def(
          "GetNormalizedMolPropertyBatch",
          [](const DASH::DASHTree &self, const nb::object &mols,
             const std::vector<double> &targets,
             const DASH::NormalizationOptions &options, int numThreads,
             bool throwOnFailure) {
            const nb::list items(mols);
            const std::vector<const ROMol *> molPtrs = molsFromPython(items);
            NOGIL gil;
            return self.getNormalizedMolPropertyBatch(
                molPtrs, targets, options, numThreads, throwOnFailure);
          },
          "mols"_a, "targets"_a, "options"_a = DASH::NormalizationOptions(),
          "numThreads"_a = 1, "throwOnFailure"_a = false,
          R"DOC(Runs GetNormalizedMolProperty for an iterable of molecules, one target each. 
See GetPartialChargesBatch for the threading semantics.
throwOnFailure controls whether exceptions are thrown on failure.)DOC")
      .def(
          "GetMolPropertyBatch",
          [](const DASH::DASHTree &self, const nb::object &mols,
             const std::string &property, const DASH::DASHParams &params,
             int numThreads, bool throwOnFailure) {
            const nb::list items(mols);
            const std::vector<const ROMol *> molPtrs = molsFromPython(items);
            NOGIL gil;
            return self.getMolPropertyBatch(molPtrs, property, params,
                                            numThreads, throwOnFailure);
          },
          "mols"_a, "property"_a, "params"_a = DASH::DASHParams(),
          "numThreads"_a = 1, "throwOnFailure"_a = false,
          R"DOC(Returns the value of a property for every atom of every molecule as an iterable. 
See GetPartialChargesBatch for the threading semantics.\n)DOC")

      .def(
          "GetAtomFeature",
          [](const DASH::DASHTree &self, unsigned int index) {
            return featureToPython(self.getAtomFeature(index));
          },
          "index"_a,
          "Returns the atom-feature class with the given branch index as (atomicNum, degree, formalCharge, conjugated, numHs).")
      .def(
          "GetAtomFeatureIndex", &DASH::DASHTree::getAtomFeatureIndex, "atom"_a,
          "Returns the branch index of an atom, or -1 if the atom is in none of the tree's atom-feature classes.");
  m.def(
      "GetPartialCharges",
      [](const DASH::DASHTree &tree, const ROMol &mol,
         const DASH::NormalizationOptions &options, bool throwOnFailure) {
        return DASH::getPartialCharges(tree, mol, options, throwOnFailure);
      },
      "tree"_a, "mol"_a, "options"_a = DASH::NormalizationOptions(),
      "throwOnFailure"_a = true,
      R"DOC(Returns one partial charge per atom, normalized so they sum to themolecule's formal charge.
throwOnFailure controls whether exceptions are thrown on failure.)DOC");
  m.def(
      "GetPartialChargesDetails",
      [](const DASH::DASHTree &tree, const ROMol &mol,
         const DASH::NormalizationOptions &options, bool throwOnFailure) {
        const auto [charges, rawValues, stds, matchDepths] =
            DASH::getPartialChargesDetails(tree, mol, options, throwOnFailure);
        nb::dict res;
        res["charges"] = nb::cast(charges);
        res["raw"] = nb::cast(rawValues);
        res["std"] = nb::cast(stds);
        res["matchDepth"] = nb::cast(matchDepths);
        return res;
      },
      "tree"_a, "mol"_a, "options"_a = DASH::NormalizationOptions(),
      "throwOnFailure"_a = true,
      R"DOC(Like GetPartialCharges, but returns a dict that also holds the raw tree values ('raw'), 
the deviations used ('std'), and how deep each atom's match went ('matchDepth').)DOC");

  m.def(
      "GetPartialChargesBatch",
      [](const DASH::DASHTree &tree, const nb::object &mols,
         const DASH::NormalizationOptions &options, int numThreads,
         bool throwOnFailure) {
        // the list keeps the molecules alive while the GIL is released
        const nb::list items(mols);
        const std::vector<const ROMol *> molPtrs = molsFromPython(items);
        // the batch touches no python objects, so it runs without the GIL.
        // A Ctrl-C meanwhile raises KeyboardInterrupt once python has the
        // GIL again
        NOGIL gil;
        return DASH::getPartialChargesBatch(tree, molPtrs, options, numThreads,
                                            throwOnFailure);
      },
      "tree"_a, "mols"_a, "options"_a = DASH::NormalizationOptions(),
      "numThreads"_a = 1, "throwOnFailure"_a = false,
      R"DOC(Returns partial charges for an iterable of molecules.
  ARGUMENTS:
    - mols: an iterable of molecules. None entries give empty results
    - numThreads: how many threads to use. 0 means every hardware
      thread. A negative value leaves that many of them unused.
    - throwOnFailure: controls whether exceptions are thrown on failure.

  Each thread takes one molecule at a time, so a batch of unequal
  molecules still balances across the threads.
)DOC");
}
