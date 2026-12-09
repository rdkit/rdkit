//
//  Copyright (C) 2026 Marc Lehner and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <GraphMol/DASHTree/DASHTree.h>
#include <GraphMol/DASHTree/MatchKey.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <RDGeneral/BadFileException.h>
#include <RDGeneral/Exceptions.h>
#include <RDGeneral/RDLog.h>

using namespace RDKit;

namespace {
std::unique_ptr<ROMol> molWithHs(const std::string &smiles) {
  std::unique_ptr<ROMol> mol(SmilesToMol(smiles));
  REQUIRE(mol);
  return std::unique_ptr<ROMol>(MolOps::addHs(*mol));
}

// the initial_test tree in Data/DASHTree, or "" if it is missing. The build
// downloads it only if RDK_INSTALL_DASH_TREE is ON. A test case without it
// skips
std::string initialTestTree() {
  const char *rdbase = std::getenv("RDBASE");
  REQUIRE(rdbase != nullptr);
  const auto path = std::string(rdbase) + "/Data/DASHTree/initial_test.dash";
  if (!std::filesystem::exists(path)) {
    WARN("skipped: " << path
                     << " is missing. The build downloads it only if "
                        "RDK_INSTALL_DASH_TREE is ON");
    return "";
  }
  return path;
}
}  // namespace

TEST_CASE("DASH packed match key", "[DASHTree]") {
  // a component out of range gives noMatchKey, not the key of a real node
  CHECK(DASH::packPartialMatchKey(27, 17) == DASH::noMatchKey);  // DATIVE
  CHECK(DASH::packPartialMatchKey(DASH::maxKeyAtomType + 1, 1) ==
        DASH::noMatchKey);
  CHECK(DASH::withConAtom(DASH::packPartialMatchKey(27, 1),
                          DASH::maxKeyConAtom + 1) == DASH::noMatchKey);
  // and a key unpacks to what it was packed from. A component it does not
  // have unpacks to -1.
  const std::uint16_t key =
      DASH::withConAtom(DASH::packPartialMatchKey(27, 4), 2);
  CHECK(DASH::keyAtomType(key) == 27);
  CHECK(DASH::keyConAtom(key) == 2);
  CHECK(DASH::keyConType(key) == 4);
  CHECK(DASH::keyConAtom(DASH::packPartialMatchKey(27, -1)) == -1);
  CHECK(DASH::keyConType(DASH::packPartialMatchKey(27, -1)) == -1);
}

TEST_CASE("DASH assignment", "[DASHTree]") {
  CHECK_THROWS_AS(DASH::DASHTree("no_such_file_at_all.dash"), BadFileException);

  const auto treePath = initialTestTree();
  if (treePath.empty()) {
    return;
  }
  DASH::DASHTree tree(treePath, {"result", "std"});

  std::vector<std::unique_ptr<ROMol>> mols;
  std::vector<const ROMol *> ptrs;
  for (const auto *smiles : {"CCO", "CC(=O)[O-]", "CC(=O)Nc1ccc(O)cc1"}) {
    mols.push_back(molWithHs(smiles));
    ptrs.push_back(mols.back().get());
  }

  // the charges of a molecule must sum to its formal charge
  for (const auto *mol : ptrs) {
    const std::vector<double> charges = DASH::getPartialCharges(tree, *mol);
    REQUIRE(charges.size() == mol->getNumAtoms());
    double total = 0.0;
    for (const auto charge : charges) {
      total += charge;
    }
    CHECK_THAT(total, Catch::Matchers::WithinAbs(MolOps::getFormalCharge(*mol),
                                                 1e-12));
  }

  // and threading must not change an answer
  const std::vector<double> single = DASH::getPartialCharges(tree, *ptrs[1]);
  for (const int numThreads : {1, 0}) {  // 0 means every core
    const auto batch = getPartialChargesBatch(
        tree, ptrs, DASH::NormalizationOptions(), numThreads);
    REQUIRE(batch.size() == ptrs.size());
    CHECK(batch[1] == single);
  }
}

TEST_CASE("DASH integration on the synthetic tree", "[DASHTree]") {
  // rdkit/Chem/DASHTree/UnitTestDASHTree.py writes the checked-in
  // test_data/dash_test_tree.dash. It holds the four atom classes of ethanol
  // and nothing else. Its values are invented, so this case checks only the
  // machinery: the descent, the property fallback, the stop flag, the
  // normalizations and the node API.
  const char *rdbase = std::getenv("RDBASE");
  REQUIRE(rdbase != nullptr);
  DASH::DASHTree tree(
      std::string(rdbase) +
          "/Code/GraphMol/DASHTree/test_data/dash_test_tree.dash",
      {"result", "std"});
  CHECK(tree.getNumBranches() == 4);
  CHECK(tree.getNumNodes() == 18);
  auto mol = molWithHs("CCO");  // C0 H3 H4 H5, C1 H6 H7, O2 H8
  const std::uint32_t M = 0, P = 1, O = 2, H = 3;  // its four atom classes
  REQUIRE(tree.getAtomFeatureIndex(mol->getAtomWithIdx(2)) ==
          static_cast<int>(O));
  CHECK(tree.getAtomFeature(O).atomicNum == 8);
  // the tree gives -1 for an atom that it does not cover, not a wrong class
  CHECK(tree.getAtomFeatureIndex(
            molWithHs("C[Si](C)(C)C")->getAtomWithIdx(1)) == -1);

  // every atom descends where the tree says, hydrogens through their neighbour
  const std::vector<std::pair<unsigned int, std::vector<std::uint32_t>>> paths =
      {{0, {M, 0, 1, 2, 3}}, {1, {P, 0, 1, 3}}, {2, {O, 0, 1}},
       {3, {H, 0, 1, 4}},    {6, {H, 0, 2}},    {8, {H, 0, 3, 5}}};
  for (const auto &[atom, expected] : paths) {
    CHECK(tree.getAtomNodePath(*mol, atom) == expected);
  }
  CHECK(tree.getMatchedSubstructure(*mol, 0) ==
        std::vector<unsigned int>{0, 1, 2, 8});

  // the O descent stops at the flagged node. With a threshold of 100 it reads
  // the attentions instead and goes one node deeper. Atom 0's deepest node has
  // no value, so atom 0 gets the value of the node above.
  DASH::DASHParams deeper;
  deeper.attentionThreshold = 100.0;
  CHECK(tree.getAtomNodePath(*mol, 2, deeper) ==
        std::vector<std::uint32_t>{O, 0, 1, 3});
  CHECK(tree.getAtomProperty(*mol, 2, "result") == -0.65);
  CHECK(tree.getAtomProperty(*mol, 2, "result", deeper) == -0.70);
  CHECK(tree.getAtomProperty(*mol, 0, "result") == -0.45);

  // the raw values, the deviations and the three normalizations
  const std::vector<double> raw = {-0.45, -0.18, -0.65, 0.12, 0.12,
                                   0.12,  0.08,  0.08,  0.31};
  const std::vector<double> dev = {0.03, 0.02, 0.05, 0.02, 0.02,
                                   0.02, 0.02, 0.02, 0.02};
  std::vector<double> charges, rawOut, devOut;
  std::vector<unsigned int> depths;
  std::tie(charges, rawOut, devOut, depths) =
      DASH::getPartialChargesDetails(tree, *mol);
  CHECK(rawOut == raw);
  CHECK(devOut == dev);
  CHECK(depths == std::vector<unsigned int>{4, 3, 2, 3, 3, 3, 2, 2, 3});
  double deficit = 0.0, devTotal = 0.0;
  for (std::size_t i = 0; i < raw.size(); ++i) {
    deficit -= raw[i];
    devTotal += dev[i];
  }
  for (std::size_t i = 0; i < raw.size(); ++i) {
    CHECK_THAT(charges[i], Catch::Matchers::WithinAbs(
                               raw[i] + deficit * dev[i] / devTotal, 1e-12));
  }
  DASH::NormalizationOptions symmetric;
  symmetric.normalization = DASH::Normalization::SYMMETRIC;
  charges = DASH::getPartialCharges(tree, *mol, symmetric);
  for (std::size_t i = 0; i < raw.size(); ++i) {
    CHECK_THAT(charges[i],
               Catch::Matchers::WithinAbs(raw[i] + deficit / 9.0, 1e-12));
  }

  // charges are the normalized assignment with the formal charge as target.
  // Any other target works the same way. The tree refuses a non-positive
  // default deviation, because the normalization divides by it.
  charges = DASH::getPartialCharges(tree, *mol);
  std::vector<double> values = tree.getNormalizedMolProperty(*mol, 0.0);
  CHECK(values == charges);
  values = tree.getNormalizedMolProperty(*mol, 1.0);
  double total = 0.0;
  for (const auto value : values) {
    total += value;
  }
  CHECK_THAT(total, Catch::Matchers::WithinAbs(1.0, 1e-12));
  DASH::NormalizationOptions noStd;
  noStd.defaultStdValue = 0.0;
  CHECK_THROWS_AS(tree.getNormalizedMolProperty(*mol, 0.0, noStd),
                  ValueErrorException);

  // the node API reads the same records the descent used
  DASH::DASHTreeNode root = tree.getRoot(O);
  REQUIRE(root.getNumChildren() == 2);
  DASH::DASHTreeNode first = root.getChild(0);
  CHECK(first.getBranch() == O);
  CHECK(first.getAtomFeatureIndex() == static_cast<int>(H));
  CHECK(first.getConAtom() == 0);
  CHECK(first.getConType() == 1);
  CHECK(first.getAttention() == 11.0f);
  CHECK(first.isStopNode());
  CHECK(!root.getChild(1).isStopNode());
  CHECK(root.getChild(1).getValue("result") == -0.99);
  CHECK(first.getChild(0).getId() == 3);
  CHECK(std::isnan(tree.getNode(M, 3).getValue("result")));
  CHECK_THROWS_AS(root.getChild(2), IndexErrorException);
  CHECK_THROWS_AS(tree.getNode(4, 0), IndexErrorException);
  CHECK_THROWS_AS(tree.getAtomFeature(4), IndexErrorException);
  CHECK_THROWS_AS(root.getValue("no_such_property"), ValueErrorException);

  // a threaded batch agrees with the single call, and a null entry is empty
  const auto batch = getPartialChargesBatch(
      tree, {mol.get(), nullptr, mol.get()}, DASH::NormalizationOptions(), 0);
  REQUIRE(batch.size() == 3);
  CHECK(batch[1].empty());
  charges = DASH::getPartialCharges(tree, *mol);
  CHECK(batch[0] == charges);
  CHECK(batch[2] == charges);

  // the tree refuses an atom outside its classes
  CHECK_THROWS_AS(DASH::getPartialCharges(tree, *molWithHs("C")),
                  ValueErrorException);

  // the tree refuses an unsanitized molecule until its property cache is
  // updated and its hydrogens are added. It then assigns values to the
  // molecule, with a warning.
  std::unique_ptr<RWMol> unsanitized(SmilesToMol("CCO", 0, false));
  CHECK_THROWS_AS(DASH::getPartialCharges(tree, *unsanitized),
                  ValueErrorException);
  unsanitized->updatePropertyCache();
  CHECK_THROWS_AS(DASH::getPartialCharges(tree, *unsanitized),
                  ValueErrorException);
  MolOps::addHs(*unsanitized);
  {
    RDLog::CaptureLog capture{rdWarningLog};
    DASH::getPartialCharges(tree, *mol);
    CHECK(capture.messages().empty());
    DASH::getPartialCharges(tree, *unsanitized);
    CHECK(capture.messages().find("sanitized") != std::string::npos);
  }

  // an int32 column's missing value counts as a NaN, so atom 0 gets the value
  // of node 2
  DASH::DASHTree allColumns(tree.getFilename());
  CHECK(std::isnan(allColumns.getNode(M, 3).getValue("size")));
  CHECK(allColumns.getAtomProperty(*mol, 0, "size") == 2.0);

  // a tree moves, and the nodes taken from it stay valid
  DASH::DASHTree moved(std::move(tree));
  CHECK(moved.getNumBranches() == 4);
  CHECK(root.getChild(1).getValue("result") == -0.99);
}

TEST_CASE("DASH corrupt containers", "[DASHTree]") {
  // a tree file is input like any other. The tree checks a link in the file
  // before it follows the link.
  const char *rdbase = std::getenv("RDBASE");
  REQUIRE(rdbase != nullptr);
  std::ifstream in(std::string(rdbase) +
                       "/Code/GraphMol/DASHTree/test_data/dash_test_tree.dash",
                   std::ios::binary);
  REQUIRE(in);
  const std::string good{std::istreambuf_iterator<char>(in), {}};
  const auto headerField = [&](std::size_t offset) {
    std::uint64_t value;
    std::memcpy(&value, good.data() + offset, sizeof(value));
    return value;
  };
  const std::uint64_t offBranchRoot = headerField(40);
  const std::uint64_t offNodeRecord = headerField(48);
  const std::uint64_t offPropertyDir = headerField(72);
  const std::string path = "dash_corrupt.dash";
  const auto load = [&](const std::string &bytes) {
    std::ofstream(path, std::ios::binary) << bytes;
    return std::make_unique<DASH::DASHTree>(path);
  };
  const auto patch = [&](std::uint64_t offset, std::uint32_t value) {
    std::string bytes = good;
    std::memcpy(&bytes[offset], &value, sizeof(value));
    return bytes;
  };

  // the header: the magic, the version, the byte order and the file size
  CHECK_THROWS_AS(load(patch(0, 0)), BadFileException);
  CHECK_THROWS_AS(load(patch(8, 0)), ValueErrorException);
  CHECK_THROWS_AS(load(patch(12, 0xEFBEADDE)), ValueErrorException);
  CHECK_THROWS_AS(load(good.substr(0, good.size() - 64)), ValueErrorException);
  // an array past the end of the file, and an atom class the lookup cannot hold
  CHECK_THROWS_AS(load(patch(48, static_cast<std::uint32_t>(good.size()))),
                  ValueErrorException);
  CHECK_THROWS_AS(load(patch(headerField(96), 64)),
                  ValueErrorException);  // feature row 0 gets Z 64

  // a name that fills its field has no terminator, and is read without one
  std::string bytes = good;
  bytes.replace(offPropertyDir, 32, 32, 'x');
  CHECK(load(bytes)->getAvailablePropertyNames()[0] == std::string(32, 'x'));

  // the first branch must start at node 0
  CHECK_THROWS_AS(load(patch(offBranchRoot, 1)), ValueErrorException);

  // a patched link makes the children of the root of branch 0 (node 0) point
  // back at it or far past the end of the file
  auto mol = molWithHs("CCO");
  for (const std::uint32_t firstChild : {0u, 0xFFFFFF00u}) {
    auto tree = load(patch(offNodeRecord + 4, firstChild));
    CHECK_THROWS_AS(DASH::getPartialCharges(*tree, *mol), ValueErrorException);
    CHECK_THROWS_AS(tree->getRoot(0).getChild(0), ValueErrorException);
  }
  std::filesystem::remove(path);
}

TEST_CASE("DASH atoms that fit the same node", "[DASHTree]") {
  // This case uses the initial_test tree in Data/DASHTree. Pyridine's meta
  // carbons look alike at every level. The two CH2 next to 5-aminoisoindoline's
  // ring NH look alike for five levels. The legacy rule takes the first in atom
  // order.
  const auto treePath = initialTestTree();
  if (treePath.empty()) {
    return;
  }
  DASH::DASHTree tree(treePath, {"result", "std"});
  DASH::NormalizationOptions legacy;
  legacy.params.legacyTieBreaking = true;

  auto pyridine = molWithHs("c1ccncc1");
  std::vector<double> charges = DASH::getPartialCharges(tree, *pyridine);
  CHECK(charges[1] == charges[5]);
  charges = DASH::getPartialCharges(tree, *pyridine, legacy);
  CHECK(charges[1] != charges[5]);

  // the ring NH is atom 6 of one SMILES and atom 8 of the other
  auto first = molWithHs("Nc1ccc2CNCc2c1");
  auto second = molWithHs("Nc1ccc2c(c1)CNC2");
  CHECK(tree.getAtomNodePath(*first, 6) == tree.getAtomNodePath(*second, 8));
  CHECK(tree.getAtomNodePath(*first, 6, legacy.params) !=
        tree.getAtomNodePath(*second, 8, legacy.params));
}
TEST_CASE("handling problems") {
  const char *rdbase = std::getenv("RDBASE");
  REQUIRE(rdbase != nullptr);
  DASH::DASHTree tree(std::string(rdbase) + "/Data/DASHTree/initial_test.dash",
                      {"result", "std"});
  SECTION("missing atom types") {
    v2::SmilesParse::SmilesParserParams params;
    params.removeHs = false;
    auto mol = v2::SmilesParse::MolFromSmiles(
        "[H]N([H])C(N([H])C([H])([H])C([H])([H])C([H])([H])C([H])([H])C(=O)[O-])=[N+]([H])[H]",
        params);
    REQUIRE(mol);
    CHECK_THROWS_AS(DASH::getPartialCharges(tree, *mol), ValueErrorException);
    CHECK_THROWS_AS(tree.getMolProperty(*mol, "result"), ValueErrorException);

    DASH::NormalizationOptions norm;
    bool throwOnFailure = false;
    CHECK(DASH::getPartialCharges(tree, *mol, norm, throwOnFailure).empty());
    DASH::DASHParams dparams;
    CHECK(tree.getMolProperty(*mol, "result", dparams, throwOnFailure).empty());

    // batch calls don't throw by default
    std::vector<const ROMol *> mols{mol.get()};
    {
      auto res = getPartialChargesBatch(tree, mols);
      CHECK(res.size() == 1);
      CHECK(res[0].empty());
    }
    {
      auto res = tree.getMolPropertyBatch(mols, "result");
      CHECK(res.size() == 1);
      CHECK(res[0].empty());
    }
    // but we can make them do so:
    throwOnFailure = true;
    int numThreads = 1;
    CHECK_THROWS_AS(
        getPartialChargesBatch(tree, mols, norm, numThreads, throwOnFailure),
        ValueErrorException);
    CHECK_THROWS_AS(tree.getMolPropertyBatch(mols, "result", dparams,
                                             numThreads, throwOnFailure),
                    ValueErrorException);
  }
  SECTION("no Hs") {
    auto mol = v2::SmilesParse::MolFromSmiles("Nc1ccc2CNCc2c1");
    REQUIRE(mol);
    CHECK_THROWS_AS(DASH::getPartialCharges(tree, *mol), ValueErrorException);
    CHECK_THROWS_AS(tree.getMolProperty(*mol, "result"), ValueErrorException);
    std::vector<const ROMol *> mols{mol.get()};
    {
      auto res = getPartialChargesBatch(tree, mols);
      CHECK(res.size() == 1);
      CHECK(res[0].empty());
    }
    {
      auto res = tree.getMolPropertyBatch(mols, "result");
      CHECK(res.size() == 1);
      CHECK(res[0].empty());
    }
  }
}
TEST_CASE("timing") {
  std::vector<std::string> smileses{
      "CC(=O)OC(C)(C)CCC1OC(C)(C)OC1(C)C1CCC2(O)C3=CC(=O)C4CC5OC(C)(C)OC5CC4(C)C3CCC12C ZINC70701530",
      "O=C([O-])CC[NH2+]CCCC[NH2+]CCC(=O)[O-] ZINC01628630",
      "CCOC(=O)C1CCC[NH+](Cc2c([O-])ccc3c2O/C(=C\\c2cc(Br)cc4c2OCOC4)C3=O)C1 ZINC71389266",
      "COc1ccc(C(C)OCS(=O)(=O)c2ccccc2)cc1 ZINC03847541",
      "CC(=O)OC1CC(O)C2(C)C(CC(OC(C)=O)C3(C)C2CCC2(C)C(c4ccoc4)C(=O)C4OC423)C1(C)C ZINC67911113",
      "CCCC[NH+](CCCC)Cc1c([O-])cc(C)c2c1O/C(=C\\C=C\\c1ccccc1)C2=O ZINC41584184",
      "CC([NH2+]CCC(=O)[O-])C(O)c1ccccc1 ZINC02124320",
      "O=C(OCc1ccccc1)C(F)Cl ZINC02386460",
      "CC(=O)NCC(C)CCC(=O)OC1CC2C3CC=C4CC(OC(C)=O)CCC4(C)C3CCC2(C)C1NC(C)=O ZINC70698628",
      "CCCC[NH+](C)Cc1c([O-])cc(C)c2c1O/C(=C\\c1cc(Cl)cc3c1OCOC3)C2=O ZINC41584052",
      "Cc1cc2c(c3c1C(=O)/C(=C/c1ccc(Br)cc1)O3)CN(CCCc1ccccc1)CO2 ZINC41648570",
      "CSc1nc(N(C)c2ccccc2)n2nccc2n1 ZINC71404846",
      "C=C1CCCC2(C)CC3OC(=O)C(C[NH+](Cc4ccc(OC)c(OC)c4)CC(C)O)C3CC12 ZINC08790343",
      "O=C(NCCc1ccccc1F)c1cc2c3ccccc3[nH]c2c(-c2ccc3c(c2)OCO3)n1 ZINC08790829",
      "Cc1cc([O-])c(C[NH+]2CCN(c3ccc(F)cc3)CC2)c2c1C(=O)/C(=C/c1ccc(Cl)cc1Cl)O2 ZINC41585528",
      "C=C(C)CCCC1(C)CCCC(C)O1 ZINC02132870",
      "OCC1OC(C[NH2+]C2CCOCC2)C(N2CCCC2)C1O ZINC20465048",
      "CC(=O)Oc1ccc2c(c1)CCC1C2CCC2(C)C1CCC21OCCO1 ZINC04026970",
      "CC(=O)c1cccc(OCC(=O)Nc2ccc(C)cc2)c1 ZINC03499981",
      "CC(C)(C)C(=O)COc1ccc2c(-c3cc4ccccc4oc3=O)cc(=O)oc2c1 ZINC02138521",
  };
  std::vector<std::unique_ptr<RWMol>> mols;
  for (const auto &smiles : smileses) {
    auto m = v2::SmilesParse::MolFromSmiles(smiles);
    REQUIRE(m);
    MolOps::addHs(*m);
    mols.push_back(std::move(m));
  }
  std::vector<const ROMol *> pmols;
  for (auto loop = 0; loop < 10; loop++) {
    std::transform(mols.begin(), mols.end(), std::back_inserter(pmols),
                   [](const std::unique_ptr<RWMol> &m) { return m.get(); });
  }

  const char *rdbase = std::getenv("RDBASE");
  REQUIRE(rdbase != nullptr);
  DASH::DASHTree tree(std::string(rdbase) + "/Data/DASHTree/initial_test.dash",
                      {"result", "std"});

  {  // time the execution of this loop
    auto start = std::chrono::high_resolution_clock::now();
    for (auto loop = 0; loop < 100; loop++) {
      auto res = getPartialChargesBatch(tree, pmols);
    }
    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end - start;
    std::cout << "Elapsed time: " << elapsed.count() << " seconds\n";
  }
}