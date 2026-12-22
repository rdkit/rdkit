//
//  Copyright (C) 2021-2026 Greg Landrum and other RDKit contributors
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/test.h>
#include <catch2/catch_all.hpp>

#include <RDGeneral/RDLog.h>
#include <GraphMol/test_fixtures.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/Atropisomers.h>
#include <GraphMol/Chirality.h>
#include <GraphMol/Conformer.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/ForceFieldHelpers/UFF/UFF.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/FileWriters.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/ForceFieldHelpers/UFF/AtomTyper.h>
#include <ForceField/UFF/BondStretch.h>
#include <GraphMol/ForceFieldHelpers/MMFF/AtomTyper.h>
#include <GraphMol/ForceFieldHelpers/CrystalFF/TorsionPreferences.h>
#include <GraphMol/MolAlign/AlignMolecules.h>
#include <Geometry/Utils.h>
#include <GraphMol/MolTransforms/MolTransforms.h>
#include <DistGeom/ChiralSet.h>
#include "Embedder.h"
#include "BoundsMatrixBuilder.h"
#include "BoundsMatrixBuilderDetails.h"
#include "catch2/catch_test_macros.hpp"
#include <tuple>
#include <numeric>
#include <map>
#include <limits>
#include <numbers>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/trim.hpp>
#include <DistGeom/ZMatrixUtils.h>
#include <DistGeom/ZMatrix.h>
#include <DistGeom/TriangleSmooth.h>
#include "ZMatrixBuilder.h"

#ifdef RDK_TEST_MULTITHREADED
#include <csignal>
#include <thread>
#endif

using namespace RDKit;

TEST_CASE("invalid coordinate maps", "[constrained-embedding]") {
  auto mol = "CCO"_smiles;
  REQUIRE(mol);
  MolOps::addHs(*mol);
  auto params = DGeomHelpers::ETKDGv3;
  std::map<int, RDGeom::Point3D> coordMap;
  params.coordMap = &coordMap;

  SECTION("atom index out of range") {
    coordMap[mol->getNumAtoms()] = {0.0, 0.0, 0.0};
    CHECK_THROWS_AS(DGeomHelpers::EmbedMolecule(*mol, params),
                    ValueErrorException);
  }

  SECTION("non-finite coordinates") {
    const auto value = GENERATE(std::numeric_limits<double>::infinity(),
                                -std::numeric_limits<double>::infinity(),
                                std::numeric_limits<double>::quiet_NaN());
    coordMap[0] = {value, 0.0, 0.0};
    CHECK_THROWS_AS(DGeomHelpers::EmbedMolecule(*mol, params),
                    ValueErrorException);
  }
}

TEST_CASE("Torsion verbosity preserves global logging settings") {
  const bool verbose = GENERATE(false, true);
  const bool gaussian = GENERATE(false, true);
  auto mol = "CCCCCCO"_smiles;
  REQUIRE(mol);
  ForceFields::CrystalFF::CrystalFFDetails details;
  if (gaussian) {
    details.torsionParamKind =
        ForceFields::CrystalFF::TorsionParamKind::Gaussian;
  }
  RDLog::CaptureLog info(rdInfoLog);
  RDLog::LogStateSetter configured({rdDebugLog});
  const auto originalState = boost::logging::log_status();
  ForceFields::CrystalFF::getExperimentalTorsions(
      *mol, details, true, false, false, false, gaussian ? 4 : 2, verbose);
  CHECK_FALSE(details.expTorsionAtoms.empty());
  CHECK(info.messages().empty() == !verbose);
  CHECK(boost::logging::log_status() == originalState);
}

TEST_CASE("Torsions not found in fused macrocycles", "[macrocycles]") {
  RDLog::InitLogs();
  SECTION("reported") {
    // this is 6VY8 from the PDB
    auto mol1 =
        "CC[C@H](C)[C@@H]1NC(=O)[C@@H]2CCCN2C(=O)[C@@H]2CCCN2C(=O)[C@H]([C@@H](C)CC)NC(=O)[C@H](CO)NC(=O)[C@H](CCCC[NH3+])NC(=O)[C@H]([C@@H](C)O)NC(O)[C@@H]2CN3NNC[C@H]3C[C@H](NC1=O)C(O)N[C@@H](Cc1ccccc1)C(=O)N1CCC[C@H]1C(=O)N[C@@H](CC(=O)O)C(=O)NCC(=O)N[C@@H](CCCNC(N)=[NH2+])C(=O)N2"_smiles;
    REQUIRE(mol1);
    MolOps::addHs(*mol1);
    ForceFields::CrystalFF::CrystalFFDetails details;
    bool useExpTorsions = true;
    bool useSmallRingTorsions = false;
    bool useMacrocycleTorsions = true;
    bool useBasicKnowledge = true;
    unsigned int version = 2;
    bool verbose = true;
    std::stringstream sstrm;
    rdInfoLog->SetTee(sstrm);
    ForceFields::CrystalFF::getExperimentalTorsions(
        *mol1, details, useExpTorsions, useSmallRingTorsions,
        useMacrocycleTorsions, useBasicKnowledge, version, verbose);
    rdInfoLog->ClearTee();
    auto txt = sstrm.str();
    CHECK(txt.find("{9-}") != std::string::npos);
  }
  SECTION("edges") {
    std::vector<std::tuple<std::string, bool, unsigned int>> tests{
        {"O=C1CNC(=O)C2CCC(N1)NC(=O)CNC2=O", true, 15},  // 9-9
        {"O=C1NC2CCC(C(=O)N1)C(=O)NCC(=O)N2", true, 4},  // 9-8
        {"O=C1NC2CCC(C(=O)N1)C(=O)NC(=O)N2", false, 0},  // 8-8
        {"O=C1CC(=O)NC2NC(=O)CC(=O)NC(N1)NC(=O)CC(=O)N2", true,
         18}};  // 12-12-12
    for (const auto &tpl : tests) {
      std::unique_ptr<RWMol> m{SmilesToMol(std::get<0>(tpl))};
      REQUIRE(m);
      MolOps::addHs(*m);
      ForceFields::CrystalFF::CrystalFFDetails details;
      bool useExpTorsions = true;
      bool useSmallRingTorsions = false;
      bool useMacrocycleTorsions = true;
      bool useBasicKnowledge = true;
      unsigned int version = 2;
      bool verbose = true;
      std::stringstream sstrm;
      rdInfoLog->SetTee(sstrm);
      std::cerr << "-----------" << std::endl;
      ForceFields::CrystalFF::getExperimentalTorsions(
          *m, details, useExpTorsions, useSmallRingTorsions,
          useMacrocycleTorsions, useBasicKnowledge, version, verbose);
      rdInfoLog->ClearTee();
      auto txt = sstrm.str();
      if (std::get<1>(tpl)) {
        CHECK(txt.find("{9-}") != std::string::npos);
      } else {
        CHECK(txt.find("{9-}") == std::string::npos);
      }
      CHECK(details.expTorsionAngles.size() == std::get<2>(tpl));
    }
  }
}

namespace {
void compareConfs(const ROMol *m, const ROMol *expected, int molConfId = -1,
                  int expectedConfId = -1) {
  PRECONDITION(m, "bad pointer");
  PRECONDITION(expected, "bad pointer");
  TEST_ASSERT(m->getNumAtoms() == expected->getNumAtoms());
  const Conformer &conf1 = m->getConformer(molConfId);
  const Conformer &conf2 = expected->getConformer(expectedConfId);
  for (unsigned int i = 0; i < m->getNumAtoms(); i++) {
    TEST_ASSERT(m->getAtomWithIdx(i)->getAtomicNum() ==
                expected->getAtomWithIdx(i)->getAtomicNum());

    RDGeom::Point3D pt1i = conf1.getAtomPos(i);
    RDGeom::Point3D pt2i = conf2.getAtomPos(i);
    // instead of directly comparing positions, we look at distances in order to
    // try and minimize differences from different compilers
    for (unsigned int j = 0; j < i; j++) {
      REQUIRE(m->getAtomWithIdx(j)->getAtomicNum() ==
              expected->getAtomWithIdx(j)->getAtomicNum());
      RDGeom::Point3D pt1j = conf1.getAtomPos(j);
      RDGeom::Point3D pt2j = conf2.getAtomPos(j);
      auto tol = 0.15;
      if (m->getBondBetweenAtoms(i, j)) {
        tol = 0.05;
      }
      CHECK_THAT((pt1j - pt1i).length(),
                 Catch::Matchers::WithinAbs((pt2j - pt2i).length(), tol));
    }
  }
}
}  // namespace

TEST_CASE("updateParamsFromJSON") {
  const auto getPath = [](const std::string file, const bool legacy) {
    std::string rdbase = getenv("RDBASE");
    std::string fname = rdbase + "/Code/GraphMol/DistGeomHelpers/test_data/";
    if (!legacy) {
      fname += "AIO/";
    }
    return fname + file;
  };
  auto runTest = [](const std::string &smiles, const std::string &fname,
                    const std::string &json) {
    std::unique_ptr<RWMol> ref{MolFileToMol(fname, true, false)};
    REQUIRE(ref);
    std::unique_ptr<RWMol> mol{SmilesToMol(smiles)};
    REQUIRE(mol);
    MolOps::addHs(*mol);
    CHECK(ref->getNumAtoms() == mol->getNumAtoms());
    DGeomHelpers::EmbedParameters params;
    DGeomHelpers::updateEmbedParametersFromJSON(params, json);
    CHECK(DGeomHelpers::EmbedMolecule(*mol, params) == 0);
    // MolToMolFile(*mol, fname);
    compareConfs(ref.get(), mol.get());
  };
  std::string rdbase = getenv("RDBASE");
  auto legacyETKDG = GENERATE(true, false);
  SECTION("DG") {
    std::string fname = getPath("simple_torsion.dg.mol", legacyETKDG);
    std::string smiles = "OCCC";
    std::string json =
        R"JSON({"randomSeed":42,"useLegacyImplementation":)JSON" +
        std::string(legacyETKDG ? "true" : "false") + "}";
    runTest(smiles, fname, json);
  }
  SECTION("ETKDG") {
    std::string fname = getPath("simple_torsion.etkdg.mol", legacyETKDG);
    std::string smiles = "OCCC";
    std::string json = R"JSON({"randomSeed":42,
    "useExpTorsionAnglePrefs":true,
    "useBasicKnowledge":true,"useLegacyImplementation":)JSON" +
                       std::string(legacyETKDG ? "true" : "false") + "}";

    runTest(smiles, fname, json);
  }
  SECTION("ETKDGv2") {
    std::string fname = getPath("torsion.etkdg.v2.mol", legacyETKDG);
    std::string smiles = "n1cccc(C)c1ON";
    std::string json = R"JSON({"randomSeed":42,
    "useExpTorsionAnglePrefs":true,
    "useBasicKnowledge":true,
    "ETversion":2,"useLegacyImplementation":)JSON" +
                       std::string(legacyETKDG ? "true" : "false") + "}";
    runTest(smiles, fname, json);
  }

  SECTION("setting atommap") {
    std::unique_ptr<RWMol> mol = "OCCC"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DGeomHelpers::EmbedParameters params;
    std::string json = R"JSON({"randomSeed":42,
    "coordMap":{"0":[0,0,0],"1":[0,0,1.5],"2":[0,1.5,1.5]},
    "useLegacyImplementation":)JSON" +
                       std::string(legacyETKDG ? "true" : "false") + "}";
    DGeomHelpers::updateEmbedParametersFromJSON(params, json);
    CHECK(DGeomHelpers::EmbedMolecule(*mol, params) == 0);
    delete params.coordMap;
    auto conf = mol->getConformer();
    auto v1 = conf.getAtomPos(0) - conf.getAtomPos(1);
    auto v2 = conf.getAtomPos(2) - conf.getAtomPos(1);
    CHECK(v1.angleTo(v2) == Catch::Approx(M_PI / 2).margin(0.15));
  }
  SECTION("IC Embedding inital") {
    std::string fname = getPath("torsion.initial.ic.mol", true);
    std::string smiles = "n1cccc(C)c1ON";
    std::string json = R"JSON({"randomSeed":42,
    "useExpTorsionAnglePrefs":true,
    "useBasicKnowledge":true,
    "initialEmbeddingMode":"INTERNAL_COORDINATE_EMBEDDING",
    "onlyInitialEmbedding":true,
    "ETversion":2,"useLegacyImplementation":)JSON" +
                       std::string(legacyETKDG ? "true" : "false") + "}";
    runTest(smiles, fname, json);
  }
  SECTION("IC Embedding simple initial") {
    std::string fname = getPath("simple_torsion.initial.ic.mol", legacyETKDG);
    std::string smiles = "OCCC";
    std::string json = R"JSON({"randomSeed":42,
    "useExpTorsionAnglePrefs":true,
    "useBasicKnowledge":true,
    "initialEmbeddingMode":"INTERNAL_COORDINATE_EMBEDDING",
    "onlyInitialEmbedding":true,
    "ETversion":2,"useLegacyImplementation":)JSON" +
                       std::string(legacyETKDG ? "true" : "false") + "}";
    runTest(smiles, fname, json);
  }
  SECTION("IC Embedding") {
    std::string fname = getPath("torsion.ETKDG.ic.mol", legacyETKDG);
    std::string smiles = "n1cccc(C)c1ON";
    std::string json = R"JSON({"randomSeed":42,
    "useExpTorsionAnglePrefs":true,
    "useBasicKnowledge":true,
    "initialEmbeddingMode":"INTERNAL_COORDINATE_EMBEDDING",
    "ETversion":2,"useLegacyImplementation":)JSON" +
                       std::string(legacyETKDG ? "true" : "false") + "}";
    runTest(smiles, fname, json);
  }
  SECTION("IC Embedding simple initial") {
    std::string fname = getPath("simple_torsion.ETKDG.ic.mol", legacyETKDG);
    std::string smiles = "OCCC";
    std::string json = R"JSON({"randomSeed":42,
    "useExpTorsionAnglePrefs":true,
    "useBasicKnowledge":true,
    "initialEmbeddingMode":"INTERNAL_COORDINATE_EMBEDDING",
    "ETversion":2,"useLegacyImplementation":)JSON" +
                       std::string(legacyETKDG ? "true" : "false") + "}";
    runTest(smiles, fname, json);

    SECTION("set embedForceField") {
      DGeomHelpers::EmbedParameters params;
      std::string json = R"JSON({"embedForceField":"UFF"})JSON";
      DGeomHelpers::updateEmbedParametersFromJSON(params, json);
      CHECK(params.embedForceField == DGeomHelpers::EmbedFF::UFF);

      json = R"JSON({"embedForceField":"MMFF"})JSON";
      DGeomHelpers::updateEmbedParametersFromJSON(params, json);
      CHECK(params.embedForceField == DGeomHelpers::EmbedFF::MMFF);

      json = R"JSON({"embedForceField":"FAULTYFF"})JSON";
      DGeomHelpers::updateEmbedParametersFromJSON(params, json);
      CHECK(params.embedForceField == DGeomHelpers::EmbedFF::UFF);
    }
  }
}

TEST_CASE("EmbedParameters to JSON") {
  SECTION("No map") {
    auto ps = DGeomHelpers::KDG;
    auto json = DGeomHelpers::embedParametersToJSON(ps);
    std::string goal =
        R"JSON({"basinThresh":"5","boundsMatForceScaling":"1","boxSizeMult":"2","clearConfs":"true","embedForceField":"UFF","embedFragmentsSeparately":"true","enableSequentialRandomSeeds":"false","enforceChirality":"true","ETversion":"1","forceTransAmides":"true","ignoreSmoothingFailures":"false","maxIterations":"0","numThreads":"1","numZeroFail":"1","onlyHeavyAtomsForRMS":"true","optimizerForceTol":"0.001","pruneRmsThresh":"-1","randNegEig":"true","randomSeed":"-1","symmetrizeConjugatedTerminalGroupsForPruning":"true","timeout":"0","trackFailures":"false","useBasicKnowledge":"true","useExpTorsionAnglePrefs":"false","useLegacyImplementation":"true","useMacrocycle14config":"false","useMacrocycleTorsions":"false","useRandomCoords":"false","useSmallRingTorsions":"false","useSymmetryForPruning":"true","verbose":"false","onlyInitialEmbedding":"false","initialEmbeddingMode":"DG_EMBEDDING"})JSON";
    CHECK(json == goal);
  }
  SECTION("With CoordMap") {
    auto ps = DGeomHelpers::KDG;
    auto p = RDGeom::Point3D(1.1, 2.2, 3.3);
    auto coordMap = new std::map<int, RDGeom::Point3D>();
    coordMap->insert({3, p});
    ps.coordMap = coordMap;
    auto json = DGeomHelpers::embedParametersToJSON(ps);
    std::string goal =
        R"JSON({"basinThresh":"5","boundsMatForceScaling":"1","boxSizeMult":"2","clearConfs":"true","embedForceField":"UFF","embedFragmentsSeparately":"true","enableSequentialRandomSeeds":"false","enforceChirality":"true","ETversion":"1","forceTransAmides":"true","ignoreSmoothingFailures":"false","maxIterations":"0","numThreads":"1","numZeroFail":"1","onlyHeavyAtomsForRMS":"true","optimizerForceTol":"0.001","pruneRmsThresh":"-1","randNegEig":"true","randomSeed":"-1","symmetrizeConjugatedTerminalGroupsForPruning":"true","timeout":"0","trackFailures":"false","useBasicKnowledge":"true","useExpTorsionAnglePrefs":"false","useLegacyImplementation":"true","useMacrocycle14config":"false","useMacrocycleTorsions":"false","useRandomCoords":"false","useSmallRingTorsions":"false","useSymmetryForPruning":"true","verbose":"false","onlyInitialEmbedding":"false","initialEmbeddingMode":"DG_EMBEDDING","coordMap":{"3":["1.100000","2.200000","3.300000"]}})JSON";
    CHECK(json == goal);
    delete coordMap;
  }
  SECTION("With BoundsMat") {
    auto ps = DGeomHelpers::KDG;
    auto mol = "O"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DistGeom::BoundsMatPtr mat(new DistGeom::BoundsMatrix(3));
    DGeomHelpers::initBoundsMat(mat);
    bool set15bounds = true;
    bool scaleVDW = false;
    bool useMacrocycle14config = false;
    DGeomHelpers::setTopolBounds(*mol, mat, set15bounds, scaleVDW,
                                 useMacrocycle14config);
    ps.boundsMat = mat;
    auto json = DGeomHelpers::embedParametersToJSON(ps);
    std::string goal =
        R"JSON({"basinThresh":"5","boundsMatForceScaling":"1","boxSizeMult":"2","clearConfs":"true","embedForceField":"UFF","embedFragmentsSeparately":"true","enableSequentialRandomSeeds":"false","enforceChirality":"true","ETversion":"1","forceTransAmides":"true","ignoreSmoothingFailures":"false","maxIterations":"0","numThreads":"1","numZeroFail":"1","onlyHeavyAtomsForRMS":"true","optimizerForceTol":"0.001","pruneRmsThresh":"-1","randNegEig":"true","randomSeed":"-1","symmetrizeConjugatedTerminalGroupsForPruning":"true","timeout":"0","trackFailures":"false","useBasicKnowledge":"true","useExpTorsionAnglePrefs":"false","useLegacyImplementation":"true","useMacrocycle14config":"false","useMacrocycleTorsions":"false","useRandomCoords":"false","useSmallRingTorsions":"false","useSymmetryForPruning":"true","verbose":"false","onlyInitialEmbedding":"false","initialEmbeddingMode":"DG_EMBEDDING","boundsMatrix":[["0","1.0002542040013616","1.0002542040013616"],["0.98025420400136154","0","1.6536523290585412"],["0.98025420400136154","1.5809872790648758","0"]]})JSON";
    CHECK(json == goal);
  }
  SECTION("Round trip") {
    auto ps = DGeomHelpers::ETKDGv3;
    auto json = DGeomHelpers::embedParametersToJSON(ps);
    auto ps2 = DGeomHelpers::EmbedParameters();
    DGeomHelpers::updateEmbedParametersFromJSON(ps2, json);
    auto json2 = DGeomHelpers::embedParametersToJSON(ps2);
    CHECK(json == json2);
  }
  SECTION("EmbedForceField") {
    auto ps = DGeomHelpers::ETKDGv3;
    auto json = DGeomHelpers::embedParametersToJSON(ps);
    CHECK_THAT(
        json, Catch::Matchers::ContainsSubstring(R"("embedForceField":"UFF")"));

    ps.embedForceField = DGeomHelpers::EmbedFF::MMFF;
    json = DGeomHelpers::embedParametersToJSON(ps);
    CHECK_THAT(json, Catch::Matchers::ContainsSubstring(
                         R"("embedForceField":"MMFF")"));
  }
}

TEST_CASE(
    "github #4346: Specified cis/trans stereo being ignored during "
    "conformation generation in macrocycles") {
  auto useLegacy = GENERATE(true, false);
  UseLegacyStereoPerceptionFixture fx(useLegacy);
  CAPTURE(useLegacy);
  SECTION("basics 1") {
    auto m1 = "C1C/C=C/CCCCCCCC1"_smiles;
    REQUIRE(m1);
    if (useLegacy) {
      CHECK(m1->getBondBetweenAtoms(2, 3)->getStereo() ==
            Bond::BondStereo::STEREOE);
    } else {
      CHECK(m1->getBondBetweenAtoms(2, 3)->getStereo() ==
            Bond::BondStereo::STEREOTRANS);
    }
    MolOps::addHs(*m1);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters params = DGeomHelpers::KDG;
    params.randomSeed = 0xf00d;
    params.useLegacyImplementation = legacyETKDG;
    CHECK(DGeomHelpers::EmbedMolecule(*m1, params) != -1);
    MolOps::assignStereochemistryFrom3D(*m1);
    if (useLegacy) {
      CHECK(m1->getBondBetweenAtoms(2, 3)->getStereo() ==
            Bond::BondStereo::STEREOE);
    } else {
      CHECK(m1->getBondBetweenAtoms(2, 3)->getStereo() ==
            Bond::BondStereo::STEREOTRANS);
    }
  }
  SECTION("basics 2") {
    auto m1 = "C1C/C=C\\CCCCCCCC1"_smiles;
    REQUIRE(m1);
    if (useLegacy) {
      CHECK(m1->getBondBetweenAtoms(2, 3)->getStereo() ==
            Bond::BondStereo::STEREOZ);
    } else {
      CHECK(m1->getBondBetweenAtoms(2, 3)->getStereo() ==
            Bond::BondStereo::STEREOCIS);
    }
    MolOps::addHs(*m1);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters params = DGeomHelpers::KDG;
    params.randomSeed = 0xf00d;
    params.useLegacyImplementation = legacyETKDG;
    CHECK(DGeomHelpers::EmbedMolecule(*m1, params) != -1);
    MolOps::assignStereochemistryFrom3D(*m1);
    if (useLegacy) {
      CHECK(m1->getBondBetweenAtoms(2, 3)->getStereo() ==
            Bond::BondStereo::STEREOZ);
    } else {
      CHECK(m1->getBondBetweenAtoms(2, 3)->getStereo() ==
            Bond::BondStereo::STEREOCIS);
    }
  }
}
TEST_CASE("nontetrahedral stereo", "[nontetrahedral]") {
  SECTION("bounds matrix basics") {
    {
      auto m = "Cl[Pt@SP1]([35Cl])([36Cl])[37Cl]"_smiles;
      REQUIRE(m);
      CHECK(Chirality::getChiralAcrossAtom(m->getAtomWithIdx(1),
                                           m->getAtomWithIdx(0))
                ->getIdx() == 3);
      CHECK(Chirality::getChiralAcrossAtom(m->getAtomWithIdx(1),
                                           m->getAtomWithIdx(2))
                ->getIdx() == 4);
      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(0), m->getAtomWithIdx(3)),
          Catch::Matchers::WithinAbs(180, 0.001));

      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(0), m->getAtomWithIdx(2)),
          Catch::Matchers::WithinAbs(90, 0.001));

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*m, bm);
      // std::cerr << *bm << std::endl;
      CHECK(bm->getLowerBound(0, 3) - bm->getLowerBound(0, 2) > 1.0);
      CHECK(bm->getUpperBound(0, 3) - bm->getUpperBound(0, 2) > 1.0);
    }

    {
      // Cl[Pt@SP1]([35Cl])([36Cl])* => Cl[Pt@SP3](*)([35Cl])[36Cl]
      auto m = "Cl[Pt@SP3]([35Cl])[36Cl]"_smiles;
      REQUIRE(m);
      CHECK(Chirality::getChiralAcrossAtom(m->getAtomWithIdx(1),
                                           m->getAtomWithIdx(0))
                ->getIdx() == 3);
      CHECK(!Chirality::getChiralAcrossAtom(m->getAtomWithIdx(1),
                                            m->getAtomWithIdx(2)));
      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(0), m->getAtomWithIdx(3)),
          Catch::Matchers::WithinAbs(180, 0.001));

      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(0), m->getAtomWithIdx(2)),
          Catch::Matchers::WithinAbs(90, 0.001));

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*m, bm);
      // std::cerr << *bm << std::endl;
      CHECK(bm->getLowerBound(0, 3) - bm->getLowerBound(0, 2) > 1.0);
      CHECK(bm->getUpperBound(0, 3) - bm->getUpperBound(0, 2) > 1.0);
    }

    {
      // note that things aren't quite as nice here since we don't actually
      // have TBP UFF parameters
      auto m = "Cl[Pt@TB1]([35Cl])([36Cl])([37Cl])[38Cl]"_smiles;
      REQUIRE(m);
      CHECK(Chirality::getChiralAcrossAtom(m->getAtomWithIdx(1),
                                           m->getAtomWithIdx(0))
                ->getIdx() == 5);
      CHECK(!Chirality::getChiralAcrossAtom(m->getAtomWithIdx(1),
                                            m->getAtomWithIdx(2)));
      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(0), m->getAtomWithIdx(5)),
          Catch::Matchers::WithinAbs(180, 0.001));

      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(0), m->getAtomWithIdx(2)),
          Catch::Matchers::WithinAbs(90, 0.001));
      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(3), m->getAtomWithIdx(2)),
          Catch::Matchers::WithinAbs(120, 0.001));

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*m, bm);
      CHECK(bm->getLowerBound(0, 5) - bm->getLowerBound(0, 2) > 0.5);
      CHECK(bm->getUpperBound(0, 5) - bm->getUpperBound(0, 2) > 0.5);
      CHECK(bm->getLowerBound(0, 5) - bm->getLowerBound(2, 3) > 0.5);
      CHECK(bm->getUpperBound(0, 5) - bm->getUpperBound(2, 3) > 0.5);
      CHECK(bm->getLowerBound(2, 3) - bm->getLowerBound(0, 2) > 0.5);
      CHECK(bm->getUpperBound(2, 3) - bm->getUpperBound(0, 2) > 0.5);
    }
    {
      auto m = "Cl[Th@OH1]([35Cl])([36Cl])([37Cl])([38Cl])[39Cl]"_smiles;
      REQUIRE(m);
      CHECK(Chirality::getChiralAcrossAtom(m->getAtomWithIdx(1),
                                           m->getAtomWithIdx(0))
                ->getIdx() == 6);
      CHECK(Chirality::getChiralAcrossAtom(m->getAtomWithIdx(1),
                                           m->getAtomWithIdx(2))
                ->getIdx() == 4);
      CHECK(Chirality::getChiralAcrossAtom(m->getAtomWithIdx(1),
                                           m->getAtomWithIdx(3))
                ->getIdx() == 5);

      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(0), m->getAtomWithIdx(6)),
          Catch::Matchers::WithinAbs(180, 0.001));

      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(0), m->getAtomWithIdx(2)),
          Catch::Matchers::WithinAbs(90, 0.001));
      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(4), m->getAtomWithIdx(2)),
          Catch::Matchers::WithinAbs(180, 0.001));
      CHECK_THAT(
          Chirality::getIdealAngleBetweenLigands(
              m->getAtomWithIdx(1), m->getAtomWithIdx(3), m->getAtomWithIdx(2)),
          Catch::Matchers::WithinAbs(90, 0.001));

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*m, bm);
      CHECK(bm->getLowerBound(0, 6) - bm->getLowerBound(0, 2) > 0.5);
      CHECK(bm->getUpperBound(0, 6) - bm->getUpperBound(0, 3) > 0.5);
      CHECK(bm->getLowerBound(0, 6) - bm->getLowerBound(2, 3) > 0.5);
      CHECK(bm->getUpperBound(0, 6) - bm->getUpperBound(2, 4) < 0.01);
      CHECK(bm->getLowerBound(2, 4) - bm->getLowerBound(2, 3) > 0.5);
    }
  }
#if 1
  SECTION("Embedding") {
    const bool legacyETKDG = GENERATE(true, false);
    {
      auto m = "Cl[Pt@SP1](<-N)(<-N)[Cl]"_smiles;
      REQUIRE(m);
      m->setProp("_Name", "cis platin");
      MolOps::addHs(*m);
      auto ps = DGeomHelpers::EmbedParameters{
          .randomSeed = 0xf00d, .useLegacyImplementation = legacyETKDG};
      CHECK(DGeomHelpers::EmbedMolecule(*m, ps) == 0);
      auto mb = MolToV3KMolBlock(*m);
      // std::cerr << mb << std::endl;
      std::unique_ptr<RWMol> m2(MolBlockToMol(mb));
      MolOps::assignStereochemistryFrom3D(*m2);
      CHECK(m2->getAtomWithIdx(1)->getChiralTag() ==
            Atom::ChiralType::CHI_SQUAREPLANAR);
      unsigned int perm = 100;
      CHECK(m2->getAtomWithIdx(1)->getPropIfPresent(
          common_properties::_chiralPermutation, perm));
      CHECK(perm == 1);
    }
    {
      auto m = "Cl[Pt@SP3](<-N)(<-N)[Cl]"_smiles;
      REQUIRE(m);
      m->setProp("_Name", "trans platin");
      MolOps::addHs(*m);
      auto ps = DGeomHelpers::EmbedParameters{
          .randomSeed = 0xf00d, .useLegacyImplementation = legacyETKDG};
      CHECK(DGeomHelpers::EmbedMolecule(*m, ps) == 0);
      auto mb = MolToV3KMolBlock(*m);
      // std::cerr << mb << std::endl;
      std::unique_ptr<RWMol> m2(MolBlockToMol(mb));
      MolOps::assignStereochemistryFrom3D(*m2);
      CHECK(m2->getAtomWithIdx(1)->getChiralTag() ==
            Atom::ChiralType::CHI_SQUAREPLANAR);
      unsigned int perm = 100;
      CHECK(m2->getAtomWithIdx(1)->getPropIfPresent(
          common_properties::_chiralPermutation, perm));
      CHECK(perm == 3);
    }
  }
#endif
}

TEST_CASE("problems with bounds matrix smoothing and aromatic sulfur") {
  SECTION("basics") {
    auto core = R"CTAB(test structure - renumbered
     RDKit          3D

  7  7  0  0  0  0  0  0  0  0999 V2000
   48.6842  -14.8137    0.1450 C   0  0  0  0  0  0  0  0  0  0  0  0
   48.0829  -13.5569    0.6868 C   0  0  0  0  0  0  0  0  0  0  0  0
   48.0162  -12.0909   -0.1327 S   0  0  0  0  0  0  0  0  0  0  0  0
   47.1565  -11.3203    1.0899 C   0  0  0  0  0  0  0  0  0  0  0  0
   46.9350  -12.2470    2.1088 C   0  0  0  0  0  0  0  0  0  0  0  0
   46.1942  -11.9293    3.3432 C   0  0  0  0  0  0  0  0  0  0  0  0
   47.4440  -13.4879    1.8745 N   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  7  2  0
  2  3  1  0
  7  5  1  0
  5  4  2  0
  5  6  1  0
  4  3  1  0
M  END)CTAB"_ctab;
    REQUIRE(core);
    auto thiaz = "Cc1scc(C)n1"_smiles;
    REQUIRE(thiaz);
    MolOps::addHs(*thiaz);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    const auto conf = core->getConformer();
    std::map<int, RDGeom::Point3D> cmap;
    for (unsigned i = 0; i < core->getNumAtoms(); ++i) {
      cmap[i] = conf.getAtomPos(i);
    }
    ps.coordMap = &cmap;
    ps.randomSeed = 0xf00d;
    ps.useLegacyImplementation = legacyETKDG;
    auto cid = DGeomHelpers::EmbedMolecule(*thiaz, ps);
    CHECK(cid >= 0);
  }
  SECTION("bulk") {
    // run a bunch of molecules with S-containing aromatic heterocycles
    std::vector<std::string> smileses = {
        "[O-][S+](c1ccccn1)c1cncs1",
        "Cn1cccc1C(=O)Nc1nccs1",
        "Cc1csc(=N)n1-c1ccc(Cl)cc1",
        "Nc1ncc([S+]([O-])c2ncccn2)s1",
        "CCCN1CCC=C(c2csc(N)n2)C1",
        "CNc1ncc([S+]([O-])c2ccccn2)s1",
        "Cn1nnnc1SCc1nc2ccccc2s1",
        "CCCC(C(=O)Nc1nccs1)c1ccccc1",
        "Cc1ccc(NC(=O)c2sc(Cl)nc2C)c(C)c1",
        "CCc1nc(-c2ccc(Cl)cc2)sc1C(=O)OC",
        "Cc1nc(CNS(=O)(=O)c2ccc(Cl)cc2)cs1",
        "Cc1ccc2sc(C)[n+](CCC(C)S(=O)(=O)[O-])c2c1",
        "Nc1nc2c(s1)-c1ccccc1Sc1ccccc1-2",
        "COc1ccccc1OCC(=O)Nc1nc(C)c(C)s1",
        "COc1ccc(NC(=O)Nc2sc(=S)n(C)c2C)cc1",
        "C=CCNc1nc(-c2c[nH]c3c(CC)cccc23)cs1",
    };
    auto patt = "[s]1*c[!#6]c1"_smarts;
    REQUIRE(patt);
    for (const auto &smi : smileses) {
      INFO(smi);
      std::unique_ptr<RWMol> mol{SmilesToMol(smi)};
      REQUIRE(mol);
      MolOps::addHs(*mol);
      const bool legacyETKDG = GENERATE(true, false);
      DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
      ps.randomSeed = 0xf00d;
      ps.useLegacyImplementation = legacyETKDG;
      auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
      REQUIRE(cid >= 0);
      UFF::UFFOptimizeMolecule(*mol);

      auto match = SubstructMatch(*mol, *patt);
      REQUIRE(match.size() >= 1);

      const auto conf = mol->getConformer();
      std::map<int, RDGeom::Point3D> cmap;
      for (auto &mi : match[0]) {
        cmap[mi.second] = conf.getAtomPos(mi.second);
      }
      ps.coordMap = &cmap;
      auto cid2 = DGeomHelpers::EmbedMolecule(*mol, ps);
      CHECK(cid2 >= 0);
    }
  }
  SECTION("phosphorous") {
    std::vector<std::string> smileses = {
        "CCOC(=O)c1pc(P(Cl)Cl)c2n1[C@@H](C)C(=O)Nc1ccc(C)cc1-2",
        "N(c1c(O)ccc2c(P(Cl)Cl)pc(C(=O)O)n12)[N+](=O)[O-]",
    };
    auto patt = "[p]1*c[!#6]c1"_smarts;
    REQUIRE(patt);
    for (const auto &smi : smileses) {
      INFO(smi);
      std::unique_ptr<RWMol> mol{SmilesToMol(smi)};
      REQUIRE(mol);
      MolOps::addHs(*mol);
      const bool legacyETKDG = GENERATE(true, false);
      DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
      ps.randomSeed = 0xf00d;
      ps.useLegacyImplementation = legacyETKDG;
      auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
      REQUIRE(cid >= 0);
      UFF::UFFOptimizeMolecule(*mol);

      auto match = SubstructMatch(*mol, *patt);
      REQUIRE(match.size() >= 1);

      const auto conf = mol->getConformer();
      std::map<int, RDGeom::Point3D> cmap;
      for (auto &mi : match[0]) {
        cmap[mi.second] = conf.getAtomPos(mi.second);
      }
      ps.coordMap = &cmap;
      auto cid2 = DGeomHelpers::EmbedMolecule(*mol, ps);
      CHECK(cid2 >= 0);
    }
  }
}

TEST_CASE("double bond stereo not honored in conformer generator") {
  SECTION("mol 1 basics") {
    // this test used to fail
    // from the platinum set
    auto m = "O=C1OCC/C=C/CC/C=C/C(=N/OCC(=O)N2CCCCC2)Cc2cc(O)cc(O)c21"_smiles;
    REQUIRE(m);
    RWMol cp(*m);
    MolOps::addHs(cp);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0xf00d + 81;
    ps.useLegacyImplementation = legacyETKDG;
    auto cid = DGeomHelpers::EmbedMolecule(cp, ps);
    REQUIRE(cid >= 0);
    MolOps::assignStereochemistryFrom3D(cp);
    // std::cerr << MolToMolBlock(cp) << std::endl;
    for (const auto bnd : cp.bonds()) {
      if (bnd->getBondType() == Bond::BondType::DOUBLE) {
        INFO(bnd->getIdx());
        CHECK(bnd->getStereo() ==
              m->getBondWithIdx(bnd->getIdx())->getStereo());
      }
    }
  }
  SECTION("mol 1 multiple loops") {
    // from the platinum set
    auto m = "O=C1OCC/C=C/CC/C=C/C(=N/OCC(=O)N2CCCCC2)Cc2cc(O)cc(O)c21"_smiles;
    REQUIRE(m);
    RWMol cp(*m);
    MolOps::addHs(cp);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.useLegacyImplementation = legacyETKDG;
    for (unsigned int iter = 0; iter < 10; ++iter) {
      RWMol lcp(cp);
      ps.randomSeed = 0xf00d + iter;
      auto cid = DGeomHelpers::EmbedMolecule(lcp, ps);
      REQUIRE(cid >= 0);
      MolOps::assignStereochemistryFrom3D(lcp);
      // std::cerr << MolToMolBlock(cp) << std::endl;
      for (const auto bnd : lcp.bonds()) {
        if (bnd->getBondType() == Bond::BondType::DOUBLE) {
          INFO(iter);
          CHECK(bnd->getStereo() ==
                m->getBondWithIdx(bnd->getIdx())->getStereo());
        }
      }
    }
  }

  SECTION("github #5913") {
    auto m = "[H]/C(F)=C([H])\\C([H])=C(/[H])Br"_smiles;
    REQUIRE(m);

    RWMol cp(*m);
    MolOps::addHs(cp);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.useLegacyImplementation = legacyETKDG;
    for (unsigned int iter = 0; iter < 50; ++iter) {
      RWMol lcp(cp);
      ps.randomSeed = 0 + iter;
      auto cid = DGeomHelpers::EmbedMolecule(lcp, ps);
      REQUIRE(cid >= 0);
      MolOps::assignStereochemistryFrom3D(lcp);
      // std::cerr << MolToMolBlock(cp) << std::endl;
      for (const auto bnd : lcp.bonds()) {
        if (bnd->getBondType() == Bond::BondType::DOUBLE) {
          INFO(iter);
          CHECK(bnd->getStereo() ==
                m->getBondWithIdx(bnd->getIdx())->getStereo());
        }
      }
    }
  }

  SECTION("github #5283") {
    UseLegacyStereoPerceptionFixture useLegacy(false);
    auto m =
        "Cc3nn(CC(=O)N2CCN(c1ccccc1)CC2)c(C)c3/N=N\\c6ccc(CNC(=O)CCC(=O)Nc4cccc5C(=O)NCc45)cc6"_smiles;
    REQUIRE(m);
    RWMol cp(*m);
    MolOps::addHs(cp);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.enforceChirality = true;
    ps.useLegacyImplementation = legacyETKDG;
    for (unsigned int iter = 0; iter < 10; ++iter) {
      INFO(iter);
      RWMol lcp(cp);
      ps.randomSeed = 140 + iter;
      auto cid = DGeomHelpers::EmbedMolecule(lcp, ps);
      REQUIRE(cid >= 0);
      MolOps::assignStereochemistryFrom3D(lcp, cid, true);
      auto bnd = lcp.getBondBetweenAtoms(22, 23);
      REQUIRE(bnd);
      REQUIRE(bnd->getBondType() == Bond::BondType::DOUBLE);
      CHECK(bnd->getStereo() == m->getBondWithIdx(bnd->getIdx())->getStereo());
    }
  }
}

TEST_CASE("tracking failure causes") {
  SECTION("basics") {
    auto mol =
        "C=CC1=C(N)Oc2cc1c(-c1cc(C(C)O)cc(=O)cc1C1NCC(=O)N1)c(OC)c2OC"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.trackFailures = true;
    ps.maxIterations = 2;
    ps.randomSeed = 42;
    auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(cid < 0);
    CHECK(ps.failures[DGeomHelpers::EmbedFailureCauses::INITIAL_COORDS] > 0);
    CHECK(ps.failures[DGeomHelpers::EmbedFailureCauses::ETK_MINIMIZATION] > 0);
    auto fail_cp = ps.failures;
    // make sure we reset the counts each time
    cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(ps.failures == fail_cp);
  }
  SECTION("chirality") {
    std::string rdbase = getenv("RDBASE");
    std::string fname =
        rdbase +
        "/Code/GraphMol/DistGeomHelpers/test_data/chirality_failure_test.mol";
    std::unique_ptr<RWMol> mol{MolFileToMol(fname, true, false)};
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0xf00d;
    ps.trackFailures = true;
    ps.maxIterations = 50;
    auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(cid < 0);
    CHECK(ps.failures[DGeomHelpers::EmbedFailureCauses::INITIAL_COORDS] > 3);
    CHECK(ps.failures[DGeomHelpers::EmbedFailureCauses::FINAL_CHIRAL_BOUNDS] ==
          0);  // we do not have final chiral bound failures here
  }
  SECTION("basicsAIO") {
    auto mol =
        "C=CC1=C(N)Oc2cc1c(-c1cc(C(C)O)cc(=O)cc1C1NCC(=O)N1)c(OC)c2OC"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.trackFailures = true;
    ps.maxIterations = 50;
    ps.randomSeed = 42;
    ps.useLegacyImplementation = false;
    auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(cid < 0);
    CHECK(ps.failures[DGeomHelpers::EmbedFailureCauses::INITIAL_COORDS] == 17);
    CHECK(ps.failures[DGeomHelpers::EmbedFailureCauses::KTERM_VIOLATION] == 0);
    auto fail_cp = ps.failures;
    // make sure we reset the counts each time
    cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(ps.failures == fail_cp);
  }
  SECTION("chiralityAIO") {
    std::string rdbase = getenv("RDBASE");
    std::string fname =
        rdbase +
        "/Code/GraphMol/DistGeomHelpers/test_data/chirality_failure_test.mol";
    std::unique_ptr<RWMol> mol{MolFileToMol(fname, true, false)};
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0xf00d;
    ps.trackFailures = true;
    ps.maxIterations = 50;
    ps.useLegacyImplementation = false;
    auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(cid < 0);
    CHECK(ps.failures[DGeomHelpers::EmbedFailureCauses::INITIAL_COORDS] == 4);
    CHECK(ps.failures[DGeomHelpers::EmbedFailureCauses::MINIMIZATION] == 46);
  }

#ifdef RDK_TEST_MULTITHREADED
  SECTION("multithreaded") {
    auto mol =
        "C=CC1=C(N)Oc2cc1c(-c1cc(C(C)O)cc(=O)cc1C1NCC(=O)N1)c(OC)c2OC"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.trackFailures = true;
    ps.maxIterations = 10;
    ps.randomSeed = 42;
    ps.useLegacyImplementation = legacyETKDG;
    auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, 20, ps);

    DGeomHelpers::EmbedParameters ps2 = ps;
    ps2.numThreads = 4;

    auto cids2 = DGeomHelpers::EmbedMultipleConfs(*mol, 20, ps2);
    CHECK(cids2 == cids);

    CHECK(ps.failures == ps2.failures);
  }
#endif
}

TEST_CASE("Github #5883: confgen failing for chiral N in a three ring") {
  auto runTest = [](const std::string &smiles) {
    auto mol = v2::SmilesParse::MolFromSmiles(smiles);
    REQUIRE(mol);
    MolOps::addHs(*mol);
    mol->getAtomWithIdx(1)->setChiralTag(Atom::ChiralType::CHI_TETRAHEDRAL_CCW);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 42;
    ps.maxIterations = 1;
    ps.useLegacyImplementation = legacyETKDG;
    auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(cid >= 0);
  };
  SECTION("basics1") {
    auto smiles = "N1[C@H-]C1";
    runTest(smiles);
  }
  SECTION("basics2") {
    auto smiles = "N1[N@H]C1";
    runTest(smiles);
  }
  SECTION("no ring") {
    auto smiles = "N[C@H-]C";
    runTest(smiles);
  }
}

TEST_CASE("Github #6365: cannot generate conformers for PF6- or SF6") {
  SECTION("basics") {
    std::vector<std::string> smileses = {"S(F)(F)(F)(F)(F)F",
                                         "[P-](F)(F)(F)(F)(F)F"};
    for (const auto &smi : smileses) {
      std::unique_ptr<RWMol> mol{SmilesToMol(smi)};
      REQUIRE(mol);
      const bool legacyETKDG = GENERATE(true, false);
      DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
      ps.randomSeed = 42;
      ps.useRandomCoords = true;
      ps.useLegacyImplementation = legacyETKDG;
      auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
      CHECK(cid >= 0);
    }
  }
}

TEST_CASE("Sequential random seeds") {
  SECTION("basics") {
    auto mol = "CCCCCCCCCCCC"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);

    RWMol mol2(*mol);

    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.enableSequentialRandomSeeds = true;
    ps.useRandomCoords = true;
    ps.useLegacyImplementation = legacyETKDG;
    ps.randomSeed = 0xf00d;
    auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, 10, ps);
    CHECK(cids.size() == 10);
    ps.randomSeed = 0xf00d + 5;
    auto cids2 = DGeomHelpers::EmbedMultipleConfs(mol2, 5, ps);
    CHECK(cids2.size() == 5);

    compareConfs(mol.get(), &mol2, 5, 0);
  }
}

TEST_CASE("Macrocycle bounds matrix") {
  SECTION("basics") {
    auto mol = "C1/C=C/C=C/CCCCCCCCC1"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);

    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

    bool set15bounds = true;
    bool scaleVDW = false;
    bool useMacrocycle14config = true;
    DGeomHelpers::setTopolBounds(*mol, bm, set15bounds, scaleVDW,
                                 useMacrocycle14config);
    CHECK(bm->getLowerBound(1, 18) > 2.55);
    CHECK(bm->getLowerBound(1, 18) < 2.7);
    CHECK(bm->getLowerBound(4, 17) > 2.55);
    CHECK(bm->getLowerBound(4, 17) < 2.7);

    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0;
    ps.useLegacyImplementation = legacyETKDG;

    auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(cid >= 0);
    const auto conf = mol->getConformer(cid);
    RDGeom::Point3D pos_1 = conf.getAtomPos(1);
    RDGeom::Point3D pos_4 = conf.getAtomPos(4);
    CHECK((pos_1 - pos_4).length() < bm->getUpperBound(1, 4));
    CHECK((pos_1 - pos_4).length() > bm->getLowerBound(1, 4));
  }
}

TEST_CASE("atropisomers and embedding") {
  SECTION("basics") {
    auto mol =
        "Cc1cccc(O)c1-c1c(N)cccc1Cl |(-8.88571,2.09707,;-8.17143,3.33425,;-6.74286,3.33425,;-6.02857,4.57143,;-6.74286,5.80861,;-8.17143,5.80861,;-8.88571,7.04579,;-8.88571,4.57143,;-10.3143,4.57143,;-11.0286,5.80861,;-10.3143,7.04579,;-12.4571,5.80861,;-13.1714,4.57143,;-12.4571,3.33425,;-11.0286,3.33425,;-10.3143,2.09707,),wU:8.15|"_smiles;
    REQUIRE(mol);
    REQUIRE(mol->getBondWithIdx(7)->getBondType() == Bond::BondType::SINGLE);
    REQUIRE(mol->getBondWithIdx(7)->getStereo() ==
            Bond::BondStereo::STEREOATROPCCW);
    MolOps::addHs(*mol);
    // mol->debugMol(std::cerr);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0xf00d;
    const bool legacyETKDG = GENERATE(true, false);
    ps.useLegacyImplementation = legacyETKDG;
    {
      auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
      REQUIRE(cid >= 0);
      const auto conf = mol->getConformer(cid);

      Atropisomers::AtropAtomAndBondVec abvs[2];
      REQUIRE(Atropisomers::getAtropisomerAtomsAndBonds(mol->getBondWithIdx(7),
                                                        abvs, *mol));
      auto pos_1 = conf.getAtomPos(7);
      auto pos_2 = conf.getAtomPos(8);
      auto pos_3 = conf.getAtomPos(1);
      auto pos_4 = conf.getAtomPos(9);
      auto v2 = pos_2 - pos_1;
      auto v3 = pos_3 - pos_1;
      auto v4 = pos_4 - pos_1;
      auto chiralVol = v3.crossProduct(v4).dotProduct(v2);
      CHECK(chiralVol < 0);
    }
    {
      RWMol mol2(*mol);
      mol2.getBondWithIdx(7)->setStereo(Bond::BondStereo::STEREOATROPCW);

      auto cid = DGeomHelpers::EmbedMolecule(mol2, ps);
      REQUIRE(cid >= 0);
      const auto conf = mol2.getConformer(cid);

      Atropisomers::AtropAtomAndBondVec abvs[2];
      REQUIRE(Atropisomers::getAtropisomerAtomsAndBonds(mol2.getBondWithIdx(7),
                                                        abvs, mol2));
      auto pos_1 = conf.getAtomPos(7);
      auto pos_2 = conf.getAtomPos(8);
      auto pos_3 = conf.getAtomPos(1);
      auto pos_4 = conf.getAtomPos(9);
      auto v2 = pos_2 - pos_1;
      auto v3 = pos_3 - pos_1;
      auto v4 = pos_4 - pos_1;
      auto chiralVol = v3.crossProduct(v4).dotProduct(v2);
      CHECK(chiralVol > 0);
    }
  }
}

TEST_CASE("atropisomers bulk") {
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/DistGeomHelpers/test_data/atropisomers.sdf";
  SDMolSupplier sdsup(fname);

  const bool legacyETKDG = GENERATE(true, false);
  auto params = DGeomHelpers::ETKDGv3;
  params.randomSeed = 0xf00d + 1;
  params.useLegacyImplementation = legacyETKDG;

  for (auto i = 0u; i < sdsup.length(); ++i) {
    std::unique_ptr<RWMol> mol(static_cast<RWMol *>(sdsup[i]));
    REQUIRE(mol);
    auto bondIdx = mol->getProp<unsigned int>("atrop bond");
    REQUIRE((mol->getBondWithIdx(bondIdx)->getStereo() ==
                 Bond::BondStereo::STEREOATROPCCW ||
             mol->getBondWithIdx(bondIdx)->getStereo() ==
                 Bond::BondStereo::STEREOATROPCW));
    auto atropInfo = mol->getProp<std::string>("atrop volume");
    std::vector<std::string> tokens;
    boost::split(tokens, atropInfo, boost::is_any_of(" \t"));
    REQUIRE(tokens.size() == 5);
    std::vector<unsigned int> atropAtoms(4);
    for (auto j = 0u; j < 4u; ++j) {
      atropAtoms[j] = std::stol(tokens[j]);
    }
    int vol = std::stol(tokens[4]);

    MolOps::addHs(*mol);
    unsigned int nconfs = 20;
    {
      auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, nconfs, params);
      CHECK(cids.size() == nconfs);
      for (auto cid : cids) {
        const auto conf = mol->getConformer(cid);
        std::vector<RDGeom::Point3D> pts;
        for (auto idx : atropAtoms) {
          pts.push_back(conf.getAtomPos(idx));
        }
        auto v2 = pts[1] - pts[0];
        auto v3 = pts[2] - pts[0];
        auto v4 = pts[3] - pts[0];
        auto chiralVol = v3.crossProduct(v4).dotProduct(v2);
        INFO(cid << MolToV3KMolBlock(*mol, true, cid));
        CHECK(chiralVol * vol > 0);
        CHECK(fabs(chiralVol) > 0.3);
      }
    }  // now swap the stereo and see if it still works
    mol->getBondWithIdx(bondIdx)->setStereo(
        mol->getBondWithIdx(bondIdx)->getStereo() ==
                Bond::BondStereo::STEREOATROPCCW
            ? Bond::BondStereo::STEREOATROPCW
            : Bond::BondStereo::STEREOATROPCCW);
    {
      auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, nconfs, params);
      CHECK(cids.size() == nconfs);
      for (auto cid : cids) {
        const auto conf = mol->getConformer(cid);
        std::vector<RDGeom::Point3D> pts;
        for (auto idx : atropAtoms) {
          pts.push_back(conf.getAtomPos(idx));
        }
        auto v2 = pts[1] - pts[0];
        auto v3 = pts[2] - pts[0];
        auto v4 = pts[3] - pts[0];
        auto chiralVol = v3.crossProduct(v4).dotProduct(v2);
        INFO(cid << MolToV3KMolBlock(*mol, true, cid));
        CHECK(chiralVol * vol < 0);
        CHECK(fabs(chiralVol) > 0.36);
      }
    }
  }
}

TEST_CASE(
    "Github #7109: wrong stereochemistry in ring from stereospecific SMILES") {
  SECTION("basics") {
    auto m = "C1[C@H](C#CC#C)CC[C@H](C#CC#C)C1"_smiles;
    REQUIRE(m);
    MolOps::addHs(*m);
    REQUIRE(m->getAtomWithIdx(1)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);
    REQUIRE(m->getAtomWithIdx(8)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);

    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::KDG;
    ps.useLegacyImplementation = legacyETKDG;
    {  // this always worked
      ps.randomSeed = 0xC0FFEE;
      auto cid = DGeomHelpers::EmbedMolecule(*m, ps);
      CHECK(cid >= 0);
      MolOps::assignStereochemistryFrom3D(*m, cid);
      CHECK(m->getAtomWithIdx(1)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);
      CHECK(m->getAtomWithIdx(8)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);
    }
    {  // this failed
      ps.randomSeed = 0xC0FFEE + 123;
      auto cid = DGeomHelpers::EmbedMolecule(*m, ps);
      CHECK(cid >= 0);
      MolOps::assignStereochemistryFrom3D(*m, cid);
      CHECK(m->getAtomWithIdx(1)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);
      CHECK(m->getAtomWithIdx(8)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);
    }
  }
}

TEST_CASE("Github #7181: ET terms applied to constrained atoms") {
  SECTION("basics") {
    auto templ =
        "CNc1ccc(OC)cc1 |(-3.3363,0.129414,1.28582;-2.44714,-0.687978,0.507453;-1.11383,-0.29452,0.197587;-0.622766,0.911164,0.645083;0.652332,1.29026,0.350281;1.45603,0.462513,-0.400278;2.7718,0.891528,-0.684446;3.83908,0.0736652,-0.224516;0.984393,-0.734112,-0.850528;-0.300532,-1.12218,-0.556656)|"_smiles;
    REQUIRE(templ);
    auto mol = "COc1ccc(NC(C)C)cc1"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    auto matches = SubstructMatch(*mol, *templ);
    REQUIRE(matches.size() == 1);

    auto tconf = templ->getConformer();
    std::map<int, RDGeom::Point3D> cmap;
    for (auto [ti, mi] : matches[0]) {
      cmap[mi] = tconf.getAtomPos(ti);
    }

    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0xC0FFEE;
    ps.useRandomCoords = true;
    ps.coordMap = &cmap;
    ps.useLegacyImplementation = legacyETKDG;
    auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(cid >= 0);
    auto imatch = matches[0];
    for (auto &[ti, mi] : imatch) {
      std::swap(ti, mi);
    }
    auto rmsd = MolAlign::alignMol(*mol, *templ, cid, -1, &imatch);
    CHECK(rmsd < 0.2);
  }
}

TEST_CASE("terminal groups in pruning") {
  SECTION("basics") {
    std::vector<std::string> smiles = {"FCC(=O)O", "FCC(=O)[O-]",
                                       "FCC(=N)[NH-]", "FCS(=O)(=O)O",
                                       "FCP(=O)(O)O"};
    for (const auto &smi : smiles) {
      auto mol = v2::SmilesParse::MolFromSmiles(smi);
      REQUIRE(mol);
      MolOps::addHs(*mol);
      const bool legacyETKDG = GENERATE(true, false);
      DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
      ps.randomSeed = 0xc0ffee;
      ps.pruneRmsThresh = 0.5;
      ps.useLegacyImplementation = legacyETKDG;

      auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, 50, ps);
      CHECK(cids.size() >= 1);

      ps.symmetrizeConjugatedTerminalGroupsForPruning = false;
      cids = DGeomHelpers::EmbedMultipleConfs(*mol, 50, ps);
      CHECK(cids.size() >= 2);
    }
  }
}

TEST_CASE("github #7552") {
  const bool legacyETKDG = GENERATE(true, false);
  DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
  ps.randomSeed = 0xf00d;
  ps.useLegacyImplementation = legacyETKDG;
  SECTION("as reported") {
    auto mol = "O=CCC1OC2COC12"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    CHECK(DGeomHelpers::EmbedMolecule(*mol, ps) == 0);
  }
  SECTION("as reported, bulk") {
    std::vector<std::string> smileses{
        "O=CCC1OC2COC12",
        "O=C1OC2CCC12C#N",
        "CC1C2CC3OC2C13O",
        "CC12CC1C3(C)OCC23"
        "OC1C2C3C2N4C3CC14",
        "CC1OC12C3CC2(O)C3",
        "CN1CC2(O)C3CC3C12",
        "C1C2OC3C1OC23",
        "CC1(O)CC2CCC12",
        "CC12NC(=O)C1C3OC23",
        "OC1CC2(NCCC12)C#N",
        "CC12C3C1C(=O)C3C2O",
        "C1OC23C=CC4C2N4C13",
        "OCC12CNC1C(=O)N2",
        "CC1C2C3C1C(C#C)n23",
        // "OC1C2COC13COC23", "OC1C2CC3C2CCC13", "C1OC2C3C4C5C4C12N35",
        // "C1OC2CC3OC12C=C3", "C1C=C2C3OC4C3N1C24", "CC12C3C1C4=NC3C2O4"

    };
    for (const auto &smiles : smileses) {
      INFO(smiles);
      auto mol = v2::SmilesParse::MolFromSmiles(smiles);
      REQUIRE(mol);
      MolOps::addHs(*mol);
      CHECK(DGeomHelpers::EmbedMolecule(*mol, ps) == 0);
    }
  }
}

TEST_CASE("No overlapping atoms") {
  const bool legacyETKDG = GENERATE(true, false);
  auto ps = DGeomHelpers::ETKDGv3;
  ps.randomSeed = 1;
  ps.enableSequentialRandomSeeds = true;
  ps.useLegacyImplementation = legacyETKDG;
  auto mol = "COc1cc2cc(OC)c1OCCOC[C@H](C)OC(=O)[C@@H]CNC(=O)[C@H]2"_smiles;
  REQUIRE(mol);
  MolOps::addHs(*mol);
  DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
  DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

  bool set15bounds = true;
  bool scaleVDW = false;
  bool useMacrocycle14config = true;
  DGeomHelpers::setTopolBounds(*mol, bm, set15bounds, scaleVDW,
                               useMacrocycle14config);
  auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, 10, ps);
  CHECK(cids.size() == 10);
  for (const auto &cid : cids) {
    CHECK(cid >= 0);
    const auto conf = mol->getConformer(cid);
    for (unsigned int i = 1; i < mol->getNumAtoms(); ++i) {
      for (unsigned int j = 0; j < i; ++j) {
        const auto minDist = bm->getLowerBound(i, j);
        const auto length = (conf.getAtomPos(i) - conf.getAtomPos(j)).length();
        CHECK((minDist - length) < .425);
      }
    }
  }
}

TEST_CASE("github #8001: RMS pruning misses conformers") {
  SECTION("LEGACY") {
    auto mol = "OCCCCCCC"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::KDG;
    ps.randomSeed = 1;
    ps.pruneRmsThresh = 0.5;
    auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, 200, ps);
    CHECK(cids.size() == 87);
    ps.pruneRmsThresh = 1.0;
    cids = DGeomHelpers::EmbedMultipleConfs(*mol, 200, ps);
    CHECK(cids.size() == 4);
  }
  SECTION("AIO") {
    auto mol = "OCCCCCCC"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::KDG;
    ps.randomSeed = 1;
    ps.pruneRmsThresh = 0.5;
    ps.useLegacyImplementation = false;
    auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, 200, ps);
    CHECK(cids.size() == 84);
    ps.pruneRmsThresh = 1.0;
    cids = DGeomHelpers::EmbedMultipleConfs(*mol, 200, ps);
    CHECK(cids.size() == 5);
  }
}

TEST_CASE("Lower bound for H-bond atoms") {
  auto mol = "c12ccccc1OC(=O)C(C(=O)Nc1ccccc1)=C2"_smiles;
  REQUIRE(mol);
  MolOps::addHs(*mol);
  DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
  DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
  DGeomHelpers::setTopolBounds(*mol, bm);
  CHECK(bm->getLowerBound(8, 24) <= 1.8);
  CHECK(bm->getLowerBound(30, 11) > 1.8);
  CHECK(bm->getLowerBound(24, 0) > 1.8);
}

#ifdef RDK_TEST_MULTITHREADED

using namespace std::chrono_literals;
TEST_CASE("test interrupt") {
  auto mol = "OCCCCCCCCCCCCCCCCCCCCCC"_smiles;
  REQUIRE(mol);
  MolOps::addHs(*mol);
  const bool legacyETKDG = GENERATE(true, false);
  DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
  ps.useLegacyImplementation = legacyETKDG;
  ps.randomSeed = 1;
  ps.numThreads = 8;
  std::vector<int> cids;
  // one thread for conformer generation
  std::thread cgThread(
      [&]() { cids = DGeomHelpers::EmbedMultipleConfs(*mol, 1000, ps); });
  // another thread to raise SIGINT
  std::thread interruptThread([]() {
    // sleep for a bit to make sure the conformer generation has made some
    // progress
    std::this_thread::sleep_for(500ms);
    std::raise(SIGINT);
  });
  cgThread.join();
  interruptThread.join();
  CHECK(cids.empty());
}

#endif

TEST_CASE("github #8250: Seg fault in EmbedMultipleConfs") {
  auto mol = R"CTAB(segmentation_fault
     RDKit          3D

 14 16  0  0  1  0  0  0  0  0999 V2000
   -2.6383   -1.3457   -2.3147 C   0  0  2  0  0  0  0  0  0  0  0  0
   -2.6416    0.2493   -2.4783 C   0  0  2  0  0  0  0  0  0  0  0  0
   -1.4682    0.5200    0.1489 N   0  0  0  0  0  0  0  0  0  0  0  0
   -2.1790   -1.5540   -0.8344 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.7790    3.4105   -1.7076 N   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0867    2.1687   -1.5159 C   0  0  2  0  0  0  0  0  0  0  0  0
   -2.2251   -0.8303   -3.3823 N   0  0  0  0  0  2  0  0  0  0  0  0
   -1.3466    1.1554   -2.5476 N   0  0  0  0  0  0  0  0  0  0  0  0
   -1.6987   -0.4961   -0.2729 N   0  0  0  0  0  0  0  0  0  0  0  0
   -3.2293   -2.6650   -2.6584 O   0  0  0  0  0  0  0  0  0  0  0  0
   -2.3198   -2.6432   -0.3452 O   0  0  0  0  0  0  0  0  0  0  0  0
   -1.3334    1.7234   -0.1738 N   0  0  0  0  0  0  0  0  0  0  0  0
   -1.1653   -0.2280    0.9964 N   0  0  0  0  0  0  0  0  0  0  0  0
   -3.7484    0.9579   -2.1397 O   0  0  0  0  0  1  0  0  0  0  0  0
  1 10  1  6
  1  4  1  0
  2  1  1  0
  2 14  1  6
  3  9  1  0
  3 13  1  1
  4 11  2  0
  4  9  1  0
  6  5  1  6
 12  6  1  0
  7  2  1  0
  7  1  1  0
  8  2  1  0
  8  6  1  0
  9 13  1  0
 12  3  1  0
M  RAD  2   7   2  14   2
M  END)CTAB"_ctab;
  REQUIRE(mol);
  MolOps::addHs(*mol);
  const bool legacyETKDG = GENERATE(true, false);
  DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
  ps.randomSeed = 0xf00d;
  ps.useLegacyImplementation = legacyETKDG;
  // with the bug, this would segfault
  auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, 10, ps);
  CHECK(cids.size() == 10);
}

TEST_CASE("Basic knowledge keeps two-coordinate sp2 sulfur bent") {
  auto params = DGeomHelpers::ETKDGv3;
  params.useLegacyImplementation = GENERATE(true, false);
  params.useExpTorsionAnglePrefs = false;
  params.randomSeed = 42;

  SECTION("sulfur diimide") {
    auto mol = "CN=S=NC"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    REQUIRE(DGeomHelpers::EmbedMolecule(*mol, params) >= 0);
    CHECK_THAT(MolTransforms::getAngleDeg(mol->getConformer(), 1, 2, 3),
               Catch::Matchers::WithinAbs(115., 20.));
  }
  SECTION("sulfur between carbon or oxygen atoms") {
    const auto smiles = GENERATE("C=S=C", "O=S=O");
    CAPTURE(smiles);
    std::unique_ptr<RWMol> mol{SmilesToMol(smiles)};
    REQUIRE(mol);
    MolOps::addHs(*mol);
    REQUIRE(DGeomHelpers::EmbedMolecule(*mol, params) >= 0);
    CHECK_THAT(MolTransforms::getAngleDeg(mol->getConformer(), 0, 1, 2),
               Catch::Matchers::WithinAbs(120., 15.));
  }
  SECTION("carbodiimide") {
    auto mol = "CN=C=NC"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    REQUIRE(DGeomHelpers::EmbedMolecule(*mol, params) >= 0);
    CHECK(MolTransforms::getAngleDeg(mol->getConformer(), 1, 2, 3) > 175.);
  }
}

TEST_CASE("allenes and cumulenes") {
  SECTION("allene") {
    auto m = "C=C=C"_smiles;
    REQUIRE(m);
    MolOps::addHs(*m);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0xf00d;
    ps.useLegacyImplementation = legacyETKDG;
    auto cid = DGeomHelpers::EmbedMolecule(*m, ps);
    CHECK(cid >= 0);
    auto conf = m->getConformer(cid);
    {
      auto v1 = conf.getAtomPos(0) - conf.getAtomPos(1);
      auto v2 = conf.getAtomPos(2) - conf.getAtomPos(1);
      CHECK_THAT(v1.angleTo(v2), Catch::Matchers::WithinAbs(M_PI, 0.2));
    }
  }
  SECTION("cumulene") {
    auto m = "C=C=C=C"_smiles;
    REQUIRE(m);
    MolOps::addHs(*m);

    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0xf00d;
    ps.useLegacyImplementation = legacyETKDG;
    auto cid = DGeomHelpers::EmbedMolecule(*m, ps);
    CHECK(cid >= 0);
    auto conf = m->getConformer(cid);
    {
      auto v1 = conf.getAtomPos(0) - conf.getAtomPos(1);
      auto v2 = conf.getAtomPos(2) - conf.getAtomPos(1);
      CHECK_THAT(v1.angleTo(v2), Catch::Matchers::WithinAbs(M_PI, 0.2));
    }
    {
      auto v1 = conf.getAtomPos(1) - conf.getAtomPos(2);
      auto v2 = conf.getAtomPos(3) - conf.getAtomPos(2);
      CHECK_THAT(v1.angleTo(v2), Catch::Matchers::WithinAbs(M_PI, 0.2));
    }
  }
  SECTION("azide") {
    auto m = "CN=[N+]=[N-]"_smiles;
    REQUIRE(m);
    MolOps::addHs(*m);
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0xf00d;
    ps.useLegacyImplementation = legacyETKDG;
    auto cid = DGeomHelpers::EmbedMolecule(*m, ps);
    CHECK(cid >= 0);
    auto conf = m->getConformer(cid);
    {
      auto v1 = conf.getAtomPos(1) - conf.getAtomPos(2);
      auto v2 = conf.getAtomPos(3) - conf.getAtomPos(2);
      CHECK_THAT(v1.angleTo(v2), Catch::Matchers::WithinAbs(M_PI, 0.2));
    }
  }
}

TEST_CASE("Torsion of non-sulfide *S-S*") {
  SECTION("bounds matrix 1-4 distance") {
    {
      auto m = "C(=O)SS(=O)C"_smiles;
      REQUIRE(m);
      MolOps::addHs(*m);

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*m, bm);

      // check that torsion not fixed on 90 degree
      double bl1 = (bm->getUpperBound(0, 2) + bm->getLowerBound(0, 2)) / 2;
      double bl2 = (bm->getUpperBound(2, 3) + bm->getLowerBound(2, 3)) / 2;
      double bl3 = (bm->getUpperBound(3, 5) + bm->getLowerBound(3, 5)) / 2;

      double ba12 = 109.5 * M_PI / 180;
      double ba23 = 109.5 * M_PI / 180;

      double opt_14_cis = RDGeom::compute14DistCis(bl1, bl2, bl3, ba12, ba23);
      double opt_14_trans =
          RDGeom::compute14DistTrans(bl1, bl2, bl3, ba12, ba23);

      CHECK(bm->getLowerBound(0, 5) <= opt_14_cis);
      CHECK(bm->getUpperBound(0, 5) >= opt_14_trans);
    }
  }

  SECTION("bounds matrix 1-4 distance (sanity)") {
    {
      auto m = "CSSC"_smiles;
      REQUIRE(m);
      MolOps::addHs(*m);

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*m, bm);

      // check that torsion not fixed on 90 degree
      double bl1 = (bm->getUpperBound(0, 1) + bm->getLowerBound(0, 1)) / 2;
      double bl2 = (bm->getUpperBound(1, 2) + bm->getLowerBound(1, 2)) / 2;
      double bl3 = (bm->getUpperBound(2, 3) + bm->getLowerBound(2, 3)) / 2;

      // 1-3 to angle
      // double distAngl12 = (bm->getUpperBound(0, 3) + bm->getLowerBound(0,
      // 3)) / 2; double distAngl23 = (bm->getUpperBound(2, 5) +
      // bm->getLowerBound(2, 5)) / 2;

      // std::cout << std::pow(bl1, 2) + std::pow(bl2, 2) -
      // std::pow(distAngl12, 2) << "; " << 2*bl1*bl2 << std::endl;

      // TODO change this
      double ba12 =
          109.5 * M_PI / 180;  // std::acos((std::pow(bl1, 2) + std::pow(bl2, 2)
                               // - std::pow(distAngl12, 2))/2*bl1*bl2);
      double ba23 =
          109.5 * M_PI / 180;  // std::acos((std::pow(bl2, 2) + std::pow(bl3, 2)
                               // - std::pow(distAngl23, 2))/2*bl2*bl3);

      double opt_14_cis = RDGeom::compute14DistCis(bl1, bl2, bl3, ba12, ba23);
      double opt_14_trans =
          RDGeom::compute14DistTrans(bl1, bl2, bl3, ba12, ba23);

      CHECK(bm->getLowerBound(0, 3) > opt_14_cis);
      CHECK(bm->getUpperBound(0, 3) < opt_14_trans);
    }
  }
}

TEST_CASE("Overwritten bounds") {
  SECTION("Overwriten 1-2 by 1-3 distance") {
    {
      auto m = "C1CC1"_smiles;
      REQUIRE(m);
      MolOps::addHs(*m);

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

      bool set15bounds = false;
      bool scaleVDW = false;
      bool useMacrocycle14config = false;
      bool forceTransAmides = true;
      bool set14bounds = false;
      bool set13bounds = true;

      // setting 1-3 distances
      DGeomHelpers::setTopolBounds(*m, bm, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);

      DistGeom::BoundsMatPtr bm2{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm2, 0.0, 1000.0);

      // NOT setting 1-3 distances
      set13bounds = false;
      DGeomHelpers::setTopolBounds(*m, bm2, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);

      // 1-2 distances should be the same
      CHECK(bm->getLowerBound(0, 1) == bm2->getLowerBound(0, 1));
      CHECK(bm->getUpperBound(0, 1) == bm2->getUpperBound(0, 1));
    }
  }
  SECTION("Overwriten 1-2 by 1-4 distance") {
    {
      auto m = "C1CCC1"_smiles;
      REQUIRE(m);
      MolOps::addHs(*m);

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

      bool set15bounds = false;
      bool scaleVDW = false;
      bool useMacrocycle14config = false;
      bool forceTransAmides = true;
      bool set14bounds = true;
      bool set13bounds = true;

      // setting 1-4 distances
      DGeomHelpers::setTopolBounds(*m, bm, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);

      DistGeom::BoundsMatPtr bm2{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm2, 0.0, 1000.0);

      // NOT setting 1-4 distances
      set14bounds = false;
      DGeomHelpers::setTopolBounds(*m, bm2, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);

      // 1-2 distances should be the same
      CHECK(bm->getLowerBound(0, 1) == bm2->getLowerBound(0, 1));
      CHECK(bm->getUpperBound(0, 1) == bm2->getUpperBound(0, 1));
    }
  }
  SECTION("Overwriten 1-3 by 1-4 distance") {
    {
      auto m = "C1CCCC1"_smiles;
      REQUIRE(m);
      MolOps::addHs(*m);

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

      bool set15bounds = false;
      bool scaleVDW = false;
      bool useMacrocycle14config = false;
      bool forceTransAmides = true;
      bool set14bounds = true;
      bool set13bounds = true;

      // setting 1-4 distances
      DGeomHelpers::setTopolBounds(*m, bm, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);

      DistGeom::BoundsMatPtr bm2{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm2, 0.0, 1000.0);

      // NOT setting 1-4 distances
      set14bounds = false;
      DGeomHelpers::setTopolBounds(*m, bm2, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);

      // 1-2 distances should be the same
      CHECK(bm->getLowerBound(0, 2) == bm2->getLowerBound(0, 2));
      CHECK(bm->getUpperBound(0, 2) == bm2->getUpperBound(0, 2));
    }
  }
  SECTION("Overwriten 1-2 by 1-5 distance") {
    {
      auto m = "C1CCCC1"_smiles;
      REQUIRE(m);
      MolOps::addHs(*m);

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

      bool set15bounds = true;

      // setting 1-5 distances
      DGeomHelpers::setTopolBounds(*m, bm, set15bounds);

      DistGeom::BoundsMatPtr bm2{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm2, 0.0, 1000.0);

      // NOT setting 1-5 distances
      set15bounds = false;
      DGeomHelpers::setTopolBounds(*m, bm2, set15bounds);

      // 1-2 distances should be the same
      CHECK(bm->getLowerBound(0, 1) == bm2->getLowerBound(0, 1));
      CHECK(bm->getUpperBound(0, 1) == bm2->getUpperBound(0, 1));
    }
  }
  SECTION("Overwriten 1-3 by 1-5 distance") {
    {
      auto m = "C1CCCCC1"_smiles;
      REQUIRE(m);
      MolOps::addHs(*m);

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

      bool set15bounds = true;

      // setting 1-5 distances
      DGeomHelpers::setTopolBounds(*m, bm, set15bounds);

      DistGeom::BoundsMatPtr bm2{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm2, 0.0, 1000.0);

      // NOT setting 1-5 distances
      set15bounds = false;
      DGeomHelpers::setTopolBounds(*m, bm2, set15bounds);

      // 1-3 distances should be the same
      CHECK(bm->getLowerBound(0, 2) == bm2->getLowerBound(0, 2));
      CHECK(bm->getUpperBound(0, 2) == bm2->getUpperBound(0, 2));
    }
  }
  SECTION("Overwriten 1-4 by 1-5 distance") {
    {
      auto m = "C1CCCCCC1"_smiles;
      REQUIRE(m);
      MolOps::addHs(*m);

      DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

      bool set15bounds = true;

      // setting 1-5 distances
      DGeomHelpers::setTopolBounds(*m, bm, set15bounds);

      DistGeom::BoundsMatPtr bm2{new DistGeom::BoundsMatrix(m->getNumAtoms())};
      DGeomHelpers::initBoundsMat(bm2, 0.0, 1000.0);

      // NOT setting 1-5 distances
      set15bounds = false;
      DGeomHelpers::setTopolBounds(*m, bm2, set15bounds);

      // 1-4 distances should be the same
      CHECK(bm->getLowerBound(0, 3) == bm2->getLowerBound(0, 3));
      CHECK(bm->getUpperBound(0, 3) == bm2->getUpperBound(0, 3));
    }
  }
}

namespace RDKit {
namespace DGeomHelpers {
namespace EmbeddingOps {
RDKIT_DISTGEOMHELPERS_EXPORT void findDoubleBonds(
    const ROMol &mol,
    std::vector<std::tuple<unsigned int, unsigned int, unsigned int>>
        &doubleBondEnds,
    std::vector<std::pair<std::vector<unsigned int>, int>> &stereoDoubleBonds,
    const std::map<int, RDGeom::Point3D> *coordMap);
}
}  // namespace DGeomHelpers
}  // namespace RDKit

TEST_CASE("FindDoubleBonds") {
  SECTION("Allene") {
    auto m = "C=C=C"_smiles;
    REQUIRE(m);
    MolOps::addHs(*m);
    std::vector<std::tuple<unsigned int, unsigned int, unsigned int>>
        doubleBondEnds;
    std::vector<std::pair<std::vector<unsigned int>, int>> stereoDoubleBonds;
    DGeomHelpers::EmbeddingOps::findDoubleBonds(*m, doubleBondEnds,
                                                stereoDoubleBonds, nullptr);
    // This is 4, we still have two double bonds to Hydrogens on each
    // side that should not be linear but the C=C=C should be, so not 5.
    CHECK(doubleBondEnds.size() == 4);
    CHECK(stereoDoubleBonds.empty());
  }
  SECTION("Sulfone") {
    auto m = "CS(=O)(=O)C"_smiles;
    REQUIRE(m);
    MolOps::addHs(*m);
    std::vector<std::tuple<unsigned int, unsigned int, unsigned int>>
        doubleBondEnds;
    std::vector<std::pair<std::vector<unsigned int>, int>> stereoDoubleBonds;
    DGeomHelpers::EmbeddingOps::findDoubleBonds(*m, doubleBondEnds,
                                                stereoDoubleBonds, nullptr);
    // We want 6 and not 4, the angle between O=S=O should not be linear
    // (the current implementation counts it twice, hence not 5).
    CHECK(doubleBondEnds.size() == 6);
    CHECK(stereoDoubleBonds.empty());
  }
}

TEST_CASE("Github #8559: seg fault in setTopolBounds") {
  SECTION("as reported") {
    auto mol =
        "CC1CN([C@H]2C[C@H](O[PH](O)(O)OC[C@H]3O[C@@H](N4CNC5C(N)NCNC54)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CC(C)C(O)NC4O)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CNC5C(N)NCNC54)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CCC(N)NC4O)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CNC5C(O)NC(N)NC54)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CNC5C(N)NCNC54)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CNC5C(N)NCNC54)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CNC5C(O)NC(N)NC54)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CC(C)C(O)NC4O)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CC(C)C(O)NC4O)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CNC5C(N)NCNC54)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CC(C)C(O)NC4O)C[C@@H]3O[PH](O)(O)OC[C@H]3O[C@@H](N4CCC(N)NC4O)C[C@@H]3O)[C@@H](CO[PH](O)(O)O[C@H]3C[C@H](N4CCC(N)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(O)NC(N)NC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CC(C)C(O)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(N)NCNC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CC(C)C(O)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(O)NC(N)NC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CC(C)C(O)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(N)NCNC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(N)NCNC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CC(C)C(O)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(N)NCNC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CC(C)C(O)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(O)NC(N)NC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CCC(N)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CC(C)C(O)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CCC(O)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CCC(N)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(N)NCNC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(N)NCNC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CC(C)C(O)NC4O)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(N)NCNC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CNC5C(O)NC(N)NC54)O[C@@H]3CO[PH](O)(O)O[C@H]3C[C@H](N4CCC(N)NC4O)O[C@@H]3CO)O2)C(O)NC1O"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);
  }
}

TEST_CASE("Github #9143: ETKDGv3 generating twisted amides") {
  SECTION("as reported") {
    auto mol =
        "O=C1NCC=CC[C@@H](NC(=O)c2c[nH]cc2Br)CC(=O)N2CCCC2C2CCN(C2)C(=O)c2csc1n2"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    {
      ForceFields::CrystalFF::CrystalFFDetails details;
      bool useExpTorsions = true;
      bool useSmallRingTorsions = false;
      bool useMacrocycleTorsions = true;
      bool useBasicKnowledge = true;
      unsigned int version = 2;
      bool verbose = false;
      ForceFields::CrystalFF::getExperimentalTorsions(
          *mol, details, useExpTorsions, useSmallRingTorsions,
          useMacrocycleTorsions, useBasicKnowledge, version, verbose);
      std::vector<std::vector<int>> expectedTorsions{
          {17, 18, 20, 24}, {31, 30, 28, 27}, {0, 1, 2, 3}};
      for (const auto &et : expectedTorsions) {
        INFO(et[0] << " " << et[1] << " " << et[2] << " " << et[3]);
        CHECK(std::find_if(details.expTorsionAtoms.begin(),
                           details.expTorsionAtoms.end(), [&et](const auto &t) {
                             return t == et;
                           }) != details.expTorsionAtoms.end());
      }
    }
    const bool legacyETKDG = GENERATE(true, false);
    DGeomHelpers::EmbedParameters ps = DGeomHelpers::ETKDGv3;
    ps.useLegacyImplementation = legacyETKDG;
    ps.randomSeed = 0xf00d;
    auto cid = DGeomHelpers::EmbedMolecule(*mol, ps);
    CHECK(cid >= 0);
    auto conf = mol->getConformer(cid);

    // These amide torsions can go either way, so we have to check "cis" and
    // "trans" for each of them:
    CHECK_THAT(fabs(MolTransforms::getDihedralDeg(conf, 31, 30, 28, 27)),
               Catch::Matchers::WithinAbs(180, 11) ||
                   Catch::Matchers::WithinAbs(0, 13.0));
    CHECK_THAT(fabs(MolTransforms::getDihedralDeg(conf, 31, 30, 28, 29)),
               Catch::Matchers::WithinAbs(180, 11) ||
                   Catch::Matchers::WithinAbs(0, 12.5));
    CHECK_THAT(fabs(MolTransforms::getDihedralDeg(conf, 19, 18, 20, 21)),
               Catch::Matchers::WithinAbs(180, 27) ||
                   Catch::Matchers::WithinAbs(0, 20));
    CHECK_THAT(fabs(MolTransforms::getDihedralDeg(conf, 19, 18, 20, 24)),
               Catch::Matchers::WithinAbs(0, 20) ||
                   Catch::Matchers::WithinAbs(180, 20));
  }
  SECTION("specific tests") {
    std::vector<std::pair<std::string, std::vector<std::vector<int>>>> testCases{
        {"O=C1NCC=CC[C@@H](NC(=O)c2c[nH]cc2Br)CC(=O)N2CCCC2C2CCN(C2)C(=O)c2csc1n2",
         {{17, 18, 20, 24}, {31, 30, 28, 27}, {0, 1, 2, 3}}},
        {"CC(=O)N[C@H]1Cc2cn(c3ccccc23)C(=O)c2ccccc2NC(=O)[C@@H]2CCCN2C1=O",
         {{4, 31, 30, 26}, {25, 24, 23, 22}, {16, 15, 8, 7}}},
        {"O=C1OCCOCCOCCOC(=O)n2nc(sc2=O)SCCSc2nn1c(=O)s2",
         {{0, 1, 26, 25}, {13, 12, 14, 15}}},
        {"CC(=O)N[C@H]1Cc2cn(c3ccccc23)C(=O)c2ccccc2NC(=O)[C@@H]2CCCN2C1=O",
         {{4, 31, 30, 26}, {25, 24, 23, 22}, {16, 15, 8, 7}}},
        {"S=C1NCCOCCNC(=S)N2CCOCCOCCN1CCOCCOCC2",
         {{2, 1, 20, 19}, {8, 9, 11, 12}, {11, 9, 8, 7}, {20, 1, 2, 3}}},

    };
    ForceFields::CrystalFF::CrystalFFDetails details;
    bool useExpTorsions = true;
    bool useSmallRingTorsions = false;
    bool useMacrocycleTorsions = true;
    bool useBasicKnowledge = true;
    unsigned int version = 2;
    bool verbose = false;
    for (const auto &tc : testCases) {
      auto mol = v2::SmilesParse::MolFromSmiles(tc.first);
      REQUIRE(mol);
      MolOps::addHs(*mol);
      ForceFields::CrystalFF::getExperimentalTorsions(
          *mol, details, useExpTorsions, useSmallRingTorsions,
          useMacrocycleTorsions, useBasicKnowledge, version, verbose);
      for (const auto &et : tc.second) {
        INFO(et[0] << " " << et[1] << " " << et[2] << " " << et[3]);
        CHECK(std::find_if(details.expTorsionAtoms.begin(),
                           details.expTorsionAtoms.end(), [&et](const auto &t) {
                             return t == et;
                           }) != details.expTorsionAtoms.end());
      }
    }
  }
}

TEST_CASE("Github9403: Bug: Forced cis bonds in larger (non-macrocycle)") {
  SECTION("as reported") {
    auto mol = "C1C(C)=C(C)CCCCCC1"_smiles;

    // 0 1 2  3 4 5
    REQUIRE(mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    // both should allow cis and trans
    CHECK(bm->getUpperBound(0, 4) - bm->getLowerBound(0, 4) > 1.1);
    CHECK(bm->getUpperBound(0, 5) - bm->getLowerBound(0, 5) > 1.1);
  }
  SECTION("small ring") {
    auto mol = "C1C(C)=C(C)CCCC1"_smiles;

    // 0 1 2  3 4 5
    REQUIRE(mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    CHECK(bm->getLowerBound(0, 4) > bm->getUpperBound(0, 5));
    // here cis/trans should be enforced
    CHECK(bm->getUpperBound(0, 4) - bm->getLowerBound(0, 4) <= 1.1);
    CHECK(bm->getUpperBound(0, 5) - bm->getLowerBound(0, 5) <= 1.1);
  }
}

TEST_CASE("Github9403: Bug: Overwritten stereo information in rings") {
  SECTION("as reported (enforce trans bond in larger (non-macrocycle) rings)") {
    auto mol = "C1C(C)=C(C)CCCCCC1"_smiles;
    REQUIRE(mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

    auto bnd = mol->getBondBetweenAtoms(1, 3);
    bnd->setStereoAtoms(0, 5);
    bnd->setStereo(Bond::BondStereo::STEREOTRANS);

    DGeomHelpers::setTopolBounds(*mol, bm);
    // trans should be allowed but NOT cis for 0-5 and the other way araound
    // for 0-4
    CHECK(bm->getLowerBound(0, 5) > bm->getUpperBound(0, 4));
    CHECK(bm->getUpperBound(0, 4) - bm->getLowerBound(0, 4) <= 1.1);
    CHECK(bm->getUpperBound(0, 5) - bm->getLowerBound(0, 5) <= 1.1);
  }
  SECTION("as reported (enforce trans bond in small ring)") {
    auto mol = "C1C(C)=C(C)CCCC1"_smiles;
    REQUIRE(mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

    auto bnd = mol->getBondBetweenAtoms(1, 3);
    bnd->setStereoAtoms(0, 5);
    bnd->setStereo(Bond::BondStereo::STEREOTRANS);

    DGeomHelpers::setTopolBounds(*mol, bm);

    // trans should be allowed but NOT cis for 0-5 and the other way araound
    // for 0-4
    CHECK(bm->getLowerBound(0, 5) > bm->getUpperBound(0, 4));
    CHECK(bm->getUpperBound(0, 4) - bm->getLowerBound(0, 4) <= 1.1);
    CHECK(bm->getUpperBound(0, 5) - bm->getLowerBound(0, 5) <= 1.1);
  }
}

TEST_CASE("Github #9404: competing 1-4s in six membered rings") {
  SECTION("Simple case (CIS constrainted)") {
    auto mol = "C1C=CCCC1"_smiles;
    auto mol2 = "C1C=CCC=C1"_smiles;

    REQUIRE(mol);
    REQUIRE(mol2);

    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

    DGeomHelpers::setTopolBounds(*mol, bm);

    DistGeom::BoundsMatPtr bm2{new DistGeom::BoundsMatrix(mol2->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm2, 0.0, 1000.0);

    DGeomHelpers::setTopolBounds(*mol2, bm2);
    // the 1-4 between atoms 0 and 3 must be the same since both are
    // constrained by the CIS configuration
    CHECK(bm->getUpperBound(0, 3) == bm2->getUpperBound(0, 3));
    CHECK(bm->getLowerBound(0, 3) == bm2->getLowerBound(0, 3));
  }
  SECTION("CIS/TRANS inconsistency") {
    auto mol = "C1C=CCC=C1"_smiles;

    REQUIRE(mol);

    auto bnd = mol->getBondBetweenAtoms(1, 2);
    bnd->setStereoAtoms(0, 3);
    bnd->setStereo(Bond::BondStereo::STEREOTRANS);

    auto bnd2 = mol->getBondBetweenAtoms(5, 4);
    bnd2->setStereoAtoms(3, 0);
    bnd2->setStereo(Bond::BondStereo::STEREOCIS);

    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

    DGeomHelpers::setTopolBounds(*mol, bm);

    // the 1-4 between atoms 0 and 3 must allow both CIS and TRANS
    // configuration
    CHECK(bm->getUpperBound(0, 3) - bm->getLowerBound(0, 3) > 0.2);
  }
  SECTION("Fused rings overlapping") {
    auto mol = "C1CC2CCC1SS2"_smiles;
    auto molref = "C1CCCCC1"_smiles;
    auto molref2 = "C1SSCSS1"_smiles;

    REQUIRE(mol);
    REQUIRE(molref);
    REQUIRE(molref2);

    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

    DGeomHelpers::setTopolBounds(*mol, bm);

    DistGeom::BoundsMatPtr bmref{
        new DistGeom::BoundsMatrix(molref->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bmref, 0.0, 1000.0);

    DGeomHelpers::setTopolBounds(*molref, bmref);

    DistGeom::BoundsMatPtr bmref2{
        new DistGeom::BoundsMatrix(molref2->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bmref2, 0.0, 1000.0);

    DGeomHelpers::setTopolBounds(*molref2, bmref2);

    // Flexibility of 5-0-1-2 and 5-6-7-2 overlapping with -S-S- (constrained
    // by 90 deg)
    // => intersection should be chosen where lower bound constrained by
    // -S-S-
    CHECK(bm->getLowerBound(2, 5) > bmref->getLowerBound(0, 3));
    CHECK(bm->getUpperBound(2, 5) <
          bmref2->getUpperBound(0, 3));  // due to extra squish for S
  }
  SECTION("Fused rings not overlapping") {
    auto mol = "C1=CC2CCC1SS2"_smiles;
    auto molref = "C1C=CCC=C1"_smiles;
    auto molref2 = "C1CCCCC1"_smiles;

    REQUIRE(mol);
    REQUIRE(molref);
    REQUIRE(molref2);

    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

    DGeomHelpers::setTopolBounds(*mol, bm);

    DistGeom::BoundsMatPtr bmref{
        new DistGeom::BoundsMatrix(molref->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bmref, 0.0, 1000.0);

    DGeomHelpers::setTopolBounds(*molref, bmref);

    DistGeom::BoundsMatPtr bmref2{
        new DistGeom::BoundsMatrix(molref2->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bmref2, 0.0, 1000.0);

    DGeomHelpers::setTopolBounds(*molref2, bmref2);

    // CIS constraint of 5-0-1-2 is NOT overlapping with -S-S- (constrained
    // by 90 deg)
    // although 5-6-7-2 is overlapping with both -> union of overlapping
    // intersections must be taken
    CHECK(bm->getLowerBound(2, 5) <= bmref->getLowerBound(0, 3));
    // The following scenario:
    // Bounds{lower=2.52477, upper=3.81072, aid1=2, aid4=5}
    // Bounds{lower=2.75783, upper=2.87783, aid1=5, aid4=2}
    // Bounds{lower=3.33888, upper=4.77919, aid1=2, aid4=5}
    // (2.5) |------------| (3.8)       [CCCC]
    //   (2.8) |--| (2.9)               [CC=CC]
    //               |----------| (4.8) [CSSC]
    // ========================================
    //   (2.8) |----------| (3.8)
    CHECK(bm->getUpperBound(2, 5) >=
          bmref2->getUpperBound(0, 3));  // due to extra squish for S
  }
}

TEST_CASE("setTopolBounds with param objects") {
  SECTION("simple") {
    auto mol = "CC(=O)NC"_smiles;
    REQUIRE(mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::EmbedParameters ps{.forceTransAmides = false};
    DGeomHelpers::setTopolBounds(*mol, bm, ps);
    CHECK(bm->getUpperBound(0, 4) - bm->getLowerBound(0, 4) > 0.5);
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    ps.forceTransAmides = true;
    DGeomHelpers::setTopolBounds(*mol, bm, ps);
    CHECK(bm->getUpperBound(0, 4) - bm->getLowerBound(0, 4) < 0.5);
  }

  SECTION("additional parameters") {
    auto mol = "CC(=O)NCC"_smiles;
    REQUIRE(mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::EmbedParameters ps;
    ps.useMacrocycle14config = true;
    ps.forceTransAmides = true;

    {
      // skip setting 1-3 bounds
      bool set15bounds = true;
      bool scaleVDW = false;
      bool useMacrocycle14config = false;
      bool forceTransAmides = true;
      bool set14bounds = true;
      bool set13bounds = false;
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);
      CHECK(bm->getUpperBound(0, 3) == 1000.0);
      // make sure 1-4s and 1-5s are also not set:
      CHECK(bm->getUpperBound(0, 4) == 1000.0);
      CHECK(bm->getUpperBound(0, 5) == 1000.0);

      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, ps, scaleVDW, set15bounds,
                                   set14bounds, set13bounds);
      CHECK(bm->getUpperBound(0, 3) == 1000.0);
      // make sure 1-4s and 1-5s are also not set:
      CHECK(bm->getUpperBound(0, 4) == 1000.0);
      CHECK(bm->getUpperBound(0, 5) == 1000.0);
    }
    {
      // skip setting 1-4 bounds
      bool set15bounds = true;
      bool scaleVDW = false;
      bool useMacrocycle14config = false;
      bool forceTransAmides = true;
      bool set14bounds = false;
      bool set13bounds = true;
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);
      CHECK(bm->getUpperBound(0, 3) < 6.0);
      CHECK(bm->getUpperBound(0, 4) == 1000.0);
      // make sure 1-5s are also not set:
      CHECK(bm->getUpperBound(0, 5) == 1000.0);

      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, ps, scaleVDW, set15bounds,
                                   set14bounds, set13bounds);
      CHECK(bm->getUpperBound(0, 3) < 6.0);
      CHECK(bm->getUpperBound(0, 4) == 1000.0);
      // make sure 1-5s are also not set:
      CHECK(bm->getUpperBound(0, 5) == 1000.0);
    }
    {
      // skip setting 1-5 bounds
      bool set15bounds = false;
      bool scaleVDW = false;
      bool useMacrocycle14config = false;
      bool forceTransAmides = true;
      bool set14bounds = true;
      bool set13bounds = true;
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);
      CHECK(bm->getUpperBound(0, 3) < 6.0);
      CHECK(bm->getUpperBound(0, 4) < 6.0);
      CHECK(bm->getUpperBound(0, 5) == 1000.0);

      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, ps, scaleVDW, set15bounds,
                                   set14bounds, set13bounds);
      CHECK(bm->getUpperBound(0, 3) < 6.0);
      CHECK(bm->getUpperBound(0, 4) < 6.0);
      CHECK(bm->getUpperBound(0, 5) == 1000.0);
    }
    {
      // set everything
      bool set15bounds = true;
      bool scaleVDW = false;
      bool useMacrocycle14config = false;
      bool forceTransAmides = true;
      bool set14bounds = true;
      bool set13bounds = true;
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);
      CHECK(bm->getUpperBound(0, 3) < 6.0);
      CHECK(bm->getUpperBound(0, 4) < 6.0);
      CHECK(bm->getUpperBound(0, 5) < 6.0);

      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, ps, scaleVDW, set15bounds,
                                   set14bounds, set13bounds);
      CHECK(bm->getUpperBound(0, 3) < 6.0);
      CHECK(bm->getUpperBound(0, 4) < 6.0);
      CHECK(bm->getUpperBound(0, 5) < 6.0);
    }
    {
      // scale VDW is ignored
      bool set15bounds = false;
      bool scaleVDW = false;
      bool useMacrocycle14config = false;
      bool forceTransAmides = true;
      bool set14bounds = true;
      bool set13bounds = true;
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);
      auto lb = bm->getLowerBound(0, 5);
      CHECK_THAT(lb, Catch::Matchers::WithinAbs(2.38, 0.01));

      scaleVDW = true;
      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, set15bounds, scaleVDW,
                                   useMacrocycle14config, forceTransAmides,
                                   set14bounds, set13bounds);
      CHECK(lb == bm->getLowerBound(0, 5));

      DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
      DGeomHelpers::setTopolBounds(*mol, bm, ps, scaleVDW, set15bounds,
                                   set14bounds, set13bounds);
      CHECK(lb == bm->getLowerBound(0, 5));
    }
  }
}

void check_permutations(std::vector<DGeomHelpers::Bounds> &bounds,
                        const DGeomHelpers::Bounds expected) {
  // we check all permutations to ensure no order dependence
  do {
    auto merged = DGeomHelpers::merge(bounds);
    CHECK(merged == expected);
  } while (
      std::ranges::next_permutation(bounds, {}, &DGeomHelpers::Bounds::lower)
          .found);
}

TEST_CASE("Bounds Merging") {
  SECTION("Simple, all overlapping") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.0, 2.0}, {1.5, 3.0}, {0.5, 2.5}};
    check_permutations(bounds, {1.5, 2.0});
  }
  SECTION("Simple all not overlapping") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.0, 2.0}, {2.5, 3.0}, {3.5, 4.5}};

    check_permutations(bounds, {0.0, 4.5});
  }
  SECTION("Test fused 1") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.0, 5.0}, {0.5, 1.0}, {1.5, 2.5}, {2.0, 3.0}};
    // |------------------|
    //   |--|
    //          |---|
    //            |-----|
    // ====================
    //   |----------|
    check_permutations(bounds, {0.5, 2.5});
  }
  SECTION("Test fused 2") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.0, 5.0}, {0.5, 1.0}, {1.5, 3.0}, {2.0, 2.5}};
    // |------------------|
    //   |--|
    //          |-----|
    //            |-|
    // ====================
    //   |----------|
    check_permutations(bounds, {0.5, 2.5});
  }
  SECTION("Test fused 3") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.0, 5.0}, {0.5, 1.0}, {1.5, 3.0}, {2.0, 5.5}};
    // |------------------|
    //   |--|
    //          |-----|
    //            |----------|
    // =======================
    //   |------------|
    check_permutations(bounds, {0.5, 3.0});
  }
  SECTION("Test fused 4") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.0, 5.0}, {0.5, 1.0}, {1.5, 2.5}, {2.0, 3.0}, {4.0, 6.0}};
    // |---------------------|
    //   |--|
    //          |---|
    //            |-----|
    //                     |-----|
    // ===========================
    //   |-------------------|
    check_permutations(bounds, {0.5, 5.0});
  }

  SECTION("Test fused 5") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.0, 5.0}, {0.5, 1.0}, {0.7, 1.9}, {2.0, 5.5}};
    // |------------------|
    //   |--|
    //     |-----|
    //            |----------|
    // =======================
    //    |---------------|
    check_permutations(bounds, {0.7, 5});
  }
  SECTION("Test fused 6") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.0, 1.5}, {0.5, 5.0}, {0.7, 1.9}, {2.0, 5.5}};
    // |-----|
    //   |----------------|
    //     |-----|
    //            |----------|
    // =======================
    //    |---------------|
    check_permutations(bounds, {0.7, 5});
  }
  SECTION("Test fused 7") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.0, 5.0}, {0.5, 1.0}, {1.5, 1.9}, {2.0, 5.5}};
    // |------------------|
    //   |--|
    //         |--|
    //                |----------|
    // =======================
    //    |---------------|
    check_permutations(bounds, {0.5, 5});
  }
  SECTION("Test fused 1.1") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.5, 1.0}, {1.5, 2.5}, {2.0, 3.0}};
    //   |--|
    //          |---|
    //            |-----|
    // ====================
    //   |----------|
    check_permutations(bounds, {0.5, 2.5});
  }
  SECTION("Test fused 2.1") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.5, 1.0}, {1.5, 3.0}, {2.0, 2.5}};
    //   |--|
    //          |-----|
    //            |-|
    // ====================
    //   |----------|
    check_permutations(bounds, {0.5, 2.5});
  }
  SECTION("Test fused 3.1") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.5, 1.0}, {1.5, 3.0}, {2.0, 5.5}};
    //   |--|
    //          |-----|
    //            |----------|
    // =======================
    //   |------------|
    check_permutations(bounds, {0.5, 3.0});
  }
  SECTION("Test fused 4.1") {
    std::vector<DGeomHelpers::Bounds> bounds = {
        {0.5, 1.0}, {1.5, 2.5}, {2.0, 3.0}, {4.0, 6.0}};
    //   |--|
    //          |---|
    //            |-----|
    //                     |-----|
    // ===========================
    //   |-----------------------|
    check_permutations(bounds, {0.5, 6.0});
  }
}

TEST_CASE("Angle tolerances") {
  SECTION("Linear 1-3") {
    auto mol = "C=[Ge]=C"_smiles;
    REQUIRE(mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);
    CHECK(bm->getLowerBound(0, 2) <=
          bm->getLowerBound(0, 1) + bm->getLowerBound(1, 2));
  }
  SECTION("Flat S-aromat") {
    auto mol = "c1sccc1"_smiles;
    REQUIRE(mol);
    MolOps::addHs(*mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    auto legacyImplementation = GENERATE(true, false);
    auto params = DGeomHelpers::EmbedParameters();
    params.useBasicKnowledge = true;
    params.useExpTorsionAnglePrefs = true;
    params.useLegacyImplementation = legacyImplementation;
    params.randomSeed = 0xC0FFEE;

    DGeomHelpers::EmbedMolecule(*mol, params);

    // we should be able to generate a conformations without major violations
    const auto conf = mol->getConformer();
    RDGeom::Point3D pos_2 = conf.getAtomPos(2);
    RDGeom::Point3D pos_4 = conf.getAtomPos(4);
    auto dist = (pos_2 - pos_4).length();
    CHECK(bm->getLowerBound(4, 2) - 0.08 <= dist);
    CHECK(bm->getUpperBound(4, 2) + 0.08 >= dist);
  }
}

TEST_CASE("Github #9461") {
  auto mol = "Cc1sccc1"_smiles;
  REQUIRE(mol);
  DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
  DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
  DGeomHelpers::setTopolBounds(*mol, bm);

  CHECK_THAT(bm->getUpperBound(0, 1) - bm->getLowerBound(0, 1),
             Catch::Matchers::WithinAbs(0.02, 1e-4));
}

namespace {
auto allTrans = [](RWMol &mol, DGeomHelpers::EmbedParameters &ps,
                   const std::size_t i, const std::size_t j,
                   const std::size_t k, const std::size_t l) {
  auto cids = DGeomHelpers::EmbedMultipleConfs(mol, 10, ps);

  REQUIRE(cids.size() > 0);

  for (const auto cid : cids) {
    auto conf = mol.getConformer(cid);
    auto tors = MolTransforms::getDihedralDeg(conf, i, j, k, l);
    if (std::fabs(tors) < 90.0) {
      return false;
    }
  }
  return true;
};
auto allCis = [](RWMol &mol, DGeomHelpers::EmbedParameters &ps,
                 const std::size_t i, const std::size_t j, const std::size_t k,
                 const std::size_t l) {
  auto cids = DGeomHelpers::EmbedMultipleConfs(mol, 10, ps);

  REQUIRE(cids.size() > 0);

  for (const auto cid : cids) {
    auto conf = mol.getConformer(cid);
    auto tors = MolTransforms::getDihedralDeg(conf, i, j, k, l);
    if (std::fabs(tors) > 90.0) {
      return false;
    }
  }
  return true;
};
}  // namespace

TEST_CASE("TransAmideKTerm") {
  /* Embed 10 confs of a molecule using the provided parameters and returns
  true if all torsions around i,j,k,l are closer to +/-180 than to 0
  */
  SECTION("Chain Case") {
    auto mol = "CNC(=O)C"_smiles;
    MolOps::addHs(*mol);
    SECTION("KDG") {
      auto ps = DGeomHelpers::KDG;
      ps.randomSeed = 0xC0FFEE;
      ps.useLegacyImplementation = GENERATE(true, false);
      WHEN("forceTransAmide is True") {
        ps.forceTransAmides = true;
        THEN("Expect All Trans") { CHECK(allTrans(*mol, ps, 0, 1, 2, 4)); }
      }

      WHEN("forceTransAmide is False") {
        ps.forceTransAmides = false;
        THEN("Expect Some Cis") { CHECK(not allTrans(*mol, ps, 0, 1, 2, 4)); }
      }
    }
  }
  SECTION("Macrocycle") {
    auto mol = "C1NC(=O)CCCCCC1"_smiles;
    MolOps::addHs(*mol);
    SECTION("KDG") {
      auto ps = DGeomHelpers::KDG;
      ps.randomSeed = 0xC0FFEE;
      ps.useLegacyImplementation = GENERATE(true, false);
      WHEN("Macrocycle14Config is True") {
        ps.useMacrocycle14config = true;
        THEN("Expect All Trans") { CHECK(allTrans(*mol, ps, 0, 1, 2, 4)); }
      }
      WHEN("Marcocycle14Config is False") {
        ps.useMacrocycle14config = false;
        THEN("Expect Some Cis") { CHECK(not allTrans(*mol, ps, 0, 1, 2, 4)); }
      }
    }
  }
  SECTION("Macrocycle where ET allows both") {
    auto mol = "C1[C@@H](C)C(=O)N[C@@H](C)CCCC1"_smiles;
    MolOps::addHs(*mol);
    auto ps = DGeomHelpers::ETKDGv3;
    ps.randomSeed = 0xC0FFEE;
    ps.useLegacyImplementation = GENERATE(true, false);
    WHEN("Macrocycle14Config is True") {
      ps.useMacrocycle14config = true;
      THEN("Expect all trans") { CHECK(allTrans(*mol, ps, 1, 3, 5, 6)); }
    }
    WHEN("Marcocycle14Config is False") {
      ps.useMacrocycle14config = false;
      THEN("Expect some cis") { CHECK(not allTrans(*mol, ps, 1, 3, 5, 6)); }
    }
  }
}

TEST_CASE("optimizeConfWithId") {
  auto mol = "c1ccccc1[C@@H](Cl)CCC(O)CC"_smiles;
  REQUIRE(mol);
  MolOps::addHs(*mol);
  REQUIRE(mol);
  auto psdg = DGeomHelpers::ETDGv2;
  psdg.randomSeed = 0xc0ffee;
  DGeomHelpers::EmbedMolecule(*mol, psdg);
  auto *conf = new Conformer(mol->getConformer());
  mol->addConformer(conf, true);
  auto psetkdg = DGeomHelpers::ETKDGv2;
  psetkdg.useLegacyImplementation = false;
  psetkdg.optimizeConfWithId = 1;
  SECTION("Using EmbedMolecule") {
    auto cid = DGeomHelpers::EmbedMolecule(*mol, psetkdg);
    CHECK(cid == psetkdg.optimizeConfWithId);
    MolOps::removeHs(*mol);
    const double rmsd = MolAlign::getBestRMS(*mol, *mol, 0, 1);
    CHECK(rmsd < 0.24);
    CHECK(rmsd > 0.22);
  }
  SECTION("Using EmbedMultipleConfs") {
    auto cids = DGeomHelpers::EmbedMultipleConfs(*mol, 10, psetkdg);
    CHECK(cids.size() == 1);
    CHECK(cids[0] == psetkdg.optimizeConfWithId);
    MolOps::removeHs(*mol);
    const double rmsd = MolAlign::getBestRMS(*mol, *mol, 0, 1);
    CHECK(rmsd < 0.24);
    CHECK(rmsd > 0.22);
  }
  SECTION("Using EmbedMultipleConfs with Vect") {
    std::vector<int> cids;
    DGeomHelpers::EmbedMultipleConfs(*mol, cids, 10, psetkdg);
    CHECK(cids.size() == 1);
    CHECK(cids[0] == psetkdg.optimizeConfWithId);
    MolOps::removeHs(*mol);
    const double rmsd = MolAlign::getBestRMS(*mol, *mol, 0, 1);
    CHECK(rmsd < 0.24);
    CHECK(rmsd > 0.22);
  }
  SECTION("providing coord map") {
    std::map<int, RDGeom::Point3D> coordmap;
    std::array<int, 4> indices = {6, 7, 8, 9};
    for (const auto i : indices) {
      coordmap[i] = mol->getConformer(0).getAtomPos(i);
    }
    psetkdg.coordMap = &coordmap;
    auto cid = DGeomHelpers::EmbedMolecule(*mol, psetkdg);
    CHECK(cid == psetkdg.optimizeConfWithId);
    MolOps::removeHs(*mol);
    const double rmsd = MolAlign::getBestRMS(*mol, *mol, 0, 1);
    CHECK(rmsd > 0.22);
    const auto &conf2 = mol->getConformer(1);
    for (const auto i : indices) {
      auto pos = conf2.getAtomPos(i);
      CHECK(pos.x == coordmap[i].x);
      CHECK(pos.y == coordmap[i].y);
      CHECK(pos.z == coordmap[i].z);
    }
  }
  SECTION("multi frags should fail") {
    auto mol = "CCC.CCC"_smiles;
    MolOps::addHs(*mol);
    auto psdg = DGeomHelpers::ETDGv2;
    psdg.randomSeed = 0xc0ffee;
    DGeomHelpers::EmbedMolecule(*mol, psdg);
    auto *conf = new Conformer(mol->getConformer());
    mol->addConformer(conf, true);
    auto psetkdg = DGeomHelpers::ETKDGv2;
    psetkdg.useLegacyImplementation = false;
    psetkdg.optimizeConfWithId = 1;
    auto cid = DGeomHelpers::EmbedMolecule(*mol, psetkdg);
    CHECK(cid == -1);
    MolOps::removeHs(*mol);
    const double rmsd = MolAlign::getBestRMS(*mol, *mol, 0, 1);
    CHECK(rmsd < 1e-5);
  }
}

namespace {

enum class Level {
  BOND_REF = 0,
  ANGLE_REF = 1,
  FULL
};

void checkRowReferences(const DistGeom::ZMatrix::ZMatrixRow row,
                        const Level level, ROMol &mol,
                        DGeomHelpers::InternalCoordinates &coords) {
  Bond *bnd1, *bnd2, *bnd3;
  switch (level) {
    case Level::FULL:
      CHECK(row.internal.torsionRef.has_value() !=
            row.torsionDependence.has_value());  // either way not both
      CHECK(row.internal.angleRef);
      CHECK(row.internal.bondRef);  // need them for bnd3
      bnd3 = row.internal.torsionRef
                 ? mol.getBondBetweenAtoms(row.internal.torsionRef.value(),
                                           row.internal.angleRef.value())
                 : mol.getBondBetweenAtoms(row.torsionDependence->reference,
                                           row.internal.bondRef.value());
      CHECK(bnd3);
      [[fallthrough]];
    case Level::ANGLE_REF:
      CHECK(row.internal.angleRef);
      CHECK(row.internal.bondRef);
      bnd2 = mol.getBondBetweenAtoms(row.internal.angleRef.value(),
                                     row.internal.bondRef.value());
      CHECK(bnd2);
      [[fallthrough]];
    case Level::BOND_REF:
      CHECK(row.internal.bondRef);
      bnd1 = mol.getBondBetweenAtoms(row.internal.bondRef.value(), row.atomIdx);
      CHECK(bnd1);
  }
  switch (level) {
    case Level::FULL:
      CHECK((row.internal.torsionRef && row.internal.torsion) !=
            row.torsionDependence.has_value());
      if (row.torsionDependence) {
        double expected =
            2.0 * M_PI /
            static_cast<double>(
                mol.getAtomWithIdx(row.internal.bondRef.value())->getDegree() -
                1u);  // per definition something that is a bond ref within a
                      // torsion must have a degree of >= 2
        CHECK_THAT(row.torsionDependence->offset,
                   Catch::Matchers::WithinAbs(expected, 1.e-6));
      } else {
        const DistGeom::TorsionCandidates &expected =
            coords.torsionRange
                .find(DGeomHelpers::getUnifiedId(bnd1->getIdx(), bnd2->getIdx(),
                                                 bnd3->getIdx(),
                                                 mol.getNumBonds()))
                ->second;
        CHECK(DistGeom::equal(row.internal.torsion.value(), expected));
      }
      [[fallthrough]];
    case Level::ANGLE_REF:
      CHECK(row.internal.angle);
      CHECK_THAT(row.internal.angle.value(),
                 Catch::Matchers::WithinAbs(
                     coords.angles[DGeomHelpers::getUnifiedId(
                         bnd1->getIdx(), bnd2->getIdx(), mol.getNumBonds())],
                     1.e-6));
      [[fallthrough]];
    case Level::BOND_REF:
      CHECK(row.internal.length);
      CHECK_THAT(
          row.internal.length.value(),
          Catch::Matchers::WithinAbs(coords.lengths[bnd1->getIdx()], 1.e-6));
  }
};

void checkRowEmbedding(DistGeom::ZMatrix::ZMatrixRow row, Level level,
                       ROMol &mol) {
  switch (level) {
    case Level::FULL:
      if (row.torsionDependence) {
        double inproperTor = MolTransforms::getDihedralRad(
            mol.getConformer(), row.atomIdx, row.internal.bondRef.value(),
            row.internal.angleRef.value(), row.torsionDependence->reference);
        // to account for circular approximity
        CHECK(DistGeom::quantize(inproperTor, 1.e4) ==
              DistGeom::quantize(row.torsionDependence->offset, 1.e4));
      } else {
        double torsion = MolTransforms::getDihedralRad(
            mol.getConformer(), row.atomIdx, row.internal.bondRef.value(),
            row.internal.angleRef.value(), row.internal.torsionRef.value());
        CHECK(DistGeom::contains(row.internal.torsion.value(), torsion));
      }
      [[fallthrough]];
    case Level::ANGLE_REF:
      CHECK_THAT(MolTransforms::getAngleRad(mol.getConformer(), row.atomIdx,
                                            row.internal.bondRef.value(),
                                            row.internal.angleRef.value()),
                 Catch::Matchers::WithinAbs(row.internal.angle.value(), 1.e-4));
      [[fallthrough]];
    case Level::BOND_REF:
      CHECK_THAT(
          MolTransforms::getBondLength(mol.getConformer(), row.atomIdx,
                                       row.internal.bondRef.value()),
          Catch::Matchers::WithinAbs(row.internal.length.value(), 1.e-4));
  }
};

std::unique_ptr<ROMol> embedInitialCoordinates(std::string smiles,
                                               unsigned int numConfs,
                                               bool addHs = true) {
  std::unique_ptr<RWMol> mol{SmilesToMol(smiles)};
  REQUIRE(mol);
  if (addHs) {
    MolOps::addHs(*mol);
  }
  auto params = DGeomHelpers::ETKDGv3;
  params.initialEmbeddingMode =
      DGeomHelpers::InitialEmbeddingMode::INTERNAL_COORDINATE_EMBEDDING;
  params.onlyInitialEmbedding = true;
  params.randomSeed = 0xf00d;

  INT_VECT res;
  DGeomHelpers::EmbedMultipleConfs(*mol, res, numConfs, params);
  CHECK(mol->getNumConformers() == numConfs);
  return mol;
};

unsigned int num12violations(const DistGeom::BoundsMatPtr bm,
                             const ROMol &mol) {
  unsigned int numViolations = 0;
  for (auto bnd : mol.bonds()) {
    unsigned int aid1 = bnd->getBeginAtomIdx(), aid2 = bnd->getEndAtomIdx();
    double embeddedLength =
        MolTransforms::getBondLength(mol.getConformer(), aid1, aid2);
    if (embeddedLength > bm->getUpperBound(aid1, aid2) ||
        embeddedLength < bm->getLowerBound(aid1, aid2)) {
      numViolations++;
    }
  }
  return numViolations;
};
unsigned int num13violations(const DistGeom::BoundsMatPtr bm, const double *dm,
                             const ROMol &mol) {
  unsigned int numViolations = 0;
  for (auto aid1 : std::views::iota(0u, mol.getNumAtoms() - 1u)) {
    for (auto aid3 : std::views::iota(aid1 + 1u, mol.getNumAtoms())) {
      auto pid =
          std::max(aid1, aid3) * mol.getNumAtoms() + std::min(aid1, aid3);
      if (dm[pid] < 1.9 || dm[pid] > 2.1) {
        continue;
      }
      auto pos1 = mol.getConformer().getAtomPos(aid1);
      auto pos3 = mol.getConformer().getAtomPos(aid3);
      double embeddedDist = (pos1 - pos3).length();
      if (embeddedDist > bm->getUpperBound(aid1, aid3) ||
          embeddedDist < bm->getLowerBound(aid1, aid3)) {
        numViolations++;
      }
    }
  }
  return numViolations;
};

}  // namespace

TEST_CASE("Z-Matrix Builder Basics") {
  const auto smiles = GENERATE("CCC", "CC(C)CO", "CCOC(=O)N", "O=CN(F)S",
                               "CC#CC",                          // acyclic
                               "C1CC1", "C1CCCCC1", "c1ccccc1",  // cyclic
                               "C1CC2CCC1SS2C"                   // fused
  );
  std::unique_ptr<RWMol> mol{SmilesToMol(smiles)};
  REQUIRE(mol);
  auto rInfo = mol->getRingInfo();

  MolOps::addHs(*mol);
  DGeomHelpers::InternalCoordinates coords(mol->getNumBonds());

  DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
  DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);

  auto params = DGeomHelpers::DG;
  params.initialEmbeddingMode =
      DGeomHelpers::InitialEmbeddingMode::INTERNAL_COORDINATE_EMBEDDING;
  params.onlyInitialEmbedding = true;
  params.randomSeed = 0xC0FFEE;
  DGeomHelpers::setTopolBounds(*mol, bm, params, false, false, true, true,
                               nullptr, RDKit::DGeomHelpers::EmbedFF::UFF,
                               &coords);

  DistGeom::ZMatrix zmat(mol->getNumAtoms());

  DGeomHelpers::setMoleculeDFS(*mol, zmat, coords);

  SECTION("Starting policy") {
    CHECK(mol->getAtomWithIdx(zmat[0].atomIdx)->getDegree() == 1);
    auto rinfo = mol->getRingInfo();
    // for testing mols there is a bond that is not attached to a ring ->
    // should be used as starting point
    bool hasNonRingHeavyAtm =
        std::ranges::any_of(mol->atoms(), [rInfo](const Atom *atom) {
          return atom->getAtomicNum() > 1 &&
                 rInfo->minAtomRingSize(atom->getIdx()) == 0;
        });
    if (hasNonRingHeavyAtm) {
      CHECK(rinfo->minAtomRingSize(zmat[1].atomIdx) == 0);
    }
  }

  SECTION("Internal coordinates -> Z-matrix") {
    checkRowReferences(zmat[1], Level::BOND_REF, *mol, coords);
    checkRowReferences(zmat[2], Level::ANGLE_REF, *mol, coords);
    for (const auto &row : zmat | std::views::drop(3)) {
      checkRowReferences(row, Level::FULL, *mol, coords);
    }
  }

  SECTION("Z-matrix -> 3D coordinates") {
    CHECK(DGeomHelpers::EmbedMolecule(*mol, params) == 0);
    checkRowEmbedding(zmat[1], Level::BOND_REF, *mol);
    checkRowEmbedding(zmat[2], Level::ANGLE_REF, *mol);
    for (const auto &row : zmat | std::views::drop(3)) {
      checkRowEmbedding(row, Level::FULL, *mol);
    }
  }
}

TEST_CASE("Bounds violations - internal coordinate embedding") {
  SECTION("Tiny") {
    // here we are explicitly not adding Hs since we are testing the cases for
    // 1, 2, and 3 atoms
    const auto smiles = GENERATE("C", "CC", "CCC");
    auto mol = embedInitialCoordinates(smiles, 1, false);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    auto distMat = MolOps::getDistanceMat(*mol);

    CHECK(num12violations(bm, *mol) == 0);
    CHECK(num13violations(bm, distMat, *mol) == 0);
  }

  SECTION("Acyclic") {
    const auto smiles =
        GENERATE("C", "CC", "CCC", "CC(C)CO", "CCOC(=O)N", "O=CN(F)S");
    auto mol = embedInitialCoordinates(smiles, 1);

    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    auto distMat = MolOps::getDistanceMat(*mol);

    CHECK(num12violations(bm, *mol) == 0);
    CHECK(num13violations(bm, distMat, *mol) == 0);
  }

  SECTION("Rigid") {
    const auto smiles =
        GENERATE("C=C", "c1ccccc1", "O=CNc3ncc2c(cnc1nccnc12)n3");
    auto mol = embedInitialCoordinates(smiles, 1);

    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    for (auto i : std::views::iota(0u, mol->getNumAtoms() - 1u)) {
      auto posI = mol->getConformer().getAtomPos(i);
      for (auto j : std::views::iota(i + 1, mol->getNumAtoms())) {
        auto posJ = mol->getConformer().getAtomPos(j);
        double embeddedDist = (posI - posJ).length();
        CHECK(embeddedDist <= bm->getUpperBound(i, j) + 0.05);
        CHECK(embeddedDist >= bm->getLowerBound(i, j) - 0.05);
      }
    }
  }

  SECTION("Ring closures (simple)") {
    const auto smiles = GENERATE("O1ON1C", "CN1OCCCO1", "CN1OCSCCCCCCCO1");
    auto mol = embedInitialCoordinates(smiles, 1);

    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    auto distMat = MolOps::getDistanceMat(*mol);

    CHECK(num12violations(bm, *mol) <= 1);
    // we made sure with the topology that for the ringclosure bond, only one
    // substituent is affected thus at most 2 1-3-bounds violations
    CHECK(num13violations(bm, distMat, *mol) <= 3);
  }

  SECTION("Ring closures (fused)") {
    const auto smiles = GENERATE("CN1ON2ON(O1)O2");
    auto mol = embedInitialCoordinates(smiles, 1);

    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    auto distMat = MolOps::getDistanceMat(*mol);

    CHECK(num12violations(bm, *mol) <= 2);
    // we made sure with the topology that for the ringclosure bond, only one
    // substituent is affected thus at most 4 1-3-bounds violations
    CHECK(num13violations(bm, distMat, *mol) <= 6);
  }
}

TEST_CASE("Constraint torsions (initial embedding (IC))") {
  SECTION("Inproper torsion NN") {
    const auto mol = embedInitialCoordinates("NN", 1);
    const auto inproperTor =
        MolTransforms::getDihedralDeg(mol->getConformer(), 2, 0, 1, 3);
    CHECK_THAT(std::fabs(inproperTor),
               Catch::Matchers::WithinAbs(180.0, 1.e-4));
  }
  SECTION("Inproper torsion CC") {
    const auto mol = embedInitialCoordinates("CC", 1);
    auto inproperTor =
        MolTransforms::getDihedralDeg(mol->getConformer(), 2, 0, 1, 3);
    CHECK_THAT(std::fabs(inproperTor), Catch::Matchers::WithinAbs(120, 1.e-1));
    inproperTor =
        MolTransforms::getDihedralDeg(mol->getConformer(), 2, 0, 1, 4);
    CHECK_THAT(std::fabs(inproperTor), Catch::Matchers::WithinAbs(120, 1.e-1));
    inproperTor =
        MolTransforms::getDihedralDeg(mol->getConformer(), 3, 0, 1, 4);
    CHECK_THAT(std::fabs(inproperTor), Catch::Matchers::WithinAbs(120, 1.e-1));
  }
  SECTION("Constraint torsion C=C") {
    const auto mol = embedInitialCoordinates("C=C", 100);
    unsigned int numCis = 0, numTrans = 0;
    for (unsigned int confId : std::views::iota(0, 100)) {
      const auto torsion =
          MolTransforms::getDihedralDeg(mol->getConformer(confId), 2, 0, 1, 4);
      const auto torsion2 =
          MolTransforms::getDihedralDeg(mol->getConformer(confId), 2, 0, 1, 5);
      if (std::fabs(torsion) < 90) {
        CHECK_THAT(std::fabs(torsion), Catch::Matchers::WithinAbs(0.0, 1.e-4));
        CHECK_THAT(std::fabs(torsion2),
                   Catch::Matchers::WithinAbs(180.0, 1.e-4));
        numCis++;
      } else {
        CHECK_THAT(std::fabs(torsion),
                   Catch::Matchers::WithinAbs(180.0, 1.e-4));
        CHECK_THAT(std::fabs(torsion2), Catch::Matchers::WithinAbs(0.0, 1.e-4));
        numTrans++;
      }
    }
    CHECK(numCis > 0);
    CHECK(numTrans > 0);
  }

  SECTION("Constraint torsion SS") {
    const auto mol = embedInitialCoordinates("SS", 1);
    const auto torsion =
        MolTransforms::getDihedralDeg(mol->getConformer(), 2, 0, 1, 3);
    CHECK_THAT(std::fabs(torsion), Catch::Matchers::WithinAbs(90, 1.e-4));
  }
  SECTION("Constraint torsion rings") {
    const auto mol = embedInitialCoordinates("C1CCCC1", 1);
    const auto &conf = mol->getConformer();
    unsigned int numConstrainedTorsions = 0;
    for (unsigned int i = 0; i < 5; ++i) {
      const auto torsion = MolTransforms::getDihedralDeg(
          conf, i, (i + 1) % 5, (i + 2) % 5, (i + 3) % 5);
      if (std::fabs(torsion) < 90 + 1.e-4) {
        ++numConstrainedTorsions;
      }
    }
    CHECK(numConstrainedTorsions >= 4);
  }
  SECTION("Unconstraint torsion in large rings") {
    const auto mol =
        embedInitialCoordinates("C1CCCCCCCCCCCCCCCCCCCCCCCCCCCCC1", 1);
    const auto &conf = mol->getConformer();
    const auto numRingAtoms = mol->getNumHeavyAtoms();
    bool hasUnconstrainedTorsion = false;
    for (unsigned int i = 0; i < numRingAtoms; ++i) {
      const auto torsion = MolTransforms::getDihedralDeg(
          conf, i, (i + 1) % numRingAtoms, (i + 2) % numRingAtoms,
          (i + 3) % numRingAtoms);
      if (std::fabs(torsion) > 120.0) {
        hasUnconstrainedTorsion = true;
        break;
      }
    }
    CHECK(hasUnconstrainedTorsion);
  }
  SECTION("Constraint torsion in aromats") {
    const auto mol = embedInitialCoordinates("c1ccccc1", 1);
    const auto &conf = mol->getConformer();
    constexpr unsigned int numRingAtoms = 6;
    for (unsigned int i = 0; i < numRingAtoms; ++i) {
      CHECK_THAT(MolTransforms::getAngleDeg(conf, i, (i + 1) % numRingAtoms,
                                            (i + 2) % numRingAtoms),
                 Catch::Matchers::WithinAbs(120.0, 1.e-6));
      CHECK_THAT(MolTransforms::getDihedralDeg(conf, i, (i + 1) % numRingAtoms,
                                               (i + 2) % numRingAtoms,
                                               (i + 3) % numRingAtoms),
                 Catch::Matchers::WithinAbs(0.0, 1.e-4));
    }
  }
}

TEST_CASE("PR #9730") {
  SECTION("carbamide") {
    auto mol = "NC(=O)NC"_smiles;
    MolOps::addHs(*mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    CHECK(bm->getUpperBound(0, 4) - bm->getLowerBound(0, 4) > 0.2);
    auto ps = DGeomHelpers::ETKDGv4;
    ps.randomSeed = 0xC0FFEE;
    ps.useLegacyImplementation = GENERATE(true, false);

    CHECK(!allTrans(*mol, ps, 0, 1, 3, 4));
    CHECK(!allCis(*mol, ps, 0, 1, 3, 4));
  }

  SECTION("Esters") {
    // esters should be still forced to be trans
    auto mol = "NC(=O)OC"_smiles;
    MolOps::addHs(*mol);
    DistGeom::BoundsMatPtr bm{new DistGeom::BoundsMatrix(mol->getNumAtoms())};
    DGeomHelpers::initBoundsMat(bm, 0.0, 1000.0);
    DGeomHelpers::setTopolBounds(*mol, bm);

    CHECK(bm->getUpperBound(0, 4) - bm->getLowerBound(0, 4) <= 0.2);

    auto ps = DGeomHelpers::ETKDGv4;
    ps.randomSeed = 0xC0FFEE;
    ps.useLegacyImplementation = GENERATE(true, false);

    CHECK(allTrans(*mol, ps, 0, 1, 3, 4));
  }
}

TEST_CASE("Issue 9694") {
  const auto smiles = "CSSC";
  auto mol = embedInitialCoordinates(smiles, 100);
  unsigned int numPos = 0;
  for (unsigned int i = 0; i < mol->getNumConformers(); ++i) {
    const auto &conf = mol->getConformer(i);
    auto torsion = MolTransforms::getDihedralDeg(conf, 0, 1, 2, 3);
    CHECK_THAT(std::abs(torsion), Catch::Matchers::WithinAbs(90.0, 1.e-1));
    numPos += (torsion > 0u);
  }
  unsigned int numNeg = mol->getNumConformers() - numPos;
  CHECK(numPos);
  CHECK(numNeg);
}

TEST_CASE("Z-Matrix Chirality") {
  SECTION("tetrahedral stereochemistry") {
    const auto smiles = GENERATE("F[C@H](Cl)Br", "F[C@@H](Cl)Br");
    std::unique_ptr<ROMol> mol = embedInitialCoordinates(smiles, 1);

    const auto center = mol->getAtomWithIdx(1);
    REQUIRE(center->getChiralTag() != Atom::CHI_UNSPECIFIED);
    const auto &conf = mol->getConformer();
    std::vector<const Atom *> neighbors;
    for (const auto neighbor : mol->atomNeighbors(center)) {
      neighbors.push_back(neighbor);
    }
    REQUIRE(neighbors.size() == 4);
    if (center->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW) {
      std::swap(neighbors[0], neighbors[1]);
    }
    const auto p0 = conf.getAtomPos(neighbors[0]->getIdx()) -
                    conf.getAtomPos(center->getIdx());
    const auto p1 = conf.getAtomPos(neighbors[1]->getIdx()) -
                    conf.getAtomPos(center->getIdx());
    const auto p2 = conf.getAtomPos(neighbors[2]->getIdx()) -
                    conf.getAtomPos(center->getIdx());
    CHECK(p0.dotProduct(p1.crossProduct(p2)) > 0);
  }
  SECTION("tetrahedral stereochemistry [rings]") {
    const auto smiles = GENERATE("CC1C[C@@H](Br)CCC1", "CC1C[C@H](Br)CCC1");
    std::unique_ptr<ROMol> mol = embedInitialCoordinates(smiles, 1);

    const auto center = mol->getAtomWithIdx(3);
    REQUIRE(center->getChiralTag() != Atom::CHI_UNSPECIFIED);
    const auto &conf = mol->getConformer();
    std::vector<const Atom *> neighbors;
    for (const auto neighbor : mol->atomNeighbors(center)) {
      neighbors.push_back(neighbor);
    }
    REQUIRE(neighbors.size() == 4);
    if (center->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW) {
      std::swap(neighbors[0], neighbors[1]);
    }
    const auto p0 = conf.getAtomPos(neighbors[0]->getIdx()) -
                    conf.getAtomPos(center->getIdx());
    const auto p1 = conf.getAtomPos(neighbors[1]->getIdx()) -
                    conf.getAtomPos(center->getIdx());
    const auto p2 = conf.getAtomPos(neighbors[2]->getIdx()) -
                    conf.getAtomPos(center->getIdx());
    CHECK(p0.dotProduct(p1.crossProduct(p2)) > 0);
  }
}
TEST_CASE("MMFFBounds") {
  SECTION("Correct 12/13") {
    auto mol = "CCC"_smiles;
    MolOps::addHs(*mol);
    DistGeom::BoundsMatPtr mmat;
    mmat.reset(new DistGeom::BoundsMatrix(mol->getNumAtoms()));
    DGeomHelpers::initBoundsMat(mmat);
    DGeomHelpers::setTopolBounds(*mol, mmat, true, false, false, true, true,
                                 true, DGeomHelpers::EmbedFF::MMFF);
    auto params = MMFF::MMFFMolProperties(*mol);
    SECTION("Bonds") {
      MMFF::MMFFBond bondProps;
      unsigned int bOrder = mol->getBondBetweenAtoms(0, 1)->getBondType();
      params.getMMFFBondStretchParams(*mol, 0, 1, bOrder, bondProps);
      CHECK(mmat->getUpperBound(0, 1) == bondProps.r0 + 0.01);
      CHECK(mmat->getLowerBound(0, 1) == bondProps.r0 - 0.01);
    }
    SECTION("Angles") {
      MMFF::MMFFBond bondProps;
      unsigned int bOrder = mol->getBondBetweenAtoms(0, 1)->getBondType();
      params.getMMFFBondStretchParams(*mol, 0, 1, bOrder, bondProps);
      double r0 = bondProps.r0;
      unsigned int angleType;
      MMFF::MMFFAngle aProp;
      params.getMMFFAngleBendParams(*mol, 0, 1, 2, angleType, aProp);
      double ubr = r0 + 0.01;
      double lbr = r0 - 0.01;
      double ub = std::sqrt(
          2 * ubr * ubr *
          (1 - std::cos(aProp.theta0 * std::numbers::pi / 180.0 + 0.035)));
      double lb = std::sqrt(
          2 * lbr * lbr *
          (1 - std::cos(aProp.theta0 * std::numbers::pi / 180.0 - 0.035)));
      CHECK(mmat->getUpperBound(0, 2) == ub);
      CHECK(mmat->getLowerBound(0, 2) == lb);
    }
  }
  SECTION("Fallback to UFF if fails") {
    auto mol = "CCB"_smiles;
    MolOps::addHs(*mol);
    DistGeom::BoundsMatPtr mmat;
    mmat.reset(new DistGeom::BoundsMatrix(mol->getNumAtoms()));
    DGeomHelpers::initBoundsMat(mmat);
    DGeomHelpers::setTopolBounds(*mol, mmat, true, false, false, true, true,
                                 true, DGeomHelpers::EmbedFF::MMFF);
    auto [params, s] = UFF::getAtomTypes(*mol);
    auto bOrder = mol->getBondBetweenAtoms(0, 1)->getBondTypeAsDouble();
    double r0 = ForceFields::UFF::Utils::calcBondRestLength(bOrder, params[0],
                                                            params[1]);
    CHECK(mmat->getUpperBound(0, 1) == r0 + 0.01);
    CHECK(mmat->getLowerBound(0, 1) == r0 - 0.01);
  }
}

TEST_CASE("Issue - 9719") {
  auto mol = R"CTAB(
     RDKit          3D

 54 55  0  0  0  0  0  0  0  0999 V2000
    4.6293   -6.5758   -9.0509 O   0  0  0  0  0  0  0  0  0  0  0  0
    3.7472   -5.9349   -9.5587 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.6621   -5.5462   -8.8853 O   0  0  0  0  0  0  0  0  0  0  0  0
    3.7678   -5.5013  -10.9872 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5878   -5.9653   -7.5057 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.7885   -4.7276  -11.4730 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.9599   -5.9981  -11.7726 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.6455   -4.2793  -12.9061 C   0  0  2  0  0  0  0  0  0  0  0  0
    4.7631   -7.3717  -12.4551 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.6066   -2.7508  -13.0080 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3859   -4.9850  -13.5131 C   0  0  1  0  0  0  0  0  0  0  0  0
    3.5839   -7.3765  -13.3835 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.6831   -2.0418  -13.3831 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2810   -2.1386  -12.6357 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.1018   -4.2392  -13.2245 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5664   -5.2776  -15.0261 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.4773   -6.8664  -14.6200 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.7259   -0.5302  -13.4067 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.9957   -2.6401  -13.8096 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.1472   -2.7511  -13.4610 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.9707   -4.8521  -12.7654 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0999   -6.7020  -15.2435 C   0  0  2  0  0  0  0  0  0  0  0  0
    4.6544   -6.2885  -15.3531 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.1083   -6.9581  -16.6680 O   0  0  0  0  0  0  0  0  0  0  0  0
    5.7049   -5.9860  -14.8302 O   0  0  0  0  0  0  0  0  0  0  0  0
    4.4909   -6.0992  -16.6549 O   0  0  0  0  0  0  0  0  0  0  0  0
    3.2547   -5.4765   -6.9796 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.7664   -6.9273   -7.4467 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.6926   -5.7771   -7.1548 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.1244   -4.4349  -10.8599 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.1794   -5.3291  -12.4686 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.7365   -6.0584  -11.1614 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.4483   -4.5997  -13.4088 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.6339   -8.0650  -11.7604 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.5803   -7.6013  -12.9655 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.3089   -5.8723  -13.0581 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.8027   -7.8006  -13.0482 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.3129   -1.1617  -12.7929 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.1068   -2.2890  -11.6729 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.1998   -4.6241  -15.4159 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.6968   -5.1760  -15.4884 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.8535   -0.1744  -13.1374 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.9385   -0.2236  -14.3128 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.4140   -0.2132  -12.7847 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.4069   -3.1014  -13.0489 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.5929   -1.9285  -14.1217 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.8424   -3.2800  -14.5357 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.2963   -2.5690  -14.4226 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7162   -2.3437  -13.1986 H   0  0  0  0  0  0  0  0  0  0  0  0
   -1.7555   -4.3531  -12.5702 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.9593   -5.7919  -12.6299 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.4731   -7.3474  -14.8070 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.0423   -7.7881  -16.7677 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.7636   -6.4418  -16.8986 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  2  3  1  0
  2  4  1  0
  3  5  1  0
  4  6  2  0
  4  7  1  0
  6  8  1  0
  7  9  1  0
  8 10  1  0
  8 11  1  0
  9 12  1  0
 10 13  2  3
 10 14  1  0
 11 15  1  0
 11 16  1  0
 12 17  2  0
 13 18  1  0
 13 19  1  0
 14 20  1  0
 15 21  2  0
 16 22  1  0
 17 23  1  0
 22 24  1  0
 23 25  2  0
 23 26  1  0
 15 20  1  0
 17 22  1  0
  5 27  1  0
  5 28  1  0
  5 29  1  0
  6 30  1  0
  7 31  1  0
  7 32  1  0
  8 33  1  6
  9 34  1  0
  9 35  1  0
 11 36  1  1
 12 37  1  0
 14 38  1  0
 14 39  1  0
 16 40  1  0
 16 41  1  0
 18 42  1  0
 18 43  1  0
 18 44  1  0
 19 45  1  0
 19 46  1  0
 19 47  1  0
 20 48  1  0
 20 49  1  0
 21 50  1  0
 21 51  1  0
 22 52  1  1
 24 53  1  0
 26 54  1  0
M  END)CTAB"_ctab;
  REQUIRE(mol);
  MolOps::addHs(*mol);
  DistGeom::BoundsMatPtr mmat;
  mmat.reset(new DistGeom::BoundsMatrix(mol->getNumAtoms()));
  DGeomHelpers::initBoundsMat(mmat);
  DGeomHelpers::setTopolBounds(*mol, mmat);

  // 21-16-11-8 should be TRANS
  // 22-16-11-8 should be CIS
  // 21-16-11-36 CIS
  // 22-16-11-36 TRANS

  CHECK_THAT(mmat->getUpperBound(21, 8),
             Catch::Matchers::WithinAbs(mmat->getUpperBound(22, 36), 5.e-1));
  CHECK(mmat->getUpperBound(21, 8) > 3.5);  // TRANS
  CHECK(mmat->getUpperBound(22, 8) < 3.0);  // CIS
  CHECK_THAT(mmat->getUpperBound(22, 8),
             Catch::Matchers::WithinAbs(mmat->getUpperBound(21, 36), 5.e-1));
  CHECK_THAT(mmat->getLowerBound(21, 8),
             Catch::Matchers::WithinAbs(mmat->getLowerBound(22, 36), 5.e-1));
  CHECK_THAT(mmat->getLowerBound(22, 8),
             Catch::Matchers::WithinAbs(mmat->getLowerBound(21, 36), 5.e-1));
}

TEST_CASE("providing additional chiral sets while embedding") {
  // values used in the code:
  constexpr double chiralVolumeMin = 5.0;
  constexpr double chiralVolumeMax = 100.0;
  SECTION("basics") {
    auto m1 = "I[C@](Cl)(Br)F"_smiles;
    REQUIRE(m1);
    auto m2 = "I[C](Cl)(Br)F"_smiles;
    REQUIRE(m2);
    RWMol m3(*m2);

    auto params = DGeomHelpers::ETKDGv4;
    params.randomSeed = 0xf00d;
    params.enforceChirality = true;

    DGeomHelpers::EmbedMolecule(*m1, params);
    MolOps::assignStereochemistryFrom3D(*m1);

    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        1, 0, 2, 3, 4, chiralVolumeMin, chiralVolumeMax));
    DGeomHelpers::EmbedMolecule(*m2, params);
    MolOps::assignStereochemistryFrom3D(*m2);

    // Swap to a negative chiral volume:
    params.additionalChiralSets.clear();
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        1, 0, 2, 3, 4, -chiralVolumeMax, -chiralVolumeMin));
    DGeomHelpers::EmbedMolecule(m3, params);
    MolOps::assignStereochemistryFrom3D(m3);

    CHECK(m1->getAtomWithIdx(1)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);
    CHECK(m2->getAtomWithIdx(1)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);
    CHECK(m3.getAtomWithIdx(1)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CW);
  }

  SECTION("bad input handling") {
    auto m1 = "I[C](Cl)(Br)F"_smiles;
    REQUIRE(m1);
    auto params = DGeomHelpers::ETKDGv4;
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        1, 0, 2, 3, 8, chiralVolumeMin, chiralVolumeMax));
    CHECK_THROWS_AS(DGeomHelpers::EmbedMolecule(*m1, params),
                    ValueErrorException);
  }

  SECTION("duplicate handling") {
    auto m1 = "I[C@](Cl)(Br)F"_smiles;
    REQUIRE(m1);
    auto params = DGeomHelpers::ETKDGv4;
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        1, 0, 2, 3, 4, chiralVolumeMin, chiralVolumeMax));
    CHECK_THROWS_AS(DGeomHelpers::EmbedMolecule(*m1, params),
                    ValueErrorException);
    // the check is order independent
    params.additionalChiralSets.clear();
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        1, 0, 3, 2, 4, chiralVolumeMin, chiralVolumeMax));
    CHECK_THROWS_AS(DGeomHelpers::EmbedMolecule(*m1, params),
                    ValueErrorException);
  }

  SECTION("duplicate handling on input") {
    auto m1 = "I[C](Cl)(Br)F"_smiles;
    REQUIRE(m1);
    auto params = DGeomHelpers::ETKDGv4;
    params.additionalChiralSets.clear();
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        1, 0, 3, 2, 4, chiralVolumeMin, chiralVolumeMax));
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        1, 0, 3, 2, 4, chiralVolumeMin, chiralVolumeMax));
    CHECK_THROWS_AS(DGeomHelpers::EmbedMolecule(*m1, params),
                    ValueErrorException);
  }

  SECTION("two chiral sets") {
    auto m1 = "I[C](Cl)(Br)O[C](F)(Cl)Br"_smiles;
    REQUIRE(m1);

    auto params = DGeomHelpers::ETKDGv4;
    params.randomSeed = 0xf00d;
    params.enforceChirality = true;
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        1, 0, 2, 3, 4, chiralVolumeMin, chiralVolumeMax));
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        5, 4, 6, 7, 8, chiralVolumeMin, chiralVolumeMax));
    CHECK(DGeomHelpers::EmbedMolecule(*m1, params) == 0);
    MolOps::assignStereochemistryFrom3D(*m1);
    CHECK(m1->getAtomWithIdx(1)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);
    CHECK(m1->getAtomWithIdx(5)->getChiralTag() == Atom::CHI_TETRAHEDRAL_CCW);
  }

  SECTION("JSON handling") {
    auto params = DGeomHelpers::ETKDGv4;
    params.randomSeed = 0xf00d;
    params.enforceChirality = true;
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        1, 0, 2, 3, 4, chiralVolumeMin, chiralVolumeMax));
    params.additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
        5, 4, 6, 7, 8, -chiralVolumeMax, -chiralVolumeMin));
    auto json = DGeomHelpers::embedParametersToJSON(params);
    CHECK(json.find("additionalChiralSets") != std::string::npos);

    DGeomHelpers::EmbedParameters newParams;
    DGeomHelpers::updateEmbedParametersFromJSON(newParams, json);
    CHECK(newParams.additionalChiralSets.size() == 2);
    CHECK(newParams.additionalChiralSets[0]->d_idx0 == 1);
    CHECK(newParams.additionalChiralSets[0]->d_idx1 == 0);
    CHECK(newParams.additionalChiralSets[0]->d_idx2 == 2);
    CHECK(newParams.additionalChiralSets[0]->d_idx3 == 3);
    CHECK(newParams.additionalChiralSets[0]->d_idx4 == 4);
    CHECK(newParams.additionalChiralSets[0]->d_volumeLowerBound ==
          chiralVolumeMin);
    CHECK(newParams.additionalChiralSets[0]->d_volumeUpperBound ==
          chiralVolumeMax);
    CHECK(newParams.additionalChiralSets[0]->d_structureFlags == 0);
    CHECK(newParams.additionalChiralSets[1]->d_idx0 == 5);
    CHECK(newParams.additionalChiralSets[1]->d_idx1 == 4);
    CHECK(newParams.additionalChiralSets[1]->d_idx2 == 6);
    CHECK(newParams.additionalChiralSets[1]->d_idx3 == 7);
    CHECK(newParams.additionalChiralSets[1]->d_idx4 == 8);
    CHECK(newParams.additionalChiralSets[1]->d_volumeLowerBound ==
          -chiralVolumeMax);
    CHECK(newParams.additionalChiralSets[1]->d_volumeUpperBound ==
          -chiralVolumeMin);
    CHECK(newParams.additionalChiralSets[1]->d_structureFlags == 0);

    std::string updateJSON =
        R"JSON({"additionalChiralSets":[{"d_idx0":"1","d_idx1":"0","d_idx2":"2","d_idx3":"3","d_idx4":"4",
    "d_volumeLowerBound":"-5","d_volumeUpperBound":"-10","d_structureFlags":"0"}]
    })JSON";
    CHECK_THROWS_AS(
        DGeomHelpers::updateEmbedParametersFromJSON(newParams, updateJSON),
        std::invalid_argument);
  }
}

TEST_CASE("all-in-one ETKDG checks the total improper energy") {
  // DMF with the amide N and its neighbours pinned 8 degrees out of plane:
  // no single improper term exceeds its limit, but the total does
  auto mol = "CN(C)C=O"_smiles;
  REQUIRE(mol);
  MolOps::addHs(*mol);
  const double phi = 8.0 * std::numbers::pi / 180.0;
  std::map<int, RDGeom::Point3D> cmap{{1, RDGeom::Point3D(0, 0, 0)}};
  const std::vector<unsigned int> nbrs{0, 2, 3};
  for (unsigned int i = 0; i < nbrs.size(); ++i) {
    const double t = 2.0 * std::numbers::pi * i / 3.0;
    cmap[nbrs[i]] = RDGeom::Point3D(1.45 * std::cos(phi) * std::cos(t),
                                    1.45 * std::cos(phi) * std::sin(t),
                                    1.45 * std::sin(phi));
  }
  auto ps = DGeomHelpers::ETKDGv3;
  ps.useLegacyImplementation = false;
  ps.randomSeed = 42;
  ps.useRandomCoords = true;
  ps.coordMap = &cmap;
  ps.maxIterations = 200;
  ps.trackFailures = true;
  // like the legacy implementation, every attempt must be rejected
  CHECK(DGeomHelpers::EmbedMolecule(*mol, ps) == -1);
  CHECK(ps.failures[DGeomHelpers::EmbedFailureCauses::KTERM_VIOLATION] > 0);
}

TEST_CASE("Inconsistent stereo bonds (see PR #9734)") {
  auto mol = "c12ccccc1CCCCCCCCCCCCCCCC2"_smiles;
  REQUIRE(mol);
  MolOps::addHs(*mol);
  DistGeom::BoundsMatPtr mmat;
  mmat.reset(new DistGeom::BoundsMatrix(mol->getNumAtoms()));
  DGeomHelpers::initBoundsMat(mmat);
  DGeomHelpers::setTopolBounds(*mol, mmat);

  // 1-0-5-4 should be CIS
  // 21-0-5-6 should be CIS
  // 21-0-5-4 TRANS
  // 1-0-5-4 TRANS

  CHECK_THAT(mmat->getUpperBound(21, 6),
             Catch::Matchers::WithinAbs(mmat->getUpperBound(1, 4), 25.e-2));
  CHECK_THAT(mmat->getUpperBound(1, 6),
             Catch::Matchers::WithinAbs(mmat->getUpperBound(21, 4), 25.e-2));
  CHECK(mmat->getUpperBound(21, 4) > 3.5);  // TRANS
  CHECK(mmat->getUpperBound(21, 6) < 3.0);  // CIS
  CHECK(mmat->getLowerBound(21, 4) > 3.5);  // TRANS
  CHECK(mmat->getLowerBound(21, 6) < 3.0);  // CIS
}

TEST_CASE("highly strained chiral centers") {
  std::vector<std::pair<std::string, int>> smileses = {
      // structures from the COD or derived from COD structures
      {"COC(=O)[C@@]1(c2ccccc2C(F)(F)F)[C@@H]2OC3(C=CC(=O)C=C3)[C@@]21c1ccc(F)cc1",
       0},
      {"COC(=O)[C@@]1(c2ccccc2C(F)(F)F)[C@H]2OC3(C=CC(=O)C=C3)[C@@]21c1ccc(F)cc1",
       -1},
      {"c1ccccc1[C@]12C[C@]1(C2)S(=O)(=O)c1ccccc1", 0},
      {"c1ccccc1[C@]12C[C@@]1(C2)S(=O)(=O)c1ccccc1", -1},
      // example from the EnumerateStereoisomers tests
      {"F[C@]12C[C@@]1(Cl)C[C@@H](/C=C/Br)O2", 0},
      {"F[C@]12C[C@]1(Cl)C[C@@H](/C=C/Br)O2", -1},
      // example from ricrogz
      {"C1C[N]2[C@H]3C[C@]32C1", 0},
      {"C1C[N]2[C@@H]3C[C@]32C1", -1},

      //
  };

  auto ps = DGeomHelpers::ETKDGv3;
  ps.randomSeed = 0xf00d;
  ps.initialEmbeddingMode =
      DGeomHelpers::InitialEmbeddingMode::INTERNAL_COORDINATE_EMBEDDING;
  ps.maxIterations = 10;
  for (const auto &[smiles, result] : smileses) {
    INFO("Processing SMILES: " << smiles);
    auto mol = v2::SmilesParse::MolFromSmiles(smiles);
    REQUIRE(mol);
    MolOps::addHs(*mol);
    CHECK(DGeomHelpers::EmbedMolecule(*mol, ps) == result);
  }
}

TEST_CASE(
    "Github #9850: setLowerBoundVDW handles H-bond donors/acceptors at atom index 0") {
  auto mol1 = "O=Cc1ccccc1O"_smiles;  // carbonyl O is atom 0
  REQUIRE(mol1);
  MolOps::addHs(*mol1);
  const auto n = mol1->getNumAtoms();

  std::vector<unsigned int> perm(n);
  std::iota(perm.begin(), perm.end(), 0);
  std::swap(perm[0], perm[1]);  // move carbonyl O to atom 1
  std::unique_ptr<ROMol> mol2(MolOps::renumberAtoms(*mol1, perm));

  DistGeom::BoundsMatPtr b1(new DistGeom::BoundsMatrix(n));
  DGeomHelpers::initBoundsMat(b1);
  DGeomHelpers::setTopolBounds(*mol1, b1, true, false, true, true);
  REQUIRE(DistGeom::triangleSmoothBounds(b1));

  DistGeom::BoundsMatPtr b2(new DistGeom::BoundsMatrix(n));
  DGeomHelpers::initBoundsMat(b2);
  DGeomHelpers::setTopolBounds(*mol2, b2, true, false, true, true);
  REQUIRE(DistGeom::triangleSmoothBounds(b2));

  CHECK_THAT(b1->getLowerBound(0, 14), Catch::Matchers::WithinAbs(1.8, 1e-4));
  CHECK_THAT(b2->getLowerBound(1, 14), Catch::Matchers::WithinAbs(1.8, 1e-4));
  for (unsigned int u = 0; u < n; ++u) {
    for (unsigned int v = 0; v < n; ++v) {
      const unsigned int u2 = (u == 0) ? 1 : ((u == 1) ? 0 : u);
      const unsigned int v2 = (v == 0) ? 1 : ((v == 1) ? 0 : v);
      CHECK_THAT(b1->getLowerBound(u, v),
                 Catch::Matchers::WithinAbs(b2->getLowerBound(u2, v2), 1e-6));
      CHECK_THAT(b1->getUpperBound(u, v),
                 Catch::Matchers::WithinAbs(b2->getUpperBound(u2, v2), 1e-6));
    }
  }
}
