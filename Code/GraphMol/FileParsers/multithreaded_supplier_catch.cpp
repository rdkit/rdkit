//
//  Copyright (c) 2024 Greg Landrum
//  All rights reserved.
//
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "RDGeneral/test.h"
#include <algorithm>
#include <sstream>
#include <string>
#include <vector>
#include <catch2/catch_all.hpp>
#include <RDGeneral/Invariant.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/FileParsers/MolWriters.h>
#include <GraphMol/SmilesParse/SmilesParse.h>

#include <sstream>
#include <GraphMol/FileParsers/MultithreadedMolSupplier.h>
#include <GraphMol/FileParsers/MultithreadedSDMolSupplier.h>
#include <GraphMol/FileParsers/MultithreadedSmilesMolSupplier.h>

using namespace RDKit;

TEST_CASE("multithreaded supplier destruction without reading") {
  v2::FileParsers::MultithreadedMolSupplier::Parameters params;
  params.numWriterThreads = 4;
  std::string rdbase = getenv("RDBASE");
  std::string sdpath = rdbase + "/Data/NCI/first_200.props.sdf";
  auto sdsuppl = v2::FileParsers::MultithreadedSDMolSupplier(sdpath, params);
}

TEST_CASE("callbacks SDF") {
  v2::FileParsers::MultithreadedMolSupplier::Parameters params;
  params.numWriterThreads = 4;
  std::string rdbase = getenv("RDBASE");
  std::string sdpath = rdbase + "/Data/NCI/first_200.props.sdf";
  auto sdsuppl = v2::FileParsers::MultithreadedSDMolSupplier(sdpath, params);
  // std::string smiPath = rdbase + "/Data/NCI/first_5K.smi";
  // auto smisuppl =
  //     v2::FileParsers::MultithreadedSmilesMolSupplier(smiPath, params);
  // {
  //   std::string smiPath = rdbase + "/Data/NCI/first_5K.smi";
  //   auto suppl =
  //       v2::FileParsers::MultithreadedSmilesMolSupplier(smiPath, params);
  // }
  SECTION("nextCallback") {
    std::map<unsigned int, unsigned int> callbackNats;
    auto callback =
        [&](RWMol &mol,
            const v2::FileParsers::MultithreadedMolSupplier &suppl) {
          callbackNats[suppl.getLastRecordId()] = mol.getNumAtoms();
        };
    auto &suppl = sdsuppl;
    suppl.setNextCallback(callback);
    unsigned int nMols = 0;
    while (!suppl.atEnd()) {
      auto mol = suppl.next();
      if (!mol) {
        continue;
      }
      auto nats = mol->getNumAtoms();
      CHECK(callbackNats[suppl.getLastRecordId()] == nats);
      ++nMols;
    }
    CHECK(nMols == callbackNats.size());
  }
  SECTION("nextCallbackException") {
    std::map<unsigned int, unsigned int> callbackNats;
    auto callback =
        [&](RWMol &,
            const v2::FileParsers::MultithreadedMolSupplier &) {
          throw std::runtime_error(
              "This is not the callback you are looking for");
        };
    auto &suppl = sdsuppl;
    suppl.setNextCallback(callback);
    while (!suppl.atEnd()) {
      auto mol = suppl.next();
      if (!mol) {
        continue;
      }
      // Check some arbitrary property present in all molecules in test file
      // just to make sure we got *something*.
      CHECK(mol->hasProp("AMW"));
    }
  }
  SECTION("writeCallback") {
    auto callback = [](RWMol &mol, const std::string &, unsigned int recordId) {
      MolOps::addHs(mol);
      mol.setProp("recordId", recordId);
    };
    auto &suppl = sdsuppl;
    suppl.setWriteCallback(callback);
    while (!suppl.atEnd()) {
      auto mol = suppl.next();
      if (!mol) {
        continue;
      }

      CHECK(!MolOps::needsHs(*mol));
      CHECK(mol->hasProp("recordId"));
      CHECK(mol->getProp<unsigned int>("recordId") == suppl.getLastRecordId());
    }
  }
  SECTION("writeCallbackException") {
    auto callback = [](RWMol &, const std::string &, unsigned int) {
      throw std::runtime_error("You cannot pass!");
    };
    auto &suppl = sdsuppl;
    suppl.setWriteCallback(callback);
    while (!suppl.atEnd()) {
      auto mol = suppl.next();
      if (!mol) {
        continue;
      }
      CHECK(mol->hasProp("AMW"));
    }
  }
  SECTION("readCallback") {
    auto callback = [](const std::string &sdf, unsigned int recordId) {
      auto res = sdf;
      auto pos = sdf.find("$$$$");
      if (pos == std::string::npos) {
        return res;
      }
      res.replace(pos, 4,
                  std::string(">  <recordId>\n") + std::to_string(recordId) +
                      "\n\n$$$$");
      return res;
    };
    auto &suppl = sdsuppl;

    suppl.setReadCallback(callback);
    while (!suppl.atEnd()) {
      auto mol = suppl.next();
      if (!mol) {
        continue;
      }
      CHECK(mol->hasProp("recordId"));
      CHECK(mol->getProp<unsigned int>("recordId") == suppl.getLastRecordId());
    }
  }
  SECTION("readCallbackException") {
    auto callback = [](const std::string &, unsigned int) -> std::string {
      throw std::runtime_error("I'm Sorry Dave. I'm afraid I can't do that.");
    };
    auto &suppl = sdsuppl;

    suppl.setReadCallback(callback);
    while (!suppl.atEnd()) {
      auto mol = suppl.next();
      if (!mol) {
        continue;
      }
      CHECK(mol->hasProp("AMW"));
    }
  }
}

TEST_CASE("callbacks smiles") {
  v2::FileParsers::MultithreadedMolSupplier::Parameters params;
  params.numWriterThreads = 4;
  std::string rdbase = getenv("RDBASE");
  std::string smiPath = rdbase + "/Data/NCI/first_5K.smi";
  auto suppl = v2::FileParsers::MultithreadedSmilesMolSupplier(smiPath, params);
  SECTION("nextCallback") {
    std::map<unsigned int, unsigned int> callbackNats;
    auto callback =
        [&](RWMol &mol,
            const v2::FileParsers::MultithreadedMolSupplier &suppl) {
          callbackNats[suppl.getLastRecordId()] = mol.getNumAtoms();
        };
    suppl.setNextCallback(callback);
    unsigned int nMols = 0;
    while (!suppl.atEnd()) {
      auto mol = suppl.next();
      if (!mol) {
        continue;
      }
      auto nats = mol->getNumAtoms();
      CHECK(callbackNats[suppl.getLastRecordId()] == nats);
      ++nMols;
    }
    CHECK(nMols == callbackNats.size());
  }
  SECTION("writeCallback") {
    auto callback = [](RWMol &mol, const std::string &, unsigned int recordId) {
      MolOps::addHs(mol);
      mol.setProp("recordId", recordId);
    };
    suppl.setWriteCallback(callback);
    while (!suppl.atEnd()) {
      auto mol = suppl.next();
      if (!mol) {
        continue;
      }

      CHECK(!MolOps::needsHs(*mol));
      CHECK(mol->hasProp("recordId"));
      CHECK(mol->getProp<unsigned int>("recordId") == suppl.getLastRecordId());
    }
  }
}

TEST_CASE("multithreaded smiles default names are line numbers") {
  // without a name column, molecules are named after the line they were read
  // from, the same as in the single-threaded SmilesMolSupplier. Without a
  // title line, "smiles" is read as a record and fails to parse.
  const std::string text = "# comment\n\nsmiles\nCC\n\nCCC\n";
  for (bool titleLine : {false, true}) {
    v2::FileParsers::SmilesMolSupplierParams smiParams;
    smiParams.nameColumn = -1;
    smiParams.titleLine = titleLine;

    v2::FileParsers::MultithreadedMolSupplier::Parameters params;
    params.numWriterThreads = 2;
    v2::FileParsers::MultithreadedSmilesMolSupplier mtSuppl(
        new std::istringstream(text), true, params, smiParams);
    std::vector<std::string> names;
    while (!mtSuppl.atEnd()) {
      auto mol = mtSuppl.next();
      if (mol) {
        names.push_back(mol->getProp<std::string>(common_properties::_Name));
      }
    }
    std::sort(names.begin(), names.end());
    CHECK(names == std::vector<std::string>{"3", "5"});
  }
}

TEST_CASE("atEnd stress", "[.][stress]") {
  v2::FileParsers::MultithreadedMolSupplier::Parameters params;
  params.numWriterThreads = 2;
  // keep the records in memory so parallel runs of this test cannot share a
  // file:
  std::string sdfText;
  {
    std::stringstream ss;
    RDKit::SDWriter w(&ss);
    for (int i = 0; i < 10; ++i) {
      std::unique_ptr<RDKit::RWMol> m(RDKit::SmilesToMol("CC"));
      w.write(*m);
    }
    sdfText = ss.str();
  }
  int bad = 0;
  int iters = 20000;
  for (int i = 0; i < iters; ++i) {
    v2::FileParsers::MultithreadedSDMolSupplier suppl(
        new std::istringstream(sdfText), true, params);
    int n = 0;
    while (!suppl.atEnd()) {
      auto m = suppl.next();
      if (m) {
        ++n;
      }
    }
    if (n != 10) {
      ++bad;
    }
  }
  INFO("bad reads: " << bad << " / " << iters);
  CHECK(bad == 0);
}
