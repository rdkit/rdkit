//
//  Copyright (C) 2020 Shrey Aryan
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <GraphMol/MonomerInfo.h>
#include <GraphMol/RDKitBase.h>
#include <RDGeneral/FileParseException.h>
#include <RDGeneral/RDLog.h>
#include <catch2/catch_all.hpp>

#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <fstream>
#include <map>
#include <memory>
#include <string>

#include "GeneralFileReader.h"

namespace io = boost::iostreams;
using namespace RDKit;
using namespace GeneralMolSupplier;

void testDetermineFormat() {
  std::string fname1 = "1kv1.maegz";
  std::string fname2 = "first_200.tpsa.csv";
  std::string fname3 = "esters.prop_name_trunc.sdf";
  std::string fname4 = "NCI_aids_few.sdf.gz";
  std::string fname5 = "t.o.o.m.a.n.y.dots.mae";
  std::string fname6 = "checkCaseSensitiveFormat.sDf.Gz";
  std::string fname7 = "something.sdfgz";

  std::string fileFormat, compressionFormat;

  determineFormat(fname1, fileFormat, compressionFormat);
  CHECK(fileFormat == "mae");
  CHECK(compressionFormat == "gz");

  determineFormat(fname2, fileFormat, compressionFormat);
  CHECK(fileFormat == "csv");
  CHECK(compressionFormat == "");

  determineFormat(fname3, fileFormat, compressionFormat);
  CHECK(fileFormat == "sdf");
  CHECK(compressionFormat == "");

  determineFormat(fname4, fileFormat, compressionFormat);
  CHECK(fileFormat == "sdf");
  CHECK(compressionFormat == "gz");

  determineFormat(fname5, fileFormat, compressionFormat);
  CHECK(fileFormat == "mae");
  CHECK(compressionFormat == "");

  determineFormat(fname6, fileFormat, compressionFormat);
  CHECK(fileFormat == "sdf");
  CHECK(compressionFormat == "gz");

  determineFormat(fname7, fileFormat, compressionFormat);
  CHECK(fileFormat == "sdf");
  CHECK(compressionFormat == "gz");
}

void testSdf() {
  //! Open uncompressed SDF file format
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/NCI_aids_few.sdf";
  struct SupplierOptions opt;
  opt.numWriterThreads = 1;
  auto sdsup = getSupplier(fname, opt);
  unsigned int i = 0;
  while (!sdsup->atEnd()) {
    auto nmol = sdsup->next();
    CHECK((nmol || sdsup->atEnd()));
    if (nmol) {
      CHECK(nmol->hasProp(common_properties::_Name));
      CHECK(nmol->hasProp("NCI_AIDS_Antiviral_Screen_Conclusion"));
      i++;
    }
  }
  CHECK(i == 16);

  //! Use Multithreaded Supplier
  struct SupplierOptions optConcurrent;
  optConcurrent.sanitize = false;
  optConcurrent.numWriterThreads = 2;
  auto sdsupMulti = getSupplier(fname, optConcurrent);
  i = 0;
  while (!sdsupMulti->atEnd()) {
    auto nmol = sdsupMulti->next();
    if (nmol) {
      CHECK(nmol->hasProp(common_properties::_Name));
      CHECK(nmol->hasProp("NCI_AIDS_Antiviral_Screen_Conclusion"));
      i++;
    }
  }
  CHECK(i == 16);

#ifdef RDK_USE_BOOST_IOSTREAMS
  //! Open compressed SDF file format
  fname = rdbase + "/Code/GraphMol/FileParsers/test_data/NCI_aids_few.sdf.gz";
  opt.takeOwnership = false;
  auto sdsup2 = getSupplier(fname, opt);
  i = 0;
  while (!sdsup2->atEnd()) {
    auto nmol = sdsup2->next();
    if (nmol) {
      CHECK(nmol->hasProp(common_properties::_Name));
      CHECK(nmol->hasProp("NCI_AIDS_Antiviral_Screen_Conclusion"));
      i++;
    }
  }
  CHECK(i == 16);
#endif
}

void testSmi() {
  //! Open uncompressed SMI file format, try .csv formats
  std::string mname;
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/fewSmi.2.csv";
  struct SupplierOptions opt_smi;
  opt_smi.takeOwnership = false;
  opt_smi.delimiter = ",";
  opt_smi.smilesColumn = 1;
  opt_smi.nameColumn = 0;
  opt_smi.titleLine = true;
  opt_smi.numWriterThreads = 1;
  auto sup = getSupplier(fname, opt_smi);
  unsigned int i = 0;
  while (!sup->atEnd()) {
    auto mol = sup->next();
    if (i == 3) {
      mol->getProp(common_properties::_Name, mname);
      CHECK(mname == "4");
      mol->getProp("TPSA", mname);
      CHECK(mname == "82.78");
    }
    if (mol) {
      i++;
    }
  }
  CHECK(i == 10);

  //! Use Multithreaded Supplier
  opt_smi.numWriterThreads = 2;
  auto supMulti = getSupplier(fname, opt_smi);
  i = 0;
  while (!supMulti->atEnd()) {
    auto mol = supMulti->next();
    if (mol) {
      i++;
    }
  }
  CHECK(i == 10);
}

void testMae() {
#ifdef RDK_BUILD_MAEPARSER_SUPPORT
  //! Open uncompressed MAE file format
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/props_test.mae";
  struct SupplierOptions opt;
  auto maesup = getSupplier(fname, opt);
  std::unique_ptr<ROMol> nmol(maesup->next());
  REQUIRE(nmol);

  //! Test mol properties
  CHECK(nmol->hasProp(common_properties::_Name));
  CHECK(nmol->hasProp("b_sd_chiral_flag"));
  CHECK(nmol->getProp<bool>("b_sd_chiral_flag") == false);
  CHECK(nmol->hasProp("i_sd_NSC"));
  CHECK(nmol->getProp<int>("i_sd_NSC") == 48);
  CHECK(nmol->hasProp("s_m_entry_name"));
  CHECK(nmol->getProp<std::string>("s_m_entry_name") == "NCI_aids_few.1");
  CHECK(nmol->hasProp("r_f3d_dummy"));
  CHECK(std::abs(nmol->getProp<double>("r_f3d_dummy") - 42.123) < 0.0001);

  //! Test atom properties
  CHECK(nmol->getNumAtoms() == 19);
  for (int i = 0; i < 19; ++i) {
    const auto *atom = nmol->getAtomWithIdx(i);

    //! The integer property is present for all atoms
    CHECK(atom->hasProp("i_m_minimize_atom_index"));
    CHECK(atom->getProp<int>("i_m_minimize_atom_index") == 1 + i);

    //! The bool property is only defined for i < 10
    if (i < 10) {
      CHECK(atom->hasProp("b_m_dummy"));
      CHECK(atom->getProp<bool>("b_m_dummy") == static_cast<bool>(i % 2));
    } else {
      CHECK(!atom->hasProp("b_m_dummy"));
    }

    //! The real property is only defined for i >= 10
    if (i >= 10) {
      CHECK(atom->hasProp("r_f3d_dummy"));
      CHECK(std::abs(atom->getProp<double>("r_f3d_dummy") - (19.1 - i)) <
                  0.0001);
    } else {
      CHECK(!atom->hasProp("r_f3d_dummy"));
    }

    //! All atoms have the string prop
    CHECK(atom->hasProp("s_m_dummy"));
    CHECK(atom->getProp<std::string>("s_m_dummy") ==
                std::to_string(19 - i));
  }
  CHECK(maesup->atEnd());
#ifdef RDK_USE_BOOST_IOSTREAMS
  //! Open compressed MAE file, .maegz format
  fname = rdbase + "/Code/GraphMol/FileParsers/test_data/1kv1.maegz";
  auto cmaesup = getSupplier(fname, opt);

  std::shared_ptr<ROMol> nmol2(cmaesup->next());
  const Atom *atom = nmol2->getAtomWithIdx(0);
  auto *info = (AtomPDBResidueInfo *)(atom->getMonomerInfo());
  CHECK(info->getResidueName() == "ARG ");
  CHECK(info->getChainId() == "A");
  CHECK(info->getResidueNumber() == 5);
#endif
#endif
}

void testTdt() {
  //! Open uncompressed TDT file
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/acd_few.tdt";
  struct SupplierOptions opt;
  opt.nameRecord = "PN";
  auto suppl = getSupplier(fname, opt);

  unsigned int i = 0;
  while (!suppl->atEnd()) {
    auto nmol = suppl->next();
    if (nmol) {
      std::string prop1, prop2;
      CHECK(nmol->getNumAtoms() > 0);
      CHECK(nmol->hasProp("PN"));
      CHECK(nmol->hasProp(common_properties::_Name));
      CHECK(nmol->hasProp("MFCD"));

      nmol->getProp("PN", prop1);
      nmol->getProp(common_properties::_Name, prop2);
      CHECK(prop1 == prop2);

      //! we didn't ask for 2D conformers, so there should be a property 2D:
      CHECK(nmol->hasProp(common_properties::TWOD));
      //! and no conformer:
      CHECK(!nmol->getNumConformers());

      i++;
    }
  }
  CHECK(i == 10);
}

TEST_CASE("General file reader") {
  RDLog::InitLogs();

  testDetermineFormat();

  testSdf();

  testSmi();

  testMae();

  testTdt();
}
