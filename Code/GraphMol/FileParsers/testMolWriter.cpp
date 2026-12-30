//
//   Copyright (C) 2002-2025 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>
#include <GraphMol/test_fixtures.h>
#include <GraphMol/RDKitBase.h>
#include <string>
#include <fstream>
#include <sstream>

#include "MolSupplier.h"
#include "MolWriters.h"
#include "FileParsers.h"
#include <RDGeneral/FileParseException.h>
#include <RDGeneral/StreamOps.h>
#include <RDGeneral/RDLog.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/CIPLabeler/CIPLabeler.h>

using namespace RDKit;

void testSmilesWriter() {
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/fewSmi.csv";
  SmilesMolSupplier *nSup = new SmilesMolSupplier(fname, ",", 1, 0, false);
  std::string oname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/outSmiles.csv";

  STR_VECT propNames;
  propNames.push_back(std::string("Column_2"));
  SmilesWriter *writer = new SmilesWriter(oname, " ");
  writer->setProps(propNames);

  STR_VECT names;
  STR_VECT props;
  ROMol *mol = nSup->next();
  while (mol) {
    std::string mname, pval;
    mol->getProp(common_properties::_Name, mname);
    mol->getProp("Column_2", pval);
    names.push_back(mname);
    props.push_back(pval);
    writer->write(*mol);
    delete mol;
    try {
      mol = nSup->next();
    } catch (FileParseException &) {
      break;
    }
  }
  writer->close();
  delete writer;
  delete nSup;

  // now read the molecules back in a check if we have the same properties etc
  nSup = new SmilesMolSupplier(oname);
  int i = 0;
  mol = nSup->next();
  while (mol) {
    std::string mname, pval;
    mol->getProp(common_properties::_Name, mname);
    mol->getProp("Column_2", pval);
    CHECK(mname == names[i]);
    CHECK(pval == props[i]);
    i++;
    delete mol;
    try {
      mol = nSup->next();
    } catch (FileParseException &) {
      break;
    }
  }
  delete nSup;
}

void testSmilesWriter2() {
  {
    std::stringstream ss;
    bool takeOwnership = false, includeHeader = false, isomericSmiles = false;
    SmilesWriter *writer = new SmilesWriter(&ss, " ", "Name", takeOwnership,
                                            includeHeader, isomericSmiles);
    RWMol *mol;

    mol = SmilesToMol("c1ccccc1");
    // MolOps::Kekulize(*mol);
    writer->write(*mol);
    delete mol;

    mol = SmilesToMol("F[C@H](Cl)Br");
    writer->write(*mol);
    delete mol;
    writer->close();
    CHECK(ss.str() == "c1ccccc1 0\nFC(Cl)Br 1\n");
    delete writer;
  }
  {
    std::stringstream ss;
    bool takeOwnership = false, includeHeader = false, isomericSmiles = true;
    SmilesWriter *writer = new SmilesWriter(&ss, " ", "Name", takeOwnership,
                                            includeHeader, isomericSmiles);
    RWMol *mol;

    mol = SmilesToMol("c1ccccc1");
    MolOps::Kekulize(*mol);
    writer->write(*mol);
    delete mol;

    mol = SmilesToMol("F[C@H](Cl)Br");
    writer->write(*mol);
    delete mol;
    writer->close();
    CHECK(ss.str() == "C1=CC=CC=C1 0\nF[C@H](Cl)Br 1\n");
    delete writer;
  }
}

void testSmilesWriterNoNames() {
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/fewSmi.csv";
  SmilesMolSupplier *nSup = new SmilesMolSupplier(fname, ",", 1, 0, false);
  std::string oname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/outSmiles_molwriter.csv";

  STR_VECT propNames;
  propNames.push_back(std::string("Column_2"));
  SmilesWriter *writer = new SmilesWriter(oname, " ", "");
  writer->setProps(propNames);

  STR_VECT props;
  ROMol *mol = nSup->next();
  while (mol) {
    std::string mname, pval;
    mol->getProp("Column_2", pval);
    mol->setProp(common_properties::_Name, "bogus");
    props.push_back(pval);
    writer->write(*mol);
    delete mol;
    try {
      mol = nSup->next();
    } catch (FileParseException &) {
      break;
    }
  }
  writer->flush();
  delete nSup;

  // now read the molecules back in a check if we have the same properties etc
  nSup = new SmilesMolSupplier(oname, " ", 0, -1);
  int i = 0;
  mol = nSup->next();
  while (mol) {
    std::string mname, pval;
    mol->getProp(common_properties::_Name, mname);
    mol->getProp("Column_2", pval);
    delete mol;
    CHECK(mname != "bogus");
    CHECK(pval == props[i]);
    i++;
    try {
      mol = nSup->next();
    } catch (FileParseException &) {
      break;
    }
  }
  CHECK(writer->numMols() == nSup->length());
  writer->close();
  delete writer;
  delete nSup;
}

void testSmilesWriterClose() {
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/fewSmi.csv";
  SmilesMolSupplier *nSup = new SmilesMolSupplier(fname, ",", 1, 0, false);
  std::string oname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/outSmiles_molwriter.csv";

  STR_VECT propNames;
  propNames.push_back(std::string("Column_2"));
  SmilesWriter *writer = new SmilesWriter(oname, " ", "");
  writer->setProps(propNames);

  STR_VECT props;
  ROMol *mol = nSup->next();
  while (mol) {
    std::string mname, pval;
    mol->getProp("Column_2", pval);
    mol->setProp(common_properties::_Name, "bogus");
    props.push_back(pval);
    writer->write(*mol);
    delete mol;
    try {
      mol = nSup->next();
    } catch (FileParseException &) {
      break;
    }
  }
  writer->flush();
  delete nSup;

  // now read the molecules back in a check if we have the same properties etc
  nSup = new SmilesMolSupplier(oname, " ", 0, -1);
  int i = 0;
  mol = nSup->next();
  while (mol) {
    std::string mname, pval;
    mol->getProp(common_properties::_Name, mname);
    mol->getProp("Column_2", pval);
    delete mol;
    CHECK(mname != "bogus");
    CHECK(pval == props[i]);
    i++;
    try {
      mol = nSup->next();
    } catch (FileParseException &) {
      break;
    }
  }
  CHECK(writer->numMols() == nSup->length());
  writer->close();
  delete nSup;
  delete writer;
}

void testSDWriter() {
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/NCI_aids_few.sdf";
  SDMolSupplier sdsup(fname);

  std::string ofile =
      rdbase +
      "/Code/GraphMol/FileParsers/test_data/outNCI_few.sdf_molwriter.sdf";
  auto *writer = new SDWriter(ofile);

  STR_VECT names;

  while (!sdsup.atEnd()) {
    ROMol *mol = sdsup.next();
    std::string mname;
    mol->getProp(common_properties::_Name, mname);
    names.push_back(mname);

    writer->write(*mol);
    delete mol;
  }
  writer->flush();
  CHECK(writer->numMols() == 16);

  // make sure we can close() the writer and delete it:
  writer->close();
  delete writer;

  // now read in the file we just finished writing
  SDMolSupplier reader(ofile);
  int i = 0;
  while (!reader.atEnd()) {
    ROMol *mol = reader.next();
    std::string mname;
    mol->getProp(common_properties::_Name, mname);
    CHECK(mname == names[i]);

    delete mol;
    i++;
  }

  // now read in a file with aromatic information on the bonds
  std::string infile =
      rdbase + "/Code/GraphMol/FileParsers/test_data/outNCI_arom.sdf";
  SDMolSupplier nreader(infile);
  i = 0;
  while (!nreader.atEnd()) {
    ROMol *mol = nreader.next();
    std::string mname;
    mol->getProp(common_properties::_Name, mname);
    CHECK(mname == names[i]);
    i++;

    delete mol;
  }
}

void testTDTWriter() {
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/NCI_aids_few.sdf";
  SDMolSupplier sdsup(fname);

  std::string ofile =
      rdbase + "/Code/GraphMol/FileParsers/test_data/outNCI_few_molwriter.tdt";
  auto *writer = new TDTWriter(ofile);

  STR_VECT names;
  while (!sdsup.atEnd()) {
    ROMol *mol = sdsup.next();
    std::string mname;
    mol->getProp("CAS_RN", mname);
    names.push_back(mname);

    writer->write(*mol);
    delete mol;
  }
  CHECK(writer->numMols() == 16);
  writer->close();
  delete writer;

  // now read in the file we just finished writing
  TDTMolSupplier reader(ofile);
  int i = 0;
  while (!reader.atEnd()) {
    ROMol *mol = reader.next();
    if (mol) {
      std::string mname;
      mol->getProp("CAS_RN", mname);
      CHECK(mname == names[i]);
      delete mol;
    }
    i++;
  }
  CHECK(i == 16);
}

void testSmilesWriterStrm() {
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/fewSmi.csv";
  SmilesMolSupplier *nSup = new SmilesMolSupplier(fname, ",", 1, 0, false);
  std::string oname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/outSmiles_molwriter.csv";
  auto *oStream = new std::ofstream(oname.c_str());

  STR_VECT propNames;
  propNames.push_back(std::string("Column_2"));
  SmilesWriter *writer = new SmilesWriter(oStream, " ");
  writer->setProps(propNames);

  STR_VECT names;
  STR_VECT props;
  ROMol *mol = nSup->next();
  while (mol) {
    std::string mname, pval;
    mol->getProp(common_properties::_Name, mname);
    mol->getProp("Column_2", pval);
    names.push_back(mname);
    props.push_back(pval);
    writer->write(*mol);
    delete mol;
    try {
      mol = nSup->next();
    } catch (FileParseException &) {
      break;
    }
  }
  writer->close();
  delete writer;
  delete nSup;
  delete oStream;

  // now read the molecules back in a check if we have the same properties etc
  nSup = new SmilesMolSupplier(oname);
  int i = 0;
  mol = nSup->next();
  while (mol) {
    std::string mname, pval;
    mol->getProp(common_properties::_Name, mname);
    mol->getProp("Column_2", pval);
    CHECK(mname == names[i]);
    CHECK(pval == props[i]);
    i++;
    delete mol;
    try {
      mol = nSup->next();
    } catch (FileParseException &) {
      break;
    }
  }
  delete nSup;
}

void testSDWriterStrm() {
  std::string rdbase = getenv("RDBASE");
  {
    std::string fname =
        rdbase + "/Code/GraphMol/FileParsers/test_data/NCI_aids_few.sdf";
    SDMolSupplier sdsup(fname);

    std::string ofile =
        rdbase +
        "/Code/GraphMol/FileParsers/test_data/outNCI_few_molwriter.sdf";
    auto *oStream = new std::ofstream(ofile.c_str());

    auto *writer = new SDWriter(oStream);

    STR_VECT names;

    while (!sdsup.atEnd()) {
      ROMol *mol = sdsup.next();
      std::string mname;
      mol->getProp(common_properties::_Name, mname);
      names.push_back(mname);

      writer->write(*mol);
      delete mol;
    }
    writer->flush();
    CHECK(writer->numMols() == 16);
    writer->close();
    delete writer;
    delete oStream;

    // now read in the file we just finished writing
    SDMolSupplier reader(ofile);
    int i = 0;
    while (!reader.atEnd()) {
      ROMol *mol = reader.next();
      std::string mname;
      mol->getProp(common_properties::_Name, mname);
      CHECK(mname == names[i]);

      delete mol;
      i++;
    }
  }

  {
    // now read in a file with aromatic information on the bonds
    std::string infile =
        rdbase + "/Code/GraphMol/FileParsers/test_data/outNCI_arom.sdf";
    SDMolSupplier nreader(infile);
    unsigned int i = 0;
    while (!nreader.atEnd()) {
      ROMol *mol = nreader.next();
      REQUIRE(mol);
      ++i;
      delete mol;
    }
    CHECK(i == 16);
  }
}

void testTDTWriterStrm() {
  std::string rdbase = getenv("RDBASE");
  std::string fname =
      rdbase + "/Code/GraphMol/FileParsers/test_data/NCI_aids_few.sdf";
  SDMolSupplier sdsup(fname);

  std::string ofile =
      rdbase + "/Code/GraphMol/FileParsers/test_data/outNCI_few_molwriter.tdt";
  auto *oStream = new std::ofstream(ofile.c_str());
  auto *writer = new TDTWriter(oStream);

  STR_VECT names;

  while (!sdsup.atEnd()) {
    ROMol *mol = sdsup.next();
    std::string mname;
    mol->getProp("CAS_RN", mname);
    names.push_back(mname);

    writer->write(*mol);
    delete mol;
  }
  writer->flush();
  CHECK(writer->numMols() == 16);
  writer->close();
  delete writer;
  delete oStream;

  // now read in the file we just finished writing
  TDTMolSupplier reader(ofile);
  int i = 0;
  while (!reader.atEnd()) {
    ROMol *mol = reader.next();
    if (mol) {
      std::string mname;
      mol->getProp("CAS_RN", mname);
      CHECK(mname == names[i]);
      delete mol;
    }
    i++;
  }
  CHECK(i == 16);
}

void testSDMemoryCorruption() {
  std::string rdbase = getenv("RDBASE");
  std::string fname = rdbase + "/Data/NCI/first_200.props.sdf";
  SDMolSupplier sdsup(fname, true);
  std::string ofile = rdbase +
                      "/Code/GraphMol/FileParsers/test_data/"
                      "outNCI_first_200.props_molwriter.sdf";
  std::ostream *os = new std::ofstream(ofile.c_str());
  // std::ostream *os=new std::stringstream();
  auto *writer = new SDWriter(os, false);

  STR_VECT names;
  ROMol *m1 = sdsup.next();
  MolOps::sanitizeMol(*(RWMol *)m1);
  delete m1;
  sdsup.reset();
  int nDone = 0;
  while (!sdsup.atEnd()) {
    // std::cerr<<nDone<<std::endl;
    ROMol *mol = sdsup.next();
    // std::cerr<<"m:"<<mol<<std::endl;
    REQUIRE(mol);
    std::string mname;
    mol->getProp(common_properties::_Name, mname);
    names.push_back(mname);
    // std::cerr<<"  w"<<std::endl;
    writer->write(*mol);

    // std::cerr<<"  ok"<<std::endl;

    delete mol;
    nDone++;
  }
  CHECK(nDone == 200);
  writer->flush();
  CHECK(writer->numMols() == 200);
  writer->close();

  delete writer;
  delete os;
  // now read in the file we just finished writing
  SDMolSupplier reader(ofile);
  int i = 0;
  while (!reader.atEnd()) {
    ROMol *mol = reader.next();
    std::string mname;
    mol->getProp(common_properties::_Name, mname);
    CHECK(mname == names[i]);

    delete mol;
    i++;
  }
}

void testIssue3525000() {
  for (const bool useLegacy : {true, false}) {
    UseLegacyStereoPerceptionFixture fx(useLegacy);
    {
      std::string rdbase = getenv("RDBASE");
      std::string fname =
          rdbase + "/Code/GraphMol/FileParsers/test_data/Issue3525000.sdf";
      auto mol = v2::FileParsers::MolFromMolFile(fname);
      REQUIRE(mol);
      if (!useLegacy) {
        CIPLabeler::assignCIPLabels(*mol);
      }
      std::string cip;
      CHECK(mol->getAtomWithIdx(0)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(0)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(3)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(3)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(6)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(6)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(8)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(8)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(9)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(9)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(10)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(10)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "S");
      CHECK(mol->getAtomWithIdx(14)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(14)->getProp(common_properties::_CIPCode, cip);
      // legacy stereo had this one wrong:
      if (useLegacy) {
        CHECK(cip == "R");
      } else {
        CHECK(cip == "S");
      }
      CHECK(mol->getAtomWithIdx(15)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(15)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");

      std::string mb = MolToMolBlock(*mol);
      mol.reset(MolBlockToMol(mb));
      REQUIRE(mol);
      if (!useLegacy) {
        CIPLabeler::assignCIPLabels(*mol);
      }
      CHECK(mol->getAtomWithIdx(0)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(0)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(3)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(3)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(6)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(6)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(8)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(8)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(9)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(9)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(10)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(10)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "S");
      CHECK(mol->getAtomWithIdx(14)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(14)->getProp(common_properties::_CIPCode, cip);
      // legacy stereo had this one wrong:
      if (useLegacy) {
        CHECK(cip == "R");
      } else {
        CHECK(cip == "S");
      }
      CHECK(mol->getAtomWithIdx(15)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(15)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
    }
    {
      std::string rdbase = getenv("RDBASE");
      std::string fname =
          rdbase + "/Code/GraphMol/FileParsers/test_data/Issue3525000b.sdf";
      auto mol = v2::FileParsers::MolFromMolFile(fname);
      REQUIRE(mol);
      MolOps::assignChiralTypesFrom3D(*mol);
      MolOps::assignStereochemistry(*mol);
      if (!useLegacy) {
        CIPLabeler::assignCIPLabels(*mol);
      }
      std::string cip;
      CHECK(mol->getAtomWithIdx(0)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(0)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "S");
      CHECK(mol->getAtomWithIdx(1)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(1)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "S");
      CHECK(mol->getAtomWithIdx(2)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(2)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(3)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(3)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(4)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(4)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "S");

      std::string mb = MolToMolBlock(*mol);
      mol.reset(MolBlockToMol(mb));
      REQUIRE(mol);
      if (!useLegacy) {
        CIPLabeler::assignCIPLabels(*mol);
      }
      CHECK(mol->getAtomWithIdx(0)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(0)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "S");
      CHECK(mol->getAtomWithIdx(1)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(1)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "S");
      CHECK(mol->getAtomWithIdx(2)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(2)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(3)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(3)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "R");
      CHECK(mol->getAtomWithIdx(4)->hasProp(common_properties::_CIPCode));
      mol->getAtomWithIdx(4)->getProp(common_properties::_CIPCode, cip);
      CHECK(cip == "S");
    }
  }
}

void testIssue265() {
  {
    ROMol *m1 = SmilesToMol("C1ON1");
    REQUIRE(m1);
    auto *conf = new Conformer(m1->getNumAtoms());
    RDGeom::Point3D p1(0, 0, 0);
    RDGeom::Point3D p2(1, 0, 0);
    RDGeom::Point3D p3(0, 1, 0);
    conf->setAtomPos(0, p1);
    conf->setAtomPos(1, p2);
    conf->setAtomPos(2, p3);
    m1->addConformer(conf);

    std::stringstream sstream;
    TDTWriter writer(&sstream);
    writer.write(*m1);
    std::string otext = sstream.str();
    CHECK(otext == "$SMI<C1NO1>\n3D<0,0,0,0,1,0,1,0,0;>\n");
    writer.close();
    delete m1;
  }
}

void testMolFileChiralFlag() {
  {
    ROMol *m1 = SmilesToMol("C[C@H](Cl)F");
    REQUIRE(m1);

    std::string mb = MolToMolBlock(*m1);
    delete m1;
    m1 = MolBlockToMol(mb);
    CHECK(m1->hasProp(common_properties::_MolFileChiralFlag));
    CHECK(m1->getProp<int>(common_properties::_MolFileChiralFlag) == 0);
    delete m1;
  }
  {
    ROMol *m1 = SmilesToMol("C[C@H](Cl)F");
    REQUIRE(m1);
    m1->setProp(common_properties::_MolFileChiralFlag,
                static_cast<unsigned int>(1));
    std::string mb = MolToMolBlock(*m1);
    delete m1;
    m1 = MolBlockToMol(mb);
    CHECK(m1->hasProp(common_properties::_MolFileChiralFlag));
    delete m1;
  }
}

void testMolFileTotalValence() {

  {
    RWMol *m1 = SmilesToMol("[Na]");
    std::string mb = MolToMolBlock(*m1);
    delete m1;
    m1 = MolBlockToMol(mb);
    REQUIRE(m1);
    CHECK(m1->getNumAtoms() == 1);
    CHECK(m1->getAtomWithIdx(0)->getNoImplicit());
    CHECK(m1->getAtomWithIdx(0)->getNumExplicitHs() == 0);
    CHECK(m1->getAtomWithIdx(0)->getNumRadicalElectrons() == 1);
    delete m1;
  }
  {
    RWMol *m1 = SmilesToMol("[CH]");
    std::string mb = MolToMolBlock(*m1);
    delete m1;
    m1 = MolBlockToMol(mb);
    REQUIRE(m1);
    CHECK(m1->getNumAtoms() == 1);
    CHECK(m1->getAtomWithIdx(0)->getNoImplicit());
    CHECK(m1->getAtomWithIdx(0)->getNumExplicitHs() == 1);
    CHECK(m1->getAtomWithIdx(0)->getNumRadicalElectrons() == 3);

    delete m1;
  }
  {
    RWMol *m1 = SmilesToMol("[CH2]");
    std::string mb = MolToMolBlock(*m1);
    delete m1;
    m1 = MolBlockToMol(mb);
    REQUIRE(m1);
    CHECK(m1->getNumAtoms() == 1);
    CHECK(m1->getAtomWithIdx(0)->getNoImplicit());
    CHECK(m1->getAtomWithIdx(0)->getNumExplicitHs() == 2);
    CHECK(m1->getAtomWithIdx(0)->getNumRadicalElectrons() == 2);
    delete m1;
  }
  {
    RWMol *m1 = SmilesToMol("[CH3]");
    std::string mb = MolToMolBlock(*m1);
    delete m1;
    m1 = MolBlockToMol(mb);
    REQUIRE(m1);
    CHECK(m1->getNumAtoms() == 1);
    CHECK(m1->getAtomWithIdx(0)->getNoImplicit());
    CHECK(m1->getAtomWithIdx(0)->getNumExplicitHs() == 3);
    CHECK(m1->getAtomWithIdx(0)->getNumRadicalElectrons() == 1);
    delete m1;
  }

}

void testMolFileWithRxn() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";

  {
    std::string fName;
    fName = rdbase + "rxn1.mol";
    ROMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 18);
    CHECK(m->getNumBonds() == 16);

    CHECK(m->getAtomWithIdx(0)->hasProp(common_properties::molRxnRole));
    CHECK(m->getAtomWithIdx(0)->getProp<int>(common_properties::molRxnRole) == 1);
    CHECK(m->getAtomWithIdx(0)->hasProp(common_properties::molRxnComponent));
    CHECK(m->getAtomWithIdx(0)->getProp<int>(
                    common_properties::molRxnComponent) == 1);

    CHECK(m->getAtomWithIdx(17)->hasProp(common_properties::molRxnRole));
    CHECK(m->getAtomWithIdx(17)->getProp<int>(
                    common_properties::molRxnRole) == 2);
    CHECK(m->getAtomWithIdx(17)->hasProp(common_properties::molRxnComponent));
    CHECK(m->getAtomWithIdx(17)->getProp<int>(
                    common_properties::molRxnComponent) == 3);

    std::string mb = MolToMolBlock(*m);
    delete m;
    m = MolBlockToMol(mb);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 18);
    CHECK(m->getNumBonds() == 16);

    CHECK(m->getAtomWithIdx(0)->hasProp(common_properties::molRxnRole));
    CHECK(m->getAtomWithIdx(0)->getProp<int>(common_properties::molRxnRole) == 1);
    CHECK(m->getAtomWithIdx(0)->hasProp(common_properties::molRxnComponent));
    CHECK(m->getAtomWithIdx(0)->getProp<int>(
                    common_properties::molRxnComponent) == 1);

    CHECK(m->getAtomWithIdx(17)->hasProp(common_properties::molRxnRole));
    CHECK(m->getAtomWithIdx(17)->getProp<int>(
                    common_properties::molRxnRole) == 2);
    CHECK(m->getAtomWithIdx(17)->hasProp(common_properties::molRxnComponent));
    CHECK(m->getAtomWithIdx(17)->getProp<int>(
                    common_properties::molRxnComponent) == 3);
    delete m;
  }
}

void testSDWriterOptions() {
  {
    std::stringstream ss;
    SDWriter writer(&ss, false);
    RWMol *mol = SmilesToMol("c1ccccc1");
    writer.write(*mol);
    delete mol;
    writer.flush();
    CHECK(writer.numMols() == 1);
    writer.close();

    std::string txt = ss.str();
    CHECK(txt.find("V2000") != std::string::npos);
    CHECK(txt.find("V3000") == std::string::npos);
  }
  {
    std::stringstream ss;
    SDWriter writer(&ss, false);
    RWMol *mol = SmilesToMol("c1ccccc1");
    writer.setForceV3000(true);
    writer.write(*mol);
    delete mol;
    writer.flush();
    CHECK(writer.numMols() == 1);
    writer.close();

    std::string txt = ss.str();
    CHECK(txt.find("V2000") == std::string::npos);
    CHECK(txt.find("V3000") != std::string::npos);
  }
  {
    std::stringstream ss;
    SDWriter writer(&ss, false);
    RWMol *mol = SmilesToMol("c1ccccc1");
    writer.write(*mol);
    writer.setForceV3000(true);
    writer.write(*mol);
    delete mol;
    writer.flush();
    CHECK(writer.numMols() == 2);
    writer.close();

    std::string txt = ss.str();
    CHECK(txt.find("V2000") != std::string::npos);
    CHECK(txt.find("V3000") != std::string::npos);
    CHECK(txt.find("V2000") < txt.find("V3000"));
  }
  {
    std::stringstream ss;
    SDWriter writer(&ss, false);
    RWMol *mol = SmilesToMol("c1ccccc1");
    writer.setForceV3000(true);
    writer.write(*mol);
    writer.setForceV3000(false);
    writer.write(*mol);
    delete mol;
    writer.flush();
    CHECK(writer.numMols() == 2);
    writer.close();

    std::string txt = ss.str();
    CHECK(txt.find("V2000") != std::string::npos);
    CHECK(txt.find("V3000") != std::string::npos);
    CHECK(txt.find("V2000") > txt.find("V3000"));
  }
  {
    // kekulization
    std::stringstream ss;
    SDWriter writer(&ss, false);
    RWMol *mol = SmilesToMol("c1ccccc1");
    writer.write(*mol);
    delete mol;
    writer.flush();
    CHECK(writer.numMols() == 1);
    writer.close();

    std::string txt = ss.str();
    CHECK(txt.find("  2  3  2") != std::string::npos);
    CHECK(txt.find("  2  3  4") == std::string::npos);
  }
  {
    // kekulization
    std::stringstream ss;
    SDWriter writer(&ss, false);
    RWMol *mol = SmilesToMol("c1ccccc1");
    writer.setKekulize(false);
    writer.write(*mol);
    delete mol;
    writer.flush();
    CHECK(writer.numMols() == 1);
    writer.close();

    std::string txt = ss.str();
    CHECK(txt.find("  2  3  2") == std::string::npos);
    CHECK(txt.find("  2  3  4") != std::string::npos);
  }
  {
    // kekulization
    std::stringstream ss;
    SDWriter writer(&ss, false);
    RWMol *mol = SmilesToMol("c1ccccc1");
    writer.write(*mol);
    writer.setKekulize(false);
    writer.write(*mol);
    delete mol;
    writer.flush();
    CHECK(writer.numMols() == 2);
    writer.close();

    std::string txt = ss.str();
    CHECK(txt.find("  2  3  2") != std::string::npos);
    CHECK(txt.find("  2  3  4") != std::string::npos);
    CHECK(txt.find("  2  3  2") < txt.find("  2  3  4"));
  }
  {
    // kekulization
    std::stringstream ss;
    SDWriter writer(&ss, false);
    RWMol *mol = SmilesToMol("c1ccccc1");
    writer.setKekulize(false);
    writer.write(*mol);
    writer.setKekulize(true);
    writer.write(*mol);
    delete mol;
    writer.flush();
    CHECK(writer.numMols() == 2);
    writer.close();

    std::string txt = ss.str();
    CHECK(txt.find("  2  3  2") != std::string::npos);
    CHECK(txt.find("  2  3  4") != std::string::npos);
    CHECK(txt.find("  2  3  2") > txt.find("  2  3  4"));
  }
}

void testZBO() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";
  {
    std::string fName;
    fName = rdbase + "FeCO5.mol";
    ROMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 11);
    CHECK(m->getNumBonds() == 10);
    CHECK(m->getBondWithIdx(0)->getBondType() == Bond::ZERO);
    CHECK(m->getBondWithIdx(1)->getBondType() == Bond::ZERO);
    CHECK(m->getBondWithIdx(2)->getBondType() == Bond::ZERO);
    CHECK(m->getBondWithIdx(6)->getBondType() == Bond::ZERO);
    CHECK(m->getBondWithIdx(7)->getBondType() == Bond::ZERO);

    std::string mb = MolToMolBlock(*m);
    delete m;
    m = MolBlockToMol(mb);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 11);
    CHECK(m->getNumBonds() == 10);
    CHECK(m->getBondWithIdx(0)->getBondType() == Bond::ZERO);
    CHECK(m->getBondWithIdx(1)->getBondType() == Bond::ZERO);
    CHECK(m->getBondWithIdx(2)->getBondType() == Bond::ZERO);
    CHECK(m->getBondWithIdx(6)->getBondType() == Bond::ZERO);
    CHECK(m->getBondWithIdx(7)->getBondType() == Bond::ZERO);

    delete m;
  }

  {
    std::string fName;
    fName = rdbase + "H3BNH3.mol";
    ROMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 2);
    CHECK(m->getNumBonds() == 1);
    CHECK(m->getBondWithIdx(0)->getBondType() == Bond::ZERO);
    CHECK(m->getAtomWithIdx(0)->getFormalCharge() == 0);
    CHECK(m->getAtomWithIdx(1)->getFormalCharge() == 0);
    CHECK(m->getAtomWithIdx(0)->getNumExplicitHs() == 3);
    CHECK(m->getAtomWithIdx(1)->getNumExplicitHs() == 0);
    CHECK(m->getAtomWithIdx(0)->getTotalNumHs() == 3);
    CHECK(m->getAtomWithIdx(1)->getTotalNumHs() == 3);

    std::string mb = MolToMolBlock(*m);
    delete m;
    // std::cerr<<"MOLBLOCK:\n"<<mb<<"------\n";
    m = MolBlockToMol(mb);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 2);
    CHECK(m->getNumBonds() == 1);
    CHECK(m->getBondWithIdx(0)->getBondType() == Bond::ZERO);
    CHECK(m->getAtomWithIdx(0)->getFormalCharge() == 0);
    CHECK(m->getAtomWithIdx(1)->getFormalCharge() == 0);
    CHECK(m->getAtomWithIdx(0)->getNumExplicitHs() == 3);
    CHECK(m->getAtomWithIdx(1)->getNumExplicitHs() == 3);
    CHECK(m->getAtomWithIdx(0)->getTotalNumHs() == 3);
    CHECK(m->getAtomWithIdx(1)->getTotalNumHs() == 3);

    delete m;
  }
}

void testV3000WriterDetails() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";
  {
    std::string fName = rdbase + "chebi_57262.v3k.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 22);
    CHECK(m->getNumBonds() == 21);
    CHECK(m->getAtomWithIdx(18)->getAtomicNum() == 0);
    CHECK(!m->getAtomWithIdx(18)->hasQuery());
    CHECK(m->getAtomWithIdx(18)->getIsotope() == 1);
    CHECK(m->getAtomWithIdx(21)->getAtomicNum() == 0);
    CHECK(!m->getAtomWithIdx(21)->hasQuery());
    CHECK(m->getAtomWithIdx(21)->getIsotope() == 2);

    std::string mb = MolToMolBlock(*m, true, -1, true, true);
    CHECK(mb.find("MASS=1") != std::string::npos);
    CHECK(mb.find("MASS=2") != std::string::npos);

    delete m;
    m = MolBlockToMol(mb);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 22);
    CHECK(m->getNumBonds() == 21);
    CHECK(m->getAtomWithIdx(18)->getAtomicNum() == 0);
    CHECK(!m->getAtomWithIdx(18)->hasQuery());
    CHECK(m->getAtomWithIdx(18)->getIsotope() == 1);
    CHECK(m->getAtomWithIdx(21)->getAtomicNum() == 0);
    CHECK(!m->getAtomWithIdx(21)->hasQuery());
    CHECK(m->getAtomWithIdx(21)->getIsotope() == 2);

    // repeat that one more time to make sure we're really solid:
    mb = MolToMolBlock(*m, true, -1, true, true);
    CHECK(mb.find("MASS=1") != std::string::npos);
    CHECK(mb.find("MASS=2") != std::string::npos);

    delete m;
    m = MolBlockToMol(mb);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 22);
    CHECK(m->getNumBonds() == 21);
    CHECK(m->getAtomWithIdx(18)->getAtomicNum() == 0);
    CHECK(!m->getAtomWithIdx(18)->hasQuery());
    CHECK(m->getAtomWithIdx(18)->getIsotope() == 1);
    CHECK(m->getAtomWithIdx(21)->getAtomicNum() == 0);
    CHECK(!m->getAtomWithIdx(21)->hasQuery());
    CHECK(m->getAtomWithIdx(21)->getIsotope() == 2);

    delete m;
  }

}

void testV3000DoublePrecision() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";
  {
    std::string fName = rdbase + "precision.v3k.mol";
    std::unique_ptr<RWMol> mol(MolFileToMol(fName));
    REQUIRE(mol);
    size_t numAtoms = mol->getNumAtoms();
    CHECK(numAtoms == 7);
    MolWriterParams params{true, true, true, 15};
    std::string molBlock = MolToMolBlock(*mol, params, -1);
    std::unique_ptr<RWMol> readMol(MolBlockToMol(molBlock));
    CHECK(numAtoms == readMol->getNumAtoms());
    const Conformer &conformer = mol->getConformer();
    const Conformer &readConformer = readMol->getConformer();
    for (size_t i = 0; i < numAtoms; i++) {
      std::cout << std::setprecision(15) << conformer.getAtomPos(i).x << ' '
                << readConformer.getAtomPos(i).x << std::setprecision(6)
                << std::endl;
      CHECK(std::abs(conformer.getAtomPos(i).x -
                           readConformer.getAtomPos(i).x) < 1e-15);
      std::cout << std::setprecision(15) << conformer.getAtomPos(i).y << ' '
                << readConformer.getAtomPos(i).y << std::setprecision(6)
                << std::endl;
      CHECK(std::abs(conformer.getAtomPos(i).y -
                           readConformer.getAtomPos(i).y) < 1e-15);
      std::cout << std::setprecision(15) << conformer.getAtomPos(i).z << ' '
                << readConformer.getAtomPos(i).z << std::setprecision(6)
                << std::endl;
      CHECK(std::abs(conformer.getAtomPos(i).z -
                           readConformer.getAtomPos(i).z) < 1e-15);
    }
  }
}

void testGithub187() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";

  {
    std::string fName = rdbase + "github187.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 1);
    CHECK(m->getNumBonds() == 0);
    CHECK(m->getAtomWithIdx(0)->hasQuery());
    std::string mb = MolToMolBlock(*m);
    CHECK(mb.find(" A   0") != std::string::npos);

    // try the v3000 version:
    mb = MolToMolBlock(*m, true, -1, true, true);
    CHECK(mb.find("V30 1 A 0") != std::string::npos);

    delete m;
  }

  {
    std::string fName = rdbase + "github187.v3k.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 1);
    CHECK(m->getNumBonds() == 0);
    CHECK(m->getAtomWithIdx(0)->hasQuery());
    std::string mb = MolToMolBlock(*m);
    CHECK(mb.find(" A   0") != std::string::npos);

    // try the v3000 version:
    mb = MolToMolBlock(*m, true, -1, true, true);
    CHECK(mb.find("V30 1 A 0") != std::string::npos);

    delete m;
  }

  {
    std::string fName = rdbase + "github187.2.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 1);
    CHECK(m->getNumBonds() == 0);
    CHECK(m->getAtomWithIdx(0)->hasQuery());
    std::string mb = MolToMolBlock(*m);
    CHECK(mb.find(" Q   0") != std::string::npos);

    // try the v3000 version:
    mb = MolToMolBlock(*m, true, -1, true, true);
    CHECK(mb.find("V30 1 \"NOT [C,H]\" 0") == std::string::npos);
    CHECK(mb.find("1 Q 0") != std::string::npos);

    delete m;
  }

}

void testGithub186() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";

  {
    std::string fName = rdbase + "github186.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 11);
    CHECK(m->getNumBonds() == 10);
    CHECK((m->getAtomWithIdx(6)->getChiralTag() != Atom::CHI_UNSPECIFIED &&
           m->getAtomWithIdx(6)->getChiralTag() != Atom::CHI_OTHER));

    std::string mb = MolToMolBlock(*m);
    delete m;
    m = MolBlockToMol(mb);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 11);
    CHECK(m->getNumBonds() == 10);
    CHECK((m->getAtomWithIdx(6)->getChiralTag() != Atom::CHI_UNSPECIFIED &&
           m->getAtomWithIdx(6)->getChiralTag() != Atom::CHI_OTHER));

    delete m;
  }
}

void testGithub189() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";

  {
    std::string fName = rdbase + "github189.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 8);
    CHECK(m->getNumBonds() == 8);
    CHECK(m->getAtomWithIdx(2)->getNoImplicit());
    CHECK(m->getAtomWithIdx(2)->getTotalValence() == 4);

    std::string mb = MolToMolBlock(*m);
    delete m;
    m = MolBlockToMol(mb);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 8);
    CHECK(m->getNumBonds() == 8);
    CHECK(m->getAtomWithIdx(2)->getNoImplicit());
    CHECK(m->getAtomWithIdx(2)->getTotalValence() == 4);

    // try v3k
    mb = MolToMolBlock(*m, true, -1, true, true);
    delete m;
    m = MolBlockToMol(mb);
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 8);
    CHECK(m->getNumBonds() == 8);
    CHECK(m->getAtomWithIdx(2)->getNoImplicit());
    CHECK(m->getAtomWithIdx(2)->getTotalValence() == 4);

    delete m;
  }
}

void testGithub266() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";

  {
    std::string fName = rdbase + "bond-query.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumBonds() == 4);
    CHECK(m->getBondWithIdx(1)->hasQuery());
    CHECK(m->getBondWithIdx(1)->getQuery()->getDescription() ==
                "SingleOrDoubleBond");

    std::string mb = MolToMolBlock(*m);
    RWMol *m2 = MolBlockToMol(mb);
    CHECK(m2->getNumBonds() == 4);
    CHECK(m2->getBondWithIdx(1)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->getQuery()->getDescription() ==
                "SingleOrDoubleBond");

    // try v3k
    mb = MolToMolBlock(*m, true, -1, true, true);
    delete m2;
    m2 = MolBlockToMol(mb);
    CHECK(m2->getNumBonds() == 4);
    CHECK(m2->getBondWithIdx(1)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->getQuery()->getDescription() ==
                "SingleOrDoubleBond");

    delete m;
    delete m2;
  }

  {
    std::string fName = rdbase + "bond-query2.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumBonds() == 4);
    CHECK(m->getBondWithIdx(1)->hasQuery());
    CHECK(m->getBondWithIdx(1)->getQuery()->getDescription() ==
                "SingleOrAromaticBond");

    std::string mb = MolToMolBlock(*m);
    RWMol *m2 = MolBlockToMol(mb);
    CHECK(m2->getNumBonds() == 4);
    CHECK(m2->getBondWithIdx(1)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->getQuery()->getDescription() ==
                "SingleOrAromaticBond");

    // try v3k
    mb = MolToMolBlock(*m, true, -1, true, true);
    delete m2;
    m2 = MolBlockToMol(mb);
    CHECK(m2->getNumBonds() == 4);
    CHECK(m2->getBondWithIdx(1)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->getQuery()->getDescription() ==
                "SingleOrAromaticBond");

    delete m;
    delete m2;
  }

  {
    std::string fName = rdbase + "bond-query3.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumBonds() == 4);
    CHECK(m->getBondWithIdx(1)->hasQuery());
    CHECK(m->getBondWithIdx(1)->getQuery()->getDescription() ==
                "DoubleOrAromaticBond");

    std::string mb = MolToMolBlock(*m);
    RWMol *m2 = MolBlockToMol(mb);
    CHECK(m2->getNumBonds() == 4);
    CHECK(m2->getBondWithIdx(1)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->getQuery()->getDescription() ==
                "DoubleOrAromaticBond");

    // try v3k
    mb = MolToMolBlock(*m, true, -1, true, true);
    delete m2;
    m2 = MolBlockToMol(mb);
    CHECK(m2->getNumBonds() == 4);
    CHECK(m2->getBondWithIdx(1)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->getQuery()->getDescription() ==
                "DoubleOrAromaticBond");

    delete m;
    delete m2;
  }

  {
    ROMol *m = SmartsToMol("C-CN");
    REQUIRE(m);
    std::string mb = MolToMolBlock(*m);
    RWMol *m2 = MolBlockToMol(mb);
    CHECK(m2->getNumBonds() == 2);
    CHECK(!m2->getAtomWithIdx(0)->hasQuery());
    CHECK(!m2->getAtomWithIdx(1)->hasQuery());
    CHECK(!m2->getAtomWithIdx(2)->hasQuery());
    CHECK(m2->getAtomWithIdx(0)->getAtomicNum() == 6);
    CHECK(m2->getAtomWithIdx(1)->getAtomicNum() == 6);
    CHECK(m2->getAtomWithIdx(2)->getAtomicNum() == 7);
    CHECK(!m2->getBondWithIdx(0)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->getQuery()->getDescription() ==
                "SingleOrAromaticBond");
    delete m;
    delete m2;
  }
}

void testGithub268() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";

  {
    std::string fName = rdbase + "bond-query4.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getNumBonds() == 4);
    CHECK(m->getBondWithIdx(1)->hasQuery());
    CHECK(m->getBondWithIdx(1)->getQuery()->getDescription() ==
                "BondAnd");
    std::string mb = MolToMolBlock(*m);
    RWMol *m2 = MolBlockToMol(mb);
    CHECK(m2->getNumBonds() == 4);
    CHECK(m2->getBondWithIdx(1)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->getQuery()->getDescription() ==
                "BondAnd");

    // try v3k
    mb = MolToMolBlock(*m, true, -1, true, true);
    delete m2;
    m2 = MolBlockToMol(mb);
    CHECK(m2->getNumBonds() == 4);
    CHECK(m2->getBondWithIdx(1)->hasQuery());
    CHECK(m2->getBondWithIdx(1)->getQuery()->getDescription() ==
                "BondAnd");

    delete m;
    delete m2;
  }
}

void testGithub357() {
  {
    ROMol *m1 = SmilesToMol("O");
    REQUIRE(m1);
    ROMol *m2 = MolOps::addHs(*m1);
    REQUIRE(m2);
    delete m1;
    std::string mb = MolToMolBlock(*m2);
    CHECK(mb.find("    0.0000    0.0000    0.0000 H   0  0  0  0  0  1") ==
        std::string::npos);
    delete m2;
  }
}

void testNeedsUpdatePropertyCacheSDWriter() {
  {
    ROMol *m1 = SmilesToMol("c1ccccc1[NH]C(=O)", 0, false);
    REQUIRE(m1);
    CHECK(m1->needsUpdatePropertyCache() == true);
    std::string mb = MolToMolBlock(*m1);
    delete m1;
    ROMol *m2 = MolBlockToMol(mb);
    REQUIRE(m2);
    delete m2;
  }
}

void testGithub488() {
  {
    ROMol *m1 = SmilesToMol("O");
    REQUIRE(m1);
    m1->setProp("_Name", "");
    std::stringstream ss;
    SmilesWriter w(&ss);
    w.write(*m1);
    m1->setProp("_Name", "foo");
    w.write(*m1);
    m1->clearProp("_Name");
    w.write(*m1);
    m1->setProp("_Name", " ");
    w.write(*m1);
    w.close();
    std::string txt = ss.str();
    CHECK(txt.find("O 0") != std::string::npos);
    CHECK(txt.find("O foo") != std::string::npos);
    CHECK(txt.find("O 2") != std::string::npos);
    CHECK(txt.find("O  \n") != std::string::npos);
    delete m1;
  }
}

void testGithub611() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";
  {
    std::string fName = rdbase + "Github611.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    std::string mb = MolToMolBlock(*m);
    CHECK(mb.find("3  5  1  1") != std::string::npos);

    m->getBondWithIdx(2)->setBondDir(Bond::BEGINWEDGE);
    mb = MolToMolBlock(*m);
    CHECK(mb.find("3  5  1  1") == std::string::npos);
    CHECK(mb.find("3  4  1  1") != std::string::npos);
    delete m;
  }
}

void testGetSDText() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";
  {
    std::string fname = rdbase + "NCI_aids_few.sdf";
    SDMolSupplier sdsup(fname);

    while (!sdsup.atEnd()) {
      ROMol *mol = sdsup.next();
      REQUIRE(mol);
      std::string sdf = SDWriter::getText(*mol);
      SDMolSupplier tsupp;
      tsupp.setData(sdf);
      ROMol *mol2 = tsupp[0];
      REQUIRE(mol2);
      std::string csmi1 = MolToSmiles(*mol, true);
      std::string csmi2 = MolToSmiles(*mol2, true);
      CHECK(csmi1 == csmi2);
      STR_VECT pns = mol->getPropList(false, false);
      for (const auto &pn : pns) {
        CHECK(mol2->hasProp(pn));
        CHECK(mol->getProp<std::string>(pn) ==
                    mol2->getProp<std::string>(pn));
      }
      delete mol;
      delete mol2;
    }
  }
}

void testMolFileWriterDativeBonds() {
  std::string rdbase = getenv("RDBASE");
  rdbase += "/Code/GraphMol/FileParsers/test_data/";
  {
    std::string fName = rdbase + "dative_bonds_two.mol";
    RWMol *m = MolFileToMol(fName);
    REQUIRE(m);
    CHECK(m->getBondWithIdx(8)->getBondType() == Bond::DATIVE);
    CHECK(m->getBondWithIdx(9)->getBondType() == Bond::DATIVE);

    std::string mb = MolToMolBlock(*m);
    // Bonds #9 and #10 (index 8 and 9) will have a bond type of 9
    // in the molfile.  Bond # --+ +-- Bond type.
    //                           | |
    CHECK(mb.find("M  V30 9 9 5 11") != std::string::npos);
    CHECK(mb.find("M  V30 10 9 10 11") != std::string::npos);

    // Roundtrip - can we read produced mol block above ?
    RWMol *m2 = MolBlockToMol(mb);
    REQUIRE(m2);
    CHECK(m->getBondWithIdx(8)->getBondType() == Bond::DATIVE);
    CHECK(m->getBondWithIdx(9)->getBondType() == Bond::DATIVE);
    delete m;
    delete m2;
  }

  // Small molecules without dative bonds are output in V2000 format.
  {
    RWMol *m = SmilesToMol("CCC(=O)O[Cu]");
    REQUIRE(m);
    std::string mb = MolToMolBlock(*m);
    CHECK(mb.find("0999 V2000") != std::string::npos);
    CHECK(mb.find("0999 V3000") == std::string::npos);
    delete m;
  }
  // ... but molecules with dative bonds will always be
  // output in V3000 format.
  {
    RWMol *m = SmilesToMol("CCC(=O)O->[Cu]");
    REQUIRE(m);
    std::string mb = MolToMolBlock(*m);
    CHECK(mb.find("0999 V2000") == std::string::npos);
    CHECK(mb.find("0999 V3000") != std::string::npos);
    delete m;
  }
}

void testRGPMolFileWriterV2KV3K() {
  {
    auto m = R"CTAB(

     RDKit          2D
  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    2.4750    0.0000 R#  0  0  0  0  0  0  0  0  0  0  0  0
    0.7145    2.0625    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.4289    2.4750    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.7145    1.2375    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  2  0
  2  4  1  0
M  RGP  1   1   2
M  END)CTAB"_ctab;
    auto mbV2K = MolToMolBlock(*m);
    CHECK(mbV2K.find("M  ISO") == std::string::npos);
    CHECK(mbV2K.find("M  RGP") != std::string::npos);
    auto mbV3K = MolToV3KMolBlock(*m);
    CHECK(mbV3K.find("MASS") == std::string::npos);
    CHECK(mbV3K.find("RGROUPS") != std::string::npos);
  }
  {
    auto m = R"CTAB(
  MJ201100

  3  2  0  0  0  0  0  0  0  0999 V2000
   -1.5623    1.6625    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.2767    1.2500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.5623    2.4875    0.0000 A   0  0  0  0  0  0  0  0  0  0  0  0
  2  1  1  0  0  0  0
  1  3  1  0  0  0  0
M  ISO  1   3   3
M  END)CTAB"_ctab;
    auto mbV2K = MolToMolBlock(*m);
    CHECK(mbV2K.find("M  ISO") != std::string::npos);
    auto mbV3K = MolToV3KMolBlock(*m);
    CHECK(mbV3K.find("MASS") != std::string::npos);
  }
}

void testMolFileGithub8265() {
  auto m = "C"_smiles;
  auto conf = new Conformer(1);
  m->addConformer(conf);

  for (int i = 0; i < 2; ++i) {
    RDGeom::Point3D pos{0., 0., 0.};

    // Make sure se switch to V3000 then coords are out of bounds
    //  and that we stay with V2K otherwise.
    {
      pos[i] = 100000.;
      conf->setAtomPos(0, pos);
      auto mbV2K = MolToMolBlock(*m);
      CHECK(mbV2K.find("M  V30") != std::string::npos);
      CHECK(v2::FileParsers::MolFromMolBlock(mbV2K));
      try {
        MolToV2KMolBlock(*m);
        CHECK(0);
      } catch (ValueErrorException &e) {
        CHECK(std::string(
                "V2000 format does not support atom positions <= -10000 or >= 100000") ==
            e.what());
      }
    }

    {
      pos[i] = 99999.;
      conf->setAtomPos(0, pos);
      auto mbV2k = MolToMolBlock(*m);
      CHECK(mbV2k.find("M  V30") == std::string::npos);
      CHECK(v2::FileParsers::MolFromMolBlock(mbV2k));
    }

    {
      pos[i] = -10000.;
      conf->setAtomPos(0, pos);
      auto mbV2k = MolToMolBlock(*m);
      CHECK(mbV2k.find("M  V30") != std::string::npos);
      CHECK(v2::FileParsers::MolFromMolBlock(mbV2k));
      try {
        MolToV2KMolBlock(*m);
        CHECK(0);
      } catch (ValueErrorException &e) {
        CHECK(std::string(
                "V2000 format does not support atom positions <= -10000 or >= 100000") ==
            e.what());
      }
    }

    {
      pos[i] = -9999.;
      conf->setAtomPos(0, pos);
      auto mbV2k = MolToMolBlock(*m);
      CHECK(mbV2k.find("M  V30") == std::string::npos);
      CHECK(v2::FileParsers::MolFromMolBlock(mbV2k));
    }
  }
}

TEST_CASE("Molecule writing") {
  RDLog::InitLogs();

  testSmilesWriter();

  testSmilesWriter2();

  testSmilesWriterNoNames();

  testSmilesWriterClose();

  testSDWriter();

  testTDTWriter();

  testSmilesWriterStrm();

  testSDWriterStrm();

  testTDTWriterStrm();

  testSDMemoryCorruption();

  testIssue265();

  testMolFileChiralFlag();

  testMolFileTotalValence();

  testMolFileWithRxn();

  testZBO();

  testSDWriterOptions();

  testV3000WriterDetails();

  testV3000DoublePrecision();

  testGithub187();

  testGithub186();

  testGithub189();

  testGithub266();

  testGithub268();

  testGithub357();

  testNeedsUpdatePropertyCacheSDWriter();

  testIssue3525000();

  testGithub488();

  testGithub611();

  testGetSDText();

  testMolFileWriterDativeBonds();

  testRGPMolFileWriterV2KV3K();

  testMolFileGithub8265();
}
