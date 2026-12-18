//
//  2019, Daniel Probst, Reymond Group @ University of Bern
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <RDGeneral/RDLog.h>
#include <GraphMol/RDKitBase.h>
#include <catch2/catch_all.hpp>
#include <RDGeneral/utils.h>
#include <GraphMol/SmilesParse/SmilesParse.h>

#include <GraphMol/Fingerprints/MHFP.h>

#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/FileParsers/FileParsers.h>

#include <GraphMol/Fingerprints/MHFP.h>

using namespace RDKit;

void testMHFPInit() {

  std::string s = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C";
  std::string t = "Cn1cnc2c1c(=O)[nH]c(=O)n2C";

  ROMol *mol_s = SmilesToMol(s);
  ROMol *mol_t = SmilesToMol(t);

  MHFPFingerprints::MHFPEncoder enc(128, 42);
  auto fp_s = enc.Encode(s);
  auto fp_t = enc.Encode(t);

  auto fp_mol_s = enc.Encode(*mol_s);
  auto fp_mol_t = enc.Encode(*mol_t);

  CHECK(fp_s.size() == 128);
  CHECK(fp_s[0] == fp_mol_s[0]);
  CHECK(fp_t[127] == fp_mol_t[127]);

  delete mol_s;
  delete mol_t;

}

void testMHFPHashing() {

  MHFPFingerprints::MHFPEncoder enc(8);

  std::vector<uint32_t> input_a = {1, 2, 4, 5, 6, 7, 8, 9};

  std::vector<uint32_t> output_a = {188049437,  364485576, 737251017,
                                    810894466,  300249621, 154369992,
                                    2221926165, 283729444};

  CHECK(enc.FromArray(input_a) == output_a);

  std::vector<std::string> input_b = {"a", "b", "c", "d", "e", "f"};

  std::vector<uint32_t> output_b = {631555539, 835857365, 445245415, 4162827301,
                                    955545975, 943207071, 712975995, 363547692};

  CHECK(enc.FromStringArray(input_b) == output_b);

}

void testMHFPShingling() {

  std::string s = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C";
  std::string t = "Cn1cnc2c1c(=O)[nH]c(=O)n2C";

  ROMol *mol_s = SmilesToMol(s);

  MHFPFingerprints::MHFPEncoder enc;

  auto fp_s = enc.Encode(s);
  auto fp_t = enc.Encode(t);

  auto sh_a = enc.CreateShingling(s);
  auto sh_b = enc.CreateShingling(*mol_s);

  CHECK(sh_a.size() == 44);
  CHECK(sh_b.size() == 44);

  CHECK(enc.CreateShingling(s, 3, false).size() == 42);
  CHECK(enc.CreateShingling(s, 3, true, false, true, 0).size() == 58);

  delete mol_s;

}

void testMHFPSECFP() {

  std::string s = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C";

  ROMol *mol_s = SmilesToMol(s);

  MHFPFingerprints::MHFPEncoder enc;
  auto fp_s = enc.EncodeSECFP(s, 3, true, false, true, 1, 16);

  auto fp_mol_s = enc.EncodeSECFP(*mol_s, 3, true, false, true, 1, 16);

  CHECK(fp_s.size() == 16);
  CHECK(fp_s[10]);
  CHECK(fp_s[15]);

  delete mol_s;

}

void testMHFPDistance() {

  std::string s = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C";
  std::string t = "Cn1cnc2c1c(=O)[nH]c(=O)n2C";

  MHFPFingerprints::MHFPEncoder enc;

  auto fp_s = enc.Encode(s);
  auto fp_t = enc.Encode(t);

  CHECK_THAT(MHFPFingerprints::MHFPEncoder::Distance(fp_s, fp_s), Catch::Matchers::WithinAbs(0.0, 1e-4));

  CHECK_THAT(MHFPFingerprints::MHFPEncoder::Distance(fp_s, fp_t), Catch::Matchers::WithinAbs(0.724121, 1e-4));

}

void testOrderDependence() {

  auto m1 = "C(CCCn1c2ccccc2c(c(C(NC2C3CC4CC(C3)CC2C4)=O)c1)=O)C"_smiles;
  REQUIRE(m1);
  auto m2 = "c1cccc2c(=O)c(C(=O)NC3C4CC5CC3CC(C4)C5)cn(CCCCC)c12"_smiles;
  REQUIRE(m2);

  MHFPFingerprints::MHFPEncoder enc;

  auto fp_s = enc.Encode(*m1);
  auto fp_t = enc.Encode(*m2);

  CHECK_THAT(MHFPFingerprints::MHFPEncoder::Distance(fp_s, fp_t), Catch::Matchers::WithinAbs(0.0, 1e-4));

}

TEST_CASE("MHFP fingerprint tests") {
  RDLog::InitLogs();
  testMHFPInit();
  testMHFPShingling();
  testMHFPHashing();
  testMHFPSECFP();
  testMHFPDistance();
  testOrderDependence();
}
