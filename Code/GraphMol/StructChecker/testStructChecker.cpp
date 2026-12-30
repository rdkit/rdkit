//
//  Copyright (C) 2016 Novartis Institutes for BioMedical Research
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <catch2/catch_all.hpp>
#include <RDGeneral/test.h>
#include "../RDKitBase.h"
#include "../FileParsers/FileParsers.h"  //MOL single molecule !
#include "../FileParsers/MolSupplier.h"  //SDF

#include "../SmilesParse/SmilesParse.h"
#include "../SmilesParse/SmilesWrite.h"
#include "../SmilesParse/SmartsWrite.h"
#include "../Substruct/SubstructMatch.h"
#include "../../RDGeneral/BadFileException.h"

#include "StructChecker.h"
#include "StructCheckerOptions.h"
#include "Stereo.h"
#include "Pattern.h"

using namespace RDKit;
using namespace RDKit::StructureCheck;

void testFlags()  // PASSED
{
  ;
  ;

  unsigned int flags = RDKit::StructureCheck::StructChecker::STEREO_ERROR;
  std::string str =
      RDKit::StructureCheck::StructChecker::StructureFlagsToString(flags);
  unsigned int f2 =
      RDKit::StructureCheck::StructChecker::StringToStructureFlags(str);
  ;
  CHECK(flags == f2);

  flags = RDKit::StructureCheck::StructChecker::STEREO_ERROR |
          RDKit::StructureCheck::StructChecker::TRANSFORMED;
  str = RDKit::StructureCheck::StructChecker::StructureFlagsToString(flags);
  f2 = RDKit::StructureCheck::StructChecker::StringToStructureFlags(str);
  ;
  CHECK(flags == f2);

  flags = 0xFFFF;  // &(~0x0080); // - unused bit
  str = StructChecker::StructureFlagsToString(flags);
  f2 = StructChecker::StringToStructureFlags(str);
  ;
  CHECK((flags & (~0x0080)) == f2);

  str = " STEREO_ERROR ,\t TRANSFORMED [xXx}";  // 'stability test with minor
                                                // syntax errors'
  flags = RDKit::StructureCheck::StructChecker::STEREO_ERROR |
          RDKit::StructureCheck::StructChecker::TRANSFORMED;
  f2 = StructChecker::StringToStructureFlags(str);
  ;
  CHECK(flags == f2);

  ;
}
//--------------------------------------------------------------------------

void testOptionsJSON()  // PASSED
{
  ;
  ;

  StructCheckerOptions options;

  ;
  CHECK((parseOptionsJSON("{}", options)));
  ;
  CHECK((!parseOptionsJSON("{...error..}", options)));
  bool ok;
  ;
  ok = parseOptionsJSON("{\"Verbose\": true, \"CheckStereo\": true}", options);
  CHECK((ok && options.Verbose && options.CheckStereo));
  //    RDLog(rdInfoLog) << "......... results ........\n";
  CHECK(ok);

  ;
}

void doLoadOptionsFromFiles(StructCheckerOptions &options,
                            const std::string &dirBase = "",
                            bool strict = true) {
  bool ok;
  const std::string rdbase = getenv("RDBASE") ? getenv("RDBASE") : ".";
  std::string testDataDir;
  if (dirBase == "") {
    testDataDir = rdbase + "/Code/GraphMol/StructChecker/test/";
  } else {
    testDataDir = dirBase;
  }
  if (options.Verbose) {
    ;
  }

  if (options.Verbose) {
    ;
  }
  ok = options.loadGoodAugmentedAtoms(testDataDir + "checkfgs.chk");
  CHECK(ok);

  if (options.Verbose) {
    ;
  }
  ok = options.loadAcidicAugmentedAtoms(testDataDir + "checkfgs.aci");
  CHECK((!strict || ok));

  if (options.Verbose) {
    ;
  }
  ok = options.loadAugmentedAtomTranslations(testDataDir + "checkfgs.trn");
  CHECK(ok);

  // RDLog(rdInfoLog) << "loadPatterns patterns.sdf\n";
  // ok = options.loadPatterns("testDataDir + patterns.sdf");
  // CHECK(ok);

  //....

  if (options.Verbose) {
    ;
  }
  ok = options.loadTautomerData(testDataDir + "tautomer.sdf");
  CHECK((!strict || ok));

  if (options.Verbose) {
    ;
  }
  ok = options.loadTautomerData(testDataDir + "tautomer.rdf");
  CHECK((!strict || ok));

  // options.Verbose = true;
}

void testLoadOptionsFromFiles() {
  ;
  ;

  StructCheckerOptions options;
  // options.Verbose = true;
  doLoadOptionsFromFiles(options);
  ;
}
//--------------------------------------------------------------------------

void test1() {
  ;
  ;
  const char *smols[] = {
      "CCC",  // tmp
      "OC[C@@H](O1)[C@@H](O)[C@H](O)[C@@H]2[C@@H]1c3c(O)c(OC)c(O)cc3C(=O)"
      "O2",  // Bergenin (cuscutin) (a resin) (C14H16O9)
  };
  StructCheckerOptions options;
  doLoadOptionsFromFiles(options);
  // options.Verbose = true;
  /*
      bool ok = loadOptionsFromFiles(options,
          "", // augmentedAtomTranslationsFile = "",
          "", // patternFile = "",       // file with clean patterns
          "", // rotatePatternFile = "", // file with rotate patterns
          "", // stereoPatternFile = "", // file with stereo patterns
          "");// tautomerFile = "");
      CHECK(ok);
  */
  StructChecker chk(options);
  for (auto &smol : smols) {
    RWMol *mol = SmilesToMol(smol);
    REQUIRE(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    ;
    ;
    delete mol;
    CHECK(true);
  }
  ;
}

void test2() {
  ;
  ;
  const char *smols[] = {
      "CCC",  // tmp
      "OC[C@@H](O1)[C@@H](O)[C@H](O)[C@@H]2[C@@H]1c3c(O)c(OC)c(O)cc3C(=O)"
      "O2",  // Bergenin (cuscutin) (a resin) (C14H16O9)
  };

  StructCheckerOptions options;
  doLoadOptionsFromFiles(options);
  // options.Verbose = true;

  StructChecker chk(options);
  for (auto &smol : smols) {
    RWMol *mol = SmilesToMol(smol);
    REQUIRE(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    ;
    ;
    delete mol;
    CHECK(true);
  }
  ;
}

//--------------------------------------------------------------------------

const char *substance_310975001 =
    "310975001\n"
    "  -OEChem-06071611182D\n"
    "\n"
    " 10 10  0     1  0  0  0  0  0999 V2000\n"
    "    1.1317   -0.3264    0.0000 N   0  0  3  0  0  0  0  0  0  0  0  0\n"
    "    0.3470    0.7535    0.0000 C   0  0  3  0  0  0  0  0  0  0  0  0\n"
    "    0.3470   -0.0715    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.1317    1.0084    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.6166    0.3410    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.2363    1.3369    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    1.3452   -1.1233    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -1.0332    1.1233    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.7618   -1.7067    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -1.6166    1.7067    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "  1  3  1  0  0  0  0\n"
    "  1  5  1  0  0  0  0\n"
    "  1  7  1  0  0  0  0\n"
    "  2  3  1  0  0  0  0\n"
    "  2  4  1  0  0  0  0\n"
    "  2  6  1  0  0  0  0\n"
    "  4  5  1  0  0  0  0\n"
    "  6  8  1  0  0  0  0\n"
    "  7  9  1  0  0  0  0\n"
    "  8 10  1  0  0  0  0\n"
    "M  END\n"
    "> <EXPECTED>\n"
    "['stereo_error']\n"
    "\n"
    "> <GOT>\n"
    "['atom_check_failed']\n"
    "\n"
    "$$$$\n";
//----------------------------------
// CIS_TRANS_EITHER is BondDir::EITHERDOUBLE (i.e.crossed double bond)
// squiggle bond from chiral center
const char *Mrv1561_08171605252D =
    "Mrv1561_08171605252D\n"
    "\n\n"
    "  5  4  0     0  0  0  0  0  0999 V2000\n"
    "   -1.7411    2.3214    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.9161    2.3214    0.0000 C   0  0  3  0  0  0  0  0  0  0  0  0\n"
    "   -0.0911    2.3214    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.9161    3.1464    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.9161    1.4964    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\n"
    "  1  2  1  0  0  0  0\n"
    "  2  3  1  0  0  0  0\n"
    "  2  5  1  0  0  0  0\n"
    "  2  4  1  4  0  0  0\n"
    "M  END\n"
    "$$$$\n";
// Avalon : ['EITHER_WARNING', 'DUBIOUS_STEREO_REMOVED']
// RDKit : ATOM_CHECK_FAILED
//--------------------

//    crossed double bond (2D)
const char *Mrv1561_08171605322D =
    "Mrv1561 08171605322D 0   0.00000     0.00000     0\n"
    "\n\n"
    " 4  3   0     0  0  0  0  0  0999 V2000\n"
    "   -0.4241   -1.7187    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.4009   -1.7187    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.8366   -1.0043    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.8134   -2.4332    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "  1  3  1  0  0  0  0\n"
    "  2  4  1  0  0  0  0\n"
    "  1  2  2  3  0  0  0\n"
    "M  END\n"
    "$$$$\n";
// Avalon : []
// RDKit : ATOM_CHECK_FAILED, EITHER_WARNING, DUBIOUS_STEREO_REMOVED
//--------------------

// squiggle bond from double bond (2D)
const char *Mrv1561_08171605332D =
    "Mrv1561 08171605332D 0   0.00000     0.00000     0\n"
    "\n\n"
    " 4  3   0     0  0  0  0  0  0999 V2000\n"
    "   -0.4241   -1.7187    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.4009   -1.7187    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "   -0.8366   -1.0043    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.8134   -2.4332    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "  1  3  1  0  0  0  0\n"
    "  1  2  2  0  0  0  0\n"
    "  2  4  1  0  0  0  0\n"
    "M  END\n"
    "$$$$\n";
// Avalon : ['EITHER_WARNING', 'DUBIOUS_STEREO_REMOVED']
// RDKit : ATOM_CHECK_FAILED, EITHER_WARNING, DUBIOUS_STEREO_REMOVED
//------------
void testStereo()  // stereochemistry
{
  ;
  ;
  const char *smols[] = {
      "COC(=O)C(\\C)=C\\C1C(C)(C)[C@H]1C(=O)O[C@@H]2C(C)=C(C(=O)C2)CC="
      "CC=C",  // Pyrethrin II (C22H28O5)
      "OC[C@@H](O1)[C@@H](O)[C@H](O)[C@@H]2[C@@H]1c3c(O)c(OC)c(O)cc3C(="
      "O)O2",  // Bergenin (cuscutin) (a resin) (C14H16O9)
      "OC[C@@H](O1)[C@@H](O)[C@H](O)[C@@H](O)[C@@H](O)1",  // Glucose
                                                           // (glucopyranose)
                                                           // (C6H12O6)
      "OC[C@@H](O1)[C@@H](O)[C@H](O)[C@@H]2[C@@H]1c3c(O)c(OC)c(O)cc3C(="
      "O)O2"  // Bergenin (cuscutin) (a resin) (C14H16O9)
  };

  StructCheckerOptions options;
  //    doLoadOptionsFromFiles(options);
  const std::string rdbase = getenv("RDBASE") ? getenv("RDBASE") : ".";
  const std::string testDataDir = rdbase + "/Code/GraphMol/StructChecker/test/";
  CHECK(options.loadGoodAugmentedAtoms(testDataDir + "checkfgs.chk"));
  CHECK(options.loadAcidicAugmentedAtoms(testDataDir + "checkfgs.aci"));
  //  options.Verbose = true;
  StructChecker chk(options);
  for (size_t i = 0; i < sizeof(smols) / sizeof(smols[0]); i++) {
    ;
    RWMol *mol = SmilesToMol(smols[i]);
    REQUIRE(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    delete mol;
    ;
    CHECK(true);
  }

  {
    ;
    ROMOL_SPTR mol(MolBlockToMol(substance_310975001));
    //      std::cerr << (size_t) mol.get() << std::endl;
    REQUIRE(mol.get());
    ;
    CHECK(CheckStereo(*mol.get()) == false);
    unsigned flags = chk.checkMolStructure(*static_cast<RWMol *>(mol.get()));
    ;
    ;
    //      CHECK(0!=(flags & StructChecker::STEREO_ERROR));
  }
  {
    const char *substance_set[] = {substance_310975001, Mrv1561_08171605252D,
                                   Mrv1561_08171605322D, Mrv1561_08171605332D};
    const unsigned res[] = {
        StructChecker::STEREO_ERROR,
        StructChecker::EITHER_WARNING | StructChecker::DUBIOUS_STEREO_REMOVED,
        0,  // ??
        StructChecker::EITHER_WARNING | StructChecker::DUBIOUS_STEREO_REMOVED,
    };
    for (size_t i = 0; i < sizeof(substance_set) / sizeof(*substance_set);
         i++) {
      ;
      ROMOL_SPTR mol(MolBlockToMol(substance_set[i]));
      REQUIRE(mol.get());
      ;
      /*
                  if (0 != (res[i] & StructChecker::STEREO_ERROR)) {
                      CHECK(CheckStereo(*mol) == false);
                  }
                  else {
      //                CHECK(CheckStereo(*mol) == true);
                  }
      */
      unsigned flags = chk.checkMolStructure(*static_cast<RWMol *>(mol.get()));
      ;
      ;
      ;
      //            CHECK((flags == res[i]);
      ;
    }
  }
  ;
}

void testOptionsDefault() {
  ;
  ;
  const char *smols[] = {
      "COC(=O)C",
      "COC(=O)C(\\C)=C\\C1C(C)(C)[C@H]1C(=O)O[C@@H]2C(C)=C(C(=O)C2)CC="
      "CC=C",  // Pyrethrin II (C22H28O5)
  };

  StructCheckerOptions options;
  //  options.Verbose = true;
  StructChecker chk(options);
  for (size_t i = 0; i < sizeof(smols) / sizeof(smols[0]); i++) {
    ;
    RWMol *mol = SmilesToMol(smols[i]);
    REQUIRE(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    delete mol;
    ;
    CHECK(0 == flags);
  }
  ;
}

void testCheckAtomWithDefaultGoodAtoms() {
  ;
  ;
  const char *smols[] = {
      "COC(=O)C",
  };

  StructCheckerOptions options;
  //  options.Verbose = true;
  StructChecker chk(options);
  for (size_t i = 0; i < sizeof(smols) / sizeof(smols[0]); i++) {
    ;
    RWMol *mol = SmilesToMol(smols[i]);
    REQUIRE(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    delete mol;
    ;
    CHECK(!(flags & StructChecker::ATOM_CHECK_FAILED));
  }
  ;
}

void testCheckAtom() {
  ;
  ;
  const char *smols[] = {
      "COC(=O)C",
  };

  StructCheckerOptions options;
  doLoadOptionsFromFiles(options);
  //  options.Verbose = true;
  StructChecker chk(options);
  for (size_t i = 0; i < sizeof(smols) / sizeof(smols[0]); i++) {
    ;
    RWMol *mol = SmilesToMol(smols[i]);
    REQUIRE(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    delete mol;
    ;
    //        CHECK(!(flags & StructChecker::ATOM_CHECK_FAILED));
  }
  ;
}

void testCheckAtomFiles() {
  ;
  ;
  const char *substance_set[] = {
      "Substance_310925001_310950000-003900.sdf",
      "Substance_310925001_310950000-012197.sdf",
      "Substance_310925001_310950000-021440.sdf",
      "Substance_310925001_310950000-021442.sdf",
  };
  unsigned ref[] = {
      (StructChecker::ATOM_CHECK_FAILED | StructChecker::TRANSFORMED),
      0,
      0,
      0,
  };
  StructCheckerOptions options;
  doLoadOptionsFromFiles(options);
  //  options.Verbose = true;
  StructChecker chk(options);

  const std::string rdbase = getenv("RDBASE") ? getenv("RDBASE") : ".";
  const std::string testDataDir =
      rdbase + "/Code/GraphMol/StructChecker/test/atom_check_failed/";
  for (size_t i = 0; i < sizeof(substance_set) / sizeof(*substance_set); i++) {
    ;

    RWMOL_SPTR mol(MolFileToMol(testDataDir + substance_set[i]));
    //      std::string exp;
    //      mol->getProp("EXPECTED", exp);
    //      RDLog(rdInfoLog) << "EXPECTED RES: " << exp;

    REQUIRE(mol.get());
    ;
    unsigned flags = chk.checkMolStructure(*mol.get());
    ;
    ;
    CHECK(flags == ref[i]);
  }
  ;
}

void testCheckMatch() {
  ;
  ;
  const std::string symbol = "C";
  const std::string pattern = "C,N,O";
  bool res = AtomSymbolMatch(symbol, pattern);
  ;
  CHECK(res);

  ;
  std::vector<AugmentedAtom> aa;
  std::vector<unsigned> match;
  std::vector<unsigned> atom_ring_status;
  std::vector<Neighbourhood> nbp;

  ROMol *mol = SmilesToMol("CO");
  SetupNeighbourhood(*mol, nbp);

  aa.push_back(AugmentedAtom("", "C(-N,O,P,S,I+1)", 0, RT_NONE, TP_NONE));
  StringToAugmentedAtom("C(-N,O,P,S,I+1)", aa.back());
  res = AAMatch(*mol, 0, aa[0], atom_ring_status, nbp, true);
  ;
  CHECK(res);

  StructCheckerOptions options;
  //  options.Verbose = true;
  options.setGoodAugmentedAtoms(aa);

  if (!options.GoodAtoms.empty()) {
    if (!CheckAtoms(*mol, options.GoodAtoms, options.Verbose)) {
      ;
    }
  }

  delete mol;
  ;
}

const char *nitro =
    "nitro.mol\n"
    "  ChemDraw08311606582D\n"
    "\n"
    "  4  3  0  0  0  0  0  0  0  0999 V2000\n"
    "   -0.7145   -0.6188    0.0000 O   0  5  0  0  0  0  0  0  0  0  0  0\n"
    "    0.0000    0.6188    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "    0.0000   -0.2062    0.0000 N   0  3  0  0  0  0  0  0  0  0  0  0\n"
    "    0.7145   -0.6188    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
    "  1  3  1  0      \n"
    "  2  3  2  0      \n"
    "  3  4  1  0      \n"
    "M  CHG  2   1  -1   3   1\n"
    "M  END";

void testNitro() {
  ;
  ;

  const std::string rdbase = getenv("RDBASE") ? getenv("RDBASE") : ".";
  const std::string testDataDir = rdbase + "/Code/GraphMol/StructChecker/test/";

  StructCheckerOptions options;
  CHECK(options.loadGoodAugmentedAtoms(testDataDir + "checkfgs.chk"));
  // options.Verbose = true;
  StructChecker chk(options);

  ROMOL_SPTR mol(MolBlockToMol(nitro));
  RWMol *rwmol = static_cast<RWMol *>(mol.get());
  REQUIRE(rwmol != nullptr);
  unsigned flags = chk.checkMolStructure(*rwmol);
  // N+1 should match N+1(=N,O)(-N,O-1)(-C,N,S) but doesn't
  std::cerr << "flags " << flags << std::endl;
  CHECK(0 == (flags & StructChecker::ATOM_CHECK_FAILED));
}

void testSpecificExamples() {
  ;
  ;
  StructCheckerOptions options;
  const std::string rdbase = getenv("RDBASE");
  const std::string testDataDir = rdbase + "/Data/struchk/";
  doLoadOptionsFromFiles(options, testDataDir, false);

  options.RemoveMinorFragments = true;
  options.CheckCollisions = true;
  options.CollisionLimitPercent = 3;
  options.CheckStereo = true;
  options.MaxMolSize = 999;
  // options.Verbose = true;
  StructChecker chk(options);
  {
    const char *smols[] = {
        "C[N+](C)(C)C",
        "CC(=C)C(OCC[N+](C)(C)C)=[N+](S(=O)(=O)C(F)(F)F)S(=O)(=O)C(F)(F)F",
        "OC(=O)[C@@H]1CC=CN1"};

    for (size_t i = 0; i < sizeof(smols) / sizeof(smols[0]); i++) {
      ;
      RWMol *mol = SmilesToMol(smols[i]);
      REQUIRE(mol);
      unsigned flags = chk.checkMolStructure(*mol);
      delete mol;
      CHECK(flags == 0);
      //      RDLog(rdInfoLog) <<
      //      StructChecker::StructureFlagsToString(flags)
      //                           << "\n";
      //      CHECK(!flags || flags == StructChecker::TRANSFORMED);
      //        CHECK(!(flags & StructChecker::ATOM_CHECK_FAILED));
    }
  }
  {
    std::string molb =
        "\n"
        "  Mrv1561 08261616022D\n"
        "\n"
        "  8  8  0  0  1  0            999 V2000\n"
        "    3.2170    2.5920    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  "
        "0\n"
        "    2.2609    1.5301    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  "
        "0\n"
        "    3.5724    0.4125    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  "
        "0\n"
        "    4.3260    0.0770    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  "
        "0\n"
        "    4.8781    0.6901    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  "
        "0\n"
        "    3.6586    1.2330    0.0000 C   0  0  1  0  0  0  0  0  0  0  0  "
        "0\n"
        "    4.4656    1.4045    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  "
        "0\n"
        "    3.0455    1.7850    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  "
        "0\n"
        "  1  8  2  0  0  0  0\n"
        "  2  8  1  0  0  0  0\n"
        "  3  4  1  0  0  0  0\n"
        "  3  6  1  0  0  0  0\n"
        "  4  5  2  0  0  0  0\n"
        "  5  7  1  0  0  0  0\n"
        "  6  7  1  0  0  0  0\n"
        "  6  8  1  6  0  0  0\n"
        "M  END\n";

    RWMol *mol = MolBlockToMol(molb);
    REQUIRE(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    delete mol;
    CHECK(flags == 0);
    //    RDLog(rdInfoLog) << StructChecker::StructureFlagsToString(flags)
    //                         << "\n";
    //    CHECK(!flags || flags == StructChecker::TRANSFORMED);
  }
  ;
}

void testSpecificOrder() {
  ;
  ;
  StructCheckerOptions options;

  options.RemoveMinorFragments = true;
  options.CheckCollisions = true;
  options.CollisionLimitPercent = 3;
  options.CheckStereo = true;
  options.MaxMolSize = 999;
  // options.Verbose = true;
  //  doLoadOptionsFromFiles(options);
  StructChecker chk(options);
  const char *smols[] = {"FC(F)O", "OC(F)F"};

  for (size_t i = 0; i < sizeof(smols) / sizeof(smols[0]); i++) {
    ;
    RWMol *mol = SmilesToMol(smols[i]);
    REQUIRE(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    delete mol;
    ;
    //      CHECK(flags == 0);
  }
}
void testTransformTau() {
  ;
  ;
  StructCheckerOptions options;

  options.RemoveMinorFragments = true;
  options.CheckCollisions = true;
  options.CollisionLimitPercent = 3;
  options.CheckStereo = true;
  options.MaxMolSize = 999;
  // options.Verbose = true;
  options.FromTautomer.push_back(ROMOL_SPTR(SmilesToMol("C=C")));
  options.ToTautomer.push_back(ROMOL_SPTR(SmilesToMol("C-C")));

  //  doLoadOptionsFromFiles(options);
  StructChecker chk(options);
  const char *smols[] = {"FC=C(F)O"};

  for (size_t i = 0; i < sizeof(smols) / sizeof(smols[0]); i++) {
    ;
    RWMol *mol = SmilesToMol(smols[i]);
    //      CHECK(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    ;
    CHECK(MolToSmiles(*mol) == "OC(F)CF");
    delete mol;
    ;
    CHECK(flags == StructChecker::TAUTOMER_TRANSFORMED);
  }
}

void testTransformAtoms() {
  ;
  ;
  StructCheckerOptions options;

  options.RemoveMinorFragments = false;
  options.CheckCollisions = false;
  options.CollisionLimitPercent = 3;
  options.CheckStereo = false;
  options.MaxMolSize = 999;
  options.Verbose = true;
  // options.Verbose = true;
  std::pair<AugmentedAtom, AugmentedAtom> tr1 =
      std::make_pair(AugmentedAtom(), AugmentedAtom());
  std::pair<AugmentedAtom, AugmentedAtom> tr2 =
      std::make_pair(AugmentedAtom(), AugmentedAtom());

  StringToAugmentedAtom("C(=O)(-C)", tr1.first);
  StringToAugmentedAtom("C(-O)(-C)", tr1.second);

  StringToAugmentedAtom("C(=C)(-F)", tr2.first);
  StringToAugmentedAtom("C(-C)(=F)", tr2.second);

  options.AugmentedAtomPairs.push_back(tr1);
  options.AugmentedAtomPairs.push_back(tr2);

  //  doLoadOptionsFromFiles(options);
  StructChecker chk(options);
  const char *smols[] = {"C(=O)C", "FC=CO"};

  for (size_t i = 0; i < sizeof(smols) / sizeof(smols[0]); i++) {
    ;
    RWMol *mol = SmilesToMol(smols[i]);
    REQUIRE(mol);
    ;
    unsigned flags = chk.checkMolStructure(*mol);
    ;
    delete mol;
    ;
    CHECK(flags & StructChecker::TRANSFORMED);
    CHECK(!(flags & StructChecker::FRAGMENTS_FOUND));
  }
}

void testAugmentedAtomTranslationsToAtomListQuery() {
  ;
  ;
  StructCheckerOptions options;
  options.RemoveMinorFragments = false;
  options.CheckCollisions = false;
  options.CollisionLimitPercent = 3;
  options.CheckStereo = false;
  options.MaxMolSize = 999;
  options.Verbose = true;
  std::pair<AugmentedAtom, AugmentedAtom> tr1 =
      std::make_pair(AugmentedAtom(), AugmentedAtom());

  StringToAugmentedAtom("C(=O)(-C)", tr1.first);
  StringToAugmentedAtom("C(-O,N,S,Ca)(-C)",
                        tr1.second);  // =O -> -2 valency element list
  options.AugmentedAtomPairs.push_back(tr1);

  options.Verbose = true;
  const char *smols[] = {
      "C(=O)C",
  };
  StructChecker chk(options);
  for (auto &smol : smols) {
    RWMol *mol = SmilesToMol(smol);
    REQUIRE(mol);
    unsigned flags = chk.checkMolStructure(*mol);
    ;
    ;
    delete mol;
    CHECK(flags & StructChecker::TRANSFORMED);
  }
  ;
}

void testCarboxylicAcids() {
  ;
  ;
  const std::string rdbase = getenv("RDBASE") ? getenv("RDBASE") : ".";
  const std::string testDataDir = rdbase + "/Code/GraphMol/StructChecker/test/";
  const std::string sdf =
      testDataDir +
      "Substance_310925001_310950000-000075-000075_Transf_Acidis.sdf";

  StructCheckerOptions options;
  // > <EXPECTED>
  // set(['transformed', 'fragments_found'])

  // Enable TransformAugmentedAtoms():
  doLoadOptionsFromFiles(options);      // for 'transformed'
  options.RemoveMinorFragments = true;  // for 'fragments_found'
  options.Verbose = true;
  StructChecker chk(options);

  try {
    RWMOL_SPTR mol(MolFileToMol(sdf));
    REQUIRE(mol.get());  // never
    std::string smiles = RDKit::MolToSmiles(*mol);
    ;
    // C=CC(C1=CC(=O)C=CC1=O)c1ccccc1.Cc1ccc(Cl)c(Nc2ccccc2C(=O)[O-])c1Cl.[Na+]
    unsigned flags = chk.checkMolStructure(*mol.get());
    ;
    ;
    ;
    CHECK(0 == (flags & StructChecker::ATOM_CHECK_FAILED));
    ;
  } catch (RDKit::BadFileException &e) {
    ;
  }
}

//==============================================================================

TEST_CASE("StructChecker testStructChecker") {

  ;
  ;

#if 1
  testFlags();
  testOptionsDefault();
  testOptionsJSON();
  try {
    testLoadOptionsFromFiles();
  } catch (...) {
    // relative path to pattern files must be correct !
  }
  testOptionsDefault();

  test1();
  test2();

  testCheckAtom();
  testCheckAtomFiles();
  testCheckAtomWithDefaultGoodAtoms();

  testStereo();
  testNitro();
#endif
  //  testSpecificExamples();
  testSpecificOrder();
  testTransformTau();
  testTransformAtoms();
  testAugmentedAtomTranslationsToAtomListQuery();
  testCarboxylicAcids();
  ;
}
