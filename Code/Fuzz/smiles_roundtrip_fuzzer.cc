// Copyright 2026 Google LLC
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// Fuzz harness for RDKit's SMILES/CXSMILES *write* direction and the
// canonicalization machinery behind it. The existing OSS-Fuzz targets only
// parse molecules; the writers (MolToSmiles/MolToCXSmiles/MolToMolBlock),
// the canonical ranking (Canon.cpp/new_canon), stereo perception
// (FindStereo/Chirality) and wedge-bond assignment (WedgeBonds) are dark in
// the public coverage data (1000+ dark lines each).
//
// Threat model:
// * Untrusted input: a SMILES/CXSMILES string (attacker-controlled text).
// * Trust boundary: SmilesToMol parse, then the harness re-serializes with a
//   matrix of writer options and reparses the produced mol block.
// * The round trip parse->write->reparse->write exercises encode-side code
//   that no current target reaches; parse failures are ignored, memory
//   errors anywhere are findings.

#include <fuzzer/FuzzedDataProvider.h>

#include <cstdint>
#include <memory>
#include <string>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/FileParsers/FileParsers.h>

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  FuzzedDataProvider fdp(data, size);

  const uint8_t options = fdp.ConsumeIntegral<uint8_t>();
  if (fdp.remaining_bytes() == 0) {
    return 0;
  }
  std::string payload = fdp.ConsumeRemainingBytesAsString();

  const bool sanitize = options & 0x01;
  const bool cxsmiles_out = options & 0x02;
  const bool include_stereo = !(options & 0x04);
  const bool kekulize = options & 0x08;
  const bool force_v3000 = options & 0x10;
  const bool canonical = options & 0x20;
  const bool all_bonds_explicit = options & 0x40;
  const bool strict_reparse = options & 0x80;

  try {
    std::unique_ptr<RDKit::ROMol> mol(RDKit::SmilesToMol(payload, 0, sanitize));
    if (!mol) {
      return 0;
    }

    RDKit::SmilesWriteParams wps;
    wps.doIsomericSmiles = include_stereo;
    wps.doKekule = kekulize;
    wps.canonical = canonical;
    wps.allBondsExplicit = all_bonds_explicit;

    RDKit::MolToSmiles(*mol, wps);
    if (cxsmiles_out) {
      RDKit::MolToCXSmiles(*mol, wps);
    }

    try {
      std::string block = RDKit::MolToMolBlock(*mol, include_stereo, -1,
                                               kekulize, force_v3000);
      RDKit::v2::FileParsers::MolFileParserParams ps;
      ps.sanitize = sanitize;
      ps.removeHs = false;
      ps.strictParsing = strict_reparse;
      std::unique_ptr<RDKit::ROMol> back(
          RDKit::v2::FileParsers::MolFromMolBlock(block, ps));
      if (back) {
        RDKit::MolToSmiles(*back, wps);
      }
    } catch (...) {
      // Writer/reparser complaints on exotic molecules are expected; memory
      // errors are not.
    }
  } catch (...) {
    // Malformed input surfaces as RDKit parse exceptions; ignore them.
  }

  return 0;
}
