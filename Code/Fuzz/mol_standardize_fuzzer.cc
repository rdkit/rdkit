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
// Fuzz harness for RDKit's molecule standardization module (Code/GraphMol/
// MolStandardize), which no existing OSS-Fuzz target reaches: the cleanup
// pipeline, normalizer transforms, reionizer, fragment remover, tautomer
// canonicalization and fragment parent selection.
//
// Threat model:
// * Untrusted input: the SMILES string (primary) and an optional JSON blob
//   parsed into CleanupParameters via updateCleanupParamsFromJSON - both
//   attacker-controlled in RDKit applications (standardization runs on
//   deposited/deployed molecule data).
// * Trust boundary: SmilesToMol parse, the standardization ops below, and
//   the JSON parameter parser.
// * Bugs in scope: memory safety in the transform catalogs and rewrite
//   logic, pathological blowups in tautomer enumeration (canonicalTautomer
//   explores the tautomer graph; a genuinely pathological molecule is a
//   timeout finding), and logic errors surfaced by MolToSmiles on the
//   standardized output.

#include <fuzzer/FuzzedDataProvider.h>

#include <cstdint>
#include <memory>
#include <string>

#include <GraphMol/MolStandardize/MolStandardize.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  FuzzedDataProvider fdp(data, size);

  const uint8_t op = fdp.ConsumeIntegral<uint8_t>();
  if (fdp.remaining_bytes() == 0) {
    return 0;
  }
  const uint8_t options = fdp.ConsumeIntegral<uint8_t>();
  if (fdp.remaining_bytes() == 0) {
    return 0;
  }
  std::string payload = fdp.ConsumeRemainingBytesAsString();

  // Input layout: "smiles##json" (JSON part optional).
  const auto sep = payload.find("##");
  const std::string smiles_str =
      sep == std::string::npos ? payload : payload.substr(0, sep);
  const std::string json =
      sep == std::string::npos ? "" : payload.substr(sep + 2);

  const bool sanitize = options & 0x01;
  const bool use_json = options & 0x02;

  try {
    std::unique_ptr<RDKit::ROMol> mol(RDKit::SmilesToMol(smiles_str, 0, sanitize));
    if (!mol) {
      return 0;
    }

    RDKit::MolStandardize::CleanupParameters params;
    if (use_json && !json.empty()) {
      RDKit::MolStandardize::updateCleanupParamsFromJSON(params, json);
    }

    std::unique_ptr<RDKit::RWMol> input(new RDKit::RWMol(*mol));
    std::unique_ptr<RDKit::RWMol> res;
    switch (op & 0x07) {
      case 0:
        res.reset(RDKit::MolStandardize::cleanup(input.get(), params));
        break;
      case 1:
        res.reset(RDKit::MolStandardize::normalize(input.get(), params));
        break;
      case 2:
        res.reset(RDKit::MolStandardize::reionize(input.get(), params));
        break;
      case 3:
        res.reset(RDKit::MolStandardize::removeFragments(input.get(), params));
        break;
      case 4:
        res.reset(RDKit::MolStandardize::canonicalTautomer(input.get(), params));
        break;
      case 5:
        res.reset(RDKit::MolStandardize::tautomerParent(*input, params));
        break;
      case 6:
        res.reset(RDKit::MolStandardize::fragmentParent(*input, params));
        break;
      default: {  // cleanup followed by tautomer parent
        // unique_ptr so a throw from tautomerParent (e.g. while loading the
        // tautomer rules named in the JSON parameters) cannot leak cleaned:
        // the outer catch skips manual deletes.
        std::unique_ptr<RDKit::RWMol> cleaned(
            RDKit::MolStandardize::cleanup(input.get(), params));
        if (cleaned) {
          res.reset(RDKit::MolStandardize::tautomerParent(*cleaned, params));
        }
        break;
      }
    }
    if (res) {
      RDKit::MolToSmiles(*res);
    }
  } catch (...) {
    // Standardization failures on exotic input are RDKit exceptions; ignore.
  }

  return 0;
}
