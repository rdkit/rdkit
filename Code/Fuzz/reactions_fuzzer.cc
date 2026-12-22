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
// Fuzz harness for RDKit's chemical reaction module (Code/GraphMol/
// ChemReactions), which no existing OSS-Fuzz target reaches.
//
// Threat model:
// * Untrusted input: reaction SMARTS/SMILES text ("A>>B" grammar with mapped
//   atoms and CXSMILES extensions) and MDL RXN blocks, both of which arrive
//   from attacker-controlled files in RDKit applications.
// * Trust boundary: RxnSmartsToChemicalReaction / ReactionFromRxnBlock.
// * After a successful parse the harness also exercises the transformation
//   side: template matching (initReactantMatchers) and runReactants with a
//   bounded product count, plus the writers (RxnSmiles/RxnSmarts/CXRxnSmiles/
//   RxnBlock) - the encode direction of the module.
// * Bugs in scope: memory safety on parser and graph-rewriting paths,
//   pathological blowups in template matching (runReactants is bounded to
//   100 product sets per input so the harness itself stays fast), and logic
//   errors surfaced by the write paths.

#include <fuzzer/FuzzedDataProvider.h>

#include <cstdint>
#include <memory>
#include <string>

#include <GraphMol/ChemReactions/Reaction.h>
#include <GraphMol/ChemReactions/ReactionParser.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>

namespace {
constexpr unsigned int kMaxProductsPerRun = 100;
constexpr std::size_t kMaxReactants = 3;
}  // namespace

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  FuzzedDataProvider fdp(data, size);

  const uint8_t mode = fdp.ConsumeIntegral<uint8_t>();
  if (fdp.remaining_bytes() == 0) {
    return 0;
  }
  const uint8_t options = fdp.ConsumeIntegral<uint8_t>();
  if (fdp.remaining_bytes() == 0) {
    return 0;
  }
  std::string payload = fdp.ConsumeRemainingBytesAsString();

  const bool use_smiles = options & 0x01;
  const bool allow_cx = options & 0x02;
  const bool sanitize = options & 0x04;
  const bool canonical_write = options & 0x08;
  const bool strict_parsing = options & 0x10;

  try {
    if (mode & 0x01) {
      // MDL RXN block parse + write-back round trip.
      RDKit::v2::FileParsers::MolFileParserParams ps;
      ps.sanitize = sanitize;
      ps.strictParsing = strict_parsing;
      auto rxn = RDKit::v2::ReactionParser::ReactionFromRxnBlock(payload, ps);
      if (rxn) {
        rxn->initReactantMatchers(true);
        RDKit::ChemicalReactionToRxnBlock(*rxn, false, strict_parsing);
      }
      return 0;
    }

    // Reaction SMILES/SMARTS path: "reaction##reactant.mol.smiles".
    const auto sep = payload.find("##");
    if (sep == std::string::npos) {
      return 0;
    }
    const std::string rxn_str = payload.substr(0, sep);
    const std::string reactant_str = payload.substr(sep + 2);

    std::unique_ptr<RDKit::ChemicalReaction> rxn(
        RDKit::RxnSmartsToChemicalReaction(rxn_str, nullptr, use_smiles, allow_cx));
    if (!rxn) {
      return 0;
    }
    rxn->initReactantMatchers(true);

    RDKit::SmilesWriteParams wps;
    wps.canonical = canonical_write;
    RDKit::ChemicalReactionToRxnSmiles(*rxn, wps);
    RDKit::ChemicalReactionToRxnSmarts(*rxn, wps);
    RDKit::ChemicalReactionToCXRxnSmiles(*rxn, wps);
    RDKit::ChemicalReactionToRxnBlock(*rxn);

    if (reactant_str.empty()) {
      return 0;
    }
    RDKit::MOL_SPTR_VECT reactants;
    std::size_t start = 0;
    while (reactants.size() < kMaxReactants) {
      const auto dot = reactant_str.find('.', start);
      std::string part = reactant_str.substr(
          start, dot == std::string::npos ? std::string::npos : dot - start);
      if (!part.empty()) {
        RDKit::ROMol *mol = RDKit::SmilesToMol(part, 0, sanitize);
        if (!mol) {
          return 0;
        }
        reactants.push_back(RDKit::ROMOL_SPTR(mol));
      }
      if (dot == std::string::npos) {
        break;
      }
      start = dot + 1;
    }
    if (reactants.size() == rxn->getNumReactantTemplates()) {
      rxn->runReactants(reactants, kMaxProductsPerRun);
    }
  } catch (...) {
    // Malformed input surfaces as RDKit exceptions; ignore them.
  }

  return 0;
}
