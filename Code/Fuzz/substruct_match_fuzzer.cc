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
// Fuzz harness for RDKit's substructure matching stack, which no existing
// OSS-Fuzz target reaches: SMARTS query parsing into query objects, query
// adjustment (MolOps::adjustQueryProperties) and the recursive graph matcher
// (Substruct/SubstructMatch.cpp) plus the generic-match path (QueryOps).
//
// Threat model:
// * Untrusted input: both the SMARTS query text and the target SMILES text,
//   plus an optional JSON blob fed to updateSubstructMatchParamsFromJSON -
//   all arrive from attacker-controlled sources in RDKit applications.
// * Trust boundary: SmartsToMol / SmilesToMol parse, adjustQueryProperties
//   and SubstructMatch.
// * Bugs in scope: memory safety in query construction and matching,
//   pathological blowups (matching is bounded to kMaxMatches; recursive
//   queries remain a genuine timeout-finding surface), JSON parameter
//   parsing, and logic errors in chirality/aromaticity matching.

#include <fuzzer/FuzzedDataProvider.h>

#include <cstdint>
#include <memory>
#include <string>

#include <GraphMol/MolOps.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Substruct/SubstructMatch.h>

namespace {
constexpr unsigned int kMaxMatches = 500;
}  // namespace

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  FuzzedDataProvider fdp(data, size);

  const uint8_t options = fdp.ConsumeIntegral<uint8_t>();
  if (fdp.remaining_bytes() == 0) {
    return 0;
  }
  std::string payload = fdp.ConsumeRemainingBytesAsString();

  // Input layout: "query##target" with an optional "%%json" suffix on the
  // target part. query is SMARTS, target is SMILES.
  const auto sep = payload.find("##");
  if (sep == std::string::npos) {
    return 0;
  }
  const std::string query_str = payload.substr(0, sep);
  std::string rest = payload.substr(sep + 2);
  std::string json;
  const auto jsep = rest.find("%%");
  if (jsep != std::string::npos) {
    json = rest.substr(jsep + 2);
    rest = rest.substr(0, jsep);
  }
  const std::string target_str = rest;

  const bool use_chirality = options & 0x01;
  const bool use_query_query = options & 0x02;
  const bool aromatic_matches = options & 0x04;
  const bool adjust_query = options & 0x08;
  const bool use_json_params = options & 0x10;

  try {
    std::unique_ptr<RDKit::ROMol> query(RDKit::SmartsToMol(query_str));
    if (!query) {
      return 0;
    }
    std::unique_ptr<RDKit::ROMol> target(RDKit::SmilesToMol(target_str, 0, true));
    if (!target) {
      return 0;
    }

    RDKit::SubstructMatchParameters ps;
    ps.useChirality = use_chirality;
    ps.useQueryQueryMatches = use_query_query;
    ps.aromaticMatchesConjugated = aromatic_matches;
    ps.maxMatches = kMaxMatches;
    if (use_json_params && !json.empty()) {
      RDKit::updateSubstructMatchParamsFromJSON(ps, json);
      ps.maxMatches = kMaxMatches;  // stay bounded regardless of the JSON
    }

    if (adjust_query) {
      RDKit::MolOps::AdjustQueryParameters aps;
      aps.makeBondsGeneric = options & 0x20;
      aps.makeAtomsGeneric = options & 0x40;
      aps.adjustDegree = !(options & 0x80);
      std::unique_ptr<RDKit::ROMol> adjusted(
          RDKit::MolOps::adjustQueryProperties(*query, &aps));
      if (adjusted) {
        query = std::move(adjusted);
      }
    }

    RDKit::SubstructMatch(*target, *query, ps);
  } catch (...) {
    // Malformed queries/targets surface as RDKit exceptions; ignore them.
  }

  return 0;
}
