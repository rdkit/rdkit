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
// Fuzz harness for the RDKit molecule file-format parsers that the existing
// OSS-Fuzz targets never reach (those cover only MDL molfile blocks, SMILES
// strings and mol pickles): Tripos Mol2, XYZ, PDB, TPL, sequence formats
// (peptide/RNA/DNA, FASTA, HELM), CDXML, RDKit SVG metadata, PNG metadata,
// SCSR blocks, and the TDT / SDF / Mae stream suppliers.
//
// Threat model:
// * Untrusted input: the whole fuzz payload. Every parser below is an entry
//   point where RDKit-embedding applications hand attacker-controlled file
//   contents to the library.
// * Trust boundary: the MolFromXxxBlock / XxXToMol / supplier entry points
//   called in the switch below.
// * The attacker controls the entire buffer; a two byte FuzzedDataProvider
//   suffix selects the parser and its parameter bits (format selector from
//   the back, then option bits, payload first - the same FDP convention the
//   existing RDKit targets use).
// * Bugs in scope: memory-safety violations (ASan/MSan/UBSan), pathological
//   blowups (timeouts/OOM) and assertion failures on attacker-reachable
//   input. Supplier records are iterated with a bounded record count so the
//   harness itself does not turn a long file into a timeout.

#include <fuzzer/FuzzedDataProvider.h>

#include <cstddef>
#include <cstdint>
#include <memory>
#include <sstream>
#include <string>

#include <GraphMol/FileParsers/CDXMLParser.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/FileParsers/PNGParser.h>
#include <GraphMol/FileParsers/SequenceParsers.h>

namespace {

// Bound on records pulled from a stream supplier per input.
constexpr std::size_t kMaxSupplierRecords = 25;

// Pulls up to kMaxSupplierRecords records out of a supplier. Record-level
// parse failures end the iteration (the suppliers throw from next()).
template <typename Supplier>
void DrainSupplier(Supplier &supt) {
  for (std::size_t i = 0; i < kMaxSupplierRecords; ++i) {
    if (supt.atEnd()) {
      break;
    }
    try {
      auto mol = supt.next();
    } catch (...) {
      break;
    }
  }
}

}  // namespace

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  FuzzedDataProvider fdp(data, size);

  const uint8_t format = fdp.ConsumeIntegral<uint8_t>();
  if (fdp.remaining_bytes() == 0) {
    return 0;
  }
  const uint8_t options = fdp.ConsumeIntegral<uint8_t>();
  if (fdp.remaining_bytes() == 0) {
    return 0;
  }
  std::string payload = fdp.ConsumeRemainingBytesAsString();

  const bool sanitize = options & 0x01;
  const bool remove_hs = options & 0x02;
  unsigned int line = 0;

  try {
    switch (format & 0x0F) {
      case 0: {  // Tripos Mol2
        RDKit::v2::FileParsers::Mol2ParserParams ps;
        ps.sanitize = sanitize;
        ps.removeHs = remove_hs;
        ps.cleanupSubstructures = options & 0x04;
        auto mol = RDKit::v2::FileParsers::MolFromMol2Block(payload, ps);
        break;
      }
      case 1: {  // XYZ
        auto mol = RDKit::v2::FileParsers::MolFromXYZBlock(payload);
        break;
      }
      case 2: {  // PDB
        RDKit::v2::FileParsers::PDBParserParams ps;
        ps.sanitize = sanitize;
        ps.removeHs = remove_hs;
        ps.proximityBonding = options & 0x04;
        ps.flavor = (options >> 4) & 0x0F;
        auto mol = RDKit::v2::FileParsers::MolFromPDBBlock(payload, ps);
        break;
      }
      case 3: {  // TPL (BioCad)
        RDKit::v2::FileParsers::TPLParserParams ps;
        ps.sanitize = sanitize;
        ps.skipFirstConf = options & 0x04;
        std::istringstream stream(payload);
        auto mol =
            RDKit::v2::FileParsers::MolFromTPLDataStream(stream, line, ps);
        break;
      }
      case 4: {  // sequence strings (protein/RNA/DNA flavors)
        std::unique_ptr<RDKit::RWMol> mol(RDKit::SequenceToMol(payload, sanitize, (options >> 4) % 10));
        break;
      }
      case 5: {  // FASTA
        std::unique_ptr<RDKit::RWMol> mol(RDKit::FASTAToMol(payload, sanitize, (options >> 4) % 10));
        break;
      }
      case 6: {  // HELM
        std::unique_ptr<RDKit::RWMol> mol(RDKit::HELMToMol(payload, sanitize));
        break;
      }
      case 7: {  // CDXML
        RDKit::v2::CDXMLParser::CDXMLParserParams ps;
        ps.sanitize = sanitize;
        ps.removeHs = remove_hs;
        ps.parseQueries = options & 0x04;
        ps.strictQueryParsing = options & 0x08;
        auto mols = RDKit::v2::CDXMLParser::MolsFromCDXML(payload, ps);
        break;
      }
      case 8: {  // PNG metadata, one run per known tag
        for (const auto &tag : {RDKit::PNGData::smilesTag, RDKit::PNGData::molTag,
                                RDKit::PNGData::pklTag}) {
          auto mols = RDKit::PNGStringToMols(payload, tag);
        }
        break;
      }
      case 9: {  // TDT records via the stream supplier
        RDKit::v2::FileParsers::TDTMolSupplier supt(
            new std::istringstream(payload));
        DrainSupplier(supt);
        break;
      }
      case 10: {  // SDF records via the forward supplier
        RDKit::v2::FileParsers::MolFileParserParams ps;
        ps.sanitize = sanitize;
        ps.removeHs = remove_hs;
        ps.strictParsing = options & 0x04;
        RDKit::v2::FileParsers::ForwardSDMolSupplier supt(
            new std::istringstream(payload), true, ps);
        DrainSupplier(supt);
        break;
      }
#ifdef RDK_BUILD_MAEPARSER_SUPPORT
      case 11: {  // Schrodinger Mae records
        RDKit::v2::FileParsers::MaeMolSupplierParams ps;
        ps.sanitize = sanitize;
        ps.removeHs = remove_hs;
        RDKit::v2::FileParsers::MaeMolSupplier supt(
            new std::istringstream(payload), true, ps);
        DrainSupplier(supt);
        break;
      }
#endif
      case 12: {  // SCSR blocks
        auto mol = RDKit::v2::FileParsers::MolFromSCSRBlock(payload);
        break;
      }
      case 13: {  // RDKit SVG metadata
        std::unique_ptr<RDKit::RWMol> mol(RDKit::RDKitSVGToMol(payload, sanitize, remove_hs));
        break;
      }
      case 14: {  // single-molecule PNG metadata (SMILES tag path)
        std::unique_ptr<RDKit::ROMol> mol(RDKit::PNGStringToMol(payload));
        break;
      }
      default:
        break;
    }
  } catch (...) {
    // Parsers signal malformed input with RDKit exceptions; ignore them.
  }

  return 0;
}
