//  Copyright (c) 2025, Guillaume Godin Osmo Labs, PBC’s and others
//  All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above
//       copyright notice, this list of conditions and the following
//       disclaimer in the documentation and/or other materials provided
//       with the distribution.
//     * Neither the name of Novartis Institutes for BioMedical Research Inc.
//       nor the names of its contributors may be used to endorse or promote
//       products derived from this software without specific prior written
//       permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//

#include "Osmordred.h"
#include "OsmordredHelpers.h"

#include <boost/functional/hash.hpp>  // For custom hashing of pairs
#include <RDGeneral/RDLog.h>
#include <GraphMol/MolOps.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SanitException.h>

#include <GraphMol/Descriptors/BCUT.h>
#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/Subgraphs/Subgraphs.h>
#include <GraphMol/Subgraphs/SubgraphUtils.h>
#include <GraphMol/Bond.h>
#include <GraphMol/Atom.h>
#include <RDGeneral/export.h>
#include <RDGeneral/types.h>

#include <boost/graph/adjacency_list.hpp>

#include <set>
#include <cmath>  // For M_PI and pow
#include <tuple>
#include <map>
#include <string>
#include <utility>  // for std::pair
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include <array>
#include <chrono>
#include <boost/make_shared.hpp>
#include <limits>
#include <memory>
#include <new>

namespace RDKit {
namespace Descriptors {
namespace Osmordred {
using Clock = std::chrono::steady_clock;
using TimePoint = Clock::time_point;

// We're stuck in a bit of a bind because maxradius changes the number of
// information content descriptors which changes the total number, so when using
// the calcOsmordred function it MUST be 5
bool OsmordredOptions::isValid() const {
  if (icOptions.maxradius != 5) {
    BOOST_LOG(rdErrorLog)
        << "Whan calculating the entire osmordred descriptor set, information content maxradius must be 5\nUse calcInformationContent independently when changing maxradius"
        << std::endl;
    return false;
  }
  return true;
}
namespace {

//! thrown when OsmordredOptions::timeout is exceeded; aborts the molecule
class OsmordredTimeout : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

std::vector<double> toDoubles(double v) { return {v}; }
std::vector<double> toDoubles(std::vector<double> v) { return v; }
std::vector<double> toDoubles(const std::vector<int> &v) {
  return std::vector<double>(v.begin(), v.end());
}

//! One osmordred descriptor block: \c size values, in
//! getOsmordredDescriptorNames() order, computed together by \c calc.
struct OsmordredBlock {
  const char *name;
  unsigned int size;
  std::vector<double> (*calc)(OsmordredContext &ctx,
                              const OsmordredOptions &opts);
};

// clang-format off
constexpr std::array<OsmordredBlock, 60> kBlocks{{
    {"ABCIndex", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcABCIndex(ctx.mol()));
     }},
    {"AcidBase", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAcidBase(ctx.mol()));
     }},
    {"AdjacencyMatrix", 12,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAdjMatrixDescsL(ctx.mol()));
     }},
    {"Aromatic", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAromatic(ctx.mol()));
     }},
    {"AtomCount", 17,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAtomCounts(ctx));
     }},
    {"Autocorrelation", 606,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAutoCorrelation(ctx));
     }},
    {"BCUT", 24,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcBCUTs(ctx.mol()));
     }},
    {"BalabanJ", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcBalabanJUnweighted(ctx.mol()));
     }},
    {"BaryszMatrix", 104,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcBaryszMatrixDescsL(ctx.mol()));
     }},
    {"BertzCT", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(Descriptors::calcBertzCT(ctx.mol()));
     }},
    {"BondCount", 9,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcBondCounts(ctx));
     }},
    {"RNCGRPCG", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcRNCG_RPCG(ctx));
     }},
    {"CarbonTypes", 11,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcCarbonTypes(ctx.mol()));
     }},
    {"Chi", 56,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAllChiDescriptors(ctx.mol()));
     }},
    {"Constitutional", 16,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcConstitutional(ctx));
     }},
    {"DetourMatrix", 14,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcDetourMatrixDescsL(ctx.mol()));
     }},
    {"DistanceMatrix", 12,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcDistMatrixDescsL(ctx.mol()));
     }},
    {"EState", 404,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcEStateDescs(ctx, true));
     }},
    {"EccentricConnectivityIndex", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcEccentricConnectivityIndex(ctx.mol()));
     }},
    {"ExtendedTopochemicalAtom", 45,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcExtendedTopochemicalAtom(ctx.mol()));
     }},
    {"FragmentComplexity", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcFragmentComplexity(ctx.mol()));
     }},
    {"Framework", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcFramework(ctx));
     }},
    {"HydrogenBond", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcHydrogenBond(ctx));
     }},
    {"LogS", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcLogS(ctx.mol()));
     }},
    {"InformationContent", 42,
     +[](OsmordredContext &ctx, const OsmordredOptions &opts) {
       return toDoubles(calcInformationContent(ctx.mol(), opts.icOptions));
     }},
    {"KappaShapeIndex", 3,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcKappaShapeIndex(ctx.mol()));
     }},
    {"Lipinski", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcLipinskiGhose(ctx));
     }},
    {"McGowanVolume", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcMcGowanVolume(ctx));
     }},
    {"MoeType", 58,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcMoeType(ctx.mol()));
     }},
    {"MolecularDistanceEdge", 19,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcMolecularDistanceEdgeDescs(ctx.mol()));
     }},
    {"MolecularId", 12,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcMolecularId(ctx.mol()));
     }},
    {"PathCount", 21,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcPathCount(ctx.mol()));
     }},
    {"Polarizability", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcPolarizability(ctx));
     }},
    {"RingCount", 138,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcRingDescriptors(ctx.mol()));
     }},
    {"RotatableBond", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcRotatableBond(ctx.mol()));
     }},
    {"SLogP", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcSLogP(ctx.mol()));
     }},
    {"TopoPSA", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcTopoPSA(ctx.mol()));
     }},
    {"TopologicalCharge", 21,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcTopologicalChargeDescs(ctx.mol()));
     }},
    {"TopologicalIndex", 4,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcTopologicalIndex(ctx.mol()));
     }},
    {"VdwVolumeABC", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcVdwVolumeABC(ctx));
     }},
    {"VertexAdjacencyInformation", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcVertexAdjacencyInformation(ctx.mol()));
     }},
    {"WalkCount", 21,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcWalkCounts(ctx.mol()));
     }},
    {"Weight", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcWeight(ctx));
     }},
    {"WienerIndex", 2,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcWienerIndex(ctx.mol()));
     }},
    {"ZagrebIndex", 4,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcZagrebIndex(ctx.mol()));
     }},
    {"Pol", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcPol(ctx));
     }},
    {"MR", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcMR(ctx));
     }},
    {"Flexibility", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcFlexibility(ctx.mol()));
     }},
    {"Schultz", 1,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcSchultz(ctx.mol()));
     }},
    {"AlphaKappaShapeIndex", 3,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAlphaKappaShapeIndex(ctx.mol()));
     }},
    {"HEState", 88,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcHEStateDescs(ctx.mol()));
     }},
    {"BEState", 1460,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcBEStateDescs(ctx));
     }},
    {"Abrahams", 6,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAbrahams(ctx.mol()));
     }},
    {"ANMat", 25,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcANMat(ctx.mol()));
     }},
    {"ASMat", 20,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcASMat(ctx.mol()));
     }},
    {"AZMat", 15,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAZMat(ctx.mol()));
     }},
    {"DSMat", 20,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcDSMat(ctx.mol()));
     }},
    {"DN2Mat", 20,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcDN2Mat(ctx.mol()));
     }},
    {"Frags", 214,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcFrags(ctx.mol()));
     }},
    {"AddFeatures", 7,
     +[](OsmordredContext &ctx, const OsmordredOptions &) {
       return toDoubles(calcAddFeatures(ctx.mol()));
     }},
}};
// clang-format on

constexpr unsigned int totalBlockSize() {
  unsigned int res = 0;
  for (const auto &blk : kBlocks) {
    res += blk.size;
  }
  return res;
}
constexpr unsigned int NUM_OSMORDRED = 3588;
static_assert(totalBlockSize() == NUM_OSMORDRED,
              "osmordred block sizes must add up to the descriptor count");

std::vector<double> nanRow() {
  return std::vector<double>(NUM_OSMORDRED,
                             std::numeric_limits<double>::quiet_NaN());
}

// Fast aggregate: computes all descriptor blocks in one pass, sharing the
// intermediates in one OsmordredContext. A block that throws, or that returns
// the wrong number of values, gives NaN for that block only; a timeout or
// std::bad_alloc aborts the molecule. Callers are responsible for silencing
// the logs (see calcOsmordred() and
// OsmordredProperties::computePropertiesForMols()).
std::vector<double> calcAllBlocks(const ROMol &mol,
                                  const OsmordredOptions &opts,
                                  TimePoint *end_time) {
  PRECONDITION(opts.isValid(), "Invalid Osmordred Options");
  std::vector<double> out;
  out.reserve(NUM_OSMORDRED);
  OsmordredContext ctx(mol);
  for (const auto &blk : kBlocks) {
    const auto first = out.size();
    try {
      const auto vals = blk.calc(ctx, opts);
      if (vals.size() == blk.size) {
        out.insert(out.end(), vals.begin(), vals.end());
      }
    } catch (const std::bad_alloc &) {
      throw;
    } catch (const std::exception &e) {
      BOOST_LOG(rdWarningLog) << "Osmordred descriptor block " << blk.name
                              << " failed: " << e.what() << std::endl;
    }
    if (out.size() != first + blk.size) {
      out.resize(first);
      out.insert(out.end(), blk.size, std::numeric_limits<double>::quiet_NaN());
    }
    if (end_time && Clock::now() >= *end_time) {
      BOOST_LOG(rdErrorLog) << "Mordred calculation timed out" << std::endl;
      throw OsmordredTimeout("Mordred calculation timed out");
    }
  }
  return out;
}

// one molecule: a failing descriptor block gives NaNs for that block only;
// a timeout or any other std::runtime_error gives a row of NaN. A negative
// timeout means no time limit. Does not touch the log state.
std::vector<double> calcWithTimeout(const ROMol &mol,
                                    const OsmordredOptions &opts,
                                    double timeoutSeconds) {
  TimePoint end_time =
      Clock::now() +
      std::chrono::duration_cast<Clock::duration>(
          std::chrono::duration<double>(std::max(timeoutSeconds, 0.0)));
  try {
    return calcAllBlocks(mol, opts,
                         timeoutSeconds >= 0.0 ? &end_time : nullptr);
  } catch (const ValueErrorException &) {
    return nanRow();
  } catch (const std::runtime_error &) {
    return nanRow();
  }
}

// Block B as a standalone vector function, for the property functors: it
// builds its own context and, since a functor takes only a molecule, uses
// the default options (OsmordredProperties does not go through these
// functions; it passes its own options to the blocks). A wrong-sized result
// throws, so the functors' failure handling gives NaN for the block.
template <size_t B>
std::vector<double> blockVector(const ROMol &mol) {
  OsmordredContext ctx(mol);
  const OsmordredOptions opts;
  auto vals = kBlocks[B].calc(ctx, opts);
  if (vals.size() != kBlocks[B].size) {
    throw ValueErrorException(std::string("osmordred block ") +
                              kBlocks[B].name + " returned " +
                              std::to_string(vals.size()) + " values, not " +
                              std::to_string(kBlocks[B].size));
  }
  return vals;
}

template <size_t... B>
constexpr std::array<VectorElementPropertyFunctor::VectorFunc, sizeof...(B)>
makeBlockVectors(std::index_sequence<B...>) {
  return {&blockVector<B>...};
}

struct OsmordredRegistry {
  std::vector<boost::shared_ptr<PropertyFunctor>> functors;
  std::unordered_map<std::string, size_t> byName;
};

// Built on first use (thread-safe static initialization) and never modified
// afterwards, so lookups need no locking.
const OsmordredRegistry &osmordredRegistry() {
  static const OsmordredRegistry reg = [] {
    OsmordredRegistry res;
    constexpr auto vecFuncs =
        makeBlockVectors(std::make_index_sequence<kBlocks.size()>());
    const auto names = getOsmordredDescriptorNames();
    CHECK_INVARIANT(names.size() == NUM_OSMORDRED,
                    "bad osmordred descriptor name count");
    res.functors.reserve(names.size());
    size_t col = 0;
    for (size_t b = 0; b < kBlocks.size(); ++b) {
      for (unsigned int i = 0; i < kBlocks[b].size; ++i, ++col) {
        res.byName.emplace(names[col], col);
        res.functors.push_back(boost::make_shared<VectorElementPropertyFunctor>(
            names[col], osmordredVersion, vecFuncs[b], i, nullptr));
      }
    }
    return res;
  }();
  return reg;
}
}  // namespace

const std::vector<boost::shared_ptr<PropertyFunctor>> &
getOsmordredProperties() {
  return osmordredRegistry().functors;
}

boost::shared_ptr<PropertyFunctor> getOsmordredProperty(
    const std::string &name) {
  const auto &reg = osmordredRegistry();
  auto it = reg.byName.find(name);
  if (it == reg.byName.end()) {
    return nullptr;
  }
  return reg.functors[it->second];
}

OsmordredProperties::OsmordredProperties(const OsmordredOptions &opts)
    : Properties(std::vector<std::string>()), d_opts(opts) {
  PRECONDITION(d_opts.isValid(), "Invalid Osmordred Options");
  m_properties = getOsmordredProperties();
  // a negative OsmordredOptions::timeout has always meant "time out at once"
  setTimeout(std::max(d_opts.timeout, 0));
}

std::vector<double> OsmordredProperties::computeProperties(
    const RDKit::ROMol &mol, bool annotate) const {
  std::vector<double> res;
  try {
    res = calcWithTimeout(mol, d_opts, getTimeout());
  } catch (const std::bad_alloc &) {
    throw;
  } catch (const std::exception &) {
    res = nanRow();
  }
  if (annotate) {
    const auto names = getPropertyNames();
    CHECK_INVARIANT(names.size() == res.size(),
                    "descriptor names and values differ in size");
    for (size_t i = 0; i < names.size(); ++i) {
      mol.setProp<double>(names[i], res[i]);
    }
  }
  return res;
}

std::vector<std::vector<double>> OsmordredProperties::computePropertiesForMols(
    const std::vector<const RDKit::ROMol *> &mols, int numThreads) const {
  // RDLog state is global and LogStateSetter is not thread safe, so silence
  // the logs once here, outside the worker threads, and restore them after.
  RDLog::LogStateSetter guard;
  return Properties::computePropertiesForMols(mols, numThreads);
}

// v2.0: Single molecule with timeout protection (all-or-nothing)
// Returns NaN vector if computation exceeds timeout_seconds
std::vector<double> calcOsmordred(const ROMol &mol,
                                  const OsmordredOptions &opts) {
  PRECONDITION(opts.isValid(), "Invalid Osmordred Options");
  RDLog::LogStateSetter guard;
  return calcWithTimeout(mol, opts, std::max(opts.timeout, 0));
}

// v2.0: Batch version from SMILES: parses each SMILES -> NEW mol (tautomer
// canonical LOST). For tautomer-canonical mols use the ROMol overload.
// SMILES that fail to parse give a row of NaN.
std::vector<std::vector<double>> calcOsmordred(
    const std::vector<std::string> &smiles_list, int n_jobs,
    const OsmordredOptions &opts) {
  OsmordredProperties props(opts);
  std::vector<std::unique_ptr<RWMol>> owned(smiles_list.size());
  std::vector<const ROMol *> mols(smiles_list.size(), nullptr);
  {
    RDLog::LogStateSetter guard;
    for (size_t i = 0; i < smiles_list.size(); ++i) {
      try {
        owned[i] = v2::SmilesParse::MolFromSmiles(smiles_list[i]);
      } catch (const SmilesParseException &) {
        owned[i].reset();
      } catch (const MolSanitizeException &) {
        owned[i].reset();
      }
      mols[i] = owned[i].get();
    }
  }
  return props.computePropertiesForMols(mols, n_jobs);
}

// v2.0: Batch version from mol objects: PRESERVES tautomer canonical.
// Null molecules give a row of NaN.
std::vector<std::vector<double>> calcOsmordred(
    const std::vector<const ROMol *> &mols, int n_jobs,
    const OsmordredOptions &opts) {
  return OsmordredProperties(opts).computePropertiesForMols(mols, n_jobs);
}

// v2.0: Get descriptor names in the same order as calcOsmordred returns values
std::vector<std::string> getOsmordredDescriptorNames() {
  std::vector<std::string> names;
  names.reserve(NUM_OSMORDRED);

  // osmordredv3: real Mordred-style names (was addNames placeholders)
  // ABCIndex (2)
  names.insert(names.end(), {"ABC", "ABCGG"});
  // AcidBase (2)
  names.insert(names.end(), {"nAcid", "nBase"});
  // AdjacencyMatrix (12)
  names.insert(names.end(), {"SpAbs_A", "SpMax_A", "SpDiam_A", "SpAD_A",
                             "SpMAD_A", "LogEE_A", "VE1_A", "VE2_A", "VE3_A",
                             "VR1_A", "VR2_A", "VR3_A"});
  // Aromatic (2)
  names.insert(names.end(), {"nAromAtom", "nAromBond"});
  // AtomCount (17)
  names.insert(names.end(), {"nAtom", "nHeavyAtom", "nSpiro", "nBridgehead",
                             "nHetero", "nH", "nB", "nC", "nN", "nO", "nS",
                             "nP", "nF", "nCl", "nBr", "nI", "nX"});
  // Autocorrelation (606)
  names.insert(names.end(),
               {"ATS0dv",    "ATS1dv",    "ATS2dv",    "ATS3dv",    "ATS4dv",
                "ATS5dv",    "ATS6dv",    "ATS7dv",    "ATS8dv",    "ATS0d",
                "ATS1d",     "ATS2d",     "ATS3d",     "ATS4d",     "ATS5d",
                "ATS6d",     "ATS7d",     "ATS8d",     "ATS0s",     "ATS1s",
                "ATS2s",     "ATS3s",     "ATS4s",     "ATS5s",     "ATS6s",
                "ATS7s",     "ATS8s",     "ATS0Z",     "ATS1Z",     "ATS2Z",
                "ATS3Z",     "ATS4Z",     "ATS5Z",     "ATS6Z",     "ATS7Z",
                "ATS8Z",     "ATS0m",     "ATS1m",     "ATS2m",     "ATS3m",
                "ATS4m",     "ATS5m",     "ATS6m",     "ATS7m",     "ATS8m",
                "ATS0v",     "ATS1v",     "ATS2v",     "ATS3v",     "ATS4v",
                "ATS5v",     "ATS6v",     "ATS7v",     "ATS8v",     "ATS0se",
                "ATS1se",    "ATS2se",    "ATS3se",    "ATS4se",    "ATS5se",
                "ATS6se",    "ATS7se",    "ATS8se",    "ATS0pe",    "ATS1pe",
                "ATS2pe",    "ATS3pe",    "ATS4pe",    "ATS5pe",    "ATS6pe",
                "ATS7pe",    "ATS8pe",    "ATS0are",   "ATS1are",   "ATS2are",
                "ATS3are",   "ATS4are",   "ATS5are",   "ATS6are",   "ATS7are",
                "ATS8are",   "ATS0p",     "ATS1p",     "ATS2p",     "ATS3p",
                "ATS4p",     "ATS5p",     "ATS6p",     "ATS7p",     "ATS8p",
                "ATS0i",     "ATS1i",     "ATS2i",     "ATS3i",     "ATS4i",
                "ATS5i",     "ATS6i",     "ATS7i",     "ATS8i",     "AATS0dv",
                "AATS1dv",   "AATS2dv",   "AATS3dv",   "AATS4dv",   "AATS5dv",
                "AATS6dv",   "AATS7dv",   "AATS8dv",   "AATS0d",    "AATS1d",
                "AATS2d",    "AATS3d",    "AATS4d",    "AATS5d",    "AATS6d",
                "AATS7d",    "AATS8d",    "AATS0s",    "AATS1s",    "AATS2s",
                "AATS3s",    "AATS4s",    "AATS5s",    "AATS6s",    "AATS7s",
                "AATS8s",    "AATS0Z",    "AATS1Z",    "AATS2Z",    "AATS3Z",
                "AATS4Z",    "AATS5Z",    "AATS6Z",    "AATS7Z",    "AATS8Z",
                "AATS0m",    "AATS1m",    "AATS2m",    "AATS3m",    "AATS4m",
                "AATS5m",    "AATS6m",    "AATS7m",    "AATS8m",    "AATS0v",
                "AATS1v",    "AATS2v",    "AATS3v",    "AATS4v",    "AATS5v",
                "AATS6v",    "AATS7v",    "AATS8v",    "AATS0se",   "AATS1se",
                "AATS2se",   "AATS3se",   "AATS4se",   "AATS5se",   "AATS6se",
                "AATS7se",   "AATS8se",   "AATS0pe",   "AATS1pe",   "AATS2pe",
                "AATS3pe",   "AATS4pe",   "AATS5pe",   "AATS6pe",   "AATS7pe",
                "AATS8pe",   "AATS0are",  "AATS1are",  "AATS2are",  "AATS3are",
                "AATS4are",  "AATS5are",  "AATS6are",  "AATS7are",  "AATS8are",
                "AATS0p",    "AATS1p",    "AATS2p",    "AATS3p",    "AATS4p",
                "AATS5p",    "AATS6p",    "AATS7p",    "AATS8p",    "AATS0i",
                "AATS1i",    "AATS2i",    "AATS3i",    "AATS4i",    "AATS5i",
                "AATS6i",    "AATS7i",    "AATS8i",    "ATSC0c",    "ATSC1c",
                "ATSC2c",    "ATSC3c",    "ATSC4c",    "ATSC5c",    "ATSC6c",
                "ATSC7c",    "ATSC8c",    "ATSC0dv",   "ATSC1dv",   "ATSC2dv",
                "ATSC3dv",   "ATSC4dv",   "ATSC5dv",   "ATSC6dv",   "ATSC7dv",
                "ATSC8dv",   "ATSC0d",    "ATSC1d",    "ATSC2d",    "ATSC3d",
                "ATSC4d",    "ATSC5d",    "ATSC6d",    "ATSC7d",    "ATSC8d",
                "ATSC0s",    "ATSC1s",    "ATSC2s",    "ATSC3s",    "ATSC4s",
                "ATSC5s",    "ATSC6s",    "ATSC7s",    "ATSC8s",    "ATSC0Z",
                "ATSC1Z",    "ATSC2Z",    "ATSC3Z",    "ATSC4Z",    "ATSC5Z",
                "ATSC6Z",    "ATSC7Z",    "ATSC8Z",    "ATSC0m",    "ATSC1m",
                "ATSC2m",    "ATSC3m",    "ATSC4m",    "ATSC5m",    "ATSC6m",
                "ATSC7m",    "ATSC8m",    "ATSC0v",    "ATSC1v",    "ATSC2v",
                "ATSC3v",    "ATSC4v",    "ATSC5v",    "ATSC6v",    "ATSC7v",
                "ATSC8v",    "ATSC0se",   "ATSC1se",   "ATSC2se",   "ATSC3se",
                "ATSC4se",   "ATSC5se",   "ATSC6se",   "ATSC7se",   "ATSC8se",
                "ATSC0pe",   "ATSC1pe",   "ATSC2pe",   "ATSC3pe",   "ATSC4pe",
                "ATSC5pe",   "ATSC6pe",   "ATSC7pe",   "ATSC8pe",   "ATSC0are",
                "ATSC1are",  "ATSC2are",  "ATSC3are",  "ATSC4are",  "ATSC5are",
                "ATSC6are",  "ATSC7are",  "ATSC8are",  "ATSC0p",    "ATSC1p",
                "ATSC2p",    "ATSC3p",    "ATSC4p",    "ATSC5p",    "ATSC6p",
                "ATSC7p",    "ATSC8p",    "ATSC0i",    "ATSC1i",    "ATSC2i",
                "ATSC3i",    "ATSC4i",    "ATSC5i",    "ATSC6i",    "ATSC7i",
                "ATSC8i",    "AATSC0c",   "AATSC1c",   "AATSC2c",   "AATSC3c",
                "AATSC4c",   "AATSC5c",   "AATSC6c",   "AATSC7c",   "AATSC8c",
                "AATSC0dv",  "AATSC1dv",  "AATSC2dv",  "AATSC3dv",  "AATSC4dv",
                "AATSC5dv",  "AATSC6dv",  "AATSC7dv",  "AATSC8dv",  "AATSC0d",
                "AATSC1d",   "AATSC2d",   "AATSC3d",   "AATSC4d",   "AATSC5d",
                "AATSC6d",   "AATSC7d",   "AATSC8d",   "AATSC0s",   "AATSC1s",
                "AATSC2s",   "AATSC3s",   "AATSC4s",   "AATSC5s",   "AATSC6s",
                "AATSC7s",   "AATSC8s",   "AATSC0Z",   "AATSC1Z",   "AATSC2Z",
                "AATSC3Z",   "AATSC4Z",   "AATSC5Z",   "AATSC6Z",   "AATSC7Z",
                "AATSC8Z",   "AATSC0m",   "AATSC1m",   "AATSC2m",   "AATSC3m",
                "AATSC4m",   "AATSC5m",   "AATSC6m",   "AATSC7m",   "AATSC8m",
                "AATSC0v",   "AATSC1v",   "AATSC2v",   "AATSC3v",   "AATSC4v",
                "AATSC5v",   "AATSC6v",   "AATSC7v",   "AATSC8v",   "AATSC0se",
                "AATSC1se",  "AATSC2se",  "AATSC3se",  "AATSC4se",  "AATSC5se",
                "AATSC6se",  "AATSC7se",  "AATSC8se",  "AATSC0pe",  "AATSC1pe",
                "AATSC2pe",  "AATSC3pe",  "AATSC4pe",  "AATSC5pe",  "AATSC6pe",
                "AATSC7pe",  "AATSC8pe",  "AATSC0are", "AATSC1are", "AATSC2are",
                "AATSC3are", "AATSC4are", "AATSC5are", "AATSC6are", "AATSC7are",
                "AATSC8are", "AATSC0p",   "AATSC1p",   "AATSC2p",   "AATSC3p",
                "AATSC4p",   "AATSC5p",   "AATSC6p",   "AATSC7p",   "AATSC8p",
                "AATSC0i",   "AATSC1i",   "AATSC2i",   "AATSC3i",   "AATSC4i",
                "AATSC5i",   "AATSC6i",   "AATSC7i",   "AATSC8i",   "MATS1c",
                "MATS2c",    "MATS3c",    "MATS4c",    "MATS5c",    "MATS6c",
                "MATS7c",    "MATS8c",    "MATS1dv",   "MATS2dv",   "MATS3dv",
                "MATS4dv",   "MATS5dv",   "MATS6dv",   "MATS7dv",   "MATS8dv",
                "MATS1d",    "MATS2d",    "MATS3d",    "MATS4d",    "MATS5d",
                "MATS6d",    "MATS7d",    "MATS8d",    "MATS1s",    "MATS2s",
                "MATS3s",    "MATS4s",    "MATS5s",    "MATS6s",    "MATS7s",
                "MATS8s",    "MATS1Z",    "MATS2Z",    "MATS3Z",    "MATS4Z",
                "MATS5Z",    "MATS6Z",    "MATS7Z",    "MATS8Z",    "MATS1m",
                "MATS2m",    "MATS3m",    "MATS4m",    "MATS5m",    "MATS6m",
                "MATS7m",    "MATS8m",    "MATS1v",    "MATS2v",    "MATS3v",
                "MATS4v",    "MATS5v",    "MATS6v",    "MATS7v",    "MATS8v",
                "MATS1se",   "MATS2se",   "MATS3se",   "MATS4se",   "MATS5se",
                "MATS6se",   "MATS7se",   "MATS8se",   "MATS1pe",   "MATS2pe",
                "MATS3pe",   "MATS4pe",   "MATS5pe",   "MATS6pe",   "MATS7pe",
                "MATS8pe",   "MATS1are",  "MATS2are",  "MATS3are",  "MATS4are",
                "MATS5are",  "MATS6are",  "MATS7are",  "MATS8are",  "MATS1p",
                "MATS2p",    "MATS3p",    "MATS4p",    "MATS5p",    "MATS6p",
                "MATS7p",    "MATS8p",    "MATS1i",    "MATS2i",    "MATS3i",
                "MATS4i",    "MATS5i",    "MATS6i",    "MATS7i",    "MATS8i",
                "GATS1c",    "GATS2c",    "GATS3c",    "GATS4c",    "GATS5c",
                "GATS6c",    "GATS7c",    "GATS8c",    "GATS1dv",   "GATS2dv",
                "GATS3dv",   "GATS4dv",   "GATS5dv",   "GATS6dv",   "GATS7dv",
                "GATS8dv",   "GATS1d",    "GATS2d",    "GATS3d",    "GATS4d",
                "GATS5d",    "GATS6d",    "GATS7d",    "GATS8d",    "GATS1s",
                "GATS2s",    "GATS3s",    "GATS4s",    "GATS5s",    "GATS6s",
                "GATS7s",    "GATS8s",    "GATS1Z",    "GATS2Z",    "GATS3Z",
                "GATS4Z",    "GATS5Z",    "GATS6Z",    "GATS7Z",    "GATS8Z",
                "GATS1m",    "GATS2m",    "GATS3m",    "GATS4m",    "GATS5m",
                "GATS6m",    "GATS7m",    "GATS8m",    "GATS1v",    "GATS2v",
                "GATS3v",    "GATS4v",    "GATS5v",    "GATS6v",    "GATS7v",
                "GATS8v",    "GATS1se",   "GATS2se",   "GATS3se",   "GATS4se",
                "GATS5se",   "GATS6se",   "GATS7se",   "GATS8se",   "GATS1pe",
                "GATS2pe",   "GATS3pe",   "GATS4pe",   "GATS5pe",   "GATS6pe",
                "GATS7pe",   "GATS8pe",   "GATS1are",  "GATS2are",  "GATS3are",
                "GATS4are",  "GATS5are",  "GATS6are",  "GATS7are",  "GATS8are",
                "GATS1p",    "GATS2p",    "GATS3p",    "GATS4p",    "GATS5p",
                "GATS6p",    "GATS7p",    "GATS8p",    "GATS1i",    "GATS2i",
                "GATS3i",    "GATS4i",    "GATS5i",    "GATS6i",    "GATS7i",
                "GATS8i"});
  // BCUT (24)
  names.insert(
      names.end(),
      {"BCUTc-1l",  "BCUTc-1h",  "BCUTdv-1l", "BCUTdv-1h",  "BCUTd-1l",
       "BCUTd-1h",  "BCUTs-1l",  "BCUTs-1h",  "BCUTZ-1l",   "BCUTZ-1h",
       "BCUTm-1l",  "BCUTm-1h",  "BCUTv-1l",  "BCUTv-1h",   "BCUTse-1l",
       "BCUTse-1h", "BCUTpe-1l", "BCUTpe-1h", "BCUTare-1l", "BCUTare-1h",
       "BCUTp-1l",  "BCUTp-1h",  "BCUTi-1l",  "BCUTi-1h"});
  // BalabanJ (1)
  names.insert(names.end(), {"J"});
  // BaryszMatrix (104)
  names.insert(names.end(),
               {"SpAbs_DzZ",  "SpMax_DzZ",   "SpDiam_DzZ",  "SpAD_DzZ",
                "SpMAD_DzZ",  "LogEE_DzZ",   "SM1_DzZ",     "VE1_DzZ",
                "VE2_DzZ",    "VE3_DzZ",     "VR1_DzZ",     "VR2_DzZ",
                "VR3_DzZ",    "SpAbs_Dzm",   "SpMax_Dzm",   "SpDiam_Dzm",
                "SpAD_Dzm",   "SpMAD_Dzm",   "LogEE_Dzm",   "SM1_Dzm",
                "VE1_Dzm",    "VE2_Dzm",     "VE3_Dzm",     "VR1_Dzm",
                "VR2_Dzm",    "VR3_Dzm",     "SpAbs_Dzv",   "SpMax_Dzv",
                "SpDiam_Dzv", "SpAD_Dzv",    "SpMAD_Dzv",   "LogEE_Dzv",
                "SM1_Dzv",    "VE1_Dzv",     "VE2_Dzv",     "VE3_Dzv",
                "VR1_Dzv",    "VR2_Dzv",     "VR3_Dzv",     "SpAbs_Dzse",
                "SpMax_Dzse", "SpDiam_Dzse", "SpAD_Dzse",   "SpMAD_Dzse",
                "LogEE_Dzse", "SM1_Dzse",    "VE1_Dzse",    "VE2_Dzse",
                "VE3_Dzse",   "VR1_Dzse",    "VR2_Dzse",    "VR3_Dzse",
                "SpAbs_Dzpe", "SpMax_Dzpe",  "SpDiam_Dzpe", "SpAD_Dzpe",
                "SpMAD_Dzpe", "LogEE_Dzpe",  "SM1_Dzpe",    "VE1_Dzpe",
                "VE2_Dzpe",   "VE3_Dzpe",    "VR1_Dzpe",    "VR2_Dzpe",
                "VR3_Dzpe",   "SpAbs_Dzare", "SpMax_Dzare", "SpDiam_Dzare",
                "SpAD_Dzare", "SpMAD_Dzare", "LogEE_Dzare", "SM1_Dzare",
                "VE1_Dzare",  "VE2_Dzare",   "VE3_Dzare",   "VR1_Dzare",
                "VR2_Dzare",  "VR3_Dzare",   "SpAbs_Dzp",   "SpMax_Dzp",
                "SpDiam_Dzp", "SpAD_Dzp",    "SpMAD_Dzp",   "LogEE_Dzp",
                "SM1_Dzp",    "VE1_Dzp",     "VE2_Dzp",     "VE3_Dzp",
                "VR1_Dzp",    "VR2_Dzp",     "VR3_Dzp",     "SpAbs_Dzi",
                "SpMax_Dzi",  "SpDiam_Dzi",  "SpAD_Dzi",    "SpMAD_Dzi",
                "LogEE_Dzi",  "SM1_Dzi",     "VE1_Dzi",     "VE2_Dzi",
                "VE3_Dzi",    "VR1_Dzi",     "VR2_Dzi",     "VR3_Dzi"});
  // BertzCT (1)
  names.insert(names.end(), {"BertzCT"});
  // BondCount (9)
  names.insert(names.end(),
               {"nBonds", "nBondsO", "nBondsS", "nBondsD", "nBondsT", "nBondsA",
                "nBondsM", "nBondsKS", "nBondsKD"});
  // RNCGRPCG (2)
  names.insert(names.end(), {"RNCG", "RPCG"});
  // CarbonTypes (11)
  names.insert(names.end(),
               {"C1SP1", "C2SP1", "C1SP2", "C2SP2", "C3SP2", "C1SP3", "C2SP3",
                "C3SP3", "C4SP3", "HybRatio", "FCSP3"});
  // Chi (56)
  names.insert(
      names.end(),
      {"Xch-3d",  "Xch-4d",  "Xch-5d",  "Xch-6d",  "Xch-7d",  "Xch-3dv",
       "Xch-4dv", "Xch-5dv", "Xch-6dv", "Xch-7dv", "Xc-3d",   "Xc-4d",
       "Xc-5d",   "Xc-6d",   "Xc-3dv",  "Xc-4dv",  "Xc-5dv",  "Xc-6dv",
       "Xpc-4d",  "Xpc-5d",  "Xpc-6d",  "Xpc-4dv", "Xpc-5dv", "Xpc-6dv",
       "Xp-0d",   "Xp-1d",   "Xp-2d",   "Xp-3d",   "Xp-4d",   "Xp-5d",
       "Xp-6d",   "Xp-7d",   "AXp-0d",  "AXp-1d",  "AXp-2d",  "AXp-3d",
       "AXp-4d",  "AXp-5d",  "AXp-6d",  "AXp-7d",  "Xp-0dv",  "Xp-1dv",
       "Xp-2dv",  "Xp-3dv",  "Xp-4dv",  "Xp-5dv",  "Xp-6dv",  "Xp-7dv",
       "AXp-0dv", "AXp-1dv", "AXp-2dv", "AXp-3dv", "AXp-4dv", "AXp-5dv",
       "AXp-6dv", "AXp-7dv"});
  // Constitutional (16)
  names.insert(names.end(),
               {"SZ", "Sm", "Sv", "Sse", "Spe", "Sare", "Sp", "Si", "MZ", "Mm",
                "Mv", "Mse", "Mpe", "Mare", "Mp", "Mi"});
  // DetourMatrix (14)
  names.insert(names.end(),
               {"SpAbs_Dt", "SpMax_Dt", "SpDiam_Dt", "SpAD_Dt", "SpMAD_Dt",
                "LogEE_Dt", "SM1_Dt", "VE1_Dt", "VE2_Dt", "VE3_Dt", "VR1_Dt",
                "VR2_Dt", "VR3_Dt", "DetourIndex"});
  // DistanceMatrix (12)
  names.insert(names.end(), {"SpAbs_D", "SpMax_D", "SpDiam_D", "SpAD_D",
                             "SpMAD_D", "LogEE_D", "VE1_D", "VE2_D", "VE3_D",
                             "VR1_D", "VR2_D", "VR3_D"});
  // EState (404)
  names.insert(names.end(), {"NsLi",
                             "NssBe",
                             "NssssBe",
                             "NssBH",
                             "NsssB",
                             "NssssB",
                             "NsCH3",
                             "NdCH2",
                             "NssCH2",
                             "NtCH",
                             "NdsCH",
                             "NaaCH",
                             "NsssCH",
                             "NddC",
                             "NtsC",
                             "NdssC",
                             "NaasC",
                             "NaaaC",
                             "NssssC",
                             "NsNH3",
                             "NsNH2",
                             "NssNH2",
                             "NdNH",
                             "NssNH",
                             "NaaNH",
                             "NtN",
                             "NsssNH",
                             "NdsN",
                             "NaaN",
                             "NsssN",
                             "NddsN",
                             "NaasN",
                             "NssssN",
                             "NsOH",
                             "NdO",
                             "NssO",
                             "NaaO",
                             "NsF",
                             "NsSiH3",
                             "NssSiH2",
                             "NsssSiH",
                             "NssssSi",
                             "NsPH2",
                             "NssPH",
                             "NsssP",
                             "NdsssP",
                             "NsssssP",
                             "NsSH",
                             "NdS",
                             "NssS",
                             "NaaS",
                             "NdssS",
                             "NddssS",
                             "NsCl",
                             "NsGeH3",
                             "NssGeH2",
                             "NsssGeH",
                             "NssssGe",
                             "NsAsH2",
                             "NssAsH",
                             "NsssAs",
                             "NsssdAs",
                             "NsssssAs",
                             "NsSeH",
                             "NdSe",
                             "NssSe",
                             "NaaSe",
                             "NdssSe",
                             "NddssSe",
                             "NsBr",
                             "NsSnH3",
                             "NssSnH2",
                             "NsssSnH",
                             "NssssSn",
                             "NsI",
                             "NsPbH3",
                             "NssPbH2",
                             "NsssPbH",
                             "NssssPb",
                             "NsNH2(A)",
                             "NsNH2(a)",
                             "NsNH2(oth)",
                             "NssNH(A)",
                             "NssNH(a)",
                             "NssNH(oth)",
                             "NsssN(A)",
                             "NsssN(a)",
                             "NsssN(oth)",
                             "NddsN(nitro)",
                             "NsOH(A)",
                             "NsOH(a)",
                             "NsOH(acid)",
                             "NsOH(zwit)",
                             "NssO(ester)",
                             "NdOfix",
                             "NdO(keto)",
                             "NdO(acid)",
                             "NdO(ester)",
                             "NdO(amid)",
                             "NdO(nitro)",
                             "NdO(sulfo)",
                             "SsLi",
                             "SssBe",
                             "SssssBe",
                             "SssBH",
                             "SsssB",
                             "SssssB",
                             "SsCH3",
                             "SdCH2",
                             "SssCH2",
                             "StCH",
                             "SdsCH",
                             "SaaCH",
                             "SsssCH",
                             "SddC",
                             "StsC",
                             "SdssC",
                             "SaasC",
                             "SaaaC",
                             "SssssC",
                             "SsNH3",
                             "SsNH2",
                             "SssNH2",
                             "SdNH",
                             "SssNH",
                             "SaaNH",
                             "StN",
                             "SsssNH",
                             "SdsN",
                             "SaaN",
                             "SsssN",
                             "SddsN",
                             "SaasN",
                             "SssssN",
                             "SsOH",
                             "SdO",
                             "SssO",
                             "SaaO",
                             "SsF",
                             "SsSiH3",
                             "SssSiH2",
                             "SsssSiH",
                             "SssssSi",
                             "SsPH2",
                             "SssPH",
                             "SsssP",
                             "SdsssP",
                             "SsssssP",
                             "SsSH",
                             "SdS",
                             "SssS",
                             "SaaS",
                             "SdssS",
                             "SddssS",
                             "SsCl",
                             "SsGeH3",
                             "SssGeH2",
                             "SsssGeH",
                             "SssssGe",
                             "SsAsH2",
                             "SssAsH",
                             "SsssAs",
                             "SsssdAs",
                             "SsssssAs",
                             "SsSeH",
                             "SdSe",
                             "SssSe",
                             "SaaSe",
                             "SdssSe",
                             "SddssSe",
                             "SsBr",
                             "SsSnH3",
                             "SssSnH2",
                             "SsssSnH",
                             "SssssSn",
                             "SsI",
                             "SsPbH3",
                             "SssPbH2",
                             "SsssPbH",
                             "SssssPb",
                             "SsNH2(A)",
                             "SsNH2(a)",
                             "SsNH2(oth)",
                             "SssNH(A)",
                             "SssNH(a)",
                             "SssNH(oth)",
                             "SsssN(A)",
                             "SsssN(a)",
                             "SsssN(oth)",
                             "SddsN(nitro)",
                             "SsOH(A)",
                             "SsOH(a)",
                             "SsOH(acid)",
                             "SsOH(zwit)",
                             "SssO(ester)",
                             "SdOfix",
                             "SdO(keto)",
                             "SdO(acid)",
                             "SdO(ester)",
                             "SdO(amid)",
                             "SdO(nitro)",
                             "SdO(sulfo)",
                             "MAXsLi",
                             "MAXssBe",
                             "MAXssssBe",
                             "MAXssBH",
                             "MAXsssB",
                             "MAXssssB",
                             "MAXsCH3",
                             "MAXdCH2",
                             "MAXssCH2",
                             "MAXtCH",
                             "MAXdsCH",
                             "MAXaaCH",
                             "MAXsssCH",
                             "MAXddC",
                             "MAXtsC",
                             "MAXdssC",
                             "MAXaasC",
                             "MAXaaaC",
                             "MAXssssC",
                             "MAXsNH3",
                             "MAXsNH2",
                             "MAXssNH2",
                             "MAXdNH",
                             "MAXssNH",
                             "MAXaaNH",
                             "MAXtN",
                             "MAXsssNH",
                             "MAXdsN",
                             "MAXaaN",
                             "MAXsssN",
                             "MAXddsN",
                             "MAXaasN",
                             "MAXssssN",
                             "MAXsOH",
                             "MAXdO",
                             "MAXssO",
                             "MAXaaO",
                             "MAXsF",
                             "MAXsSiH3",
                             "MAXssSiH2",
                             "MAXsssSiH",
                             "MAXssssSi",
                             "MAXsPH2",
                             "MAXssPH",
                             "MAXsssP",
                             "MAXdsssP",
                             "MAXsssssP",
                             "MAXsSH",
                             "MAXdS",
                             "MAXssS",
                             "MAXaaS",
                             "MAXdssS",
                             "MAXddssS",
                             "MAXsCl",
                             "MAXsGeH3",
                             "MAXssGeH2",
                             "MAXsssGeH",
                             "MAXssssGe",
                             "MAXsAsH2",
                             "MAXssAsH",
                             "MAXsssAs",
                             "MAXsssdAs",
                             "MAXsssssAs",
                             "MAXsSeH",
                             "MAXdSe",
                             "MAXssSe",
                             "MAXaaSe",
                             "MAXdssSe",
                             "MAXddssSe",
                             "MAXsBr",
                             "MAXsSnH3",
                             "MAXssSnH2",
                             "MAXsssSnH",
                             "MAXssssSn",
                             "MAXsI",
                             "MAXsPbH3",
                             "MAXssPbH2",
                             "MAXsssPbH",
                             "MAXssssPb",
                             "MAXsNH2(A)",
                             "MAXsNH2(a)",
                             "MAXsNH2(oth)",
                             "MAXssNH(A)",
                             "MAXssNH(a)",
                             "MAXssNH(oth)",
                             "MAXsssN(A)",
                             "MAXsssN(a)",
                             "MAXsssN(oth)",
                             "MAXddsN(nitro)",
                             "MAXsOH(A)",
                             "MAXsOH(a)",
                             "MAXsOH(acid)",
                             "MAXsOH(zwit)",
                             "MAXssO(ester)",
                             "MAXdOfix",
                             "MAXdO(keto)",
                             "MAXdO(acid)",
                             "MAXdO(ester)",
                             "MAXdO(amid)",
                             "MAXdO(nitro)",
                             "MAXdO(sulfo)",
                             "MINsLi",
                             "MINssBe",
                             "MINssssBe",
                             "MINssBH",
                             "MINsssB",
                             "MINssssB",
                             "MINsCH3",
                             "MINdCH2",
                             "MINssCH2",
                             "MINtCH",
                             "MINdsCH",
                             "MINaaCH",
                             "MINsssCH",
                             "MINddC",
                             "MINtsC",
                             "MINdssC",
                             "MINaasC",
                             "MINaaaC",
                             "MINssssC",
                             "MINsNH3",
                             "MINsNH2",
                             "MINssNH2",
                             "MINdNH",
                             "MINssNH",
                             "MINaaNH",
                             "MINtN",
                             "MINsssNH",
                             "MINdsN",
                             "MINaaN",
                             "MINsssN",
                             "MINddsN",
                             "MINaasN",
                             "MINssssN",
                             "MINsOH",
                             "MINdO",
                             "MINssO",
                             "MINaaO",
                             "MINsF",
                             "MINsSiH3",
                             "MINssSiH2",
                             "MINsssSiH",
                             "MINssssSi",
                             "MINsPH2",
                             "MINssPH",
                             "MINsssP",
                             "MINdsssP",
                             "MINsssssP",
                             "MINsSH",
                             "MINdS",
                             "MINssS",
                             "MINaaS",
                             "MINdssS",
                             "MINddssS",
                             "MINsCl",
                             "MINsGeH3",
                             "MINssGeH2",
                             "MINsssGeH",
                             "MINssssGe",
                             "MINsAsH2",
                             "MINssAsH",
                             "MINsssAs",
                             "MINsssdAs",
                             "MINsssssAs",
                             "MINsSeH",
                             "MINdSe",
                             "MINssSe",
                             "MINaaSe",
                             "MINdssSe",
                             "MINddssSe",
                             "MINsBr",
                             "MINsSnH3",
                             "MINssSnH2",
                             "MINsssSnH",
                             "MINssssSn",
                             "MINsI",
                             "MINsPbH3",
                             "MINssPbH2",
                             "MINsssPbH",
                             "MINssssPb",
                             "MINsNH2(A)",
                             "MINsNH2(a)",
                             "MINsNH2(oth)",
                             "MINssNH(A)",
                             "MINssNH(a)",
                             "MINssNH(oth)",
                             "MINsssN(A)",
                             "MINsssN(a)",
                             "MINsssN(oth)",
                             "MINddsN(nitro)",
                             "MINsOH(A)",
                             "MINsOH(a)",
                             "MINsOH(acid)",
                             "MINsOH(zwit)",
                             "MINssO(ester)",
                             "MINdOfix",
                             "MINdO(keto)",
                             "MINdO(acid)",
                             "MINdO(ester)",
                             "MINdO(amid)",
                             "MINdO(nitro)",
                             "MINdO(sulfo)"});
  // EccentricConnectivityIndex (1)
  names.insert(names.end(), {"ECIndex"});
  // ExtendedTopochemicalAtom (45)
  names.insert(
      names.end(),
      {"ETA_alpha",      "AETA_alpha",     "ETA_shape_p",    "ETA_shape_y",
       "ETA_shape_x",    "ETA_beta",       "AETA_beta",      "ETA_beta_s",
       "AETA_beta_s",    "ETA_beta_ns",    "AETA_beta_ns",   "ETA_beta_ns_d",
       "AETA_beta_ns_d", "ETA_eta",        "AETA_eta",       "ETA_eta_L",
       "AETA_eta_L",     "ETA_eta_R",      "AETA_eta_R",     "ETA_eta_RL",
       "AETA_eta_RL",    "ETA_eta_F",      "AETA_eta_F",     "ETA_eta_FL",
       "AETA_eta_FL",    "ETA_eta_B",      "AETA_eta_B",     "ETA_eta_BR",
       "AETA_eta_BR",    "ETA_dAlpha_A",   "ETA_dAlpha_B",   "ETA_epsilon_1",
       "ETA_epsilon_2",  "ETA_epsilon_3",  "ETA_epsilon_4",  "ETA_epsilon_5",
       "ETA_dEpsilon_A", "ETA_dEpsilon_B", "ETA_dEpsilon_C", "ETA_dEpsilon_D",
       "ETA_dBeta",      "AETA_dBeta",     "ETA_psi_1",      "ETA_dPsi_A",
       "ETA_dPsi_B"});
  // FragmentComplexity (1)
  names.insert(names.end(), {"fragCpx"});
  // Framework (1)
  names.insert(names.end(), {"fMF"});
  // HydrogenBond (2)
  names.insert(names.end(), {"nHBAcc", "nHBDon"});
  // LogS (1)
  names.insert(names.end(), {"FilterItLogS"});
  // InformationContent (42)
  names.insert(names.end(),
               {"IC0",  "IC1",   "IC2",   "IC3",   "IC4",   "IC5",   "TIC0",
                "TIC1", "TIC2",  "TIC3",  "TIC4",  "TIC5",  "SIC0",  "SIC1",
                "SIC2", "SIC3",  "SIC4",  "SIC5",  "BIC0",  "BIC1",  "BIC2",
                "BIC3", "BIC4",  "BIC5",  "CIC0",  "CIC1",  "CIC2",  "CIC3",
                "CIC4", "CIC5",  "MIC0",  "MIC1",  "MIC2",  "MIC3",  "MIC4",
                "MIC5", "ZMIC0", "ZMIC1", "ZMIC2", "ZMIC3", "ZMIC4", "ZMIC5"});
  // KappaShapeIndex (3)
  names.insert(names.end(), {"Kier1", "Kier2", "Kier3"});
  // Lipinski (2)
  names.insert(names.end(), {"Lipinski", "GhoseFilter"});
  // McGowanVolume (1)
  names.insert(names.end(), {"VMcGowan"});
  // MoeType (58): LabuteASA + VSA descriptors (RDKit binning); was 54 MoeType_
  // placeholders
  names.insert(names.end(),
               {"LabuteASA",   "PEOE_VSA1",   "PEOE_VSA2",    "PEOE_VSA3",
                "PEOE_VSA4",   "PEOE_VSA5",   "PEOE_VSA6",    "PEOE_VSA7",
                "PEOE_VSA8",   "PEOE_VSA9",   "PEOE_VSA10",   "PEOE_VSA11",
                "PEOE_VSA12",  "PEOE_VSA13",  "PEOE_VSA14",   "SMR_VSA1",
                "SMR_VSA2",    "SMR_VSA3",    "SMR_VSA4",     "SMR_VSA5",
                "SMR_VSA6",    "SMR_VSA7",    "SMR_VSA8",     "SMR_VSA9",
                "SMR_VSA10",   "SlogP_VSA1",  "SlogP_VSA2",   "SlogP_VSA3",
                "SlogP_VSA4",  "SlogP_VSA5",  "SlogP_VSA6",   "SlogP_VSA7",
                "SlogP_VSA8",  "SlogP_VSA9",  "SlogP_VSA10",  "SlogP_VSA11",
                "SlogP_VSA12", "EState_VSA1", "EState_VSA2",  "EState_VSA3",
                "EState_VSA4", "EState_VSA5", "EState_VSA6",  "EState_VSA7",
                "EState_VSA8", "EState_VSA9", "EState_VSA10", "EState_VSA11",
                "VSA_EState1", "VSA_EState2", "VSA_EState3",  "VSA_EState4",
                "VSA_EState5", "VSA_EState6", "VSA_EState7",  "VSA_EState8",
                "VSA_EState9", "VSA_EState10"});
  // MolecularDistanceEdge (19)
  names.insert(names.end(),
               {"MDEC-11", "MDEC-12", "MDEC-13", "MDEC-14", "MDEC-22",
                "MDEC-23", "MDEC-24", "MDEC-33", "MDEC-34", "MDEC-44",
                "MDEO-11", "MDEO-12", "MDEO-22", "MDEN-11", "MDEN-12",
                "MDEN-13", "MDEN-22", "MDEN-23", "MDEN-33"});
  // MolecularId (12)
  names.insert(names.end(),
               {"MID", "AMID", "MID_h", "AMID_h", "MID_C", "AMID_C", "MID_N",
                "AMID_N", "MID_O", "AMID_O", "MID_X", "AMID_X"});
  // PathCount (21)
  names.insert(
      names.end(),
      {"MPC2",  "MPC3",  "MPC4",   "MPC5",  "MPC6",  "MPC7",   "MPC8",
       "MPC9",  "MPC10", "TMPC10", "piPC1", "piPC2", "piPC3",  "piPC4",
       "piPC5", "piPC6", "piPC7",  "piPC8", "piPC9", "piPC10", "TpiPC10"});
  // Polarizability (2)
  names.insert(names.end(), {"apol78", "bpol78"});
  // RingCount (138)
  names.insert(
      names.end(),
      {"nRing",       "n3Ring",     "n4Ring",     "n5Ring",     "n6Ring",
       "n7Ring",      "n8Ring",     "n9Ring",     "n10Ring",    "n11Ring",
       "n12Ring",     "nG12Ring",   "nHRing",     "n3HRing",    "n4HRing",
       "n5HRing",     "n6HRing",    "n7HRing",    "n8HRing",    "n9HRing",
       "n10HRing",    "n11HRing",   "n12HRing",   "nG12HRing",  "naRing",
       "n3aRing",     "n4aRing",    "n5aRing",    "n6aRing",    "n7aRing",
       "n8aRing",     "n9aRing",    "n10aRing",   "n11aRing",   "n12aRing",
       "nG12aRing",   "naHRing",    "n3aHRing",   "n4aHRing",   "n5aHRing",
       "n6aHRing",    "n7aHRing",   "n8aHRing",   "n9aHRing",   "n10aHRing",
       "n11aHRing",   "n12aHRing",  "nG12aHRing", "nARing",     "n3ARing",
       "n4ARing",     "n5ARing",    "n6ARing",    "n7ARing",    "n8ARing",
       "n9ARing",     "n10ARing",   "n11ARing",   "n12ARing",   "nG12ARing",
       "nAHRing",     "n3AHRing",   "n4AHRing",   "n5AHRing",   "n6AHRing",
       "n7AHRing",    "n8AHRing",   "n9AHRing",   "n10AHRing",  "n11AHRing",
       "n12AHRing",   "nG12AHRing", "nFRing",     "n4FRing",    "n5FRing",
       "n6FRing",     "n7FRing",    "n8FRing",    "n9FRing",    "n10FRing",
       "n11FRing",    "n12FRing",   "nG12FRing",  "nFHRing",    "n4FHRing",
       "n5FHRing",    "n6FHRing",   "n7FHRing",   "n8FHRing",   "n9FHRing",
       "n10FHRing",   "n11FHRing",  "n12FHRing",  "nG12FHRing", "nFaRing",
       "n4FaRing",    "n5FaRing",   "n6FaRing",   "n7FaRing",   "n8FaRing",
       "n9FaRing",    "n10FaRing",  "n11FaRing",  "n12FaRing",  "nG12FaRing",
       "nFaHRing",    "n4FaHRing",  "n5FaHRing",  "n6FaHRing",  "n7FaHRing",
       "n8FaHRing",   "n9FaHRing",  "n10FaHRing", "n11FaHRing", "n12FaHRing",
       "nG12FaHRing", "nFARing",    "n4FARing",   "n5FARing",   "n6FARing",
       "n7FARing",    "n8FARing",   "n9FARing",   "n10FARing",  "n11FARing",
       "n12FARing",   "nG12FARing", "nFAHRing",   "n4FAHRing",  "n5FAHRing",
       "n6FAHRing",   "n7FAHRing",  "n8FAHRing",  "n9FAHRing",  "n10FAHRing",
       "n11FAHRing",  "n12FAHRing", "nG12FAHRing"});
  // RotatableBond (2)
  names.insert(names.end(), {"nRot", "RotRatio"});
  // SLogP (2)
  names.insert(names.end(), {"SLogP", "SMR"});
  // TopoPSA (2)
  names.insert(names.end(), {"TopoPSA(NO)", "TopoPSA"});
  // TopologicalCharge (21)
  names.insert(names.end(),
               {"GGI1", "GGI2", "GGI3",  "GGI4", "GGI5", "GGI6",  "GGI7",
                "GGI8", "GGI9", "GGI10", "JGI1", "JGI2", "JGI3",  "JGI4",
                "JGI5", "JGI6", "JGI7",  "JGI8", "JGI9", "JGI10", "JGT10"});
  // TopologicalIndex (4)
  names.insert(names.end(),
               {"Diameter", "Radius", "TopoShapeIndex", "PetitjeanIndex"});
  // VdwVolumeABC (1)
  names.insert(names.end(), {"Vabc"});
  // VertexAdjacencyInformation (1)
  names.insert(names.end(), {"VAdjMat"});
  // WalkCount (21)
  names.insert(
      names.end(),
      {"MWC01", "MWC02", "MWC03", "MWC04",  "MWC05", "MWC06", "MWC07",
       "MWC08", "MWC09", "MWC10", "TMWC10", "SRW02", "SRW03", "SRW04",
       "SRW05", "SRW06", "SRW07", "SRW08",  "SRW09", "SRW10", "TSRW10"});
  // Weight (2)
  names.insert(names.end(), {"MW", "AMW"});
  // WienerIndex (2)
  names.insert(names.end(), {"WPath", "WPol"});
  // ZagrebIndex (4)
  names.insert(names.end(), {"Zagreb1", "Zagreb2", "mZagreb1", "mZagreb2"});
  // Pol (1)
  names.insert(names.end(), {"Pol"});
  // MR (1)
  names.insert(names.end(), {"MR"});
  // Flexibility (1)
  names.insert(names.end(), {"Flexibility"});
  // Schultz (1)
  names.insert(names.end(), {"Schultz"});
  // AlphaKappaShapeIndex (3)
  names.insert(names.end(), {"KierAlpha1", "KierAlpha2", "KierAlpha3"});
  // HEState (88)
  names.insert(
      names.end(),
      {"NHsOH",     "NHdNH",     "NHsSH",      "NHsNH2",     "NHssNH",
       "NHaaNH",    "NHsNH3p",   "NHssNH2p",   "NHsssNHp",   "NHtCH",
       "NHdCH2",    "NHdsCH",    "NHaaCH",     "NHCHnX",     "NHCsats",
       "NHCsatu",   "NHAvin",    "NHall",      "NHother",    "NHmisc",
       "SHsOH",     "SHdNH",     "SHsSH",      "SHsNH2",     "SHssNH",
       "SHaaNH",    "SHsNH3p",   "SHssNH2p",   "SHsssNHp",   "SHtCH",
       "SHdCH2",    "SHdsCH",    "SHaaCH",     "SHCHnX",     "SHCsats",
       "SHCsatu",   "SHAvin",    "SHall",      "SHother",    "SHmisc",
       "MAXHsOH",   "MAXHdNH",   "MAXHsSH",    "MAXHsNH2",   "MAXHssNH",
       "MAXHaaNH",  "MAXHsNH3p", "MAXHssNH2p", "MAXHsssNHp", "MAXHtCH",
       "MAXHdCH2",  "MAXHdsCH",  "MAXHaaCH",   "MAXHCHnX",   "MAXHCsats",
       "MAXHCsatu", "MAXHAvin",  "MAXHall",    "MAXHother",  "MAXHmisc",
       "MINHsOH",   "MINHdNH",   "MINHsSH",    "MINHsNH2",   "MINHssNH",
       "MINHaaNH",  "MINHsNH3p", "MINHssNH2p", "MINHsssNHp", "MINHtCH",
       "MINHdCH2",  "MINHdsCH",  "MINHaaCH",   "MINHCHnX",   "MINHCsats",
       "MINHCsatu", "MINHAvin",  "MINHall",    "MINHother",  "MINHmisc",
       "nHBd",      "SHBd",      "nwHBd",      "SwHBd",      "nHBa",
       "SHBa",      "nwHBa",     "SwHBa"});
  // BEState (1460)
  names.insert(
      names.end(),
      {"SumBES_sCH3-S-sCH3",   "SumBES_ssCH2-S-sCH3",  "SumBES_dsCH-S-sCH3",
       "SumBES_sssCH-S-sCH3",  "SumBES_tsC-S-sCH3",    "SumBES_dssC-S-sCH3",
       "SumBES_aasC-S-sCH3",   "SumBES_ssssC-S-sCH3",  "SumBES_sNH3-S-sCH3",
       "SumBES_sNH2-S-sCH3",   "SumBES_ssNH2-S-sCH3",  "SumBES_ssNH-S-sCH3",
       "SumBES_sssNH-S-sCH3",  "SumBES_dsN-S-sCH3",    "SumBES_sssN-S-sCH3",
       "SumBES_ddsN-S-sCH3",   "SumBES_ssssN-S-sCH3",  "SumBES_sOH-S-sCH3",
       "SumBES_ssO-S-sCH3",    "SumBES_sF-S-sCH3",     "SumBES_sSH-S-sCH3",
       "SumBES_ssS-S-sCH3",    "SumBES_dssS-S-sCH3",   "SumBES_ddssS-S-sCH3",
       "SumBES_sCl-S-sCH3",    "SumBES_sBr-S-sCH3",    "SumBES_sI-S-sCH3",
       "SumBES_sSiH3-S-sCH3",  "SumBES_dCH2-D-dCH2",   "SumBES_dsCH-D-dCH2",
       "SumBES_ddC-D-dCH2",    "SumBES_dssC-D-dCH2",   "SumBES_dNH-D-dCH2",
       "SumBES_dsN-D-dCH2",    "SumBES_dO-D-dCH2",     "SumBES_dS-D-dCH2",
       "SumBES_dssS-D-dCH2",   "SumBES_ssCH2-S-ssCH2", "SumBES_dsCH-S-ssCH2",
       "SumBES_sssCH-S-ssCH2", "SumBES_tsC-S-ssCH2",   "SumBES_dssC-S-ssCH2",
       "SumBES_aasC-S-ssCH2",  "SumBES_ssssC-S-ssCH2", "SumBES_sNH3-S-ssCH2",
       "SumBES_sNH2-S-ssCH2",  "SumBES_ssNH2-S-ssCH2", "SumBES_ssNH-S-ssCH2",
       "SumBES_sssNH-S-ssCH2", "SumBES_dsN-S-ssCH2",   "SumBES_sssN-S-ssCH2",
       "SumBES_ddsN-S-ssCH2",  "SumBES_ssssN-S-ssCH2", "SumBES_sOH-S-ssCH2",
       "SumBES_ssO-S-ssCH2",   "SumBES_sF-S-ssCH2",    "SumBES_sSH-S-ssCH2",
       "SumBES_ssS-S-ssCH2",   "SumBES_dssS-S-ssCH2",  "SumBES_ddssS-S-ssCH2",
       "SumBES_sCl-S-ssCH2",   "SumBES_sBr-S-ssCH2",   "SumBES_sI-S-ssCH2",
       "SumBES_sSiH3-S-ssCH2", "SumBES_tCH-T-tCH",     "SumBES_tsC-T-tCH",
       "SumBES_tN-T-tCH",      "SumBES_dsCH-D-dsCH",   "SumBES_dsCH-S-dsCH",
       "SumBES_sssCH-S-dsCH",  "SumBES_ddC-D-dsCH",    "SumBES_tsC-S-dsCH",
       "SumBES_dssC-D-dsCH",   "SumBES_dssC-S-dsCH",   "SumBES_aasC-S-dsCH",
       "SumBES_ssssC-S-dsCH",  "SumBES_sNH3-S-dsCH",   "SumBES_sNH2-S-dsCH",
       "SumBES_ssNH2-S-dsCH",  "SumBES_dNH-D-dsCH",    "SumBES_ssNH-S-dsCH",
       "SumBES_sssNH-S-dsCH",  "SumBES_dsN-D-dsCH",    "SumBES_dsN-S-dsCH",
       "SumBES_sssN-S-dsCH",   "SumBES_ddsN-S-dsCH",   "SumBES_ssssN-S-dsCH",
       "SumBES_sOH-S-dsCH",    "SumBES_dO-D-dsCH",     "SumBES_ssO-S-dsCH",
       "SumBES_sF-S-dsCH",     "SumBES_sSH-S-dsCH",    "SumBES_dS-D-dsCH",
       "SumBES_ssS-S-dsCH",    "SumBES_dssS-D-dsCH",   "SumBES_dssS-S-dsCH",
       "SumBES_sCl-S-dsCH",    "SumBES_sBr-S-dsCH",    "SumBES_sI-S-dsCH",
       "SumBES_sSiH3-S-dsCH",  "SumBES_aaCH-A-aaCH",   "SumBES_aasC-A-aaCH",
       "SumBES_aaaC-A-aaCH",   "SumBES_aaNH-A-aaCH",   "SumBES_aaN-A-aaCH",
       "SumBES_aasN-A-aaCH",   "SumBES_aaO-A-aaCH",    "SumBES_sssCH-S-sssCH",
       "SumBES_tsC-S-sssCH",   "SumBES_dssC-S-sssCH",  "SumBES_aasC-S-sssCH",
       "SumBES_ssssC-S-sssCH", "SumBES_sNH3-S-sssCH",  "SumBES_sNH2-S-sssCH",
       "SumBES_ssNH2-S-sssCH", "SumBES_ssNH-S-sssCH",  "SumBES_sssNH-S-sssCH",
       "SumBES_dsN-S-sssCH",   "SumBES_sssN-S-sssCH",  "SumBES_ddsN-S-sssCH",
       "SumBES_ssssN-S-sssCH", "SumBES_sOH-S-sssCH",   "SumBES_ssO-S-sssCH",
       "SumBES_sF-S-sssCH",    "SumBES_sSH-S-sssCH",   "SumBES_ssS-S-sssCH",
       "SumBES_dssS-S-sssCH",  "SumBES_ddssS-S-sssCH", "SumBES_sCl-S-sssCH",
       "SumBES_sBr-S-sssCH",   "SumBES_sI-S-sssCH",    "SumBES_sSiH3-S-sssCH",
       "SumBES_ddC-D-ddC",     "SumBES_dssC-D-ddC",    "SumBES_dNH-D-ddC",
       "SumBES_dsN-D-ddC",     "SumBES_dO-D-ddC",      "SumBES_dS-D-ddC",
       "SumBES_dssS-D-ddC",    "SumBES_ddssS-D-ddC",   "SumBES_tsC-T-tsC",
       "SumBES_tsC-S-tsC",     "SumBES_aasC-S-tsC",    "SumBES_ssssC-S-tsC",
       "SumBES_sNH3-S-tsC",    "SumBES_sNH2-S-tsC",    "SumBES_ssNH2-S-tsC",
       "SumBES_ssNH-S-tsC",    "SumBES_tN-T-tsC",      "SumBES_sssNH-S-tsC",
       "SumBES_dsN-S-tsC",     "SumBES_sssN-S-tsC",    "SumBES_ddsN-S-tsC",
       "SumBES_ssssN-S-tsC",   "SumBES_sOH-S-tsC",     "SumBES_ssO-S-tsC",
       "SumBES_sF-S-tsC",      "SumBES_sSH-S-tsC",     "SumBES_ssS-S-tsC",
       "SumBES_dssS-S-tsC",    "SumBES_ddssS-S-tsC",   "SumBES_sCl-S-tsC",
       "SumBES_sBr-S-tsC",     "SumBES_sI-S-tsC",      "SumBES_sSiH3-S-tsC",
       "SumBES_dssC-D-dssC",   "SumBES_dssC-S-dssC",   "SumBES_aasC-S-dssC",
       "SumBES_ssssC-S-dssC",  "SumBES_sNH3-S-dssC",   "SumBES_sNH2-S-dssC",
       "SumBES_ssNH2-S-dssC",  "SumBES_dNH-D-dssC",    "SumBES_ssNH-S-dssC",
       "SumBES_sssNH-S-dssC",  "SumBES_dsN-D-dssC",    "SumBES_dsN-S-dssC",
       "SumBES_sssN-S-dssC",   "SumBES_ddsN-D-dssC",   "SumBES_sOH-S-dssC",
       "SumBES_dO-D-dssC",     "SumBES_ssO-S-dssC",    "SumBES_sF-D-dssC",
       "SumBES_sSH-S-dssC",    "SumBES_dS-D-dssC",     "SumBES_ssS-S-dssC",
       "SumBES_dssS-D-dssC",   "SumBES_dssS-S-dssC",   "SumBES_ddssS-D-dssC",
       "SumBES_ddssS-S-dssC",  "SumBES_sCl-S-dssC",    "SumBES_sBr-S-dssC",
       "SumBES_sI-S-dssC",     "SumBES_sSiH3-S-dssC",  "SumBES_aasC-A-aasC",
       "SumBES_aasC-S-aasC",   "SumBES_aaaC-A-aasC",   "SumBES_ssssC-S-aasC",
       "SumBES_sNH3-S-aasC",   "SumBES_sNH2-S-aasC",   "SumBES_ssNH2-S-aasC",
       "SumBES_ssNH-S-aasC",   "SumBES_dsN-S-aasC",    "SumBES_sssN-S-aasC",
       "SumBES_ddsN-S-aasC",   "SumBES_ssssN-S-aasC",  "SumBES_sOH-S-aasC",
       "SumBES_ssO-S-aasC",    "SumBES_aaO-A-aasC",    "SumBES_sF-S-aasC",
       "SumBES_sSH-S-aasC",    "SumBES_ssS-S-aasC",    "SumBES_aaS-A-aasC",
       "SumBES_dssS-S-aasC",   "SumBES_ddssS-S-aasC",  "SumBES_sCl-S-aasC",
       "SumBES_sBr-S-aasC",    "SumBES_sI-S-aasC",     "SumBES_sSiH3-S-aasC",
       "SumBES_aaaC-A-aaaC",   "SumBES_aaNH-A-aaaC",   "SumBES_aaN-A-aaaC",
       "SumBES_aasN-A-aaaC",   "SumBES_aaO-A-aaaC",    "SumBES_aaS-A-aaaC",
       "SumBES_ssssC-S-ssssC", "SumBES_sNH3-S-ssssC",  "SumBES_sNH2-S-ssssC",
       "SumBES_ssNH2-S-ssssC", "SumBES_ssNH-S-ssssC",  "SumBES_sssNH-S-ssssC",
       "SumBES_dsN-S-ssssC",   "SumBES_sssN-S-ssssC",  "SumBES_ddsN-S-ssssC",
       "SumBES_ssssN-S-ssssC", "SumBES_sOH-S-ssssC",   "SumBES_ssO-S-ssssC",
       "SumBES_sF-S-ssssC",    "SumBES_sSH-S-ssssC",   "SumBES_ssS-S-ssssC",
       "SumBES_dssS-S-ssssC",  "SumBES_ddssS-S-ssssC", "SumBES_sCl-S-ssssC",
       "SumBES_sBr-S-ssssC",   "SumBES_sI-S-ssssC",    "SumBES_sSiH3-S-ssssC",
       "SumBES_ssNH-S-sNH3",   "SumBES_dsN-S-sNH3",    "SumBES_sssN-S-sNH3",
       "SumBES_ssS-S-sNH3",    "SumBES_dssS-S-sNH3",   "SumBES_ddssS-S-sNH3",
       "SumBES_sNH2-S-sNH2",   "SumBES_ssNH-S-sNH2",   "SumBES_dsN-S-sNH2",
       "SumBES_dssS-S-sNH2",   "SumBES_ddssS-S-sNH2",  "SumBES_ssNH-S-ssNH2",
       "SumBES_dsN-S-ssNH2",   "SumBES_sssN-S-ssNH2",  "SumBES_ssS-S-ssNH2",
       "SumBES_dssS-S-ssNH2",  "SumBES_ddssS-S-ssNH2", "SumBES_dsN-D-dNH",
       "SumBES_dsN-S-dNH",     "SumBES_dssS-D-dNH",    "SumBES_dssS-S-dNH",
       "SumBES_ddssS-D-dNH",   "SumBES_ddssS-S-dNH",   "SumBES_ssNH-S-ssNH",
       "SumBES_dsN-S-ssNH",    "SumBES_dssS-S-ssNH",   "SumBES_ddssS-S-ssNH",
       "SumBES_aaNH-A-aaNH",   "SumBES_aaN-S-aaNH",    "SumBES_aaO-A-aaNH",
       "SumBES_aaS-A-aaNH",    "SumBES_dsN-S-sssNH",   "SumBES_sssN-S-sssNH",
       "SumBES_ssS-S-sssNH",   "SumBES_dssS-S-sssNH",  "SumBES_ddssS-S-sssNH",
       "SumBES_dsN-D-dsN",     "SumBES_dsN-S-dsN",     "SumBES_sssN-S-dsN",
       "SumBES_ddsN-S-dsN",    "SumBES_dO-D-dsN",      "SumBES_ssO-S-dsN",
       "SumBES_sF-S-dsN",      "SumBES_dS-D-dsN",      "SumBES_dssS-D-dsN",
       "SumBES_dssS-S-dsN",    "SumBES_ddssS-D-dsN",   "SumBES_ddssS-S-dsN",
       "SumBES_aaN-A-aaN",     "SumBES_aaO-A-aaN",     "SumBES_aaS-A-aaN",
       "SumBES_sssN-S-sssN",   "SumBES_ddsN-S-sssN",   "SumBES_sOH-S-sssN",
       "SumBES_ssO-S-sssN",    "SumBES_aaO-S-sssN",    "SumBES_dssS-S-sssN",
       "SumBES_ddssS-S-sssN",  "SumBES_ddsN-S-ddsN",   "SumBES_dO-D-ddsN",
       "SumBES_dO-S-aasN",     "SumBES_ssS-S-ssssN",   "SumBES_dssS-S-ssssN",
       "SumBES_ddssS-S-ssssN", "SumBES_sOH-S-sOH",     "SumBES_ssO-S-sOH",
       "SumBES_dssS-S-sOH",    "SumBES_ddssS-S-sOH",   "SumBES_dssS-D-dO",
       "SumBES_ddssS-D-dO",    "SumBES_sSiH3-S-ssO",   "SumBES_ssS-S-ssO",
       "SumBES_dssS-S-ssO",    "SumBES_ddssS-S-ssO",   "SumBES_sCl-S-ssO",
       "SumBES_sBr-S-ssO",     "SumBES_sI-S-ssO",      "SumBES_aaO-A-aaO",
       "SumBES_aaS-A-aaO",     "SumBES_sF-S-sF",       "SumBES_sSiH3-S-sF",
       "SumBES_ssS-S-sF",      "SumBES_dssS-S-sF",     "SumBES_ddssS-S-sF",
       "SumBES_sCl-S-sF",      "SumBES_sBr-S-sF",      "SumBES_sI-S-sF",
       "SumBES_sSiH3-S-sSiH3", "SumBES_sSH-S-sSiH3",   "SumBES_ssS-S-sSiH3",
       "SumBES_dssS-S-sSiH3",  "SumBES_ddssS-S-sSiH3", "SumBES_sCl-S-sSiH3",
       "SumBES_sBr-S-sSiH3",   "SumBES_sI-S-sSiH3",    "SumBES_sSH-S-sSH",
       "SumBES_ssS-S-sSH",     "SumBES_dssS-S-sSH",    "SumBES_ddssS-S-sSH",
       "SumBES_dssS-D-dS",     "SumBES_ddssS-D-dS",    "SumBES_ssS-S-ssS",
       "SumBES_dssS-S-ssS",    "SumBES_ddssS-S-ssS",   "SumBES_sCl-S-ssS",
       "SumBES_sBr-S-ssS",     "SumBES_sI-S-ssS",      "SumBES_dssS-S-dssS",
       "SumBES_ddssS-S-dssS",  "SumBES_sCl-S-dssS",    "SumBES_sBr-S-dssS",
       "SumBES_sI-S-dssS",     "SumBES_sCl-S-sCl",     "SumBES_sBr-S-sCl",
       "SumBES_sI-S-sCl",      "SumBES_sBr-S-sBr",     "SumBES_sI-S-sBr",
       "SumBES_sI-S-sI",       "SumBES_other",         "nBES_sCH3-S-sCH3",
       "nBES_ssCH2-S-sCH3",    "nBES_dsCH-S-sCH3",     "nBES_sssCH-S-sCH3",
       "nBES_tsC-S-sCH3",      "nBES_dssC-S-sCH3",     "nBES_aasC-S-sCH3",
       "nBES_ssssC-S-sCH3",    "nBES_sNH3-S-sCH3",     "nBES_sNH2-S-sCH3",
       "nBES_ssNH2-S-sCH3",    "nBES_ssNH-S-sCH3",     "nBES_sssNH-S-sCH3",
       "nBES_dsN-S-sCH3",      "nBES_sssN-S-sCH3",     "nBES_ddsN-S-sCH3",
       "nBES_ssssN-S-sCH3",    "nBES_sOH-S-sCH3",      "nBES_ssO-S-sCH3",
       "nBES_sF-S-sCH3",       "nBES_sSH-S-sCH3",      "nBES_ssS-S-sCH3",
       "nBES_dssS-S-sCH3",     "nBES_ddssS-S-sCH3",    "nBES_sCl-S-sCH3",
       "nBES_sBr-S-sCH3",      "nBES_sI-S-sCH3",       "nBES_sSiH3-S-sCH3",
       "nBES_dCH2-D-dCH2",     "nBES_dsCH-D-dCH2",     "nBES_ddC-D-dCH2",
       "nBES_dssC-D-dCH2",     "nBES_dNH-D-dCH2",      "nBES_dsN-D-dCH2",
       "nBES_dO-D-dCH2",       "nBES_dS-D-dCH2",       "nBES_dssS-D-dCH2",
       "nBES_ssCH2-S-ssCH2",   "nBES_dsCH-S-ssCH2",    "nBES_sssCH-S-ssCH2",
       "nBES_tsC-S-ssCH2",     "nBES_dssC-S-ssCH2",    "nBES_aasC-S-ssCH2",
       "nBES_ssssC-S-ssCH2",   "nBES_sNH3-S-ssCH2",    "nBES_sNH2-S-ssCH2",
       "nBES_ssNH2-S-ssCH2",   "nBES_ssNH-S-ssCH2",    "nBES_sssNH-S-ssCH2",
       "nBES_dsN-S-ssCH2",     "nBES_sssN-S-ssCH2",    "nBES_ddsN-S-ssCH2",
       "nBES_ssssN-S-ssCH2",   "nBES_sOH-S-ssCH2",     "nBES_ssO-S-ssCH2",
       "nBES_sF-S-ssCH2",      "nBES_sSH-S-ssCH2",     "nBES_ssS-S-ssCH2",
       "nBES_dssS-S-ssCH2",    "nBES_ddssS-S-ssCH2",   "nBES_sCl-S-ssCH2",
       "nBES_sBr-S-ssCH2",     "nBES_sI-S-ssCH2",      "nBES_sSiH3-S-ssCH2",
       "nBES_tCH-T-tCH",       "nBES_tsC-T-tCH",       "nBES_tN-T-tCH",
       "nBES_dsCH-D-dsCH",     "nBES_dsCH-S-dsCH",     "nBES_sssCH-S-dsCH",
       "nBES_ddC-D-dsCH",      "nBES_tsC-S-dsCH",      "nBES_dssC-D-dsCH",
       "nBES_dssC-S-dsCH",     "nBES_aasC-S-dsCH",     "nBES_ssssC-S-dsCH",
       "nBES_sNH3-S-dsCH",     "nBES_sNH2-S-dsCH",     "nBES_ssNH2-S-dsCH",
       "nBES_dNH-D-dsCH",      "nBES_ssNH-S-dsCH",     "nBES_sssNH-S-dsCH",
       "nBES_dsN-D-dsCH",      "nBES_dsN-S-dsCH",      "nBES_sssN-S-dsCH",
       "nBES_ddsN-S-dsCH",     "nBES_ssssN-S-dsCH",    "nBES_sOH-S-dsCH",
       "nBES_dO-D-dsCH",       "nBES_ssO-S-dsCH",      "nBES_sF-S-dsCH",
       "nBES_sSH-S-dsCH",      "nBES_dS-D-dsCH",       "nBES_ssS-S-dsCH",
       "nBES_dssS-D-dsCH",     "nBES_dssS-S-dsCH",     "nBES_sCl-S-dsCH",
       "nBES_sBr-S-dsCH",      "nBES_sI-S-dsCH",       "nBES_sSiH3-S-dsCH",
       "nBES_aaCH-A-aaCH",     "nBES_aasC-A-aaCH",     "nBES_aaaC-A-aaCH",
       "nBES_aaNH-A-aaCH",     "nBES_aaN-A-aaCH",      "nBES_aasN-A-aaCH",
       "nBES_aaO-A-aaCH",      "nBES_sssCH-S-sssCH",   "nBES_tsC-S-sssCH",
       "nBES_dssC-S-sssCH",    "nBES_aasC-S-sssCH",    "nBES_ssssC-S-sssCH",
       "nBES_sNH3-S-sssCH",    "nBES_sNH2-S-sssCH",    "nBES_ssNH2-S-sssCH",
       "nBES_ssNH-S-sssCH",    "nBES_sssNH-S-sssCH",   "nBES_dsN-S-sssCH",
       "nBES_sssN-S-sssCH",    "nBES_ddsN-S-sssCH",    "nBES_ssssN-S-sssCH",
       "nBES_sOH-S-sssCH",     "nBES_ssO-S-sssCH",     "nBES_sF-S-sssCH",
       "nBES_sSH-S-sssCH",     "nBES_ssS-S-sssCH",     "nBES_dssS-S-sssCH",
       "nBES_ddssS-S-sssCH",   "nBES_sCl-S-sssCH",     "nBES_sBr-S-sssCH",
       "nBES_sI-S-sssCH",      "nBES_sSiH3-S-sssCH",   "nBES_ddC-D-ddC",
       "nBES_dssC-D-ddC",      "nBES_dNH-D-ddC",       "nBES_dsN-D-ddC",
       "nBES_dO-D-ddC",        "nBES_dS-D-ddC",        "nBES_dssS-D-ddC",
       "nBES_ddssS-D-ddC",     "nBES_tsC-T-tsC",       "nBES_tsC-S-tsC",
       "nBES_aasC-S-tsC",      "nBES_ssssC-S-tsC",     "nBES_sNH3-S-tsC",
       "nBES_sNH2-S-tsC",      "nBES_ssNH2-S-tsC",     "nBES_ssNH-S-tsC",
       "nBES_tN-T-tsC",        "nBES_sssNH-S-tsC",     "nBES_dsN-S-tsC",
       "nBES_sssN-S-tsC",      "nBES_ddsN-S-tsC",      "nBES_ssssN-S-tsC",
       "nBES_sOH-S-tsC",       "nBES_ssO-S-tsC",       "nBES_sF-S-tsC",
       "nBES_sSH-S-tsC",       "nBES_ssS-S-tsC",       "nBES_dssS-S-tsC",
       "nBES_ddssS-S-tsC",     "nBES_sCl-S-tsC",       "nBES_sBr-S-tsC",
       "nBES_sI-S-tsC",        "nBES_sSiH3-S-tsC",     "nBES_dssC-D-dssC",
       "nBES_dssC-S-dssC",     "nBES_aasC-S-dssC",     "nBES_ssssC-S-dssC",
       "nBES_sNH3-S-dssC",     "nBES_sNH2-S-dssC",     "nBES_ssNH2-S-dssC",
       "nBES_dNH-D-dssC",      "nBES_ssNH-S-dssC",     "nBES_sssNH-S-dssC",
       "nBES_dsN-D-dssC",      "nBES_dsN-S-dssC",      "nBES_sssN-S-dssC",
       "nBES_ddsN-D-dssC",     "nBES_sOH-S-dssC",      "nBES_dO-D-dssC",
       "nBES_ssO-S-dssC",      "nBES_sF-D-dssC",       "nBES_sSH-S-dssC",
       "nBES_dS-D-dssC",       "nBES_ssS-S-dssC",      "nBES_dssS-D-dssC",
       "nBES_dssS-S-dssC",     "nBES_ddssS-D-dssC",    "nBES_ddssS-S-dssC",
       "nBES_sCl-S-dssC",      "nBES_sBr-S-dssC",      "nBES_sI-S-dssC",
       "nBES_sSiH3-S-dssC",    "nBES_aasC-A-aasC",     "nBES_aasC-S-aasC",
       "nBES_aaaC-A-aasC",     "nBES_ssssC-S-aasC",    "nBES_sNH3-S-aasC",
       "nBES_sNH2-S-aasC",     "nBES_ssNH2-S-aasC",    "nBES_ssNH-S-aasC",
       "nBES_dsN-S-aasC",      "nBES_sssN-S-aasC",     "nBES_ddsN-S-aasC",
       "nBES_ssssN-S-aasC",    "nBES_sOH-S-aasC",      "nBES_ssO-S-aasC",
       "nBES_aaO-A-aasC",      "nBES_sF-S-aasC",       "nBES_sSH-S-aasC",
       "nBES_ssS-S-aasC",      "nBES_aaS-A-aasC",      "nBES_dssS-S-aasC",
       "nBES_ddssS-S-aasC",    "nBES_sCl-S-aasC",      "nBES_sBr-S-aasC",
       "nBES_sI-S-aasC",       "nBES_sSiH3-S-aasC",    "nBES_aaaC-A-aaaC",
       "nBES_aaNH-A-aaaC",     "nBES_aaN-A-aaaC",      "nBES_aasN-A-aaaC",
       "nBES_aaO-A-aaaC",      "nBES_aaS-A-aaaC",      "nBES_ssssC-S-ssssC",
       "nBES_sNH3-S-ssssC",    "nBES_sNH2-S-ssssC",    "nBES_ssNH2-S-ssssC",
       "nBES_ssNH-S-ssssC",    "nBES_sssNH-S-ssssC",   "nBES_dsN-S-ssssC",
       "nBES_sssN-S-ssssC",    "nBES_ddsN-S-ssssC",    "nBES_ssssN-S-ssssC",
       "nBES_sOH-S-ssssC",     "nBES_ssO-S-ssssC",     "nBES_sF-S-ssssC",
       "nBES_sSH-S-ssssC",     "nBES_ssS-S-ssssC",     "nBES_dssS-S-ssssC",
       "nBES_ddssS-S-ssssC",   "nBES_sCl-S-ssssC",     "nBES_sBr-S-ssssC",
       "nBES_sI-S-ssssC",      "nBES_sSiH3-S-ssssC",   "nBES_ssNH-S-sNH3",
       "nBES_dsN-S-sNH3",      "nBES_sssN-S-sNH3",     "nBES_ssS-S-sNH3",
       "nBES_dssS-S-sNH3",     "nBES_ddssS-S-sNH3",    "nBES_sNH2-S-sNH2",
       "nBES_ssNH-S-sNH2",     "nBES_dsN-S-sNH2",      "nBES_dssS-S-sNH2",
       "nBES_ddssS-S-sNH2",    "nBES_ssNH-S-ssNH2",    "nBES_dsN-S-ssNH2",
       "nBES_sssN-S-ssNH2",    "nBES_ssS-S-ssNH2",     "nBES_dssS-S-ssNH2",
       "nBES_ddssS-S-ssNH2",   "nBES_dsN-D-dNH",       "nBES_dsN-S-dNH",
       "nBES_dssS-D-dNH",      "nBES_dssS-S-dNH",      "nBES_ddssS-D-dNH",
       "nBES_ddssS-S-dNH",     "nBES_ssNH-S-ssNH",     "nBES_dsN-S-ssNH",
       "nBES_dssS-S-ssNH",     "nBES_ddssS-S-ssNH",    "nBES_aaNH-A-aaNH",
       "nBES_aaN-S-aaNH",      "nBES_aaO-A-aaNH",      "nBES_aaS-A-aaNH",
       "nBES_dsN-S-sssNH",     "nBES_sssN-S-sssNH",    "nBES_ssS-S-sssNH",
       "nBES_dssS-S-sssNH",    "nBES_ddssS-S-sssNH",   "nBES_dsN-D-dsN",
       "nBES_dsN-S-dsN",       "nBES_sssN-S-dsN",      "nBES_ddsN-S-dsN",
       "nBES_dO-D-dsN",        "nBES_ssO-S-dsN",       "nBES_sF-S-dsN",
       "nBES_dS-D-dsN",        "nBES_dssS-D-dsN",      "nBES_dssS-S-dsN",
       "nBES_ddssS-D-dsN",     "nBES_ddssS-S-dsN",     "nBES_aaN-A-aaN",
       "nBES_aaO-A-aaN",       "nBES_aaS-A-aaN",       "nBES_sssN-S-sssN",
       "nBES_ddsN-S-sssN",     "nBES_sOH-S-sssN",      "nBES_ssO-S-sssN",
       "nBES_aaO-S-sssN",      "nBES_dssS-S-sssN",     "nBES_ddssS-S-sssN",
       "nBES_ddsN-S-ddsN",     "nBES_dO-D-ddsN",       "nBES_dO-S-aasN",
       "nBES_ssS-S-ssssN",     "nBES_dssS-S-ssssN",    "nBES_ddssS-S-ssssN",
       "nBES_sOH-S-sOH",       "nBES_ssO-S-sOH",       "nBES_dssS-S-sOH",
       "nBES_ddssS-S-sOH",     "nBES_dssS-D-dO",       "nBES_ddssS-D-dO",
       "nBES_sSiH3-S-ssO",     "nBES_ssS-S-ssO",       "nBES_dssS-S-ssO",
       "nBES_ddssS-S-ssO",     "nBES_sCl-S-ssO",       "nBES_sBr-S-ssO",
       "nBES_sI-S-ssO",        "nBES_aaO-A-aaO",       "nBES_aaS-A-aaO",
       "nBES_sF-S-sF",         "nBES_sSiH3-S-sF",      "nBES_ssS-S-sF",
       "nBES_dssS-S-sF",       "nBES_ddssS-S-sF",      "nBES_sCl-S-sF",
       "nBES_sBr-S-sF",        "nBES_sI-S-sF",         "nBES_sSiH3-S-sSiH3",
       "nBES_sSH-S-sSiH3",     "nBES_ssS-S-sSiH3",     "nBES_dssS-S-sSiH3",
       "nBES_ddssS-S-sSiH3",   "nBES_sCl-S-sSiH3",     "nBES_sBr-S-sSiH3",
       "nBES_sI-S-sSiH3",      "nBES_sSH-S-sSH",       "nBES_ssS-S-sSH",
       "nBES_dssS-S-sSH",      "nBES_ddssS-S-sSH",     "nBES_dssS-D-dS",
       "nBES_ddssS-D-dS",      "nBES_ssS-S-ssS",       "nBES_dssS-S-ssS",
       "nBES_ddssS-S-ssS",     "nBES_sCl-S-ssS",       "nBES_sBr-S-ssS",
       "nBES_sI-S-ssS",        "nBES_dssS-S-dssS",     "nBES_ddssS-S-dssS",
       "nBES_sCl-S-dssS",      "nBES_sBr-S-dssS",      "nBES_sI-S-dssS",
       "nBES_sCl-S-sCl",       "nBES_sBr-S-sCl",       "nBES_sI-S-sCl",
       "nBES_sBr-S-sBr",       "nBES_sI-S-sBr",        "nBES_sI-S-sI",
       "nBES_other",           "minBES_sCH3-S-sCH3",   "minBES_ssCH2-S-sCH3",
       "minBES_dsCH-S-sCH3",   "minBES_sssCH-S-sCH3",  "minBES_tsC-S-sCH3",
       "minBES_dssC-S-sCH3",   "minBES_aasC-S-sCH3",   "minBES_ssssC-S-sCH3",
       "minBES_sNH3-S-sCH3",   "minBES_sNH2-S-sCH3",   "minBES_ssNH2-S-sCH3",
       "minBES_ssNH-S-sCH3",   "minBES_sssNH-S-sCH3",  "minBES_dsN-S-sCH3",
       "minBES_sssN-S-sCH3",   "minBES_ddsN-S-sCH3",   "minBES_ssssN-S-sCH3",
       "minBES_sOH-S-sCH3",    "minBES_ssO-S-sCH3",    "minBES_sF-S-sCH3",
       "minBES_sSH-S-sCH3",    "minBES_ssS-S-sCH3",    "minBES_dssS-S-sCH3",
       "minBES_ddssS-S-sCH3",  "minBES_sCl-S-sCH3",    "minBES_sBr-S-sCH3",
       "minBES_sI-S-sCH3",     "minBES_sSiH3-S-sCH3",  "minBES_dCH2-D-dCH2",
       "minBES_dsCH-D-dCH2",   "minBES_ddC-D-dCH2",    "minBES_dssC-D-dCH2",
       "minBES_dNH-D-dCH2",    "minBES_dsN-D-dCH2",    "minBES_dO-D-dCH2",
       "minBES_dS-D-dCH2",     "minBES_dssS-D-dCH2",   "minBES_ssCH2-S-ssCH2",
       "minBES_dsCH-S-ssCH2",  "minBES_sssCH-S-ssCH2", "minBES_tsC-S-ssCH2",
       "minBES_dssC-S-ssCH2",  "minBES_aasC-S-ssCH2",  "minBES_ssssC-S-ssCH2",
       "minBES_sNH3-S-ssCH2",  "minBES_sNH2-S-ssCH2",  "minBES_ssNH2-S-ssCH2",
       "minBES_ssNH-S-ssCH2",  "minBES_sssNH-S-ssCH2", "minBES_dsN-S-ssCH2",
       "minBES_sssN-S-ssCH2",  "minBES_ddsN-S-ssCH2",  "minBES_ssssN-S-ssCH2",
       "minBES_sOH-S-ssCH2",   "minBES_ssO-S-ssCH2",   "minBES_sF-S-ssCH2",
       "minBES_sSH-S-ssCH2",   "minBES_ssS-S-ssCH2",   "minBES_dssS-S-ssCH2",
       "minBES_ddssS-S-ssCH2", "minBES_sCl-S-ssCH2",   "minBES_sBr-S-ssCH2",
       "minBES_sI-S-ssCH2",    "minBES_sSiH3-S-ssCH2", "minBES_tCH-T-tCH",
       "minBES_tsC-T-tCH",     "minBES_tN-T-tCH",      "minBES_dsCH-D-dsCH",
       "minBES_dsCH-S-dsCH",   "minBES_sssCH-S-dsCH",  "minBES_ddC-D-dsCH",
       "minBES_tsC-S-dsCH",    "minBES_dssC-D-dsCH",   "minBES_dssC-S-dsCH",
       "minBES_aasC-S-dsCH",   "minBES_ssssC-S-dsCH",  "minBES_sNH3-S-dsCH",
       "minBES_sNH2-S-dsCH",   "minBES_ssNH2-S-dsCH",  "minBES_dNH-D-dsCH",
       "minBES_ssNH-S-dsCH",   "minBES_sssNH-S-dsCH",  "minBES_dsN-D-dsCH",
       "minBES_dsN-S-dsCH",    "minBES_sssN-S-dsCH",   "minBES_ddsN-S-dsCH",
       "minBES_ssssN-S-dsCH",  "minBES_sOH-S-dsCH",    "minBES_dO-D-dsCH",
       "minBES_ssO-S-dsCH",    "minBES_sF-S-dsCH",     "minBES_sSH-S-dsCH",
       "minBES_dS-D-dsCH",     "minBES_ssS-S-dsCH",    "minBES_dssS-D-dsCH",
       "minBES_dssS-S-dsCH",   "minBES_sCl-S-dsCH",    "minBES_sBr-S-dsCH",
       "minBES_sI-S-dsCH",     "minBES_sSiH3-S-dsCH",  "minBES_aaCH-A-aaCH",
       "minBES_aasC-A-aaCH",   "minBES_aaaC-A-aaCH",   "minBES_aaNH-A-aaCH",
       "minBES_aaN-A-aaCH",    "minBES_aasN-A-aaCH",   "minBES_aaO-A-aaCH",
       "minBES_sssCH-S-sssCH", "minBES_tsC-S-sssCH",   "minBES_dssC-S-sssCH",
       "minBES_aasC-S-sssCH",  "minBES_ssssC-S-sssCH", "minBES_sNH3-S-sssCH",
       "minBES_sNH2-S-sssCH",  "minBES_ssNH2-S-sssCH", "minBES_ssNH-S-sssCH",
       "minBES_sssNH-S-sssCH", "minBES_dsN-S-sssCH",   "minBES_sssN-S-sssCH",
       "minBES_ddsN-S-sssCH",  "minBES_ssssN-S-sssCH", "minBES_sOH-S-sssCH",
       "minBES_ssO-S-sssCH",   "minBES_sF-S-sssCH",    "minBES_sSH-S-sssCH",
       "minBES_ssS-S-sssCH",   "minBES_dssS-S-sssCH",  "minBES_ddssS-S-sssCH",
       "minBES_sCl-S-sssCH",   "minBES_sBr-S-sssCH",   "minBES_sI-S-sssCH",
       "minBES_sSiH3-S-sssCH", "minBES_ddC-D-ddC",     "minBES_dssC-D-ddC",
       "minBES_dNH-D-ddC",     "minBES_dsN-D-ddC",     "minBES_dO-D-ddC",
       "minBES_dS-D-ddC",      "minBES_dssS-D-ddC",    "minBES_ddssS-D-ddC",
       "minBES_tsC-T-tsC",     "minBES_tsC-S-tsC",     "minBES_aasC-S-tsC",
       "minBES_ssssC-S-tsC",   "minBES_sNH3-S-tsC",    "minBES_sNH2-S-tsC",
       "minBES_ssNH2-S-tsC",   "minBES_ssNH-S-tsC",    "minBES_tN-T-tsC",
       "minBES_sssNH-S-tsC",   "minBES_dsN-S-tsC",     "minBES_sssN-S-tsC",
       "minBES_ddsN-S-tsC",    "minBES_ssssN-S-tsC",   "minBES_sOH-S-tsC",
       "minBES_ssO-S-tsC",     "minBES_sF-S-tsC",      "minBES_sSH-S-tsC",
       "minBES_ssS-S-tsC",     "minBES_dssS-S-tsC",    "minBES_ddssS-S-tsC",
       "minBES_sCl-S-tsC",     "minBES_sBr-S-tsC",     "minBES_sI-S-tsC",
       "minBES_sSiH3-S-tsC",   "minBES_dssC-D-dssC",   "minBES_dssC-S-dssC",
       "minBES_aasC-S-dssC",   "minBES_ssssC-S-dssC",  "minBES_sNH3-S-dssC",
       "minBES_sNH2-S-dssC",   "minBES_ssNH2-S-dssC",  "minBES_dNH-D-dssC",
       "minBES_ssNH-S-dssC",   "minBES_sssNH-S-dssC",  "minBES_dsN-D-dssC",
       "minBES_dsN-S-dssC",    "minBES_sssN-S-dssC",   "minBES_ddsN-D-dssC",
       "minBES_sOH-S-dssC",    "minBES_dO-D-dssC",     "minBES_ssO-S-dssC",
       "minBES_sF-D-dssC",     "minBES_sSH-S-dssC",    "minBES_dS-D-dssC",
       "minBES_ssS-S-dssC",    "minBES_dssS-D-dssC",   "minBES_dssS-S-dssC",
       "minBES_ddssS-D-dssC",  "minBES_ddssS-S-dssC",  "minBES_sCl-S-dssC",
       "minBES_sBr-S-dssC",    "minBES_sI-S-dssC",     "minBES_sSiH3-S-dssC",
       "minBES_aasC-A-aasC",   "minBES_aasC-S-aasC",   "minBES_aaaC-A-aasC",
       "minBES_ssssC-S-aasC",  "minBES_sNH3-S-aasC",   "minBES_sNH2-S-aasC",
       "minBES_ssNH2-S-aasC",  "minBES_ssNH-S-aasC",   "minBES_dsN-S-aasC",
       "minBES_sssN-S-aasC",   "minBES_ddsN-S-aasC",   "minBES_ssssN-S-aasC",
       "minBES_sOH-S-aasC",    "minBES_ssO-S-aasC",    "minBES_aaO-A-aasC",
       "minBES_sF-S-aasC",     "minBES_sSH-S-aasC",    "minBES_ssS-S-aasC",
       "minBES_aaS-A-aasC",    "minBES_dssS-S-aasC",   "minBES_ddssS-S-aasC",
       "minBES_sCl-S-aasC",    "minBES_sBr-S-aasC",    "minBES_sI-S-aasC",
       "minBES_sSiH3-S-aasC",  "minBES_aaaC-A-aaaC",   "minBES_aaNH-A-aaaC",
       "minBES_aaN-A-aaaC",    "minBES_aasN-A-aaaC",   "minBES_aaO-A-aaaC",
       "minBES_aaS-A-aaaC",    "minBES_ssssC-S-ssssC", "minBES_sNH3-S-ssssC",
       "minBES_sNH2-S-ssssC",  "minBES_ssNH2-S-ssssC", "minBES_ssNH-S-ssssC",
       "minBES_sssNH-S-ssssC", "minBES_dsN-S-ssssC",   "minBES_sssN-S-ssssC",
       "minBES_ddsN-S-ssssC",  "minBES_ssssN-S-ssssC", "minBES_sOH-S-ssssC",
       "minBES_ssO-S-ssssC",   "minBES_sF-S-ssssC",    "minBES_sSH-S-ssssC",
       "minBES_ssS-S-ssssC",   "minBES_dssS-S-ssssC",  "minBES_ddssS-S-ssssC",
       "minBES_sCl-S-ssssC",   "minBES_sBr-S-ssssC",   "minBES_sI-S-ssssC",
       "minBES_sSiH3-S-ssssC", "minBES_ssNH-S-sNH3",   "minBES_dsN-S-sNH3",
       "minBES_sssN-S-sNH3",   "minBES_ssS-S-sNH3",    "minBES_dssS-S-sNH3",
       "minBES_ddssS-S-sNH3",  "minBES_sNH2-S-sNH2",   "minBES_ssNH-S-sNH2",
       "minBES_dsN-S-sNH2",    "minBES_dssS-S-sNH2",   "minBES_ddssS-S-sNH2",
       "minBES_ssNH-S-ssNH2",  "minBES_dsN-S-ssNH2",   "minBES_sssN-S-ssNH2",
       "minBES_ssS-S-ssNH2",   "minBES_dssS-S-ssNH2",  "minBES_ddssS-S-ssNH2",
       "minBES_dsN-D-dNH",     "minBES_dsN-S-dNH",     "minBES_dssS-D-dNH",
       "minBES_dssS-S-dNH",    "minBES_ddssS-D-dNH",   "minBES_ddssS-S-dNH",
       "minBES_ssNH-S-ssNH",   "minBES_dsN-S-ssNH",    "minBES_dssS-S-ssNH",
       "minBES_ddssS-S-ssNH",  "minBES_aaNH-A-aaNH",   "minBES_aaN-S-aaNH",
       "minBES_aaO-A-aaNH",    "minBES_aaS-A-aaNH",    "minBES_dsN-S-sssNH",
       "minBES_sssN-S-sssNH",  "minBES_ssS-S-sssNH",   "minBES_dssS-S-sssNH",
       "minBES_ddssS-S-sssNH", "minBES_dsN-D-dsN",     "minBES_dsN-S-dsN",
       "minBES_sssN-S-dsN",    "minBES_ddsN-S-dsN",    "minBES_dO-D-dsN",
       "minBES_ssO-S-dsN",     "minBES_sF-S-dsN",      "minBES_dS-D-dsN",
       "minBES_dssS-D-dsN",    "minBES_dssS-S-dsN",    "minBES_ddssS-D-dsN",
       "minBES_ddssS-S-dsN",   "minBES_aaN-A-aaN",     "minBES_aaO-A-aaN",
       "minBES_aaS-A-aaN",     "minBES_sssN-S-sssN",   "minBES_ddsN-S-sssN",
       "minBES_sOH-S-sssN",    "minBES_ssO-S-sssN",    "minBES_aaO-S-sssN",
       "minBES_dssS-S-sssN",   "minBES_ddssS-S-sssN",  "minBES_ddsN-S-ddsN",
       "minBES_dO-D-ddsN",     "minBES_dO-S-aasN",     "minBES_ssS-S-ssssN",
       "minBES_dssS-S-ssssN",  "minBES_ddssS-S-ssssN", "minBES_sOH-S-sOH",
       "minBES_ssO-S-sOH",     "minBES_dssS-S-sOH",    "minBES_ddssS-S-sOH",
       "minBES_dssS-D-dO",     "minBES_ddssS-D-dO",    "minBES_sSiH3-S-ssO",
       "minBES_ssS-S-ssO",     "minBES_dssS-S-ssO",    "minBES_ddssS-S-ssO",
       "minBES_sCl-S-ssO",     "minBES_sBr-S-ssO",     "minBES_sI-S-ssO",
       "minBES_aaO-A-aaO",     "minBES_aaS-A-aaO",     "minBES_sF-S-sF",
       "minBES_sSiH3-S-sF",    "minBES_ssS-S-sF",      "minBES_dssS-S-sF",
       "minBES_ddssS-S-sF",    "minBES_sCl-S-sF",      "minBES_sBr-S-sF",
       "minBES_sI-S-sF",       "minBES_sSiH3-S-sSiH3", "minBES_sSH-S-sSiH3",
       "minBES_ssS-S-sSiH3",   "minBES_dssS-S-sSiH3",  "minBES_ddssS-S-sSiH3",
       "minBES_sCl-S-sSiH3",   "minBES_sBr-S-sSiH3",   "minBES_sI-S-sSiH3",
       "minBES_sSH-S-sSH",     "minBES_ssS-S-sSH",     "minBES_dssS-S-sSH",
       "minBES_ddssS-S-sSH",   "minBES_dssS-D-dS",     "minBES_ddssS-D-dS",
       "minBES_ssS-S-ssS",     "minBES_dssS-S-ssS",    "minBES_ddssS-S-ssS",
       "minBES_sCl-S-ssS",     "minBES_sBr-S-ssS",     "minBES_sI-S-ssS",
       "minBES_dssS-S-dssS",   "minBES_ddssS-S-dssS",  "minBES_sCl-S-dssS",
       "minBES_sBr-S-dssS",    "minBES_sI-S-dssS",     "minBES_sCl-S-sCl",
       "minBES_sBr-S-sCl",     "minBES_sI-S-sCl",      "minBES_sBr-S-sBr",
       "minBES_sI-S-sBr",      "minBES_sI-S-sI",       "minBES_other",
       "maxBES_sCH3-S-sCH3",   "maxBES_ssCH2-S-sCH3",  "maxBES_dsCH-S-sCH3",
       "maxBES_sssCH-S-sCH3",  "maxBES_tsC-S-sCH3",    "maxBES_dssC-S-sCH3",
       "maxBES_aasC-S-sCH3",   "maxBES_ssssC-S-sCH3",  "maxBES_sNH3-S-sCH3",
       "maxBES_sNH2-S-sCH3",   "maxBES_ssNH2-S-sCH3",  "maxBES_ssNH-S-sCH3",
       "maxBES_sssNH-S-sCH3",  "maxBES_dsN-S-sCH3",    "maxBES_sssN-S-sCH3",
       "maxBES_ddsN-S-sCH3",   "maxBES_ssssN-S-sCH3",  "maxBES_sOH-S-sCH3",
       "maxBES_ssO-S-sCH3",    "maxBES_sF-S-sCH3",     "maxBES_sSH-S-sCH3",
       "maxBES_ssS-S-sCH3",    "maxBES_dssS-S-sCH3",   "maxBES_ddssS-S-sCH3",
       "maxBES_sCl-S-sCH3",    "maxBES_sBr-S-sCH3",    "maxBES_sI-S-sCH3",
       "maxBES_sSiH3-S-sCH3",  "maxBES_dCH2-D-dCH2",   "maxBES_dsCH-D-dCH2",
       "maxBES_ddC-D-dCH2",    "maxBES_dssC-D-dCH2",   "maxBES_dNH-D-dCH2",
       "maxBES_dsN-D-dCH2",    "maxBES_dO-D-dCH2",     "maxBES_dS-D-dCH2",
       "maxBES_dssS-D-dCH2",   "maxBES_ssCH2-S-ssCH2", "maxBES_dsCH-S-ssCH2",
       "maxBES_sssCH-S-ssCH2", "maxBES_tsC-S-ssCH2",   "maxBES_dssC-S-ssCH2",
       "maxBES_aasC-S-ssCH2",  "maxBES_ssssC-S-ssCH2", "maxBES_sNH3-S-ssCH2",
       "maxBES_sNH2-S-ssCH2",  "maxBES_ssNH2-S-ssCH2", "maxBES_ssNH-S-ssCH2",
       "maxBES_sssNH-S-ssCH2", "maxBES_dsN-S-ssCH2",   "maxBES_sssN-S-ssCH2",
       "maxBES_ddsN-S-ssCH2",  "maxBES_ssssN-S-ssCH2", "maxBES_sOH-S-ssCH2",
       "maxBES_ssO-S-ssCH2",   "maxBES_sF-S-ssCH2",    "maxBES_sSH-S-ssCH2",
       "maxBES_ssS-S-ssCH2",   "maxBES_dssS-S-ssCH2",  "maxBES_ddssS-S-ssCH2",
       "maxBES_sCl-S-ssCH2",   "maxBES_sBr-S-ssCH2",   "maxBES_sI-S-ssCH2",
       "maxBES_sSiH3-S-ssCH2", "maxBES_tCH-T-tCH",     "maxBES_tsC-T-tCH",
       "maxBES_tN-T-tCH",      "maxBES_dsCH-D-dsCH",   "maxBES_dsCH-S-dsCH",
       "maxBES_sssCH-S-dsCH",  "maxBES_ddC-D-dsCH",    "maxBES_tsC-S-dsCH",
       "maxBES_dssC-D-dsCH",   "maxBES_dssC-S-dsCH",   "maxBES_aasC-S-dsCH",
       "maxBES_ssssC-S-dsCH",  "maxBES_sNH3-S-dsCH",   "maxBES_sNH2-S-dsCH",
       "maxBES_ssNH2-S-dsCH",  "maxBES_dNH-D-dsCH",    "maxBES_ssNH-S-dsCH",
       "maxBES_sssNH-S-dsCH",  "maxBES_dsN-D-dsCH",    "maxBES_dsN-S-dsCH",
       "maxBES_sssN-S-dsCH",   "maxBES_ddsN-S-dsCH",   "maxBES_ssssN-S-dsCH",
       "maxBES_sOH-S-dsCH",    "maxBES_dO-D-dsCH",     "maxBES_ssO-S-dsCH",
       "maxBES_sF-S-dsCH",     "maxBES_sSH-S-dsCH",    "maxBES_dS-D-dsCH",
       "maxBES_ssS-S-dsCH",    "maxBES_dssS-D-dsCH",   "maxBES_dssS-S-dsCH",
       "maxBES_sCl-S-dsCH",    "maxBES_sBr-S-dsCH",    "maxBES_sI-S-dsCH",
       "maxBES_sSiH3-S-dsCH",  "maxBES_aaCH-A-aaCH",   "maxBES_aasC-A-aaCH",
       "maxBES_aaaC-A-aaCH",   "maxBES_aaNH-A-aaCH",   "maxBES_aaN-A-aaCH",
       "maxBES_aasN-A-aaCH",   "maxBES_aaO-A-aaCH",    "maxBES_sssCH-S-sssCH",
       "maxBES_tsC-S-sssCH",   "maxBES_dssC-S-sssCH",  "maxBES_aasC-S-sssCH",
       "maxBES_ssssC-S-sssCH", "maxBES_sNH3-S-sssCH",  "maxBES_sNH2-S-sssCH",
       "maxBES_ssNH2-S-sssCH", "maxBES_ssNH-S-sssCH",  "maxBES_sssNH-S-sssCH",
       "maxBES_dsN-S-sssCH",   "maxBES_sssN-S-sssCH",  "maxBES_ddsN-S-sssCH",
       "maxBES_ssssN-S-sssCH", "maxBES_sOH-S-sssCH",   "maxBES_ssO-S-sssCH",
       "maxBES_sF-S-sssCH",    "maxBES_sSH-S-sssCH",   "maxBES_ssS-S-sssCH",
       "maxBES_dssS-S-sssCH",  "maxBES_ddssS-S-sssCH", "maxBES_sCl-S-sssCH",
       "maxBES_sBr-S-sssCH",   "maxBES_sI-S-sssCH",    "maxBES_sSiH3-S-sssCH",
       "maxBES_ddC-D-ddC",     "maxBES_dssC-D-ddC",    "maxBES_dNH-D-ddC",
       "maxBES_dsN-D-ddC",     "maxBES_dO-D-ddC",      "maxBES_dS-D-ddC",
       "maxBES_dssS-D-ddC",    "maxBES_ddssS-D-ddC",   "maxBES_tsC-T-tsC",
       "maxBES_tsC-S-tsC",     "maxBES_aasC-S-tsC",    "maxBES_ssssC-S-tsC",
       "maxBES_sNH3-S-tsC",    "maxBES_sNH2-S-tsC",    "maxBES_ssNH2-S-tsC",
       "maxBES_ssNH-S-tsC",    "maxBES_tN-T-tsC",      "maxBES_sssNH-S-tsC",
       "maxBES_dsN-S-tsC",     "maxBES_sssN-S-tsC",    "maxBES_ddsN-S-tsC",
       "maxBES_ssssN-S-tsC",   "maxBES_sOH-S-tsC",     "maxBES_ssO-S-tsC",
       "maxBES_sF-S-tsC",      "maxBES_sSH-S-tsC",     "maxBES_ssS-S-tsC",
       "maxBES_dssS-S-tsC",    "maxBES_ddssS-S-tsC",   "maxBES_sCl-S-tsC",
       "maxBES_sBr-S-tsC",     "maxBES_sI-S-tsC",      "maxBES_sSiH3-S-tsC",
       "maxBES_dssC-D-dssC",   "maxBES_dssC-S-dssC",   "maxBES_aasC-S-dssC",
       "maxBES_ssssC-S-dssC",  "maxBES_sNH3-S-dssC",   "maxBES_sNH2-S-dssC",
       "maxBES_ssNH2-S-dssC",  "maxBES_dNH-D-dssC",    "maxBES_ssNH-S-dssC",
       "maxBES_sssNH-S-dssC",  "maxBES_dsN-D-dssC",    "maxBES_dsN-S-dssC",
       "maxBES_sssN-S-dssC",   "maxBES_ddsN-D-dssC",   "maxBES_sOH-S-dssC",
       "maxBES_dO-D-dssC",     "maxBES_ssO-S-dssC",    "maxBES_sF-D-dssC",
       "maxBES_sSH-S-dssC",    "maxBES_dS-D-dssC",     "maxBES_ssS-S-dssC",
       "maxBES_dssS-D-dssC",   "maxBES_dssS-S-dssC",   "maxBES_ddssS-D-dssC",
       "maxBES_ddssS-S-dssC",  "maxBES_sCl-S-dssC",    "maxBES_sBr-S-dssC",
       "maxBES_sI-S-dssC",     "maxBES_sSiH3-S-dssC",  "maxBES_aasC-A-aasC",
       "maxBES_aasC-S-aasC",   "maxBES_aaaC-A-aasC",   "maxBES_ssssC-S-aasC",
       "maxBES_sNH3-S-aasC",   "maxBES_sNH2-S-aasC",   "maxBES_ssNH2-S-aasC",
       "maxBES_ssNH-S-aasC",   "maxBES_dsN-S-aasC",    "maxBES_sssN-S-aasC",
       "maxBES_ddsN-S-aasC",   "maxBES_ssssN-S-aasC",  "maxBES_sOH-S-aasC",
       "maxBES_ssO-S-aasC",    "maxBES_aaO-A-aasC",    "maxBES_sF-S-aasC",
       "maxBES_sSH-S-aasC",    "maxBES_ssS-S-aasC",    "maxBES_aaS-A-aasC",
       "maxBES_dssS-S-aasC",   "maxBES_ddssS-S-aasC",  "maxBES_sCl-S-aasC",
       "maxBES_sBr-S-aasC",    "maxBES_sI-S-aasC",     "maxBES_sSiH3-S-aasC",
       "maxBES_aaaC-A-aaaC",   "maxBES_aaNH-A-aaaC",   "maxBES_aaN-A-aaaC",
       "maxBES_aasN-A-aaaC",   "maxBES_aaO-A-aaaC",    "maxBES_aaS-A-aaaC",
       "maxBES_ssssC-S-ssssC", "maxBES_sNH3-S-ssssC",  "maxBES_sNH2-S-ssssC",
       "maxBES_ssNH2-S-ssssC", "maxBES_ssNH-S-ssssC",  "maxBES_sssNH-S-ssssC",
       "maxBES_dsN-S-ssssC",   "maxBES_sssN-S-ssssC",  "maxBES_ddsN-S-ssssC",
       "maxBES_ssssN-S-ssssC", "maxBES_sOH-S-ssssC",   "maxBES_ssO-S-ssssC",
       "maxBES_sF-S-ssssC",    "maxBES_sSH-S-ssssC",   "maxBES_ssS-S-ssssC",
       "maxBES_dssS-S-ssssC",  "maxBES_ddssS-S-ssssC", "maxBES_sCl-S-ssssC",
       "maxBES_sBr-S-ssssC",   "maxBES_sI-S-ssssC",    "maxBES_sSiH3-S-ssssC",
       "maxBES_ssNH-S-sNH3",   "maxBES_dsN-S-sNH3",    "maxBES_sssN-S-sNH3",
       "maxBES_ssS-S-sNH3",    "maxBES_dssS-S-sNH3",   "maxBES_ddssS-S-sNH3",
       "maxBES_sNH2-S-sNH2",   "maxBES_ssNH-S-sNH2",   "maxBES_dsN-S-sNH2",
       "maxBES_dssS-S-sNH2",   "maxBES_ddssS-S-sNH2",  "maxBES_ssNH-S-ssNH2",
       "maxBES_dsN-S-ssNH2",   "maxBES_sssN-S-ssNH2",  "maxBES_ssS-S-ssNH2",
       "maxBES_dssS-S-ssNH2",  "maxBES_ddssS-S-ssNH2", "maxBES_dsN-D-dNH",
       "maxBES_dsN-S-dNH",     "maxBES_dssS-D-dNH",    "maxBES_dssS-S-dNH",
       "maxBES_ddssS-D-dNH",   "maxBES_ddssS-S-dNH",   "maxBES_ssNH-S-ssNH",
       "maxBES_dsN-S-ssNH",    "maxBES_dssS-S-ssNH",   "maxBES_ddssS-S-ssNH",
       "maxBES_aaNH-A-aaNH",   "maxBES_aaN-S-aaNH",    "maxBES_aaO-A-aaNH",
       "maxBES_aaS-A-aaNH",    "maxBES_dsN-S-sssNH",   "maxBES_sssN-S-sssNH",
       "maxBES_ssS-S-sssNH",   "maxBES_dssS-S-sssNH",  "maxBES_ddssS-S-sssNH",
       "maxBES_dsN-D-dsN",     "maxBES_dsN-S-dsN",     "maxBES_sssN-S-dsN",
       "maxBES_ddsN-S-dsN",    "maxBES_dO-D-dsN",      "maxBES_ssO-S-dsN",
       "maxBES_sF-S-dsN",      "maxBES_dS-D-dsN",      "maxBES_dssS-D-dsN",
       "maxBES_dssS-S-dsN",    "maxBES_ddssS-D-dsN",   "maxBES_ddssS-S-dsN",
       "maxBES_aaN-A-aaN",     "maxBES_aaO-A-aaN",     "maxBES_aaS-A-aaN",
       "maxBES_sssN-S-sssN",   "maxBES_ddsN-S-sssN",   "maxBES_sOH-S-sssN",
       "maxBES_ssO-S-sssN",    "maxBES_aaO-S-sssN",    "maxBES_dssS-S-sssN",
       "maxBES_ddssS-S-sssN",  "maxBES_ddsN-S-ddsN",   "maxBES_dO-D-ddsN",
       "maxBES_dO-S-aasN",     "maxBES_ssS-S-ssssN",   "maxBES_dssS-S-ssssN",
       "maxBES_ddssS-S-ssssN", "maxBES_sOH-S-sOH",     "maxBES_ssO-S-sOH",
       "maxBES_dssS-S-sOH",    "maxBES_ddssS-S-sOH",   "maxBES_dssS-D-dO",
       "maxBES_ddssS-D-dO",    "maxBES_sSiH3-S-ssO",   "maxBES_ssS-S-ssO",
       "maxBES_dssS-S-ssO",    "maxBES_ddssS-S-ssO",   "maxBES_sCl-S-ssO",
       "maxBES_sBr-S-ssO",     "maxBES_sI-S-ssO",      "maxBES_aaO-A-aaO",
       "maxBES_aaS-A-aaO",     "maxBES_sF-S-sF",       "maxBES_sSiH3-S-sF",
       "maxBES_ssS-S-sF",      "maxBES_dssS-S-sF",     "maxBES_ddssS-S-sF",
       "maxBES_sCl-S-sF",      "maxBES_sBr-S-sF",      "maxBES_sI-S-sF",
       "maxBES_sSiH3-S-sSiH3", "maxBES_sSH-S-sSiH3",   "maxBES_ssS-S-sSiH3",
       "maxBES_dssS-S-sSiH3",  "maxBES_ddssS-S-sSiH3", "maxBES_sCl-S-sSiH3",
       "maxBES_sBr-S-sSiH3",   "maxBES_sI-S-sSiH3",    "maxBES_sSH-S-sSH",
       "maxBES_ssS-S-sSH",     "maxBES_dssS-S-sSH",    "maxBES_ddssS-S-sSH",
       "maxBES_dssS-D-dS",     "maxBES_ddssS-D-dS",    "maxBES_ssS-S-ssS",
       "maxBES_dssS-S-ssS",    "maxBES_ddssS-S-ssS",   "maxBES_sCl-S-ssS",
       "maxBES_sBr-S-ssS",     "maxBES_sI-S-ssS",      "maxBES_dssS-S-dssS",
       "maxBES_ddssS-S-dssS",  "maxBES_sCl-S-dssS",    "maxBES_sBr-S-dssS",
       "maxBES_sI-S-dssS",     "maxBES_sCl-S-sCl",     "maxBES_sBr-S-sCl",
       "maxBES_sI-S-sCl",      "maxBES_sBr-S-sBr",     "maxBES_sI-S-sBr",
       "maxBES_sI-S-sI",       "maxBES_other"});
  // Abrahams (6)
  names.insert(names.end(), {"A", "B", "S", "E", "L", "V"});
  // ANMat (25)
  names.insert(names.end(),
               {"ANMat_S_TI1", "ANMat_S_TI2", "ANMat_S_TI3", "ANMat_S_TI4",
                "ANMat_S_TI5", "ANMat_V_TI1", "ANMat_V_TI2", "ANMat_V_TI3",
                "ANMat_V_TI4", "ANMat_V_TI5", "ANMat_Z_TI1", "ANMat_Z_TI2",
                "ANMat_Z_TI3", "ANMat_Z_TI4", "ANMat_Z_TI5", "ANMat_I_TI1",
                "ANMat_I_TI2", "ANMat_I_TI3", "ANMat_I_TI4", "ANMat_I_TI5",
                "ANMat_N_TI1", "ANMat_N_TI2", "ANMat_N_TI3", "ANMat_N_TI4",
                "ANMat_N_TI5"});
  // ASMat (20)
  names.insert(names.end(),
               {"ASMat_V_TI1", "ASMat_V_TI2", "ASMat_V_TI3", "ASMat_V_TI4",
                "ASMat_V_TI5", "ASMat_Z_TI1", "ASMat_Z_TI2", "ASMat_Z_TI3",
                "ASMat_Z_TI4", "ASMat_Z_TI5", "ASMat_I_TI1", "ASMat_I_TI2",
                "ASMat_I_TI3", "ASMat_I_TI4", "ASMat_I_TI5", "ASMat_N_TI1",
                "ASMat_N_TI2", "ASMat_N_TI3", "ASMat_N_TI4", "ASMat_N_TI5"});
  // AZMat (15)
  names.insert(names.end(),
               {"AZMat_V_TI1", "AZMat_V_TI2", "AZMat_V_TI3", "AZMat_V_TI4",
                "AZMat_V_TI5", "AZMat_S_TI1", "AZMat_S_TI2", "AZMat_S_TI3",
                "AZMat_S_TI4", "AZMat_S_TI5", "AZMat_N_TI1", "AZMat_N_TI2",
                "AZMat_N_TI3", "AZMat_N_TI4", "AZMat_N_TI5"});
  // DSMat (20)
  names.insert(names.end(),
               {"DSMat_V_TI1", "DSMat_V_TI2", "DSMat_V_TI3", "DSMat_V_TI4",
                "DSMat_V_TI5", "DSMat_I_TI1", "DSMat_I_TI2", "DSMat_I_TI3",
                "DSMat_I_TI4", "DSMat_I_TI5", "DSMat_N_TI1", "DSMat_N_TI2",
                "DSMat_N_TI3", "DSMat_N_TI4", "DSMat_N_TI5", "DSMat_Z_TI1",
                "DSMat_Z_TI2", "DSMat_Z_TI3", "DSMat_Z_TI4", "DSMat_Z_TI5"});
  // DN2Mat (20)
  names.insert(
      names.end(),
      {"DN2Mat_S_TI1", "DN2Mat_S_TI2", "DN2Mat_S_TI3", "DN2Mat_S_TI4",
       "DN2Mat_S_TI5", "DN2Mat_I_TI1", "DN2Mat_I_TI2", "DN2Mat_I_TI3",
       "DN2Mat_I_TI4", "DN2Mat_I_TI5", "DN2Mat_N_TI1", "DN2Mat_N_TI2",
       "DN2Mat_N_TI3", "DN2Mat_N_TI4", "DN2Mat_N_TI5", "DN2Mat_Z_TI1",
       "DN2Mat_Z_TI2", "DN2Mat_Z_TI3", "DN2Mat_Z_TI4", "DN2Mat_Z_TI5"});
  // Frags (215)
  names.insert(
      names.end(),
      {"Frag_1",   "Frag_2",   "Frag_3",   "Frag_4",   "Frag_5",   "Frag_6",
       "Frag_7",   "Frag_8",   "Frag_9",   "Frag_10",  "Frag_11",  "Frag_12",
       "Frag_13",  "Frag_14",  "Frag_15",  "Frag_16",  "Frag_17",  "Frag_18",
       "Frag_19",  "Frag_20",  "Frag_21",  "Frag_22",  "Frag_23",  "Frag_24",
       "Frag_25",  "Frag_26",  "Frag_27",  "Frag_28",  "Frag_29",  "Frag_30",
       "Frag_31",  "Frag_32",  "Frag_33",  "Frag_34",  "Frag_35",  "Frag_36",
       "Frag_37",  "Frag_38",  "Frag_39",  "Frag_40",  "Frag_41",  "Frag_42",
       "Frag_43",  "Frag_44",  "Frag_45",  "Frag_46",  "Frag_47",  "Frag_48",
       "Frag_49",  "Frag_50",  "Frag_51",  "Frag_52",  "Frag_53",  "Frag_54",
       "Frag_55",  "Frag_56",  "Frag_57",  "Frag_58",  "Frag_59",  "Frag_60",
       "Frag_61",  "Frag_62",  "Frag_63",  "Frag_64",  "Frag_65",  "Frag_66",
       "Frag_67",  "Frag_68",  "Frag_69",  "Frag_70",  "Frag_71",  "Frag_72",
       "Frag_73",  "Frag_74",  "Frag_75",  "Frag_76",  "Frag_77",  "Frag_78",
       "Frag_79",  "Frag_80",  "Frag_81",  "Frag_82",  "Frag_83",  "Frag_84",
       "Frag_85",  "Frag_86",  "Frag_87",  "Frag_88",  "Frag_89",  "Frag_90",
       "Frag_91",  "Frag_92",  "Frag_93",  "Frag_94",  "Frag_95",  "Frag_96",
       "Frag_97",  "Frag_98",  "Frag_99",  "Frag_100", "Frag_101", "Frag_102",
       "Frag_103", "Frag_104", "Frag_105", "Frag_106", "Frag_107", "Frag_108",
       "Frag_109", "Frag_110", "Frag_111", "Frag_112", "Frag_113", "Frag_114",
       "Frag_115", "Frag_116", "Frag_117", "Frag_118", "Frag_119", "Frag_120",
       "Frag_121", "Frag_122", "Frag_123", "Frag_124", "Frag_125", "Frag_126",
       "Frag_127", "Frag_128", "Frag_129", "Frag_130", "Frag_131", "Frag_132",
       "Frag_133", "Frag_134", "Frag_135", "Frag_136", "Frag_137", "Frag_138",
       "Frag_139", "Frag_140", "Frag_141", "Frag_142", "Frag_143", "Frag_144",
       "Frag_145", "Frag_146", "Frag_147", "Frag_148", "Frag_149", "Frag_150",
       "Frag_151", "Frag_152", "Frag_153", "Frag_154", "Frag_155", "Frag_156",
       "Frag_157", "Frag_158", "Frag_159", "Frag_160", "Frag_161", "Frag_162",
       "Frag_163", "Frag_164", "Frag_165", "Frag_166", "Frag_167", "Frag_168",
       "Frag_169", "Frag_170", "Frag_171", "Frag_172", "Frag_173", "Frag_174",
       "Frag_175", "Frag_176", "Frag_177", "Frag_178", "Frag_179", "Frag_180",
       "Frag_181", "Frag_182", "Frag_183", "Frag_184", "Frag_185", "Frag_186",
       "Frag_187", "Frag_188", "Frag_189", "Frag_190", "Frag_191", "Frag_192",
       "Frag_193", "Frag_194", "Frag_195", "Frag_196", "Frag_197", "Frag_198",
       "Frag_199", "Frag_200", "Frag_201", "Frag_202", "Frag_203", "Frag_204",
       "Frag_205", "Frag_206", "Frag_207", "Frag_208", "Frag_209", "Frag_210",
       "Frag_211", "Frag_212", "Frag_213", "Frag_214"});
  // AddFeatures (7)
  names.insert(names.end(),
               {"nBridgedBonds", "nHydroxylPrimary", "nHydroxylSecondary",
                "nHydroxylTertiary", "isPolyAcid", "isPolyAlcohol",
                "nEndocyclicSingleBonds"});

  return names;
}

unsigned int getNumOsmordredDescriptors() { return NUM_OSMORDRED; }

}  // namespace Osmordred
}  // namespace Descriptors
}  // namespace RDKit
