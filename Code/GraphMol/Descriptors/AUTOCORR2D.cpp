//
//  Copyright (c) 2016, Guillaume GODIN.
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
//     * Neither the name of Institue of Cancer Research.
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
// Guillaume GODIN access the AutoCorrelation 2D descriptors names in Dragon TDB

#include <GraphMol/RDKitBase.h>

#include "AUTOCORR2D.h"
#include "MolData3Ddescriptors.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace RDKit {
namespace Descriptors {

namespace {

MolData3Ddescriptors moldata3D;

// Allow for accumulated roundoff near a half step (1e-11 in descriptor
// units). Round the magnitude so ties go away from zero for either sign.
double roundDescriptor(double value) {
  constexpr double scale = 1000.0;
  const double scaled = scale * value;
  const double x = std::abs(scaled);
  const double whole = std::floor(x);
  constexpr double tolerance = 1e-8;
  return std::copysign(whole + (x - whole >= 0.5 - tolerance), scaled) / scale;
}

// The unweighted topological distance matrix is symmetric and integral.
// Visit pairs in the original i,j order within each lag to preserve rounding.
template <typename Accumulate>
std::array<unsigned int, 8> accumulatePairs(const double *dist,
                                            unsigned int numAtoms,
                                            Accumulate accumulate) {
  std::array<unsigned int, 8> counts{};
  for (unsigned int i = 0; i < numAtoms; ++i) {
    const auto *row = dist + i * numAtoms;
    for (unsigned int j = i + 1; j < numAtoms; ++j) {
      const auto distance = row[j];
      if (distance >= 1 && distance <= counts.size()) {
        const auto k = static_cast<unsigned int>(distance) - 1;
        ++counts[k];
        accumulate(i, j, k);
      }
    }
  }
  return counts;
}

// this is the Broto-Moreau 2D descriptors (centered or not)
void get2DautocorrelationDesc(const double *dist, unsigned int numAtoms,
                              const ROMol &mol, std::vector<double> &res) {
  std::vector<double> wp = moldata3D.GetRelativePol(mol);
  std::vector<double> wm = moldata3D.GetRelativeMW(mol);
  std::vector<double> wv = moldata3D.GetRelativeVdW(mol);
  std::vector<double> wi = moldata3D.GetRelativeIonPol(mol);
  std::vector<double> we = moldata3D.GetRelativeENeg(mol);
  std::vector<double> ws = moldata3D.GetIState(mol);
  std::vector<double> w(6 * numAtoms, 0.0);
  std::vector<double> wmean(6, 0.0);

  for (unsigned int i = 0; i < numAtoms; i++) {
    w[0 * numAtoms + i] = wm[i];
    w[1 * numAtoms + i] = wv[i];
    w[2 * numAtoms + i] = we[i];
    w[3 * numAtoms + i] = wp[i];
    w[4 * numAtoms + i] = wi[i];
    w[5 * numAtoms + i] = ws[i];
  }

  for (unsigned int i = 0; i < numAtoms; i++) {
    for (unsigned int t = 0; t < 6; ++t) {
      wmean[t] += w[t * numAtoms + i] / (double)numAtoms;
    }
  }

  std::vector<double> squaresumdiff(6, 0.0);
  for (unsigned int i = 0; i < numAtoms; i++) {
    for (unsigned int t = 0; t < 6; ++t) {
      squaresumdiff[t] +=
          (w[t * numAtoms + i] - wmean[t]) * (w[t * numAtoms + i] - wmean[t]);
    }
  }

  std::array<double, 48> TDBmat{};
  std::array<double, 48> TDBmatC{};
  std::array<double, 48> TDBmatM{};
  std::array<double, 48> TDBmatG{};

  const auto counts = accumulatePairs(
      dist, numAtoms, [&](unsigned int i, unsigned int j, unsigned int k) {
        for (unsigned int t = 0; t < 6; ++t) {
          TDBmatM[t * 8 + k] += (w[t * numAtoms + i] - wmean[t]) *
                                (w[t * numAtoms + j] - wmean[t]);  // ATSC

          TDBmatG[t * 8 + k] += (w[t * numAtoms + i] - w[t * numAtoms + j]) *
                                (w[t * numAtoms + i] - w[t * numAtoms + j]);

          TDBmat[t * 8 + k] += w[t * numAtoms + i] * w[t * numAtoms + j];
          TDBmatC[t * 8 + k] += fabs(w[t * numAtoms + i] - wmean[t]) *
                                fabs(w[t * numAtoms + j] - wmean[t]);
        }
      });

  for (unsigned int k = 0; k < 8; ++k) {
    const auto maxkVertexPairs = counts[k];
    for (unsigned int t = 0; t < 6; ++t) {
      if (maxkVertexPairs > 0 && squaresumdiff[t] > 0) {
        TDBmat[t * 8 + k] = log1p(TDBmat[t * 8 + k]);
        TDBmatG[t * 8 + k] = TDBmatG[t * 8 + k] / squaresumdiff[t] /
                             maxkVertexPairs * (numAtoms - 1) / 2.0;
        TDBmatM[t * 8 + k] =
            TDBmatM[t * 8 + k] / squaresumdiff[t] / maxkVertexPairs * numAtoms;
      } else {
        TDBmat[t * 8 + k] = 0.0;
        TDBmatC[t * 8 + k] = 0.0;
        TDBmatM[t * 8 + k] = 0.0;
        TDBmatG[t * 8 + k] = 0.0;
      }
    }
  }

  // update the Output vector!
  for (unsigned int t = 0; t < 6; ++t) {
    for (unsigned int k = 0; k < 8; ++k) {
      res[t * 8 + k] = roundDescriptor(TDBmat[k + t * 8]);
      res[t * 8 + k + 48] = roundDescriptor(TDBmatC[k + t * 8]);
      res[t * 8 + k + 96] = roundDescriptor(TDBmatM[k + t * 8]);
      res[t * 8 + k + 144] = roundDescriptor(TDBmatG[k + t * 8]);
    }
  }

  wp.clear();
  wm.clear();
  wv.clear();
  wi.clear();
  we.clear();
  ws.clear();
  w.clear();
  wmean.clear();
}

// this is the Broto-Moreau 2D descriptors (centered or not)
void get2DautocorrelationDescCustom(const double *dist, unsigned int numAtoms,
                                    const ROMol &mol, std::vector<double> &res,
                                    const std::string &customAtomPropName) {
  std::vector<double> wc = moldata3D.GetCustomAtomProp(mol, customAtomPropName);
  double wmean = 0.0;

  for (unsigned int i = 0; i < numAtoms; i++) {
    wmean += wc[i] / (double)numAtoms;
  }

  double squaresumdiff = 0.0;
  for (unsigned int i = 0; i < numAtoms; i++) {
    squaresumdiff += (wc[i] - wmean) * (wc[i] - wmean);
  }
  // wmean is rounded, so the sum can be nonzero for a constant property
  if (std::all_of(wc.begin(), wc.end(),
                  [&wc](double val) { return val == wc[0]; })) {
    squaresumdiff = 0.0;
  }

  std::array<double, 8> TDBmat{};
  std::array<double, 8> TDBmatC{};
  std::array<double, 8> TDBmatM{};
  std::array<double, 8> TDBmatG{};

  const auto counts = accumulatePairs(
      dist, numAtoms, [&](unsigned int i, unsigned int j, unsigned int k) {
        TDBmatM[k] += (wc[i] - wmean) * (wc[j] - wmean);
        TDBmatG[k] += (wc[i] - wc[j]) * (wc[i] - wc[j]);
        TDBmat[k] += wc[i] * wc[j];
        TDBmatC[k] += fabs(wc[i] - wmean) * fabs(wc[j] - wmean);
      });

  for (unsigned int k = 0; k < 8; ++k) {
    const auto maxkVertexPairs = counts[k];
    if (!maxkVertexPairs) {
      continue;
    }
    TDBmat[k] = log1p(TDBmat[k]);
    if (squaresumdiff != 0.0) {
      TDBmatG[k] = TDBmatG[k] / squaresumdiff / maxkVertexPairs *
                   (numAtoms - 1) / 2.0;
      TDBmatM[k] = TDBmatM[k] / squaresumdiff / maxkVertexPairs * numAtoms;
    } else {
      TDBmatG[k] = 0.0;
      TDBmatM[k] = 0.0;
    }
  }

  // update the Output vector!
  for (unsigned int k = 0; k < 8; ++k) {
    res[k] = roundDescriptor(TDBmat[k]);
    res[k + 8] = roundDescriptor(TDBmatC[k]);
    res[k + 16] = roundDescriptor(TDBmatM[k]);
    res[k + 24] = roundDescriptor(TDBmatG[k]);
  }
}

void Get2Dauto(const double *dist, unsigned int numAtoms, const ROMol &mol,
               std::vector<double> &res) {
  get2DautocorrelationDesc(dist, numAtoms, mol, res);
}
void Get2Dautoone(const double *dist, unsigned int numAtoms, const ROMol &mol,
                  std::vector<double> &res,
                  const std::string &customAtomPropName) {
  get2DautocorrelationDescCustom(dist, numAtoms, mol, res, customAtomPropName);
}
}  // end of anonymous namespace

void AUTOCORR2D(const ROMol &mol, std::vector<double> &result,
                const std::string &customAtomPropName) {
  unsigned int numAtoms = mol.getNumAtoms();
  double *dist = MolOps::getDistanceMat(mol, false);  // topological matrix
  if (!customAtomPropName.empty()) {
    result.clear();
    result.resize(32);
    Get2Dautoone(dist, numAtoms, mol, result, customAtomPropName);
  } else {
    result.clear();
    result.resize(192);
    Get2Dauto(dist, numAtoms, mol, result);
  }
}
}  // namespace Descriptors
}  // namespace RDKit
