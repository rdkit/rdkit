//
//  Copyright (C) 2002-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#ifndef RD_HCDRIVER_H
#define RD_HCDRIVER_H

#ifdef __cplusplus
#include <cstddef>
#include <cstdint>
#include <limits>
#include <RDGeneral/Invariant.h>

extern "C" {
#endif

int distdriver_(long int *n, long int *len, double *d__, long int *iopt,
                long int *ia, long int *ib, double *crit);

#ifdef __cplusplus
}

namespace RDKit {
namespace Murtagh {
template <typename IndexT = long int>
inline IndexT checkedPairCount(long int n) {
  PRECONDITION(n >= 0, "number of points must be non-negative");
  const auto un = static_cast<std::uint64_t>(n);
  const std::uint64_t pairs = un > 1 ? (un * (un - 1)) / 2 : 0;
  CHECK_INVARIANT(
      pairs <= static_cast<std::uint64_t>(std::numeric_limits<IndexT>::max()) &&
          pairs <= std::numeric_limits<std::size_t>::max() / sizeof(double),
      "number of points exceeds supported Murtagh f2c range");
  return static_cast<IndexT>(pairs);
}
}  // namespace Murtagh
}  // namespace RDKit
#endif

#endif
