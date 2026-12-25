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
extern "C" {
#endif

int distdriver_(long int *n, long int *len, double *d__, long int *iopt,
                long int *ia, long int *ib, double *crit);

#ifdef __cplusplus
}
#endif

#endif
