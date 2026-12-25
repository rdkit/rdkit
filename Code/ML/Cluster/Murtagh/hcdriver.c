/* hcdriver.f -- translated by f2c (version 20020208).

   hand-modified by gL, but it's still ugly as sin

*/
#include <stdlib.h>

#include "f2c.h"
#include "HcDriver.h"

extern int hc_(integer *n, integer *len, integer *iopt, integer *ia,
               integer *ib, doublereal *crit, doublereal *membr, integer *nn,
               doublereal *disnn, logical *flag__, doublereal *diss);

int distdriver_(integer *n, integer *len, doublereal *d__, integer *iopt,
                integer *ia, integer *ib, doublereal *crit) {
  static logical *flag__;
  static doublereal *membr, *disnn;
  static integer *nn;
  size_t count;
  if (*n <= 1) {
    return 0;
  }
  count = (size_t)(*n);
  flag__ = (logical *)malloc(count * sizeof(logical));
  membr = (doublereal *)malloc(count * sizeof(doublereal));
  disnn = (doublereal *)malloc(count * sizeof(doublereal));
  nn = (integer *)malloc(count * sizeof(integer));
  if (!flag__ || !membr || !disnn || !nn) {
    free(membr);
    free(nn);
    free(disnn);
    free(flag__);
    return -1;
  }

  /* Parameter adjustments */
  --crit;
  --ib;
  --ia;
  --d__;

  /* Function Body */
  hc_(n, len, iopt, &ia[1], &ib[1], &crit[1], membr, nn, disnn, flag__,
      &d__[1]);

  free(membr);
  free(nn);
  free(disnn);
  free(flag__);
  return 0;
} /* distdriver_ */
