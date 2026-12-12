#ifndef FUNI_STOCK_H
#define FUNI_STOCK_H

#include <stddef.h>
#include <stdint.h>

/* Supply three non-overlapping buffers of n integers. Each nonzero starts[i]
 * opens a new bar of that length at cuts[i]. Dimensions are mm. Returns the
 * cost in cents, -1 for invalid orders, or -2 for allocation failure. */
int64_t stock_optimize(const int32_t *pieces, size_t n, int32_t kerf,
                       int32_t price6, int32_t price12, int32_t *starts, int32_t *cuts);

#endif
