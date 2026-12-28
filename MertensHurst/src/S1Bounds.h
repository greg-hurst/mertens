#pragma once

#include "types.h"
#include <algorithm>

// L1 <= floor(y/j) <= L2 and j <= last. The quotients can exceed
// 64 bits in the first segment, even when every relevant j fits.
template <typename T>
inline bool s1Interval(T y, UInt64 L1, UInt64 L2, UInt64 last,
                       UInt64& lo, UInt64& hi) {
    const T before = y / (L2 + 1);
    if (before >= last)
        return false;
    lo = UInt64(before) + 1;
    hi = UInt64(std::min<T>(y / L1, last));
    return lo <= hi;
}
