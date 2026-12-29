#pragma once

// The CPU and Metal drivers include their local IntegerMath.h and SumByLin.h first.
#include <boost/multiprecision/cpp_int.hpp>
#include <vector>

static inline bool htWideArithmeticEnabled(Int128 x, Int128 v) {
    static const Int128 kOneE23 = (Int128)1000000000000LL * (Int128)100000000000LL;
    // A custom split can also make the fourth-degree products in
    // SumByLin too large for signed 128-bit arithmetic.
    return x > kOneE23 || v >= 3611622602LL;
}

struct LFWorkItem {
    Int128 A, Ap, B, Bp, Delta;
    int flag;
    long a, b;
    long multiplier;  // 1 if A==B, 2 otherwise
};

// 1 <= B <= A <= v <= floor(sqrt(x)). The numerator can exceed 128
// bits, but the quotient is at most x/6. Divide before narrowing.
static inline long tileHalfWidth(Int128 A, Int128 B, Int128 x) {
    if (A <= UINT32_MAX)
        return icbrtLong((UInt128(A) * B * B * B) / (6 * x));

    using boost::multiprecision::uint256_t;
    const uint256_t numerator = uint256_t(A) * B * B * B;
    return icbrtLong(static_cast<Int128>(numerator / (6 * x)));
}

static inline void largeFreeTiles(Int128 x, Int128 v, long C, long D,
                                  std::vector<LFWorkItem>& dsumItems,
                                  std::vector<LFWorkItem>& bruteItems) {
    const long sqtv = isqrtLong((long)v);
    dsumItems.reserve(1024);

    Int128 Ap = v + 1;
    const Int128 end1 = iqrtLong(96 * x * C * C * C);
    while (Ap >= 2 * D && Ap >= end1) {
        Int128 Bp = Ap;
        const Int128 A = Ap - 2 * (Ap / (2 * D));
        const Int128 end2 = icbrtLong(48 * x * C * C * C / A);
        while (Bp >= 2 * D && Bp >= end2) {
            const Int128 B = Bp - 2 * (Bp / (2 * D));
            const long a = tileHalfWidth(A, A, x);
            const long b = tileHalfWidth(A, B, x);

            const Int128 Delta = (1 + sqtv / iMax(2 * a, 2 * b)) * iMax(2 * a, 2 * b);
            dsumItems.push_back({A, Ap, B, Bp, Delta, 1, a, b, (A == B ? 1 : 2)});
            Bp = B;
        }
        bruteItems.push_back({A, Ap, 1, Bp, (Int128)sqtv + 1, 0, 0, 0, 2});
        Ap = A;
    }
    bruteItems.push_back({1, Ap, 1, Ap, (Int128)sqtv + 1, 0, 0, 0, 1});
}
