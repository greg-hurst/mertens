# Segmented Mertens & Mobius Sieve

A high-performance segmented sieve of the Mobius function $\mu(k)$ and the Mertens function $M(n) = \sum_{k=1}^{n} \mu(k)$, using SIMD intrinsics (ARM NEON, SSE2, AVX2, AVX-512, SVE2) and OpenMP parallelism.

The ordinary Mobius sieve uses the following processing tiers:

1. **Stencil primes** $p \le 11$ use a pre-sieved pattern of period $13860 = \text{lcm}(4, 9, 5, 7, 11)$.
2. **Small primes** $13 \le p \le 353$ use hardcoded constant-stride loops.
3. **M1 medium primes** $359 \le p \le 32000$ use constant-prime tables and a four-stream M1 walk.
4. **Tiled medium primes** above 32000 are sieved directly in wider tiles.
5. **Large primes** use a circular bucket scheduler. `BUCKET_SIEVE=0` falls back to tiled direct iteration.

The exact handoff from tiled medium to large primes depends on the finalization path and its direct-sieve cutoff. See [Performance & technical details](PERFORMANCE.md) for the current defaults.

The Mertens sieve wraps the Mobius sieve and adds a parallel prefix sum. For a segment beginning at $L$, let $i=x-L$. With the default stride, $M(x) = \text{coarse}[\lfloor i / 256\rfloor] + \text{residual}[i]$. Reducing `SIEVE_STRIDE_LOG` from 8 to 7 doubles the coarse array size and guarantees that the residuals fit in a signed byte. The [odd-only sieves](#odd-only-sieves) store only odd arguments and have a separate residual bound.

## Platform

Cross-platform. The SIMD finalization step auto-detects the best available instruction set at compile time (AVX-512 > AVX2 > SSE2 on x86, SVE2 > NEON on ARM), falling back to a scalar path when no SIMD is available. On x86 the Makefile also enables the division-free quotient path by default (`DIVISION_FREE`), since hardware division is slower there. Developed and tuned on Apple Silicon; Linux builds with the same `make`, and Windows works through WSL (see the top-level README).

## Dependencies

- **C++17 compiler** (clang++ or g++)
- **OpenMP** — macOS: `brew install libomp`; Linux / WSL: comes with g++ (`sudo apt install build-essential`)

## Building

Run these commands from `sieve/`.

```
make                  # build all demos
make check            # run the two odd-only validation programs
make BUCKET_SIEVE=0   # build without the large-prime bucket scheduler
make NARROW_ENTRY=0   # use wide bucket entries
make clean            # remove build artifacts
```

Binaries are placed in `build/`. From the repository root, use `make sieve` and `make check-sieve`. See [Build flags](COMPILE_FLAGS.md) for the available options.

## API

Both the Mobius and Mertens sieves offer three levels of abstraction, from simplest to most control.

The examples use `UInt64` for the endpoint `N`. Link `SegmentedMobiusSieve.cpp` for the ordinary sieves and `SegmentedOddMobiusSieve.cpp` for the odd-only sieves.

All of the low-level performance work lives in the core classes — they are what `MertensHurst` and the record computations use directly. The extra functions and iterators are convenience wrappers over the cores. They are still fast (the iteration itself measures about 1% over a raw core loop), but for maximum speed use a core class and read results in place through the zero-copy accessors instead of the copy-out methods, which cost a full extra pass over each segment.

### Mobius sieve

#### MobiusSieveValues

For one-off computations where you just want all $\mu$ values.

```cpp
#include "SegmentedMobiusSieve.h"

// Compute mu(1), mu(2), ..., mu(N) — returns a vector of size N
std::vector<Int8> mu = MobiusSieveValues(1000000);
// mu[0] = mu(1) = 1, mu[1] = mu(2) = -1, ..., mu[3] = mu(4) = 0

// Optional second argument sets the internal segment size
std::vector<Int8> mu2 = MobiusSieveValues(1000000000, 110880000);
```

#### SegmentedMobiusSieve (iterator)

An iterator for streaming through segments. Construct with any segment size, then call `next()` to advance. Handles prime generation internally. Useful when you need $\mu$ values in order but don't want to hold the entire range in memory.

```cpp
#include "SegmentedMobiusSieve.h"

SegmentedMobiusSieve sieve(10000000);  // 10M per segment

auto [nlo, nhi] = sieve.nextSegment();  // bounds the next next() call will sieve

while (sieve.next()) {
    // Point lookup
    UInt64 k = std::min(N, sieve.hi());
    Int8 muK = sieve.getMobius(k);

    // Zero-copy pointer to the segment's values (preferred in hot loops)
    const Int8* mu = sieve.getSegmentData();
    // mu[0] = mu(sieve.lo()), mu[1] = mu(sieve.lo()+1), ...

    // Or get an owned copy as a flat Int8 vector — costs a full
    // pass over the segment
    std::vector<Int8> vals;
    sieve.getSegmentValues(vals);

    if (sieve.hi() >= N) break;
}
```

#### SegmentedMobiusSieveCore (manual control)

Full manual control. You manage primes, buffers, and segment iteration yourself. Arbitrary intervals are supported — no alignment constraints.

```cpp
#include "SegmentedMobiusSieve.h"

UInt64 lo = 100, hi = 200000;

SegmentedMobiusSieveCore sieve(hi - lo + 1);
auto primes = SegmentedMobiusSieveCore::primesUpTo(
    std::max(360u, (UInt32)std::ceil(std::sqrt((double)hi))));

sieve.sieve(lo, hi, primes);

UInt64 k = 120;
Int8 muK = sieve[k - lo];    // mu(k) for k in [lo, hi]
```

### Mertens sieve

#### MertensSieve / MertensSieveValues

For one-off computations where you just want the answer.

```cpp
#include "SegmentedMertensSieve.h"

// Compute M(N) — returns a single value
Int32 m = MertensSieve(1000000);    // m = 212

// Compute M(1), M(2), ..., M(N) — returns a vector of size N
std::vector<Int32> M = MertensSieveValues(1000000);
// M[0] = M(1) = 1, M[1] = M(2) = 0, ..., M[999999] = M(10^6) = 212
```

#### SegmentedMertensSieve (iterator)

An iterator for streaming through segments. Construct with any segment size, then call `next()` to advance. Handles prime generation internally.

The iterator is templated on `MertensStorage`:
- `Compressed` (default): coarse + Int8 residual. Best for point lookups.
- `Direct`: full Int32 array. Best when you need all values.

```cpp
#include "SegmentedMertensSieve.h"

// Compressed mode (default) — good for point lookups
SegmentedMertensSieve sieve(10000000);

auto [nlo, nhi] = sieve.nextSegment();  // bounds the next next() call will sieve

while (sieve.next()) {
    UInt64 pos = std::min(N, sieve.hi());
    Int32 m = sieve.getMertens(pos);

    // Zero-copy pointers to the compressed representation:
    // M(pos) = C[i >> STRIDE_LOG] + R[i] with i = pos - sieve.lo()
    const Int32* C = sieve.getCoarseData();
    const Int8*  R = sieve.getResidualData();

    if (sieve.hi() >= N) break;
}

// Direct mode — good for bulk value retrieval
SegmentedMertensSieveT<MertensStorage::Direct> sieve2(10000000);

while (sieve2.next()) {
    const Int32* data = sieve2.getSegmentData();  // zero-copy access
    // data[0] = M(sieve2.lo()), data[1] = M(sieve2.lo()+1), ...
    if (sieve2.hi() >= N) break;
}
```

#### SegmentedMertensSieveCore (manual control)

Full manual control. You manage primes, buffers, and segment iteration yourself. Arbitrary intervals and segment sizes are supported. This is what `MertensHurst` uses internally.

```cpp
#include "SegmentedMertensSieve.h"

UInt64 segSize = 10000000;

UInt32 sqrtN = (UInt32)std::ceil(std::sqrt((double)N));
auto primes = SegmentedMobiusSieveCore::primesUpTo(std::max(360u, sqrtN));

// Compressed mode (default) — point lookups via getMertens
SegmentedMertensSieveCore sieve(segSize);
UInt64 numIntervals =
    (segSize + SegmentedMertensSieveCore::STRIDE - 1)
    >> SegmentedMertensSieveCore::STRIDE_LOG;
std::vector<Int64> M(numIntervals);
Int64 MPrev = 0;

for (UInt64 slo = 1; slo <= N; slo += segSize) {
    UInt64 shi = std::min(slo + segSize - 1, N);
    sieve.sieveInPlace(slo, shi, MPrev, M.data(), primes);
    MPrev = sieve.getMertens(M.data(), shi);
}

// Direct mode — full M values, no compression overhead
SegmentedMertensSieveCoreT<MertensStorage::Direct> sieveDirect(segSize);
std::vector<Int32> Mfull(segSize);
Int32 MPrev2 = 0;

for (UInt64 slo = 1; slo <= N; slo += segSize) {
    UInt64 shi = std::min(slo + segSize - 1, N);
    sieveDirect.sieveInPlace(slo, shi, MPrev2, Mfull.data(), primes);
    // Mfull[k] = M(slo + k) for k in [0, shi - slo]
    MPrev2 = sieveDirect.getMertens(Mfull.data(), shi);
}
```

Compressed mode has two sieve methods:
- `sieve()` — separate residual buffer (preserves $\mu$ data)
- `sieveInPlace()` — residual aliases the $\mu$ buffer (saves memory)

Both use OpenMP internally. Calls to the same compressed prefix routine
share temporary arrays, so avoid calling it concurrently from separate threads.

### Odd-only sieves

`SegmentedOddMobiusSieveCore` and `SegmentedOddMertensSieveCore` are native
packed sieves for odd arguments. They do not run the full sieve and filter its
output. Their standalone public bounds and capacities remain in original
integer coordinates. MertensHurst translates its stored-entry cap into twice
that original-coordinate span for packed odd Loop 2 segments. For inclusive
`[lo, hi]`,

```text
firstOdd = first odd integer >= lo
data[i]  = mu(firstOdd + 2*i)
```

The narrow odd-sieve bucket scheduler sizes its power-of-two ring for the
primes scheduled in each worker interval. `SIEVE_ODD_ACTIVE_RING=0` retains
the full `LP_SIZE` ring; range checks use `LP_SIZE` in either build. Phase
tags omit hits whose odd cofactor is divisible by 9, since those values are
already squareful. Each worker uses the plain entry format if a prime or
its double jump would exceed the tagged format's bounds.

The odd Mertens core computes
$M_2(x)=\sum_{k\le x,\ k\text{ odd}}\mu(k)$ and explicitly supports the
constant step across even coordinates: $M_2(2k)=M_2(2k-1)$. Its compressed
form uses one coarse value per 256 packed odd entries plus one signed byte per
entry. The coarse base is the minimum prefix sum in the block plus 128,
which guarantees that every residual fits in `Int8` even at stride 256.
To obtain the ordinary Mertens function, use
$M(x)=M_2(x)-M_2(\lfloor x/2\rfloor)$.

```cpp
#include "SegmentedOddMertensSieve.h"

UInt64 span = 10000000;
SegmentedOddMertensSieve sieve(span);

while (sieve.next()) {
    Int32 oddM = sieve.getOddMertens(std::min(N, sieve.hi()));
    const Int32* coarse = sieve.getCoarseData();
    const Int8* residual = sieve.getResidualData();
    if (sieve.hi() >= N) break;
}
```

`OddMertensSieve(N)` returns $M_2(N)$. `OddMertensSieveValues(N)` returns
the $\lceil N/2\rceil$ values at $1,3,5,\ldots$ in order. Both accept an
optional segment span in the original coordinates.

The low-level `GET_ODD_MERTENS` macro mirrors `GET_M` for hot point lookups.
`GET_ODD_MERTENS_IN_RANGE` omits the lower-bound branch when the caller proves
that the query is at or above the segment's first packed odd value.

## Demos

Supply positive integers in decimal notation, e.g. `1000000000`.
The optional `seg` defaults to 13,860,000 integers.

```
build/demo_mobius_values <N> [seg]       # first 20 mu values and, for N > 20, M(N)
build/demo_mobius_segmented <N> [seg]    # SegmentedMobiusSieve iterator
build/demo_mobius_core <N> [seg]         # SegmentedMobiusSieveCore manual loop
build/demo_mertens_value <N>             # MertensSieve(N) — just prints M(N)
build/demo_mertens_values <N>            # MertensSieveValues(N) — prints M(1)..M(20) and M(N)
build/demo_mertens_segmented <N> [seg]   # SegmentedMertensSieve iterator
build/demo_mertens_core <N> [seg]        # SegmentedMertensSieveCore manual loop
build/demo_odd_mobius_core [--validate]  # check packed odd mu against the ordinary sieve
build/demo_odd_mobius_core --benchmark <lo> <length> [segment_span] [repetitions]
build/demo_odd_mobius_core --all <lo> <length> [segment_span] [repetitions]
build/demo_odd_mertens_core              # odd-prefix identity/carry validation
```

The odd Mobius benchmark compares both sieves over the same interval.
`--all` runs validation first. For a small trial use
`build/demo_odd_mobius_core --benchmark 1 1000000 1000000 2`. The default span is
two billion integers, so specify a smaller span to reduce memory use.

The separate benchmarks are built with `make build/bench_mobius_regimes`
and `make build/bench_prefix`.

```
$ ./build/demo_mobius_values 20
MobiusSieveValues: N = 20, segment = 13860000
mu(1) = 1
mu(2) = -1
mu(3) = -1
mu(4) = 0
...
mu(20) = 0

$ ./build/demo_mertens_value 1000000
MertensSieve: N = 1000000
M(1000000) = 212

$ ./build/demo_mertens_values 20
MertensSieveValues: N = 20
M(1) = 1
M(2) = 0
M(3) = -1
...
M(20) = -3
```

## Range limits

With default settings, the bucket scheduler limits the sieve endpoint to about $2.05 \times 10^{17}$. With `BUCKET_SIEVE=0` and `DIVISION_FREE=1`, the endpoint must stay below $2^{60}-2^{32}$. The encoding and prime storage limits below apply in either case. See [PERFORMANCE.md](PERFORMANCE.md) for details.

- **Log-prime encoding** — the uniform ceil-log2 scheme is collision-free; the only cap is the 7-bit field overflowing, at $N < 2^{64} \approx 1.8 \times 10^{19}$ (§5)
- **Bucket scheduler** — `LP_SIZE = 512` limits range to $\sim 2.05 \times 10^{17}$ (§6)
- **UInt32 primes** — caps sieve endpoint at $\sim 1.8 \times 10^{19}$ (§7)
- **Division-free quotient cache** — requires the endpoint below $2^{60}-2^{32}$ (§10)
- **Ordinary compressed Mertens values** — the bound at stride 256 is heuristic. Stride 128 guarantees that every residual fits (§8).
- **Odd compressed Mertens values** — the shifted coarse base guarantees that every residual fits at stride 256 (§11).

The byte bounds concern residuals only. The prefix sums and coarse bases must also fit their storage type. The iterators and convenience functions use `Int32`. The cores accept wider arrays.

## Files

```
types.h                    Type aliases (Int128, Int64, Int8, etc.)
simd_defs.h                SIMD platform detection (NEON/SSE/AVX2/AVX-512/SVE2)
SegmentedMobiusSieve.h     Mobius sieve: core class, iterator, and MobiusSieveValues
SegmentedMobiusSieve.cpp   Mobius sieve implementation (SIMD finalization, bucket scheduler)
SegmentedMertensSieve.h    Mertens sieve: core class, iterator, standalone functions, and GET_M macro
SegmentedOddMobiusSieve.h  Native packed odd-only Mobius sieve core
SegmentedOddMobiusSieve.cpp Odd-only SIMD finalization and bucket scheduler
SegmentedOddMertensSieve.h Odd-prefix core, iterator, wrappers, and hot lookup
stencil_data.h             Precomputed 13860-element stencil array
QuotientCache.h            Quotients by precomputed multipliers
build.mk                   Compiler selection and common build rules
demo/                      Demo programs (one per API tier, for both Mobius and Mertens)
PERFORMANCE.md             Runtime, memory layout, and range constraint analysis
```
