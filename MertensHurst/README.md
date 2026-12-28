# MertensHurst

A high-performance implementation of the Mertens function $M(n) = \sum_{k=1}^{n} \mu(k)$, using the classical $O(n^{2/3+\varepsilon})$ combinatorial algorithm ([Hurst 2026](https://arxiv.org/abs/2607.07566)). The $Q=210$ run gave $M(10^{26})=-925\,371\,845\,319$. The parity-reduced and $Q=210$ computations agreed at $10^{24}$ and $10^{25}$.

## Platform

Developed and tuned on Apple Silicon; also builds and runs on x86-64 (the paper's cross-machine comparisons used a 28-core Xeon W). SIMD kernels are auto-selected at compile time: NEON/SVE2 on ARM, SSE2/AVX2/AVX-512 on x86.

For 64-bit quotients the Makefile defaults to direct division on Apple Silicon and division-free methods on x86-64. Wide numerators can also use the quotient stepper. See [COMPILE_FLAGS.md](COMPILE_FLAGS.md).

Linux builds with the same `make`. On Windows use WSL (see the top-level README).

## Dependencies

- **C++17 compiler** (clang++ or g++)
- **OpenMP** — macOS: `brew install libomp`; Linux / WSL: comes with g++ (`sudo apt install build-essential`)

## Building

From this directory, `make` builds `build/mertens`. From the repository root,
use `make hurst` with the same options. Changing options rebuilds the binary
automatically.

```bash
make                                  # Q=210, common splits, odd-only Loop 2
make S1_LADDER=0                      # omit the reductions by 11 and 13
make LOOP2_SIEVE_P=1                  # use the ordinary sieve in Loop 2
make Q=30                             # common splits, ordinary sieve
make Q=6                              # common splits, ordinary sieve
make COMMON_SPLIT=0 Q=6               # individual splits
make COMMON_SPLIT=0 Q=2 FULL_RECOVERY=1
```

With individual splits, `FULL_RECOVERY=1` enables back substitution. The
executable still prints only $M(n)$. To keep the default binary alongside
a comparison, `make q2` and `make p1` produce `build/mertens_q2` and
`build/mertens_p1`, respectively. See [COMPILE_FLAGS.md](COMPILE_FLAGS.md)
for the supported combinations.

The default build tests the common split for $Q=6$, then 30, then 210. If a test fails, the entire run uses the last applicable reduction. If the first test fails, the code retains the truncated $Q=6$ groups. Use `-p` to see which reduction ran.

To use the parity reduction and back substitution of Appendix C with the parameters used at $10^{24}$ and $10^{25}$, for example,

```bash
make q2 FULL_RECOVERY=1
./build/mertens_q2 1e12 --u-factor 0.75 --nu-ratio 1.5 -p
```

By default the $Q=210$ build also groups eligible $S_1$ rows through 11 and 13.
It uses $Q=2310$ and $Q=30030$ parent kernels with exact $Q=210$ seams, while
using separate dynamic chunks for Int32 S1 rows. Loop 2 stays native;
wide Loop-1 roots use only the profitable factor-11 pairing. Two membership
masks and two monotone child maps are temporary and released before Loop 2
(about 249 MB at $10^{25}$). The Q=210 coefficient table occupies about
1.35 MiB and is also released before Loop 2.

With `LOOP2_SIEVE_P=1`, Loop 2 uses the ordinary Mertens sums.
With `LOOP2_SIEVE_P=2`, it uses the identity

$$M(x)=M_2(x)-M_2(\lfloor x/2\rfloor),\qquad
M_2(x)=\sum_{\substack{k\le x\\k\text{ odd}}}\mu(k),$$

and stores $M_2$ at consecutive odd integers. The two signed terms are
applied at their respective segment visits to the same existing S1 row and
accumulator. If $T$ is the first integer after Loop 1, the ordinary sieve continues
through $\min(u,2T-1)$. For $2T\le u$ the odd sieve restarts at $T$, so
both arguments in the identity are available.
The bridge uses smaller temporary chunks to limit its memory cost, and its
buffers are released before the full-size odd allocation. Freed pages may
remain resident. The main odd phase still consumes
the full stored-entry budget. A P2 binary whose runtime Q210 guard fails uses
the full-$M$ backend with the configured P2 parameters.

The selector also chooses the tuned default parameters. Explicit `--u`,
`--u-factor`, and `--nu-ratio` values still override them.

| `LOOP2_SIEVE_P` | Default `nuRatio` | Default u-factor |
|---:|---:|---|
| 1 | 0.90 | $\operatorname{clamp}(0.55-0.025(\log_{10}n-16),0.30,0.55)$ |
| 2 | 0.95 | $\operatorname{clamp}(0.70-0.025(\log_{10}n-18),0.30,0.70)$ |

Int16 sieving retains its small segments. Int32 segments grow as the number
of denominator visits per row falls: at segment start $L$, their active size
is approximately $\max(B_{16},2L^2/u)$, capped at four times the natural
segment heuristic and aligned to the stencil. Int32 S1 uses dynamic chunks
of eight rows; compact S2 tasks remain at most $B_{16}$ entries. This reduces
repeated worklist scans without enlarging the dense early segments. The
Int32 buffers are released before the bridge or Loop 2 allocation.

Fixed-parameter measurements on the 32-thread M3 Ultra (`nuRatio=0.9`,
`u-factor=0.5`, segment cap $4\times10^{11}$) gave:

| Input | Full-M total | Odd total | Speedup | Peak RSS change |
|---:|---:|---:|---:|---:|
| $10^{16}$ | 1.0084 s | 0.8814 s | 1.144x | about +22% |
| $10^{19}$ | 89.2612 s | 77.5044 s | 1.152x | +23.1% |

The $10^{16}$ times are medians of 12 alternating runs per binary; the
$10^{19}$ row uses isolated representative runs. At $10^{19}$, Loop-2 sieve
time fell from 29.4047 s to 16.6669 s. The second signed S1 visit added 1.0804
s, only 8.5% of the 12.7378 s sieve saving. The odd path uses the same primary
byte-entry budget as the full path; its additional prefix metadata explains
the measured RSS increase.

To bound the ordinary sieve's compressed residuals by construction, use
`make EXTRA_CXXFLAGS=-DSIEVE_STRIDE_LOG=7`. This halves the stride from
256 to 128. The odd-only sieve retains its own stride of 256.

Loop 0 groups every eligible factor-13 root; Loop 1 does so only when the
root argument is at most $10^{18}$, leaving wider roots as two factor-11
pairs. Within a full quartet, the hierarchical seam is selected only when
the duplicated Q=210 interval
$(\lfloor\kappa/143\rfloor,\lfloor\kappa_{13}/11\rfloor]$ contains a
coprime-to-210 denominator in the current sieve segment. Otherwise the
algebraically equivalent independent-Q210 seams avoid unnecessary traversal.

### Checking a build

```bash
make check       # build with validation and check M(10^9) and M(10^12)
make validate    # build/mertens_validate
make sanitize    # build/mertens_sanitize with AddressSanitizer and UBSan
```

The last two commands only build the executables. For example,
`./build/mertens_validate 1e12 -p` checks the default reductions and
compares the odd-only updates with the ordinary sieve.

### Division-free mode

The Makefile auto-detects the CPU architecture and selects a default for 64-bit quotients.

- **ARM** (`DIVISION_FREE=0`, default on Apple Silicon): uses fast hardware division directly.
- **x86_64** (`DIVISION_FREE=1`, default on x86): uses division-free methods (Granlund-Montgomery quotient cache + quotient predictor) to avoid expensive hardware `div` instructions in hot loops.

To override the auto-detected default:

```
make DIVISION_FREE=1   # force division-free quotient methods
make DIVISION_FREE=0   # direct division for 64-bit quotients
make BUCKET_SIEVE=0    # disable the large-prime bucket scheduler
```

Both choices affect performance and the [maximum sieve endpoint](INPUT_BOUNDS.md).

## Usage

```
./build/mertens <n> [options]
```

Here `n` is an integer in $[10^8,10^{26}]$, in decimal or scientific notation (`1e22`, `2.5e21`). The initial split must exceed one stencil period of 13,860. The first inputs with the default split ratios are 212,897,281 for P2 and 237,221,604 for P1.

- Run `./build/mertens` without arguments to list the options.
- `--profile` (or `-p`) reports the active algorithm, parameters, fallbacks and timings. Unordered $S_2$ is included in the $S_2$ total. Percentages use the phase total. The final result line reports elapsed time including setup.
- `--segment-cap <len>`: cap on stored sieve entries in the large-segment phase (default: 12000000000, about 12 GB — plus compressed-prefix state). The full sieve stores one entry per integer; the packed odd Loop 2 sieve stores one entry per odd integer and therefore covers roughly twice the integer span at the same cap. Larger caps mean fewer sieve passes but more memory; the value is rounded up to a multiple of the stencil period (13860). Raise it for very large inputs (the $10^{26}$ run used $4 \times 10^{11}$) if you have the RAM; budget the full memory model in `INPUT_BOUNDS.md` before a $10^{26}$ run.
- `--loop01-int32-segment-size <len>`: use a fixed Int32 Loop 0/1 segment size. The default `0` selects adaptive sizing. A positive value is rounded up to stencil alignment and clamped to the actual Int32 span; the final segment can be shorter. This does not change the Loop 2 cap.
- `--s1-int32-chunk <rows>`: dynamic scheduling chunk for Int32 outer-Q6-family S1 rows (default: `8`, valid range: `1` through `INT_MAX`). Int16 and Loop 2 scheduling are unchanged.
- `--u <value>`: set the sieve truncation point $u$ directly, bypassing the default formula. Must satisfy $0 < u < n$. Hard caps are enforced at runtime per build: $u \le 2.05 \times 10^{17}$ with the bucket scheduler (the default), and $u \lesssim 1.8 \times 10^{19}$ always (UInt32 primes / byte encoding). On `DIVISION_FREE=1` builds also keep $u < 2^{60} - 2^{32}$ (see `INPUT_BOUNDS.md` Sections 3–6). Larger $u$ shifts work from S1/S2 summation into sieving; smaller $u$ does the opposite.
- `--u-factor <value>`: override the scaling factor in the $u$ formula: $u = \lceil \text{factor} \cdot (n / \ln \ln n)^{2/3} \rceil$. Must be positive. Without an override, the compiled P1/P2 mode uses the corresponding formula in the table above. Mutually exclusive with `--u`.
- `--nu-ratio <value>` sets $c$ in $\nu_y=\lfloor c\lfloor\sqrt y\rfloor\rfloor$. The split must lie below $u$. Consult [INPUT_BOUNDS.md](INPUT_BOUNDS.md) before using extreme ratios.

For example, `./build/mertens 1e12 -p` gives $M(10^{12})=62\,366$.

The run at $10^{26}$ used the P2 defaults, 32 threads and a cap of 400 billion stored entries. This requires several hundred GiB of RAM. See [memory requirements](INPUT_BOUNDS.md#13-segment-capacity-and-memory-requirements) before adjusting the cap.

```bash
make
OMP_NUM_THREADS=32 ./build/mertens 1e26 --segment-cap 400000000000 -p
```

To use as a library in your own code:

```cpp
#include "MertensHurst.h"

Int64 result = MertensHurst(n);                          // compiled-mode defaults: see table above
result = MertensHurst(n, true);                    // with profiling output
result = MertensHurst(n, false, 50000000000ULL);   // custom Loop 2 segment cap
result = MertensHurst(n, false, 12000000000ULL,
                            0, 0.85, 1.5);               // custom u-factor and nu-ratio
```

## File structure

```
INPUT_BOUNDS.md             Analysis of bounds on n
COMPILE_FLAGS.md            What each build flag does
src/
  MertensHurst.h            Public API: Int64 MertensHurst(UInt128 n)
  MertensHurst.cpp          Algorithm orchestration (loops, final recovery)
  S1Bounds.h                Parity-reduced S1 interval bounds
  S1.h                      S1 summation functions (64-bit and 128-bit)
  S1Q6.h                    Exact outer-Q6 S1 transform kernels
  S1Q30.h                   Completed outer-Q30 S1 kernels
  S1Q210.h                  Completed outer-Q210 S1 kernels
  S1Q2310PairedSeam.h       Exact factor-11 paired S1 kernel
  S1Q30030Ladder.h          Exact factor-11/factor-13 S1 ladder
  S2.h                      S2 summation functions (64-bit and 128-bit)
  S2Q6.h                    Exact outer-Q6 S2 dispatch
  S2Q6Modes.h               Static outer-Q6 S2 coefficient modes
  S2Q30.h                   Coupled Q30 S2 kernels
  S2Q210.h                  Coupled Q210 S2 kernels and period table
  OuterRecovery.h           Final-value inversion and optional full recovery
  QuotientStepper.h         Exact batched quotient/remainder transport
  QuotientPredictor.h       Division-free quotient estimation
  main.cpp                  Command-line options, input checks and timing
../sieve/                   Shared segmented Mobius sieve (see sieve/README.md)
../sieve/SegmentedMertensSieve.h  Mertens sieve (prefix sum over Mobius values)
../sieve/SegmentedOddMobiusSieve.h  Native packed odd-only Mobius sieve
../sieve/SegmentedOddMertensSieve.h Odd-prefix sieve for M_2(x)
../sieve/QuotientCache.h    Granlund-Montgomery quotient cache (compile-time optional)
build/                      Compiled binary (gitignored)
```
