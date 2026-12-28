# MertensHT

This program computes $M(n) = \sum_{k=1}^{n} \mu(k)$ using the [Helfgott-Thompson algorithm](https://arxiv.org/abs/2101.08773). It has been tested through $10^{23}$.

The [optimizations](OPTIMIZATIONS.md) to the [authors' code](https://arxiv.org/src/2101.08773v4/anc) gave a speedup of **3.4–4.5 times** at the powers of ten from $10^{16}$ through $10^{22}$ on the M3 Ultra. Section 10 of [the paper](https://arxiv.org/abs/2607.07566) gives the timings.

## Building

Use a C++17 compiler with OpenMP, `__int128` and a 64-bit `long`. The code uses the Boost.Multiprecision headers for some intermediate products in `LargeFree` and `SumByLin`. Integer roots are computed directly, so GMP is no longer needed.

- On macOS, install the command line tools and run `brew install libomp boost`.
- On Debian, Ubuntu or WSL, run `sudo apt install build-essential libboost-dev`.

From this directory run

```sh
make
./build/mertens_ht 1e12
```

Equivalently, run `make ht` from the repository root. See [build flags](COMPILE_FLAGS.md) for the optional CPU overlap and shared sieve settings.

## Usage

```
./build/mertens_ht <n> [--profile] [--vdiv <v>] [--C <c>] [--D <d>] [--ntasks <n>] [--sarr-cap <bytes>]
```

Supply one integer $n \geq 10^6$ in decimal or scientific notation. Run `./build/mertens_ht` without arguments to list the options.

| Option | Default | Purpose |
|---|---:|---|
| `--profile`, `-p` | off | Show the split and phase times. |
| `--vdiv` | 2 | Divide the square of the integer fifth root of $n$ by this number and truncate to obtain $v$. |
| `--C` | 42 | Set the crossover in `LargeFree`. |
| `--D` | 16 | Set the tile parameter in the double sums. The minimum is 2. |
| `--ntasks` | 32 | Multiply the OpenMP thread count by this number to obtain the requested number of tasks. |
| `--sarr-cap` | 12000000000 | Limit the working arrays in `SArr`, in bytes. At least one factorization window is always allocated. |

The record-machine comparison used a 400 GB limit for `SArr`. A smaller limit can reduce parallelism. This limit excludes other allocations, including the working space for `LargeFree`.

These examples show the final output lines from earlier runs. Timings depend on the machine.

```
$ ./build/mertens_ht 1e12
M(1000000000000) = 62366 in 0.11 seconds

$ ./build/mertens_ht 1e16 --profile
M(10000000000000000) = -3195437 in 43 seconds

$ ./build/mertens_ht 1e14 --ntasks 128
M(100000000000000) = -875575 in 2.2 seconds
```

The top-level profile reports elapsed times for the three parts of
$M(n) = 2\,\mathrm{BruteM} - \mathrm{LargeFree} - \mathrm{LargeNonFree}$.
The percentages within a phase refer to its timed components. With `CPU_OVERLAP=1` the last two phases are timed together.

`BruteM` computes $M(u)$ for $u=\lfloor\sqrt n\rfloor$. With the default build it uses the direct sieve for $u < 237221604$ and the Hurst helper thereafter. For example, at $n=10^{16}$ the direct sieve suffices.

## Input limits

The split must satisfy $1 \leq v \leq u$. When changing the defaults, check that the task count, quotient predictor and tile bounds fit their integer types. The `SArr` limit must be at least 32 bytes and less than $2^{62}$ bytes.

The quotient predictor tests the next multiple. Near $2^{64}$ it uses the wider arithmetic path if that multiple could overflow a 64-bit word.

At $10^{26}$ the largest fourth power in `LargeFree` requires 134 bits with the default parameters. The code evaluates these products in 256 bits when necessary and divides by $6n$ before taking the integer cube root. See [optimization 29](OPTIMIZATIONS.md#29-guarded-256-bit-fallbacks--sumbylin-residue-reduction-high-decades).

Full computations have been carried out through $10^{23}$. The timings at $10^{24}$ and $10^{25}$ in the paper are projections.

## Library use

The same input limits apply when calling [MertensHT](src/MertensHT.h) directly. The result must fit in `Int64`.

```cpp
#include "MertensHT.h"

Int64 result = MertensHT(x);
result = MertensHT(x, true);  // with profiling
result = MertensHT(x, false, 2.0, 42, 16, 32, 12000000000LL);
```

## File structure

```
OPTIMIZATIONS.md        Changes to the authors' implementation
COMPILE_FLAGS.md        Build options
src/
  MertensHT.h           Public API
  MertensHT.cpp         BruteM, LargeFree and LargeNonFree
  IntegerMath.h         Floor division, modular arithmetic and integer roots
  HTArithmetic.h        Tile sizes and arithmetic widths shared with MertensHTGPU
  Factorization.h       Factorization stencil and FacToSumMu
  SumByLin.h            Diophantine approximation and double sums
  main.cpp              Command-line options and timing
../MertensHurst/src/    Hurst helper
../sieve/               Shared segmented Möbius and Mertens sieve
build/                  Compiled binary
```
