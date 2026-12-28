# Roadmap

This repository contains the code used for the computations reported in

Greg Hurst, *Practical Computations of the Mertens Function: $M(10^{24})$, $M(10^{25})$, and $M(10^{26})$*, arXiv:2607.07566.

The `v1.0` and `v2.0` tags preserve the code accompanying the first and second versions of the paper, respectively. The items below are possible future improvements, not scheduled promises.

## On my radar

These are the main things I am actively thinking about.

### Long-run control

- Add interrupt/cancellation support for long computations.
- Add low-overhead progress callbacks for long sieve and isolated-value runs.

### Performance and input ranges

- Add better support for small arguments, including arguments below $10^8$.
- Improve runtimes for small and medium inputs, roughly below $10^{16}$.
- Give x86-64 performance more attention, including AVX2 and AVX-512 systems.
- Scrutinize MertensHT on inputs beyond $10^{23}$ more, and make sure all needed safe-guards are in place.
- Tune architecture-dependent defaults, such as quotient strategy, segment sizes, bucket sizes, prefetch distances, and scheduling policies.

### Reusable components

- Spin out the quotient predictor as a standalone documented primitive.
- Spin out the large-prime bucket scheduler as a reusable component or example.

### GPU experiments

- Extend the experimental GPU work beyond Metal to CUDA.
- Determine which parts of the computation, if any, are worth maintaining as GPU-supported paths.

## Nice to have

These are lower-priority improvements that would make the project easier to use, test, or extend.

- Extend the small known-value checks to more configurations.
- Add benchmark scripts with standardized output.
- Add basic CI build checks for Linux and macOS.
- Add clearer examples for using the standalone Möbius/Mertens sieve as a library.
- Add a short architecture overview for the full codebase.
- Add issue templates for bug reports, performance reports, and validation reports.

## Open questions

- How far can deeper inclusion-exclusion be pushed before summand complexity outweighs summand reduction?
- Can quotient prediction become a useful general primitive for exact floor-quotient streams?
- What bucket representation is best on modern x86, Apple Silicon, and GPU-like memory systems?
- Can automatic parameter selection get close to hand-tuned performance?

## Completed

### Common splits and odd-only sieving — 5 September 2026

- The default build uses $Q=210$, unordered pairs in $S_2$, selective grouping by 11 and 13 in $S_1$ and an odd-only sieve in the last part of the computation.
- `make check` and `make check-sieve` run the Hurst and odd-only sieve checks.

### Deeper inclusion-exclusion — 13 July 2026

- Implemented exact outer-$Q=6$ transforms for $S_1$ and $S_2$ and used Q6/Q6 as the default at the time.
- Retained the original all-$Q=2$ implementation through `make q2` as a reference path.
- Tested a mixed Q6/Q30 variant; its additional summand complexity outweighed the reduction in summand count, so it was not retained.
