<picture>
  <source media="(prefers-color-scheme: dark)" srcset=".github/assets/mertens-banner-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset=".github/assets/mertens-banner-light.svg">
  <img alt="Mertens" src=".github/assets/mertens-banner-light.svg">
</picture>

# Möbius μ & Mertens M Computations

This repository was used to first compute

$$
\begin{aligned}
M(10^{24}) &= 7{,}189{,}337{,}839,\\
M(10^{25}) &= -258{,}560{,}632{,}948,\\
M(10^{26}) &= -925{,}371{,}845{,}319,
\end{aligned}
$$

the current records for the Mertens function $M(n) = \sum_{k=1}^{n} \mu(k)$. The code is high-performance, tuned primarily for Apple Silicon, and accompanies the paper [*Practical Computations of the Mertens Function: $M(10^{24})$, $M(10^{25})$, and $M(10^{26})$*](https://arxiv.org/abs/2607.07566).

The two summation algorithms share a segmented Möbius/Mertens sieve. The sieve also builds on its own.

| Component | Algorithm | Complexity | Range |
|---|---|---|---|
| [MertensHurst](MertensHurst/) | Classical, with inclusion-exclusion | $O(n^{2/3+\varepsilon})$ | Computed through $10^{26}$. See [input bounds](MertensHurst/INPUT_BOUNDS.md). |
| [MertensHT](MertensHT/) | [Helfgott-Thompson](https://arxiv.org/abs/2101.08773) | $O(n^{3/5})$ | Tested through $10^{23}$. |
| [sieve](sieve/) | Segmented Möbius sieve | $O(N\log\log N)$ | [Depends on the scheduler and quotient cache](sieve/COMPILE_FLAGS.md). |

## Which tool should I use?

- Use [MertensHurst](MertensHurst/) for the classical isolated-value implementation used for the record computations.
- Use [MertensHT](MertensHT/) for the optimized Helfgott-Thompson implementation and comparisons.
- Use [sieve](sieve/) if you want a standalone segmented Möbius/Mertens sieve for computing $\mu(k)$ or $M(n)$ over intervals.
- Use [GPU_experimental](GPU_experimental/) only for experimental Metal GPU variants.

## Quick start

Run these commands from the repository root. Plain `make` builds the two CPU programs. Each also builds separately. Run either program without arguments to list its options.

**MertensHurst** — OpenMP only:

```bash
brew install libomp        # Linux / WSL: sudo apt install build-essential
make hurst

./MertensHurst/build/mertens 1e12
# M(1000000000000) = 62366 in 0.03 seconds
```

**MertensHT** — OpenMP and Boost (header-only):

```bash
brew install libomp boost   # Linux / WSL: sudo apt install build-essential libboost-dev
make ht

./MertensHT/build/mertens_ht 1e12
# M(1000000000000) = 62366 in 0.12 seconds
```

**Sieve demos** — OpenMP only:

```bash
brew install libomp        # Linux / WSL: sudo apt install build-essential
make sieve

./sieve/build/demo_mertens_value 1000000000
# M(1000000000) = -222
```

## Documentation map

For general use:

- [MertensHurst/README.md](MertensHurst/README.md) — computing an isolated value and interpreting the profile.
- [MertensHT/README.md](MertensHT/README.md) — comparison algorithm and tuning.
- [sieve/README.md](sieve/README.md) — standalone Möbius/Mertens sieve library.

For build and tuning options:

- [MertensHurst/COMPILE_FLAGS.md](MertensHurst/COMPILE_FLAGS.md)
- [MertensHT/COMPILE_FLAGS.md](MertensHT/COMPILE_FLAGS.md)
- [sieve/COMPILE_FLAGS.md](sieve/COMPILE_FLAGS.md)

For implementation details:

- [MertensHurst/INPUT_BOUNDS.md](MertensHurst/INPUT_BOUNDS.md)
- [MertensHT/OPTIMIZATIONS.md](MertensHT/OPTIMIZATIONS.md)
- [sieve/PERFORMANCE.md](sieve/PERFORMANCE.md)

Experimental:

- [GPU_experimental/MertensHurstGPU/README.md](GPU_experimental/MertensHurstGPU/README.md)
- [GPU_experimental/MertensHTGPU/README.md](GPU_experimental/MertensHTGPU/README.md)

## Platform

Developed and tuned on Apple Silicon (the record runs used an M3 Ultra). x86-64 works too: the sieve's SIMD finalization auto-selects NEON/SVE2 on ARM and SSE2/AVX2/AVX-512 on x86, and the Hurst and standalone sieve Makefiles default to division-free methods for 64-bit quotients on x86-64. The paper includes comparisons on a 28-core Xeon W.

macOS and Linux build with the same `make` command. On Windows, use WSL — MSVC is not supported (the code relies on `__int128` and other GCC/Clang extensions), and native MinGW builds are not recommended because MertensHT assumes a 64-bit `long`, which Windows toolchains do not provide. The GPU experiments are macOS-only (Metal).

## Building

```bash
make          # build both MertensHurst and MertensHT
make hurst    # build MertensHurst only
make ht       # build MertensHT only
make sieve    # build sieve demo programs
make check    # check the selected Hurst configuration on two small inputs
make check-sieve  # run the two odd-only sieve checks
make help     # list the build options
make clean    # remove all build artifacts
```

The default Hurst build uses $Q=210$, the additional reductions by 11 and 13, and the odd-only sieve after a short ordinary interval in the second phase. For example, `make hurst S1_LADDER=0` omits the two additional reductions. See the [Hurst build options](MertensHurst/COMPILE_FLAGS.md) for the other choices.

Changing build options rebuilds the corresponding executable. The shortcuts `make q2` and `make p1` leave the main executable in place.

Binaries are placed in each component's `build/` directory. Both implementations require a **C++17 compiler** (clang++ or g++) and **OpenMP**; MertensHT additionally requires **Boost** (header-only). Build-time knobs are documented in each component's `COMPILE_FLAGS.md`.

## Sieve demos

The [sieve library](sieve/) can also be used independently for computing $\mu(k)$ and $M(n)$ over arbitrary intervals. It includes standalone demo programs:

```bash
make sieve
./sieve/build/demo_mertens_value 1000000       # M(10^6) = 212
./sieve/build/demo_mobius_values 20            # prints mu(1)..mu(20)
```

See [sieve/README.md](sieve/README.md) for the full API and [sieve/PERFORMANCE.md](sieve/PERFORMANCE.md) for runtime characteristics and internal limits.

## GPU experiments

Appendix E describes the experimental Metal implementations of [Hurst](GPU_experimental/MertensHurstGPU/) and [Helfgott-Thompson](GPU_experimental/MertensHTGPU/). The Hurst experiments used the parity reduction of Appendix C.

The GPU implementations have not received the same scrutiny as the CPU implementations. The record computations used the CPU.

## Citing

If you use the mathematical results, algorithmic description, or validation from this project, please cite the paper:

> Greg Hurst, *Practical Computations of the Mertens Function: $M(10^{24})$, $M(10^{25})$, and $M(10^{26})$*, arXiv:2607.07566, 2026.

If you use the code or standalone sieve library, please also cite this repository using the repository's [`CITATION.cff`](CITATION.cff) file.

## References

- H. A. Helfgott and L. Thompson, [*Summing $\mu(n)$: a faster elementary algorithm*](https://arxiv.org/abs/2101.08773), 2021. The algorithm implemented in [MertensHT](MertensHT/).
- G. Hurst, [*Practical Computations of the Mertens Function: $M(10^{24})$, $M(10^{25})$, and $M(10^{26})$*](https://arxiv.org/abs/2607.07566), 2026. — the paper this repository accompanies.

## License

[MIT](LICENSE)
