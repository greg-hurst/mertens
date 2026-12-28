# Build flags

Within the documented range of each storage and quotient configuration, these flags produce identical $\mu$ and $M$ values. Some flags also change the range for which their representation has a hard proof; those distinctions are called out below.

Flags marked *(make)* are variables in the standalone sieve Makefile. Use
`make NARROW_ENTRY=0` in this directory or `make sieve NARROW_ENTRY=0` at the
repository root. The [MertensHurst Makefile](../MertensHurst/COMPILE_FLAGS.md)
calls this option `SIEVE_BUCKET_NARROW_ENTRY`. Other settings can be passed
as compiler definitions, for example

```
make EXTRA_CXXFLAGS="-DSIEVE_LP_SIZE=1024 -DSIEVE_STRIDE_LOG=7"
```

| Flag | Default | What it does |
|---|---|---|
| `BUCKET_SIEVE` *(make)* | 1 | The large-prime bucket scheduler. Turning it off sieves every prime by direct iteration: no $2.05 \times 10^{17}$ range cap, but much slower on long ranges. Becomes `-DUSE_BUCKET_SIEVE`. |
| `DIVISION_FREE` *(make)* | 1 on x86, 0 on ARM | Granlund-Montgomery multiply-shift instead of hardware division in the sieve's quotient arithmetic. Wins on x86, loses on Apple Silicon. When on, the sieve endpoint must stay below $2^{60} - 2^{32}$. Becomes `-DUSE_DIVISION_FREE`. |
| `NARROW_ENTRY` *(make)* | 1 | Use 4-byte entries holding the prime and, when possible in the odd sieve, a phase tag. Each hit needs a division to recover its offset. Set to 0 for 8-byte packed entries with division-free forwarding. Becomes `-DSIEVE_NARROW_ENTRY`. |
| `SUB_BUCKETS` *(make)* | 1 | Bands bucket hits by offset so the $\mu$ read-modify-writes stay cache-local. Wide entries are persistently banded in the ring; narrow entries retain their 4-byte persistent format and transiently band only the current decoded hits. Becomes `-DSIEVE_SUB_BUCKETS`. |
| `SUB_SHIFT` *(make)* | 17 | Wide-entry persistent band size as log2 bytes. 17 = 128 KB = Apple L1D. On x86 (32 KB L1D) try 14-16. Becomes `-DSIEVE_SUB_SHIFT`. |
| `NARROW_SUB_SHIFT` *(make)* | 16 | Narrow-entry transient band size as log2 bytes. 16 = 64 KB, the measured optimum on the M3 Ultra. Becomes `-DSIEVE_NARROW_SUB_SHIFT`. |
| `SIEVE_TWO_PASS` | 0 | Split the ordinary wide-entry bucket loop into a scatter pass and a forwarding pass. Measured 3-5% slower than the fused loop. |
| `SIEVE_M2_MULT` | 64 | Ordinary sub-segment length in stencil periods ($64 \times 13860 = 887{,}040$). Keep this below `SIEVE_M3_MULT`. |
| `SIEVE_M3_MULT` | 90 | Direct-sieve cutoff used by the optional finalized block walk, in stencil periods. `-DSIEVE_M2_MULT=8 -DSIEVE_M3_MULT=12` gives an L1-sized configuration for small machines. |
| `SIEVE_FINALIZE_BLOCK_WALK` | 0 | Use the older rolling block walk for separately finalized Mobius sieves. The newer tiled path is 1.5-8.9% faster on the M3 Ultra across tested segment sizes and sieve heights; retain this switch for retesting on other hardware. |
| `SIEVE_FUSED_FINALIZE` | 1 | Fold ordinary Mobius finalization into the in-place compressed Mertens prefix sum. |
| `LP_ROUTE_THRESHOLD` | 0 on ARM, 15000 on x86 | Scheduler-construction routing: when `numSegments * LP_ROUTE_THRESHOLD >= numLargePrimes`, the first-hit scan is done in a single pass. See the comment in `SegmentedMobiusSieve.cpp`. |
| `SIEVE_M1_MULT` | 8 | M1-stage unit size in stencil periods ($8 \times 13860 = 110{,}880$ bytes, sized for the tested 128 KB L1D). |
| `SIEVE_M1_CONSTANT_PRIME_CAP` | 1021 | Upper bound for M1 medium primes handled by compile-time constant-stride tables. It may be retuned from 353 through 2,039. |
| `SIEVE_M1_PRIME_CAP` | 32000 | Upper bound for M1 medium primes processed by the four-stream M1 walk. This is hardware-dependent and can be retuned independently of the stencil period. |
| `SIEVE_LP_SIZE` | 512 | Bucket ring size (power of two from 2 through 1024). The largest schedulable prime is `(LP_SIZE - 1) * M2`, so this sets the sieve's range cap: 512 gives $2.05 \times 10^{17}$, 1024 gives $8.23 \times 10^{17}$. MertensHurst's runtime cap on $u$ picks this up automatically. |
| `SIEVE_STRIDE_LOG` | 8 | Ordinary compressed Mertens stride as log2 ($2^8 = 256$). Set to 7 for a worst-case residual bound. The odd stride is fixed at 256. See [PERFORMANCE.md](PERFORMANCE.md) §§8 and 11. |

## Odd-only sieve

The ordinary stencil has period 13,860. The odd stencil has period 3,465
packed slots. Their default sub-segments occupy the same number of bytes.

| Compiler definition | Default | What it does |
|---|---|---|
| `SIEVE_ODD_FUSED_FINALIZE` | 1 | Fold odd Mobius finalization into the in-place compressed odd Mertens prefix sum. |
| `SIEVE_ODD_ACTIVE_RING` | 1 | Size each narrow-entry ring to the largest required jump. Set to 0 to use all `SIEVE_LP_SIZE` slots. |
| `ODD_SIEVE_M1_MULT` | 32 | M1 length in odd stencil periods (110,880 entries). |
| `ODD_SIEVE_M2_MULT` | 256 | Sub-segment length in odd stencil periods (887,040 entries). |
| `ODD_SIEVE_M1_PRIME_CAP` | `SIEVE_M1_PRIME_CAP` or 32000 | Largest prime in the odd M1 walk. |
| `ODD_SIEVE_MEDIUM_TILE_MULT` | 672 | Direct tile length in odd stencil periods for endpoints at or above $2^{36}$. |
| `ODD_SIEVE_DIRECT_CUTOFF_MULT` | 800 | Direct-sieve cutoff in odd stencil periods ($2{,}772{,}000$). |

The ring reach is computed separately for each sieve. Keep the direct-sieve
cutoff at least as large as the sub-segment length so a scheduled prime has
at most one hit per sub-segment.
