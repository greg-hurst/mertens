# Build flags

Within their documented input domains, every configuration computes the same $M(n)$. The Makefile passes the sieve controls through to the shared library, whose bounds and knobs are documented in [`../sieve/COMPILE_FLAGS.md`](../sieve/COMPILE_FLAGS.md).

| Flag | Default | What it does |
|---|---|---|
| `DIVISION_FREE` | 1 on x86, 0 on ARM | Use the quotient cache and predictor for eligible 64-bit quotients. Set `DIVISION_FREE=0` for direct 64-bit division. Wide numerators can use the stepper in either build. |
| `BUCKET_SIEVE` | 1 | Large-prime bucket scheduler in the sieve. `make BUCKET_SIEVE=0` removes the $u \le 2.05 \times 10^{17}$ scheduler cap, at a large speed cost. The next cap is $2^{60}-2^{32}$ when `DIVISION_FREE=1`, or the roughly $1.8 \times 10^{19}$ encoding/prime limit when it is off. |
| `SIEVE_BUCKET_NARROW_ENTRY` | 1 | Narrow entries (4 bytes) are fastest on the ARM record machines. Wide entries (8 bytes) may win on x86. The packed odd sieve can also store a phase tag in the four-byte entry. See [sieve performance](../sieve/PERFORMANCE.md#entry-layout-narrow-vs-wide). |
| `FUSED_FINALIZE` | 1 | Fold Möbius finalization into the prefix scan for both the ordinary and odd-only sieves. |
| `COMMON_SPLIT` | 1 | Use one split point per group. Set to 0 for individual split points. |
| `Q` | 210 | Outer inclusion-exclusion modulus. With individual splits it defaults to 6. |
| `FULL_RECOVERY` | 0 | Recover every square-free partial value by decreasing-index back substitution. Production instead obtains only the requested final value by direct Möbius inversion. The full path is retained as a correctness oracle. Requires individual splits. |
| `S1_LADDER` | 1 for $Q=210$, 0 otherwise | Group eligible $S_1$ rows through 11 and 13 in the first phase. |
| `LOOP2_SIEVE_P` | 2 for $Q=210$, 1 otherwise | Use the ordinary sieve (1) or the packed odd-only sieve (2) in the second phase. |

## Choosing the reductions

| Split points | `Q` | `FULL_RECOVERY` | `S1_LADDER` | `LOOP2_SIEVE_P` |
|---|---|---|---|---|
| Individual | 2 or 6 | 0 or 1 | 0 | 1 |
| Common | 6 or 30 | 0 | 0 | 1 |
| Common | 210 | 0 | 0 or 1 | 1 or 2 |

`make Q=2` and `make FULL_RECOVERY=1` select individual splits when
`COMMON_SPLIT` is omitted. In particular, `make FULL_RECOVERY=1` uses
$Q=6$. Specify `Q=2 FULL_RECOVERY=1` for the parity reduction with back
substitution. The individual-split builds use the inner reduction by 2 and 3
in $S_2$. There is no separate inner modulus flag. Both recovery methods print only the final value.

`make Q=30` selects the ordinary sieve and omits the extra $S_1$ reductions.
An explicit conflict, such as `make Q=30 S1_LADDER=1`, stops the build.
At $Q=210$, `S1_LADDER` and `LOOP2_SIEVE_P` can be changed independently.
Use `-p` to see which reductions were active.
When comparing sieve times, set `--u-factor` and `--nu-ratio` explicitly
to keep the same split and sieve bound. The [defaults](README.md#building)
depend on `LOOP2_SIEVE_P`.

All these choices produce `build/mertens`. Two shortcuts leave it in place.

| Command | Equivalent options | Output |
|---|---|---|
| `make q2` | `Q=2 COMMON_SPLIT=0`, with optional `FULL_RECOVERY=1` | `build/mertens_q2` |
| `make p1` | `Q=210 LOOP2_SIEVE_P=1` | `build/mertens_p1` |

## Validation

`make validate` builds `build/mertens_validate` with assertions enabled.
Common-split builds compare the unordered $S_2$ sum with the ordered sum
and repeat the computation without zero completion. When enabled, the
reductions by 11 and 13 are checked against the corresponding separate rows.
P2 also checks the odd prefix sums and compares the completed rows with P1.
`make sanitize` adds AddressSanitizer and UndefinedBehaviorSanitizer.

## Sieve parameters

The MertensHurst Makefile names its narrow-entry setting `SIEVE_BUCKET_NARROW_ENTRY`; the standalone sieve Makefile names the corresponding setting `NARROW_ENTRY`. Both produce the compiler define `SIEVE_NARROW_ENTRY`.

Any sieve define can be passed through the hook, e.g. `make EXTRA_CXXFLAGS="-DSIEVE_LP_SIZE=1024"`.

The runtime cap on $u$ depends on `SIEVE_LP_SIZE`, the prime and encoding limits, and the division-free quotient limit when enabled. See [INPUT_BOUNDS.md](INPUT_BOUNDS.md) before overriding `--u` or `--u-factor`.
