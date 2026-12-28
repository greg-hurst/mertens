# Bounds on $n$ for `MertensHurst(n)`

The implementation accepts $10^8\le n\le10^{26}$, subject to the checks below. With the P2 defaults the first admissible input is $212\,897\,281$. The largest completed computation is $M(10^{26})$. The $Q=210$ and parity-reduced algorithms have been compared at powers of ten through $10^{25}$.

Unless indicated otherwise, the bounds are for `make` in this directory (`make hurst` from the repository root). This build uses the $Q=210$ reduction, unordered $S_2$, additional $S_1$ reductions by 11 and 13, and the packed odd sieve in Loop 2 (P2). The `p1` target uses ordinary prefix sums throughout. See [build options](COMPILE_FLAGS.md) for the other configurations. Source paths are relative to `MertensHurst/`.

Write $n$ for the argument of $M$, $u$ for the sieve endpoint and $N=\lfloor n/u\rfloor$ for the extent of the outer sum. The P2 defaults are

$$
f(n)=\operatorname{clamp}\bigl(0.70-0.025(\log_{10}n-18),0.30,0.70\bigr),
\qquad c=0.95,
$$

$$
u_* = f(n)\left(\frac{n}{\log\log n}\right)^{2/3},
\qquad \nu_y=\left\lfloor c\left\lfloor\sqrt y\right\rfloor\right\rfloor .
$$

Here $\log$ is natural. The code takes the ceiling after evaluating the target in binary64. The actual integer $u$ determines every subsequent bound. P1 uses $f(n)=\operatorname{clamp}(0.55-0.025(\log_{10}n-16),0.30,0.55)$ and $c=0.90$. Explicit `--u`, `--u-factor` or `--nu-ratio` settings require the corresponding bounds to be reevaluated.

## Roadmap by magnitude

The table gives the scale at which each constraint is encountered **in isolation**. Beyond $10^{26}$ the entries are projections. To reproduce a conversion from an endpoint $U$, solve $u_*(n)=U$ with the P2 formula above. For the outer index solve $n/u_*(n)=2^{32}-1$. The integer tests in the code take precedence over these rounded crossings.

| Approximate $n$ | Event | Kind |
|---:|---|---|
| $212\,897\,281$ | First P2 split above one stencil period | Lower limit with default split |
| $2^{64}\approx1.845\times10^{19}$ | A raw $S_1$ interval endpoint may require 128 bits | Clipped before narrowing |
| $10^{25}$ | Largest power checked with both formulations | Validation |
| $10^{26}$ | Largest completed input and current cap | Software limit |
| $1.363\times10^{26}$ | Some double jumps can cease to fit in 512 buckets | Performance only |
| $5.229\times10^{26}$ | Outer extent reaches the reserved `UInt32` limit | Index width |
| $1.182\times10^{27}$ | 512-bucket reach exhausted | Build dependent |
| $1.186\times10^{27}$ | Double jumps with 1024 buckets start losing coverage | Performance only |
| $2.17\times10^{27}$ | Conservative odd-prefix interval estimate reaches `Int32` scale | Heuristic |
| $1.033\times10^{28}$ | 1024-bucket reach exhausted | Build dependent |
| $1.747\times10^{28}$ | Prime-indexed sieve quotient cache reaches its input limit | `DIVISION_FREE=1` |
| $1.89\times10^{28}$ | Odd coarse sample estimate reaches `Int32` scale | Heuristic |
| $3.961\times10^{28}$ | Contiguous quotient cache count exceeds `UInt32` | `DIVISION_FREE=1` |
| $1.344\times10^{30}$ | Sieve prime, coordinate and encoding widths need review | Representation |
| $8.113\times10^{31}$ | Consecutive integer roots cease to be distinguishable in binary64 | Floating point |
| $2^{128}-1\approx3.403\times10^{38}$ | Last `UInt128` input | Type limit |

The first projected hard constraint with the standard P2 settings is the outer index. This observation alone gives no guarantee for a larger run. In particular, the prefix estimates in Section 8 are empirical. Section 12 gives separate bounds for the accumulations at the current cap.

## 0. Lower bound and split guards

**Source** — `src/MertensHurst.cpp`, `src/MertensHurst.h`, `../sieve/SegmentedMobiusSieve.h`.

The first ordinary segment must have length at least one stencil period, $13\,860$, and end strictly before $\nu_n$. The code shortens the segment if necessary and rejects $\nu_n\le13\,860$. The first admissible integer roots are $14\,591$ for P2 and $15\,402$ for P1, giving $n\ge212\,897\,281$ and $n\ge237\,221\,604$, respectively. A larger explicit split ratio can clear this particular test at smaller inputs. The absolute lower limit remains $10^8$.

For a retained base $a$, put $y=\lfloor n/a\rfloor$ and $\kappa_y=\lfloor y/(\nu_y+1)\rfloor$. The completed $Q=210$ formula requires

$$
1\le\nu_y<u,\qquad \nu_y<\lfloor y/210\rfloor .
$$

The code checks the common splits for the successive reductions by $6$, $30$ and $210$. If the test for 210 or 30 fails, the whole run uses the last applicable smaller reduction. If the test for 6 fails, the code uses the truncated $Q=6$ groups. The packed odd sieve requires the active $Q=210$ path. A P2 binary which falls back retains its P2 parameter choices but uses ordinary Mertens values in Loop 2.

With the P2 defaults, $y\ge u$, and throughout the supported range above the split threshold, $u_*\ge 0.5(n/4.1)^{2/3}>69\,000$ and $u_*>4.7\sqrt n$. Thus $\nu_y<u$ and $\sqrt y+1<y/210$ with ample margin. The bounds below assume the native $Q=210$ path.

For overrides, check $0<u<n$ and the index and sieve limits even if the split is legal. The chunk partition also requires `mx0 < N/2` with integer division, where `mx0` is the first small-row index selected by the $S_2$ chunking loop. An excessively large $u$ can fail this test. Section 10 covers conversions that precede or fall outside the runtime checks.

## 1. Parity-reduced $S_1$ intervals at $2^{64}$

**Source** — `src/S1.h`, `src/S1Bounds.h`.

In the parity-reduced build (`make q2`), a segment $[L_1,L_2]$ supplies the terms with

$$
\left\lfloor \frac{y}{L_2+1}\right\rfloor < j \le \left\lfloor \frac{y}{L_1}\right\rfloor .
$$

With $L_1=1$ the right endpoint can be as large as $y$. Narrowing it to `UInt64` at $y=2^{64}$ would give zero. The CPU and experimental GPU programs use `s1Interval` to clip the interval before narrowing. For an unpaired row the last possible denominator is $\kappa_y$. For a pair it is the larger of $\kappa_y$ and $2\kappa_{\lfloor y/2\rfloor}$, including the even tail. If the left endpoint already reaches this limit, the interval is empty. Otherwise the first denominator fits after adding one. Section 10 treats the stored cutoffs themselves.

## 2. Computed and checked inputs

The available profiles cover powers of ten from $10^{16}$ through $10^{26}$. The algorithm of Section 6 of the paper and the parity-reduced formulation of Appendix C agreed through $10^{25}$ in this range. The completed P2 run gave

$$
M(10^{26})=-925\,371\,845\,319 .
$$

The profile confirms that the $Q=210$ reduction, the 11 and 13 groupings, and the packed odd sieve were active. The following values are taken from the profile or computed from its parameters. Here $E$ denotes the end of Loop 0/1. The original run log called this endpoint `T`. The current profile uses $E$ for the endpoint and $T=E+1$ for the next integer, as in the paper.

| Quantity | Value at $10^{26}$ |
|---|---:|
| Sieve endpoint $u$ | 42,105,335,114,624,832 |
| Outer extent $N$ | 2,374,995,941 |
| Square-free indices through $N$ | 1,443,824,402 |
| Retained bases coprime to 210 | 526,394,362 |
| Last ordinary first-phase endpoint $E$ | 9,500,000,007,960 |
| First Loop 2 argument $T=E+1$ | 9,500,000,007,961 |
| Last argument of the ordinary bridge $2T-1$ | 19,000,000,015,921 |

The retained row count was checked at all eleven powers of ten by summing $\mu(d)C_{210}(\lfloor N/d^2\rfloor)$ over $d\le\sqrt N$ coprime to 210, where $C_{210}(z)$ counts positive integers through $z$ coprime to 210. At $10^{26}$ the logged $u$ is two less than the high-precision ceiling $42\,105\,335\,114\,624\,834$ of the real target. All counts use the logged value.

A run at a nearby input using the same algorithm can check the result by adding a separately evaluated terminal sum. It does not provide a second formulation at $10^{26}$. The production profile gives no maxima for intermediate sums.

The default `make validate` build (`build/mertens_validate`) compares the compressed odd lookups with a direct representation and the resulting row accumulators with an ordinary Loop 2 pass. Both odd representations use `Int32`. A check of the prefix widths themselves requires wider arithmetic as described in Section 8.

## 3. `UInt32` outer and compact indices

**Source** — `src/MertensHurst.cpp`, `src/S1Q6.h`, `src/S1Q30030Ladder.h`, `src/S2Q210.h`, `src/OuterRecovery.h`.

The initial extent is formed in `UInt128`. The runtime requires

$$
N=\lfloor n/u\rfloor<2^{32}-1,\qquad
u\ge\left\lfloor\frac{n}{2^{32}-1}\right\rfloor+1 .
$$

The strict inequality leaves room for `outerCount + 1`. At $10^{26}$ the minimum admissible $u$ from this test is $23\,283\,064\,370\,807\,974$. The P2 endpoint is about 81% above this minimum. The extent already exceeds `INT32_MAX`, although the number of retained rows is much smaller. The P2 crossing is near $5.22949\times10^{26}$, compared with $1.27493\times10^{26}$ for P1.

A change of width must include the outer loops, `mx`, `cnt128`, `Chunk::i`, the two index maps, `q6Bases`, compact work indices, the 11 and 13 child maps, unordered-$S_2$ cutoffs and both recovery interfaces. Widening only the first counter exposes the next narrowing.

Reducing $u$ relieves pressure on the sieve and increases $N$. Combining this one index requirement with a fixed maximum $u=U$ gives $n<(2^{32}-1)U$, independently of the tuning formula.

| Sieve configuration | Joint ceiling from these two constraints alone |
|---|---:|
| 512 buckets | $8.82\times10^{26}$ |
| 1024 buckets | $3.54\times10^{27}$ |
| Buckets off, division-free sieve on | $4.95\times10^{27}$ |
| Buckets and division-free sieve off, `UInt32` primes | $7.92\times10^{28}$ |

## 4. Optional double jumps

**Source** — `../sieve/SegmentedMobiusSieve.cpp`, `../sieve/SegmentedOddMobiusSieve.cpp`.

Let $L$ be the sub-segment length in stored positions, $B$ the number of buckets and $R=(B-1)L$. Successive hits of a large prime $p$ in either sieve are $p$ stored positions apart. A jump over an already zero entry requires $2p\le R$.

The ordinary sieve skips multiples of four. The packed odd sieve can skip multiples of nine. In the latter, the narrow entry reserves three bits for the phase. For an entire worker interval the first scheduled prime must exceed both $L$ and 3, and the last must be at most $\min(2^{29}-1,\lfloor R/2\rfloor)$. Otherwise ordinary single jumps retain the full reach. The wide odd entries do not use this tag.

| `LP_SIZE` | Double-jump cutoff $\lfloor R/2\rfloor$ | P2 scale where $\sqrt u$ reaches the cutoff |
|---:|---:|---:|
| 512 | 226,638,720 | $1.363\times10^{26}$ |
| 1024 | 453,720,960 | $1.186\times10^{27}$ |

At $10^{26}$, $\lfloor\sqrt u\rfloor=205\,195\,845$. In P2 the ordinary sieve ends at $2T-1$ if the odd phase runs. It is the odd sieve that encounters the largest primes. Losing the double jump affects performance only.

## 5. Bucket-scheduler reach

**Source** — `../sieve/SegmentedMobiusSieve.h`, `../sieve/SegmentedOddMobiusSieve.h`, `src/MertensHurst.cpp`.

The ordinary and odd sub-segments both hold $L=887\,040$ entries by default, since $64\cdot13\,860=256\cdot3\,465$. A packed sub-segment spans twice as many original integers. The prime reach in either layout is $R=(B-1)L$.

| `LP_SIZE` | Reach $R$ | Maximum $u=R^2$ | P2 crossing |
|---:|---:|---:|---:|
| 512 | 453,277,440 | 205,460,437,612,953,600 | $1.182\times10^{27}$ |
| 1024 | 907,441,920 | 823,450,838,173,286,400 | $1.033\times10^{28}$ |

The runtime applies the ordinary reach to $u$ even with overrides. The odd scheduler also checks its largest scheduled prime. Recheck both if the two sub-segment lengths are tuned separately. The active ring in the narrow odd sieve may use fewer buckets when the maximum jump permits it.

The 10-bit stride field of the wide entry permits at most 1024 buckets. Both layouts enforce this limit at compile time. Increasing $L$ is constrained by the 21-bit offset, sieve thresholds and cache locality. If either limit is raised, widen the product $R^2$ before comparing it with the other caps. `BUCKET_SIEVE=0` removes the scheduler restriction only.

## 6. Prime-indexed quotient cache

**Source** — `../sieve/QuotientCache.h`, both Möbius sieves and `src/MertensHurst.cpp`.

With `DIVISION_FREE=1`, `SieveQuotientCache` forms $x+p-1$ to compute $\lceil x/p\rceil$. The multiply-shift formula requires this numerator to be below $2^{60}$. Both sieves enforce the conservative endpoint condition

$$
u<2^{60}-2^{32}=1\,152\,921\,500\,311\,879\,680 .
$$

The P2 crossing is approximately $1.747\times10^{28}$. The bucket reach binds earlier with either standard bucket count. The Hurst Makefile defaults to `DIVISION_FREE=1` on x86-64 and `DIVISION_FREE=0` elsewhere. The latter removes this cache restriction. The next section concerns the separate cache indexed by consecutive denominators.

## 7. Contiguous quotient cache, predictor and stepper

**Source** — `../sieve/QuotientCache.h`, `src/QuotientPredictor.h`, `src/QuotientStepper.h`, `src/S1Q6.h`, `src/S1Q210.h`, `src/S1Q2310PairedSeam.h`, `src/S1Q30030Ladder.h`, `src/S2Q210.h`.

### Quotient Cache

With `DIVISION_FREE=1` the contiguous cache stores one byte and one `UInt64` per denominator through $d_{\max}=\lceil\sqrt[3]{2n}\rceil$. At $10^{26}$ this is $584\,803\,548$. The cached narrow numerators are at most $10^{18}<2^{60}$.

`dCAP` is a `UInt64`, but `QuotientCache::init` takes a `UInt32`. The count fits through $n\approx(2^{32}-1)^3/2=3.9614\times10^{28}$. Check the computed count before narrowing it if the earlier limits are raised. At this boundary the payload alone is about 36 GiB.

### Quotient Predictor

The $Q=210$ predictor uses step $h=210$ even when the $S_1$ reduction omits multiples of 11 or 13. For the wide $S_2$ tails, direct division precedes prediction. The unordered square keeps the large early quotients in `UInt128`.

Let $y$ be the numerator, $m$ the middle denominator and $d=m+h$ the next one. The predictor restricts the real second difference to less than one, i.e.,

$$
2h^2y<m(m^2-h^2).
$$

The cube root supplies an initial estimate only. The code compares the quotients on dividing $y$ by $m$ and $m^2-h^2$ by $2h^2$. In case of equality it compares $2h^2(y\bmod m)$ with $m((m^2-h^2)\bmod 2h^2)$. The square and both remainder products fit in `UInt128`. The cubic product need never be formed.

For $q=\lfloor y/m\rfloor$ the inequality gives

$$
q<\left(\frac{y^2}{2h^2}\right)^{1/3}<4.840\times10^{15}
\qquad (h=210,\ y\le10^{26}).
$$

Thus $2q$ fits in `UInt64`. The predicted ranges have $y\ge12h$ and $q\ge1$. For $S_1$ the minimum span of eight steps and the upper limit of at most $y/2$ suffice. For $S_2$ the numerator is at least $u$. Consequently $m>3h$, and $y/(m-h)<3(q+1)/2\le2q+1$. Even the preceding seed $q'=\lfloor y/(m-h)\rfloor$ satisfies $q'\le2q$.

The estimate $e=2q-q'$ is therefore nonnegative. Taking floors in the second difference gives $\lfloor y/d\rfloor-e\in\{-1,0,1,2\}$. In particular $ed\le y+d\le2y$. The correction product fits in `UInt64` for $y\le10^{18}$ and in `UInt128` otherwise. The subtraction $y-ed$ is used only when $ed\le y$.

For extensions, $y\le h\,2^{95}$ suffices for $q<2^{63}$ under the same curvature test. The corresponding scales for steps 1, 30 and 210 are $3.96\times10^{28}$, $1.19\times10^{30}$ and $8.32\times10^{30}$. These are sufficient width tests. Ordered paths, smaller reductions and validation routines must be checked against their own transitions.

### Quotient Stepper

The stepper replaces repeated wide divisions in $S_1$ by divisions of 64-bit quantities. It advances eight sequences of increasing denominators. The maximum distance $H$ between consecutive denominators in one sequence is 40, 50 or 58 for the reductions by 210, 2310 or 30030, respectively. For a first denominator $d_0$ the code tests in `UInt128` that

$$
y\le d_0\left\lfloor\frac{2^{64}-1}{H}\right\rfloor .
$$

If the test fails, another method is used. Since the quotients decrease or stay constant, $q\delta$ fits in `UInt64` for every subsequent distance $\delta\le H$.

Write $y=qd+r$ and $D=d+\delta$. If $q\delta\le r$, the new remainder is $r-q\delta$. Otherwise put

$$
e=q\delta-r,\qquad t=1+\left\lfloor\frac{e-1}{D}\right\rfloor .
$$

Here $0<e\le qD$, so $1\le t\le q$. The new quotient is $q-t$ and the new remainder is $tD-e$. The multiplication and subtraction use unsigned arithmetic modulo $2^{64}$. Even if $tD$ wraps, the result is exact since $0\le tD-e<D<2^{64}$.

## 8. Ordinary and odd Mertens prefix sums

**Source** — `src/MertensHurst.cpp`, `../sieve/SegmentedMertensSieve.h`, `../sieve/SegmentedOddMertensSieve.h`.

The ordinary sieve supplies both $\mu$ and $M$ through $E$. The bridge uses $M$ through $\min(u,2T-1)$, where $T=E+1$. For larger lookup arguments the algorithm uses

$$
M(q)=M_2(q)-M_2(\lfloor q/2\rfloor),\qquad
M_2(x)=\sum_{\substack{j\le x\\j\text{ odd}}}\mu(j).
$$

The odd sieve therefore starts at $T$, overlapping the bridge. Without this reduction the ordinary sieve continues through $u$.

### Initial values and temporary sums

The ordinary `Int16` phase ends at the first segment boundary at or above $\min(\nu_n,\lfloor0.97\cdot7\,613\,644\,886\rfloor)$. At $10^{26}$ this is $7\,395\,113\,880$, below the first occurrence of $|M(x)|=2^{15}$. The following ordinary phase uses `Int32`.

To start the odd sieve the code saves ordinary values during the first phase and computes

$$
M_2(E)=\sum_{j\ge0}M(\lfloor E/2^j\rfloor).
$$

There are at most 64 positive arguments, 44 at $10^{26}$. Given correct ordinary values, the `Int64` sum has magnitude at most $64\cdot2^{31}$. The code checks that all values were collected and that the seed fits in `Int32`.

In either sieve the interval sums, the local sums within each thread and the offsets obtained by scanning the thread totals have the same width as the coarse samples. They are differences of prefix sums. Even when each endpoint fits, the difference can exceed the signed range. This applies to `Int16` as well as `Int32`.

In the odd sieve the stored coarse value is the **minimum represented $M_2$ in the block plus 128**. Thus the shifted sample, the incoming prefix, and the addition of the residual at lookup must all fit. Widening the result after the addition is too late. If $A$ bounds the absolute prefix values over the relevant range, sufficient tests for a signed $w$-bit implementation are

$$
2A\le2^{w-1}-1,\qquad A+128\le2^{w-1}-1\quad\text{(second test for odd samples only)} .
$$

The first test can be replaced by bounds on the actual differences. The seed check and the residual proof in Section 11 do not establish these tests.

### Estimated scale

As a planning estimate, extrapolate the observed scale $0.571\sqrt{x}$ for $|M(x)|$ from [Table 6.1 of Hurst (2016)](https://arxiv.org/pdf/1610.08551). Summing the estimates at the halved arguments gives the conservative model

$$
A_2(u)=\frac{0.571\sqrt u}{1-2^{-1/2}} .
$$

At the P2 endpoint for $10^{26}$ this gives $4.00\times10^8$ for a prefix and $8.00\times10^8$ for a difference. The following crossings are **heuristic**.

| Quantity reaching `Int32` scale | Endpoint | P2 input for that endpoint |
|---|---:|---:|
| Odd interval difference, $2A_2$ | $3.03\times10^{17}$ | $2.17\times10^{27}$ |
| Shifted odd sample, $A_2+128$ | $1.21\times10^{18}$ | $1.89\times10^{28}$ |
| Ordinary interval difference, if sieving through $u$ | $3.54\times10^{18}$ | $1.01\times10^{29}$ |
| Ordinary sample, if sieving through $u$ | $1.41\times10^{19}$ | $8.86\times10^{29}$ |

For a checked run, compute the temporary sums, offsets, coarse samples, carries and lookups in `Int64` and check each against its production width before narrowing. A permanent widening would also require changing the $2^{31}+128$ constant in the grouped $S_1$ bound.

## 9. Sieve coordinates, primes and byte encoding

**Source** — `src/MertensHurst.cpp`, `../sieve/SegmentedMobiusSieve.cpp`, `../sieve/SegmentedOddMobiusSieve.cpp`.

The prime list uses `UInt32` and the sieve coordinates use `UInt64`. The runtime requires

$$
u\le(2^{32}-1)^2=18\,446\,744\,065\,119\,617\,025 .
$$

The P2 crossing is approximately $1.344\times10^{30}$. The mathematical bound on the prime list does not ensure that expressions such as `L1 + B - 1` fit before the endpoint is clipped. For packed odd entries a span of $B$ positions covers up to $2B$ original integers. Check the remaining distance before adding either span. Near the type limit, the first odd multiple of $p^2$ at or above a segment start may also exceed `UInt64`, even when $p^2$ fits.

Each sieved prime contributes the least odd integer at least $\log_2 p$ to the logarithmic weight. For $m<2^{64}$ there are at most 15 distinct prime divisors, since the product of the first 16 primes exceeds $2^{64}$. The sum of the weights is less than $\log_2 m+2\cdot15<94$ for $m>1$. Thus the seven weight bits suffice in both sieves. If the coordinate range is widened, recheck the encoding and the final comparison, the prime type, and the conversion of the square root used to generate the primes.

## 10. Floating-point transitions and input width

**Source** — `src/MertensHurst.cpp`.

`isqrt_u128` corrects its floating-point estimate by integer comparisons. `get_nu` then multiplies the integer root by the split ratio in binary64. The root itself is exact in binary64 through $2^{53}$, corresponding to $n=2^{106}\approx8.113\times10^{31}$. The product may round earlier. The split and sieve endpoint can vary provided the actual integers pass the required tests and all parts of the calculation use the same boundaries.

The scaling factor and split ratio must be positive and finite. The sieve target and the initial split must fit in `UInt64`, and the split must be positive even at the smallest argument $\lfloor n/N\rfloor$. For each stored cutoff one needs

$$
d\left\lfloor\frac{\lfloor y/d\rfloor}{\nu_{\lfloor y/d\rfloor}+1}\right\rfloor \le 2^{64}-1.
$$

For a common split only $d=1$ is needed. With individual splits also check $d=2$ and, for $Q=6$, $d=3,6$. It suffices to check $y=n$. For example, $n=10^{24}$, $u=10^{16}$ and `--nu-ratio 2e-8` give $N=10^8$ and $\nu_n=20\,000$, but $\kappa_n=49\,997\,500\,124\,993\,750\,312$ exceeds `UInt64`. The code does not check this bound.

For fixed $d$, the remaining rows have $z=\lfloor y/d\rfloor\le \lfloor n/d\rfloor/2$. Writing $r=\lfloor\sqrt z\rfloor$, the cutoff before scaling is at most $(r+2)/(c(1-10^{-12}))$ since $z\le r(r+2)$, and the factor allows for floating-point rounding. When the width test is needed ($n>2^{64}-1$), $\lfloor\sqrt{n/d}\rfloor>10^9$ and the initial split exceeds 13,860. Thus the decrease by a factor close to $\sqrt{2}$ more than covers the rounding and the added one in the first denominator.

The input type ends at $2^{128}-1\approx3.403\times10^{38}$. Near this endpoint the initial square-root estimate can round to $2^{64}$. The increment in the correction loop can also wrap before it is widened. Both operations need an explicit endpoint case before extending `isqrt_u128` that far.

## 11. Signed byte residuals

**Source** — `../sieve/SegmentedMertensSieve.h`, `../sieve/SegmentedOddMertensSieve.h`, `Makefile`.

### Ordinary sieve

The ordinary coarse sample is $M$ at the first position of the block. Each residual is the sum of the subsequent Möbius values through its position. With the P2 default `SIEVE_STRIDE_LOG=8` this allows up to 255 terms. There is no general release-mode check that the residual stays in $[-128,127]$.

The short-interval model of [Ng](https://www.cs.uleth.ca/~nathanng/RESEARCH/mobiusshort.pdf) gives the estimate

$$
\max |M(x+H)-M(x)|\sim\sqrt{\frac{12H}{\pi^2}\log(X/H)}
$$

for intervals of length $H$ through $X$. Equating the estimate to 128 gives the following scales for the ordinary sieve. The actual blocks are aligned and contain residuals of several lengths.

| `SIEVE_STRIDE_LOG` | Block length $H$ | Estimated $X$ |
|---:|---:|---:|
| 7 | 128 | No restriction from the residual |
| 8 | 256 | $1.86\times10^{25}$ |
| 9 | 512 | $1.38\times10^{14}$ |
| 10 | 1024 | $5.31\times10^8$ |

The earlier ordinary computation through $13\,694\,622\,981\,236\,974$ reported no overflow. This observation does not prove the bound for every block alignment. At $10^{26}$ the P2 ordinary sieve only extends through $19\,000\,000\,015\,921$.

A block of 128 consecutive integers contains 32 multiples of four, so every residual has magnitude at most 96. For this guarantee use `make EXTRA_CXXFLAGS=-DSIEVE_STRIDE_LOG=7` with P2 or `make p1 EXTRA_CXXFLAGS=-DSIEVE_STRIDE_LOG=7` with P1. This option leaves the packed odd stride unchanged.

### Odd sieve

The odd sieve always uses blocks of at most 256 odd integers. Let $P_i$ be the local sum through the $i$th stored value, $1\le i\le m\le256$, and $p=\min_{1\le i\le m}P_i$. The preceding prefix $P_0$ is excluded. The local sums fit in `Int16`. Any two of them differ by at most $m-1\le255$, so

$$
-128\le P_i-p-128\le127.
$$

Adding $p+128$ to the incoming prefix and storing $P_i-p-128$ as the residual gives the correct sum. The residuals therefore cannot overflow a signed byte. The shifted coarse value still requires the check in Section 8.

## 12. Intermediate accumulators and final result

**Source** — `src/MertensHurst.cpp`, `src/S1Q210.h`, `src/S1Q2310PairedSeam.h`, `src/S1Q30030Ladder.h`, `src/S2Q210.h`, `src/OuterRecovery.h`.

These bounds apply to the native P2 $Q=210$ computation for $n\le10^{26}$, assuming correct sieve values, prefix sums and quotients. A row with argument $y=\lfloor n/a\rfloor$ is narrow through $y=10^{18}$ and wide thereafter. Before the additional groupings by 11 and 13, its contribution to the final sum is

$$
\mu(a)\bigl(C_{210}(\kappa_y)M(\nu_y)-A_a-R_a\bigr).
$$

Each accumulator starts at zero. Only the $S_1$ sums $A_a$ are grouped. Each row retains its own boundary term and $S_2$ tail $R_a$. The unordered square $U_{210}$ is accumulated separately.

The estimates below bound sums of absolute values. They apply to partially accumulated rows, individual chunks and different orders of addition.

| Quantity | Narrow (`Int64`) | Wide (`Int128`) |
|---|---:|---:|
| $S_1$ including grouping and boundary | $<3.101\times10^{18}$ | $<3.101\times10^{22}$ |
| $R_a$ | $<2.597\times10^{18}$ | $<3.650\times10^{26}$ |
| Entire compact row | $<5.698\times10^{18}$ | $<3.650\times10^{26}$ |
| Off-diagonal sum for one larger index in $U_{210}$ | $<5.528\times10^{18}$ | Bounded by the full square below |

### $S_1$ and the boundary term

Let $r=\lfloor\sqrt y\rfloor$. For the P2 split, $\nu_y+1\ge19r/20$. Indeed the exact product is on a grid of spacing $1/20$, and the binary64 error for $r\le10^{13}$ is less than $0.01$. Even if an integral product rounds down before truncation, the added one suffices. Since $y\le r(r+2)$,

$$
\kappa_y\le\left\lfloor\frac{20(r+2)}{19}\right\rfloor .
$$

Let $K$ be this upper bound at the largest root of the relevant width, $C=48\lceil K/210\rceil$ and $D=2^{31}+128$. There are at most $C$ denominators coprime to 210 and each coarse sample plus residual has magnitude at most $D$.

| Width | $K$ | $C$ |
|---|---:|---:|
| Narrow | 1,052,631,581 | 240,601,536 |
| Wide | 10,526,315,789,475 | 2,406,015,037,632 |

A denominator contributes one ordinary lookup for $q<2T$ or at most two odd lookups for $q\ge2T$. Although the sieves overlap, these two sets of arguments are disjoint. Each lookup belongs to one segment of its sieve. Thus the row's own contribution is bounded by $2CD$.

During Loop 0/1 the additional reductions by 11 and 13 can bring in terms with numerators $\lfloor y/11\rfloor$, $\lfloor y/13\rfloor$ and $\lfloor y/143\rfloor$. Each uses only denominators coprime to 210, with upper limit at most $K$. For each numerator, clipping to the current segment makes the intervals disjoint across segments. If the $143a$ row is absent, the correction for that numerator replaces its interval. It does not introduce a fifth component. These three contributions use ordinary values only and together cost at most $3CD$.

The boundary term $C_{210}(\kappa_y)M(\nu_y)$ contributes at most $CD$, since $C_{210}$ counts denominators coprime to 210. This gives $6CD$ including all $S_1$ and boundary updates.

For the grouped kernel alone the code tests $4CD$ in `UInt128` using the actual largest narrow cutoff. The P2 upper bound is $2\,066\,751\,580\,162\,719\,744$. If the test fails, the code uses the ungrouped $Q=210$ kernel. It also forms a combined narrow destination update in `Int128` and checks it before storage. These tests cover the grouped update only.

### $S_2$ coefficients and tails

For a fixed cutoff $t$, write

$$
F(q)=F_{210}(q;t)=\sum_{\substack{e\mid210\\e\le t}}\mu(e)C_{210}(\lfloor q/e\rfloor).
$$

There are sixteen nonempty choices of divisors. For each, with $P=210^2=44\,100$,

$$
F(q)=s\lfloor q/P\rfloor+v(q\bmod P).
$$

The table constructor checks the slopes and the `Int16` remainders. Direct evaluation of the divisor sum for all sixteen choices and $0\le q<P$ gives $-339\le v(q)\le10\,080$. For the estimates below it suffices to use the full `Int16` range. The largest absolute slope is $10\,080$, so

$$
|F(q)|\le\frac{8}{35}q+32\,768 .
$$

Even for a pair of coefficients, the product and both additions fit in the corresponding signed type. For $w=64,128$,

$$
20\,160\left\lfloor\frac{2^w-1}{44\,100}\right\rfloor+65\,536<2^{w-1}.
$$

The 64-bit case is also checked at compile time.

The tail $R_a$ uses odd $b$ with $N<b\le\nu_y$ and $q=\lfloor y/b\rfloor$. Since $1/b\le\frac12\int_{b-2}^b dt/t$ for odd $b\ge3$, the sum of reciprocals of the odd integers through $X$ is at most $1+\frac12\log X$. Thus for $y\le Y$ and $\nu_y\le X$ the absolute sum is bounded by

$$
J(Y,X)=\frac{8}{35}Y\left(1+\frac12\log X\right)+32\,768X .
$$

Taking $(Y,X)=(10^{18},10^9)$ and $(10^{26},10^{13})$ gives the two tail bounds in the table. Adding $6CD$ gives the bounds for the compact accumulators, including intermediate atomic updates.

### Unordered square and final summation

Fix the larger index $b$ in the square. For each $a<b$ there are at most two coefficients at $q=\lfloor\lfloor n/b\rfloor/a\rfloor$. When $\lfloor n/b\rfloor\le10^{18}$ the narrow off-diagonal sum is bounded by $2J(10^{18},2^{32})<5.528\times10^{18}$. The diagonal is evaluated separately and combined in `Int128`.

For the entire square use the simpler bound $|F(q)|\le q$. Indeed $F(0)=0$ and every first difference is $0$ or $\pm1$. Counting both orders of each off-diagonal pair and each diagonal once gives

$$
|U_{210}|
\le \sum_{a,b\le N}\left\lfloor\frac{n}{ab}\right\rfloor
\le n\left(\sum_{a\le N}\frac1a\right)^2
\le n(1+\log N)^2<5.374\times10^{28}.
$$

This also bounds the wide rows of the square, the thread totals and any partial reduction. With the actual $N$ at $10^{26}$ the bound is below $5.11\times10^{28}$.

There are fewer than $2^{32}$ compact rows and their final weights are $\pm1$. The absolute sum including the square is less than

$$
2^{32}\cdot3.650\times10^{26}+5.374\times10^{28}
<1.57\times10^{36}<2^{127}.
$$

Thus the final summation fits in `Int128`. The public result is returned as **`Int64`**. In the default build the final narrowing is checked only when assertions are enabled. The computed $M(10^{26})$ fits, but the absolute bounds above do not prove the return width for all inputs. Larger inputs would warrant an unconditional check or a wider return type. The alternative `FULL_RECOVERY=1` path also returns `Int64` and requires its own intermediate bounds.

## 13. Segment capacity and memory requirements

**Source** — `src/MertensHurst.cpp`, `src/MertensHurst.h`, `../sieve/SegmentedMertensSieve.h`, `../sieve/SegmentedOddMertensSieve.h`.

All capacities below count **stored entries**. The two sieve layouts cover different numbers of original integers for the same capacity.

### First phase (Loops 0 and 1)

The `Int16` segments keep their original size. For `Int32` the automatic capacity is four times `getSegmentSize(n,u)`, rounded up to a multiple of $13\,860$ and limited to the remaining interval through $E$. For a segment beginning at $\ell$, the active length grows approximately as $\max(B_{16},2\ell^2/u)$ up to capacity, where $B_{16}$ is the initial segment length. The code compares $\ell^2$ with half the capacity times $u$ before doubling it. A positive `--loop01-int32-segment-size` selects fixed lengths, subject to alignment and the last endpoint. The subdivision leaves $E$ unchanged.

With ordinary stride 256, a capacity of $B$ entries requires about $2B+9\lceil B/256\rceil$ bytes for the Möbius values, residuals, coarse samples and prefix workspace. At $10^{26}$ the automatic `Int32` capacity is $2\,321\,605\,440$ entries, or **4.40 GiB**. The active outer arrays occupy approximately **39.65 GiB** in this phase and **20.60 GiB** after the temporary arrays are released.

The worklist initially reserves space for the reduction by 6. After removing rows divisible by 5 or 7, the code compacts the worklist if at least one eighth of its capacity is unused. At $10^{26}$ the initial reservation is $722\,009\,672$ entries and the compacted worklist contains $526\,394\,362$ entries. The figures above include the compacted worklist.

### Second phase (Loop 2)

Let $F=13\,860$ and let $B$ now denote the Loop 2 capacity. The code rounds `--segment-cap` up to a multiple of $F$ and takes the smaller of this and

$$
1920F\left(1+\left\lfloor\frac{\lceil\sqrt{2u}\rceil+1}{F}\right\rfloor\right).
$$

The bridge uses at most $F\max(1,\lfloor B/(4F)\rfloor)$ entries. It reuses the Möbius buffer for the residuals, requiring about $b+9\lceil b/256\rceil$ bytes for $b$ entries. Once the bridge is released, $B$ odd entries cover $2B$ original integers and require about $B+10\lceil B/256\rceil$ bytes, including the block minima.

| `--segment-cap` at $10^{26}$ | Aligned $B$ | Bridge | Odd sieve | Odd sieve and active outer arrays |
|---|---:|---:|---:|---:|
| $12\,000\,000\,000$ (default) | 12,000,001,860 | 2.89 GiB | 11.61 GiB | 32.21 GiB |
| $400\,000\,000\,000$ (profile) | 400,000,001,940 | 96.41 GiB | 387.08 GiB | 407.68 GiB |

Peak memory also depends on the earlier compaction arrays, prime and bucket storage, quotient caches, thread workspaces, and memory retained by the allocator. Decreasing the first-phase capacity alone leaves the large odd allocation unchanged.
