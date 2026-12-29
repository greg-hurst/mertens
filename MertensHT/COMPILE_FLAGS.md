# Build flags

Run these commands in `MertensHT/`. The output is `build/mertens_ht`.

| Make variable | Default | Effect |
|---|---:|---|
| `BUCKET_SIEVE` | 1 | Use the large-prime bucket scheduler in the [shared sieve](../sieve/README.md). |
| `CPU_OVERLAP` | 0 | Run `LargeFree` and `LargeNonFree` concurrently. Both working sets must fit in memory. The profile reports a single elapsed time for the two phases. See [optimization 25](OPTIMIZATIONS.md). |

The factorization tile size `MHT_FACT_TILE` is a preprocessor definition. Its default is 4096 entries. For example,

```sh
make CPU_OVERLAP=1
make EXTRA_CXXFLAGS="-DMHT_FACT_TILE=8192"
```

Each command builds the same executable with the indicated options. Plain `make` restores the defaults.

The Hurst helper is compiled separately from the main Hurst executable. Its default is $Q=6$ with individual splits and the ordinary sieve. The Hurst Makefile options do not change this helper. In this build `USE_DIVISION_FREE` defaults to 0 on all architectures. Additional sieve definitions can be passed through `EXTRA_CXXFLAGS` as above.

The [runtime options](README.md#usage) include `--vdiv`, `--C`, `--D`, `--ntasks` and `--sarr-cap`.
