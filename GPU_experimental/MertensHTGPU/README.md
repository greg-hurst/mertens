# MertensHTGPU (experimental)

A GPU-offload experiment for MertensHT. The Helfgott-Thompson GPU results in
Appendix E of the paper use the brute-force double sums in LargeFree.
The FacToSumMu evaluation inside SArr can also run on the GPU.

Experimental means experimental — it has not been scrutinized to the level of
the CPU implementations. It exists for exploration, and maybe a real
implementation down the road.

This directory keeps its own copy of the MertensHT sources (`src/`) so the
CPU tree stays GPU-free.

## Platform

Metal only, so macOS only: Apple Silicon, and the dual AMD GPUs of a 2019
Mac Pro (multi-GPU is supported). No CUDA.

## Building and running

```
brew install libomp boost
make            # CPU baseline (no Metal) — the validated reference
make GPU=1      # with the Metal engine

MHT_GPU_OVERLAP=1 ./build/mertens_ht_gpu 1e16 --profile
./build/mertens_ht_gpu --gpu-selftest    # GPU=1 builds: validate the Metal path
```

Run `./build/mertens_ht_gpu` without arguments for usage.
Unset `MHT_GPU_OVERLAP` to disable overlap.
