# MertensHurstGPU (experimental)

A GPU-offload experiment for MertensHurst: the S2 phase runs as Metal compute
kernels while the CPU keeps the sieve and S1. This is the code behind the GPU
results in Appendix E of the paper.

Experimental means experimental — it has not been scrutinized to the level of
the CPU implementations. It exists for exploration, and maybe a real
implementation down the road.

This directory keeps its own copy of the MertensHurst sources (`src/`) so the
CPU tree stays GPU-free. It is based on the `v1.0` tag and uses the original
$Q=2$ parity reduction of Appendix C. The sieve and S1 interval bounds are
shared with the CPU implementation.

## Platform

Metal only, so macOS only: Apple Silicon, and the dual AMD GPUs of a 2019
Mac Pro (multi-GPU is supported). No CUDA.

## Building and running

```
brew install libomp
make

./build/mertens_gpu 1e16 --profile
```

Run `./build/mertens_gpu` without arguments for usage. The GPU path is
controlled at runtime with environment variables:

- `MERTENS_GPU_S2=0` — disable the GPU path (falls back to CPU S2)
- `MERTENS_GPU_DEVICES=1` — limit the number of Metal devices to one
- `MERTENS_GPU_S2_CPUFRAC=<f>` — keep a fraction of the S2 work on the CPU
- `MERTENS_GPU_PROF=1` — print aggregate GPU timings
