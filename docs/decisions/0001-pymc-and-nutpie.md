# 1. PyMC and nutpie

Decided 22 December 2026.

**renewcast is a standalone Python package. It uses PyMC with nutpie for fitting, and NumPy and Numba for simulation and risk.**

## Why these libraries

- PyMC's own sampler accepts whole-number unknowns, which models with unreported cases need.
- Fitting is fast enough for both small outbreaks and many regions (see below).
- It installs with pip on Linux, macOS and Windows without a compiler.
- The research code that this package follows uses it, so results can be compared directly.

JAX with NumPyro compiles faster and can use GPUs. However, NumPyro describes itself as untested on Windows, and unreported cases would need a different sampling method.

## Why a separate package

Several good packages exist, and we considered contributing to one instead. renewcast centers on risk in small outbreaks, with whole-number cases that can reach zero. That is a different starting point from packages built around expected infections, such as PyRenew and EpiAware, and from packages that simulate individual cases, such as EpiBranch.jl. [Related packages](../related-packages.md) describes what each does well, and which ones we use as independent checks.

## Timings

One latent-infection model was timed with 150 days of data, weekly random-walk R, a reporting delay and negative binomial counts, on an Apple M2 Pro with a single process. Each figure is the time for one evaluation of the model and its gradient, the main cost of fitting.

| Regions | Parameters | PyMC (ms) | JAX (ms) | Julia, Mooncake (ms) |
|---|---|---|---|---|
| 1 | 26 | 0.12 | 0.16 | 0.04 |
| 20 | 486 | 0.37 | 1.15 | 0.94 |
| 100 | 2,326 | 1.39 | 3.04 | 4.47 |
| First compile | | 7 to 14 s | about 1 s | about 17 s |

This is one model on one machine. JAX was not tested on a GPU, and the Julia version was not tuned. We have no completed full fit of this model in any of them.

## What follows

1. Simulation and risk code works on arrays of posterior draws and does not import PyMC.
2. Model definitions are separate from the PyMC code that fits them.
3. Refitting growing data reuses one compiled model, because compiling can take longer than sampling.
4. Results use standard ArviZ and xarray objects.

## What would change this

Reconsider if unreported cases cannot be sampled efficiently, or if pooled fits across many regions miss their speed target.
