# 4. Refit a growing series with nutpie

**Use one compiled graph with growing shared counts for daily Poisson
refits when the number of R parameters is fixed.** The package's
[`ModelFitter`](../model.md#refit-as-each-day-arrives) supports both
serial-interval and symptom-onset timing. The experimental serial-interval
graph below also works with growing counts and optional padding. Recheck
compilation reuse for models that add parameters as the series grows and
for other library versions.

## Using the package likelihood

The package's `build_poisson_log_likelihood` takes concrete onset counts,
computes infectiousness at graph construction, and fixes the length of the daily
R path. Passing `pm.Data` as the counts raises `ValueError`. Building with
concrete counts produces a potential with no shared count variable, so
`with_data(onset_counts_vec=...)` raises `KeyError`.

<details>
<summary>Minimal example</summary>

```python
import numpy as np
import nutpie
import pymc as pm
import pytensor.tensor as pt

from renewcast import Delay
from renewcast.likelihood import build_poisson_log_likelihood

prefix_vec = np.array([1, 0, 0])
with pm.Model() as model:
    observations_vec = pm.Data("onset_counts_vec", prefix_vec)
    reproduction_number = pm.LogNormal("reproduction_number", mu=0, sigma=1)
    arguments = dict(
        timing="serial_interval",
        reproduction_number_vec=pt.full((len(prefix_vec),), reproduction_number),
        serial_interval=Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
    )
    try:
        build_poisson_log_likelihood(onset_counts_vec=observations_vec, **arguments)
    except ValueError as error:
        print(type(error).__name__, error)
    pm.Potential(
        "onsets", build_poisson_log_likelihood(onset_counts_vec=prefix_vec, **arguments)
    )

compiled = nutpie.compile_pymc_model(model, backend="numba", freeze_model=False)
compiled.with_data(onset_counts_vec=[1, 0, 0, 0])  # KeyError
```

</details>

The follow-up uses the same synthetic series and 60 prefixes as the
[original experiment](#what-was-timed). It fits a constant R and a two-period R
whose second period starts on day 7, inside every prefix. Both periods have
independent lognormal priors with median 1 and 2.5th percentile 0.2.

- **Fresh** builds and compiles the package likelihood separately for each
  prefix.
- **Growing** uses an experimental graph that computes lagged infectiousness
  from shared onset counts. The daily R path also takes its length from the
  shared counts. Each update passes a longer array to `with_data`.
- **Padded** uses the same experimental graph with 71 slots, including day 0,
  and a shared mask for days beyond the end of the prefix. Zeros on observed
  days retain their Poisson terms.

Each fit uses four chains, 1,000 warmup iterations and 4,000 retained draws
per chain, with independent seed ranges for each method and R model. The seed
is the last observed day plus 1,000 for fresh, 2,000 for growing, or 3,000
for padded. Add 10,000 for the two-period fits. Each of the six runs starts in
a fresh process with empty PyTensor and Numba caches. Timing includes data
preparation, compilation, updates, warmup and sampling. The likelihood and
posterior checks are outside the timer.

### Compilation and time

| R model | Fit method | Compile calls | Reused fits | First fit (s) | All 60 fits (s) |
|---|---|---:|---:|---:|---:|
| Constant | Fresh | 60 | 0 | 7.62 | 101.64 |
| Constant | Growing | 1 | 59 | 5.05 | 14.12 |
| Constant | Padded | 1 | 59 | 5.89 | 16.50 |
| Two periods | Fresh | 60 | 0 | 6.61 | 112.57 |
| Two periods | Growing | 1 | 59 | 5.66 | 16.29 |
| Two periods | Padded | 1 | 59 | 6.60 | 17.58 |

Each compile call invokes `nutpie.compile_pymc_model`. Both reuse methods
kept the same compiled log density and expansion functions for all 59
updates. A Numba recorder counted zero `numba:compile` starts during those
updates and sampling runs. Sampling after the explicit fresh compilations
also recorded zero starts on the last 59 fits. Each row is one run, so the
timings do not establish a speed difference between growing and padded fits.
Growing arrays avoid setting a maximum length and managing a mask.

### Did each fit use the new observations?

The experiment evaluates nutpie's compiled log density with that fit's data
pointers at fixed R of 0.8 (0.8 and 1.25 for two periods). After subtracting
the prior on log R, it compares the likelihood to a separate scalar sum over
the observed days. The absolute tolerance is `1e-10` for differences in
floating-point operation order. The three methods also check at R = 0.8
that extending `[1, 0, 0]` to `[1, 0, 0, 0]` changes the log likelihood from
−0.32 to −0.80. The newly observed zero has mean 0.48 and contributes −0.48.

For each prefix and R parameter, the experiment also compares the posterior
mean and standard deviation to the fresh fit. It divides the absolute
difference by the square root of the sum of squared Monte Carlo standard
errors, estimated from the chains by ArviZ Stats.

Across all six runs, the largest absolute fixed-R likelihood error was
`8.53e-14`. None of the 720 posterior comparisons exceeded four combined
errors. The table gives the largest gap for each summary with the day it
occurred in parentheses.

| R parameter | Fit method | Mean gap (day) | Standard deviation gap (day) |
|---|---|---:|---:|
| Constant | Growing | 2.37 (45) | 2.29 (41) |
| Constant | Padded | 2.51 (19) | 3.61 (41) |
| First period | Growing | 1.98 (62) | 2.68 (42) |
| First period | Padded | 2.15 (55) | 3.05 (60) |
| Second period | Growing | 2.40 (21) | 1.91 (36) |
| Second period | Padded | 3.93 (56) | 2.39 (64) |

Across all 360 fits the largest rank-normalized split R-hat was 1.00165,
the smallest bulk effective sample size was 6,198.5, and there were no
divergences after warmup.

### Reproduce the follow-up

The default Pixi environment used Python 3.14.11, PyMC 6.5.1, nutpie 0.16.11,
PyTensor 3.4.1, Numba 0.68.1, NumPy 2.5.5, ArviZ Stats 1.4.0 and SciPy 1.18.1.
The run records package versions, timing, compilation and function reuse counts, log likelihood
errors, and diagnostics for every fitted prefix and parameter. The comparison
reports each worst gap and all gaps above four combined Monte Carlo standard
errors.

```sh
results_dir=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
for n_periods in 1 2; do
    for mode in fresh growing padded; do
        stem="$results_dir/$n_periods-$mode"
        export PYTENSOR_FLAGS="base_compiledir=$stem-pytensor"
        export NUMBA_CACHE_DIR="$stem-numba"
        pixi run python scripts/daily_refits.py run "$mode" "$n_periods" "$stem.json" || exit 1
    done
done
pixi run python scripts/daily_refits.py compare "$results_dir"
```

## Original experiment

**Reuse one compiled model for daily constant R fits when the maximum
length is known.** In this experiment, padding and masking took 14.46
seconds for 60 fits, a 6.7-fold speedup. The differences in posterior
means and standard deviations were consistent with Monte Carlo error.

| PyMC with nutpie | Model compilations | First fit (s) | All 60 fits (s) |
|---|---:|---:|---:|
| Fresh, unpadded | 60 | 5.62 | 96.35 |
| Padded | 1 | 5.95 | 14.46 |

Each compilation is one call to `nutpie.compile_pymc_model`. Every
padded fit used the same compiled log density and expansion functions.
Numba recorded no `numba:compile` events during the 59 subsequent
data updates and sampling runs.

This supports [decision 1](0001-pymc-and-nutpie.md) for this model.
Rebuild when the series outgrows the allocated space. Check reuse again
if the number of parameters grows with the series. These timings cover
one run per method and do not establish that padding is necessary.

## Did the posterior change?

For each day, compare the two estimates of each summary of R. Divide
their absolute difference by the square root of the sum of their
squared Monte Carlo standard errors. The fits use independent seeds.
ArviZ Stats estimates each error from the chains, accounting for
autocorrelation. Flag gaps above four combined errors. Under a normal
approximation that gives fewer than 0.01 expected flags in 120 comparisons
if the targets agree.

No comparison triggered a flag. The table shows the day with the
largest standardized gap for each summary.

| Summary | Last day | Fresh | Padded | Combined error | Gap in error units |
|---|---:|---:|---:|---:|---:|
| Mean | 45 | 0.990274 | 0.988248 | 0.000856 | 2.37 |
| Standard deviation | 41 | 0.053027 | 0.051747 | 0.000558 | 2.29 |

Across all days the largest absolute differences were 0.00266 for the
mean and 0.00160 for the standard deviation. Across all 120 fits,
rank-normalized split $\hat R$ was below 1.002, bulk effective sample
size exceeded 6,300 and there were no divergences after warmup.

## What was timed

I used the [constant R example](0003-model-design.md#change-timing) with
[Poisson transmission](../specs/poisson.md#serial-interval-as-a-special-case).
The serial interval puts probability 0.4 on two days and 0.6 on three.
I simulated one series with R = 1, starting with 20 onsets on day 0. Day 1 has
zero onsets with probability one, so both fits start the likelihood at
day 2. The first fit ends on day 11. Each subsequent fit adds one day
through day 70.
The lognormal prior on R has median 1 and 2.5th percentile 0.2.

- **Fresh** builds and compiles a PyMC model with observed Poisson
  counts for just the available days at each fit.
- **Padded** compiles once with 69 slots for days 2 through 70.
  Each call to `with_data` updates counts, infectiousness and a mask.
  Unused slots have count zero and infectiousness one so their log
  probabilities are finite. The mask sets those terms to zero before summing.
  An observed zero still contributes its full log probability.

Each run starts a separate Python process with empty PyTensor and
Numba caches. The timer runs from preparing each prefix through
`nutpie.sample` returning the fit, including model construction,
compilation, updates, warmup and sampling. It excludes imports,
series generation, diagnostics and file output. Each fit starts four new NUTS
chains on four cores with 1,000 warmup and 4,000 retained draws per
chain. The series seed is 42. Sampling seeds are 1,000 plus the last
day for fresh fits and 2,000 plus the last day for padded fits.

## Reproduce

Use Python 3.14.11, PyMC 6.5.1, nutpie 0.16.11, PyTensor 3.4.1,
Numba 0.68.1, NumPy 2.5.5 and ArviZ Stats 1.4.0.

<details>
<summary>Code for both runs and the day-by-day comparison</summary>

Save the first block as `refits.py` and the second as `compare.py` in
an empty directory. Run the shell commands there in the repository's
default Pixi environment.

```python
import sys
from importlib.metadata import version
from platform import python_version
from statistics import NormalDist
from time import perf_counter

import arviz_stats as stats
import numpy as np
import nutpie
import pymc as pm
from numba.core import event

print(python_version())
for package in ("pymc", "nutpie", "pytensor", "numba", "numpy", "arviz-stats"):
    print(package, version(package))

# Serial interval in decision 3. Days 0 and 1 are fixed.
rng = np.random.default_rng(42)
onset_counts_vec = np.zeros(71, dtype=int)
onset_counts_vec[0] = 20
for day in range(2, 71):
    infectiousness = 0.4 * onset_counts_vec[day - 2]
    if day >= 3:
        infectiousness += 0.6 * onset_counts_vec[day - 3]
    onset_counts_vec[day] = rng.poisson(infectiousness)

assert sys.argv[1] in ("fresh", "padded")
padded = sys.argv[1] == "padded"
seed_offset = 2000 if padded else 1000
log_sd = np.log(0.2) / NormalDist().inv_cdf(0.025)
compiled = None
n_compilations = 0
n_later_events = 0
elapsed = 0.0
rows = []
for last_data_day in range(11, 71):
    start = perf_counter()
    prefix_vec = onset_counts_vec[: last_data_day + 1]
    infectiousness_vec = np.convolve(prefix_vec, [0, 0, 0.4, 0.6])[2 : len(prefix_vec)]
    assert np.all(infectiousness_vec > 0)
    data = dict(onset_counts_vec=prefix_vec[2:], infectiousness_vec=infectiousness_vec)
    if padded:
        padding = (0, 70 - last_data_day)
        data = dict(
            onset_counts_vec=np.pad(prefix_vec[2:], padding),
            infectiousness_vec=np.pad(infectiousness_vec, padding, constant_values=1),
            observed_vec=np.arange(2, 71) <= last_data_day,
        )

    if compiled is None or not padded:
        with pm.Model() as model:
            reproduction_number = pm.LogNormal(
                "reproduction_number", mu=0, sigma=log_sd
            )
            observations_vec = pm.Data("onset_counts_vec", data["onset_counts_vec"])
            infectiousness_vec = pm.Data(
                "infectiousness_vec", data["infectiousness_vec"]
            )
            expected_onsets_vec = reproduction_number * infectiousness_vec
            if padded:
                observed_vec = pm.Data("observed_vec", data["observed_vec"])
                terms_vec = pm.logp(
                    pm.Poisson.dist(mu=expected_onsets_vec), observations_vec
                )
                pm.Potential("onsets", pm.math.switch(observed_vec, terms_vec, 0).sum())
            else:
                pm.Poisson("onsets", mu=expected_onsets_vec, observed=observations_vec)
        compiled = nutpie.compile_pymc_model(model, backend="numba", freeze_model=False)
        n_compilations += 1
    with event.install_recorder("numba:compile") as recorder:
        current = compiled.with_data(**data) if padded else compiled
        assert current.compiled_logp_func is compiled.compiled_logp_func
        assert current.compiled_expand_func is compiled.compiled_expand_func
        fit = nutpie.sample(
            current,
            chains=4,
            cores=4,
            tune=1000,
            draws=4000,
            seed=seed_offset + last_data_day,
            progress_bar=False,
            save_warmup=False,
        )
    elapsed += perf_counter() - start
    if last_data_day == 11:
        print("first fit", elapsed)
    else:
        n_later_events += len(recorder.buffer)
    draws_mat = fit.posterior["reproduction_number"].values
    rows.append(
        [
            last_data_day,
            draws_mat.mean(),
            draws_mat.std(ddof=1),
            stats.mcse(draws_mat, method="mean"),
            stats.mcse(draws_mat, method="sd"),
            stats.rhat(draws_mat),
            stats.ess(draws_mat),
            int(fit.sample_stats["diverging"].sum()),
        ]
    )
    print(last_data_day, elapsed, flush=True)

print("later event records", n_later_events)
print("compilations, seconds", n_compilations, elapsed)
np.savetxt(sys.argv[1] + ".txt", rows)
```

```python
import numpy as np

fresh_mat = np.loadtxt("fresh.txt")
padded_mat = np.loadtxt("padded.txt")
for results_mat in (fresh_mat, padded_mat):
    assert results_mat.shape == (60, 8) and np.isfinite(results_mat).all()
    np.testing.assert_array_equal(results_mat[:, 0], np.arange(11, 71))
    assert (results_mat[:, 3:5] > 0).all()
    print(
        "max R-hat, min bulk ESS, divergences",
        results_mat[:, 5].max(),
        results_mat[:, 6].min(),
        results_mat[:, 7].sum(),
    )

for column, summary in enumerate(("mean", "sd"), start=1):
    difference_vec = padded_mat[:, column] - fresh_mat[:, column]
    error_vec = np.hypot(fresh_mat[:, column + 2], padded_mat[:, column + 2])
    distance_vec = np.abs(difference_vec) / error_vec
    worst = distance_vec.argmax()
    print(summary, "max absolute difference", np.abs(difference_vec).max())
    print(
        "largest standardized gap",
        distance_vec[worst],
        "on day",
        fresh_mat[worst, 0],
        "fresh",
        fresh_mat[worst, column],
        "padded",
        padded_mat[worst, column],
        "combined error",
        error_vec[worst],
    )
    print("days over four errors", fresh_mat[distance_vec > 4, 0])
```

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
for mode in fresh padded; do
    export PYTENSOR_FLAGS="base_compiledir=$PWD/$mode-pytensor"
    export NUMBA_CACHE_DIR="$PWD/$mode-numba"
    python refits.py "$mode" || exit 1
done
python compare.py
```

</details>
