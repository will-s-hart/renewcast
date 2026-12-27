# Validation

On 2026-12-27, `pixi run check` and `pixi run test-slow` passed on
[`16d95b8`](https://github.com/will-s-hart/renewcast/commit/16d95b82b1a9a3c246a287098c27c700108bb30c).
All 19 slow test cases passed, including the six simulation test cases below.

## Poisson simulation

The [simulation](simulation.md) tests compare 100,000 runs per path with
the [worked checks](specs/poisson.md#worked-checks). Each comparison passed
within four Monte Carlo standard errors. Structural zeros matched exactly.

| Quantity | Days | Expected | Simulated |
|---|---|---|---|
| Direct offspring onsets | 1–3 | 0.25, 0.85, 0.30 | 0.25152, 0.84915, 0.30195 |
| Local infections including descendants | 0–2 | 1, 0.5, 0.45 | 0.99626, 0.49625, 0.45005 |
| All onsets including descendants | 1–3 | 0.25, 0.875, 0.4875 | 0.24581, 0.87464, 0.48491 |
| Serial interval onsets with either lag representation | 2–3 | 0.32, 0.48 | 0.31910, 0.47729 |
| Pending onsets after two observed onsets, zero future R | 2–3 | 0.95, 0.60 | 0.95073, 0.59910 |
| Probability of any further onset in that continuation | 2–4 | 0.787752026 | 0.78742 |

To isolate direct offspring, allow transmission on just one day per path
and add the independent counts for the seed's two transmission days.
The full outbreak check lets descendants transmit as well. The direct
offspring means use seed 209, the full outbreak means use 762, the serial
interval means use 128, and the zero-future-R continuation uses 512.
Run `pixi run test-slow` for the fixed-seed checks in `tests/test_simulation.py`.

### Variance and independence

The direct-offspring variance check uses seed 42 and 100,000 runs with
one group. It starts with three day-0 onsets and daily R of `[2, 0, 0]`.
Transmission has masses `[0.5, 0.5]` at lags 0 and 1, and incubation has
masses `[0.25, 0.75]` at lags 1 and 2.

The [three independent parent draws](specs/poisson.md#generate-infections-and-onsets)
each have mean 1, so day-0 infections have mean and variance 3. The
[independent Poisson counts by lag](specs/poisson.md#integrate-out-infection-counts)
give zero correlation between day-1 and day-2 onsets. In every run, there
were zero infections after day 0 and the two onset counts summed to the
day-0 infection count.

| Statistic | Expected | Simulated | Four standard errors |
|---|---:|---:|---:|
| Mean of day-0 infections | 3 | 3.00034 | 0.02191 |
| Variance of day-0 infections | 3 | 3.00671 | 0.05967 |
| Correlation of day-1 and day-2 onsets | 0 | 0.00344 | 0.01267 |

The mean uses the Poisson standard error `sqrt(3 / 100000)`. For the
sample variance and Pearson correlation, the test computes each statistic
in 100 disjoint batches of 1,000 runs. Each standard error is the sample
standard deviation of its batch estimates divided by `sqrt(100)`.
The test compares the full-sample estimates with their expected values
using four standard errors.

Each temporary simulator change passed the mean and exact count checks.
The table shows the first failing assertion for each separate change.

| Temporary change | Infection variance | Onset correlation | First failing assertion |
|---|---:|---:|---|
| Share one Poisson draw among parents on the same onset day | 9.06533 | 0.44648 | Infection variance |
| Use geometric offspring counts with the same mean | 5.98600 | 0.29333 | Infection variance |
| Share one incubation lag among infections on the same day | 3.00671 | -0.54407 | Onset correlation |

## Poisson risks

The [independent simulation check](specs/poisson.md#independent-simulation)
in `tests/test_risk.py` passed in its first run recorded here. Each of the
13 scenarios uses seed 42 and simulates 100,000 outbreaks from day 0
and 100,000 direct continuations. The day-0 comparison uses only runs
that match every observed count. Both methods count events after the
last observed day. Each pair reports onsets first and infections second.
The last two columns count runs with at least one event of each kind.

| Timing | Observed onsets | Future R | Calculated risks | Matching runs | Events in matching runs | Events in direct continuations |
|---|---|---|---|---:|---|---|
| Symptom onset | 1 | 0.8, 0.8, 0.8 | 0.753403036 / 0.613518407 | 100,000 | 75,290 / 61,100 | 75,349 / 61,273 |
| Symptom onset | 1, 1 | 0.4, 1.2, 0 | 0.826226057 / 0.629851315 | 19,495 | 16,059 / 12,229 | 82,614 / 62,879 |
| Symptom onset | 1, 1 | 0.4, 1.2, 2 | 0.826226057 / 0.699407446 | 19,495 | 16,059 / 13,607 | 82,563 / 69,936 |
| Symptom onset | 1, 0 | 0, 0, 0 | 0.550671036 / 0 | 86,067 | 47,294 / 0 | 54,774 / 0 |
| Symptom onset | 1, 0, 1 | 1.2, 1.2, 1.2 | 0.683363231 / 0.626315411 | 25,968 | 17,649 / 16,149 | 68,222 / 62,648 |
| Symptom onset | 1, 0, 0 | 0.3, 1, 1.5 | 0.312710721 / 0.164088752 | 65,376 | 20,357 / 10,657 | 31,231 / 16,484 |
| Symptom onset | 1, 0, 0, 0 | 1, 1, 1 | 0 / 0 | 44,967 | 0 / 0 | 0 / 0 |
| Symptom onset, later lags | 1, 0, 0 | 0.7, 0.7, 0.7, 0.7, 2 | 0.632120559 / 0.443723635 | 100,000 | 62,978 / 44,283 | 63,091 / 44,290 |
| Symptom onset, later lags | 1, 0, 0, 1 | 0.5, 0.5, 0.5, 0.5, 0.5 | 0.822715590 / 0.626174919 | 20,523 | 16,912 / 12,869 | 82,144 / 62,636 |
| Serial interval | 2 | 1.5, 0.2, 0.5 | 0.532333573 / 0.532333573 | 100,000 | 52,963 / 52,963 | 53,283 / 53,283 |
| Serial interval | 1, 0 | 0.8, 0.8, 0.8 | 0.550671036 / 0.550671036 | 100,000 | 54,899 / 54,899 | 54,957 / 54,957 |
| Serial interval | 1, 0, 1 | 0.5, 0.2, 1 | 0.624688901 / 0.624688901 | 32,853 | 20,526 / 20,526 | 62,593 / 62,593 |
| Serial interval | 1, 0, 0 | 1.2, 1.2, 1.2 | 0.513247744 / 0.513247744 | 75,628 | 38,804 / 38,804 | 51,082 / 51,082 |

For each calculated risk $p$, the tolerance on the simulated proportion
is $4\sqrt{p(1-p)/n}$. Here $n$ is the number of matching runs or the
100,000 direct continuations, respectively. All 52 comparisons passed.
The largest difference was 1.86 standard errors, for further onsets
in direct continuations of `[1, 0]` with zero future R. Every
zero-risk comparison had exactly zero events.
