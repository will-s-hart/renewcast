# Validation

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
The full outbreak check lets descendants transmit as well. Run
`pixi run test-slow` for the fixed-seed checks in `tests/test_simulation.py`.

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
