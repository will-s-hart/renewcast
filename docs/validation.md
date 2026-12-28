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

## Poisson onset likelihood

The slow checks in `tests/test_likelihood_simulation.py` use 100,000
independent day-0 outbreaks per scenario, restarting the generator at
seed 42 each time. A run matches when every onset count through the last
observed day agrees, including trailing zeros. The frequency divides
the matches by all 100,000 runs.

The likelihood uses observed counts and daily R through day $T$. The
simulator continues through at least $T+A+B$, where $A$ is the last transmission
lag and $B$ is the last incubation lag (zero for serial intervals). In
the [worked example](specs/poisson.md#two-observed-onsets), the two
future paths change only the value of R on day 4, from 0 to 2. Both
give the same match count with this seed. The two scenarios with two
onsets on a later day use three future days at R = 0.8.

The standard symptom-onset delays have transmission masses `[0.5, 0.5]`
from lag 0 and incubation masses `[0.25, 0.75]` from lag 1. The later
delays use `[0.3, 0.7]` from lag 1 and `[0.6, 0.4]` from lag 2,
respectively. The serial interval has masses `[0.4, 0.6]` from lag 2,
or the equivalent `[0, 0.4, 0.6]` from lag 1.

| Scenario | Observed onsets | R through $T$ | Likelihood | Matches | Frequency | Four standard errors |
|---|---|---|---:|---:|---:|---:|
| Symptom onset, day 0 only | 1 | 2 | 1 | 100,000 | 1 | 0 |
| Symptom onset, worked example | 1, 1 | 2, 0.8 | 0.194700196 | 19,495 | 0.19495 | 0.005008665 |
| Symptom onset, R changes on day 4 | 1, 1 | 2, 0.8 | 0.194700196 | 19,495 | 0.19495 | 0.005008665 |
| Symptom onset, trailing zero | 1, 1, 0 | 2, 0.8, 0.8 | 0.075298553 | 7,550 | 0.07550 | 0.003337752 |
| Symptom onset, two initial onsets | 2, 0, 1, 0 | 0.6, 1.4, 0.9, 0.5 | 0.096748200 | 9,647 | 0.09647 | 0.003739262 |
| Symptom onset, two onsets on day 2 | 2, 1, 2 | 2, 1.5, 0.8 | 0.082006507 | 8,199 | 0.08199 | 0.003470595 |
| Symptom onset, later lags | 1, 0, 0, 1, 0 | 1.5, 1.5, 1.5, 1.5, 1.5 | 0.091690792 | 9,085 | 0.09085 | 0.003650394 |
| Symptom onset, later lags with impossible onset | 1, 0, 1 | 1.5, 1.5, 1.5 | 0 | 0 | 0 | 0 |
| Serial interval, day 0 only | 2 | 1 | 1 | 100,000 | 1 | 0 |
| Serial interval, impossible onset | 1, 1 | 2, 0.8 | 0 | 0 | 0 | 0 |
| Serial interval, leading zero with impossible onset | 1, 1 | 2, 0.8 | 0 | 0 | 0 | 0 |
| Serial interval, trailing zeros | 1, 0, 0, 0 | 2, 0.8, 0.8, 0.8 | 0.449328964 | 45,101 | 0.45101 | 0.006291994 |
| Serial interval, leading zero with trailing zeros | 1, 0, 0, 0 | 2, 0.8, 0.8, 0.8 | 0.449328964 | 45,101 | 0.45101 | 0.006291994 |
| Serial interval, two onsets on day 2 | 2, 0, 2, 1 | 1, 1.5, 1.5, 0.8 | 0.079712724 | 8,122 | 0.08122 | 0.003425986 |

All 14 comparisons passed the tolerance $4\sqrt{x(1-x)/100000}$ from the
[specification](specs/poisson.md#independent-simulation), where $x$ is
the likelihood on the probability scale. The largest difference was
1.76 standard errors for the serial-interval history with two onsets
on day 2.
Each nondegenerate case had at least 7,550 matches and 54,899
nonmatches. Impossible histories and day-0-only histories matched
their exact probabilities of zero and one, respectively.

Temporarily omitting the Poisson log factorial doubled the likelihoods
for the two histories with two onsets on day 2, to 0.164013014 and
0.159425447 for symptom-onset and serial-interval timing, respectively.
Both simulation comparisons failed with the term omitted.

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

## Recovery of constant R

The slow calibration test uses 100 independent outbreaks per timing,
with eight given day-0 onsets, complete reporting, and no subsequent
imports. It uses the delays in the [model guide](model.md). The
symptom-onset window ends on day 6 so it includes secondary transmission
and all lags from the initial cohort. The serial-interval window ends
on day 2, the first day with possible local onsets. The short serial
window also gives the one-day lag control the same support for the
observed histories. The tests keep every observed day through the
cutoff, including zero days after an outbreak dies out.

The simulation prior is a SciPy lognormal specified on the original
scale. Its CDF at 1 and 0.2 is checked against 0.5 and 0.025 before
simulation. Each outbreak uses one independently drawn R for all its
days. The seed for symptom-onset timing is 11 and the seed for
serial-interval timing is 12. Each timing spawns one seed per replicate,
then four child streams in order for the prior, simulation, fitting,
and posterior draw selection.

Each fit uses four chains with 1,000 warmup iterations and 1,000
retained draws per chain. Select one uniformly chosen draw from each
chain so the rank does not count autocorrelated iterations from the
same chain. Use the sampled constant R, which appears on every day in
the fit, and break any ties uniformly. Each replicate contributes
one of five ranks. Compare the five bin counts to 20 each using
Pearson's chi-square test with four degrees of freedom. Reject at
`p < 0.005` for each timing. Summing the multinomial probabilities
of the rejecting histograms gives a false-rejection rate of 0.4861%
per timing and 0.9699% across the two independent timings under exact
uniform ranks. The sampler approximates exact posterior draws.

Check convergence separately for each fit. Require finite R-hat at
most 1.01, finite bulk and tail effective sample sizes of at least 400
each, and zero post-warmup divergences. A failed fit fails the test and
leaves its simulated counts, generating R, seed and available sampler
evidence in pytest's temporary directory. Failed fits are never
replaced with new replicates.

For the negative control, use the same serial simulations, prior,
streams and cutoff. Move the serial interval one day earlier solely
in the fitting call. The data still have day-1 onsets equal to zero.
The fitting model now expects onsets on days 1 and 2 from the initial
cohort, whereas the generating process can contribute only the
lag-2 mass by the cutoff. Apply the same rank threshold to the
shifted fits.

### Recorded run

Run `pixi run test-slow -s tests/test_parameter_recovery.py` to repeat
the two checks and print the rank counts and diagnostics. The run on
2026-12-28 used Python 3.14.11, NumPy 2.5.5, SciPy 1.18.1, PyMC 6.5.1,
and nutpie 0.16.11.

| Fit | Rank counts, 0–4 | Chi-square | p-value | Max R-hat | Min bulk ESS | Min tail ESS | Divergences |
|---|---|---:|---:|---:|---:|---:|---:|
| Symptom onset | 25, 21, 15, 20, 19 | 2.6 | 0.626823 | 1.00402 | 1396.62 | 1857.27 | 0 |
| Serial interval | 15, 24, 21, 23, 17 | 3.0 | 0.557825 | 1.00568 | 1313.19 | 1961.62 | 0 |
| Serial interval fitted one day early | 4, 5, 10, 10, 71 | 164.1 | 1.92964e-34 | 1.00647 | 1353.95 | 1667.81 | 0 |

All 200 fits met the convergence criteria. Two symptom-onset outbreaks
and 13 serial-interval outbreaks had no onsets after day 0. The last
observed day had zero onsets in 25 symptom-onset outbreaks and 13
serial-interval outbreaks. The test fitted all of those series through
the cutoff. All 100 shifted fits also met the convergence criteria.
The shifted rank test rejected and saved its ranks, generating values,
counts, and diagnostics in `rank-failure.npz` in pytest's temporary
directory.

To reproduce the lag shift, copy the test to a temporary file. Add
`from dataclasses import replace` and change `model=model` in the
`fit_model` call to
`model=replace(model, serial_interval=Delay(first_lag=1, pmf_vec=[0.4, 0.6]))`.
Leave the simulator call unchanged. From the repository root run

```bash
pixi run pytest -c pyproject.toml -o addopts='' --strict-markers -m slow \
    -s /path/to/test_shifted_serial.py -k serial-interval
```
