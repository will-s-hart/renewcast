# Validation

On 2027-01-02, `pixi run check` and `pixi run test-slow` passed on
[`a8a9faa`](https://github.com/will-s-hart/renewcast/commit/a8a9faa66768066730d58750323a79ad1a054924).
The standard suite passed 504 tests with 100% line coverage. The
[EpiEstim comparison](#pinned-epiestim-estimates) skipped by default and
passed separately with its inputs supplied. All 41 slow test cases passed.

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

### Comparison with the earlier implementation

Both implementations condition on the day-0 onsets under complete reporting,
with R = 2 on day 0 and R = 0.8 on every later observed day. The earlier
builders set `reporting_prob=1` and `switch_day=1`.
[`poisson_so`](https://github.com/will-s-hart/end-outbreak-het-symptoms/blob/65a846acb6ecddfeccd634d3373e9f248ed66c71/src/endoutbreakhet/inference.py#L298-L326),
[`poisson`](https://github.com/will-s-hart/end-outbreak-het-symptoms/blob/65a846acb6ecddfeccd634d3373e9f248ed66c71/src/endoutbreakhet/inference.py#L177-L201).

- Symptom-onset counts are `[2, 1, 2, 0]`, with the standard
  symptom-onset delays above. The means on days 1–3 are 0.5, 1.8 and
  1.2. The independent sum is
  `(log(0.5) - 0.5) + (2*log(1.8) - 1.8 - log(2)) - 1.2`.
- Serial-interval counts are `[2, 0, 2, 1, 0]`. The earlier builder
  requires the padded lag-1 representation above. Renewcast gives the
  same result with either representation. The means on days 1–4 are
  0, 0.64, 0.96 and 0.64. Day 1 has a structural zero and contributes
  exactly zero log probability. The earlier builder retains days 2–4.
  The independent sum is
  `0 + (2*log(0.64) - 0.64 - log(2)) + (log(0.96) - 0.96) - 0.64`.

The `log(2)` terms are the log factorials for the days with two onsets.
The final terms are the log probabilities of the last observed zeros.

| Timing | Earlier observed log likelihood | Renewcast | Independent sum |
|---|---:|---:|---:|
| Symptom onset | -3.7107210313156527 | -3.7107210313156527 | -3.7107210313156527 |
| Serial interval | -3.8665433803370393 | -3.8665433803370393 | -3.8665433803370397 |

Dropping the last observation gives -2.5107210313156525 for symptom-onset
timing and -3.226543380337039 for serial-interval timing in both
implementations. Both comparisons fail at the offline test's absolute
tolerance of `1e-14` log units. The tolerance allows about 22
double-precision spacings at these totals for rounding in the means,
log probabilities and short sums.

Run the following from a scratch directory. On Linux the earlier
checkout's lock selected Python 3.13.16, NumPy 2.5.3, PyMC 6.3.1,
PyTensor 3.3.3 and SciPy 1.18.1. The renewcast lock selected Python
3.14.11, NumPy 2.5.5 and SciPy 1.18.1 for the numeric likelihood.

```bash
git clone https://github.com/will-s-hart/end-outbreak-het-symptoms.git
cd end-outbreak-het-symptoms
git switch --detach 65a846acb6ecddfeccd634d3373e9f248ed66c71
PYTENSOR_FLAGS=floatX=float64 pixi run --locked python - <<'PYTHON'
from platform import python_version

import numpy as np
import pymc
import pytensor
import scipy

from endoutbreakhet.inference import _build_pymc_model
from endoutbreakhet.utils import DelayDistribution

print(
    python_version(), np.__version__, pymc.__version__, pytensor.__version__,
    scipy.__version__,
)
priors = {
    "rep_no_before": {"dist": "fixed", "value": np.float64(2)},
    "rep_no_after": {"dist": "fixed", "value": np.float64(0.8)},
}
scenarios = [
    (
        "poisson_so",
        [2, 1, 2, 0],
        {"tost": (0, [0.5, 0.5]), "inc_period": (1, [0.25, 0.75])},
    ),
    ("poisson", [2, 0, 2, 1, 0], {"serial_interval": (1, [0, 0.4, 0.6])}),
]
for model_name, counts, delays in scenarios:
    for history in (counts, counts[:-1]):
        model = _build_pymc_model(
            model_name=model_name,
            reported_incidence_vec=np.array(history),
            switch_day=1,
            delay_distributions={
                name: DelayDistribution(first_lag=lag, prob=np.array(masses))
                for name, (lag, masses) in delays.items()
            },
            priors=priors,
            reporting_prob=1,
        )
        observed_logp = model.compile_logp(vars=[model["likelihood"]])
        print(
            model_name, history, tuple(map(int, model.coords["likelihood_day"])),
            observed_logp(model.initial_point()).item(),
        )
PYTHON
```

From the renewcast checkout, run the offline comparison.

```bash
pixi run --locked pytest --no-cov tests/test_likelihood.py -k matches_earlier_model
```

## Poisson risks

The [independent simulation check](specs/poisson.md#independent-simulation)
in `tests/test_risk.py` passed in its first run recorded here. Each history
gives the onset counts and daily R from day 0 through the last observed
day $T$. Future R starts on day $T+1$.

The [delay settings above](#poisson-onset-likelihood) also apply here.
Symptom-onset rows use the standard delays unless marked “later lags.”
Serial-interval rows use the representation starting at lag 2.

For each scenario, start a fresh NumPy generator with `default_rng(42)`.
Use `simulate_outbreak` for 100,000 outbreaks from the given day-0 count
and the concatenated historical and future R paths. Keep the runs whose
onset counts match every observed day, including zeros, and count events
from day $T+1$ onward. Using the same generator, call
`simulate_continuation` for 100,000 runs with the full observed counts
and the two R paths supplied separately. Its output starts on day $T+1$.
Each pair reports onsets first and infections second. The last two
columns count runs with at least one event of each kind.

| Timing | Observed onsets | R through $T$ | Future R | Calculated risks | Matching runs | Events in matching runs | Events in direct continuations |
|---|---|---|---|---|---:|---|---|
| Symptom onset | 1 | 2 | 0.8, 0.8, 0.8 | 0.753403036 / 0.613518407 | 100,000 | 75,290 / 61,100 | 75,349 / 61,273 |
| Symptom onset | 1, 1 | 2, 0.8 | 0.4, 1.2, 0 | 0.826226057 / 0.629851315 | 19,495 | 16,059 / 12,229 | 82,614 / 62,879 |
| Symptom onset | 1, 1 | 2, 0.8 | 0.4, 1.2, 2 | 0.826226057 / 0.699407446 | 19,495 | 16,059 / 13,607 | 82,563 / 69,936 |
| Symptom onset | 1, 0 | 1.2, 0.7 | 0, 0, 0 | 0.550671036 / 0 | 86,067 | 47,294 / 0 | 54,774 / 0 |
| Symptom onset | 1, 0, 1 | 1, 0.8, 0.5 | 1.2, 1.2, 1.2 | 0.683363231 / 0.626315411 | 25,968 | 17,649 / 16,149 | 68,222 / 62,648 |
| Symptom onset | 1, 0, 0 | 0.6, 1, 1 | 0.3, 1, 1.5 | 0.312710721 / 0.164088752 | 65,376 | 20,357 / 10,657 | 31,231 / 16,484 |
| Symptom onset | 1, 0, 0, 0 | 0.8, 0.8, 0.8, 0.8 | 1, 1, 1 | 0 / 0 | 44,967 | 0 / 0 | 0 / 0 |
| Symptom onset, later lags | 1, 0, 0 | 1, 1, 1 | 0.7, 0.7, 0.7, 0.7, 2 | 0.632120559 / 0.443723635 | 100,000 | 62,978 / 44,283 | 63,091 / 44,290 |
| Symptom onset, later lags | 1, 0, 0, 1 | 1.5, 1.5, 1.5, 1.5 | 0.5, 0.5, 0.5, 0.5, 0.5 | 0.822715590 / 0.626174919 | 20,523 | 16,912 / 12,869 | 82,144 / 62,636 |
| Serial interval | 2 | 1 | 1.5, 0.2, 0.5 | 0.532333573 / 0.532333573 | 100,000 | 52,963 / 52,963 | 53,283 / 53,283 |
| Serial interval | 1, 0 | 1, 1 | 0.8, 0.8, 0.8 | 0.550671036 / 0.550671036 | 100,000 | 54,899 / 54,899 | 54,957 / 54,957 |
| Serial interval | 1, 0, 1 | 1, 1, 1.5 | 0.5, 0.2, 1 | 0.624688901 / 0.624688901 | 32,853 | 20,526 / 20,526 | 62,593 / 62,593 |
| Serial interval | 1, 0, 0 | 0.7, 0.7, 0.7 | 1.2, 1.2, 1.2 | 0.513247744 / 0.513247744 | 75,628 | 38,804 / 38,804 | 51,082 / 51,082 |

For each calculated risk $p$, the tolerance on the simulated proportion
is $4\sqrt{p(1-p)/n}$. Here $n$ is the number of matching runs or the
100,000 direct continuations, respectively. All 52 comparisons passed.
The largest difference was 1.86 standard errors, for further onsets
in direct continuations of `[1, 0]` with zero future R. Every
zero-risk comparison had exactly zero events.

### Independent enumeration of both risks

On 2027-01-01, the four deterministic cases in
`test_two_observed_onsets_against_enumeration` passed for the
[two-onset example](specs/poisson.md#two-observed-onsets). The check
enumerates the two daily infection totals through 20 and all relevant
incubation splits. The likelihood and all eight risk comparisons passed
at absolute tolerance `1e-13` with zero relative tolerance. The separate
day-4 check confirmed that changing only R on day 4 from 0 to 2 preserved
the case risk exactly and increased the transmission risk.

Run `pixi run pytest --no-cov tests/test_risk.py -k 'against_enumeration or day_four'`
to repeat the five cases.

### Matched serial-interval draws from VBD

On 2027-01-02, all six deterministic cases in
`test_serial_interval_case_risk_matches_vbd_draws` passed against the
[pinned VBD results](https://github.com/will-s-hart/renewcast/blob/a8a9faa66768066730d58750323a79ad1a054924/tests/reference/README.md#vbd-serial-interval-additional-case-risk)
and an independent sum of remaining lag weights. The three histories start
with one onset and end with one, two or three observed zeros. Each uses
fixed R draws of 0.8 and 1.5 with lag weights `[0.4, 0.6]` from day 2
and the equivalent lag-1 representation with a leading zero.
The probabilities agreed draw by draw within `1e-15` absolute tolerance
with zero relative tolerance. Both draws gave exactly zero risk once all
lags had elapsed.

Run `pixi run pytest --no-cov tests/test_risk.py -k matches_vbd_draws`
to repeat it.

## Poisson daily refits

The standard suite's `test_daily_refits` passed for symptom-onset and
serial-interval timing, each with constant R and with two R periods.
Each sequence uses seed 51, fits three consecutive prefixes, and compiles
once. The later fits reuse the compiled functions without additional
Numba compilation. At every prefix the compiled data log likelihood
agreed with an independent daily sum within `1e-10` absolute error.
The check uses R = 0.8 for the constant fit and R = 0.8 and 1.25 for the
two-period fit, with the second period starting on day 7.

The serial-interval trailing-zero check also passed at the same
tolerance. At R = 0.8, the data log likelihood matched −0.32 for
`[1, 0, 0]` and −0.80 for `[1, 0, 0, 0]`. The fit seeds were 3 and 4,
respectively.

### Sixty successive prefixes

The slow check uses the public `ModelFitter.fit` and `fit_model` calls
for each of four sequences. Fit every prefix from day 0 through the last
observed day, which ranges from 11 to 70 inclusive. Include observed
zeros. The synthetic series start with 20 onsets and use R = 1 and NumPy
seed 42. Serial-interval timing uses masses `[0.4, 0.6]` from lag 2
to reproduce the original series. [Decision 4](decisions/0004-daily-refits.md#what-was-timed)

Symptom-onset timing uses
`simulate_outbreak` with onset-to-transmission masses `[0.5, 0.5]` from
lag 0 and incubation masses `[0.25, 0.75]` from lag 1.

Both timings use constant R and two periods with the change on day 7.
Each period has an independent lognormal prior with median 1 and 2.5th
percentile 0.2. Initialize a new NumPy generator at each prefix with
the last observed day plus 1,000 for fresh fits or 2,000 for reused
fits. Add 10,000 for two periods and 20,000 for symptom-onset timing.
The public functions use these generators to draw the nutpie seeds.
Each fit uses four chains with 1,000 warmup iterations and 4,000 retained
draws per chain. The test pins these settings at the sampler call
and keeps the package's seed handling.

Count calls to `nutpie.compile_pymc_model`. Verify that all 59 updates
to each reusable fitter keep the original compiled log density and
expansion functions and that Numba starts no compilation during those
updates or their sampling runs. After the last fit, check each result's
counts and daily R coordinates through its own last observed day.
At every prefix, evaluate the compiled log density at R = 0.8, or
at 0.8 and 1.25 for two periods. Subtract the prior on log R,
then compare to an independent scalar Poisson sum with an absolute
tolerance of `1e-10` for roundoff. [Poisson likelihood](specs/poisson.md#integrate-out-infection-counts)

The short symptom-onset check gives a data log likelihood of 0 for
`[1]` and `log(0.25) - 0.25` for `[1, 1]` at R = 2 on day 0 and
R = 0.8 on day 1. Evaluate the data term directly for the one-day
history, where the change day is outside the observed range.

Compare each period's posterior mean and sample standard deviation
between fresh and reused fits. Divide each absolute gap by the square
root of the sum of the squared Monte Carlo standard errors. Report
the largest gap for each summary and period. Flag every gap above four
combined standard errors for investigation and fail the test if any
gap exceeds six. A gap of exactly six triggers only a flag.

If both methods target the same posterior and the 720 standardized
differences behave like independent standard normal draws, about 4.5%
of runs would flag at least one gap above four in absolute value.
Only about one run in 700,000 would exceed six. These rates are rough
guides to false alarms because the standard errors are estimated and
the summaries can be correlated.

Require all 480 fits to pass the [sampler checks](model.md#check-the-sampler).
Each fit must have finite diagnostics, zero divergences after warmup,
maximum R-hat at most 1.01 and minimum bulk and tail effective sample
sizes of at least 400 each.

Run both the full comparison and its short controls from the repository
root.

```bash
pixi run test-slow -s tests/test_fitting.py -k long_daily_refits
pixi run pytest --no-cov tests/test_fitting.py -k 'refit_trailing_zero or refit_symptom_onset'
```

### Recorded refit results

On 2027-01-01, all 480 fits passed the sampler limits above. The
largest posterior gap was 3.4824 combined Monte Carlo standard errors,
for the mean of the second serial-interval period on day 66. None
exceeded the flag threshold of four. Both sets of results below
reproduced to the displayed precision.

The locked environment used Python 3.14.11, NumPy 2.5.5, SciPy 1.18.1,
PyMC 6.5.1, PyTensor 3.4.1, nutpie 0.16.11, Numba 0.68.1,
ArviZ Stats 1.4.0, and xarray 2026.12.0.

Each reused sequence compiled once. Its 59 updates retained identical
compiled functions and started zero Numba compilations. Each fresh
sequence compiled 60 times. All 480 fits retained their own observations
and daily R coordinates and had zero divergences. The likelihood errors
and sampling diagnostics are aggregated over the 60 prefixes in each row.

| Timing | R periods | Fit | Max absolute log likelihood error | Max R-hat | Min bulk ESS | Min tail ESS |
|---|---:|---|---:|---:|---:|---:|
| Serial interval | 1 | Reused | 8.53e-14 | 1.001220 | 6218.81 | 9905.17 |
| Serial interval | 1 | Fresh | 1.14e-13 | 1.001255 | 6119.02 | 9892.01 |
| Serial interval | 2 | Reused | 1.14e-13 | 1.001286 | 15451.79 | 10708.34 |
| Serial interval | 2 | Fresh | 8.53e-14 | 1.001717 | 15292.93 | 10397.93 |
| Symptom onset | 1 | Reused | 8.53e-14 | 1.001192 | 6208.72 | 8776.36 |
| Symptom onset | 1 | Fresh | 1.14e-13 | 1.001447 | 6172.97 | 9298.45 |
| Symptom onset | 2 | Reused | 8.53e-14 | 1.000983 | 14640.91 | 10559.04 |
| Symptom onset | 2 | Fresh | 5.68e-14 | 1.001115 | 15184.75 | 9827.66 |

All 720 posterior gaps were below four combined Monte Carlo standard
errors. The table gives the maximum for each summary in combined
standard errors and the last observed day where it occurred.

| Timing | R periods | Period | Max mean gap (day) | Max standard deviation gap (day) |
|---|---:|---:|---:|---:|
| Serial interval | 1 | 1 | 3.3190 (67) | 2.6145 (13) |
| Serial interval | 2 | 1 | 2.6551 (69) | 2.3018 (67) |
| Serial interval | 2 | 2 | 3.4824 (66) | 2.1555 (33) |
| Symptom onset | 1 | 1 | 3.1715 (18) | 2.3273 (53) |
| Symptom onset | 2 | 1 | 2.4615 (30) | 2.9422 (16) |
| Symptom onset | 2 | 2 | 2.5700 (16) | 2.4513 (43) |

On 2027-01-02, all 480 fits again met the sampler limits and the four
reused sequences each compiled once. All 720 posterior gaps stayed below
four combined Monte Carlo standard errors. The largest was 3.4824 for
the mean of the second serial-interval period on day 66. The largest
absolute log likelihood error was `1.42e-13` against the `1e-10` tolerance.

## Recovery of constant R

The slow calibration test uses 100 independent outbreaks per timing,
with eight given day-0 onsets, complete reporting, and no subsequent
imports. Both windows end on day 6, so they include secondary
transmission and all lags from the initial cohort. For serial-interval
timing, the window includes onsets at lags 2 and 3 from the initial
cohort and transmission from later cohorts. The tests keep every
observed day through the cutoff, including zero days after an outbreak
dies out. The delays are given in the [model guide](model.md).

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

Uniform ranks can also result from a fit that conditions on only a
subset of the observations, or that simply returns the prior. The
ranks assess calibration and separate likelihood checks verify which
days are scored.

Check convergence separately for each fit. Require finite R-hat at
most 1.01, finite bulk and tail effective sample sizes of at least 400
each, and zero post-warmup divergences. A failed fit fails the test and
leaves its simulated counts, generating R, seed and available sampler
evidence in pytest's temporary directory. Failed fits are never
replaced with new replicates.

For the one-day negative control, keep the serial timing's prior and
random streams and simulate only through day 2. Move the serial interval
one day earlier solely in the fitting call. The simulator gives zero
day-1 onsets and can contribute only lag-2 mass by the cutoff. The
short window lets the shifted model fit the same counts, so the lag
error can be detected by the rank check at the same threshold.

### Recorded run

Run `pixi run test-slow -s tests/test_parameter_recovery.py -k constant`
to print both constant-R rank histograms and diagnostics. The run on
2026-12-28 used Python 3.14.11, NumPy 2.5.5, SciPy 1.18.1, PyMC 6.5.1,
and nutpie 0.16.11. Rank counts and diagnostics can differ slightly
between runs. Use the convergence and rank thresholds above to judge
the result.

| Fit | Rank counts, 0–4 | Chi-square | p-value | Max R-hat | Min bulk ESS | Min tail ESS | Divergences |
|---|---|---:|---:|---:|---:|---:|---:|
| Symptom onset | 25, 21, 15, 20, 19 | 2.6 | 0.626823 | 1.00402 | 1396.62 | 1857.27 | 0 |
| Serial interval through day 6 | 22, 19, 23, 23, 13 | 3.6 | 0.462837 | 1.00552 | 1352.92 | 1818.79 | 0 |
| Serial interval through day 2, fitted one day early | 4, 5, 10, 10, 71 | 164.1 | 1.92964e-34 | 1.00647 | 1353.95 | 1667.81 | 0 |

All 200 fits met the convergence criteria. Two symptom-onset outbreaks
and one serial-interval outbreak had no onsets after day 0. The last
observed day had zero onsets in 25 symptom-onset outbreaks and 23
serial-interval outbreaks. The test fitted all of those series through
the cutoff. All 100 shifted fits also met the convergence criteria.
The shifted rank test rejected and saved its ranks, generating values,
counts, and diagnostics in `rank-failure.npz` in pytest's temporary
directory.

On 2027-01-02, the symptom-onset ranks were `[25, 21, 15, 21, 18]`
($p=0.591833$) and the serial-interval ranks were `[22, 19, 21, 24, 14]`
($p=0.574697$). With seeds 11 and 12 respectively, both passed the
`0.005` threshold.
All 200 fits met the sampler limits, with maximum R-hat of 1.00552,
minimum bulk effective sample size of 1268.23 and minimum tail
effective sample size of 1857.27. There were zero divergences.

To reproduce the lag shift, copy the test to a temporary file and set
the last data day to 2 in the constant-R serial-interval test. Change
`model=model` in the `fit_model` call to
`model=replace(model, serial_interval=Delay(first_lag=1, pmf_vec=[0.4, 0.6]))`.
Leave the simulator call unchanged. From the repository root run

```bash
pixi run pytest -c pyproject.toml -o addopts='' --strict-markers -m slow \
    -s /path/to/test_shifted_serial.py -k 'constant and serial-interval'
```

To check sensitivity to lag 3, keep the serial cutoff at day 6 and use
`Delay(first_lag=2, pmf_vec=[0.4, 0.0, 0.6])` in the fitting call.
Moving the lag-3 mass to lag 4 made the first fit fail the likelihood's
support check because that series had onsets on day 3.

## Recovery of R before and after a change

Two fits can agree even if both assign infections to the wrong period.
For each timing, simulate 100 outbreaks with the [model guide's change
on infection day 3](model.md#change-r-on-given-days). Draw two independent
lognormal values in SciPy. Check that the first CDF is 0.5 at 1 and 0.025
at 0.2, and the second is 0.5 at 0.8 and 0.025 at 0.3. Set daily R directly
to the first draw on days 0–2 and the second on days 3–6. In particular,
an infection on day 2 still uses the first R if symptoms start on day 3.

Use seed 12801 for symptom onset and 12802 for serial interval. Keep the
same delays, eight initial onsets, complete reporting, four random streams
and sampler limits as in the [constant-R check](#recovery-of-constant-r).
Fit only the onset counts through day 6, including zeros, using
`fit_model` with the two matching priors. For each period, rank its
generating R against one random draw per chain from the corresponding
`period_reproduction_number` column. Break ties uniformly. A failed fit
stops the test and preserves evidence for both periods.

Each histogram has five bins with 20 expected ranks each. Use Pearson's
test with four degrees of freedom and reject at `p < 0.005` per histogram.
The periods share data, so their ranks may be dependent. Under exact
uniform ranks, summing the single-histogram false-rejection probabilities
(about 0.4861% each) bounds the chance of any false rejection below 1.95%
for the four new histograms and below 2.92% including both constant-R
histograms.

### Results with a change on day 3

On 2027-01-02, `pixi run test-slow -s tests/test_parameter_recovery.py`
passed all four tests with the same package versions as the constant-R
run above. Both constant-R histograms and their reported diagnostics
matched that run. All 200 two-period fits met the sampler limits.
`pixi run check` passed with 504 tests and 100% line coverage. The
EpiEstim comparison skipped without its inputs.

| Timing | Infection days | Rank counts, 0–4 | Chi-square | p-value |
|---|---|---|---:|---:|
| Symptom onset | 0–2 | 20, 19, 20, 20, 21 | 0.1 | 0.998791 |
| Symptom onset | 3–6 | 17, 25, 16, 22, 20 | 2.7 | 0.609215 |
| Serial interval | 0–2 | 23, 16, 20, 21, 20 | 1.3 | 0.861376 |
| Serial interval | 3–6 | 19, 21, 18, 19, 23 | 0.8 | 0.938448 |

The diagnostics below cover both periods across all 100 fits per timing.
The last two columns count outbreaks with no onsets after day 0 and
with zero onsets on day 6, respectively. All contributed to both ranks.

| Timing | Max R-hat | Min bulk ESS | Min tail ESS | Divergences | No later onsets | Day 6 zero |
|---|---:|---:|---:|---:|---:|---:|
| Symptom onset | 1.00548 | 3361.07 | 1990.59 | 0 | 1 | 24 |
| Serial interval | 1.00583 | 3217.38 | 2154.96 | 0 | 0 | 29 |

### Swap the fitted periods

In a temporary copy of `tests/test_parameter_recovery.py`, change only
`samples=reproduction_number_samples[:, :, period]` to
`samples=reproduction_number_samples[:, :, 1 - period]` in the call to
`_posterior_rank`. Keep the generating values, seeds and fitted model
unchanged. From the repository root run

```bash
pixi run pytest -c pyproject.toml -o addopts='' --strict-markers -m slow \
    -s /path/to/test_swapped_periods.py -k piecewise
```

Both tests failed as expected. All four histograms rejected the swap,
even though the sampler diagnostics matched the table above. Each
timing saved both columns of ranks and generating values, the onset
counts and diagnostics for all 100 outbreaks in `rank-failure.npz`.

| Timing | Generating days | Rank counts, 0–4 | Chi-square | p-value |
|---|---|---|---:|---:|
| Symptom onset | 0–2 | 19, 10, 8, 10, 53 | 71.7 | 9.93071e-15 |
| Symptom onset | 3–6 | 45, 13, 7, 14, 21 | 44.0 | 6.41578e-9 |
| Serial interval | 0–2 | 33, 10, 8, 8, 41 | 49.9 | 3.78870e-10 |
| Serial interval | 3–6 | 37, 17, 14, 8, 24 | 24.7 | 5.78022e-5 |

This control tests a complete reversal of two periods with different
priors. It does not establish sensitivity to a one-day error in the
change date. Separate marginal ranks can also miss errors in how the
two fitted values vary together.

## Shifted-gamma calendar-day delays

The check in `tests/test_shifted_gamma.py` passed in its first run
recorded here. With NumPy 2.5.5 and `default_rng(42)`, it draws two million
uniform start times followed by two million gamma durations per worked
example. It compares simulated frequencies with the uncut lag
probabilities, the probabilities conditional on the cutoff, and the
removed probability.
[Simulation protocol](specs/continuous-delays.md#independent-integration-and-simulation)
[Worked examples](specs/continuous-delays.md#checks-for-implementation)

All 42 comparisons passed within four binomial standard errors,
$4\sqrt{p(1-p)/n}$. Here $p$ is the calculated probability and $n$ is the
total number of draws, or the number retained for a conditional
probability. The largest difference was 2.94243 standard errors for
the removed probability with first lag 1, mean 2.6, standard deviation
1.5, and last lag 6.

Run `pixi run test-slow tests/test_shifted_gamma.py` to repeat the check.

### Direct density integration

On 2027-01-02, all four deterministic cases in
`test_shifted_gamma_against_quadrature` passed. The test integrates the
weighted gamma density for the
[worked examples](specs/continuous-delays.md#independent-integration-and-simulation).
Lag offsets and vector lengths matched exactly. The maximum absolute
differences were `3.03e-15` across the 19 uncut probabilities, `3.14e-15`
across the 19 conditioned probabilities and `9.09e-16` across the four
removed probabilities. All passed at `1e-13` absolute tolerance with
zero relative tolerance.

### Narrow gamma tails against base R

On 2027-01-02, both narrow-tail cases added in
[#121](https://github.com/will-s-hart/renewcast/pull/121) passed against
deterministic base R 4.5.2 references. Both used first lag 0 and standard
deviation 1. With mean 100 and a cutoff at day 108, the removed mass was
`4.070577584013e-16`. With mean 3004.6 and a cutoff at day 2999, the
retained mass was `4.166414268036e-7` and the conditioned mass on day 2998
was `0.004233550631654`. The relative tolerance was `1e-9`, with absolute
tolerance of one float64 epsilon for recovering the retained mass by
subtraction and zero absolute tolerance for the other two comparisons.

Run `pixi run pytest --no-cov tests/test_shifted_gamma.py -k 'against_quadrature or upper_tail_at_shape or lower_tail_through_day'`
to repeat the six cases.

### Pinned R references

On 2026-12-31, the four offline cases in `tests/test_shifted_gamma.py`
passed against EpiEstim 2.2-5 and primarycensored 1.6.0 for the
[four worked examples](specs/continuous-delays.md#compare-with-both-r-packages).
For each package, the test compared 19 uncut lag probabilities, the
same 19 probabilities conditional on the cutoff, and four removed
probabilities. All comparisons passed at `1e-13` absolute tolerance
with zero relative tolerance. The largest absolute errors were
`3.78e-15` for EpiEstim and `3.81e-15` for primarycensored, rounded up.
Lag offsets and vector lengths matched exactly. The references are
deterministic.

Run `pixi run pytest --no-cov tests/test_shifted_gamma.py -k against_r_references`
to repeat the comparison.

## Windowed reproduction number

On 2026-12-31, the slow check in `tests/test_estimation.py` passed for
the [six-day example](specs/windowed-reproduction-number.md#simulation).
With NumPy 2.5.5 and `default_rng(42)`, 43,763 of two million draws
from the exponential prior with mean 5 reproduced the three observed
counts in the estimation window.
The four comparisons passed within four Monte Carlo standard errors.

| Quantity | Expected | Simulated | Gap in standard errors |
|---|---:|---:|---:|
| Retained fraction | 0.02186589 | 0.02188150 | 0.151 |
| Mean of retained R | 1.07142857 | 1.06861512 | 0.951 |
| Fraction below the estimated 2.5th percentile | 0.025 | 0.02447273 | 0.707 |
| Fraction below the estimated 97.5th percentile | 0.975 | 0.97532162 | 0.431 |

Run `pixi run test-slow tests/test_estimation.py` to repeat the check.

### Pinned EpiEstim estimates

On 2027-01-01, the pytest comparison in `tests/test_epiestim.py` passed
using inputs exported from EpiEstim 2.2-5 with R 4.5.2. All window
endpoints matched exactly. The 444 posterior summaries passed at absolute
tolerance `5.01e-9` with zero relative tolerance.

| Dataset | Windows | Maximum absolute error |
|---|---:|---:|
| Flu1918 | 85 | `4.9874619e-9` |
| Measles1861 | 26 | `4.967816e-9` |

The comparison is deterministic. Use the
[input export and pytest commands](estimation.md#reproduce-the-epiestim-comparison)
to repeat it.
