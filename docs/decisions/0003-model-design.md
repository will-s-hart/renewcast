# 3. How to put a model together

**Proposed in [issue 2](https://github.com/will-s-hart/renewcast/issues/2).**
Merging approves the design. The examples show a future interface.

## Choice

Use one frozen `Model` dataclass with replaceable parts. Supply observations
when fitting and future R when asking about risk. This lets an analyst compare
two futures without fitting twice.

| Design | Changing timing | Adding a new R model |
|---|---|---|
| One fit function per combination of timing and R model | Choose another function with its own arguments | Add a function for each timing |
| One model assembled from parts | Change the timing and its delays | Supply one function that returns daily R |

Separate functions have shorter argument lists and can rule out invalid
combinations by construction. We recommend the second design because both
timings can use the same likelihood, simulator and risk calculation. Its cost
is checking combinations when building the model. Revisit the choice if a new
model family needs observations or outputs that the shared interface cannot
describe.

## Fit once, choose a future for each risk

```python
from numpy.random import default_rng

import renewcast

reproduction_number_model = renewcast.ConstantReproductionNumber(
    prior=renewcast.LognormalPrior(median=1.0, percentile_2_5=0.2)
)
model = renewcast.Model(
    reproduction_number_model=reproduction_number_model,
    timing="symptom_onset",
    incubation_period=renewcast.Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
    onset_to_transmission=renewcast.Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
)
fit = renewcast.fit_model(
    model=model, onset_counts_vec=[1, 0, 1, 2, 0, 1], rng=default_rng(42)
)
additional_case_risk_da = renewcast.compute_additional_case_risk(
    fit=fit, future_reproduction_number=0.8
)
```

The M1 model is case-driven. It takes the first day's onsets as given, uses
Poisson transmission (`transmission_variation="none"`) and assumes complete
reporting (`reporting_probability=1.0`). These choices belong to the model.
Require both delays above for `"symptom_onset"` and just the serial interval
for `"serial_interval"`. Reject other combinations at construction.
The fit keeps the model, observed counts and ArviZ results together.

Each draw gives the probability of at least one more onset, conditional on
the onset history through day 5, that draw's parameters and R fixed at 0.8
from day 6 onward. Average the probabilities over chains and draws for the
posterior risk.

### Choose future R

Always supply `future_reproduction_number`, even for a constant fit.
To hold each draw's last R, take the last day from the fit's xarray
posterior dataset. This keeps the chain, draw and group coordinates.

```python
last_reproduction_number_da = fit.posterior["reproduction_number"].isel(
    day=-1, drop=True
)
additional_case_risk_da = renewcast.compute_additional_case_risk(
    fit=fit, future_reproduction_number=last_reproduction_number_da
)
```

Select an earlier day instead to return to that day's R. Keep each value
paired with its fitted history. Substituting the posterior mean for every
draw can change the average risk.

Supply a scalar or an xarray DataArray with the axes in the array order
table. All values must be finite and nonnegative. A shared value or path
applies to all draws and groups. A value without a day axis applies to
every future day. Paths start at $T+1$ and cover consecutive days through
at least the last day the risk calculation needs. Reject gaps and short
paths. For per-draw inputs, check that the chain, draw and group coordinates
match the fit exactly, including their order, before stacking draws.
See [risk conventions](0002-risk-conventions.md).

### Change timing

```python
serial_interval_model = renewcast.Model(
    reproduction_number_model=reproduction_number_model,
    timing="serial_interval",
    serial_interval=renewcast.Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
)
```

Pass this model to the same `fit_model`. Internally set incubation to unit
mass at lag 0. Each local infection now produces an onset on the same day,
so nobody remains incubating. The delay from the infector's onset to
transmission is therefore the interval between the two onsets. Put the
serial interval in the onset-to-transmission slot. The example allows
transmission two or three days after onset.

### Supply a prior or replace the R model

Put each prior on the part that owns the parameter. For constant R the
median and 2.5th percentile are on the original scale, in secondary
infections per primary case under constant conditions. For a lognormal
prior require finite values with `0 < percentile_2_5 < median`. For piecewise
R, supply one independent prior per period. A change day is the first day of the new
period. Give delay means and standard deviations in days and reporting
probabilities as fractions. The example values are illustrative.

For a custom R model the fitter calls a keyword-only function inside a PyMC
model with `group` and `day` coordinates. The function owns its priors and
returns a finite, nonnegative tensor of shape `(n_groups, n_days)`. The fitter
registers it as `reproduction_number`. Here day 0 is Monday and the standard
deviation of natural log weekday R is 0.5. The example shares one weekday
value across groups.

```python
from dataclasses import replace

import pymc
import pytensor.tensor as tensor


def build_weekly_reproduction_number(
    *, n_groups: int, n_days: int
) -> tensor.TensorVariable:
    """Halve weekday R on Saturday and Sunday."""
    weekday_reproduction_number = pymc.LogNormal(
        "weekday_reproduction_number", mu=0.0, sigma=0.5
    )
    day_vec = tensor.arange(n_days)
    return tensor.broadcast_to(
        weekday_reproduction_number * tensor.where(day_vec % 7 < 5, 1.0, 0.5),
        (n_groups, n_days),
    )


weekly_model = replace(
    model, reproduction_number_model=build_weekly_reproduction_number
)
```

Simulation and risk use numeric R values. They never call the PyMC function.
To continue a custom model, construct the future path from each draw's
fitted parameters and any future covariates. For the weekly example with
data through Saturday (day 5), use half that draw's
`weekday_reproduction_number` on Sunday (day 6) and its full value on
Monday (day 7). Repeat the weekly pattern for each group over the required
days. For a stochastic model, sample future changes conditional on each
draw's final state using an explicit `rng`.

## Days and lags

Day 0 starts the data. The last day $T$ is `n_days - 1`, including trailing
zeros. There is no earlier local history or further importation in M1.
$R_t$ applies on the day of infection. In the symptom-onset model, first
count today's onsets from earlier infections or the given day-0 count.
Those people can transmit today, but new infections cannot produce onsets
until tomorrow at the earliest. In the serial-interval model only earlier
onsets can cause today's infections. In both models a child's onset
strictly follows its parent's onset.

A zero on day 0 is valid if all later counts are zero. Reject an impossible
history before fitting and identify the first impossible day. Examples
include an onset on day 1 with no initial onsets, or with a serial interval
starting at lag 2. The [Poisson specification](https://github.com/will-s-hart/renewcast/issues/3)
will cover zero counts and zero infectiousness in the likelihood.

`Delay` stores a nonempty vector of finite, nonnegative daily probabilities
summing to one and an explicit integer `first_lag`. Entry `pmf_vec[i]` belongs
to lag `first_lag + i`. Mass outside the vector is zero. Later starts are
valid. When truncating a tail, preserve the offset, report the mass removed
and rescale the retained probabilities to sum to one. Reject truncation
that leaves no mass.

| Delay | Earliest allowed first lag in days |
|---|---|
| `incubation_period` | 1 for symptom onset, 0 only for the internal serial-interval reduction |
| `onset_to_transmission` | 0 |
| `serial_interval` | 1 |
| `generation_time` | 1, from the infector's incubation and onset-to-transmission lags |
| `onset_to_report`, `infection_to_report` | 0 for a directly specified delay |

When composing delays, add first lags. For example, a report following
symptoms cannot precede the end of incubation. Reporting delays are reserved
for later models.

## Array order

| Quantity | Axes in order |
|---|---|
| `pmf_vec` | lag |
| `onset_counts_vec` | day |
| `onset_counts_by_group`, `reproduction_number_by_group` | group, day |
| `reproduction_number_by_group_samples`, `onset_counts_by_group_samples` | draw, group, day |
| Posterior daily R in xarray | chain, draw, group, day |
| `future_reproduction_number`, shared value | scalar |
| `future_reproduction_number`, shared path | day |
| `future_reproduction_number`, value per draw and group | chain, draw, group |
| `future_reproduction_number`, path per draw and group | chain, draw, group, day |
| `additional_case_risk_da` for one $T$ | chain, draw, group, with scalar coordinate `last_data_day` |

Promote a single series to one row at entry. Keep that group axis even for
one group. M1 fits one group. Days are consecutive, counts are nonnegative
integers and a missing day is an error. For numeric calculations stack
chains in order, with draws varying fastest within each chain. Use the same
order for every variable and restore both coordinates on return. For
simulations the draw axis indexes runs.

## Module boundaries

Under `src/renewcast/`, these are the allowed direct imports within the
package. No module imports through the package root.

| Module | May import | Responsibility |
|---|---|---|
| `delays.py` | none | Validate, discretize and apply lag weights |
| `model.py` | `delays` | Model descriptions, priors and timing reduction |
| `results.py` | `model` | Fit data and conversions between xarray and numeric arrays |
| `likelihood.py` | `model`, `delays` | All likelihood terms, including the PyMC and numeric forms |
| `simulation.py` | `model`, `delays`, `results` | Simulate directly from the generative model with `rng` |
| `risk.py` | `model`, `delays`, `results`, `simulation` | All risk formulas and simulation estimators |
| `estimation.py` | `model`, `delays` | Fast windowed R estimate for a fixed serial interval |
| `fitting.py` | `model`, `results`, `likelihood` | Build R, fit and diagnose |
| `__init__.py` | all above | Export the public interface |

The [fast estimator](https://github.com/will-s-hart/renewcast/issues/6)
takes a gamma prior directly, for example
`prior=renewcast.GammaPrior(mean=5.0, sd=5.0)`. Define this prior in
`model.py`. Both inputs are finite and positive, in secondary infections
per primary case. This route needs neither a `Model` nor a PyMC fit.

Likelihood and risk share the operation that applies a delay to a series
in `delays.py`, including its first lag. Each computes expected infections
by multiplying the resulting infectiousness by daily R. Simulation draws
events directly so it can independently check both calculations.

Require 100% line coverage in **`likelihood.py` and `risk.py`**, including
their private helpers. Keep PyMC, PyTensor and nutpie imports local to
fitting and symbolic likelihood functions. Importing renewcast, simulating
or computing risk must work without loading PyMC.

## Checks for builders

With one onset on day 0, use the example delays, R of 2 on day 0 and 0.8
thereafter. The seed should cause a mean of `2 × 0.5 = 1` infection that
day and `0.8 × 0.5 = 0.4` on day 1. Allocating each day's infections across
the two incubation lags gives **0.25, 0.85, 0.30** direct offspring onsets
on days 1 through 3. With the serial interval, expect **0.32, 0.48** on
days 2 and 3. Count only direct offspring. Check each simulated mean
within four Monte Carlo standard errors using the Poisson variance.
This allows for sampling noise across several comparisons. Check lag
offsets and the round trip from named dimensions to arrays and back
exactly, including a single group.
