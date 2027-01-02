# Describe a Poisson model

A `Model` describes transmission and symptom onset before fitting. The
Poisson model defaults to `transmission_variation="none"` and complete
reporting, `reporting_probability=1.0`. The first day's onsets are given
when using the model.

## Symptom-onset timing

Supply `incubation_period` (infection to onset) and `onset_to_transmission`.
Both are daily delays. The first lag must be at least 1 day for incubation
and 0 days for onset to transmission. Here a person can transmit on the day
symptoms start or the next day, and a new infection leads to symptoms one
or two days later.

```python
from renewcast import ConstantReproductionNumber, Delay, LognormalPrior, Model

reproduction_number_model = ConstantReproductionNumber(
    prior=LognormalPrior(median=1.0, percentile_2_5=0.2)
)
model = Model(
    reproduction_number_model=reproduction_number_model,
    timing="symptom_onset",
    incubation_period=Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
    onset_to_transmission=Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
)
```

The prior's median and 2.5th percentile are in secondary infections per
primary case under constant conditions. Both must be finite, with
`0 < percentile_2_5 < median`. This constant model uses one R
for every day. Both timings also support changes on given days and custom
R functions.

## Serial-interval timing

Supply only `serial_interval`, the delay from the infector's onset to the
infectee's onset. Its first lag must be at least 1 day. The following
example allows transmission two or three days after onset.

```python
serial_interval_model = Model(
    reproduction_number_model=reproduction_number_model,
    timing="serial_interval",
    serial_interval=Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
)
```

Internally this timing uses unit mass at lag 0 for incubation, so each
local infection produces an onset on the same day. The serial interval
supplies the onset-to-transmission delay with its original first lag and
all its probabilities. The `Model` keeps the supplied serial interval as
its `serial_interval` field.

## Fit one series

Start with either model above. Use one count for each consecutive day,
including days with no onsets. Day 0 is given. The [likelihood](likelihood.md)
uses every day after that, including zeros at the end of the series.

```python
from numpy.random import default_rng

from renewcast import fit_model

onset_counts_vec = [1, 0, 1, 2, 0, 1]
fit = fit_model(model=model, onset_counts_vec=onset_counts_vec, rng=default_rng(42))
serial_fit = fit_model(
    model=serial_interval_model, onset_counts_vec=onset_counts_vec, rng=default_rng(42)
)
print(fit.diagnostics_ds)
print(fit.posterior["reproduction_number"].mean(("chain", "draw")))
```

Each `Fit` keeps the original `model`, a copy of `onset_counts_vec` and the
ArviZ results in `inference_data`. The `posterior` dataset gives daily R on
the **infection day** with axes `chain, draw, group, day`. Here the single
group has index 0 and days run from 0 to 5. To ask about
[further onsets or infections](risk.md), pass the fit and a choice of
future R to either risk function.

Negative, fractional or missing counts raise an error. The fitter also
rejects a positive count on any day after day 0 when a local onset is
impossible. A zero on such a day is certain for every R and leaves the
likelihood unchanged. On a day when a local onset is possible, an observed
zero is less likely at higher constant R.

With only day 0 or all counts zero, the posterior for constant R equals
its prior. This also happens with positive day-0 counts if the series ends
before the first possible local onset. The sampler checks can pass because
they assess how well the chains sampled the posterior, even when that
posterior is just the prior.

- With symptom-onset timing, take counts `[2, 0, 0]`, transmission
  probabilities `[0.5, 0.5]` at lags 0 and 1, and incubation probabilities
  `[0.25, 0.75]` at lags 4 and 5. The two initial cases can infect others
  on days 0 and 1. The earliest local onset is on day 4, from an infection
  on day 0 after four days of incubation. The observed zeros through day 2
  leave the prior unchanged, as would a zero on day 3. A zero on day 4
  gives more support to lower R values.
- With the serial interval above, one day-0 onset can directly cause a
  local onset only on day 2 or 3. A zero on day 1 leaves the prior unchanged.
  A positive count on day 1 is impossible, and a zero on day 2 gives more
  support to lower R values.

### Supply labeled days

Both `fit_model` and `ModelFitter.fit` require an xarray `DataArray` to have
a single `day` dimension with consecutive integer coordinates from 0.
Other array-like inputs are read by position, with the first value on day 0.
For example, passing a pandas Series indexed `[0, 1, 5]` or its values would
place the last count on day 2. Check the index before passing the values, or
carry the index into a `DataArray` so the fitter can detect the gap.

```python
import pandas as pd
import xarray as xr

series = pd.Series([1, 0, 1], index=[0, 1, 5])
counts_da = xr.DataArray(series.to_numpy(), dims="day", coords={"day": series.index})
# Raises ValueError because days 2 through 4 are missing.
fit_model(model=model, onset_counts_vec=counts_da, rng=default_rng(42))
```

### Check the sampler

PyMC builds the model and nutpie runs four chains, each with 1,000 warmup
iterations and 1,000 retained draws. The fitter issues a `RuntimeWarning`
if the following checks fail. Inspect the chains and model before using
the results. The checks summarize the sampled parameters, so a constant R
is checked once despite appearing on every day.

| Field in `fit.diagnostics_ds` | Check |
|---|---|
| `max_r_hat` | Largest rank-normalized R-hat is at most 1.01 |
| `min_bulk_effective_sample_size` | Smallest bulk effective sample size is at least 400 |
| `min_tail_effective_sample_size` | Smallest tail effective sample size is at least 400 |
| `n_divergences` | No divergences after warmup |

The effective sample size threshold corresponds to 100 per chain.
For individual draws see `fit.inference_data.sample_stats`.

### Change R on given days

Give each period an independent lognormal prior. A change day belongs to
the new period. For these six days the first R applies on days 0–2 and
the second on days 3–5.

```python
from dataclasses import replace

from renewcast import PiecewiseReproductionNumber

piecewise_model = replace(
    model,
    reproduction_number_model=PiecewiseReproductionNumber(
        change_days_vec=(3,),
        priors=(
            LognormalPrior(median=1.0, percentile_2_5=0.2),
            LognormalPrior(median=0.8, percentile_2_5=0.3),
        ),
    ),
)
piecewise_fit = fit_model(
    model=piecewise_model, onset_counts_vec=onset_counts_vec, rng=default_rng(42)
)
```

Supply strictly increasing change days from day 1 through the last
observed day. The sampled values are available by `period` in
`piecewise_fit.posterior["period_reproduction_number"]`.

### Refit as each day arrives

Create one `ModelFitter` for a constant or piecewise R model. Pass the
**full series from day 0** to each call, including any new days with zero
onsets. Here the observed zero on day 3 adds information because an onset
on day 0 can cause one three days later.

```python
from renewcast import ModelFitter

rng = default_rng(42)
fitter = ModelFitter(model=serial_interval_model)
through_day_2 = fitter.fit(onset_counts_vec=[1, 0, 0], rng=rng)
through_day_3 = fitter.fit(onset_counts_vec=[1, 0, 0, 0], rng=rng)
```

The first call compiles the model. Later calls reuse the compiled functions,
update the observed counts and their contributions to expected onsets, and
start fresh chains with the same settings and diagnostics as `fit_model`.
Each result keeps its own observations and daily R draws. For example,
`through_day_2.posterior["reproduction_number"]` still ends on day 2.

For piecewise R, every change day must be in the first series and each
update. A change on day 7 puts day 7 in the new period, so start with at
least eight counts. Create a new fitter if you change the timing, delays,
priors or period definitions. Use `fit_model` for a custom R function or
a single fit. Each `fit_model` call compiles a fresh model.

### Fit a custom weekly pattern

The function runs inside the PyMC model and supplies its own priors.
Use continuous parameters suitable for nutpie. Leave the name
`reproduction_number` for the fitter. Here day 0 is Monday and R halves
on weekends.

```python
import pymc
import pytensor.tensor as tensor


def build_weekly_reproduction_number(
    *, n_groups: int, n_days: int
) -> tensor.TensorVariable:
    weekday = pymc.LogNormal("weekday_reproduction_number", mu=0.0, sigma=0.5)
    day_vec = tensor.arange(n_days)
    return tensor.broadcast_to(
        weekday * tensor.where(day_vec % 7 < 5, 1.0, 0.5), (n_groups, n_days)
    )


weekly_model = replace(
    model, reproduction_number_model=build_weekly_reproduction_number
)
weekly_fit = fit_model(
    model=weekly_model, onset_counts_vec=[1, 0, 1, 2, 0, 1, 0, 0], rng=default_rng(42)
)
```

Return a finite, nonnegative tensor of shape `(n_groups, n_days)`.
A draw that gives zero mean for a positive count has zero likelihood.
Before sampling, the fitter checks for days when R is fixed at zero.
In the symptom-onset example, incubation takes at least one day, so
only an infection on day 0 can cause a day-1 onset. Fixing R at zero
on day 0 rules out that onset, whatever R is on later days. The fitter
recognizes this zero in a fixed mask, a `tensor.set_subtensor` assignment
or a path built with `tensor.concatenate([tensor.zeros((1, 1)), later_by_group], axis=1)`.

A zero at the initial parameter values alone does not rule out a day.
The check cannot resolve every symbolic constraint, so make sure the
prior allows a path that can explain the observations.
