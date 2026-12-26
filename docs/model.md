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
`0 < percentile_2_5 < median`. For either timing, set
`reproduction_number_model` to an instance created with
`ConstantReproductionNumber(prior=...)`.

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

## Replace the reproduction-number model

Use `dataclasses.replace(model, reproduction_number_model=build_reproduction_number)`
to make a new description with a custom R function. The function takes
keyword-only `n_groups` and `n_days`. When used in fitting, it returns a
finite, nonnegative PyTensor tensor with dimensions `(group, day)`.
Construction stores the callable for fitting. See the [model design](decisions/0003-model-design.md#supply-a-prior-or-replace-the-r-model)
for a weekday example.
