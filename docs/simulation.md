# Simulating infections and symptom onsets

## Start with a given number of onsets

Suppose one person develops symptoms on day 0. People can transmit on
their onset day or the next day with equal weight. Each new infection
leads to symptoms one or two days later. Use R of 2 on the first day
and 0.8 on each of the next three days.

```python
from numpy.random import default_rng

from renewcast import Delay, simulate_continuation, simulate_outbreak

incubation_period = Delay(first_lag=1, pmf_vec=[0.25, 0.75])
onset_to_transmission = Delay(first_lag=0, pmf_vec=[0.5, 0.5])

infection_counts_by_group_samples, onset_counts_by_group_samples = simulate_outbreak(
    timing="symptom_onset",
    incubation_period=incubation_period,
    onset_to_transmission=onset_to_transmission,
    initial_onset_count=1,
    reproduction_number_vec=[2, 0.8, 0.8, 0.8],
    n_draws=100_000,
    rng=default_rng(762),
)
assert onset_counts_by_group_samples.shape == (100_000, 1, 4)
```

Each row is an independent run of the [Poisson model](specs/poisson.md)
for one group. R applies on the infection day. Today's onsets can transmit
today, including the given onset on day 0. The infection counts include
only local infections. Events beyond the last day of the R path are
omitted. To reproduce a simulation, start a new generator with the same seed.

For serial intervals, supply only the delay between parent and child
onsets. The given onset on day 0 remains separate. Every local infection
and its onset occur on the same day.

```python
infection_counts_by_group_samples, onset_counts_by_group_samples = simulate_outbreak(
    timing="serial_interval",
    serial_interval=Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
    initial_onset_count=1,
    reproduction_number_vec=[2, 0.8, 0.8, 0.8],
    n_draws=100_000,
    rng=default_rng(128),
)
assert not infection_counts_by_group_samples[:, 0, :2].any()
```

## Continue from observed onsets

Suppose exactly one person developed symptoms on each of days 0 and 1.
If transmission stops at the end of day 1, can there still be more onsets?

```python
infection_counts_by_group_samples, onset_counts_by_group_samples = (
    simulate_continuation(
        timing="symptom_onset",
        incubation_period=incubation_period,
        onset_to_transmission=onset_to_transmission,
        onset_counts_vec=[1, 1],
        reproduction_number_vec=[2, 0.8],
        future_reproduction_number_vec=[0, 0, 0],
        n_draws=100_000,
        rng=default_rng(512),
    )
)
assert not infection_counts_by_group_samples.any()
print(onset_counts_by_group_samples[:, 0, :].mean(axis=0))
```

The output starts on day 2. People already infected can develop symptoms
on days 2 and 3, with [expected counts](specs/poisson.md#two-observed-onsets)
of 0.95 and 0.60. By day 4 the incubation period has elapsed for everyone
infected through day 1.

Supply every observed day, including trailing zeros. The simulator fixes
these counts, draws pending onsets from earlier infections and lets people
with observed or simulated onsets transmit according to the future R path.
Both calls assume complete reporting, no other initial infections and no
later imports.

```{eval-rst}
.. autofunction:: renewcast.simulate_outbreak

.. autofunction:: renewcast.simulate_continuation
```
