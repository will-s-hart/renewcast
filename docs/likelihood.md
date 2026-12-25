# Conditional Poisson onset likelihood

The likelihood conditions on the first day's symptom onsets, the two
delays, and a daily reproduction number path for one group. The counts
are assumed fully observed, with no earlier local infections, people
already incubating at the start, or later imports. Supply a count and an
R value for each day starting at day 0, including trailing zero counts.
Both functions reject masked onset counts. The numeric function also
rejects masked R values. Supply the missing observed counts and daily R
values before evaluating the likelihood.

`renewcast.likelihood.compute_poisson_log_likelihood` evaluates the
[Poisson specification](specs/poisson.md#integrate-out-infection-counts)
with numeric daily R. For example, the following gives
`log(0.25) - 0.25`:

```python
from renewcast import Delay
from renewcast.likelihood import compute_poisson_log_likelihood

log_likelihood = compute_poisson_log_likelihood(
    onset_counts_vec=[1, 1],
    reproduction_number_vec=[2.0, 0.8],
    timing="symptom_onset",
    onset_to_transmission=Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
    incubation_period=Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
)
```

R multiplies infectiousness on the day of infection, before incubation
shifts the expected infections to onset days. With
`timing="serial_interval"`, supply `serial_interval` with a first lag of
at least one day. The calculation uses unit mass at incubation lag zero
so infections and onsets fall on the same day.

`renewcast.likelihood.build_poisson_log_likelihood` takes the same observed
counts and delays with a one-dimensional PyTensor expression for daily R
and builds a scalar PyTensor expression suitable for a PyMC potential.

The sum starts on day 1, so a history with only day 0 has log likelihood
zero. A zero onset count contributes minus its expected count. A positive
count with zero expectation makes the history's log likelihood negative
infinity for the supplied R path.
