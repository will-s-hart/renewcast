# Daily delays

Create a `Delay` from daily probabilities and the lag, in days, of the first
entry. A serial interval that starts on day 2 has no probability at lag 1 and
needs no leading zeros.

```python
from renewcast import Delay

serial_interval = Delay(first_lag=2, pmf_vec=[0.4, 0.6])
serial_interval.compute_probability(lag=2)  # 0.4
serial_interval.compute_probability(lag=1)  # 0.0
```

`Delay` checks the sum in float64. For float32 inputs, the absolute tolerance
is half the float32 epsilon (about `5.96e-8`). Summing and dividing in float32
can introduce enough rounding error to exceed that tolerance. If the error
reports a total outside the tolerance, convert finite, nonnegative weights
with a positive finite total to float64 before summing and normalizing.

```python
import numpy as np

weights_vec = np.array([0.25, 0.75 + 2.0**-23], dtype=np.float32)
weights_vec = weights_vec.astype(np.float64)
delay = Delay(first_lag=2, pmf_vec=weights_vec / weights_vec.sum())
```

To discard a tail, give the last lag to keep. The returned delay keeps its
first lag and renormalizes the retained probabilities. The second return value
is the probability removed from the original delay.

```python
delay = Delay(first_lag=2, pmf_vec=[0.30, 0.45, 0.25])
truncated, removed_mass = delay.truncate(last_lag=3)
# truncated.first_lag is 2, truncated.pmf_vec is approximately [0.4, 0.6],
# and removed_mass is 0.25.
```

## From a continuous duration

Use `Delay.from_shifted_gamma` when the duration is a whole number of days
plus a gamma-distributed time. Give the mean and standard deviation in days
before discretization or truncation. The mean includes the shift. For a
serial interval with a one-day shift and a mean of 2.6 days, the gamma
part has a mean of 1.6 days.

```python
from renewcast import Delay

serial_interval, removed_mass = Delay.from_shifted_gamma(
    first_lag=1, mean=2.6, sd=1.5, last_lag=6
)
# About 0.0271 of the probability falls after day 6.
# Among intervals of at most 6 days, about 0.2397 have lag 1.
```

The first event occurs at a uniformly distributed time within its day,
independently of the duration. A 30-hour interval starting at 06:00 ends
on the next day. Starting at 18:00, it ends two calendar days later.
The [daily probabilities](specs/continuous-delays.md) average over all
start times.

Choose a nonnegative integer `first_lag`, a greater `mean`, a positive
`sd` and an integer `last_lag` at least as large as `first_lag`.
The returned delay conditions on a calendar lag through `last_lag`,
inclusive. It preserves the relative probabilities of the retained days.
The cutoff can change the mean and standard deviation. The second result,
`removed_mass`, gives the original probability of a later lag.

For symptom-onset models, discretize `onset_to_transmission` and
`incubation_period` separately. Transmission can start at lag zero.
Incubation must start at lag one or later. For serial-interval models,
discretize the serial interval once, starting at lag one or later.

## Delay reference

```{eval-rst}
.. autoclass:: renewcast.Delay
   :members:
```
