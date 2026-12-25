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

```{eval-rst}
.. autoclass:: renewcast.Delay
   :members:
```
