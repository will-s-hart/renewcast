# Will there be another case?

An infection on or before the last observed day $T$ can cause symptoms
after $T$. Even if transmission stops today, another case can still appear.

- `compute_additional_case_risk` gives the probability of at least one
  **symptom onset** after $T$.
- `compute_additional_transmission_risk` gives the probability of at least
  one **infection** after $T$. This cannot exceed the first probability.
  For serial intervals, infection and onset coincide and the risks agree.

Both condition on the complete daily onset counts from day 0 through $T$,
the delays, and each draw's fitted and future reproduction numbers.
Include trailing zeros. For example, `[1, 1, 0]` says we observed day 2 and
saw no onsets. Omitting that zero asks about events after day 1 instead.
The [Poisson model](specs/poisson.md#risks-strictly-after-day-t) takes the
initial onsets as given, with no earlier infections or later imports.
It averages over unobserved infection days and transmission links. An
impossible onset history has no conditional risk and raises `ValueError`.
If extreme counts or fitted R cause the expected onset count on any
observed or future day to overflow, both functions raise `OverflowError`
before checking whether the history is possible. A single affected draw
stops the calculation for the whole batch.

## Choose future R

Supply `future_reproduction_number` even for a constant fit. R applies on
the day of infection. You can continue the fitted model by constructing
a future path from each draw, hold the last value or select an earlier
day's value. All values must be finite and nonnegative.

| Future R | Input |
|---|---|
| One value for everyone | Scalar |
| Shared path | DataArray with axis `day` |
| One value per draw | DataArray with axes `chain, draw, group` |
| One path per draw | DataArray with axes `chain, draw, group, day` |

Match the coordinates of the fit in their original order, including
the single group. Paths start at $T+1$ and include every day through
$T+A$ for cases or $T+A+B$ for transmission. Here $A$ is the last
onset-to-transmission lag and $B$ is the last incubation lag. For serial
intervals use the last serial lag for $A$ and zero for $B$.

## Example with one draw

For a [fitted model](model.md#fit-one-series), pass the returned `Fit` directly.
This example supplies the model, counts
and a labeled posterior directly for the [two observed onsets](specs/poisson.md#two-observed-onsets)
in the specification.

```python
from types import SimpleNamespace

import xarray as xr

import renewcast

fit = SimpleNamespace(
    model=SimpleNamespace(
        timing="symptom_onset",
        onset_to_transmission=renewcast.Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
        incubation_period=renewcast.Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
        serial_interval=None,
    ),
    onset_counts_vec=[1, 1],
    posterior=xr.Dataset(
        {"reproduction_number": (("chain", "draw", "group", "day"), [[[[2, 0.8]]]])},
        coords={"chain": [0], "draw": [0], "group": ["West"], "day": [0, 1]},
    ),
)
future_da = xr.DataArray([0.4, 1.2, 0], dims="day", coords={"day": [2, 3, 4]})
additional_case_risk_da = renewcast.compute_additional_case_risk(
    fit=fit, future_reproduction_number=future_da
)
additional_transmission_risk_da = renewcast.compute_additional_transmission_risk(
    fit=fit, future_reproduction_number=future_da
)
```

Case risk is 0.826226057 and transmission risk is 0.629851315.
Changing only day 4's R to 2 raises transmission risk to 0.699407446.
A person infected by day 1 can develop symptoms on day 3 and transmit
on day 4. Their onset already counts as a further case either way.

Both results keep the axes `chain, draw, group` and the scalar coordinate
`last_data_day`. To hold each draw's last R and get posterior case risk,
average the probabilities after pairing each draw with its own future.

```python
last_da = fit.posterior["reproduction_number"].isel(day=-1, drop=True)
posterior_case_risk_da = renewcast.compute_additional_case_risk(
    fit=fit, future_reproduction_number=last_da
).mean(("chain", "draw"))
```

## Independent checks

For known future R, [Parag et al. (2020), equation 10](https://doi.org/10.1371/journal.pcbi.1008478)
gives the probability of elimination. With complete observation, no
imports and serial intervals, its complement is both risks. Take counts
`[1, 2, 0]` on their days 1–3 (our days 0–2), lag probabilities
`[0.5, 0.3, 0.2]` starting at one day and future R fixed at 0.8.
Given no intervening cases, infectiousness on our days 3 and 4 is 0.8
and 0.4, then zero. The product of the daily probabilities of zero cases
is $e^{-0.8(0.8)}e^{-0.8(0.4)}$. The test compares its complement to
both risks within $10^{-15}$ for floating-point roundoff.

The [simulation checks](specs/poisson.md#independent-simulation) in
`tests/test_risk.py` use 100,000 runs from day 0 and 100,000 direct
continuations per scenario. Only day-0 runs matching every observed
count enter the comparison. Run `pixi run test-slow` to repeat them.
