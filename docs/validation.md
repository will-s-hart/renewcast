# Validation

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
The full outbreak check lets descendants transmit as well. Run
`pixi run test-slow` for the fixed-seed checks in `tests/test_simulation.py`.
