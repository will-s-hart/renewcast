# A local app for one onset series

This proposal addresses [issue #38](https://github.com/will-s-hart/renewcast/issues/38).
Only a maintainer merge approves the scope. There is no seven-day default.
The app is outside 0.1 and has no release target.

An analyst has daily counts through the last observed day $T$, including
days with no symptom onsets. How has R varied over recent windows? Under
a stated assumption about future R, how likely is at least one more
onset or infection after $T$?

Use the same checked counts in two separate analyses.

- [Window estimates](../estimation.md) use a serial interval and a
  gamma prior. Show the data and uncertainty for each window.
- [Fit one Poisson model](../model.md#fit-one-series) with symptom-onset
  timing and constant R. Use that fit and an explicit choice of
  [future R](../risk.md#choose-future-r) for both risks.

The window summaries cannot supply the joint draws needed by the risk
calculation. Each analysis must be reproducible with direct package calls.
