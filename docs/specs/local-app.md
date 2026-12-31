# A local app for one onset series

## Recommendation for [issue #38](https://github.com/will-s-hart/renewcast/issues/38)

Use Shiny for Python (Core) and Matplotlib. Give one analyst a local
browser page with one series of daily symptom onsets and two actions.

- **Estimate R over windows** for a quick view of how transmission has
  changed. Use a fixed serial interval.
- **Fit for risk** to ask about another onset or infection after the
  last observed day. Fit a symptom-onset model once, then let the analyst
  change future R without fitting again.

Either action works on its own. Overlapping windows share observations.
Their estimates cannot supply the joint draws for the symptom-onset fit.

Only a maintainer merge approves this scope. There is no seven-day default.
The app is [outside 0.1](../roadmap.md#outside-01) with no release target.
The installation commands and controls below are proposed.

## Try one series

### Check the data

Choose **Load example** or paste two columns of comma-separated values.

```text
day,onset_counts
0,2
1,0
2,1
3,1
4,0
5,1
```

Show a table and daily bars, including zeros. Ask the analyst to confirm
six observed days, five onsets and a last complete day of $T=5$
(`last_data_day`). Use onset dates. If recent reports are incomplete,
choose a cutoff with complete observations. Require consecutive integer
days from 0 in order and nonnegative integer counts. Reject extra
columns, missing values, gaps and duplicates. Point to the row and
field to correct. Never fill gaps with zeros.

Both analyses assume Poisson transmission, known delays, complete
observation and no depletion of susceptibles. For each [delay](../delays.md),
enter an integer first lag in days and a vector of finite nonnegative
probabilities summing to one. Preview the lag beside each probability.
Preserve offsets and leading zeros. Use the package's validation and
show its errors without silently rescaling. Clear the synthetic example
settings when switching to the analyst's own series.

### Fit for risk

Use [`fit_model`](../model.md#fit-one-series) with `timing="symptom_onset"`
and a `ConstantReproductionNumber`. Take day 0 as given, with no earlier
local infections, other people already incubating or later imports.
People can transmit from symptom onset onward. Every infection leads
to one onset. R applies on the day of infection.

| Control | Example | Check |
|---|---|---|
| Onset to transmission | 0.5, 0.5 from lag 0 | First lag at least 0 |
| Incubation period | 0.25, 0.75 from lag 1 | First lag at least 1 |
| `LognormalPrior` for R | Median 1, 2.5th percentile 0.2 | Both finite and positive, percentile below median |
| Random seed | 42 for `numpy.random.default_rng` | Nonnegative integer |

The [likelihood](poisson.md#integrate-out-infection-counts) uses every
day from 1 through $T$. A zero contributes information when onsets
were possible. A positive count with no possible source stops the fit
at the first such day. With only day 0 or all counts zero, flag that
the data give no information on R.

Show the posterior mean R and central 95% credible interval, about
**0.92 (0.31–1.97)** in one run. This is a single estimate for the
whole series in secondary infections per primary case under constant
conditions. Show all four [sampler diagnostics](../model.md#check-the-sampler)
and any warnings. If a diagnostic fails or is missing, flag the fit,
explain which check failed and withhold risk calculations.

### Choose future R

Leave the choice blank, even for the example. Enable **Calculate risks**
only after a successful fit and an explicit selection.

- **Fix R after the cutoff.** Enter one finite nonnegative number,
  for example 0.8 from day 6 onward. Pass it as `future_reproduction_number`.
- **Hold each draw's last R.** Pass
  `fit.posterior["reproduction_number"].isel(day=-1, drop=True)`
  with its chain, draw and group coordinates intact.

Call [`compute_additional_case_risk` and
`compute_additional_transmission_risk`](../risk.md) with the same
`fit` and choice. Each probability conditions on counts through $T$,
delays, fitted R and that future, averaging over unobserved infection
times and transmission links. Average the probabilities over chains and
draws. Substituting the posterior mean R can change both answers.

The same fit gives these probabilities of at least one event
**strictly after day 5**.

| Future R | Symptom onset | Infection |
|---|---:|---:|
| Fixed at 0.8 | 68.0% (48.9–88.0%) | 56.0% (42.3–74.0%) |
| Fixed at 0 | 52.3% (23.8–82.1%) | 0% (0–0%) |
| Hold each draw | 67.3% (34.8–93.3%) | 56.5% (20.4–91.5%) |

Show the selected scenario and cutoff with both results. Parentheses
give the 2.5th and 97.5th percentiles of the draw-specific probabilities.
They describe uncertainty about risk given the delays and scenario.
The event itself either happens or does not. Even if transmission
stops, someone infected by day 5 can still develop symptoms.

### Estimate R over windows

For a quick comparison, enter a serial interval with probabilities
0.125, 0.5 and 0.375 from lag 1. Choose three-day windows starting
on day 1, advancing one day at a time. Supply a `GammaPrior` with
mean and standard deviation both 5. Require finite positive prior
inputs, a first lag of at least 1 and whole windows within days 1
through $T$, counting both endpoints.

Call [`fit_windowed_reproduction_number`](../estimation.md) with
`windows=[(1, 3), (2, 4), (3, 5)]`. Each window takes all earlier
counts as given, assumes constant R and no imports within the window,
and starts from the same prior. Reject a positive count with zero
infectiousness within any requested window. When both total onsets
and total infectiousness are zero, label the estimate as the prior.

Plot the means with central 95% credible intervals against the end day
and mark R = 1. Tabulate the start and end days, onset count,
infectiousness, mean, standard deviation and both interval limits.
Days 3–5 contain two onsets and total infectiousness 2.375. Mean R is
1.17, standard deviation 0.67 and the interval is 0.24–2.81. Values
on both sides of 1 remain plausible. The window, prior and timing
assumptions differ from the fit for risk.

## Why this interface

The [original request](https://github.com/will-s-hart/renewcast/issues/32)
points to two R Shiny apps. These comparisons use published descriptions.
No third-party app was run or its code reused.

| App | What the analyst does | Choice for renewcast |
|---|---|---|
| [End-of-outbreak app](https://github.com/nabury/End_of_outbreak_app) (MIT) | Run downloaded R code with five libraries. Explore two outbreaks, supply outbreak and serial-interval CSVs, download probabilities. | Offer a worked example and downloadable results. Label the probability of a further event explicitly to avoid confusing it with its complement. Leave contact tracing out. |
| [EpiEstimApp](https://github.com/jstockwin/EpiEstimApp) (MIT) | [Install from GitHub in R and launch in a browser](https://github.com/jstockwin/EpiEstimApp/wiki). Estimate transmission from counts and serial-interval information, including censored data. | Give one launch command and a fixed delay preview. Estimating the interval from pairs would add a separate inference problem. |
| [EpiParam](https://doi.org/10.1186/s12911-026-04032-9) (software license unverified) | Install R dependencies and run locally. Try mock data, inspect inputs and see R with uncertainty across time. User feedback prompted simpler setup and clearer validation. | Test installation with a new user and put input errors beside the data. Keep individual records out. |

### Library choice

All three options can call renewcast directly. The main design
question is how to keep the page responsive during a fit.

| Python option | Installation and plots | Handling a fit and maintaining the app |
|---|---|---|
| [Shiny Core](https://pypi.org/project/shiny/) (MIT) | Install `shiny` and [Matplotlib](https://matplotlib.org/stable/project/license.html) (PSF-based license). [Render figures](https://shiny.posit.co/py/api/core/render.plot.html) beside accessible tables. | Explicit button events and [background tasks](https://shiny.posit.co/py/docs/nonblocking.html) separate edits from sampling. We must manage a worker process and its shutdown. |
| [Streamlit](https://pypi.org/project/streamlit/) (Apache-2.0) | Install `streamlit` and Matplotlib for [the same plots](https://docs.streamlit.io/develop/api-reference/charts/st.pyplot). | [Forms](https://docs.streamlit.io/develop/concepts/architecture/forms) make a short input page easy. Across script reruns we would need to track submitted values separately from edits, manage fit state and disable [usage statistics](https://docs.streamlit.io/develop/api-reference/configuration/config.toml). |
| [Dash](https://pypi.org/project/dash/) (MIT) | Install `dash` for interactive Plotly charts. | Linked charts could help compare many scenarios. Its documented local [background callback](https://dash.plotly.com/background-callbacks) option adds DiskCache and writes results to disk, bringing cleanup work for sensitive data. |

Choose Shiny for explicit control over when work starts and for an
in-memory fit per session. Static plots and labeled tables suffice for
one series. Revisit Dash if linked views become central, or Streamlit
for a window-only tool. Verify dependency licenses and supported Python
versions again when packaging.

### Local use and response time

Offer an optional app installation in a fresh Python environment
supported by renewcast. Keep the base package usable without the
interface. Mirror the app dependencies in a Pixi feature and lock
them with the project.

```sh
python -m pip install "renewcast[app]"
python -m renewcast.app
```

[Launch the browser](https://shiny.posit.co/py/api/core/run_app.html)
and print the loopback address as a fallback. Bind only to loopback,
serve assets locally, disable telemetry and keep counts and results
out of logs, shared caches and persistent app storage. Offer an explicit
CSV download per analysis with the settings, cutoff, package version,
seed and diagnostics where applicable. Explain that the user keeps the
original input separately. Stop the app with Ctrl+C.

On [the package used here](https://github.com/will-s-hart/renewcast/commit/c1123f02628660a6be19ef32a216421103499912)
the three windows took 0.28 ms, the first fit 6.06 s and the two risks
together 135 ms at future R of 0.8. The fit includes compilation with
empty PyTensor and Numba caches, four chains and 1,000 warmup plus 1,000
retained draws per chain. The other timings are medians of 101 calls
after one warmup. These measure package calls on the example and exclude
the interface.

- Start a Shiny extended task only on **Fit for risk**. Run the fit
  in a separate process so sampling leaves the page responsive. Show
  elapsed time, prevent duplicate fits and stop the worker on shutdown.
- Keep the checked inputs with each result. Data edits invalidate both
  analyses, window edits only the windows, and fit edits the fit and
  risks. Clear future choices on a new fit. Scenario edits clear both
  risks but keep the fit. Discard late results for superseded inputs.
- Defer date parsing, file imports, other models, daily refits and
  time-varying future paths.

## Checks before accepting an app

### Check the example independently

Use the existing [Poisson specification](poisson.md) and
[window likelihood](windowed-reproduction-number.md). These checks
belong in tests, leaving all model calculations in the package.

1. **Observed days.** Write $r$ for fitted `reproduction_number` in
   one draw. Each parent contributes half of $r$ on each of two
   infection days. Allocate a quarter of each contribution to onset
   one day later and the rest two days later. At lags 1, 2 and 3 this
   gives weights $0.125$, $0.375+0.125$ and $0.375$. Applying them to
   the earlier counts gives conditional onset means
   $r(0.25,1,0.875,0.625,0.875)$ on days 1–5. A serial model with
   these weights gives the same means for constant R. With changing R,
   the two contributions at lag 2 can use different infection-day values.
2. **After day 5.** Let $f$ be the selected `future_reproduction_number`.
   The day-3 parent can cause infections on day 4 that incubate for two
   days. Every infection on day 5 is still incubating. This gives
   `expected_incubating` $H=0.5r(0.75)+0.5r=0.875r$. Of the observed
   onsets only the one on day 5 can still generate infections, giving
   `expected_remaining_infections` $M=0.5f$. No further onset requires
   both independent Poisson counts to be zero. For no further infection,
   the day-5 parent must stop transmitting and each person incubating
   must infect nobody. The latter has probability $e^{-f}$ per person.
   Averaging over the Poisson count with mean $H$ gives
   [onset and infection risks](poisson.md#constant-r-and-bounds)
   of $1-e^{-M-H}$ and $1-\exp[-M-H(1-e^{-f})]$, respectively.
3. **Serial-interval control.** Check `timing="serial_interval"` directly
   in the package. This puts all incubation at lag 0 internally and moves
   the three weights to onset-to-transmission lags 1–3. Only the same
   day's infections contribute to local onsets, so the mean on day 3 is
   that day's R times $0.875$, even if earlier R differs.
   Nobody remains incubating, so $H=0$. Day 3 has weight 0.375 left
   and day 5 has 1. Both risks
   become $1-e^{-1.375f}$, about 66.7% at $f=0.8$. Matching the
   observed likelihood did not identify who was still incubating.
4. **Last window.** In this serial model let $r$ apply only within
   days 3–5. The three daily factors have two onsets in total and
   infectiousness $0.875+0.625+0.875=2.375$. Their product is
   proportional to $r^2 e^{-2.375r}$. Updating the gamma prior with
   shape 1 and rate 0.2 gives shape 3 and rate 2.575.

The [earlier symptom-onset calculations](https://github.com/will-s-hart/end-outbreak-het-symptoms/blob/65a846acb6ecddfeccd634d3373e9f248ed66c71/notes/notes.tex#L529-L589)
give the same survival weights when $f$ equals their pre-intervention R.
Here the analyst chooses $f$. The [earlier serial calculation](https://github.com/will-s-hart/end-of-outbreak-vbd/blob/f622ff53b30b326da9850bfe4665ba44c1cc35d0/endoutbreakvbd/additional_case_prob.py#L369-L435)
starts **on** `t_calc`, so use 6 and align its first weight to lag 1.
The [Lazio example](https://github.com/will-s-hart/end-of-outbreak-vbd/blob/f622ff53b30b326da9850bfe4665ba44c1cc35d0/scripts/lazio_epiestim.py#L37-L100)
matches prior moments and samples window estimates for serial risk.
Here the window prior is explicit and the full fit supplies the history
needed for pending onsets.

### Compare the interface with direct calls

- Feed the example as pasted text and through the example button.
  Build the package inputs independently from the values above.
  Compare day and window coordinates, integer totals, delay offsets
  and settings exactly. Compare all unrounded window summaries and
  infectiousness to absolute tolerance $10^{-12}$ for double-precision
  roundoff on these small inputs.
- Run a real seeded fit and check the model, counts, chain sizes,
  diagnostics and warnings against a direct `fit_model` call. For
  deterministic comparisons supply the same direct `Fit` to the display
  and risk steps. Compare R, both risks on every draw for all three
  scenarios, the means and linearly interpolated percentiles across
  `chain, draw`, and the downloaded values to the same tolerance.
  Check structural zeros exactly and displayed numbers after rounding.
  Never require independent sampler runs to reproduce the rounded table.
- For an independent fit check, integrate the product of the five
  Poisson masses against the normal density of log R. Weight by R
  or each draw's risk before dividing by the integral without that
  factor. This gives mean R 0.90931 and risks 0.67899 and 0.55921
  at $f=0.8$. Compare sampled means with the unrounded integrals
  within four chain-aware Monte Carlo standard errors per quantity,
  allowing for multiple comparisons. Check the event probabilities
  by [direct simulation](poisson.md#independent-simulation), retaining
  histories that match all six days.
- Test invalid rows, impossible histories, zero totals, invalid priors
  and delays, absent or negative future R, failed fits and diagnostic
  warnings. Append three observed zeros and refit. Require $T=8$ and
  both risks exactly zero. Count fit calls while changing scenarios
  and check that stale results cannot be displayed or downloaded.

### Test installation and use

Build a wheel. Install it with and without the proposed extra in clean
environments on Linux, macOS and Windows, outside the checkout. Check
the base import and estimator, helpful launch instructions when the
extra is missing, and dependency consistency with `python -m pip check`.

With external network access blocked after installation, start the app
and use [Playwright](https://shiny.posit.co/py/docs/end-to-end-testing.html)
to complete both analyses and download the results. Check for attempted
external requests, session isolation in two tabs, a responsive page
during fitting, recovery after a bad row, and clean shutdown and restart.
Have a new user follow only the installation guide, navigate by keyboard
and explain the two risks at zero future R using the table alone.
