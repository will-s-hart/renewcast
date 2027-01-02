# A local app for one onset series

## Recommendation for [issue #38](https://github.com/will-s-hart/renewcast/issues/38)

Build the local app in **Dash with Plotly**. Start with a pilot for one
analyst and one series of daily symptom onsets. Design it to run the
best validated model for the question even when fitting takes minutes.
Give the pilot two independent actions.

- **Estimate R over windows** for a quick view of how transmission has
  changed. Use a fixed serial interval.
- **Fit for risk** to ask about another onset or infection after the
  last observed day. Fit a symptom-onset model once, then let the analyst
  change future R without fitting again.

Overlapping windows share observations. Their estimates cannot supply
the joint draws for the symptom-onset fit. Keep the quick estimate
available while a fit runs. Never substitute it for a slow or failed fit.

Dash handles Plotly selections directly and can update linked views
in the browser while a fit runs. Shiny offers similar views and simpler
session management. The [choice](#library-choice) turns on how often
analysts will move between the data, estimates and competing scenarios.

Only a maintainer merge approves the pilot. There is no seven-day default.
The app is [outside 0.1](../roadmap.md#outside-01) with no release target.
The controls and commands below are proposals. Later model support is a
design goal. Implementation and hosting are outside this proposal.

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
at the first such day. For a valid history, if no local onset was
possible on any observed day, show **The data have not updated R** with
the estimate, risks and download. Explain that any dependence on fitted
R then comes entirely from the prior. This can happen even with onsets
on day 0 and good sampler diagnostics.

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

## What the analyst sees

Keep the last complete day and onset total above both analyses. Put
the active controls beside the results on a wide screen and above them
on a narrow one. Keep units, assumptions and warnings next to the
numbers they qualify. Two interactions matter even in the pilot.

- **Inspect a window.** Select the point ending on day 5 or choose its
  table row by keyboard. Highlight days 3–5 on the onset bars and show
  both totals. Leave earlier parents visible. Selecting a window must
  leave the cutoff and the full fit alone.
- **Explain a risk.** Keep the fitted model, diagnostic status and
  future R visible above two labeled rows with intervals on a common
  0–100% scale. At zero future R the analyst should see why a 52.3%
  chance of another onset can coexist with zero chance of another
  infection. Show the explanation without requiring color or hover.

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

Compare the same [Plotly](https://pypi.org/project/plotly/) charts
(MIT) in both frameworks. Both allow local CSS. The earlier R apps
inform the workflow. Their choice of framework saves us no Python work.

| Task | [Dash](https://pypi.org/project/dash/) (MIT) | [Shiny for Python Core](https://pypi.org/project/shiny/) (MIT) |
|---|---|---|
| Inspect the data | [Graph events](https://dash.plotly.com/interactive-graphing) expose clicks, selections and zoom. A [browser callback](https://dash.plotly.com/clientside-callbacks) can highlight days without a round trip. We design the [layout and styles](https://dash.plotly.com/external-resources). | Start with cards and a sidebar, then [customize the theme](https://shiny.posit.co/py/docs/ui-customize.html). [Plotly events](https://shiny.posit.co/py/components/outputs/plot-plotly/) can drive the same selection through [shinywidgets](https://pypi.org/project/shinywidgets/) (MIT). |
| Add models and scenarios | [Pattern matching](https://dash.plotly.com/pattern-matching-callbacks) lets one callback handle a variable number of scenario rows. Keep their identifiers stable when a row is removed. | [Modules](https://shiny.posit.co/py/docs/module-communication.html) group controls with their outputs and can share a reactive fit. Check that editing a scenario invalidates only its results. |
| Run a long fit | Submit on a [button click](https://dash.plotly.com/basic-callbacks) and [poll](https://dash.plotly.com/live-updates) the local worker. With [stateless callbacks](https://dash.plotly.com/sharing-data-between-callbacks) we must manage ownership and expiry ourselves. | An [extended task](https://shiny.posit.co/py/docs/nonblocking.html) can await a process. The [session](https://shiny.posit.co/py/api/core/Session.html) can hold the fit and register cleanup on disconnect. We still need to stop the computation. |

For a form and one fit per session, Shiny's session management would
weigh more. In routine use we expect analysts to inspect many windows
and compare scenarios on the same screen. Dash lets us connect these
views without an extra widget library. We would isolate sampling in a
separate process in either design, so that process can hold the fit too.
With Dash we take on more work to lay out the page and track which tab
owns each job. Reconsider Shiny if the pilot cannot reliably isolate
tabs and release abandoned fits.

[Streamlit](https://pypi.org/project/streamlit/) (Apache-2.0) also
supports [Plotly](https://docs.streamlit.io/develop/api-reference/charts/st.plotly_chart)
and [periodic updates](https://docs.streamlit.io/develop/api-reference/execution-flow/st.fragment).
It suits a small estimator, but [forms](https://docs.streamlit.io/develop/concepts/architecture/forms)
send edits only on submission. Clearing stale results immediately across
several views would take extra coordination.

**Dependency check.** Resolving wheels for the [base requirements](https://github.com/will-s-hart/renewcast/blob/c25d3b66b6fdc07dadf0430dcf0f85d5c8c398a6/pyproject.toml)
gave 40 distributions. With Plotly 7.3.0, Dash 4.5.2 added 26, Shiny
1.11.0 with `shinywidgets[plotly]` 1.1.0 added 46–47 and Streamlit
1.69.0 added 28. Only Streamlit changed a base version (PyArrow 27.0.0
to 26.0.1). This snapshot used `uv pip compile` with wheels only for
Python 3.12 and 3.14 on all four project platforms. Installation, launch
and usability still need testing. Recheck licenses when packaging.

### Local use and response time

Offer an optional app installation in a fresh Python environment
supported by renewcast. Keep the base package usable without the
interface. Mirror the app dependencies in a Pixi feature and lock
them with the project.

```sh
python -m pip install "renewcast[app]"
python -m renewcast.app
```

Open the browser and print the loopback address as a fallback. Bind
only to loopback, serve assets locally, disable debugging, automatic
reloads, telemetry and external version checks. Keep counts and results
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

### Keep slow fits independent of the page

Use one local web server. Its callbacks submit work, read status and
request results. Dash's built-in [background callbacks](https://dash.plotly.com/background-callbacks)
offer DiskCache, which stores results on disk, or Celery, which needs
a broker. Avoid both for local use. Have the launcher manage the
following work in memory with ordinary Python processes.

1. On **Fit for risk**, send a copy of the checked inputs to a separate
   process. Run one sampler at a time across tabs and limit the number
   of fits held in memory. Show a busy message at capacity. Keep window
   estimates available. Show elapsed time and any progress the sampler
   reports. Offer **Cancel** and report failures with a way to retry.
2. Keep the `Fit` in the worker for scenario calculations. Return only
   summaries, diagnostics and warnings to the page. Give each tab a
   private identifier in [memory](https://dash.plotly.com/dash-core-components/store).
   Have the launcher check job ownership on every request, including
   cancellation. Match each reply to the tab's current input version
   before display or download. Keep posterior draws out of the browser.
3. Data edits clear both analyses, window edits only the windows and fit
   edits the fit and risks. Reset the future choice on a new fit.
   Scenario edits clear both risks but keep the fit. Reject late replies
   even if the analyst has since changed a setting back.
4. On cancellation, invalidate the request immediately. Stop and reap
   its worker before accepting a replacement fit. Release the fit after
   a stated period without contact from the tab. Continue status checks
   during long fits even when the analyst is idle. Explain when a reload
   or expiry will lose work. Stop all workers on shutdown.

## From the pilot to routine local use

Keep the model calculations in renewcast. The app should offer the best
validated options for the data and question, including slower fits. For
each model show the required observations, assumptions, available risks,
diagnostics and expected computing cost. Explain unavailable choices.

- **First extension.** Allow a change in R on a specified infection day
  and show the fitted path with uncertainty. Compare explicit future
  scenarios side by side on the same fit. Label every row with the model
  and cutoff. For daily updates pass the complete revised series to
  [`ModelFitter`](../model.md#refit-as-each-day-arrives) where supported.
  Reuse compilation for unchanged models, draw fresh chains and repeat
  diagnostics. Changing the delays, priors or periods needs a new fitter.
  Test a change on day 3 with independent priors using the example
  settings. Fit the six days, then append three observed zeros and refit.
  Check both sets of draws with the direct risk calls below. The new
  results must refer to day 8 and give zero for both risks.
- **As models become available.** An analyst with incomplete reporting
  should be able to choose an appropriate reporting model. For variation
  between people, offer the corresponding symptom-onset model. Expose
  each combination only after checking it against the package, including
  [limits on risk calculations](../roadmap.md#why-one-definition-is-enough).
  Distinguish uncertainty in fitted risks from simulation error.
- **Before routine use.** Repeat an analysis from its input and exported
  settings. Measure elapsed time and peak memory on representative series,
  including the slowest supported fit. Test interruption and recovery
  before relying on it for daily updates. Defer date parsing, file imports
  and time-varying future paths beyond the pilot.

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
- Check the prior warning separately from convergence. For this constant
  R model, a valid history leaves the prior unchanged exactly when all
  expected onsets on days 1 through $T$ at R = 1 are zero. Each mean
  scales with R, so those zeros are certain for every R. Any positive
  mean makes the likelihood tend to zero as R grows. With an initial
  onset, check the earliest possible local onset by adding the first
  **positive-mass** lags of the two delays. Include day 0 alone, all
  zeros and the [delayed example](https://github.com/will-s-hart/renewcast/issues/117).
  Use `[2, 0, 0]` and move incubation to lags 4 and 5. Require the
  warning even with passing diagnostics. It remains through a zero on
  day 3. A zero on day 4 clears it because either parent could then
  have caused an onset. A positive count on day 2 must fail instead.

### Test installation and use

Build a wheel. Install it with and without the proposed extra in clean
environments on Linux, macOS and Windows, outside the checkout. Check
the base import and estimator, helpful launch instructions when the
extra is missing, and dependency consistency with `python -m pip check`.

With external network access blocked after installation, start the app
and use [Playwright](https://playwright.dev/python/docs/intro) to complete
both analyses and download the results. Check for attempted external
requests and recovery after a bad row. Repeat at a narrow width.

- Hold a worker at a known point until the test releases it. While it
  waits, inspect a window, see elapsed time advance and try a duplicate
  fit. Cancel and retry. Deliver the old reply last and check both the
  display and download against the new inputs. Simulate a worker crash.
- Open two tabs with different data. Check that neither can read,
  cancel or download the other's work. Close one tab, advance past its
  expiry and check that its worker and results are gone. Stop the app
  mid-fit and require no surviving workers or old results on restart.
- Have a new user follow only the installation guide, navigate by
  keyboard, locate days 3–5 from the estimate, identify which model
  supplied the risks and explain both risks at zero future R. Repeat
  with the delayed example and ask what the data taught them about R.
