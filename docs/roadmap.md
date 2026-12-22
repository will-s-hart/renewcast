# Roadmap

This page sets the scope and milestones. Changes to scope need the maintainer's approval. Current work is tracked in GitHub milestones and issues.

## Who it is for

1. Methods researchers who want to combine and compare model variants.
2. Applied outbreak analysts who want a dependable answer from a case series, with sensible defaults and clear warnings.

Both use the same models. Analysts get a short route with defaults; researchers can replace any part.

## Two kinds of model

The package needs two model families, because they make different assumptions about small numbers.

| | Case-driven | Latent-infection |
|---|---|---|
| Next cases depend on | the actual number of earlier cases | the expected number of earlier infections |
| Best for | small outbreaks, end-of-outbreak risk | larger counts, reporting delays, many regions |
| Can reach zero cases | Yes | No |
| Risk calculations | All four, by formula or simulation | Only by simulating whole-number cases from the fitted model, with a warning when counts are small |
| Based on | [end-of-outbreak-vbd](https://github.com/will-s-hart/end-of-outbreak-vbd) and [end-outbreak-het-symptoms](https://github.com/will-s-hart/end-outbreak-het-symptoms) | the EpiNow2 and PyRenew approach |

## Symptom-onset models come first

Symptom-onset (SO) models are a main target of the project, not an add-on. They separate the incubation period from the time between symptom onset and transmission (TOST), and place infections and symptom onsets on their own days. This matters most at the end of an outbreak, when people may already be infected but not yet showing symptoms. We found no other package that fits them to case counts.

The package is therefore built around the SO structure:

    infections on day t:   mean R_t * sum over s of TOST(s) * (infectiousness of cases with onset on day t - s)
    onsets on day t:       mean sum over s of incubation(s) * (mean infections on day t - s)

Serial-interval models are the special case with a zero-day incubation period and the serial interval in place of TOST. The number of people still incubating is then zero, and the risk formulas below reduce to the serial-interval ones. One implementation can therefore serve both. Where the special case allows a faster calculation, such as integrating out the event-level variation in SSE, the package uses it and tests it against the general form.

## Model parts

A model combines one choice from each row. Users can supply their own version of any part.

| Part | Choices for release 0.1 |
|---|---|
| R over time | constant, piecewise, random walk, autoregressive, Gaussian process, covariates, known values, user-supplied |
| Timing | symptom-onset (incubation period and TOST); or serial interval as the special case |
| Variation in transmission | none (Poisson), by event (SSE), by individual (SSI), by day (SSD, serial interval only) |
| Reporting | complete, known reporting probability, recent cases not yet reported, delay from infection to report |
| Start of outbreak | given first cases, or estimated early infections |

The climate-suitability R model stays outside the package. An example will supply it as a user-defined R model and reproduce the published results.

## Why one definition is enough

In the het-symptoms notes, every variant except SSD gives all four risks through one expression. Let N_rem be future infections caused directly by existing cases, N_inc be people infected but not yet showing symptoms, and G_rem and G_inc their probability generating functions. Then:

    risk = 1 - G_rem(a) * G_inc(b)

| Risk | a | b |
|---|---|---|
| Additional cases | 0 | 0 |
| Additional transmission | 0 | probability that a case infects nobody |
| Sustained transmission | probability that one lineage dies out | same as a |
| Additional reports | probability that one lineage has no reported case | same as a |

So each transmission part needs to supply only its likelihood, a simulation step, G_rem, G_inc and its offspring distribution. The package derives the rest. Early-outbreak risk is the sustained-transmission risk applied at the start of an outbreak, so it needs no separate code.

**Conventions:**
- A risk is labeled with T, the last day of data, and covers events after day T.
- The user must say what R is assumed to be after T, for example: continue the fitted R model, hold the last value, or return to the value from an earlier period. There is no default, because the choice can change the risk a lot.

**Limits to respect:**
- SSD is not a branching process. Its additional-case risk has its own formula; its sustained-transmission and report risks need simulation.
- If R changes after the last day of data, the additional-case formula still works day by day, but the lineage probabilities above assume constant R. Those cases use simulation.
- Every formula is tested against simulation.

## Outside 0.1

- Pooled fits across many regions. These come in 0.2, but arrays carry a group dimension from the start so that adding them does not break the interface.
- Compartmental and agent-based models, contact tracing and vaccination (EpiBranch covers several of these).
- Combining wastewater, hospital and case data (PyRenew covers this).
- Estimating delay distributions from line lists (epidist and primarycensored cover this).
- A graphical interface.

## Milestones

A milestone is complete only when every exit criterion passes in automated tests.

**M0. Skeleton**
- Installs and passes tests on Linux, macOS and Windows.
- Documentation builds, and repository protections are active.
- One small issue has gone through the whole agent workflow.

**M1. Core**
- The Poisson model can be fitted, simulated and used for additional-case and additional-transmission risk, in both symptom-onset and serial-interval form, from one implementation.
- The fast R_t estimate matches EpiEstim on two public datasets, within a stated tolerance. Release 0.0.1 follows once this and the delay distributions are checked.
- The risk formula matches simulation, and matches Parag et al. in their simplest case.
- Parameters are recovered from simulated data at the expected rate.
- Refitting as data grow does not recompile the model each day.

**M2. Transmission variants (0.1 alpha)**
- SSE-SO and SSI-SO work, with their serial-interval special cases, and SSD.
- The faster special-case calculations match the general form.
- All four risks work, with the SSD limits stated above.
- The complete-reporting results in end-outbreak-het-symptoms are reproduced within Monte Carlo error.

**M3. Reporting**
- Known reporting probability and recent unreported cases are supported.
- The published results of end-of-outbreak-vbd are reproduced, with its suitability model supplied from outside the package.
- Sampling of unreported cases gives at least five times more effective samples per second than the current code, or an experiment shows why it cannot.

**M4. Standard R_t work (0.1)**
- Latent-infection models with reporting delays, Gaussian process and covariate-driven R.
- Forecasts under scenarios, with scoring.
- R_t agrees with EpiNow2 on a shared example, with differences explained.
- Tutorials: estimate R_t, assess the end of an outbreak with a symptom-onset model, compare model variants, supply your own R model.

**M5. Many regions and model evidence (0.2)**
- Partially pooled fits, with a speed target set after M4.
- Bridge-sampling evidence, reproducing the het-symptoms model probabilities.
