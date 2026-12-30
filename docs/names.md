# Names

Each concept has one name, used in code, documentation, saved results and specifications. To add a concept, add a row here in the same pull request.

**Changing a name.** Until the 0.1 alpha, the Lead or Scientist may change a name where it makes the code clearer or more consistent. Builders and reviewers can suggest changes in an issue. One pull request changes the name everywhere and says why. After the alpha, changes to public names need the maintainer. The rules below do not change without the maintainer.

## Rules

1. A reader should know what a variable holds without finding where it was set.
2. Write words in full. The only abbreviations are those listed below.
3. *Infection*, *onset* and *report* are different events on different days. Never use *incidence* or *cases* in a variable name without saying which of them is counted.
4. Say *infectiousness* in full. `inf` could mean infection, infectiousness or infinity.
5. Single letters are for short mathematical expressions, with a comment pointing to the specification.

Allowed abbreviations: `rng` (random generator), `pmf`, `cdf`, `n_` (number of), `min`, `max`, `sd`, and the suffixes below.

## Quantities

| Concept | Symbol | Name | Used before |
|---|---|---|---|
| Reproduction number | $R_t$ | `reproduction_number` | `rep_no` |
| R assumed after the last day of data | | `future_reproduction_number` | `rep_no_before`, `rep_no_func` |
| Dispersion of transmission | $k$ | `transmission_dispersion` | `dispersion` |
| Dispersion of reported counts | | `reporting_dispersion` | |
| Probability that a case is reported | $\rho$ | `reporting_probability` | `reporting_prob` |

## Counts

| Concept | Symbol | Name | Used before |
|---|---|---|---|
| Infections, by day of infection | $I_t$ | `infection_counts` | |
| Given symptom onsets on day 0 | $C_0$ | `initial_onset_count` | |
| Symptom onsets, reported or not, by day of onset | $C_t$ | `onset_counts` | `total_incidence` |
| Total onsets in an estimation window | $N$ | `window_onset_count` | |
| Onsets that have been reported, by day of onset | $D_t$ | `reported_onset_counts` | `reported_incidence` |
| Onsets that have not been reported | $U_t$ | `unreported_onset_counts` | `unreported_incidence` |
| Reports, by day of report | | `report_counts` | |
| Direct infections after $T$ from people with onset by $T$ | $N_{\mathrm{rem}}$ | `remaining_infection_count` | |
| People infected by $T$ with onset after $T$ | $N_{\mathrm{inc}}$ | `incubating_count` | |

`reported_onset_counts` and `report_counts` count the same people on different days. Confusing them would shift results by the reporting delay.

In serial-interval models, transmission and onset are treated as one event, counted by `onset_counts`.

## Delays

| Concept | Name | Used before |
|---|---|---|
| Infection to symptom onset | `incubation_period` | `inc_period` |
| Symptom onset to transmission (TOST) | `onset_to_transmission` | `tost` |
| Onset of infector to onset of infectee | `serial_interval` | `serial_interval` |
| Infection of infector to infection of infectee | `generation_time` | |
| Onset to report | `onset_to_report` | |
| Infection to report | `infection_to_report` | |
| Daily probabilities in a `Delay`, starting at `first_lag` | `pmf_vec` | `prob` |
| Probability mass removed by truncating a delay | `removed_mass` | |

## Transmission

| Concept | Symbol | Name | Used before |
|---|---|---|---|
| Infectiousness of all cases on a day, before multiplying by R | $\lambda_t$ | `infectiousness` | `foi`, `total_inf` |
| Sum of daily infectiousness in an estimation window | $E$ | `window_infectiousness` | |
| Infectiousness of the cases with onset on one day (SSI) | $Y_t$ | `cohort_infectiousness` | `cohort_inf` |
| Infectiousness on a day after event-level variation (SSE) | $Z_t$ | `realized_infectiousness` | `total_inf` |
| Expected infections on a day | $\mu_t$ | `expected_infections` | `expected_infection_incidence_local` |
| Expected onsets on a day | $m_v$ | `expected_onsets` | `expected_incidence_local` |
| Infectiousness still to come from existing cases | $\Lambda^{(\mathrm{rem})}$ | `remaining_infectiousness` | `remaining_inf` |
| Expected direct infections after $T$ from people with onset by $T$ | $M$ | `expected_remaining_infections` | |
| Expected number still incubating at $T$ with onset on day $v$ | $h_v$ | `expected_incubating_by_onset` | |
| Expected number infected but not yet showing symptoms | $\bar N^{(\mathrm{inc})}$ | `expected_incubating` | `expected_incubating` |
| Expected direct infections caused by one person with onset on day $v$ | $-\log q_v$ | `expected_offspring` | |
| Probability a person with onset on day $v$ infects nobody | $q_v$ | `zero_offspring_probability` | |

## Risks

All are probabilities of an event after the last day of data.

| Concept | Name | Used before |
|---|---|---|
| At least one more symptom onset | `additional_case_risk` | `"cases"`, `additional_case_prob` |
| At least one more infection | `additional_transmission_risk` | `"transmission"` |
| Transmission never dies out | `sustained_transmission_risk` | `"sustained"` |
| At least one more reported case | `additional_report_risk` | `"reports"` |

## Model parts and priors

The [model design](decisions/0003-model-design.md) distinguishes a description of R from the daily values it produces.

| Concept | Name |
|---|---|
| Model description before fitting (`Model`) | `model` |
| Part that supplies daily R, such as `ConstantReproductionNumber` | `reproduction_number_model` |
| Distribution for an unknown parameter, such as `LognormalPrior` or `GammaPrior` | `prior` |
| Mean of a prior or posterior on the original scale, or of a continuous delay in days | `mean` |
| Standard deviation on the same scale | `sd` |
| Median on the parameter's original scale | `median` |
| 2.5th percentile on that scale | `percentile_2_5` |
| 97.5th percentile on that scale | `percentile_97_5` |
| Shape and rate (inverse scale) of a gamma distribution | `shape`, `rate` |
| First day of each new period after day 0 | `change_days_vec` |
| Independent prior for each period in order | `priors` |
| Reproduction number in one period | `period_reproduction_number` |
| Reusable fitter for a fixed model (`ModelFitter`) | `fitter` |
| Posterior summaries and totals for each estimation window | `estimates_ds` |
| Model, observations and inference results together | `fit` |
| ArviZ results of sampling | `inference_data` |
| Summary of convergence checks | `diagnostics_ds` |
| Maximum R-hat across sampled parameters | `max_r_hat` |
| Minimum bulk and tail effective sample sizes | `min_bulk_effective_sample_size`, `min_tail_effective_sample_size` |
| Number of divergences after warmup | `n_divergences` |

## Model choices

| Choice | Values |
|---|---|
| `timing` | `"symptom_onset"`, `"serial_interval"` |
| `transmission_variation` | `"none"` (Poisson), `"event"` (SSE), `"individual"` (SSI), `"day"` (SSD) |

The documentation may use the short names SSE, SSI and SSD, and SO for symptom-onset models, after defining them. Code uses the values above.

## Time and groups

| Concept | Name |
|---|---|
| Day index, starting at 0 on the first day of data | `day` |
| Last day of data, $T$ | `last_data_day` |
| Position of an estimate in the requested order | `window` |
| Ordered pairs of inclusive endpoints for estimation | `windows` |
| First and last days of an estimation window, inclusive | `start_day`, `end_day` |
| Last future day required by a calculation | `last_required_day` |
| Number of days of data | `n_days` |
| Delay in days | `lag` |
| Smallest delay that a distribution allows | `first_lag` |
| Largest lag retained when truncating a delay | `last_lag` |
| Region or other series within an analysis | `group` |
| Number of groups, including when there is only one | `n_groups` |
| Number of simulation runs | `n_draws` |

## Function verbs

| Verb | Use |
|---|---|
| `fit_` | Estimate parameters from data |
| `simulate_` | Draw at random; always takes `rng` |
| `compute_` | Calculate without randomness |
| `build_` | Construct a model or a model part |
| `plot_` | Draw a figure |

## Suffixes

Every array carries a suffix.

| Suffix | Meaning | Axes, in order |
|---|---|---|
| `_vec` | One dimension | day or lag |
| `_mat` | Two dimensions | stated where it is created |
| `_by_group` | One series for each region or other group | group, day |
| `_samples` | Posterior draws or simulations, added after any other suffix | draw first, then as above |
| `_da`, `_ds` | xarray DataArray or Dataset | named dimensions |

For example, `infectiousness_vec_samples` has axes (draw, day), and `onset_counts_by_group_samples` has axes (draw, group, day).

Quantiles are written as percentages: `percentile_2_5`, not `quantile_025`, which could be read as 25%.
