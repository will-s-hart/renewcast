# Related packages

Checked on 22 December 2026. Package source was read but not run, except for the timings in [the implementation decision](decisions/0001-pymc-and-nutpie.md). "Not found" means that our search did not find it.

## Where the gap is

| Capability | Already available? |
|---|---|
| R_t from case counts, with delays, random walk or Gaussian process | Yes: EpiNow2, EpiEstim, epidemia, EpiAware |
| Extinction and outbreak probabilities for a *given* R and dispersion | Yes: superspreading, epichains, EpiBranch |
| End-of-outbreak risk from *inferred* R_t with delays and under-reporting | Paper code only (Plank et al., MATLAB) |
| The same with superspreading | Not found in a package |
| R_t inference where superspreading scales with the number of infectors | Not found ready-made |
| Symptom-linked infectiousness in R_t inference from case counts | Not found, but we did no dedicated literature search |
| Comparing the evidence for these model variants | Only noisy particle-filter estimates in EpiBranch |

The case for a new package rests on the lower rows. Standard R_t estimation is included because the risk calculations need it and users will expect it, not because it is missing elsewhere.

## Closest neighbors

**[PyRenew](https://github.com/CDCgov/PyRenew)** (CDC, Python, NumPyro, Apache-2.0). Active, and aimed at combining several data signals with large counts.
- Infections are deterministic given R_t, so an outbreak never reaches zero and extinction cannot be represented.
- It has no superspreading, outbreak-risk or model-evidence functions.
- It is not on PyPI, where `pyrenew` is an unrelated project. Its latest release, 0.2.0 in November 2026, renamed several public functions.
- It needs Python 3.13 or later.
- Worth borrowing: its separation of infection, observation and ascertainment parts.

**[EpiAware](https://github.com/EpiAware)** (Julia). Now about 15 small packages. The main modeling package is [ComposableTuringIDModels](https://github.com/EpiAware/ComposableTuringIDModels.jl) 0.1.2.
- It covers renewal models, Gaussian processes, delays and right-truncation.
- It has no integer infections, or superspreading that scales with incidence.
- It describes itself as early-stage, and [an open proposal](https://github.com/EpiAware/ProjectProposals/issues/8) would reduce it to a thin layer over a new modeling language.

**[EpiBranch.jl](https://github.com/epiforecasts/EpiBranch.jl)** (Julia, MIT, 0.2.0 in December 2026). The closest in science.
- It simulates individual outbreaks with time-varying R, superspreading, interventions and contact tracing.
- It gives closed-form end-of-outbreak probability with full reporting, and raises an error for under-reporting.
- Its documentation says that a case time series has no exact likelihood in its framework.
- Its [extension guide](https://epiforecasts.io/EpiBranch.jl/stable/tutorials/extending) covers new offspring rules, interventions and observation models.
- It is developing very quickly: an automated issue reports 715 unreleased commits since 0.2.0.

**R packages.** EpiNow2 has the best user-facing design for delays and priors. EpiEstim is the standard fast estimator.

## Independent checks we can use

| Check | Tests |
|---|---|
| EpiEstim `estimate_R`, `discr_si` | fast R_t estimate, delay discretization |
| superspreading `probability_extinct`, `probability_epidemic` | sustained-transmission risk |
| EpiBranch simulations | superspreading variants and risks, by simulation |
| primarycensored `dprimarycensored` | delay discretization |
| EpiNow2 | R_t with reporting delays |
| [Parag et al.](https://github.com/kpzoo/End-of-epidemic-declarations) | simplest end-of-outbreak case |
| [Plank et al.](https://github.com/michaelplanknz/end_of_outbreak_analysis) | under-reporting and delays. No license was found, so compare results and do not copy code |

End-of-outbreak functions in different packages condition on different information. renewcast must state what each risk conditions on.
