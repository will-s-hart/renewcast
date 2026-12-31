# Estimate R over windows of days

Use `fit_windowed_reproduction_number` for a quick estimate of the
instantaneous reproduction number from complete daily onset counts
and a fixed [serial interval](delays.md). The calculation assumes
Poisson transmission and a constant R within each window. It needs
neither a `Model` nor sampling.

## Fit three overlapping windows

In this example, a child develops symptoms two or three days after
the parent's onset, with probabilities 0.4 and 0.6. Each window spans
three days, including both endpoints.

```python
import renewcast

estimates_ds = renewcast.fit_windowed_reproduction_number(
    onset_counts_vec=[2, 0, 1, 1, 0, 1],
    serial_interval=renewcast.Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
    windows=[(1, 3), (2, 4), (3, 5)],
    prior=renewcast.GammaPrior(mean=5.0, sd=5.0),
)
print(estimates_ds["mean"].isel(group=0, window=2).item())
```

The last window covers days 3–5. Its posterior mean is about 1.07
secondary infections per primary case under constant conditions.
The central 95% credible interval runs from 0.22 to 2.58. The prior
mean and standard deviation must both be positive and finite, in
the same units as R. If floating-point rounding makes both interval
endpoints equal in any window, the estimator raises `ValueError`.

The result is an xarray Dataset. The coordinates `start_day` and
`end_day` follow the order of the requested windows. Each variable
has dimensions `(group, window)` with a single group.

| Variable | Meaning |
|---|---|
| `mean`, `sd` | Posterior mean and standard deviation of R |
| `percentile_2_5`, `percentile_97_5` | Lower and upper limits of the central 95% credible interval for R |
| `window_onset_count` | Total onsets within the window |
| `window_infectiousness` | Sum of daily expected onsets at R = 1, given each day's earlier counts |

## Choose the days

Supply one nonnegative integer count for each consecutive day starting
at 0, including zeros. An xarray DataArray needs a single dimension
`day` with integer coordinates 0, 1, … in order. Other inputs are read by
position, so check for gaps in any index before passing the counts.

Day 0 can supply parents. Start each window on day 1 or later and end
it by the last observed day. The [calculation](specs/windowed-reproduction-number.md)
uses all earlier onsets as given history and ignores observations after
the window. The serial interval must start at lag 1 or later. Weights
that reach before day 0 contribute zero and the other weights stay fixed.

There are no imports within a window. A positive count on a requested
day with zero infectiousness rules out every R. The error identifies
the earliest such day across all windows. For example, with the delay
above and counts `[2, 1, 0]`, day 1 has no possible parent. Estimating
days 1–2 fails. Estimating day 2 alone is valid because day 1 is then
part of the given history.

If both window totals are zero, the result is the prior. With zero
onsets and positive infectiousness, the observed zeros favor smaller R.

Each window starts from the same prior. Overlapping windows share data,
so their estimates are dependent. Use a [full model](model.md) for a
joint posterior over daily R, separate incubation and transmission delays,
or [risks of further onsets and transmission](risk.md).

## Reproduce the EpiEstim comparison

The [reference files](https://github.com/will-s-hart/renewcast/tree/main/tests/reference)
give one-based inclusive days and four summaries from EpiEstim 2.2-5
with `method = "non_parametric_si"`. The comparison subtracts one from
both endpoints and checks them exactly. It uses the full onset series,
including the day-2 Measles1861 onset, and drops only leading zero
weights, advancing the first lag accordingly. Every window uses the
prior above.

| Dataset | First lag | Seven-day windows | Largest absolute error | Median time per series |
|---|---:|---:|---:|---:|
| Flu1918 | 1 | 85 | 4.98746 × 10⁻⁹ | 0.952 ms |
| Measles1861 | 4 | 26 | 4.96782 × 10⁻⁹ | 0.621 ms |

All 444 summaries agreed to absolute tolerance $5.01\times10^{-9}$
with zero relative tolerance. Eight-place rounding accounts for
$5\times10^{-9}$ and the remaining $10^{-11}$ allows for summation
and gamma quantiles. The times are medians of 101 calls per series
after one warmup, with the inputs loaded. This run used Python 3.14.11,
NumPy 2.5.5, SciPy 1.18.1, xarray 2026.12.0 and R 4.5.2.

From the repository root, use R to read the two datasets from the
pinned source package. If CRAN has moved this version, use the
[archive](https://cran.r-project.org/src/contrib/Archive/EpiEstim/)
for the same file.

```sh
inputs=$(mktemp -d)
curl -fL https://cran.r-project.org/src/contrib/EpiEstim_2.2-5.tar.gz \
    -o "$inputs/EpiEstim_2.2-5.tar.gz"
tar -xzf "$inputs/EpiEstim_2.2-5.tar.gz" -C "$inputs" \
    EpiEstim/data/Flu1918.rda EpiEstim/data/Measles1861.rda
Rscript --vanilla - "$inputs" <<'RS'
inputs <- commandArgs(trailingOnly = TRUE)[1]
for (dataset in c("Flu1918", "Measles1861")) {
  load(file.path(inputs, "EpiEstim", "data", paste0(dataset, ".rda")))
  series <- get(dataset)
  write(series$incidence, file.path(inputs, paste0(dataset, "-counts.txt")), ncolumns = 1)
  write(sprintf("%.17g", series$si_distr),
        file.path(inputs, paste0(dataset, "-weights.txt")), ncolumns = 1)
}
RS
pixi run python scripts/compare_epiestim.py "$inputs"
```

To run both reference comparisons in pytest, point
`RENEWCAST_EPIESTIM_INPUTS` at the directory containing the four exported
text files. The comparison runs offline using those files and the
committed CSVs.

```sh
RENEWCAST_EPIESTIM_INPUTS="$inputs" pixi run pytest --no-cov -s -rs tests/test_epiestim.py
```

The test prints the maximum absolute error for each dataset. With the
variable unset, pytest reports a skip. A supplied directory missing any
of the four files causes a failure that lists the missing files.

Run `pixi run test-slow tests/test_estimation.py` for the independent
[simulation check](specs/windowed-reproduction-number.md#simulation).
It draws R two million times from the prior with seed 42 and retains
only draws that reproduce days 3–5 of the example exactly.
