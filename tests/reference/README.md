# EpiEstim reference estimates

These targets are for the fast reproduction-number estimator in [issue #6](https://github.com/will-s-hart/renewcast/issues/6).
They come from `estimate_R(method = "non_parametric_si")` in EpiEstim 2.2-5.
This method uses a fixed serial interval and gives deterministic posterior summaries.

## Inputs

| EpiEstim dataset | Onset observations | Serial interval lags in the supplied vector | First to last window (inclusive) |
| --- | ---: | --- | --- |
| [Flu1918](https://cran.r-project.org/web/packages/EpiEstim/refman/EpiEstim.html#Flu1918) | 92 days | 0–11 days, positive mass starts at lag 1 | 2–8 through 86–92 |
| [Measles1861](https://cran.r-project.org/web/packages/EpiEstim/refman/EpiEstim.html#Measles1861) | 48 days | 0–37 days, positive mass starts at lag 4 | 17–23 through 42–48 |

For each dataset, pass the full `incidence` vector and the bundled `si_distr`
directly to EpiEstim. Element 1 of `si_distr` is lag 0 and has mass zero in
both datasets. Keep the leading zeros in the vectors passed to EpiEstim.
EpiEstim treats the first observation as imported and later observations as
local when given a plain count vector.

The prior for each window is Gamma with mean 5 and standard deviation 5
(shape 1, scale 5). The windows follow the examples in the dataset help
pages. Each covers seven days and advances by one day. The CSV endpoints are
inclusive and use EpiEstim's one-based indexing. Subtract 1 from both
endpoints for day indices that start at 0.

## Sources and redistribution

The Flu1918 counts describe symptom onsets in Baltimore during the 1918
influenza pandemic. EpiEstim cites the 1919 U.S. Public Health Service
report by Frost and Sydenstricker, available in the public domain.
[Public Health Reports via CDC Stacks](https://stacks.cdc.gov/view/cdc/67893/cdc_67893_DS1.pdf)

The Measles1861 counts describe symptom onsets during the 1861 epidemic in
Hagelloch, Germany. EpiEstim cites Groendyke, Welch and Hunter (2011).
We found no separate redistribution terms for the source dataset in the
publication or EpiEstim dataset help.
[Scandinavian Journal of Statistics](https://doi.org/10.1111/j.1467-9469.2010.00721.x)

EpiEstim 2.2-5, which bundles both sets of counts and serial intervals,
declares GPL version 2 or later. The CSVs contain only the dataset names,
window indices and computed posterior summaries. Retrieve the inputs from
the pinned EpiEstim package.
[CRAN package record](https://cran.r-project.org/package=EpiEstim)

## Reproduce and compare

Install EpiEstim 2.2-5 in R. For example, in an R session with the
`remotes` package installed, run

```r
remotes::install_version("EpiEstim", version = "2.2-5",
                         repos = "https://cran.r-project.org", upgrade = "never")
```

From the renewcast repository root, generate both files in a temporary
directory and compare every row with the saved results.

```sh
reference_dir=$(mktemp -d) &&
Rscript --vanilla tests/reference/generate_epiestim.R "$reference_dir" &&
diff -u tests/reference/Flu1918.csv "$reference_dir/Flu1918.csv" &&
diff -u tests/reference/Measles1861.csv "$reference_dir/Measles1861.csv"
```

The runs used R 4.5.2. The script formats the posterior mean, standard
deviation and the 2.5th and 97.5th percentiles to eight decimal places.
The window indices are integers. A rerun should match at the saved
precision. The agreement tolerance for the future renewcast estimator
belongs to issue #6.

# Shifted-gamma delay probabilities

`shifted_gamma.csv` records the four short examples in the
[continuous-delay specification](../../docs/specs/continuous-delays.md#compare-with-both-r-packages).
The generator calls `EpiEstim::discr_si` and `primarycensored::dprimarycensored`
from the pinned CRAN packages. It saves the probabilities to 17 significant digits.

| `first_lag` | `mean` | `sd` | `last_lag` | Retained lags |
| ---: | ---: | ---: | ---: | --- |
| 0 | 1 | 1 | 2 | 0–2 |
| 1 | 1.5 | 1 | 4 | 1–4 |
| 1 | 2.6 | 1.5 | 6 | 1–6 |
| 3 | 4.6 | 1.5 | 8 | 3–8 |

For a renewcast lag `first_lag + j`, the primarycensored index is `j`
and the EpiEstim lag is `j + 1`. The generator checks that EpiEstim's
lag-zero mass is exactly zero before dropping it. The CSV records uncut
masses from both packages and the conditioned masses from primarycensored.
The primarycensored tail is one minus the sum of its uncut masses and
appears on each row for that input. The Python test computes the EpiEstim
conditioned masses and tail from its uncut masses. The test reads only the
CSV and runs offline without R.

## Regenerate the delay reference

Use R 4.5.2 with [EpiEstim 2.2-5](https://cran.r-project.org/package=EpiEstim)
and [primarycensored 1.6.0](https://cran.r-project.org/package=primarycensored).
In an R session with `remotes` installed, run

```r
remotes::install_version("EpiEstim", version = "2.2-5",
                         repos = "https://cloud.r-project.org", upgrade = "never")
remotes::install_version("primarycensored", version = "1.6.0",
                         repos = "https://cloud.r-project.org", upgrade = "never")
```

From the repository root, regenerate and compare the reference.

```sh
reference_dir=$(mktemp -d) &&
Rscript --vanilla tests/reference/generate_shifted_gamma.R "$reference_dir" &&
diff -u tests/reference/shifted_gamma.csv "$reference_dir/shifted_gamma.csv"
```

Different platforms can vary in the last digits. The Python comparison
uses the specification's absolute tolerance of `1e-13` with zero relative
tolerance.

# VBD serial-interval additional-case risk

[Issue #62](https://github.com/will-s-hart/renewcast/issues/62) compares
the same synthetic, fully observed onset histories and R draws in renewcast
and VBD. The references in `test_serial_interval_case_risk_matches_vbd_draws`
come from
[VBD's analytical calculation](https://github.com/will-s-hart/end-of-outbreak-vbd/blob/f622ff53b30b326da9850bfe4665ba44c1cc35d0/endoutbreakvbd/additional_case_prob.py#L56-L116).

Both packages number days from 0. VBD counts onsets starting on `t_calc`.
Use `t_calc = T + 1` to match renewcast's risk strictly after the last
observed day `T`. VBD takes weights `[0, 0.4, 0.6]` for lags 1–3.
The test also checks renewcast's `Delay(first_lag=2, pmf_vec=[0.4, 0.6])`.

The VBD onset and R arrays have time first and draw second.
With `additional_dims="broadcast"`, VBD returns the two draws in order.
Sample positions 0 and 1 correspond to renewcast draw labels 11 and 5,
with R held at 0.8 and 1.5 respectively in both the history and the
future. The offline test compares each draw to its saved VBD probability
and independently sums the weights remaining after `T` for the single
day-0 onset. The absolute tolerance is `1e-15` for roundoff in the short
weighted sum and exponential, with zero relative tolerance and an exact
zero check when all lags have elapsed.

## Reproduce the VBD comparison

From the renewcast repository root, fetch the pinned source and use an
isolated environment for its imports.

```sh
reference_dir=$(mktemp -d)
git clone --no-checkout https://github.com/will-s-hart/end-of-outbreak-vbd.git "$reference_dir/vbd" &&
git -C "$reference_dir/vbd" switch --detach f622ff53b30b326da9850bfe4665ba44c1cc35d0 &&
PYTHONPATH="$reference_dir/vbd" uv run --no-project --python 3.14 \
    --with numpy==2.5.5 --with annotated-types==0.7.0 \
    --with joblib==1.5.3 --with tqdm==4.67.3 python - <<'PY'
import numpy as np
from endoutbreakvbd import calc_additional_case_prob_analytical

reproduction_number_samples = np.array([0.8, 1.5])

for onset_counts_vec, first_future_day in (
    ([1, 0], 2),
    ([1, 0, 0], 3),
    ([1, 0, 0, 0], 4),
    ([1, 0, 0], 2),  # Deliberately start one day early.
):
    onset_counts_mat = np.repeat(
        np.asarray(onset_counts_vec)[:, None], reproduction_number_samples.size, axis=1
    )
    risk_samples = calc_additional_case_prob_analytical(
        incidence=onset_counts_mat,
        rep_no_func=lambda days: np.broadcast_to(
            reproduction_number_samples, (len(days), reproduction_number_samples.size)
        ),
        serial_interval_dist_vec=[0, 0.4, 0.6],
        t_calc=first_future_day,
        additional_dims="broadcast",
    )
    print(onset_counts_vec, first_future_day, risk_samples.tolist())
PY
```

The final row shows the error from starting on day 2 for the history
`[1, 0, 0]`. For R = 0.8, VBD returns `0.5506710358827784` instead of
`0.38121660819385916` because it includes lag 2. The difference exceeds
the comparison tolerance for both draws.

Run the offline comparison against the first three rows with either
lag representation.

```sh
pixi run pytest --no-cov tests/test_risk.py -k matches_vbd_draws
```
