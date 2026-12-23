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
