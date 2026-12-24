# 4. Refit a growing series with nutpie

[Decision 1](0001-pymc-and-nutpie.md) calls for reusing the compiled
model as observations arrive. Can we do that without changing the
posterior for any day?

## Comparison

Use the constant R prior and two- and three-day serial interval from
[the model design](0003-model-design.md) with the
[Poisson renewal likelihood](../specs/poisson.md#serial-interval-as-a-special-case).
Fit the same series on 60 consecutive days, first with a fresh model for
each prefix and independently with fixed storage and a mask. Include
compilation in both times. Count model compilations and compare the
posterior mean and standard deviation of R for each pair of fits.

Flag differences larger than four combined Monte Carlo standard errors.
With independent seeds, combine the two errors in quadrature. Under a
normal approximation, four standard errors gives fewer than 0.01 expected
flags across the 120 comparisons if the targets agree.
