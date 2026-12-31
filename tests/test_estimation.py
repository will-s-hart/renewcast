import subprocess
import sys
from math import log, sqrt

import numpy as np
import pytest
import xarray as xr

from renewcast import Delay, GammaPrior, fit_windowed_reproduction_number

EXAMPLE = [2, 0, 1, 1, 0, 1]
PRIOR = GammaPrior(mean=5, sd=5)
INTERVAL = Delay(first_lag=2, pmf_vec=[0.4, 0.6])
SUMMARIES = ["mean", "sd", "percentile_2_5", "percentile_97_5"]


def _estimate(
    *, windows, onset_counts_vec=EXAMPLE, serial_interval=INTERVAL, prior=PRIOR
):
    return fit_windowed_reproduction_number(
        onset_counts_vec=onset_counts_vec,
        serial_interval=serial_interval,
        windows=windows,
        prior=prior,
    )


def test_estimate_without_model_or_sampler():
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
import renewcast

estimates_ds = renewcast.fit_windowed_reproduction_number(
    onset_counts_vec=[1, 0],
    serial_interval=renewcast.Delay(first_lag=1, pmf_vec=[1]),
    windows=[(1, 1)],
    prior=renewcast.GammaPrior(mean=5.0, sd=5.0),
)
assert estimates_ds["mean"].item() == 1 / 1.2
assert not {"pymc", "pytensor", "nutpie"}.intersection(sys.modules)
""",
        ],
        check=True,
    )


@pytest.mark.parametrize("field", ["mean", "sd"])
@pytest.mark.parametrize(
    "value", [0, -1, np.nan, np.inf, True, np.timedelta64(1, "D"), "5"]
)
def test_invalid_gamma_prior(field, value):
    parameters = {"mean": 5.0, "sd": 5.0}
    parameters[field] = value
    with pytest.raises(ValueError, match=field):
        GammaPrior(**parameters)


@pytest.mark.parametrize(
    "serial_interval", [INTERVAL, Delay(first_lag=1, pmf_vec=[0, 0.4, 0.6])]
)
def test_six_days(serial_interval):
    estimates_ds = _estimate(windows=[(3, 5), (1, 3)], serial_interval=serial_interval)
    assert estimates_ds.sizes == {"group": 1, "window": 2}
    np.testing.assert_array_equal(estimates_ds.start_day, [3, 1])
    np.testing.assert_array_equal(estimates_ds.end_day, [5, 3])
    np.testing.assert_array_equal(estimates_ds.window_onset_count, [[2, 2]])
    # Allow rounding in the short sums and divisions.
    np.testing.assert_allclose(
        estimates_ds.window_infectiousness, [[2.6, 2]], rtol=1e-15
    )
    np.testing.assert_allclose(estimates_ds["mean"], [[3 / 2.8, 3 / 2.2]], rtol=1e-15)
    np.testing.assert_allclose(
        estimates_ds.sd, [[sqrt(3) / 2.8, sqrt(3) / 2.2]], rtol=1e-15
    )
    # Independent integration in specs/windowed-reproduction-number.md.
    # Half the tolerance is for rounding to 12 places, half for arithmetic.
    np.testing.assert_allclose(
        estimates_ds[SUMMARIES].isel(group=0, window=0).to_dataarray(),
        [1.071428571429, 0.618589574132, 0.220954329606, 2.580245595616],
        rtol=0,
        atol=1e-12,
    )
    daily_ds = _estimate(
        windows=[(day, day) for day in range(1, 6)], serial_interval=serial_interval
    )
    np.testing.assert_allclose(
        daily_ds.window_infectiousness, [[0, 0.8, 1.2, 0.4, 1]], rtol=1e-15
    )


def test_noninteger_shape():
    estimates_ds = _estimate(windows=[(3, 5)], prior=GammaPrior(mean=1.5, sd=1))
    # Shape 4.25 and rate 4.1, allowing roundoff in summation.
    np.testing.assert_allclose(estimates_ds["mean"], 4.25 / 4.1, rtol=1e-15)
    np.testing.assert_allclose(estimates_ds.sd, sqrt(4.25) / 4.1, rtol=1e-15)


@pytest.mark.parametrize(
    ("onset_counts_vec", "window"), [(EXAMPLE, (1, 1)), ([0] * 21, (1, 20))]
)
def test_no_infectiousness_returns_exponential_prior(onset_counts_vec, window):
    estimates_ds = _estimate(onset_counts_vec=onset_counts_vec, windows=[window])
    assert (
        estimates_ds.window_onset_count.item()
        == estimates_ds.window_infectiousness.item()
        == 0
    )
    # Exponential inverse CDF. Allow rounding in evaluating the gamma quantiles.
    np.testing.assert_allclose(
        estimates_ds[SUMMARIES].to_dataarray().values.ravel(),
        [5, 5, -5 * log(0.975), -5 * log(0.025)],
        rtol=1e-14,
    )


def test_uninformative_window_preserves_prior_moments_exactly():
    prior = GammaPrior(mean=1.5, sd=0.7)
    estimates_ds = _estimate(windows=[(1, 1), (3, 5)], prior=prior)
    assert estimates_ds["mean"][0, 0].item() == prior.mean
    assert estimates_ds.sd[0, 0].item() == prior.sd


@pytest.mark.parametrize("sd", [1e-200, 1e200])
def test_unrepresentable_gamma_summaries(sd):
    with pytest.raises(ValueError, match="mean and sd"):
        _estimate(windows=[(1, 1)], prior=GammaPrior(mean=1, sd=sd))


@pytest.mark.parametrize("sd", [172, 1e-20])
def test_reject_collapsed_gamma_interval(sd: float) -> None:
    # With no data contribution, both unit-rate percentiles underflow
    # for sd=172. For sd=1e-20 both endpoints round to the prior mean.
    with pytest.raises(ValueError, match="representable gamma summaries"):
        _estimate(
            onset_counts_vec=[0, 0],
            serial_interval=Delay(first_lag=7, pmf_vec=[1]),
            windows=[(1, 1)],
            prior=GammaPrior(mean=1, sd=sd),
        )


def test_lower_percentile_alone_can_round_to_zero() -> None:
    estimates_ds = _estimate(windows=[(1, 1)], prior=GammaPrior(mean=1, sd=20))
    assert estimates_ds.percentile_2_5.item() == 0
    assert estimates_ds.percentile_97_5.item() > 0


@pytest.mark.parametrize(
    ("onset_counts_vec", "window"), [([2, 0, 0], (1, 2)), ([2, 1, 0], (2, 2))]
)
def test_zero_onsets_update_rate_even_after_impossible_history(
    onset_counts_vec, window
):
    estimates_ds = _estimate(onset_counts_vec=onset_counts_vec, windows=[window])
    assert estimates_ds.window_onset_count.item() == 0
    assert estimates_ds.window_infectiousness.item() == 0.8
    assert estimates_ds["mean"].item() == estimates_ds.sd.item() == 1


def test_check_daily_support_before_summing_window():
    with pytest.raises(ValueError, match="day 1"):
        _estimate(onset_counts_vec=[2, 1, 0], windows=[(1, 2)])


def test_first_impossible_day_across_unordered_windows():
    with pytest.raises(ValueError, match="day 2"):
        _estimate(
            onset_counts_vec=[0, 1, 1, 0, 1],
            serial_interval=Delay(first_lag=5, pmf_vec=[1]),
            windows=[(4, 4), (2, 3)],
        )


def test_only_requested_days_must_have_possible_parents():
    # Day 2 is impossible but can supply parents on day 3.
    counts_vec = [0, 0, 1, 1, 0, 1]
    interval = Delay(first_lag=1, pmf_vec=[1])
    estimates_ds = _estimate(
        onset_counts_vec=counts_vec, serial_interval=interval, windows=[(1, 1), (3, 4)]
    )
    earlier_ds = _estimate(
        onset_counts_vec=counts_vec[:5], serial_interval=interval, windows=[(3, 4)]
    )
    xr.testing.assert_identical(estimates_ds.isel(window=1), earlier_ds.isel(window=0))
    assert earlier_ds.window_infectiousness.item() == 2


def test_small_positive_infectiousness_after_large_total():
    # Subtracting cumulative sums would lose the entire second day's weight.
    estimates_ds = _estimate(
        onset_counts_vec=[1, 0, 1],
        serial_interval=Delay(first_lag=1, pmf_vec=[1, 1e-20]),
        windows=[(2, 2)],
        prior=GammaPrior(mean=1e20, sd=1e20),
    )
    assert estimates_ds.window_infectiousness.item() == 1e-20
    assert estimates_ds["mean"].item() == 1e20


def test_window_start_must_be_at_least_one():
    onset_counts_vec = [0, 0, 0]
    estimates_ds = _estimate(onset_counts_vec=onset_counts_vec, windows=[(1, 1)])
    assert estimates_ds.start_day.item() == estimates_ds.end_day.item() == 1

    with pytest.raises(ValueError, match="1 <= start_day"):
        _estimate(onset_counts_vec=onset_counts_vec, windows=[(0, 1)])


@pytest.mark.parametrize(
    "windows",
    [
        [],
        [(2, 1)],
        [(1, 6)],
        [(1, 2.0)],
        [(True, 2)],
        [(1, np.timedelta64(1, "D"))],
        [(1,)],
        [1, 2],
    ],
)
def test_invalid_windows(windows):
    with pytest.raises(ValueError, match="windows"):
        _estimate(windows=windows)


@pytest.mark.parametrize(
    "onset_counts_vec",
    [
        [],
        [1],
        [[2, 0]],
        [-1, 0],
        [2, 0.1],
        [2, np.nan],
        [1, np.inf],
        [True, False],
        np.ma.array([1, 0], mask=[False, True]),
        xr.DataArray([1, 0], dims="time", coords={"time": [0, 1]}),
        xr.DataArray([1, 0], dims="day"),
        *(
            xr.DataArray([1, 0], dims="day", coords={"day": days})
            for days in ([0, 2], [0, 0], [1, 2], [0.0, 1.0])
        ),
    ],
)
def test_invalid_series(onset_counts_vec):
    with pytest.raises(ValueError, match="onset_counts_vec"):
        _estimate(onset_counts_vec=onset_counts_vec, windows=[(1, 1)])


def test_labeled_series_and_numpy_endpoints():
    counts_da = xr.DataArray(EXAMPLE, coords={"day": np.arange(6)})
    xr.testing.assert_identical(
        _estimate(onset_counts_vec=counts_da, windows=np.array([[1, 3], [3, 5]])),
        _estimate(windows=[(1, 3), (3, 5)]),
    )


@pytest.mark.parametrize(
    "serial_interval",
    [
        None,
        Delay(first_lag=0, pmf_vec=[0, 1]),
        Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
    ],
)
def test_require_positive_lags(serial_interval):
    with pytest.raises(ValueError, match="serial_interval starting at lag 1 or later"):
        _estimate(windows=[(1, 3)], serial_interval=serial_interval)


def test_require_gamma_prior():
    with pytest.raises(TypeError, match="GammaPrior"):
        _estimate(windows=[(1, 3)], prior=None)


@pytest.mark.slow
def test_prior_simulation():
    rng = np.random.default_rng(42)
    n_draws = 2_000_000
    reproduction_number_samples = rng.exponential(scale=5, size=n_draws)
    # Two day-0 parents can transmit on day 3. Only the day-2 parent
    # contributes on day 4. Discard nonmatches before simulating day 5.
    day_3_samples = rng.poisson(0.6 * reproduction_number_samples) + rng.poisson(
        0.6 * reproduction_number_samples
    )
    day_4_samples = rng.poisson(0.4 * reproduction_number_samples)
    remaining_samples = reproduction_number_samples[
        (day_3_samples == 1) & (day_4_samples == 0)
    ]
    # The day-2 and day-3 parents each get an independent draw.
    day_5_samples = rng.poisson(0.6 * remaining_samples) + rng.poisson(
        0.4 * remaining_samples
    )
    retained_samples = remaining_samples[day_5_samples == 1]
    n_retained = retained_samples.size
    estimates_ds = _estimate(windows=[(3, 5)])

    # Four Monte Carlo standard errors per comparison, as in the specification.
    probability = 0.48 / 2.8**3
    assert abs(n_retained / n_draws - probability) <= 4 * sqrt(
        probability * (1 - probability) / n_draws
    )
    assert abs(retained_samples.mean() - 3 / 2.8) <= 4 * sqrt(3) / (
        2.8 * sqrt(n_retained)
    )
    for name, probability in [("percentile_2_5", 0.025), ("percentile_97_5", 0.975)]:
        fraction = np.mean(retained_samples < estimates_ds[name].item())
        assert abs(fraction - probability) <= 4 * sqrt(
            probability * (1 - probability) / n_retained
        )
