import ctypes
import warnings
from dataclasses import replace
from functools import partial
from math import expm1, lgamma, log
from statistics import NormalDist
from sys import _getframe
from time import process_time
from unittest.mock import patch

import arviz_stats as stats
import numpy as np
import nutpie
import pymc as pm
import pytensor.tensor as pt
import pytest
import xarray as xr
from numba.core import event
from numpy.random import default_rng
from nutpie.compile_pymc import CompiledPyMCModel

from renewcast import (
    ConstantReproductionNumber,
    Delay,
    Fit,
    LognormalPrior,
    Model,
    ModelFitter,
    PiecewiseReproductionNumber,
    compute_additional_case_risk,
    compute_additional_transmission_risk,
    fit_model,
    simulate_outbreak,
)
from renewcast.fitting import _build_model, _diagnose

PRIOR = LognormalPrior(median=1.0, percentile_2_5=0.2)
CONSTANT = ConstantReproductionNumber(prior=PRIOR)
ONSET = Model(
    reproduction_number_model=CONSTANT,
    timing="symptom_onset",
    incubation_period=Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
    onset_to_transmission=Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
)
SERIAL = Model(
    reproduction_number_model=CONSTANT,
    timing="serial_interval",
    serial_interval=Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
)
PADDED = replace(SERIAL, serial_interval=Delay(first_lag=1, pmf_vec=[0, 0.4, 0.6]))
GUIDE_ONSET_COUNTS_VEC = (1, 0, 1, 2, 0, 1)

_FIRST_REFIT_DAY = 11
_LAST_REFIT_DAY = 70
_REFIT_CHANGE_DAY = 7
_REFIT_DRAWS = 4000


def _data_log_likelihood(*, model, onset_counts_vec):
    # Independent parameters let us test arbitrary paths, including zero R.
    def build_daily(*, n_days, n_groups):
        return pm.Normal("daily", shape=(n_groups, n_days))

    graph = _build_model(
        model=replace(model, reproduction_number_model=build_daily),
        onset_counts_vec=np.asarray(onset_counts_vec),
    )
    return graph.compile_logp(vars=graph.potentials)


def test_infection_day_and_zero_likelihood():
    # Evaluate the data term directly so day 0 needs no future change day.
    first = _data_log_likelihood(model=ONSET, onset_counts_vec=[1])
    assert first({"daily": [[2.0]]}) == 0
    evaluate = _data_log_likelihood(model=ONSET, onset_counts_vec=[1, 1])
    for last in (0.8, 3.0):
        # Allow roundoff in the logarithm and subtraction.
        assert evaluate({"daily": [[2.0, last]]}) == pytest.approx(
            np.log(0.25) - 0.25, abs=1e-14
        )
    assert evaluate({"daily": [[0.0, 1.0]]}) == -np.inf


@pytest.mark.parametrize(
    ("value", "expected"),
    [(0.0, 0.0), (1.0, 0.0), (-1.0, -np.inf), (np.inf, -np.inf), (np.nan, -np.inf)],
    ids=["zero", "positive", "negative", "infinite", "nan"],
)
def test_custom_reproduction_number_draw_validity(
    *, value: float, expected: float
) -> None:
    # Day 0 is conditioned on and the compiled potentials exclude the prior.
    evaluate = _data_log_likelihood(model=ONSET, onset_counts_vec=[1])
    assert evaluate({"daily": [[value]]}) == expected


def test_valid_custom_reproduction_number_path() -> None:
    onset_counts_vec = np.array([1, 0, 1])
    reproduction_number_vec = np.ones(3)
    expected = _daily_sum(
        model=ONSET,
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=reproduction_number_vec,
    )
    evaluate = _data_log_likelihood(model=ONSET, onset_counts_vec=onset_counts_vec)
    # Allow roundoff from reordering the short sums and evaluating log-factorials.
    assert evaluate({"daily": reproduction_number_vec[None, :]}) == pytest.approx(
        expected, abs=1e-13, rel=0
    )


@pytest.mark.parametrize(
    "reproduction_number_vec",
    [
        [-0.1, 1.0, 1.0],
        [1.0, -0.1, 1.0],
        [1.0, 1.0, -0.1],
        [1.0, 1.0, np.nan],
    ],
    ids=["negative-day-0", "negative-day-1", "negative-day-2", "nan-day-2"],
)
def test_one_invalid_day_rejects_custom_reproduction_number_path(
    *, reproduction_number_vec: list[float]
) -> None:
    # The minimum incubation lag is one day, so day 2 cannot affect observed onsets.
    evaluate = _data_log_likelihood(model=ONSET, onset_counts_vec=[1, 0, 1])
    assert evaluate({"daily": [reproduction_number_vec]}) == -np.inf


@pytest.mark.parametrize("model", [SERIAL, PADDED])
def test_each_zero_day_contributes(model):
    totals = [
        _data_log_likelihood(model=model, onset_counts_vec=[1] + [0] * day)(
            {"daily": [[2.0] + [0.8] * day]}
        )
        for day in range(4)
    ]
    assert totals[0] == 0
    # One product and a difference in double precision.
    np.testing.assert_allclose(np.diff(totals), [0, -0.32, -0.48], atol=1e-15, rtol=0)


@pytest.mark.parametrize("model", [ONSET, SERIAL])
@pytest.mark.parametrize("onset_counts_vec", [[1, 0, 1, 2, 0, 1], [2, 0, 3, 0, 0]])
def test_data_only_matches_daily_sums(model, onset_counts_vec):
    n_days = len(onset_counts_vec)
    reproduction_number_vec = np.array([2, 0.8, 1.1, 0.4, 1.4, 0.3])[:n_days]
    expected = _daily_sum(
        model=model,
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=reproduction_number_vec,
    )
    evaluate = _data_log_likelihood(model=model, onset_counts_vec=onset_counts_vec)
    # Allow roundoff from reordering the short sums and evaluating log-factorials.
    assert evaluate({"daily": reproduction_number_vec[None, :]}) == pytest.approx(
        expected, abs=1e-13
    )


def _daily_sum(
    *, model: Model, onset_counts_vec: np.ndarray, reproduction_number_vec: np.ndarray
) -> float:
    # Day-by-day sums with explicit lag keys from the guide.
    if model.timing == "symptom_onset":
        transmission, incubation = {0: 0.5, 1: 0.5}, {1: 0.25, 2: 0.75}
    else:
        transmission, incubation = {2: 0.4, 3: 0.6}, {0: 1}
    expected = 0.0
    for day, count in enumerate(onset_counts_vec[1:], start=1):
        mean = sum(
            onset_counts_vec[parent]
            * transmission.get(infection - parent, 0)
            * reproduction_number_vec[infection]
            * incubation.get(day - infection, 0)
            for parent in range(day)
            for infection in range(parent, day + 1)
        )
        expected -= mean
        if count:
            expected += count * log(mean) - lgamma(count + 1)
    return expected


@pytest.mark.parametrize(
    "counts",
    [
        [],
        [-1],
        [0.5],
        [1, np.nan],
        [np.inf],
        [[1]],
        [1, None],
        np.ma.array([1, 0], mask=[False, True]),
        xr.DataArray([1, 0], coords={"day": [0, 2]}),
    ],
)
def test_invalid_counts(counts):
    with pytest.raises(ValueError, match="onset_counts_vec"):
        fit_model(model=ONSET, onset_counts_vec=counts, rng=default_rng(42))


@pytest.fixture(params=["single", "reusable"])
def fit_onset_series(request):
    if request.param == "single":
        return partial(fit_model, model=ONSET)
    return ModelFitter(model=ONSET).fit


@pytest.mark.parametrize(
    ("counts_da", "message"),
    [
        pytest.param(
            xr.DataArray([1, 0, 1], dims="time", coords={"time": [0, 1, 5]}),
            "'day' dimension with consecutive integer coordinates starting at 0",
            id="wrong-dimension",
        ),
        pytest.param(
            xr.DataArray([[1, 0, 1]], dims=("group", "day"), coords={"day": [0, 1, 2]}),
            "'day' dimension with consecutive integer coordinates starting at 0",
            id="extra-dimension",
        ),
        *[
            pytest.param(
                xr.DataArray([1, 0, 1], dims="day", coords={"day": day_vec}),
                "consecutive day coordinates starting at 0",
                id=case,
            )
            for case, day_vec in [
                ("gap", [0, 1, 5]),
                ("duplicate", [0, 1, 1]),
                ("nonzero-start", [1, 2, 3]),
            ]
        ],
        pytest.param(
            xr.DataArray([1, 0, 1], dims="day"),
            "integer day coordinates",
            id="missing-coordinates",
        ),
        pytest.param(
            xr.DataArray([1, 0, 1], dims="day", coords={"day": [0.0, 1.0, 2.0]}),
            "integer day coordinates",
            id="float-coordinates",
        ),
    ],
)
def test_invalid_labeled_onset_days(fit_onset_series, counts_da, message):
    with (
        patch.object(
            nutpie,
            "compile_pymc_model",
            side_effect=AssertionError("Invalid onset days reached compilation"),
        ),
        pytest.raises(ValueError, match=message),
    ):
        fit_onset_series(onset_counts_vec=counts_da, rng=default_rng(42))


def test_labeled_onset_days_match_positional_counts(fit_onset_series):
    counts = [1, 0, 1]
    counts_da = xr.DataArray(counts, dims="day", coords={"day": [0, 1, 2]})
    positional = fit_onset_series(onset_counts_vec=counts, rng=default_rng(42))
    labeled = fit_onset_series(onset_counts_vec=counts_da, rng=default_rng(42))
    np.testing.assert_array_equal(positional.onset_counts_vec, counts)
    np.testing.assert_array_equal(labeled.onset_counts_vec, positional.onset_counts_vec)
    xr.testing.assert_equal(labeled.posterior.day, positional.posterior.day)
    np.testing.assert_array_equal(labeled.posterior.day, counts_da.day)


@pytest.mark.parametrize(
    ("model", "counts", "day"),
    [
        (ONSET, [0, 1, 1], 1),
        (SERIAL, [1, 1], 1),
        (PADDED, [1, 1], 1),
        (ONSET, [1, 0, 0, 0, 1, 1], 4),
    ],
)
def test_impossible_history(model, counts, day):
    with pytest.raises(ValueError, match=f"day {day}"):
        fit_model(model=model, onset_counts_vec=counts, rng=default_rng(42))


@pytest.fixture(
    scope="module", params=[ONSET, SERIAL], ids=["symptom_onset", "serial_interval"]
)
def guide_fit(*, request: pytest.FixtureRequest) -> Fit:
    model = request.param
    fit = fit_model(
        model=model, onset_counts_vec=GUIDE_ONSET_COUNTS_VEC, rng=default_rng(42)
    )
    assert fit.model is model
    return fit


def test_guide_fit(*, guide_fit: Fit) -> None:
    fit = guide_fit
    assert isinstance(fit, Fit)
    np.testing.assert_array_equal(fit.onset_counts_vec, GUIDE_ONSET_COUNTS_VEC)
    xr.testing.assert_equal(fit.posterior, fit.inference_data.posterior.to_dataset())
    daily_da = fit.posterior["reproduction_number"]
    assert daily_da.dims == ("chain", "draw", "group", "day")
    assert daily_da.shape == (4, 1000, 1, 6)
    np.testing.assert_array_equal(daily_da.day, np.arange(6))
    np.testing.assert_array_equal(daily_da.group, [0])
    assert (daily_da > 0).all()
    assert (daily_da == daily_da.isel(day=0)).all()
    assert np.isfinite(fit.diagnostics_ds.to_dataarray()).all()


def test_guide_fit_risks(*, guide_fit: Fit) -> None:
    fit = guide_fit
    daily_da = fit.posterior["reproduction_number"]
    last_da = daily_da.isel(day=-1, drop=True)
    last_data_day = 5
    incubation = fit.model.incubation_period
    transmission = fit.model.onset_to_transmission
    if transmission is None:
        transmission = fit.model.serial_interval
    assert transmission is not None
    transmission_weights = dict(
        enumerate(transmission.pmf_vec, start=transmission.first_lag)
    )
    remaining_infectiousness = sum(
        count * weight
        for onset_day, count in enumerate(GUIDE_ONSET_COUNTS_VEC)
        for lag, weight in transmission_weights.items()
        if onset_day + lag > last_data_day
    )
    incubation_weights = (
        {0: 1.0}
        if incubation is None
        else dict(enumerate(incubation.pmf_vec, start=incubation.first_lag))
    )
    # Only infections through the cutoff that lead to later onsets count here.
    incubating_weights_vec = [
        sum(
            count * transmission_weights.get(infection_day - onset_day, 0.0)
            for onset_day, count in enumerate(GUIDE_ONSET_COUNTS_VEC)
        )
        * sum(
            weight
            for lag, weight in incubation_weights.items()
            if infection_day + lag > last_data_day
        )
        for infection_day in range(last_data_day + 1)
    ]
    expected_incubating_samples = [
        sum(
            weight * reproduction_number
            for weight, reproduction_number in zip(
                incubating_weights_vec, reproduction_number_vec, strict=True
            )
        )
        for reproduction_number_vec in daily_da.values.reshape(-1, last_data_day + 1)
    ]

    futures = [0.8, last_da] if incubation is None else [0.8, last_da, 0.0]
    expected_coords = last_da.assign_coords(last_data_day=last_data_day).coords
    for future in futures:
        case_da = compute_additional_case_risk(
            fit=fit, future_reproduction_number=future
        )
        transmission_da = compute_additional_transmission_risk(
            fit=fit, future_reproduction_number=future
        )
        future_samples = np.broadcast_to(future, last_da.shape).ravel()
        expected_case_samples = []
        expected_transmission_samples = []
        # Constant-future formulas in docs/specs/poisson.md#constant-r-and-bounds.
        for future_reproduction_number, expected_incubating in zip(
            future_samples, expected_incubating_samples, strict=True
        ):
            expected_remaining_infections = (
                future_reproduction_number * remaining_infectiousness
            )
            expected_case_samples.append(
                -expm1(-expected_remaining_infections - expected_incubating)
            )
            expected_transmission_samples.append(
                -expm1(
                    -expected_remaining_infections
                    + expected_incubating * expm1(-future_reproduction_number)
                )
            )
        for result_da, expected_samples in (
            (case_da, expected_case_samples),
            (transmission_da, expected_transmission_samples),
        ):
            assert result_da.dims == ("chain", "draw", "group")
            xr.testing.assert_identical(
                result_da.coords.to_dataset(), expected_coords.to_dataset()
            )
            # Allow float64 roundoff as in the specification's worked check.
            np.testing.assert_allclose(
                result_da.values,
                np.reshape(expected_samples, last_da.shape),
                rtol=0,
                atol=1e-13,
            )
        if incubation is None:
            xr.testing.assert_equal(case_da.rename(None), transmission_da.rename(None))
        elif isinstance(future, float) and future == 0:
            assert (transmission_da == 0).all()
            assert (case_da > 0).all()


def test_fit_model_uses_supplied_generator() -> None:
    counts = [1, 0, 1, 2, 0, 1]
    first, repeated, different = (
        fit_model(
            model=SERIAL, onset_counts_vec=counts, rng=default_rng(seed)
        ).posterior["reproduction_number"]
        for seed in (42, 42, 43)
    )
    xr.testing.assert_identical(first, repeated)
    assert not np.array_equal(first.values, different.values)


def test_piecewise_prior_and_change_day():
    piecewise = PiecewiseReproductionNumber(
        change_days_vec=(2,), priors=(PRIOR, LognormalPrior(median=3, percentile_2_5=1))
    )
    model = replace(ONSET, reproduction_number_model=piecewise)
    graph = _build_model(model=model, onset_counts_vec=np.zeros(4))
    periods = graph["period_reproduction_number"]
    # Check both original-scale quantiles by the PyMC CDF. Allow float64
    # roundoff from the normal quantile, log and inverse error function.
    for values, probability in [([1.0, 3.0], 0.5), ([0.2, 1.0], 0.025)]:
        actual = np.exp(pm.logcdf(periods, np.array(values)).eval())
        np.testing.assert_allclose(actual, probability, rtol=0, atol=1e-13)

    # For independent periods the log density change in the first R
    # is the same at either value of the second. Allow subtraction roundoff.
    log_prior = graph.compile_logp(vars=graph.free_RVs, jacobian=False)
    changes = [
        log_prior({"period_reproduction_number_log__": np.log([1.0, second])})
        - log_prior({"period_reproduction_number_log__": np.log([0.2, second])})
        for second in (1.0, 3.0)
    ]
    assert changes[0] == pytest.approx(changes[1], abs=1e-13)

    fit = fit_model(model=model, onset_counts_vec=[0, 0, 0, 0], rng=default_rng(42))
    periods_da = fit.posterior["period_reproduction_number"]
    assert not (periods_da[..., 0] == periods_da[..., 1]).all()
    np.testing.assert_array_equal(
        fit.posterior["reproduction_number"][:, :, 0, :], periods_da[..., [0, 0, 1, 1]]
    )


def test_weekly_function_and_trailing_zero():
    def build_weekly(*, n_groups, n_days):
        weekday = pm.LogNormal("weekday_reproduction_number", mu=0.0, sigma=0.5)
        day_vec = pt.arange(n_days)
        return pt.broadcast_to(
            weekday * pt.where(day_vec % 7 < 5, 1.0, 0.5), (n_groups, n_days)
        )

    model = replace(ONSET, reproduction_number_model=build_weekly)
    counts = np.array([1, 0, 1, 2, 0, 1, 0, 0])
    fit = fit_model(model=model, onset_counts_vec=counts, rng=default_rng(42))
    counts[-1] = 10
    assert fit.onset_counts_vec[-1] == 0
    np.testing.assert_array_equal(
        fit.posterior["reproduction_number"][:, :, 0, :],
        fit.posterior["weekday_reproduction_number"].values[..., None]
        * [1, 1, 1, 1, 1, 0.5, 0.5, 1],
    )


@pytest.mark.parametrize("reuse_compilation", [False, True], ids=["single", "reusable"])
def test_warn_at_call_site_on_disagreeing_chains(*, reuse_compilation: bool) -> None:
    draws_mat = default_rng(42).lognormal(size=(4, 500))
    draws_mat[0] *= 10
    inference_data = xr.DataTree.from_dict(
        {
            "posterior": xr.Dataset(
                {
                    "period_reproduction_number": (
                        ("chain", "draw", "period"),
                        draws_mat[..., None],
                    ),
                }
            ),
            "sample_stats": xr.Dataset(
                {"diverging": (("chain", "draw"), np.zeros_like(draws_mat, dtype=bool))}
            ),
        }
    )
    if reuse_compilation:
        fit_series = ModelFitter(model=SERIAL).fit
    else:
        fit_series = partial(fit_model, model=SERIAL)

    with patch.object(nutpie, "sample", return_value=inference_data):
        with pytest.warns(RuntimeWarning, match="convergence.*R-hat") as caught:
            fit = fit_series(onset_counts_vec=[1, 0, 0], rng=default_rng(42))
        call_line = _getframe().f_lineno - 1
    (warning,) = caught
    assert warning.filename == __file__
    assert warning.lineno == call_line
    assert fit.diagnostics_ds.max_r_hat > 1.01
    assert fit.diagnostics_ds.min_bulk_effective_sample_size < 400


@pytest.mark.parametrize(
    ("r_hat", "bulk", "tail", "n_divergences", "warns"),
    [
        pytest.param(1.01, 400.0, 400.0, 0, False, id="passing-boundaries"),
        pytest.param(1.01, 400.0, 400.0, 1, True, id="divergence"),
        pytest.param(1.011, 400.0, 400.0, 0, True, id="r-hat"),
        pytest.param(1.01, 399.0, 400.0, 0, True, id="bulk-ess"),
        pytest.param(1.01, 400.0, 399.0, 0, True, id="tail-ess"),
    ],
)
def test_convergence_warning_thresholds(
    *, r_hat: float, bulk: float, tail: float, n_divergences: int, warns: bool
) -> None:
    # Supply exact ArviZ results so each warning has a single cause.
    effective_sample_sizes = {"bulk": bulk, "tail": tail}
    with (
        patch.object(stats, "rhat", return_value=xr.Dataset({"parameter": r_hat})),
        patch.object(
            stats,
            "ess",
            side_effect=lambda posterior, *, method: xr.Dataset(
                {"parameter": effective_sample_sizes[method]}
            ),
        ),
        warnings.catch_warnings(record=True) as caught,
    ):
        warnings.simplefilter("always", RuntimeWarning)
        diagnostics_ds = _diagnose(posterior=xr.Dataset(), n_divergences=n_divergences)

    assert [warning.category for warning in caught] == (
        [RuntimeWarning] if warns else []
    )
    xr.testing.assert_identical(
        diagnostics_ds,
        xr.Dataset(
            {
                "max_r_hat": r_hat,
                "min_bulk_effective_sample_size": bulk,
                "min_tail_effective_sample_size": tail,
                "n_divergences": n_divergences,
            }
        ),
    )


@pytest.mark.parametrize("days", [(), (0,), (-1,), (2, 1), (2, 2), (True,), (1.5,)])
def test_invalid_change_days(days):
    with pytest.raises(ValueError, match="change_days_vec"):
        PiecewiseReproductionNumber(
            change_days_vec=days, priors=(PRIOR,) * (len(days) + 1)
        )


@pytest.mark.parametrize("priors", [(PRIOR,), (PRIOR, 0.5)])
def test_one_prior_per_period(priors):
    with pytest.raises(ValueError, match="one LognormalPrior per period"):
        PiecewiseReproductionNumber(change_days_vec=(1,), priors=priors)


def test_change_after_last_day():
    piecewise = PiecewiseReproductionNumber(change_days_vec=(2,), priors=(PRIOR, PRIOR))
    with pytest.raises(ValueError, match="change day"):
        fit_model(
            model=replace(ONSET, reproduction_number_model=piecewise),
            onset_counts_vec=[1, 1],
            rng=default_rng(42),
        )


def test_require_model_and_generator():
    with pytest.raises(TypeError, match="Model"):
        fit_model(model=None, onset_counts_vec=[1], rng=default_rng(42))  # ty: ignore[invalid-argument-type]
    with pytest.raises(TypeError, match="Generator"):
        fit_model(model=ONSET, onset_counts_vec=[1], rng=42)  # ty: ignore[invalid-argument-type]


@pytest.mark.parametrize("shape", [(2,), (2, 2), (1, 1)])
def test_require_group_and_day_axes(shape):
    def build_wrong_shape(*, n_groups, n_days):
        return pt.ones(shape)

    with pytest.raises(ValueError, match="shape"):
        fit_model(
            model=replace(ONSET, reproduction_number_model=build_wrong_shape),
            onset_counts_vec=[1, 1],
            rng=default_rng(42),
        )


@pytest.mark.parametrize("value", [-1.0, np.inf, np.nan])
def test_invalid_fixed_custom_value(value):
    def build_invalid(*, n_groups, n_days):
        return pt.full((n_groups, n_days), value)

    with pytest.raises(ValueError, match="finite, nonnegative"):
        fit_model(
            model=replace(ONSET, reproduction_number_model=build_invalid),
            onset_counts_vec=[1, 0],
            rng=default_rng(42),
        )


def _build_stacked(*, n_groups, n_days):
    return pt.stack([0.0, pm.LogNormal("later")])[None, :]


def _build_assigned(*, n_groups, n_days):
    daily_by_group = pm.LogNormal("daily", shape=(n_groups, n_days))
    return pt.set_subtensor(daily_by_group[0, 0], 0.0)


def _build_masked(*, n_groups, n_days):
    return pm.LogNormal("later") * np.array([[0.0, 1.0]])


def _build_all_masked(*, n_groups, n_days):
    daily_by_group = pm.LogNormal("daily", shape=(n_groups, n_days))
    return daily_by_group * np.zeros(n_days)


def _build_cutoff(*, n_groups, n_days):
    active_vec = pt.where(pt.arange(n_days) < 2, 1.0, 0.0)
    return pt.broadcast_to(pm.LogNormal("early") * active_vec, (n_groups, n_days))


def _build_variable_first_day(*, n_groups, n_days):
    parameter = pm.Normal("parameter", initval=0.0)
    active = pt.where(parameter > 0, parameter, 0.0)
    return pt.broadcast_to(active * pt.eq(pt.arange(n_days), 0), (n_groups, n_days))


@pytest.mark.parametrize(
    ("build", "counts", "day"),
    [
        (_build_stacked, [1, 1], 1),
        (_build_assigned, [1, 1], 1),
        (_build_masked, [1, 1], 1),
        (_build_all_masked, [1, 1], 1),
        # Infections through day 1 can produce onsets through day 3.
        (_build_cutoff, [1, 1, 1, 1, 1, 0], 4),
        (_build_variable_first_day, [1, 1, 1, 1], 3),
    ],
)
def test_fixed_zero_in_custom_model(build, counts, day):
    with pytest.raises(ValueError, match=f"day {day}"):
        fit_model(
            model=replace(ONSET, reproduction_number_model=build),
            onset_counts_vec=counts,
            rng=default_rng(42),
        )


def test_concatenated_zero_rules_out_day_one() -> None:
    def build_path(*, n_groups: int, n_days: int) -> pt.TensorVariable:
        later_by_group = pm.LogNormal("later", shape=(n_groups, n_days - 1))
        return pt.concatenate([pt.zeros((1, 1)), later_by_group], axis=1)

    # Incubation takes at least one day, so only day 0 can supply this onset.
    with (
        patch.object(
            nutpie,
            "compile_pymc_model",
            side_effect=AssertionError("Impossible history reached compilation"),
        ),
        pytest.raises(ValueError, match="day 1"),
    ):
        fit_model(
            model=replace(ONSET, reproduction_number_model=build_path),
            onset_counts_vec=[1, 1],
            rng=default_rng(42),
        )


def test_concatenated_positive_first_day() -> None:
    def build_path(*, n_groups: int, n_days: int) -> pt.TensorVariable:
        later_by_group = pm.LogNormal(
            "later", shape=(n_groups, n_days - 1), default_transform=None
        )
        return pt.concatenate([pt.full((1, 1), 2.0), later_by_group], axis=1)

    graph = _build_model(
        model=replace(ONSET, reproduction_number_model=build_path),
        onset_counts_vec=np.array([1, 1]),
    )
    evaluate = graph.compile_logp(vars=graph.potentials)
    # Two observed onsets in the Poisson specification. Allow log roundoff.
    assert evaluate({"later": [[0.8]]}) == pytest.approx(log(0.25) - 0.25, abs=1e-14)


def test_concatenated_initial_zero_allows_other_draws() -> None:
    def build_path(*, n_groups: int, n_days: int) -> pt.TensorVariable:
        parameter_by_group = pm.Normal("parameter", shape=(n_groups, 1))
        return pt.concatenate(
            [parameter_by_group**2, pt.ones((n_groups, n_days - 1))], axis=1
        )

    graph = _build_model(
        model=replace(ONSET, reproduction_number_model=build_path),
        onset_counts_vec=np.array([1, 1]),
    )
    evaluate = graph.compile_logp(vars=graph.potentials)
    assert evaluate(graph.initial_point()) == -np.inf
    assert np.isfinite(evaluate({"parameter": [[1.0]]}))


def test_zero_at_initial_point_allows_other_draws():
    graph = _build_model(
        model=replace(ONSET, reproduction_number_model=_build_variable_first_day),
        onset_counts_vec=np.array([1, 1]),
    )
    evaluate = graph.compile_logp(vars=graph.potentials)
    assert evaluate(graph.initial_point()) == -np.inf
    assert np.isfinite(evaluate({"parameter": 1.0}))


def test_custom_model_with_nested_changes() -> None:
    n_changes = 14
    n_observed_days = 60

    def build_nested_changes(*, n_groups: int, n_days: int) -> pt.TensorVariable:
        daily_by_group = pm.LogNormal("start", shape=(n_groups, n_days))
        effect_vec = pm.LogNormal("effect", shape=n_changes)
        day_vec = pt.arange(n_days)
        for change in range(n_changes):
            daily_by_group = pt.where(
                day_vec >= 3 * (change + 1),
                daily_by_group * effect_vec[change],
                daily_by_group,
            )
        return daily_by_group

    counts_vec = np.zeros(n_observed_days)
    counts_vec[:2] = 1
    start = process_time()
    _build_model(
        model=replace(ONSET, reproduction_number_model=build_nested_changes),
        onset_counts_vec=counts_vec,
    )
    # Leave ample headroom for graph building across CI platforms. Expanding
    # the shared branches separately took about a minute for these 14 steps.
    assert process_time() - start < 10


def test_require_parameter_to_fit():
    def build_fixed(*, n_groups, n_days):
        return pt.ones((n_groups, n_days))

    with pytest.raises(ValueError, match="prior"):
        fit_model(
            model=replace(ONSET, reproduction_number_model=build_fixed),
            onset_counts_vec=[1, 1],
            rng=default_rng(42),
        )


def _compiled_likelihood(
    *, compiled: CompiledPyMCModel, period_reproduction_number_vec: np.ndarray
) -> float:
    # Use the same callback and data pointers as the sampler (decision 4).
    log_period_vec = np.log(period_reproduction_number_vec)
    gradient_vec = np.empty_like(log_period_vec)
    joint = ctypes.c_double()
    pointer = ctypes.POINTER(ctypes.c_double)
    status = compiled.compiled_logp_func.ctypes(
        log_period_vec.size,
        log_period_vec.ctypes.data_as(pointer),
        gradient_vec.ctypes.data_as(pointer),
        ctypes.byref(joint),
        compiled.user_data.ctypes.data,
    )
    assert status == 0
    # Including the transform Jacobian gives independent normal priors on log R.
    prior = NormalDist(0, log(0.2) / NormalDist().inv_cdf(0.025))
    return joint.value - sum(log(prior.pdf(value)) for value in log_period_vec)


@pytest.mark.parametrize("model", [ONSET, SERIAL])
@pytest.mark.parametrize("n_periods", [1, 2])
def test_daily_refits(*, model: Model, n_periods: int) -> None:
    if n_periods == 2:
        model = replace(
            model,
            reproduction_number_model=PiecewiseReproductionNumber(
                change_days_vec=(7,), priors=(PRIOR, PRIOR)
            ),
        )
    if model.timing == "symptom_onset" and n_periods == 1:
        counts_vec = np.array([1, 1, 2])
    else:
        counts_vec = np.array([5, 0, 2, 3, 1, 2, 1, 4, 0, 3])
    first_length = len(counts_vec) - 2
    rng = default_rng(51)
    with (
        patch.object(
            nutpie, "compile_pymc_model", wraps=nutpie.compile_pymc_model
        ) as compile_model,
        patch.object(nutpie, "sample", wraps=nutpie.sample) as sample,
    ):
        fitter = ModelFitter(model=model)
        fits = [fitter.fit(onset_counts_vec=counts_vec[:first_length], rng=rng)]
        with event.install_recorder("numba:compile") as recorder:
            for n_days in range(first_length + 1, len(counts_vec) + 1):
                fits.append(fitter.fit(onset_counts_vec=counts_vec[:n_days], rng=rng))
        assert not any(record.is_start for _, record in recorder.buffer)
    compile_model.assert_called_once()
    assert sample.call_count == len(fits)
    first = sample.call_args_list[0].args[0]
    period_reproduction_number_vec = np.array([0.8, 1.25][:n_periods])
    # Examine all results after the updates, including the original observations.
    for n_days, (fit, call) in enumerate(
        zip(fits, sample.call_args_list, strict=True), start=first_length
    ):
        compiled = call.args[0]
        assert compiled.compiled_logp_func is first.compiled_logp_func
        assert compiled.compiled_expand_func is first.compiled_expand_func
        prefix_vec = counts_vec[:n_days]
        np.testing.assert_array_equal(fit.onset_counts_vec, prefix_vec)
        assert fit.model is model
        daily_da = fit.posterior["reproduction_number"]
        assert daily_da.dims == ("chain", "draw", "group", "day")
        assert daily_da.shape == (4, 1000, 1, n_days)
        np.testing.assert_array_equal(daily_da.group, [0])
        np.testing.assert_array_equal(daily_da.day, np.arange(n_days))
        period_vec = np.zeros(n_days, dtype=int)
        period_vec[7:] = n_periods - 1
        np.testing.assert_array_equal(
            daily_da[:, :, 0, :],
            fit.posterior["period_reproduction_number"].values[..., period_vec],
        )
        expected = _daily_sum(
            model=model,
            onset_counts_vec=prefix_vec,
            reproduction_number_vec=period_reproduction_number_vec[period_vec],
        )
        actual = _compiled_likelihood(
            compiled=compiled,
            period_reproduction_number_vec=period_reproduction_number_vec,
        )
        # Decision 4 allows roundoff in the sum and subtraction of the prior.
        assert actual == pytest.approx(expected, abs=1e-10, rel=0)


def test_refit_gap_limits(*, capsys: pytest.CaptureFixture[str]) -> None:
    # Errors of 3 and 4 give a combined error of exactly 5.
    fresh = np.ones((2, 2, 2))
    reused = fresh.copy()
    reused[0, 0, 0] += 4 * 5
    reused[0, 1, 1] += 5 * 5
    reused[1, 0, 0] += 6 * 5
    compare = partial(
        _check_refit_gaps,
        timing="serial_interval",
        reused=reused,
        fresh=fresh,
        reused_mcse=np.full_like(reused, 3),
        fresh_mcse=np.full_like(fresh, 4),
    )
    compare()
    output = capsys.readouterr().out
    assert output.count("above 4 MCSE") == 2
    assert "above 4 MCSE: day 11, period 2, sd, gap=5" in output
    assert "above 4 MCSE: day 12, period 1, mean, gap=6" in output

    fresh[1, 1, 1] += 7 * 5
    with pytest.raises(
        AssertionError, match="serial_interval.*day 12, period 2, sd, gap=7"
    ):
        compare()
    assert capsys.readouterr().out.count("above 4 MCSE") == 3


@pytest.mark.parametrize("method", ["reused", "fresh"])
@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("max_r_hat", 1.011),
        ("min_bulk_effective_sample_size", 399),
        ("min_tail_effective_sample_size", 399),
        ("n_divergences", 1),
        ("max_r_hat", np.nan),
        ("min_tail_effective_sample_size", np.inf),
    ],
)
def test_refit_diagnostic_limits(*, method: str, field: str, value: float) -> None:
    limits_ds = xr.Dataset(
        {
            "max_r_hat": 1.01,
            "min_bulk_effective_sample_size": 400.0,
            "min_tail_effective_sample_size": 400.0,
            "n_divergences": 0,
        }
    )
    reused_ds = xr.concat([limits_ds] * 3, dim="prefix")
    fresh_ds = reused_ds.copy(deep=True)
    compare = partial(
        _check_refit_diagnostics,
        timing="serial_interval",
        reused_ds=reused_ds,
        fresh_ds=fresh_ds,
    )
    compare()
    # Only the middle prefix of one method fails.
    failing_ds = reused_ds if method == "reused" else fresh_ds
    failing_ds[field][1] = value
    with pytest.raises(AssertionError, match=f"{method}, day 12"):
        compare()


@pytest.mark.slow
@pytest.mark.parametrize(
    "model", [SERIAL, ONSET], ids=["serial-interval", "symptom-onset"]
)
@pytest.mark.parametrize("n_periods", [1, 2])
def test_long_daily_refits(*, model: Model, n_periods: int) -> None:
    counts_vec = _refit_series(model=model)
    if n_periods == 2:
        model = replace(
            model,
            reproduction_number_model=PiecewiseReproductionNumber(
                change_days_vec=(_REFIT_CHANGE_DAY,), priors=(PRIOR, PRIOR)
            ),
        )
    seed_offset = 10_000 * (n_periods - 1)
    if model.timing == "symptom_onset":
        seed_offset += 20_000

    reused, reused_mcse, reused_ds = _refit_summaries(
        model=model,
        counts_vec=counts_vec,
        seed_offset=seed_offset + 2000,
        n_periods=n_periods,
        reuse=True,
    )
    fresh, fresh_mcse, fresh_ds = _refit_summaries(
        model=model,
        counts_vec=counts_vec,
        seed_offset=seed_offset + 1000,
        n_periods=n_periods,
        reuse=False,
    )
    _check_refit_diagnostics(
        timing=model.timing, reused_ds=reused_ds, fresh_ds=fresh_ds
    )
    _check_refit_gaps(
        timing=model.timing,
        reused=reused,
        reused_mcse=reused_mcse,
        fresh=fresh,
        fresh_mcse=fresh_mcse,
    )


def _check_refit_diagnostics(
    *, timing: str, reused_ds: xr.Dataset, fresh_ds: xr.Dataset
) -> None:
    # Apply the package's sampler checks to every prefix of both methods.
    for method, diagnostics_ds in (("reused", reused_ds), ("fresh", fresh_ds)):
        for index in range(diagnostics_ds.sizes["prefix"]):
            fit_ds = diagnostics_ds.isel(prefix=index)
            context = f"{timing}, {method}, day {index + _FIRST_REFIT_DAY}"
            for name, value in fit_ds.data_vars.items():
                assert np.isfinite(value), f"{context}, {name}={float(value)}"
            assert fit_ds.max_r_hat <= 1.01, context
            assert fit_ds.min_bulk_effective_sample_size >= 400, context
            assert fit_ds.min_tail_effective_sample_size >= 400, context
            assert fit_ds.n_divergences == 0, context


def _check_refit_gaps(
    *,
    timing: str,
    reused: np.ndarray,
    reused_mcse: np.ndarray,
    fresh: np.ndarray,
    fresh_mcse: np.ndarray,
) -> None:
    # Axes are last observed day, period, and summary (mean then SD).
    combined_mcse = np.hypot(reused_mcse, fresh_mcse)
    assert np.all(np.isfinite(combined_mcse) & (combined_mcse > 0))
    gaps = np.abs(reused - fresh) / combined_mcse
    assert np.all(np.isfinite(gaps))
    n_periods = gaps.shape[1]
    print(f"{timing}, {n_periods} period(s), {gaps.size} comparisons")
    for period in range(n_periods):
        for summary_index, summary in enumerate(("mean", "sd")):
            gap_vec = gaps[:, period, summary_index]
            index = int(gap_vec.argmax())
            print(
                f"period {period + 1} {summary}: max {gap_vec[index]:.6f} MCSE "
                f"on day {index + _FIRST_REFIT_DAY}"
            )
    # Report every flag before failing on the largest gap (docs/validation.md).
    largest_gap = gaps.max()
    worst = ""
    for index, period, summary in np.argwhere(gaps > 4):
        detail = (
            f"day {index + _FIRST_REFIT_DAY}, period {period + 1}, "
            f"{('mean', 'sd')[summary]}, gap={gaps[index, period, summary]:.6f}, "
            f"reused={reused[index, period, summary]:.9g} "
            f"+/- {reused_mcse[index, period, summary]:.6g}, "
            f"fresh={fresh[index, period, summary]:.9g} "
            f"+/- {fresh_mcse[index, period, summary]:.6g}"
        )
        print(f"above 4 MCSE: {detail}")
        if gaps[index, period, summary] == largest_gap:
            worst = detail
    assert largest_gap <= 6, f"{timing} above 6 MCSE: {worst}"


def _refit_series(*, model: Model) -> np.ndarray:
    rng = default_rng(42)
    if model.timing == "symptom_onset":
        _, onset_counts_samples = simulate_outbreak(
            initial_onset_count=20,
            reproduction_number_vec=np.ones(_LAST_REFIT_DAY + 1),
            n_draws=1,
            rng=rng,
            timing=model.timing,
            incubation_period=model.incubation_period,
            onset_to_transmission=model.onset_to_transmission,
        )
        return onset_counts_samples[0, 0]

    # Match the draw order in decision 4, including the structural zero on day 1.
    counts_vec = np.zeros(_LAST_REFIT_DAY + 1, dtype=int)
    counts_vec[0] = 20
    for day in range(2, counts_vec.size):
        infectiousness = 0.4 * counts_vec[day - 2]
        if day >= 3:
            infectiousness += 0.6 * counts_vec[day - 3]
        counts_vec[day] = rng.poisson(infectiousness)
    return counts_vec


def _refit_summaries(
    *,
    model: Model,
    counts_vec: np.ndarray,
    seed_offset: int,
    n_periods: int,
    reuse: bool,
) -> tuple[np.ndarray, np.ndarray, xr.Dataset]:
    fit_counts = (
        ModelFitter(model=model).fit if reuse else partial(fit_model, model=model)
    )
    original_sample = nutpie.sample

    def sample_experiment(compiled, **settings):
        # Pin decision 4's sampling settings while using the package's seeds.
        settings.update(chains=4, cores=4, tune=1000, draws=_REFIT_DRAWS)
        return original_sample(compiled, **settings)

    def fit_prefix(*, last_day: int) -> Fit:
        return fit_counts(
            onset_counts_vec=counts_vec[: last_day + 1],
            rng=default_rng(seed_offset + last_day),
        )

    with (
        patch.object(
            nutpie, "compile_pymc_model", wraps=nutpie.compile_pymc_model
        ) as compile_model,
        patch.object(nutpie, "sample", side_effect=sample_experiment) as sample,
    ):
        fits = [fit_prefix(last_day=_FIRST_REFIT_DAY)]
        with event.install_recorder("numba:compile") as recorder:
            for last_day in range(_FIRST_REFIT_DAY + 1, _LAST_REFIT_DAY + 1):
                fits.append(fit_prefix(last_day=last_day))
        assert compile_model.call_count == (1 if reuse else 60)
        assert sample.call_count == len(fits) == 60

    compilation_starts = sum(record.is_start for _, record in recorder.buffer)
    if reuse:
        assert compilation_starts == 0

    first_compiled = sample.call_args_list[0].args[0]
    likelihood_errors = []
    summaries = []
    standard_errors = []
    for last_day, (fit, call) in enumerate(
        zip(fits, sample.call_args_list, strict=True), start=_FIRST_REFIT_DAY
    ):
        compiled = call.args[0]
        if reuse:
            assert compiled.compiled_logp_func is first_compiled.compiled_logp_func
            assert compiled.compiled_expand_func is first_compiled.compiled_expand_func

        # Check each result after all later fits have finished.
        prefix_vec = counts_vec[: last_day + 1]
        np.testing.assert_array_equal(fit.onset_counts_vec, prefix_vec)
        day_vec = np.arange(last_day + 1)
        period_vec = (n_periods - 1) * (day_vec >= _REFIT_CHANGE_DAY)
        daily_da = fit.posterior["reproduction_number"]
        period_samples = fit.posterior["period_reproduction_number"].values
        assert daily_da.dims == ("chain", "draw", "group", "day")
        assert daily_da.shape == (4, _REFIT_DRAWS, 1, last_day + 1)
        np.testing.assert_array_equal(daily_da.day, day_vec)
        np.testing.assert_array_equal(daily_da.group, [0])
        np.testing.assert_array_equal(
            daily_da.values[:, :, 0], period_samples[..., period_vec]
        )
        assert period_samples.shape == (4, _REFIT_DRAWS, n_periods)
        assert np.all(np.isfinite(period_samples))

        fixed_period_vec = np.array([0.8, 1.25][:n_periods])
        expected = _daily_sum(
            model=model,
            onset_counts_vec=prefix_vec,
            reproduction_number_vec=fixed_period_vec[period_vec],
        )
        actual = _compiled_likelihood(
            compiled=compiled, period_reproduction_number_vec=fixed_period_vec
        )
        # Decision 4's absolute allowance for roundoff in the sum and prior subtraction.
        np.testing.assert_allclose(
            actual, expected, atol=1e-10, rtol=0, err_msg=f"day {last_day}"
        )
        likelihood_errors.append(abs(actual - expected))

        summaries.append(
            np.column_stack(
                (
                    period_samples.mean(axis=(0, 1)),
                    period_samples.std(axis=(0, 1), ddof=1),
                )
            )
        )
        standard_errors.append(
            [
                [
                    float(stats.mcse(period_samples[..., period], method=method))
                    for method in ("mean", "sd")
                ]
                for period in range(n_periods)
            ]
        )

    diagnostics_ds = xr.concat([fit.diagnostics_ds for fit in fits], dim="prefix")
    print(
        f"{model.timing}, {n_periods} period(s), {'reused' if reuse else 'fresh'}: "
        f"{compile_model.call_count} compile calls, {compilation_starts} Numba starts after first fit, "
        f"max likelihood error={max(likelihood_errors):.3g}, "
        f"max R-hat={float(diagnostics_ds.max_r_hat.max()):.6f}, "
        f"min bulk ESS={float(diagnostics_ds.min_bulk_effective_sample_size.min()):.2f}, "
        f"min tail ESS={float(diagnostics_ds.min_tail_effective_sample_size.min()):.2f}, "
        f"divergences={float(diagnostics_ds.n_divergences.sum()):g}"
    )
    return np.asarray(summaries), np.asarray(standard_errors), diagnostics_ds


def test_refit_trailing_zero() -> None:
    fitter = ModelFitter(model=SERIAL)
    with patch.object(nutpie, "sample", wraps=nutpie.sample) as sample:
        for n_days, expected in [(3, -0.32), (4, -0.80)]:
            fitter.fit(
                onset_counts_vec=[1] + [0] * (n_days - 1), rng=default_rng(n_days)
            )
            actual = _compiled_likelihood(
                compiled=sample.call_args.args[0],
                period_reproduction_number_vec=np.array([0.8]),
            )
            # Same roundoff allowance as the daily sequence.
            assert actual == pytest.approx(expected, abs=1e-10, rel=0)


def test_refit_symptom_onset_uses_infection_day_reproduction_number() -> None:
    # Day 1 can receive onsets from day-0 infections only. Check day 0
    # directly because the change day cannot be part of a one-day fit.
    first = _data_log_likelihood(model=ONSET, onset_counts_vec=[1])
    assert first({"daily": [[2.0]]}) == 0

    model = replace(
        ONSET,
        reproduction_number_model=PiecewiseReproductionNumber(
            change_days_vec=(1,), priors=(PRIOR, PRIOR)
        ),
    )
    with patch.object(nutpie, "sample", wraps=nutpie.sample) as sample:
        ModelFitter(model=model).fit(onset_counts_vec=[1, 1], rng=default_rng(5))
    actual = _compiled_likelihood(
        compiled=sample.call_args.args[0],
        period_reproduction_number_vec=np.array([2.0, 0.8]),
    )
    assert actual == pytest.approx(log(0.25) - 0.25, abs=1e-10, rel=0)


def test_refit_input_checks() -> None:
    with pytest.raises(TypeError, match="Model"):
        ModelFitter(model=None)  # ty: ignore[invalid-argument-type]
    with pytest.raises(TypeError, match="fit_model"):
        ModelFitter(model=replace(ONSET, reproduction_number_model=_build_stacked))
    piecewise = PiecewiseReproductionNumber(change_days_vec=(2,), priors=(PRIOR, PRIOR))
    fitter = ModelFitter(model=replace(SERIAL, reproduction_number_model=piecewise))
    rng = default_rng(42)
    with pytest.raises(ValueError, match="change day"):
        fitter.fit(onset_counts_vec=[1, 0], rng=rng)
    fitter.fit(onset_counts_vec=[1, 0, 0], rng=rng)
    with pytest.raises(ValueError, match="day 4"):
        fitter.fit(onset_counts_vec=[1, 0, 0, 0, 1], rng=rng)
    with pytest.raises(ValueError, match="onset_counts_vec"):
        fitter.fit(onset_counts_vec=[1, 0, 0, -1], rng=rng)
    with pytest.raises(ValueError, match="day"):
        fitter.fit(
            onset_counts_vec=xr.DataArray([1, 0, 0, 0], coords={"day": [0, 1, 2, 4]}),
            rng=rng,
        )
    with pytest.raises(TypeError, match="Generator"):
        fitter.fit(onset_counts_vec=[1, 0, 0, 0], rng=42)  # ty: ignore[invalid-argument-type]
