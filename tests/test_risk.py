import math
import subprocess
import sys
from collections.abc import Callable
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
import pytest
import xarray as xr
from numpy.typing import NDArray

from renewcast import (
    ConstantReproductionNumber,
    Delay,
    LognormalPrior,
    Model,
    compute_additional_case_risk,
    compute_additional_transmission_risk,
    simulate_continuation,
    simulate_outbreak,
)

SYMPTOM_ONSET = {
    "timing": "symptom_onset",
    "onset_to_transmission": Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
    "incubation_period": Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
}
SERIAL_INTERVAL = {
    "timing": "serial_interval",
    "serial_interval": Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
}
RISKS = [compute_additional_case_risk, compute_additional_transmission_risk]


@dataclass(frozen=True, kw_only=True)
class _SyntheticFit:
    model: Model
    onset_counts_vec: NDArray[np.float64]
    posterior: xr.Dataset


@pytest.mark.parametrize(
    "serial_interval",
    [
        None,
        Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
        Delay(first_lag=1, pmf_vec=[0, 0.4, 0.6]),
    ],
    ids=["symptom_onset", "serial_interval", "serial_interval_with_leading_zero"],
)
def test_risks_accept_frozen_fit(serial_interval: Delay | None) -> None:
    reproduction_number_model = ConstantReproductionNumber(
        prior=LognormalPrior(median=1, percentile_2_5=0.2)
    )
    if serial_interval is None:
        model = Model(
            reproduction_number_model=reproduction_number_model,
            timing="symptom_onset",
            onset_to_transmission=Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
            incubation_period=Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
        )
        onset_counts_vec = np.array([1.0, 1.0])
        expected_case_risk, expected_transmission_risk = 0.857725928, 0.714507667
        # The worked table in docs/specs/poisson.md rounds to nine places.
        tolerance = 5.01e-10
    else:
        model = Model(
            reproduction_number_model=reproduction_number_model,
            timing="serial_interval",
            serial_interval=serial_interval,
        )
        onset_counts_vec = np.array([1.0, 0.0])
        # Both lag representations give the same risk up to rounding error.
        expected_case_risk = expected_transmission_risk = 1 - math.exp(-0.8)
        tolerance = 1e-15

    result_dims = ("chain", "draw", "group")
    result_coords = {"chain": [7], "draw": [11], "group": ["West"]}
    fit = _SyntheticFit(
        model=model,
        onset_counts_vec=onset_counts_vec,
        posterior=xr.Dataset(
            {"reproduction_number": ((*result_dims, "day"), [[[[2, 0.8]]]])},
            coords={**result_coords, "day": [0, 1]},
        ),
    )

    case_da = compute_additional_case_risk(fit=fit, future_reproduction_number=0.8)
    transmission_da = compute_additional_transmission_risk(
        fit=fit, future_reproduction_number=0.8
    )
    for result_da, expected_risk in (
        (case_da, expected_case_risk),
        (transmission_da, expected_transmission_risk),
    ):
        expected_da = xr.DataArray(
            [[[expected_risk]]],
            dims=result_dims,
            coords={**result_coords, "last_data_day": 1},
        )
        xr.testing.assert_allclose(result_da, expected_da, rtol=0, atol=tolerance)


def _fit(*, onset_counts_vec, reproduction_number_vec, model=SYMPTOM_ONSET):
    model_fields = dict.fromkeys(
        ("onset_to_transmission", "incubation_period", "serial_interval")
    )
    posterior_ds = xr.Dataset(
        {
            "reproduction_number": (
                ("chain", "draw", "group", "day"),
                np.asarray(reproduction_number_vec)[None, None, None, :],
            )
        },
        coords={
            "chain": [7],
            "draw": [11],
            "group": ["West"],
            "day": np.arange(len(reproduction_number_vec)),
        },
    )
    return SimpleNamespace(
        model=SimpleNamespace(**(model_fields | model)),
        onset_counts_vec=onset_counts_vec,
        posterior=posterior_ds,
    )


@pytest.fixture
def fit():
    return _fit(onset_counts_vec=[1, 1], reproduction_number_vec=[2, 0.8])


def _path(*, first_day, values):
    return xr.DataArray(
        values,
        dims="day",
        coords={"day": np.arange(first_day, first_day + len(values))},
    )


@pytest.mark.parametrize(
    "future_vec, case_risk, transmission_risk",
    [
        ([0.4, 1.2, 0], 0.826226057, 0.629851315),
        ([0.4, 1.2, 2], 0.826226057, 0.699407446),
        ([0.8] * 3, 0.857725928, 0.714507667),
        ([0] * 3, 0.787752026, 0),
    ],
)
def test_two_observed_onsets(fit, future_vec, case_risk, transmission_risk):
    future_da = _path(first_day=2, values=future_vec)
    case_da = compute_additional_case_risk(
        fit=fit, future_reproduction_number=future_da
    )
    transmission_da = compute_additional_transmission_risk(
        fit=fit, future_reproduction_number=future_da
    )
    # The table in docs/specs/poisson.md rounds to nine decimal places.
    assert case_da.item() == pytest.approx(case_risk, abs=5.01e-10)
    assert transmission_da.item() == pytest.approx(transmission_risk, abs=5.01e-10)
    assert 0 <= transmission_da.item() <= case_da.item() <= 1
    xr.testing.assert_identical(
        case_da,
        compute_additional_case_risk(fit=fit, future_reproduction_number=future_da[:1]),
    )
    with pytest.raises(ValueError, match="day 4"):
        compute_additional_transmission_risk(
            fit=fit, future_reproduction_number=future_da[:2]
        )


@pytest.mark.parametrize(
    "future_reproduction_number_vec",
    [[0.4, 1.2, 0], [0.4, 1.2, 2], [0.8] * 3, [0] * 3],
)
def test_two_observed_onsets_against_enumeration(
    fit: SimpleNamespace, future_reproduction_number_vec: list[float]
) -> None:
    likelihood_terms = []
    no_case_terms = []
    no_transmission_terms = []
    day_two, day_three, day_four = future_reproduction_number_vec

    # Enumerate the Poisson totals and binomial incubation splits from
    # docs/specs/poisson.md#two-observed-onsets. Zero day-0 infections
    # cannot account for the single observed day-1 onset.
    for day_zero_infections in range(1, 21):
        day_zero_weight = (
            math.exp(-1)
            / math.factorial(day_zero_infections)
            * day_zero_infections
            * 0.25
            * 0.75 ** (day_zero_infections - 1)
        )
        for day_one_infections in range(21):
            day_one_weight = (
                math.exp(-0.8)
                * 0.8**day_one_infections
                / math.factorial(day_one_infections)
            )
            for day_one_short_incubations in range(day_one_infections + 1):
                pending_day_two = day_zero_infections - 1 + day_one_short_incubations
                pending_day_three = day_one_infections - day_one_short_incubations
                weight = (
                    day_zero_weight
                    * day_one_weight
                    * math.comb(day_one_infections, day_one_short_incubations)
                    * 0.25**day_one_short_incubations
                    * 0.75**pending_day_three
                )
                likelihood_terms.append(weight)

                # Each day receives half the contribution from onsets on that
                # day and half from the previous day.
                no_transmission_weight = (
                    weight
                    * math.exp(-0.5 * day_two * (1 + pending_day_two))
                    * math.exp(-0.5 * day_three * (pending_day_two + pending_day_three))
                    * math.exp(-0.5 * day_four * pending_day_three)
                )
                no_transmission_terms.append(no_transmission_weight)
                if pending_day_two == 0 and pending_day_three == 0:
                    no_case_terms.append(no_transmission_weight)

    # The specification bounds the omitted mass below 1e-20 before
    # conditioning. The tolerance also allows for double precision roundoff.
    tolerance = 1e-13
    likelihood = math.fsum(likelihood_terms)
    assert likelihood == pytest.approx(0.25 * math.exp(-0.25), rel=0, abs=tolerance)

    future_da = _path(first_day=2, values=future_reproduction_number_vec)
    for compute_risk, no_event_terms in (
        (compute_additional_case_risk, no_case_terms),
        (compute_additional_transmission_risk, no_transmission_terms),
    ):
        expected_risk = 1 - math.fsum(no_event_terms) / likelihood
        risk_da = compute_risk(fit=fit, future_reproduction_number=future_da)
        assert risk_da.item() == pytest.approx(expected_risk, rel=0, abs=tolerance)


def test_day_four_reproduction_number_affects_only_transmission_risk(
    fit: SimpleNamespace,
) -> None:
    zero_day_four_da = _path(first_day=2, values=[0.4, 1.2, 0])
    positive_day_four_da = _path(first_day=2, values=[0.4, 1.2, 2])

    xr.testing.assert_identical(
        compute_additional_case_risk(
            fit=fit, future_reproduction_number=zero_day_four_da
        ),
        compute_additional_case_risk(
            fit=fit, future_reproduction_number=positive_day_four_da
        ),
    )
    assert (
        compute_additional_transmission_risk(
            fit=fit, future_reproduction_number=positive_day_four_da
        ).item()
        > compute_additional_transmission_risk(
            fit=fit, future_reproduction_number=zero_day_four_da
        ).item()
    )


@pytest.fixture
def batch(fit):
    fit.posterior = xr.Dataset(
        {
            "reproduction_number": (
                ("chain", "draw", "group", "day"),
                [[[[2, 0.8]], [[1, 0.6]]], [[[0.6, 1.2]], [[0.3, 0.4]]]],
            )
        },
        coords={"chain": [7, 2], "draw": [11, 5], "group": ["West"], "day": [0, 1]},
    )
    return fit


@pytest.mark.parametrize("compute_risk", RISKS)
def test_pair_each_future_with_its_history(batch, compute_risk):
    original_ds = batch.posterior.copy(deep=True)
    last_da = batch.posterior["reproduction_number"].isel(day=-1, drop=True)
    repeated_da = last_da.expand_dims(day=[2, 3, 4], axis=-1)
    held_da = compute_risk(fit=batch, future_reproduction_number=last_da)
    xr.testing.assert_identical(
        held_da, compute_risk(fit=batch, future_reproduction_number=repeated_da)
    )

    paths_da = repeated_da * _path(first_day=2, values=[0.75, 0.5, 2])
    original_paths_da = paths_da.copy(deep=True)
    result_da = compute_risk(fit=batch, future_reproduction_number=paths_da)
    assert result_da.dims == ("chain", "draw", "group")
    assert result_da.last_data_day.item() == 1
    assert result_da.last_data_day.ndim == 0
    for dim in result_da.dims:
        assert result_da.get_index(dim).equals(original_ds.get_index(dim))
    for chain in [7, 2]:
        for draw in [11, 5]:
            selection = {"chain": chain, "draw": draw, "group": "West"}
            history_da = original_ds["reproduction_number"].sel(selection)
            single = _fit(
                onset_counts_vec=[1, 1], reproduction_number_vec=history_da.values
            )
            assert (
                result_da.sel(selection).item()
                == compute_risk(
                    fit=single,
                    future_reproduction_number=original_paths_da.sel(
                        selection, drop=True
                    ),
                ).item()
            )
            assert (
                held_da.sel(selection).item()
                == compute_risk(
                    fit=single, future_reproduction_number=history_da[-1].item()
                ).item()
            )
    xr.testing.assert_identical(batch.posterior, original_ds)
    xr.testing.assert_identical(paths_da, original_paths_da)


@pytest.mark.parametrize("onset_counts_vec", [[1], [1, -1], [1, 0.5], [1, np.nan]])
def test_invalid_observations(fit, onset_counts_vec):
    fit.onset_counts_vec = onset_counts_vec
    with pytest.raises(ValueError, match="onset_counts_vec"):
        compute_additional_case_risk(fit=fit, future_reproduction_number=1)


def test_require_one_group(fit):
    fit.posterior = fit.posterior.reindex(group=["West", "East"], fill_value=1)
    with pytest.raises(ValueError, match="one group"):
        compute_additional_case_risk(fit=fit, future_reproduction_number=1)


@pytest.mark.parametrize("value", [np.inf, np.nan, -1])
def test_invalid_fitted_reproduction_number(batch, value):
    batch.posterior["reproduction_number"][1, 1, 0, 0] = value
    with pytest.raises(ValueError, match="finite, nonnegative"):
        compute_additional_case_risk(fit=batch, future_reproduction_number=1)


def test_reject_complex_fitted_values(fit):
    fit.posterior = fit.posterior.astype(complex)
    with pytest.raises(ValueError, match="real fitted"):
        compute_additional_case_risk(fit=fit, future_reproduction_number=1)


def test_no_source_in_one_draw(batch):
    batch.posterior["reproduction_number"][1, 1, 0, 0] = 0
    with pytest.raises(ValueError, match="day 1"):
        compute_additional_transmission_risk(fit=batch, future_reproduction_number=1)


@pytest.mark.parametrize("compute_risk", RISKS)
@pytest.mark.parametrize(
    "onset_counts_vec, incubation_pmf_vec, future_reproduction_number",
    [
        # An infinite pending mean gives NaN at zero R and false certainty at tiny R.
        ([2], [1], 0),
        ([2], [1], 1e-308),
        ([2], [0, 1], 1),
        # A zero lag weight can hide the impossible onset on day 1.
        ([2, 1], [0, 1], 1),
        # By day 2 the overflow affects only the observed history.
        ([2, 1, 0], [0, 1], 1),
    ],
)
def test_reject_overflow_in_onset_means(
    compute_risk, onset_counts_vec, incubation_pmf_vec, future_reproduction_number
):
    fit = _fit(
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=[1e308] + [1] * (len(onset_counts_vec) - 1),
        model={
            "timing": "symptom_onset",
            "onset_to_transmission": Delay(first_lag=0, pmf_vec=[1]),
            "incubation_period": Delay(first_lag=1, pmf_vec=incubation_pmf_vec),
        },
    )
    with pytest.raises(OverflowError, match="fitted R"):
        compute_risk(fit=fit, future_reproduction_number=future_reproduction_number)


@pytest.mark.parametrize("compute_risk", RISKS)
def test_reject_overflow_when_onset_means_are_nan(
    compute_risk: Callable[..., xr.DataArray],
) -> None:
    # Each infection mean is 2 * 1e308, which overflows. On days 1 through 5,
    # at least one infinite mean has a zero incubation weight, so each sum is NaN.
    fit = _fit(
        onset_counts_vec=[2, 2, 2],
        reproduction_number_vec=[1e308, 1e308, 1e308],
        model={
            "timing": "symptom_onset",
            "onset_to_transmission": Delay(first_lag=0, pmf_vec=[1]),
            "incubation_period": Delay(first_lag=1, pmf_vec=[0, 1, 0]),
        },
    )
    with pytest.raises(OverflowError, match="Expected onsets overflowed"):
        compute_risk(fit=fit, future_reproduction_number=1)


@pytest.mark.parametrize("compute_risk", RISKS)
def test_explicit_future_required_even_for_constant_fit(compute_risk):
    fit = _fit(onset_counts_vec=[1], reproduction_number_vec=[1])
    with pytest.raises(
        ValueError, match="future_reproduction_number.*continue.*hold.*earlier"
    ):
        compute_risk(fit=fit)


@pytest.mark.parametrize("compute_risk", RISKS)
def test_invalid_futures(batch, compute_risk):
    last_da = batch.posterior["reproduction_number"].isel(day=-1, drop=True)
    for future in (
        -0.1,
        np.nan,
        np.inf,
        _path(first_day=3, values=[1, 1, 1]),
        xr.DataArray([1, 1, 1], dims="day", coords={"day": [2, 3, 5]}),
        last_da.isel(chain=[1, 0]),
        last_da.isel(draw=[1, 0]),
        last_da.assign_coords(group=["East"]),
    ):
        with pytest.raises(ValueError, match="future_reproduction_number|coordinates"):
            compute_risk(fit=batch, future_reproduction_number=future)


@pytest.mark.parametrize("compute_risk", RISKS)
@pytest.mark.parametrize(
    "serial_interval",
    [SERIAL_INTERVAL["serial_interval"], Delay(first_lag=1, pmf_vec=[0, 0.4, 0.6])],
)
def test_serial_interval_offset(compute_risk, serial_interval):
    fit = _fit(
        onset_counts_vec=[1, 0],
        reproduction_number_vec=[1, 1],
        model={"timing": "serial_interval", "serial_interval": serial_interval},
    )
    result_da = compute_risk(fit=fit, future_reproduction_number=0.8)
    assert result_da.last_data_day.item() == 1
    # Allow roundoff in the lag-weighted sum and exponential.
    assert result_da.item() == pytest.approx(1 - math.exp(-0.8), abs=1e-15)
    with pytest.raises(ValueError, match="day 4"):
        compute_risk(
            fit=fit, future_reproduction_number=_path(first_day=2, values=[0.8, 0.8])
        )
    fit.onset_counts_vec = [1, 1]
    with pytest.raises(ValueError, match="day 1"):
        compute_risk(fit=fit, future_reproduction_number=0.8)


@pytest.mark.parametrize(
    "serial_interval",
    [SERIAL_INTERVAL["serial_interval"], Delay(first_lag=1, pmf_vec=[0, 0.4, 0.6])],
    ids=["lag-2", "lag-1-with-leading-zero"],
)
@pytest.mark.parametrize(
    "onset_counts_vec, remaining_infectiousness, vbd_risk_samples",
    [
        ([1, 0], 0.4 + 0.6, [0.5506710358827784, 0.7768698398515702]),
        ([1, 0, 0], 0.6, [0.38121660819385916, 0.5934303402594008]),
        ([1, 0, 0, 0], 0.0, [0.0, 0.0]),
    ],
    ids=["both-lags", "last-lag", "no-lags"],
)
def test_serial_interval_case_risk_matches_vbd_draws(
    serial_interval: Delay,
    onset_counts_vec: list[int],
    remaining_infectiousness: float,
    vbd_risk_samples: list[float],
) -> None:
    # VBD inputs and reproduction commands are in tests/reference/README.md.
    # VBD sample positions 0 and 1 map to renewcast draw labels 11 and 5.
    reproduction_number_samples = [0.8, 1.5]
    future_da = xr.DataArray(
        np.asarray(reproduction_number_samples)[None, :, None],
        dims=("chain", "draw", "group"),
        coords={"chain": [7], "draw": [11, 5], "group": ["West"]},
    )
    historical_da = future_da.expand_dims(day=np.arange(len(onset_counts_vec)), axis=-1)
    fit = _SyntheticFit(
        model=Model(
            reproduction_number_model=ConstantReproductionNumber(
                prior=LognormalPrior(median=1, percentile_2_5=0.2)
            ),
            timing="serial_interval",
            serial_interval=serial_interval,
        ),
        onset_counts_vec=np.asarray(onset_counts_vec, dtype=float),
        posterior=historical_da.to_dataset(name="reproduction_number"),
    )

    risk_da = compute_additional_case_risk(
        fit=fit, future_reproduction_number=future_da
    )
    # With a single onset on day 0, sum only lag mass strictly after T.
    independent_risk_samples = [
        -math.expm1(-reproduction_number * remaining_infectiousness)
        for reproduction_number in reproduction_number_samples
    ]
    # Allow a few float64 rounding errors in the weighted sum and exponential.
    # With all lags observed, require exactly zero.
    tolerance = 1e-15 if remaining_infectiousness else 0.0
    for expected_samples in (vbd_risk_samples, independent_risk_samples):
        expected_da = future_da.copy(data=np.asarray(expected_samples)[None, :, None])
        expected_da = expected_da.assign_coords(last_data_day=len(onset_counts_vec) - 1)
        xr.testing.assert_allclose(risk_da, expected_da, rtol=0, atol=tolerance)


@pytest.mark.parametrize("compute_risk", RISKS)
@pytest.mark.parametrize("model", [SYMPTOM_ONSET, SERIAL_INTERVAL])
@pytest.mark.parametrize("onset_counts_vec", [[0, 0], [1, 0, 0, 0]])
def test_no_possible_future_events(model, onset_counts_vec, compute_risk):
    fit = _fit(
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=[2] * len(onset_counts_vec),
        model=model,
    )
    assert compute_risk(fit=fit, future_reproduction_number=2).item() == 0


def test_small_probabilities_with_same_day_transmission():
    # One expected pending onset, no remaining direct infections. For R=1e-20
    # both 1-q and the outer probability round to R at float64 precision.
    fit = _fit(
        onset_counts_vec=[1],
        reproduction_number_vec=[1],
        model=SYMPTOM_ONSET
        | {"onset_to_transmission": Delay(first_lag=0, pmf_vec=[1])},
    )
    assert (
        compute_additional_transmission_risk(
            fit=fit, future_reproduction_number=1e-20
        ).item()
        == 1e-20
    )
    assert compute_additional_case_risk(
        fit=fit, future_reproduction_number=0
    ).item() == -np.expm1(-1.0)


@pytest.mark.parametrize("compute_risk", RISKS)
def test_parag_known_reproduction_number(compute_risk):
    # Parag et al. (2020), doi:10.1371/journal.pcbi.1008478, Eq. (10).
    # Complete observations on their days 1..3 (ours 0..2), no imports.
    # Given fixed R and no further cases so far, the two onsets on day 1
    # of our series contribute at lags 2 and 3. The seed contributes at
    # lag 3 only. Multiply daily Poisson zero probabilities until exhausted.
    fit = _fit(
        onset_counts_vec=[1, 2, 0],
        reproduction_number_vec=[1, 1, 1],
        model={
            "timing": "serial_interval",
            "serial_interval": Delay(first_lag=1, pmf_vec=[0.5, 0.3, 0.2]),
        },
    )
    elimination = math.exp(-0.8 * (2 * 0.3 + 0.2)) * math.exp(-0.8 * 2 * 0.2)
    result_da = compute_risk(fit=fit, future_reproduction_number=0.8)
    # Allow a few float64 rounding errors for the product and complement.
    assert result_da.item() == pytest.approx(1 - elimination, abs=1e-15)


def test_risk_without_inference_packages():
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
from types import SimpleNamespace
import renewcast
import xarray as xr

fit = SimpleNamespace(
    model=SimpleNamespace(timing="serial_interval", serial_interval=renewcast.Delay(first_lag=1, pmf_vec=[1]),
                          onset_to_transmission=None, incubation_period=None),
    onset_counts_vec=[1],
    posterior=xr.Dataset({"reproduction_number": (("chain", "draw", "group", "day"), [[[[1]]]])},
                         coords={axis: [0] for axis in ("chain", "draw", "group", "day")}),
)
renewcast.compute_additional_case_risk(fit=fit, future_reproduction_number=1)
renewcast.compute_additional_transmission_risk(fit=fit, future_reproduction_number=1)
assert not {"pymc", "pytensor", "nutpie"}.intersection(sys.modules)
""",
        ],
        check=True,
    )


LATE_DELAYS = {
    "timing": "symptom_onset",
    "onset_to_transmission": Delay(first_lag=1, pmf_vec=[0.3, 0.7]),
    "incubation_period": Delay(first_lag=2, pmf_vec=[0.6, 0.4]),
}


@pytest.mark.slow
@pytest.mark.parametrize(
    "model, onset_counts_vec, history_vec, future_vec",
    [
        (SYMPTOM_ONSET, [1], [2], [0.8] * 3),
        (SYMPTOM_ONSET, [1, 1], [2, 0.8], [0.4, 1.2, 0]),
        (SYMPTOM_ONSET, [1, 1], [2, 0.8], [0.4, 1.2, 2]),
        (SYMPTOM_ONSET, [1, 0], [1.2, 0.7], [0] * 3),
        (SYMPTOM_ONSET, [1, 0, 1], [1, 0.8, 0.5], [1.2] * 3),
        (SYMPTOM_ONSET, [1, 0, 0], [0.6, 1, 1], [0.3, 1, 1.5]),
        (SYMPTOM_ONSET, [1, 0, 0, 0], [0.8] * 4, [1] * 3),
        (LATE_DELAYS, [1, 0, 0], [1, 1, 1], [0.7] * 4 + [2]),
        (LATE_DELAYS, [1, 0, 0, 1], [1.5] * 4, [0.5] * 5),
        (SERIAL_INTERVAL, [2], [1], [1.5, 0.2, 0.5]),
        (SERIAL_INTERVAL, [1, 0], [1, 1], [0.8] * 3),
        (SERIAL_INTERVAL, [1, 0, 1], [1, 1, 1.5], [0.5, 0.2, 1]),
        (SERIAL_INTERVAL, [1, 0, 0], [0.7] * 3, [1.2] * 3),
    ],
)
def test_risks_against_simulation(model, onset_counts_vec, history_vec, future_vec):
    # Each future runs through T+A+B to capture both first events.
    n_days = len(onset_counts_vec)
    fit = _fit(
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=history_vec,
        model=model,
    )
    future_da = _path(first_day=n_days, values=future_vec)
    case_risk, transmission_risk = [
        compute_risk(fit=fit, future_reproduction_number=future_da).item()
        for compute_risk in RISKS
    ]
    assert 0 <= transmission_risk <= case_risk <= 1

    rng = np.random.default_rng(42)
    infection_counts_by_group_samples, onset_counts_by_group_samples = (
        simulate_outbreak(
            initial_onset_count=onset_counts_vec[0],
            reproduction_number_vec=history_vec + future_vec,
            n_draws=100_000,
            rng=rng,
            **model,
        )
    )
    matching_samples = np.all(
        onset_counts_by_group_samples[:, 0, :n_days] == onset_counts_vec, axis=1
    )
    matched = (
        infection_counts_by_group_samples[matching_samples, :, n_days:],
        onset_counts_by_group_samples[matching_samples, :, n_days:],
    )
    continued = simulate_continuation(
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=history_vec,
        future_reproduction_number_vec=future_vec,
        n_draws=100_000,
        rng=rng,
        **model,
    )
    for infections, onsets in (matched, continued):
        for counts_by_group_samples, risk in (
            (infections, transmission_risk),
            (onsets, case_risk),
        ):
            events_samples = np.any(counts_by_group_samples > 0, axis=(1, 2))
            n_draws = events_samples.size
            assert n_draws > 0
            if 0 < risk < 1:
                assert min(events_samples.sum(), (~events_samples).sum()) >= 100
            # Four binomial standard errors per comparison, per the specification.
            tolerance = 4 * math.sqrt(risk * (1 - risk) / n_draws)
            assert abs(events_samples.mean() - risk) <= tolerance
