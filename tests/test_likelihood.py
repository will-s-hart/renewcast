import math
import subprocess
import sys

import numpy as np
import pymc as pm
import pytensor
import pytensor.tensor as pt
import pytest

from renewcast import Delay
from renewcast.delays import _apply_delay
from renewcast.likelihood import (
    build_poisson_log_likelihood,
    compute_poisson_log_likelihood,
)


def _explicit_log_likelihood(
    *,
    onset_counts_vec,
    reproduction_number_vec,
    transmission_weights,
    incubation_weights,
):
    n_days = len(onset_counts_vec)
    # Each dictionary is keyed by the actual lag, independent of Delay's storage.
    expected_infections_vec = np.array(
        [
            reproduction_number_vec[day]
            * sum(
                onset_counts_vec[parent_day]
                * transmission_weights.get(day - parent_day, 0)
                for parent_day in range(day + 1)
            )
            for day in range(n_days)
        ]
    )
    expected_onsets_vec = np.array(
        [
            sum(
                expected_infections_vec[infection_day]
                * incubation_weights.get(day - infection_day, 0)
                for infection_day in range(day + 1)
            )
            for day in range(1, n_days)
        ]
    )
    log_likelihood = 0.0
    for count, mean in zip(onset_counts_vec[1:], expected_onsets_vec, strict=True):
        if count == 0:
            log_likelihood -= mean
        elif mean == 0:
            return -np.inf
        else:
            log_likelihood += (
                count * np.log(mean) - mean - math.log(math.factorial(count))
            )
    return log_likelihood


def _likelihood_values(*, onset_counts_vec, reproduction_number_vec, **delays):
    numeric = compute_poisson_log_likelihood(
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=reproduction_number_vec,
        **delays,
    )
    daily_reproduction_number_vec = pt.dvector("reproduction_number")
    symbolic = build_poisson_log_likelihood(
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=daily_reproduction_number_vec,
        **delays,
    )
    evaluate = pytensor.function([daily_reproduction_number_vec], symbolic)
    return numeric, evaluate(reproduction_number_vec).item()


@pytest.mark.parametrize(
    "onset_counts_vec,reproduction_number_vec,transmission_weights,incubation_weights",
    [
        (
            [2, 3, 1, 0, 0],
            [0.8, 1.1, 0.3, 1.7, 0.0],
            {0: 0.7, 1: 0.3},
            {1: 0.2, 2: 0.8},
        ),
        ([2, 0, 0, 0, 3, 0], [0.2, 1.1, 0.3, 1.7, 0.0, 0.8], {2: 0, 3: 1}, {1: 1}),
        ([2, 0, 0, 3, 0, 0], [0.2, 1.1, 0.3, 1.7, 0.0, 0.8], {2: 0.3, 3: 0.7}, {0: 1}),
        ([1, 0, 2, 2, 0], [0.0, 0.0, 1.8, 0.8, 0.6], {1: 0, 2: 0.5, 3: 0.5}, {0: 1}),
        ([0, 0, 1, 0], [0.5, 1.5, 1.0, 0.8], {0: 1}, {2: 1}),
    ],
)
def test_likelihood_matches_explicit_sums(
    onset_counts_vec, reproduction_number_vec, transmission_weights, incubation_weights
):
    transmission = Delay(
        first_lag=min(transmission_weights), pmf_vec=list(transmission_weights.values())
    )
    if 0 in incubation_weights:
        delays = {"timing": "serial_interval", "serial_interval": transmission}
    else:
        delays = {
            "timing": "symptom_onset",
            "onset_to_transmission": transmission,
            "incubation_period": Delay(
                first_lag=min(incubation_weights),
                pmf_vec=list(incubation_weights.values()),
            ),
        }
    expected = _explicit_log_likelihood(
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=reproduction_number_vec,
        transmission_weights=transmission_weights,
        incubation_weights=incubation_weights,
    )
    actual = _likelihood_values(
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=reproduction_number_vec,
        **delays,
    )
    # Short double-precision sums and log factorials can round differently.
    assert actual == pytest.approx((expected, expected), abs=1e-13, rel=0)


def test_symptom_onset_likelihood_matches_earlier_model():
    actual = compute_poisson_log_likelihood(
        onset_counts_vec=[2, 1, 2, 0],
        reproduction_number_vec=[2, 0.8, 0.8, 0.8],
        timing="symptom_onset",
        onset_to_transmission=Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
        incubation_period=Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
    )
    # docs/validation.md records the source and the float64 roundoff allowance.
    assert actual == pytest.approx(-3.7107210313156527, abs=1e-14, rel=0)


@pytest.mark.parametrize(
    "serial_interval",
    [
        Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
        Delay(first_lag=1, pmf_vec=[0, 0.4, 0.6]),
    ],
    ids=["first-lag-2", "padded-first-lag-1"],
)
def test_serial_interval_likelihood_matches_earlier_model(serial_interval):
    actual = compute_poisson_log_likelihood(
        onset_counts_vec=[2, 0, 2, 1, 0],
        reproduction_number_vec=[2, 0.8, 0.8, 0.8, 0.8],
        timing="serial_interval",
        serial_interval=serial_interval,
    )
    # Day 1 has zero onsets and mean zero, so its log probability is zero.
    assert actual == pytest.approx(-3.8665433803370393, abs=1e-14, rel=0)


def test_two_observed_onsets_match_enumeration():
    # Sum the independently split infection counts as in the worked example.
    # The omitted Poisson mass is below 1e-20, so 1e-13 allows for roundoff.
    expected = math.fsum(
        math.exp(-1)
        / math.factorial(first_total)
        * math.comb(first_total, 1)
        * 0.25
        * 0.75 ** (first_total - 1)
        * math.exp(-0.8)
        * 0.8**second_total
        / math.factorial(second_total)
        * math.comb(second_total, lag_one_count)
        * 0.25**lag_one_count
        * 0.75 ** (second_total - lag_one_count)
        for first_total in range(1, 21)
        for second_total in range(21)
        for lag_one_count in range(second_total + 1)
    )
    assert expected == pytest.approx(0.25 * math.exp(-0.25), abs=1e-13, rel=0)
    baseline = _likelihood_values(
        onset_counts_vec=[1, 1],
        reproduction_number_vec=[2, 0.8],
        timing="symptom_onset",
        onset_to_transmission=Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
        incubation_period=Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
    )
    for value in baseline:
        assert math.exp(value) == pytest.approx(expected, abs=1e-13, rel=0)
    assert (
        _likelihood_values(
            onset_counts_vec=[1, 1],
            reproduction_number_vec=[2, 9.0],
            timing="symptom_onset",
            onset_to_transmission=Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
            incubation_period=Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
        )
        == baseline
    )


@pytest.mark.parametrize(
    "serial_interval",
    [Delay(first_lag=2, pmf_vec=[0.4, 0.6]), Delay(first_lag=1, pmf_vec=[0, 0.4, 0.6])],
)
def test_late_first_serial_interval(serial_interval):
    assert _likelihood_values(
        onset_counts_vec=[1, 1],
        reproduction_number_vec=[0.8, 0.8],
        timing="serial_interval",
        serial_interval=serial_interval,
    ) == (-np.inf, -np.inf)
    # Add two positive means and a structural zero in double precision.
    assert _likelihood_values(
        onset_counts_vec=[1, 0, 0, 0],
        reproduction_number_vec=[9.0, 0.8, 0.8, 0.8],
        timing="serial_interval",
        serial_interval=serial_interval,
    ) == pytest.approx((-0.8, -0.8), abs=1e-15, rel=0)


@pytest.mark.parametrize(
    "onset_counts_vec,reproduction_number_vec,expected",
    [
        ([10], [1.0], 0),
        ([0, 0, 0], [1.0, 1.0, 1.0], 0),
        ([1, 0, 0], [0.0, 0.0, 0.0], 0),
        ([1, 1, 0], [0.0, 0.0, 0.0], -np.inf),
    ],
)
def test_likelihood_at_zeros(onset_counts_vec, reproduction_number_vec, expected):
    assert _likelihood_values(
        onset_counts_vec=onset_counts_vec,
        reproduction_number_vec=reproduction_number_vec,
        timing="symptom_onset",
        onset_to_transmission=Delay(first_lag=0, pmf_vec=[1]),
        incubation_period=Delay(first_lag=1, pmf_vec=[1]),
    ) == (expected, expected)


def test_pymc_potential_and_gradient_at_structural_zero():
    with pm.Model() as model:
        reproduction_number_vec = pm.Flat("reproduction_number", shape=4)
        pm.Potential(
            "onsets",
            build_poisson_log_likelihood(
                onset_counts_vec=[1, 0, 0, 0],
                reproduction_number_vec=reproduction_number_vec,
                timing="serial_interval",
                serial_interval=Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
            ),
        )
    point = {"reproduction_number": np.array([0.8, 0.8, 0.0, 0.8])}
    # The day-2 mean is zero at this R point and has derivative 0.4.
    assert model.compile_logp()(point) == pytest.approx(-0.48, abs=1e-15, rel=0)
    np.testing.assert_array_equal(model.compile_dlogp()(point), [0, 0, -0.4, -0.6])


@pytest.mark.parametrize(
    "onset_counts_vec", [[], [[1, 2]], [1, -1], [1, 0.5], [1, np.nan], ["1"]]
)
def test_rejects_invalid_counts(onset_counts_vec):
    with pytest.raises(ValueError, match="onset_counts_vec"):
        compute_poisson_log_likelihood(
            onset_counts_vec=onset_counts_vec,
            reproduction_number_vec=[1, 1],
            timing="serial_interval",
            serial_interval=Delay(first_lag=1, pmf_vec=[1]),
        )


@pytest.mark.parametrize(
    "reproduction_number_vec", [1, [1], [1, -1], [1, np.inf], [1, 1j]]
)
def test_rejects_invalid_numeric_reproduction_number(reproduction_number_vec):
    with pytest.raises(ValueError, match="reproduction_number_vec"):
        compute_poisson_log_likelihood(
            onset_counts_vec=[1, 1],
            reproduction_number_vec=reproduction_number_vec,
            timing="serial_interval",
            serial_interval=Delay(first_lag=1, pmf_vec=[1]),
        )


@pytest.mark.parametrize("hidden_count", [0, 5])
def test_numeric_likelihood_rejects_masked_onset_counts(hidden_count: int) -> None:
    onset_counts_vec = np.ma.array([1, hidden_count, 1], mask=[False, True, False])
    with pytest.raises(ValueError, match="onset_counts_vec without missing days"):
        compute_poisson_log_likelihood(
            onset_counts_vec=onset_counts_vec,
            reproduction_number_vec=[1, 1, 1],
            timing="serial_interval",
            serial_interval=Delay(first_lag=1, pmf_vec=[1]),
        )


@pytest.mark.parametrize("hidden_count", [0, 5])
def test_symbolic_likelihood_rejects_masked_onset_counts(hidden_count: int) -> None:
    onset_counts_vec = np.ma.array([1, hidden_count, 1], mask=[False, True, False])
    with pytest.raises(ValueError, match="onset_counts_vec without missing days"):
        build_poisson_log_likelihood(
            onset_counts_vec=onset_counts_vec,
            reproduction_number_vec=pt.dvector(),
            timing="serial_interval",
            serial_interval=Delay(first_lag=1, pmf_vec=[1]),
        )


def test_numeric_likelihood_rejects_masked_reproduction_number() -> None:
    reproduction_number_vec = np.ma.array([1, 5], mask=[False, True])
    with pytest.raises(
        ValueError, match="reproduction_number_vec without missing days"
    ):
        compute_poisson_log_likelihood(
            onset_counts_vec=[1, 0],
            reproduction_number_vec=reproduction_number_vec,
            timing="serial_interval",
            serial_interval=Delay(first_lag=1, pmf_vec=[1]),
        )


def test_rejects_symbolic_matrix():
    with pytest.raises(ValueError, match="reproduction_number_vec"):
        build_poisson_log_likelihood(
            onset_counts_vec=[1, 1],
            reproduction_number_vec=pt.dmatrix(),
            timing="serial_interval",
            serial_interval=Delay(first_lag=1, pmf_vec=[1]),
        )


@pytest.mark.parametrize(
    "delays",
    [
        {"timing": "other"},
        {"timing": "serial_interval"},
        {
            "timing": "serial_interval",
            "serial_interval": Delay(first_lag=0, pmf_vec=[1]),
        },
        {
            "timing": "symptom_onset",
            "incubation_period": Delay(first_lag=1, pmf_vec=[1]),
        },
        {
            "timing": "symptom_onset",
            "onset_to_transmission": Delay(first_lag=0, pmf_vec=[1]),
        },
        {
            "timing": "symptom_onset",
            "onset_to_transmission": Delay(first_lag=0, pmf_vec=[1]),
            "incubation_period": Delay(first_lag=0, pmf_vec=[1]),
        },
        {
            "timing": "symptom_onset",
            "onset_to_transmission": Delay(first_lag=-1, pmf_vec=[1]),
            "incubation_period": Delay(first_lag=1, pmf_vec=[1]),
        },
        {
            "timing": "symptom_onset",
            "onset_to_transmission": Delay(first_lag=0, pmf_vec=[1]),
            "incubation_period": Delay(first_lag=1, pmf_vec=[1]),
            "serial_interval": Delay(first_lag=1, pmf_vec=[1]),
        },
    ],
)
def test_rejects_incompatible_delays(delays):
    with pytest.raises(ValueError, match="timing"):
        compute_poisson_log_likelihood(
            onset_counts_vec=[1, 1], reproduction_number_vec=[1, 1], **delays
        )


def test_numeric_likelihood_does_not_load_pymc_or_pytensor():
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
from renewcast import Delay
from renewcast.likelihood import compute_poisson_log_likelihood

assert compute_poisson_log_likelihood(
    onset_counts_vec=[1, 1],
    reproduction_number_vec=[0.5, 1],
    timing="serial_interval",
    serial_interval=Delay(first_lag=1, pmf_vec=[1]),
) == -1
assert "pymc" not in sys.modules
assert "pytensor" not in sys.modules
""",
        ],
        check=True,
    )


def test_delay_can_compute_days_beyond_the_input_history():
    # The risk calculation needs future infectiousness using only known onsets.
    values_vec = np.array([2.0, 4.0])
    delay = Delay(first_lag=2, pmf_vec=[0.25, 0.75])
    expected_vec = np.array([0.0, 0.0, 0.5, 2.5, 3.0, 0.0])
    numeric_vec = _apply_delay(
        values_vec=values_vec, delay=delay, n_input_days=2, n_output_days=6
    )
    symbolic_input_vec = pt.dvector()
    symbolic_vec = _apply_delay(
        values_vec=symbolic_input_vec, delay=delay, n_input_days=2, n_output_days=6
    )
    evaluate = pytensor.function([symbolic_input_vec], symbolic_vec)
    np.testing.assert_array_equal(numeric_vec, expected_vec)
    np.testing.assert_array_equal(evaluate(values_vec), expected_vec)
