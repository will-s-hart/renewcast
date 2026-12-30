import subprocess
import sys
from typing import Literal, NotRequired, TypedDict

import numpy as np
import pytest

from renewcast import Delay, simulate_continuation, simulate_outbreak


class TimingInputs(TypedDict):
    timing: Literal["symptom_onset", "serial_interval"]
    incubation_period: NotRequired[Delay]
    onset_to_transmission: NotRequired[Delay]
    serial_interval: NotRequired[Delay]


SYMPTOM_ONSET: TimingInputs = {
    "timing": "symptom_onset",
    "incubation_period": Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
    "onset_to_transmission": Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
}
SERIAL_INTERVAL: TimingInputs = {
    "timing": "serial_interval",
    "serial_interval": Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
}
N_DRAWS = 100_000


def test_reproducible_counts_with_group_axis():
    def run():
        return simulate_outbreak(
            initial_onset_count=3,
            reproduction_number_vec=[2, 0.8, 0.8, 0.8],
            rng=np.random.default_rng(12),
            n_draws=50,
            **SYMPTOM_ONSET,
        )

    infection_counts_by_group_samples, onset_counts_by_group_samples = run()
    for counts_by_group_samples, repeated_by_group_samples in zip(
        (infection_counts_by_group_samples, onset_counts_by_group_samples),
        run(),
        strict=True,
    ):
        assert counts_by_group_samples.shape == (50, 1, 4)
        assert np.issubdtype(counts_by_group_samples.dtype, np.integer)
        assert np.all(counts_by_group_samples >= 0)
        np.testing.assert_array_equal(
            counts_by_group_samples, repeated_by_group_samples
        )
    np.testing.assert_array_equal(onset_counts_by_group_samples[:, 0, 0], 3)
    assert np.any(infection_counts_by_group_samples[:, 0, 0] > 0)


@pytest.mark.parametrize("integer_type", [np.int64, np.uint64])
def test_numpy_simulation_counts_match_python_integers(integer_type):
    def run(*, initial_onset_count, n_draws):
        return simulate_outbreak(
            initial_onset_count=initial_onset_count,
            reproduction_number_vec=[2, 0.8, 0.8, 0.8],
            n_draws=n_draws,
            rng=np.random.default_rng(5),
            **SYMPTOM_ONSET,
        )

    numpy_counts = run(initial_onset_count=integer_type(3), n_draws=integer_type(2))
    python_counts = run(initial_onset_count=3, n_draws=2)
    for numpy_counts_by_group_samples, python_counts_by_group_samples in zip(
        numpy_counts, python_counts, strict=True
    ):
        assert numpy_counts_by_group_samples.shape == (2, 1, 4)
        np.testing.assert_array_equal(
            numpy_counts_by_group_samples, python_counts_by_group_samples
        )
    np.testing.assert_array_equal(numpy_counts[1][:, 0, 0], [3, 3])


def test_zero_initial_onsets_are_valid():
    for counts_by_group_samples in simulate_outbreak(
        initial_onset_count=0,
        reproduction_number_vec=[2, 1],
        n_draws=2,
        rng=np.random.default_rng(5),
        **SYMPTOM_ONSET,
    ):
        np.testing.assert_array_equal(counts_by_group_samples, 0)


def test_simulation_without_loading_pymc():
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys
import numpy as np
import renewcast

renewcast.simulate_outbreak(
    timing="serial_interval",
    serial_interval=renewcast.Delay(first_lag=1, pmf_vec=[1]),
    initial_onset_count=1,
    reproduction_number_vec=[1, 1],
    n_draws=1,
    rng=np.random.default_rng(42),
)
assert "pymc" not in sys.modules
""",
        ],
        check=True,
    )


def test_later_first_lags_and_no_transmission_outside_path():
    infection_counts_by_group_samples, onset_counts_by_group_samples = (
        simulate_outbreak(
            timing="symptom_onset",
            onset_to_transmission=Delay(first_lag=1, pmf_vec=[1]),
            incubation_period=Delay(first_lag=2, pmf_vec=[1]),
            initial_onset_count=2,
            reproduction_number_vec=[4, 2, 4, 4, 0],
            n_draws=20,
            rng=np.random.default_rng(39),
        )
    )
    np.testing.assert_array_equal(
        infection_counts_by_group_samples[:, 0, [0, 2, 3, 4]], 0
    )
    np.testing.assert_array_equal(onset_counts_by_group_samples[:, 0, [1, 2, 4]], 0)
    assert infection_counts_by_group_samples[:, 0, 1].any()
    np.testing.assert_array_equal(
        onset_counts_by_group_samples[:, 0, 3],
        infection_counts_by_group_samples[:, 0, 1],
    )


@pytest.mark.parametrize("delays", [SYMPTOM_ONSET, SERIAL_INTERVAL])
@pytest.mark.parametrize("history", [[0, 0], [1, 0, 0, 0]])
def test_extinct_history_stays_extinct(delays, history):
    for counts_by_group_samples in simulate_continuation(
        onset_counts_vec=history,
        reproduction_number_vec=[1] * len(history),
        future_reproduction_number_vec=[2, 2, 2],
        n_draws=20,
        rng=np.random.default_rng(42),
        **delays,
    ):
        assert counts_by_group_samples.shape == (20, 1, 3)
        np.testing.assert_array_equal(counts_by_group_samples, 0)


def test_observed_parent_after_a_trailing_zero():
    infection_counts_by_group_samples, onset_counts_by_group_samples = (
        simulate_continuation(
            onset_counts_vec=[1, 0],
            reproduction_number_vec=[0, 0],
            future_reproduction_number_vec=[2, 0],
            n_draws=30,
            rng=np.random.default_rng(23),
            **SERIAL_INTERVAL,
        )
    )
    assert infection_counts_by_group_samples[:, 0, 0].any()
    np.testing.assert_array_equal(infection_counts_by_group_samples[:, 0, 1], 0)
    np.testing.assert_array_equal(
        infection_counts_by_group_samples, onset_counts_by_group_samples
    )


def test_extending_future_path_preserves_seeded_continuation():
    def run(*, future_reproduction_number_vec):
        return simulate_continuation(
            onset_counts_vec=[1, 1],
            reproduction_number_vec=[2, 0.8],
            future_reproduction_number_vec=future_reproduction_number_vec,
            n_draws=30,
            rng=np.random.default_rng(51),
            **SYMPTOM_ONSET,
        )

    for short_by_group_samples, long_by_group_samples in zip(
        run(future_reproduction_number_vec=[1]),
        run(future_reproduction_number_vec=[1, 1, 1]),
        strict=True,
    ):
        np.testing.assert_array_equal(
            short_by_group_samples, long_by_group_samples[:, :, :1]
        )


def test_pending_onsets_can_transmit_on_their_onset_day():
    infection_counts_by_group_samples, onset_counts_by_group_samples = (
        simulate_continuation(
            timing="symptom_onset",
            incubation_period=Delay(first_lag=1, pmf_vec=[1]),
            onset_to_transmission=Delay(first_lag=0, pmf_vec=[1]),
            onset_counts_vec=[1],
            reproduction_number_vec=[2],
            future_reproduction_number_vec=[2, 0],
            n_draws=50,
            rng=np.random.default_rng(18),
        )
    )
    assert infection_counts_by_group_samples[:, 0, 0].any()
    np.testing.assert_array_equal(
        infection_counts_by_group_samples[:, 0, 0],
        onset_counts_by_group_samples[:, 0, 1],
    )
    np.testing.assert_array_equal(infection_counts_by_group_samples[:, 0, 1], 0)


def test_pending_onset_total_exceeds_int64():
    # Each contribution to day 2 has mean 5e18. Only their sum exceeds int64.
    with pytest.raises(OverflowError, match="Pending onsets on day 2 exceed int64"):
        simulate_continuation(
            timing="symptom_onset",
            incubation_period=Delay(first_lag=1, pmf_vec=[0.5, 0.5]),
            onset_to_transmission=Delay(first_lag=0, pmf_vec=[1]),
            onset_counts_vec=[1, 1],
            reproduction_number_vec=[1e19, 1e19],
            future_reproduction_number_vec=[0],
            n_draws=2,
            rng=np.random.default_rng(1),
        )


def test_leading_zeros_preserve_pending_onset_day():
    infection_counts_by_group_samples, onset_counts_by_group_samples = (
        simulate_continuation(
            timing="symptom_onset",
            incubation_period=Delay(first_lag=1, pmf_vec=[0, 1]),
            onset_to_transmission=Delay(first_lag=0, pmf_vec=[0, 1]),
            onset_counts_vec=[1, 0],
            reproduction_number_vec=[1, 2],
            future_reproduction_number_vec=[1, 1],
            n_draws=30,
            rng=np.random.default_rng(24),
        )
    )
    np.testing.assert_array_equal(infection_counts_by_group_samples, 0)
    np.testing.assert_array_equal(onset_counts_by_group_samples[:, 0, 0], 0)
    assert onset_counts_by_group_samples[:, 0, 1].any()


@pytest.mark.parametrize(
    ("history", "path", "delays", "day"),
    [
        ([0, 1], [1, 1], SYMPTOM_ONSET, 1),
        ([1, 1], [1, 1], SERIAL_INTERVAL, 1),
        ([1, 1, 1], [0, 1, 1], SYMPTOM_ONSET, 1),
        ([1, 0, 1], [1, 1, 0], SERIAL_INTERVAL, 2),
    ],
)
def test_first_impossible_onset(history, path, delays, day):
    rng = np.random.default_rng(10)
    with pytest.raises(ValueError, match=f"day {day}"):
        simulate_continuation(
            onset_counts_vec=history,
            reproduction_number_vec=path,
            future_reproduction_number_vec=[1],
            n_draws=1,
            rng=rng,
            **delays,
        )
    assert rng.random() == np.random.default_rng(10).random()


@pytest.mark.parametrize(
    ("overrides", "message"),
    [
        ({"initial_onset_count": -1}, "initial_onset_count"),
        ({"initial_onset_count": 1.5}, "initial_onset_count"),
        ({"n_draws": 0}, "n_draws"),
        ({"n_draws": True}, "n_draws"),
        ({"rng": None}, "rng"),
        ({"reproduction_number_vec": []}, "reproduction_number_vec"),
        ({"reproduction_number_vec": [[1]]}, "reproduction_number_vec"),
        ({"reproduction_number_vec": [-1]}, "reproduction_number_vec"),
        ({"reproduction_number_vec": [np.inf]}, "reproduction_number_vec"),
        ({"reproduction_number_vec": ["1"]}, "reproduction_number_vec"),
        ({"timing": "other"}, "timing"),
        ({"serial_interval": Delay(first_lag=1, pmf_vec=[1])}, "serial_interval"),
        ({"incubation_period": None}, "incubation_period"),
        ({"incubation_period": Delay(first_lag=0, pmf_vec=[1])}, "incubation_period"),
        (
            {"onset_to_transmission": Delay(first_lag=-1, pmf_vec=[1])},
            "onset_to_transmission",
        ),
        ({"timing": "serial_interval"}, "serial_interval"),
        (
            {
                "timing": "serial_interval",
                "serial_interval": Delay(first_lag=0, pmf_vec=[1]),
                "incubation_period": None,
                "onset_to_transmission": None,
            },
            "serial_interval",
        ),
    ],
)
def test_invalid_simulation_inputs(overrides, message):
    inputs = dict(
        initial_onset_count=1,
        reproduction_number_vec=[1],
        n_draws=1,
        rng=np.random.default_rng(10),
        **SYMPTOM_ONSET,
    )
    with pytest.raises((TypeError, ValueError), match=message):
        simulate_outbreak(**(inputs | overrides))


@pytest.mark.parametrize(
    ("overrides", "argument"),
    [
        ({"initial_onset_count": np.timedelta64(3, "ns")}, "initial_onset_count"),
        ({"initial_onset_count": np.timedelta64(3, "D")}, "initial_onset_count"),
        ({"n_draws": np.timedelta64(2, "ns")}, "n_draws"),
    ],
)
def test_outbreak_rejects_durations_as_counts(overrides, argument):
    inputs = dict(
        initial_onset_count=3,
        reproduction_number_vec=[2, 1],
        n_draws=2,
        rng=np.random.default_rng(10),
        **SYMPTOM_ONSET,
    )
    with pytest.raises(ValueError, match=argument):
        simulate_outbreak(**(inputs | overrides))


@pytest.mark.parametrize(
    ("overrides", "message"),
    [
        ({"onset_counts_vec": []}, "onset_counts_vec"),
        ({"onset_counts_vec": [1, -1]}, "onset_counts_vec"),
        ({"onset_counts_vec": [1, 0.5]}, "onset_counts_vec"),
        ({"onset_counts_vec": [1, np.nan]}, "onset_counts_vec"),
        pytest.param(
            {"onset_counts_vec": [np.timedelta64(3, "ns"), np.timedelta64(0, "ns")]},
            "onset_counts_vec",
            id="duration-onsets",
        ),
        ({"onset_counts_vec": np.ma.array([1, 0], mask=[False, True])}, "missing days"),
        ({"onset_counts_vec": [[1, 1]]}, "onset_counts_vec"),
        pytest.param(
            {"n_draws": np.timedelta64(2, "ns")}, "n_draws", id="duration-draw-count"
        ),
        ({"reproduction_number_vec": [2]}, "reproduction_number_vec"),
        ({"future_reproduction_number_vec": []}, "future_reproduction_number_vec"),
        (
            {"future_reproduction_number_vec": np.ma.array([0], mask=[True])},
            "missing days",
        ),
        (
            {"future_reproduction_number_vec": [np.nan]},
            "future_reproduction_number_vec",
        ),
    ],
)
def test_invalid_continuation_inputs(overrides, message):
    inputs = dict(
        onset_counts_vec=[1, 1],
        reproduction_number_vec=[2, 0.8],
        future_reproduction_number_vec=[0],
        n_draws=1,
        rng=np.random.default_rng(42),
        **SYMPTOM_ONSET,
    )
    with pytest.raises(ValueError, match=message):
        simulate_continuation(**(inputs | overrides))


# Four Monte Carlo standard errors per comparison, as in the Poisson spec.
def assert_poisson_means(*, counts_by_group_samples, expected_vec):
    expected_vec = np.asarray(expected_vec)
    errors_vec = np.sqrt(expected_vec / len(counts_by_group_samples))
    observed_vec = counts_by_group_samples[:, 0, :].mean(axis=0)
    np.testing.assert_array_less(np.abs(observed_vec - expected_vec), 4 * errors_vec)


@pytest.mark.slow
def test_direct_offspring():
    # Enable one infection day at a time so only the seed can transmit.
    # Its two independent days together give all its direct offspring.
    rng = np.random.default_rng(209)
    direct_onset_counts_by_group_samples = np.zeros((N_DRAWS, 1, 3), dtype=int)
    for day, path in enumerate(([2, 0, 0, 0], [0, 0.8, 0, 0])):
        infection_counts_by_group_samples, onset_counts_by_group_samples = (
            simulate_outbreak(
                initial_onset_count=1,
                reproduction_number_vec=path,
                n_draws=N_DRAWS,
                rng=rng,
                **SYMPTOM_ONSET,
            )
        )
        assert_poisson_means(
            counts_by_group_samples=infection_counts_by_group_samples[
                :, :, day : day + 1
            ],
            expected_vec=[1, 0.4][day : day + 1],
        )
        direct_onset_counts_by_group_samples += onset_counts_by_group_samples[:, :, 1:]
    assert_poisson_means(
        counts_by_group_samples=direct_onset_counts_by_group_samples,
        expected_vec=[0.25, 0.85, 0.30],
    )


@pytest.mark.slow
def test_direct_offspring_variance_and_onset_independence():
    infection_counts_by_group_samples, onset_counts_by_group_samples = (
        simulate_outbreak(
            initial_onset_count=3,
            reproduction_number_vec=[2, 0, 0],
            n_draws=N_DRAWS,
            rng=np.random.default_rng(42),
            **SYMPTOM_ONSET,
        )
    )
    infection_counts_samples = infection_counts_by_group_samples[:, 0, 0]
    onset_counts_samples = onset_counts_by_group_samples[:, 0, 1:]
    np.testing.assert_array_equal(infection_counts_by_group_samples[:, 0, 1:], 0)
    np.testing.assert_array_equal(
        onset_counts_samples.sum(axis=1), infection_counts_samples
    )

    # The Poisson specification gives three independent parent draws of mean 1.
    assert_poisson_means(
        counts_by_group_samples=infection_counts_by_group_samples[:, :, :1],
        expected_vec=[3],
    )

    # Each batch estimates the same statistic on a disjoint set of outbreaks.
    n_batches = 100
    infection_batches_mat = infection_counts_samples.reshape(n_batches, -1)
    batch_variances_vec = infection_batches_mat.var(axis=1, ddof=1)
    batch_correlations_vec = np.array(
        [
            np.corrcoef(onset_batch_mat, rowvar=False)[0, 1]
            for onset_batch_mat in onset_counts_samples.reshape(n_batches, -1, 2)
        ]
    )
    variance_error = batch_variances_vec.std(ddof=1) / np.sqrt(n_batches)
    correlation_error = batch_correlations_vec.std(ddof=1) / np.sqrt(n_batches)

    infection_variance = infection_counts_samples.var(ddof=1)
    onset_correlation = np.corrcoef(onset_counts_samples, rowvar=False)[0, 1]
    assert infection_variance == pytest.approx(3, abs=4 * variance_error, rel=0)
    # Poisson counts assigned independently to the two lags have zero correlation.
    assert onset_correlation == pytest.approx(0, abs=4 * correlation_error, rel=0)


@pytest.mark.slow
def test_full_outbreak_means():
    infection_counts_by_group_samples, onset_counts_by_group_samples = (
        simulate_outbreak(
            initial_onset_count=1,
            reproduction_number_vec=[2, 0.8, 0.8, 0.8],
            n_draws=N_DRAWS,
            rng=np.random.default_rng(762),
            **SYMPTOM_ONSET,
        )
    )
    for counts_mat, expected_vec in [
        (infection_counts_by_group_samples[:, 0, :3], [1, 0.5, 0.45]),
        (onset_counts_by_group_samples[:, 0, 1:], [0.25, 0.875, 0.4875]),
    ]:
        # Descendants share parents, so estimate the variance across runs.
        errors_vec = counts_mat.std(axis=0, ddof=1) / np.sqrt(N_DRAWS)
        np.testing.assert_array_less(
            np.abs(counts_mat.mean(axis=0) - expected_vec), 4 * errors_vec
        )


@pytest.mark.slow
@pytest.mark.parametrize(
    "serial_interval",
    [Delay(first_lag=2, pmf_vec=[0.4, 0.6]), Delay(first_lag=1, pmf_vec=[0, 0.4, 0.6])],
)
def test_serial_interval_means(serial_interval):
    infection_counts_by_group_samples, onset_counts_by_group_samples = (
        simulate_outbreak(
            timing="serial_interval",
            serial_interval=serial_interval,
            initial_onset_count=1,
            reproduction_number_vec=[2, 0.8, 0.8, 0.8],
            n_draws=N_DRAWS,
            rng=np.random.default_rng(128),
        )
    )
    np.testing.assert_array_equal(infection_counts_by_group_samples[:, 0, :2], 0)
    np.testing.assert_array_equal(onset_counts_by_group_samples[:, 0, 0], 1)
    np.testing.assert_array_equal(
        onset_counts_by_group_samples[:, 0, 1:],
        infection_counts_by_group_samples[:, 0, 1:],
    )
    assert_poisson_means(
        counts_by_group_samples=onset_counts_by_group_samples[:, :, 2:],
        expected_vec=[0.32, 0.48],
    )


@pytest.mark.slow
def test_two_observed_onsets_with_zero_future_transmission():
    infection_counts_by_group_samples, onset_counts_by_group_samples = (
        simulate_continuation(
            onset_counts_vec=[1, 1],
            reproduction_number_vec=[2, 0.8],
            future_reproduction_number_vec=[0, 0, 0],
            n_draws=N_DRAWS,
            rng=np.random.default_rng(512),
            **SYMPTOM_ONSET,
        )
    )
    np.testing.assert_array_equal(infection_counts_by_group_samples, 0)
    np.testing.assert_array_equal(onset_counts_by_group_samples[:, 0, 2], 0)
    assert_poisson_means(
        counts_by_group_samples=onset_counts_by_group_samples[:, :, :2],
        expected_vec=[0.95, 0.60],
    )
    probability = 0.787752026
    observed = onset_counts_by_group_samples.any(axis=2).mean()
    binomial_error = np.sqrt(probability * (1 - probability) / N_DRAWS)
    assert abs(observed - probability) < 4 * binomial_error
