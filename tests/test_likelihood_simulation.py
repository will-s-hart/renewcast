import math
from typing import Literal, NotRequired, TypedDict

import numpy as np
import pytest

from renewcast import Delay, simulate_outbreak
from renewcast.likelihood import compute_poisson_log_likelihood


class TimingInputs(TypedDict):
    timing: Literal["symptom_onset", "serial_interval"]
    onset_to_transmission: NotRequired[Delay]
    incubation_period: NotRequired[Delay]
    serial_interval: NotRequired[Delay]


SYMPTOM_ONSET: TimingInputs = {
    "timing": "symptom_onset",
    "onset_to_transmission": Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
    "incubation_period": Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
}
LATE_SYMPTOM_ONSET: TimingInputs = {
    "timing": "symptom_onset",
    "onset_to_transmission": Delay(first_lag=1, pmf_vec=[0.3, 0.7]),
    "incubation_period": Delay(first_lag=2, pmf_vec=[0.6, 0.4]),
}
SERIAL_INTERVAL: TimingInputs = {
    "timing": "serial_interval",
    "serial_interval": Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
}
SERIAL_INTERVAL_WITH_LEADING_ZERO: TimingInputs = {
    "timing": "serial_interval",
    "serial_interval": Delay(first_lag=1, pmf_vec=[0, 0.4, 0.6]),
}


@pytest.mark.slow
@pytest.mark.parametrize(
    "delays, onset_counts_vec, reproduction_number_vec, "
    "future_reproduction_number_vec, expected_probability",
    [
        pytest.param(SYMPTOM_ONSET, [1], [2], [0.8] * 3, 1, id="onset-day-zero"),
        pytest.param(
            SYMPTOM_ONSET,
            [1, 1],
            [2, 0.8],
            [0.4, 1.2, 0],
            0.25 * math.exp(-0.25),
            id="onset-worked-example",
        ),
        pytest.param(
            SYMPTOM_ONSET,
            [1, 1],
            [2, 0.8],
            [0.4, 1.2, 2],
            0.25 * math.exp(-0.25),
            id="onset-change-at-horizon",
        ),
        pytest.param(
            SYMPTOM_ONSET,
            [1, 1, 0],
            [2, 0.8, 0.8],
            [0.8] * 3,
            None,
            id="onset-trailing-zero",
        ),
        pytest.param(
            SYMPTOM_ONSET,
            [2, 0, 1, 0],
            [0.6, 1.4, 0.9, 0.5],
            [0.8] * 3,
            None,
            id="onset-multiple-initial-onsets",
        ),
        pytest.param(
            SYMPTOM_ONSET,
            [2, 1, 2],
            [2, 1.5, 0.8],
            [0.8] * 3,
            None,
            id="onset-multiple-later-onsets",
        ),
        pytest.param(
            LATE_SYMPTOM_ONSET,
            [1, 0, 0, 1, 0],
            [1.5] * 5,
            [0.5] * 5,
            None,
            id="onset-late-lags",
        ),
        pytest.param(
            LATE_SYMPTOM_ONSET,
            [1, 0, 1],
            [1.5] * 3,
            [0.5] * 5,
            0,
            id="onset-impossible-with-late-lags",
        ),
        pytest.param(
            SERIAL_INTERVAL, [2], [1], [1.5, 0.2, 0.5], 1, id="serial-day-zero"
        ),
        pytest.param(
            SERIAL_INTERVAL, [1, 1], [2, 0.8], [0.8] * 3, 0, id="serial-impossible"
        ),
        pytest.param(
            SERIAL_INTERVAL_WITH_LEADING_ZERO,
            [1, 1],
            [2, 0.8],
            [0.8] * 3,
            0,
            id="serial-leading-zero-impossible",
        ),
        pytest.param(
            SERIAL_INTERVAL,
            [1, 0, 0, 0],
            [2, 0.8, 0.8, 0.8],
            [0.8] * 3,
            math.exp(-0.8),
            id="serial-trailing-zeros",
        ),
        pytest.param(
            SERIAL_INTERVAL_WITH_LEADING_ZERO,
            [1, 0, 0, 0],
            [2, 0.8, 0.8, 0.8],
            [0.8] * 3,
            math.exp(-0.8),
            id="serial-leading-zero-trailing-zeros",
        ),
        pytest.param(
            SERIAL_INTERVAL,
            [2, 0, 2, 1],
            [1, 1.5, 1.5, 0.8],
            [0.8] * 3,
            None,
            id="serial-multiple-later-onsets",
        ),
    ],
)
def test_poisson_likelihood_against_simulation(
    delays: TimingInputs,
    onset_counts_vec: list[int],
    reproduction_number_vec: list[float],
    future_reproduction_number_vec: list[float],
    expected_probability: float | None,
) -> None:
    n_days = len(onset_counts_vec)
    n_draws = 100_000
    # Simulate through T+A+B, with A and B the last transmission and incubation lags.
    _, onset_counts_by_group_samples = simulate_outbreak(
        initial_onset_count=onset_counts_vec[0],
        reproduction_number_vec=reproduction_number_vec
        + future_reproduction_number_vec,
        n_draws=n_draws,
        rng=np.random.default_rng(42),
        **delays,
    )
    matching_samples = np.all(
        onset_counts_by_group_samples[:, 0, :n_days] == onset_counts_vec, axis=1
    )
    n_matches = int(matching_samples.sum())

    probability = math.exp(
        compute_poisson_log_likelihood(
            onset_counts_vec=onset_counts_vec,
            reproduction_number_vec=reproduction_number_vec,
            **delays,
        )
    )
    if expected_probability in (0, 1):
        assert probability == expected_probability
    elif expected_probability is not None:
        # These worked probabilities allow only floating-point roundoff.
        assert probability == pytest.approx(expected_probability, rel=1e-14, abs=0)

    if 0 < probability < 1:
        assert min(n_matches, n_draws - n_matches) >= 100
    # Four binomial standard errors per comparison, using every day-0 run.
    tolerance = 4 * math.sqrt(probability * (1 - probability) / n_draws)
    assert n_matches / n_draws == pytest.approx(probability, rel=0, abs=tolerance)
