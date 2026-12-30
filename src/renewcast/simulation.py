"""Day-by-day Poisson transmission with complete onset reporting."""

from typing import Literal

import numpy as np
from numpy.random import Generator
from numpy.typing import ArrayLike, NDArray

from renewcast.delays import Delay

type _Timing = Literal["symptom_onset", "serial_interval"]
type _Counts = NDArray[np.int64]


def simulate_outbreak(
    *,
    initial_onset_count: int,
    reproduction_number_vec: ArrayLike,
    n_draws: int,
    rng: Generator,
    timing: _Timing,
    incubation_period: Delay | None = None,
    onset_to_transmission: Delay | None = None,
    serial_interval: Delay | None = None,
) -> tuple[_Counts, _Counts]:
    """Simulate one group from given day-0 onsets and a fixed daily R path.

    There are no earlier local infections, other people incubating at
    the start or later imports. Every local infection leads to one onset,
    which may fall beyond the simulated days.

    Parameters
    ----------
    initial_onset_count : int
        Nonnegative number of given onsets on day 0.
    reproduction_number_vec : array-like
        Finite, nonnegative R for each consecutive infection day from
        day 0. The vector length sets the number of days to simulate.
    n_draws : int
        Positive number of independent runs.
    rng : numpy.random.Generator
        Generator for transmission and incubation draws.
    timing : {"symptom_onset", "serial_interval"}
        Use both symptom-onset delays or just the serial interval.
    incubation_period : Delay, optional
        Infection to onset in days, starting at lag 1 or later.
    onset_to_transmission : Delay, optional
        Onset to transmission in days, starting at lag 0 or later.
    serial_interval : Delay, optional
        Parent to child onset in days, starting at lag 1 or later.
        Local infection and onset coincide under this timing.

    Returns
    -------
    infection_counts_by_group_samples, onset_counts_by_group_samples : ndarray
        Integer counts of local infections and of all onsets, respectively.
        Both have shape (draw, group, day) with one group and include day 0.
        Given onsets are excluded from local infections.
    """
    # NumPy also classifies timedelta64 scalars as integers.
    if (
        isinstance(initial_onset_count, (bool, np.timedelta64))
        or not isinstance(initial_onset_count, (int, np.integer))
        or not 0 <= initial_onset_count <= np.iinfo(np.int64).max
    ):
        raise ValueError("Provide initial_onset_count as a nonnegative int64 integer.")

    return _simulate_days(
        onset_counts_vec=np.array([initial_onset_count], dtype=np.int64),
        historical_reproduction_number_vec=None,
        reproduction_number_vec=_daily_path(
            values=reproduction_number_vec, name="reproduction_number_vec"
        ),
        n_draws=n_draws,
        rng=rng,
        timing=timing,
        incubation_period=incubation_period,
        onset_to_transmission=onset_to_transmission,
        serial_interval=serial_interval,
    )


def simulate_continuation(
    *,
    onset_counts_vec: ArrayLike,
    reproduction_number_vec: ArrayLike,
    future_reproduction_number_vec: ArrayLike,
    n_draws: int,
    rng: Generator,
    timing: _Timing,
    incubation_period: Delay | None = None,
    onset_to_transmission: Delay | None = None,
    serial_interval: Delay | None = None,
) -> tuple[_Counts, _Counts]:
    """Simulate one group after the last observed day T.

    Condition on complete onset counts through T and fixed past and future
    R. Observed onsets can still transmit. Infections through T can still
    produce onsets, even with zero future R. No later imports occur.

    Parameters
    ----------
    onset_counts_vec : array-like
        Nonnegative integer counts on days 0 through T, including zeros.
        Day 0 is given. Later onsets must have a possible local source.
    reproduction_number_vec : array-like
        Finite, nonnegative R on infection days 0 through T.
    future_reproduction_number_vec : array-like
        Finite, nonnegative R for each consecutive day from T+1.
        The vector length sets the number of future days to simulate.
    n_draws : int
        Positive number of independent continuations.
    rng : numpy.random.Generator
        Generator for pending onsets, transmission and incubation draws.
    timing : {"symptom_onset", "serial_interval"}
        Use both symptom-onset delays or just the serial interval.
    incubation_period : Delay, optional
        Infection to onset in days, starting at lag 1 or later.
    onset_to_transmission : Delay, optional
        Onset to transmission in days, starting at lag 0 or later.
    serial_interval : Delay, optional
        Parent to child onset in days, starting at lag 1 or later.

    Returns
    -------
    infection_counts_by_group_samples, onset_counts_by_group_samples : ndarray
        Integer counts of new local infections and of all future onsets,
        respectively. Both have shape (draw, group, day) with one group
        and start on day T+1.

    Raises
    ------
    OverflowError
        If pending onsets for a simulated day exceed the int64 range.
    """
    if np.ma.is_masked(onset_counts_vec):
        raise ValueError("Supply onset_counts_vec without missing days.")
    history_vec = np.asarray(onset_counts_vec)
    if (
        history_vec.ndim != 1
        or history_vec.size == 0
        or history_vec.dtype.kind not in "iu"
        or np.any(history_vec < 0)
        or np.any(history_vec > np.iinfo(np.int64).max)
    ):
        raise ValueError(
            "Provide onset_counts_vec as a nonempty vector of nonnegative int64 integers."
        )
    historical_reproduction_number_vec = _daily_path(
        values=reproduction_number_vec, name="reproduction_number_vec"
    )
    if historical_reproduction_number_vec.size != history_vec.size:
        raise ValueError("Provide one reproduction_number_vec entry per observed day.")

    return _simulate_days(
        onset_counts_vec=history_vec.astype(np.int64, copy=False),
        historical_reproduction_number_vec=historical_reproduction_number_vec,
        reproduction_number_vec=_daily_path(
            values=future_reproduction_number_vec, name="future_reproduction_number_vec"
        ),
        n_draws=n_draws,
        rng=rng,
        timing=timing,
        incubation_period=incubation_period,
        onset_to_transmission=onset_to_transmission,
        serial_interval=serial_interval,
    )


def _daily_path(*, values: ArrayLike, name: str) -> NDArray[np.float64]:
    if np.ma.is_masked(values):
        raise ValueError(f"Supply {name} without missing days.")
    path_vec = np.asarray(values)
    if path_vec.ndim != 1 or path_vec.size == 0 or path_vec.dtype.kind not in "iuf":
        raise ValueError(f"Provide {name} as a nonempty vector of daily R values.")
    path_vec = path_vec.astype(np.float64, copy=False)
    if not np.all(np.isfinite(path_vec) & (path_vec >= 0)):
        raise ValueError(f"Use finite, nonnegative values in {name}.")
    return path_vec


def _simulate_days(
    *,
    onset_counts_vec: _Counts,
    historical_reproduction_number_vec: NDArray[np.float64] | None,
    reproduction_number_vec: NDArray[np.float64],
    n_draws: int,
    rng: Generator,
    timing: _Timing,
    incubation_period: Delay | None,
    onset_to_transmission: Delay | None,
    serial_interval: Delay | None,
) -> tuple[_Counts, _Counts]:
    if (
        isinstance(n_draws, (bool, np.timedelta64))
        or not isinstance(n_draws, (int, np.integer))
        or n_draws < 1
    ):
        raise ValueError("Provide n_draws as a positive integer.")
    if not isinstance(rng, Generator):
        raise TypeError("Provide rng as a numpy.random.Generator.")
    onset_to_transmission, incubation_period = _timing_delays(
        timing=timing,
        incubation_period=incubation_period,
        onset_to_transmission=onset_to_transmission,
        serial_interval=serial_interval,
    )
    start_day = (
        0 if historical_reproduction_number_vec is None else len(onset_counts_vec)
    )
    # Rows are runs. Column 0 is start_day. All runs share one observed history.
    n_days = len(reproduction_number_vec)
    onset_counts_mat = np.zeros((n_draws, n_days), dtype=np.int64)
    if historical_reproduction_number_vec is None:
        onset_counts_mat[:, 0] = onset_counts_vec[0]
    else:
        _schedule_pending(
            onset_counts_vec=onset_counts_vec,
            reproduction_number_vec=historical_reproduction_number_vec,
            onset_to_transmission=onset_to_transmission,
            incubation_period=incubation_period,
            onset_counts_mat=onset_counts_mat,
            rng=rng,
        )

    infection_counts_mat = np.zeros_like(onset_counts_mat)
    # A uint64 stop can make arange infer floating-point indices.
    draw_vec = np.arange(n_draws, dtype=np.intp)
    for day, reproduction_number in enumerate(reproduction_number_vec):
        if reproduction_number == 0:
            continue
        # Today's scheduled onsets are already present. For serial intervals
        # only earlier parents contribute, and new onsets are added below.
        infection_counts_samples = infection_counts_mat[:, day]
        for lag, weight in enumerate(
            onset_to_transmission.pmf_vec, onset_to_transmission.first_lag
        ):
            parent_day = start_day + day - lag
            if parent_day < 0:
                break
            if weight == 0:
                continue
            # Repeat each draw index once per parent for fresh per-person draws.
            if parent_day < start_day:
                parent_draw_vec = np.repeat(draw_vec, onset_counts_vec[parent_day])
            else:
                parent_draw_vec = np.repeat(
                    draw_vec, onset_counts_mat[:, parent_day - start_day]
                )
            offspring_vec = rng.poisson(
                reproduction_number * weight, size=parent_draw_vec.size
            )
            np.add.at(infection_counts_samples, parent_draw_vec, offspring_vec)

        infection_draw_vec = np.repeat(draw_vec, infection_counts_samples)
        lag_index_vec = rng.choice(
            incubation_period.pmf_vec.size,
            size=infection_draw_vec.size,
            p=incubation_period.pmf_vec,
        )
        if day + incubation_period.first_lag >= n_days:
            continue
        onset_day_vec = day + incubation_period.first_lag + lag_index_vec
        retained_vec = onset_day_vec < n_days
        np.add.at(
            onset_counts_mat,
            (infection_draw_vec[retained_vec], onset_day_vec[retained_vec]),
            1,
        )

    return infection_counts_mat[:, None, :], onset_counts_mat[:, None, :]


def _timing_delays(
    *,
    timing: _Timing,
    incubation_period: Delay | None,
    onset_to_transmission: Delay | None,
    serial_interval: Delay | None,
) -> tuple[Delay, Delay]:
    if timing == "serial_interval":
        if (
            not isinstance(serial_interval, Delay)
            or serial_interval.first_lag < 1
            or incubation_period is not None
            or onset_to_transmission is not None
        ):
            raise ValueError(
                "For serial_interval timing supply only serial_interval starting at lag 1 or later."
            )
        onset_to_transmission = serial_interval
        incubation_period = Delay(first_lag=0, pmf_vec=[1])
    elif timing == "symptom_onset":
        if serial_interval is not None:
            raise ValueError("Omit serial_interval for symptom_onset timing.")
        if not isinstance(incubation_period, Delay) or incubation_period.first_lag < 1:
            raise ValueError("Supply incubation_period starting at lag 1 or later.")
        if (
            not isinstance(onset_to_transmission, Delay)
            or onset_to_transmission.first_lag < 0
        ):
            raise ValueError("Supply onset_to_transmission starting at lag 0 or later.")
    else:
        raise ValueError("Choose timing 'symptom_onset' or 'serial_interval'.")
    return onset_to_transmission, incubation_period


def _schedule_pending(
    *,
    onset_counts_vec: _Counts,
    reproduction_number_vec: NDArray[np.float64],
    onset_to_transmission: Delay,
    incubation_period: Delay,
    onset_counts_mat: _Counts,
    rng: Generator,
) -> None:
    # Check support before drawing, so an impossible history leaves rng alone.
    # Keep a separate mean for each past infection day and incubation lag.
    pending: list[tuple[int, float]] = []
    n_draws, n_days = onset_counts_mat.shape
    start_day = len(onset_counts_vec)
    possible_vec = np.zeros(start_day, dtype=bool)
    possible_vec[0] = True
    for day, reproduction_number in enumerate(reproduction_number_vec):
        infectiousness = sum(
            onset_counts_vec[day - lag] * weight
            for lag, weight in enumerate(
                onset_to_transmission.pmf_vec, onset_to_transmission.first_lag
            )
            if lag <= day
        )
        if infectiousness == 0 or reproduction_number == 0:
            continue
        for lag, probability in enumerate(
            incubation_period.pmf_vec, incubation_period.first_lag
        ):
            onset_day = day + lag
            if probability == 0:
                continue
            if onset_day < start_day:
                possible_vec[onset_day] = True
            else:
                pending.append(
                    (onset_day, reproduction_number * infectiousness * probability)
                )

    impossible_vec = np.flatnonzero((onset_counts_vec > 0) & ~possible_vec)
    if impossible_vec.size:
        raise ValueError(
            f"Check onset_counts_vec and R. No possible source for onsets on day {impossible_vec[0]}."
        )

    # Draw every pending cell so extending the future path with the same
    # generator state leaves the earlier simulated days unchanged.
    for onset_day, expected_count in pending:
        pending_samples = rng.poisson(expected_count, size=n_draws)
        if onset_day - start_day < n_days:
            onset_counts_samples = onset_counts_mat[:, onset_day - start_day]
            if np.any(pending_samples > np.iinfo(np.int64).max - onset_counts_samples):
                raise OverflowError(
                    f"Pending onsets on day {onset_day} exceed int64. "
                    "Check the observed counts and past R values."
                )
            onset_counts_samples += pending_samples
