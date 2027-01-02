from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from numpy.random import Generator, SeedSequence, default_rng
from numpy.typing import NDArray
from scipy.special import ndtri
from scipy.stats import chisquare, lognorm

from renewcast import (
    ConstantReproductionNumber,
    Delay,
    LognormalPrior,
    Model,
    PiecewiseReproductionNumber,
    fit_model,
    simulate_outbreak,
)

CONSTANT = ConstantReproductionNumber(
    prior=LognormalPrior(median=1.0, percentile_2_5=0.2)
)
SYMPTOM_ONSET = Model(
    reproduction_number_model=CONSTANT,
    timing="symptom_onset",
    onset_to_transmission=Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
    incubation_period=Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
)
SERIAL_INTERVAL = Model(
    reproduction_number_model=CONSTANT,
    timing="serial_interval",
    serial_interval=Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
)
N_REPLICATES = 100
INITIAL_ONSET_COUNT = 8
N_CHAINS = 4
RANK_THRESHOLD = 0.005


@pytest.mark.slow
@pytest.mark.parametrize(
    ("model", "last_data_day", "seed"),
    [
        pytest.param(SYMPTOM_ONSET, 6, 11, id="symptom-onset"),
        pytest.param(SERIAL_INTERVAL, 6, 12, id="serial-interval"),
    ],
)
def test_constant_reproduction_number_calibration(
    *, model: Model, last_data_day: int, seed: int, tmp_path: Path
) -> None:
    _check_calibration(
        model=model, last_data_day=last_data_day, seed=seed, tmp_path=tmp_path
    )


@pytest.mark.slow
@pytest.mark.parametrize(
    ("model", "seed"),
    [
        pytest.param(SYMPTOM_ONSET, 12801, id="symptom-onset"),
        pytest.param(SERIAL_INTERVAL, 12802, id="serial-interval"),
    ],
)
def test_piecewise_reproduction_number_calibration(
    *, model: Model, seed: int, tmp_path: Path
) -> None:
    piecewise_model = replace(
        model,
        reproduction_number_model=PiecewiseReproductionNumber(
            change_days_vec=(3,),
            priors=(
                LognormalPrior(median=1.0, percentile_2_5=0.2),
                LognormalPrior(median=0.8, percentile_2_5=0.3),
            ),
        ),
    )
    _check_calibration(
        model=piecewise_model, last_data_day=6, seed=seed, tmp_path=tmp_path
    )


def _check_calibration(
    *, model: Model, last_data_day: int, seed: int, tmp_path: Path
) -> None:
    first_prior = lognorm(s=np.log(0.2) / ndtri(np.float64(0.025)), scale=1.0)
    # Allow float64 roundoff in the log, normal quantile and CDF.
    np.testing.assert_allclose(
        first_prior.cdf([1.0, 0.2]), [0.5, 0.025], rtol=0, atol=1e-14
    )

    priors = [first_prior]
    if isinstance(model.reproduction_number_model, PiecewiseReproductionNumber):
        second_prior = lognorm(
            s=np.log(0.3 / 0.8) / ndtri(np.float64(0.025)), scale=0.8
        )
        np.testing.assert_allclose(
            second_prior.cdf([0.8, 0.3]), [0.5, 0.025], rtol=0, atol=1e-14
        )
        priors.append(second_prior)

    n_periods = len(priors)
    # Rows are independent outbreaks, columns are periods in infection-day order.
    ranks_mat = np.empty((N_REPLICATES, n_periods), dtype=np.int64)
    generating_reproduction_number_samples = np.empty((N_REPLICATES, n_periods))
    onset_counts_mat = np.empty((N_REPLICATES, last_data_day + 1), dtype=np.int64)
    diagnostics_mat = np.empty((N_REPLICATES, 4))
    for replicate, replicate_seed in enumerate(SeedSequence(seed).spawn(N_REPLICATES)):
        prior_rng, simulation_rng, fit_rng, rank_rng = map(
            default_rng, replicate_seed.spawn(4)
        )
        period_reproduction_number_vec = np.array(
            [prior.rvs(random_state=prior_rng) for prior in priors]
        )
        # Build the path independently of the fitter's mapping from days to periods.
        reproduction_number_vec = np.full(
            last_data_day + 1, period_reproduction_number_vec[0]
        )
        if n_periods == 2:
            reproduction_number_vec[3:] = period_reproduction_number_vec[1]
        _, onset_counts_by_group_samples = simulate_outbreak(
            initial_onset_count=INITIAL_ONSET_COUNT,
            reproduction_number_vec=reproduction_number_vec,
            n_draws=1,
            rng=simulation_rng,
            timing=model.timing,
            incubation_period=model.incubation_period,
            onset_to_transmission=model.onset_to_transmission,
            serial_interval=model.serial_interval,
        )
        onset_counts_vec = onset_counts_by_group_samples[0, 0, :]
        assert onset_counts_vec.shape == (last_data_day + 1,)
        assert onset_counts_vec[0] == INITIAL_ONSET_COUNT
        if model.timing == "serial_interval":
            assert onset_counts_vec[1] == 0

        evidence_path = tmp_path / f"fit-{replicate}.npz"
        try:
            fit = fit_model(model=model, onset_counts_vec=onset_counts_vec, rng=fit_rng)
        except Exception as error:
            np.savez(
                evidence_path,
                seed=seed,
                replicate=replicate,
                reproduction_number=period_reproduction_number_vec,
                onset_counts_vec=onset_counts_vec,
            )
            error.add_note(
                f"{model.timing} replicate {replicate}, evidence at {evidence_path}"
            )
            raise

        reproduction_number_samples = (
            fit.posterior["period_reproduction_number"].transpose(
                "chain", "draw", "period"
            )
        ).values
        diagnostics = fit.diagnostics_ds
        max_r_hat = float(diagnostics["max_r_hat"])
        min_bulk_effective_sample_size = float(
            diagnostics["min_bulk_effective_sample_size"]
        )
        min_tail_effective_sample_size = float(
            diagnostics["min_tail_effective_sample_size"]
        )
        n_divergences = int(diagnostics["n_divergences"])
        diagnostics_mat[replicate] = (
            max_r_hat,
            min_bulk_effective_sample_size,
            min_tail_effective_sample_size,
            n_divergences,
        )
        if not (
            np.isfinite(diagnostics_mat[replicate]).all()
            and max_r_hat <= 1.01
            and min_bulk_effective_sample_size >= 400
            and min_tail_effective_sample_size >= 400
            and n_divergences == 0
            and np.isfinite(reproduction_number_samples).all()
        ):
            np.savez(
                evidence_path,
                seed=seed,
                replicate=replicate,
                reproduction_number=period_reproduction_number_vec,
                onset_counts_vec=onset_counts_vec,
                reproduction_number_samples=reproduction_number_samples,
                diverging=fit.inference_data.sample_stats["diverging"].values,
                max_r_hat=max_r_hat,
                min_bulk_effective_sample_size=min_bulk_effective_sample_size,
                min_tail_effective_sample_size=min_tail_effective_sample_size,
                n_divergences=n_divergences,
            )
            pytest.fail(
                f"{model.timing} replicate {replicate} failed convergence. "
                f"Evidence at {evidence_path}.\n{diagnostics}"
            )

        generating_reproduction_number_samples[replicate] = (
            period_reproduction_number_vec
        )
        onset_counts_mat[replicate] = onset_counts_vec
        assert reproduction_number_samples.shape[2] == n_periods
        for period, value in enumerate(period_reproduction_number_vec):
            ranks_mat[replicate, period] = _posterior_rank(
                value=value,
                samples=reproduction_number_samples[:, :, period],
                rng=rank_rng,
            )

    summary = (
        f"{model.timing}: "
        f"max R-hat={diagnostics_mat[:, 0].max():.6g}, "
        f"min bulk ESS={diagnostics_mat[:, 1].min():.6g}, "
        f"min tail ESS={diagnostics_mat[:, 2].min():.6g}, "
        f"divergences={int(diagnostics_mat[:, 3].sum())}, "
        f"no later onsets={int(np.count_nonzero(~onset_counts_mat[:, 1:].any(axis=1)))}, "
        f"last day zero={np.count_nonzero(onset_counts_mat[:, -1] == 0)}"
    )
    print(summary)
    failures = []
    for period in range(n_periods):
        rank_counts_vec = np.bincount(ranks_mat[:, period], minlength=N_CHAINS + 1)
        statistic, probability = chisquare(rank_counts_vec)
        result = (
            f"{model.timing} period {period}: rank counts {rank_counts_vec.tolist()}, "
            f"chi-square={statistic:.6g}, p={probability:.6g}"
        )
        print(result)
        if probability < RANK_THRESHOLD:
            failures.append(result)

    if failures:
        evidence_path = tmp_path / "rank-failure.npz"
        np.savez(
            evidence_path,
            seed=seed,
            ranks_mat=ranks_mat,
            generating_reproduction_number_samples=generating_reproduction_number_samples,
            onset_counts_mat=onset_counts_mat,
            diagnostics_mat=diagnostics_mat,
        )
        pytest.fail(
            "\n".join([summary, *failures])
            + f"\nRank threshold {RANK_THRESHOLD}. Evidence at {evidence_path}."
        )


def _posterior_rank(
    *, value: float, samples: NDArray[np.float64], rng: Generator
) -> int:
    # One uniformly selected draw per chain avoids within-chain dependence.
    n_chains, n_draws = samples.shape
    assert n_chains == N_CHAINS
    selected_vec = samples[np.arange(n_chains), rng.integers(n_draws, size=n_chains)]
    n_below = np.count_nonzero(selected_vec < value)
    n_equal = np.count_nonzero(selected_vec == value)
    return int(n_below + rng.integers(n_equal + 1))
