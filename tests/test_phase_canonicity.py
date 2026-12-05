from dataclasses import replace
from pathlib import Path

import mne
import numpy as np
import pandas as pd
import pytest

from articulo_fase_hilbert_eeg import phase_canonicity as pc

SFREQ = 128.0


@pytest.fixture(scope="module")
def config() -> pc.CanonicityConfig:
    cfg = pc.load_config(Path("configs") / "phase_canonicity.yaml")
    return replace(cfg, n_surrogates=9, n_jobs=1)


def test_gaussianize_gives_standard_normal_marginal():
    x = np.random.default_rng(0).exponential(size=20_000)
    g = pc.gaussianize(x)
    assert abs(g.mean()) < 0.02 and abs(g.std() - 1) < 0.02
    assert np.array_equal(np.argsort(g), np.argsort(x))


def test_ft_surrogate_preserves_amplitude_spectrum():
    rng = np.random.default_rng(1)
    x = rng.standard_normal(4096)
    s = pc.ft_surrogate(x, rng)
    np.testing.assert_allclose(
        np.abs(np.fft.rfft(s)), np.abs(np.fft.rfft(x)), atol=1e-8
    )


def test_rice_prediction_matches_filtered_noise():
    # Rice (1948): P(f_inst < 0) del ruido gaussiano filtrado depende solo del espectro.
    x = np.random.default_rng(2).standard_normal(int(SFREQ * 1200))
    xf = pc.bandpass(x, (1.0, 4.0), SFREQ, order=4)
    observed = np.mean(pc.canonicity_series(xf, SFREQ, trim=int(SFREQ))["if_hz"] < 0)
    assert observed == pytest.approx(
        pc.rice_negative_if_probability(xf, SFREQ), rel=0.15
    )


def test_noise_channel_sits_at_chance_against_its_own_null(config):
    # Calibración: sin estructura no lineal, el dato es un sustituto más.
    x = np.random.default_rng(3).standard_normal(int(SFREQ * 120))
    task = pc.ChannelTask((x,), SFREQ, np.random.SeedSequence(4), config)
    rows = pc.analyze_channel(task)
    for row in rows:
        assert row["frac_ratio_a"] < 0.25
        assert 0.0 <= row["control"] <= 0.25


def test_oscillation_beats_aperiodic_null_only_in_its_band(config):
    rng = np.random.default_rng(5)
    n = int(SFREQ * 120)
    t = np.arange(n) / SFREQ
    envelope = 1 + 0.3 * np.sin(2 * np.pi * 0.1 * t)
    alpha = envelope * np.sin(
        2 * np.pi * 10 * t + 0.5 * np.cumsum(rng.standard_normal(n)) / SFREQ
    )
    background = np.cumsum(rng.standard_normal(n))
    background -= np.convolve(background, np.ones(256) / 256, mode="same")
    x = 3 * alpha / alpha.std() + background / background.std()
    rows = {
        r["band"]: r
        for r in pc.analyze_channel(
            pc.ChannelTask((x,), SFREQ, np.random.SeedSequence(6), config)
        )
    }
    assert rows["alpha"]["frac_ratio_b"] > 0.5
    assert rows["alpha"]["alpha_height"] > 0
    assert rows["alpha"]["peak_height"] > 0
    assert rows["delta"]["peak_height"] == 0
    assert 0 < rows["alpha"]["fit_r2"] <= 1


def test_config_rejects_inverted_band(config):
    with pytest.raises(ValueError, match="Banda"):
        replace(config, bands={"bad": (10.0, 8.0)})


def test_bandpass_rejects_band_beyond_nyquist():
    with pytest.raises(ValueError, match="Nyquist"):
        pc.bandpass(np.zeros(1024), (30.0, 70.0), SFREQ, order=4)


def test_window_statistics_rejects_short_series():
    series = {"ratio": np.ones(10), "error": np.zeros(10)}
    with pytest.raises(ValueError, match="ventana"):
        pc.window_statistics(series, window=20, step=5)


def _raw_with_annotations(n_seconds, annotations):
    data = np.random.default_rng(7).standard_normal((1, int(SFREQ * n_seconds)))
    raw = mne.io.RawArray(data, mne.create_info(["Oz"], SFREQ, "eeg"), verbose="error")
    onsets, durations, descriptions = zip(*annotations, strict=True)
    raw.set_annotations(mne.Annotations(onsets, durations, descriptions))
    return raw


def test_contiguous_segments_split_at_boundaries_and_skip_bad_spans():
    raw = _raw_with_annotations(
        60,
        [(20.0, 0.0, "boundary"), (40.0, 5.0, "BAD_muscle"), (58.0, 0.0, "boundary")],
    )
    segments = pc.contiguous_segments(raw, min_samples=int(4 * SFREQ))
    spans = [(s.start / SFREQ, s.stop / SFREQ) for s in segments]
    # el tramo final de 2 s es más corto que el mínimo y se descarta
    assert spans == [(0.0, 20.0), (20.0, 40.0), (45.0, 58.0)]


def test_task_markers_do_not_cut_the_signal():
    raw = _raw_with_annotations(30, [(10.0, 0.0, "4"), (20.0, 0.0, "32766")])
    assert len(pc.contiguous_segments(raw, min_samples=int(4 * SFREQ))) == 1


def test_step_at_a_boundary_does_not_leak_into_metrics(config):
    # Un salto de 50 DE pegado en un corte: si el filtro lo cruzara, el cociente
    # de banda angosta caería alrededor del salto en las ventanas reales.
    rng = np.random.default_rng(8)
    left = rng.standard_normal(int(SFREQ * 60))
    right = rng.standard_normal(int(SFREQ * 60)) + 50.0
    split = pc.analyze_channel(
        pc.ChannelTask((left, right), SFREQ, np.random.SeedSequence(9), config)
    )
    for row in split:
        assert row["frac_ratio_a"] < 0.25
        assert row["n_windows"] == 2 * (60 - 2 - 2 + 1)


def test_boundary_duration_is_removed_data_not_an_excluded_span():
    # EEGLAB guarda en la duración del boundary los datos quitados; no se excluyen.
    raw = _raw_with_annotations(
        120,
        [(30.0, 45.0, "boundary"), (60.0, 12.0, "boundary"), (90.0, 30.0, "boundary")],
    )
    segments = pc.contiguous_segments(raw, min_samples=int(4 * SFREQ))
    spans = [(s.start / SFREQ, s.stop / SFREQ) for s in segments]
    assert spans == [(0.0, 30.0), (30.0, 60.0), (60.0, 90.0), (90.0, 120.0)]


def test_zero_boundary_durations_keeps_bad_spans():
    raw = _raw_with_annotations(60, [(20.0, 15.0, "boundary"), (40.0, 5.0, "BAD_x")])
    pc.zero_boundary_durations(raw)
    assert list(raw.annotations.duration) == [0.0, 5.0]


def test_peak_height_picks_the_band_and_ignores_others():
    fit = pc.AperiodicFit(
        offset=0.0,
        exponent=1.0,
        f_floor=1.0,
        alpha_height=1.2,
        peaks=np.array([[10.0, 1.2, 2.0], [20.0, 0.4, 3.0], [22.0, 0.7, 2.0]]),
    )
    assert fit.peak_height((8.0, 13.0)) == 1.2
    assert fit.peak_height((13.0, 30.0)) == 0.7
    assert fit.peak_height((1.0, 4.0)) == 0.0


def test_holm_matches_hand_computation():
    adjusted = pc.holm(np.array([0.01, 0.04, 0.03, 0.20]))
    np.testing.assert_allclose(adjusted, [0.04, 0.09, 0.09, 0.20])


def test_rank_biserial_extremes_and_zeros():
    assert pc.rank_biserial(np.array([1.0, 2.0, 3.0])) == 1.0
    assert pc.rank_biserial(np.array([-1.0, -2.0, 0.0])) == -1.0
    assert pc.rank_biserial(np.zeros(4)) == 0.0


def _fake_metrics(rng, n_subjects=30, effect=0.0):
    rows = []
    for s in range(n_subjects):
        for acq, shift in (("eo", 0.0), ("ec", effect)):
            for ch in ("Oz", "O1", "O2", "Pz"):
                peak = rng.uniform(0, 1.5)
                rows.append(
                    {
                        "subject": f"{s:03d}",
                        "acquisition": acq,
                        "band": "alpha",
                        "channel": ch,
                        "frac_ratio_a": pc.CHANCE + rng.normal(0, 0.01),
                        "frac_ratio_b": pc.CHANCE + shift + 0.1 * peak,
                        "peak_height": peak,
                        "fit_r2": rng.uniform(0.9, 1.0),
                        "aperiodic_exponent": 1.4,
                        "control": pc.CHANCE,
                        "p_negative_if": 0.003,
                        "p_negative_if_rice": 0.003,
                    }
                )
    return pd.DataFrame(rows)


def test_subject_summary_tolerates_missing_channels():
    metrics = _fake_metrics(np.random.default_rng(10), n_subjects=3)
    metrics = metrics.drop(index=metrics.index[0])
    summary = pc.subject_summary(metrics)
    assert len(summary) == 6
    assert sorted(summary["n_channels"].unique()) == [3, 4]


def test_group_statistics_detect_effects_and_respect_chance():
    stats = pc.group_statistics(_fake_metrics(np.random.default_rng(11), effect=0.1))
    chance = stats.query("analysis == 'chance' and null == 'a'")
    assert (chance["p_holm"] > 0.05).all()
    beyond = stats.query("analysis == 'chance' and null == 'b'")
    assert (beyond["p_holm"] < 0.001).all()
    condition = stats.query("analysis == 'ec_vs_eo' and null == 'b'").iloc[0]
    assert condition["median"] == pytest.approx(0.1, abs=0.02)
    rho = stats.query("analysis == 'rho_peak_height'")
    assert (rho["median"] > 0.9).all()


def test_peak_free_null_removes_peaks_and_keeps_preprocessing_rolloff():
    # PSD medida: fondo 1/f atenuado bajo 1 Hz por un pasa-altas, con pico en 10 Hz.
    freqs = np.linspace(0, 64, 257)
    background = 1.0 / np.maximum(freqs, 1.0)
    rolloff = np.where(freqs < 1.0, 0.01, 1.0)
    peak = 1 + 9 * np.exp(-0.5 * ((freqs - 10) / 1.0) ** 2)
    common = {"offset": 0.0, "exponent": 1.0, "f_floor": 1.0, "alpha_height": 1.0}
    fit = pc.AperiodicFit(
        **common, psd_freqs=freqs, psd=background * rolloff * peak, null_b="peak_free"
    )
    grid = np.fft.rfftfreq(256, 1 / 128)
    power = fit.amplitude(256, 128.0) ** 2
    at = {f: power[np.argmin(np.abs(grid - f))] for f in (0.5, 10.0, 20.0)}
    assert at[0.5] == pytest.approx(0.01 * 1.0, rel=0.05)  # conserva el pasa-altas
    assert at[10.0] == pytest.approx(1 / 10.0, rel=0.05)  # quita el pico
    assert at[20.0] == pytest.approx(1 / 20.0, rel=0.05)
    legacy = pc.AperiodicFit(
        **common, psd_freqs=freqs, psd=background * rolloff, null_b="aperiodic"
    )
    assert legacy.amplitude(256, 128.0)[2] ** 2 == pytest.approx(1.0, rel=0.05)


def _write_metadata(tmp_path, n_subjects):
    rows = ["ID,Age,DRUG_0=negative_1=Positive"]
    for s in range(n_subjects):
        age = "20-25" if s % 2 == 0 else "65-70"
        rows.append(f"sub-{s:03d},{age},{1 if s == 1 else 0}")
    path = tmp_path / "meta.csv"
    path.write_text("\n".join(rows), encoding="utf-8")
    return path


def test_load_metadata_assigns_age_groups_and_drugs(tmp_path):
    meta = pc.load_metadata(_write_metadata(tmp_path, 4), old_from_age=55)
    assert list(meta["subject"]) == ["000", "001", "002", "003"]
    assert list(meta["age_group"]) == ["joven", "mayor", "joven", "mayor"]
    assert list(meta["drug_positive"]) == [False, True, False, False]


def test_age_statistics_detect_group_difference(tmp_path):
    rng = np.random.default_rng(12)
    metrics = _fake_metrics(rng, n_subjects=40)
    metrics["aperiodic_exponent"] = 1.4
    old = metrics["subject"].astype(int) % 2 == 1
    metrics.loc[old, "aperiodic_exponent"] = 1.1
    metrics.loc[old, "frac_ratio_b"] += 0.05
    meta = pc.load_metadata(_write_metadata(tmp_path, 40), old_from_age=55)
    stats = pc.age_statistics(pc.subject_summary(metrics), meta, seed=0)
    exp = stats.query("analysis == 'age_aperiodic_exponent' and subset == 'all'")
    assert (exp["effect_size"] == -1.0).all()
    assert (exp["p_holm"] < 0.001).all()
    beyond = stats.query("analysis == 'age_beyond_peak'")
    assert beyond["statistic"].to_numpy() == pytest.approx(0.05, abs=0.01)
    assert set(stats["subset"].dropna()) == {"all", "no_drugs"}


def test_j_index_is_zero_for_constant_deviation_angle():
    theta = 0.3
    steps = 0.1 * np.exp(1j * theta * np.arange(50))
    walk = np.concatenate([[0], np.cumsum(steps)])
    assert pc.j_index(walk.real, walk.imag) == pytest.approx(0.0, abs=1e-10)


@pytest.fixture(scope="module")
def j_config(config):
    fourier = {
        "window_s": 10.0,
        "step_s": 5.0,
        "lag_samples": 1,
        "n_walks": 100,
        "n_repeats": 60,
        "envelope_s": 1.0,
    }
    return replace(config, fourier=fourier, bands={"alpha": (8.0, 13.0)})


@pytest.fixture(scope="module")
def j_thresholds(j_config):
    length = int(j_config.fourier["window_s"] * SFREQ)
    return pc.j_thresholds(
        length, SFREQ, j_config.bands, j_config.fourier, np.random.default_rng(13)
    )


def test_univariate_curve_is_stricter_than_universal(j_thresholds):
    alpha = j_thresholds["alpha"]
    assert alpha["univariate"] < alpha["universal"]
    assert alpha["n_bins"] == 50


def test_j_on_noise_sits_near_one_percent(j_config, j_thresholds):
    rng = np.random.default_rng(14)
    fractions = [
        pc.analyze_channel_fourier(
            pc.FourierTask(
                (rng.standard_normal(int(SFREQ * 120)),), SFREQ, j_thresholds, j_config
            )
        )[0]["j_frac_sig"]
        for _ in range(20)
    ]
    assert np.mean(fractions) < 0.04


def _rossler_x(n_samples, dt):
    from scipy.integrate import solve_ivp

    def flow(_, v):
        x, y, z = v
        return [-y - z, x + 0.2 * y, 0.2 + z * (x - 18.0)]

    t = np.arange(n_samples + 500) * dt
    sol = solve_ivp(flow, (0, t[-1]), [1.0, 1.0, 1.0], t_eval=t, rtol=1e-8, atol=1e-10)
    return sol.y[0][500:]


def test_j_separates_rossler_from_its_ft_surrogate(j_config, j_thresholds):
    # dt elegido para que el pico del Rössler caiga cerca de 10 Hz a 128 Hz.
    x = _rossler_x(int(SFREQ * 120), dt=0.47)
    row = pc.analyze_channel_fourier(
        pc.FourierTask((x,), SFREQ, j_thresholds, j_config, np.random.SeedSequence(16))
    )[0]
    assert row["j_median"] < row["j_median_surrogate"] - 0.1


def _bursty_noise(rng, n):
    from scipy.signal import butter, sosfiltfilt

    t = np.arange(n) / SFREQ
    background = np.cumsum(rng.standard_normal(n))
    background -= np.convolve(background, np.ones(64) / 64, mode="same")
    alpha = pc.bandpass(rng.standard_normal(n), (8.0, 13.0), SFREQ, order=4)
    gate = (np.sin(2 * np.pi * t / rng.uniform(2, 5) + rng.uniform(0, 6)) > 0.3) * 1.0
    gate = sosfiltfilt(butter(2, 1.0, fs=SFREQ, output="sos"), gate)
    return background / background.std() + 4 * gate * alpha / alpha.std()


def test_envelope_surrogate_explains_bursts_of_linear_noise(j_config, j_thresholds):
    # Ruido lineal con ráfagas: supera al sustituto FT, pero no al de envolvente.
    rng = np.random.default_rng(17)
    rows = [
        pc.analyze_channel_fourier(
            pc.FourierTask(
                (_bursty_noise(rng, int(SFREQ * 120)),),
                SFREQ,
                j_thresholds,
                j_config,
                np.random.SeedSequence(k),
            )
        )[0]
        for k in range(30)
    ]
    data = np.mean([r["j_frac_sig"] for r in rows])
    ft = np.mean([r["j_frac_sig_surrogate"] for r in rows])
    envelope = np.mean([r["j_frac_sig_envelope"] for r in rows])
    assert data > 2 * ft
    assert envelope > 0.5 * data


def test_envelope_surrogate_keeps_the_slow_band_envelope():
    from scipy.signal import hilbert

    rng = np.random.default_rng(18)
    config = replace(pc.load_config(), fourier={"envelope_s": 1.0})
    x = _bursty_noise(rng, int(SFREQ * 120))
    s = pc.envelope_surrogate(x, (8.0, 13.0), SFREQ, config, rng)

    def env(v):
        b = pc.bandpass(v, (8.0, 13.0), SFREQ, order=4)
        return np.convolve(np.abs(hilbert(b)), np.ones(256) / 256, mode="valid")

    assert np.corrcoef(env(x), env(s))[0, 1] > 0.8
    np.testing.assert_allclose(
        np.abs(np.fft.rfft(s))[1:200].mean(),
        np.abs(np.fft.rfft(x - x.mean()))[1:200].mean(),
        rtol=0.2,
    )
