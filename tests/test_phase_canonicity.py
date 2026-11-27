from dataclasses import replace
from pathlib import Path

import numpy as np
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
    task = pc.ChannelTask(x, SFREQ, np.random.SeedSequence(4), config)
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
            pc.ChannelTask(x, SFREQ, np.random.SeedSequence(6), config)
        )
    }
    assert rows["alpha"]["frac_ratio_b"] > 0.5
    assert rows["alpha"]["alpha_height"] > 0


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
