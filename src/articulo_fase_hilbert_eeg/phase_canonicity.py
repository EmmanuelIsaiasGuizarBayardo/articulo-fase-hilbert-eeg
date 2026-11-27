"""Canonicidad de la fase de Hilbert del EEG filtrado, calibrada contra modelos nulos.

La fase de la señal analítica solo es interpretable si el par amplitud-fase es
canónico: teorema de Bedrosian, condición de Nuttall y banda angosta,
``|φ'| ≫ |A'/A|`` (Chavez et al., 2006, ec. 2–4). Este módulo mide en qué fracción
de ventanas el EEG cumple el criterio de banda angosta mejor que dos modelos nulos:

- **Nulo A**, sustitutos FT de la serie gaussianizada (Räth et al., 2012): mismo
  espectro, incluido el pico. Mide canonicidad más allá del espectro.
- **Nulo B**, ruido gaussiano con solo la componente aperiódica de *specparam*
  (Donoghue et al., 2020). Mide si la oscilación supera al fondo filtrado.

La probabilidad de frecuencia instantánea negativa del ruido gaussiano filtrado se
compara con su forma cerrada (Rice, 1948, ec. 5.9 con potencia de seno nula).

Uso, desde la raíz del proyecto::

    uv run python -m articulo_fase_hilbert_eeg.phase_canonicity ingest ...
    uv run python -m articulo_fase_hilbert_eeg.phase_canonicity run
    uv run python -m articulo_fase_hilbert_eeg.phase_canonicity figures

References
----------
Chavez, M., Besserve, M., Adam, C., & Martinerie, J. (2006). Towards a proper
estimation of phase synchronization from time series. *Journal of Neuroscience
Methods, 154*, 149–160.
Donoghue, T., et al. (2020). Parameterizing neural power spectra into periodic and
aperiodic components. *Nature Neuroscience, 23*, 1655–1665.
Räth, C., Gliozzi, M., Papadakis, I. E., & Brinkmann, W. (2012). Revisiting
algorithms for generating surrogate time series. *Physical Review Letters, 109*,
144101.
Rice, S. O. (1948). Statistical properties of a sine wave plus random noise. *Bell
System Technical Journal, 27*, 109–157.
"""

from __future__ import annotations

import argparse
import re
import warnings
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from typing import Any

import matplotlib
import mne
import numpy as np
import pandas as pd
import yaml
from numpy.typing import NDArray
from scipy.signal import butter, hilbert, sosfiltfilt, welch
from scipy.stats import norm, rankdata

from articulo_fase_hilbert_eeg.reproducibility import get_run_context, set_seed

CHANCE = 0.05  # fracción esperada de ventanas sobre el percentil 95 de un nulo
NULL_PERCENTILE = 95.0
EPS = 1e-12  # evita dividir entre cero cuando A'/A se anula
MONTAGE = "standard_1005"
MNE_HEAD_RADIUS_M = 0.095  # radio de esfera por omisión de MNE
SPHERE_FIT = 0.97  # deja el anillo inferior justo dentro del contorno
DEFAULT_CONFIG = Path("configs") / "phase_canonicity.yaml"
FloatArray = NDArray[np.floating]


# ── Configuración ────────────────────────────────────────────────────────────


@dataclass(frozen=True)
class CanonicityConfig:
    """Parámetros de una corrida, leídos de ``configs/phase_canonicity.yaml``.

    Attributes
    ----------
    seed : int
        Semilla global; cada canal recibe una subsemilla con ``SeedSequence``.
    bids_root, results_dir : Path
        Raíz BIDS de lectura y carpeta de resultados.
    task : str
        Tarea BIDS de reposo.
    acquisitions : list of str
        Valores de la entidad ``acq`` (p. ej., ``eo`` y ``ec``).
    bands : dict of str to tuple of float
        Bandas en Hz, ``(bajo, alto)``.
    filter_order : int
        Orden del Butterworth de fase cero.
    window_s, step_s, trim_s : float
        Ventana, paso y transitorio descartado, en segundos.
    n_surrogates, n_jobs : int
        Sustitutos por canal y nulo; procesos en paralelo.
    specparam : dict
        Parámetros del ajuste aperiódico y del pico alfa.
    canonicity_map : dict
        Canal y rejilla ``f0`` por ancho de banda del mapa tipo Chavez.
    figures : dict
        Estilo de ``figuras-cientificas``.
    """

    seed: int
    bids_root: Path
    results_dir: Path
    task: str
    acquisitions: list[str]
    bands: dict[str, tuple[float, float]]
    filter_order: int
    window_s: float
    step_s: float
    trim_s: float
    n_surrogates: int
    n_jobs: int
    specparam: dict[str, Any] = field(default_factory=dict)
    canonicity_map: dict[str, Any] = field(default_factory=dict)
    figures: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        for name, (low, high) in self.bands.items():
            if not 0 < low < high:
                raise ValueError(
                    f"Banda '{name}' inválida: se requiere 0 < bajo < alto"
                )
        if self.n_surrogates < 2:
            raise ValueError(f"n_surrogates debe ser >= 2, no {self.n_surrogates}")
        if self.step_s <= 0 or self.window_s <= self.step_s / 2:
            raise ValueError("window_s y step_s deben ser positivos y coherentes")


def load_config(path: Path = DEFAULT_CONFIG) -> CanonicityConfig:
    """Lee y valida la configuración YAML.

    Parameters
    ----------
    path : Path
        Ruta al archivo YAML, relativa a la raíz del proyecto.

    Returns
    -------
    CanonicityConfig
        Configuración validada.
    """
    raw = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    raw["bids_root"] = Path(raw["bids_root"])
    raw["results_dir"] = Path(raw["results_dir"])
    raw["bands"] = {k: (float(v[0]), float(v[1])) for k, v in raw["bands"].items()}
    return CanonicityConfig(**raw)


# ── Señal: transformaciones y criterios ──────────────────────────────────────


def gaussianize(x: FloatArray) -> FloatArray:
    """Remapea por rangos a N(0, 1), conservando el orden temporal.

    Elimina no linealidades estáticas antes de generar sustitutos FT, que de otro
    modo heredan correlaciones de fase de Fourier (Räth et al., 2012).

    Parameters
    ----------
    x : ndarray of shape (n_times,)
        Serie de entrada.

    Returns
    -------
    ndarray of shape (n_times,)
        Serie con marginal gaussiana estándar.
    """
    return norm.ppf((rankdata(x) - 0.5) / x.size)


def ft_surrogate(x: FloatArray, rng: np.random.Generator) -> FloatArray:
    """Sustituto FT: conserva ``|X(f)|`` y aleatoriza las fases de Fourier.

    Parameters
    ----------
    x : ndarray of shape (n_times,)
        Serie, idealmente ya gaussianizada.
    rng : numpy.random.Generator
        Generador aleatorio.

    Returns
    -------
    ndarray of shape (n_times,)
        Realización de un proceso gaussiano lineal con el mismo espectro.
    """
    spectrum = np.fft.rfft(x)
    phases = rng.uniform(0.0, 2.0 * np.pi, spectrum.size)
    phases[0] = 0.0
    if x.size % 2 == 0:
        phases[-1] = 0.0  # la componente de Nyquist es real
    return np.fft.irfft(np.abs(spectrum) * np.exp(1j * phases), x.size)


def colored_noise(
    amplitude: FloatArray, n_times: int, rng: np.random.Generator
) -> FloatArray:
    """Ruido gaussiano con una amplitud espectral dada (nulo B).

    Parameters
    ----------
    amplitude : ndarray of shape (n_times // 2 + 1,)
        Raíz de la PSD en las frecuencias de ``np.fft.rfftfreq(n_times)``.
    n_times : int
        Muestras de la serie.
    rng : numpy.random.Generator
        Generador aleatorio.

    Returns
    -------
    ndarray of shape (n_times,)
        Serie gaussiana estacionaria.
    """
    coeffs = rng.standard_normal(amplitude.size) + 1j * rng.standard_normal(
        amplitude.size
    )
    coeffs *= amplitude
    coeffs[0] = 0.0
    return np.fft.irfft(coeffs, n_times)


def bandpass(
    x: FloatArray, band: tuple[float, float], sfreq: float, order: int
) -> FloatArray:
    """Butterworth de fase cero, en el dominio del tiempo.

    Filtrar en el tiempo no induce sincronización espuria, a diferencia de un
    filtro de Fourier con pocas componentes (Rios-Herrera et al., 2016).

    Parameters
    ----------
    x : ndarray of shape (n_times,)
        Serie de entrada.
    band : tuple of float
        Frecuencias de corte ``(bajo, alto)`` en Hz.
    sfreq : float
        Frecuencia de muestreo en Hz.
    order : int
        Orden del prototipo; ``filtfilt`` lo duplica en efecto.

    Returns
    -------
    ndarray of shape (n_times,)
        Serie filtrada.
    """
    if band[1] >= sfreq / 2:
        raise ValueError(f"El corte alto {band[1]} Hz alcanza Nyquist ({sfreq / 2} Hz)")
    sos = butter(order, band, btype="band", fs=sfreq, output="sos")
    return sosfiltfilt(sos, x)


def canonicity_series(xf: FloatArray, sfreq: float, trim: int) -> dict[str, FloatArray]:
    """Series instantáneas de los criterios de Chavez et al. (2006).

    Parameters
    ----------
    xf : ndarray of shape (n_times,)
        Señal ya filtrada.
    sfreq : float
        Frecuencia de muestreo en Hz.
    trim : int
        Muestras descartadas en cada borde (transitorios de filtro y de Hilbert).

    Returns
    -------
    dict of str to ndarray
        ``ratio`` = ``|φ'| / |A'/A|`` (ec. 4), ``error`` = ``H[cos φ] − sin φ``
        (ec. 3) e ``if_hz`` = ``φ' / 2π``.
    """
    analytic = hilbert(xf)
    phase = np.unwrap(np.angle(analytic))
    dphase = np.gradient(phase) * sfreq
    dlog_amp = np.gradient(np.log(np.abs(analytic) + EPS)) * sfreq
    error = np.imag(hilbert(np.cos(phase))) - np.sin(phase)
    keep = slice(trim, -trim)
    return {
        "ratio": (np.abs(dphase) / (np.abs(dlog_amp) + EPS))[keep],
        "error": error[keep],
        "if_hz": (dphase / (2.0 * np.pi))[keep],
    }


def window_statistics(
    series: dict[str, FloatArray], window: int, step: int
) -> FloatArray:
    """Estadísticos por ventana: log10 de la mediana del cociente y DE del error.

    La mediana sustituye al promedio de Chavez et al. (2006), que tiene colas pesadas
    porque el cociente diverge cuando ``A'/A`` se anula.

    Parameters
    ----------
    series : dict of str to ndarray
        Salida de :func:`canonicity_series`.
    window, step : int
        Ventana y paso en muestras.

    Returns
    -------
    ndarray of shape (n_windows, 2)
        Columnas ``log10(mediana del cociente)`` y ``DE del error``.
    """
    n_times = series["ratio"].size
    if n_times < window:
        raise ValueError(
            f"La serie ({n_times} muestras) es más corta que la ventana ({window})"
        )
    starts = range(0, n_times - window + 1, step)
    return np.array(
        [
            (
                np.log10(np.median(series["ratio"][s : s + window])),
                np.std(series["error"][s : s + window]),
            )
            for s in starts
        ]
    )


def rice_negative_if_probability(xf: FloatArray, sfreq: float) -> float:
    """Predicción de Rice (1948) para ``P(f_inst < 0)`` del ruido gaussiano filtrado.

    ``P = ½ (1 − m / √(m² + b²))``, con ``m`` y ``b`` la media y la desviación
    estándar del espectro de la señal filtrada.

    Parameters
    ----------
    xf : ndarray of shape (n_times,)
        Señal ya filtrada.
    sfreq : float
        Frecuencia de muestreo en Hz.

    Returns
    -------
    float
        Probabilidad predicha.
    """
    freqs = np.fft.rfftfreq(xf.size, 1.0 / sfreq)
    power = np.abs(np.fft.rfft(xf)) ** 2
    power /= power.sum()
    mean = float((freqs * power).sum())
    spread = float(np.sqrt(((freqs - mean) ** 2 * power).sum()))
    return 0.5 * (1.0 - mean / np.hypot(mean, spread))


# ── Modelos nulos ────────────────────────────────────────────────────────────


@dataclass(frozen=True)
class AperiodicFit:
    """Componente aperiódica y pico alfa de un canal.

    Attributes
    ----------
    amplitude : ndarray
        Raíz de la PSD aperiódica en ``np.fft.rfftfreq(n_times, 1/sfreq)``.
    alpha_height : float
        Altura del pico alfa sobre el fondo (log10 potencia); 0 si no hay pico.
    """

    amplitude: FloatArray
    alpha_height: float


def fit_aperiodic(x: FloatArray, sfreq: float, params: dict[str, Any]) -> AperiodicFit:
    """Ajusta *specparam* en modo ``fixed`` y extrae el fondo y el pico alfa.

    Parameters
    ----------
    x : ndarray of shape (n_times,)
        Serie del canal.
    sfreq : float
        Frecuencia de muestreo en Hz.
    params : dict
        ``freq_range``, ``peak_width_limits``, ``max_n_peaks`` y ``alpha_range``.

    Returns
    -------
    AperiodicFit
        Amplitud aperiódica y altura del pico alfa.
    """
    from specparam import SpectralModel  # importación diferida: carga lenta

    freqs, psd = welch(x, sfreq, nperseg=int(4 * sfreq))
    model = SpectralModel(
        peak_width_limits=params["peak_width_limits"],
        max_n_peaks=params["max_n_peaks"],
        aperiodic_mode="fixed",
        verbose=False,
    )
    model.fit(freqs, psd, params["freq_range"])
    offset, exponent = model.get_params("aperiodic")
    grid = np.fft.rfftfreq(x.size, 1.0 / sfreq)
    amplitude = np.sqrt(
        10.0**offset / np.maximum(grid, params["freq_range"][0]) ** exponent
    )
    peaks = np.atleast_2d(model.get_params("peak"))
    low, high = params["alpha_range"]
    in_alpha = (
        peaks[(peaks[:, 0] >= low) & (peaks[:, 0] <= high)] if peaks.size else peaks
    )
    height = float(in_alpha[:, 1].max()) if in_alpha.size else 0.0
    return AperiodicFit(amplitude=amplitude, alpha_height=height)


def _exceedance(
    real: FloatArray, null_windows: list[FloatArray]
) -> tuple[float, float]:
    """Fracción de ventanas reales más canónicas que el percentil del nulo."""
    pooled = np.concatenate(null_windows)
    ratio_thr = np.percentile(pooled[:, 0], NULL_PERCENTILE)
    error_thr = np.percentile(pooled[:, 1], 100.0 - NULL_PERCENTILE)
    return float(np.mean(real[:, 0] > ratio_thr)), float(
        np.mean(real[:, 1] < error_thr)
    )


# ── Análisis por canal y por registro ────────────────────────────────────────


@dataclass(frozen=True)
class ChannelTask:
    """Unidad de trabajo paralela: un canal con su contexto.

    Attributes
    ----------
    x : ndarray
        Serie del canal.
    sfreq : float
        Frecuencia de muestreo en Hz.
    seed : numpy.random.SeedSequence
        Subsemilla independiente del canal.
    config : CanonicityConfig
        Parámetros de la corrida.
    """

    x: FloatArray
    sfreq: float
    seed: np.random.SeedSequence
    config: CanonicityConfig


def analyze_channel(task: ChannelTask) -> list[dict[str, float | str]]:
    """Mide la canonicidad de un canal en todas las bandas, contra ambos nulos.

    Parameters
    ----------
    task : ChannelTask
        Canal, frecuencia de muestreo, subsemilla y configuración.

    Returns
    -------
    list of dict
        Una fila por banda con ``frac_ratio_{a,b}``, ``frac_error_{a,b}``,
        ``control`` (un sustituto como dato: debe rondar 5 %), ``p_negative_if``,
        ``p_negative_if_rice`` y ``alpha_height``.
    """
    cfg, sfreq = task.config, task.sfreq
    rng = np.random.default_rng(task.seed)
    window, step = int(cfg.window_s * sfreq), int(cfg.step_s * sfreq)
    trim = int(cfg.trim_s * sfreq)
    gauss = gaussianize(task.x)
    fit = fit_aperiodic(task.x, sfreq, cfg.specparam)
    nulls = {
        "a": [ft_surrogate(gauss, rng) for _ in range(cfg.n_surrogates)],
        "b": [
            colored_noise(fit.amplitude, gauss.size, rng)
            for _ in range(cfg.n_surrogates)
        ],
    }
    rows = []
    for band_name, band in cfg.bands.items():
        filtered = bandpass(gauss, band, sfreq, cfg.filter_order)
        series = canonicity_series(filtered, sfreq, trim)
        real = window_statistics(series, window, step)
        row: dict[str, float | str] = {
            "band": band_name,
            "alpha_height": fit.alpha_height,
            "p_negative_if": float(np.mean(series["if_hz"] < 0)),
            "p_negative_if_rice": rice_negative_if_probability(filtered, sfreq),
        }
        for tag, surrogates in nulls.items():
            windows = [
                window_statistics(
                    canonicity_series(
                        bandpass(s, band, sfreq, cfg.filter_order), sfreq, trim
                    ),
                    window,
                    step,
                )
                for s in surrogates
            ]
            row[f"frac_ratio_{tag}"], row[f"frac_error_{tag}"] = _exceedance(
                real, windows
            )
            if tag == "a":
                row["control"] = _exceedance(windows[0], windows[1:])[0]
        rows.append(row)
    return rows


def _standardize_channel_names(raw: mne.io.BaseRaw) -> None:
    """Renombra canales al montaje estándar (``Fp1.`` → ``Fp1``, ``FCZ`` → ``FCz``)."""
    reference = mne.channels.make_standard_montage(MONTAGE).ch_names
    lookup = {name.lower(): name for name in reference}
    mapping = {}
    for name in raw.ch_names:
        clean = re.sub(r"[^0-9A-Za-z]", "", name).lower()
        if clean in lookup and lookup[clean] != name:
            mapping[name] = lookup[clean]
    raw.rename_channels(mapping)


def load_recording(bids_path: Any) -> mne.io.BaseRaw:
    """Lee un registro BIDS, estandariza nombres y aplica referencia promedio.

    Parameters
    ----------
    bids_path : mne_bids.BIDSPath
        Ruta BIDS del registro.

    Returns
    -------
    mne.io.BaseRaw
        Registro con canales EEG, montaje estándar y *notch* en la red eléctrica.
    """
    from mne_bids import read_raw_bids

    raw = read_raw_bids(bids_path, verbose="error").load_data().pick("eeg")
    _standardize_channel_names(raw)
    raw.set_montage(MONTAGE, on_missing="warn")
    raw.set_eeg_reference("average", verbose="error")
    if raw.info["line_freq"]:
        raw.notch_filter(raw.info["line_freq"], verbose="error")
    return raw


def analyze_recording(
    raw: mne.io.BaseRaw, config: CanonicityConfig, seed: np.random.SeedSequence
) -> pd.DataFrame:
    """Analiza todos los canales de un registro en paralelo.

    Parameters
    ----------
    raw : mne.io.BaseRaw
        Registro preprocesado.
    config : CanonicityConfig
        Parámetros de la corrida.
    seed : numpy.random.SeedSequence
        Semilla del registro; se divide en una por canal.

    Returns
    -------
    pandas.DataFrame
        Una fila por canal y banda.
    """
    data, sfreq = raw.get_data(), raw.info["sfreq"]
    tasks = [
        ChannelTask(x, sfreq, child, config)
        for x, child in zip(data, seed.spawn(len(data)), strict=True)
    ]
    with ProcessPoolExecutor(max_workers=config.n_jobs) as pool:
        results = list(pool.map(analyze_channel, tasks))
    frames = [
        pd.DataFrame(rows).assign(channel=name)
        for name, rows in zip(raw.ch_names, results, strict=True)
    ]
    return pd.concat(frames, ignore_index=True)


def canonicity_map(
    x: FloatArray, sfreq: float, config: CanonicityConfig, rng: np.random.Generator
) -> pd.DataFrame:
    """Mapa de canonicidad sobre ``f0`` por ancho de banda, contra el nulo B.

    Versión normalizada de la Fig. 7 de Chavez et al. (2006): cada celda es la
    fracción de ventanas que superan el percentil 95 del fondo aperiódico.

    Parameters
    ----------
    x : ndarray of shape (n_times,)
        Serie de un canal.
    sfreq : float
        Frecuencia de muestreo en Hz.
    config : CanonicityConfig
        Parámetros de la corrida; usa ``canonicity_map``.
    rng : numpy.random.Generator
        Generador aleatorio.

    Returns
    -------
    pandas.DataFrame
        Columnas ``f0``, ``bandwidth`` y ``frac_ratio_b``.
    """
    grid = config.canonicity_map
    window, step = int(config.window_s * sfreq), int(config.step_s * sfreq)
    trim = int(config.trim_s * sfreq)
    gauss = gaussianize(x)
    fit = fit_aperiodic(x, sfreq, config.specparam)
    nulls = [
        colored_noise(fit.amplitude, gauss.size, rng)
        for _ in range(config.n_surrogates)
    ]
    rows = []
    for f0 in np.arange(grid["f0"][0], grid["f0"][1] + 1e-9, grid["f0"][2]):
        for width in np.arange(
            grid["bandwidth"][0], grid["bandwidth"][1] + 1e-9, grid["bandwidth"][2]
        ):
            band = (float(f0), float(f0 + width))
            if band[1] >= 0.45 * sfreq:
                continue
            stats = [
                window_statistics(
                    canonicity_series(
                        bandpass(s, band, sfreq, config.filter_order), sfreq, trim
                    ),
                    window,
                    step,
                )
                for s in [gauss, *nulls]
            ]
            frac = _exceedance(stats[0], stats[1:])[0]
            rows.append(
                {"f0": band[0], "bandwidth": float(width), "frac_ratio_b": frac}
            )
    return pd.DataFrame(rows)


# ── Orquestación ─────────────────────────────────────────────────────────────


def _with_run_context(frame: pd.DataFrame, seed: int) -> pd.DataFrame:
    """Anexa semilla, SHA y estado del árbol al mismo archivo de métricas."""
    ctx = get_run_context(seed=seed)
    if ctx.git_dirty:
        warnings.warn(
            "Árbol de trabajo con cambios: el resultado no es reproducible desde el SHA",
            stacklevel=2,
        )
    return frame.assign(**{f"run_{k}": v for k, v in ctx.as_dict().items()})


def run(config: CanonicityConfig) -> tuple[Path, Path]:
    """Corre el análisis sobre todos los registros BIDS que coinciden.

    Parameters
    ----------
    config : CanonicityConfig
        Parámetros de la corrida.

    Returns
    -------
    tuple of Path
        CSV de métricas por canal y banda, y CSV de los mapas.
    """
    from mne_bids import find_matching_paths

    set_seed(config.seed)
    paths = find_matching_paths(
        config.bids_root,
        tasks=config.task,
        acquisitions=config.acquisitions,
        datatypes="eeg",
        suffixes="eeg",
        extensions=[".edf", ".bdf", ".set", ".vhdr"],
    )
    if not paths:
        raise FileNotFoundError(
            f"Sin registros task-{config.task} en {config.bids_root}"
        )
    seeds = np.random.SeedSequence(config.seed).spawn(len(paths))
    metrics, maps = [], []
    for bids_path, seed in zip(paths, seeds, strict=True):
        raw = load_recording(bids_path)
        ids = {"subject": bids_path.subject, "acquisition": bids_path.acquisition}
        metrics.append(analyze_recording(raw, config, seed).assign(**ids))
        channel = config.canonicity_map["channel"]
        if channel in raw.ch_names:
            x = raw.get_data(picks=channel)[0]
            rng = np.random.default_rng(seed.spawn(1)[0])
            maps.append(canonicity_map(x, raw.info["sfreq"], config, rng).assign(**ids))
        print(f"listo: sub-{ids['subject']} acq-{ids['acquisition']}", flush=True)
    config.results_dir.mkdir(parents=True, exist_ok=True)
    stamp = date.today().isoformat()
    metrics_path = config.results_dir / f"{stamp}_canonicity.csv"
    maps_path = config.results_dir / f"{stamp}_canonicity_map.csv"
    _with_run_context(pd.concat(metrics), config.seed).to_csv(metrics_path, index=False)
    if maps:
        _with_run_context(pd.concat(maps), config.seed).to_csv(maps_path, index=False)
    return metrics_path, maps_path


def ingest(
    source_dir: Path,
    pattern: str,
    acq_map: dict[str, str],
    bids_root: Path,
    task: str,
    line_freq: float,
    subject: str | None = None,
) -> list[Path]:
    """Convierte un dataset ajeno a BIDS-EEG en ``data/raw``, una sola vez.

    Es el único punto que escribe en ``data/raw``; no sobrescribe nada existente.

    Parameters
    ----------
    source_dir : Path
        Carpeta del dataset original.
    pattern : str
        Patrón *glob* con ``{ACQ}``, p. ej. ``sub-*_{ACQ}.set`` o ``S079R{ACQ}.edf``.
    acq_map : dict of str to str
        De ``acq`` BIDS al valor en el nombre original, p. ej. ``{"eo": "EO"}``.
    bids_root : Path
        Raíz BIDS de destino.
    task : str
        Tarea BIDS.
    line_freq : float
        Frecuencia de la red eléctrica del sitio de registro, en Hz.
    subject : str, optional
        Etiqueta fija; si se omite, sale del primer token del nombre de archivo.

    Returns
    -------
    list of Path
        Archivos BIDS escritos.
    """
    from mne_bids import BIDSPath, write_raw_bids

    written = []
    for acq, token in acq_map.items():
        for source in sorted(source_dir.rglob(pattern.replace("{ACQ}", token))):
            label = subject or re.sub(r"^sub-", "", source.stem.split("_")[0])
            raw = mne.io.read_raw(source, preload=False, verbose="error")
            raw.info["line_freq"] = line_freq
            path = BIDSPath(
                subject=re.sub(r"[^0-9A-Za-z]", "", label),
                task=task,
                acquisition=acq,
                datatype="eeg",
                root=bids_root,
            )
            write_raw_bids(raw, path, overwrite=False, verbose="error")
            written.append(path.fpath)
    if not written:
        raise FileNotFoundError(
            f"Ningún archivo coincide con '{pattern}' en {source_dir}"
        )
    return written


# ── Figuras (figuras-cientificas) ────────────────────────────────────────────

ACQ_LABELS = {"eo": "Ojos abiertos", "ec": "Ojos cerrados"}


def _ordered_acquisitions(frame: pd.DataFrame) -> list[str]:
    """Condiciones en el orden de ``ACQ_LABELS`` (ojos abiertos primero)."""
    present = list(dict.fromkeys(frame["acquisition"]))
    return [a for a in ACQ_LABELS if a in present] + [
        a for a in present if a not in ACQ_LABELS
    ]


def _save(fig: Any, path: Path) -> None:
    """Guarda en PDF vectorial, sin ``bbox_inches='tight'``, y la revisión de color."""
    import figuras_cientificas as fc

    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path.with_suffix(".pdf"))
    fc.review_figure(fig).savefig(path.with_name(f"{path.stem}_revision.png"))


def figure_nulls(metrics: pd.DataFrame, path: Path) -> None:
    """Fracción de ventanas sobre cada nulo, por banda y condición (mediana y RIC).

    Parameters
    ----------
    metrics : pandas.DataFrame
        Métricas de :func:`run`.
    path : Path
        Ruta de salida, sin extensión.
    """
    import figuras_cientificas as fc
    import matplotlib.pyplot as plt

    bands = list(dict.fromkeys(metrics["band"]))
    acqs = _ordered_acquisitions(metrics)
    colors = fc.categorical(len(acqs))
    fig, axes = plt.subplots(
        1, 2, sharey=True, figsize=fc.figure_size("double_column", height_mm=65)
    )
    width = 0.8 / len(acqs)
    for ax, (tag, title) in zip(
        axes,
        (("a", "Nulo A: mismo espectro"), ("b", "Nulo B: fondo aperiódico")),
        strict=True,
    ):
        for i, acq in enumerate(acqs):
            per_channel = (
                metrics[metrics["acquisition"] == acq]
                .groupby(["band", "channel"])[f"frac_ratio_{tag}"]
                .median()
            )
            stats = (
                per_channel.groupby(level="band")
                .quantile([0.25, 0.5, 0.75])
                .unstack()
                .reindex(bands)
            )
            x = np.arange(len(bands)) + (i - (len(acqs) - 1) / 2) * width
            err = [stats[0.5] - stats[0.25], stats[0.75] - stats[0.5]]
            ax.bar(
                x,
                stats[0.5],
                width,
                yerr=err,
                color=colors[i],
                label=ACQ_LABELS.get(acq, acq),
                capsize=2,
            )
        ax.axhline(CHANCE, color="0.2", linestyle=":", linewidth=0.8)
        ax.set(xticks=range(len(bands)), xticklabels=bands, title=title)
    axes[0].set_ylabel("Fracción de ventanas > percentil 95 del nulo")
    axes[0].legend(frameon=False)
    for ax, label in zip(axes, "ab", strict=True):
        fc.panel_label(ax, label)
    _save(fig, path)


def figure_map(maps: pd.DataFrame, path: Path) -> None:
    """Mapas ``f0`` por ancho de banda, uno por condición (mediana entre sujetos).

    Parameters
    ----------
    maps : pandas.DataFrame
        Mapas de :func:`run`.
    path : Path
        Ruta de salida, sin extensión.
    """
    import figuras_cientificas as fc
    import matplotlib.pyplot as plt

    acqs = _ordered_acquisitions(maps)
    cmap, norm_ = fc.colormap_for(maps["frac_ratio_b"])
    fig, axes = plt.subplots(
        1,
        len(acqs),
        sharey=True,
        squeeze=False,
        figsize=fc.figure_size("double_column", height_mm=70),
    )
    for ax, acq in zip(axes[0], acqs, strict=True):
        grid = maps[maps["acquisition"] == acq].pivot_table(
            index="f0", columns="bandwidth", values="frac_ratio_b", aggfunc="median"
        )
        mesh = ax.pcolormesh(
            grid.columns,
            grid.index,
            grid.values,
            cmap=cmap,
            norm=norm_,
            shading="nearest",
        )
        ax.set(xlabel="Ancho de banda (Hz)", title=ACQ_LABELS.get(acq, acq))
    axes[0, 0].set_ylabel("Corte inferior f0 (Hz)")
    fig.colorbar(
        mesh,
        ax=axes[0],
        label="Fracción de ventanas > nulo B",
        extend=fc.colorbar_extend(maps["frac_ratio_b"], norm_),
    )
    _save(fig, path)


def _enclosing_sphere(info: mne.Info) -> tuple[float, float, float, float]:
    """Esfera de proyección que deja todos los sensores dentro del contorno.

    Montajes con anillo inferior (T9, T10, Iz, P9, P10) quedan fuera de la esfera
    por omisión de MNE, y el color se pinta fuera de la cabeza (guía
    ``topomaps_mne`` de ``figuras-cientificas``).
    """
    positions = np.array([ch["loc"][:3] for ch in info["chs"]])
    planar = float(np.hypot(positions[:, 0], positions[:, 1]).max())
    return 0.0, 0.0, 0.0, max(MNE_HEAD_RADIUS_M, SPHERE_FIT * planar)


def figure_topographies(metrics: pd.DataFrame, band: str, path: Path) -> None:
    """Topografías de canonicidad contra el nulo B en una banda, por condición.

    Sigue la guía ``topomaps_mne`` de ``figuras-cientificas``: MNE proyecta,
    interpola y dibuja sensores a partir de un ``info`` con montaje estándar.

    Parameters
    ----------
    metrics : pandas.DataFrame
        Métricas de :func:`run`.
    band : str
        Banda a mostrar.
    path : Path
        Ruta de salida, sin extensión.
    """
    import figuras_cientificas as fc
    import matplotlib.pyplot as plt

    sub = metrics[metrics["band"] == band]
    acqs = _ordered_acquisitions(sub)
    values = {
        acq: sub[sub["acquisition"] == acq].groupby("channel")["frac_ratio_b"].median()
        for acq in acqs
    }
    channels = list(values[acqs[0]].index)
    info = mne.create_info(channels, sfreq=100.0, ch_types="eeg")
    info.set_montage(MONTAGE, on_missing="warn")
    cmap, norm_ = fc.colormap_for(pd.concat(values.values()))
    fig, axes = plt.subplots(
        1,
        len(acqs),
        squeeze=False,
        figsize=fc.figure_size("double_column", height_mm=70),
    )
    for ax, acq in zip(axes[0], acqs, strict=True):
        im, _ = mne.viz.plot_topomap(
            values[acq].reindex(channels).to_numpy(),
            info,
            axes=ax,
            cmap=cmap,
            vlim=(norm_.vmin, norm_.vmax),
            extrapolate="head",
            outlines="head",
            sphere=_enclosing_sphere(info),
            border="mean",
            image_interp="cubic",
            contours=0,
            sensors=True,
            show=False,
        )
        ax.set_title(ACQ_LABELS.get(acq, acq))
    fig.colorbar(
        im, ax=axes[0], shrink=0.7, label=f"Fracción de ventanas > nulo B ({band})"
    )
    _save(fig, path)


def figure_alpha_relation(metrics: pd.DataFrame, path: Path) -> None:
    """Altura del pico alfa contra canonicidad alfa, por canal y condición.

    Parameters
    ----------
    metrics : pandas.DataFrame
        Métricas de :func:`run`.
    path : Path
        Ruta de salida, sin extensión.
    """
    import figuras_cientificas as fc
    import matplotlib.pyplot as plt
    from scipy.stats import spearmanr

    alpha = metrics[metrics["band"] == "alpha"]
    acqs = _ordered_acquisitions(alpha)
    colors = fc.categorical(len(acqs))
    fig, ax = plt.subplots(figsize=fc.figure_size("single_column"))
    for i, acq in enumerate(acqs):
        part = alpha[alpha["acquisition"] == acq]
        ax.scatter(
            part["alpha_height"],
            part["frac_ratio_b"],
            s=6,
            color=colors[i],
            label=ACQ_LABELS.get(acq, acq),
        )
    rho = spearmanr(alpha["alpha_height"], alpha["frac_ratio_b"]).statistic
    ax.axhline(CHANCE, color="0.2", linestyle=":", linewidth=0.8)
    ax.set(
        xlabel="Altura del pico alfa (log10 potencia)",
        ylabel="Fracción de ventanas > nulo B",
        title=f"ρ de Spearman = {rho:.2f}",
    )
    ax.legend(frameon=False)
    _save(fig, path)


def figures(metrics_path: Path, maps_path: Path, config: CanonicityConfig) -> None:
    """Genera todas las figuras a partir de los CSV de :func:`run`.

    Parameters
    ----------
    metrics_path, maps_path : Path
        CSV de métricas y de mapas.
    config : CanonicityConfig
        Usa ``figures.style`` y ``results_dir``.
    """
    import figuras_cientificas as fc

    matplotlib.use("Agg")
    fc.use_style(config.figures.get("style", "publication"))
    out = config.results_dir / "figures"
    metrics = pd.read_csv(metrics_path, dtype={"subject": str})
    figure_nulls(metrics, out / "nulls")
    figure_topographies(metrics, "alpha", out / "topographies_alpha")
    figure_alpha_relation(metrics, out / "alpha_relation")
    if maps_path.exists():
        figure_map(
            pd.read_csv(maps_path, dtype={"subject": str}), out / "canonicity_map"
        )


# ── Línea de comandos ────────────────────────────────────────────────────────


def _latest(config: CanonicityConfig, suffix: str) -> Path:
    """Último CSV de resultados con el sufijo dado."""
    found = sorted(config.results_dir.glob(f"*_{suffix}.csv"))
    if not found:
        raise FileNotFoundError(
            f"Sin *_{suffix}.csv en {config.results_dir}; corre 'run' antes"
        )
    return found[-1]


def _parse_args(argv: list[str] | None) -> argparse.Namespace:
    """Define los subcomandos ``ingest``, ``run`` y ``figures``."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    sub = parser.add_subparsers(dest="command", required=True)
    ing = sub.add_parser("ingest", help="Convierte un dataset ajeno a BIDS en data/raw")
    ing.add_argument("--source-dir", type=Path, required=True)
    ing.add_argument("--pattern", required=True, help="glob con {ACQ}")
    ing.add_argument(
        "--acq",
        nargs="+",
        required=True,
        metavar="BIDS=ORIGINAL",
        help="p. ej. eo=EO ec=EC, o eo=01 ec=02",
    )
    ing.add_argument("--line-freq", type=float, required=True)
    ing.add_argument("--subject", default=None)
    sub.add_parser("run", help="Mide canonicidad en todos los registros BIDS")
    sub.add_parser("figures", help="Figuras a partir de los últimos resultados")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    """Punto de entrada de la línea de comandos.

    Parameters
    ----------
    argv : list of str, optional
        Argumentos; por omisión, los de ``sys.argv``.
    """
    args = _parse_args(argv)
    config = load_config(args.config)
    if args.command == "ingest":
        acq_map = dict(item.split("=", 1) for item in args.acq)
        written = ingest(
            args.source_dir,
            args.pattern,
            acq_map,
            config.bids_root,
            config.task,
            args.line_freq,
            args.subject,
        )
        print(f"{len(written)} registros escritos en {config.bids_root}")
    elif args.command == "run":
        for path in run(config):
            print(f"resultados: {path}")
    else:
        maps = sorted(config.results_dir.glob("*_canonicity_map.csv"))
        maps_path = maps[-1] if maps else config.results_dir / "sin_mapas.csv"
        figures(_latest(config, "canonicity"), maps_path, config)
        print(f"figuras en {config.results_dir / 'figures'}")


if __name__ == "__main__":
    main()
