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

Además calcula el índice J de fases de Fourier (Aguilar-Hernández et al., 2024)
por banda, para probar si la estructura que supera al nulo A es determinista.

Uso, desde la raíz del proyecto::

    uv run python -m articulo_fase_hilbert_eeg.phase_canonicity ingest ...
    uv run python -m articulo_fase_hilbert_eeg.phase_canonicity run
    uv run python -m articulo_fase_hilbert_eeg.phase_canonicity figures
    uv run python -m articulo_fase_hilbert_eeg.phase_canonicity fourier

References
----------
Aguilar-Hernández, A. I., Serrano-Solis, D. M., Ríos-Herrera, W. A.,
Zapata-Berruecos, J. F., Vilaclara, G., Martínez-Mekler, G., & Müller, M. F.
(2024). Fourier phase index for extracting signatures of determinism and nonlinear
features in time series. *Chaos, 34*, 013103.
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
MONTAGE = "colin27_1005"  # antes "standard_1005", obsoleto desde MNE 1.13
MNE_HEAD_RADIUS_M = 0.095  # radio de esfera por omisión de MNE
SPHERE_FIT = 0.97  # deja el anillo inferior justo dentro del contorno
CUT_PREFIXES = ("boundary", "bad", "edge")  # anotaciones que interrumpen la señal
BOUNDARY_TAG = "boundary"  # corte puntual de EEGLAB o de concatenate_raws
WELCH_WINDOW_S = 4.0  # ventana de Welch para la PSD del ajuste aperiódico
NYQUIST_MARGIN = 0.45  # corte alto máximo del mapa, como fracción de sfreq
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
    metadata : dict
        ``path`` al CSV de edades y ``old_from_age``; opcional.
    fourier : dict
        Ventana, paso, desfase y tamaño de las curvas del índice J.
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
    metadata: dict[str, Any] = field(default_factory=dict)
    fourier: dict[str, Any] = field(default_factory=dict)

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
    """Espectro del nulo B: fondo aperiódico sin picos, con su pico alfa medido.

    Con ``null_b="peak_free"`` (por omisión), el espectro del nulo es, frecuencia
    por frecuencia, el mínimo entre la PSD medida y el ajuste aperiódico
    ``10^offset / f^exponent``: el ajuste quita los picos y la PSD conserva lo que
    el preprocesamiento atenuó (pasa-altas, pasa-bajas, *notch*). Con
    ``null_b="aperiodic"``, el nulo es solo el ajuste, sin esa atenuación, lo que
    infla la canonicidad de delta en datos con pasa-altas.

    Attributes
    ----------
    offset, exponent : float
        Parámetros del ajuste aperiódico en modo ``fixed``.
    f_floor : float
        Frecuencia mínima ajustada; por debajo, el ajuste se mantiene constante.
    peaks : ndarray of shape (n_peaks, 3)
        Picos de *specparam*: frecuencia central, altura y ancho.
    r_squared : float
        Bondad del ajuste de *specparam*.
    psd_freqs, psd : ndarray, optional
        PSD medida, en las unidades que se ajustaron.
    null_b : {"peak_free", "aperiodic"}
        Cómo se construye el espectro del nulo B.
    alpha_height : float
        Altura del pico alfa sobre el fondo (log10 potencia); 0 si no hay pico.
    """

    offset: float
    exponent: float
    f_floor: float
    alpha_height: float
    peaks: FloatArray = field(default_factory=lambda: np.empty((0, 3)))
    r_squared: float = float("nan")
    psd_freqs: FloatArray | None = None
    psd: FloatArray | None = None
    null_b: str = "peak_free"

    def peak_height(self, band: tuple[float, float]) -> float:
        """Altura del pico más alto con frecuencia central dentro de ``band``.

        Parameters
        ----------
        band : tuple of float
            Banda ``(bajo, alto)`` en Hz.

        Returns
        -------
        float
            Altura sobre el fondo (log10 potencia); 0 si no hay pico en la banda.
        """
        if not self.peaks.size:
            return 0.0
        inside = (self.peaks[:, 0] >= band[0]) & (self.peaks[:, 0] < band[1])
        return float(self.peaks[inside, 1].max()) if inside.any() else 0.0

    def amplitude(self, n_times: int, sfreq: float) -> FloatArray:
        """Raíz de la PSD aperiódica en ``np.fft.rfftfreq(n_times, 1/sfreq)``.

        Parameters
        ----------
        n_times : int
            Muestras de la serie que se va a generar.
        sfreq : float
            Frecuencia de muestreo en Hz.

        Returns
        -------
        ndarray of shape (n_times // 2 + 1,)
            Amplitud espectral para :func:`colored_noise`.
        """
        freqs = np.fft.rfftfreq(n_times, 1.0 / sfreq)
        power = 10.0**self.offset / np.maximum(freqs, self.f_floor) ** self.exponent
        if self.null_b == "peak_free" and self.psd is not None:
            # El mínimo quita los picos y conserva lo que el preprocesamiento atenuó.
            power = np.minimum(power, np.interp(freqs, self.psd_freqs, self.psd))
        return np.sqrt(power)


def segment_psd(
    segments: list[FloatArray], sfreq: float
) -> tuple[FloatArray, FloatArray]:
    """PSD de Welch promediada sobre segmentos contiguos, sin cruzar cortes.

    Parameters
    ----------
    segments : list of ndarray
        Segmentos contiguos de un canal, cada uno de al menos ``4 * sfreq`` muestras.
    sfreq : float
        Frecuencia de muestreo en Hz.

    Returns
    -------
    freqs, psd : ndarray
        Frecuencias y PSD ponderada por la duración de cada segmento.
    """
    nperseg = int(WELCH_WINDOW_S * sfreq)
    spectra, weights = [], []
    for segment in segments:
        freqs, psd = welch(segment, sfreq, nperseg=nperseg)
        spectra.append(psd)
        weights.append(segment.size)
    return freqs, np.average(spectra, axis=0, weights=weights)


def fit_aperiodic(
    segments: list[FloatArray], sfreq: float, params: dict[str, Any]
) -> AperiodicFit:
    """Ajusta *specparam* en modo ``fixed`` y extrae el fondo y el pico alfa.

    Parameters
    ----------
    segments : list of ndarray
        Segmentos contiguos del canal.
    sfreq : float
        Frecuencia de muestreo en Hz.
    params : dict
        ``freq_range``, ``peak_width_limits``, ``max_n_peaks`` y ``alpha_range``.

    Returns
    -------
    AperiodicFit
        Parámetros aperiódicos y altura del pico alfa.
    """
    from specparam import SpectralModel  # importación diferida: carga lenta

    freqs, psd = segment_psd(segments, sfreq)
    model = SpectralModel(
        peak_width_limits=params["peak_width_limits"],
        max_n_peaks=params["max_n_peaks"],
        aperiodic_mode="fixed",
        verbose=False,
    )
    model.fit(freqs, psd, params["freq_range"])
    offset, exponent = model.get_params("aperiodic")
    peaks = np.atleast_2d(model.get_params("peak"))
    low, high = params["alpha_range"]
    in_alpha = (
        peaks[(peaks[:, 0] >= low) & (peaks[:, 0] <= high)] if peaks.size else peaks
    )
    return AperiodicFit(
        offset=float(offset),
        exponent=float(exponent),
        f_floor=float(params["freq_range"][0]),
        alpha_height=float(in_alpha[:, 1].max()) if in_alpha.size else 0.0,
        peaks=peaks if peaks.size else np.empty((0, 3)),
        r_squared=float(model.get_metrics("gof_rsquared")),
        psd_freqs=freqs,
        psd=psd,
        null_b=params.get("null_b", "peak_free"),
    )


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


# ── Segmentos contiguos ──────────────────────────────────────────────────────


def _is_boundary(description: str) -> bool:
    """True para las marcas de corte de EEGLAB y de ``mne.concatenate_raws``."""
    return BOUNDARY_TAG in description.lower()


def zero_boundary_durations(raw: mne.io.BaseRaw) -> None:
    """Pone en cero la duración de los cortes, para que MNE los trate como puntos.

    Sin esto, ``skip_by_annotation`` de los filtros de MNE dejaría sin filtrar los
    tramos que la duración del ``boundary`` cubre por error.

    Parameters
    ----------
    raw : mne.io.BaseRaw
        Registro cuyas anotaciones se modifican en el lugar.
    """
    annots = raw.annotations
    durations = np.where(
        [_is_boundary(d) for d in annots.description], 0.0, annots.duration
    )
    raw.set_annotations(
        mne.Annotations(
            annots.onset,
            durations,
            annots.description,
            orig_time=annots.orig_time,
        )
    )


def contiguous_segments(raw: mne.io.BaseRaw, min_samples: int) -> list[slice]:
    """Tramos sin discontinuidades, delimitados por anotaciones de corte.

    El preprocesamiento de LEMON quita tramos con artefactos y deja marcas
    ``boundary`` donde pega los restantes; filtrar o aplicar Hilbert a través de
    ellas mezcla señal de instantes no contiguos. En EEGLAB, la duración de un
    ``boundary`` es la cantidad de datos **quitados**, no un tramo presente, así que
    se trata como corte puntual. Las anotaciones ``bad*`` y ``edge*`` sí son
    intervalos presentes que se excluyen.

    Parameters
    ----------
    raw : mne.io.BaseRaw
        Registro con anotaciones.
    min_samples : int
        Longitud mínima de un segmento útil; los más cortos se descartan.

    Returns
    -------
    list of slice
        Índices de muestra de cada segmento, en orden.
    """
    n_times, sfreq = raw.n_times, raw.info["sfreq"]
    cuts = [0, n_times]
    excluded = np.zeros(n_times, dtype=bool)
    for annot in raw.annotations:
        if not annot["description"].lower().startswith(CUT_PREFIXES):
            continue
        start = int(round((annot["onset"] - raw.first_time) * sfreq))
        cuts.append(min(max(start, 0), n_times))
        if _is_boundary(annot["description"]):
            continue  # corte puntual: su duración son datos que ya no están
        stop = start + max(int(round(annot["duration"] * sfreq)), 0)
        excluded[max(start, 0) : min(stop, n_times)] = True
    bounds = sorted(set(cuts))
    segments = []
    for a, b in zip(bounds[:-1], bounds[1:], strict=True):
        keep = np.flatnonzero(~excluded[a:b]) + a
        if keep.size >= min_samples and keep[-1] - keep[0] + 1 == keep.size:
            segments.append(slice(int(keep[0]), int(keep[-1]) + 1))
    return segments


def _band_windows(
    segments: list[FloatArray],
    band: tuple[float, float],
    sfreq: float,
    config: CanonicityConfig,
) -> tuple[FloatArray, FloatArray]:
    """Estadísticos por ventana y frecuencia instantánea, segmento por segmento."""
    window, step = int(config.window_s * sfreq), int(config.step_s * sfreq)
    trim = int(config.trim_s * sfreq)
    windows, freqs = [], []
    for segment in segments:
        series = canonicity_series(
            bandpass(segment, band, sfreq, config.filter_order), sfreq, trim
        )
        windows.append(window_statistics(series, window, step))
        freqs.append(series["if_hz"])
    return np.concatenate(windows), np.concatenate(freqs)


def _rice_over_segments(
    segments: list[FloatArray], band: tuple[float, float], sfreq: float, order: int
) -> float:
    """Predicción de Rice promediada por duración sobre los segmentos."""
    values = [
        rice_negative_if_probability(bandpass(s, band, sfreq, order), sfreq)
        for s in segments
    ]
    return float(np.average(values, weights=[s.size for s in segments]))


# ── Análisis por canal y por registro ────────────────────────────────────────


@dataclass(frozen=True)
class ChannelTask:
    """Unidad de trabajo paralela: un canal con su contexto.

    Attributes
    ----------
    segments : tuple of ndarray
        Segmentos contiguos del canal.
    sfreq : float
        Frecuencia de muestreo en Hz.
    seed : numpy.random.SeedSequence
        Subsemilla independiente del canal.
    config : CanonicityConfig
        Parámetros de la corrida.
    """

    segments: tuple[FloatArray, ...]
    sfreq: float
    seed: np.random.SeedSequence
    config: CanonicityConfig


def _gaussianize_segments(segments: tuple[FloatArray, ...]) -> list[FloatArray]:
    """Gaussianiza el canal completo y lo vuelve a partir en sus segmentos."""
    lengths = np.cumsum([s.size for s in segments])[:-1]
    return np.split(gaussianize(np.concatenate(segments)), lengths)


def _null_segments(
    gauss: list[FloatArray], fit: AperiodicFit, sfreq: float, n: int, rng: Any
) -> dict[str, list[list[FloatArray]]]:
    """Realizaciones de ambos nulos, generadas segmento por segmento."""
    return {
        "a": [[ft_surrogate(s, rng) for s in gauss] for _ in range(n)],
        "b": [
            [colored_noise(fit.amplitude(s.size, sfreq), s.size, rng) for s in gauss]
            for _ in range(n)
        ],
    }


def analyze_channel(task: ChannelTask) -> list[dict[str, float | str]]:
    """Mide la canonicidad de un canal en todas las bandas, contra ambos nulos.

    Filtro, Hilbert, sustitutos y ventanas se calculan dentro de cada segmento
    contiguo; nada cruza un corte.

    Parameters
    ----------
    task : ChannelTask
        Segmentos del canal, frecuencia de muestreo, subsemilla y configuración.

    Returns
    -------
    list of dict
        Una fila por banda con ``frac_ratio_{a,b}``, ``frac_error_{a,b}``,
        ``control`` (un sustituto como dato: debe rondar 5 %), ``p_negative_if``,
        ``p_negative_if_rice``, ``alpha_height``, ``peak_height`` (pico de
        *specparam* en la banda), ``aperiodic_exponent``, ``aperiodic_offset``,
        ``fit_r2``, ``n_windows`` y ``usable_s``.
    """
    cfg, sfreq = task.config, task.sfreq
    rng = np.random.default_rng(task.seed)
    gauss = _gaussianize_segments(task.segments)
    fit = fit_aperiodic(list(task.segments), sfreq, cfg.specparam)
    nulls = _null_segments(gauss, fit, sfreq, cfg.n_surrogates, rng)
    rows = []
    for band_name, band in cfg.bands.items():
        real, inst_freq = _band_windows(gauss, band, sfreq, cfg)
        row: dict[str, float | str] = {
            "band": band_name,
            "alpha_height": fit.alpha_height,
            "peak_height": fit.peak_height(band),
            "aperiodic_exponent": fit.exponent,
            "aperiodic_offset": fit.offset,
            "fit_r2": fit.r_squared,
            "null_b": fit.null_b,
            "p_negative_if": float(np.mean(inst_freq < 0)),
            "p_negative_if_rice": _rice_over_segments(
                gauss, band, sfreq, cfg.filter_order
            ),
            "n_windows": real.shape[0],
            "usable_s": sum(s.size for s in gauss) / sfreq,
        }
        for tag, realizations in nulls.items():
            windows = [_band_windows(r, band, sfreq, cfg)[0] for r in realizations]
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

    El *notch* respeta los cortes: ``skip_by_annotation`` filtra cada tramo
    contiguo por separado.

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
    zero_boundary_durations(raw)
    _standardize_channel_names(raw)
    raw.set_montage(MONTAGE, on_missing="warn")
    raw.set_eeg_reference("average", verbose="error")
    line_freq = raw.info["line_freq"]
    if line_freq and line_freq < raw.info["sfreq"] / 2:
        raw.notch_filter(line_freq, skip_by_annotation=CUT_PREFIXES, verbose="error")
    return raw


def _min_segment_samples(config: CanonicityConfig, sfreq: float) -> int:
    """Muestras mínimas para una ventana completa y para la PSD de Welch."""
    return int(max(config.window_s + 2 * config.trim_s, WELCH_WINDOW_S) * sfreq)


def recording_segments(raw: mne.io.BaseRaw, config: CanonicityConfig) -> list[slice]:
    """Segmentos útiles de un registro, con error explícito si no queda ninguno.

    Parameters
    ----------
    raw : mne.io.BaseRaw
        Registro preprocesado.
    config : CanonicityConfig
        Parámetros de la corrida.

    Returns
    -------
    list of slice
        Segmentos contiguos de longitud suficiente.
    """
    segments = contiguous_segments(raw, _min_segment_samples(config, raw.info["sfreq"]))
    if not segments:
        raise ValueError(
            "El registro no tiene segmentos contiguos suficientemente largos"
        )
    return segments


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
        Una fila por canal y banda, con ``n_segments``.
    """
    data, sfreq = raw.get_data(), raw.info["sfreq"]
    segments = recording_segments(raw, config)
    tasks = [
        ChannelTask(tuple(x[s] for s in segments), sfreq, child, config)
        for x, child in zip(data, seed.spawn(len(data)), strict=True)
    ]
    with ProcessPoolExecutor(max_workers=config.n_jobs) as pool:
        results = list(pool.map(analyze_channel, tasks))
    frames = [
        pd.DataFrame(rows).assign(channel=name, n_segments=len(segments))
        for name, rows in zip(raw.ch_names, results, strict=True)
    ]
    return pd.concat(frames, ignore_index=True)


@dataclass(frozen=True)
class MapTask:
    """Un valor de ``f0`` del mapa, con todo lo que necesita su proceso.

    Attributes
    ----------
    f0 : float
        Corte inferior en Hz.
    gauss : list of ndarray
        Segmentos gaussianizados del canal.
    nulls : list of list of ndarray
        Realizaciones del nulo B, segmento por segmento.
    sfreq : float
        Frecuencia de muestreo en Hz.
    config : CanonicityConfig
        Parámetros de la corrida.
    """

    f0: float
    gauss: list[FloatArray]
    nulls: list[list[FloatArray]]
    sfreq: float
    config: CanonicityConfig


def _map_row(task: MapTask) -> list[dict[str, float]]:
    """Una fila del mapa: todos los anchos de banda para un ``f0``."""
    grid = task.config.canonicity_map["bandwidth"]
    rows = []
    for width in np.arange(grid[0], grid[1] + 1e-9, grid[2]):
        band = (task.f0, task.f0 + float(width))
        if band[1] >= NYQUIST_MARGIN * task.sfreq:
            continue
        real = _band_windows(task.gauss, band, task.sfreq, task.config)[0]
        null = [_band_windows(r, band, task.sfreq, task.config)[0] for r in task.nulls]
        rows.append(
            {
                "f0": task.f0,
                "bandwidth": float(width),
                "frac_ratio_b": _exceedance(real, null)[0],
            }
        )
    return rows


def canonicity_map(
    segments: list[FloatArray],
    sfreq: float,
    config: CanonicityConfig,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Mapa de canonicidad sobre ``f0`` por ancho de banda, contra el nulo B.

    Versión normalizada de la Fig. 7 de Chavez et al. (2006): cada celda es la
    fracción de ventanas que superan el percentil 95 del fondo aperiódico. Las
    filas de ``f0`` se calculan en paralelo.

    Parameters
    ----------
    segments : list of ndarray
        Segmentos contiguos de un canal.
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
    grid = config.canonicity_map["f0"]
    gauss = _gaussianize_segments(tuple(segments))
    fit = fit_aperiodic(segments, sfreq, config.specparam)
    nulls = _null_segments(gauss, fit, sfreq, config.n_surrogates, rng)["b"]
    tasks = [
        MapTask(float(f0), gauss, nulls, sfreq, config)
        for f0 in np.arange(grid[0], grid[1] + 1e-9, grid[2])
    ]
    with ProcessPoolExecutor(max_workers=config.n_jobs) as pool:
        rows = [row for part in pool.map(_map_row, tasks) for row in part]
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


def _find_recordings(config: CanonicityConfig) -> list[Any]:
    """Registros BIDS de la tarea y condiciones configuradas."""
    from mne_bids import find_matching_paths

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
    return sorted(paths, key=lambda p: (p.subject, p.acquisition))


def _process_recording(
    bids_path: Any,
    config: CanonicityConfig,
    seed: np.random.SeedSequence,
    with_map: bool,
) -> None:
    """Analiza un registro y guarda su parte; la parte existente marca 'hecho'."""
    parts = config.results_dir / "parts"
    stem = f"sub-{bids_path.subject}_acq-{bids_path.acquisition}"
    done = parts / f"{stem}_canonicity.csv"
    if done.exists():
        print(f"omitido (ya existe): {stem}", flush=True)
        return
    raw = load_recording(bids_path)
    ids = {"subject": bids_path.subject, "acquisition": bids_path.acquisition}
    metrics_seed, map_seed = seed.spawn(2)
    metrics = analyze_recording(raw, config, metrics_seed).assign(**ids)
    channel = config.canonicity_map["channel"]
    if with_map and channel in raw.ch_names:
        x = raw.get_data(picks=channel)[0]
        segments = [x[s] for s in recording_segments(raw, config)]
        rng = np.random.default_rng(map_seed)
        grid = canonicity_map(segments, raw.info["sfreq"], config, rng).assign(**ids)
        _with_run_context(grid, config.seed).to_csv(
            parts / f"{stem}_canonicity_map.csv", index=False
        )
    # La parte de métricas se escribe al final: su existencia marca el registro hecho.
    _with_run_context(metrics, config.seed).to_csv(done, index=False)
    print(f"listo: {stem} ({metrics['usable_s'].iloc[0]:.0f} s útiles)", flush=True)


def _merge_parts(config: CanonicityConfig, suffix: str) -> Path | None:
    """Une las partes de un tipo en un CSV fechado, con sus columnas ``run_*``."""
    files = sorted((config.results_dir / "parts").glob(f"*_{suffix}.csv"))
    if not files:
        return None
    path = config.results_dir / f"{date.today().isoformat()}_{suffix}.csv"
    frames = [pd.read_csv(f, dtype={"subject": str}) for f in files]
    pd.concat(frames, ignore_index=True).to_csv(path, index=False)
    return path


def run(config: CanonicityConfig) -> tuple[Path, Path | None]:
    """Corre el análisis sobre todos los registros BIDS; reanudable.

    Cada registro se guarda en ``results_dir/parts`` en cuanto termina, con su
    ``RunContext``. Si la corrida se interrumpe, volver a correrla omite lo hecho;
    para empezar de cero, borra ``parts``. Al final, las partes se unen en CSV
    fechados. El mapa ``f0`` por ancho de banda se calcula solo para los primeros
    ``canonicity_map.max_recordings`` registros, porque es lo más costoso.

    Parameters
    ----------
    config : CanonicityConfig
        Parámetros de la corrida.

    Returns
    -------
    tuple of Path
        CSV de métricas por canal y banda, y CSV de mapas (``None`` si no hay).
    """
    set_seed(config.seed)
    paths = _find_recordings(config)
    (config.results_dir / "parts").mkdir(parents=True, exist_ok=True)
    max_maps = int(config.canonicity_map.get("max_recordings", len(paths)))
    seeds = np.random.SeedSequence(config.seed).spawn(len(paths))
    for i, (bids_path, seed) in enumerate(zip(paths, seeds, strict=True)):
        _process_recording(bids_path, config, seed, with_map=i < max_maps)
    metrics_path = _merge_parts(config, "canonicity")
    if metrics_path is None:
        raise RuntimeError("No se produjo ninguna parte de métricas")
    return metrics_path, _merge_parts(config, "canonicity_map")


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

    Es el único punto que escribe en ``data/raw``; no sobrescribe nada existente y
    omite lo ya convertido, así que se puede repetir al ampliar la descarga.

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
        Archivos BIDS escritos en esta llamada (los omitidos no se cuentan).
    """
    from mne_bids import BIDSPath, write_raw_bids

    written, found = [], False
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
            try:
                write_raw_bids(raw, path, overwrite=False, verbose="error")
            except FileExistsError:
                print(f"omitido (ya en BIDS): {source.name}", flush=True)
                found = True
                continue
            written.append(path.fpath)
            found = True
    if not found:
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


# ── Índice de fases de Fourier (J) ───────────────────────────────────────────


def deviation_angles(phases_1: FloatArray, phases_2: FloatArray) -> FloatArray:
    """Ángulos de desviación de la caminata de fases sobre el toro.

    Cada paso es el desplazamiento más corto en el espacio de cobertura del toro
    (diferencias envueltas a ``(−π, π]``); ``α`` es el ángulo entre pasos
    consecutivos (Aguilar-Hernández et al., 2024, Fig. 3).

    Parameters
    ----------
    phases_1, phases_2 : ndarray of shape (..., n_bins)
        Fases de Fourier de las dos series, en las mismas frecuencias.

    Returns
    -------
    ndarray of shape (..., n_bins - 2)
        Ángulos de desviación en ``(−π, π]``.
    """
    steps = np.stack(
        [np.angle(np.exp(1j * np.diff(p, axis=-1))) for p in (phases_1, phases_2)],
        axis=-1,
    )
    before, after = steps[..., :-1, :], steps[..., 1:, :]
    cross = before[..., 0] * after[..., 1] - before[..., 1] * after[..., 0]
    return np.arctan2(cross, np.sum(before * after, axis=-1))


def j_index(phases_1: FloatArray, phases_2: FloatArray) -> FloatArray:
    """Índice ``J = 1 − |⟨e^{iα}⟩|`` de Aguilar-Hernández et al. (2024), ec. 1.

    Parameters
    ----------
    phases_1, phases_2 : ndarray of shape (..., n_bins)
        Fases de Fourier de las dos series.

    Returns
    -------
    ndarray of shape (...)
        ``J`` en ``[0, 1]``: 0 para un ángulo de desviación constante, cercano a
        1 para una caminata aleatoria.
    """
    alpha = deviation_angles(phases_1, phases_2)
    return 1.0 - np.abs(np.mean(np.exp(1j * alpha), axis=-1))


def lagged_phases(
    windows: FloatArray, lag: int, length: int, bins: FloatArray
) -> tuple[FloatArray, FloatArray]:
    """Fases de Fourier de ``s(t)`` y ``s(t + τ)`` en las frecuencias elegidas.

    Parameters
    ----------
    windows : ndarray of shape (..., length + lag)
        Ventanas de la serie.
    lag : int
        Desfase ``τ`` en muestras.
    length : int
        Longitud de cada serie desfasada.
    bins : ndarray of bool
        Máscara de frecuencias de ``np.fft.rfftfreq(length)``.

    Returns
    -------
    tuple of ndarray
        Fases de ``s(t)`` y de ``s(t + τ)``.
    """
    first = np.angle(np.fft.rfft(windows[..., :length], axis=-1))[..., bins]
    second = np.angle(np.fft.rfft(windows[..., lag : lag + length], axis=-1))
    return first, second[..., bins]


def j_thresholds(
    length: int,
    sfreq: float,
    bands: dict[str, tuple[float, float]],
    params: dict[str, Any],
    rng: np.random.Generator,
) -> dict[str, dict[str, float]]:
    """Curvas de significancia de J por banda: universal y univariada.

    La **universal** (Aguilar-Hernández et al., 2024) promedia el mínimo de ``M``
    caminatas con fases independientes. La **univariada** hace lo mismo con ruido
    blanco desfasado ``τ`` muestras: en la versión univariada las fases de
    ``s(t)`` y ``s(t+τ)`` no son independientes, y la curva universal deja pasar
    falsos positivos. Ninguna depende del espectro, porque J ignora las
    amplitudes; se calculan una vez por longitud, desfase y banda.

    Parameters
    ----------
    length : int
        Muestras por serie desfasada.
    sfreq : float
        Frecuencia de muestreo en Hz.
    bands : dict of str to tuple of float
        Bandas en Hz.
    params : dict
        ``lag_samples``, ``n_walks`` (``M``) y ``n_repeats``.
    rng : numpy.random.Generator
        Generador aleatorio.

    Returns
    -------
    dict
        Por banda, ``universal`` y ``univariate`` (umbrales al ~1 %) y ``n_bins``.
    """
    lag, walks, repeats = (
        int(params[k]) for k in ("lag_samples", "n_walks", "n_repeats")
    )
    freqs = np.fft.rfftfreq(length, 1.0 / sfreq)
    masks = {n: (freqs >= lo) & (freqs < hi) for n, (lo, hi) in bands.items()}
    minima: dict[str, list[tuple[float, float]]] = {n: [] for n in bands}
    for _ in range(repeats):  # una repetición a la vez: acota la memoria
        noise = rng.standard_normal((walks, length + lag))
        first = np.angle(np.fft.rfft(noise[:, :length], axis=-1))
        second = np.angle(np.fft.rfft(noise[:, lag : lag + length], axis=-1))
        for name, bins in masks.items():
            uniform = rng.uniform(0, 2 * np.pi, (walks, int(bins.sum()), 2))
            minima[name].append(
                (
                    float(j_index(uniform[..., 0], uniform[..., 1]).min()),
                    float(j_index(first[:, bins], second[:, bins]).min()),
                )
            )
    return {
        name: {
            "universal": float(np.mean([u for u, _ in values])),
            "univariate": float(np.mean([v for _, v in values])),
            "n_bins": int(masks[name].sum()),
        }
        for name, values in minima.items()
    }


@dataclass(frozen=True)
class FourierTask:
    """Un canal para el cálculo de J.

    Attributes
    ----------
    segments : tuple of ndarray
        Segmentos contiguos del canal.
    sfreq : float
        Frecuencia de muestreo en Hz.
    thresholds : dict
        Salida de :func:`j_thresholds`.
    config : CanonicityConfig
        Parámetros de la corrida.
    seed : numpy.random.SeedSequence
        Subsemilla del canal para el sustituto de control.
    """

    segments: tuple[FloatArray, ...]
    sfreq: float
    thresholds: dict[str, dict[str, float]]
    config: CanonicityConfig
    seed: np.random.SeedSequence = field(default_factory=np.random.SeedSequence)


def _j_windows(
    segments: tuple[FloatArray, ...], task: FourierTask, length: int, lag: int
) -> FloatArray:
    """Ventanas de ``length + lag`` muestras dentro de cada segmento contiguo."""
    step = int(task.config.fourier["step_s"] * task.sfreq)
    windows = [
        segment[start : start + length + lag]
        for segment in segments
        for start in range(0, segment.size - length - lag + 1, step)
    ]
    if not windows:
        raise ValueError("Ningún segmento alcanza la ventana de J")
    return np.stack(windows)


def envelope_surrogate(
    segment: FloatArray,
    band: tuple[float, float],
    sfreq: float,
    config: CanonicityConfig,
    rng: np.random.Generator,
) -> FloatArray:
    """Sustituto FT con la envolvente lenta de la banda del dato.

    Conserva el espectro completo y la modulación lenta de amplitud (las ráfagas)
    de la banda, y aleatoriza las fases de Fourier de la portadora: es la hipótesis
    nula de ruido lineal no estacionario. La parte fuera de la banda se conserva
    como sustituto FT ordinario, porque su fuga por los bordes de la ventana también
    afecta las fases dentro de la banda.

    Parameters
    ----------
    segment : ndarray of shape (n_times,)
        Segmento contiguo del canal.
    band : tuple of float
        Banda en Hz.
    sfreq : float
        Frecuencia de muestreo en Hz.
    config : CanonicityConfig
        Usa ``filter_order`` y ``fourier.envelope_s`` (escala de suavizado).
    rng : numpy.random.Generator
        Generador aleatorio.

    Returns
    -------
    ndarray of shape (n_times,)
        Sustituto con la envolvente lenta de la banda del dato.
    """
    order = config.filter_order
    full = ft_surrogate(segment - segment.mean(), rng)
    carrier = bandpass(full, band, sfreq, order)
    smoothing = butter(
        2, 1.0 / float(config.fourier["envelope_s"]), fs=sfreq, output="sos"
    )

    def slow_envelope(x: FloatArray) -> FloatArray:
        return np.maximum(sosfiltfilt(smoothing, np.abs(hilbert(x))), EPS)

    data_band = bandpass(segment, band, sfreq, order)
    return full - carrier + carrier * slow_envelope(data_band) / slow_envelope(carrier)


def analyze_channel_fourier(task: FourierTask) -> list[dict[str, float | str]]:
    """J por ventana y banda para un canal, con dos sustitutos de control.

    El sustituto conserva el espectro de cada segmento y aleatoriza sus fases de
    Fourier, y se corta en las mismas ventanas. Si su J también resulta
    significativa, el resultado del canal no viene de las fases sino del espectro
    o de la fuga por los bordes de la ventana, que domina con espectros muy
    empinados. El segundo sustituto conserva además la envolvente lenta de cada
    banda: si los datos no lo superan, J refleja ráfagas de amplitud y no
    estructura de fases propia.

    Parameters
    ----------
    task : FourierTask
        Segmentos, frecuencia de muestreo, umbrales, configuración y semilla.

    Returns
    -------
    list of dict
        Una fila por banda: ``j_median``, ``j_frac_sig`` (curva univariada),
        ``j_frac_sig_universal``, ``j_n_windows`` y, para cada sustituto
        (``_surrogate``: FT; ``_envelope``: :func:`envelope_surrogate`), su mediana y
        su fracción significativa.
    """
    params = task.config.fourier
    length, lag = int(params["window_s"] * task.sfreq), int(params["lag_samples"])
    rng = np.random.default_rng(task.seed)
    surrogates = tuple(ft_surrogate(seg - seg.mean(), rng) for seg in task.segments)
    windows = {
        "": _j_windows(task.segments, task, length, lag),
        "_surrogate": _j_windows(surrogates, task, length, lag),
    }
    freqs = np.fft.rfftfreq(length, 1.0 / task.sfreq)
    rows = []
    for name, band in task.config.bands.items():
        bins = (freqs >= band[0]) & (freqs < band[1])
        thresholds = task.thresholds[name]
        row: dict[str, float | str] = {"band": name}
        enveloped = tuple(
            envelope_surrogate(seg, band, task.sfreq, task.config, rng)
            for seg in task.segments
        )
        windows["_envelope"] = _j_windows(enveloped, task, length, lag)
        for suffix, data in windows.items():
            values = j_index(*lagged_phases(data, lag, length, bins))
            row[f"j_median{suffix}"] = float(np.median(values))
            row[f"j_frac_sig{suffix}"] = float(
                np.mean(values < thresholds["univariate"])
            )
            if not suffix:
                row["j_frac_sig_universal"] = float(
                    np.mean(values < thresholds["universal"])
                )
                row["j_n_windows"] = int(values.size)
        rows.append(row)
    return rows


def analyze_recording_fourier(
    raw: mne.io.BaseRaw, config: CanonicityConfig, thresholds: dict[str, Any]
) -> pd.DataFrame:
    """J para todos los canales de un registro, en paralelo.

    Parameters
    ----------
    raw : mne.io.BaseRaw
        Registro preprocesado.
    config : CanonicityConfig
        Parámetros de la corrida.
    thresholds : dict
        Salida de :func:`j_thresholds` para la frecuencia de muestreo del registro.

    Returns
    -------
    pandas.DataFrame
        Una fila por canal y banda.
    """
    data, sfreq = raw.get_data(), raw.info["sfreq"]
    segments = recording_segments(raw, config)
    seeds = np.random.SeedSequence(config.seed).spawn(len(data))
    tasks = [
        FourierTask(tuple(x[s] for s in segments), sfreq, thresholds, config, seed)
        for x, seed in zip(data, seeds, strict=True)
    ]
    with ProcessPoolExecutor(max_workers=config.n_jobs) as pool:
        results = list(pool.map(analyze_channel_fourier, tasks))
    frames = [
        pd.DataFrame(rows).assign(channel=name)
        for name, rows in zip(raw.ch_names, results, strict=True)
    ]
    return pd.concat(frames, ignore_index=True)


def fourier(config: CanonicityConfig) -> Path:
    """Calcula J en todos los registros BIDS; reanudable, como :func:`run`.

    Parameters
    ----------
    config : CanonicityConfig
        Parámetros de la corrida; usa ``fourier``.

    Returns
    -------
    Path
        CSV fechado de J por canal y banda, con las columnas ``run_*``.
    """
    set_seed(config.seed)
    parts = config.results_dir / "parts"
    parts.mkdir(parents=True, exist_ok=True)
    cache: dict[float, dict[str, Any]] = {}
    rng = np.random.default_rng(np.random.SeedSequence(config.seed).spawn(2)[1])
    for bids_path in _find_recordings(config):
        stem = f"sub-{bids_path.subject}_acq-{bids_path.acquisition}"
        done = parts / f"{stem}_fourier.csv"
        if done.exists():
            print(f"omitido (ya existe): {stem}", flush=True)
            continue
        raw = load_recording(bids_path)
        sfreq = raw.info["sfreq"]
        if sfreq not in cache:
            length = int(config.fourier["window_s"] * sfreq)
            cache[sfreq] = j_thresholds(
                length, sfreq, config.bands, config.fourier, rng
            )
        frame = analyze_recording_fourier(raw, config, cache[sfreq]).assign(
            subject=bids_path.subject, acquisition=bids_path.acquisition
        )
        _with_run_context(frame, config.seed).to_csv(done, index=False)
        print(f"listo: {stem}", flush=True)
    path = _merge_parts(config, "fourier")
    if path is None:
        raise RuntimeError("No se produjo ninguna parte de J")
    return path


# ── Análisis de grupo ────────────────────────────────────────────────────────

NULLS = {"a": "frac_ratio_a", "b": "frac_ratio_b"}


def holm(pvalues: FloatArray) -> FloatArray:
    """Corrección de Holm-Bonferroni para una familia de pruebas.

    Parameters
    ----------
    pvalues : ndarray
        Valores p sin corregir.

    Returns
    -------
    ndarray
        Valores p ajustados, en el orden original y acotados a 1.
    """
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    m = p.size
    adjusted = np.maximum.accumulate((m - np.arange(m)) * p[order])
    out = np.empty(m)
    out[order] = np.minimum(adjusted, 1.0)
    return out


def rank_biserial(differences: FloatArray) -> float:
    """Tamaño de efecto de la prueba de rangos con signo de Wilcoxon.

    ``r = (W+ − W−) / (W+ + W−)``, de −1 a 1; las diferencias nulas se descartan,
    como en ``zero_method="wilcox"``.

    Parameters
    ----------
    differences : ndarray
        Diferencias pareadas, o valores menos la referencia.

    Returns
    -------
    float
        Correlación biserial de rangos.
    """
    from scipy.stats import rankdata as _rank

    x = np.asarray(differences, dtype=float)
    x = x[x != 0]
    if not x.size:
        return 0.0
    ranks = _rank(np.abs(x))
    positive, negative = ranks[x > 0].sum(), ranks[x < 0].sum()
    return float((positive - negative) / (positive + negative))


def subject_summary(metrics: pd.DataFrame) -> pd.DataFrame:
    """Resume cada sujeto, condición y banda con la mediana sobre sus canales.

    Los canales de un mismo sujeto no son independientes; la unidad de inferencia
    es el sujeto. Tolera registros con canales faltantes.

    Parameters
    ----------
    metrics : pandas.DataFrame
        Métricas por canal de :func:`run`.

    Returns
    -------
    pandas.DataFrame
        Una fila por sujeto, condición y banda.
    """
    keys = ["subject", "acquisition", "band"]
    return (
        metrics.groupby(keys)
        .agg(
            frac_ratio_a=("frac_ratio_a", "median"),
            frac_ratio_b=("frac_ratio_b", "median"),
            peak_height=("peak_height", "median"),
            aperiodic_exponent=("aperiodic_exponent", "median"),
            control=("control", "mean"),
            n_channels=("channel", "nunique"),
        )
        .reset_index()
    )


def chance_tests(summary: pd.DataFrame) -> pd.DataFrame:
    """Prueba, por condición, banda y nulo, si los sujetos superan el azar.

    Wilcoxon de una muestra, unilateral, sobre ``fracción − 0.05``; Holm sobre la
    familia completa.

    Parameters
    ----------
    summary : pandas.DataFrame
        Salida de :func:`subject_summary`.

    Returns
    -------
    pandas.DataFrame
        Mediana, cuartiles, proporción de sujetos sobre el azar, estadístico,
        ``p``, ``p_holm`` y ``effect_size`` (biserial de rangos).
    """
    from scipy.stats import wilcoxon

    rows = []
    for (acq, band), group in summary.groupby(["acquisition", "band"]):
        for null, column in NULLS.items():
            diff = group[column].to_numpy() - CHANCE
            test = wilcoxon(diff, alternative="greater")
            rows.append(
                {
                    "analysis": "chance",
                    "acquisition": acq,
                    "band": band,
                    "null": null,
                    "n": diff.size,
                    "median": float(np.median(group[column])),
                    "q25": float(group[column].quantile(0.25)),
                    "q75": float(group[column].quantile(0.75)),
                    "above_chance": float(np.mean(diff > 0)),
                    "statistic": float(test.statistic),
                    "p": float(test.pvalue),
                    "effect_size": rank_biserial(diff),
                }
            )
    out = pd.DataFrame(rows)
    return out.assign(p_holm=holm(out["p"].to_numpy()))


def condition_tests(summary: pd.DataFrame) -> pd.DataFrame:
    """Compara ojos cerrados contra abiertos, pareado por sujeto.

    Wilcoxon bilateral sobre ``EC − EO`` por banda y nulo; Holm sobre la familia.

    Parameters
    ----------
    summary : pandas.DataFrame
        Salida de :func:`subject_summary`.

    Returns
    -------
    pandas.DataFrame
        Mediana de la diferencia, ``p``, ``p_holm`` y ``effect_size``.
    """
    from scipy.stats import wilcoxon

    rows = []
    for band, group in summary.groupby("band"):
        for null, column in NULLS.items():
            wide = group.pivot(index="subject", columns="acquisition", values=column)
            wide = wide.dropna()
            diff = (wide["ec"] - wide["eo"]).to_numpy()
            test = wilcoxon(diff)
            rows.append(
                {
                    "analysis": "ec_vs_eo",
                    "band": band,
                    "null": null,
                    "n": diff.size,
                    "median": float(np.median(diff)),
                    "statistic": float(test.statistic),
                    "p": float(test.pvalue),
                    "effect_size": rank_biserial(diff),
                }
            )
    out = pd.DataFrame(rows)
    return out.assign(p_holm=holm(out["p"].to_numpy()))


def _within_subject_rho(metrics: pd.DataFrame, predictor: str) -> pd.DataFrame:
    """Spearman entre canales de ``predictor`` y ``frac_ratio_b``, por registro."""
    from scipy.stats import spearmanr

    rows = []
    for (subject, acq, band), group in metrics.groupby(
        ["subject", "acquisition", "band"]
    ):
        if group[predictor].nunique() < 3 or group["frac_ratio_b"].nunique() < 3:
            continue
        rho = spearmanr(group[predictor], group["frac_ratio_b"]).statistic
        rows.append({"subject": subject, "acquisition": acq, "band": band, "rho": rho})
    return pd.DataFrame(rows)


def peak_relation_tests(metrics: pd.DataFrame) -> pd.DataFrame:
    """Prueba si la canonicidad sigue al pico espectral o al ajuste del fondo.

    Para cada registro, Spearman entre canales de la canonicidad contra el nulo B y
    (a) la altura del pico en la banda o (b) el r² del ajuste aperiódico. En el
    grupo, Wilcoxon bilateral sobre ``arctanh(ρ)``; Holm sobre la familia.

    Parameters
    ----------
    metrics : pandas.DataFrame
        Métricas por canal de :func:`run`.

    Returns
    -------
    pandas.DataFrame
        Mediana de ρ, proporción de registros con ρ > 0, ``p`` y ``p_holm``.
    """
    from scipy.stats import wilcoxon

    rows = []
    for predictor in ("peak_height", "fit_r2"):
        rhos = _within_subject_rho(metrics, predictor)
        for (acq, band), group in rhos.groupby(["acquisition", "band"]):
            z = np.arctanh(np.clip(group["rho"].to_numpy(), -0.999, 0.999))
            rows.append(
                {
                    "analysis": f"rho_{predictor}",
                    "acquisition": acq,
                    "band": band,
                    "null": "b",
                    "n": z.size,
                    "median": float(np.median(group["rho"])),
                    "above_chance": float(np.mean(group["rho"] > 0)),
                    "p": float(wilcoxon(z).pvalue),
                    "effect_size": rank_biserial(z),
                }
            )
    out = pd.DataFrame(rows)
    return out.assign(p_holm=holm(out["p"].to_numpy()))


def rice_agreement(metrics: pd.DataFrame) -> pd.DataFrame:
    """Compara ``P(f_inst < 0)`` observada con la predicción de Rice, por banda.

    Parameters
    ----------
    metrics : pandas.DataFrame
        Métricas por canal de :func:`run`.

    Returns
    -------
    pandas.DataFrame
        Medias observada y predicha, y su diferencia relativa.
    """
    rice = metrics.groupby("band")[["p_negative_if", "p_negative_if_rice"]].mean()
    rice["relative_difference"] = (
        rice["p_negative_if"] / rice["p_negative_if_rice"] - 1.0
    )
    return rice.reset_index().assign(analysis="rice")


def group_statistics(metrics: pd.DataFrame) -> pd.DataFrame:
    """Todas las pruebas de grupo en una tabla larga.

    Parameters
    ----------
    metrics : pandas.DataFrame
        Métricas por canal de :func:`run`.

    Returns
    -------
    pandas.DataFrame
        Filas de ``chance``, ``ec_vs_eo``, ``rho_peak_height``, ``rho_fit_r2`` y
        ``rice``; cada familia con su propia corrección de Holm.
    """
    summary = subject_summary(metrics)
    return pd.concat(
        [
            chance_tests(summary),
            condition_tests(summary),
            peak_relation_tests(metrics),
            rice_agreement(metrics),
        ],
        ignore_index=True,
    )


def figure_group_distributions(summary: pd.DataFrame, path: Path) -> None:
    """Distribución por sujeto de la canonicidad contra cada nulo.

    Parameters
    ----------
    summary : pandas.DataFrame
        Salida de :func:`subject_summary`.
    path : Path
        Ruta de salida, sin extensión.
    """
    import figuras_cientificas as fc
    import matplotlib.pyplot as plt

    bands = [b for b in ("delta", "theta", "alpha", "beta") if b in set(summary.band)]
    acqs = _ordered_acquisitions(summary)
    colors = fc.categorical(len(acqs))
    fig, axes = plt.subplots(
        1, 2, sharey=True, figsize=fc.figure_size("double_column", height_mm=70)
    )
    width = 0.8 / len(acqs)
    for ax, (null, column) in zip(axes, NULLS.items(), strict=True):
        for i, acq in enumerate(acqs):
            data = [
                summary.query("acquisition == @acq and band == @b")[column]
                for b in bands
            ]
            pos = np.arange(len(bands)) + (i - (len(acqs) - 1) / 2) * width
            parts = ax.boxplot(
                data,
                positions=pos,
                widths=width * 0.85,
                patch_artist=True,
                showfliers=False,
                medianprops={"color": "black"},
            )
            for box in parts["boxes"]:
                box.set(facecolor=colors[i], alpha=0.85)
            ax.plot([], [], "s", color=colors[i], label=ACQ_LABELS.get(acq, acq))
        ax.axhline(CHANCE, color="0.2", linestyle=":", linewidth=0.8)
        ax.set(xticks=range(len(bands)), xticklabels=bands)
        ax.set_title(
            "Nulo A: mismo espectro" if null == "a" else "Nulo B: fondo aperiódico"
        )
    axes[0].set_ylabel("Fracción de ventanas > nulo (mediana por sujeto)")
    axes[0].legend(frameon=False)
    for ax, label in zip(axes, "ab", strict=True):
        fc.panel_label(ax, label)
    _save(fig, path)


def figure_group_rho(metrics: pd.DataFrame, path: Path) -> None:
    """Distribución entre registros del ρ intra-sujeto con el pico y con el r².

    Parameters
    ----------
    metrics : pandas.DataFrame
        Métricas por canal de :func:`run`.
    path : Path
        Ruta de salida, sin extensión.
    """
    import figuras_cientificas as fc
    import matplotlib.pyplot as plt

    bands = ["delta", "theta", "alpha", "beta"]
    colors = fc.categorical(2)
    fig, ax = plt.subplots(figsize=fc.figure_size("double_column", height_mm=65))
    for i, (predictor, label) in enumerate(
        (("peak_height", "Altura del pico"), ("fit_r2", "r² del ajuste"))
    ):
        rhos = _within_subject_rho(metrics, predictor)
        data = [rhos.loc[rhos.band == b, "rho"] for b in bands]
        pos = np.arange(len(bands)) + (i - 0.5) * 0.38
        parts = ax.violinplot(data, positions=pos, widths=0.34, showmedians=True)
        for body in parts["bodies"]:
            body.set(facecolor=colors[i], alpha=0.75)
        ax.plot([], [], "s", color=colors[i], label=label)
    ax.axhline(0, color="0.2", linestyle=":", linewidth=0.8)
    ax.set(xticks=range(len(bands)), xticklabels=bands, ylim=(-1, 1))
    ax.set_ylabel("ρ de Spearman entre canales\ncon la canonicidad (nulo B)")
    ax.legend(frameon=False, loc="lower left")
    _save(fig, path)


# ── Edad ─────────────────────────────────────────────────────────────────────

AGE_GROUPS = ("joven", "mayor")


def load_metadata(path: Path, old_from_age: int) -> pd.DataFrame:
    """Lee el archivo de metadatos de LEMON y asigna el grupo de edad.

    Parameters
    ----------
    path : Path
        CSV con columnas ``ID`` (``sub-0100xx``), ``Age`` (intervalos de 5 años,
        ``"20-25"``) y, si existe, ``DRUG_0=negative_1=Positive``.
    old_from_age : int
        Límite inferior del intervalo a partir del cual el sujeto es ``mayor``.

    Returns
    -------
    pandas.DataFrame
        Columnas ``subject`` (sin el prefijo ``sub-``), ``age_group`` y
        ``drug_positive``.
    """
    raw = pd.read_csv(path, dtype=str)
    missing = {"ID", "Age"} - set(raw.columns)
    if missing:
        raise ValueError(f"Faltan columnas en {path.name}: {sorted(missing)}")
    lower = raw["Age"].str.split("-").str[0].astype(int)
    drug = pd.to_numeric(raw.get("DRUG_0=negative_1=Positive"), errors="coerce")
    return pd.DataFrame(
        {
            "subject": raw["ID"].str.removeprefix("sub-"),
            "age_group": np.where(lower >= old_from_age, *AGE_GROUPS[::-1]),
            "drug_positive": drug.fillna(0).to_numpy() > 0,
        }
    )


def _age_comparison(group: pd.DataFrame, column: str) -> dict[str, float]:
    """Mann-Whitney mayor frente a joven; biserial de rangos > 0 si mayor es mayor."""
    from scipy.stats import mannwhitneyu

    young = group.loc[group.age_group == "joven", column].dropna()
    old = group.loc[group.age_group == "mayor", column].dropna()
    test = mannwhitneyu(old, young)
    return {
        "median_young": float(young.median()),
        "median_old": float(old.median()),
        "n": young.size + old.size,
        "statistic": float(test.statistic),
        "p": float(test.pvalue),
        "effect_size": 2.0 * test.statistic / (young.size * old.size) - 1.0,
    }


def age_tests(summary: pd.DataFrame, label: str = "all") -> pd.DataFrame:
    """Compara jóvenes y mayores en exponente aperiódico, canonicidad y pico.

    Parameters
    ----------
    summary : pandas.DataFrame
        Salida de :func:`subject_summary` unida con :func:`load_metadata`.
    label : str
        Nombre del subconjunto (p. ej., ``"all"`` o ``"no_drugs"``).

    Returns
    -------
    pandas.DataFrame
        Una fila por condición, banda y variable; ``aperiodic_exponent`` es por
        canal y no depende de la banda, así que se reporta una vez por condición.
        Holm sobre la familia.
    """
    rows = []
    for (acq, band), group in summary.groupby(["acquisition", "band"]):
        columns = ["frac_ratio_a", "frac_ratio_b", "peak_height"]
        if band == summary["band"].iloc[0]:
            columns.append("aperiodic_exponent")
        for column in columns:
            rows.append(
                {
                    "analysis": f"age_{column}",
                    "subset": label,
                    "acquisition": acq,
                    "band": "all" if column == "aperiodic_exponent" else band,
                    **_age_comparison(group, column),
                }
            )
    out = pd.DataFrame(rows)
    return out.assign(p_holm=holm(out["p"].to_numpy()))


def age_effect_beyond_peak(
    summary: pd.DataFrame, rng: np.random.Generator, n_permutations: int = 5000
) -> pd.DataFrame:
    """Efecto de la edad en la canonicidad (nulo B) controlando la altura del pico.

    Ajusta ``frac_ratio_b ~ 1 + peak_height + mayor`` por mínimos cuadrados; el
    ``p`` del coeficiente de edad sale de permutar el grupo de edad.

    Parameters
    ----------
    summary : pandas.DataFrame
        Resumen por sujeto unido con los metadatos.
    rng : numpy.random.Generator
        Generador para las permutaciones.
    n_permutations : int
        Número de permutaciones.

    Returns
    -------
    pandas.DataFrame
        Efecto de edad sin y con el pico, pendiente del pico y ``p`` de permutación,
        para alfa y beta en cada condición.
    """
    rows = []
    for (acq, band), group in summary.groupby(["acquisition", "band"]):
        if band not in ("alpha", "beta"):
            continue
        group = group.dropna(subset=["frac_ratio_b", "peak_height"])
        old = (group["age_group"] == "mayor").to_numpy(dtype=float)
        y, peak = group["frac_ratio_b"].to_numpy(), group["peak_height"].to_numpy()

        def fit(
            groups: FloatArray, peak: FloatArray = peak, y: FloatArray = y
        ) -> FloatArray:
            design = np.column_stack([np.ones_like(y), peak, groups])
            return np.linalg.lstsq(design, y, rcond=None)[0]

        coef = fit(old)
        null = np.array([fit(rng.permutation(old))[2] for _ in range(n_permutations)])
        rows.append(
            {
                "analysis": "age_beyond_peak",
                "acquisition": acq,
                "band": band,
                "n": y.size,
                "median": float(np.mean(y[old == 1]) - np.mean(y[old == 0])),
                "statistic": float(coef[2]),
                "effect_size": float(coef[1]),
                "p": float(np.mean(np.abs(null) >= abs(coef[2]))),
            }
        )
    return pd.DataFrame(rows)


def age_statistics(
    summary: pd.DataFrame, metadata: pd.DataFrame, seed: int
) -> pd.DataFrame:
    """Pruebas de edad completas, con y sin sujetos con prueba de drogas positiva.

    Parameters
    ----------
    summary : pandas.DataFrame
        Salida de :func:`subject_summary`.
    metadata : pandas.DataFrame
        Salida de :func:`load_metadata`.
    seed : int
        Semilla de las permutaciones.

    Returns
    -------
    pandas.DataFrame
        Filas ``age_*`` y ``age_beyond_peak``.
    """
    merged = summary.merge(metadata, on="subject", how="inner")
    if merged["subject"].nunique() < summary["subject"].nunique():
        warnings.warn(
            "Sujetos sin metadatos; se excluyen del análisis de edad", stacklevel=2
        )
    clean = merged[~merged["drug_positive"]]
    return pd.concat(
        [
            age_tests(merged, "all"),
            age_tests(clean, "no_drugs"),
            age_effect_beyond_peak(merged, np.random.default_rng(seed)),
        ],
        ignore_index=True,
    )


def figure_age(summary: pd.DataFrame, metadata: pd.DataFrame, path: Path) -> None:
    """Exponente aperiódico y canonicidad alfa y beta por grupo de edad.

    Parameters
    ----------
    summary : pandas.DataFrame
        Salida de :func:`subject_summary`.
    metadata : pandas.DataFrame
        Salida de :func:`load_metadata`.
    path : Path
        Ruta de salida, sin extensión.
    """
    import figuras_cientificas as fc
    import matplotlib.pyplot as plt

    merged = summary.merge(metadata, on="subject")
    acqs = _ordered_acquisitions(merged)
    panels = [
        ("aperiodic_exponent", "alpha", "Exponente aperiódico β"),
        ("frac_ratio_b", "alpha", "Canonicidad alfa (nulo B)"),
        ("frac_ratio_b", "beta", "Canonicidad beta (nulo B)"),
    ]
    colors = fc.categorical(len(AGE_GROUPS))
    fig, axes = plt.subplots(
        1, 3, figsize=fc.figure_size("double_column", height_mm=65)
    )
    for ax, (column, band, title) in zip(axes, panels, strict=True):
        part = merged[merged.band == band]
        for i, age in enumerate(AGE_GROUPS):
            data = [
                part.query("acquisition == @a and age_group == @age")[column]
                for a in acqs
            ]
            pos = np.arange(len(acqs)) + (i - 0.5) * 0.38
            boxes = ax.boxplot(
                data,
                positions=pos,
                widths=0.32,
                patch_artist=True,
                showfliers=False,
                medianprops={"color": "black"},
            )
            for box in boxes["boxes"]:
                box.set(facecolor=colors[i], alpha=0.85)
            ax.plot([], [], "s", color=colors[i], label=age.capitalize())
        ax.set(
            xticks=range(len(acqs)),
            xticklabels=[ACQ_LABELS.get(a, a) for a in acqs],
            title=title,
        )
        if column == "frac_ratio_b":
            ax.axhline(CHANCE, color="0.2", linestyle=":", linewidth=0.8)
    axes[0].legend(frameon=False)
    for ax, label in zip(axes, "abc", strict=True):
        fc.panel_label(ax, label)
    _save(fig, path)


J_CHANCE = 0.01  # nivel de la curva de significancia de J (mínimo de M = 100)


def fourier_tests(fourier_metrics: pd.DataFrame, metrics: pd.DataFrame) -> pd.DataFrame:
    """Pruebas de grupo del índice J y su relación con la canonicidad.

    - ``j_chance``: Wilcoxon unilateral de la fracción de ventanas significativas
      por sujeto contra el 1 %.
    - ``j_vs_surrogate``: Wilcoxon pareado unilateral, datos frente al sustituto FT
      de control; ``median`` reporta la fracción significativa del sustituto.
    - ``j_vs_envelope``: igual, frente al sustituto que conserva la envolvente
      lenta de la banda (ráfagas); si existe en el CSV.
    - ``j_ec_vs_eo``: Wilcoxon pareado entre condiciones.
    - ``rho_j_frac_ratio_a``: ρ de Spearman intra-sujeto entre canales de la
      mediana de J y la canonicidad contra el nulo A; negativa si la estructura
      que supera al espectro es determinista.

    Parameters
    ----------
    fourier_metrics : pandas.DataFrame
        Salida de :func:`fourier`.
    metrics : pandas.DataFrame
        Métricas de :func:`run`.

    Returns
    -------
    pandas.DataFrame
        Las tres familias, cada una con su corrección de Holm.
    """
    from scipy.stats import wilcoxon

    keys = ["subject", "acquisition", "band"]
    per_subject = fourier_metrics.groupby(keys)["j_frac_sig"].median().reset_index()
    rows = []
    for (acq, band), group in per_subject.groupby(["acquisition", "band"]):
        diff = group["j_frac_sig"].to_numpy() - J_CHANCE
        rows.append(
            {
                "analysis": "j_chance",
                "acquisition": acq,
                "band": band,
                "n": diff.size,
                "median": float(np.median(group["j_frac_sig"])),
                "above_chance": float(np.mean(diff > 0)),
                "p": float(wilcoxon(diff, alternative="greater").pvalue),
                "effect_size": rank_biserial(diff),
            }
        )
    paired = fourier_metrics.groupby(keys)[
        ["j_frac_sig", "j_frac_sig_surrogate"]
    ].median()
    for (acq, band), group in paired.reset_index().groupby(["acquisition", "band"]):
        diff = (group["j_frac_sig"] - group["j_frac_sig_surrogate"]).to_numpy()
        rows.append(
            {
                "analysis": "j_vs_surrogate",
                "acquisition": acq,
                "band": band,
                "n": diff.size,
                "median": float(np.median(group["j_frac_sig_surrogate"])),
                "above_chance": float(np.mean(diff > 0)),
                "p": float(wilcoxon(diff, alternative="greater").pvalue)
                if np.any(diff)
                else 1.0,
                "effect_size": rank_biserial(diff),
            }
        )
    if "j_frac_sig_envelope" in fourier_metrics:
        rows.extend(
            _paired_rows(fourier_metrics, keys, "j_frac_sig_envelope", "j_vs_envelope")
        )
    for band, group in per_subject.groupby("band"):
        wide = group.pivot(
            index="subject", columns="acquisition", values="j_frac_sig"
        ).dropna()
        diff = (wide["ec"] - wide["eo"]).to_numpy()
        rows.append(
            {
                "analysis": "j_ec_vs_eo",
                "band": band,
                "n": diff.size,
                "median": float(np.median(diff)),
                "p": float(wilcoxon(diff).pvalue) if np.any(diff) else 1.0,
                "effect_size": rank_biserial(diff),
            }
        )
    out = pd.DataFrame(rows)
    out["p_holm"] = out.groupby("analysis")["p"].transform(lambda p: holm(p.to_numpy()))
    joined = fourier_metrics.merge(metrics, on=[*keys, "channel"])
    return pd.concat([out, _rho_j_canonicity(joined)], ignore_index=True)


def _paired_rows(
    fourier_metrics: pd.DataFrame, keys: list[str], control: str, label: str
) -> list[dict[str, Any]]:
    """Wilcoxon pareado unilateral de J significativa: datos frente a un control."""
    from scipy.stats import wilcoxon

    paired = (
        fourier_metrics.groupby(keys)[["j_frac_sig", control]].median().reset_index()
    )
    rows = []
    for (acq, band), group in paired.groupby(["acquisition", "band"]):
        diff = (group["j_frac_sig"] - group[control]).to_numpy()
        rows.append(
            {
                "analysis": label,
                "acquisition": acq,
                "band": band,
                "n": diff.size,
                "median": float(np.median(group[control])),
                "above_chance": float(np.mean(diff > 0)),
                "p": float(wilcoxon(diff, alternative="greater").pvalue)
                if np.any(diff)
                else 1.0,
                "effect_size": rank_biserial(diff),
            }
        )
    return rows


def _rho_j_canonicity(joined: pd.DataFrame) -> pd.DataFrame:
    """ρ intra-registro entre la mediana de J y la canonicidad contra el nulo A."""
    from scipy.stats import spearmanr, wilcoxon

    rhos = [
        {
            "acquisition": acq,
            "band": band,
            "rho": spearmanr(g["j_median"], g["frac_ratio_a"]).statistic,
        }
        for (_, acq, band), g in joined.groupby(["subject", "acquisition", "band"])
        if g["j_median"].nunique() > 2 and g["frac_ratio_a"].nunique() > 2
    ]
    rows = []
    for (acq, band), group in pd.DataFrame(rhos).groupby(["acquisition", "band"]):
        z = np.arctanh(np.clip(group["rho"].to_numpy(), -0.999, 0.999))
        rows.append(
            {
                "analysis": "rho_j_frac_ratio_a",
                "acquisition": acq,
                "band": band,
                "n": z.size,
                "median": float(np.median(group["rho"])),
                "above_chance": float(np.mean(group["rho"] < 0)),
                "p": float(wilcoxon(z).pvalue),
                "effect_size": rank_biserial(z),
            }
        )
    out = pd.DataFrame(rows)
    return out.assign(p_holm=holm(out["p"].to_numpy()))


def figure_fourier(fourier_metrics: pd.DataFrame, path: Path) -> None:
    """Fracción de ventanas con J significativa por banda y condición.

    Parameters
    ----------
    fourier_metrics : pandas.DataFrame
        Salida de :func:`fourier`.
    path : Path
        Ruta de salida, sin extensión.
    """
    import figuras_cientificas as fc
    import matplotlib.pyplot as plt

    keys = ["subject", "acquisition", "band"]
    per_subject = fourier_metrics.groupby(keys)["j_frac_sig"].median().reset_index()
    bands = [
        b for b in ("delta", "theta", "alpha", "beta") if b in set(per_subject.band)
    ]
    acqs = _ordered_acquisitions(per_subject)
    colors = fc.categorical(len(acqs))
    fig, ax = plt.subplots(figsize=fc.figure_size("single_column", height_mm=65))
    for i, acq in enumerate(acqs):
        data = [
            per_subject.query("acquisition == @acq and band == @b")["j_frac_sig"]
            for b in bands
        ]
        pos = np.arange(len(bands)) + (i - (len(acqs) - 1) / 2) * 0.38
        boxes = ax.boxplot(
            data,
            positions=pos,
            widths=0.32,
            patch_artist=True,
            showfliers=False,
            medianprops={"color": "black"},
        )
        for box in boxes["boxes"]:
            box.set(facecolor=colors[i], alpha=0.85)
        ax.plot([], [], "s", color=colors[i], label=ACQ_LABELS.get(acq, acq))
    ax.axhline(J_CHANCE, color="0.2", linestyle=":", linewidth=0.8)
    ax.set(
        xticks=range(len(bands)),
        xticklabels=bands,
        ylabel="Ventanas con J significativa (mediana por sujeto)",
    )
    ax.legend(frameon=False)
    _save(fig, path)


def group(metrics_path: Path, maps_path: Path, config: CanonicityConfig) -> Path:
    """Estadística de grupo y figuras finales a partir de los CSV de :func:`run`.

    Parameters
    ----------
    metrics_path, maps_path : Path
        CSV de métricas y de mapas.
    config : CanonicityConfig
        Usa ``figures.style``, ``results_dir`` y ``seed``.

    Returns
    -------
    Path
        CSV de estadísticas, con las columnas ``run_*`` del contexto.
    """
    import figuras_cientificas as fc

    matplotlib.use("Agg")
    fc.use_style(config.figures.get("style", "publication"))
    metrics = pd.read_csv(metrics_path, dtype={"subject": str})
    stats = group_statistics(metrics)
    metadata = _configured_metadata(config)
    if metadata is not None:
        stats = pd.concat(
            [stats, age_statistics(subject_summary(metrics), metadata, config.seed)],
            ignore_index=True,
        )
    fourier_files = sorted(config.results_dir.glob("*_fourier.csv"))
    fourier_path = fourier_files[-1] if fourier_files else None
    if fourier_path is not None:
        fourier_metrics = pd.read_csv(fourier_path, dtype={"subject": str})
        stats = pd.concat(
            [stats, fourier_tests(fourier_metrics, metrics)], ignore_index=True
        )
    path = config.results_dir / f"{date.today().isoformat()}_group_stats.csv"
    _with_run_context(stats, config.seed).to_csv(path, index=False)
    out = config.results_dir / "figures"
    figure_group_distributions(subject_summary(metrics), out / "group_distributions")
    figure_group_rho(metrics, out / "group_rho")
    figure_topographies(metrics, "alpha", out / "group_topographies_alpha")
    figure_topographies(metrics, "beta", out / "group_topographies_beta")
    if maps_path.exists():
        figure_map(pd.read_csv(maps_path, dtype={"subject": str}), out / "group_map")
    if metadata is not None:
        figure_age(subject_summary(metrics), metadata, out / "group_age")
    if fourier_path is not None:
        figure_fourier(fourier_metrics, out / "group_fourier")
    return path


def _configured_metadata(config: CanonicityConfig) -> pd.DataFrame | None:
    """Metadatos de edad si la configuración los declara y el archivo existe."""
    spec = config.metadata
    if not spec or not Path(spec["path"]).exists():
        if spec:
            warnings.warn(f"No existe {spec['path']}; se omite la edad", stacklevel=2)
        return None
    return load_metadata(Path(spec["path"]), int(spec.get("old_from_age", 55)))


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
    sub.add_parser("group", help="Estadística de grupo y figuras finales")
    sub.add_parser("fourier", help="Índice J de fases de Fourier por banda")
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
    elif args.command == "fourier":
        print(f"resultados: {fourier(config)}")
    elif args.command == "run":
        for path in run(config):
            if path is not None:
                print(f"resultados: {path}")
    else:
        maps = sorted(config.results_dir.glob("*_canonicity_map.csv"))
        maps_path = maps[-1] if maps else config.results_dir / "sin_mapas.csv"
        if args.command == "group":
            stats = group(_latest(config, "canonicity"), maps_path, config)
            print(f"estadísticas: {stats}")
            return
        figures(_latest(config, "canonicity"), maps_path, config)
        print(f"figuras en {config.results_dir / 'figures'}")


if __name__ == "__main__":
    main()
