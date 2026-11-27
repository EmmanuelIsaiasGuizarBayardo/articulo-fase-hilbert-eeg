"""Pruebas de las funciones auxiliares del proyecto.

Este archivo es del proyecto: la plantilla lo crea una vez y no lo vuelve a
tocar. Si cambias o borras `zscore_per_channel`, cambia o borra su prueba.
"""

from __future__ import annotations

import numpy as np

from articulo_fase_hilbert_eeg.utils import zscore_per_channel


def test_zscore_centers_and_scales() -> None:
    rng = np.random.default_rng(0)
    epochs = rng.normal(loc=5.0, scale=3.0, size=(4, 8, 256))
    out = zscore_per_channel(epochs)
    np.testing.assert_allclose(out.mean(axis=-1), 0.0, atol=1e-6)
    np.testing.assert_allclose(out.std(axis=-1), 1.0, atol=1e-3)
