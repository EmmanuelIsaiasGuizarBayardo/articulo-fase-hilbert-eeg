"""Pruebas de humo: el paquete es importable y determinista."""

from __future__ import annotations

import numpy as np

from articulo_fase_hilbert_eeg.reproducibility import get_run_context, set_seed


def test_package_imports() -> None:
    """El paquete debe resolverse sin manipular sys.path."""
    import articulo_fase_hilbert_eeg

    assert articulo_fase_hilbert_eeg.__name__ == "articulo_fase_hilbert_eeg"


def test_seed_is_deterministic() -> None:
    """Dos corridas con la misma semilla producen la misma secuencia."""
    # Se usa la API legada a proposito: lo que se verifica es justamente que
    # set_seed haya sembrado el estado global de NumPy.
    set_seed(123)
    a = np.random.rand(5)  # noqa: NPY002
    set_seed(123)
    b = np.random.rand(5)  # noqa: NPY002
    np.testing.assert_array_equal(a, b)


def test_run_context() -> None:
    """El contexto se construye aunque no haya repositorio git."""
    ctx = get_run_context(seed=7)
    assert ctx.seed == 7
    assert isinstance(ctx.git_dirty, bool)
