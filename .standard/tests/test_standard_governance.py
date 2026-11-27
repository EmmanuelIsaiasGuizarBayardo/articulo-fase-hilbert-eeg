"""Pruebas de gobernanza: autoría, versión y declaraciones completas.

Archivo del estandar DUNNE: se actualiza con 'copier update'.
"""

from __future__ import annotations

import re
import tomllib
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
PLACEHOLDER = "[COMPLETAR"


def _cff() -> dict:
    """Lee CITATION.cff."""
    return yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))


def _name(author: dict) -> str:
    """Nombre completo de un autor del CFF, como aparece en CREDITS.md."""
    return f"{author.get('given-names', '')} {author.get('family-names', '')}".strip()


def test_no_pending_placeholders() -> None:
    """Ninguna declaración obligatoria queda a medias."""
    files = ["CITATION.cff", "CREDITS.md", "README.md"]
    pending = [
        f for f in files if PLACEHOLDER in (ROOT / f).read_text(encoding="utf-8")
    ]
    assert not pending, f"Completa las marcas [COMPLETAR: ...] en: {', '.join(pending)}"


def test_cff_authors_have_credits() -> None:
    """Cada autor que aparece al citar tiene su sección de roles."""
    credits = (ROOT / "CREDITS.md").read_text(encoding="utf-8")
    sections = set(re.findall(r"^### (.+?)\s*$", credits, flags=re.MULTILINE))
    missing = [_name(a) for a in _cff()["authors"] if _name(a) not in sections]
    assert not missing, f"Autores de CITATION.cff sin sección en CREDITS.md: {missing}"


def test_given_names_without_surnames() -> None:
    """Los nombres de pila no repiten los apellidos."""
    repeated = [
        _name(a)
        for a in _cff()["authors"]
        if a.get("family-names")
        and a.get("given-names", "").endswith(a["family-names"])
    ]
    assert not repeated, f"Nombres de pila que repiten los apellidos: {repeated}"


def test_cff_version_matches_pyproject() -> None:
    """La versión que se cita es la que se distribuye."""
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    expected = pyproject["project"]["version"]
    assert str(_cff()["version"]) == expected, (
        f"CITATION.cff debe declarar la versión {expected}"
    )
