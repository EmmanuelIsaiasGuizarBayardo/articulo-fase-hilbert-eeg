"""Copia la version y la fecha de lanzamiento de pyproject.toml a CITATION.cff.

Se corre despues de ``uv version X.Y.Z`` para que el paquete y la cita nunca
diverjan; ``.standard/tests/test_standard_governance.py`` verifica que coincidan.

Uso, desde la raiz del repositorio:
    uv run python .standard/tools/sync_citation.py
"""

from __future__ import annotations

import re
import tomllib
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    """Reescribe ``version`` y ``date-released`` de CITATION.cff."""
    version = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))[
        "project"
    ]["version"]
    path = ROOT / "CITATION.cff"
    text = path.read_text(encoding="utf-8")
    today = date.today().isoformat()
    text, n = re.subn(
        r"^version: .*$", f'version: "{version}"', text, flags=re.MULTILINE
    )
    if n != 1:
        raise SystemExit("CITATION.cff debe tener exactamente una linea 'version:'")
    line = f'date-released: "{today}"'
    if re.search(r"^date-released: ", text, flags=re.MULTILINE):
        text = re.sub(r"^date-released: .*$", line, text, flags=re.MULTILINE)
    else:  # la plantilla no la genera: se agrega debajo de la version
        text = re.sub(
            r"^(version: .*)$", rf"\1\n{line}", text, count=1, flags=re.MULTILINE
        )
    path.write_text(text, encoding="utf-8", newline="\n")
    print(f"CITATION.cff: version {version}, date-released {today}")


if __name__ == "__main__":
    main()
