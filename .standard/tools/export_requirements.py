# Archivo del estandar DUNNE: se actualiza con 'copier update'. Propon cambios en la plantilla.
"""Exporta requirements.txt desde uv.lock reponiendo el indice de PyTorch.

`uv export` no emite el `--extra-index-url` de un indice marcado `explicit`
(astral-sh/uv #13572, #15534). Sin esa linea, un colaborador en Windows que
instale con pip recibe la rueda CPU-only de torch sin ningun error visible.
Este script cierra ese hueco y lo invoca un hook local de pre-commit.
"""

from __future__ import annotations

import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "requirements.txt"

HEADER = (
    "# Generado automaticamente desde uv.lock. No editar a mano.\n"
    "# Regenerar con: uv run python .standard/tools/export_requirements.py\n"
)


def pytorch_index() -> str | None:
    """Devuelve la URL del indice llamado 'pytorch' en pyproject.toml.

    Returns
    -------
    str or None
        URL del indice, o None si el proyecto no declara uno.
    """
    cfg = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    for idx in cfg.get("tool", {}).get("uv", {}).get("index", []):
        if idx.get("name") == "pytorch":
            return idx.get("url")
    return None


def export() -> str:
    """Corre `uv export` probando las variantes de banderas entre versiones.

    Returns
    -------
    str
        Contenido del export en formato requirements.

    Raises
    ------
    RuntimeError
        Si ninguna combinacion de banderas funciona.
    """
    formats = (["--format", "requirements.txt"], ["--format", "requirements-txt"])
    variants = (["--no-emit-project"], [])
    last = ""
    for fmt in formats:
        for extra in variants:
            cmd = ["uv", "export", *fmt, "--no-hashes", "--all-extras", *extra]
            proc = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)
            if proc.returncode == 0:
                return proc.stdout
            last = proc.stderr
    raise RuntimeError(f"uv export fallo: {last.strip()}")


def main(hook_mode: bool = False) -> int:
    """Escribe requirements.txt si cambio su contenido.

    Parameters
    ----------
    hook_mode : bool, default=False
        Si True, devuelve 1 cuando el archivo cambio. Es la convencion de
        pre-commit: el hook falla, el usuario re-agrega y vuelve a commitear.

    Returns
    -------
    int
        Codigo de salida del proceso.
    """
    body = "\n".join(line for line in export().splitlines() if line.strip() != "-e .")
    content = HEADER
    url = pytorch_index()
    if url:
        content += f"--extra-index-url {url}\n"
    content += "\n" + body.strip() + "\n"

    previous = OUTPUT.read_text(encoding="utf-8") if OUTPUT.exists() else ""
    if previous == content:
        return 0

    OUTPUT.write_text(content, encoding="utf-8", newline="\n")
    print("requirements.txt regenerado")
    return 1 if hook_mode else 0


if __name__ == "__main__":
    sys.exit(main(hook_mode="--hook" in sys.argv))
