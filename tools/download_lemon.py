"""Descarga sujetos completos del EEG preprocesado de MPI-LEMON.

Baja pares ``.set``/``.fdt`` de ojos abiertos (EO) y cerrados (EC) solo para sujetos
que tienen los cuatro archivos. Es reanudable: omite lo ya descargado y completo, y
escribe primero en ``.part`` para que un corte no deje archivos truncados.

Los datos se guardan **fuera del proyecto**; después, ``phase_canonicity ingest`` los
convierte a BIDS en ``data/raw``. Solo usa la biblioteca estándar.

Uso, desde la raíz del proyecto::

    uv run python tools/download_lemon.py --out C:/datos/lemon --n-subjects 3

Datos: Babayan et al. (2019), *Scientific Data, 6*, 180308. Licencia PDDL.
"""

from __future__ import annotations

import argparse
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from html.parser import HTMLParser
from pathlib import Path

DEFAULT_URL = (
    "https://ftp.gwdg.de/pub/misc/MPI-Leipzig_Mind-Brain-Body-LEMON/"
    "EEG_MPILMBB_LEMON/EEG_Preprocessed_BIDS_ID/EEG_Preprocessed/"
)
FILE_RE = re.compile(r"^(sub-[A-Za-z0-9]+)_(EO|EC)\.(set|fdt)$")
REQUIRED = {("EO", "set"), ("EO", "fdt"), ("EC", "set"), ("EC", "fdt")}
CHUNK_BYTES = 256 * 1024
MAX_ATTEMPTS = 3
RETRY_WAIT_S = 5.0
TIMEOUT_S = 60.0


class LinkParser(HTMLParser):
    """Recolecta los ``href`` de un índice de directorio HTML."""

    def __init__(self) -> None:
        super().__init__()
        self.links: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        """Guarda el ``href`` de cada etiqueta ``<a>``."""
        if tag == "a":
            self.links.extend(v for k, v in attrs if k == "href" and v)


def complete_subjects(links: list[str]) -> dict[str, list[str]]:
    """Agrupa los enlaces por sujeto y conserva solo los sujetos completos.

    Parameters
    ----------
    links : list of str
        Enlaces del índice del servidor.

    Returns
    -------
    dict of str to list of str
        Sujeto a sus cuatro archivos (EC/EO, ``.fdt``/``.set``), ordenados.
    """
    by_subject: dict[str, dict[tuple[str, str], str]] = defaultdict(dict)
    for href in links:
        name = Path(urllib.parse.unquote(href)).name
        match = FILE_RE.match(name)
        if match:
            subject, acq, ext = match.groups()
            by_subject[subject][(acq, ext)] = name
    return {
        subject: [files[key] for key in sorted(REQUIRED)]
        for subject, files in sorted(by_subject.items())
        if REQUIRED <= files.keys()
    }


def list_links(base_url: str) -> list[str]:
    """Lee el índice HTML del directorio remoto.

    Parameters
    ----------
    base_url : str
        URL del directorio, terminada en ``/``.

    Returns
    -------
    list of str
        Enlaces encontrados.
    """
    with urllib.request.urlopen(base_url, timeout=TIMEOUT_S) as response:
        html = response.read().decode("utf-8", errors="ignore")
    parser = LinkParser()
    parser.feed(html)
    return parser.links


def _fetch(url: str, partial: Path) -> int | None:
    """Descarga a ``partial`` y devuelve el ``Content-Length`` anunciado."""
    with urllib.request.urlopen(url, timeout=TIMEOUT_S) as response:
        expected = response.headers.get("Content-Length")
        with partial.open("wb") as out:
            while chunk := response.read(CHUNK_BYTES):
                out.write(chunk)
    return int(expected) if expected else None


def download_file(url: str, dest: Path) -> None:
    """Descarga un archivo con reintentos y verificación de tamaño.

    Parameters
    ----------
    url : str
        URL del archivo.
    dest : Path
        Ruta de destino.

    Raises
    ------
    OSError
        Si el archivo no se completa tras ``MAX_ATTEMPTS`` intentos, o si su tamaño
        no coincide con el anunciado por el servidor.
    """
    if dest.exists() and dest.stat().st_size > 0:
        print(f"  [omitido] {dest.name}")
        return
    partial = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, MAX_ATTEMPTS + 1):
        try:
            expected = _fetch(url, partial)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as error:
            print(f"  [reintento {attempt}/{MAX_ATTEMPTS}] {dest.name}: {error}")
            time.sleep(RETRY_WAIT_S * attempt)
            continue
        size = partial.stat().st_size
        if expected is not None and size != expected:
            raise OSError(f"{dest.name}: {size} bytes, el servidor anunció {expected}")
        partial.replace(dest)
        print(f"  [ok] {dest.name} ({size / 2**20:.1f} MB)")
        return
    raise OSError(f"{dest.name}: no se completó tras {MAX_ATTEMPTS} intentos")


def _parse_args() -> argparse.Namespace:
    """Argumentos de línea de comandos."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True, help="Carpeta de destino.")
    parser.add_argument(
        "--n-subjects", type=int, default=3, help="Sujetos a descargar; 0 = todos."
    )
    parser.add_argument("--url", default=DEFAULT_URL, help="Directorio remoto.")
    return parser.parse_args()


def main() -> None:
    """Descarga los primeros ``--n-subjects`` sujetos completos."""
    args = _parse_args()
    out = args.out.resolve()
    if (Path.cwd() / "data").resolve() in out.parents or out.name == "data":
        raise SystemExit(
            "Descarga fuera de data/: 'ingest' es quien escribe en data/raw."
        )
    base_url = args.url.rstrip("/") + "/"
    subjects = complete_subjects(list_links(base_url))
    if not subjects:
        raise SystemExit(f"Sin archivos sub-*_EO/EC.(set|fdt) en {base_url}")
    selected = list(subjects.items())
    if args.n_subjects > 0:
        selected = selected[: args.n_subjects]
    out.mkdir(parents=True, exist_ok=True)
    print(
        f"{len(subjects)} sujetos completos en el servidor; descargando {len(selected)}"
    )
    for i, (subject, files) in enumerate(selected, 1):
        print(f"[{i}/{len(selected)}] {subject}")
        for name in files:
            download_file(urllib.parse.urljoin(base_url, name), out / name)


if __name__ == "__main__":
    main()
