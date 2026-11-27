"""Publica una versión en un solo paso: número, cita, requisitos, pruebas y etiqueta.

Cada paso depende del anterior y el script se detiene en el primero que falle,
siempre antes de etiquetar. Existe porque publicar a mano, con varios comandos,
dejó dos veces una etiqueta cuyo paquete declaraba otra versión.

Uso, desde la raíz del repositorio, con los cambios de la versión ya hechos:
    uv run python .standard/tools/release.py 0.1.3 "Qué cambia en esta versión"
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def run(*command: str) -> None:
    """Ejecuta un paso; si falla, detiene la publicación."""
    print(f"\n-> {' '.join(command)}", flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def tag_exists(tag: str) -> bool:
    """True si la etiqueta ya existe en el repositorio local."""
    output = subprocess.run(
        ["git", "tag", "--list", tag],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    return bool(output.stdout.strip())


def tag_published(tag: str) -> bool:
    """True si la etiqueta ya existe en el remoto origin, aunque se haya borrado aquí."""
    output = subprocess.run(
        ["git", "ls-remote", "--tags", "origin", f"refs/tags/{tag}"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    return bool(output.stdout.strip())


def commit(message: str) -> None:
    """Commit con los hooks de pre-commit.

    Si no hay nada que commitear, el commit con esta versión ya existe, por ejemplo
    tras una corrida interrumpida, y se sigue a la etiqueta. Si un hook corrige
    archivos, se agregan y se reintenta una vez; si falla sin corregir, se detiene.
    """
    run("git", "add", "-A")
    unchanged = subprocess.run(
        ["git", "diff", "--cached", "--quiet"], cwd=ROOT, check=False
    )
    if unchanged.returncode == 0:
        print(
            "\nNo hay cambios que commitear: el commit con esta versión ya existe.",
            flush=True,
        )
        return
    command = ["git", "commit", "-m", message]
    if subprocess.run(command, cwd=ROOT, check=False).returncode == 0:
        return
    if (
        subprocess.run(["git", "diff", "--quiet"], cwd=ROOT, check=False).returncode
        == 0
    ):
        raise subprocess.CalledProcessError(
            1, command
        )  # un hook falló sin corregir nada
    print(
        "\nUn hook corrigió archivos; se agregan y se reintenta el commit.", flush=True
    )
    run("git", "add", "-A")
    run(*command)


def main(args: list[str]) -> int:
    """Corre la publicación completa y devuelve 0 solo si todo se subió."""
    if len(args) != 2 or not re.fullmatch(r"\d+\.\d+\.\d+", args[0]):
        print(__doc__)
        return 2
    version, message = args
    tag = f"v{version}"
    try:
        published = tag_published(tag)
    except subprocess.CalledProcessError:
        print("No se pudo consultar el remoto origin, y publicar lo necesita.")
        return 1
    if published:
        print(f"{tag} ya está publicada en GitHub. Una etiqueta publicada no se mueve:")
        print("usa la versión siguiente.")
        return 1
    if tag_exists(tag):
        print(f"{tag} existe solo en tu máquina, de una publicación interrumpida.")
        print(f"Bórrala con 'git tag -d {tag}' y vuelve a correr.")
        return 1
    try:
        run("uv", "version", version)
        run("uv", "run", "python", ".standard/tools/sync_citation.py")
        run("uv", "run", "python", ".standard/tools/export_requirements.py")
        run("uv", "run", "pytest", "-q")
        commit(message)
        run("git", "tag", "-a", tag, "-m", message)
        run("git", "push")
        # Explícito, no --follow-tags: si GitHub ya tuviera la etiqueta, --follow-tags
        # la omitiría en silencio; así, el rechazo detiene la publicación.
        run("git", "push", "origin", f"refs/tags/{tag}")
    except subprocess.CalledProcessError as error:
        step = " ".join(error.cmd)
        if tag_exists(tag):
            print(
                f"\nSe detuvo en: {step}. {tag} existe solo en tu máquina; al corregir,"
            )
            print(f"sube con: git push origin {tag}")
        else:
            print(
                f"\nSe detuvo en: {step}. No se creó {tag}: corrige y vuelve a correr."
            )
        return 1
    print(f"\nPublicada {tag}.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
