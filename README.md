# Fase de Hilbert del EEG en bandas canónicas

Canonicidad de la fase de Hilbert del EEG filtrado, calibrada contra modelos nulos.

## Qué problema resuelve

[COMPLETAR: qué problema resuelve este proyecto, para quién, y cómo se sabe que
funciona. Este README empieza por aquí para que quien llegue entienda primero el
porqué.]

## Dónde está cada cosa

| Carpeta | Qué contiene | ¿Es tuya? |
|---|---|---|
| `src/articulo_fase_hilbert_eeg/` | El código, como paquete instalable | Sí |
| `tests/` | Tus pruebas | Sí |
| `tools/` | Tus scripts de apoyo | Sí |
| `docs/` | Tu documentación | Sí |
| `data/raw/` | Datos crudos, idealmente en BIDS-EEG; nunca se editan ni se versionan | Sí |
| `data/processed/` | Derivados de los datos crudos; no se versionan | Sí |
| `notebooks/` | Exploración; sin lógica reutilizable | Sí |
| `results/` | Figuras y métricas; no se versionan | Sí |
| `.standard/` | Reglas, comandos, herramientas y pruebas del estándar | No: se actualiza con la plantilla |

Para empezar no necesitas abrir `.standard/`: los comandos de uso frecuente están en
`.standard/comandos.md`.

## Puesta en marcha

Requisitos: Git y [uv](https://docs.astral.sh/uv/). Funciona igual en Windows, Mac y Linux.

```
uv sync
uv run pre-commit install
```

`uv sync` crea `.venv`, instala desde `uv.lock` e instala el paquete en modo editable.

**Sin uv, solo con pip:**

```
python -m venv .venv
# Windows:    .venv\Scripts\activate
# Mac/Linux:  source .venv/bin/activate
pip install -r requirements.txt
pip install -e . --no-deps
```

## Importar desde libretas

El paquete está instalado en modo editable, así que no hace falta tocar `sys.path`:

```python
from articulo_fase_hilbert_eeg.reproducibility import set_seed, get_run_context
```

## Dependencias

`pyproject.toml` → `uv.lock` (fuente de verdad) → `requirements.txt` (export).

Para agregar una dependencia: `uv add <paquete>`. Al hacer commit, un hook regenera
`uv.lock` y `requirements.txt`; si los modifica, el commit se detiene a propósito y
basta con volver a agregar los archivos.

## Licencia

El código se distribuye bajo la licencia MIT (`LICENSE`).

## Créditos

Los roles de cada persona, en taxonomía CRediT, están en `CREDITS.md`. Para citar
el proyecto, GitHub genera la referencia desde `CITATION.cff` con el botón
**Cite this repository**. Para contribuir, ver `.github/CONTRIBUTING.md`.

## Estándar DUNNE

Este proyecto nació de la plantilla DUNNE. Las reglas que le aplican están en
`.standard/reglas/` y los comandos de uso frecuente en `.standard/comandos.md`.
`AGENTS.md` le entrega ese contexto a Claude Code y a la mayoría de los
asistentes de código.

Para traer las mejoras más recientes del estándar, con el árbol de trabajo limpio:

```
uvx copier update --trust
uv sync
uv run python .standard/tools/export_requirements.py
```

La actualización no toca el entorno, por eso `uv sync` va después.
