# Fase de Hilbert del EEG en bandas canónicas

Canonicidad de la fase de Hilbert del EEG filtrado, calibrada contra modelos nulos.

## Qué problema resuelve

Casi toda medida de sincronía de fase en EEG (PLV, PAC, reinicio de fase) filtra en
una banda clásica y toma el ángulo de la señal analítica como fase. Ese ángulo solo es
interpretable si el par amplitud-fase es canónico (Chavez et al., 2006), y nadie lo
verifica contra un modelo nulo. Este proyecto mide, por banda y por estado, en qué
fracción del tiempo la fase de Hilbert del EEG cumple el criterio de banda angosta
mejor que dos nulos: ruido con el mismo espectro y ruido con solo el fondo aperiódico.

Se sabe que funciona porque un sustituto tratado como dato cae en el 5 % esperado
(columna `control`), y porque la probabilidad de frecuencia instantánea negativa
coincide con la forma cerrada de Rice (1948); ambas cosas se prueban en
`tests/test_phase_canonicity.py`.

## Dónde está cada cosa

| Carpeta | Qué contiene | ¿Es tuya? |
|---|---|---|
| `src/articulo_fase_hilbert_eeg/` | El código, como paquete instalable; el análisis completo vive en `phase_canonicity.py` | Sí |
| `configs/` | Parámetros de cada corrida (`phase_canonicity.yaml`) | Sí |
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

## Uso

Los parámetros están en `configs/phase_canonicity.yaml`. Desde la raíz del proyecto:

```
uv run python tools/download_lemon.py --out RUTA_FUERA_DEL_PROYECTO --n-subjects 3
uv run python -m articulo_fase_hilbert_eeg.phase_canonicity ingest --source-dir RUTA --pattern "sub-*_{ACQ}.set" --acq eo=EO ec=EC --line-freq 50
uv run python -m articulo_fase_hilbert_eeg.phase_canonicity run
uv run python -m articulo_fase_hilbert_eeg.phase_canonicity figures
uv run python -m articulo_fase_hilbert_eeg.phase_canonicity fourier
uv run python -m articulo_fase_hilbert_eeg.phase_canonicity group
```

`tools/download_lemon.py` baja el EEG preprocesado de LEMON fuera del proyecto,
reanudable y solo con sujetos completos; `ingest` convierte el dataset original a BIDS-EEG en `data/raw/` una sola vez y no
sobrescribe; `run` analiza cada registro por segmentos contiguos, sin cruzar las marcas
`boundary` del preprocesamiento, y guarda una parte por registro en
`results/phase_canonicity/parts/` en cuanto termina: si se interrumpe, volver a
correrlo omite lo hecho. Al final une las partes en CSV fechados, con la semilla, el
SHA y el estado del árbol en sus columnas `run_*`; `figures` genera los
PDF con `figuras-cientificas` y su revisión de daltonismo; `group` hace la estadística
por sujeto (Wilcoxon contra el azar y entre condiciones, ρ intra-sujeto, Holm) y las
figuras de grupo; si `metadata.path` existe, agrega la comparación por edad, y si hay
resultados de `fourier` (índice J de fases de Fourier, con un sustituto de control),
las pruebas de J y su relación con la canonicidad.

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
