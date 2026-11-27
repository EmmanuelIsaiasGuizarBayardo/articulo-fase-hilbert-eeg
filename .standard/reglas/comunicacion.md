<!-- Archivo del estandar DUNNE, generado por la plantilla. No se edita aqui:
     se actualiza con 'uvx copier update --trust'. -->

# Módulo: comunicación del código

Aplica a todo proyecto. Recoge las recomendaciones del CommKit del MIT (MIT
Communication Lab, s. f.-a, s. f.-b, s. f.-c) y lo aplicable de la guía de estilo de
Python de Google (Google, s. f.). El código se escribe para quien lo usará después,
empezando por ti mismo dentro de dos semanas.

## Nombres

- **REGLA DURA.** El código va en inglés: identificadores, módulos, scripts y pruebas.
  Lo que lee una persona va en español: *docstrings*, comentarios, documentación y
  mensajes de error. El paquete se llama como el proyecto, que es un nombre propio.
- Los documentos y los datos se nombran en el idioma de su contenido; las carpetas
  usan los nombres convencionales del ecosistema (`src`, `tests`, `docs`, `data`).
- Un proyecto existente escrito en español conserva su idioma: la consistencia interna
  pesa más que la regla, y se migra solo si se reescribe.
- Variables y clases son sustantivos; funciones, verbos. Si una función no admite un
  verbo simple, hace demasiado y se divide. El largo del nombre crece con su alcance.
- Sin números mágicos: una constante con nombre (`CHI2_CRITICAL_05 = 3.841`) o un
  parámetro en un archivo de configuración. Lo que cambia entre corridas nunca vive en
  el código.
- La notación matemática corta (`X`, `y`, `fs`) se permite cuando sigue a una
  referencia, que se cita en el *docstring*.

## Comentarios y docstrings

- **REGLA DURA.** Toda función, clase y módulo públicos llevan *docstring* en estilo
  NumPy. Ruff lo verifica; las pruebas quedan exentas.
- Un comentario explica el porqué, nunca el qué. Si hace falta explicar el qué, se
  renombra o se reestructura el código.
- Un TODO dice qué falta, por qué y quién: `# TODO(@usuario): ...`.
- Un comentario desactualizado engaña más que su ausencia: se corrige en el mismo
  commit que el código.

## Estructura del código

- Funciones cortas, que hacen una cosa. Ruff marca la complejidad excesiva y las
  funciones de más de 50 sentencias.
- Excepciones específicas y con el valor que falló (`ValueError(f"fs debe ser > 0, no
  {fs}")`). Nunca `except Exception` sin volver a lanzarla; Ruff lo marca.
- `assert` solo en pruebas. Los invariantes físicos (una frecuencia de muestreo, un
  conteo, una duración) se validan con una excepción explícita, porque `python -O`
  elimina los `assert`.
- Nada de argumentos mutables por omisión (`def f(x=[])`); Ruff lo marca.
- Todo error encontrado se convierte en una prueba antes de corregirlo.

## Archivos

- Nombres sin espacios ni acentos. Fechas en formato ISO, `AAAA-MM-DD`, que el sistema
  ordena solo; números con ceros a la izquierda (`01` a `10`); versiones con `_v2`,
  nunca `_final`.
- Lo más importante va primero en la ruta: la carpeta y el nombre se leen como una
  frase que identifica el archivo.
- Rutas relativas a la raíz del proyecto, nunca absolutas.

## README

- **REGLA DURA.** El README empieza por el problema que resuelve el proyecto, y después
  dice dónde está cada cosa, para que quien llega encuentre lo importante sin recorrer
  carpetas. La prueba de gobernanza no deja pasar una marca `[COMPLETAR: ...]` sin llenar.

## Lista de verificación

- [ ] Los nombres nuevos están en inglés, y los comentarios explican el porqué.
- [ ] Ningún parámetro que cambia entre corridas está escrito en el código.
- [ ] El README empieza por el problema y su mapa coincide con las carpetas reales.

## Referencias

Google. (s. f.). *Google Python style guide*. https://google.github.io/styleguide/pyguide.html

MIT Communication Lab. (s. f.-a). *Coding and comment style*. Massachusetts Institute of
Technology. http://mitcommlab.mit.edu/eecs/commkit/coding-and-comment-style/

MIT Communication Lab. (s. f.-b). *Coding mindset*. Massachusetts Institute of
Technology. http://mitcommlab.mit.edu/eecs/commkit/coding-mindset/

MIT Communication Lab. (s. f.-c). *File structure*. Massachusetts Institute of
Technology. http://mitcommlab.mit.edu/eecs/commkit/file-structure/
