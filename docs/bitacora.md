# Bitácora de Fase de Hilbert del EEG en bandas canónicas

<!-- Este archivo es del proyecto: la plantilla lo crea una vez y no lo vuelve a
     tocar. Una entrada por experimento o corrida que cambie resultados, la más
     reciente arriba. -->

## 2026-11-27: piloto válido en LEMON y diagnóstico espectral por banda

- **Qué se hizo y con qué parámetros:** `run` con la configuración por omisión sobre
  3 sujetos de LEMON (6 registros), tras corregir los cortes. 27.6 min en total,
  incluidos los 6 mapas.
- **Datos:** sub-010002, sub-010003 y sub-010004, EO y EC; 471 a 480 s útiles en 8 o
  9 segmentos por registro, que coinciden con los bloques de un minuto del protocolo.
- **Qué se observó:** `control` entre 0.049 y 0.051. Nulo A entre 4 y 8 % en todas
  las bandas. Nulo B: alfa 11 % (EO) frente a 20 % (EC); delta y theta 6 a 8 %; beta
  ~24 % en ambas condiciones, como en S079. Para diagnosticar beta sin repetir la
  corrida, cada fila guarda ahora la altura del pico de *specparam* en su banda, los
  parámetros aperiódicos y el r² del ajuste. `ingest` omite lo ya convertido.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** nuevo; antecede a la corrida completa de 202 sujetos.

## 2026-11-27: los cortes de EEGLAB son puntuales

- **Qué se hizo y con qué parámetros:** el piloto con 3 sujetos de LEMON usó solo
  60 s de ~477 s por registro. En EEGLAB, la duración de un `boundary` es la cantidad
  de datos quitados, no un tramo presente; el código la excluía como intervalo. Ahora
  `boundary` es un corte puntual (también para el *notch*) y solo `bad*` y `edge*`
  excluyen intervalos. Montaje `colin27_1005`, porque `standard_1005` es obsoleto
  desde MNE 1.13.
- **Datos:** sub-010002, sub-010003 y sub-010004 de LEMON, EO y EC; prueba de ida y
  vuelta con cortes sintéticos con duración.
- **Qué se observó:** en el piloto, `control` entre 0.046 y 0.055 (calibración
  correcta). Sus fracciones se descartan por usar solo el 13 % de la señal. Con la
  corrección, la prueba sintética conserva 120 de 120 s.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** corrección; invalida el piloto anterior, que debe repetirse.

## 2026-11-27: análisis por segmentos contiguos

- **Qué se hizo y con qué parámetros:** el preprocesamiento de LEMON deja marcas
  `boundary` donde quitó tramos (sub-010002, EC: 250 Hz, 477 s, 247 anotaciones entre
  cortes y marcadores). Filtro, Hilbert, sustitutos, ventanas y PSD de Welch pasan a
  calcularse dentro de cada segmento contiguo; se descartan los menores de 4 s.
  `run` guarda una parte por registro y reanuda.
- **Datos:** prueba de ida y vuelta `.set` → BIDS → lectura con cortes sintéticos;
  S079 sin cortes como control de regresión.
- **Qué se observó:** los cortes sobreviven el ingreso y los marcadores de tarea no
  parten la señal. S079 da los mismos resultados que en la entrada siguiente.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** corrección de método antes de la primera corrida sobre LEMON.

## 2026-11-27: canonicidad de fase en S079, contra los nulos A y B

- **Qué se hizo y con qué parámetros:** `phase_canonicity run` con la configuración
  por omisión (Butterworth 4 con filtfilt, ventanas de 2 s con paso de 1 s, 19
  sustitutos por canal y nulo, semilla 42).
- **Datos:** sujeto S079 de *EEG Motor Movement/Imagery* (PhysioNet), corridas R01
  (ojos abiertos) y R02 (ojos cerrados), 64 canales a 160 Hz, 1 min cada una.
- **Qué se observó:** controles en ~5 %. Contra el nulo A (mismo espectro), todas las
  bandas entre 3 y 9 %: la canonicidad la explica el espectro. Contra el nulo B (fondo
  aperiódico), delta y theta en azar; alfa pasa de 7 % (ojos abiertos) a 22 % (ojos
  cerrados), y crece con la altura del pico alfa (ρ = 0.74). Beta alto en ambas
  condiciones (21 a 24 %), pendiente de revisar el ajuste aperiódico sin rodilla.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** nuevo; repite con el pipeline final un análisis exploratorio de 99 sustitutos.

## AAAA-MM-DD: título breve

- **Qué se hizo y con qué parámetros:**
- **Datos:** de dónde salieron y qué versión.
- **Qué se observó:**
- **Quién:**
- **Tipo:** repetición de una entrada anterior, o algo nuevo.
