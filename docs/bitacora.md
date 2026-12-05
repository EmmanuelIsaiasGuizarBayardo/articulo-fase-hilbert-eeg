# Bitácora de Fase de Hilbert del EEG en bandas canónicas

<!-- Este archivo es del proyecto: la plantilla lo crea una vez y no lo vuelve a
     tocar. Una entrada por experimento o corrida que cambie resultados, la más
     reciente arriba. -->

## 2026-12-05: control de ráfagas para J

- **Qué se hizo y con qué parámetros:** J en LEMON superó a su sustituto FT en todas
  las bandas (alfa EC: 5.4 % frente a 0.6 %), pero el sustituto FT también destruye
  la no estacionariedad. Se agregó `envelope_surrogate`: sustituto FT cuya
  componente de banda lleva la envolvente lenta del dato (suavizado de 1 s,
  `fourier.envelope_s`), con el resto del espectro como sustituto ordinario. `group`
  agrega `j_vs_envelope` (Wilcoxon pareado unilateral).
- **Datos:** simulaciones; ruido 1/f con ráfagas de alfa sin determinismo, Rössler
  caótico y ruido estacionario tipo LEMON.
- **Qué se observó:** las ráfagas de ruido lineal inflan J frente al sustituto FT (2.8
  % frente a 0.6 % en ventanas de 30 s a 250 Hz; 20.6 % frente a 0.6 % en ventanas de
  10 s a 128 Hz), y el sustituto con envolvente lo explica (3.9 % y 21.5 %). El
  Rössler conserva su firma (J 0.42 frente a 0.79 del sustituto con envolvente).
  Con ruido estacionario, el nuevo sustituto queda en niveles de azar.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** nuevo; pendiente de correr en LEMON.

## 2026-12-05: índice J de fases de Fourier

- **Qué se hizo y con qué parámetros:** subcomando `fourier` con el índice J de
  Aguilar-Hernández et al. (2024), versión univariada (`s(t)` y `s(t+τ)`, τ = 1
  muestra), en ventanas de 30 s con paso de 15 s dentro de cada segmento contiguo, y
  en las frecuencias de cada banda. `group` agrega J contra el 1 %, J frente a su
  sustituto FT, ojos cerrados frente a abiertos y ρ intra-sujeto entre J y la
  canonicidad contra el nulo A.
- **Datos:** simulaciones; ruido 1/f^β, mapeo logístico y oscilador de Rössler.
- **Qué se observó:**
  1. Con fases independientes, la curva universal da 0.6 % de falsos positivos. En la
     versión univariada, el desfase acopla las fases de `s(t)` y `s(t+τ)`, y la misma
     curva deja pasar 1.3 a 4.3 % con ruido puro (alfa, 150 frecuencias), sin
     depender de β. Una curva calibrada con ruido blanco desfasado lo corrige (0.5 a
     0.8 %) y sigue siendo independiente del espectro; es la que usa `j_frac_sig`.
  2. Con espectros muy empinados, cortar la ventana crea una discontinuidad cuya fuga
     tiene fases ordenadas: el sustituto FT del Rössler da J = 0.75 frente a un umbral
     de 0.94, aunque es ruido lineal. Por eso cada canal lleva un sustituto FT de
     control cortado en las mismas ventanas.
  3. En la versión univariada, el mapeo logístico caótico da J ≈ 0.98, como en la
     Fig. 7a del artículo; J detecta con fuerza la dinámica regular y el Rössler
     (0.28 frente a 0.75 de su sustituto).
  4. Con ruido tipo LEMON (1/f^1.4, pasabanda de 1 a 45 Hz, 8 bloques de 60 s), la
     curva univariada da a lo más 1.2 % y el sustituto ~1 %; la universal, hasta 3.8 %.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** nuevo; métodos para discutir con el Dr. Müller.

## 2026-12-05: edad en LEMON

- **Qué se hizo y con qué parámetros:** `phase_canonicity group` con
  `metadata.path` apuntando al archivo de metadatos de LEMON
  (`META_File_IDs_Age_Gender_Education_Drug_Smoke_SKID_LEMON.csv`, mismos
  identificadores que el EEG). Grupo mayor: intervalo de edad desde 55 años. Mann-Whitney
  mayor frente a joven con Holm, repetido sin los 12 sujetos con prueba de drogas
  positiva (4 con benzodiacepinas), y regresión de la canonicidad contra pico y
  grupo con 5000 permutaciones.
- **Datos:** corrida del 2026-11-29 con el nulo B corregido; 137 jóvenes (20 a 40
  años) y 65 mayores (55 a 80 años).
- **Qué se observó:** el exponente aperiódico baja con la edad (mediana 1.45 frente a
  1.19 con ojos cerrados, 1.41 frente a 1.08 con ojos abiertos; biserial −0.72 y
  −0.80), como anticipó el Dr. Müller. La canonicidad alfa baja con la edad (35 %
  frente a 22 % con ojos cerrados) y la beta sube (16 % frente a 22 %), igual que la
  altura de sus picos. El pico explica ~60 % del efecto de edad; el resto sigue
  significativo (p de permutación entre 0.003 y 0.035). Sin cambios al excluir drogas.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** nuevo.

## 2026-11-29: el nulo B conserva el filtrado del preprocesamiento

- **Qué se hizo y con qué parámetros:** el espectro del nulo B pasa a ser, frecuencia
  por frecuencia, el mínimo entre la PSD medida y el ajuste aperiódico
  (`specparam.null_b: peak_free`). El ajuste quita los picos; la PSD conserva lo que
  el preprocesamiento atenuó. La variante anterior queda como `null_b: aperiodic`, y
  cada fila registra cuál se usó.
- **Datos:** simulación de ruido 1/f sin oscilación, 32 canales de 240 s, con y sin
  el pasabanda de 1 a 45 Hz de LEMON; solo banda delta, 9 sustitutos.
- **Qué se observó:** sin filtro, delta contra el nulo B da 5.2 %. Con el pasabanda y
  el nulo anterior, 7.0 %, el mismo exceso que en LEMON (8 %); el nulo A queda en
  4.7 % en ambos casos. Con el nulo corregido, 5.4 %. El exceso de delta en LEMON era
  un artefacto del nulo B, no oscilación.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** corrección; invalida las fracciones contra el nulo B de la corrida del
  2026-11-29, que debe repetirse.

## 2026-11-29: análisis de grupo de LEMON

- **Qué se hizo y con qué parámetros:** `phase_canonicity group` sobre la corrida
  completa. Unidad de inferencia: el sujeto (mediana sobre sus canales). Wilcoxon de
  una muestra contra el 5 % de azar, Wilcoxon pareado entre ojos cerrados y abiertos,
  y ρ de Spearman intra-sujeto entre canales; Holm por familia de pruebas.
- **Datos:** `2026-11-29_canonicity.csv` (202 sujetos, 404 registros, 97 088 filas) y
  `2026-11-29_canonicity_map.csv` (20 registros).
- **Qué se observó:** contra el fondo aperiódico (nulo B), alfa con ojos cerrados
  tiene mediana de 32 % de ventanas canónicas (10 % con ojos abiertos; diferencia
  pareada de 16 puntos, p_holm < 10⁻²⁹) y beta 13 a 18 %; theta queda en azar. La
  canonicidad sigue al pico espectral dentro de cada sujeto (ρ mediana 0.76 alfa EC,
  0.56 a 0.62 beta) y no al r² del ajuste (ρ entre −0.19 y 0). Alfa es máxima en la
  región occipitoparietal y beta en las regiones centrales de ambos hemisferios,
  topografía del ritmo sensoriomotor. Contra el mismo espectro (nulo A), alfa y beta
  quedan apenas sobre el azar (6.5 a 7 %). Rice se cumple en alfa y theta; difiere
  ~20 % en beta y delta.
- **Pendiente:** delta da 8 % contra el nulo B en el 98 % de los sujetos, pero no
  supera al nulo A ni sigue a ningún pico. Hipótesis: el pasa-altas de 1 Hz de LEMON
  angosta la banda delta real frente a un nulo aperiódico sin ese filtro.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** nuevo.

## 2026-11-29: corrida completa de LEMON

- **Qué se hizo y con qué parámetros:** `phase_canonicity run` con la configuración
  por omisión y `n_jobs: 12`; 8 h para 404 registros. Las partes calculadas con el
  árbol sucio (`n_jobs` editado sin commit) se borraron y se recalcularon.
- **Datos:** 202 sujetos completos de LEMON (EEG preprocesado, 56 a 61 canales,
  mediana de 476 s útiles por registro, 8 a 16 segmentos).
- **Qué se observó:** `control` promedia 0.0501. Dos SHA: f93dce2 para los 4
  registros de sub-010002 y sub-010003, y ec2ae34 para el resto; entre ellos solo
  cambia `n_jobs`, que no altera los resultados porque cada canal tiene su
  subsemilla.
- **Quién:** Emmanuel Isaías Guízar Bayardo.
- **Tipo:** nuevo.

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
