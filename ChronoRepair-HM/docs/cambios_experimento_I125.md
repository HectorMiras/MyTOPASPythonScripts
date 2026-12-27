# Implementación del experimento I-125 + nanopartículas de oro en ChronoRepair-HM

Documento para el equipo original de ChronoDNARepair. Describe cómo se usa el paquete para simular
la irradiación de células MDA-MB-231 con semillas oftálmicas de I-125 y nanopartículas de oro, qué
ha cambiado en esa implementación y qué resultados da. Los cambios del núcleo están en un
documento aparte, `cambios_nucleo_chronorepair.md`.

- **Referencia "antes"**: commit `2abf860` (22-09-2025). **"Después"**: rama `dev`, commit `1ecb62a` (24-12-2026).
- Ficheros: `examples/I125_cellsnp_exposure.py`, `examples/experiment_config.py` (nuevo),
  `examples/I125_cellsnp_exposure.ini` y `examples/I125_cellsnp_exposure_standard.ini` (nuevos),
  `docs/sf_error.py` (nuevo). En el repositorio padre: `dnadamage_sdd_manager.py` y
  `analize_cell_sim_results.py`.
- Las cifras salen de los registros de commit y de `docs/resultados_I125_nanoparticulas.md`. No se
  han vuelto a ejecutar para este documento.

---

## 1. Qué se simula

| | |
|---|---|
| Línea celular | MDA-MB-231 (p53 R280K) |
| Fuente | I-125, semivida 59,39 d, tasa exponencial, exposición de 24 h |
| Dosis | 3,55 Gy acumulados (tope por célula); dosis leída 3,521–3,530 Gy |
| Daño | TOPAS-nBio; SDD en `cellN/runM/`, 100 runs por célula |
| Escenarios | control sin NP y 4 con NP de oro de 15 nm: dos concentraciones (`cell1`, `cell5`), cada una dispersa y agregada |
| Muestra | 80 células de TOPAS × 10 repeticiones del modelo por escenario |
| Rejilla temporal | 0–312 h, pasos de 1 h, luego 3 h, luego 12 h (89 puntos) |
| Ciclo | duplicación medida de 65 h; G1 0,426 · S 0,297 · G2 0,212 · M 0,065 |
| Dato experimental | SF = 0,56 a 0 mg/mL y 3,55 Gy (un único punto) |

---

## 2. Qué ha cambiado respecto a la versión anterior

### Estructura

- **Parámetros fuera del código.** El script no contiene ningún parámetro: se pasa un INI como
  argumento obligatorio. `experiment_config.py` valida cada valor al cargarlo, nombrando la clave
  si falla. Rechaza, entre otras cosas, modelos desconocidos, rejillas no crecientes, fracciones de
  ciclo que no suman 1 y umbrales no monótonos. También calcula lo que necesita el núcleo:
  umbrales absolutos (base × factor), `q` a partir de `misrejoins_at_half_lethality`, la lista de
  tiempos y la tasa de cada célula. La configuración completa se copia al final del resumen de cada
  ejecución. Se verificó bit a bit contra el script anterior: 80 células, 0 diferencias.
- **Paralelismo**: cada par (repetición, célula) se simula en un proceso (`RunSingleCell` +
  `multiprocessing`). La semilla de cada célula es determinista:
  `base_seed + 1000003·rep + 10007·célula`.
- **Selección de runs compartida** (repositorio padre): la dosis y el daño se calculan ahora sobre
  la misma muestra de runs (`select_run_dirs`). Antes cada uno elegía la suya.

### Dosis y tasa

| Antes | Ahora |
|---|---|
| Sin tope (`maxDose = -1`); cada célula recibe toda su dosis de TOPAS | Tope por célula, proporcional a su propia dosis, con la media del grupo en `maximum_dose_Gy`. Así la dosis queda igualada entre escenarios y se conserva la dispersión entre células. |
| Una sola tasa inicial, calculada con la dosis media | Una tasa por célula (`per_cell = true`). Con la tasa media, el daño de las células por encima de la media quedaba con tiempo 1e20 y no se simulaba. |
| El tope se comprobaba después de leer cada run | Se comprueba antes de leerla (`_get_run_dose`), así que ya no se supera. |
| Rejilla de 0 a 240 h | De 0 a 312 h |

### Destino celular

| Parámetro | Antes | Ahora | Justificación |
|---|---|---|---|
| Control G1/S (necrosis / apoptosis / arresto) | 20 / 16,8 / 8 | fuera de alcance (no actúa) | p53 R280K: la vía p53 → p21 → CDK2 *es* el control G1. Decidido antes del ajuste. |
| Control G2/M (necrosis / apoptosis / arresto) | 16 / 9,6 / 5 | 48 / 24 / 15 | Arresto en 10–20 DSB según la literatura (Krempler 2007, Deckbar 2007). Los umbrales de muerte mantienen la proporción con el de arresto; esto es una decisión de modelado. |
| Catástrofe mitótica | umbral duro, M > 6 | `p = 1−(1−q)^M`, modo `per_misrejoin` | Ver el documento del núcleo, §2 |
| Ventana de integración G1/S y G2/M | — | 4 h / 1 h | Activación lenta de G1/S y rápida de G2/M (Deckbar, Jeggo y Löbrich 2011) |
| Duraciones de estadio | 27,7 / 19,3 / 13,8 / 4,15 h | derivadas de la duplicación (65 h) y las fracciones | El mismo origen, ahora explícito |
| Criterio de colonia | viva al final | viva, con ≥ 1 mitosis completada y sin mala reunión letal pendiente | Con esta configuración no cambia nada (ver §4) |

### Calibración

**Solo se ajusta un parámetro**, `misrejoins_at_half_lethality`, contra el único dato experimental.
Todo lo demás se mide o se toma de la literatura.

| Modelo de DSB | M_half | q | SF (800 células) |
|---|---|---|---|
| `standard` (en el que descansan los resultados) | 9,0 ± 0,5 | 0,0741 | 0,5550 ± 0,024 |
| `foci_cycle` (sin validar) | 2,3 ± 0,1 | 0,2602 | 0,5625 ± 0,019 |

`q` no se puede trasladar de un modelo a otro: usar la `q` de uno con el otro mueve la
supervivencia ≈ 0,18. **Ojo: el INI por defecto (`I125_cellsnp_exposure.ini`) lleva `foci_cycle`**,
y `standard` tiene su propio fichero.

### Error estadístico

Las 10 repeticiones usan **el mismo** daño: llegar al tope consume 93–98 de las 100 runs de cada
célula. Por eso `sd/√10` subestima el error a la mitad. El script descompone ahora el error en el
muestreo de células más la estocasticidad del modelo (`docs/sf_error.py`). En el control:
EEM = 0,0239, frente a 0,0120 con `sd/√10`. Con 80 células el suelo es ≈ 0,018 por punto, y **solo
baja con más células de TOPAS, no con más repeticiones**.

### Salidas nuevas

Además de lo que ya había (CSV de DSB restantes, causas y hora de muerte):

- Punto de control que decide el destino, con el instante y las DSB en ese momento.
- Mitosis completadas por célula.
- Malas reuniones por célula y repetición, separadas en intercromosómicas y totales
  (`chronorepair_misrejoins_*.csv`).
- EEM corregida.
- Aritmética de colonia (cuántas divisiones caben en la rejilla).

---

## 3. Resultados

**A dosis igualada, ningún escenario con nanopartículas se distingue del control.** Ocurre con los
dos modelos de reparación.

| Escenario | SF `standard` | Δ frente al control | SF `foci_cycle` | Malas reuniones/célula (`standard`) | Fracción intercromosómica f |
|---|---|---|---|---|---|
| control | 0,5550 ± 0,0239 | — | 0,5625 ± 0,0194 | 8,03 | 0,090 |
| cell1 disperso | 0,5813 ± 0,0197 | +0,85 σ | 0,5675 ± 0,0197 | 7,31 | 0,072 |
| cell1 agregado | 0,5763 ± 0,0239 | +0,63 σ | 0,5850 ± 0,0219 | 7,92 | 0,089 |
| cell5 disperso | 0,5375 ± 0,0237 | −0,52 σ | 0,5662 ± 0,0228 | 8,02 | 0,090 |
| cell5 agregado | 0,5537 ± 0,0188 | −0,04 σ | 0,5813 ± 0,0214 | 8,15 | 0,091 |

- **La causa está en TOPAS.** El daño de entrada no se distingue entre escenarios:
  36,05–37,38 DSB/Gy y un 6,2–6,7 % de sitios con complejidad > 4. Las 62 262 nanopartículas están
  fuera del núcleo, a 17 nm o más de su borde.
- **La agregación no aumenta las malas reuniones.** Los dos modelos emparejan extremos por
  proximidad, así que esto descarta también un efecto de la disposición espacial del daño.
- **Predicciones registradas** antes de tener el dato, para un experimento planificado con
  irradiaciones semanales:
  - **Curva de dosis**: `−ln SF = 0,167·D`, sin hombro. Las malas reuniones crecen como D^1,005,
    es decir, se forman dentro de un mismo track.
  - **Brazo a dosis igualada y tasa 3,7× menor**: SF +0,05 (1,5 σ). Todo este efecto viene del 9 %
    de malas reuniones intercromosómicas, que bajan un 43 %.

---

## 4. Limitaciones que conviene conocer

1. **Un dato, un parámetro.** El punto de calibración ya no sirve como prueba: el modelo
   reproduce 0,56 por construcción.
2. **Un único mecanismo de muerte en la práctica.** Con G1/S apagado y los umbrales de muerte de
   G2/M fuera de alcance (la mediana de DSB en el instante decisivo es 1), el 100 % de las muertes
   en `standard` son catástrofe mitótica. No hay muerte en interfase.
3. **Faltan intercambios entre cromosomas.** Solo el 9 % de las malas reuniones son
   intercromosómicas, lo que da 0,18 dicéntricos por célula frente a 0,35–0,70 publicados. El 91 %
   son deleciones intersticiales pequeñas, así que `q` reparte entre ocho lesiones casi inocuas una
   letalidad que en realidad corresponde a ≈ 0,7 intercambios.
4. **Rejilla de 312 h**: da como mucho 4,8 divisiones (≈ 28 células). Una colonia contable necesita
   ≈ 50 células, unas 367 h. Las supervivientes llegan a ≈ 8,5 células.
5. **Los modelos de focos no están validados**: no funcionaban antes de diciembre de 2026.

---

## 5. Cómo reproducirlo

```bash
cd ChronoRepair-HM
../venv/bin/python examples/I125_cellsnp_exposure.py I125_cellsnp_exposure_standard.ini
```

Las rutas de daño del INI son absolutas y apuntan al equipo de cálculo local; los SDD de TOPAS no
están en el repositorio. Los resultados se escriben en `<damage_path>/<output_subdir>/`.

Para más detalle (en castellano):

- `docs/resultados_I125_nanoparticulas.md`: informe completo con figuras.
- `docs/modelo_destino_celular.md`: el modelo de destino celular y sus parámetros, con
  referencias.
- `docs/seccion_chronorepair_paper.md`: texto para el manuscrito.
