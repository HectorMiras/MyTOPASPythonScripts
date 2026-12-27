# Cambios introducidos en el núcleo de ChronoDNARepair (fork ChronoRepair-HM)

Documento para el equipo original de ChronoDNARepair. Resume qué se ha modificado en el paquete
`ChronoDNARepair/` y por qué, para que podáis evaluar cada cambio.

- **Referencia "antes"**: commit `2abf860` (22-09-2025), último estado antes del trabajo con Claude Code.
- **Referencia "después"**: rama `dev`, commit `1ecb62a` (24-12-2026).
- **Copia original importada del repositorio de alejandrobertolet**: commit `ff0c9b4` (05-06-2025).
- Diff del núcleo: `git diff 2abf860 1ecb62a -- ChronoRepair-HM/ChronoDNARepair`
  (5 ficheros: `processes.py`, `running.py`, `models.py`, `custom_simulator.py`, `induction/damage.py`).

Las cifras de verificación salen de los mensajes de commit y de `CLAUDE.md`. **No se han vuelto
a ejecutar para este documento**, porque los ficheros de daño de TOPAS no están en el repositorio.
Lo único comprobado aquí es que el paquete se importa y que `Clock` y `Diffusion` se comportan
como se describe.

---

## 0. Cambios previos al trabajo con Claude Code (jun–sep 2025)

Respecto a la copia importada (`ff0c9b4`), ya había adaptaciones locales menores:

- `running.py`: lectura de subdirectorios numerados con cualquier prefijo (`_get_numbered_dirs`),
  `TimeOfDeath` añadido a la salida de célula, y rutas de imágenes y CSV movidas a `temp/`.
- `output.py`: `WriteCSV` con carpeta por defecto y `plt.show()` desactivado.
- `damage.py`: `getDamageCount()` y `plotComplexityDistribution` devolviendo un dict.
- `repair/custom_simulator.py` (nuevo): `CustomSimulator`, que lee el daño con estructura
  `cellN/runM/` (una célula de TOPAS por célula simulada).

`processes.py` y `models.py` estaban sin tocar respecto al original.

---

## 1. Correcciones de defectos (cambian resultados)

| # | Dónde | Defecto | Corrección | Efecto medido |
|---|---|---|---|---|
| 1 | `processes.py`: `RepairStandard`, `RepairThroughFoci`, `RepairThroughCycle` | La deduplicación de parejas borraba la fila del extremo emparejado pero no su columna, y no comprobaba si `i` ya estaba usado. Un extremo podía acabar en dos parejas aceptadas. | Vector `matched`; cada extremo entra en una pareja como máximo. | `standard` con daño real: 1,1 % de las parejas, pero **12,9 % de las malas reuniones** eran espurias (71 de 550, en 45 de 80 células). Tras corregir: 0. |
| 2 | `processes.py`: `RepairThroughFoci` | El foco nace en `'Notformed'` y nunca pasaba a `'Ongoing'`, así que ningún foco reparaba. | Promoción copiada de `RepairThroughCycle`. | `foci_nocycle` pasaba de SF 0,00 a 0,69 (80 células). |
| 3 | `models.py`: `DSBRepairModel` (`foci_nocycle`) | `sigmaDistance = 0` por defecto, así que `exp(-d²/2σ²)` daba 0 (o nan) y no se formaba ningún foco. | 0,25 µm, el valor de los otros dos modelos. | Necesario para que funcionara el n.º 2. |
| 4 | `processes.py`: `GetRepairMechanism` (`foci_cycle`) | En S/G2 el recurso a MMEJ calculaba `p` pero no devolvía `MMEJ`; además `stage == 'M'` comparaba un entero con una cadena. | Se añade el `return MMEJ` que ya tiene la rama G0/G1; se compara con `M`. | `foci_cycle` pasaba de SF 1,00 a 0,78 en pruebas cortas. |
| 5 | `running.py`: `InitializeNewTracks`, `DoDiffusion`, `DoDSB/SSB/BDRepair` | Se usaba `Clock.CurrentTimeStep` (el intervalo **siguiente**). Con una rejilla que cambia de resolución, las lesiones se admitían dos veces (si la rejilla se hace más gruesa) o nunca (si se hace más fina), y los procesos integraban sobre el intervalo equivocado. | Nueva propiedad `Clock.ElapsedTimeStep` (el intervalo que acaba de cerrarse), usada en todos esos sitios. | En una rejilla uniforme no cambia nada. En la rejilla 1 h / 3 h / 12 h del caso I-125, la admisión de lesiones queda igual (la última lesión llega a las 20,9 h); cambia el paso que reciben la reparación y la difusión a las 48 h y a las 120 h. |
| 6 | `running.py`: `RunManager.__init__` | `outputs=[...]` como argumento mutable por defecto. `DoDSBRepair` quita `FOCI` de esa lista, y el cambio pasaba a los siguientes `RunManager` del mismo proceso. | `outputs=None` y copia propia en cada instancia. | El primer simulador de un proceso se comportaba distinto que los demás. |
| 7 | `running.py`: `_checkPosWithinNucleus` | Devolvía `None` en la rama "dentro". Solo funcionaba porque el único llamante comprueba `is False`. | `return True` explícito. | Ninguno ahora; evita fallos futuros. |
| 8 | `processes.py`: `EvolveOverCycle` | Devolvía `None` de forma implícita en un avance normal de estadio. | `return 0` explícito. | Ninguno. |

---

## 2. Cambio del comportamiento por defecto: catástrofe mitótica probabilística

**Este es el único cambio que altera los resultados de un script que no toque ningún parámetro
nuevo.**

- **Antes**: umbral duro en `CheckpointG2M`: `misrepaired > misrepairThresholdForMitoticCatastrophe`.
- **Ahora**: `p = 1 − (1 − q)^M`, donde M es el número acumulado de malas reuniones y
  `q = p_lethal_misrepair`. Si no se da `q`, se deriva del umbral antiguo para que `p = 0,5` con
  `M = umbral`.
- Nuevo parámetro `mitoticCatastropheMode`:
  - `'per_mitosis'` (por defecto): se sortea de nuevo en cada veredicto G2/M que se aplica.
    Como `1 − [(1−q)^M]^k = 1 − (1−q)^(M·k)`, una célula que llega k veces a mitosis se juzga como
    si llevara k·M malas reuniones. Medido: k ≈ 2,25, así que un umbral de 8,5 actúa como ≈ 3,7.
  - `'per_misrejoin'`: se sortea una sola vez por mala reunión, en el momento en que se forma
    (`RunManager._RegisterMisrepair`). La letalidad no depende entonces del número de divisiones.
    Es el modo que usa el caso I-125. Si falta el argumento `lethalMisrepair`, `CheckpointG2M`
    lanza `ValueError`.
- Medido sobre 240 células con las mismas semillas: umbral duro SF 0,600; `per_mitosis` 0,204;
  `per_misrejoin` 0,592. **Cambiar de modo obliga a recalibrar `q`.**

**Para vuestra evaluación**: si queréis conservar el comportamiento original por defecto, haría
falta un tercer modo `'threshold'` que fuera el valor por defecto. Hoy no existe.

---

## 3. Funcionalidad nueva opcional (no actúa con los valores por defecto)

- **Ventana de integración de los puntos de control** (`models.py`, `running.py`).
  `checkpointIntegrationWindowG1S` y `checkpointIntegrationWindowG2M`, en segundos, por defecto 0.
  Con una ventana > 0, el punto de control compara la media de DSB ponderada en el tiempo sobre
  `[t − ventana, t]` en lugar del valor instantáneo (`_RecordDamageHistory`, `_IntegratedDSB`).
  Motivo: el veredicto se aplica en un único instante, cuando vence la transición de estadio, y
  durante la irradiación el recuento de DSB oscila ≈ 6 entre horas consecutivas. Medido: el 67 %
  de las decisiones aplicadas cambiaría con un paso de diferencia. Con ventana 0 los resultados
  son idénticos a los de antes (80 células, 0 diferencias).
- **`CustomSimulator`** (`custom_simulator.py`):
  - `RunSingleCell()`: simula una célula y devuelve un dict serializable, lo que permite repartir
    las células entre procesos.
  - `maxDose` admite un dict `{célula: tope}`.
  - Se deja de leer una run si su dosis haría pasar a la célula de su tope. Antes se comprobaba
    después de leerla, así que el tope se superaba en hasta una run.
  - `doseratefunctionargsPerCell`: tasa de dosis propia de cada célula. Con una sola tasa
    calculada sobre la dosis media, las células por encima de la media agotaban `irradiationTime`
    antes de agotar su daño, y ese daño restante quedaba con tiempo 1e20 y no se simulaba nunca.
  - `TracingRunManager`: registra en qué punto de control, en qué instante y con cuántas DSB y
    malas reuniones se decidió el destino de la célula. Envuelve `DoCellCycle` sin modificarlo.

---

## 4. Contadores de diagnóstico (no cambian ningún resultado)

No hacen sorteos ni influyen en ninguna decisión. Se verificó que los resúmenes de 6 células con
las mismas semillas son idénticos línea a línea, salvo el bloque nuevo.

- `nInterChromosomeMisrepair` y `nUnknownChromosomeMisrepair`: separan las malas reuniones entre
  cromosomas distintos y las de cromosoma desconocido (`ChromosomeID` ausente).
- `nCompletedMitoses`: número de transiciones M → G1.
- `nLethalMisrepair`: malas reuniones sorteadas como letales (modo `per_misrejoin`).

Resultado relevante para el modelo, con `standard` (800 células, ≈ 6400 malas reuniones): **solo el
9,0 % une cromosomas distintos**. La mayoría unen DSB vecinas del mismo cromosoma, a menos de
1 kbp y entre 23 y 620 nm: son deleciones intersticiales, no intercambios. Con `foci_cycle` la
fracción es exactamente 0, porque el fallo se sortea por foco sin cambiar de pareja: 61 de 68
"malas reuniones" llevan el mismo `DSBid`.

---

## 5. Robustez y mantenimiento (sin efecto físico)

- `Clock._validateTimePoints()`: rechaza rejillas con menos de 2 puntos, no finitas o no
  estrictamente crecientes (un paso ≤ 0 anularía en silencio todas las probabilidades de
  reparación), y comprueba que las ventanas de admisión cubren todo el eje sin huecos ni solapes.
- `Diffusion`: `'subdiffusion'` pasa a llamarse **`'free_fixedends'`**. Ninguno de los dos modelos
  es subdifusivo: los dos dan el mismo paso browniano `sqrt(D·dt)`, y la única diferencia es que
  `free_fixedends` no mueve los extremos con `IsFixed`. El nombre antiguo sigue aceptándose, con
  `DeprecationWarning`. Un nombre desconocido lanza ahora `ValueError`, en vez de dejar
  `self.model` sin asignar y fallar más tarde con un `AttributeError`.
- `models.py`: se validan `mitoticCatastropheMode` y las ventanas (finitas y ≥ 0).
- `damage.py`: deja de forzar `matplotlib.use('TkAgg')` al importarse. Se respeta `MPLBACKEND` o
  un backend elegido antes, y se usa `Agg` si no hay pantalla. Antes, `plt.show()` se bloqueaba en
  ejecuciones por lotes.

---

## 6. Rendimiento (resultados idénticos bit a bit)

En el camino caliente, 3,74× más rápido: 80 células pasan de 89,5 s a 23,9 s, con el mismo
destino, causa, hora de muerte y hash SHA-256 de cada curva de DSB.

- `computeStrandBreaks`: `DSBMap` solo se construye para los pares de bases con lesión de cadena
  activa.
- `recomputeDamagesFromReadSites`: se elimina un segundo `computeStrandBreaks` idéntico en cada
  paso.
- `SubcomponentLesion` usa `__slots__`.

---

## 7. Defectos detectados y documentados, pero no corregidos

- **El destino se decide en un único instante**: el del vencimiento de la transición de estadio.
  Los veredictos de cualquier otro paso se descartan: medido, 74 veredictos mantenidos frente a
  7 aplicados en 3 células. La ventana de integración (§3) lo suaviza, pero no lo resuelve.
- **El arresto (`'Stalled'`) dura un paso y cuesta un ciclo**: la célula pasa a G0 sin actualizar
  `nextTransitionScheduledAt`, vuelve a G1 en el paso siguiente y tiene que recorrer un ciclo
  completo.
- **Código inalcanzable**:
  - La rama `fate == 'Continue'` de `DoCellCycle`, por lo que `MadeCheckpointG1S/G2M` vale `True`
    siempre.
  - Con `dsbmodel='standard'`, `chromosomeAberrations` no se rellena nunca, así que
    `if chromosomeAberrations > 0: return 'Apoptosis'` no se ejecuta.
- **Parámetros que no se leen**: `cycling`, todos los `sigma_*` de `cellpars` (las duraciones de
  estadio son exponenciales) y `oxygen_concentration` (llega a `RepairStandard`, que lo ignora).
- `RunManager.AddCellOutput` se llama fuera del bucle de `nRuns`, así que con `nRuns > 1` solo se
  registra la última célula.
- `Clock` ignora `timeOptions[1]` cuando se dan puntos de tiempo personalizados.
- `TimeOfDeath` puede quedar después del último punto de tiempo; esas células se cuentan como
  muertas.
- `RepairThroughFoci` asigna `repairPathway = 'NHEJ'` como cadena, donde el resto del código usa la
  constante entera. No tiene efecto hoy.
- **Emparejamiento codicioso** (el compañero más probable primero) frente al muestreo proporcional
  de MEDRAS. Puede sesgar hacia la unión correcta. Es una deducción a partir del código, no una
  medida.

---

## 8. Puntos que pedimos que evaluéis

1. Si la corrección de la deduplicación (§1.1) es correcta según vuestra intención original del
   algoritmo.
2. Si `ElapsedTimeStep` (§1.5) es el intervalo que pretendíais para la reparación y la difusión.
3. Qué modo de catástrofe mitótica debería ser el valor por defecto (§2), y si conviene conservar
   el umbral duro como opción.
4. Si los modelos de focos (§1.2–1.4) llegaron a usarse en alguna versión con resultados
   publicados. En esta copia no podían funcionar.
5. El déficit de intercambios entre cromosomas (§4): con 0,18 dicéntricos implícitos por célula,
   frente a 0,35–0,70 publicados a esta dosis y protracción, ¿hay algún mecanismo previsto para
   reasignar extremos entre cromosomas?

**Lo que no se ha hecho**: no hay batería de pruebas automática. Las pruebas unitarias que citan
los commits se ejecutaron de forma puntual y no están en el repositorio.

Documentación ampliada (en castellano), en `ChronoRepair-HM/`:

- `CLAUDE.md`
- `docs/modelo_destino_celular.md`
- `docs/comparativa_chronorepair_medras_damaris.md`
