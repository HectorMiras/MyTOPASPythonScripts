# Plan de implementación de la propuesta C: que el punto de control retenga

Fecha: 2026-12-27. Estado: **IMPLEMENTADA y medida el 2026-12-28**; véase §6, que es la
parte que hay que leer antes que el resto: el mecanismo funciona y aun así no cierra el hueco.

Complementa `modelo_destino_celular.md` §4 (propuesta C) y su reapertura del 2026-12-27. Léase esa
reapertura antes que esto: contiene la medida que motiva el plan y la razón por la que la versión
ingenua de C no serviría.

---

## 0. Qué problema resuelve, y cuál no

**El problema.** El destino se decide en un único instante sorteado exponencialmente, y la célula
cruza el punto de control lleve el daño que lleve mientras esté por debajo del umbral de arresto. No
hay retención: el veredicto `'Stalled'` manda la célula a G0 sin actualizar
`nextTransitionScheduledAt`, de modo que vuelve a G1 al paso siguiente y recorre un ciclo entero
nuevo. El arresto dura un paso y cuesta un ciclo.

**Por qué ahora y no en 2026-12-24.** Entonces se midió que la retención no se dispararía nunca en
esta configuración —umbral 15, daño residual 0-2— y se concluyó que C no compraba nada. Esa
conclusión descansaba en que el daño residual es inocuo. El modo `aberrations` lo retira: con la
regla fiel de MEDRAS el modelo **mata de más por 8,2 σ**, y lo que lo mata son 2,4 DSB abiertas en el
instante del veredicto, exactamente las que el punto de control deja pasar.

**Lo que C no resuelve.** No arregla el déficit de intercambios (factor 1,3-2,7 en dicéntricos), ni
el criterio de colonia (la rejilla de 312 h da ~8,5 células frente a las 50 del ensayo), ni la
ausencia de muerte en interfase con G1/S apagado.

### 0.1 Un segundo indicio de que el exceso es de C (2026-12-28)

La letalidad por clase (`p_lethal_multicentric` / `_ring` / `_acentric`, véase `CLAUDE.md`) permite
ajustar la SF a 0,5750 con `p_lethal_acentric = 0,10` y las roturas residuales dentro. **Ese ajuste
no se adopta**, y la razón refuerza este plan: con residuales dentro, los 1,93 fragmentos excedentes
no son deleciones consumadas sino cromosomas todavía partidos (sin residuales el término cae a 0,29),
de modo que lo que se estaría ajustando es la probabilidad de que una rotura ABIERTA en la mitosis
mate, y 0,10 no es defendible para eso: una rotura abierta en anafase da puente o pérdida.

Dicho de otro modo, **0,10 compensa la ausencia de C**. Con un punto de control que retuviera, la
célula llegaría a mitosis con ~0 roturas abiertas y `p = 1` sería correcto. Es el mismo diagnóstico
que §5.1 por una vía independiente.

---

## 1. La trampa que hay que evitar: la condición de retención

**C tal como está especificada en §4 seguiría siendo inerte.** Retiene cuando
`DSB > damageThresholdForArrestAtG2M`, que vale 15, y se encuentra con 2,4. Implementar la mecánica
sin tocar la condición produciría un cambio de cero medible y la conclusión equivocada de que C no
sirve.

La condición tiene que ser **coherente con lo que el criterio de letalidad castiga**:

| modo de letalidad | qué castiga | condición de retención coherente |
|---|---|---|
| `per_mitosis`, `per_misrejoin` | malas reuniones acumuladas | el umbral de arresto clásico, 10-20 DSB: no hay nada que esperar, las malas reuniones ya están hechas y no se deshacen |
| `aberrations` + `include_residual_breaks = true` | **cualquier DSB abierta** | retener mientras quede alguna rotura sin reunir |

Esto no es una perilla más: es que **el punto de control y el criterio de muerte tienen que mirar la
misma magnitud**. Dos umbrales independientes sobre el mismo recuento, uno en 15 y otro en 1, es el
defecto, no la solución.

Propuesta concreta: un parámetro `holdPredicate` con dos valores,

- `'arrest_threshold'` — retiene mientras `DSB > damageThresholdForArrestAtG2M`. Reproduce la
  intención original de §4 y es lo coherente con los modos de letalidad por mala reunión.
- `'lethality_consistent'` — retiene mientras el criterio de letalidad vigente mataría a la célula
  si el veredicto se leyera ahora. En modo `aberrations` eso es «mientras queden roturas abiertas que
  produzcan un fragmento excedente»; en los otros dos degenera en el umbral de arresto, porque las
  malas reuniones no se deshacen esperando.

El segundo es el que da sentido a C, y tiene la propiedad de que **no introduce un umbral nuevo**:
deriva del criterio que ya existe.

---

## 2. Mecánica

Estado nuevo en la célula, no reutilizar G0, que ya significa otra cosa:

- `Held` (bool) y `HeldSince` (tiempo).
- Mientras `Held`, la célula **no avanza de estadio** y `nextTransitionScheduledAt` **permanece
  vencido**, de modo que la transición sigue pendiente en vez de reprogramarse.

En una transición vencida (`EvolveOverCycle` devuelve 1 hoy):

```
DSB > umbral_necrosis    -> necrosis ya                     (igual que hoy)
DSB > umbral_apoptosis   -> apoptosis ya                    (igual que hoy)
holdPredicate se cumple  -> RETENER, marcar Held/HeldSince  (nuevo)
si no                    -> avanzar de estadio, sortear la siguiente transición
```

En cada paso con `Held`:

```
si holdPredicate ya no se cumple (con histéresis)  -> liberar, avanzar, sortear transición
si CurrentTime - HeldSince > toleranciaDeArresto   -> veredicto terminal
si no                                              -> seguir retenida
```

**La histéresis es obligatoria**, no un refinamiento: el recuento de DSB oscila paso a paso mientras
se entrega la dosis, y sin ella la célula entraría y saldría de la retención en pasos alternos. Dos
formas, y conviene implementar la segunda porque reutiliza maquinaria que ya existe:

1. Umbral de liberación por debajo del de retención.
2. **Exigir que la condición deje de cumplirse sobre la ventana de integración que ya existe**
   (`checkpointIntegrationWindowG2M`, 1 h en esta configuración), en vez de sobre el valor
   instantáneo. Ya está implementado en `RunManager._IntegratedDSB`.

Parámetros nuevos, todos con defecto que desactiva el mecanismo:

| parámetro | INI | defecto | qué hace |
|---|---|---|---|
| `checkpointHolds` | `[checkpoint] holds` | `false` | activa la retención; `false` reproduce todo bit a bit |
| `holdPredicate` | `[checkpoint] hold_predicate` | `arrest_threshold` | §1 |
| `maxHoldTimeG2M_h` | `[checkpoint] max_hold_G2M_h` | — | tolerancia antes del veredicto terminal |
| `maxHoldTimeG1S_h` | `[checkpoint] max_hold_G1S_h` | — | lo mismo en G1/S |
| `holdTerminalVerdict` | `[checkpoint] hold_terminal_verdict` | `Apoptosis` | qué pasa al agotar la tolerancia |

Sobre la tolerancia: `modelo_destino_celular.md` §5.4 dice que **no se encontró valor en la
literatura** para el tiempo tras el cual una célula retenida se compromete a morir. Es un parámetro
nuevo sin atadura externa, y hay que declararlo como tal. §5.3 sí da duraciones de arresto en G2
(horas a decenas de horas), que acotan el orden de magnitud pero no la tolerancia letal.

---

## 3. Lo que C cambia necesariamente, y hay que medir

- **Menos mitosis por célula**, porque retener consume tiempo sin avanzar el ciclo. Eso baja la
  letalidad en modo `per_mitosis` (que escala con el número de mitosis) y **no** en `per_misrejoin`.
  Con `q` sin tocar la SF subirá; hay que recalibrar.
- **La rama `fate == 'Continue'` de `DoCellCycle` deja de ser código muerto**, y con ella
  `CellOutput.MadeCheckpointG1S` / `MadeCheckpointG2M` dejan de quedarse en `True` para siempre
  (`CLAUDE.md`, defectos conocidos).
- **El criterio de colonia empeora**: menos divisiones en la misma rejilla de 312 h, así que la
  distancia a las 50 células del ensayo crece. Hay que volver a imprimir esa aritmética.
- **El arresto deja de costar un ciclo entero** (§3.2 queda resuelto como efecto colateral).

---

## 4. Validación

**Es un mecanismo nuevo, no un defecto**, así que entra como opción con `checkpointHolds = false`
reproduciendo todo bit a bit. Esto contrasta a propósito con la corrección de `CutId`, que sí era un
defecto y se arregló a secas y sin interruptor: la distinción es si el comportamiento previo es una
elección de modelado defendible. Que el punto de control no retenga lo es —caro, pero defendible—;
que `DSBid` no identifique una DSB no lo era.

1. **Regresión**: 6 células con semillas fijas, los dos modelos, 0 diferencias con la opción apagada.
2. **Instrumentación de que el mecanismo se dispara**, que es donde murió la versión de 2026-12-24:
   fracción de células alguna vez retenidas, duración media y máxima de la retención, y cuántas se
   liberan frente a cuántas agotan la tolerancia. Si la primera cifra sale ~0, el mecanismo está
   inerte y hay que decirlo en vez de seguir.
3. **La prueba decisiva, con expectativa registrada de antemano**: `aberrations` +
   `include_residual_breaks = true` + `checkpointHolds = true` + `holdPredicate =
   lethality_consistent`. La SF debería **subir desde 0,1650 hacia ~0,5**, porque las células
   llegarían a la mitosis con pocas roturas abiertas. Si no sube, la hipótesis de la reapertura es
   falsa y el exceso de letalidad viene de otro sitio, probablemente del desfase entre la puerta de
   la mitosis y la anafase (§5).
4. **Recalibración de `q`** en `per_mitosis` si el número de mitosis se mueve, y re-ejecución de los
   cinco escenarios de nanopartículas **sólo si** la configuración de producción cambia de defecto.

---

## 5. La alternativa barata, que hay que probar antes

Antes de escribir C conviene descartar que el problema sea más simple. El veredicto se lee en la
**puerta** de la mitosis, pero el fragmento acéntrico se pierde en la **anafase**, horas después, y en
esas horas la rotura puede repararse. El modelo iguala los dos instantes.

Evaluar el cariotipo al final de M en vez de en su puerta es **mucho más barato** que C —no hace falta
estado nuevo, ni histéresis, ni tolerancia— y predice el mismo signo: menos roturas abiertas en el
momento que cuenta, luego menos letalidad. Con un t50 de 25 h y una duración de M de ~1 h el efecto
sería pequeño, así que probablemente no baste; pero cuesta una tarde y acota cuánto del exceso de 8,2
σ explica, lo que deja a C la parte que de verdad le toca.

**Orden recomendado**: §5 primero, medirla, y después C con la condición de retención del §1.

### 5.1 Medida (2026-12-28): la alternativa barata NO basta, como se esperaba

Implementada como `aberrationScoringPoint` (INI `[mitotic_catastrophe] aberration_scoring_point`),
`g2m_gate` por defecto o `mitosis_exit`. Medido sobre 800 células, `standard`, con
`include_residual_breaks = true` y el umbral de 3 Mbp:

| | puerta de G2/M | salida de M |
|---|---|---|
| SF | 0,1650 ± 0,0467 | **0,1862 ± 0,0498** |
| fragmentos acéntricos excedentes/célula | 2,19 | 1,93 |
| multicéntricos, anillos | 0,16, 0,16 | 0,16, 0,16 (sin cambio) |
| divisiones completadas/célula | 0,46 | 1,35 |
| nunca se dividieron | 668 de 800 | **0 de 800** |
| muertes | 668 | 651 |
| instante decisivo, mediana | 54 h | 60 h |

**Explica un 5 % del hueco** (0,021 de los 0,395 que separan 0,165 de 0,56), con la SF moviéndose
0,3 σ. La aritmética cuadra: entre la puerta y la salida de M pasan ~6 h, que con un t50 de 25 h
reparan un ~15 % de las roturas abiertas, y los fragmentos excedentes bajan un 12 %. Los
multicéntricos y los anillos no se mueven nada, lo cual es la comprobación correcta: dependen de
uniones ya formadas, que esperar no deshace.

**Conclusión: el déficit es de C.** El desfase entre la puerta de la mitosis y la anafase era una
hipótesis razonable y resulta ser de segundo orden; lo que mata es que la célula llegue a la
transición con roturas abiertas, no cuándo exactamente se lea el cariotipo después.

Dos apuntes sobre la medida, y el primero descarta el artefacto que había que vigilar:

- **Ninguna célula se escapó sin ser juzgada**: 0 de 800 terminan sin dividirse, frente a las 668 del
  modo de la puerta, así que las 800 pasan por la evaluación y la subida de SF es reparación real, no
  células que eluden el criterio por no llegar nunca a M. Era el riesgo del método y no se materializó
  en esta rejilla; en una más corta sí podría.
- **Desaparece la coincidencia entre morir y no dividirse** que `CLAUDE.md` documenta: ahora toda
  célula muerta ha completado al menos una mitosis, porque se la juzga después de dividirse. Las
  divisiones por célula suben de 0,46 a 1,35 sin que sobreviva casi nadie más, de modo que el criterio
  de colonia y el de supervivencia dejan de medir lo mismo.

**`mitosis_exit` pasa a ser el defecto** (2026-12-28). El argumento de no promoverlo era flojo y
además pasaba por alto lo decisivo: el parámetro **sólo se lee en modo `aberrations`**, así que mover
el defecto no toca ninguna calibración, ni los dos INI de producción, ni los cinco escenarios de
nanopartículas — la regresión de producción pasa sin cambios en los dos modelos. La referencia que sí
mueve son dos corridas de diagnóstico, re-ejecutadas: SF 0,1862 ± 0,0498 con roturas residuales y
**0,5262 ± 0,0505** sin ellas, 0,67 σ de 0,56. `g2m_gate` se mantiene para comparar.

Con la salvaguarda que el nuevo defecto necesita: `nAberrationScorings` cuenta los veredictos leídos
y el resumen avisa si más del 5 % de las células no se evaluaron nunca, porque ésas sobreviven por
defecto. En esta rejilla son 0 de 800.

---

## 6. Resultado (2026-12-28): C funciona y no cierra el hueco

Implementada como se describe arriba, con `checkpointHolds = false` por defecto y regresión bit a bit.
Medido, 80 células × 3, modo `aberrations` con roturas residuales; referencia sin C: SF 0,1862.

| | `arrest_threshold` | `lc` 24 h | `lc` 72 h | `lc` 240 h |
|---|---|---|---|---|
| SF (vivas al final) | 0,1792 | 0,1292 | 0,2083 | 0,4667 ± 0,0680 |
| **SF clonogénica** | 0,1792 | 0,1292 | 0,2083 | **0,3083 ± 0,0412** |
| retenidas | 12/240 | 208/240 | 208/240 | 208/240 |
| retención media | 0,1 h | 22,3 h | 57,5 h | **140,7 h** |
| liberadas / agotan tolerancia | 12/0 | 22/186 | 54/154 | 91/79 |
| extremos abiertos al veredicto | 4,86 | 0,19 | 0,24 | 0,21 |

- **§1 queda confirmado**: `arrest_threshold` retiene 12 células de 240 durante 0,1 h y deja la SF
  igual. La C ingenua es inerte, y de haberla implementado sin el segundo predicado habría dado un
  falso negativo.
- **El mecanismo hace lo que prometía**: extremos abiertos 4,86 → 0,2 y aberraciones totales
  2,25 → 0,48. Las células llegan a la mitosis con los cromosomas limpios.
- **Y la letalidad sólo se muda**: dejan de morir de catástrofe mitótica y mueren de apoptosis por
  arresto prolongado. La SF sube únicamente al alargar la tolerancia, o sea al dejar de matarlas por
  esperar, y la respuesta pasa a estar gobernada por `max_hold_G2M_h`, que según §5.4 **no tiene
  ningún valor en la literatura**.
- **Y la incompatibilidad del §0, ahora con número**: entregar cromosomas limpios exige retener 140 h
  de media, contra arrestos G2 publicados de horas a decenas de horas y un punto de control que según
  §5.1 libera con 10-20 DSB presentes. El criterio mata con 1 rotura abierta y el punto de control
  libera con 15: **uno de los dos tiene que ceder, y no puede ser C.**

**Conclusión: el exceso de letalidad no se arregla desde el punto de control.** Quedan dos sospechosos
y ninguno es éste: que las roturas residuales no sean tan letales en la mitosis como asume el criterio
(lo que `p_lethal_acentric` parametriza), o que **la cinética de reparación sea demasiado lenta** —
t10 = 78 h es lo que obliga a las 140 h. El segundo nunca se ha comprobado aquí y es la mejor pista,
porque es falsable contra datos publicados de γH2AX y PFGE para esta línea en vez de ser otro
parámetro libre.
