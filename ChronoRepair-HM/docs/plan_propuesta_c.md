# Plan de implementación de la propuesta C: que el punto de control retenga

Fecha: 2026-12-27. Estado: **plan, no implementado**.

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
