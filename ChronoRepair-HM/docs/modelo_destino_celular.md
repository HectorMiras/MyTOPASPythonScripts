# Modelo de destino celular en ChronoRepair-HM

Estado del modelo de ciclo y destino celular tal como está implementado, los problemas detectados,
dos propuestas de mejora y los valores de parámetros encontrados en la literatura.

Todas las cifras marcadas como *medido* provienen de instrumentar el código y ejecutarlo, no de
leerlo. La configuración de referencia es `examples/I125_cellsnp_exposure.ini`: MDA-MB-231 con nanopartículas
de oro, I-125, 3,55 Gy nucleares en 24 h de irradiación, 80 células × 10 repeticiones, rejilla
temporal de 312 h.

Documento escrito el 2026-12-22. Contexto de implementación en `../CLAUDE.md`.

---

## 1. Qué hace el modelo

```
ficheros SDD de TOPAS-nBio  ->  DamageToDNA  ->  bucle temporal  ->  curvas y destino celular
     (DNADamage_sdd.txt)        (mapas de        (Simulator /
      + dosis del .phsp          lesiones)        RunManager)
```

En cada paso temporal el simulador (a) admite las lesiones cuyo `particletime` cae en el intervalo
recién cerrado, (b) difunde los extremos de rotura, (c) aplica los modelos de reparación de DSB, SSB
y daño de bases, y (d) evalúa el ciclo celular.

La reparación de DSB empareja extremos de rotura. Si los dos extremos pertenecen a la misma DSB, la
unión es correcta; si pertenecen a DSB distintas, se registra como **mala reunión** (*misrejoin*) y
se acumula en `misrepairedlist`, que nunca se vacía.

### Destinos posibles

`Necrosis`, `Apoptosis`, `Stalled` (arresto), `MitoticCatastrophe` y `Continue`, decididos en dos
puntos de control: G1/S y G2/M.

### Cómo se decide el destino, exactamente

Esta es la parte del modelo que más fácilmente se malinterpreta.

`RunManager.DoCellCycle` llama a `EvaluateCheckpoint` **en cada paso temporal**, y en G1 o G2 eso
devuelve un veredicto. Pero el veredicto sólo se *aplica* cuando `CellEvolution.EvolveOverCycle`
devuelve 1, lo que exige dos cosas a la vez: que el veredicto sea de muerte o arresto, **y** que
`CurrentTime` haya alcanzado `nextTransitionScheduledAt`.

```python
self.Stalled = stalled
if currenttime < self.nextTransitionScheduledAt:
    return 0                    # no vencida: el veredicto se descarta
elif self.Stalled:
    self.Stage = 0              # vencida + muerte/arresto: se aplica
    return 1
else:
    # vencida + 'Continue': avanza de estadio y sortea la siguiente duración
```

`nextTransitionScheduledAt` sale de un sorteo exponencial de media `mu_G1`, `mu_S`, `mu_G2` o
`mu_M`. Por tanto:

> **El destino de cada célula lo fija el daño presente en el único instante en que vence su
> transición de estadio.** Los veredictos de todos los demás pasos se descartan.

*Medido* (80 células): 5722 evaluaciones del punto de control, **58 decisiones aplicadas**.

### Catástrofe mitótica

Cada mala reunión es letal de forma independiente con probabilidad `q`, de donde
`p = 1 - (1-q)^M` con `M` el recuento acumulado. El parámetro se escribe en el INI como el número de
malas reuniones al que la letalidad alcanza ½ (8,5 → `q = 0,0783`).

Desde 2026-12-22 el *momento* del sorteo es configurable (ver §3.5).

### Parámetros actuales

| | valor | origen |
|---|---|---|
| tiempo de duplicación | 65 h | medido experimentalmente |
| fracciones G1/S/G2/M | 0,426 / 0,297 / 0,212 / 0,065 | → 27,7 / 19,3 / 13,8 / 4,2 h |
| `necrosis_G1S` | 20 × 1,1 = **22,0** | base del paquete × factor ajustado |
| `apoptosis_G1S` | 14 × 1,4 = **19,6** | |
| `arrest_G1S` | 8 × 1,0 = **8,0** | |
| `necrosis_G2M` | 16 × 1,1 = **17,6** | |
| `apoptosis_G2M` | 8 × 1,4 = **11,2** | |
| `arrest_G2M` | 5 × 1,0 = **5,0** | |
| `misrejoins_at_half_lethality` | 8,5 (`q` = 0,0783) | ajustado |
| retardos de muerte | necrosis 2 h, apoptosis 3 h, catástrofe 10 h | |

Los umbrales son escalones duros sobre el número de DSB sin reparar. Las distribuciones de estadio
son exponenciales; los `sigma_*` del fichero de parámetros no se leen.

### Resultado de referencia

*Medido*, 800 células: **SF = 0,2487 ± 0,0498**. De 601 muertes: 542 catástrofe mitótica, 39
apoptosis, 20 necrosis. Por punto de control: 542 G2M→catástrofe, 29 G1S→apoptosis, 12 G1S→necrosis,
10 G2M→apoptosis, 8 G2M→necrosis. **Los umbrales de DSB explican sólo 59 de 601 muertes (~10%)**; el
resto es catástrofe mitótica. 41 de 80 células nunca completan una mitosis.

---

## 2. La forma de la trayectoria de daño

Necesario para entender el problema principal. *Medido* sobre las 80 células:

| | subidas | bajadas | iguales |
|---|---|---|---|
| durante la irradiación (t ≤ 21 h) | **803** | 607 | 150 |
| tras la irradiación (t > 24 h) | **0** | 363 | 3431 |

Durante la irradiación el recuento de DSB **oscila de verdad**, porque cada paso admite lesiones
nuevas y repara otras, y el cambio neto es la diferencia de dos conteos. Trayectoria de la célula 1:

```
t=14h  DSB=18    t=17h  DSB=19    t=20h  DSB=17
t=15h  DSB=20    t=18h  DSB=19    t=21h  DSB=16
t=16h  DSB=15    t=19h  DSB=19    t=22h  DSB=13
```

Tras la irradiación la curva sólo decae, sin una sola subida en 3794 transiciones.

---

## 3. Problemas

### 3.1 El destino se decide en un instante puntual — *el problema principal*

> **Degradado el 2026-12-24.** Sigue siendo cierto todo lo que dice este apartado, pero se diagnosticó
> sobre los umbrales de DSB, y en esta configuración **no son ellos los que matan**: el 100 % de las
> muertes son catástrofe mitótica, que va con las malas reuniones *acumuladas* —monótonas, sin picos
> ni valles— y que en modo `per_misrejoin` da un veredicto determinista, independiente de cuándo se
> mire. El problema del instante único es real y no toca la ruta por la que mueren las células.
> Véase la reevaluación al final de la propuesta C.

Como el veredicto aplicado es el del instante en que vence un reloj exponencial, y el daño oscila,
el destino depende de la **coincidencia de fase entre dos sorteos sin relación entre sí**: el reloj
del ciclo y la trayectoria del daño.

*Medido*: de las 58 decisiones aplicadas, **el 67% daría un veredicto distinto si el reloj venciera
uno o dos pasos antes o después**. La oscilación de DSB en una ventana de ±2 h tiene mediana 6 y
máximo 17.

Casos concretos de muerte por umbral:

| célula | t | DSB en la ventana | veredicto |
|---|---|---|---|
| 9 | 18 h | 12, 13, **20** | Apoptosis (umbral 19,6) |
| 32 | 12 h | 13, 18, **23** | Necrosis (umbral 22,0) |
| 65 | 17 h | 11, 12, **22** | Apoptosis |
| 74 | 3 h | 4, 10, **20** | Apoptosis |

Las cuatro habrían sobrevivido con el reloj dos horas desplazado, y las cuatro sobreviven si se
compara la media de la ventana. La célula 74 murió con DSB = 20 cuando dos horas antes tenía 4.

Para calibrar la magnitud: en G1/S la banda entre arresto (8,0) y apoptosis (19,6) mide 11,6, y el
ruido entre horas consecutivas es ~6. **El ruido es la mitad de la estructura que se pretende
resolver.**

**Alcance del problema.** Afecta a los destinos por umbral de DSB, que *medido* se decidieron todos
entre t = 3 h y t = 19 h, dentro de la ventana de irradiación donde la curva oscila. **No afecta a
la catástrofe mitótica**, que se decide hacia las 118 h de mediana, donde la curva es plana.

### 3.2 El arresto dura un paso temporal y cuesta un ciclo entero

Al aplicarse un veredicto `'Stalled'`, `EvolveOverCycle` manda la célula a G0 **sin volver a sortear
`nextTransitionScheduledAt`**, que queda en un valor ya pasado. Al paso siguiente, si el veredicto
ya no es de arresto, la célula pasa de G0 a G1 y sortea una duración completa de G1.

Una célula arrestada en la frontera G2/M no entra en mitosis: vuelve al principio y ha de recorrer
G1 → S → G2 → M otra vez. **Eso no es un punto de control, es un reinicio.**

### 3.3 Los umbrales G2/M son incoherentes con el mecanismo publicado

El punto de control evalúa necrosis (17,6) → apoptosis (11,2) → arresto (5,0). Pero la literatura
(§5) sitúa en **10–20 DSB** el nivel al que el control G2/M empieza siquiera a responder. El modelo
mata por apoptosis a 11,2 y arresta a 5,0, **ambos en o por debajo del nivel en que el control real
no hace nada todavía**.

### 3.4 Control G1/S funcional en una línea con p53 mutada

MDA-MB-231 porta la mutación **R280K** de p53, con respuesta p53-dependiente al daño severamente
alterada (§5). El control G1/S es p53/p21-dependiente. El modelo, sin embargo, le atribuye un
control G1/S operativo que decide 41 de 601 muertes y arresta a unas 9,5 de cada 80 células.

No se encontró una medida directa por citometría del arresto G1 en MDA-MB-231 irradiada, así que el
punto queda fundado pero no cerrado.

### 3.5 La letalidad dependía del número de divisiones — **resuelto**

Hasta 2026-12-22, `CheckpointG2M` sorteaba de nuevo en cada veredicto G2/M aplicado. Como
`1-[(1-q)^M]^k = 1-(1-q)^(M·k)`, **sortear k veces equivale a multiplicar M por k**.

*Medido*: k = 2,25 sorteos efectivos por célula (1,80 mitosis + 0,45 veredictos fatales), máximo 5.
Es decir, el 8,5 configurado actuaba como ~3,7.

Corregido añadiendo `cellpars['mitoticCatastropheMode']` (INI: `[mitotic_catastrophe] mode`):

- `per_mitosis` — **valor por defecto**, reproduce bit a bit el comportamiento anterior.
- `per_misrejoin` — el sorteo ocurre una vez por mala reunión, cuando se forma
  (`RunManager._RegisterMisrepair`); el punto de control sólo comprueba si la célula lleva alguna
  marca letal. Idempotente, y es el orden mecánicamente correcto: la aberración se crea al reunir
  mal los extremos, no al dividirse la célula.

*Medido*, 240 células con semillas idénticas:

| regla | SF |
|---|---|
| umbral duro `M > 8,5` (regla original de upstream) | 0,600 |
| `per_mitosis`, q = 0,0783 | 0,204 |
| `per_misrejoin`, q = 0,0783 | 0,592 |

Y reduciendo a la mitad el tiempo de duplicación, lo que aproximadamente duplica el número de
mitosis: `per_mitosis` cae un 50% (0,2125 → 0,1062), `per_misrejoin` sólo un 15% (0,600 → 0,5125),
siendo el resto efectos de un ciclo más corto. **Cambiar de modo altera mucho la letalidad y obliga
a recalibrar q.**

> Nota histórica: en este código **nunca hubo una sigmoide**. La regla original de upstream era el
> umbral duro. Verificado en todo el árbol y en todo el historial de git.

### 3.6 Defectos menores documentados

Detallados en `../CLAUDE.md`. Los que afectan a este modelo:

- Con `dsbmodel='standard'`, `RepairStandard` devuelve `misrepaired = None`, así que
  `chromosomeAberrations` nunca se puebla y la línea `if chromosomeAberrations > 0: return
  'Apoptosis'` de `CheckpointG2M` es inalcanzable.
- La rama `fate == 'Continue'` de `DoCellCycle` es inalcanzable, así que
  `CellOutput.MadeCheckpointG1S` y `MadeCheckpointG2M` conservan su `True` por defecto para siempre.
- `cell.TimeOfDeath` es el instante de decisión más un retardo sorteado, de modo que puede caer más
  allá del último punto temporal; esas células se siguen contando como muertas (*medido*: 19 de 601).
- Parámetros inertes: `cycling` y todos los `sigma_*`; `oxygen_concentration` llega a
  `RepairStandard` pero se ignora.

---

### 3.7 El criterio de colonia es más corto que el ensayo

El ensayo cuenta colonias de **≥ 50 células**, que con el tiempo de duplicación medido de 65 h exige
log2(50) = 5,6 divisiones, o **367 h**. La rejilla termina a las **312 h**: admite como mucho 4,8
divisiones, unas 28 células. Es decir, «viva al final» ya extrapola una duplicación larga.

Medido sobre 80 células: las vivas completan **2,92 divisiones** de media (mínimo 2, máximo 4), lo
que implica una colonia de unas **8,5 células**, muy por debajo de las 50 contables.

Dos recuentos que el simulador puede corregir, ambos implementados y configurables en
`[clonogenic]`, inertes por defecto:

- `min_completed_mitoses`: exigir divisiones completadas (M → G1). Una célula que no se divide no
  forma colonia por mucho que no esté muerta.
- `exclude_pending_lethal`: en modo `per_misrejoin` una célula puede llegar viva al final llevando
  ya una mala reunión sorteada como letal; morirá en su siguiente mitosis, pasado el último punto
  temporal.

**Los dos resultan nulos en esta configuración**, y la razón es informativa: morir y no dividirse
casi coinciden. Las muertas completan 0,05 divisiones, con 40 de 42 que no se dividen nunca, y
*ninguna* célula acaba viva con una marca letal pendiente. La puerta funciona —con
`min_completed_mitoses = 3` la fracción cae de 0,4750 a 0,3375— simplemente no muerde aquí.

Queda pendiente, y sí sería modelado nuevo: estimar el **tamaño** de colonia tratando el linaje como
un proceso de ramificación, con probabilidad de hija viable (1−q)^M. Es posprocesado puro, pero exige
una hipótesis sobre cómo se reparten las aberraciones entre las hijas.

## 4. Propuestas de mejora

### Propuesta A — que el punto de control integre el daño — **IMPLEMENTADA (2026-12-22)**

El punto de control compara una **media del recuento de DSB ponderada en el tiempo sobre una ventana
τ** en lugar del valor instantáneo.

**Son dos ventanas, no una.** La literatura da tiempos de respuesta distintos para cada punto de
control (§5.2): el G1/S «se activa lentamente», el G2/M «se activa rápidamente». Una sola ventana
habría borrado esa asimetría.

| pieza | dónde |
|---|---|
| `checkpointIntegrationWindowG1S` / `...G2M`, en segundos, validadas finitas y ≥ 0 | `models.py` |
| `_RecordDamageHistory` y `_IntegratedDSB` | `running.py` |
| `[checkpoint] integration_window_G1S_h` / `_G2M_h`, en horas, opcionales | INI |

El historial se registra **en cada paso, sea cual sea el estadio**, para que un paso por S o M no
rompa la ventana. La media es **ponderada en el tiempo**, no aritmética: en esta rejilla los pasos
valen 1 h, 3 h o 12 h, y una media aritmética los pesaría mal.

**Verificación.** Ocho pruebas unitarias del cálculo, incluida una rejilla no uniforme (12 h a 3 DSB
y 1 h a 27, ventana de 4 h → 9,0 ponderada frente a 15,0 aritmética): 8/8. Con ventanas a 0,
**0 diferencias sobre 80 células** frente a la captura de referencia.

**Límite que conserva.** El veredicto se sigue aplicando en un instante único; A sólo suaviza la
magnitud comparada. Es paliativa respecto de §3.1, no curativa.

### Propuesta C — que el punto de control sea un punto de control de verdad

La célula **se detiene** en la frontera de estadio mientras el daño supere el umbral de arresto, y
sólo se compromete a morir si lleva retenida más de cierta tolerancia.

```
en una transición vencida:
    DSB > umbral_necrosis   -> necrosis ya            (igual que hoy)
    DSB > umbral_apoptosis  -> apoptosis ya           (igual que hoy)
    DSB > umbral_arresto    -> RETENER en la frontera (nuevo)
    si no                   -> avanzar de estadio

mientras está retenida, en cada paso:
    DSB < umbral_liberacion         -> avanzar de estadio   (pasa el control)
    DSB > umbral_apoptosis          -> apoptosis ya
    retenida más de la tolerancia   -> comprometerse (senescencia o apoptosis)
```

La reparación sigue corriendo durante la retención: la célula baja su daño y reanuda.

**Cambios que implica.**

1. `EvolveOverCycle` se reescribe. Sus tres ramas no pueden expresar «vencida, retenida y todavía
   esperando», y su valor de retorno deja de ser booleano: hay que distinguir *retener*, *liberar* y
   *comprometerse*. En modo `instant` seguiría devolviendo 0/1 igual, conservando compatibilidad.
2. Estado nuevo, separado de G0, con `HeldSince` y `HeldAt`. Hoy `'Stalled'` sobrecarga G0.
3. `DoCellCycle` se reescribe: lo que mata a la célula ya no es el veredicto del paso actual sino que
   se agote la tolerancia, que no es ninguno de los veredictos existentes.
4. Qué estadio ve la reparación. `RepairStandard(tracklist, timestep)` **ignora el estadio**, así que
   en esta configuración no cambia nada; pero `RepairThroughCycle` sí lo usa, y
   `GetCurrentProportionOfHeterochromatin` también. Para no estrechar la generalidad del paquete hay
   que decidir que una célula retenida en G1/S cuenta como G1.
5. La senescencia cambia de significado: pasa a ser «retenida tanto tiempo que nunca volvió», que es
   lo que la palabra quiere decir. Afecta al criterio clonogénico del script.
6. Efecto colateral bueno: la rama `'Continue'` deja de ser código muerto y
   `MadeCheckpointG1S/G2M` pasan a medir algo.

**La histéresis es obligatoria.** Con el recuento oscilando ±6 entre horas consecutivas (§2), un
único umbral haría que la célula entrara y saliera de la retención cada hora. Hace falta un umbral de
liberación más bajo que el de entrada, o exigir *k* pasos consecutivos por debajo. Nótese que esto es
un recurso **numérico**: la literatura (§5) sitúa entrada y liberación en el mismo nivel.

**A favor.** Lo más fiel biológicamente, y arregla de paso §3.2, que es más grave que el filo de los
umbrales.

**En contra.** El cambio más grande. Puede encerrarse tras `checkpoint_mode = instant | hold` con
`instant` por defecto, así que admite un valor por defecto bit-idéntico; lo que no existe es un
parámetro continuo que interpole entre ambos comportamientos.

#### Reevaluación (2026-12-24): C está desactivada en esta configuración, y se puede demostrar

C retiene a la célula cuando `DSB > arrest_G2M`, que vale **15**. Medido en el instante decisivo
sobre 800 células por punto, a lo largo de todo el rango de dosis que tendrá el experimento semanal:

| dosis | DSB mediano al decidir | momento del instante decisivo | decisiones durante la irradiación |
|---|---|---|---|
| 3,55 Gy | 2 | 63 h | 5 % |
| 1,85 Gy | 1 | 66 h | 6 % |
| 0,69 Gy | 0 | 54 h | 7 % |

El instante decisivo cae a una mediana de 54-66 h, **mucho después de que termine la exposición de
24 h**, con el daño ya reparado. La rama de retención exige 15 DSB y se encuentra con 0-2. Como cota
superior: sólo el 5-7 % de las decisiones ocurre durante la irradiación, así que C no podría
dispararse en más de esa fracción, y casi seguro en bastante menos. **El punto de control no retiene
porque no tiene de qué retener.** Lo mismo vale para §3.2: con G1/S apagado y G2/M exigiendo 15 DSB,
el arresto tampoco ocurre casi nunca.

Y el problema que C venía a arreglar ya no es el problema: véase el aviso de §3.1.

**Dónde sí seguiría haciendo falta**, que es la razón de no tirarla:

- **Irradiación aguda**, el caso opuesto al nuestro, en el que la célula llega al control con el daño
  todavía encima. La protracción de 24 h es precisamente lo que desactiva C.
- **Una línea con p53 competente**, restaurando G1/S a 20 / 14 / 8 como dice §3.4. Ahí el arresto a
  8 DSB sí dispararía.
- El beneficio de higiene ya anotado: la rama `'Continue'` dejaría de ser código muerto.

**Consecuencia práctica.** La curva de dosis predicha para el experimento semanal (véase
`resultados_I125_nanoparticulas.md`, §10) **es robusta a C**: si estuviera implementada saldría
prácticamente igual, porque la retención no se dispara. No hace falta decidir sobre C antes del
experimento, y su coste —reescribir `EvolveOverCycle`, estado nuevo, histéresis obligatoria— no
compra nada para esta campaña.

#### Reapertura (2026-12-27): el modo de aberraciones vuelve a ponerla en el centro

La reevaluación de arriba sigue siendo aritméticamente correcta: con el umbral de arresto en 15 y
0-2 DSB en el instante decisivo, la rama de retención no se dispara. Pero descansaba en una premisa
que el modo `aberrations` (P4, véase `CLAUDE.md`) retira: **que el daño residual en el instante
decisivo es inocuo**. Bajo el criterio de aberraciones no lo es, porque una DSB abierta parte el
cromosoma y el trozo sin centrómero se pierde.

Medido sobre 800 células, `standard`, con el umbral de 3 Mbp de MEDRAS:

| `include_residual_breaks` | SF | fragmentos excedentes/célula | extremos abiertos al decidir |
|---|---|---|---|
| `true` (regla fiel) | **0,1650 ± 0,0467** — 8,2 σ de 0,56 | 2,19 | 4,83 |
| `false` | 0,5225 ± 0,0467 — 0,80 σ | 0,31 | 0 por construcción |

**La incoherencia, en una línea.** El punto de control deja pasar a la célula mientras tenga menos
de **15** DSB (`arrest_G2M`), y el criterio de aberraciones la mata con **1** abierta. Dos partes del
mismo modelo afirmando cosas incompatibles sobre la misma magnitud, con un factor 15 entre ellas: la
célula llega al G2/M con ~2,4 DSB abiertas, el control dice «adelante, estás muy por debajo de 15», y
el criterio de letalidad la mata por exactamente esas 2,4.

Conviene decir que **la incoherencia no está en las reglas por separado**, y esto matiza §5.1. El
umbral publicado de 10-20 DSB describe *cuándo el punto de control deja de retener*, no qué es
sobrevivible; las células que escapan con daño residual son precisamente las que forman aberraciones
y mueren. Las dos reglas son correctas. Lo que falla es que **nuestras células llegan a la transición
con roturas abiertas mucho más a menudo que las reales**, y por dos razones distintas:

1. **La retención no existe** (esta propuesta). El `'Stalled'` actual manda a G0 sin actualizar
   `nextTransitionScheduledAt`, así que la célula no espera a reparar: recorre un ciclo entero nuevo
   (§3.2).
2. **El veredicto se lee en la puerta de la mitosis, pero el fragmento acéntrico se pierde en la
   anafase**, horas después, y en esas horas la DSB puede repararse. El modelo iguala los dos
   instantes. Esto es independiente de C y sugiere una alternativa más barata: evaluar el cariotipo
   al **final** de M en vez de en su puerta.

**Y da un acoplamiento falsable**, que es lo que convierte a C de higiene en prueba: si la retención
funciona, las células alcanzarán la mitosis con pocas roturas abiertas y
`include_residual_breaks = true` **debería dejar de matar de más**. Es una predicción concreta,
comprobable y con signo conocido, y es mejor argumento para implementar C que «es el defecto más
profundo».

Ojo con una cosa, porque invalida la forma ingenua de hacerlo: **C tal como está especificada arriba
seguiría siendo inerte**, porque retiene cuando `DSB > 15` y se encuentra con 2,4. Para que C muerda,
la condición de retención tiene que ser coherente con lo que el criterio de letalidad castiga, no con
un umbral heredado de otra discusión. Véase `plan_propuesta_c.md`.

---

## 5. Valores de parámetros en la literatura

Referencias localizadas vía PubMed y búsqueda web. Las citas completas en §7.

### 5.1 Umbral del punto de control G2/M: 10–20 DSB

El dato mejor fundado, y da **a la vez el umbral de entrada y el de liberación**:

- «El control G2/M [...] sólo responde a un nivel de 10–20 DSB, de modo que las células con pocas DSB
  no lo inician o terminan el arresto antes de que la reparación se complete.» — Deckbar, Jeggo &
  Löbrich 2011.
- «El control G2/M se libera antes de completarse la reparación, cuando quedan aproximadamente
  10–20 DSB», tanto en células irradiadas en S como en G2. — Krempler et al. 2007.
- Midiendo focos: «la liberación ocurre cuando quedan unas 3–4 roturas de PCC y unos **20 focos de
  γH2AX**». — Deckbar et al. 2007.

En el sistema real entrada y liberación están **prácticamente al mismo nivel**: no hay histéresis
biológica que respalde la que la propuesta C necesita por razones numéricas.

### 5.2 Control G1/S: lento y permeable

- «El control G1/S se activa lentamente y permite que las células entren en fase S en presencia de
  DSB no reparadas durante unas **4–6 h** tras la irradiación.» — Deckbar, Jeggo & Löbrich 2011.
- «El arresto G1-S no siempre es permanente»; su duración depende de la dosis y, **tras dosis
  ≥ 2 Gy, se mantiene de forma ineficiente**, permitiendo que células de G1 progresen a G2 con focos
  de γH2AX elevados y roturas cromosómicas. — Deckbar et al. 2010.

La dosis de esta configuración es 3,55 Gy, por encima de ese umbral de 2 Gy.

Es una limitación **cualitativamente distinta** de un umbral: es un retardo en la activación, que el
modelo no representa de ninguna forma.

### 5.3 Duración del arresto G2

- **~1,1 h/Gy** en líneas de carcinoma escamoso humano, tanto radiosensibles como radiorresistentes
  (Bernhard et al. 1994) → **~4 h a 3,55 Gy**. Estudio antiguo y de una línea concreta.
- Picos de acumulación en G2/M entre **9 y 24 h** según la línea (Liu et al. 2019).
- HeLa: pico de arresto G2 hacia las **15 h** tras 10 Gy (Wang et al. 2014).

No hay una constante general: depende de dosis, línea, capacidad de reparación y vía de control.

**Reorientación importante:** en la propuesta C la duración del arresto **no es un parámetro, es un
resultado** — emerge de la regla de retención más la cinética de reparación. Las ~1,1 h/Gy pasan de
ser una entrada a ser un **objetivo de validación**.

### 5.4 Tolerancia antes de comprometerse: no encontrada

No se localizó un valor publicado directo de cuánto aguanta una célula retenida antes de
comprometerse a senescencia o apoptosis. Queda acotada indirectamente:

- Debe superar con holgura la duración típica del arresto (§5.3), o se comprometerían todas las
  células. Punto de partida razonable: **24–48 h**.
- Segundo anclaje interno *medido*: 41 de 80 células nunca completan una mitosis en la configuración
  actual.

Con esos dos anclajes la tolerancia deja de ser un parámetro libre y pasa a estar determinada por los
datos, lo que rebaja la objeción de identificabilidad contra la propuesta C.

### 5.5 Letalidad por mala reunión (q): ~0,5 por intercambio asimétrico

Los intercambios simétricos (translocaciones, viables) y asimétricos (dicéntricos, letales) se
producen en proporción cercana a **1:1** en células híbridas humano-hámster irradiadas con 6,5 Gy
(Nakano et al. 1990), en acuerdo con trabajos previos. Una revisión señala que dicéntricos y
translocaciones «se producen por igual». La razón varía con dosis, cromosoma y tipo celular, y un
conjunto de datos de Hiroshima apunta a ~80% simétricos, así que debe tomarse como orden de magnitud.

**Cómo aprovecharlo.** Hoy `q = 0,078` es un número ajustado sin referente, aplicado a *todas* las
malas reuniones. Pero sólo los intercambios **entre cromosomas distintos** pueden formar dicéntricos,
y de esos ~50% son asimétricos. Luego `q ≈ 0,5` **aplicado sólo a intercambios intercromosómicos**
tiene respaldo directo.

Y es implementable: cada `BeTrack` lleva `ChromosomeID` asignado desde el SDD
(`running.py:245`). El modelo cuenta hoy como mala reunión cualquier unión entre extremos de DSB
distintas, **estén o no en el mismo cromosoma**.

Los dos números son consistentes entre sí: `q = 0,078` sobre todas las malas reuniones equivale a
`q = 0,5` si en torno al 16% de ellas fueran intercambios intercromosómicos asimétricos, es decir si
aproximadamente un tercio fueran intercromosómicos. Es una cadena verificable contando
`ChromosomeID`.

### 5.6 MDA-MB-231: p53 R280K

Línea triple negativa, *claudin-low*, con mutación **R280K** de p53 (Dai et al. 2017, tabla de líneas
de cáncer de mama). Muestra una vía p53-dependiente «severamente alterada» tras daño en el ADN y
capacidad de **saltarse el arresto del ciclo**, frente a líneas como T47D, mucho menos afectadas
(Lodhia et al. 2024). No se encontró una medida directa de arresto G1 por citometría tras irradiación
γ en esta línea.

---

## 6. Resumen de parámetros

Valores vigentes en `examples/I125_cellsnp_exposure.ini` tras la actualización del 2026-12-22.

| parámetro | antes | ahora | fundamento |
|---|---|---|---|
| `arrest_G2M` | 5,0 | **15,0** | 10–20 DSB publicados (§5.1) |
| `apoptosis_G2M` | 11,2 | **33,6** | sin cifra publicada: conserva su razón 1,6× al umbral de arresto |
| `necrosis_G2M` | 17,6 | **52,8** | ídem, razón 3,2× |
| ventana G1/S | — | **4 h** | activación lenta, 4–6 h (§5.2) |
| ventana G2/M | — | **1 h** | «se activa rápidamente» (§5.2) |
| `arrest_G1S` | 8,0 | 8,0 *(sin cambio)* | la limitación publicada es un retardo, no un umbral |
| `apoptosis_G1S` / `necrosis_G1S` | 19,6 / 22,0 | sin cambio | **decisión abierta**: p53 R280K (§3.4, §5.6) |
| `q` | 0,0783 | 0,0783 *(sin cambio)* | ver nota abajo |
| `mitoticCatastropheMode` | `per_mitosis` | **`per_misrejoin`** | §3.5 |
| tiempo de duplicación | 65 h | 65 h | **medido experimentalmente, no se toca** |
| tolerancia de retención (C) | — | — | no publicada; 24–48 h fijada por validación |

**Por qué el orden de los umbrales G2/M obligó a subir los de muerte.** Las comprobaciones corren en
orden necrosis → apoptosis → arresto, así que con el arresto a 15 y la apoptosis a 11,2 la rama de
arresto quedaba **inalcanzable**. El cargador valida ahora esa monotonía en ambos puntos de control y
rechaza en la carga un conjunto que la rompa.

**Por qué `q` no se tocó.** El 0,5 de §5.5 sólo tiene sentido aplicado a los intercambios
intercromosómicos, y eso exige contar `ChromosomeID`: es cambio de código, no de parámetro. Además,
empíricamente ya no hace falta mover `q` (ver abajo).

### Contraste con el valor experimental

**Objetivo: SF = 0,56 a 0 mg/mL y 3,55 Gy** (dato del usuario, 2026-12-22). Cuatro configuraciones,
240 células cada una sobre med0-cell0, modo `per_misrejoin`, semillas idénticas:

| configuración | SF | desvío | |
|---|---|---|---|
| ventanas 0 + umbrales viejos | 0,5042 | −0,056 | 1,7 σ |
| ventanas 0 + umbrales nuevos | 0,5333 | −0,027 | 0,8 σ |
| ventanas 4 h/1 h + umbrales viejos | 0,4958 | −0,064 | 2,0 σ |
| **ventanas 4 h/1 h + umbrales nuevos (vigente)** | **0,5208** | **−0,039** | **1,2 σ** |

- **Los umbrales de la literatura acercan al dato**, +0,03 en ambos casos: con el arresto a 15 y las
  muertes por encima de 33, el punto de control G2/M casi deja de matar.
- **Las ventanas alejan ligeramente**, −0,012. *No era lo previsto*: integrar recorta los picos, pero
  también rellena los valles, y como el daño sube durante la irradiación la media de las horas
  previas puede superar al valor instantáneo del juicio. El efecto es del orden de la incertidumbre,
  así que de aquí no se concluye dirección.
- **`q` no necesita reajuste apreciable.** Con `per_misrejoin` y `q = 0,0783` el modelo queda a
  0,8–1,2 σ del dato. El error grande no era `q`, era el modo (§3.5).

### Objetivos de validación

Cantidades que el modelo debería reproducir, en lugar de recibir como entrada:

1. **~4 h de retraso en G2 a 3,55 Gy** (de 1,1 h/Gy).
2. **Liberación del control G2/M con 10–20 DSB aún presentes.**
3. Fracción de células que nunca completan una mitosis (hoy 41 de 80).
4. SF experimental: **0,56 a 0 mg/mL y 3,55 Gy**; el modelo vigente da 0,5208 ± 0,032 (1,2 σ).

### Prioridad recomendada

1. ~~Subir `arrest_G2M` a ~15~~ — hecho. Queda decidir qué hacer con el control G1/S dada la
   mutación p53: es el único punto pendiente de criterio.
2. ~~Contar los intercambios intercromosómicos vía `ChromosomeID` para fundamentar `q`~~ — hecho
   (2026-12-24). El resultado reordena el resto: f = 0,0897 ± 0,0037, es decir que el 91 % de las
   malas reuniones son deleciones intersticiales submegabase y no intercambios, y los dicéntricos
   implicados quedan un factor 2-4 **por debajo** de los publicados.
3. ~~Propuesta A~~ — hecha.
4. **La identidad de la lesión letal**: dar al modelo una fuente de intercambios intercromosómicos
   (el fallo de unión de roturas aisladas, al modo de MEDRAS). Es lo que hoy no tiene, y `q` lo está
   supliendo sobre lesiones equivocadas. Véase `comparativa_chronorepair_medras_damaris.md`, P3.
5. **El hueco de la muerte en interfase** (§6ter): con G1/S apagado, morir exige llegar a G2/M.
6. Propuesta C, **degradada el 2026-12-24** de propuesta principal a requisito de generalidad para
   escenarios agudos: está desactivada en esta configuración y en todo el rango de dosis del
   experimento semanal. Véase la reevaluación al final de C. Si alguna vez se retoma, sigue
   necesitando datos que acoten la tolerancia (fracción de células arrestadas en el tiempo,
   cinética de la primera mitosis).

**El giro del 2026-12-24.** Este documento apostaba por la cronología —el instante único, la
retención— como el problema principal. Las medidas de ese día lo mueven: lo que falla no es *cuándo*
se mira, sino *qué* se mira. Las dos carencias que de verdad muerden son de mecanismo.

---

## 6bis. Calibración contra el único dato experimental (2026-12-22)

**Dato:** SF = 0,56 a 0 mg/mL y 3,55 Gy. Uno solo, frente a 14 grados de libertad continuos del
modelo. Un dato fija exactamente un parámetro, así que el trabajo está en fijar los otros 13 desde
fuera.

### Secuencia seguida

1. **Cerrar lo estructural, sin mirar el SF.** Modo `per_misrejoin` (orden causal, §3.5) y **control
   G1/S defectivo** por la mutación p53 R280K de MDA-MB-231 (§3.4, §5.6). Esta última es una
   decisión sobre la línea celular, tomada por la biología; si se tomase mirando qué valor reproduce
   el SF, el único dato se habría gastado ahí.
2. **Fijar desde la literatura y la medida:** duplicación 65 h (medida), fracciones del ciclo,
   umbrales G2/M 10–20 DSB, ventanas de integración, factores a 1,0.
3. **Una sola perilla: `q`.** Es la menos acotada por fuera (el 0,5 publicado se refiere a
   intercambios intercromosómicos, que el modelo aún no cuenta), domina el resultado, y es monótona
   en SF, así que el ajuste es único.
4. **Ajustar `q` y sólo `q`.**

### Resultado

| M_half | 4,5 | 6,0 | 8,5 | **9,0** | 9,5 | 11,0 |
|---|---|---|---|---|---|---|
| q | 0,1428 | 0,1091 | 0,0783 | **0,0741** | 0,0704 | 0,0611 |
| SF (240 células) | 0,338 | 0,417 | 0,542 | **0,567** | 0,579 | 0,608 |

Confirmado a 800 células: **SF = 0,5600 ± 0,0651** entre repeticiones, error estándar de la media
0,0206. Que caiga en 0,5600 clavado es coincidencia de redondeo, y 240 células no distinguen 8,5 de
9,0 (difieren 0,025, por debajo del ruido), así que la cifra honesta es **M_half = 9,0 ± ~0,5**.

### Dos consecuencias que hay que tener presentes

**Este punto ha dejado de ser evidencia.** El modelo reproduce 0,56 por construcción; su crédito
predictivo a esta dosis es cero. Lo que valida son las condiciones con nanopartículas a dosis
igualada, y sólo si no se reajusta nada por escenario.

**El modelo ha quedado reducido a un solo mecanismo.** Con G1/S incapaz de matar y los umbrales de
muerte de G2/M (24 y 48 DSB) nunca alcanzados —la mediana de DSB en el instante decisivo es 1—,
**las 352 muertes son catástrofe mitótica, el 100%**. Los seis umbrales de DSB son hoy inertes a
esta dosis. Es decir: un mecanismo, un parámetro ajustado, un dato. El ajuste es exacto porque no
puede no serlo, y no discrimina entre «bien por las razones correctas» y «bien compensando un error
estructural». Con un único punto esas dos situaciones son indistinguibles.

Lo que rompería la degeneración: **SF a más de una dosis**. Con dos o tres puntos se puede separar
`q` de los umbrales.

## 6ter. Correcciones tras revisión externa (2026-12-22)

Revisión de ChatGPT sobre la descripción de este documento (no vio el código). Tres de sus puntos
obligan a corregir, y uno de ellos es un error mío.

### Error corregido: conservar el arresto en G1/S estaba al revés

Apagué las muertes de G1/S pero mantuve `arrest_G1S = 8`, justificándolo con que «el arresto en G1 no
es íntegramente p53-dependiente». **Eso estaba invertido.** La vía p53 → p21 → inhibición de CDK2
*es* el punto de control G1, y su pérdida es la consecuencia más canónica de un p53 no funcional: el
arresto es lo **primero** que una línea R280K debería perder.

Medido sobre 800 células con `q` calibrado:

| | SF | arrestadas vivas |
|---|---|---|
| `arrest_G1S = 8` | 0,5600 ± 0,0651 | 20,70 de 80 |
| `arrest_G1S` fuera de alcance | 0,5550 ± 0,0380 | **1,60** de 80 |

La supervivencia no se mueve (0,21 σ, así que **`q` no necesita reajuste**), pero cerca de **una
cuarta parte de las células estaba siendo arrestada por un punto de control que esta línea no
debería tener**. Corregido: los tres umbrales de G1/S fuera de alcance. No introduce ninguna muerte,
porque la cascada prueba necrosis → apoptosis → arresto y con los tres inalcanzables devuelve
`'Continue'` siempre; fallar el arresto no se encamina a muerte en este código.

### Las etiquetas de muerte nombran mecanismos, no modalidades

Tiene razón en que **la catástrofe mitótica no es por sí misma una modalidad de muerte**, sino una
mitosis aberrante que desemboca en apoptosis, necrosis o senescencia. El modelo no distingue ninguna
de las tres. Léase `MitoticCatastrophe` como *letalidad que escala con las malas reuniones
acumuladas y se juzga al entrar en mitosis*, sea lo que sea que la ejecute; y `q` como probabilidad
efectiva de pérdida de capacidad reproductiva por mala reunión. El informe lo dice ahora
explícitamente, para que «100% catástrofe mitótica» no se lea como una afirmación biológica.

Su cita de apoptosis observada en MDA-MB-231 irradiadas **no discrimina**: si la catástrofe mitótica
se ejecuta como apoptosis, observar apoptosis es justo lo que el modelo predice. Es compatible, no
contraria.

### Hueco real: no hay muerte en interfase

Con G1/S apagado, **morir exige alcanzar el punto de control G2/M**. No hay vía de muerte en
interfase, así que la apoptosis independiente de p53 y la muerte por errores de replicación no están
representadas, y una célula que no cicla es inmortal. Es un hueco estructural, no de nombre, y pesa
sobre la extrapolación a nanopartículas: si parte de la letalidad real no depende de dividirse y en
el modelo toda depende, las formas dosis-respuesta divergen, y con un solo punto de calibración eso
es invisible.

Matiz: la vía dirigida por daño **existe** (los umbrales de G2/M, 24 y 48 DSB) pero está casi siempre
inerte, porque la mediana de DSB en el instante decisivo es 1: ese instante cae mucho después de que
el daño se repare, y sólo el 3–5% de las decisiones ocurren durante la irradiación. No falta el
mecanismo: lo desactiva el problema del instante puntual (§3.1). Otro argumento, por camino distinto,
para la propuesta C.

### Otros dos puntos suyos, aceptados

- Los umbrales de muerte no se deducen del de arresto por factores multiplicativos. Ya estaba dicho
  en §6 como decisión de modelado y no dato.
- Que ~50% de los intercambios sean asimétricos **no es** P(muerte | intercambio intercromosómico):
  son magnitudes distintas. §5.5 encadenaba eso demasiado rápido. La cadena tiene dos pasos con
  pérdida: una «mala reunión» del modelo no es un intercambio citogenético, y no todo dicéntrico
  mata. Debilita el «usar 0,5» que quedaba como pendiente.

### Un punto suyo que no aplica

Advierte de no usar las células que no completan mitosis para justificar la calibración, por ser
salida del simulador y no dato independiente. Correcto como principio, pero **no es lo que se hizo**:
la calibración usó únicamente SF = 0,56. Ese recuento se usó como diagnóstico, y de hecho **no es
información nueva**: las células sin mitosis son, casi exactamente, las muertas (§3.7 bis).

### 3.7 bis. Por qué ~43% de las células no completa ninguna mitosis

No es un hallazgo sobre proliferación: es **el recuento de muertes con otro disfraz**. El veredicto
fatal se dicta en el punto de control **G2/M**, que es la puerta *anterior* a la mitosis, así que una
célula ejecutada allí nunca pasa por M hacia G1 y registra cero divisiones.

Comprobado en la tanda vigente de 800 células: 338 sin dividirse, 356 muertes, 444 vivas. Las 338
están todas muertas —el informe no lista ni una sola `Alive-neverDivided`—, y las 18 muertes
restantes son células que llegaron a dividirse alguna vez antes de morir en un G2/M posterior.

Lo que sí es informativo es el recuento en las **supervivientes**: 2,92 divisiones de media, de donde
sale la colonia de ~8,5 células frente a las 50 contables (§3.7).

## 7. Referencias

Las fuentes de PubMed se citan con su DOI, como exige la herramienta de consulta.

**Puntos de control y umbrales de DSB**

1. Krempler A, Deckbar D, Jeggo PA, Löbrich M. *An imperfect G2M checkpoint contributes to chromosome
   instability following irradiation of S and G2 phase cells.* Cell Cycle 2007;6(14):1682-6.
   [10.4161/cc.6.14.4480](https://doi.org/10.4161/cc.6.14.4480)
2. Deckbar D, Birraux J, Krempler A, et al. *Chromosome breakage after G2 checkpoint release.*
   J Cell Biol 2007;176(6):749-55. [10.1083/jcb.200612047](https://doi.org/10.1083/jcb.200612047)
3. Deckbar D, Jeggo PA, Löbrich M. *Understanding the limitations of radiation-induced cell cycle
   checkpoints.* Crit Rev Biochem Mol Biol 2011;46(4):271-83.
   [10.3109/10409238.2011.575764](https://doi.org/10.3109/10409238.2011.575764)
4. Deckbar D, Stiff T, Koch B, Reis C, Löbrich M, Jeggo PA. *The limitations of the G1-S checkpoint.*
   Cancer Res 2010;70(11):4412-21.
   [10.1158/0008-5472.CAN-09-3198](https://doi.org/10.1158/0008-5472.CAN-09-3198)

**Duración del arresto G2**

5. Bernhard EJ, et al. *The effect of radiation on G2 blocks, cyclin B expression and cdc2 expression
   in human squamous carcinoma cell lines with different radiosensitivities.* Radiother Oncol 1994.
   [enlace](https://www.sciencedirect.com/science/article/abs/pii/0167814094903573)
6. Liu C, Nie J, Wang R, Mao W. *The Cell Cycle G2/M Block Is an Indicator of Cellular
   Radiosensitivity.* Dose Response 2019. [10.1177/1559325819891008](https://doi.org/10.1177/1559325819891008)
7. Wang et al. *Effects of Chk1 inhibition on the temporal duration of radiation-induced G2 arrest in
   HeLa cells.* [PMC4202296](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4202296/)
8. *Three independent mechanisms for arrest in G2 after ionizing radiation.* Cell Cycle 2011;10(5).
   [enlace](https://www.tandfonline.com/doi/abs/10.4161/cc.10.5.14968)

**Aberraciones cromosómicas y letalidad**

9. Nakano M, et al. *Measurement of the relative proportion of symmetrical and asymmetrical
   chromosome-type interchanges induced by gamma radiation in human-hamster hybrid cells.*
   Int J Radiat Biol 1990. [PubMed 2371375](https://pubmed.ncbi.nlm.nih.gov/2371375)
10. *Relationship Between the Radiation Dose and Chromosome Aberrations in Atomic Bomb Survivors.*
    J Radiat Res. [enlace](https://www.jstage.jst.go.jp/article/jrr1960/19/2/19_2_126/_pdf/-char/en)

**Línea celular**

11. Dai X, et al. Tabla de caracterización de líneas de cáncer de mama (MDA-MB-231: triple negativa,
    claudin-low, p53 R280K).
    [PMC5325553](https://pmc.ncbi.nlm.nih.gov/articles/PMC5325553/table/pone.0172832.t001)
12. Lodhia K, et al. *Respuesta p53-dependiente al daño en el ADN en líneas de cáncer de mama*
    (preprint, 2024). [repositorio UH](https://uhra.herts.ac.uk/id/eprint/12031/1/2024.09.05.611436v1.full.pdf)

**Paquete base**

13. Bertolet A, et al. ChronoDNARepair. Este repositorio es un fork con modificaciones locales;
    ver `../CLAUDE.md`.
