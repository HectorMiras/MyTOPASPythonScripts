# Supervivencia clonogénica simulada de MDA-MB-231 con nanopartículas de oro irradiadas con I-125

Resultados de ChronoDNARepair sobre el daño de TOPAS-nBio. 22 de diciembre de 2026.

---

## 1. Resultado principal

**A dosis igualada, el modelo no distingue ninguno de los escenarios con nanopartículas
del control.** Ninguna diferencia alcanza 1,5 σ, el signo no es monótono con la
concentración, y la agregación no cambia nada. Dos modelos de reparación distintos, calibrados
por separado, llegan a la misma conclusión.

Esto es coherente con que **el efecto de las nanopartículas en esta simulación sea únicamente
realce físico de dosis**. Los mecanismos de radiosensibilización no dna-céntricos (estrés
oxidativo, daño mitocondrial, interferencia con el ciclo) no están representados en una cadena
TOPAS → SDD → ChronoDNARepair, y no podrían estarlo: la cadena sólo transporta lesiones en el ADN.

> El resultado negativo se origina **aguas arriba, en TOPAS**, no en ChronoDNARepair. A dosis
> igualada el daño de entrada es indistinguible entre escenarios: mismo rendimiento de DSB por Gy
> y mismo espectro de complejidad (§5). ChronoDNARepair no puede separar lo que llega idéntico.

![Supervivencia por escenario](figs/fig1_sf_escenarios.png)

*Figura 1. Fracción de supervivencia clonogénica a dosis igualada. 800 células por punto
(80 células × 10 repeticiones). El panel A usa línea base cero, que es la lectura honesta de
barras; el panel B amplía para que se vean las barras de error. Éstas son el error estándar de
la media sobre las 10 repeticiones.*

---

## 2. Qué se ha simulado

| | |
|---|---|
| Línea celular | MDA-MB-231 (mama, triple negativo, **p53 R280K**) |
| Fuente | I-125, decaimiento exponencial, semivida 59,39 d |
| Irradiación | 24 h, dosis acumulada **3,55 Gy** (tope por célula) |
| Nanopartículas | oro, 15 nm, en el citoplasma; **todas fuera del núcleo** |
| Muestra | 80 células × 10 repeticiones = **800 células** por punto |
| Rejilla temporal | 0–312 h, resolución 1 h → 3 h → 12 h (89 puntos) |
| Tiempo de duplicación | 65 h (G1 0,426 · S 0,297 · G2 0,212 · M 0,065) |

Los cinco escenarios son el control sin nanopartículas (`med0-cell0`) y cuatro cargas:
`cell1` y `cell5` (concentración creciente), cada una en disposición dispersa y agregada.

**La dosis está igualada por construcción**: cada célula acumula daño hasta su propio tope de
3,55 Gy. La dosis realmente leída fue 3,521–3,530 Gy en los cinco escenarios, una dispersión de
0,009 Gy (0,3 %). Las comparaciones son por tanto a igual dosis, no a igual actividad.

### Configuración del destino celular

El control G1/S está puesto **defectivo por p53**: los tres umbrales fuera de alcance, de modo
que ni mata ni detiene. Es una decisión sobre la línea celular, tomada **antes** del ajuste y no
mirando la supervivencia que producía: MDA-MB-231 porta p53 R280K, y la vía p53 → p21 → inhibición
de CDK2 *es* el control G1/S, así que la detención en G1 es lo primero que pierde una línea así.

La catástrofe mitótica se sortea en modo `per_misrejoin`: una tirada por cada mala reunión en el
momento en que se forma, con `p = 1-(1-q)^M`. Es el orden mecanísticamente correcto —la aberración
se crea al reunir mal los extremos, no al dividirse la célula— y hace que la letalidad no dependa
de cuántas veces se divida la célula.

---

## 3. La calibración, y lo que no demuestra

![Curvas de calibración](figs/fig2_calibracion.png)

*Figura 2. Barrido de `misrejoins_at_half_lethality` (M½) contra el único dato experimental
disponible, SF = 0,56 a 0 mg/mL y 3,55 Gy. **Atención: las escalas verticales de los dos paneles
son distintas**, porque los rangos útiles de M½ no se parecen. La pendiente es ~0,03 de SF por
unidad de M½ en `standard` y ~0,08 en `foci_cycle`.*

| modelo | M½ ajustado | q | SF obtenida | desviación del objetivo |
|---|---|---|---|---|
| `standard` | 9,0 | 0,0741 | 0,5550 ± 0,0120 | 0,21 σ |
| `foci_cycle` | 2,3 | 0,2602 | 0,5625 ± 0,0097 | 0,26 σ |

**`q` no es transferible entre modelos.** `standard` empareja extremos de rotura por geometría y
llega al instante decisivo con una mediana de 8 malas reuniones; `foci_cycle` sortea la mala
reunión como `pMisrepair × complejidad/2` y llega con 2. Cada una tiene que ser 3,5 veces más
letal en el segundo modelo. Usar la `q` de uno con el otro mueve la supervivencia unos 0,18.

> ### Este punto de dosis ya no es evidencia
>
> `misrejoins_at_half_lethality` es **la única cantidad ajustada** al dato; todo lo demás está
> medido o tomado de la literatura. Un dato restringe exactamente un grado de libertad, y el
> modelo reproduce 0,56 **por construcción**. Sólo los escenarios con nanopartículas a dosis
> igualada ponen el modelo a prueba, y sólo mientras no se reajuste nada por escenario —que es
> justamente lo que se ha hecho: `q` quedó congelada en los cuatro escenarios con NP.
>
> Con una sola dosis, el ajuste no puede distinguir acertar por las razones correctas de compensar
> un error estructural. Más de una dosis sí lo haría.

---

## 4. Supervivencia por escenario

### `standard` (q = 0,0741)

| escenario | SF ± EEM | dosis (Gy) | divisiones/célula | sin dividir | muertes |
|---|---|---|---|---|---|
| control | 0,5550 ± 0,0120 | 3,527 | 1,85 | 338 | 356 |
| cell1 disperso | 0,5813 ± 0,0168 | 3,530 | 1,91 | 325 | 335 |
| cell1 agregado | 0,5763 ± 0,0147 | 3,529 | 1,94 | 322 | 339 |
| cell5 disperso | 0,5375 ± 0,0161 | 3,521 | 1,82 | 359 | 370 |
| cell5 agregado | 0,5537 ± 0,0239 | 3,525 | 1,86 | 342 | 357 |

### `foci_cycle` (q = 0,2602)

| escenario | SF ± EEM | dosis (Gy) | divisiones/célula | sin dividir | muertes |
|---|---|---|---|---|---|
| control | 0,5625 ± 0,0097 | 3,527 | 1,92 | 334 | 350 |
| cell1 disperso | 0,5675 ± 0,0100 | 3,530 | 1,92 | 331 | 346 |
| cell1 agregado | 0,5850 ± 0,0117 | 3,529 | 2,03 | 320 | 332 |
| cell5 disperso | 0,5662 ± 0,0164 | 3,521 | 1,94 | 344 | 347 |
| cell5 agregado | 0,5813 ± 0,0183 | 3,525 | 1,99 | 325 | 335 |

### Diferencias respecto al control

| escenario | `standard` | `foci_cycle` |
|---|---|---|
| cell1 disperso | +0,0263 (1,27 σ) | +0,0050 (0,36 σ) |
| cell1 agregado | +0,0213 (1,12 σ) | +0,0225 (1,48 σ) |
| cell5 disperso | **−0,0175** (0,87 σ) | +0,0037 (0,19 σ) |
| cell5 agregado | −0,0013 (0,05 σ) | +0,0188 (0,91 σ) |

Tres observaciones:

1. **Ninguna diferencia llega a 1,5 σ.** Con 800 células por punto, el modelo no resuelve ningún
   efecto.
2. **El signo no es monótono con la concentración** y ni siquiera coincide entre modelos: en
   `cell5 disperso`, `standard` da un efecto negativo y `foci_cycle` positivo. Esto es la firma
   del ruido, no de un efecto débil.
3. **La agregación no produce un patrón.** Agregado está por encima de disperso en `cell5` en
   ambos modelos y por debajo en `cell1` con `standard`: incoherente.

---

## 5. Por qué: el daño de entrada es indistinguible

![Distribución de complejidad](figs/fig3_complejidad.png)

*Figura 3. Espectro de complejidad de los sitios de DSB, 20 células × 100 runs por escenario.
La complejidad es `2·nDSB + nSSB + nBD` por sitio. `standard` sólo distingue ≤4 de >4 (reparación
20 veces más lenta por encima del umbral); `foci_cycle` la gradúa en 19 niveles.*

| escenario | DSB | dosis (Gy) | rendimiento (DSB/Gy) | complejidad > 4 |
|---|---|---|---|---|
| control | 2729 | 73,01 | 37,38 | 6,63 % |
| cell1 disperso | 2796 | 77,57 | 36,05 | 6,72 % |
| cell1 agregado | 2878 | 77,35 | 37,21 | 6,22 % |
| cell5 disperso | 3400 | 93,82 | 36,24 | 6,56 % |
| cell5 agregado | 3470 | 93,30 | 37,19 | 6,28 % |

El rendimiento varía entre 36,05 y 37,38 DSB/Gy (3,6 % de recorrido) y la fracción compleja entre
6,22 y 6,72 % (medio punto). La forma de la distribución es la misma en los cinco: ~51 % en
complejidad 2, ~30 % en 3, ~12 % en 4.

**A dosis igualada las nanopartículas no cambian ni el número de DSB ni el espectro de
complejidad.** Esto explica el resultado negativo por completo, y lo explica *antes* de llegar a
ChronoDNARepair.

Hay además una razón geométrica. Las 62 262 nanopartículas de la configuración agregada están
**todas fuera del núcleo**: la más cercana queda a 4667 nm de un radio nuclear de 4650 nm, 17 nm
por fuera, y la más lejana a 10 270 nm. Ocupan la corteza citoplasmática. Los electrones Auger de
corto alcance que generan depositan su energía mayoritariamente antes de alcanzar el ADN, de modo
que su contribución al espectro de daño nuclear se diluye en la del fondo de I-125.

---

## 6. Reparto de la letalidad

![Causas de muerte](figs/fig4_causas.png)

*Figura 4. Mecanismo que resuelve cada muerte, sobre 800 células.*

| modelo | catástrofe mitótica | apoptosis (umbral DSB) | necrosis |
|---|---|---|---|
| `standard` | 351–363 | 0–7 | 0 |
| `foci_cycle` | 195–224 | 123–140 | 0 |

En `standard` **todas las muertes son catástrofe mitótica**: los seis umbrales sobre el recuento
de DSB son inertes a esta dosis, porque la mediana de DSB en el paso decisivo es 1. `foci_cycle`
reparte ~60/40, porque su reparación más rápida deja un recuento de DSB que el umbral de apoptosis
en G2/M todavía alcanza.

> **Las etiquetas nombran mecanismos, no modalidades de muerte.** La catástrofe mitótica no es en
> sí una forma de morir: es una mitosis aberrante que desemboca en apoptosis, necrosis o
> senescencia, y el modelo no distingue cuál. Léase como letalidad que escala con las malas
> reuniones acumuladas y se juzga al entrar en mitosis, y `q` como una probabilidad efectiva de
> perder capacidad reproductiva por mala reunión.

---

## 7. Comparación de los dos modelos

| | `standard` | `foci_cycle` |
|---|---|---|
| Emparejamiento de extremos | geométrico, por distancia | a través de focos de reparación |
| Uso de la complejidad | un bit (≤4 / >4) | graduada, 19 niveles |
| Malas reuniones en el paso decisivo | mediana 8 | mediana 2 |
| q calibrada | 0,0741 | 0,2602 |
| Recorrido de SF entre escenarios | 0,0438 | **0,0225** |
| EEM medio | 0,0167 | **0,0132** |
| Muertes | 100 % catástrofe mitótica | ~62 % CM, ~38 % apoptosis |

**`foci_cycle` es menos ruidoso**: la mitad de recorrido entre escenarios y menor error estándar
en cuatro de los cinco. Eso hace su resultado negativo algo más convincente.

> ### El modelo mueve más que el escenario
>
> Las diferencias entre los dos modelos en el mismo escenario (hasta 0,0287 en `cell5 disperso`)
> son **mayores que casi todas las diferencias entre escenarios dentro de cada modelo**. La
> conclusión robusta es «no hay efecto más allá de la dosis», no ningún valor concreto de SF por
> escenario. Cualquier cifra de SF que se cite debe ir acompañada del modelo que la produjo.

---

## 8. Limitaciones

Lo que este trabajo **no** demuestra, por orden de importancia.

**La rejilla temporal no alcanza el ensayo real.** El ensayo cuenta colonias de ≥ 50 células, que
con 65 h de duplicación necesitan log₂(50) = 5,6 divisiones, o 367 h. La rejilla termina en 312 h
y permite como mucho 4,8 divisiones (~28 células).

En la práctica se queda aún más corta. La media sobre las 800 células es de 1,85–2,03 divisiones,
pero esa media incluye a las muertas: entre 320 y 359 células no se dividen nunca, y son
esencialmente las que mueren. Repartiendo el total entre los ~444 supervivientes del control
`standard` resulta **como mucho 3,3 divisiones por superviviente**, es decir colonias de **unas 10
células** (es una cota superior: las muertas aportan algo, así que la cifra real es algo menor).
Muy lejos de las 50 que hace falta contar. **«Vivo al final» es una extrapolación de alrededor de
una duplicación, no un recuento de colonias.**

**No hay ruta de muerte en interfase.** Con G1/S apagado, morir exige llegar al control G2/M. La
apoptosis independiente de p53 y la muerte por error de replicación no están representadas, y una
célula que no cicla no puede morir. La ruta por daño existe (los umbrales de G2/M) pero es casi
siempre inerte: la mediana de DSB en el paso decisivo es 1, y sólo un 5 % de las decisiones ocurre
durante la irradiación.

**El destino se decide en un único instante.** El veredicto del control sólo se aplica cuando el
reloj de transición de etapa vence, instante que sale de un sorteo exponencial. Con los DSB sin
reparar oscilando durante una exposición prolongada, que una célula muera depende de si su reloj
vence en un pico o en un valle. Las ventanas de integración (4 h en G1/S, 1 h en G2/M) mitigan esto
pero no lo eliminan.

**`foci_cycle` no está validado, sólo probado.** Nunca había funcionado: hubo que corregir cuatro
defectos antes de que produjera nada plausible (deduplicación de emparejamientos, promoción de
estado de los focos, `sigmaDistance` sin inicializar, y un `return` ausente en el mecanismo MMEJ).
`standard` no está afectado por ninguno y se verificó inalterado. El acuerdo entre los dos modelos
es tranquilizador, pero no es una validación independiente.

**Un solo dato experimental.** Véase §3. El modelo tiene del orden de 14 grados de libertad
continuos frente a un punto.

---

## 9. Procedencia y reproducibilidad

Todas las cifras de este documento se han extraído de los `chronorepair_stats_summary.txt` que
escriben las propias corridas, no de notas.

Datos en `TOPAS_CellsNPs/work/NanoBrachy-CellColony-MDAMB231-<escenario>/`:

| subdirectorio | contenido |
|---|---|
| `chronorepair/` | `standard`, los cuatro escenarios con NP |
| `chronorepair_standard_cal/` | `standard`, control (sólo `med0-cell0`) |
| `chronorepair_focicycle/` | `foci_cycle`, los cinco escenarios |

> **Aviso.** `med0-cell0/chronorepair/` contiene una corrida **obsoleta y no comparable**:
> es anterior a la calibración (q = 0,0783, `arrest_G1S` = 8, p53 competente, SF = 0,4612). Se ha
> dejado donde estaba para no destruir datos, pero el control válido de `standard` es
> `chronorepair_standard_cal/`. No mezclar.

Para reproducir, desde `ChronoRepair-HM/examples/`:

```bash
# foci_cycle: el INI vigente ya lleva esta calibración
../../venv/bin/python I125_cellsnp_exposure.py I125_cellsnp_exposure.ini

# standard: cambiar en el INI
#   dsb = standard
#   misrejoins_at_half_lethality = 9.0
```

En cada corrida se cambió únicamente `damage_path` y `output_subdir`. Todo lo demás, `q` incluida,
quedó congelado entre escenarios.

Datos de la figura 3 en `docs/figs/complexity_distribution.csv`.
El modelo de destino celular está descrito en [`modelo_destino_celular.md`](modelo_destino_celular.md).
