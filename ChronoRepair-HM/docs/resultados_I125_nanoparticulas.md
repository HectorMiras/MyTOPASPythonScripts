# Supervivencia clonogénica simulada de MDA-MB-231 con nanopartículas de oro irradiadas con I-125

Resultados de ChronoDNARepair sobre el daño de TOPAS-nBio. 22 de diciembre de 2026.

---

## 1. Resultado principal

**A dosis igualada, el modelo no distingue ninguno de los escenarios con nanopartículas
del control.** Ninguna diferencia alcanza 1 σ, el signo no es monótono con la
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

*Figura 1. Fracción de supervivencia clonogénica a dosis igualada. 80 células de TOPAS por punto,
cada una propagada por 10 repeticiones de ChronoDNARepair. El panel A usa línea base cero, que es
la lectura honesta de barras; el panel B amplía para que se vean las barras de error. Éstas son el
error estándar de la media, que suma el muestreo de las 80 células a la estocasticidad del modelo
(§4, «La barra de error correcta»). Generada por `docs/fig1_sf_escenarios.py`.*

---

## 2. Qué se ha simulado

| | |
|---|---|
| Línea celular | MDA-MB-231 (mama, triple negativo, **p53 R280K**) |
| Fuente | I-125, decaimiento exponencial, semivida 59,39 d |
| Irradiación | 24 h, dosis acumulada **3,55 Gy** (tope por célula) |
| Nanopartículas | oro, 15 nm, en el citoplasma; **todas fuera del núcleo** |
| Muestra | **80 células** de TOPAS por punto, cada una × **10 repeticiones** del modelo |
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
| `standard` | 9,0 | 0,0741 | 0,5550 ± 0,0239 | 0,21 σ |
| `foci_cycle` | 2,3 | 0,2602 | 0,5625 ± 0,0194 | 0,13 σ |

La σ de la última columna es la EEM del modelo (§4). No mide acuerdo: `q` se ajustó **a** este
punto, así que la desviación es el residuo del ajuste. El dato experimental tiene además su propio
± 0,06, mayor que cualquiera de las dos.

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

### Qué es `q` en realidad: deleciones pequeñas, no intercambios

*Añadido el 2026-12-24, tras medir la fracción intercromosómica de las malas reuniones.*

Leído literalmente, `q` es la probabilidad de que **una** mala reunión, por sí sola, le cueste a la
célula su capacidad reproductiva. Al ajustarlo se daba por supuesto qué lesión es ésa: mala reunión
= extremos equivocados unidos = **intercambio cromosómico**, es decir dicéntrico, anillo o
translocación. Y un dicéntrico mata de forma limpia: dos centrómeros tiran del cromosoma hacia los
dos polos en anafase, se forma un puente y la división se rompe o se bloquea. Eso sí es muerte
reproductiva, con mecanismo.

**No es lo que el modelo produce.** Contando las malas reuniones por cromosoma sobre 800 corridas de célula con
`standard` (~6 400 eventos), sólo el **9,0 %** une extremos de cromosomas distintos: f = 0,0897 ±
0,0037, o 0,72 intercambios por célula. Las otras nueve de cada diez emparejan **roturas vecinas del
mismo cromosoma**, con identificadores de rotura consecutivos, separación genómica de mediana por
debajo de una kilobase y distancias de 23 a 620 nm, y cada par aparece dos veces, que son las dos
uniones recíprocas. Eso no es un intercambio: es una **deleción intersticial** del fragmento que
queda entre las dos roturas, casi siempre diminuto. Una deleción submegabase no tiene ningún
mecanismo por el que impedir una mitosis; es sobrevivible salvo que caiga sobre algo esencial, y eso
es un suceso raro, no de probabilidad 0,074.

La causa es estructural, no un fallo: con σ = 0,25 µm y ~0,24 µm de desplazamiento difusivo en toda
la corrida, el emparejamiento sólo alcanza al vecino inmediato, y la geometría nuclear de TOPAS, que
coloca los cromosomas en territorios, pone a ese vecino en el mismo cromosoma.

**Lo llamativo aparece al hacer la cuenta.** La letalidad que el modelo produce es
`p = 1-(1-0,0741)^8,03 = 0,461`, coherente con el SF medido. Repartida **sólo entre los 0,72
intercambios intercromosómicos**, sale **0,576 de letalidad por intercambio** — un número
mecanísticamente razonable: un dicéntrico es casi siempre letal, pero no siempre, y cerca de la
mitad de los intercambios son translocaciones recíprocas, que son viables. Es decir que **el ajuste
de `q` está dando, por una ruta equivocada, aproximadamente la letalidad correcta**: reparte sobre
ocho lesiones mayormente inocuas una mortalidad que pertenece a 0,72, y la aritmética de
`1-(1-q)^M` hace que el total cuadre.

> **Aviso sobre el 0,576: es una inferencia, no una medida ni un valor publicado.** Lo medido son
> `q = 0,0741` (ajustado al control), las 8,03 malas reuniones y las 0,72 intercromosómicas por
> célula. El 0,576 sale de **suponer** que toda la letalidad que el modelo produce pertenece en
> realidad a los intercambios y ninguna a las deleciones, y de redistribuirla sobre ellos. Esa
> suposición es el argumento de esta sección, no un resultado independiente de él, así que la cifra
> no puede usarse después como si confirmara el argumento. Tampoco está contrastada contra ninguna
> letalidad por aberración de la literatura. Vale como orden de magnitud —y que caiga cerca de 0,5
> en lugar de 0,05 o de 5 es lo único que se le pide—, no como parámetro.

De ahí salen dos lecturas opuestas, y hay que quedarse con las dos:

- **El modelo no está roto, está mal etiquetado.** Reproduce el control y responde de forma sensata
  a cambios en la cantidad de daño, porque las malas reuniones escalan con las DSB tanto si son
  deleciones como si son intercambios. Nada de lo dicho en §4 sobre las diferencias entre escenarios
  cambia: esas comparaciones son a dosis igualada y con `q` congelada, y no dependen de cómo se
  llame la lesión.
- **La coincidencia sólo aguanta mientras el cociente intercambios/deleciones no cambie**, y ese
  cociente depende de σ, de la difusión, de la densidad local de daño y de la geometría nuclear
  — precisamente lo que cambia al cambiar de dosis, de tasa de dosis o de línea celular. **Por eso
  `q` no es transferible**: no porque esté mal ajustada, sino porque lo que ajusta no es una
  propiedad de las lesiones, sino de la mezcla.

Hay además un déficit citogenético que esto deja medido: los 0,72 intercambios por célula implican
**0,180 ± 0,007 dicéntricos**, frente a los ~0,35-0,70 por célula que los coeficientes publicados dan
a esta dosis y protracción. Un factor 1,9-3,9 **de menos**, no de más. Y da una predicción con filo:
si se implementara el fallo de unión de roturas aisladas y los dicéntricos subieran a esa banda, con
una letalidad por intercambio de 0,58 —el valor inferido más arriba, con la salvedad que lleva—
el extremo bajo (0,35) reproduce el control casi clavado
(SF = 0,548) y el alto (0,70) lo hunde a 0,30. **El extremo bajo de la banda publicada es compatible
con el control sin reajustar nada; el alto no.** Se comprueba sin tocar `q`.

El detalle, las fuentes de los coeficientes y lo que haría falta para cerrar el hueco están en
[`comparativa_chronorepair_medras_damaris.md`](comparativa_chronorepair_medras_damaris.md).

---

## 4. Supervivencia por escenario

### La barra de error correcta, y la que estuvo publicada aquí hasta el 2026-12-24

> **Corrección.** Hasta esta fecha las tablas de abajo daban como EEM la desviación entre las 10
> repeticiones dividida por √10. **Eso subestima el error aproximadamente a la mitad**, y las
> cifras de σ que acompañaban a las diferencias estaban infladas en la misma proporción.

El script corre las `n_repeats` repeticiones sobre **los mismos** 80 directorios de célula
(`examples/I125_cellsnp_exposure.py:234`, con `cell_indices` calculado una sola vez fuera del
bucle). Y hay más: el fondo de daño de cada célula son 100 runs que suman 3,64–3,81 Gy, de modo
que alcanzar el tope de 3,55 Gy consume **93–98 de los 100**. Las repeticiones no remuestrean el
daño: lo comparten casi entero y difieren sólo en los sorteos de reparación, difusión y destino.

Por eso `sd_repeticiones/√10` responde a la pregunta equivocada. Mide con qué precisión se conoce
la respuesta del modelo **para ese conjunto fijo de 80 células**, y tiende a cero si se añaden
repeticiones. Pero al comparar escenarios, cada escenario es **un conjunto de 80 células de TOPAS
distinto**, y esa incertidumbre de muestreo no se cancela al repetir: es justo la que separa un
escenario de otro.

Se descompone con los datos que el propio script ya escribe. De
`chronorepair_timeofdeath_*.csv` se reconstruye en cuántas repeticiones murió cada célula, lo que
da una probabilidad de muerte por célula `p_i`; de ahí

```
var_entre_células(real) = var(p_i) − media(p_i(1−p_i)) / n_repeticiones
EEM² = var_entre_células(real)/n_células + media(p_i(1−p_i))/(n_células·n_repeticiones)
```

Sobre el control de `standard`: las células difieren de verdad entre sí (sd 0,160 tras descontar
el ruido binomial), el término de muestreo vale 0,0179, el de estocasticidad 0,0159, y la **EEM
correcta es 0,0239**, frente al 0,0120 que figuraba antes. El término mayor es el que faltaba.
Dato colateral: 78 de las 80 células mueren en alguna repetición y ninguna muere en las diez, así
que el destino no está determinado por el daño de la célula.

**Esto refuerza el resultado nulo, no lo debilita.** Las barras pequeñas inflaban la
significación; con la buena, la mayor diferencia entre escenarios baja de 1,27 σ a 0,85 σ y todas
quedan por debajo de 1 σ.

El cálculo está en `docs/sf_error.py`, y el script de producción lo imprime ahora en el resumen
junto al aviso de no usar `sd/√n`. Las dos implementaciones se comprobaron por separado sobre la
misma corrida y coinciden cifra a cifra.

### `standard` (q = 0,0741)

| escenario | SF ± EEM | dosis (Gy) | divisiones/célula | sin dividir | muertes |
|---|---|---|---|---|---|
| control | 0,5550 ± 0,0239 | 3,527 | 1,85 | 338 | 356 |
| cell1 disperso | 0,5813 ± 0,0197 | 3,530 | 1,91 | 325 | 335 |
| cell1 agregado | 0,5763 ± 0,0239 | 3,529 | 1,94 | 322 | 339 |
| cell5 disperso | 0,5375 ± 0,0237 | 3,521 | 1,82 | 359 | 370 |
| cell5 agregado | 0,5537 ± 0,0188 | 3,525 | 1,86 | 342 | 357 |

### `foci_cycle` (q = 0,2602)

| escenario | SF ± EEM | dosis (Gy) | divisiones/célula | sin dividir | muertes |
|---|---|---|---|---|---|
| control | 0,5625 ± 0,0194 | 3,527 | 1,92 | 334 | 350 |
| cell1 disperso | 0,5675 ± 0,0197 | 3,530 | 1,92 | 331 | 346 |
| cell1 agregado | 0,5850 ± 0,0219 | 3,529 | 2,03 | 320 | 332 |
| cell5 disperso | 0,5662 ± 0,0228 | 3,521 | 1,94 | 344 | 347 |
| cell5 agregado | 0,5813 ± 0,0214 | 3,525 | 1,99 | 325 | 335 |

### Diferencias respecto al control

| escenario | `standard` | `foci_cycle` |
|---|---|---|
| cell1 disperso | +0,0263 (0,85 σ) | +0,0050 (0,18 σ) |
| cell1 agregado | +0,0213 (0,63 σ) | +0,0225 (0,77 σ) |
| cell5 disperso | **−0,0175** (0,52 σ) | +0,0037 (0,12 σ) |
| cell5 agregado | −0,0013 (0,04 σ) | +0,0188 (0,65 σ) |

Tres observaciones:

1. **Ninguna diferencia llega a 1 σ.** La mayor es +0,85 σ. El modelo no resuelve ningún efecto.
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

### Y tampoco cambian la geometría: malas reuniones por escenario (2026-12-24)

El rendimiento de DSB y el espectro de complejidad son resúmenes **por sitio**: ninguno lleva la
disposición espacial de las roturas en el núcleo. Y eso importa, porque `standard` empareja
extremos **por proximidad**, así que un daño con el mismo número y la misma complejidad pero
espacialmente más correlacionado —lo que cabría esperar de la agregación, que concentra las
emisiones Auger en unos pocos puntos de la corteza— daría más malas reuniones y menos
supervivencia. La figura 3 no puede ver eso; el modelo sí.

Medido, relanzando los cuatro escenarios con el contador (eran anteriores a él). **Las SF
reproducen §4 exactamente**, lo que vale de control de regresión:

| escenario | SF | malas reuniones | intercromosómicas | f |
|---|---|---|---|---|
| control | 0,5550 ± 0,0239 | 8,03 ± 0,39 | 0,72 ± 0,07 | 0,090 ± 0,009 |
| cell1 disperso | 0,5813 ± 0,0197 | 7,31 ± 0,37 | **0,52 ± 0,06** | 0,072 ± 0,008 |
| cell1 agregado | 0,5763 ± 0,0239 | 7,92 ± 0,33 | 0,71 ± 0,07 | 0,089 ± 0,009 |
| cell5 disperso | 0,5375 ± 0,0237 | 8,02 ± 0,33 | 0,72 ± 0,07 | 0,090 ± 0,009 |
| cell5 agregado | 0,5537 ± 0,0188 | 8,15 ± 0,35 | 0,75 ± 0,07 | 0,091 ± 0,009 |

Todas las EEM salen de la descomposición de §4, aplicada ahora también a las malas reuniones; la
de `f` usa el estimador de razón, algo conservador. Los cinco puntos se relanzaron el 2026-12-24
con el CSV por célula, y **reprodujeron exactamente** las corridas anteriores (semilla fija), lo
que vuelve a servir de control de regresión.

**La agregación no produce exceso**: agregado queda por encima de disperso en `cell1` y empatado
en `cell5`, sin patrón, igual que pasaba con la SF. El único escenario que se desvía, `cell1
disperso`, se desvía **coherentemente en los dos observables** —menos malas reuniones y más
supervivencia—: es una sola fluctuación del muestreo de esas 80 células, no dos, porque en este
modelo la SF y las malas reuniones están ligadas.

#### El único punto que no sale limpio

**`cell1 disperso` queda a 2,0 σ por debajo del control en intercromosómicas** (0,52 frente a
0,72), y a 1,5 σ en `f`. Es la única comparación de las dieciséis —cuatro escenarios × cuatro
cantidades— que pasa de 1,5 σ, y conviene mirarla antes de darla por ruido.

Tres cosas dicen que lo es:

1. **Una de dieciséis a 2 σ es lo esperable por azar**: el número esperado de comparaciones por
   encima de 2 σ es 16 × 0,045 ≈ 0,7.
2. **El signo va al revés de cualquier mecanismo.** Hay *menos* intercambios con nanopartículas
   que sin ellas. Para que esto fuera real haría falta que el oro *protegiera* la geometría del
   daño, que no es un mecanismo propuesto por nadie.
3. **No es monótono ni coherente.** `cell5 disperso`, con cinco veces más oro, da una diferencia
   de exactamente 0,005 (0,05 σ). Si el efecto fuera real, la concentración alta tendría que
   mostrarlo más, no menos.

Y es la misma fluctuación que ya se veía en la SF: ese escenario tiene menos malas reuniones y más
supervivencia a la vez, porque en este modelo las dos cosas están ligadas. No son dos indicios,
es uno. **La conclusión no cambia, pero queda escrito que ese punto es el menos limpio de los
cinco.**

**El nulo alcanza por tanto a la estructura espacial del daño, no sólo a su cantidad y
complejidad.** Esto es lo que hace que aplicar ChronoDNARepair no sea redundante con la figura 3:
sin el modelo, el nulo se quedaría en «mismo número y misma complejidad», que es estrictamente
menos.

### Y lo sostienen los dos modelos, no uno

Conviene no estrechar esta conclusión más de la cuenta. **`foci_cycle` también empareja por
proximidad**: `RepairThroughCycle` (`processes.py:304`) forma sus focos con
`GetFociFormationProbability`, que es `exp(−d²/2σ²)` con el mismo σ = 0,25 µm
(`processes.py:314` → `555`). Qué extremos acaban juntos en un foco depende de la distancia igual
que en `standard`, de modo que un daño espacialmente más correlacionado movería también su
supervivencia. Que `foci_cycle` dé nulo en los cinco escenarios (§4) **corrobora el punto
espacial**, por la vía de la SF y desde una calibración independiente.

Lo que `foci_cycle` **no** puede aportar es `f`. Una vez formado el foco sortea el fallo con
`pMisrepair × complejidad/2` sin mirar qué extremos lo componen, así que su `f` es cero
estructural (§3). Eso afecta a la identidad cromosómica del fallo, no a la sensibilidad espacial
del modelo entero, y es la razón de no tabular sus malas reuniones por escenario: serían ceros por
construcción, que se leerían mal.

Resumiendo el reparto: la **cantidad y la complejidad** las establece la figura 3 sin necesidad de
ningún modelo de reparación; la **disposición espacial**, los dos modelos; y el **desglose por
cromosoma**, sólo `standard`.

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

*Figura 4. Mecanismo que resuelve cada muerte, sobre las 800 corridas de célula (80 × 10).*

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
| EEM medio | 0,0220 | 0,0210 |
| Muertes | 100 % catástrofe mitótica | ~62 % CM, ~38 % apoptosis |

**`foci_cycle` es algo menos ruidoso**, pero menos de lo que parecía. Con la EEM corregida (§4)
los dos modelos quedan casi igualados —0,0220 frente a 0,0210, con `foci_cycle` por debajo en
tres de los cinco escenarios, empatado en uno y por encima en otro—, porque el término dominante
es el muestreo de las 80 células de TOPAS, que es **el mismo daño para ambos modelos**. Lo que sí
se mantiene es la mitad de recorrido de SF entre escenarios, y es eso, no la barra de error, lo
que hace su resultado negativo algo más convincente.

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

En la práctica se queda aún más corta. La media sobre las 800 corridas de célula es de 1,85–2,03 divisiones,
pero esa media incluye a las muertas: entre 320 y 359 células no se dividen nunca, y son
esencialmente las que mueren. Repartiendo el total entre los ~444 supervivientes del control
`standard` resulta **como mucho 3,3 divisiones por superviviente**, es decir colonias de **unas 10
células** (es una cota superior: las muertas aportan algo, así que la cifra real es algo menor).
Muy lejos de las 50 que hace falta contar. **«Vivo al final» es una extrapolación de alrededor de
una duplicación, no un recuento de colonias.**

**La lesión letal no es la que el nombre dice.** El 91 % de las malas reuniones sobre las que actúa
`q` son deleciones intersticiales submegabase, no intercambios cromosómicos, y el modelo produce un
factor 1,9-3,9 menos dicéntricos de los que la citogenética publicada da a esta dosis. No afecta a
las comparaciones entre escenarios de §4, que son a dosis igualada y con `q` congelada, pero impide
transferir `q` a otra dosis, otra tasa de dosis u otra línea celular. Véase §3, «Qué es `q` en
realidad».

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

# standard: configuración propia desde 2026-12-24
../../venv/bin/python I125_cellsnp_exposure.py I125_cellsnp_exposure_standard.ini
```

En cada corrida se cambió únicamente `damage_path` y `output_subdir`. Todo lo demás, `q` incluida,
quedó congelado entre escenarios.

Datos de la figura 3 en `docs/figs/complexity_distribution.csv`. Las figuras 1 y 5 las generan
`docs/fig1_sf_escenarios.py` y `docs/fig5_curva_dosis.py`, que toman las barras de error de
`docs/sf_error.py`.
El modelo de destino celular está descrito en [`modelo_destino_celular.md`](modelo_destino_celular.md).

---

## 10. Predicción registrada para el experimento de curva de dosis (2026-12-24)

Hay planificado un experimento **sin nanopartículas** que irradia en intervalos de una semana
aprovechando el decaimiento de las fuentes (I-125, T½ = 59,49 d) para obtener una curva de dosis.
Con exposiciones de 24 h, el calendario da un factor 5 en dosis en veinte semanas.

Esta sección se escribe **antes de que exista el dato**. Es una predicción, no un ajuste: `q` queda
congelada en el valor ajustado al único punto de 3,55 Gy, y **la forma de la curva no está ajustada
a nada** — sale del daño de TOPAS y de la cinética del modelo.

![Curva de dosis predicha](figs/fig5_curva_dosis.png)

*Figura 5. Izquierda: supervivencia predicha, 80 células × 10 repeticiones por punto, con el único dato experimental
marcado. Derecha: malas reuniones por célula en log-log, con las pendientes de referencia lineal y
cuadrática. Generada por `docs/fig5_curva_dosis.py`.*

| semana | dosis nominal (Gy) | dosis leída (Gy) | SF predicho |
|---|---|---|---|
| 0 | 3,55 | 3,527 | 0,5550 ± 0,0239 |
| 2 | 3,02 | 3,001 | 0,5963 ± 0,0211 |
| 4 | 2,56 | 2,537 | 0,6438 ± 0,0217 |
| 8 | 1,85 | 1,827 | 0,7513 ± 0,0196 |
| 12 | 1,33 | 1,308 | 0,8012 ± 0,0182 |
| 16 | 0,96 | 0,940 | 0,8512 ± 0,0170 |
| 20 | 0,69 | 0,670 | 0,8912 ± 0,0137 |

La serie se corre variando **únicamente** `maximum_dose_Gy` en
`examples/I125_cellsnp_exposure_standard.ini`. El script deriva la tasa inicial de la dosis entregada
con el tiempo de exposición fijo, `rate = D·λ/(1-e^{-λT})`, así que bajar el tope reproduce
exactamente lo que hace una fuente decaída: menos dosis en las mismas 24 h, a tasa
proporcionalmente menor.

### Las dos cifras predichas

**Exponente de dosis de las malas reuniones: D^1,005** (R² = 0,995 en log-log). Las
intercromosómicas van igual, D^1,09, y la fracción `f` se mantiene entre 0,079 y 0,098 en todo el
rango: **la mezcla de lesiones no depende de la dosis**. Un exponente 1 significa que el
emparejamiento ocurre **dentro del mismo track** de partícula, no entre tracks distintos, que daría
2. Es coherente con lo medido en §3: identificadores de rotura consecutivos y separaciones de
23-620 nm.

**La supervivencia sale exponencial pura: −ln SF = 0,167·D + 0,0006·D²**, con α/β = 264 Gy. El
término cuadrático no mejora el ajuste en absoluto (misma suma de cuadrados que el ajuste sólo
lineal, 0,00081). **El modelo predice una recta, α_ef = 0,169 Gy⁻¹, sin hombro.** Es consecuencia
directa del exponente 1: si las malas reuniones van como D y la letalidad es `1-(1-q)^M`, entonces
−ln SF ∝ M ∝ D.

### Qué falsaría qué

- **Curva recta con α ≈ 0,17 Gy⁻¹**: el modelo acierta forma y escala. Cuidado al leerlo: una
  exposición de 24 h suprime el hombro por el factor de Lea-Catcheside, así que una recta es también
  lo que la radiobiología espera por razones ajenas al modelo. La coincidencia de forma sería poco
  informativa y **la prueba real sería la pendiente**.
- **Curva con hombro**: al modelo le falta un mecanismo con dependencia de dosis distinta de la
  lineal. Es el mismo diagnóstico al que apunta el déficit de intercambios intercromosómicos de §3.
- **Recta con otra pendiente**: es `q` lo que está mal, y pasa a recalibrarse contra la curva entera
  en vez de contra un punto — que es la ganancia principal del experimento.

### Dos avisos de diseño

En todo el rango la supervivencia sólo va de 0,89 a 0,56, y las barras del modelo son de
±0,014-0,024 por punto (EEM corregida, §4). **Para distinguir una pendiente de otra hace falta
precisión experimental comparable en cada punto**, lo que hace imprescindible la eficiencia de siembra semanal con su control sin
irradiar: veinte semanas son veinte pases distintos, y la deriva biológica entraría disfrazada de
efecto de dosis. Los puntos de dosis baja, con SF ~0,9, son los que menos discriminan; si hay que
recortar semanas, conviene recortar por ese extremo.

El decaimiento regala además un brazo que no cuesta nada: **misma dosis, distinta tasa**, alargando
la exposición para compensar. Prueba la **cronología** del modelo, que es su premisa entera y que un
punto único no puede contrastar en absoluto, y **discrimina más que esta curva de dosis**. Está
desarrollado y simulado en §11; si del experimento sólo pudiera pedirse una cosa, sería ese brazo.

### Lo que esta predicción no depende de

Es **robusta a la propuesta C** del modelo de destino celular: la retención no se dispararía en
ningún punto de la serie, porque el instante decisivo cae a 54-66 h con 0-2 DSB y el umbral de
arresto es 15. Véase `modelo_destino_celular.md`, reevaluación de la propuesta C.

---

## 11. El brazo que de verdad discrimina: misma dosis, distinta tasa (2026-12-24)

El calendario de decaimiento regala un segundo brazo que no cuesta fuentes ni semanas de más:
**alargar la exposición para compensar la pérdida de actividad**, de modo que la dosis entregada
sigue siendo 3,55 Gy pero a una tasa cada vez menor. Es el brazo que prueba la **cronología** del
modelo, que es su premisa entera y que un punto único no puede contrastar en absoluto.

| semana | exposición | tasa relativa | SF predicho | malas reuniones | intercromosómicas |
|---|---|---|---|---|---|
| 0 | 24,0 h | 1,00× | 0,5550 ± 0,0239 | 8,03 | 0,72 |
| 4 | 33,3 h | 0,72× | 0,5650 ± 0,0213 | 7,71 | 0,64 |
| 8 | 46,1 h | 0,52× | 0,5912 ± 0,0238 | 7,70 | 0,51 |
| 12 | 63,9 h | 0,38× | 0,5950 ± 0,0226 | 7,32 | 0,40 |
| 16 | 88,5 h | 0,27× | 0,6038 ± 0,0217 | 6,92 | 0,41 |

Se corre variando **únicamente** `irradiation_time_h`; el script deriva la tasa inicial de la dosis
entregada y el tiempo de exposición, así que la dosis leída queda clavada en 3,527 Gy en los cinco
puntos.

### El modelo sí tiene efecto de tasa, y vive entero en el 9 %

**+8,6 % de supervivencia al bajar la tasa 3,7 veces** (0,5550 → 0,6025, **1,5 σ**). Pero el reparto
es lo informativo: las malas reuniones totales bajan un 13,8 %, mientras que **las intercromosómicas
bajan un 43 %** (0,72 → 0,41) y la propia fracción `f` cae de 0,090 a 0,059.

Es exactamente la estructura que predice lo medido en §3 y §10. La mayoría intra-track se forma
entre roturas del **mismo recorrido de partícula**, que llegan juntas se entregue la dosis deprisa o
despacio, y por eso es insensible a la tasa. La minoría inter-track, que es la que cruza cromosomas,
exige **coincidencia temporal** entre dos recorridos distintos, y se desploma al estirar la
exposición. **Todo el efecto de tasa del modelo procede del 9 % de intercambios.**

### Por qué esto discrimina más que la curva de dosis

La curva de dosis de §10 sale recta, pero una recta es también lo que la protracción de 24 h produce
por sí sola, así que su forma informa poco. Este brazo no tiene ese problema: **mide la mezcla de
lesiones**, que es justo lo que §3 identificó como el defecto del modelo.

- **Si el experimento da un efecto de tasa parecido al +9 % predicho**, la mezcla intra/inter-track
  del modelo es aproximadamente la correcta, y el déficit de dicéntricos de un factor 2-4 tendría
  que explicarse de otro modo.
- **Si da un efecto de tasa bastante mayor**, en la célula real pesa mucho más el componente
  inter-track del que el modelo produce. Esa es la misma conclusión a la que llega el déficit de
  intercambios de §3, **por una vía experimental completamente independiente**, y convertiría dos
  indicios separados en un diagnóstico.

Que dos observables distintos —rendimiento de dicéntricos y sensibilidad a la tasa de dosis— apunten
al mismo parámetro del modelo es lo que hace falta para que un ajuste deje de ser un ajuste.

### Control del factor de confusión, y una expectativa mía que falló

Con la rejilla fija en 312 h, una exposición de 88,5 h deja 223 h posteriores en vez de 288, lo que
podría recortar las divisiones por sí solo. **Comprobado y descartado**: repitiendo los extremos con
la rejilla alargada a 377 h, que conserva 288 h posteriores en ambos, el efecto pasa de +0,0488 a
+0,0475. La diferencia es 0,0013, despreciable. (El control confirma de paso que la supervivencia
está decidida mucho antes de 312 h: alargar la rejilla deja el SF de 24 h idéntico a cuatro
decimales, 0,5550, y sólo sube las divisiones de 1,85 a 2,23.)

Anotado porque es un error de previsión, no de cálculo: yo esperaba que **las divisiones bajaran**
al recortar la ventana posterior, y suben (1,85 → 2,21). La razón es que la variable no es
independiente: las células que no se dividen son esencialmente las muertas, así que al subir la
supervivencia suben las divisiones. El factor de confusión existe, pero queda tapado por el efecto
que pretendía confundir.

### Aviso de potencia estadística

El efecto predicho, +0,05 de SF sobre 0,55, está a **1,5 σ** con 80 células simuladas por punto y
la EEM corregida de §4 (±0,022 por punto, σ de la diferencia 0,032). Es decir que **ni siquiera la
simulación resuelve limpiamente su propia predicción**, y conviene decirlo antes de diseñar nada.

Esto tiene dos lecturas, y las dos importan:

- **Para el experimento**, la diferencia a resolver es de 0,05 en SF sobre un valor de 0,55, con
  la precisión experimental y no la del modelo. Hay que dimensionar las placas por punto contra
  esa cifra, y concentrar el esfuerzo en los **extremos** del brazo —24 h y la exposición más
  larga que el calendario permita—, donde la señal es mayor, en vez de repartirlo entre puntos
  intermedios.
- **Para la simulación**, la forma de afinar la predicción **no es añadir repeticiones**, porque
  el término dominante del error es el muestreo de las 80 células de TOPAS y ése no baja al
  repetir. Hace falta **más células de TOPAS**. Con 80 el suelo de la EEM está en ~0,018 por
  punto, haga lo que haga ChronoDNARepair.

---

## 12. Los dos mecanismos de MEDRAS, implementados y medidos (2026-12-27)

P3 (fallo de unión de roturas aisladas) y P2 (emparejamiento proporcional al kernel) están
**implementados como opciones, apagadas por defecto**, y medidos sobre el control con `standard`,
800 células, **sin reajustar `q`**: lo que sigue son predicciones registradas, no ajustes.

| | control | P3 | P2 | P2+P3 | P2+P3 recalibrado |
|---|---|---|---|---|---|
| `misrejoins_at_half_lethality` | 9,0 | 9,0 | 9,0 | 9,0 | **12,5** |
| malas reuniones/célula | 8,03 | 9,84 | 9,31 | 11,06 | 11,05 |
| de ellas, por fallo aislado | — | 1,83 | — | 1,73 | 1,73 |
| intercromosómicas/célula | 0,72 | 1,00 | 0,81 | 1,17 | 1,17 |
| f (sólo binarias) | 0,090 | 0,094 | 0,087 | 0,100 | 0,099 |
| dicéntricos implícitos | 0,18 | **0,31** | 0,20 | **0,35** | **0,35** |
| SF | 0,5550 ± 0,0380 | 0,5112 ± 0,0552 | 0,5187 ± 0,0404 | 0,4162 ± 0,0340 | 0,5463 ± 0,0578 |

Objetivo publicado de dicéntricos a esta dosis y protracción: 0,35-0,70 por célula. En los cuatro
casos **la única causa de muerte sigue siendo la catástrofe mitótica**, de 35,6 a 46,7 de 80.

**Lo que dicen los dos resultados, y no es lo que la §P3 de la comparativa anticipaba:**

- **P3 cierra en torno a la mitad del déficit de intercambios**, de 0,18 a 0,31, no el déficit
  entero. Coincide con la aritmética previa a escribir el código (~1,9 fallos por célula sobre
  ~134 uniones correctas), así que la cifra no es una sorpresa sino una comprobación. La
  afirmación de que el déficit «es justo del tamaño que ese mecanismo tendría que cubrir» era
  demasiado fuerte y queda corregida.
- **P2 sube el número de malas reuniones pero no la fracción intercromosómica** (f de 0,090 a
  0,087, es decir nada), de modo que **no es un arreglo para el déficit de intercambios**. Era
  predecible del kernel antes de correrlo: con σ = 0,25 µm el peso vale 1 para la pareja correcta,
  ~0,49 para un vecino a 300 nm y ~e⁻³² para un extremo a 2 µm, así que el muestreo proporcional
  redistribuye hacia los vecinos próximos, que la geometría nuclear pone en el mismo cromosoma.
  Su valor es que σ signifique lo que dice y que las constantes de MEDRAS se usen en la máquina
  para la que fueron ajustadas, no el rendimiento citogenético.
- **La SF baja ~0,04 en los dos casos**, dentro de una EEM de 0,04-0,055, o sea menos de 1 σ. El
  dato de 0,56 sigue siendo compatible sin tocar `q`, lo cual es más de lo que cabía esperar de
  una constante prestada.

- **Juntos llegan justo al borde de la banda, 0,35**, y los dos mecanismos se suman casi sin
  interferir: 11,06 = 9,33 binarias + 1,73 de fallo aislado, contra 9,31 y 1,83 por separado. Pero
  con `q` sin tocar la SF cae a 0,4162 ± 0,0340, que está a **4,2 σ** del 0,56 medido: la
  configuración combinada **no** es compatible con el dato de control sin recalibrar.

### La recalibración, y por qué el rendimiento citogenético sigue siendo contraste independiente

Con los dos mecanismos encendidos `q` baja de 0,0741 a **0,0539** (M_half de 9,0 a 12,5) y la SF
vuelve a 0,5463 ± 0,0578, a 0,24 σ del 0,56. El valor se colocó con dos estimaciones previas que
coincidían —el escalado de iso-letalidad desde el control daba M_half = 12,4 y el límite inferior
suponiendo que toda célula con una mala reunión letal muere daba 12,6— y acertó a la primera
corrida.

Lo importante es la columna de dicéntricos: **0,35 antes y después de recalibrar**. `q` sólo
interviene en la letalidad, no en el rendimiento de malas reuniones, de modo que el endpoint
citogenético **no se ha ajustado a nada** y sirve de contraste independiente del dato de
supervivencia. Dicho de otro modo, se ha cambiado un parámetro ajustado a un punto por otro
parámetro ajustado al mismo punto, pero ahora el modelo también predice un segundo observable que
antes fallaba por un factor 2 y ahora cae en el borde de la banda publicada.

Advertencia que va al lado del número, no en nota al pie: `p_fail_isolated` = 0,0146 y el 13,48 %
son **constantes prestadas de MEDRAS**, ajustadas dentro de su cinética. Con `pairing_mode =
proportional` el emparejamiento sí es el suyo, que es lo que P2 compra, pero sus tasas de
reparación y su σ no lo son.

### Qué se deja encendido

**Nada, por ahora.** Los dos INI de producción mantienen `p_fail_isolated = 0` y `pairing_mode =
greedy`, así que las calibraciones de §3 y los cinco escenarios de §4 siguen siendo válidos tal
cual. La configuración combinada y recalibrada vive en
`examples/I125_cellsnp_exposure_standard_p2p3_cal.ini`, y pasarla a producción exige re-correr los
cinco escenarios con ella antes de afirmar nada sobre nanopartículas: el resultado nulo de §1 está
medido con el emparejamiento codicioso.

### σ: cierra el déficit, pero el estimador tiene la misma holgura (2026-12-27)

`sigma` (INI `[repair] sigma_um`) es el alcance del kernel de emparejamiento y ahora está expuesto.
Barrido con `standard`, 80 células × 3 repeticiones por punto, P2 y P3 apagados, `q` sin tocar:
los dicéntricos pasan de 0,08 (σ = 0,195, el valor que MEDRAS deriva de la geometría) a 0,17
(σ = 0,25, el nuestro), 0,30 (0,30), 0,46 (0,35), 0,64 (0,40), 1,25 (0,50) y 17,0 (2,0). **La banda
publicada de 0,35-0,70 se cubre con σ entre 0,33 y 0,41 µm**, y a 0,35 la SF se queda en
0,5417 ± 0,0328, a 0,5 σ del 0,56, sin reajustar `q`.

Tres medidas acompañan a eso:

- **La cinética no restringe σ**: el t50 del recuento de DSB es 25 h para los ocho valores, de 0,195
  a 2,0. Solo se mueve el pico durante la irradiación, de 15,5 a 14,5 DSB entre 0,25 y 0,50.
- **Las malas reuniones que σ añade son todas de largo alcance.** Instrumentando 40 células por σ y
  registrando los dos cromosomas, los dos `BasePairID` y la separación espacial: de 0,25 a 0,35 el
  total pasa de 315 a 390 eventos, y las 75 adicionales caen **todas** por encima de 1 Mbp o en otro
  cromosoma (1-10 Mbp +13, >10 Mbp +19, intercromosómicas +41), con los tramos de vecino próximo
  planos a una cuenta. La fracción intracromosómica de ≥ 3 Mbp sube del 10,8 % al 18,3 %, contra el
  24,26 % que MEDRAS asume.
- **La geometría de TOPAS sí modela territorios**: dentro de un cromosoma la separación espacial y
  la genómica correlacionan, Spearman +0,47 a σ = 0,25 y +0,64 a 0,35.

**El emparejamiento proporcional no explica la discrepancia con MEDRAS.** Repetido el barrido con
`pairing_mode = proportional`, la f sale igual a cada σ (0,051 / 0,081 / 0,137 / 0,178 frente a
0,042 / 0,084 / 0,135 / 0,184), y la banda se cruza en 0,30-0,34 en vez de 0,33-0,41: un
desplazamiento pequeño, no el factor 1,8 necesario para llegar a 0,195. Con los tres valores de
MEDRAS a la vez —proporcional, σ = 0,195 y `p_fail` = 0,0146— salen 0,27 dicéntricos, el 76 % del
camino hasta el borde, pero fuera. La razón probable es que **σ no es una constante transferible
entre códigos**: es una longitud que solo significa algo relativa a una geometría nuclear, y la de
MEDRAS se ajustó dentro de su propia disposición de cromosomas.

**Pero la conversión a dicéntricos lleva un factor 4 y la conclusión depende de cuál se use.**
Dividimos por 2 (dos uniones recíprocas por intercambio) y otra vez por 2 (la mitad de los
intercambios, asimétricos). Con `inter/4`, que es lo usado hasta aquí, hace falta σ ≈ 0,33; con
`inter/2` basta la configuración íntegra de MEDRAS (0,39); contando cada unión intercromosómica como
un intercambio, **la configuración actual sin tocar nada ya está en banda** (0,67). El factor 2 de
las uniones recíprocas está comprobado, pero el 0,5 de asimetría viene de una proporción
translocación/dicéntrico cercana a la unidad medida en exposiciones agudas de linfocitos de
cariotipo normal, y esta línea es aneuploide. No se puede defender mejor que a un factor 2.

De modo que **el déficit puede estar en el estimador y no en el modelo**, y fijar el estimador va
antes que ajustar σ: ahora mismo el déficit y la incertidumbre del convertidor son del mismo tamaño.

El déficit restante de P3 solo (0,31 frente a 0,35-0,70, factor 1,1-2,3) ya no tiene candidato en la lista de
propuestas: ni el emparejamiento ni el fallo de unión aislada lo cubren. Las salidas posibles son
el tamaño de σ, el estimador de dicéntricos (el factor 2 por intercambio y el 0,5 de asimetría), o
que la comparación con linfocitos de cariotipo normal no sea trasladable a esta línea aneuploide.
