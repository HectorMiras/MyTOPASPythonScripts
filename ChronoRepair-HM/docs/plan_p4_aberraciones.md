# Plan de implementación de P4: aberraciones cromosómicas como criterio de muerte

Fecha: 2026-12-27. Estado: **IMPLEMENTADO**. Lo medido está en `CLAUDE.md`, sección «P4:
aberrations as the death criterion»; lo que sigue es el plan tal como se escribió, con una nota de
cierre al final sobre en qué se desvió la ejecución.

Sustituye y corrige el planteamiento de P4 de `comparativa_chronorepair_medras_damaris.md`, cuyas
dos afirmaciones principales sobre coste y beneficio han resultado inexactas al medirlas.

---

## 0. Para qué se hace, y para qué no

**El encuadre que vale.** Hoy la letalidad del modelo es un sumidero escalar: complejidad, geometría,
σ, emparejamiento y tasa de dosis desembocan todos en un número, `M`, y una constante ajustada `q` lo
convierte en muerte. Cualquier error aguas arriba puede ser absorbido por `q`, y por eso el ajuste
contra SF = 0,56 no puede distinguir acertar por las razones correctas de compensar un error
estructural. **P4 convierte ese sumidero en uno tipado**: la muerte pasa a depender de la
*composición* de aberraciones —dicéntricos, anillos, fragmentos acéntricos excedentes— y la
composición se mide aparte de la supervivencia.

**Lo que esto habilita, y es la justificación real:**

| experimento futuro | qué aporta P4 |
|---|---|
| curva de dosis | Los tipos escalan distinto: los intercambios binarios necesitan dos DSB coincidentes (cuadrático), los fallos de unión aislados de P3 son lineales por construcción. La razón lineal/cuadrático queda fijada por `p_fail_isolated` frente a σ, y una curva la mide. El modelo adquiere una **forma** que puede equivocar. |
| dosis igualada a distinta tasa | El ahorro por protracción lo lleva casi todo la componente cuadrática; la lineal es insensible a la tasa. Depende por tanto de la misma razón que la curva de dosis, de modo que los dos experimentos se atan mutuamente. Y el ahorro de **dicéntricos** por protracción está muy bien medido en la literatura. |
| clonogénico | Un ensayo de colonias puntúa muerte reproductiva, y un dicéntrico o un acéntrico es el mecanismo por el que se pierde esa capacidad al dividirse. `q` por mala reunión es un sustituto fenomenológico de eso. |
| focos γH2AX | **Nada.** Eso es cinética de reparación, dominio de `foci_cycle`. Ejes distintos; no compiten. |

**Lo que NO se compra, y conviene escribirlo antes de empezar:**

- **No es «de un parámetro ajustado a cero».** El criterio se apoya en `largeMisrepThreshold`
  (`analyzeAberrations.py:39`, 3 Mbp), el tamaño desde el que una deleción cuenta, y ése actúa igual
  que `q`. Sobre nuestro espectro medido de separaciones genómicas mueve la SF predicha entre 0,001
  y 0,77 (§7). Lo que se compra es cambiar **un parámetro nuestro por dos importados** —ese umbral y
  el centrómero a mitad de cromosoma— y, sobre todo, ganar endpoints.
- **No arregla el estimador de dicéntricos**, porque eso ya está hecho sin P4 (§1).
- **No arregla el criterio de colonia** (la rejilla de 312 h solo permite ~8,5 células frente a las
  50 que exige el ensayo) ni el problema del instante único de decisión. Sí lo mitiga: el criterio de
  aberraciones es acumulativo y monótono, como `per_misrejoin`, así que es robusto a *cuándo* se lee.

---

## 1. Lo que ya se midió y retira trabajo del plan

El motivo original para poner P4 por delante era que la conversión «malas reuniones
intercromosómicas → dicéntricos» llevaba un factor 4 de holgura: dividir por 2 por las dos uniones
recíprocas y otra vez por 2 por la asimetría. **Ese segundo factor ya está medido**, y no hace falta
P4 para ello.

Con el centrómero a mitad de cromosoma, una unión entre fracciones fA y fB de cromosomas distintos da
un dicéntrico si y solo si exactamente una de las dos pasa de 0,5; con roturas colocadas
uniformemente eso es el 50 %, que es de donde sale el factor del libro de texto. Calculado sobre las
uniones registradas (instrumentación de 40 células por σ, cromosomas y `BasePairID` reales):

| | uniones intercromosómicas | forman dicéntrico | factor |
|---|---|---|---|
| σ = 0,25 | 37 | 21 | 0,568 ± 0,081 |
| σ = 0,35 | 78 | 48 | 0,615 ± 0,055 |
| **conjunto** | **115** | **69** | **0,60 ± 0,05** |

**El factor asumido era 0,50 y el medido es 0,60 ± 0,05**: una corrección del 20 % a unas 2 σ, no el
factor 2 que se temía. La objeción de que el 0,5 venía de linfocitos de cariotipo normal se disuelve,
porque el valor se calcula en nuestra propia geometría. Los dicéntricos implícitos suben de 0,23 a
0,26 por célula a σ = 0,25.

Consecuencia para el plan: **la justificación de P4 ya no es el estimador, son los endpoints y la
composición.**

---

## 2. Correcciones al prompt que circula para implementar esto

Cinco, por orden de gravedad.

1. **`per_misrejoin` NO es el modo por defecto del núcleo; lo es `per_mitosis`**
   (`models.py:94`). Lo que ocurre es que nuestro INI de producción pide `mode = per_misrejoin`
   (`I125_cellsnp_exposure_standard.ini:209`). Seguir el prompt literalmente cambiaría el defecto del
   núcleo y rompería la regla de que todo mecanismo nuevo entra con un defecto que reproduce lo
   anterior bit a bit. Correcto: el núcleo sigue en `per_mitosis`, `'aberrations'` se añade como
   tercer modo, el INI de producción sigue pidiendo `per_misrejoin`.
2. **Los eventos de P3 y P3b no tienen posición, y P4 la necesita.**
   `_DrawIsolatedRejoiningFailure` sortea un booleano «otro cromosoma», nada más. Una reconstrucción
   de cariotipo necesita una posición para saber a qué lado del centrómero cae el extremo
   relocalizado. El prompt afirma que de P2 y P3 «sale el formato de las uniones que P4 consume», y
   no es así: hay que inventar esa posición, como hace MEDRAS en `repairFailureLocation`. **Es el
   trozo de trabajo no planificado más grande.**
3. **El parser sí conserva los tamaños de cromosoma.** `DamageToDNA.Chromosomesizes` existe
   (`damage.py:110, 626, 711`); el prompt acierta y la comparativa se equivocaba (ya corregida). Y
   hace falta menos aún: `BeTrack.BasePairID` ya es el índice absoluto de pares de bases
   (`running.py:265`), así que la fracción y la posición en Mbp son derivables. **No hace falta
   ningún campo nuevo en `BeTrack`**, solo llevar `Chromosomesizes` hasta `RunManager`.
4. **Falta la exigencia de regresión**, que llevan todos los cambios de este proyecto: con los
   valores por defecto, idéntico bit a bit contra el commit anterior, 6 células con semillas fijas.
5. **Premisa que suaviza, no rompe:** «P2 y P3 ya están implementados, así que el modelo ya produce
   intercambios intercromosómicos» sugiere que son prerrequisito. El modelo siempre los produjo
   (0,72 por célula sin ninguno de los dos), y **P2 está medido como irrelevante para f** (idéntica
   en los dos modos de emparejamiento a cada σ). No son prerrequisito de P4.

Menor: el fichero es `docs/i125_experiment_implementation.md`, en minúscula.

---

## 3. Prerrequisito de datos

Llevar `Chromosomesizes` desde `DamageToDNA` hasta `RunManager`, que es donde se construyen las
`BeTrack`. Con eso y `BasePairID` se deriva la posición en Mbp y la fracción. **No cambia ningún
resultado**, así que entra como paso separado y verificable.

Lo que sí hay que decidir, y documentar como suposición:

- **El centrómero a mitad de cromosoma.** `centricCount(..., pos=0.5)`
  (`analyzeAberrations.py:87`). Contar dicéntricos depende de ello.
- **El lado de la rotura.** MEDRAS pide un tercer campo por extremo que dice de qué lado del corte
  está. Nuestras dos `BeTrack` de una misma DSB llevan `StrandID` 1 y 0 (`running.py:318, 328`), que
  para una DSB coinciden con los dos lados, pero **la correspondencia hay que verificarla contra
  `appendFragments`**, no suponerla (§6).
- **Posición de los extremos relocalizados** por fallo de unión (P3, P3b). Dos opciones: sortear una
  posición uniforme en el cromosoma de destino, que es lo que hace MEDRAS, o dejar esos eventos fuera
  del análisis de cariotipo y contarlos aparte. La primera es la fiel; la segunda no requiere inventar
  nada. **Recomendación: implementar la primera y poder apagarla**, para poder medir cuánto del
  resultado depende de esa invención.

---

## 4. El código prestado, y su licencia

`analyzeAberrations.py` de `Medras-MC` es **BSD simplificada, Copyright (c) 2018 Stephen McMahon**,
428 líneas, Python puro, sin dependencias más allá de `copy` y su módulo de dibujo (opcional). La
licencia exige conservar el aviso de copyright.

- Se incorpora **verbatim y sin modificar**, con su cabecera intacta, en un directorio claramente
  separado, p. ej. `ChronoDNARepair/repair/thirdparty/medras/`, con un `NOTICE` al lado que indique
  origen, commit, licencia y que no se ha tocado.
- **Cualquier adaptación va en un envoltorio nuestro**, nunca dentro del fichero prestado. Así la
  frontera queda donde se puede auditar.
- Esto es lo **primero** de todo el proyecto que usa código ajeno: P2 y P3 son reimplementaciones de
  sus reglas con sus constantes publicadas, no su código. Hay que decirlo en los dos documentos en
  inglés, que hoy afirman «nothing of MEDRAS's code is used».

---

## 5. El envoltorio

Dos detalles de integración que no son evidentes al leer el documento:

**El módulo es un generador de informes, no una biblioteca.** `doRepair` calcula los recuentos de
aberraciones como variables locales y solo los **imprime**; devuelve `chromList, rings,
lostFragments`. El envoltorio no debe capturar stdout ni parchear el fichero: puede **recalcular los
tres recuentos con funciones públicas del propio módulo**, replicando las tres líneas de `doRepair`
(`analyzeAberrations.py:328-329, 341-348`):

```
linear = characteriseChroms(chromList);  ring = characteriseChroms(rings, True)
ls = centricCheck(chromosomes, linear);  rs = centricCheck(chromosomes, ring)
multicentrics   = ls[3] + rs[3]
observedRings   = rs[0] + max(0, rs[2] - rs[0])
excessFragments = max(0, ls[2] - multicentrics - observedRings)
```

y silenciar sus `print` redirigiendo stdout solo durante la llamada.

**`largeMisrepThreshold` es un global del módulo** (`analyzeAberrations.py:39`). El envoltorio debe
fijarlo explícitamente desde la configuración en cada llamada, nunca confiar en el valor por defecto,
porque es el parámetro de mayor palanca de todo el modo (§7).

Formato de entrada, derivado de `repairFromFile` y `splitChromosomes`:
`chromosomes = [[id, 0, tamaño_Mbp], ...]` y cada rotura `[id, posición_Mbp, lado, [x, y, z]]`, con
las reparaciones como pares de roturas y las no reparadas en `remBreaks`.

---

## 6. Validación, antes de mirar ningún resultado

**Suite sintética**, que es lo que de verdad desarma el riesgo de integración. Configuraciones cuyo
desenlace se sabe por inspección:

| entrada | salida esperada |
|---|---|
| una unión correcta (dos extremos de la misma DSB) | 0 aberraciones, viable |
| un intercambio recíproco entre dos cromosomas, roturas a lados opuestos del centrómero | 1 dicéntrico + 1 fragmento acéntrico |
| el mismo con las roturas al mismo lado | 0 dicéntricos, translocación equilibrada |
| una deleción intersticial de 10 Mbp | 1 fragmento acéntrico |
| una deleción intersticial de 200 pb | 0 aberraciones |
| una unión que cierra un cromosoma sobre sí mismo | 1 anillo |

Con eso se fija además la correspondencia `StrandID` → lado, que es la suposición más frágil de §3.

**Regresión**: con `mitoticCatastropheMode` en su defecto, idéntico bit a bit contra el commit
anterior, 6 células por modelo, con el arnés de semillas fijas ya usado en P2, P3 y P3b.

**Guardarraíl en la ruta `mgmDamage`**: ahí `ChromosomeID = np.random.randint(0, 46)` se sortea por
extremo e independientemente (`running.py:316, 328`), de modo que los dos extremos de una DSB caen
casi siempre en cromosomas distintos. No afecta a nuestra tubería, que viene de SDD, pero en modo
`aberrations` produciría ruido con aspecto de resultado. Debe abortar o avisar.

---

## 7. Qué correr, y la expectativa registrada de antemano

El mismo caso con `per_misrejoin` y con `aberrations`, comparando SF, dicéntricos por célula y por Gy,
y fracción intercromosómica. **Sin ajustar nada para que encaje**, y reportando la desviación.

**Expectativa, calculada ya sobre el espectro medido** (σ = 0,25, 40 células: 0,26 dicéntricos y 6,95
deleciones intracromosómicas por célula, de las cuales 0,75 por encima de 3 Mbp y 0,53 por encima de
10 Mbp). Contando como letal un multicéntrico o un acéntrico excedente, y aproximando por Poisson:

| umbral de deleción | letales/célula | SF predicha |
|---|---|---|
| cualquiera | 7,2 | ~0,001 |
| **≥ 3 Mbp (valor de MEDRAS)** | **1,01** | **~0,37** |
| ≥ 10 Mbp | 0,79 | ~0,45 |
| solo dicéntricos | 0,26 | ~0,77 |

Medido: 0,56. Es decir, **la expectativa es que con el umbral de MEDRAS salga demasiado letal**, no
demasiado poco, al revés de lo que se suponía. Poisson es tosco —ignora que las células muertas dejan
de acumular y que los eventos pueden agruparse, las dos cosas suben la SF— así que tómese como orden
de magnitud. La respuesta correcta si sale 0,37 **no es mover el umbral hasta 0,56**: es reportarlo, y
observar que dicéntricos cortos (0,26 frente a 0,35-0,70) y deleciones largas en exceso son un sesgo
de composición, que es justamente el diagnóstico que esta implementación existe para poder emitir.

---

## 8. Orden de trabajo

1. Prerrequisito de datos (§3), sin cambio de resultados, verificable aparte.
2. Incorporación verbatim con `NOTICE` (§4).
3. Suite sintética (§6) contra el módulo prestado, **antes** de conectarlo al simulador.
4. Posición de los extremos relocalizados (§3), con interruptor.
5. Envoltorio y recuento (§5).
6. Tercer modo `'aberrations'` + clave de INI con validación + `largeMisrepThreshold` expuesto y
   documentado como el parámetro de mayor palanca.
7. Regresión y guardarraíl (§6).
8. Corridas y reporte (§7), con la expectativa de §7 citada tal cual.
9. Actualizar los dos documentos en inglés, incluida la retirada de «nothing of MEDRAS's code is
   used».


---

## 9. Cierre: en qué se desvió la ejecución (2026-12-27)

- **Nada de código prestado.** Por indicación expresa, en vez de incorporar `analyzeAberrations.py`
  verbatim se reimplementaron sus reglas contra nuestras estructuras (§4 queda sin efecto). La
  reconstrucción es un union-find sobre segmentos en vez de su empalme de fragmentos, lo que además
  elimina el problema de §5: no hay que recalcular recuentos que el módulo solo imprime. Consecuencia
  secundaria: **no hay que retirar el «nothing of MEDRAS's code is used»** de los documentos en
  inglés, porque sigue siendo cierto.
- **El prerrequisito de datos de §3 no existía.** `RunManager.damage` ya es el `DamageToDNA`, así que
  `Chromosomesizes` estaba disponible sin fontanería (47 elementos, el recuento en el índice 0 y los
  tamaños en 1..46, puesto por el bucle `setattr` de `damage.py:103-104`).
- **Apareció un defecto que el plan no anticipaba**, y fue el que costó depurar: `DSBid` **no
  identifica una DSB**, porque el mapa de daño se reconstruye según se acumula la dosis y su contador
  se reinicia. Usarlo como identidad del corte fundía cortes ajenos y convertía cromosomas
  restaurados en anillos, 12-20 por célula. Identidad correcta: `(tiempo de admisión, cromosoma,
  DSBid)`. De paso se ve que `DoDSBRepair` hereda esa colisión al decidir si una unión es correcta.
- **La expectativa de §7 falló por el lado que la propia §7 avisaba.** Predecía SF ~0,37 con el
  umbral de 3 Mbp por una estimación de Poisson; sale **0,500** sin roturas residuales, porque las
  aberraciones se agrupan por célula. Y sale 0,188 incluyéndolas.
- **Lo que no se previó en absoluto**: que la regla de las roturas residuales pesara mucho más que el
  umbral. Eso obligó a exponer `include_residual_breaks`, que el plan no contemplaba, y refuta lo que
  el propio plan afirmaba en §0, que el criterio de aberraciones es monótono y por tanto robusto al
  problema del instante único.
