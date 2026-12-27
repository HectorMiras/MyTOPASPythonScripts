    # ChronoRepair-HM frente a MEDRAS y DaMaRiS

Comparación estructural y bibliográfica de los tres modelos, eje por eje, con juicio explícito sobre
dónde cada uno es superior o inferior, en general y **para nuestro caso concreto**: MDA-MB-231 con
nanopartículas de oro, I-125 (decaimiento exponencial, 24 h de exposición protraída, ~3,55 Gy
nucleares), daño generado por TOPAS-nBio célula a célula y run a run, endpoint de supervivencia
clonogénica.

Escrito el 23 de diciembre de 2026. Las afirmaciones van marcadas **[código]** cuando salen de leer
el código fuente (con fichero:línea), **[artículo]** cuando salen de una publicación, y **[no
verificado]** cuando no se han podido comprobar. Cuando el artículo describe un mecanismo que el
código publicado no implementa, se dice.

Código externo leído: `Medras-MC` en el commit `0e51be7` (2025-12-02) y `damaris_topas-nbio` en el
commit `cefdda7` (2021-06-25), clonados en sólo lectura fuera del repo. Nada de ello se ha ejecutado.

---

## Veredicto

**MEDRAS es un modelo de letalidad; DaMaRiS es un modelo de bioquímica de la reparación;
ChronoRepair-HM es un modelo de destino celular en el tiempo.** MEDRAS va de un reparto espacial de
DSB a un espectro explícito de aberraciones cromosómicas —dicéntricos, anillos, fragmentos
acéntricos— y de ahí a viabilidad, con 11 parámetros ajustados de una sola vez contra ~200 medidas y
>800 curvas de supervivencia publicadas; es **muy superior a los otros dos en el paso de daño a
muerte y en carga de validación**, y su código es ligero, mantenido y con licencia BSD. DaMaRiS
resuelve la vía de NHEJ como una máquina de estados de proteínas con subdifusión CTRW real dentro de
TOPAS: es **el único de los tres cuya cinética de reparación es mecanicista de verdad**, y el único
que mide reclutamiento de Ku/DNA-PKcs y FRAP, pero no tiene ninguna noción de célula —ni ciclo, ni
destino, ni supervivencia—, su horizonte típico es 24 h y por defecto **ignora los tiempos de
aparición del daño**, lo que lo descarta para una exposición protraída.

ChronoRepair-HM es inferior a MEDRAS en lo que más pesa aquí —la letalidad es una probabilidad
efectiva por mala reunión, ajustada a **un** punto experimental, sin espectro de aberraciones ni
distinción siquiera entre malas reuniones intra e intercromosómicas— y es inferior a DaMaRiS en
realismo bioquímico y de movilidad. Aporta, en cambio, **lo único que ninguno de los dos tiene en
código: progresión del ciclo celular en el tiempo con destinos y tiempos de muerte, rejilla temporal
de 312 h, tasa de dosis variable y una cadena por célula real de TOPAS con tope de dosis por célula**.
Para nuestro problema esa es exactamente la pieza necesaria, y es la razón por la que no se podría
sustituir sin más por MEDRAS; pero también es el motivo por el que el resultado depende de un
mecanismo letal único y mal acotado.

---

## Tabla maestra

| Eje | ChronoRepair-HM | MEDRAS (Medras-MC) | DaMaRiS |
|---|---|---|---|
| **1. Entrada de daño** | SDD v2.0; usa posición 3D, cromosoma, par de bases, hebra, tiempos, tipos; dosis del `.phsp` | SDD; posición 3D, ID de cromosoma (4 campos), **posición genética**, tiempos, causa | SDD **v1.0**; posición, cromosoma/cromátida/brazo, posición genética, lesiones por extremo |
| **Daño espacialmente heterogéneo** | Sí, y **por célula TOPAS individual** (`cellN/runM`) | Sí (lee las posiciones del fichero) | Sí, pero **una sola exposición** del fichero por corrida |
| **2. Geometría nuclear** | Esfera 4,65 µm, confinamiento por rechazo; sin territorios ni bucles | Esfera; sin territorios; **sí tamaños de cromosoma y posición genética** | Esfera (radio configurable); sin territorios ni bucles |
| **3. Cinética de reparación** | `standard`: 2 tasas; `foci_cycle`: NHEJ/HR/MMEJ por fase y heterocromatina | 2 tasas físicas + 3 tasas de aclarado de focos; sin fases | **Máquina de estados de 9 (NHEJ) o 24 (HR+NHEJ) transiciones** con constantes por proteína |
| **4. Emparejamiento de extremos** | Kernel gaussiano σ = 0,25 µm + **selección codiciosa** del par más probable | Kernel gaussiano σ = 0,0419·radio, **muestreo proporcional: competencia cinética real** | **Reacción química a 25 nm** entre complejos DNA-PK, con subdifusión CTRW |
| **Movilidad de extremos** | Browniana, D = 5·10⁻⁸ µm²/s; `'subdiffusion'` **no es subdifusiva** | **Ninguna**: posiciones estáticas, el kernel la sustituye | CTRW subdifusiva real (MSD ∝ t^α, α < 1) |
| **Fallo de unión aislada** | **No existe** | **Sí** (`repairFailRate` = 1,46 %, con 13,5 % intercromosómico) | No |
| **5. Complejidad del daño** | `standard`: 1 bit (≤4 / >4); `foci_*`: 19 niveles en la tasa | **1 bit** (simple/complejo) → tasa rápida o lenta | **Graduada y mecanicista**: recuento de lesiones limpiadas una a una antes de ligar |
| **6. De daño a letalidad** | p = 1−(1−q)^M por malas reuniones + umbrales duros de DSB en dos puntos de control | **Espectro de aberraciones reconstruido**: dicéntricos, anillos, acéntricos → viabilidad | **Nada**: no hay modelo de muerte celular |
| **Muerte en interfase** | No (con G1/S p53-defectivo) | En el artículo sí (escape de G1); **no en el código** | No aplica |
| **Destino en un instante o integrado** | **Instante único** (ventanas de 4 h / 1 h lo mitigan) | Integrado: el estado final del cariotipo | No aplica |
| **7. Endpoints** | DSB residuales, focos, malas reuniones, SF, causa y hora de muerte, mitosis completadas | DSB residuales, cinética de focos, espectro de aberraciones, mutación, viabilidad, separación de misrepair | DSB residuales, reclutamiento de Ku/PKcs/XRCC4, FRAP, MSD, separación y tiempo de misrepair |
| **8. Estructura temporal** | **Rejilla explícita hasta 312 h, tasa de dosis exponencial, ciclo celular** | **Tiempo continuo dirigido por eventos**, sin rejilla; admite tiempos de aparición; sin ciclo | 24 h típicas; **tiempos del SDD desactivados por defecto**; sin ciclo |
| **9. Parámetros libres / calibración** | ~14 continuos; **1 ajustado a 1 punto** | 11 (9 reparación + 2 muerte) ajustados **simultáneamente a ~200 medidas** | Constantes por proteína tomadas de literatura y ajustadas a cinéticas de reclutamiento y FRAP |
| **10. Validación** | SF = 0,56 a 3,55 Gy, un punto, reproducido por construcción | **>800 curvas** publicadas: R² = 0,74 (X), 0,66 (protones), 0,77 (RBE carbono) | Cinéticas de proteínas, FRAP, residuales a 24 h (7,3 %), fidelidad frente a densidad de cúmulo |
| **11. Software** | Python, en este repo, sin test suite | Python 3, **BSD simplificada**, mantenido (commit 2025-12) | C++ sobre TOPAS-nBio, **monohilo**, sin commits desde 2021-06 |
| **12. Aptitud para nuestro caso** | La **única** cadena que da SF clonogénico con 24 h protraídas y 312 h de seguimiento | Letalidad muy superior, pero hay que construirle el ciclo y la protracción | Inadecuado tal cual: ni protracción ni destino celular |

---

## Eje 1 — Entrada de daño

**ChronoRepair-HM** [código]. `induction/SDD.py` parsea SDD v2.0 genérico (cabecera y campos
separados por `;`, subcampos por `,` y `/`). De cada sitio se usan: posición 3D
(`damage.py:171`), `ChromosomeID`, par de bases, hebra, `LesionTime`/`ParticleTime` y los tipos de
daño. La dosis se toma de la última línea del `DNADamage.phsp`. La complejidad se construye con una
puntuación acumulada —5,0 por DSB, 0,1 por SSB, 0,001 por daño de base— sobre una ventana de
`nbpForDSB` pares de bases (`damage.py:462-498`), y luego se descompone en el recuento entero
`2·nDSB + nSSB + nBD` (`damage.py:1339-1346`).

Lo distintivo no es el parseo sino **la granularidad de célula**: `CustomSimulator` lee
`basepath/cellN/runM/`, de modo que cada célula simulada consume los runs de **su propia célula de
TOPAS**, y `ReadDamage` acumula runs en orden aleatorio hasta alcanzar el tope de dosis de esa célula
(`running.py:89-131`). Es decir, la heterogeneidad espacial *entre células* —que es justo lo que
introducen las nanopartículas— se propaga intacta hasta el destino celular. Ninguno de los otros dos
tiene ese concepto.

**MEDRAS** [código]. `medrasparser.py:71-178` lee SDD y conserva, por extremo de rotura: índice de
DSB, posición 3D, complejidad **binaria**, el `Chromosome ID` de cuatro campos, la **posición
genética** a lo largo del cromosoma (convertida a MBP si viene en pares de bases,
`medrasparser.py:126-131`), la orientación respecto del centrómero, el tiempo de aparición
(`lesionTime + particleTime`, pasado a horas, línea 133-134) y la causa. El σ de misrepair se escala
a la media geométrica del volumen de scoring declarado en la cabecera (`medrasparser.py:160`), y la
dosis sale de la cabecera. Es el único de los tres que **usa la posición genética**, y de ahí viene
toda su capacidad de reconstruir aberraciones.

**DaMaRiS** [código]. `SDDreader/DrReaderSDD.cc` parsea con expresiones regulares **SDD v1.0**
(`DrDSBGun.cc:184`, «Using SDDv1.0 damage format reader»): posición, `fChromasomeID` de cuatro
enteros, `fChromasomePosition`, `DamageTypes`, `LesionTime` y `ParticleTime`. Dos limitaciones
decisivas para nosotros [código]: `i:Ch/DaMaRiS/TurnOffTime = "True"` es el valor del ejemplo y, de
hecho, **el comportamiento por defecto documentado** (`DaMaRiS.run`: «If not set will default to
true, that is timing information will >not< be used»), y `DrDSBGun.cc:374-377` pone entonces todos
los `fLesionTime` a 0; y `SelectFromExposureNumber = -1` hace que de un fichero con varias
exposiciones se tome **una al azar**. Un daño repartido a lo largo de 24 h entra como instantáneo.

**Juicio.** Para daño espacialmente heterogéneo los tres sirven; para daño *temporalmente* repartido
y *por célula*, sólo nosotros y MEDRAS, y DaMaRiS queda fuera. Nuestra ventaja sobre MEDRAS en este
eje es organizativa (la cadena por célula con tope de dosis), no de formato.

---

## Eje 2 — Geometría nuclear y de cromatina

Ninguno de los tres modela territorios cromosómicos, bucles ni estructura fractal de la cromatina.
Los tres son esferas.

- **ChronoRepair-HM** [código]: esfera de radio `nucleusMaxRadius` (4,65 µm en nuestra
  configuración), aplicada sólo como rechazo de los pasos de difusión que salen
  (`running.py:694-704`). El `ChromosomeID` se arrastra en cada `BeTrack` (`running.py:247`) **pero
  no se usa para nada**: ni en la geometría, ni —y esto es lo grave, eje 4— en la clasificación de
  las malas reuniones. La única concesión a la cromatina es la fracción de heterocromatina por fase
  (`models.py`, `[chromatin]` del INI), leída sólo por los modelos de focos.
- **MEDRAS** [código]: la geometría 3D viene del fichero y el σ se escala al volumen de scoring, pero
  además mantiene la **estructura lineal de los cromosomas** —número y tamaño desde la cabecera SDD,
  posición genética y lado del centrómero por extremo— y sobre ella reconstruye el cariotipo
  resultante (`analyzeAberrations.py:198-247`). No es geometría 3D de cromatina, es **topología
  genética**, que para aberraciones es lo que hace falta.
- **DaMaRiS** [código]: esfera de radio `BoundingCellOrNucleusRadius`, con el aviso explícito en
  `DaMaRiS.run` de que no admite otra forma y ha de estar centrada en el origen. En el artículo de
  2018 el núcleo es de 5 µm de diámetro, «como el de un linfocito» [artículo,
  [10.1038/s41598-018-21111-8](https://doi.org/10.1038/s41598-018-21111-8)].

**Juicio.** Empate en ausencia de geometría de cromatina; MEDRAS gana por llevar la topología
genética, que es lo que convierte una mala reunión en una aberración nombrable. Es inferioridad
**general y para nuestro caso**: con nanopartículas peri-nucleares la pregunta interesante sería si
el daño se concentra en la periferia nuclear, y ninguno de los tres tiene territorios para
responderla.

---

## Eje 3 — Cinética de reparación

**ChronoRepair-HM** [código]. Dos modelos en uso:

- `standard` (`processes.py:510-561`): probabilidad por pareja
  `(1 − e^{−r·Δt})·exp(−d²/2σ²)`, con `r` = `repairRateNCNC` = 2,0·10⁻⁴ s⁻¹ si ambos extremos tienen
  complejidad ≤ 4 y `repairRateComplex` = 1,0·10⁻⁵ s⁻¹ si no (`models.py:168-177`). Sin vías, sin
  fase del ciclo, sin oxígeno (el parámetro llega y se ignora).
- `foci_cycle` (`processes.py:256-415`): tres vías —NHEJ, HR, MMEJ— elegidas por sorteo según fase
  del ciclo (HR sólo en S/G2, con copia disponible), accesibilidad por heterocromatina y
  disponibilidad de proteína; tiempos de formación, reparación (19 niveles de complejidad) y
  resolución con medias tomadas de `models.py:269-342` (NHEJ 10→600 min, HR 50→900 min, MMEJ
  0,1→90 min). Es, con diferencia, el más articulado de los nuestros — y el que hasta el 22 de
  diciembre de 2026 **nunca había funcionado** (ver `../CLAUDE.md`).

**MEDRAS** [código]. Dos tasas físicas de interacción: `fastRate` = 2,07 h⁻¹ para roturas simples y
`slowRate` = 0,259 h⁻¹ para complejas (`misrepaircalculator.py:45-46`), divididas por 2 por extremo
(`misrepaircalculator.py:214`). Sobre ellas, **tres tasas de aclarado de focos** —`fastFoci` = 8,12,
`slowFoci` = 0,405 y `mmejFoci` = 0,0176 h⁻¹ (líneas 49-51)— que se suman al tiempo de unión física
cuando se quiere comparar con γH2AX o 53BP1 en lugar de con PFGE
(`misrepaircalculator.py:103-141`). Esa separación entre *unión física* y *desaparición del foco* es
una distinción que nuestros modelos no hacen: `foci_cycle` tiene `mu_resolve`, pero las curvas de
salida cuentan DSB, no focos resueltos. No hay vías ni fases del ciclo en el código MC.

**DaMaRiS** [código]. Es otro nivel. La reparación es una **máquina de estados de proteínas**
definida en fichero de parámetros de TOPAS: `pathwayNHEJ.txt` declara 9 transiciones y 1 reacción;
`pathwayHR.txt`, 24 transiciones y al menos 3 reacciones. Constantes del ejemplo NHEJ: inhibición a
0,85 s y recuperación a 3,8 s; carga de Ku70/80 a 1,1 s; de DNA-PKcs a 1,2 s; estabilización del
complejo sináptico a 250 s; disociación del complejo largo a 140 s; limpieza de backbone a 300 s y de
bases a 900 s; ligación final a 1200 s, **condicionada a que el extremo esté limpio**
(`requireClean = "true"`). El artículo de 2018 dice que estas constantes se ajustaron a cinéticas
publicadas de reclutamiento de Ku70/80 y DNA-PKcs en células Xrs6 y V3 irradiadas con láser, y las
de reparación a células AG01522 irradiadas con protones [artículo,
[10.1038/s41598-018-21111-8](https://doi.org/10.1038/s41598-018-21111-8)]; el de 2020 añade que el
ajuste se hizo **mecanismo a mecanismo y en secuencia, para evitar el sobreajuste** [artículo,
[10.1016/j.dnarep.2019.102743](https://doi.org/10.1016/j.dnarep.2019.102743)].

**Juicio.** DaMaRiS es claramente superior en este eje, en general y sin matices: sus constantes son
identificables una a una contra observables distintos (reclutamiento, FRAP, residuales), mientras que
nuestras dos tasas y las de MEDRAS son efectivas. MEDRAS es superior a nosotros por distinguir unión
física de aclarado de foco, que es lo que permite comparar con el mismo experimento que el
experimentador hizo. Nuestro `standard` es el más pobre de los tres. Matiz para nuestro caso: a una
tasa de dosis de ~0,15 Gy/h, con el daño llegando a lo largo de 24 h y el seguimiento a 312 h, el
detalle de segundos de DaMaRiS es irrelevante —todo ocurre dentro del primer paso de nuestra
rejilla—, así que aquí su superioridad **no se cobra**.

---

## Eje 4 — Emparejamiento de extremos y mala reunión

Este es el eje donde las tres arquitecturas divergen más, y donde está el hallazgo más importante
para nuestro trabajo.

**ChronoRepair-HM** [código]. `RepairStandard` (`processes.py:510-547`) construye la matriz de
probabilidades por pareja, sortea cada pareja de forma independiente y después **deduplica
quedándose, para cada extremo, con la pareja más probable entre las todavía libres**. El radio de
interacción es efectivamente infinito (`InteractionRadius = 1e8`, `processes.py:238`), así que el
único discriminante es el kernel gaussiano con σ = 0,25 µm. Una mala reunión es *cualquier* unión
entre extremos con `DSBid` distinto (`running.py:462-470`); **no se mira el cromosoma**, pese a que
el `ChromosomeID` está ahí.

La movilidad: difusión browniana con D = 5·10⁻⁸ µm²/s (`models.py:152`), rechazando los pasos que
salen del núcleo. *Derivado de esas constantes*: en las 312 h de la rejilla el desplazamiento
cuadrático medio por eje es √(D·T) = √(5·10⁻⁸ · 1,12·10⁶) ≈ **0,24 µm**, del mismo orden que los 168 nm
en 24 h que mide DaMaRiS [artículo, 2018]. El orden de magnitud, pues, es razonable. Pero el modo
`'subdiffusion'` **no es subdifusivo**: `processes.py:196-209` aplica exactamente el mismo paso
gaussiano `√(D·Δt)` y lo único que cambia es que un extremo con `IsFixed` no se mueve. No hay
tiempos de espera ni MSD sublineal. Es un nombre engañoso, no un modelo distinto.

**MEDRAS** [código]. No hay difusión en absoluto: las posiciones son las del fichero, y toda la
proximidad está en el kernel `exp(−d²/2σ²)` con σ = 0,04187 × radio nuclear (`medrasrepair.py:46`,
`medrasparser.py:160`). A cambio, el emparejamiento es **competencia cinética de verdad**: cada
extremo tiene una tasa de interacción total igual a la suma de su kernel con *todos* los demás
extremos vivos, se sortea cuál reacciona primero y después se elige su pareja **muestreando
proporcionalmente al kernel** (`pickRepair`, `misrepaircalculator.py:90-97`, y el bucle de
`singleRepair`, líneas 219-285). La pareja correcta compite con todas las incorrectas en pie de
igualdad probabilística; no hay heurística de «la más probable».

Esa diferencia no es cosmética. Nuestra selección codiciosa **sesga sistemáticamente hacia la pareja
correcta**, porque los dos extremos de una misma DSB nacen a distancia casi nula y por tanto con el
kernel más alto de todos; el muestreo proporcional de MEDRAS le da a cada vecino incorrecto su peso.
Dicho de otro modo: a igualdad de σ, nuestro emparejamiento produce menos malas reuniones que el
suyo, y el déficit se compensa después en `q`.

Y hay algo mayor. MEDRAS incluye **fallo de reparación de roturas aisladas**: aun una unión
correctamente emparejada falla con probabilidad `repairFailRate` = 1 − 0,98537 ≈ 1,46 %, y cuando
falla se reubica el extremo en otro punto, con 13,48 % de probabilidad en **otro cromosoma** y 24,26 %
como deleción grande (`misrepaircalculator.py:54-57`, `repairFailureLocation`, línea 144). El
readme lo justifica así [artículo/readme]: «existe evidencia de que pueden producirse malas
reuniones incluso para DSB aisladas, como a tasas de dosis y LET bajas», y el artículo de 2016 lo
contrasta con rendimientos de dicéntricos a tasas de dosis < 0,1 Gy/h, donde las interacciones entre
varias DSB «son extremadamente raras» [artículo,
[10.1038/srep33290](https://doi.org/10.1038/srep33290)].

**Nuestra tasa de dosis es 3,55 Gy en 24 h ≈ 0,15 Gy/h**, el mismo orden. Es decir: estamos operando
justo en el régimen donde MEDRAS afirma que el mecanismo binario que nosotros usamos como *única*
fuente de letalidad es marginal, y donde la letalidad real vendría de un mecanismo que nuestro modelo
no tiene. Esto da una lectura mecanicista incómoda de nuestra calibración: `q` ajustada (M½ = 9,0)
puede estar absorbiendo, en forma de «cada mala reunión binaria es muy letal», lo que en MEDRAS es
«hay además un 1,46 % de uniones aisladas que fallan». Las dos cosas producen el mismo SF a una
dosis y **divergen al cambiar la tasa de dosis**, que es precisamente lo que varía entre escenarios
con distinta carga de nanopartículas si alguna vez se comparan a actividad igualada en vez de a dosis
igualada.

**DaMaRiS** [código]. La unión es una **reacción química** de Geant4-DNA entre dos moléculas
`DSBEnd_PKcs` dentro de un `reactionRange` de 25,0 nm (`pathwayNHEJ.txt`, Reaction 1), con los
extremos moviéndose por subdifusión CTRW real
(`damaris/source/motion/DrTransportation_Subdiffusion_CTRW.cc`; parámetros en `motion.txt`:
`DiffusionMode = 1`, `D_jump = 2,808·10¹¹`, `MinWaitingTime = 1e9 ps`). La mala reunión se detecta
comparando el `fCorrectPartnerBreakMoleculeID` (`DrCheckBreaks.cc:44-50`) y **se clasifica**:
intercromosómica, intercromátida, interbrazo o intrabrazo, comparando los cuatro campos del
`fChromasomeID` y la posición genética (`DrCheckBreaks.cc:56-74`). Los extremos huérfanos: un extremo
que no logra sinapsis queda simplemente sin reparar y se cuenta como residual
(`DrCheckBreaks.cc:86`); el complejo sináptico largo puede disociarse y devolver dos extremos libres
(transición 9 de `pathwayNHEJ.txt`, 140 s), que es el mecanismo que permite el intercambio de parejas.

**Juicio.** Los tres son inferiores a MEDRAS aquí por razones distintas: nosotros por la heurística
codiciosa, la ausencia de fallo de unión aislada y la falta de clasificación intra/inter cromosoma;
DaMaRiS porque, aunque clasifica mejor que nosotros y su movilidad es la única físicamente
defendible, su radio de reacción de 25 nm y su confinamiento de ~168 nm hacen que las interacciones
sean casi exclusivamente intra-traza, lo que a 0,15 Gy/h deja esencialmente cero malas reuniones.
**Para nuestro caso la carencia más cara, con diferencia, es la ausencia de fallo de unión aislada.**

---

## Eje 5 — Tratamiento de la complejidad del daño

| | cómo entra | granularidad |
|---|---|---|
| ChronoRepair-HM `standard` | umbral binario en 4: por encima, la tasa es **20 veces menor** (2·10⁻⁴ → 1·10⁻⁵ s⁻¹) | 1 bit |
| ChronoRepair-HM `foci_*` | índice de 19 niveles sobre `mu_repair`, **y** `pMisrepair · complejidad/2` | graduada, entra también en la probabilidad de mala reunión |
| MEDRAS | binaria (> 2 lesiones adicionales ⇒ compleja, `medrasparser.py:108-113`): tasa rápida o lenta, y aclarado de foco rápido o lento | 1 bit |
| DaMaRiS | **recuento entero** de lesiones de base y de backbone por extremo, retiradas **de una en una** (300 s cada backbone, 900 s cada base) y con la ligación bloqueada hasta que el extremo está limpio | mecanicista |

[código] para los cuatro: `processes.py:556-559`; `processes.py:328-344`; `medrasparser.py:108-113` y
`misrepaircalculator.py:45-51`; `pathwayNHEJ.txt` cambios 6-8 más
`DrProteinKinetics_Generic.cc:148-179`.

Una observación que conviene retener, porque limita lo que cabe esperar de graduar la complejidad:
el artículo de DaMaRiS de 2018 **midió** el efecto y encontró que, en su modelo, la complejidad de
las roturas **no afecta a la fracción mal reparada** —reejecutaron con sólo roturas simples y con
sólo complejas y no hallaron diferencia [artículo,
[10.1038/s41598-018-21111-8](https://doi.org/10.1038/s41598-018-21111-8)]. En ese modelo lo que
predice la mala reunión es la *densidad de cúmulo* a 70 nm, no la complejidad. Es un aviso directo
contra invertir esfuerzo en graduar nuestra complejidad esperando que mueva la letalidad.

**Juicio.** DaMaRiS superior en general; MEDRAS y nuestro `standard` empatan en pobreza. Para nuestro
caso el eje es casi irrelevante por dos vías independientes: la fracción compleja es prácticamente
idéntica en los cinco escenarios (6,22–6,72 %, `resultados_I125_nanoparticulas.md` §5) y el modelo de
DaMaRiS dice que aunque no lo fuera no cambiaría la mala reunión.

---

## Eje 6 — De daño a letalidad (el eje central)

**MEDRAS, en el código** [código]. `analyzeAberrations.doRepair` reconstruye el cariotipo: parte los
cromosomas por las roturas, reensambla los fragmentos según las uniones registradas y clasifica el
resultado en cromosomas normales, fragmentos acéntricos (lineales y grandes), lineales multicéntricos
y anillos céntricos y acéntricos (`analyzeAberrations.py:154-247`). De ahí sale el recuento
«tradicional» —dicéntricos y multicéntricos, anillos, exceso de fragmentos lineales— y **la
viabilidad es exactamente `multicéntricos + anillos + exceso de fragmentos == 0`**
(`analyzeAberrations.py:361-365`). Determinista dado el cariotipo final. También puede cuantificar
ADN perdido en fragmentos pequeños, comparable con PFGE.

**MEDRAS, en el artículo, y que el código no implementa** [artículo,
[10.1038/srep33290](https://doi.org/10.1038/srep33290)]. El modelo publicado tiene **tres rutas de
muerte**, no una:

1. letalidad por aberraciones (deleciones grandes; en G2 exige que ambas cromátidas la vean o que la
   aberración impida la mitosis) — es la única que está en `Medras-MC`;
2. **muerte mitótica**, con supervivencia exponencial en el número de DSB presentes en mitosis,
   `exp(−φ·N_m)`, con φ compartido entre líneas; el artículo la vincula al escape del punto de
   control G2, «que se sabe que ocurre cuando quedan menos de 20 DSB»;
3. **arresto G1 / apoptosis**, con probabilidad de escapar de G1 `exp(−ψ·N_{G1})`, declaradamente «un
   modelo muy simplificado», y desactivado en líneas con el control G1 defectuoso —el artículo lo
   hace explícitamente con CHO, por tener el control G1 defectivo.

El readme del repositorio lo advierte sin ambages: la viabilidad por aberraciones «no se corresponde
directamente con la supervivencia en todas las células, pues algunas tienen vías activas de arresto o
apoptosis que pueden causar pérdida de viabilidad en función del nivel global de daño,
independientemente de la mala reunión final». **Conclusión de este contraste: el espectro de
aberraciones de MEDRAS es superior al nuestro y está en el código; su modelo de muerte completo es
superior al nuestro y NO está en el código.** Quien quiera las rutas 2 y 3 ha de reimplementarlas.

Es una simetría llamativa: la ruta 2 de MEDRAS (exponencial en DSB presentes en mitosis) y la ruta 3
(exponencial en DSB en G1) son, estructuralmente, versiones suaves de nuestros umbrales duros de DSB
en G2/M y G1/S. Nosotros tenemos la forma funcional peor (escalón en vez de exponencial) pero la
tenemos ejecutándose; ellos tienen la mejor, publicada y ajustada, y no la distribuyen.

**DaMaRiS** [código]. No hay modelo de letalidad. El punto final es `CheckRepairFidelity`: residuales,
mal reparadas y su clasificación por cromosoma/cromátida/brazo. El artículo de 2018 razona sobre la
letalidad en prosa —las mal reparadas son «lesiones potencialmente letales», las residuales causan
arresto o catástrofe mitótica— pero **no lo modela** [artículo,
[10.1038/s41598-018-21111-8](https://doi.org/10.1038/s41598-018-21111-8)], y de hecho su propuesta
práctica es correlacionar densidad de cúmulo y LET con rendimientos de residuales y mal reparadas,
dejando el paso a muerte celular para el usuario.

**ChronoRepair-HM** [código]. Dos mecanismos, descritos en detalle en
[`modelo_destino_celular.md`](modelo_destino_celular.md) y en `../CLAUDE.md`: umbrales duros sobre el
recuento de DSB sin reparar en G1/S y G2/M, y catástrofe mitótica con `p = 1−(1−q)^M` sobre las malas
reuniones acumuladas. En la configuración vigente los seis umbrales de DSB son **inertes** (la
mediana de DSB en el instante decisivo es 1) y el 100 % de las muertes son catástrofe mitótica, de
modo que el modelo está reducido a **un mecanismo con un parámetro ajustado a un dato**. Y el
veredicto se aplica en un **instante único**, el del vencimiento de un reloj exponencial, con los
veredictos de los demás pasos descartados.

**Juicio, sin rodeos.** Este es el eje donde nuestra inferioridad es más grande y menos discutible,
tanto en general como para nuestro caso. MEDRAS nombra la lesión letal (un dicéntrico es letal porque
una célula con dos centrómeros no segrega), nosotros la parametrizamos (`q` es «probabilidad efectiva
de perder capacidad reproductiva por mala reunión»). La diferencia práctica es que el criterio de
MEDRAS **no tiene parámetro libre una vez reconstruido el cariotipo**, y el nuestro es un parámetro
libre que se come el único dato experimental que tenemos.

Nuestra única superioridad real en este eje: **el tiempo**. En MEDRAS la muerte es un juicio sobre el
estado final; en el nuestro, una célula tiene un ciclo, atraviesa mitosis, y se registra *cuándo* y
*por qué* muere, además de cuántas divisiones completó. Para un ensayo clonogénico con 24 h de
exposición y 312 h de seguimiento eso no es un lujo: es la diferencia entre poder contar colonias y
no poder.

---

## Eje 7 — Endpoints

| endpoint | ChronoRepair-HM | MEDRAS | DaMaRiS |
|---|---|---|---|
| DSB residuales vs tiempo | sí (`runoutputDSB`) | sí (tiempo de simulación configurable) | sí, normalizado a inicial |
| Cinética de focos | sí en los modelos de focos | sí, con aclarado separado de la unión física | sí (reclutamiento de Ku, PKcs, XRCC4) |
| Recuento de malas reuniones | sí, acumulado | sí, y con **separación espacial** y tasa intercromosómica | sí, con separación, tiempo y **clasificación cito-estructural** |
| Espectro de aberraciones | **no** | **sí** (dicéntricos, anillos, acéntricos, mFISH) | no (sólo la clasificación del par) |
| Mutación | no | sí [artículo 2016] | no |
| Fracción de supervivencia | **sí** | no en el código; sí en el artículo | **no** |
| Modalidades de muerte | sí (necrosis / apoptosis / catástrofe / arresto, con hora) | no en el código | no |
| Tamaño de colonia | parcial: mitosis completadas por célula | no | no |
| MSD / FRAP | no | no | **sí** |
| ADN en fragmentos pequeños (PFGE) | no | sí | no |

**Juicio.** MEDRAS produce el repertorio más amplio y, sobre todo, el más *contrastable*: cada
endpoint suyo tiene un experimento estándar enfrente. Nosotros somos los únicos que damos SF y
modalidad de muerte en código, que es lo que nuestro proyecto necesita entregar. DaMaRiS es el único
que da observables de biología molecular (FRAP, reclutamiento), que son inútiles para nuestro
endpoint y valiosísimos para validar una cinética.

---

## Eje 8 — Estructura temporal

**ChronoRepair-HM** [código]. Reloj explícito construido de `timeOptions = [t0, tf, nSteps,
customTimePoints]`; nuestra rejilla es `0:49:1, 51:121:3, 132:313:12` h, 89 puntos hasta **312 h**.
Tasa de dosis variable con `doseratefunction ∈ {uniform, linear, exponential}`: con `exponential` el
tiempo asignado a cada run sale de invertir el decaimiento,
`t = −(1/λ)·ln(1 − λ·d/ḋ₀)` (`running.py:138-152`), con λ = ln2/semivida; el I-125 entra así con su
semivida de 59,39 d. Progresión del ciclo celular con duraciones exponenciales por estadio
(`processes.py:57-93`). `Clock._validateTimePoints` comprueba que la rejilla tesela el eje temporal
sin solapes ni huecos, que es lo que impide perder lesiones silenciosamente al cambiar de resolución.
Es, de largo, nuestra arquitectura más cuidada.

**MEDRAS** [código]. **No hay rejilla**: `singleRepair` es un bucle de eventos en tiempo continuo que
alterna «próxima reparación» y «próxima aparición de rotura», muestreando tiempos exponenciales
(`misrepaircalculator.py:219-285`). Las roturas entran ordenadas por su tiempo de aparición leído del
SDD, y `finalTime` corta donde se quiera. Para una exposición protraída esto es **mejor que una
rejilla**: no hay elección de paso, no hay teselado que validar y no hay pérdida de lesiones posible.
Lo que no hay es ciclo celular ni fases: las fases entran en el artículo como escenarios («irradiada
en G1», «irradiada en G2»), no como progresión.

**DaMaRiS** [código]. `DaMaRiSStageTimeEnd = 86400 s` (24 h) en el ejemplo, con el comentario de que
«consideraría 24 horas una corrida estándar» porque «la mayor parte de la reparación de DSB ocurre en
~30 min». Sin ciclo celular. Y, como se dijo, los tiempos de aparición desactivados por defecto. Para
una exposición de 24 h con seguimiento de 13 días, **no sirve**.

**Juicio.** MEDRAS es superior a nosotros en el tratamiento del tiempo de la *reparación* (eventos
continuos frente a rejilla); nosotros somos los únicos con tiempo del *ciclo celular*, que es otra
escala y otro problema. DaMaRiS es inferior a ambos para nuestro caso y no pretende otra cosa.

---

## Eje 9 — Parámetros libres y carga de calibración

Aquí la comparación es brutal, y conviene escribirla sin amortiguar.

**MEDRAS** [artículo, [10.1038/srep33290](https://doi.org/10.1038/srep33290)]: **11 parámetros —9 de
reparación y 2 de tasas de muerte— ajustados en un único ajuste simultáneo sobre cerca de 200
medidas experimentales**, abarcando cinéticas de γH2AX, PFGE, rendimientos de aberraciones
cromosómicas y tasas de mutación, de múltiples fenotipos celulares y condiciones; el artículo
reporta además covarianzas pequeñas e intervalos de confianza estrechos. Datos *no* incluidos en el
ajuste —la proporción de dicéntricos frente a aberraciones totales, y los rendimientos a tasa de
dosis < 0,1 Gy/h— se usaron como comprobación independiente. En 2017 [artículo,
[10.1038/s41598-017-10820-1](https://doi.org/10.1038/s41598-017-10820-1)] el mismo conjunto se
contrasta contra **más de 800 experimentos publicados**, estratificando la radiosensibilidad a rayos X
**sin ningún parámetro específico de línea celular** (R² = 0,74), con **un solo** parámetro adicional
para protones (R² = 0,66), y prediciendo después la RBE de carbono (R² = 0,77) sin volver a ajustar.

**DaMaRiS** [artículo, 2018 y 2020]: las constantes de tiempo se toman de literatura de reclutamiento
de proteínas y se ajustan a cinéticas publicadas, mecanismo a mecanismo y en secuencia, explícitamente
para no sobreajustar; la magnitud de la movilidad se escaló para reproducir el rendimiento de
residuales publicado, y los autores señalan que la escala resultante de movimiento es por tanto una
**propiedad emergente** y no un parámetro ajustado al endpoint. La fracción sensible del núcleo
(15 %) se ajustó a rendimientos iniciales de DSB de la literatura. No he contado el número total de
constantes libres: en `pathwayHR.txt` hay 24 tiempos de transición más los radios de reacción, pero
cuántos son verdaderamente libres y cuántos están fijados por una medida es algo que el artículo
discute y yo no he verificado uno a uno [no verificado].

**ChronoRepair-HM**: del orden de **14 grados de libertad continuos** y **un (1) punto experimental**,
SF = 0,56 a 3,55 Gy. Un dato fija exactamente un parámetro; el trabajo honesto consistió en fijar los
otros trece desde fuera (duplicación medida, fracciones del ciclo, umbrales G2/M de la literatura,
ventanas de integración) y ajustar sólo `misrejoins_at_half_lethality`. Esa disciplina es correcta y
está documentada. Pero el resultado es que **el modelo reproduce 0,56 por construcción** y, como el
único mecanismo activo es la catástrofe mitótica, **el ajuste no puede distinguir acertar por las
razones correctas de compensar un error estructural** — y el eje 4 acaba de identificar un candidato
concreto a error estructural compensado (la ausencia de fallo de unión aislada a tasa de dosis baja).

Para ponerlo en una frase: MEDRAS tiene **~18 medidas por parámetro**; nosotros tenemos **0,07**.

**Juicio.** Inferioridad masiva, general y para nuestro caso. No es un defecto de diseño del código
sino de la base de datos experimental disponible: con un punto no se puede hacer más. Lo que sí es
decisión nuestra, y mejorable, es **qué parámetro se elige como el ajustado**: `q` es el que más
mueve el SF, pero también el que menos interpretación física tiene.

---

## Eje 10 — Evidencia de validación

- **MEDRAS**: X, protones y carbono; múltiples líneas y fenotipos (competentes y deficientes en
  NHEJ); endpoints de cinética de reparación, aberraciones, mutación y supervivencia; dosis agudas y
  tasas de dosis muy bajas. R² de 0,74 / 0,66 / 0,77 según radiación [artículo, 2016 y 2017]. El
  artículo señala que el modelo **sobreestima ligeramente** las dosis medias de inactivación, lo que
  interpretan como que «algunas vías de muerte no están aún plenamente contempladas».
- **DaMaRiS**: reclutamiento de Ku70/80 y DNA-PKcs (Xrs6, V3, láser), FRAP, cinéticas de reparación
  en AG01522 con protones, y residuales a 24 h; protones, alfas y carbono en un rango de LET. El
  propio artículo advierte que, por cómo está ajustado, **su respuesta no es representativa de un
  tipo celular concreto** [artículo, 2018], y que los residuales salen sistemáticamente por debajo
  de los focos de 53BP1 medidos por Chaudhary et al.
- **ChronoRepair-HM**: un punto de SF, reproducido por construcción; acuerdo entre dos de nuestros
  propios modelos de reparación (`standard` y `foci_cycle`) tras calibrar cada uno por separado, que
  es tranquilizador pero **no es validación independiente**; y `foci_cycle` sigue siendo *probado, no
  validado*, con una corrida de 80 células como toda la evidencia tras corregir cuatro defectos.

**Juicio.** No hay comparación. Nuestra validación es, en rigor, inexistente; la de DaMaRiS es
sólida pero de otros observables (bioquímicos, no de supervivencia); la de MEDRAS es la referencia
del campo en supervivencia y aberraciones.

---

## Eje 11 — Software

| | ChronoRepair-HM | MEDRAS | DaMaRiS |
|---|---|---|---|
| Lenguaje | Python (numpy/scipy/matplotlib) | Python 3 (numpy, scipy, openpyxl, matplotlib) | C++, extensión de TOPAS-nBio |
| Acoplamiento con TOPAS | posproceso: lee SDD + `.phsp` | posproceso: lee SDD | **dentro** de TOPAS, como química de Geant4-DNA |
| Tamaño | ~4 450 líneas en el núcleo | ~2 760 líneas en total | ~63 ficheros, C++ |
| Paralelismo | por repeticiones, desde el script | repeticiones en bucle | **monohilo** (`i:Ts/NumberOfThreads = 1`) |
| Licencia | fork local del paquete de Bertolet | **BSD simplificada** (cabecera de cada fichero) | licencia de las extensiones TOPAS-nBio |
| Mantenimiento | activo (este repo) | **activo**: último commit 2025-12-02 | **último commit 2021-06-25** |
| Tests | ninguno en este paquete | ninguno visible | ninguno visible |
| Facilidad de tomar prestado un módulo | — | **alta**: `misrepaircalculator.py` y `analyzeAberrations.py` son autocontenidos y en Python | baja: habría que compilar TOPAS con la extensión |

Dos detalles menores [código]: el `DaMaRiS.run` del ejemplo remite a un `LICENCE.txt` «en el
directorio DaMaRiS» que **no está en el repositorio de releases**; y el readme de MEDRAS advierte de
que, como el SDD no lleva información espacial de los cromosomas, el mecanismo de fallo de reparación
no puede tener en cuenta su proximidad, de modo que los *totales* de aberraciones son fiables pero
«los cromosomas concretos implicados en los intercambios pueden no reflejar la distribución nuclear
modelada».

**Juicio.** MEDRAS es el más fácil de reutilizar con diferencia: Python, BSD, módulos
autocontenidos y mantenido. **Esto es relevante práctico, no cosmético**: de los tres, es el único
del que podríamos tomar prestado un módulo entero sin reescribirlo.

---

## Eje 12 — Aplicabilidad a nuestro problema concreto

Nuestro problema tiene cuatro rasgos, y conviene ver cuál de los tres resiste cada uno.

1. **Electrones Auger de I-125.** Los tres son agnósticos respecto a la radiación: consumen SDD. La
   física la pone TOPAS. Empate — y es importante decirlo, porque significa que la elección de modelo
   de reparación no es donde se juega el efecto Auger.
2. **Dosis intranuclear heterogénea por nanopartículas.** Los tres leen posiciones 3D, así que los
   tres propagarían una heterogeneidad espacial. Nosotros somos los únicos con granularidad de
   **célula** (cada célula simulada hereda el daño de su célula de TOPAS y su propio tope de dosis).
   DaMaRiS, al tomar una exposición al azar del fichero, pierde esa correspondencia. En nuestro caso
   concreto el punto resulta ser **académico**: las nanopartículas están todas fuera del núcleo (la
   más cercana a 17 nm de la superficie) y, a dosis igualada, el espectro de daño de entrada es
   indistinguible entre escenarios (`resultados_I125_nanoparticulas.md` §5).
3. **24 h protraídas.** Nosotros, bien (tasa de dosis exponencial y tiempos de aparición por run).
   MEDRAS, **mejor** (tiempo continuo dirigido por eventos, sin rejilla). DaMaRiS, mal: tiempos
   desactivados por defecto y horizonte de 24 h.
4. **SF clonogénico como endpoint.** Nosotros, el único de los tres con SF, modalidad de muerte y
   recuento de divisiones **en código**. MEDRAS daría viabilidad por aberraciones, que es un
   subrogado mejor fundado pero no es una colonia, y sus rutas de muerte mitótica y de apoptosis
   habría que reimplementarlas desde el artículo. DaMaRiS, nada.

**Veredicto de aplicabilidad.** Para este trabajo la arquitectura correcta no es ninguno de los tres
puro, sino **nuestro bucle temporal y de ciclo celular alimentando el criterio de letalidad de
MEDRAS**. Ese es el contenido de la sección siguiente.

---

## Dónde es superior cada uno, y dónde inferior

### MEDRAS

**Superior** porque la letalidad es *estructural, no paramétrica*: reconstruye el cariotipo y declara
inviable a la célula con un multicéntrico, un anillo o un fragmento excedente, lo cual no tiene
parámetro libre una vez reconstruidas las uniones; porque su emparejamiento es competencia cinética
proporcional al kernel en vez de una heurística; porque incluye el fallo de uniones aisladas, que es
el mecanismo dominante a tasa de dosis baja —nuestro régimen—; porque su tiempo es continuo y
dirigido por eventos; y porque 11 parámetros contra ~200 medidas y >800 curvas es un orden de
magnitud de disciplina de ajuste que ni nosotros ni nadie en este trío alcanza.

**Inferior** en tres cosas concretas: (i) **el código publicado no implementa el modelo publicado** —
faltan la muerte mitótica `exp(−φ·N_m)` y el arresto/apoptosis en G1 `exp(−ψ·N_{G1})`, de modo que
`Medras-MC` da viabilidad citogenética, no supervivencia; (ii) **no hay movilidad de extremos**, lo
que convierte σ en un parámetro efectivo que absorbe difusión, tiempo de reparación y geometría a la
vez, y lo hace no interpretable; (iii) **no hay ciclo celular en el tiempo**, sólo escenarios de fase,
así que no puede producir una curva de supervivencia clonogénica con exposición protraída y
seguimiento de días sin añadirle maquinaria.

### DaMaRiS

**Superior** porque es el único cuya cinética de reparación está construida sobre entidades
identificables —Ku70/80, DNA-PKcs, complejo sináptico largo y corto, limpieza de extremos, ligación—
con constantes que se contrastan una a una contra reclutamiento y FRAP, y el único con movilidad
subdifusiva de verdad (CTRW) en lugar de un kernel estático o una gaussiana con nombre equivocado.
Su clasificación de la mala reunión por cromosoma, cromátida, brazo y posición es más fina que la
nuestra, que directamente no existe. Y al vivir dentro de TOPAS no hay interfaz de fichero que
perder: la química y la biología comparten el mismo transporte.

**Inferior** porque se detiene exactamente donde empieza nuestro problema: no hay célula, no hay
ciclo, no hay muerte, no hay supervivencia; porque su horizonte natural es 24 h y su confinamiento
de ~168 nm hace que casi toda la interacción sea intra-traza, lo que a tasas de dosis clínicas y a
0,15 Gy/h deja la mala reunión binaria en casi nada; porque **por defecto ignora los tiempos de
aparición del daño**, lo que anula la protracción; porque es monohilo; y porque lleva sin commits
desde junio de 2021. Para uso general es un excelente modelo de vía de reparación; **para nuestro
caso es inaplicable**, y no por calidad sino por alcance.

### ChronoRepair-HM

**Superior** —y esto hay que decirlo con precisión, porque es poco pero es real— en el **tiempo
biológico de la célula**: es el único de los tres que, en código, hace progresar una célula por
G1/S/G2/M a lo largo de 312 h, admite lesiones a medida que llegan según una tasa de dosis variable
con la ley de decaimiento correcta, evalúa puntos de control, registra la causa y el instante de la
muerte y cuenta las mitosis completadas. También es el único con granularidad de célula individual de
TOPAS y tope de dosis por célula, que es lo que permite comparar escenarios a dosis igualada. Y
contiene piezas que los otros no necesitan pero que son correctas: el teselado validado de la rejilla
temporal, las ventanas de integración separadas por punto de control, y el modo `per_misrejoin` que
hace la letalidad independiente del número de divisiones.

**Inferior**, por orden de gravedad:

1. **La letalidad es un parámetro, no un mecanismo** (eje 6), y está ajustada a un solo punto (eje 9).
2. **No existe el fallo de unión aislada** (eje 4), que es justamente el mecanismo que MEDRAS
   identifica como dominante a nuestra tasa de dosis. Candidato número uno a error estructural
   compensado por `q`.
3. **No se distingue mala reunión intra- de intercromosómica** pese a llevar el `ChromosomeID`
   (`running.py:247` lo asigna, `running.py:462-470` no lo mira), de modo que no hay espectro de
   aberraciones ni puede haberlo.
4. **El emparejamiento es codicioso, no competitivo**, lo que sesga a favor de la unión correcta.
5. **El destino se decide en un instante único**, con los veredictos de los demás pasos descartados.
6. **`'subdiffusion'` no es subdifusión**, sólo congela los extremos fijados.
7. La rejilla termina a 312 h, por debajo de las ~367 h que harían falta para una colonia de 50
   células, y los supervivientes llegan a ~8,5 células.
8. Ningún test suite, y `foci_cycle` sin validar.

Los puntos 1 a 4 son de **modelado** y son los caros. Los puntos 5 a 8 ya están documentados en
`../CLAUDE.md` y en `modelo_destino_celular.md`; esta comparación no añade nada nuevo sobre ellos,
salvo la constatación de que MEDRAS no sufre el 5 (su juicio es sobre el estado final, no sobre un
instante) y DaMaRiS no sufre el 6.

---

## Qué podríamos tomar prestado

Propuestas, no implementación. Todas deben respetar la regla del repositorio: **no estrechar la
generalidad del paquete**, es decir, entrar como opciones con valor por defecto que reproduzca el
comportamiento actual bit a bit.

**El orden no es por relación valor/coste, es por dependencia.** Una versión anterior de esta
sección las ordenó por lo que arreglan frente a lo que cuestan, y eso dejaba el emparejamiento
proporcional en tercer lugar, después del fallo de unión aislada. Es un error: los números que P3 y
P4 importan de MEDRAS están calibrados *dentro de su cinética*, de modo que meterlos en una máquina
con otro emparejamiento es meterlos donde no valen. El emparejamiento (ahora **P2**) es
prerrequisito, no pulido. Y **P0** es la prueba que decide si vale la pena llegar a P4.

> **Matización al orden, tras implementar los dos (2026-12-27).** Se escribieron en el orden
> P3 → P2, al revés de lo que dice este párrafo, y por una razón de coste: P3 es aditivo y no
> exige recalibrar nada mientras está apagado, mientras que P2 cambia la cinética y obliga a
> recalibrar `q` y a re-correr los cinco escenarios. Hacer P2 primero costaba dos recalibraciones
> completas en vez de una. El argumento de dependencia sigue en pie para la *interpretación*: el
> 1,46 % importado sólo significa lo que significa en MEDRAS cuando el emparejamiento es el suyo,
> y mientras `pairing_mode = greedy` hay que escribir «constante prestada» al lado del resultado.
> Nótese además que el sesgo del emparejamiento codicioso va en dirección conservadora para esto:
> sobre-selecciona la unión correcta, que es justo la población sobre la que P3 actúa, así que el
> 1,46 % rinde aquí algo más de fallos que allí, no menos.

### P0 — Contar las malas reuniones intercromosómicas, y usarlo como prueba de paso (coste: muy bajo; valor: decide el resto)

`running.py:462-470` ya tiene los dos `BeTrack` en la mano y cada uno lleva su `ChromosomeID`
(asignado en `running.py:247`). Añadir un contador de malas reuniones con cromosoma distinto es
puramente aditivo y no cambia ninguna física.

Compra dos cosas, y la segunda es la importante:

1. Cierra la cadena que `modelo_destino_celular.md` §5.5 dejó pendiente: si en torno a un tercio de
   las malas reuniones son intercromosómicas, entonces `q = 0,078` sobre todas equivale a `q ≈ 0,5`
   sobre los intercambios asimétricos, que es el único valor con respaldo publicado. Hoy esa cadena
   es indemostrable por falta de un contador.
2. **Es el go/no-go de P4**, y ahora con un objetivo numérico (abajo).

#### El objetivo de la literatura, y lo que exige de nuestro modelo

Buscado el 2026-12-24. La cantidad comparable es el rendimiento de **dicéntricos más anillos
céntricos por célula**, que es lo que la dosimetría biológica lleva sesenta años midiendo.

*Agudo.* El ajuste lineal-cuadrático `Y = C + αD + βD²` es el estándar de la OIEA, y para γ de Co-60
Vinnikov y Maznyk dan α = 0,098–0,129 célula⁻¹Gy⁻¹ y β = 0,039–0,034 célula⁻¹Gy⁻² según el método de
ajuste [artículo, [10.1093/rpd/ncs200](https://doi.org/10.1093/rpd/ncs200)]. Una recopilación
posterior de **108 fuentes** confirma que el modelo LQ vale hasta ~5 Gy, con saturación por encima y
meseta a partir de ~22 Gy, y que los coeficientes de su función «básica» quedan «muy cerca de muchas
curvas publicadas» [artículo,
[10.1080/09553002.2024.2338511](https://doi.org/10.1080/09553002.2024.2338511)]. Nuestros 3,55 Gy
caen de lleno en la zona donde el LQ es válido. *Aritmética mía* con esos coeficientes:
**0,84–0,89 dicéntricos+anillos por célula** en exposición aguda.

*Protraído, que es nuestro caso.* El término cuadrático exige dos trazas y se desploma al repartir la
dosis. Dos acotaciones independientes:

- **Límite inferior**, el principio dosimétrico: a tasa de dosis muy baja la curva se vuelve lineal y
  queda el término α solo. La OIEA lo recoge explícitamente para dosimetría de exposiciones
  protraídas, donde «el término lineal α de la curva dosis-respuesta es de importancia crucial»
  [artículo, material docente de la OIEA sobre biodosimetría, BIODOSE-21, que remite a
  *Cytogenetic Dosimetry*, EPR-Biodosimetry, OIEA 2011]. Eso da **0,35–0,46 por célula**.
- **Estimación con la protracción real.** Liniecki et al. irradiaron linfocitos humanos de forma
  aguda y crónica **a lo largo de 24 h** —exactamente nuestra ventana— y midieron que el rendimiento
  de dicéntricos cae de acuerdo con el modelo LQ, con un tiempo de reunión de los extremos de ~3 h en
  linfocitos no estimulados y ~10 h tras estimulación con PHA [artículo,
  [10.1016/0027-5107(77)90012-4](https://doi.org/10.1016/0027-5107(77)90012-4)]. *Aritmética mía*,
  aplicando el factor de Lea-Catcheside `G = (2/x²)(x − 1 + e^{−x})` con `x = T/τ`: G = 0,22 para
  τ = 3 h y G = 0,52 para τ = 10 h, de donde **0,46–0,68 por célula**.

Que la protracción reduce el rendimiento *de hecho* y no sólo en el modelo está medido de forma
independiente: comparando 1,10 Gy/min con 0,08 cGy/min en fibroblastos humanos por mFISH, «el
rendimiento de aberraciones simples se redujo enormemente por la exposición protraída» [artículo,
[10.1667/rr3245](https://doi.org/10.1667/rr3245)]. Nuestra tasa media, 0,148 Gy/h, está a sólo un
factor 3 de la crónica de ese estudio (0,048 Gy/h) y a un factor 450 de su aguda.

**Objetivo, pues: ~0,35–0,7 dicéntricos+anillos por célula a 3,55 Gy en 24 h.**

Y esto es lo que exige de nuestro modelo. La conversión desde nuestro recuento tiene dos pasos, y
conviene hacerlos explícitos porque ninguno es libre:

1. **Dos uniones por intercambio.** Un dicéntrico nace de dos cromosomas rotos que intercambian
   brazos: una unión forma el dicéntrico y la otra el fragmento acéntrico. Son **dos** malas
   reuniones por intercambio completo.
2. **Sólo los intercambios intercromosómicos cuentan, y de ellos la mitad son asimétricos.** La razón
   translocaciones simples / dicéntricos simples resultó «próxima a la unidad» en exposición aguda
   medida con mFISH de 24 colores [artículo, [10.1667/rr3245](https://doi.org/10.1667/rr3245)] — es
   el respaldo publicado del 1:1 que `modelo_destino_celular.md` §5.5 atribuía a Nakano 1990, ahora
   con una medida que distingue intercambios genuinamente simples de los pseudosimples.

Con la mediana *medida* de 8 malas reuniones por célula de `standard`, y llamando `f` a la fracción
intercromosómica que P0 mediría:

| `f` | dicéntricos/célula = (8/2)·f·0,5 | frente al objetivo 0,35–0,7 |
|---|---|---|
| **0,0897 medida** | **0,18** | **el valor real de `standard`, ver abajo** |
| 0,15 | 0,30 | algo por debajo |
| **0,25** | **0,50** | **dentro** |
| 0,33 | 0,66 | dentro, en el borde alto |
| 0,50 | 1,00 | factor 1,4–2,9 de exceso |
| 0,60 | 1,20 | factor 1,7–3,4 de exceso |

El modelo caería dentro del rango publicado si `f` estuviera entre ~0,18 y ~0,34, y la hipótesis de
§5.5, «en torno a un tercio», está justo en el borde superior de esa ventana. Ésa era la predicción.
**Medida sobre 800 células, `f` resulta ser 0,0897 ± 0,0037**, de modo que ni la conjetura de un exceso de factor 3 o 4 de
la primera versión de este documento ni la hipótesis de §5.5 se sostienen: lo que hay es un *déficit*
de intercambios. El detalle, en los tres apartados siguientes.

Tres salvedades sobre el objetivo, que no lo invalidan pero sí lo ensanchan:

- Los coeficientes son de **linfocitos humanos periféricos**, cariotipo normal de 46 cromosomas.
  MDA-MB-231 es aneuploide e hipotriploide, y el número y tamaño de los cromosomas entra
  directamente en la probabilidad de que dos roturas caigan en cromosomas distintos. Nuestros SDD,
  además, declaran 46 cromosomas. La comparación es de orden de magnitud entre tipos celulares
  distintos, no una igualdad.
- Los dicéntricos se puntúan en la **primera mitosis tras la exposición**, mientras que nuestras 8
  malas reuniones son el acumulado hasta el instante decisivo, que cae hacia las 118 h de mediana.
  No son la misma ventana temporal.
- La contabilidad de «cuántas uniones hacen un dicéntrico» la hace bien `analyzeAberrations`, que
  reconstruye el cariotipo; mi factor 2 es la aproximación de libro. **Ese es, de paso, un argumento
  a favor de P4 frente a una conversión a mano.**

#### Resultado de la prueba: **f = 0,0897 ± 0,0037**, un factor 2-4 de intercambios *de menos*

El contador está implementado (`running.py`, `_RegisterMisrepair`) y medido sobre **800 células con
cada modelo de reparación**, con la configuración calibrada intacta. El resultado es negativo, pero
**en la dirección contraria a la que yo había conjeturado**: no sobran intercambios, faltan.

| | `standard` | `foci_cycle` |
|---|---|---|
| supervivencia (control) | 0,5550 ± 0,0380 | 0,5625 ± 0,0306 |
| malas reuniones por célula | 8,03 | 1,67 |
| de ellas, entre cromosomas distintos | 0,72 | **0,00** |
| fracción intercromosómica | **f = 0,0897 ± 0,0037** | **f = 0,000** (0 de 1336) |
| dicéntricos implicados = (intercrom./2)·0,5 | **0,180 ± 0,007** por célula | **0,00** |
| objetivo publicado | 0,35-0,70 | 0,35-0,70 |
| **discrepancia** | **factor 1,9-3,9 MENOS** | **no produce ninguno** |

Ninguna mala reunión quedó sin clasificar por falta de `ChromosomeID`, así que no hay recuento
perdido por ningún lado. La ventana de paso que la tabla anterior pedía era f ∈ [0,18, 0,34]; el
modelo que sostiene los resultados da 0,09, la mitad del borde inferior.

Las dos corridas sirven además de **prueba de regresión**: misma configuración y mismas semillas que
las calibraciones publicadas, y los dos SF salen **idénticos** a 0,5550 y 0,5625. Nada de lo hecho
estos días ha movido la física.

**Aviso metodológico, porque me pasó.** Las dos primeras tandas, de 6 células cada una, dieron
f = 0,000 exacto en los dos modelos, y estuve a punto de escribir que ninguno produce intercambios.
Con 42 malas reuniones y una expectativa de 4, sacar cero es corriente. Esto no se mide con menos de
unos cientos de eventos — y nótese que en `foci_cycle` el cero resultó ser verdadero, lo que hace la
trampa peor: la muestra pequeña daba la respuesta correcta para un modelo y falsa para el otro, sin
forma de distinguirlos.

#### Por qué `foci_cycle` da exactamente cero

Cero entre 1 336 malas reuniones no es estadística, es estructura, y la causa está en el código.
`RepairThroughCycle` sortea la mala reunión por foco con `pMisrepair · complejidad/2`
(`processes.py:256-362`) **sin mirar qué par de extremos formó el foco**. Instrumentando 40 células
de ese modelo, 68 malas reuniones: **61 de 68, el 90 %, tienen el mismo `DSBid`**, es decir son la
pareja *correcta* marcada como fallida. Las 7 restantes emparejan roturas vecinas del mismo
cromosoma, con separación genómica nula.

Es decir: lo que `foci_cycle` llama mala reunión no es un emparejamiento erróneo en absoluto, sino
**un fallo de unión al modo de MEDRAS, en versión encubierta** — justo el mecanismo P3 que a
`standard` le falta. Sólo que sin la pieza que lo hace citogenéticamente útil: MEDRAS reasigna el
13,48 % de sus fallos a *otro cromosoma* (`repairFailureLocation`, `misrepaircalculator.py:144`),
mientras que aquí el extremo fallido se queda donde estaba. De ahí el cero exacto.

Esto reordena lo que hay que hacer con `foci_cycle`: no le falta un mecanismo nuevo, le falta la
reasignación espacial de uno que ya tiene.

#### Qué lesión produce el modelo, entonces

Instrumentando una célula (índice 63, semilla 12345) con `standard` y registrando cada mala reunión
con sus cromosomas, sus identificadores de rotura, su distancia espacial y su separación genómica:

- hay **42 cromosomas distintos** entre los 264 extremos de rotura vivos, así que los identificadores
  varían de sobra y el contador tiene de dónde distinguir;
- sus 15 malas reuniones emparejan **DSB vecinas del mismo cromosoma**, con identificadores de rotura
  consecutivos: (9,8), (3,4), (3,2), (13,14), (20,21), (13,12), (19,18), (25,26);
- cada par aparece **dos veces** —las dos uniones recíprocas—, es decir un intercambio
  intracromosómico completo: **una deleción intersticial**;
- la separación genómica tiene **mediana 0,000 Mbp** (submegabase), máximo 20,1 Mbp, y sólo **3 de 15**
  pasan de los 3 Mbp que MEDRAS usa como umbral de «deleción grande»;
- las distancias espaciales van de 23 a 620 nm.

El mecanismo es estructural. Con σ = 0,25 µm y un desplazamiento difusivo de ~0,24 µm en toda la
corrida, el emparejamiento sólo alcanza a los vecinos inmediatos; y como el daño viene de la geometría
nuclear de TOPAS, que coloca los cromosomas en territorios, el vecino inmediato de una rotura está
casi siempre en su mismo cromosoma. De ahí el 91 %: **la lesión dominante del modelo es la deleción
intersticial pequeña, y los intercambios intercromosómicos son el 7 % residual.**

#### Tres consecuencias

1. **P4 por sí solo dejaría la letalidad muy por debajo de la observada.** `analyzeAberrations`
   declara inviable a la célula sólo si hay multicéntricos, anillos o fragmentos excedentes. Con
   0,18 intercambios intercromosómicos por célula y la mayoría de las deleciones por debajo del
   megabase, el criterio de aberraciones marcaría inviables a muy pocas células: sustituir `q` por él
   **tal cual** subiría mucho la supervivencia. No-go para P4 como pieza suelta.
2. **El orden vuelve a cambiar, y esta vez por una razón de fondo: P3 no es sólo «antes de P4 para
   que los números sean transferibles», es la fuente que al modelo le falta.** El fallo de unión de
   MEDRAS reasigna explícitamente el 13,48 % de los fallos a **otro cromosoma**
   (`repairFailureLocation`, `misrepaircalculator.py:144`), y de ahí salen sus dicéntricos a tasa de
   dosis baja, donde el emparejamiento binario casi no actúa. Nuestro déficit de un factor 1,9-3,9 es
   justo del tamaño que ese mecanismo tendría que cubrir — lo que hace de P3 una predicción
   comprobable y no un parche: añadirlo debería llevar los dicéntricos a la banda publicada *sin*
   tocar `q`.
3. **Obliga a releer qué es `q`.** No es «probabilidad de que un intercambio sea letal». El 91 % de
   las malas reuniones a las que se aplica son deleciones intersticiales, la mitad de ellas
   submegabase, que suelen ser sobrevivibles salvo que toquen algo esencial. La sospecha del eje 4
   —que `q` ajustada absorbe un mecanismo ausente— deja de ser sospecha: **`q` está haciendo, sobre
   deleciones pequeñas, el trabajo letal de unas aberraciones que el modelo apenas forma.**

Esto **no invalida ningún resultado de supervivencia** de `resultados_I125_nanoparticulas.md`: `q` se
calibró contra el SF y lo reproduce, y la comparación entre escenarios a dosis igualada no depende de
cómo se llame la lesión. Lo que invalida es la *interpretación mecanicista* de `q`, y con ella
cualquier intento de transferir su valor a otra dosis, otra tasa de dosis u otra línea celular.

**Verificación de que el contador no altera la física.** No consume números aleatorios: sólo lee
`ChromosomeID`. Comprobado además de forma empírica contra el código anterior, ejecutando 6 células
con semillas idénticas desde un árbol de trabajo en el commit previo: los dos
`chronorepair_stats_summary.txt` son **idénticos línea a línea** salvo el bloque nuevo y el nombre del
fichero de configuración — misma supervivencia, mismas divisiones, mismas causas de muerte. Nueve
pruebas unitarias cubren además la clasificación, incluido el caso `cromosoma 0 contra cromosoma 0`
(que un chequeo por falsedad en lugar de por `None` daría mal) y los tres casos sin `ChromosomeID`,
que se cuentan aparte en vez de pasar por intracromosómicos.

Lo más cercano que existe a citogenética de I-125 es Schmitz et al., que marcaron linfocitos humanos
con ¹²⁵I-UdR durante 18 h y puntuaron **aberraciones de cromátida**, no dicéntricos [artículo,
[10.1016/j.mrgentox.2015.08.007](https://doi.org/10.1016/j.mrgentox.2015.08.007)]. No sirve de
objetivo por tres razones: el yodo está incorporado **en el ADN** y no fuera del núcleo como nuestras
nanopartículas, el punto final es otro, y **el artículo tiene una corrección publicada**
(Mutat Res Genet Toxicol Environ Mutagen 2016;800-801:46,
[10.1016/j.mrgentox.2016.03.003](https://doi.org/10.1016/j.mrgentox.2016.03.003)) que no he leído,
con lo que sus cifras —~0,26 DSB por desintegración, ~0,2 aberraciones de cromátida por
desintegración— quedan aquí como **[no verificado]**. Se cita porque es el vecino más próximo, no
porque se pueda usar.

### P1 — Renombrar o implementar de verdad el modo `'subdiffusion'` (coste: bajo; valor: higiénico) — **HECHO (2026-12-24), por la vía del renombrado**

El nombre prometía un modelo que no estaba (`processes.py:196-209`). O se implementa el CTRW
—tiempos de espera exponenciales y saltos gaussianos, que es literalmente lo que hace DaMaRiS y lo
que su artículo de 2018 describe en dos frases—, o el modo se documenta como «difusión libre con
extremos fijados». Lo primero son unas pocas decenas de líneas; lo segundo, una línea de comentario.
Lo que no debe quedar es la promesa incumplida. Va aquí arriba porque es barato y porque el resto de
la lista habla de σ y de proximidad, y conviene que la movilidad diga lo que es antes de tocar nada
de eso.

**Resuelto por la segunda vía**, la de decir lo que es, no implementando el CTRW. El modo se llama
ahora **`'free_fixedends'`**: difusión browniana idéntica a `'free'`, de la que sólo se diferencia en
que un extremo ya fijado en un complejo de reparación (`IsFixed`) se queda quieto. El `docstring` de
`Diffusion` lo dice y advierte de que la subdifusión real —un CTRW con tiempos de espera, como el de
DaMaRiS— sería un **tercer** modelo, no el renombrado de éste.

`'subdiffusion'` **sigue aceptándose** como alias en desuso, con `DeprecationWarning`, para no
estrechar la generalidad del paquete: cualquier script que ya lo use sigue funcionando y recibe
exactamente el mismo modelo. Igual con el método `ActivateSubdiffusion`. El nombre nuevo se propagó
al validador de `experiment_config.py`, al comentario del INI y a la demo `e3`.

De paso, un defecto latente que estaba al lado: el constructor usaba dos `if` sin `else`, así que un
nombre desconocido dejaba `self.model` sin asignar y el fallo salía mucho después, como
`AttributeError` dentro de `Diffuse`, en otra línea y otro paso de tiempo. Ahora es un `ValueError`
inmediato que enumera los nombres válidos.

Seis pruebas unitarias cubren el alias, el aviso, la identidad de los dos nombres con la misma
semilla, que `'free'` **no** congela el extremo fijado —la única diferencia entre los dos modelos— y
el error del nombre desconocido. Y la configuración de producción, que usa `'free'`, reproduce sus
800 células exactamente.

### P2 — Emparejamiento proporcional en vez de codicioso (coste: medio; valor: prerrequisito) — **IMPLEMENTADO (2026-12-27) como modo, apagado por defecto**

Sustituir la heurística de «la pareja libre más probable» por el muestreo proporcional al kernel de
`pickRepair` (`misrepaircalculator.py:90-97`). Son unas quince líneas en `RepairStandard` y elimina
el sesgo sistemático a favor de la unión correcta.

Coste: **obliga a recalibrar `q`** y no es bit-idéntico, así que exige bandera de modo. Valor: hace
que σ signifique lo que dice significar — y, sobre todo, **es la condición para que los números de
P3 y P4 sean transferibles**. Sin esto, importar el 1,46 % de MEDRAS es meter una constante ajustada
en un emparejamiento distinto del que la produjo.

**Medido (2026-12-27, `standard`, 800 células, `q` sin tocar).** Malas reuniones de 8,03 a 9,31 por
célula, pero **f se queda en 0,087 frente a 0,090** y los dicéntricos apenas pasan de 0,18 a 0,20.
Es decir, **P2 no es un arreglo para el déficit de intercambios**, y era predecible del kernel antes
de correrlo: a σ = 0,25 µm el peso vale 1 para la pareja correcta, ~0,49 para un vecino a 300 nm y
~e⁻³² para un extremo a 2 µm, de modo que el muestreo proporcional redistribuye hacia los vecinos
próximos, que la geometría nuclear pone en el mismo cromosoma. Su valor es el que dice este
apartado —que σ signifique lo que dice y que las constantes de MEDRAS se usen en su propia
máquina—, no el rendimiento citogenético. Con P3 encima, `q` pasa de 9,0 a 12,5 de M_half y la SF
vuelve a 0,5463 ± 0,0578.

### P3 — Fallo de unión de roturas aisladas, al modo de MEDRAS (coste: bajo; valor: muy alto) — **IMPLEMENTADO (2026-12-27), apagado por defecto**

Un solo parámetro nuevo, con valor por defecto 0 (comportamiento actual exacto): cuando una unión es
*correcta* (mismo `DSBid`), con probabilidad `p_fail` se reclasifica como mala reunión. MEDRAS usa
1 − 0,98537 ≈ 1,46 % (`misrepaircalculator.py:54`), con 13,48 % de esos eventos intercromosómicos.
Tres razones: (i) añade la única ruta de letalidad que no depende de que dos DSB coincidan en el
espacio, que es la que importa a 0,15 Gy/h; (ii) rompe la degeneración de `q`, porque con dos
mecanismos de mala reunión —uno proporcional a la densidad local y otro al número total de roturas—
el SF deja de depender de un solo número; (iii) su valor **no habría que ajustarlo**, viene calibrado
de MEDRAS contra rendimientos de aberraciones. Riesgo, ya dicho: ese 1,46 % está calibrado dentro de
la cinética de MEDRAS, de ahí que P2 vaya antes.

**Medido (2026-12-27, `standard`, 800 células, `q` sin tocar).** 1,83 fallos por célula sobre ~134
uniones correctas, un 18,6 % de todas las malas reuniones. Intercromosómicas de 0,72 a 1,00 por
célula y **dicéntricos implícitos de 0,18 a 0,31**, con la banda publicada en 0,35-0,70. Las malas
reuniones binarias no se mueven (8,01 contra 8,03), así que el mecanismo no perturba el que ya
había. SF de 0,5550 a 0,5112 ± 0,0552, menos de 1 σ: el dato de control sigue siendo compatible sin
reajustar `q`. **Cubre en torno a la mitad del déficit, no el déficit entero**, que es lo que daba
la aritmética antes de escribir el código (~1,9 fallos por célula) y corrige la afirmación de más
arriba de que el déficit «es justo del tamaño que ese mecanismo tendría que cubrir».

### P3b — Reasignación cromosómica del fallo que `foci_cycle` ya declara (coste: muy bajo; valor: alto) — **IMPLEMENTADO (2026-12-27), apagado por defecto**

No es P3 aplicado a `foci_cycle`, y la distinción importa. Ese modelo **ya sortea el fallo**:
`RepairThroughCycle` lo hace por foco con `pMisrepair * complexity/2` sin mirar qué extremos lo
formaron, así que 61 de 68 eventos instrumentados llevan el mismo `DSBid` — la pareja correcta
marcada como fallida. Encenderle P3 encima sería sortear dos veces la misma física, con dos
parámetros gobernando el mismo proceso.

Lo que le falta es la otra mitad del mecanismo de MEDRAS: un fallo de unión **relocaliza los
extremos**, y el sitio nuevo cae en otro cromosoma con probabilidad `interChromRate` = 13,48 %. Sin
eso, los dos extremos siguen estando en el mismo cromosoma por construcción, que es exactamente por
qué su f medida era **0,000 exacto** (0 de 1336 malas reuniones sobre 800 células). Ese cero era
contabilidad, no biología.

`dsbparams['reassignChromosomeOnFailure']` (INI `[repair] reassign_chromosome_on_failure`), por
defecto `false`. `RunManager._RegisterDeclaredFailure` sortea la reasignación y la cuenta aparte, en
`nDeclaredFailureMisrepair` y `nDeclaredFailureInterChromosome`.

Tres propiedades que lo hacen barato de aceptar: **no añade malas reuniones** (el evento ya estaba
contado, es un subconjunto de `misrepair_total`, no una suma), **no toca la letalidad** (ya estaba
pesado por el mismo recuento) y **no toca la cinética** (los extremos ya eran `MISREPAIRED` y
`UpdateDamageMaps` los limpia igual). Solo cambia de columna el evento, así que **`q` no hay que
recalibrarlo**, a diferencia de P2 y P3. El sorteo sí avanza la cadena aleatoria, de modo que una
corrida con la opción encendida no es idéntica bit a bit; cualquier movimiento en la SF es ruido de
cadena, no mecanismo.

Avisos nuevos, por lo mismo que motivó esto: `DSBRepairModel.SetParameters` emite un
`RuntimeWarning` cuando se pide `pairing_mode = proportional` a un modelo que no sea `standard`
(los de focos emparejan con su propio bucle codicioso y la corrida se comporta como `greedy`), y
cuando se pide `reassign_chromosome_on_failure` a un modelo que no sea `foci_cycle` (los otros dos
devuelven `None` en `misrepaired` y no tienen fallo declarado que reasignar).

### P4 — Tomar prestado `analyzeAberrations` entero (coste: medio-alto; valor: el mayor)

`Medras-MC` es BSD simplificada y Python puro, y `analyzeAberrations.py` es autocontenido: recibe una
lista de uniones con (cromosoma, posición genética, lado del centrómero) y devuelve dicéntricos,
anillos, fragmentos acéntricos y viabilidad. El criterio de letalidad pasaría de «`q` por mala
reunión» a «¿hay un multicéntrico, un anillo o un fragmento excedente?»
(`analyzeAberrations.py:361-365`).

**MATIZ (2026-12-27), porque lo que seguía era demasiado fuerte.** Decir «de un parámetro ajustado a
cero parámetros ajustados» no se sostiene: el criterio se apoya en `largeMisrepThreshold`, el tamaño
a partir del cual una deleción cuenta como aberración, que es un global del módulo con valor 3 Mbp
(`analyzeAberrations.py:39`), y ése **actúa exactamente como `q`**. Medido sobre nuestro espectro de
separaciones genómicas, mover ese umbral barre la SF predicha entre 0,001 (cualquier deleción),
~0,37 (3 Mbp, el valor de MEDRAS), ~0,45 (10 Mbp) y ~0,77 (solo dicéntricos). Lo honesto es que P4
**cambia un parámetro ajustado por nosotros por dos importados** —ese umbral y el centrómero a mitad
de cromosoma—, y que su valor real no está en ahorrar perillas sino en que la letalidad pase a
depender de la **composición** de aberraciones, que es medible aparte de la supervivencia.
Sugerencia: como **modo alternativo** de catástrofe mitótica
(`mitoticCatastropheMode = 'aberrations'`), nunca como sustitución.

**Nuestros ficheros SDD ya traen todo lo que hace falta** [código, verificado el 2026-12-24 sobre
`.../med0-cell0/cell63/run49/DNADamage_sdd.txt`]. La cabecera lleva
`Chromosome sizes, 46, <46 tamaños en Mbp>`, que es exactamente el `header['Chromosomes']` que MEDRAS
espera; `Data entries` declara presentes los campos 1 a 7, de modo que cada fila trae el ID de
cromosoma de cuatro enteros —con números de cromosoma **reales y variados**, comprobado: 1, 2, 3, 5,
6, 7, 9, 12, 13, 16, 17, 18, 20, 22, 30, 35, 38, 39, 42…— y la posición cromosómica **ya como
fracción** (p. ej. `0,744749939879`). No haría falta volver a correr TOPAS.

**CORRECCIÓN (2026-12-27).** Lo que decía aquí antes —«el parser no conserva los tamaños de
cromosoma de la cabecera»— **es falso**: `DamageToDNA.Chromosomesizes` existe y se usa
(`damage.py:110, 626, 711`). Y hace aún menos falta propagar una fracción nueva, porque
`BeTrack.BasePairID` ya es el índice absoluto de pares de bases (`running.py:265`), así que la
fracción y la posición en Mbp son derivables dividiendo por el tamaño. Lo único que falta es llevar
`Chromosomesizes` hasta `RunManager`, y dar una posición a los eventos de fallo de unión (P3, P3b),
que hoy solo llevan un booleano «otro cromosoma» sin posición. Ver `docs/plan_p4_aberraciones.md`.

### Qué pasaría entonces con `q`, y cómo se calibraría el modelo

La pregunta obvia si se implementa todo lo anterior. Respuesta corta: **`q` no desaparece, se
traslada aguas arriba** — y eso es precisamente lo que la hace valiosa.

Sólo P4 la elimina como parámetro *de letalidad*. El **rendimiento** de malas reuniones sigue
teniendo parámetros, de modo que el grado de libertad migra a **σ** y, con P3, a `p_fail`. Y ahí está
el punto: *derivado del código de ambos*, MEDRAS usa σ = 0,04187 × media geométrica del volumen de
scoring declarado en la cabecera SDD (`medrasrepair.py:46`, `medrasparser.py:160`,
`sddparser.py:66-69`), lo que con nuestro volumen de scoring (esfera 4,65 µm, verificado en la
cabecera) da **σ = 0,195 µm**, frente a los **0,25 µm** de nuestro `standard` (`models.py:180`). Un
28 % de diferencia entre dos modelos que nunca se han hablado, haciendo el mismo trabajo. Cambiar `q`
por σ es cambiar un parámetro sólo nuestro, atado a un punto, por uno compartido con un modelo
ajustado contra ~200 medidas y restringido además por datos de separación entre DSB.

**El premio es que el dato deja de ser ajuste.** Con σ tomada del escalado de MEDRAS y `p_fail`
importada verbatim, la cadena de letalidad se queda sin un solo parámetro ajustado por nosotros, y
SF = 0,56 pasa de reproducirse por construcción a ser **una predicción de un número**. Sería la
primera vez que ese dato es evidencia. El protocolo de «calibración», entonces, consiste en no
calibrar:

1. No ajustar nada contra el SF.
2. σ: el escalado de MEDRAS (0,195 µm) y el valor actual (0,25 µm) como análisis de sensibilidad, no
   como ajuste; se reportan los dos.
3. `p_fail`, `interChromRate` y `largeDelRate`: importados verbatim y citados.
4. Correr y **reportar la desviación** respecto de 0,56. Si cae a pocas σ, hay evidencia por primera
   vez. Si no cae, se ha aprendido algo estructural, y la respuesta correcta **no** es reintroducir
   una perilla.

Tres salvedades que hay que escribir al lado del resultado, no en una nota al pie:

- **Calibración prestada no es calibración cero.** El 1,46 % y el 13,48 % se optimizaron dentro del
  emparejamiento proporcional en tiempo continuo de MEDRAS, con sus tasas y su σ. De ahí el orden
  P2 → P3 → P4.
- **El centrómero.** `centricCount(..., pos=0.5)` (`analyzeAberrations.py:87`) lo sitúa en la mitad
  de cada cromosoma. Contar dicéntricos depende de eso. Es un parámetro débil, pero no es ninguno.
- **Los ~13 grados de libertad del ciclo siguen ahí**: duplicación, fracciones de estadio, los seis
  umbrales de DSB, las ventanas de integración. El modelo no se vuelve libre de parámetros; se vuelve
  libre de parámetros **de letalidad**.

Y el beneficio real no es ahorrar una perilla, es **ganar observables**: dicéntricos por célula y por
Gy, fracción intercromosómica de las malas reuniones, razón dicéntricos/aberraciones totales. El
modelo pasaría de un dato a varios endpoints independientes y abundantemente publicados. Eso, y no el
recuento de parámetros, es lo que rompe la degeneración descrita en el eje 9.

**`q` se queda de todos modos**, como modo por defecto. MEDRAS aborta si el SDD no trae IDs de
cromosoma (`medrasrepair.py`, «No chromosome IDs found in data file, aborting!»), y el paquete tiene
que seguir admitiendo experimentos distintos del nuestro: `per_misrejoin` intacto por defecto y
`'aberrations'` opcional. La regla de no estrechar la generalidad lo impone, y aquí coincide con lo
prudente.

### P5 — Separar la unión física del aclarado del foco (coste: bajo; valor: bajo para nosotros)

MEDRAS añade al tiempo de unión un tiempo de aclarado con tres tasas según la vía
(`misrepaircalculator.py:103-141`), lo que permite comparar la misma corrida con PFGE o con γH2AX.
`foci_cycle` ya tiene `mu_resolve`, así que para nosotros se trataría de **sacar la curva de focos
resueltos** además de la de DSB. Valor bajo para el endpoint clonogénico, alto si alguna vez hubiera
datos de focos de esta línea con los que validar.

### Lo que NO conviene tomar prestado

- **Graduar más la complejidad.** DaMaRiS midió que en su modelo la complejidad no afecta a la mala
  reunión [artículo, 2018], y en nuestros datos el espectro de complejidad es indistinguible entre
  escenarios. Esfuerzo con techo bajo.
- **La máquina de estados de proteínas de DaMaRiS.** Resuelve segundos; nuestra rejilla empieza en 1 h
  y nuestro fenómeno dura 13 días. Sería detalle invisible.
- **El modelo analítico de MEDRAS** (`analyticRepair`, `misrepaircalculator.py:358-376`): el propio
  comentario del código dice que sólo vale para rayos X.

---

## Limitaciones de esta comparación, y lo no verificado

Lo que **no** he comprobado, y por tanto no debe leerse como verificado:

- **No he ejecutado nada** de MEDRAS ni de DaMaRiS, por instrucción expresa. Todas las afirmaciones
  sobre su comportamiento son lectura de código o lectura de artículo, nunca medida. En particular, mi
  afirmación de que el emparejamiento codicioso sesga a favor de la unión correcta frente al muestreo
  proporcional es un **razonamiento sobre el código, no una medida**: sería comprobable en una tarde
  instrumentando `RepairStandard`, y debería comprobarse antes de citarla como resultado.
- **No he leído los dos repositorios enteros.** De MEDRAS he leído a fondo `misrepaircalculator.py`,
  `medrasparser.py`, el readme y las partes de `medrasrepair.py` y `analyzeAberrations.py` relevantes
  a los ejes; no he leído `damagegenerator/` (su generador propio de daño, que no usamos) ni
  `plotAberrations.py`. De DaMaRiS he leído los ficheros de parámetros de los ejemplos, `DrCheckBreaks`,
  partes de `DrDSBGun`, `DrReaderSDD`, `DrUtils` y las cabeceras de los módulos de movimiento y
  reacción; **no he leído la implementación del CTRW ni la del modelo de reacción de Smoluchowski**,
  así que mi descripción de su movilidad se apoya en los comentarios del `motion.txt` y en el artículo
  de 2018.
- **No he contado los parámetros libres de DaMaRiS.** Hay 24 constantes de tiempo en `pathwayHR.txt`,
  pero cuántas están fijadas por una medida y cuántas son libres es algo que no he verificado.
  La comparación de carga de calibración, por tanto, es sólida entre MEDRAS y nosotros, y **parcial**
  frente a DaMaRiS.
- **Del artículo de 2020 sólo he leído el resumen**, no el texto completo, porque no está en PubMed
  Central. Lo que digo de él —ajuste secuencial mecanismo a mecanismo, papel crucial de la movilidad
  supuesta— está en su resumen.
- **De MEDRAS 2017 sólo he leído el resumen** (los R² y el número de experimentos). De MEDRAS 2016 he
  leído el texto completo.
- **Los dos lados ya están y con estadística suficiente (2026-12-24).** `f = 0,0897 ± 0,0037` sale
  de 800 células y ~6 400 malas reuniones con `standard`, y el cero de `foci_cycle` de 1 336. Lo que
  sigue sin medirse es el efecto de P3 sobre esas cifras, que es la predicción que haría falsable la
  propuesta: añadir el fallo de unión aislada debería llevar los dicéntricos a la banda publicada
  **sin tocar `q`**, y eso no está comprobado.
- **El objetivo de 0,35-0,70 es de linfocitos humanos normales**, no de una línea aneuploide, y los
  dicéntricos se puntúan en la primera mitosis mientras que nuestro recuento es acumulado sobre toda
  la corrida. La comparación es de orden de magnitud entre tipos celulares distintos, no una
  igualdad, y el factor 2-4 hay que leerlo con ese margen encima.
- **Las dos cifras protraídas son aritmética mía, no valores publicados.** El 0,35–0,46 es αD con los
  coeficientes de Vinnikov y Maznyk; el 0,46–0,68 añade el factor de Lea-Catcheside con los tiempos
  de reunión de Liniecki et al. Ninguno de los dos artículos publica un rendimiento a 3,55 Gy en 24 h:
  **no he encontrado un dato experimental en esas condiciones exactas**, y por eso doy dos
  acotaciones en lugar de un número.
- **No he verificado los coeficientes contra las tablas originales de los artículos**, sólo contra
  sus resúmenes, que es donde constan los rangos de α y β que cito.
- **La σ de MEDRAS equivalente a nuestro núcleo (0,195 µm) es aritmética mía**, no un valor que
  MEDRAS publique: sale de aplicar su escalado (`medrasrepair.py:46` × media geométrica del volumen
  de scoring, `medrasparser.py:160` con el troceado de `sddparser.py:66-69`) a la esfera de 4,65 µm
  declarada en la cabecera de nuestros SDD. Lo mismo vale para el desplazamiento de 0,24 µm del
  eje 4: es √(D·T) con las constantes del código, no una medida de una corrida.
- **No he comprobado los valores numéricos de los artículos contra las tablas originales**: las cifras
  de φ y ψ del modelo de muerte de MEDRAS 2016 están en su Tabla 1, que no he extraído; por eso cito
  las *formas funcionales* y no los valores.
- **No hay figuras nuevas en este documento.** La comparación es estructural y bibliográfica, y
  cualquier figura comparativa (por ejemplo, parámetros libres frente a medidas que los restringen)
  exigiría cifras de DaMaRiS que, como acabo de decir, no he verificado. Preferí no dibujar lo que no
  puedo citar.
- **No he verificado si existen versiones más recientes de ninguno de los dos códigos** fuera de los
  repositorios indicados, ni si MEDRAS tiene publicado en otro lugar el módulo de supervivencia que
  falta en `Medras-MC`. El artículo de 2021 en Frontiers in Oncology, que el readme cita para
  intrinsic radiosensitivity, RBE y tasa de dosis, **no lo he leído** y podría contener justamente
  el tratamiento de tasa de dosis que más nos interesa [no verificado].

Un sesgo que conviene declarar: la comparación se hizo leyendo primero nuestra propia documentación,
que es inusualmente franca sobre sus defectos. Los otros dos modelos se han juzgado por su código y
sus artículos, no por una lista equivalente de defectos conocidos escrita por sus autores. **Eso
favorece artificialmente a MEDRAS y a DaMaRiS**: de ellos sólo se ven los defectos que un lector
externo detecta en unas horas, y de nosotros se ven todos los que meses de instrumentación han sacado
a la luz. Dos de los hallazgos de esta comparación —que el código de MEDRAS no implementa las rutas
de muerte de su artículo, y que DaMaRiS ignora por defecto los tiempos del SDD— son precisamente de
ese tipo, y sugieren que la lista completa de los suyos sería también más larga de lo que aquí
aparece.

---

## Bibliografía

DOIs resueltos vía doi.org y PubMed; las correspondencias se comprobaron una a una, no se dieron por
supuestas. Los artículos de MEDRAS 2016 y DaMaRiS 2018 se consultaron en texto completo a través de
PubMed Central; los demás, por resumen y metadatos de PubMed.

**MEDRAS**

1. McMahon SJ, Schuemann J, Paganetti H, Prise KM. *Mechanistic Modelling of DNA Repair and Cellular
   Survival Following Radiation-Induced DNA Damage.* Scientific Reports 2016;6:33290.
   [10.1038/srep33290](https://doi.org/10.1038/srep33290) · PMID 27624453 · PMC5022028
2. McMahon SJ, McNamara AL, Schuemann J, Paganetti H, Prise KM. *A general mechanistic model enables
   predictions of the biological effectiveness of different qualities of radiation.* Scientific
   Reports 2017;7:10790. [10.1038/s41598-017-10820-1](https://doi.org/10.1038/s41598-017-10820-1) ·
   PMID 28883414 · PMC5589818
3. Código: `Medras-MC`, <https://github.com/sjmcmahon/Medras-MC>, commit `0e51be7` (2025-12-02).
   Licencia BSD simplificada. El readme cita además McMahon & Prise, *Frontiers in Oncology*
   2021;11:689112, [10.3389/fonc.2021.689112](https://doi.org/10.3389/fonc.2021.689112) (no leído).

**DaMaRiS**

4. Henthorn NT, Warmenhoven JW, Sotiropoulos M, Mackay RI, Kirkby NF, Kirkby KJ, Merchant MJ.
   *In Silico Non-Homologous End Joining Following Ion Induced DNA Double Strand Breaks Predicts That
   Repair Fidelity Depends on Break Density.* Scientific Reports 2018;8:2654.
   [10.1038/s41598-018-21111-8](https://doi.org/10.1038/s41598-018-21111-8) · PMID 29422642 ·
   PMC5805743
5. Ingram SP, Warmenhoven JW, Henthorn NT, Smith EAK, Chadwick AL, Burnet NG, Mackay RI, Kirkby NF,
   Kirkby KJ, Merchant MJ. *Mechanistic modelling supports entwined rather than exclusively
   competitive DNA double-strand break repair pathway.* Scientific Reports 2019;9:6359.
   [10.1038/s41598-019-42901-8](https://doi.org/10.1038/s41598-019-42901-8) · PMID 31015540 ·
   PMC6478946
6. Warmenhoven JW, Henthorn NT, Ingram SP, Chadwick AL, Sotiropoulos M, Korabel N, Fedotov S,
   Mackay RI, Kirkby KJ, Merchant MJ. *Insights into the non-homologous end joining pathway and
   double strand break end mobility provided by mechanistic in silico modelling.* DNA Repair
   2020;85:102743. [10.1016/j.dnarep.2019.102743](https://doi.org/10.1016/j.dnarep.2019.102743) ·
   PMID 31759308
7. Código: `damaris_topas-nbio`,
   <https://gitlab.com/PRECISE-RT/releases/damaris_topas-nbio>, commit `cefdda7` (2021-06-25).
   Extensión de TOPAS-nBio, bajo la licencia de éstas.

**Formato de intercambio**

8. Schuemann J, McNamara AL, Warmenhoven JW, et al. (55 autores). *A new Standard DNA Damage (SDD)
   data format.* Radiation Research 2019;191(1):76. [10.1667/RR15209.1](https://doi.org/10.1667/RR15209.1)
   · PMID 30407901 · PMC6407706. Citado aquí por ser el formato común a los tres modelos; **no leído
   para este trabajo**.

**Rendimientos citogenéticos, para la prueba de paso de P0** (búsqueda del 2026-12-24 vía PubMed)

9. Vinnikov VA, Maznyk NA. *Cytogenetic dose-response in vitro for biological dosimetry after
   exposure to high doses of gamma-rays.* Radiat Prot Dosimetry 2013;154(2):186-97.
   [10.1093/rpd/ncs200](https://doi.org/10.1093/rpd/ncs200) · PMID 22923248. Coeficientes LQ para
   dicéntricos+anillos con γ de Co-60: α = 0,098–0,129 célula⁻¹Gy⁻¹, β = 0,039–0,034 célula⁻¹Gy⁻².
10. Vinnikov VA. *Effect of changing the radiation dose range on the in vitro cytogenetic dose
    response to gamma-rays.* Int J Radiat Biol 2024;100(6):875-889.
    [10.1080/09553002.2024.2338511](https://doi.org/10.1080/09553002.2024.2338511) · PMID 38647504.
    Recopilación de 108 fuentes; el LQ vale hasta ~5 Gy, satura por encima.
11. Liniecki J, Bajerska A, Wyszyńska K, Cisowska B. *Gamma-radiation-induced chromosomal aberrations
    in human lymphocytes: dose-rate effects in stimulated and non-stimulated cells.* Mutat Res
    1977;43(2):291-304. [10.1016/0027-5107(77)90012-4](https://doi.org/10.1016/0027-5107(77)90012-4)
    · PMID 865497. Irradiación crónica **a lo largo de 24 h**; tiempos de reunión ~3 h (no
    estimulados) y ~10 h (PHA).
12. Loucas BD, Eberle R, Bailey SM, Cornforth MN. *Influence of dose rate on the induction of simple
    and complex chromosome exchanges by gamma rays.* Radiat Res 2004;162(4):339-49.
    [10.1667/rr3245](https://doi.org/10.1667/rr3245) · PMID 15447049. Reducción grande del
    rendimiento por protracción (1,10 Gy/min frente a 0,08 cGy/min) y razón translocaciones
    simples/dicéntricos simples próxima a la unidad en agudo, por mFISH de 24 colores.
13. Schmitz S, Oskamp D, Pomplun E, Kriehuber R. *Chromosome aberrations induced by the Auger
    electron emitter ¹²⁵I.* Mutat Res Genet Toxicol Environ Mutagen 2015;793:64-70.
    [10.1016/j.mrgentox.2015.08.007](https://doi.org/10.1016/j.mrgentox.2015.08.007) · PMID 26520374.
    **Con corrección publicada** en Mutat Res Genet Toxicol Environ Mutagen 2016;800-801:46,
    [10.1016/j.mrgentox.2016.03.003](https://doi.org/10.1016/j.mrgentox.2016.03.003), no leída: sus
    cifras quedan como no verificadas.
14. OIEA. *Cytogenetic Dosimetry: Applications in Preparedness for and Response to Radiation
    Emergencies* (EPR-Biodosimetry), Viena 2011, y *Cytogenetic Analysis for Radiation Dose
    Assessment*, Technical Reports Series 405, Viena 2001. Citados por el marco LQ y por la
    importancia del término lineal en exposiciones protraídas; consultados **a través del material
    docente BIODOSE-21 de la propia OIEA**, no en los informes originales.

**Nuestro modelo**

15. `../CLAUDE.md` — descripción autorizada de la implementación, defectos conocidos y parámetros
    inertes.
16. [`modelo_destino_celular.md`](modelo_destino_celular.md) — modelo de destino celular, sus
    problemas abiertos y los valores de literatura con referencias.
17. [`resultados_I125_nanoparticulas.md`](resultados_I125_nanoparticulas.md) — resultados y la
    evidencia que los respalda.
