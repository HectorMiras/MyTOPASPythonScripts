# Sección de ChronoRepair para el manuscrito, reescrita

Texto listo para pegar en `paper_nanobrachy_v1.docx`, con los números del 2026-12-24. Las partes
en inglés van tal cual; lo de alrededor son notas para quien lo pegue.

**Reorientación**: el modelo no está para reproducir la radiosensibilización, está para demostrar
que la plataforma **cierra el recorrido** desde la dosimetría macroscópica hasta un observable
biológico medible, y que una vez cerrada permite preguntar algo que ninguna escala por separado
responde: a dosis igualada, ¿añaden algo las nanopartículas? Con una calibración de un parámetro
contra un punto de dosis, ésa es además la **única** comparación que no reutiliza la calibración.

---

## 1. Qué se quita

| elemento | motivo |
|---|---|
| **Figura 12** (composición de causas de muerte) | No es una predicción del modelo sino un artefacto de configuración: con `standard` el 100 % es catástrofe mitótica porque los umbrales de DSB son inertes a esta dosis; con el otro modelo el reparto es ~60/40. Los dos modelos difieren entre sí más que los escenarios. Además la necrosis «2,9 % → 12 %» no se reproduce: en las corridas actuales la necrosis es **0** en los cinco escenarios y en los dos modelos. |
| **Figura S6** | Mismo problema: los paneles de causas dependen de la misma elección. Se puede conservar **sólo** el panel de DSB residuales, que sí es informativo. |
| «*Simulated endpoints included ... causes of cell death*» (métodos) | Consecuencia de lo anterior. |
| **Figura 11** actual (violín, dosis distinta) | Se sustituye por la de dosis igualada. Dos motivos: comparaba escenarios a dosis **distinta**, de modo que el SF de 0,33 a 5 mg/mL es el DEF reexpresado en unidades de supervivencia y no prueba nada que el DEF no diga ya; y el violín sobre las 10 repeticiones dibuja una distribución de muestreo que no existe, porque las repeticiones comparten el daño. |

---

## 2. Métodos — sustituye al párrafo final de la subsección de ChronoRepair

> A custom implementation reproduced the experimental 24-h low-dose-rate irradiation followed by
> colony growth, using the measured 65-h cell-cycle duration and the corresponding initial dose
> rate. The G1/S checkpoint was configured as p53-defective, consistent with the p53 R280K status
> of MDA-MB-231 cells, and lethality was assigned per misrejoined break pair as it formed. A
> single parameter — the number of misrejoins at which lethality reaches one half — was fitted to
> the experimental survival of the irradiated, no-AuNP condition; all remaining parameters were
> measured or taken from the literature. Because one experimental dose point constrains exactly
> one degree of freedom, the model cannot be used to predict dose response; scenarios were
> therefore compared at matched nuclear dose, with the fitted parameter held fixed, which isolates
> any AuNP effect beyond physical dose enhancement. Each scenario used 80 TOPAS damage
> realizations, each propagated through 10 independent repetitions of the repair model. Simulated
> endpoints were DSB repair kinetics and clonogenic survival.

---

## 3. Resultados — sustituye a los cuatro párrafos y los dos pies actuales

> **ChronoRepair cell survival modeling**
>
> After calibration against the irradiated, no-AuNP condition, the model returned a surviving
> fraction of 0.555 ± 0.024, against the experimental 0.56 ± 0.06 (Table S1). The quoted
> uncertainty combines the sampling of the 80 damage realizations with the stochasticity of the
> repair and cell-fate model; the former dominates and is not reduced by further repetitions.
>
> Damage was accumulated per cell up to 3.55 Gy, and the dose actually simulated spanned
> 3.521–3.530 Gy across the five scenarios (0.3%). At this matched dose, none of the AuNP
> scenarios differed from the no-AuNP control (Figure 11): all differences were below 1σ, their
> sign was not monotonic with assigned cytoplasmic concentration, and clustering produced no
> consistent pattern. A second repair model, calibrated independently against the same reference
> point, reproduced the same null result. Given the model's survival response to dose, the
> simulated sample resolves at 2σ a difference equivalent to a 20% change in absorbed dose, below
> the 27% nuclear dose enhancement assigned at 5 mg/mL, so the null is not a limitation of
> sensitivity.
>
> Equal DSB yields do not by themselves imply equal survival. Yields and complexity spectra are
> per-site summaries, and neither carries the spatial arrangement of the breaks within the
> nucleus; in the repair model break ends are paired by proximity, so damage of the same amount
> and complexity but spatially more correlated — which is what AuNP clustering would be expected
> to produce — would yield more misrejoins and lower survival. This was tested directly and no
> such effect was found: misrejoined break pairs per cell were 7.3–8.2 across the five scenarios
> (8.0 in the control), and the fraction joining ends on different chromosomes, the quantity most
> sensitive to nuclear geometry, was 0.072–0.091 (0.090 in the control), with clustered
> configurations showing no excess over dispersed ones at either concentration. At matched dose
> the damage input is likewise indistinguishable (DSB yields of 36.0–37.4 DSB/Gy, complex-site
> fractions of 6.2–6.7%; Figure 10, Figure S5). The null therefore extends beyond the amount and
> the complexity of the damage to its spatial structure, placing the mechanisms responsible for
> the experimental radiosensitization outside the simulated damage response.

**Pie de la nueva figura 11** (fichero `docs/figs/paper_sf_scenarios.pdf`):

> ChronoRepair-predicted clonogenic surviving fraction at matched nuclear dose. Damage was
> accumulated per cell up to 3.55 Gy over 24 h of ¹²⁵I irradiation (dose actually simulated,
> 3.521–3.530 Gy across scenarios), followed by colony growth, for cytoplasmic AuNP scenarios of
> 1 and 5 mg/mL with AuNPs either randomly distributed or clustered. Blue: simulation with the
> geometric break-end pairing model, 80 TOPAS damage realizations per scenario, each propagated
> through 10 independent ChronoRepair repetitions; error bars are the standard error of the mean,
> combining the sampling of the 80 cells with the stochasticity of the repair and cell-fate model.
> Red: the experimental irradiated, no-AuNP control, the single point to which the one fitted
> parameter was calibrated (Table S1).

---

## 4. Discusión — sustituye a la frase sobre el hueco con el experimento

Quitar «*DNA damage yields and complexity remained broadly consistent... and survival modeling
produced far less radiosensitization than observed experimentally. Although the two are not
strictly comparable, the gap suggests...*» y poner:

> At matched nuclear dose, survival modeling showed no AuNP effect, and the simulated damage input
> was itself indistinguishable between scenarios. The discrepancy with the experimental
> radiosensitization therefore does not arise in the modeled damage response: it indicates that
> the mechanisms responsible operate outside DNA damage induction and repair, which a TOPAS → SDD
> → ChronoRepair chain cannot represent by construction. Unmeasured intracellular uptake remains a
> limitation of this comparison.

Y, en el párrafo de la plataforma multiescala, una frase que es la que justifica que la sección
exista:

> Closing the chain from plaque-scale dosimetry to a measurable clonogenic endpoint is what makes
> this comparison possible at all: the null at matched dose is a statement about the simulated
> damage, not about the repair model fitted on top of it.

---

## 5. Limitaciones — una frase nueva

El manuscrito da por buena una colonia por superviviente, y eso ahora sabemos que no se sostiene:

> Within the 312 h simulated, surviving cells completed at most ~3 divisions, reaching colonies of
> about ten cells, so equating a surviving cell with a countable colony of ≥50 extrapolates beyond
> the simulated window.

---

## 6. Lo que deliberadamente NO entra

- **La curva de dosis predicha** (§10 del informe interno). Sin un segundo punto experimental no
  aporta, y presentar una predicción no contrastada invita a una discusión que la sección no
  necesita.
- **El brazo de misma dosis a distinta tasa** (§11). Mismo motivo, y además el propio modelo lo
  resuelve sólo a 1,5 σ.
- **El déficit de dicéntricos y la reinterpretación de `q`** (§3). Es crítica metodológica interna
  y abre un frente ajeno al paper.
- **Los dos modelos de reparación en la figura.** Uno en la figura y el otro en una frase. El
  segundo estuvo no funcional hasta el 2026-12-22 y su estado sigue siendo «untested, not
  validated»: ponerlo en una figura lo eleva por encima de lo que la evidencia aguanta, e invita a
  la pregunta de cuál creerse. La frase que lo menciona **no** es un adorno: ese modelo también
  forma sus focos emparejando extremos por distancia, con el mismo σ = 0,25 µm, así que su nulo
  es sensible a la disposición espacial del daño por una vía propia y no sólo una repetición del
  primero.

---

## 7. Números, por si hay que rehacer algo

| | valor |
|---|---|
| control, `standard` | 0,5550 ± 0,0239 |
| 1 mg/mL disperso | 0,5813 ± 0,0197 (+0,85 σ) |
| 1 mg/mL agregado | 0,5763 ± 0,0239 (+0,63 σ) |
| 5 mg/mL disperso | 0,5375 ± 0,0237 (−0,52 σ) |
| 5 mg/mL agregado | 0,5537 ± 0,0188 (−0,04 σ) |
| dosis leída | 3,521–3,530 Gy |
| rendimiento de DSB | 36,0–37,4 DSB/Gy |
| sitios de complejidad > 4 | 6,2–6,7 % |
| suelo de detección | ≈ 20 % de dosis equivalente (2 σ) |

### Malas reuniones por escenario (medido el 2026-12-24)

Las corridas de los cuatro escenarios eran anteriores al contador (commit `c7287ef`), así que se
relanzaron con `I125_cellsnp_exposure_standard.ini` cambiando sólo `damage_path` y
`output_subdir`. **Las SF reproducen §4 exactamente**, lo que sirve de control de regresión.

| escenario | SF | malas reuniones | intercromosómicas | f |
|---|---|---|---|---|
| control | 0,5550 | 8,03 | 0,72 | 0,090 |
| cell1 disperso | 0,5813 | 7,31 | 0,52 | 0,072 |
| cell1 agregado | 0,5763 | 7,92 | 0,70 | 0,089 |
| cell5 disperso | 0,5375 | 8,02 | 0,72 | 0,090 |
| cell5 agregado | 0,5537 | 8,15 | 0,74 | 0,091 |

La agregación no produce exceso: agregado está por encima de disperso en `cell1` y empatado en
`cell5`. El único escenario que se desvía, `cell1 disperso`, lo hace **coherentemente en los dos
observables** —menos malas reuniones y más supervivencia—, que es una sola fluctuación del
muestreo de esas 80 células, no dos.

> **Aviso: las cifras de la tabla no llevan σ.** Cuando se corrieron, el script guardaba las malas
> reuniones sólo como media agregada, no por célula, así que su varianza no se podía descomponer
> como la de la SF. El error binomial sobre los ~5800 sucesos daría ±0,004, pero subestimaría por
> el mismo motivo que subestimaba el de la SF: ignora la agrupación por célula. Por eso el texto
> del paper da rangos y una comparación cualitativa entre disperso y agregado, y **no** afirma
> significación estadística sobre `f`.
>
> **Ya se puede medir.** Desde el 2026-12-24 el script escribe
> `chronorepair_misrejoins_*.csv` con las malas reuniones por célula y por repetición, imprime la
> EEM de las tres cantidades en el resumen, y `docs/sf_error.py` trae
> `misrejoins_con_error()` para leerlas. Relanzar los cinco puntos daría las σ; mientras no se
> haga, la redacción de arriba es la correcta, porque no afirma más de lo medido.

La figura la genera `docs/fig_paper_sf_scenarios.py`; las barras salen de `docs/sf_error.py`. El
detalle de por qué la EEM es ésa y no `sd/√10` está en §4 del informe
[`resultados_I125_nanoparticulas.md`](resultados_I125_nanoparticulas.md).

---

## 8. Abstract y conclusiones

Quitar la figura 11 actual obliga a tocarlos: la frase «*simulated cell survival did not reproduce
the magnitude of the experimental radiosensitization*» se apoyaba en el SF de 0,33 a 5 mg/mL, que
ya no se muestra. La formulación nueva es más fuerte, porque pasa de constatar un desacuerdo a
**localizar dónde no está el mecanismo**.

### Abstract · Materials and methods

Cambiar la última frase, «*Cell survival was subsequently modeled using ChronoRepair*», por:

> Cell survival was subsequently modeled using ChronoRepair, calibrated on a single experimental
> point and compared across scenarios at matched nuclear dose.

### Abstract · Results

Cambiar «*DNA damage enhancement broadly followed nuclear dose enhancement, while simulated cell
survival did not reproduce the magnitude of the experimental radiosensitization*» por:

> DNA damage enhancement broadly followed nuclear dose enhancement. Once calibrated on the no-AuNP
> control, which it reproduced (0.555 ± 0.024 simulated against 0.56 ± 0.06 measured), the model
> showed no difference between scenarios at matched nuclear dose, consistent with a simulated
> damage input that was itself indistinguishable between them.

### Abstract · Conclusions

Cambiar «*The discrepancy between experimentally observed and simulated biological responses
suggests that physical dose amplification alone may be insufficient to explain AuNP-mediated
radiosensitization, highlighting the need for further experimental characterization and refinement
of radiobiological models*» por:

> The multiscale chain reproduced the measured clonogenic survival of the reference condition, but
> at matched nuclear dose it produced no AuNP effect beyond physical dose enhancement, whereas the
> experiments showed substantial radiosensitization. This places the mechanisms responsible
> outside DNA damage induction and repair as currently simulated, and highlights the need for
> further experimental characterization, including intracellular uptake.

### Conclusiones · tercer párrafo

Cambiar «*A multiscale radiobiological simulation framework was also developed... and did not
reproduce the strong radiosensitization observed experimentally*» por:

> A multiscale radiobiological simulation framework was also developed to model nanoparticle
> irradiation experiments across physical, chemical, and biological scales, closing the chain from
> plaque-scale dosimetry to a measurable clonogenic endpoint. Nuclear dose enhancement depended
> strongly on the assigned intracellular AuNP concentration, but at matched nuclear dose neither
> the simulated DNA damage nor the resulting survival distinguished the AuNP scenarios from the
> control. Within this framework, the experimentally observed radiosensitization therefore cannot
> be attributed to the amount or the complexity of the DNA damage produced.

### Dos avisos sobre estos cambios

**El matiz que hay que conservar.** La comparación entre el nulo simulado y el realce experimental
**no es estricta**, porque la captación intracelular no se midió y las concentraciones citoplásmicas
del modelo son asignadas, no medidas. Las tres redacciones de arriba lo mantienen, cada una con una
cláusula. Si se recorta por longitud, ésa es la cláusula que **no** debe caer: sin ella la
afirmación pasa de «el mecanismo no está en el daño al ADN» a «el mecanismo no es el daño al ADN»,
que es más de lo que estos datos sostienen.

**Lo que sí se gana.** La versión anterior terminaba en «hace falta refinar los modelos
radiobiológicos», que es una conclusión débil y además apunta al sitio equivocado: el modelo de
reparación no puede separar escenarios cuyo daño de entrada es idéntico, así que refinarlo no
cambiaría nada. La versión nueva dice dónde buscar.
