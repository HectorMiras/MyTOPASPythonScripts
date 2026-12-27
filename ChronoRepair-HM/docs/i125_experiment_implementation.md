# The I-125 experiment: implementation on top of ChronoDNARepair

Companion to `core_changes_for_upstream.md`, which covers the changes to the package itself. This
document describes the **driver layer**: everything that turns ChronoDNARepair into a simulation of
one specific experiment, without being part of the repair model.

---

## 1. The experiment being simulated

Clonogenic survival of MDA-MB-231 cells exposed to I-125, with and without gold nanoparticles
(AuNP), simulated end to end as **TOPAS / TOPAS-nBio -> SDD -> ChronoDNARepair -> survival**.

| Quantity | Value | Source |
|---|---|---|
| Total dose | 3.55 Gy, delivered over 24 h | experiment |
| Dose rate | exponential, I-125 half-life 59.39 d | isotope |
| Doubling time | 65 h | measured for this line |
| Nucleus radius | 4.65 um | TOPAS geometry |
| Cells per point | 80 TOPAS cells x 10 ChronoDNARepair repeats | — |
| Time grid | 1 h to 48 h, 3 h to 120 h, 12 h to 312 h | — |

Five scenarios at matched dose: a control and four AuNP conditions (two concentrations x dispersed
or clustered). The dose is capped at the same value in all of them, so what is compared is the
arrangement and complexity of the damage, not its amount.

---

## 2. The damage layout, and why a custom simulator

TOPAS writes, per scenario:

```
<damagepath>/cell<N>/run<M>/{DNADamage_sdd.txt, DNADamage.phsp}
```

`cell<N>` is an independently positioned cell in the colony geometry; `run<M>` is one TOPAS run of
that same cell. Upstream `Simulator.ReadDamage` expects numbered subdirectories directly under the
base path and walks them in random order, so it cannot keep one simulated cell's damage separate
from another's.

`ChronoDNARepair/repair/custom_simulator.py` (a local addition, not part of upstream) holds:

- **`CustomSimulator(Simulator)`** — reads the `cell<N>/run<M>` layout, so each simulated cell uses
  the runs of its own TOPAS cell. Runs with an empty SDD file are skipped.
- **`TracingRunManager(RunManager)`** — records which checkpoint settled each cell's fate, and
  with what damage in hand. It *wraps* `DoCellCycle`, reading state before and after, rather than
  reimplementing it, so there is no duplicated logic to drift out of step with the core.

### 2.1 Dose accounting, and two defects it had

- **The dose cap was overshot by one run.** `ReadDamage` read a run and then tested whether the
  accumulated dose exceeded the limit, so the last run always pushed the cell past it. The test now
  happens **before** reading, using `_get_run_dose` (last line, column 2 of the run's `.phsp`), the
  same quantity `readSDDAndDose` accumulates.
- **A shared dose rate stranded damage.** `_getTimeForDose` converts an accumulated dose into the
  time at which it was delivered, using `doseratefunctionargs`. With a single set of arguments
  derived from the group mean dose, every cell that received more than the mean reached the end of
  the irradiation before its damage was used up, and the remainder was time-stamped `1e20` and
  never entered the simulation. `maxDose` now accepts a `{cell index: limit}` dict and
  `doseratefunctionargsPerCell` a `{cell index: args}` dict, so each cell is held to a limit and a
  dose rate matched to **its own** delivered dose. The per-cell limit is scaled by each cell's dose
  so that the group mean lands on the configured cap while the relative cell-to-cell spread of
  delivered dose — one of the quantities being compared between scenarios — is preserved.

### 2.2 `RunSingleCell`

`Run()` walks every cell inside one process; the cells are independent, so `RunSingleCell` does the
work for one of them and returns plain picklable data. This is what allows the cells to be spread
over worker processes without changing anything about the simulation (one cell takes ~15 s; 80
cells x 10 repeats is over 3 h in a single process).

It returns: survival, cause and time of death, senescence, the DSB curve, the dose actually read
and the cap applied, the decision record (`decision_checkpoint`, `decision_time`, `decision_dsb`,
`decision_misrepair`), `completed_mitoses`, `lethal_misrepair_pending`, and the misrejoin counts
(`misrepair_total`, `misrepair_interchromosome`, `misrepair_unknownchromosome`).

---

## 3. Configuration outside the code

The driver script used to carry every parameter inline, in two `cellpars` dicts, one of which was
dead. All parameters now live in an INI file:

- **`examples/experiment_config.py`** (`ExperimentConfig`) reads it, validates every value on load
  naming the offending key (a bad model name, an out-of-order time grid, stage fractions that do
  not sum to 1, a non-monotone threshold set), and derives what the core needs: absolute fate
  thresholds from base values x fitted factors, `p_lethal_misrepair` from the number of misrejoins
  at which lethality reaches one half, the time points from `start:stop:step` blocks, and the
  per-cell dose rates.
- **`examples/I125_cellsnp_exposure.ini`** holds the whole experiment, commented. The file name is a
  **required** command-line argument, with no default, so a run is always tied to a named
  configuration; a bare name is looked for next to the script.
- The complete configuration is appended verbatim to each run's
  `chronorepair_stats_summary.txt`, so a result carries the parameters that produced it.

Sections: `[paths] [experiment] [time] [geometry] [models] [dose_rate] [cell_cycle] [chromatin]
[checkpoint] [repair] [thresholds] [clonogenic] [mitotic_catastrophe] [death_times] [compute]`.

INI rather than TOML or YAML because the target Python is 3.10 (no `tomllib`), PyYAML is not in the
environment, and a parameter file edited by hand needs comments.

Two calibrated configurations are kept, against the same control point and differing only in the DSB
repair model and the `q` it demands: `I125_cellsnp_exposure.ini` (`foci_cycle`, M_half = 2.3) and
`I125_cellsnp_exposure_standard.ini` (`standard`, M_half = 9.0). Published results rest on
`standard`.

The refactor was verified bit-identical against the inline version: 80 cells, same fate, cause,
time of death and SHA-256 of every DSB curve, 0 differences.

---

## 4. The driver

`examples/I125_cellsnp_exposure.py`. Plotting helpers in `examples/my_chronorepair_plots.py`.

- Reads each cell's total delivered dose from its `.phsp` files and derives the per-cell dose caps
  and dose rates (§2.1).
- Builds the task list `[(repeat, cell) ...]` and runs it over a `fork` process pool
  (`[compute] workers`, default `cpu_count - 2`). Forked workers inherit the parent's random state
  and would otherwise draw identical numbers, so each task seeds `numpy` and `random` from
  `base_seed + 1000003*repeat + 10007*cell`: the whole run is reproducible and the per-cell seed is
  stable across code changes, which is what makes the bit-identical checks possible. The repair code
  prints progress unconditionally, so worker stdout is captured.
- Classifies each cell's final state rather than only alive/dead: `Dead-<cause>`, `ArrestedAtEnd`,
  `Alive-doomedAtNextMitosis`, `Alive-neverDivided`, `Alive-wasArrested`, `Alive`.
- Writes to `<damagepath>/<output_subdir>/`: `chronorepair_stats_summary.txt` (plus the verbatim
  configuration), and CSVs for DSB remaining, the per-repeat summary, the final states, time and
  cause of death per cell, and misrejoins per cell. Figures are written with `savefig`.

---

## 5. What the clonogenic criterion actually measures

The assay scores colonies of >= 50 cells, which at a 65 h doubling time needs `log2(50) = 5.6`
divisions, or 367 h. **The time grid ends at 312 h**, allowing at most 4.8 divisions, about 28
cells: "alive at the end" already extrapolates by roughly one doubling. The stats summary prints
that arithmetic, the completed divisions per cell, and how many cells end alive carrying a lethal
misrejoin.

Two INI keys under `[clonogenic]` use the core counters: `min_completed_mitoses` and
`exclude_pending_lethal`. Measured on this configuration, **both change nothing**, and the reason is
worth recording: death and failure to divide almost perfectly coincide. Surviving cells complete
2.92 divisions on average (min 2, max 4, none with zero); dead cells complete 0.05, with 40 of 42
never dividing (one 80-cell run); no cell ends alive with a lethal misrejoin pending. The gate is not dead code —
`min_completed_mitoses = 3` drops the clonogenic fraction from 0.4750 to 0.3375 — it simply does not
bite here. Raising it to the real 5.6 is meaningless until the schedule extends past ~370 h.

Cells that complete no mitosis are the dead ones, not a separate finding: the fatal verdict is
delivered at G2/M, the gate *before* mitosis, so a cell killed there never reaches G1 and records
zero divisions. Over 800 cells: 338 never divided, 356 died, 444 lived; all 338 are dead, and the
other 18 deaths divided at least once first.

---

## 6. Calibration, and what it does and does not establish

Calibrated against **one** experimental point, SF = 0.56 at 0 mg/mL and 3.55 Gy.
**`misrejoins_at_half_lethality` is the only quantity fitted to it** (9.0, q = 0.0741 for
`standard`); everything else is measured or taken from the literature, so the single datum
constrains exactly one degree of freedom, and resolves it only to about +- 0.5. Confirmed over 80
cells x 10 repeats: SF = 0.5600 +- 0.024.

The G1/S checkpoint is set **p53-defective**: all three thresholds out of reach, so it neither kills
nor arrests. MDA-MB-231 carries p53 R280K, and p53 -> p21 -> CDK2 inhibition *is* the G1 checkpoint.
This was decided on the cell line before the fit, not by looking at the survival it produced;
correcting an earlier version that kept G1/S arrest active moved SF from 0.5600 to 0.5550, well
inside one SEM, and dropped the arrested population from 20.70 to 1.60 of 80.

Three things follow, and they bound every result:

- **This dose point is no longer evidence**: the model reproduces 0.56 by construction. Only the
  nanoparticle conditions at matched dose test it, and only if nothing is refitted per scenario.
- **Every DSB threshold is inert at this dose.** With G1/S unable to kill and the G2/M death
  thresholds (apoptosis 24, necrosis 48) never reached — the median DSB count at the decisive step
  is 1 — every death recorded is mitotic catastrophe (356 of 800 cells). One mechanism, one fitted parameter, one datum: the fit cannot
  distinguish being right for the right reasons from compensating a structural error. More than one
  dose would.
- **`q` is not transferable between repair models.** `standard` pairs break ends geometrically and
  carries a median of 8 misrejoins at the decisive step; `foci_cycle` draws misrepair from
  `pMisrepair * complexity/2` and carries 2, so each one has to be ~3.5x as lethal
  (M_half = 2.3, q = 0.2602, SF = 0.5625 +- 0.0306). Using one model's `q` with the other moves
  survival by about 0.18.

**The cause labels name mechanisms, not modalities of death.** Mitotic catastrophe is not itself a
way of dying: it is an aberrant mitosis that goes on to apoptosis, necrosis or senescence, none of
which this model distinguishes. `MitoticCatastrophe` should be read as lethality that scales with
accumulated misrejoins and is judged on entering mitosis, and `q` as an effective probability of
losing reproductive capacity per misrejoin. The stats summary says so, so that "100 % mitotic
catastrophe" is not read as a biological claim.

**Gap: with G1/S off, dying requires reaching the G2/M checkpoint**, so there is no interphase death
route at all. p53-independent apoptosis and replication-error death are unrepresented, and a cell
that never cycles cannot die. The damage-driven route exists (the G2/M thresholds) but is nearly
always inert, because the decisive step usually falls long after the damage is repaired: only 3-5 %
of decisions happen during irradiation.

---

## 7. The error bar on a simulated SF

`sd(all_survival_fractions) / sqrt(Nrepeats)` is **the wrong error bar for comparing scenarios**, and
it understates the uncertainty by about a factor of two. It was used in the results report until
2026-12-24 and has been corrected there.

The repeats run over the **same** `nCells` damage directories, and at the 3.55 Gy cap a cell's pool
is nearly exhausted — its 100 runs sum to 3.64-3.81 Gy, so reaching the cap consumes 93-98 of them.
The repeats therefore share almost all of the damage and differ only in the repair, diffusion and
fate draws. Their spread measures how precisely the model's answer is known *for that fixed set of
cells*, and tends to zero as repeats are added. What separates one scenario from another is that
each is a **different** set of 80 TOPAS cells, and that sampling uncertainty never cancels by
repeating.

It is decomposed from the per-cell death counts the script already writes, with `p_i` the fraction
of repeats in which cell `i` died:

```
var_between(true) = var(p_i) - mean(p_i(1-p_i))/Nrepeats
SEM^2 = var_between(true)/nCells + mean(p_i(1-p_i))/(nCells*Nrepeats)
```

`docs/sf_error.py` does this and the stats summary prints it. Measured on the `standard` control:
SEM 0.0239, of which cell sampling 0.0179 and model stochasticity 0.0159, against 0.0120 for
`sd/sqrt(10)`. The cell-sampling term is the larger one, and **more repeats do not reduce it — only
more TOPAS cells do**. With 80 cells the floor is about 0.018 per point.

Consequences: the largest scenario difference falls from 1.27 to 0.85 sigma (a smaller bar inflates
significance, so the null gets stronger), and the dose-rate effect reported separately falls from
2.2 to 1.5 sigma.

---

## 8. Result, in one paragraph

At matched dose the model distinguishes none of the nanoparticle scenarios from the control: no
difference reaches 1 sigma, the sign is not monotone with concentration, and clustering changes
nothing. Two repair models, calibrated separately, agree. The negative originates **upstream, in
TOPAS**: at matched dose the input damage is indistinguishable between scenarios, with the same DSB
yield per Gy and the same complexity spectrum. This is consistent with the nanoparticles acting, in
this simulation, only through physical dose enhancement; non-DNA-centric radiosensitisation
(oxidative stress, mitochondrial damage, cycle interference) is not represented in a TOPAS -> SDD ->
ChronoDNARepair chain and could not be, since the chain transports only DNA lesions.

Applying the repair model is nonetheless more than a restatement of the damage figures: DSB yield
and complexity are per-site summaries that carry no spatial arrangement, whereas `standard` pairs
break ends by proximity and `foci_cycle` forms its foci by proximity (same sigma = 0.25 um), so
spatially correlated damage of the same amount and complexity would move both. It does not: over the
five scenarios, misrejoins per cell 7.31-8.15 and f 0.072-0.091, with clustered configurations
showing no excess over dispersed ones at either concentration.

---

## 9. Two borrowed mechanisms, measured as predictions (2026-12-27)

`[repair] p_fail_isolated` and `[repair] pairing_mode` enable the two mechanisms described in
§4.4-4.5 of `core_changes_for_upstream.md`. Both are off by default. They were measured on the
control, 800 cells, `standard`, **without refitting `q`**, so these are registered predictions
rather than fits:

| | control | P3 only | P2 only | P2+P3 |
|---|---|---|---|---|
| misrejoins/cell | 8.03 | 9.84 | 9.31 | 11.06 |
| interchromosomal/cell | 0.72 | 1.00 | 0.81 | 1.17 |
| f (binary only) | 0.090 | 0.094 | 0.087 | 0.100 |
| implied dicentrics | 0.18 | 0.31 | 0.20 | 0.35 |
| SF | 0.5550 +- 0.0380 | 0.5112 +- 0.0552 | 0.5187 +- 0.0404 | 0.4162 +- 0.0340 |

Refitting the single lethality parameter for the combined configuration, `M_half` 9.0 -> 12.5
(q 0.0741 -> 0.0539), returns the survival to 0.5463 +- 0.0578, i.e. 0.24 sigma from 0.56, and
leaves the dicentric yield at 0.35: q acts only on lethality, not on the misrejoin yield, so that
endpoint stays unfitted and is an independent check.

Published target: 0.35-0.70 dicentrics per cell. Mitotic catastrophe remains the only cause of
death in all four.

- **P3 closes about half the exchange deficit on its own**, as the pre-coding arithmetic predicted
  (~1.9 failures per cell over ~134 correct junctions), and leaves the binary count untouched
  (8.01 against 8.03).
- **P2 raises the misrejoin count but not the interchromosomal fraction**, so it is not a fix for
  the deficit. With sigma = 0.25 um the kernel weight is 1 for the correct partner and ~e^-32 for
  an end 2 um away, so proportional sampling redistributes towards near neighbours, which the
  nuclear geometry puts on the same chromosome.
- **Together they reach the lower edge of the band**, and the two mechanisms add almost without
  interfering. But at the control's own `q` the survival falls to 0.4162, **4.2 sigma** from the
  measured 0.56, so the combined configuration is not compatible with the calibration datum
  unless `q` is refitted.

Both remain **off in the two production INI files**, which therefore keep their calibration.

A third option, `reassign_chromosome_on_failure`, addresses `foci_cycle` alone and is of a different
kind: it adds no mechanism and needs no recalibration, it corrects a classification. That model's
inter-chromosomal fraction of exactly zero came from counting its per-focus failures, most of which
pair the two ends of one DSB, as intra-chromosomal events. See core document §4.6.

---

## 10. Documents in `docs/` (Spanish)

| File | Content |
|---|---|
| `modelo_destino_celular.md` | The cell-fate model as implemented, its open problems, two proposed changes, and literature values for its parameters with references |
| `resultados_I125_nanoparticulas.md` | Full results: per-scenario survival, input damage, lethality breakdown, both repair models, limitations, provenance |
| `comparativa_chronorepair_medras_damaris.md` | Axis-by-axis comparison with MEDRAS and DaMaRiS, and a ranked list of proposed changes. Comparison only: no MEDRAS or DaMaRiS code or parameter is used in this fork, and none of the proposals in it is implemented |
| `seccion_chronorepair_paper.md` | The manuscript section |
| `sf_error.py`, `fig*.py`, `md2docx.py` | Error decomposition, figures, Markdown to Word |
