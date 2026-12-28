# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

`ChronoDNARepair` is a fork of the ChronoDNARepair package by alejandrobertolet, with local changes. It simulates how DNA damage is repaired over time and what happens to the cell afterwards (survival, apoptosis, necrosis, mitotic catastrophe, arrest). It reads the damage that TOPAS / TOPAS-nBio simulations write as SDD files. This directory is a subfolder of the `MyTOPASPythonScripts` git repo, whose root is one level up (`..`). The parent repo uses this package through `../chronorepair_manager.py`, which is tested in `../test_chronorepair_manager.py`.

## Running

There is no build, lint or test suite for this package. Scripts run directly with the parent repo's virtualenv, which has numpy, scipy and matplotlib. Each example script adds `..` and `../ChronoDNARepair` to `sys.path` itself, so you don't need to `pip install` the package.

`I125_cellsnp_exposure.py` holds no parameters of its own: they all come from an INI file, whose name is a **required** argument (there is no default, so a run is always tied to a named configuration).

Two calibrated configurations live in `examples/`, against the same control point and differing only
in the DSB model and the `q` it demands: `I125_cellsnp_exposure.ini` (`foci_cycle`, M_half = 2.3) and
`I125_cellsnp_exposure_standard.ini` (`standard`, M_half = 9.0). `standard` is the one any published
result here rests on.

```bash
../venv/bin/python examples/I125_cellsnp_exposure.py I125_cellsnp_exposure.ini
```

The configuration files live beside the script in `examples/`, and a bare name is looked for there, so the command works from any directory; an absolute or relative path is taken as given. Run the script with no argument to get the usage line and the list of `.ini` files it can see. The other `examples/e*.py` scripts are upstream demos and still carry their parameters inline.

`examples/experiment_config.py` reads it, validates every value (a bad model name, an out-of-order time grid or stage fractions that do not add up to 1 fail on load, with the key named) and derives what the core needs: the absolute fate thresholds from base values times fitted factors, `p_lethal_misrepair` from the number of misrejoins at which lethality reaches one half, the list of time points from `start:stop:step` blocks, and the per-cell dose rates. To set up another scenario, copy the INI file. The whole configuration is appended verbatim to the run's `chronorepair_stats_summary.txt`. Damage paths are absolute paths into `.../TOPAS_CellsNPs/work/...`.

INI is used because Python 3.10 has no `tomllib` and PyYAML is not in the venv, and because a parameter file edited by hand needs comments.

## Architecture

Pipeline: **SDD damage files → `DamageToDNA` → `Simulator`/`RunManager` time loop → output curves and cell fate**.

- `induction/SDD.py` parses SDD-format files (`SDDReader`, `SDDDamageSite`). `induction/damage.py` holds `DamageToDNA`, which reads `DNADamage_sdd.txt` and the dose from the last line of `DNADamage.phsp` (column 2). Its `populateDamages()` builds the nested `DSBMap` / `SSBMap` / `BDMap` dicts, indexed `[chromosome][basepair][strand]`. Each lesion carries a `particletime`, which decides when it enters the repair simulation.
- `repair/running.py`:
  - `Simulator` is the public API. `ReadDamage(basepath, maxDose)` walks the numbered subdirectories of `basepath` in random order and accumulates damage until it reaches `maxDose`. For protracted exposures it gives each subdirectory a time through `_getTimeForDose`, using `doseratefunction` (`'uniform'|'linear'|'exponential'`), `doseratefunctionargs` and `irradiationTime`. `Run(nCells, rereadDamageForNewRuns=True, ...)` re-reads fresh damage for every simulated cell.
  - `RunManager` runs the time loop. A `Clock` is built from `timeOptions = [t0, tf, nSteps(, customTimePoints)]`, with times in seconds. At each step, lesions whose `particletime` falls in the current step become tracks. Results go to `runoutputDSB`, `runoutputFoci`, `runoutputMisrepairedDSB` (`AverageTimeCurveOverRuns`) and `cellcultureoutput` (`CellCulture`).
- `repair/processes.py` holds the stochastic models, selected by name string (`'none'` or `None` disables one):
  - `CellEvolution('standard')`: cell cycle G1/S/G2/M, G1/S and G2/M checkpoints, fate sampling.
  - `Diffusion('free'|'free_fixedends')`. **Neither is sub-diffusive**: both apply the same
    Brownian step sqrt(D*dt), so MSD grows as t, not as t^alpha. The only difference is that
    `free_fixedends` leaves an end with `IsFixed` where it is. That model was called
    `'subdiffusion'` until 2026-12-24; the old name still works, as a deprecated alias that warns.
    An unknown name now raises `ValueError` instead of leaving `self.model` unset, which used to
    surface later as an `AttributeError` inside `Diffuse`.
  - `DSBRepair('standard'|'foci_nocycle'|'foci_cycle')`.
  - `SSBRepair('standard')` and `BDRepair('standard')`.
- `repair/models.py` holds the default parameters for each model. A `pars` dict passed as `cellparams=`, `dsbparams=` and so on overrides them. Cell-fate thresholds use keys such as `damageThresholdForApoptosisAtG1S`; see `cellpars` in `examples/I125_cellsnp_exposure.py` for the full key set.
- `repair/tracking.py`: `BeTrack`/`BeStep` are DSB break-end tracks with status DAMAGED=1, REPAIRED=2, MISREPAIRED=3. `DamageTrack` is for SSB/BD lesions and `RepairFoci` for repair foci.
- `repair/output.py`: `TimeCurveForSingleRun`, `AverageTimeCurveOverRuns` (`.times`, `.avgyvalues`, `WriteCSV`) and `CellCulture`/`CellOutput` (cause and time of death).
- `repair/custom_simulator.py` (a local addition): `TracingRunManager` records which checkpoint settled each cell's fate (see below), and `CustomSimulator(Simulator)` reads damage laid out as `basepath/cellN/runM/{DNADamage_sdd.txt, DNADamage.phsp}`. Each simulated cell uses its own TOPAS cell's runs; runs with an empty SDD are skipped. The cells+nanoparticles workflows use this layout. `examples/I125_cellsnp_exposure.py` is the main production script: I-125 exponential-decay dose rate, `Nrepeats` × `nCells`, and output CSVs and a stats summary written to `<damagepath>/chronorepair/`. Its plotting helpers are in `examples/my_chronorepair_plots.py`.

## How a cell's fate is actually decided

This is the part of the model that is easiest to misread, so it is worth stating exactly. `RunManager.DoCellCycle` calls `EvaluateCheckpoint` on **every** time step, and in G1 or G2 that returns a verdict (and in G2 draws the mitotic-catastrophe die). But the verdict is only *applied* when `CellEvolution.EvolveOverCycle` returns 1, which needs two things at once: the verdict must be a death or arrest one, **and** `CurrentTime` must have reached `nextTransitionScheduledAt`.

So **a cell's fate is settled by the damage present at the single instant when its stage transition falls due**, and that instant comes from an exponential draw with mean `mu_G1`, `mu_G2`, etc. Verdicts drawn at any other step are discarded (measured: 74 held verdicts, 7 applied, over 3 cells). Two consequences:

- With unrepaired DSB swinging between 1 and ~26 during a protracted exposure, whether a cell dies depends on whether its clock happens to run out on a peak or a trough.
- An applied `'Stalled'` verdict sends the cell to G0 without updating `nextTransitionScheduledAt`, so it returns to G1 on the very next step and then has to traverse a whole fresh cycle. Arrest lasts one time step but costs one cycle.
- The `fate == 'Continue'` branch of `DoCellCycle` is unreachable (it needs `inCheckpoint`, which is only ever 1 with a held verdict), so `CellOutput.MadeCheckpointG1S` / `MadeCheckpointG2M` keep their default `True` for ever.

`RunSingleCell` returns `decision_checkpoint`, `decision_time`, `decision_dsb` and `decision_misrepair` so this instant is visible in the output; the stats summary reports it.

## Known defects and inert parameters

Verified by instrumentation, not by reading. Still open:

- The foci models were **completely non-functional** until 2026-12-22 and are now merely untested;
  see "The state of the three DSB repair models" below.
- Fixed in all three DSB repair models (2026-12-22): the dedup loop let one break end land in two
  accepted pairs, because it cleared the matched partner's row but not its column, and never checked
  whether the first end was itself already taken. `RepairStandard` was fixed earlier; the same patch
  now covers `RepairThroughFoci` and `RepairThroughCycle`. Verified on 2000 random matrices of up to
  24 ends: 2139 doubly-used ends before, **0 after**. Those synthetic matrices are far denser than
  real break-end geometry, so the 18% of spurious pairs they show is not a prediction of the effect
  on a real run; in `RepairStandard` with real damage it was 1.1% of pairs but 12.9% of misrejoins.
- With `dsbmodel='standard'`, `RepairStandard` returns `misrepaired = None`, so `chromosomeAberrations` is never populated and the `if chromosomeAberrations > 0: return 'Apoptosis'` line of `CheckpointG2M` is unreachable.
- `Clock.CurrentTimeStep` returns the interval that *starts* at the current time point; `ElapsedTimeStep` returns the one that just ended. The repair, diffusion and lesion-admission steps all use `ElapsedTimeStep`. The two coincide on a uniform grid and differ only where `customTimePoints` changes resolution.
- `cell.TimeOfDeath` is the decision instant plus a sampled delay, so it can fall past the last time point; such cells are still counted dead.
- Inert parameters: `cycling` and every `sigma_*` in `cellpars` are never read (the stage distributions are exponential), `oxygen_concentration` reaches `RepairStandard` but is ignored, and `misrepairThresholdForMitoticCatastrophe` is only read as the fallback that derives `p_lethal_misrepair` when that key is absent.
- `RunManager.AddCellOutput` is called once per `RunManager.Run()`, outside its `nRuns` loop, so a call with `nRuns > 1` records only the last cell. Every path in use here runs one cell per call.
- `Clock` ignores `timeOptions[1]` when a list of custom time points is given: the run ends at the last custom point.

## The calibrated configuration

`examples/I125_cellsnp_exposure.ini` is calibrated against one experimental point, SF = 0.56 at
0 mg/mL and 3.55 Gy. **`misrejoins_at_half_lethality` (9.0, q = 0.0741) is the only quantity fitted
to it**; everything else is measured or taken from the literature, so the single datum constrains
exactly one degree of freedom. Confirmed on the standard sample of 80 cells x 10 repeats:
SF = 0.5600 +- 0.024 (SEM; see "The error bar on a simulated SF" below -- it is NOT sd/sqrt(10)).
The fit resolves M_half only to about +- 0.5.

The G1/S checkpoint is set **p53-defective**: all three thresholds out of reach, so it neither kills
nor arrests. MDA-MB-231 carries p53 R280K, and p53 -> p21 -> CDK2 inhibition *is* the G1 checkpoint,
so arrest is the first thing such a line loses. (An earlier version kept `arrest_G1S` at 8; that was
backwards. Correcting it leaves survival alone -- 0.5600 to 0.5550, well inside one SEM, no refit of q -- but
drops the arrested population from 20.70 to 1.60 of 80.) Switching the whole cascade off introduces
no deaths: necrosis, apoptosis and arrest are independent tests on the same DSB count, tested in that
order, so with all three unreachable `CheckpointG1S` returns 'Continue' for ever. This is a decision
about the cell line, taken before the fit and not by looking at the survival it produced.

**The cause labels name mechanisms, not modalities of death.** Mitotic catastrophe is not itself a
way of dying: it is an aberrant mitosis that goes on to apoptosis, necrosis or senescence, none of
which this model distinguishes. Read `MitoticCatastrophe` as lethality that scales with accumulated
misrejoins and is judged on entering mitosis, and `q` as an effective probability of losing
reproductive capacity per misrejoin. The stats summary now says so, so that "100% mitotic
catastrophe" is not read as a biological claim. The core's strings and the CSVs keep their names.

**Gap, with G1/S off: dying requires reaching the G2/M checkpoint**, so there is no interphase death
route at all. p53-independent apoptosis and replication-error death are unrepresented, and a cell
that never cycles cannot die. The damage-driven route does exist (the G2/M thresholds) but is nearly
always inert, because the median DSB count at the decisive step is 1: that step usually falls long
after the damage is repaired, and only 3-5% of decisions happen during irradiation. A missing trigger,
not a missing mechanism -- the single-instant problem again.

**Cells that complete no mitosis are the dead ones, not a separate finding.** The fatal verdict is
delivered at G2/M, the gate *before* mitosis, so a cell killed there never reaches G1 and records
zero divisions. Measured over 800 cells: 338 never divided, 356 died, 444 lived; all 338 are dead
(no `Alive-neverDivided` is ever listed) and the other 18 deaths divided at least once first. What is
informative is the survivors' count, 2.92 divisions, hence the ~8.5-cell colony.

Two things follow, and both matter before reading any result:

- **This dose point is no longer evidence**: the model reproduces 0.56 by construction. Only the
  nanoparticle conditions at matched dose test it, and only if nothing is refitted per scenario.
- **Every DSB threshold is now inert at this dose.** With G1/S unable to kill and the G2/M death
  thresholds (24 and 48) never reached -- median DSB at the decisive step is 1 -- all 352 deaths are
  mitotic catastrophe. One mechanism, one fitted parameter, one datum: the fit cannot distinguish
  being right for the right reasons from compensating a structural error. More than one dose would.

## Model documentation

`docs/plan_propuesta_c.md` (Spanish) is the implementation plan for proposal C, the checkpoint that
actually holds the cell. Written after P4 reopened the question: the 2026-12-24 conclusion that C was
inert still holds arithmetically, but it rested on residual damage being harmless, which the
aberration criterion denies. Its central point is that **the naive C would still be inert**, because
it holds at 15 DSB and meets 2.4: the hold predicate has to look at the same quantity the lethality
criterion punishes. It also names a cheaper alternative to try first (score the karyotype at the end
of M rather than at its gate) and the falsifiable test that decides C.

`docs/plan_p4_aberraciones.md` (Spanish) is the implementation plan for P4, the aberration-based
death criterion: what it buys (a typed lethality sink, hence a composition that a dose curve and a
dose-rate series can test) and what it does not (it swaps `q` for `largeMisrepThreshold` plus the
centromere assumption, not for nothing). It records the measured dicentric asymmetry factor,
**0.60 +- 0.05 against the 0.50 assumed**, which retires the estimator argument for doing P4 at all,
and a pre-registered expectation that MEDRAS's 3 Mbp threshold will predict SF ~ 0.37 against the
0.56 measured. Read it before starting P4.

`docs/modelo_destino_celular.md` (Spanish) describes the cell-fate model as implemented, its open
problems, the two proposed changes (A: integrate the damage the checkpoint sees; C: make the
checkpoint hold the cell), and the literature values for its parameters with references. Read it
before changing anything about checkpoints, thresholds or mitotic catastrophe.

## What the checkpoints compare

`cellpars['checkpointIntegrationWindowG1S']` and `...G2M` (seconds; INI `[checkpoint]
integration_window_G1S_h` / `_G2M_h`, hours) set how far back each checkpoint integrates the DSB
count. **0 is the default** and compares the instantaneous count, which is what every run before
this parameter did; a window > 0 compares a time-weighted mean over `[t-window, t]`, computed by
`RunManager._IntegratedDSB` from the history that `_RecordDamageHistory` appends every step
(every step whatever the stage, so a passage through S or M cannot break the window).

Two windows, not one: the G1/S checkpoint is slowly activated and the G2/M checkpoint quickly. The
I-125 configuration sets 4 h and 1 h; see `docs/modelo_destino_celular.md` §5.2.

The mean is time-weighted because this grid changes resolution (1 h, then 3 h, then 12 h); an
arithmetic mean over the points in the window would misweight them.

The thresholds are tested in the order necrosis, apoptosis, arrest, so arrest must stay below
apoptosis or its branch is unreachable. `experiment_config.py` rejects a non-monotone set on load.

## The state of the three DSB repair models

`standard` is the only one any result here rests on. The other two had never worked, and four
separate defects had to be fixed before they produced anything plausible. They are now **untested,
not validated**: one 80-cell run each is all the evidence there is.

| model | SF (80 cells) | divisions/cell | deaths |
|---|---|---|---|
| `standard` | 0.5625 | 1.90 | 35 MC |
| `foci_nocycle` | 0.6875 | 2.36 | 25 MC |
| `foci_cycle` | 0.7750 | 2.81 | 9 MC + 9 apoptosis |

`foci_cycle` has since been calibrated against the same control point, and **is what
`examples/I125_cellsnp_exposure.ini` now configures**: `misrejoins_at_half_lethality = 2.3`
(q = 0.2602)
gives SF = 0.5625 +- 0.0306, 0.26 sigma from 0.56. **q is not transferable between the models**:
`standard` pairs break ends geometrically and carries a median of 8 misrejoins at the decisive step,
`foci_cycle` draws misrepair from `pMisrepair * complexity/2` and carries 2, so each one has to be
3.5x as lethal. Using one model's q with the other moves survival by about 0.18. Note also that
`foci_cycle` splits its deaths (216 mitotic catastrophe, 134 apoptosis over 800 cells) where
`standard` kills only by mitotic catastrophe, because its faster repair leaves a DSB count that the
G2/M apoptosis threshold can still reach.

What was wrong, all in `processes.py` unless said otherwise:

1. **Dedup** (all three): one break end could land in two accepted pairs, because the loop cleared
   the matched partner's row but not its column, and never checked whether the first end was already
   taken. 2000 random matrices: 2139 doubly-used ends before, 0 after. The synthetic matrices are
   far denser than real geometry, so their 18% of spurious pairs is not a prediction; in
   `RepairStandard` with real damage it was 1.1% of pairs but 12.9% of misrejoins.
2. **`RepairThroughFoci` could never repair anything.** `RepairFoci` starts at `'Notformed'`, and
   this method promotes it to `'Ongoing'` neither at creation nor in the repair loop, unlike
   `RepairThroughCycle`, which does both. The repair test requires `'Ongoing'`, so no focus ever
   repaired: break ends were locked into foci (`IsFixed`), the DSB count never fell, and every cell
   died of necrosis. Measured before the fix: **SF 0.0000, all 158 foci of a cell at `'Notformed'`**
   though every one had its formation time inside the step. Fixed by copying the sibling's promotion.
3. **`foci_nocycle` had `sigmaDistance = 0.`** (`models.py`), not a width but an unset default.
   `GetFociFormationProbability` computes `exp(-d^2/(2*sigma^2))`, and numpy does not raise on the
   division, so every formation probability was silently 0 (nan at d=0). Set to 0.25 um, which is
   what the other two models use.
4. **`GetRepairMechanism`** (`foci_cycle` only): the MMEJ fallback in the S/G2 branch computed its
   probability and fell through without returning MMEJ, so when HR and NHEJ both failed their draws
   no mechanism was chosen. Fixed by adding the `return` the G0/G1 branch already had. Also
   `if stage == 'M'` compared the integer stage against the string `'M'`; now compares against `M`.

`standard` is untouched by all of this and verified unchanged (SF 0.5625 and 1.90 divisions before
and after). Remaining oddity, not fixed: `RepairThroughFoci` sets `repairPathway = 'NHEJ'` as a
string where `RepairThroughCycle` uses the integer constant. Inert, because `foci_nocycle` never
branches on the pathway.

## What the misrejoins actually are

`RunManager._RegisterMisrepair` counts every union of ends from different DSB as a misrejoin, and now
also splits them by chromosome: `nInterChromosomeMisrepair` for ends on different chromosomes and
`nUnknownChromosomeMisrepair` for pairs where at least one end carries no `ChromosomeID` (the
property has no default, so a driver that never assigns it would otherwise make every misrejoin look
intra-chromosomal). `CustomSimulator.RunSingleCell` returns both as `misrepair_interchromosome` and
`misrepair_unknownchromosome` alongside `misrepair_total`, and the stats summary prints the fraction
and the dicentric yield it implies. Both counters are **purely additive**: no random number is drawn
and nothing branches on them, verified by running 6 cells with identical seeds from the previous
commit — the two summaries are identical line by line apart from the new block. The 800-cell runs
also reproduce the calibrated SF exactly (0.5550 and 0.5625), so they double as a regression test.

**Measured with `standard`, 800 cells, ~6400 misrejoins: only 9.0% join ends from different
chromosomes** (0.72 per cell, f = 0.0897 +- 0.0037). Instrumenting one cell shows why: the misrejoins
pair *neighbouring* DSB on the same chromosome, with consecutive break ids, a median genomic
separation below 0.001 Mbp and spatial distances of 23-620 nm, each pair appearing twice as the two
reciprocal junctions. That is an interstitial deletion, not an exchange. With sigma = 0.25 um and
~0.24 um of diffusion over the whole run, pairing only reaches immediate neighbours, and TOPAS's
nuclear geometry puts those on the same chromosome.

**`foci_cycle` gives f = 0.000 exactly**, 0 of 1336 misrejoins over 800 cells, and that is
structural, not statistical: `RepairThroughCycle` draws misrepair per focus with
`pMisrepair * complexity/2` without looking at which ends formed it, so 61 of 68 instrumented
misrejoins carry the **same `DSBid`** — the correct pair flagged as failed. What that model calls a
misrejoin is MEDRAS-style repair failure in disguise, minus the 13.48% reassignment to another
chromosome that makes MEDRAS's version produce dicentrics.

Two things follow. The implied dicentric yield is 0.180 +- 0.007 per cell against a published
0.35-0.70 at this dose and protraction, so the model has a factor 2-4 **too few** exchanges, not too
many. And `p_lethal_misrepair` is not a probability that an exchange is lethal: 91% of what it acts
on are small interstitial deletions. See `docs/comparativa_chronorepair_medras_damaris.md` for the
sources and for what would close the gap.

Measured across the five AuNP scenarios too (2026-12-24, `standard`, after re-running them with
the counter, which they predated -- their SF reproduced the earlier runs exactly, so this doubles
as a regression check): misrejoins per cell 7.31-8.15 and f 0.072-0.091, with **clustered
configurations showing no excess over dispersed ones** at either concentration. This is what makes
applying the repair model more than a restatement of the damage figures: DSB yield and complexity
are per-site summaries and carry no spatial arrangement, whereas `standard` pairs break ends by
proximity, so spatially correlated damage of the same amount and complexity would raise misrejoins.
It does not. Note which model carries which part of that claim, because it is easy to state too
narrowly. **`foci_cycle` pairs by proximity too**: `RepairThroughCycle` (`processes.py:304`) forms
its foci with `GetFociFormationProbability`, `exp(-d^2/(2*sigma^2))` at the same sigma = 0.25 um
(`processes.py:314` -> `555`), so which ends end up in one focus is distance-dependent there as
well, and spatially correlated damage would move its survival too. Its null over the five
scenarios therefore **corroborates the spatial point** through SF, from an independent
calibration. What it cannot contribute is f: once a focus exists it draws the failure from
`pMisrepair * complexity/2` without looking at which ends formed it, so its f is a structural
zero, which is why its misrejoins are not tabulated per scenario. In short: amount and complexity
come from the damage figures with no repair model at all, spatial arrangement from both models,
the chromosome breakdown from `standard` alone.

The five points were re-run on 2026-12-24 with per-cell output
(`chronorepair_misrejoins_*.csv`, read back by `misrejoins_con_error()` in `docs/sf_error.py`),
reproducing the earlier runs exactly, so they now carry errors: control 8.03 +- 0.39 misrejoins,
0.72 +- 0.07 interchromosomal, f 0.090 +- 0.009 (f by a ratio estimator, which admits cells with
no misrejoin at all). One comparison of sixteen exceeds 1.5 sigma: `cell1` dispersed sits 2.0
sigma BELOW the control in interchromosomal misrejoins. Treat it as noise -- ~0.7 of sixteen are
expected past 2 sigma, the sign is backwards for any AuNP mechanism, and `cell5` dispersed with
five times the gold differs by 0.05 sigma -- but it is the least clean of the five.

Caution with sample size: two 6-cell runs gave f = 0.000 exactly in both models. For `standard` that
was wrong and for `foci_cycle` right, with no way to tell them apart at that size. Do not measure
this with fewer than a few hundred misrejoins.

## Two mechanisms borrowed from MEDRAS, both off by default (2026-12-27)

Implemented as options whose defaults reproduce every earlier run bit for bit (verified, 6 cells
per model). `docs/comparativa_chronorepair_medras_damaris.md` calls them P3 and P2. **Nothing of
MEDRAS's code is used**: these are reimplementations of its rules, with its published constants.

### P3: rejoining failure of isolated breaks

`dsbparams['p_fail_isolated']` (INI `[repair] p_fail_isolated`), **default 0**, and
`interChromRateOnFailure` (default 0.1348). `RunManager._DrawIsolatedRejoiningFailure` reclassifies
a junction the model considers *correct* (same `DSBid`) as a misrejoin with probability
`p_fail_isolated`, and draws whether the relocated ends land on another chromosome. Applies to all
three DSB models from one implementation.

It exists because every other misrejoin here needs two DSB to coincide in space, so at 0.15 Gy/h
there is no route to an exchange at all. **It changes no repair kinetics**: `UpdateDamageMaps`
clears the damage map for `MISREPAIRED` exactly as for `REPAIRED`.

Measured, `standard`, 800 cells, q unchanged, `p_fail_isolated = 0.0146` (MEDRAS's value):

| | control | with P3 |
|---|---|---|
| misrejoins/cell | 8.03 | 9.84 (8.01 binary + 1.83 from P3) |
| interchromosomal/cell | 0.72 | 1.00 (0.75 binary + 0.24 from P3) |
| implied dicentrics | 0.18 | **0.31** (target 0.35-0.70) |
| SF | 0.5550 +- 0.0380 | 0.5112 +- 0.0552 |

So P3 closes **about half** the exchange deficit, which is what the step-0 arithmetic predicted
(~1.9 failures/cell over ~134 correct junctions). The doc's earlier claim that it was "just the
size that mechanism would have to cover" was too strong. The binary count is untouched (8.01 vs
8.03), so it does not disturb the existing mechanism.

One failure counts as **one** misrejoin, whereas a binary exchange is recorded once per reciprocal
junction, so the dicentric estimate adds the two mechanisms with different weights
(`binary/2 x 0.5 + isolated x 0.5`) and `f` is quoted over the binary denominator alone. Mixing
them was a real bug in the first version of the reporting, caught on the first 800-cell run.

### P2: partner drawn in proportion to the kernel

`dsbparams['pairingMode']` (INI `[repair] pairing_mode`), `'greedy'` (**default**) or
`'proportional'`; only `standard` implements it. `greedy` keeps, for each end, its most probable
free partner, which nearly always is the correct one since the two ends of a DSB are born at
d ~ 0. `proportional` follows MEDRAS: hazard proportional to the total interaction, partner drawn
in proportion to the kernel.

Not bit-identical, and it changes the DSB kinetics as well. Measured, 800 cells, q unchanged:

| | control | with P2 |
|---|---|---|
| misrejoins/cell | 8.03 | 9.31 |
| interchromosomal/cell | 0.72 | 0.81 |
| f | 0.090 | 0.087 |
| implied dicentrics | 0.18 | 0.20 |
| SF | 0.5550 +- 0.0380 | 0.5187 +- 0.0404 |

### The two together, and the recalibration

| | control | P2+P3, q unchanged | P2+P3 recalibrated |
|---|---|---|---|
| `misrejoins_at_half_lethality` | 9.0 | 9.0 | **12.5** (q = 0.0539) |
| misrejoins/cell | 8.03 | 11.06 | 11.05 |
| interchromosomal/cell | 0.72 | 1.17 | 1.17 |
| implied dicentrics | 0.18 | 0.35 | **0.35** |
| SF | 0.5550 +- 0.0380 | 0.4162 +- 0.0340 | 0.5463 +- 0.0578 |

The two mechanisms add almost without interfering (11.06 = 9.33 binary + 1.73 from P3, against
9.31 and 1.83 separately). At the control's own q the survival is 4.2 sigma from 0.56, so the
combined configuration needs q refitted; at M_half = 12.5 it returns to 0.24 sigma. **The dicentric
yield is 0.35 before and after the refit**, because q acts only on lethality, so that endpoint is
not fitted to anything and serves as an independent check: it moves from a factor 2 below the
published band to its lower edge.

Placing the refit: iso-lethality scaling from the control gave M_half = 12.4 and the lower bound
assuming every cell with a lethal misrejoin dies gave 12.6; one run confirmed 12.5. A shortcut that
does NOT work is solving SF = mean[1 - R(1-(1-q)^M)] for R from an existing run: in the combined
configuration it needs R > 1, because **M is truncated in the cells that die** (they stop being
simulated and stop accumulating), so the recorded M correlates with the outcome.

**Both mechanisms stay off in the two production INI files**, so the calibrations of
`I125_cellsnp_exposure.ini` and `..._standard.ini` and the five AuNP scenarios are unaffected. The
calibrated combination lives in `examples/I125_cellsnp_exposure_standard_p2p3_cal.ini`; promoting
it to production requires re-running the five scenarios, since the published null rests on greedy
pairing.

**P2 raises the number of misrejoins but not the interchromosomal fraction**, which was predicted
from the kernel before running it: with sigma = 0.25 um the weight is 1 for the correct partner,
~0.49 for a neighbour at 300 nm and ~e^-32 for an end at 2 um, so proportional sampling
redistributes towards near neighbours, which the nuclear geometry puts on the same chromosome.
**P2 is therefore not a fix for the exchange deficit**; its value is that sigma means what it says
and that MEDRAS's constants are then being used in the machine they were fitted in.

## P4: aberrations as the death criterion (2026-12-27)

`cellparams['mitoticCatastropheMode'] = 'aberrations'` (INI `[mitotic_catastrophe] mode`), a third
mode beside `per_mitosis` (still the core default) and `per_misrejoin` (what the production INI
asks for). `ChronoDNARepair/repair/aberrations.py` reassembles the cell's chromosomes from the
junctions it formed and `CheckpointG2M` returns `MitoticCatastrophe` iff the karyotype carries a
multicentric, a ring or an excess acentric fragment. **No draw at all**, and `q` is not read.

**No MEDRAS code is used.** The rules, the companion-fragment bookkeeping and the 3 Mbp default
follow `analyzeAberrations.py` (S. McMahon, simplified BSD), reimplemented against our data
structures: that module computes its counts as locals and only prints them, expects its own break
format, and keeps the size threshold in a module global. The reconstruction here is a **union-find
over chromosome segments** instead of its fragment splicing: every segment has two ports and every
junction consumes two, so each component has degree <= 2 and is a path or a cycle, which is all the
counts need. `examples/test_aberrations.py` validates it on 10 configurations whose outcome is known
by inspection (reciprocal exchange either side of the centromere, interstitial deletion above and
below the size threshold, centric and acentric rings, unrejoined break); **all 10 pass**.

### Two defects found on the way, both pre-existing

1. **`DSBid` does not identify a DSB.** The damage map is rebuilt as a protracted exposure
   accumulates and its counter restarts, so `(chromosome, DSBid)` is reused: measured on one cell,
   groups of 2, 4, 6 and even **14** ends. Using it as the cut identity merged unrelated cuts and
   turned restored chromosomes into rings (31 of 159 junctions closed a component, 12-20 spurious
   rings per cell). Fixed for this purpose with `BeTrack.CutId = (admission time, chromosome,
   DSBid)`, which gives exactly 2 ends in all 159 groups. Purely additive; nothing else reads it.
2. **The repair model inherited that collision, and this one is now FIXED outright.** `DoDSBRepair`
   decided a junction was *correct* by `betracks[i].DSBid == betracks[j].DSBid`, so ends of two
   genuinely different DSB admitted at different times were scored as a correct rejoin: **2 of 154**
   correct pairs in one cell had different admission times. `RunManager._SameCut` now compares
   `CutId` at all four call sites, with `DSBid` kept only as the fallback for the `mgmDamage` path,
   which builds no cut identity at all. **Not offered as an option**: the old test is a defect, not a
   modelling choice, and the precedent in this package is that defects (the dedup loop, the foci
   promotion, `sigmaDistance = 0`, the MMEJ `return`) are fixed outright.

   **Measured on the standard sample, 800 cells, and it changes nothing:**

   | | before (`DSBid`) | after (`CutId`) |
   |---|---|---|
   | SF | 0.5550 +- 0.0380 | **0.5550** +- 0.0396 |
   | misrejoins/cell | 8.03 +- 0.39 | 8.14 +- 0.39 (**0.28 sigma**) |
   | interchromosomal/cell | 0.72 +- 0.07 | 0.75 +- 0.08 (0.4 sigma) |
   | f | 0.090 | 0.092 |
   | implied dicentrics | 0.18 | 0.19 |

   So **no recalibration is needed and the five AuNP scenarios do not have to be re-run**: survival is
   identical to four decimal places and the misrejoin count moves by a quarter of its own error bar.
   Note also that the one-cell figure overstated the population effect by an order of magnitude
   (2 per cell there against +0.11 per cell over 800), which is the same small-sample trap the
   misrejoin section warns about.

Also: the two ends of one DSB are a few base pairs apart, not at the same base pair (146 of 151
pairs), because the two strand lesions live at different map keys. The cut takes the smaller of the
two positions.

### Measured, `standard`, 80 cells, nothing fitted

Survival by size threshold and by whether an unrejoined end fragments the chromosome:

| `large_fragment_mbp` | with residual breaks | without |
|---|---|---|
| any deletion counts | 0.100 | 0.287 |
| **3.0 (MEDRAS)** | 0.188 | **0.500** |
| 10.0 | 0.188 | 0.512 |
| only multicentrics and rings | 0.725 | 0.725 |

against **0.56 measured**. Three things follow, and the first was not expected:

- **The residual-break rule matters far more than the threshold.** At MEDRAS's own 3 Mbp, including
  unrejoined ends gives 0.188 and excluding them 0.500. Between 3 and 10 Mbp nothing moves
  (0.500 to 0.512): the threshold sits on a plateau, and its leverage is concentrated **below**
  1 Mbp, which is where the bimodal spectrum puts half the events. So the parameter is not finely
  tuned, which is the opposite of what was feared.
- **Excluding residual breaks, SF = 0.500 against 0.56 with zero parameters fitted by us.** That is
  the nearest thing this project has to a prediction of the control datum. The pre-registered
  expectation in `docs/plan_p4_aberraciones.md` was 0.37 by a Poisson estimate; it undershot because
  aberrations cluster per cell, as that estimate warned.
- **With residual breaks the lethality is dominated by unrepaired DSB, not by misrejoins** (4.85
  open ends at the deciding instant, about 2 excess fragments per cell). That also **refutes what
  was claimed earlier here**, that an aberration criterion is monotone and so robust to the
  single-instant problem: residual breaks can still be repaired, so the count falls as well as
  rises, and the verdict is hostage to when the clock expires exactly as the DSB thresholds are.
  `include_residual_breaks` exposes the choice; `true` is MEDRAS's rule and the faithful default.

**Confirmed on the standard sample, 800 cells (80 x 10), `large_fragment_mbp` = 3.0:**

| | with residual breaks | without |
|---|---|---|
| SF | 0.1650 +- 0.0467 (**8.2 sigma** from 0.56) | **0.5225 +- 0.0467** (**0.80 sigma**) |
| multicentrics/cell | 0.16 | 0.16 |
| rings/cell | 0.16 | 0.16 |
| excess fragments/cell | 2.19 | 0.31 |
| open ends at the verdict | 4.83 | 0 (by construction) |
| misrejoins/cell | 8.03 | 8.02 |
| divisions/cell | 0.46 | 1.69 |

**Read this carefully before quoting the 0.80 sigma.** `include_residual_breaks = false` is NOT
MEDRAS's rule, it is our option, and it is the one that makes the number land. No continuous
parameter was fitted, but a binary choice selected after seeing the answer is still one bit of
fitting, and it has to be declared as such. With the faithful rule the model over-kills by 8 sigma.

What the gap between the two columns actually says is the useful part: the model carries about 2.4
open DSB at the instant the verdict is read, and under a criterion where an open DSB costs a
chromosome arm that alone kills five sixths of the population. So **the aberration mode converts the
single-instant defect from a nuisance into the dominant term.** It is a diagnostic result, not a
validation: either the decision instant is wrong, or the residual damage at it is.

**Independent cross-check of the reconstruction**: multicentrics 0.16 per cell against 0.18 implied
by the misrejoin counters (0.70 interchromosomal / 2 x 0.5), two routes sharing no code. Both sit
below the published 0.35-0.70, which is the exchange deficit the sigma section measured, unchanged
by any of this.

### Where the karyotype is scored, and the cheap fix that did not work (2026-12-28)

`cellparams['aberrationScoringPoint']` (INI `[mitotic_catastrophe] aberration_scoring_point`),
`'g2m_gate'` (**default**) or `'mitosis_exit'`. The second scores the karyotype when the cell leaves
M for G1 instead of at the gate, which is the mechanistically right instant: an acentric fragment is
lost at anaphase, and in the hours between the two a break can still be rejoined. The DSB thresholds
are untouched and keep deciding at the gate.

It was tried first because it is far cheaper than proposal C and predicts the same sign. **It
explains 5% of the gap**: 800 cells, `include_residual_breaks = true`, SF 0.1650 -> 0.1862 (0.3
sigma), excess acentric fragments 2.19 -> 1.93, multicentrics and rings unmoved (they rest on
junctions already formed, which waiting does not undo). The ~6 h between the gate and the exit repair
~15% of the open breaks at a t50 of 25 h, and that is all it buys. **So the deficit belongs to C**:
what kills is that the cell reaches the transition with open breaks at all.

Two side effects worth knowing. No cell escaped unjudged -- 0 of 800 end without dividing, against
668 in gate mode -- so the rise is real repair and not cells eluding the criterion; on a shorter grid
it could be. And **the coincidence between dying and not dividing disappears**: every dead cell has
now completed at least one mitosis, so divisions per cell go from 0.46 to 1.35 with almost no extra
survivors, and the colony criterion stops tracking survival.

**`mitosis_exit` is now the default**, and the earlier reasoning here ("not worth shifting the
reference") was wrong twice over: the instant is mechanistically right, and the parameter is read
**only in `aberrations` mode**, so changing it touches no calibration, neither production INI and
none of the five AuNP scenarios. Verified: the production regression passes unchanged in both
models. The reference it does shift is two diagnostic runs, re-run here. `g2m_gate` is kept.

| 800 cells, `large_fragment_mbp` = 3 | gate | **exit from M (new default)** |
|---|---|---|
| SF, `include_residual_breaks = true` | 0.1650 +- 0.0467 | 0.1862 +- 0.0498 (7.5 sigma from 0.56) |
| SF, `= false` | 0.5225 +- 0.0467 | **0.5262 +- 0.0505** (0.67 sigma) |
| excess fragments/cell, true / false | 2.19 / 0.31 | 1.93 / 0.29 |
| divisions/cell, true / false | 0.46 / 1.69 | 1.35 / 2.17 |
| never scored | n/a | **0 of 800** in both |

**The safeguard that the new default needs**: a cell that never reaches M is never scored and so
survives by default. `RunManager.nAberrationScorings` counts the verdicts actually read, the stats
summary prints how many cells were never scored, and it **warns above 5%** that such survival is
cells escaping the criterion rather than cells repairing. Zero on this grid; not necessarily on a
shorter one or at a lower dose rate.

### Per-class lethality (2026-12-28)

`cellparams['pLethalMulticentric']`, `['pLethalRing']`, `['pLethalAcentric']` (INI
`[mitotic_catastrophe] p_lethal_multicentric` / `_ring` / `_acentric`), **all 1.0 by default**, which
is the original rule, "any aberration kills", and **draws no random number at all** so the stream is
untouched. Verified bit-identical, 6 cells, both models.

They exist because the three classes behave very differently when transmitted, while the original
rule treated them alike -- and this model has no progeny, so transmission is invisible to it. A
multicentric or a ring forms an anaphase bridge and is lethal at the first or second division, so
killing the founder is approximately right. An acentric fragment is lost at the first anaphase and
leaves the **daughters deleted, not dead**, which is much the weakest of the three assumptions and is
also the dominant term: 1.93 of the 2.25 aberrations per cell with `include_residual_breaks = true`.
So `pLethalAcentric` is the continuous version of what that binary does.

Each aberration is judged **once over the cell's life, not once per mitosis** (a high-water mark per
class in `_ScoreKaryotype`). Re-drawing per mitosis would make lethality depend on the number of
divisions, which is the defect `per_misrejoin` exists to avoid; and the count can fall when a
residual break is finally rejoined, which must not hand out fresh chances to die.

Measured, 80 cells x 3, residual breaks included, the other two classes at 1.0:

| `p_lethal_acentric` | SF | divisions/cell | excess fragments |
|---|---|---|---|
| 0.00 | 0.7083 +- 0.0295 | 2.64 | 0.65 |
| 0.05 | 0.6375 +- 0.0445 | 2.48 | 0.93 |
| **0.10** | **0.5750 +- 0.0468** | 2.30 | 1.10 |
| 0.20 | 0.4792 +- 0.0471 | 2.05 | 1.43 |
| 0.50 | 0.3167 +- 0.0328 | 1.64 | 1.73 |
| 1.00 (default) | 0.1862 +- 0.0498 (800) | 1.35 | 1.93 |

**The implementation checks itself** at `p = 0`, where only multicentrics and rings kill: 0.18 + 0.17
= 0.35 per cell, so Poisson predicts 1 - exp(-0.35) = 0.295 and the measured mortality is 0.2917.
Agreement to 0.004 confirms the draw-once bookkeeping.

**The aberration columns are NOT comparable between rows**: they are read when the cell stops being
simulated, so a high `p` kills early, while residual breaks are still numerous, and a low one lets
the cell survive and repair them. That is why excess fragments *rise* with `p`.

**Do not fit `pLethalAcentric` yet, and the reason matters.** With residual breaks included its 1.93
excess fragments are not completed deletions at all -- they are chromosomes still broken, since the
term falls to 0.29 without them. Fitting it in that configuration measures the probability that an
*open break at mitosis* kills, not that losing an acentric fragment ends the lineage, and 0.10 is not
a defensible value for the former: an open break at anaphase gives a bridge or a loss. The coherent
reading is that 0.10 is **compensating for the absence of proposal C**: with a checkpoint that held,
the cell would reach mitosis with ~0 open breaks and `p = 1` would be right.

Note also that there are now **two configurations that land by different routes**, and one datum
cannot distinguish them: no residual breaks with `p = 1` gives 0.5262 (0.67 sigma, no continuous
parameter fitted) and residual breaks with `p = 0.10` gives 0.5750 (0.3 sigma, one fitted). The three
probabilities are therefore left at 1.0 and used as instrumentation.

### What this does to the clonogenic mapping

Scoring after the division removes the coincidence that `CLAUDE.md` records between dying and not
dividing: every dead cell has now completed at least one mitosis. **That breaks a shortcut, not the
mapping.** The assay scores reproductive capacity, so the observable was always
`alive AND completed divisions >= N`, which is what `min_completed_mitoses` implements and which is
unchanged in form -- a dead cell is excluded by the first condition however many divisions it made.
What stops working is reading survival off the mean division count, since that average now mixes in
divisions of cells about to die.

Two obstacles remain, and the second is made worse by P4:

- **The grid is too short**, which is only cost: 50 cells needs 5.6 divisions = 367 h against the
  312 h the grid runs, so `min_completed_mitoses` cannot be set to what the assay actually demands.
- **The model has no progeny.** It simulates one cell that cycles, not a colony that grows:
  daughters are never instantiated, so aberrations are not transmitted. A dicentric in the founder
  causes no breakage-fusion-bridge in its descendants. Under a misrejoin-count criterion `q` stood in
  for the whole lineage; under an aberration criterion this matters a great deal, because the
  dicentric is precisely the lesion whose lethality is inherited and amplified across divisions. So
  **P4 makes the absent progeny a first-order problem.** Note also that `per_mitosis` had a crude
  surrogate for transmission -- re-drawing lethality each mitosis makes k mitoses equivalent to k*M
  misrejoins -- and both `per_misrejoin` and `aberrations` give it up in exchange for being right
  about when the aberration is created.

### Relocated ends

A rejoining failure (P3, or P3b in `foci_cycle`) relocates the ends, and the karyotype needs a
*position* for the new site, not just a chromosome. `RunManager._RelocateFailedEnd` draws one
uniformly along the destination chromosome and records it on the track; the destination chromosome
thereby acquires a cut whose other side is left free, which `ClassifyAberrations` emits. **The draw
happens only when the aberration mode is active**, so every other configuration keeps its random
stream, and the earlier P3 measurements reproduce exactly.

## Chromosome reassignment of a declared repair failure (2026-12-27)

`dsbparams['reassignChromosomeOnFailure']` (INI `[repair] reassign_chromosome_on_failure`),
**default false**. Only `foci_cycle` is affected, because it is the only model that reports its own
failures through the `misrepaired` matrix; `standard` and `foci_nocycle` return `None` there and the
core **warns** that the key is being ignored.

It exists because `foci_cycle`'s measured f = 0.000 (0 of 1336 misrejoins over 800 cells) **was
bookkeeping, not biology**. `RepairThroughCycle` draws failure per focus with
`pMisrepair * complexity/2` without consulting which ends formed the focus, so the typical event is
the correct pair flagged as failed - 61 of 68 instrumented events share a `DSBid`. Both ends then
sit on the same chromosome by construction, and `_RegisterMisrepair` labelled every one of them
intra-chromosomal. What that model calls a misrejoin is a MEDRAS-style rejoining failure in
disguise, and a failure relocates the ends: the new site lies on another chromosome with probability
`interChromRateOnFailure` (0.1348, as P3 uses). `RunManager._RegisterDeclaredFailure` draws it.

**This is not P3 applied to `foci_cycle`.** P3 draws the failure itself, which that model has
already drawn; turning both on would count the same physics twice with two parameters. It adds no
misrejoin, changes no lethality and changes no kinetics - the events were already counted, already
weighted and already `MISREPAIRED`. It only moves them out of the intra-chromosomal column, so **`q`
does not need recalibrating**. The draw does advance the random stream, so a run with it on is not
bit-identical; any movement in SF is stream noise, not mechanism.

Both counters are reported as `misrepair_declaredfailure` and
`misrepair_declaredfailure_interchromosome`, and are a **subset** of `misrepair_total`, where P3's
are an addition to it. The driver removes both from the denominator of `f`, which counts geometric
exchanges alone, and weights a reassigned failure as one junction (x 0.5), not as half of a
reciprocal pair.

**Measured, `foci_cycle`, 800 cells each, `q` unchanged at M_half = 2.3:**

| | off (default) | on |
|---|---|---|
| misrejoins/cell | 1.67 | 1.59 (1.12 sigma apart: stream noise) |
| of which declared failures | - | 1.40 (**87.9%**) |
| of which binary exchanges | 1.67 (miscounted) | 0.19 |
| interchromosomal/cell | 0.00 | 0.19 |
| implied dicentrics | 0.00 | **0.09** |
| SF | 0.5625 +- 0.0306 | 0.5837 +- 0.0536 (**0.34 sigma**) |

Everything predicted holds: the total is unchanged, survival moves by a third of a sigma, so the
calibration of `misrejoins_at_half_lethality = 2.3` stands, and the interchromosomal count is exactly
the draw, 1.40 x 0.1348 = 0.189 against 0.19 measured. The 87.9% matches the 61 of 68 found by
instrumenting one cell.

Two things the reclassification reveals, and the second is the more important:

- **`foci_cycle` produces almost no binary exchanges at all**: 0.19 per cell once the failures are
  separated out, against 8.03 in `standard`. Its proximity pairing hardly ever puts ends from two
  different DSB in one focus, so what looked like 1.67 misrejoins per cell was 88% failures.
- **Its exchange deficit is far worse than `standard`'s**, not better: 0.09 dicentrics against a
  published 0.35-0.70, a factor 4-8 short, where `standard` sits at 0.18 and a factor 2-4 short. The
  option does not close that gap, it makes the gap **visible and measurable** where before there was
  a structural zero. `f` is still reported as 0.000 for this model, which is now correct rather than
  an artefact, but it rests on a denominator of 0.19 misrejoins per cell and means little.

### The two warnings for parameters a model ignores

`DSBRepairModel.SetParameters` now warns (`RuntimeWarning`, not an error: the value is legal, it
simply has no effect) when

- `pairingMode != 'greedy'` with any model but `standard`. The foci models choose which ends share
  a focus with their own greedy loop over `GetFociFormationProbability`, so the run silently behaves
  as if it were `greedy`. A whole sigma scan could have been run that way and the output would have
  looked like a result.
- `reassignChromosomeOnFailure` with any model but `foci_cycle`, which is the only one that produces
  a `misrepaired` matrix. In the other two every misrejoin already pairs ends from different DSB, so
  there is no declared failure to reassign; `p_fail_isolated` is the mechanism there.

## The repair kinetics are NOT too slow (2026-12-28)

The candidate left standing after proposal C failed, and it is **refuted**. Measured by delivering the
same 3.55 Gy in 3 minutes instead of 24 hours (`examples/scans/acute.ini`, 20 cells x 2, `standard`):

| t (h) | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 24 | 48 | 96 |
|---|---|---|---|---|---|---|---|---|---|---|
| DSB | 131.9 | 62.7 | 34.5 | 21.0 | 11.2 | 7.8 | 6.0 | 4.5 | 2.7 | 1.4 |
| fraction | 1.000 | 0.475 | 0.261 | 0.159 | 0.085 | 0.059 | 0.045 | **0.034** | 0.020 | 0.011 |

**t50 = 1.95 h, t25 = 3.11 h, t10 = 5.33 h**, and 3.4% residual at 24 h. Against the literature that
is **fast, not slow**: published residual foci at 24 h after a comparable dose run to 10-20% of the
initial count, and this line is reported to persist *more* than normal breast epithelium, not less.
The quoted fractions are relative to the 1 h point, and with a fast component of t50 = 0.96 h that
point is already past half of the fast repair, so the true residual relative to the initial yield is
smaller still.

The two rates are a fast component at t50 = 0.96 h and a slow one at **19.25 h**, selected by
`Complexity <= 4` on both ends. The 19.25 h is within a factor 1.4 of the 13.9 h that a
bi-exponential fit to foci data gives for the slow component, and the residual at 24 h implies a
complex fraction near 8%, at the low edge of the 10-25% heterochromatic share reported for the slow,
ATM-dependent phase. Nothing here is out of range.

**And the protracted figure is consistent with it, which closes the loop.** The t50 of 25 h quoted
elsewhere in this file is a property of the 24 h *delivery*, not of repair. At the decisive instant,
a median 60 h and so ~36 h after the last damage arrives, the acute curve predicts ~2.5% of the 132
DSB induced, i.e. 3.3 breaks; the protracted runs carry 4.83 open ends, i.e. 2.4 DSB. The residual
damage that the aberration criterion punishes is therefore **real and correctly modelled**, not an
artefact of slow kinetics.

### Where that leaves the discrepancy, and it revises what this file said

With the kinetics validated and the checkpoint exonerated, what is left is the step from residual
damage to lethality. The model carries ~2.4 open DSB into mitosis, which is what the literature would
also expect, and the criterion then kills essentially every cell that carries one. That is the part
with no external support.

So **the earlier claim that `pLethalAcentric = 0.10` is "compensating for the absence of proposal C"
is now doubtful**: C has been implemented, it does not close the gap, and the residual damage it
would have removed turns out to be what the kinetics genuinely predict. A ~10% probability that an
unrejoined break at mitosis ends the lineage is not obviously wrong -- a break open at the verdict
may still rejoin before anaphase, and a daughter may tolerate the loss. It remains one parameter
fitted to one datum, so it is not evidence; but it is no longer identifiable as a patch for
something else.

One unrelated oddity found while checking this, and NOT fixed: `SSBRepairModel` carries
`rC = 2.247e-16 rep/s` for complex SSB, a half-time of 10^8 years, so complex single-strand breaks
are never repaired. It does not touch the DSB kinetics or the aberration criterion, which is why it
was not chased, but it is almost certainly a fit that collapsed rather than a value.

## Proposal C: the checkpoint that holds (2026-12-28)

`cellparams['checkpointHolds']` (INI `[checkpoint] holds`), **default false**, with `holdPredicate`
(`'arrest_threshold'` default or `'lethality_consistent'`), `maxHoldTimeG1S` / `maxHoldTimeG2M`
(INI in hours, 24 default) and `holdTerminalVerdict` (`Apoptosis` default, `Necrosis`, `Senescence`).
`EvolveOverCycle(..., hold=True)` marks the cell `Held` and **does not reschedule the transition**,
so it stays due and the cell is re-examined every step until the damage clears or the tolerance runs
out. Regression passes bit-identical with `holds = false` in both models.

The hysteresis costs nothing extra: the predicate tests the DSB count **integrated over the
checkpoint's own window** rather than the instantaneous one, so a cell is released only once the
window has been clear. `lethality_consistent` applies at **G2/M only**, because the criterion it is
consistent with is read at mitosis; letting it hold at G1/S too was measured to kill cells through
the G1/S tolerance, which smuggles arrest into a line deliberately configured p53-defective.

Measured, 80 cells x 3, `aberrations` with residual breaks (reference without C: SF 0.1862):

| | `arrest_threshold` | `lc` 24 h | `lc` 72 h | `lc` 240 h |
|---|---|---|---|---|
| SF (alive at end) | 0.1792 | 0.1292 | 0.2083 | 0.4667 +- 0.0680 |
| **SF clonogenic** | 0.1792 | 0.1292 | 0.2083 | **0.3083 +- 0.0412** |
| cells ever held | 12/240 | 208/240 | 208/240 | 208/240 |
| mean hold | 0.1 h | 22.3 h | 57.5 h | **140.7 h** |
| released / tolerance ran out | 12/0 | 22/186 | 54/154 | 91/79 |
| open ends at the verdict | 4.86 | 0.19 | 0.24 | 0.21 |
| excess fragments | 2.22 | 0.10 | 0.12 | 0.12 |

**C does not close the gap, and the four runs say why.**

1. **`arrest_threshold` is inert, exactly as predicted**: 12 of 240 held for 0.1 h, SF unchanged.
   Had C been implemented naively, without the second predicate, it would have produced a false
   negative.
2. **The mechanism works**: the hold empties the residual damage, open ends 4.86 -> 0.2 and total
   aberrations 2.25 -> 0.48. Cells do reach mitosis with clean chromosomes, which was the hypothesis.
3. **The lethality merely moves.** Cells stop dying of mitotic catastrophe and start dying of
   apoptosis from prolonged arrest, and survival rises only as the tolerance is lengthened -- i.e.
   only by no longer killing them for waiting. The answer is then governed by `maxHoldTime`, which
   has **no literature value at all** (section 5.4 of the fate doc), which is the worst place for it
   to live.
4. **The incompatibility, quantified.** Delivering clean chromosomes needs a hold of 140 h on
   average. Published G2 arrests last hours to tens of hours, and section 5.1 has this checkpoint
   releasing with 10-20 DSB still present. Being consistent with the aberration criterion therefore
   demands a non-physiological arrest. The criterion kills with 1 open break; the checkpoint
   literature releases at 15. **One of the two has to give, and C cannot be the one.**

So the excess lethality is not fixable from the checkpoint. Two suspects remain: that residual
breaks are **not** as lethal at mitosis as the criterion assumes (which is what `pLethalAcentric`
parameterises, and what its fitted 0.10 was saying), or that the **repair kinetics are too slow** --
t10 = 78 h is what forces the 140 h hold. The second has never been checked here and is the better
lead, because it is falsifiable against published gammaH2AX and PFGE data for this line rather than
being another free parameter.

### Two defects of my own, recorded because the instrumentation is what caught them

- The five parameters of C were first added to **`DSBRepairModel` instead of `CellModel`** (anchored
  on the wrong comment), so `cell.model.checkpointHolds` did not exist and `getattr(..., False)`
  silently disabled the whole mechanism. Four 240-cell runs measured a configuration without C. What
  caught it was the driver's warning that the hold never fired -- which would otherwise have
  **confirmed the expected conclusion for the wrong reason**, the worst kind of bug.
- Moving the block in at 8 spaces instead of 12 left it ending in `if ...: raise ValueError(...)`,
  which swallowed **every subsequent cell parameter into that branch**: they were assigned only when
  the verdict was invalid. Surfaced as a missing `oxygen_concentration`.
- The never-scored safeguard was computed over a list that **filters out cells with no karyotype**,
  i.e. exactly the cells it exists to count, so it printed "0 of 52" where 119 of 240 had never been
  scored. Fixed to run over every cell and to report how many of them **end alive**, which is the
  number that matters: in `lc 240 h` that is 38 cells alive only because the criterion was never
  applied, and it is the whole difference between SF 0.4667 and the clonogenic 0.3083.

## Sigma, and the genomic separation spectrum (2026-12-27)

`sigma` (INI `[repair] sigma_um`) is the range of the pairing kernel, `exp(-d^2/(2*sigma^2))`, and
is now exposed in the INI. All three DSB models default to 0.25 um; MEDRAS derives its own as
0.04187 x the nuclear radius (`medrasrepair.py:46`), i.e. **0.195 um** for this 4.65 um nucleus.
`InteractionRadius` is 1e8, so sigma is the only range parameter.

Measured, `standard`, 80 cells x 3 repeats per point, P2 and P3 off, q left at 9.0:

| sigma (um) | misrejoins/cell | interchromosomal | f | implied dicentrics | SF |
|---|---|---|---|---|---|
| 0.195 (MEDRAS) | 7.41 | 0.31 | 0.042 | 0.08 | 0.5917 +- 0.0482 |
| **0.25 (default)** | 7.96 | 0.67 | 0.084 | 0.17 | 0.5542 +- 0.0059 |
| 0.30 | 8.88 | 1.20 | 0.135 | 0.30 | 0.5708 +- 0.0412 |
| 0.35 | 10.03 | 1.85 | 0.184 | 0.46 | 0.5417 +- 0.0328 |
| 0.40 | 11.18 | 2.57 | 0.230 | 0.64 | 0.4667 +- 0.0598 |
| 0.50 | 14.37 | 5.00 | 0.348 | 1.25 | 0.4042 +- 0.0312 |
| 1.00 | 43.23 | 30.94 | 0.716 | 7.73 | 0.0167 |
| 2.00 | 79.47 | 68.15 | 0.857 | 17.04 | 0.0125 |

**The published band, 0.35-0.70 dicentrics, is spanned by sigma 0.33-0.41 um**, and at 0.35 the
survival is still 0.5417 +- 0.0328, i.e. 0.5 sigma from the 0.56 it is calibrated against. So sigma
reproduces both observables at once. Three things qualify that:

- **The repair kinetics do not constrain sigma at all**: t50 of the DSB count is 25 h for every
  value from 0.195 to 2.0, and t10 wanders between 72 and 90 h without order. Only the standing
  peak moves, 15.5 to 14.5 DSB between 0.25 and 0.50.
- **The leverage is extreme**: 0.25 to 0.50 multiplies the dicentrics by 7.4. Fitted against a band
  a factor 2 wide, sigma is determined no better than about +- 0.04 um.
- **MEDRAS's own scaling points the other way**, to 0.195 um and 0.08 dicentrics. One cannot both
  import its pairing as calibrated and raise its range by 80 %.

### What the extra misrejoins actually are

Instrumented over 40 cells per sigma, recording both chromosomes, both `BasePairID` and the spatial
separation at the moment of joining (chromosome sizes from the SDD header):

| genomic separation | sigma 0.25 | sigma 0.35 | added |
|---|---|---|---|
| < 1 kbp | 138 | 137 | -1 |
| 1-10 kbp | 44 | 45 | +1 |
| 10-100 kbp | 14 | 15 | +1 |
| 0.1-1 Mbp | 46 | 47 | +1 |
| 1-10 Mbp | 15 | 28 | **+13** |
| > 10 Mbp | 21 | 40 | **+19** |
| interchromosomal | 37 | 78 | **+41** |
| total | 315 | 390 | +75 |

**Every one of the 75 extra misrejoins lands above 1 Mbp or on another chromosome**; the
near-neighbour bins are flat to within one count. So raising sigma in this range does not
manufacture more local deletions, it extends the long-range tail, which is exactly the population
the model was short of. The fraction of intra-chromosomal events at or beyond MEDRAS's 3 Mbp
`largeDelSize` goes from 10.8 % to 18.3 %, against the 24.26 % `largeDelRate` MEDRAS assumes.

The spatial reach grows as expected: median separation at joining 67 -> 113 nm, maximum 768 ->
1065 nm, against a relative rms displacement between two ends of 0.16 um at 24 h and 0.58 um over
the whole run.

**The TOPAS geometry does model chromosome territories**, at least partly: within one chromosome the
spatial and genomic separations correlate, Spearman +0.47 at sigma 0.25 and +0.64 at 0.35, with
median spatial separation 41 nm for sub-kbp pairs and 340-419 nm for those beyond 1 Mbp. So the
long-range events are genuinely reaching across a territory rather than exploiting a random layout.

### The same scan with proportional pairing, and the decisive run

The obvious hypothesis was that the gap between MEDRAS's 0.195 um and the ~0.35 um needed here was
an artefact of greedy pairing: the greedy rule always takes the most probable free partner, which at
d ~ 0 is the correct one, so it would need a large sigma before a distant neighbour can ever win.
**Refuted.** With `pairing_mode = proportional` (80 cells x 3 repeats, P3 off, q at 9.0):

| sigma (um) | misrejoins/cell | interchromosomal | f | dicentrics | f, greedy | dicentrics, greedy |
|---|---|---|---|---|---|---|
| 0.195 | 8.50 | 0.44 | 0.051 | 0.11 | 0.042 | 0.08 |
| 0.25 | 9.39 | 0.76 | 0.081 | 0.19 | 0.084 | 0.17 |
| 0.30 | 10.56 | 1.44 | 0.137 | 0.36 | 0.135 | 0.30 |
| 0.35 | 11.62 | 2.07 | 0.178 | 0.52 | 0.184 | 0.46 |

**f is the same in both modes at every sigma.** Proportional pairing raises the number of misrejoins
by 15-20 %, so the band is crossed at sigma 0.30-0.34 instead of 0.33-0.41, but that is a small
shift, not the factor 1.8 needed to reach 0.195. `f(sigma)` is a property of sigma and of the
nuclear geometry, nearly independent of the pairing rule, which is what P2 alone had already
suggested at a single sigma.

**The decisive run**: all three MEDRAS constants at once, proportional pairing + sigma 0.195 +
`p_fail_isolated` 0.0146, gives **0.27 dicentrics** and SF 0.4542. It covers 76 % of the way from
0.18 to the lower edge of the band but does not enter it.

The likely reason, and it matters for any further borrowing: **sigma is not a transferable
biophysical constant, it is entangled with the nuclear geometry model**. MEDRAS's 0.04187 x nuclear
radius was fitted against aberration yields inside its own chromosome layout; the geometry here is
TOPAS's cell-colony model, whose territories have their own scale. A rate per event, such as
`p_fail_isolated`, transfers; a length that only means something relative to a geometry does not.

### The conversion to dicentrics carries a factor 4, and the conclusion turns on it

`interchromosomal misrejoins -> dicentrics` currently divides by 2 (two reciprocal junctions per
exchange) and by another 2 (about half of interchromosomal exchanges being asymmetric, i.e.
dicentric rather than translocation). Those two factors are as uncertain as sigma itself:

| configuration | interchromosomal/cell | inter/4 | inter/2 | inter | in band 0.35-0.70 |
|---|---|---|---|---|---|
| greedy 0.25 (**current default**) | 0.67 | 0.17 | 0.33 | 0.67 | with inter |
| proportional 0.195 (MEDRAS sigma) | 0.44 | 0.11 | 0.22 | 0.44 | with inter |
| proportional 0.195 + P3 (all MEDRAS) | 0.79 | 0.27 | 0.39 | 0.79 | with inter/2 |
| proportional 0.30 | 1.44 | 0.36 | 0.72 | 1.44 | with inter/4 |
| greedy 0.35 | 1.85 | 0.46 | 0.93 | 1.85 | with inter/4 |

With the estimator used throughout, sigma ~ 0.33 is needed; dropping the asymmetry factor, the full
MEDRAS configuration suffices; counting every interchromosomal junction as one exchange, **the
current default configuration is already in the band**.

So **the exchange deficit may be in the estimator rather than in the model**. The factor 2 for the
two reciprocal junctions is checked (`standard` does produce both), but the 0.5 comes from a
translocation-to-dicentric ratio near unity measured in acute exposures of normal-karyotype
lymphocytes, and this line is aneuploid with 46 chromosomes of very unequal size. That 0.5 cannot be
defended here to better than a factor 2. **Fixing the estimator comes before fitting sigma**: as it
stands the supposed deficit and the uncertainty of the converter are the same size, and fitting
sigma against a band whose mapping has a factor 4 of slack moves the arbitrariness rather than
removing it.

### Correction to what was written here before

"The misrejoins pair neighbouring DSB with a median genomic separation below 0.001 Mbp" is true of
the **median** but hides a bimodal distribution: already at sigma = 0.25, half the intra-chromosomal
events are sub-kbp and 7.6 % exceed 10 Mbp, up to 104 Mbp, with a mean of 3.4 Mbp. Likewise
"91 % of what q acts on are small interstitial deletions" should read: ~88-91 % are
intra-chromosomal, of which about half are sub-kbp and ~11 % exceed 3 Mbp. That came from
instrumenting a single cell, which the median summarised fairly and the tail not at all.

## The error bar on a simulated SF

**`sd(all_survival_fractions) / sqrt(Nrepeats)` is the wrong error bar for comparing scenarios,
and it was used in the results report until 2026-12-24.** It understates the uncertainty by about
a factor of two.

The repeats run over the **same** `nCells` damage directories: `tasks = [(rep, ci) for rep in
range(Nrepeats) for ci in cell_indices]`, with `cell_indices` built once outside the loop
(`examples/I125_cellsnp_exposure.py`). Worse, at the 3.55 Gy cap a cell's whole pool is nearly
exhausted -- its 100 runs sum to 3.64-3.81 Gy, so reaching the cap consumes 93-98 of them. The
repeats therefore share almost exactly the same damage and differ only in the repair, diffusion
and fate draws. Their spread measures how precisely the model's answer is known **for that fixed
set of cells**, and it tends to zero as repeats are added.

What separates one scenario from another is that each scenario is a **different** set of 80 TOPAS
cells, and that sampling uncertainty never cancels by repeating. Decompose it from the per-cell
death counts the script already writes (`chronorepair_timeofdeath_*.csv`), with p_i the fraction
of repeats in which cell i died:

    var_between(true) = var(p_i) - mean(p_i(1-p_i))/Nrepeats
    SEM^2 = var_between(true)/nCells + mean(p_i(1-p_i))/(nCells*Nrepeats)

`docs/sf_error.py` does this, and `RunSingleCell`'s driver now prints it in the stats summary with
a warning against the naive figure. Measured on the `standard` control: SEM 0.0239, of which
cell sampling 0.0179 and model stochasticity 0.0159, against 0.0120 for sd/sqrt(10). The cell
sampling term is the larger one, and **more repeats do not reduce it -- only more TOPAS cells
do**. With 80 cells the floor is about 0.018 per point.

Consequences already applied: the largest scenario difference falls from 1.27 to 0.85 sigma (the
null gets stronger, since small bars inflate significance), and the dose-rate effect of
`docs/resultados_I125_nanoparticulas.md` section 11 falls from 2.2 to 1.5 sigma.

## What counts as a colony

The assay scores colonies of >= 50 cells, which at the measured 65 h doubling time needs
log2(50) = 5.6 divisions, or 367 h. The I-125 grid ends at **312 h**, so it allows at most 4.8
divisions, about 28 cells: "alive at the end" already extrapolates by roughly one doubling. The
stats summary now prints that arithmetic, the completed divisions per cell, and how many cells end
alive carrying a lethal misrejoin.

`RunManager.nCompletedMitoses` counts M -> G1 transitions (a purely additive counter, no behaviour
change); `CustomSimulator.RunSingleCell` returns it as `completed_mitoses`, alongside
`lethal_misrepair_pending` from `nLethalMisrepair`. Two INI keys under `[clonogenic]` use them:
`min_completed_mitoses` (default 0) and `exclude_pending_lethal` (default false), both inert at
their defaults.

**Measured on the I-125 configuration, both change nothing**, and the reason is worth knowing:
death and failure to divide almost perfectly coincide. Alive cells complete 2.92 divisions on
average (min 2, max 4, none with zero); dead cells complete 0.05, with 40 of 42 never dividing. No
cell at all ends alive with a lethal misrejoin pending. The gate is not dead code --
`min_completed_mitoses = 3` drops the clonogenic fraction from 0.4750 to 0.3375 -- it simply does
not bite here.

What the numbers do show is that a survivor reaches only about **8.5 cells**, far short of the 50 a
countable colony needs. Raising `min_completed_mitoses` to the real 5.6 is meaningless until
`[time] schedule_h` extends past ~370 h.

## When the mitotic-catastrophe die is cast

`cellpars['mitoticCatastropheMode']` (INI: `[mitotic_catastrophe] mode`) chooses this; both modes
use the same `p = 1-(1-q)^M`, where M is the cumulative misrejoin count and `q = p_lethal_misrepair`.

- `'per_mitosis'` (**default**, and what every run before the option did): `CheckpointG2M` draws
  afresh each time a G2/M verdict is applied. Since `1-[(1-q)^M]^k = 1-(1-q)^(M*k)`, a cell that
  reaches mitosis k times is judged as if it carried `k*M` misrejoins, so lethality depends on how
  often it divides. Measured on the I-125 configuration: 1.80 mitoses plus 0.45 fatal verdicts per
  cell, so k = 2.25 (max 5), which turns a configured half-lethality of 8.5 misrejoins into about
  3.7 in effect.
- `'per_misrejoin'`: `RunManager._RegisterMisrepair` draws once per misrejoin, as it forms, and
  `CheckpointG2M` then returns `MitoticCatastrophe` iff the cell carries a lethal one. The verdict
  is deterministic, so re-evaluating it adds nothing, and `p = 1-(1-q)^M` holds once over the
  cell's life whatever its number of divisions. This is also the mechanistically right order: the
  aberration is created when the ends are misrejoined, not when the cell divides. In this mode
  `CheckpointG2M` raises `ValueError` if `lethalMisrepair` is not supplied, rather than silently
  making every cell immortal.

Measured over 240 cells on identical seeds: hard threshold `M > 8.5` (the original upstream rule)
SF = 0.600, `per_mitosis` SF = 0.204, `per_misrejoin` SF = 0.592. Halving the doubling time, which
roughly doubles the number of mitoses, drops SF by 50% under `per_mitosis` (0.2125 to 0.1062) but
only 15% under `per_misrejoin` (0.600 to 0.5125), the remainder being the other effects of a shorter
cycle. **Switching mode changes the lethality a great deal and needs `q` recalibrating.**

The other fates are still hard thresholds on the unrepaired DSB count, in both modes.

## The lesion-admission window

`InitializeNewTracks` turns a lesion into a track when its `particletime` falls in
`(CurrentTime - ElapsedTimeStep, CurrentTime]`. That window must be the interval just closed, so
that consecutive steps tile the time axis exactly. Using `CurrentTimeStep` there instead - the
interval still ahead - breaks the tiling at every change of resolution, measured on three grids:

| Time grid | `CurrentTimeStep` | `ElapsedTimeStep` |
|---|---|---|
| Uniform | no gap, no overlap | same |
| Coarsening, e.g. 1 h then 3 h | overlap: lesions admitted **twice** | clean |
| Refining, e.g. 12 h then 1 h | gap: lesions **never admitted**, silently lost | clean |

The refining case loses input damage without any error, which is why this is treated as a data-loss
defect rather than a modelling choice. `Clock._validateTimePoints` asserts the tiling at
construction, so a regression here fails loudly instead of quietly changing the physics; it also
rejects a grid that is not strictly increasing, which would otherwise zero every repair probability
through `1 - exp(-rate * dt)`.

This is a separate matter from which interval the repair and diffusion processes integrate over.
On the I-125 script's grid the admission window change alone is a no-op: verified bit-identical
over 800 cells, because the last lesion arrives at 20.9 h and both resolution changes (48 h, 120 h)
fall long after it. The measured difference between `CurrentTimeStep` and `ElapsedTimeStep` in that
script comes entirely from the step length handed to the repair and diffusion models.

## Notes

- `ChronoDNARepair/__init__.py` star-imports every submodule except `custom_simulator`, so import that one explicitly.
- Length units: microns (for example `nucleusMaxRadius = 4.65`). Time: seconds inside the simulator, hours in output curves.
- `config.py` (`Config`) reads `key: value` text files but is not used by the examples.
