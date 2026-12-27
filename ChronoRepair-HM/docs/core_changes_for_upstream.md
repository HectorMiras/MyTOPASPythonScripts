# Changes to the ChronoDNARepair core

Fork: `ChronoRepair-HM`, a local fork of `ChronoDNARepair` (A. Bertolet). This document covers
**only the package itself** (`ChronoDNARepair/`); the driver code for the I-125 experiment is
described in `i125_experiment_implementation.md`.

Baseline for the comparison is the state of the fork on 2025-09-22, before the current round of
work; changes made here are marked `-- HM` in the source. Files touched:

| File | Nature of the change |
|---|---|
| `repair/processes.py` | 4 defect fixes, 1 renamed model, probabilistic mitotic catastrophe |
| `repair/running.py` | 2 defect fixes, time-step semantics, 4 new counters, checkpoint integration |
| `repair/models.py` | 1 defect fix, 4 new parameters |
| `induction/damage.py` | matplotlib backend fix, 3.7x speed-up, bit-identical |
| `repair/custom_simulator.py` | local addition, not upstream: see the experiment document |

`repair/tracking.py`, `repair/output.py`, `induction/SDD.py`, `config.py` and `__init__.py` are
unchanged.

Every statement below about behaviour was obtained by instrumenting a run, not by reading the code.
All new parameters default to the previous behaviour, and the three "no behaviour change" items
were checked for bit-identical output (same fate, cause, time of death and SHA-256 of every DSB
curve over 80 cells).

---

## 1. Defect fixes

### 1.1 One break end could enter two accepted pairs (all three DSB repair models)

`DSBRepair.RepairStandard`, `RepairThroughFoci`, `RepairThroughCycle` (`processes.py`).

The deduplication loop that keeps a break end from being used twice cleared the matched partner's
**row** (`fociformed[repj, :]`), so that end could not be used again as a *first* index, but it
never cleared the partner's **column**, so a later `i` could still pick it as a *second* index. It
also never checked whether `i` itself had already been taken by an earlier end. `DoDSBRepair` then
set a track's status twice and appended two entries to `repairedList` / `misrepairedlist`.

Fixed with an explicit `matched` vector; each end keeps only its most probable partner among those
still free.

Measured, `RepairStandard` with real damage, 80 cells: **71 of 550 misrejoins were spurious
(12.9 %)**, affecting 45 of 80 cells, though they were only 1.1 % of all accepted pairs. Since the
mitotic-catastrophe probability is driven by the misrejoin count, the effect on survival is
disproportionate to the fraction of pairs involved. On 2000 synthetic matrices of up to 24 ends:
2139 doubly-used ends before, **0 after** (those matrices are far denser than real break-end
geometry, so their 18 % spurious-pair rate is not a prediction for a real run).

### 1.2 `RepairThroughFoci` could never repair anything (`foci_nocycle`)

`RepairFoci` is created with `status = 'Notformed'`. `RepairThroughFoci` promoted it to `'Ongoing'`
neither at creation nor in the repair loop, unlike its sibling `RepairThroughCycle`, which does
both. The repair test requires `'Ongoing'`, so no focus ever repaired: break ends were locked into
foci (`IsFixed`), the DSB count never fell, and every cell died of necrosis.

Measured before the fix: **SF = 0.0000**, with all 158 foci of an instrumented cell at
`'Notformed'` although every one had its formation time inside the step. Fixed by copying the
sibling's two-line promotion.

### 1.3 `sigmaDistance` default of 0 (`models.py`, `foci_nocycle`)

`DSBRepairModel` for `foci_nocycle` defaulted `sigmaDistance` to `0.`, which is not a width but an
unset value. `GetFociFormationProbability` computes `exp(-d^2/(2*sigma^2))`; numpy does not raise
on the division, so every formation probability was silently 0 (NaN at `d = 0`). Set to 0.25 um,
the value the other two models use.

### 1.4 Missing `return` in the MMEJ fallback (`processes.py`, `foci_cycle`)

In `GetRepairMechanism`, the S/G2 branch computed the MMEJ probability and then fell through to
`return 0`: when HR and NHEJ both failed their draws, no mechanism was chosen and no focus formed,
even though MMEJ should have been tried. The G0/G1 branch has the same three lines followed by the
return that was missing here. Also in the same method, `if stage == 'M'` compared the integer stage
against a string; it now compares against the module constant `M`.

Items 1.1-1.4 are why `foci_nocycle` and `foci_cycle` had, as far as can be told, never produced a
usable result. They now run; they are **untested, not validated** (one 80-cell run each).

### 1.5 Mutable default argument leaked between simulators (`running.py`)

`RunManager.__init__(..., outputs=[DSB, FOCI, MISREPDSB, SSB, BD, SURVIVAL])` shared one list
across all instances, and `DoDSBRepair` removes `FOCI` from it when the repair model produces no
foci. Measured over three simulators built in one process: the first behaved differently from the
rest. `outputs` now defaults to `None` and the manager keeps its own copy.

### 1.6 `_checkPosWithinNucleus` returned `None` on its success path (`running.py`)

The function returned `False` outside the nucleus and fell off the end otherwise. It works only
because its single caller tests `is False`; any `if _checkPosWithinNucleus(p):` would have been
always false. An explicit `return True` was added.

### 1.7 A library forcing an interactive matplotlib backend (`induction/damage.py`)

`matplotlib.use('TkAgg')` at import time overrode `MPLBACKEND` and any `matplotlib.use()` call made
by the importing script, so `plt.show()` blocked for ever on headless or batch runs. The backend is
now selected only if the caller has not selected one, and an interactive one only when a display is
actually present. `import tkinter` was removed (it was unused and pulls in a hard dependency).

---

## 2. What this does to each model

**No new model was introduced.** The three DSB repair models, the cell-cycle model and the two
diffusion models are the upstream ones; what changed is that two of the three DSB models now work,
that the mitotic-catastrophe rule inside `CellEvolution` became probabilistic, and that one
diffusion model was renamed to match what it does (§4.3). The model *names* are unchanged except
`'subdiffusion'` -> `'free_fixedends'`, which keeps a deprecated alias.

### 2.1 How the three DSB repair models differ

| | `standard` (`RepairStandard`) | `foci_nocycle` (`RepairThroughFoci`) | `foci_cycle` (`RepairThroughCycle`) |
|---|---|---|---|
| Pairing of ends | by proximity: `exp(-d^2/(2 sigma^2))`, sigma = 0.25 um | by proximity, same kernel and sigma | by proximity, same kernel and sigma |
| Repair unit | the accepted pair, repaired directly | a focus, cleared at a rate set by complexity | a focus, with pathway (NHEJ / HR / MMEJ) chosen by cycle stage and chromatin |
| Source of misrepair | geometric: any accepted pair whose ends come from different DSB | geometric, same rule | `pMisrepair * complexity/2`, drawn per focus |
| `misrepaired` returned to `RunManager` | `None` | `None` | matrix |
| Cycle stage used | no | no | yes (pathway choice) |

Two points follow from the third row and matter when reading any output. In `standard` and
`foci_nocycle` a misrejoin is genuinely a wrong pairing — `RunManager.DoDSBRepair` declares one when
an accepted pair's ends carry different `DSBid` — so it can be classified by chromosome (§5). In
`foci_cycle` the failure is drawn per focus **without looking at which ends formed it**, so what it
reports as a misrejoin is largely a repair *failure* of the correct pair, and its chromosome
breakdown is a structural zero. And because `standard` and `foci_nocycle` return
`misrepaired = None`, `chromosomeAberrations` is never populated under them, which makes one branch
of `CheckpointG2M` unreachable (§7).

### 2.2 State of each model, before and after

`standard` is the only model any result here rests on, and it is **untouched** by this work except
for the deduplication fix (§1.1); it was verified unchanged across the rest (SF 0.5625 and 1.90
divisions per cell, before and after). The other two had never produced a usable result: four
separate defects had to be fixed before they ran at all.

| Model | Before | After | SF, 80 cells | divisions/cell | deaths |
|---|---|---|---|---|---|
| `standard` | working; 12.9 % of misrejoins spurious (§1.1) | working, no spurious pairs | 0.5625 | 1.90 | 35 MC |
| `foci_nocycle` | **SF 0.0000**, every cell necrotic: no focus could ever repair (§1.2) and every formation probability was 0 or NaN (§1.3) | runs | 0.6875 | 2.36 | 25 MC |
| `foci_cycle` | no mechanism chosen when HR and NHEJ both failed their draws (§1.4); stage compared against a string | runs | 0.7750 | 2.81 | 9 MC + 9 apoptosis |

The three SF values come from one 80-cell run each at a common `q`, before any recalibration. They
are reported to show that the foci models now produce something plausible, **not** as a comparison
of the models: they are **untested, not validated**, and one 80-cell run each is all the evidence
there is.

`foci_cycle` has since been calibrated against the same control point as `standard`
(`misrejoins_at_half_lethality` 2.3 instead of 9.0, i.e. q = 0.2602 instead of 0.0741), giving
SF = 0.5625 +- 0.0306. **`q` is not transferable between the models**: `standard` carries a median
of 8 misrejoins at the decisive step and `foci_cycle` 2, so each of the latter's has to be ~3.5x as
lethal; using one model's `q` with the other moves survival by about 0.18. The two also split their
deaths differently — `standard` kills only by mitotic catastrophe, `foci_cycle` by mitotic
catastrophe and apoptosis (216 / 134 over 800 cells), because its faster repair leaves a DSB count
the G2/M apoptosis threshold can still reach.

Remaining oddity, not fixed: `RepairThroughFoci` sets `repairPathway = 'NHEJ'` as a string where
`RepairThroughCycle` uses the integer constant. Inert, because `foci_nocycle` never branches on the
pathway.

### 2.3 The cell-fate model

`CellEvolution` keeps its structure — G1/S and G2/M checkpoints, hard thresholds on the unrepaired
DSB count for necrosis, apoptosis and arrest, tested in that order. Two things changed:

- Mitotic catastrophe went from a hard threshold on the misrejoin count to a draw against
  `p = 1-(1-q)^M`, with a choice of when the draw is made (§4.1). This is the only fate rule that is
  no longer a threshold.
- The checkpoints can now compare a time-weighted mean of the DSB count over a window instead of the
  instantaneous value (§4.2). The default, 0, is the instantaneous value.

Both default to the previous behaviour. No stage, transition or checkpoint ordering was changed.

---

## 3. Time-step semantics

`Clock.CurrentTimeStep` returns the interval that *starts* at the current time point, i.e. the one
still ahead. It was used for repair, diffusion and lesion admission, all of which act over the
interval that has just *ended*. The two coincide on a uniform grid and differ wherever a custom
list of time points changes resolution.

Added `Clock.ElapsedTimeStep` (the interval that just ended) and switched `InitializeNewTracks`,
`DoDiffusion`, `DoDSBRepair`, `DoSSBRepair` and `DoBDRepair` to it.

For lesion admission this is a data-loss issue, not a modelling preference. `InitializeNewTracks`
admits a lesion whose `particletime` falls in `(CurrentTime - step, CurrentTime]`; those windows
must tile the time axis exactly:

| Time grid | with `CurrentTimeStep` | with `ElapsedTimeStep` |
|---|---|---|
| Uniform | no gap, no overlap | same |
| Coarsening (1 h then 3 h) | overlap: lesions admitted **twice** | clean |
| Refining (12 h then 1 h) | gap: lesions **never admitted**, silently lost | clean |

`Clock._validateTimePoints` was added, and asserts the tiling at construction, so a regression here
fails loudly. It also rejects a grid that is not strictly increasing, which would otherwise zero
every repair probability through `1 - exp(-rate * dt)` and make the diffusion step NaN, with no
error anywhere.

On the I-125 schedule the admission change alone is a no-op (verified bit-identical over 800 cells:
the last lesion arrives at 20.9 h, both resolution changes fall much later). The measured
difference in that script comes entirely from the step length handed to repair and diffusion.

---

## 4. New parameters, all defaulting to the previous behaviour

### 4.1 Probabilistic mitotic catastrophe, and when the die is cast

`CheckpointG2M` used a hard threshold, `misrepaired > misrepairThresholdForMitoticCatastrophe`. It
now draws against `p = 1 - (1-q)^M`, with `M` the misrejoin count and
`q = cellpars['p_lethal_misrepair']`. When `q` is absent it is derived from the old threshold so
that `p = 0.5` exactly at that threshold, which keeps a configuration tuned for it roughly in place.

`cellpars['mitoticCatastropheMode']` selects when the draw happens:

- `'per_mitosis'` (**default**, reproduces the previous random stream): drawn afresh at every
  applied G2/M verdict. Since `1-[(1-q)^M]^k = 1-(1-q)^(M*k)`, a cell reaching mitosis `k` times is
  judged as if it carried `k*M` misrejoins, so lethality depends on how often it divides. Measured
  on the I-125 configuration: `k = 2.25` per cell (max 5), which turns a configured half-lethality
  of 8.5 misrejoins into about 3.7 in effect.
- `'per_misrejoin'`: drawn once per misrejoin as it forms (in `RunManager._RegisterMisrepair`);
  `CheckpointG2M` then returns `MitoticCatastrophe` iff the cell carries a lethal one. `p` holds
  once over the cell's life, whatever the number of divisions, and the aberration is created when
  the ends are joined rather than when the cell divides. In this mode `CheckpointG2M` raises
  `ValueError` if `lethalMisrepair` is not supplied, instead of silently making every cell immortal.

Measured over 240 cells on identical seeds: original hard threshold `M > 8.5` SF = 0.600,
`per_mitosis` SF = 0.204, `per_misrejoin` SF = 0.592. Halving the doubling time (roughly doubling
the number of mitoses) drops SF by 50 % under `per_mitosis` but only 15 % under `per_misrejoin`.
**Switching mode changes lethality substantially and requires `q` to be recalibrated.** The other
fates remain hard thresholds on the unrepaired DSB count in both modes.

### 4.2 Checkpoint integration windows

`cellpars['checkpointIntegrationWindowG1S']` and `...G2M`, in seconds, **default 0**.

With 0 the checkpoint compares the instantaneous DSB count, which is what every earlier run did. A
window > 0 compares a time-weighted mean over `[t-window, t]`, computed by
`RunManager._IntegratedDSB` from the history that `_RecordDamageHistory` appends on every step
(every step whatever the stage, so a passage through S or M cannot break the window). The mean is
time-weighted because a grid that changes resolution would otherwise misweight its points.

The motivation is that a fate is settled by the damage present at one instant (see §7), and during
a protracted exposure the unrepaired count swings from step to step. Two separate windows because
the G1/S checkpoint is slowly activated and the G2/M checkpoint quickly. Reading an activation time
as an integration window is an interpretation, and is documented as such.

### 4.3 Diffusion model renamed: `'subdiffusion'` -> `'free_fixedends'`

Neither diffusion model is sub-diffusive. Both apply the same Brownian step `sqrt(D*dt)` per axis
with constant `D`, so MSD grows as `t`, not as `t^alpha` with `alpha < 1`. The only difference is
that `'subdiffusion'` left an end with `IsFixed` where it was. The name promised a model that was
not there, so it is now `'free_fixedends'`; `'subdiffusion'` still works as a deprecated alias that
warns, and `ActivateSubdiffusion` is kept.

An unknown model name now raises `ValueError` in `Diffusion.__init__`. It used to fall through
leaving `self.model` unset, which surfaced much later as an `AttributeError` inside `Diffuse`.

### 4.4 Rejoining failure of isolated breaks

`dsbparams['p_fail_isolated']`, **default 0**, with `dsbparams['interChromRateOnFailure']`
(default 0.1348). Applied by `RunManager._DrawIsolatedRejoiningFailure`, so all three DSB repair
models get it from one implementation.

Every misrejoin this package produces requires two DSB to coincide in space, so at a low dose rate,
where that is rare, the model has no route to a chromosome exchange at all. MEDRAS adds one: a
junction it considers correct still fails with probability `repairFailRate = 1 - 0.98537 ~ 1.46 %`,
and the ends are relocated, landing on a different chromosome 13.48 % of the time
(`misrepaircalculator.py:54-56`, `repairFailureLocation` at line 144). That reassignment is
distance-independent, which no proximity kernel can reproduce.

Here the draw is applied only to pairs whose two ends carry the same `DSBid`, as in MEDRAS
(`addRepairFailure` tests `partnerBreak(...)`), and the ends are not physically moved: their
genomic coordinates are not used downstream, only their chromosome identity, which the draw
supplies. Three properties:

- **No repair kinetics change.** `UpdateDamageMaps` clears the damage map for both `REPAIRED` and
  `MISREPAIRED` ends, so the DSB curve is unaffected; what changes is the misrejoin tally and hence
  the lethality. Measured over 800 cells: the binary misrejoin count is 8.01 per cell with the
  mechanism on against 8.03 with it off, i.e. it does not disturb the existing one.
- **Nothing is drawn when the parameter is 0**, so the default is bit-identical (verified, 6 cells
  per model, `standard` and `foci_cycle`).
- **One failure counts as one misrejoin**, whereas a binary exchange is recorded once per
  reciprocal junction. The two therefore differ by a factor 2 in lethality weight per aberration,
  and the dicentric yield has to be estimated per mechanism, which is why the counters are kept
  apart (§6).

### 4.5 Partner chosen in proportion to the kernel

`dsbparams['pairingMode']`, `'greedy'` (**default**) or `'proportional'`; only `standard`
implements it, in `DSBRepair.RepairStandardProportional`.

`greedy` is the existing rule: a Bernoulli per pair, then each end keeps its most probable free
partner. Because the two ends of one DSB are born almost on top of each other, that heuristic
nearly always selects the correct partner, which biases the model towards correct rejoining; the
resulting shortfall of misrejoins is absorbed downstream by the lethality parameter.

`proportional` follows MEDRAS (`singleRepair`, `pickRepair`, `misrepaircalculator.py:90-97` and
`245-247`): an end rejoins at a hazard proportional to its total interaction with every free end,
and the partner is then drawn in proportion to the kernel. In the isolated limit, one DSB with its
two ends at `d = 0` and no neighbour within reach, the hazard is `1 - exp(-rate*dt)`, exactly the
pairwise probability of the default mode, so the repair rates keep their meaning for sparse damage.

It is **not bit-identical**, it changes the DSB kinetics as well as the misrejoin fraction, and it
requires the lethality parameter to be recalibrated. `GetPairwiseProbabilityForStandardModel` was
split into `GetKernelAndRateForStandardModel` plus the same product, so that the two modes cannot
drift apart in their parameter choices.

### 4.6 Chromosome reassignment of a declared repair failure

`dsbparams['reassignChromosomeOnFailure']`, **default `False`**. Affects `foci_cycle` alone, being
the only model that reports its own failures through the `misrepaired` matrix; the other two return
`None` there, and a warning is issued if the parameter is set with one of them.

Motivation, measured rather than inferred: `foci_cycle` yielded an inter-chromosomal fraction of
exactly 0.000, 0 of 1336 misrejoins over 800 cells, and that figure was an artefact of the
bookkeeping. `RepairThroughCycle` draws failure per focus as `pMisrepair * complexity/2` without
consulting which break ends formed the focus, so the typical event is the correct pair flagged as
failed: 61 of 68 instrumented events share a `DSBid`. Both ends then lie on the same chromosome by
construction, and the classification of §5 labelled all of them intra-chromosomal.

What that model calls a misrejoin is therefore a rejoining failure, and a failure relocates the
ends. The parameter supplies the missing half: the relocated site lies on a different chromosome
with probability `interChromRateOnFailure`, drawn in `RunManager._RegisterDeclaredFailure`.

This is **not** §4.4 applied to `foci_cycle`. That mechanism draws the failure itself, which this
model has already drawn; enabling both would represent one process twice, with two parameters.
Consequently the option adds no misrejoin (its events are a subset of the total, where §4.4's are an
addition to it), alters no lethality and alters no repair kinetics, since the ends are already
`MISREPAIRED` and `UpdateDamageMaps` treats them as it treats repaired ones. Only the chromosome
classification changes, so the lethality parameter does **not** require recalibration. The draw does
advance the random stream, so a run with the option enabled is not bit-identical to one without it.

### 4.7 Aberration-based death criterion

`cellparams['mitoticCatastropheMode'] = 'aberrations'`, a third mode beside `per_mitosis` (the
default) and `per_misrejoin`. `ChronoDNARepair/repair/aberrations.py`, a new module, reassembles the
cell's chromosomes from the junctions the run formed, and `CheckpointG2M` returns
`MitoticCatastrophe` if the karyotype carries a multicentric, a ring or an excess acentric fragment.
No random number is drawn and `p_lethal_misrepair` is not read.

The classification rules, the companion-fragment bookkeeping and the 3 Mbp default for a 'large'
fragment follow MEDRAS's `analyzeAberrations.py` (S. McMahon, simplified BSD licence). **No code is
imported**; the module is an original implementation, because that one computes its counts as
locals and only prints them, expects its own break format, and keeps the threshold in a module
global. The reconstruction is a union-find over chromosome segments rather than fragment splicing:
each segment has two ports and each junction consumes two, so every component has degree at most 2
and is a path or a cycle, which is all the counts require.

Accompanying parameters, all read in this mode only: `largeFragmentSizeMbp` (3.0),
`centromerePosition` (0.5) and `includeResidualBreaks` (True, which is MEDRAS's rule: an end still
unrejoined when the verdict is read fragments the chromosome).

Two observations from using it, both about pre-existing behaviour:

- **`DSBid` does not identify a DSB over a protracted run.** The damage map is rebuilt as dose
  accumulates and the counter restarts, so `(chromosome, DSBid)` is reused; one cell showed groups
  of 2, 4, 6 and 14 break ends. `BeTrack.CutId = (admission time, chromosome, DSBid)` was added for
  the reconstruction, giving exactly two ends in all 159 groups of that cell. It is written and read
  only by this feature.
- **`DoDSBRepair` classified a junction as correct by `DSBid` equality**, and therefore inherited
  that collision: ends of two different DSB admitted at different times were scored as a correct
  rejoin, measured at 2 of 154 correct pairs in one cell. This is now **fixed**:
  `RunManager._SameCut` compares `CutId` at all four call sites, with `DSBid` kept only as the
  fallback for the `mgmDamage` path. It is a defect rather than a modelling choice, so no option to
  restore the old test is provided. Measured over 800 cells the correction is below the noise:
  survival 0.5550 before and after, misrejoins per cell 8.03 to 8.14 against a standard error of
  0.39, so no recalibration follows from it.

### 4.8 Warnings for parameters a model ignores

`DSBRepairModel.SetParameters` issues a `RuntimeWarning`, rather than raising, when a legal
parameter has no effect on the selected model: `pairingMode` other than `'greedy'` with any model
but `standard`, and `reassignChromosomeOnFailure` with any model but `foci_cycle`. Both cases would
otherwise pass silently and produce output indistinguishable from a run in which the parameter had
been honoured.

---

## 5. What the misrejoins are: the chromosome breakdown

### 5.1 What was added, and from where

`RunManager._RegisterMisrepair` now classifies each misrejoin as intra-chromosomal,
inter-chromosomal, or unknown, with two counters (§6).

**Nothing was imported from MEDRAS for this, and no MEDRAS code or parameter is used anywhere in
the package.** The chromosome identity was already in ChronoDNARepair: `InitializeNewTracks` sets
`BeTrack.ChromosomeID = iCh` from the index of the SDD damage map, upstream and unchanged. The
addition is five lines that compare the two ends' `ChromosomeID` when a misrejoin is registered.
MEDRAS enters only as an external benchmark, in
`docs/comparativa_chronorepair_medras_damaris.md`: its published inter-chromosomal reassignment rate
(13.48 %) and its isolated-rejoining-failure rate (1.46 %) are quoted there as *their* parameters,
inside a **proposal that is not implemented**.

`DamageTrack.ChromosomeID` has no default, so it is read with `getattr(..., None)`: a driver that
never assigns it (the bootstrapping path in `Run`, for instance) would otherwise make every misrejoin
look intra-chromosomal. Those pairs are counted apart instead of being silently absorbed.

### 5.2 Why it matters

The model calls **every union of ends from different DSB a misrejoin**, without looking at where
those ends came from, whereas published cytogenetic yields count exchanges between *different*
chromosomes. Until the counters existed there was no way to tell the two apart in the output.

Measured with `standard`, 800 cells, ~6400 misrejoins: **only 9.0 % join ends on different
chromosomes** (f = 0.0897 +- 0.0037, 0.72 per cell). Instrumenting single cells shows why: the
misrejoins pair *neighbouring* DSB on the same chromosome, with consecutive break ids, a median
genomic separation below 0.001 Mbp and spatial separations of 23-620 nm, each pair appearing twice
as the two reciprocal junctions. That is an interstitial deletion, not an exchange. With
sigma = 0.25 um and ~0.24 um of diffusion over the whole run, proximity pairing reaches only
immediate neighbours, and the TOPAS nuclear geometry puts those on the same chromosome.

`foci_cycle` gives **f = 0.000 exactly** (0 of 1336 over 800 cells), and structurally so:
`RepairThroughCycle` draws misrepair per focus as `pMisrepair * complexity/2` without looking at
which ends formed it, so 61 of 68 instrumented misrejoins carry the **same `DSBid`** — the correct
pair flagged as failed. What that model calls a misrejoin is a repair *failure*, not a mispairing.

Three consequences worth passing on:

- The implied dicentric yield of `standard` is 0.180 +- 0.007 per cell against a published 0.35-0.70
  at the dose and protraction used here: a factor 2-4 **too few** exchanges, not too many.
- `p_lethal_misrepair` is therefore not "the probability that an exchange is lethal": 91 % of what
  it acts on are small interstitial deletions.
- A small sample cannot measure this. Two 6-cell runs gave f = 0.000 in both models, which was wrong
  for `standard` and right for `foci_cycle`, with no way to tell them apart at that size. Do not
  measure f with fewer than a few hundred misrejoins.

---

## 6. Other new counters (purely additive)

All eight counters are incremented and never read by any branch of the simulation, so a run is
bit-identical with and without them (verified: 6 cells on identical seeds against the previous
commit, two output summaries identical line by line apart from the new block).

| Counter (`RunManager`) | Meaning |
|---|---|
| `nInterChromosomeMisrepair` | misrejoins joining ends on **different** chromosomes (§5) |
| `nUnknownChromosomeMisrepair` | misrejoins where at least one end carries no `ChromosomeID` (§5) |
| `nCompletedMitoses` | M -> G1 transitions, i.e. divisions actually completed |
| `nLethalMisrepair` | misrejoins already drawn as lethal (`per_misrejoin` mode, §4.1) |
| `nIsolatedFailureMisrepair` | misrejoins from a failed correct junction (§4.4), 0 unless enabled |
| `nIsolatedFailureInterChromosome` | of those, the ones drawn onto another chromosome |
| `nDeclaredFailureMisrepair` | failures the model declared itself, reassigned by chromosome (§4.6), 0 unless enabled |
| `nDeclaredFailureInterChromosome` | of those, the ones drawn onto another chromosome |

`RunManager.aberrationCounts` holds the last karyotype classification (§4.7) and is `None` in any
other mode.

`nCompletedMitoses` exists because a cell that is merely undead has not shown it can still
proliferate, which is what a colony assay scores.

---

## 7. Observations reported, not changed

These were found by instrumentation and left alone, since fixing them would change the model rather
than correct an implementation error. They are listed because they affect how any result from the
package should be read.

- **A cell's fate is settled at a single instant.** `DoCellCycle` calls `EvaluateCheckpoint` on
  every step and in G1/G2 gets a verdict, but the verdict is applied only when
  `CellEvolution.EvolveOverCycle` returns 1, which needs both a death-or-arrest verdict **and**
  `CurrentTime` to have reached `nextTransitionScheduledAt` (an exponential draw). Measured over 3
  cells: 74 verdicts held, 7 applied. With unrepaired DSB swinging between 1 and ~26 during a
  protracted exposure, whether a cell dies depends on whether its clock runs out on a peak or a
  trough. §4.2 is a response to this.
- **An applied `'Stalled'` verdict** sends the cell to G0 without updating
  `nextTransitionScheduledAt`, so it returns to G1 on the very next step and must then traverse a
  whole fresh cycle. Arrest lasts one time step but costs one cycle.
- **The `fate == 'Continue'` branch of `DoCellCycle` is unreachable** (it needs `inCheckpoint`,
  which is only ever 1 with a held verdict), so `CellOutput.MadeCheckpointG1S` / `MadeCheckpointG2M`
  keep their default `True` for ever.
- **With `dsbmodel='standard'`, `RepairStandard` returns `misrepaired = None`**, so
  `chromosomeAberrations` is never populated and the `if chromosomeAberrations > 0: return
  'Apoptosis'` line of `CheckpointG2M` is unreachable.
- **`RunManager.AddCellOutput` is called once per `Run()`, outside the `nRuns` loop**, so a call
  with `nRuns > 1` records only the last cell.
- **`Clock` ignores `timeOptions[1]`** when a list of custom time points is given: the run ends at
  the last custom point.
- **Inert parameters**: `cycling` and every `sigma_*` in `cellpars` are never read (the stage
  distributions are exponential), and `oxygen_concentration` reaches `RepairStandard` and is
  ignored.
- **`RepairThroughFoci` sets `repairPathway = 'NHEJ'` as a string** where `RepairThroughCycle` uses
  the integer constant. Inert, because `foci_nocycle` never branches on the pathway.

---

## 8. Performance

`induction/damage.py`, **3.74x on the hot path** (89.5 s -> 23.9 s for 80 cells), verified
bit-identical:

- `computeStrandBreaks` built a two-lesion `DSBMap` entry for every base pair in `damageMap`,
  including the thousands whose lesions had already been repaired (`UpdateDamageMaps` only sets
  `type = 0`, it never drops them), on each of ~90 time steps. The map is now built only for base
  pairs carrying a live backbone lesion, which is exactly the set that survives the existing
  clean-up loop; every read of those entries sits behind a short-circuiting `type > 0` test.
- `recomputeDamagesFromReadSites` ran a second, identical `computeStrandBreaks` pass over the whole
  damage map after `populateDamages` had already done it. It is now skipped when the first pass
  happened and classified the sites.
- `SubcomponentLesion` gained `__slots__` (millions are built per simulated cell), and the
  per-site `extension` vector is computed once per damage site instead of once per base pair.

---

## 9. How the changes were verified

- **Bit-identical checks**: fate, cause of death, time of death and the SHA-256 of each cell's DSB
  curve, over 80 or 800 cells on fixed per-cell seeds, before and after. Used for the configuration
  refactor, the performance work, the new counters and the lesion-admission window.
- **Instrumentation**: counting events inside a run (held vs applied verdicts, doubly-used break
  ends, focus status, misrejoin chromosomes and genomic separations) rather than inferring them.
- **Synthetic stress**: 2000 random probability matrices of up to 24 break ends for the
  deduplication fix.
- **Not covered**: there is no automated test suite in this fork, and `foci_nocycle` / `foci_cycle`
  rest on one 80-cell run each. SSB and BD repair, and the `'none'` model paths, were exercised only
  incidentally.
